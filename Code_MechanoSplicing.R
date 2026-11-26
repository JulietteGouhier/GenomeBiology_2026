library(dplyr)
library(tidyverse)
library(AnnotationDbi)
library(ggplot2)
library(factoextra)
library(FactoMineR)
library(plotly)
library(ggrepel)
library(org.Hs.eg.db)
library(igraph)
library(RColorBrewer)
library(gplots)
library(ggpubr)
library(cluster)
library(uwot)
library(viridis)
library(ComplexUpset)
library(survival)
library(survminer)
library(readxl)
library(stringr)
library(ggbreak)
library(DESeq2)
library(preprocessCore)
library(pheatmap)
library(reshape2)





# -----------------------------------------------------------------------------
# 01. STIFFNESS-RESPONSIVE ALTERNATIVE SPLICING EVENTS
# -----------------------------------------------------------------------------

data <-read.csv("PSI_MDA_Symbol.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
stiffness <- c(1, 1, 5, 5, 10, 10)

final_pval <- final_pente <- numeric(nrow(data))
final_categorie <- character(nrow(data))


for (i in 1:nrow(data)) {
  expr <- as.numeric(data[i, c("quant_MDAs010a", "quant_MDAs010b", "quant_MDAs050a",
                               "quant_MDAs050b", "quant_MDAs100a", "quant_MDAs100b")])

  # Filter for an absolute deltaPSI greater than 0.02 between 1 and 10 kPa
  deltaPSI <- abs(mean(expr[1:2], na.rm = TRUE) - mean(expr[5:6], na.rm = TRUE))

  if (!any(is.na(expr)) && deltaPSI > 0.02) {
    # Fit linear and logarithmic regression models
    lin <- lm(expr ~ stiffness)
    log <- lm(expr ~ log(stiffness))

    # Extract the slope and p-value
    pente_lin <- coef(lin)[["stiffness"]]
    pval_lin <- summary(lin)$coefficients["stiffness", "Pr(>|t|)"]

    pente_log <- coef(log)[["log(stiffness)"]]
    pval_log <- summary(log)$coefficients["log(stiffness)", "Pr(>|t|)"]

    # Select the model with the lower p-value
    if (pval_lin <= pval_log) {
      final_pval[i] <- pval_lin
      final_pente[i] <- pente_lin
      final_categorie[i] <- ifelse(pval_lin < 0.05,
                                   ifelse(pente_lin > 0, "Positive", "Negative"),
                                   "Other")
    } else {
      final_pval[i] <- pval_log
      final_pente[i] <- pente_log
      final_categorie[i] <- ifelse(pval_log < 0.05,
                                   ifelse(pente_log > 0, "Positive", "Negative"),
                                   "Other")
    }
  }
  else {
    final_pval[i] <- NA
    final_pente[i] <- NA
    final_categorie[i] <- "Other"
  }
}

resultats <- cbind(data, final_pente, final_pval, final_categorie)
resultats$mean_MDAs010 <- rowMeans(data[, c("quant_MDAs010a", "quant_MDAs010b")], na.rm = TRUE)
resultats$mean_MDAs100 <- rowMeans(data[, c("quant_MDAs100a", "quant_MDAs100b")], na.rm = TRUE)
resultats$diff_mean <- resultats$mean_MDAs100 - resultats$mean_MDAs010
resultats$final_categorie[resultats$diff_mean %in% c(-1, 1)] <- "Other"
table(resultats$final_categorie)

write.table(resultats, file ="PSI_MDA_mechano.csv", row.names = FALSE, sep = ",")


# 01.1. RANKING OF MECHANOSENSITIVE EVENTS

Function <-read.csv("PSI_MDA_mechano.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
All <- na.omit(Function)
Mechano <- subset(Function, !(final_categorie %in% c("Other", "NA")))
Mechano <- na.omit(Mechano)
Mechano$rank <- rank(-Mechano$diff_mean, ties.method = "first")
table(Mechano$final_categorie)

graphique <- ggplot(data = Mechano, aes(x = rank, y = (as.numeric(diff_mean)), col=as.factor(rank))) +
  theme_classic()+
  geom_hline(yintercept = 0, color = "black") +
  geom_point(size = 1.5, show.legend = FALSE)+
  theme(plot.title = element_text(hjust = 0.5))+
  scale_color_viridis(discrete=TRUE, option="viridis")+
  xlab("Event rank") +
  ylim(-1,1)+
  ylab("ΔPSI 10kPa - 1kPa")

print(graphique)


# 01.2. EVENT COUNTS BY CATEGORY

Function <-read.csv("PSI_MDA_mechano.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
All <- subset(Function, !(final_categorie %in% c("NA")))
All <- na.omit(All)

category_counts <- All %>%
  group_by(final_categorie) %>%
  summarise(Count = n())

category_counts <- subset(category_counts, !(final_categorie %in% c("NA")))
category_counts$final_categorie <- as.character(category_counts$final_categorie)
category_counts <- category_counts[category_counts$final_categorie != "NA", ]
category_counts$final_categorie <- factor(category_counts$final_categorie, levels = c("Positive", "Negative", "Other"))
category_counts <- na.omit(category_counts)

ggplot(category_counts, aes(x = final_categorie, y = Count, fill =final_categorie)) +
  geom_bar(stat = "identity") +
  labs(
    x = "Category",
    y = "Number of AS events"
  ) +
  theme_classic() +
  scale_fill_manual(values = c("#85C0F9", "#F5793A", "lightgrey" ),
                    labels = c("Positive", "Negative", "Other")) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1)) +
  scale_y_break(c(4000, 74000))


# 01.3. PRINCIPAL COMPONENT ANALYSIS

Function <- na.omit(Function)
data_input <- Function[, 3:8]

pca_result <- prcomp(data_input, center = TRUE, scale. = TRUE)
pca_df_3d <- as.data.frame(pca_result$x[, 1:3])
colnames(pca_df_3d) <- c("PC1", "PC2", "PC3")
pca_df_3d$final_categorie <- as.factor(Function$final_categorie)
explained_var <- round(100 * summary(pca_result)$importance[2, 1:3], 1)

ggplot(pca_df_3d, aes(x = PC1, y = PC2, color = final_categorie, alpha = final_categorie)) +
  geom_point(size = 1.5) +
  scale_color_manual(values = c(
    "Positive" = "#85C0F9",
    "Negative" = "#F5793A",
    "Other" = "lightgrey" ))+
  scale_alpha_manual(values = c("Other" = 0,
                                "Positive" = 0.5,
                                "Negative" = 0.5)) +
  labs(
    title = "PCA PSI - 2D",
    x = paste0("PC1 (", explained_var[1], "%)"),
    y = paste0("PC2 (", explained_var[2], "%)")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    legend.title = element_text(size = 12),
    legend.position = "right"
  )



# 01.4. PSI VOLCANO PLOTS

df <-read.csv("PSI_MDA_mechano.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
subset_data <- df[df$final_categorie %in% c("Positive", "Negative"), ]


df$log10p <- -log10(df$final_pval)
ggplot(df, aes(x = diff_mean, y = log10p)) +
  geom_point(aes(color = final_categorie), alpha = 0.7) +
  theme_minimal() +
  labs(
    x = "Difference of mean (Stiffness 10 - 1)",
    y = "-log10(p-value)",
    title = "Volcano plot"
  ) +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = -log10(0.05), color = "black")


df_clean <- df %>%
  filter(diff_mean != 1 & diff_mean != -1) %>%   # retirer les extrêmes
  mutate(
    final_categorie = ifelse(diff_mean > -0.05 & diff_mean < 0.05, "Other", final_categorie),
    log10p = -log10(final_pval)
  )

ggplot(df_clean, aes(x = diff_mean, y = log10p)) +
  geom_point(aes(color = final_categorie), alpha = 0.7, size = 2) +
  theme_classic() +
  labs(
    x = "Difference of mean (Stiffness 10 - 1)",
    y = "-log10(p-value)",
    title = "Volcano plot"
  ) +
  # Custom colors
  scale_color_manual(values = c(
    "Positive" = "#85C0F9",
    "Negative" = "#F5793A",
    "Other" = "lightgrey"
  )) +
  # Threshold lines
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = c(-0.05, 0.05), linetype = "dashed", color = "grey2") +
  geom_hline(yintercept = -log10(0.05), color = "black")



# 01.5. ALTERNATIVE SPLICING EVENT-TYPE ANALYSIS



# 01.5.1. EVENT COUNTS BY CATEGORY AND EVENT TYPE


Function <-read.csv("PSI_MDA_mechano.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
All <- subset(Function, !(final_categorie %in% c("NA")))
All <- na.omit(All)
tmp <- sub("^ENSG[0-9]+;", "", All$Event)
All$Event_type <- str_extract(tmp, "^[^:]+")
types <- c("A3", "A5", "AF", "AL", "MX", "RI", "SE")
categories <- unique(All$final_categorie)
Event_count <- as.data.frame(matrix(0, nrow = length(categories), ncol = length(types)))
colnames(Event_count) <- types
rownames(Event_count) <- categories
for (cat in categories) {
  for (type in types) {
    idx <- which(All$final_categorie == cat & All$Event_type == type)
    Event_count[cat, type] <- length(idx)
  }
}
Event_count$Category <- rownames(Event_count)
Event_count_long <- reshape2::melt(Event_count, id.vars = "Category", variable.name = "Event_type", value.name = "Count")
Event_count_long$Category <- factor(Event_count_long$Category, levels = c("Positive", "Negative", "Other"))
Event_count_long <- Event_count_long %>%
  group_by(Category) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

ggplot(Event_count_long, aes(x = Event_type, y = Proportion*100, fill = Category)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "MDA-MB-231",
       x = "Event type",
       y = "Proportion of AS events detected",
       fill = "Category") +
  ylim(c(0, 50)) +
  scale_fill_manual(
    values = c("#85C0F9", "#F5793A", "lightgrey" ),
    labels = c("Positive", "Negative", "Other")
  ) +
  theme_classic()


# 01.5.2. SUM OF ABSOLUTE STANDARDIZED RESIDUALS (CHI-SQUARE TEST)

contingence <- table(All$Event_type, All$final_categorie)
test_chi2 <- chisq.test(contingence)
test_chi2
round(test_chi2$stdres, 2)
residus <- round(test_chi2$stdres, 2)

residus <- test_chi2$stdres
variation_par_type <- rowSums(abs(residus))
variation_par_type <- sort(variation_par_type, decreasing = TRUE)
variation_par_type

attendus <- test_chi2$expected
observes <- test_chi2$observed

variation_relative <- (observes - attendus) / attendus
round(variation_relative, 2)

variation_totale <- rowSums(abs(residus))
variation_df <- data.frame(
  Event_type = names(variation_totale),
  Variation = variation_totale
)

ggplot(variation_df, aes(x = Event_type, y = Variation, fill = Event_type)) +
  geom_bar(stat = "identity") +
  theme_classic() +
  labs(
    title = "Total variation by event type (chi-square)",
    x = "Event type",
    y = "Sum of absolute standardized residuals"
  ) +
  scale_fill_brewer(palette = "Set2")


# 01.5.3. OBSERVED VS. EXPECTED COUNTS

observed <- as.data.frame(as.table(test_chi2$observed))
expected <- as.data.frame(as.table(test_chi2$expected))

colnames(observed) <- c("Event_type", "Category", "Observed")
colnames(expected) <- c("Event_type", "Category", "Expected")

df_compare <- merge(observed, expected, by = c("Event_type", "Category"))

df_compare <- df_compare %>%
  group_by(Category) %>%
  mutate(
    Prop_Observed = Observed / sum(Observed),
    Prop_Expected = Expected / sum(Expected)
  ) %>%
  ungroup()

df_long <- reshape2::melt(df_compare,
                          id.vars = c("Event_type", "Category"),
                          measure.vars = c("Prop_Observed", "Prop_Expected"),
                          variable.name = "Type",
                          value.name = "Count")

ggplot(df_long, aes(x = Event_type, y = Count*100, fill = Type)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_manual(
    values = c("darkorchid4", "darkgrey" )) +
  facet_wrap(~Category) +
  theme_classic() +
  labs(title = "Observed vs. expected (chi-square)",
       y = "Number of events")

residus <- as.data.frame(as.table(test_chi2$stdres))
colnames(residus) <- c("Event_type", "Category", "StdResid")



# 01.5.4. OBSERVED-TO-EXPECTED FOLD ENRICHMENT

df_compare <- df_compare %>%
  mutate(FoldChange = Observed / Expected)

residus <- as.data.frame(as.table(test_chi2$stdres))
colnames(residus) <- c("Event_type", "Category", "StdResid")

df_compare <- merge(df_compare, residus, by = c("Event_type", "Category"))
df_compare$Signif <- cut(abs(df_compare$StdResid),
                         breaks = c(0, 2, 3, Inf),
                         labels = c("", "*", "**"))

ggplot(df_compare, aes(x = Event_type, y = FoldChange, fill = Category)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_text(aes(label = Signif),
            position = position_dodge(width = 0.9),
            vjust = -0.5,
            size = 5) +
  scale_fill_manual(
    values = c("#F5793A", "lightgrey", "#85C0F9" )) +
  facet_wrap(~Category) +
  theme_classic() +
  labs(title = "Enrichment of alternative splicing events (observed / expected)",
       y = "Fold enrichment (Observed / Expected)",
       x = "Event type")



# 01.6. PERMUTATION ANALYSIS

PSI_Mechano <-read.csv("PSI_MDA_mechano.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")

T_obs <- 6387

psi_cols <- c(
  "quant_MDAs010a", "quant_MDAs010b",
  "quant_MDAs050a", "quant_MDAs050b",
  "quant_MDAs100a", "quant_MDAs100b")

Y <- as.matrix(PSI_Mechano[, psi_cols])
storage.mode(Y) <- "numeric"

# Column order:
# 010a, 010b, 050a, 050b, 100a, 100b

x_obs <- c(1, 1, 5, 5, 10, 10)

# a = biological replicate 1; b = biological replicate 2
bloc <- factor(c("R1", "R2", "R1", "R2", "R1", "R2"))

# Apply the same filtering criteria as in the initial analysis
valides <- complete.cases(Y)
Y <- Y[valides, , drop = FALSE]


tester_evenements <- function(Y, x, bloc, seuil_delta = 0.02) {

  # Recalculate the amplitude filter for each assignment
  delta <- abs(
    rowMeans(Y[, x == 1, drop = FALSE]) -
      rowMeans(Y[, x == 10, drop = FALSE])
  )

  garder <- delta > seuil_delta
  ajuster <- function(z) {

    X <- model.matrix(~ z + bloc)

    df <- nrow(X) - ncol(X)

    XtX_inv <- solve(crossprod(X))

    coef <- t(
      solve(crossprod(X), crossprod(X, t(Y)))
    )

    residus <- Y - coef %*% t(X)

    SSE <- rowSums(residus^2)

    se <- sqrt(
      (SSE / df) * XtX_inv[2, 2]
    )

    tstat <- coef[, 2] / se

    pval <- 2 * pt(-abs(tstat), df = df)

    list(
      pente = coef[, 2],
      pval = pval
    )
  }

  # Linear model
  lin <- ajuster(x)

  # Logarithmic model
  log <- ajuster(log(x))

  # Reproduce the selection of the model with the lower p-value
  utiliser_lin <- lin$pval <= log$pval

  pval_final <- lin$pval

  pente_finale <- lin$pente

  pval_final[!garder] <- NA_real_
  pente_finale[!garder] <- NA_real_

  list(
    pval = pval_final,
    pente = pente_finale,
    garder = garder,
    n_testes = sum(garder),
    n_significatifs = sum(pval_final < 0.05, na.rm = TRUE),
    n_positifs = sum(
      pval_final < 0.05 & pente_finale > 0,
      na.rm = TRUE
    ),
    n_negatifs = sum(
      pval_final < 0.05 & pente_finale < 0,
      na.rm = TRUE
    )
  )
}


# Enumerate all permutations of the three stiffness levels
perm3 <- as.matrix(
  expand.grid(a = 1:3, b = 1:3, c = 1:3)
)

perm3 <- perm3[
  apply(perm3, 1, function(z) length(unique(z)) == 3),
  ,
  drop = FALSE
]

rigidites <- c(1, 5, 10)

X_perm <- list()

for (i in seq_len(nrow(perm3))) {
  for (j in seq_len(nrow(perm3))) {

    x <- numeric(6)

    # Permute stiffness levels independently within each biological replicate
    x[c(1, 3, 5)] <- rigidites[perm3[i, ]]
    x[c(2, 4, 6)] <- rigidites[perm3[j, ]]

    X_perm[[length(X_perm) + 1]] <- x
  }
}

X_perm <- unique(do.call(rbind, X_perm))

nrow(X_perm)  # 36


resultats_perm <- lapply(seq_len(nrow(X_perm)), function(i) {
  res <- tester_evenements(
    Y = Y,
    x = X_perm[i, ],
    bloc = bloc)
  data.frame(
    permutation = i,
    n_testes = res$n_testes,
    n_significatifs = res$n_significatifs,
    n_positifs = res$n_positifs,
    n_negatifs = res$n_negatifs
  )
})

resultats_perm <- bind_rows(resultats_perm)

# Summary
summary(resultats_perm$n_significatifs)

quantile(
  resultats_perm$n_significatifs,
  c(0.025, 0.5, 0.975))

# Exact global p-value across the enumerated assignments
p_perm <- mean(
  resultats_perm$n_significatifs >= T_obs
)

cat("Observed:", T_obs, "\n")
cat("Permutation median:",
    median(resultats_perm$n_significatifs), "\n")
cat("Maximum sous permutation :",
    max(resultats_perm$n_significatifs), "\n")
cat("P-value globale :", p_perm, "\n")


ggplot(
  resultats_perm,
  aes(x = n_significatifs)
) +
  geom_histogram(
    bins = 12,
    color = "white"
  ) +
  geom_vline(
    xintercept = T_obs,
    color = "red",
    linewidth = 1
  ) +
  labs(
    title = "Distribution of the number of significant events",
    subtitle = paste("Observed result =", T_obs),
    x = "Number of events significatifs",
    y = "Number of assignments"
  ) +
  theme_classic()


# PSI matrices for the two biological replicates
cols_R1 <- c(
  "quant_MDAs010a",
  "quant_MDAs050a",
  "quant_MDAs100a")

cols_R2 <- c(
  "quant_MDAs010b",
  "quant_MDAs050b",
  "quant_MDAs100b")

Y_R1 <- as.matrix(PSI_Mechano_selected[, cols_R1])
Y_R2 <- as.matrix(PSI_Mechano_selected[, cols_R2])

storage.mode(Y_R1) <- "numeric"
storage.mode(Y_R2) <- "numeric"

rigidites <- c(1, 5, 10)

# Calculate replicate-specific slopes
calculer_pente <- function(Y, x) {
  X <- cbind(1, x)

  coef <- solve(
    crossprod(X),
    crossprod(X, t(Y))
  )

  as.numeric(coef[2, ])
}

pente_R1 <- calculer_pente(Y_R1, rigidites)
pente_R2 <- calculer_pente(Y_R2, rigidites)

# Results table
robustesse <- data.frame(
  evenement = rownames(PSI_Mechano_selected),
  pente_R1 = pente_R1,
  pente_R2 = pente_R2
)

robustesse$concordant <- with(
  robustesse,
  pente_R1 * pente_R2 > 0
)

robustesse$direction <- with(
  robustesse,
  ifelse(
    pente_R1 > 0 & pente_R2 > 0, "Positive",
    ifelse(
      pente_R1 < 0 & pente_R2 < 0, "Negative",
      "Discordant or zero slope"
    )
  )
)

table(robustesse$direction)

mean(robustesse$concordant, na.rm = TRUE)

ggplot(
  robustesse,
  aes(x = pente_R1, y = pente_R2)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed"
  ) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  labs(
    title = "Slope concordance between biological replicates",
    x = "Replicate 1 slope",
    y = "Replicate 2 slope") +
  theme_classic()

cor(
  robustesse$pente_R1,
  robustesse$pente_R2,
  method = "spearman",
  use = "complete.obs"
)



# -----------------------------------------------------------------------------
# 02. SPLICING FACTOR EXPRESSION ANALYSIS
# -----------------------------------------------------------------------------
SF <-read.csv("SF_list_restreinte.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")
names(SF)<-"Symbol"


# 1. LOAD DATA
SF <-read.csv("SF_list_restreinte.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")
names(SF)<-"Symbol"

sf_list <- SF
expression_raw <- read.csv(
  "Expression_DeSeq2_20kPa.csv",
  sep = ",",
  header = TRUE,
  fileEncoding = "UTF-7")

sf_expression <- merge(sf_list, expression_raw, by = "Symbol")

expr_matrix <- sf_expression[, -(1:ncol(sf_list))]
expr_log <- log2(expr_matrix + 1)

mean_expression <- rowMeans(expr_log)
mean_expression_sorted <- sort(mean_expression, decreasing = TRUE)

knee_data <- data.frame(
  rank = seq_along(mean_expression_sorted),
  expression = mean_expression_sorted)

p1 <- c(knee_data$rank[1], knee_data$expression[1])
p2 <- c(knee_data$rank[nrow(knee_data)], knee_data$expression[nrow(knee_data)])

distance_to_line <- function(x, y, p1, p2) {
  abs((p2[2] - p1[2]) * x -
        (p2[1] - p1[1]) * y +
        p2[1] * p1[2] -
        p2[2] * p1[1]) /
    sqrt((p2[2] - p1[2])^2 +
           (p2[1] - p1[1])^2)}

knee_data$distance <- distance_to_line(
  knee_data$rank,
  knee_data$expression,
  p1,
  p2)

knee_index <- which.max(knee_data$distance)
expression_threshold <- knee_data$expression[knee_index]

# 02.1 KNEE PLOT (ggplot)
ggplot(knee_data, aes(rank, expression)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = knee_index, colour = "red", linewidth = 1) +
  geom_hline(yintercept = expression_threshold,
             colour = "blue",
             linetype = "dashed") +
  annotate(
    "text",
    x = knee_index,
    y = max(knee_data$expression),
    label = paste0("Knee = ", round(expression_threshold, 2)),
    hjust = -0.1) +
  labs(
    x = "SF rank (expression)",
    y = "Mean log2(normalized counts + 1)",
    title = "Knee-point detection of expression threshold") +
  theme_classic()

sf_expression$mean_expression <- mean_expression
sf_expression_filtered <- sf_expression %>%
  filter(mean_expression >= expression_threshold)
keep <- sf_expression$mean_expression >= expression_threshold
table(keep)
sf_expression_filtered <- sf_expression_filtered[1:11]

# 02.2 NORMALIZATION (MIN-MAX PER GENE)
expr_filtered <- sf_expression_filtered[, -(1:ncol(sf_list))]
expr_scaled <- t(apply(expr_filtered, 1, function(x) {
  if (max(x) == min(x)) {
    rep(0, length(x))
  } else {
    (x - min(x)) / (max(x) - min(x))
  }
}))

sf_expression_filtered[, -(1:ncol(sf_list))] <- expr_scaled
sf_expression_filtered <- na.omit(sf_expression_filtered)

# 02.3 LINEAR REGRESSION PER SF
stiffness <- c(1, 1, 5, 5, 10, 10, 20, 20)
regression_results <- data.frame(
  Symbol = character(),
  slope = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE)

for (i in 1:nrow(sf_expression_filtered)) {

  gene_row <- sf_expression_filtered[i, ]

  # Extract expression values (assuming Symbol is the first column)
  expr_values <- as.numeric(gene_row[2:9])

  model <- lm(expr_values ~ log(stiffness))

  regression_results <- rbind(
    regression_results,
    data.frame(
      Symbol = gene_row$Symbol,
      slope = coef(model)[2],
      p_value = summary(model)$coefficients[2, 4]
    )
  )
}

regression_results <- na.omit(regression_results)

regression_results <- regression_results %>%
  mutate(
    p_value_FDR = p.adjust(p_value, method = "BH"),
    p_category = cut(
      p_value_FDR,
      breaks = c(-Inf, 0.05, 0.1, 0.2, Inf),
      labels = c("< 0.05", "0.05 - 0.1", "0.1 - 0.2", "> 0.2")))

ggplot(regression_results,
       aes(x = reorder(Symbol, slope), y = slope)) +
  geom_hline(yintercept = 0, color = "black") +
  geom_point(aes(color = p_category), size = 3) +
  scale_color_manual(
    values = c(
      "< 0.05" = "#55C667FF",
      "0.05 - 0.1" = "#1F968BFF",
      "0.1 - 0.2" = "#39568CFF",
      "> 0.2" = "#480154FF"),
    name = "FDR") +
  labs(
    x = "Splicing Factor",
    y = "Linear regression slope",
    title = "") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.text = element_text(size = 8))

ggplot(regression_results,
       aes(x = reorder(Symbol, slope), y = slope)) +

  geom_hline(yintercept = 0, color = "black") +

  geom_point(aes(color = -log10(p_value_FDR)), size = 3) +

  scale_color_viridis_c(
    option = "viridis",
    name = "-log10(FDR)", direction = -1) +
  labs(
    x = "Splicing Factor",
    y = "Linear regression slope",
    title = "") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.text = element_text(size = 8))



# 02.4. TCGA AND BAPN ANALYSES WITH FDR CORRECTION

SF <- sf_expression_filtered$Symbol

TCGA_YAP <- read.csv("BRCA_Final.csv",
                     header = TRUE,
                     sep = ",",
                     dec = ".",
                     fileEncoding = "UTF-7")

# Retain only the splicing factors of interest
TCGA_YAP <- TCGA_YAP[, c("Name", "score_YAP", SF)]

median_score <- median(TCGA_YAP$score_YAP, na.rm = TRUE)

TCGA_YAP$group_YAP <- ifelse(TCGA_YAP$score_YAP <= median_score, "low", "high")
result_TCGA <- data.frame(
  SF = SF,
  Mean_Low = NA,
  Mean_High = NA,
  Delta = NA,
  Foldchange = NA,
  p_value = NA
)

for (sf in SF) {

  expr_low <- TCGA_YAP[TCGA_YAP$group_YAP == "low", sf]
  expr_high <- TCGA_YAP[TCGA_YAP$group_YAP == "high", sf]

  mean_low <- mean(expr_low, na.rm = TRUE)
  mean_high <- mean(expr_high, na.rm = TRUE)

  p_val <- t.test(expr_low, expr_high)$p.value

  result_TCGA[result_TCGA$SF == sf, ] <- list(
    sf,
    mean_low,
    mean_high,
    mean_high - mean_low,
    mean_high / mean_low,
    p_val
  )
}

result_TCGA <- na.omit(result_TCGA)

result_TCGA$p_FDR <- p.adjust(result_TCGA$p_value, method = "BH")
result_TCGA$p_category <- cut(
  result_TCGA$p_FDR,
  breaks = c(-Inf, 0.05, 0.1, 0.2, Inf),
  labels = c("< 0.05", "0.05 - 0.1", "0.1 - 0.2", "> 0.2"))

ggplot(result_TCGA,
       aes(x = reorder(SF, log2(Foldchange)),
           y = log2(Foldchange))) +
  geom_hline(yintercept = 0, color = "black") +
  geom_point(aes(color = p_category), size = 3) +
  scale_color_manual(
    values = c(
      "< 0.05" = "#55C667FF",
      "0.05 - 0.1" = "#1F968BFF",
      "0.1 - 0.2" = "#39568CFF",
      "> 0.2" = "#480154FF"),
    name = "FDR") +
  labs(
    x = "Splicing Factor",
    y = "log2(FoldChange)",
    title = "SF – YAP high vs low (TCGA)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

# Control vs. BAPN comparison
BAPN <-read.csv("singlecell_BAPN_data.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
CTRL <-read.csv("singlecell_CTRL_data.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")

sf_lower <- tolower(SF)
ctrl_cols_lower <- tolower(colnames(CTRL))
cols_to_keep <- colnames(CTRL)[ctrl_cols_lower %in% sf_lower]
CTRL_filtered <- CTRL[, cols_to_keep]
cols_to_keep <- colnames(BAPN)[ctrl_cols_lower %in% sf_lower]
BAPN_filtered <- BAPN[, cols_to_keep]

result_SingleCell <- data.frame(SF = numeric(38), Mean_CTRL = numeric(38), Mean_BAPN = numeric(38), Delta = numeric(38), Foldchange = numeric(38), p_value = numeric(38))

for (i in c(1:38) ) {
  expr_BAPN <- BAPN_filtered[,i]
  expr_CTRL <- CTRL_filtered[, i]
  mean_BAPN <- mean(expr_BAPN, na.rm = TRUE)
  mean_CTRL <- mean(expr_CTRL, na.rm = TRUE)
  p_val <- t.test(expr_BAPN, expr_CTRL)$p.value
  delta<-mean_CTRL - mean_BAPN
  foldchange<-mean_CTRL/mean_BAPN
  result_SingleCell[i, ] <- c(colnames(BAPN_filtered)[i], mean_CTRL, mean_BAPN, delta, foldchange, p_val)}

result_SingleCell$FDR <- p.adjust(result_SingleCell$p_value, method = "fdr")
result_SingleCell$FDR_BH <- p.adjust(result_SingleCell$p_value, method = "BH")

result_SingleCell<- na.omit(result_SingleCell)
result_SingleCell$pval_category <- cut(as.numeric(result_SingleCell$FDR),
                                       breaks = c(-Inf, 0.05, 0.1, 0.2, Inf),
                                       labels = c("< 0.05", "0.05 - 0.1", "0.1 - 0.2", "> 0.2"))

ggplot(result_SingleCell, aes(x = reorder(SF, as.numeric(Foldchange)), y = log2(as.numeric(Foldchange)))) +
  geom_hline(yintercept = 0, color = "black") +
  geom_point(aes(color = pval_category), size = 3, show.legend = TRUE) +
  scale_color_manual(values = c("< 0.05" = "#55C667FF", "0.05 - 0.1" = "#1F968BFF", "0.1 - 0.2" = "#39568CFF", "> 0.2" = "#480154FF"),
                     name = "p-value") +
  labs(
    x = "Splicing Factor",
    y = "log2(FoldChange)",
    title = "Ranking of splicing factors: control vs. BAPN"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.text = element_text(size = 8))


# 02.5. INTEGRATION OF DATASETS

regression_results$rank_MDA <- rank(-regression_results$slope, ties.method = "min")
result_SingleCell$rank_SingleCell <- rank(-as.numeric(result_SingleCell$Foldchange), ties.method = "min")
result_TCGA$rank_TCGA <- rank(-as.numeric(result_TCGA$Foldchange), ties.method = "min")

colnames(regression_results)[1] <- "SF"
result_SingleCell$SF<- toupper(result_SingleCell$SF)

# Combine rankings from the three data sources
combined_ranks <- regression_results %>%
  dplyr::select(SF, rank_MDA) %>%
  inner_join(result_TCGA %>% dplyr::select(SF, rank_TCGA), by = "SF") %>%
  inner_join(result_SingleCell %>% dplyr::select(SF, rank_SingleCell), by = "SF")

# Heatmap
SF_ranks <- combined_ranks
rownames(SF_ranks) <- SF_ranks$SF
SF_ranks <- SF_ranks[, -1]

SF_ranks <- SF_ranks[, c("rank_MDA", "rank_SingleCell", "rank_TCGA")]

pheatmap(t(SF_ranks),
         color = viridis::magma(38),
         cluster_cols = TRUE,
         cutree_cols = 4,
         cluster_rows = FALSE,
         main = " ",
         fontsize_row = 10,
         fontsize_col = 10,
         angle_col = 90)


data <- SF_ranks
fviz_nbclust(data, kmeans, method = "wss") +
  theme_classic()


data <- SF_ranks
wss <- sapply(1:10, function(k){
  kmeans(data, centers = k, nstart = 25)$tot.withinss
})

df <- data.frame(
  k = 1:10,
  wss = wss)
elbow <- uik(df$k, df$wss)
best_k <- elbow[1]

ggplot(df, aes(x = k, y = wss)) +
  geom_point(size = 3) +
  geom_line() +
  geom_vline(xintercept = best_k, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Number of clusters (k)",
    y = "Total within-cluster sum of squares",
    title = paste("Elbow detected at k =", best_k))



# -----------------------------------------------------------------------------
# 03. CROSS-CANCER COMPARISON
# -----------------------------------------------------------------------------

PRAD<-read.csv("result_TCGA_PRAD.csv", header=TRUE, sep=";", dec=".", fileEncoding = "UTF-7")
OV<-read.csv("result_TCGA_OV.csv", header=TRUE, sep=";", dec=".", fileEncoding = "UTF-7")
BRCA<-read.csv("result_TCGA_BRCA.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
LUAD<-read.csv("result_TCGA_LUAD.csv", header=TRUE, sep=";", dec=".", fileEncoding = "UTF-7")
PAAD<-read.csv("result_TCGA_PAAD.csv", header=TRUE, sep=";", dec=".", fileEncoding = "UTF-7")


data_list <- list(PRAD = PRAD, OV = OV, BRCA = BRCA, LUAD = LUAD, PAAD = PAAD)

ranked_list <- lapply(names(data_list), function(name) {
  df <- data_list[[name]][, c("SF", "Foldchange")]
  df <- df[df$SF %in% sf_expression_filtered$Symbol, ]
  df[[name]] <- rank(-as.numeric(df$Foldchange), ties.method = "min")  # Ranking décroissant
  df <- df[, c("SF", name)]  # Garder seulement SF + colonne renommée
  return(df)
})

rank_df <- Reduce(function(x, y) merge(x, y, by = "SF", all = TRUE), ranked_list)
rownames(rank_df) <- rank_df$SF
rank_df <- rank_df[, -1]  # Retirer la colonne "SF" maintenant qu'elle est rownames

max_rank <- max(unlist(rank_df), na.rm = TRUE)
rank_df[is.na(rank_df)] <- max_rank + 1

pheatmap(t(rank_df),
         color = viridis::mako(50),
         cluster_cols = TRUE,
         cutree_cols = 3,
         cluster_rows = FALSE,
         fontsize_row = 10,
         fontsize_col = 10,
         angle_col = 90)


data <- rank_df
wss <- sapply(1:10, function(k){
  kmeans(data, centers = k, nstart = 25)$tot.withinss
})

df <- data.frame(
  k = 1:10,
  wss = wss
)

elbow <- uik(df$k, df$wss)

best_k <- elbow[1]

best_k

ggplot(df, aes(x = k, y = wss)) +
  geom_point(size = 3) +
  geom_line() +
  geom_vline(xintercept = 4, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Number of clusters (k)",
    y = "Total within-cluster sum of squares",
    title = paste("Elbow detected at k = 4")
  )




# -----------------------------------------------------------------------------
# 04. MOTIF ENRICHMENT ANALYSIS
# -----------------------------------------------------------------------------



# 04.1. LOG FOLD CHANGE VS. SPLICING FACTOR BINDING SCORES

donnees_annot <- read.csv("MoSEA_v4/z_score_full_pos_neg_motifs.csv", sep = ",", header = TRUE, fileEncoding = "UTF-7") %>%
  na.omit()
donnees_annot$z.score <- as.numeric(donnees_annot$z.score)
zscore_by_dir <- donnees_annot %>%
  group_by(rbp_id, Direction) %>%
  summarise(mean_z = mean(z.score, na.rm = TRUE), .groups = "drop")
zscore_by_dir <- zscore_by_dir %>%
  mutate(Symbol = str_extract(rbp_id, "^[^_]+"))


data <-read.csv("data_normalied_SF_DeSeq2_logFoldchange.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")
results <- data.frame(Symbol = data$Symbol,
                      Slope = data$log2FC_10_vs_1)
merged_data <- left_join(zscore_by_dir, results, by = "Symbol")


filtered_data <- merged_data %>%
  group_by(Symbol, Direction) %>%
  slice_max(order_by = abs(mean_z), n = 1, with_ties = FALSE) %>%
  ungroup()

wide_data <- filtered_data %>%
  select(Symbol, Direction, mean_z, Slope) %>%
  pivot_wider(
    names_from = Direction,
    values_from = mean_z
  ) %>%
  rename(
    mean_z_neg = neg,
    mean_z_pos = pos
  ) %>%
  column_to_rownames("Symbol")

rescale_to_unit <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(0, length(x)))  # éviter division par 0
  scaled <- 2 * (x - rng[1]) / diff(rng) - 1
  return(scaled)
}

heatmap_data_scaled <- as.data.frame(lapply(wide_data, rescale_to_unit))
rownames(heatmap_data_scaled) <- rownames(wide_data)


pheatmap(heatmap_data_scaled,
         color = colorRampPalette(c("darkblue", "white", "darkred"))(100),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Heatmap (columns scaled from -1 to 1)")


cor.test(summary_data$mean_slope, summary_data$mean_z, method = "pearson")
corr_by_symbol <- summary_data %>%
  group_by(Symbol) %>%
  summarise(correlation = cor(mean_slope, mean_z, method = "pearson"),
            n = n())
corr_by_symbol



# 04.2. MOTIF ENRICHMENT ANALYSIS ACROSS ALL SPLICING FACTORS



# 04.2.1. LOAD AND ANNOTATE DATA


lire_et_annoter <- function(fichier) {
  df <- tryCatch(
    read.table(fichier, header = TRUE, sep = "\t"),
    error = function(e) NULL
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  nom <- gsub("_enrich\\.txt$", "", basename(fichier))
  df$source <- nom
  return(df)
}

data <-read.csv("data_normalied_SF.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")

dossier <- "MoSEA_Results"
fichiers <- list.files(path = dossier, pattern = "_enrich\\.txt$", full.names = TRUE)
donnees_combinees <- do.call(rbind, lapply(fichiers, lire_et_annoter))
donnees_combinees$Clean <- gsub("__([0-9]+)_", "_\\1", donnees_combinees$rbp_id)
donnees_combinees$Symbol <- sub("__.*", "", donnees_combinees$rbp_id)

df_merged <- merge(donnees_combinees, data, by = "Symbol")
sources <- unique(df_merged$source)
donnees_combinees <- df_merged


correspondance <-read.csv("MoSEA_v4/CorrespondanceUpDown.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")
donnees_combinees$Direction <- str_extract(donnees_combinees$source, "(pos|neg)$")

donnees_annot <- donnees_combinees %>%
  mutate(
    EventType = str_extract(source, "^[^_]+"),      # Avant le 1er "_"
    Name = str_extract(source, "(?<=_)[^_]+")       # Entre les 1er et 2e "_"
  )
donnees_annot <- left_join(donnees_annot, correspondance, by = c("EventType", "Name"))

donnees_norm <- donnees_annot %>%
  group_by(source) %>%
  mutate(zscore_norm = as.numeric(scale(z.score))) %>%
  ungroup()
donnees_norm$z.score <- donnees_norm$zscore_norm
donnees_annot <- donnees_norm

zscore_by_loc_dir <- donnees_annot %>%
  group_by(rbp_id, Localization, Direction) %>%
  summarise(mean_z = mean(z.score, na.rm = TRUE), .groups = "drop")

write.table(zscore_by_loc_dir, file ="MoSEA_v4/z_score_pos_neg_motifs_norm.csv", row.names = FALSE, sep = ",")
write.table(donnees_annot, file ="MoSEA_v4/z_score_full_pos_neg_motifs.csv", row.names = FALSE, sep = ",")


# 04.2.2. GLOBAL VISUALIZATION

donnees_combinees <-read.csv("MoSEA_v4/z_score_full_pos_neg_motifs.csv", sep = ",", header=TRUE, fileEncoding = "UTF-7")
couleurs <- cividis(length(sources))
names(couleurs) <- sources

for (name in sources) {
  cat("\n====== Processing", name, "======\n")

  df_sub <- donnees_combinees %>% filter(source == name)
  df_sub <- df_sub %>%
    group_by(rbp_id) %>%
    summarise(
      z.score = mean(z.score, na.rm = TRUE),
      .groups = "drop"
    )# %>%
  # filter(z.score > 10)

  df_sub$rbp_id <- factor(df_sub$rbp_id, levels = df_sub$rbp_id[order(df_sub$z.score)])

  p1 <- ggplot(df_sub, aes(x = rbp_id, y = z.score)) +
    geom_bar(stat = "identity", fill = couleurs[[name]]) +
    coord_flip() +
    theme_classic() +
    # ylim(c(0, max(donnees_combinees$z.score, na.rm = TRUE) + 5)) +
    labs(title =name, x = "RBP", y = "Z-score")
  print(p1)


}

for (name in sources) {
  cat("\n====== Processing", name, "======\n")

  df_sub <- donnees_combinees %>%
    filter(source == name) %>%
    group_by(rbp_id) %>%
    summarise(
      z.score = mean(z.score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    slice_max(z.score, n = 15)  # Top 15

  # Optional: print results to the console
  print(df_sub)

  # Sort values for visualization
  df_sub$rbp_id <- factor(df_sub$rbp_id, levels = df_sub$rbp_id[order(df_sub$z.score)])

  p1 <- ggplot(df_sub, aes(x = rbp_id, y = z.score)) +
    geom_bar(stat = "identity", fill = couleurs[[name]]) +
    coord_flip() +
    theme_classic() +
    # ylim(c(0,18))+
    labs(title = name, x = "Top 10 RBP", y = "Z-score")

  print(p1)
}


# 04.2.3. RBP RANKING BY Z-SCORE

donnees_annot <- read.csv("MoSEA_v4/z_score_full_pos_neg_motifs.csv", sep = ",", header = TRUE, fileEncoding = "UTF-7") %>%
  na.omit()
donnees_annot$z.score <- as.numeric(donnees_annot$z.score)

# Calculate the mean z-score for each RBP
zscore_by_dir <- donnees_annot %>%
  group_by(rbp_id, Direction) %>%
  summarise(mean_z = mean(z.score, na.rm = TRUE), .groups = "drop")

ggplot(zscore_by_dir, aes(x = reorder(rbp_id, mean_z), y = mean_z)) +
  geom_col(position = "dodge") +
  coord_flip() +
  theme_classic() +
  labs(title = "RBP with opposite delta_z",
       x = "RBP",
       y = "Mean delta_z")


zscore_by_dir <- donnees_annot %>%
  group_by(rbp_id, Direction) %>%
  summarise(mean_z = mean(z.score, na.rm = TRUE), .groups = "drop")

zscore_by_dir <- zscore_by_dir %>%
  mutate(Symbol = str_extract(rbp_id, "^[^_]+"))

rbp_top <- zscore_by_dir %>%
  group_by(Symbol, rbp_id) %>%
  summarise(total = mean(abs(mean_z), na.rm = TRUE), .groups = "drop") %>%
  group_by(Symbol) %>%
  slice_max(order_by = total, n = 1) %>%
  ungroup()

filtered_data <- zscore_by_dir %>%
  semi_join(rbp_top, by = "rbp_id")

ggplot(filter(filtered_data , Direction == "pos"),
       aes(x = reorder(rbp_id, mean_z), y = mean_z)) +
  geom_col(fill = "#85C0F9" ) +
  coord_flip() +
  theme_classic() +
  labs(title = "RBP – Mean Z-score (pos)",
       x = "RBP",
       y = "Mean Z-score")

ggplot(filter(filtered_data , Direction == "neg"),
       aes(x = reorder(rbp_id, mean_z), y = mean_z)) +
  geom_col(fill = "#F5793A") +
  coord_flip() +
  theme_classic() +
  labs(title = "RBP – Mean Z-score (neg)",
       x = "RBP",
       y = "Mean Z-score")


ggplot(
  filtered_data %>%
    filter(Direction == "pos") %>%
    slice_max(order_by = abs(mean_z), n = 5),
  aes(x = reorder(rbp_id, mean_z), y = mean_z)
) +
  geom_col(fill = "#85C0F9" ) +
  coord_flip() +
  theme_classic() +
  ylim(0,3)+
  labs(
    title = "Top 5 RBP (pos)",
    x = "Splicing Factor",
    y = "Mean Normalized Z-score"
  )

ggplot(
  filtered_data %>%
    filter(Direction == "neg") %>%
    slice_max(order_by = abs(mean_z), n = 5),
  aes(x = reorder(rbp_id, mean_z), y = mean_z)
) +
  geom_col(fill ="#F5793A" ) +
  ylim(0,3)+
  coord_flip() +
  theme_classic() +
  labs(
    title = "Top 5 RBP (neg)",
    x = "Splicing Factor",
    y = "Mean Normalized Z-score"
  )


# 04.3. MOTIF COUNTS: POSITIVE VS. NEGATIVE EVENTS

# Focus on the five RBPs identified previously

rbp_list <- c("QKI__1__00269", "HNRNPA0__3__00113", "MBNL1__3__00193", "SFPQ__7__00359", "SRSF9__3__00395")
event_list <- c("All")

all_res <- list()

for(event in event_list){
  for(rbp_name in rbp_list){

    df_neg <- read.table(paste0("MoSEA_v4/RBPs/", event, "_neg.fa.", rbp_name, ".csv"),
                         header = TRUE, sep = ",", fileEncoding = "UTF-7")
    df_pos <- read.table(paste0("MoSEA_v4/RBPs/", event, "_pos.fa.", rbp_name, ".csv"),
                         header = TRUE, sep = ",", fileEncoding = "UTF-7")

    df_neg$condition <- "Negative"
    df_pos$condition <- "Positive"

    df_neg <- df_neg %>% rename(region_type = name)
    df_pos <- df_pos %>% rename(region_type = name)

    tab_all <- bind_rows(df_neg, df_pos) %>%
      mutate(region_type = case_when(
        grepl("^E", region_type) ~ "E",
        grepl("^up", region_type, ignore.case = TRUE) ~ "up",
        grepl("^down", region_type, ignore.case = TRUE) ~ "down",
        TRUE ~ region_type
      )) %>%
      filter(region_type %in% c("up","down"))

    if(nrow(tab_all) == 0) next

    # Convert counts for the binomial GLM
    counts_glm <- tab_all %>%
      group_by(condition, region_type) %>%
      summarise(n = n(), .groups = "drop") %>%
      pivot_wider(names_from = region_type, values_from = n, values_fill = 0)

    if(!all(c("up","down") %in% colnames(counts_glm))) next

    # Prepare data for the GLM
    glm_data <- counts_glm %>%
      mutate(total = up + down) %>%
      select(condition, up, down, total)

    # Fit a binomial generalized linear model
    glm_model <- glm(cbind(down, up) ~ condition, family = binomial, data = glm_data)
    glm_tidy <- tidy(glm_model)  # extraire coefficients

    # Extract the log2 odds ratio and p-value
    log2_ratio <- glm_tidy$estimate[2] / log(2)  # log2(odds ratio)
    pval <- glm_tidy$p.value[2]

    # Store results
    res_tmp <- data.frame(
      RBP = rbp_name,
      event_type = event,
      log2_ratio = log2_ratio,
      pval = pval
    )

    all_res[[paste(event, rbp_name, sep="_")]] <- res_tmp
  }
}

res_all <- bind_rows(all_res)
res_all$pval_adj <- p.adjust(res_all$pval, method = "BH")

ggplot(res_all, aes(x = reorder(RBP, log2_ratio), y = log2_ratio)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(c("lightgrey")) +
  geom_text(aes(label = signif(pval_adj,4)), vjust=-0.5) +
  coord_flip() +
  theme_classic() +
  labs(title = "SE: difference in down- and up-regulated regions between positive and negative events by RBP (binomial GLM)",
       y = "log2(odds ratio Positive / Negative)",
       x = "RBP")



# -----------------------------------------------------------------------------
# 05. QKI-SPECIFIC MOTIF ANALYSIS
# -----------------------------------------------------------------------------

event_types <- c("SE", "A3", "A5", "MX", "RI", "AF", "AL")
orientations <- c("pos", "neg")
patterns <- outer(event_types, orientations, paste, sep = "_")

all_files <- list.files("MoSEA_v4/RBPs/QKI", pattern = "\\.csv$", full.names = TRUE)

matched_files <- all_files[sapply(all_files, function(f) {
  any(sapply(patterns, function(p) grepl(p, f)))
})]

df_all_events <- data.frame()

for (f in matched_files) {
  # Read the input file
  df <- read.csv(f, header = TRUE, sep = ",", fileEncoding = "UTF-7")

  # Extract event type and direction from the file name
  df$Event_type <- str_extract(basename(f), paste(event_types, collapse="|"))
  df$Orientation <- str_extract(basename(f), "pos|neg")

  # Clean the coordinate field
  df$coord_clean <- df$sequence.name %>%
    sub("^[^:]*:chr", "", .) %>%
    sub(":[^:]*\\(.*\\)$", ":", .)

  # Add the region type, if available
  df$region_type <- str_extract(df$sequence.name, "[^;()]+(?=\\()")

  # Append results to the combined data frame
  df_all_events <- bind_rows(df_all_events, df)
}


events <- read.csv("PSI_MDA_mechano.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
events$Event_type <- sub(".*ENSG[0-9]+;([^:]+):.*", "\\1", events$Event)
events$coord_clean <- events$Event |>
  sub("^[^;]+;", "", x = _) |>
  sub("^[^:]*:?", "", x = _)

events <- read.csv("PSI_MDA_mechano.csv", header=TRUE, sep=",", dec=".", fileEncoding = "UTF-7")
events$Event_type <- sub(".*ENSG[0-9]+;([^:]+):.*", "\\1", events$Event)
events$coord_clean <- events$Event |>
  sub("^[^;]+;", "", x = _) |>
  sub("^[^:]*:?", "", x = _)
events_other <- subset(events, (final_categorie %in% c("Other")))
events <- subset(events, !(final_categorie %in% c("Other", "NA")))
events <- events %>%
  mutate(motifs = ifelse(coord_clean %in% df_all_events$coord_clean, "Yes", "No"))
