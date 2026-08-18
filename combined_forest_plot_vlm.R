library(gmodels)
library(dplyr)
library(ggplot2)
library(patchwork)

setwd('/net/orion/skardia_lab/clubhouse/research/projects/')

# =============================================================================
# Data loading (paths fixed per submit_enrichment_vlm.R; Enrichment.R's paths
# are stale R:/ and S:/ drive letters that don't resolve on this filesystem)
# =============================================================================

anno4     <- readRDS('LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')
eqtm_list <- read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
cis_list  <- read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_cis.csv')

biomarkers <- c("w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio")
args       <- commandArgs(trailingOnly = TRUE)
biomarker  <- biomarkers[as.integer(args[1])]

results <- readRDS(paste0('LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.', biomarker, '.RDS'))

chisq    <- qchisq(results$p, 1, lower.tail = FALSE)
lambda   <- median(chisq) / qchisq(0.5, 1)
chisq.gc <- chisq / lambda
results$p.gc     <- pchisq(chisq.gc, 1, lower.tail = FALSE)
results$p.gc.adj <- p.adjust(results$p.gc, method = 'fdr')

results2 <- merge(results, anno4, by.x = 'CpG', by.y = 'IlmnID')
results2$top     <- as.integer(results2$p.gc.adj < 0.05)
results2$S_Shelf <- as.integer(grepl('S_Shelf', results2$Relation_to_UCSC_CpG_Island))
results2$S_Shore <- as.integer(grepl('S_Shore', results2$Relation_to_UCSC_CpG_Island))
results2$Island  <- as.integer(grepl('Island',  results2$Relation_to_UCSC_CpG_Island))
results2$N_Shore <- as.integer(grepl('N_Shore', results2$Relation_to_UCSC_CpG_Island))
results2$N_Shelf <- as.integer(grepl('N_Shelf', results2$Relation_to_UCSC_CpG_Island))
results2$OpenSea <- ifelse(results2$Relation_to_UCSC_CpG_Island == '', 1, 0)
results2$PC_intron  <- as.integer(grepl('intron', results2$GENCODEv47_Feature_Type) & grepl('protein_coding', results2$GENCODEv47_Gene_Type))
results2$RNA_intron <- as.integer(grepl('intron', results2$GENCODEv47_Feature_Type) & grepl('lncRNA', results2$GENCODEv47_Gene_Type))
results2$exon1_CDS  <- as.integer(grepl('exon1_CDS', results2$GENCODEv47_Feature_Type_Specific))
results2$CDS        <- as.integer(grepl('CDS', results2$GENCODEv47_Feature_Type) & !results2$exon1_CDS)
results2$RNA_exon   <- as.integer(grepl('RNA_exon', results2$GENCODEv47_Feature_Type))
results2$UTR5       <- as.integer(grepl('exon1_UTR', results2$GENCODEv47_Feature_Type_Specific))
results2$UTR3       <- as.integer(grepl('UTR', results2$GENCODEv47_Feature_Type) & !results2$UTR5)
results2$Promoter   <- ifelse(results2$DB_Element_Type == 'Promoter_2000bp', 1, 0)
results2$Enhancer   <- ifelse(results2$DB_Element_Type == 'Enhancer_5000bp', 1, 0)
results2$eqtm       <- ifelse(results2$Name %in% eqtm_list$cpg, 1,
                        ifelse(results2$EPICv1_Loci != '', 0, NA))
results2$cis        <- ifelse(results2$Name %in% cis_list$CpG, 1,
                        ifelse(results2$EPICv1_Loci != '', 0, NA))

load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/LASI_betas_filtered_928074x2290_beadlt4NA_best_detP_Reps.RData')
mean_meth <- data.frame(CpG = rownames(beta3), mean_beta = rowMeans(beta3, na.rm = TRUE))
results2  <- merge(results2, mean_meth, by = 'CpG')

feature_names <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf",
                   "OpenSea", "PC_intron", "RNA_intron", "CDS", "exon1_CDS",
                   "RNA_exon", "UTR5", "UTR3", "Promoter", "Enhancer",
                   "eqtm", "cis")

feature_labels <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf",
                    "OpenSea", "PC_intron", "RNA_intron", "CDS", "exon1_CDS",
                    "RNA_exon", "5'UTR", "3'UTR", "Promoter", "Enhancer",
                    "eQTM", "eQTM_cis")

header_level       <- "header_row"
feature_order_full <- c(header_level, rev(feature_labels))

# =============================================================================
# Crosstable (Fisher's exact test): top hit ~ location  (from Enrichment.R)
# =============================================================================

run_crosstable <- function(feature_name) {
  ct <- CrossTable(results2$top, results2[[feature_name]], fisher = TRUE)
  list(
    OR          = unname(ct$fisher.ts$estimate),
    lower       = ct$fisher.ts$conf.int[1],
    upper       = ct$fisher.ts$conf.int[2],
    pval        = ct$fisher.ts$p.value,
    prop_top    = ct$prop.row[4],
    prop_bottom = ct$prop.row[3]
  )
}

crosstable_results <- lapply(feature_names, run_crosstable)
names(crosstable_results) <- feature_names

ct_df <- data.frame(
  Feature     = feature_labels,
  OR          = sapply(crosstable_results, `[[`, "OR"),
  OR_lower    = sapply(crosstable_results, `[[`, "lower"),
  OR_upper    = sapply(crosstable_results, `[[`, "upper"),
  prop_top    = sapply(crosstable_results, `[[`, "prop_top"),
  prop_bottom = sapply(crosstable_results, `[[`, "prop_bottom"),
  pval        = sapply(crosstable_results, `[[`, "pval"),
  row.names   = NULL
)
ct_df$OR_fmt          <- round(ct_df$OR, 2)
ct_df$prop_top_fmt    <- round(ct_df$prop_top, 3)
ct_df$prop_bottom_fmt <- round(ct_df$prop_bottom, 3)
ct_df$pval_fmt        <- format(ct_df$pval, digits = 3, scientific = TRUE)
ct_df$Feature         <- factor(ct_df$Feature, levels = feature_order_full)

# =============================================================================
# VLM enrichment: abs(beta_hat) ~ location + mean_beta, weights = 1/SE
# (from submit_enrichment_vlm.R)
# =============================================================================

fit_wlm <- function(feature_name) {
  na_result <- list(beta = NA, se = NA, lower = NA, upper = NA, pval = NA)

  df <- results2[, c("beta", "SE", "mean_beta", feature_name)]
  colnames(df)[4] <- "feature"
  df <- df[!is.na(df$feature), ]
  if (length(unique(df$feature)) < 2) return(na_result)

  fit <- tryCatch(
    lm(abs(beta) ~ feature, data = df, weights = 1 / SE),
    error = function(e) NULL
  )
  if (is.null(fit)) return(na_result)

  ct <- summary(fit)$coefficients
  if (!"feature" %in% rownames(ct)) return(na_result)

  b  <- ct["feature", "Estimate"]
  se <- ct["feature", "Std. Error"]
  pv <- ct["feature", "Pr(>|t|)"]
  list(beta = b, se = se, lower = b - 1.96 * se, upper = b + 1.96 * se, pval = pv)
}

vlm_results <- lapply(feature_names, fit_wlm)
names(vlm_results) <- feature_names

vlm_df <- data.frame(
  Feature   = feature_labels,
  beta      = sapply(vlm_results, `[[`, "beta"),
  lower     = sapply(vlm_results, `[[`, "lower"),
  upper     = sapply(vlm_results, `[[`, "upper"),
  se        = sapply(vlm_results, `[[`, "se"),
  pval      = sapply(vlm_results, `[[`, "pval"),
  row.names = NULL
)
vlm_df$fdr      <- p.adjust(vlm_df$pval, method = "fdr")
vlm_df$beta_fmt <- format(vlm_df$beta, digits = 3, scientific = TRUE)
vlm_df$se_fmt   <- format(vlm_df$se,   digits = 3, scientific = TRUE)
vlm_df$pval_fmt <- format(vlm_df$pval, digits = 3, scientific = TRUE)
vlm_df$fdr_fmt  <- format(vlm_df$fdr,  digits = 3, scientific = TRUE)
vlm_df$Feature  <- factor(vlm_df$Feature, levels = feature_order_full)

# =============================================================================
# Build combined hybrid plot: [crosstable text] | [dual-axis forest] | [vlm text]
# =============================================================================

make_table_panel <- function(df, cols, labels) {
  body <- do.call(rbind, lapply(seq_along(cols), function(i) {
    data.frame(Feature = df$Feature, col = i, label = as.character(df[[cols[i]]]), bold = FALSE)
  }))
  header <- data.frame(Feature = factor(header_level, levels = feature_order_full),
                        col = seq_along(cols), label = labels, bold = TRUE)
  long <- rbind(header, body)
  long$Feature <- factor(long$Feature, levels = feature_order_full)

  ggplot(long, aes(x = col, y = Feature, label = label)) +
    geom_text(aes(fontface = ifelse(bold, "bold", "plain")), hjust = 0, size = 3.2) +
    scale_x_continuous(limits = c(0.5, length(cols) + 1.5), expand = c(0, 0)) +
    scale_y_discrete(limits = feature_order_full, drop = FALSE) +
    theme_void() +
    theme(plot.margin = margin(5, 5, 5, 5))
}

# Linear map anchored so that vlm = 0 lands exactly on OR = 1, so the two
# null-reference lines overlap. Scale factor k is chosen from whichever
# side (above/below the null) needs more room, so both CIs fit on screen.
or_lo <- min(ct_df$OR_lower, na.rm = TRUE)
or_hi <- max(ct_df$OR_upper, na.rm = TRUE)
vlm_lo <- min(vlm_df$lower, na.rm = TRUE)
vlm_hi <- max(vlm_df$upper, na.rm = TRUE)

dev_or_left   <- 1 - or_lo
dev_or_right  <- or_hi - 1
dev_vlm_left  <- 0 - vlm_lo
dev_vlm_right <- vlm_hi - 0

k_left  <- if (dev_vlm_left  > 0) dev_or_left  / dev_vlm_left  else NA
k_right <- if (dev_vlm_right > 0) dev_or_right / dev_vlm_right else NA
k <- min(c(k_left, k_right), na.rm = TRUE)

to_or_scale   <- function(x) 1 + x * k
from_or_scale <- function(x) (x - 1) / k

or_range <- range(c(or_lo, or_hi, to_or_scale(vlm_lo), to_or_scale(vlm_hi)), na.rm = TRUE)
or_pad   <- diff(or_range) * 0.1
or_range <- or_range + c(-or_pad, or_pad)

zero_mapped <- to_or_scale(0)  # == 1, by construction

plot_df <- rbind(
  data.frame(Feature = ct_df$Feature, x = ct_df$OR,
             xmin = ct_df$OR_lower, xmax = ct_df$OR_upper,
             Method = "Crosstable (OR)"),
  data.frame(Feature = vlm_df$Feature, x = to_or_scale(vlm_df$beta),
             xmin = to_or_scale(vlm_df$lower), xmax = to_or_scale(vlm_df$upper),
             Method = "VLM coefficient")
)
plot_df$Feature <- factor(plot_df$Feature, levels = feature_order_full)

p_center <- ggplot(plot_df, aes(y = Feature, color = Method)) +
  geom_vline(xintercept = 1,           color = "#4E79A7", linetype = "dashed") +
  geom_vline(xintercept = zero_mapped, color = "#E15759", linetype = "dashed") +
  geom_errorbarh(aes(xmin = xmin, xmax = xmax), height = 0.3) +
  geom_point(aes(x = x), size = 2) +
  scale_color_manual(values = c("Crosstable (OR)" = "#4E79A7", "VLM coefficient" = "#E15759")) +
  scale_x_continuous(name = "Odds Ratio (Crosstable, Fisher exact)",
                      limits = or_range,
                      sec.axis = sec_axis(transform = ~ from_or_scale(.),
                                           name = "VLM coefficient (abs(beta_hat) ~ location + mean_beta, w=1/SE)")) +
  scale_y_discrete(limits = feature_order_full, drop = FALSE) +
  labs(y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.y      = element_blank(),
        axis.ticks.y     = element_blank(),
        legend.position  = "bottom",
        legend.title     = element_blank())

p_left  <- make_table_panel(ct_df, c("Feature", "OR_fmt", "pval_fmt", "prop_top_fmt", "prop_bottom_fmt"),
                             c("Feature", "OR", "P-value", "Prop top", "Prop bottom"))
p_right <- make_table_panel(vlm_df, c("beta_fmt", "se_fmt", "pval_fmt", "fdr_fmt"),
                             c("Beta", "SE", "P-value", "FDR"))

combined <- (p_left + p_center + p_right) +
  plot_layout(widths = c(2.4, 3, 2.2), guides = "collect") +
  plot_annotation(title = paste0(biomarker, " — Crosstable (top hit ~ location) vs. VLM (abs(beta_hat) ~ location + mean_beta, w=1/SE)"),
                   theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))) &
  theme(legend.position = "bottom")

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/plots/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

ggsave(paste0(outdir, "combined_forest_vlm_", biomarker, ".png"), combined,
       width = 20, height = 10, dpi = 150)

message("Done: ", biomarker)
