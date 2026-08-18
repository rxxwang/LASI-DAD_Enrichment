library(gmodels)
library(dplyr)
library(ggplot2)
library(ggrepel)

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

# =============================================================================
# Crosstable (Fisher's exact test): top hit ~ location  (from Enrichment.R)
# =============================================================================

run_crosstable <- function(feature_name) {
  ct <- CrossTable(results2$top, results2[[feature_name]], fisher = TRUE)
  list(
    OR   = unname(ct$fisher.ts$estimate),
    pval = ct$fisher.ts$p.value
  )
}

crosstable_results <- lapply(feature_names, run_crosstable)
names(crosstable_results) <- feature_names

ct_df <- data.frame(
  Feature   = feature_labels,
  OR        = sapply(crosstable_results, `[[`, "OR"),
  pval      = sapply(crosstable_results, `[[`, "pval"),
  row.names = NULL
)

# =============================================================================
# VLM enrichment: abs(beta_hat) ~ location + mean_beta, weights = 1/SE
# (from submit_enrichment_vlm.R)
# =============================================================================

fit_wlm <- function(feature_name) {
  na_result <- list(beta = NA, neg_log10_p = NA)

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

  # With ~900k CpGs, |t| can be large enough that the two-sided p-value
  # underflows to exactly 0 in linear scale (summary()$coefficients uses
  # pt() without log.p). That would turn -log10(p) into Inf and drop the
  # point from the plot. Compute -log10(p) directly in log space instead,
  # which stays finite and preserves relative significance across features.
  t_val <- ct["feature", "Estimate"] / ct["feature", "Std. Error"]
  log_p <- log(2) + pt(-abs(t_val), fit$df.residual, lower.tail = TRUE, log.p = TRUE)

  list(beta = ct["feature", "Estimate"], neg_log10_p = -log_p / log(10))
}

vlm_results <- lapply(feature_names, fit_wlm)
names(vlm_results) <- feature_names

vlm_df <- data.frame(
  Feature     = feature_labels,
  beta        = sapply(vlm_results, `[[`, "beta"),
  neg_log10_p = sapply(vlm_results, `[[`, "neg_log10_p"),
  row.names   = NULL
)

# =============================================================================
# Build scatterplot: one point per feature
#   x = sign(log(OR)) * -log10(p)   [crosstable]
#   y = sign(beta)     * -log10(p)  [vlm]
# =============================================================================

scatter_df <- merge(ct_df, vlm_df, by = "Feature")
scatter_df$x <- sign(log(scatter_df$OR)) * -log10(scatter_df$pval)
scatter_df$y <- sign(scatter_df$beta)    * scatter_df$neg_log10_p
scatter_df <- scatter_df[is.finite(scatter_df$x) & is.finite(scatter_df$y), ]

scatter_df$Concordant <- ifelse(sign(scatter_df$x) == sign(scatter_df$y),
                                 "Concordant", "Discordant")

# Cap each axis at its 90th percentile of |value| so that one extreme point
# (e.g. a feature with near-zero VLM p-value) doesn't stretch the axis and
# compress every other point toward the center. Capped points are clipped to
# the boundary, drawn as triangles, and their true values are listed in the
# caption so no information is lost.
cap_pct <- 0.90
x_cap <- quantile(abs(scatter_df$x), cap_pct, na.rm = TRUE)
y_cap <- quantile(abs(scatter_df$y), cap_pct, na.rm = TRUE)

scatter_df$off_scale <- abs(scatter_df$x) > x_cap | abs(scatter_df$y) > y_cap
scatter_df$x_plot <- sign(scatter_df$x) * pmin(abs(scatter_df$x), x_cap)
scatter_df$y_plot <- sign(scatter_df$y) * pmin(abs(scatter_df$y), y_cap)

xlim_val <- x_cap * 1.15
ylim_val <- y_cap * 1.15

off_scale_df <- scatter_df[scatter_df$off_scale, ]
caption_txt <- if (nrow(off_scale_df) > 0) {
  paste0("Triangles are capped at the ", cap_pct * 100,
         "th percentile per axis. True values: ",
         paste0(off_scale_df$Feature, " (x=", round(off_scale_df$x, 1),
                ", y=", round(off_scale_df$y, 1), ")", collapse = "; "))
} else {
  NULL
}

p <- ggplot(scatter_df, aes(x = x_plot, y = y_plot, color = Concordant)) +
  geom_hline(yintercept = 0, color = "grey60", linetype = "dashed") +
  geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
  geom_point(aes(shape = off_scale), size = 2.5, show.legend = c(shape = FALSE, color = TRUE)) +
  geom_text_repel(aes(label = Feature), size = 3.2, show.legend = FALSE,
                   max.overlaps = Inf) +
  scale_color_manual(values = c("Concordant" = "#4E79A7", "Discordant" = "#E15759")) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17)) +
  coord_cartesian(xlim = c(-xlim_val, xlim_val), ylim = c(-ylim_val, ylim_val)) +
  labs(x = "Crosstable: sign(log OR) x -log10(p)",
       y = "VLM: sign(beta) x -log10(p)",
       color = NULL,
       caption = caption_txt,
       title = paste0(biomarker, " — Crosstable vs. VLM enrichment (per-feature)")) +
  theme_bw(base_size = 11) +
  theme(plot.title    = element_text(size = 13, face = "bold", hjust = 0.5),
        plot.caption  = element_text(size = 7, hjust = 0, color = "grey40"),
        legend.position = "bottom")

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/plots/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

ggsave(paste0(outdir, "scatter_vlm_", biomarker, ".png"), p,
       width = 8, height = 7, dpi = 150)

message("Done: ", biomarker)
