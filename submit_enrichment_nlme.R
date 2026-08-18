library(missMethyl)
library(gmodels)
library(stringr)
library(grid)
library(gridExtra)
library(dplyr)
library(qqman)
library(locfdr)
library(nlme)

setwd('/net/orion/skardia_lab/clubhouse/research/projects/')

anno4     <- readRDS('LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')
eqtm_list <- read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
cis_list  <- read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_cis.csv')

biomarkers <- c("w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio")
args       <- commandArgs(trailingOnly = TRUE)
biomarker  <- biomarkers[as.integer(args[1])]

results <- readRDS(paste0('LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.', biomarker, '.RDS'))

chisq        <- qchisq(results$p, 1, lower.tail = FALSE)
lambda       <- median(chisq) / qchisq(0.5, 1)
chisq.gc     <- chisq / lambda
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

# =============================================================================
# Random-effects (nlme::lme) model:
#   beta_hat_i = a0i + a1i * Feature_i + eps_i
#   a0i ~ N(0, V0), a1i ~ N(0, V1)   (random intercept & slope, one "group" per CpG)
#   eps_i ~ N(0, SE_i^2)            (known sampling variance, fixed via varFixed)
# Equivalent to a bivariate random-effects meta-regression: the marginal
# variance of beta_hat_i is V0 + 2*Cov01*Feature_i + V1*Feature_i^2 + SE_i^2.
# =============================================================================

fit_lme <- function(formula_rhs, df, feature_name) {
  na_result <- list(beta = NA, se = NA, lower = NA, upper = NA, pval = NA,
                    mean_out_1 = NA, mean_out_0 = NA)

  df$SE2 <- df$SE^2
  df$id  <- factor(seq_len(nrow(df)))

  fit <- tryCatch(
    lme(
      fixed   = as.formula(paste0("beta ~ ", formula_rhs)),
      random  = as.formula(paste0("~ ", formula_rhs, " | id")),
      weights = varFixed(~ SE2),
      data    = df,
      method  = "REML",
      control = lmeControl(opt = "optim")
    ),
    error = function(e) {
      message("Model failed for ", feature_name, ": ", e$message); NULL
    }
  )

  if (is.null(fit)) return(na_result)

  ct <- summary(fit)$tTable
  if (!"feature" %in% rownames(ct)) {
    message("'feature' coefficient missing for ", feature_name)
    return(na_result)
  }

  b    <- ct["feature", "Value"]
  se   <- ct["feature", "Std.Error"]
  pval <- ct["feature", "p-value"]

  list(beta = b, se = se,
       lower = b - 1.96 * se, upper = b + 1.96 * se, pval = pval,
       mean_out_1 = mean(df$beta[df$feature == 1], na.rm = TRUE),
       mean_out_0 = mean(df$beta[df$feature == 0], na.rm = TRUE))
}

run_enrichment <- function(feature_name, results_df) {
  df <- results_df[, c("beta", "SE", feature_name)]
  colnames(df)[3] <- "feature"
  df <- df[!is.na(df$feature), ]

  if (length(unique(df$feature)) < 2) {
    message("Skipping ", feature_name, " - no variation in feature")
    return(list(beta = NA, se = NA, lower = NA, upper = NA, pval = NA,
                mean_out_1 = NA, mean_out_0 = NA))
  }

  fit_lme("feature", df, feature_name)
}

feature_names <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf",
                   "OpenSea", "PC_intron", "RNA_intron", "CDS", "exon1_CDS",
                   "RNA_exon", "UTR5", "UTR3", "Promoter", "Enhancer",
                   "eqtm", "cis")

feature_labels <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf",
                    "OpenSea", "PC_intron", "RNA_intron", "CDS", "exon1_CDS",
                    "RNA_exon", "5'UTR", "3'UTR", "Promoter", "Enhancer",
                    "eQTM", "eQTM_cis")

enrichment_results <- lapply(feature_names, run_enrichment, results_df = results2)
names(enrichment_results) <- feature_names

# -----------------------------------------------------------------------------
# Forest plots
# -----------------------------------------------------------------------------

library(forestplot)

make_plot_df <- function(results_list) {
  df  <- data.frame(
    mean    = sapply(results_list, "[[", "beta"),
    lower   = sapply(results_list, "[[", "lower"),
    upper   = sapply(results_list, "[[", "upper"),
    Feature = feature_labels,
    beta    = sapply(results_list, "[[", "beta"),
    se      = sapply(results_list, "[[", "se"),
    pval    = sapply(results_list, "[[", "pval"),
    mean_1  = sapply(results_list, "[[", "mean_out_1"),
    mean_0  = sapply(results_list, "[[", "mean_out_0"),
    row.names = NULL
  )
  df$fdr      <- p.adjust(df$pval, method = "fdr")
  df$beta_fmt <- format(df$beta, digits = 3, scientific = TRUE)
  df$se_fmt   <- format(df$se,   digits = 3, scientific = TRUE)
  df$pval_fmt <- format(df$pval, digits = 3, scientific = TRUE)
  df$fdr_fmt  <- format(df$fdr,  digits = 3, scientific = TRUE)
  df
}

plot_forest <- function(plot_df, title, outfile) {
  # set x-axis limits tightly around the CI range
  xlo <- min(plot_df$lower, na.rm = TRUE)
  xhi <- max(plot_df$upper, na.rm = TRUE)
  pad <- (xhi - xlo) * 0.1
  xlim   <- c(xlo - pad, xhi + pad)
  xticks <- pretty(xlim, n = 6)

  png(filename = outfile, width = 1600, height = 1000, bg = "white", pointsize = 24)
  p <- plot_df |>
    forestplot(labeltext = c(Feature, beta_fmt, se_fmt, pval_fmt, fdr_fmt),
               title     = title,
               vertices  = TRUE,
               boxsize   = 0.3,
               zero      = 0,
               xlim      = xlim,
               xticks    = xticks) |>
    fp_set_style(box = "royalblue", line = "darkblue") |>
    fp_add_header(Feature  = "Feature", beta_fmt = "Beta",
                  se_fmt   = "SE",      pval_fmt = "P-value", fdr_fmt = "FDR") |>
    fp_set_zebra_style("#EFEFEF")
  print(p)
  dev.off()
}

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/"

plot_forest(
  make_plot_df(enrichment_results),
  title   = paste0(biomarker, " - LME: beta_hat ~ location, random intercept+slope by CpG, Var(eps)=SE^2"),
  outfile = paste0(outdir, "forest_lme_unadj_", biomarker, ".png")
)

message("Done: ", biomarker)
