library(missMethyl)
library(gmodels)
library(stringr)
# library(forestploter)
# library(forestplot)
library(grid)
library(gridExtra)
library(dplyr)
library(qqman)
# library(bacon)
library(locfdr)
#library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
#library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)

setwd('/net/orion/skardia_lab/clubhouse/research/projects/')


#load('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/Modified_EPICv2_manifest_in_TJ.Peters_BMCgenomics_2024.rda')
#annov1 = as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
#anno = as.data.frame(getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38))
#anno2 = Modified_EPICv2_manifest_in_TJ.Peters_BMCgenomics_2024
#anno2$CpG = row.names(anno3)
#anno3 = read.csv('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/MethylationEPIC v2.0 Files/EPIC-8v2-0_A2.csv', skip = 7)
anno4 = readRDS('LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')

eqtm_list = read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
cis_list = read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_cis.csv')


biomarkers <- c("w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio")
args <- commandArgs(trailingOnly = TRUE)
biomarker <- biomarkers[as.integer(args[1])]


results = readRDS(paste0('LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.', biomarker, '.RDS'))
#results$Name = word(results$CpG, 1, sep='_')

chisq=qchisq(results$p, 1, lower.tail = F)
lambda=median(chisq)/qchisq(0.5,1)

chisq.gc = chisq/lambda
lambda.gc = median(chisq.gc)/qchisq(0.5,1)
results$p.gc = pchisq(chisq.gc, 1, lower.tail=F)
results$p.gc.adj = p.adjust(results$p.gc, method = 'fdr')

# write.csv(results, paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/model2.fillin.nan.', biomarker, '.gc.csv'), row.names = F)





results2 = merge(results, anno4, by.x='CpG', by.y='IlmnID')
#results2$top = as.integer(results2$p.adj < 0.05)
results2$top = as.integer(results2$p.gc.adj < 0.05)
results2$S_Shelf = as.integer(grepl('S_Shelf', results2$Relation_to_UCSC_CpG_Island))
results2$S_Shore = as.integer(grepl('S_Shore', results2$Relation_to_UCSC_CpG_Island))
results2$Island = as.integer(grepl('Island', results2$Relation_to_UCSC_CpG_Island))
results2$N_Shore = as.integer(grepl('N_Shore', results2$Relation_to_UCSC_CpG_Island))
results2$N_Shelf = as.integer(grepl('N_Shelf', results2$Relation_to_UCSC_CpG_Island))
results2$OpenSea = ifelse(results2$Relation_to_UCSC_CpG_Island=='',1, 0)
#abratio2$TSS1500 = as.integer(grepl('TSS1500', abratio2$UCSC_RefGene_Group) | grepl('TSS1500', abratio2$GencodeV41_Group))
#abratio2$TSS200 = as.integer(grepl('TSS200', abratio2$UCSC_RefGene_Group) | grepl('TSS200', abratio2$GencodeV41_Group))
#abratio2$UTR5 = as.integer(grepl('5UTR', abratio2$UCSC_RefGene_Group))
#abratio2$Exon1 = as.integer(grepl("exon_1", abratio2$UCSC_RefGene_Group))
#abratio2$Body = as.integer(grepl('Body', abratio2$UCSC_RefGene_Group))
#abratio2$UTR3 = as.integer(grepl('3UTR', abratio2$UCSC_RefGene_Group))
#abratio2$Intergenic = ifelse(abratio2$UCSC_RefGene_Group=='',1, 0)
results2$PC_intron = as.integer(grepl('intron', results2$GENCODEv47_Feature_Type) & grepl('protein_coding', results2$GENCODEv47_Gene_Type))
results2$RNA_intron = as.integer(grepl('intron', results2$GENCODEv47_Feature_Type) & grepl('lncRNA', results2$GENCODEv47_Gene_Type))
results2$exon1_CDS = as.integer(grepl('exon1_CDS', results2$GENCODEv47_Feature_Type_Specific))
results2$CDS = as.integer(grepl('CDS', results2$GENCODEv47_Feature_Type) & !results2$exon1_CDS)
results2$RNA_exon = as.integer(grepl('RNA_exon', results2$GENCODEv47_Feature_Type))
results2$UTR5 = as.integer(grepl('exon1_UTR', results2$GENCODEv47_Feature_Type_Specific))
results2$UTR3 = as.integer(grepl('UTR', results2$GENCODEv47_Feature_Type) & !results2$UTR5)
results2$Promoter = ifelse(results2$DB_Element_Type=='Promoter_2000bp', 1, 0)
results2$Enhancer = ifelse(results2$DB_Element_Type=='Enhancer_5000bp', 1, 0)
results2$eqtm = ifelse(results2$Name %in% eqtm_list$cpg, 1, 
                ifelse(results2$EPICv1_Loci!='', 0, NA))
results2$cis = ifelse(results2$Name %in% cis_list$CpG, 1, 
               ifelse(results2$EPICv1_Loci!='', 0, NA))

# =============================================================================
# Section 3 — Enrichment Analysis via Logistic Regression
# Model: feature ~ top + mean_beta
# =============================================================================

# Read in mean methylation file and merge into results2
load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/LASI_betas_filtered_928074x2290_beadlt4NA_best_detP_Reps.RData')   # adjust path and function to your file format
mean_meth = data.frame(CpG = rownames(beta3), mean_beta = rowMeans(beta3, na.rm = T))
results2 <- merge(results2, mean_meth, by = 'CpG')          # adjust by column if different
results2$z          <- results2$beta / results2$SE
results2$z2         <- results2$z^2
results2$absz       <- abs(results2$z)
results2$mean_mvalue <- log2(results2$mean_beta / (1 - results2$mean_beta))


# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

fit_lm <- function(outcome, formula_rhs, df, feature_name) {
  na_result <- list(beta = NA, se = NA, lower = NA, upper = NA, pval = NA,
                    mean_out_1 = NA, mean_out_0 = NA)

  fit <- tryCatch(
    lm(as.formula(paste0(outcome, " ~ ", formula_rhs)), data = df),
    error = function(e) {
      message(paste("Model failed for", feature_name, outcome, ":", e$message))
      NULL
    }
  )

  if (is.null(fit)) return(na_result)

  coef_table <- summary(fit)$coefficients

  if (!"feature" %in% rownames(coef_table)) {
    message(paste("'feature' coefficient missing for", feature_name, outcome))
    return(na_result)
  }

  beta  <- coef_table["feature", "Estimate"]
  se    <- coef_table["feature", "Std. Error"]
  pval  <- coef_table["feature", "Pr(>|t|)"]
  lower <- beta - 1.96 * se
  upper <- beta + 1.96 * se

  mean_out_0 <- mean(df[[outcome]][df$feature == 0], na.rm = TRUE)
  mean_out_1 <- mean(df[[outcome]][df$feature == 1], na.rm = TRUE)

  list(beta = beta, se = se, lower = lower, upper = upper, pval = pval,
       mean_out_1 = mean_out_1, mean_out_0 = mean_out_0)
}

run_enrichment <- function(feature_name, results_df) {

  df <- results_df[, c("z2", "absz", "mean_beta", "mean_mvalue", feature_name)]
  colnames(df)[5] <- "feature"
  df <- df[!is.na(df$feature), ]

  if (length(unique(df$feature)) < 2) {
    message(paste("Skipping", feature_name, "- no variation in feature"))
    na <- list(beta = NA, se = NA, lower = NA, upper = NA, pval = NA,
               mean_out_1 = NA, mean_out_0 = NA)
    return(list(z2 = na, absz = na, z2_unadj = na, absz_unadj = na,
                z2_madj = na, absz_madj = na))
  }

  list(
    z2        = fit_lm("z2",   "feature + mean_beta",   df, feature_name),
    absz      = fit_lm("absz", "feature + mean_beta",   df, feature_name),
    z2_unadj  = fit_lm("z2",   "feature",               df, feature_name),
    absz_unadj= fit_lm("absz", "feature",               df, feature_name),
    z2_madj   = fit_lm("z2",   "feature + mean_mvalue", df, feature_name),
    absz_madj = fit_lm("absz", "feature + mean_mvalue", df, feature_name)
  )
}


# -----------------------------------------------------------------------------
# Run for all 17 features
# -----------------------------------------------------------------------------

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
# Assemble forest plot data frames and plot
# -----------------------------------------------------------------------------

library(forestplot)

make_plot_df <- function(results_list, model_key) {
  res <- lapply(results_list, "[[", model_key)
  df <- data.frame(
    mean    = sapply(res, "[[", "beta"),
    lower   = sapply(res, "[[", "lower"),
    upper   = sapply(res, "[[", "upper"),
    Feature = feature_labels,
    beta    = sapply(res, "[[", "beta"),
    se      = sapply(res, "[[", "se"),
    pval    = sapply(res, "[[", "pval"),
    mean_1  = sapply(res, "[[", "mean_out_1"),
    mean_0  = sapply(res, "[[", "mean_out_0"),
    row.names = NULL
  )
  df$fdr      <- p.adjust(df$pval, method = "fdr")
  df$beta_fmt <- round(df$beta, 4)
  df$pval_fmt <- format(df$pval, digits = 3, scientific = TRUE)
  df$fdr_fmt  <- format(df$fdr,  digits = 3, scientific = TRUE)
  df
}

plot_forest <- function(plot_df, title, outfile) {
  png(filename = outfile, width = 1600, height = 1000, bg = "white", pointsize = 24)
  p <- plot_df |>
    forestplot(labeltext = c(Feature, beta_fmt, se, pval_fmt, fdr_fmt),
               title     = title,
               vertices  = TRUE,
               boxsize   = 0.3,
               zero      = 0) |>
    fp_set_style(box  = "royalblue",
                 line = "darkblue") |>
    fp_add_header(Feature   = "Feature",
                  beta_fmt  = "Beta",
                  se        = "SE",
                  pval_fmt  = "P-value",
                  fdr_fmt   = "FDR") |>
    fp_set_zebra_style("#EFEFEF")
  print(p)
  dev.off()
}

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/"

cor_z2   <- round(cor(results2$z2,   results2$mean_beta, use = "complete.obs"), 3)
cor_absz <- round(cor(results2$absz, results2$mean_beta, use = "complete.obs"), 3)

plot_forest(
  make_plot_df(enrichment_results, "z2"),
  title   = paste0(biomarker, " - z2 model  (cor(z2, mean_beta) = ", cor_z2, ")"),
  outfile = paste0(outdir, "forest_z2_betadj_", biomarker, ".png")
)

plot_forest(
  make_plot_df(enrichment_results, "absz"),
  title   = paste0(biomarker, " - abs(z) model  (cor(abs(z), mean_beta) = ", cor_absz, ")"),
  outfile = paste0(outdir, "forest_absz_betadj_", biomarker, ".png")
)

plot_forest(
  make_plot_df(enrichment_results, "z2_unadj"),
  title   = paste0(biomarker, " - z2 model (unadjusted)"),
  outfile = paste0(outdir, "forest_z2_", biomarker, ".png")
)

plot_forest(
  make_plot_df(enrichment_results, "absz_unadj"),
  title   = paste0(biomarker, " - abs(z) model (unadjusted)"),
  outfile = paste0(outdir, "forest_absz_", biomarker, ".png")
)

plot_forest(
  make_plot_df(enrichment_results, "z2_madj"),
  title   = paste0(biomarker, " - z2 model (adj. mean M-value)"),
  outfile = paste0(outdir, "forest_z2_madj_", biomarker, ".png")
)

plot_forest(
  make_plot_df(enrichment_results, "absz_madj"),
  title   = paste0(biomarker, " - abs(z) model (adj. mean M-value)"),
  outfile = paste0(outdir, "forest_absz_madj_", biomarker, ".png")
)
