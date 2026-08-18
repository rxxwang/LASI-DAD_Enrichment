library(stringr)
library(dplyr)
library(ggplot2)
library(patchwork)
library(hexbin)

setwd('/net/orion/skardia_lab/clubhouse/research/projects/')

anno4      <- readRDS('LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')
eqtm_list  <- read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
cis_list   <- read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_cis.csv')

load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/LASI_betas_filtered_928074x2290_beadlt4NA_best_detP_Reps.RData')
mean_meth <- data.frame(CpG = rownames(beta3), mean_beta = rowMeans(beta3, na.rm = TRUE))

biomarkers <- c("w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio")
locations  <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf", "OpenSea",
                "PC_intron", "RNA_intron", "exon1_CDS", "CDS", "RNA_exon",
                "UTR5", "UTR3", "Promoter", "Enhancer", "eqtm", "cis")

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/plots/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

for (biomarker in biomarkers) {
  message("Processing biomarker: ", biomarker)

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

  results2 <- merge(results2, mean_meth, by = 'CpG')
  results2$z          <- results2$beta / results2$SE
  results2$z2         <- results2$z^2
  results2$absz       <- abs(results2$z)
  results2$mean_mvalue <- log2(results2$mean_beta / (1 - results2$mean_beta))

  plots_A <- list()
  plots_B <- list()
  plots_C <- list()

  for (loc in locations) {
    message("  Location: ", loc)

    plot_df <- results2 %>%
      mutate(in_location = factor(ifelse(.data[[loc]] == 1, "Yes", "No"), levels = c("Yes", "No")))

    p_A <- ggplot(plot_df, aes(x = in_location, y = SE, fill = in_location)) +
      geom_violin(alpha = 0.6, trim = TRUE) +
      geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.85) +
      scale_fill_manual(values = c("Yes" = "#4E79A7", "No" = "#F28E2B")) +
      labs(title = loc, x = loc, y = "SE") +
      theme_bw(base_size = 11) +
      theme(legend.position = "none")

    p_B <- ggplot(plot_df, aes(x = in_location, y = mean_beta, fill = in_location)) +
      geom_violin(alpha = 0.6, trim = TRUE) +
      geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.85) +
      scale_fill_manual(values = c("Yes" = "#4E79A7", "No" = "#F28E2B")) +
      labs(title = loc, x = loc, y = "Mean Beta") +
      theme_bw(base_size = 11) +
      theme(legend.position = "none")

    p_C <- ggplot(plot_df, aes(x = SE, y = mean_beta)) +
      geom_hex(bins = 60) +
      scale_fill_viridis_c(option = "magma", trans = "log10", name = "Count") +
      facet_wrap(~ in_location, labeller = labeller(in_location = function(x) paste0(loc, ": ", x))) +
      labs(title = loc, x = "SE", y = "Mean Beta") +
      theme_bw(base_size = 11)

    plots_A[[loc]] <- p_A
    plots_B[[loc]] <- p_B
    plots_C[[loc]] <- p_C
  }

  combined_A <- wrap_plots(plots_A, ncol = 6) +
    plot_annotation(title = paste0("SE by Location — ", biomarker),
                    theme = theme(plot.title = element_text(size = 14, face = "bold")))

  combined_B <- wrap_plots(plots_B, ncol = 6) +
    plot_annotation(title = paste0("Mean Beta by Location — ", biomarker),
                    theme = theme(plot.title = element_text(size = 14, face = "bold")))

  combined_C <- wrap_plots(plots_C, ncol = 6) +
    plot_annotation(title = paste0("SE vs Mean Beta by Location — ", biomarker),
                    theme = theme(plot.title = element_text(size = 14, face = "bold")))

  ggsave(paste0(outdir, "violin_SE_",       biomarker, ".png"), combined_A, width = 30, height = 14, dpi = 150)
  ggsave(paste0(outdir, "violin_meth_",     biomarker, ".png"), combined_B, width = 30, height = 14, dpi = 150)
  ggsave(paste0(outdir, "scatter_SE_meth_", biomarker, ".png"), combined_C, width = 30, height = 14, dpi = 150)

  message("  Saved plots for ", biomarker)
}

message("Done.")
