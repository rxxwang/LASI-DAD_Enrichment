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

anno4     <- readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')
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


setwd("/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/Simulation_intron/")
add_location_flag <- function(results_df, input_key, col_name) {
  cpgs <- read.table(input_key)
  cpgs <- cpgs[, -3]
  names(cpgs) <- c("chr", "pos")
  cpgs$chr <- as.numeric(sub("^chr", "", cpgs$chr))
  cpgs$pos <- as.numeric(cpgs$pos)
  cpgs <- cpgs[!is.na(cpgs$chr) & cpgs$chr %in% 1:22, ]
  dup_keys <- cpgs %>% count(chr, pos) %>% filter(n > 1)
  cpgs_dedup <- cpgs %>% distinct(chr, pos, .keep_all = TRUE)
  cpgs_dedup[[col_name]] <- 1
  out <- left_join(results_df, cpgs_dedup, by = c("chr", "pos"))
  out[[col_name]][is.na(out[[col_name]])] <- 0
  out
}
location_cols <- data.frame(
    file_name = c("CDS", "Enhancer", "exon1_CDS", "lncRNA_intron", "Promoter", "protein_coding_intron", "RNA_exon", "UTR3", "UTR5"),
    column_name = c("CDS", "Enhancer", "exon1_CDS", "RNA_intron", "Promoter", "PC_intron", "RNA_exon", "UTR3", "UTR5"),
    column_name2 = c("CDS2", "Enhancer2", "exon1_CDS2", "RNA_intron2", "Promoter2", "PC_intron2", "RNA_exon2", "UTR32", "UTR52")

)

for (i in 1:nrow(location_cols)) {
  results3 <- add_location_flag(results2, paste0("cpgs_in_annotation/cpgs_in_", location_cols[i,1], ".bed"), location_cols[i,3])
  manifest_col <- results3[[location_cols[i,2]]]
  bed_col      <- results3[[location_cols[i,3]]]
  bed_only      <- sum(bed_col == 1 & manifest_col == 0)
  manifest_only <- sum(bed_col == 0 & manifest_col == 1)
  print(paste0(
    location_cols[i,1],
    " mismatches=", sum(manifest_col != bed_col),
    " (bed_only=", bed_only,
    ", manifest_only=", manifest_only, ")"
  ))
}
