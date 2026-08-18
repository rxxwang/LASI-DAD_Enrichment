
library(missMethyl)
library(gmodels)
library(stringr)
library(forestploter)
library(forestplot)
library(grid)
library(gridExtra)
library(dplyr)
library(qqman)
library(bacon)
library(locfdr)
#library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
#library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)

setwd('R:/LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/')


#load('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/Modified_EPICv2_manifest_in_TJ.Peters_BMCgenomics_2024.rda')
#annov1 = as.data.frame(getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))
#anno = as.data.frame(getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38))
#anno2 = Modified_EPICv2_manifest_in_TJ.Peters_BMCgenomics_2024
#anno2$CpG = row.names(anno3)
#anno3 = read.csv('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/MethylationEPIC v2.0 Files/EPIC-8v2-0_A2.csv', skip = 7)
anno4 = readRDS('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')

eqtm_list = read.csv('S:/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
cis_list = read.csv('S:/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_cis.csv')


#select biomarker here, then run rest of code
biomarker = 'w1totaltau_final'


results = readRDS(paste0('model2.fillin.nan.', biomarker, '.RDS'))
#results$Name = word(results$CpG, 1, sep='_')

chisq=qchisq(results$p, 1, lower.tail = F)
lambda=median(chisq)/qchisq(0.5,1)

chisq.gc = chisq/lambda
lambda.gc = median(chisq.gc)/qchisq(0.5,1)
results$p.gc = pchisq(chisq.gc, 1, lower.tail=F)
results$p.gc.adj = p.adjust(results$p.gc, method = 'fdr')

write.csv(results, paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/model2.fillin.nan.', biomarker, '.gc.csv'), row.names = F)


set.seed(2736459)
z.bacon = bacon(results$beta/results$SE)
P.bacon = pval(z.bacon)

chisq2=qchisq(1-P.bacon,1)
lambda.bacon=median(chisq2)/qchisq(0.5,1)



#locfdr = locfdr(results$beta/results$SE, df=12, mlests = c(0.216677204127894, 0.978074243707193), plot=1)
#results$locfdr = locfdr$fdr




png(filename = paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/', biomarker, '_EWAS_QQ.png'), width = 800, height = 1200,bg = "white",pointsize=24)
par(mfrow = c(2, 1), mar = c(5, 4.5, 4, 2))
qq(results$p, main=paste0('QQ Plot of ', biomarker, ' EWAS\nLambda=', format(lambda, digits=5)))
qq(P.bacon, main=paste0('Bacon adjusted QQ Plot of ', biomarker, ' EWAS\nLambda=', format(lambda.bacon, digits=5)))
dev.off()
par(mfrow = c(1, 1))

png(filename = paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/', biomarker, '_EWAS_QQ_gc.png'), width = 800, height = 1200,bg = "white",pointsize=24)
par(mfrow = c(2, 1), mar = c(5, 4.5, 4, 2))
qq(results$p, main=paste0('QQ Plot of ', biomarker, ' EWAS\nLambda=', format(lambda, digits=5)))
qq(results$p.gc, main=paste0('Adjusted for Genomic Control\nLambda=', lambda.gc))
dev.off()
par(mfrow = c(1, 1))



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


S_Shelf = CrossTable(results2$top, results2$S_Shelf, fisher = T)
S_Shore = CrossTable(results2$top, results2$S_Shore, fisher = T)
Island = CrossTable(results2$top, results2$Island, fisher = T)
N_Shore = CrossTable(results2$top, results2$N_Shore, fisher = T)
N_Shelf = CrossTable(results2$top, results2$N_Shelf, fisher = T)
OpenSea = CrossTable(results2$top, results2$OpenSea, fisher = T)
PC_intron = CrossTable(results2$top, results2$PC_intron, fisher = T)
RNA_intron = CrossTable(results2$top, results2$RNA_intron, fisher = T)
CDS = CrossTable(results2$top, results2$CDS, fisher = T)
exon1_CDS = CrossTable(results2$top, results2$exon1_CDS, fisher = T)
RNA_exon = CrossTable(results2$top, results2$RNA_exon, fisher = T)
UTR5 = CrossTable(results2$top, results2$UTR5, fisher = T)
UTR3 = CrossTable(results2$top, results2$UTR3, fisher = T)
Promoter = CrossTable(results2$top, results2$Promoter, fisher = T)
Enhancer = CrossTable(results2$top, results2$Enhancer, fisher = T)
eqtm = CrossTable(results2$top, results2$eqtm, fisher = T)
cis = CrossTable(results2$top, results2$cis, fisher = T)

#phyper(q=800, m=53926, n=848575, k=13209, lower.tail=F)




plot1 = data.frame(mean = c(S_Shelf$fisher.ts$estimate, 
                            S_Shore$fisher.ts$estimate, 
                            Island$fisher.ts$estimate,
                            N_Shore$fisher.ts$estimate,
                            N_Shelf$fisher.ts$estimate,
                            OpenSea$fisher.ts$estimate,
                            PC_intron$fisher.ts$estimate,
                            RNA_intron$fisher.ts$estimate,
                            CDS$fisher.ts$estimate,
                            exon1_CDS$fisher.ts$estimate,
                            RNA_exon$fisher.ts$estimate,
                            UTR5$fisher.ts$estimate,
                            UTR3$fisher.ts$estimate,
                            Promoter$fisher.ts$estimate,
                            Enhancer$fisher.ts$estimate,
                            eqtm$fisher.ts$estimate,
                            cis$fisher.ts$estimate),
                   lower = c(S_Shelf$fisher.ts$conf.int[1], 
                             S_Shore$fisher.ts$conf.int[1], 
                             Island$fisher.ts$conf.int[1],
                             N_Shore$fisher.ts$conf.int[1],
                             N_Shelf$fisher.ts$conf.int[1],
                             OpenSea$fisher.ts$conf.int[1],
                             PC_intron$fisher.ts$conf.int[1],
                             RNA_intron$fisher.ts$conf.int[1],
                             CDS$fisher.ts$conf.int[1],
                             exon1_CDS$fisher.ts$conf.int[1],
                             RNA_exon$fisher.ts$conf.int[1],
                             UTR5$fisher.ts$conf.int[1],
                             UTR3$fisher.ts$conf.int[1],
                             Promoter$fisher.ts$conf.int[1],
                             Enhancer$fisher.ts$conf.int[1], 
                             eqtm$fisher.ts$conf.int[1],
                             cis$fisher.ts$conf.int[1]),
                   upper = c(S_Shelf$fisher.ts$conf.int[2], 
                             S_Shore$fisher.ts$conf.int[2], 
                             Island$fisher.ts$conf.int[2],
                             N_Shore$fisher.ts$conf.int[2],
                             N_Shelf$fisher.ts$conf.int[2],
                             OpenSea$fisher.ts$conf.int[2],
                             PC_intron$fisher.ts$conf.int[2],
                             RNA_intron$fisher.ts$conf.int[2],
                             CDS$fisher.ts$conf.int[2],
                             exon1_CDS$fisher.ts$conf.int[2],
                             RNA_exon$fisher.ts$conf.int[2],
                             UTR5$fisher.ts$conf.int[2],
                             UTR3$fisher.ts$conf.int[2],
                             Promoter$fisher.ts$conf.int[2],
                             Enhancer$fisher.ts$conf.int[2],
                             eqtm$fisher.ts$conf.int[2],
                             cis$fisher.ts$conf.int[2]),
                   Feature = c('S_Shelf', 
                               'S_Shore',
                               'Island',
                               'N_Shore',
                               'N_Shelf',
                               'OpenSea',
                               'PC_intron',
                               'RNA_intron',
                               'CDS',
                               'exon1_CDS',
                               'RNA_exon',
                               "5'UTR",
                               "3'UTR",
                               'Promoter',
                               'Enhancer',
                               'eQTM',
                               'eQTM_cis'), 
                   Prop_top = c(S_Shelf$prop.row[4], 
                                S_Shore$prop.row[4], 
                                Island$prop.row[4],
                                N_Shore$prop.row[4],
                                N_Shelf$prop.row[4],
                                OpenSea$prop.row[4],
                                PC_intron$prop.row[4],
                                RNA_intron$prop.row[4],
                                CDS$prop.row[4],
                                exon1_CDS$prop.row[4],
                                RNA_exon$prop.row[4],
                                UTR5$prop.row[4],
                                UTR3$prop.row[4],
                                Promoter$prop.row[4],
                                Enhancer$prop.row[4],
                                eqtm$prop.row[4],
                                cis$prop.row[4]), 
                   Prop_bottom = c(S_Shelf$prop.row[3], 
                                   S_Shore$prop.row[3], 
                                   Island$prop.row[3],
                                   N_Shore$prop.row[3],
                                   N_Shelf$prop.row[3],
                                   OpenSea$prop.row[3],
                                   PC_intron$prop.row[3],
                                   RNA_intron$prop.row[3],
                                   CDS$prop.row[3],
                                   exon1_CDS$prop.row[3],
                                   RNA_exon$prop.row[3],
                                   UTR5$prop.row[3],
                                   UTR3$prop.row[3],
                                   Promoter$prop.row[3],
                                   Enhancer$prop.row[3],
                                   eqtm$prop.row[3],
                                   cis$prop.row[3]),
                   pval = c(S_Shelf$fisher.ts$p.value, 
                            S_Shore$fisher.ts$p.value, 
                            Island$fisher.ts$p.value,
                            N_Shore$fisher.ts$p.value,
                            N_Shelf$fisher.ts$p.value,
                            OpenSea$fisher.ts$p.value,
                            PC_intron$fisher.ts$p.value,
                            RNA_intron$fisher.ts$p.value,
                            CDS$fisher.ts$p.value,
                            exon1_CDS$fisher.ts$p.value,
                            RNA_exon$fisher.ts$p.value,
                            UTR5$fisher.ts$p.value,
                            UTR3$fisher.ts$p.value,
                            Promoter$fisher.ts$p.value,
                            Enhancer$fisher.ts$p.value,
                            eqtm$fisher.ts$p.value,
                            cis$fisher.ts$p.value))
plot1$Prop_top = round(plot1$Prop_top,3)
plot1$Prop_bottom = round(plot1$Prop_bottom,3)
plot1$pval = format(plot1$pval, digits=3, scientific=T)
plot1$OR = round(plot1$mean, 2)


png(filename = paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/features_plot_', biomarker, '_gc.png'), width = 1500, height = 1000,bg = "white",pointsize=24)
plot1 |>
  forestplot(labeltext = c(Feature, OR, pval, Prop_top, Prop_bottom),
             #clip = c(0.1, 2.5),
             vertices = T,
             boxsize = .3,
             zero = 1) |>
  fp_set_style(box = "royalblue",
               line = "darkblue") |>
  fp_add_header(Feature = 'Feature',
                OR = 'OR',
                pval = 'pval',
                Prop_top = 'prop_top',
                Prop_bottom = 'prop_bottom') |>
  fp_set_zebra_style("#EFEFEF")
dev.off()












#results2.tophits = subset(results2, p.adj < 0.05)
results2.tophits = subset(results2, p.gc.adj < 0.05)


go = gometh(results2.tophits$CpG, results2$CpG, collection='GO', array.type = 'EPIC_V2')
go = go[order(go$P.DE),]
gotop = subset(go, FDR<.05)

write.csv(go, paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/go_terms_', biomarker, '_gc.csv'))


kegg = gometh(results2.tophits$CpG, results2$CpG, collection='KEGG', array.type = 'EPIC_V2')
kegg = kegg[order(kegg$P.DE),]
keggtop = subset(kegg, FDR<.05)

write.csv(kegg, paste0('R:/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/kegg_terms_', biomarker, '_gc.csv'))












###sig table
eqtm = read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
colnames(eqtm)[2] = 'eqtm_gene'

abeta = readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.abeta_ratio.RDS')
abeta = subset(abeta, p.adj<.05)
abeta = merge(abeta[,-c(7:9)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
abeta$eqtm = ifelse(abeta$Name %in% eqtm$cpg, 1, 0)
abeta = abeta[order(abeta$p.adj),]

abetagc = read.csv('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/model2.fillin.nan.abeta_ratio.gc.csv')
abetagc = subset(abetagc, p.gc.adj<.05)
abetagc = merge(abetagc[,-c(7:9,11)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
abetagc$eqtm = ifelse(abetagc$Name %in% eqtm$cpg, 1, 0)
abetagc = abetagc[order(abetagc$p.gc.adj),]

gfap = readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.w1gfap_final.RDS')
gfap = subset(gfap, p.adj<.05)
gfap = merge(gfap[,-c(7:9)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
gfap$eqtm = ifelse(gfap$Name %in% eqtm$cpg, 1, 0)
gfap = gfap[order(gfap$p.adj),]

nfl = readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.w1nfl_final.RDS')
nfl = subset(nfl, p.adj<.05)
nfl = merge(nfl[,-c(7:9)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
nfl$eqtm = ifelse(nfl$Name %in% eqtm$cpg, 1, 0)
nfl = nfl[order(nfl$p.adj),]

nflgc = read.csv('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/model2.fillin.nan.w1nfl_final.gc.csv')
nflgc = subset(nflgc, p.gc.adj<.05)
nflgc = merge(nflgc[,-c(7:9,11)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
nflgc$eqtm = ifelse(nflgc$Name %in% eqtm$cpg, 1, 0)
nflgc = nflgc[order(nflgc$p.gc.adj),]

ptau = readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.w1ptau_final.RDS')
ptau = subset(ptau, p.adj<.05)
ptau = merge(ptau[,-c(7:9)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
ptau$eqtm = ifelse(ptau$Name %in% eqtm$cpg, 1, 0)
ptau = ptau[order(ptau$p.adj),]

totaltau = readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20250822_EWAS4/results4_fillin_nan/model2.fillin.nan.w1totaltau_final.RDS')
totaltau = subset(totaltau, p.adj<.05)
totaltau = merge(totaltau[,-c(7:9)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
totaltau$eqtm = ifelse(totaltau$Name %in% eqtm$cpg, 1, 0)
totaltau = totaltau[order(totaltau$p.adj),]

totaltaugc = read.csv('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/model2.fillin.nan.w1totaltau_final.gc.csv')
totaltaugc = subset(totaltaugc, p.gc.adj<.05)
totaltaugc = merge(totaltaugc[,-c(7:9,11)], anno4[,c(1,2,25,39,44,46,49:51,59)], by.x='CpG', by.y='IlmnID')
totaltaugc$eqtm = ifelse(totaltaugc$Name %in% eqtm$cpg, 1, 0)
totaltaugc = totaltaugc[order(totaltaugc$p.gc.adj),]


library(openxlsx)
dataset_list <- list("abeta_ratio" = abeta, 
                     "abeta_ratio_gc" = abetagc,
                     "gfap" = gfap,
                     "nfl" = nfl,
                     "nfl_gc" = nflgc,
                     "ptau" = ptau,
                     "totaltau" = totaltau,
                     "totaltau_gc" = totaltaugc)
write.xlsx(dataset_list, file = "/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/sig_results_all.xlsx")


##gc overlap
overlap1 = merge(abetagc, gfap[c(1,4:7)], by='CpG') #6
colnames(overlap1)[4:9] = c('beta.abeta_ratio', 'SE.abeta_ratio', 'p.abeta_ratio', 'p.adj.abeta_ratio', 'p.gc.abeta_ratio', 'p.gc.adj.abeta_ratio')
colnames(overlap1)[20:23] = c('beta.gfap', 'SE.gfap', 'p.gfap', 'p.adj.gfap')

overlap2 = merge(abetagc, nflgc[c(1,4:9)], by='CpG') #2
colnames(overlap2)[4:9] = c('beta.abeta_ratio', 'SE.abeta_ratio', 'p.abeta_ratio', 'p.adj.abeta_ratio', 'p.gc.abeta_ratio', 'p.gc.adj.abeta_ratio')
colnames(overlap2)[20:25] = c('beta.nfl', 'SE.nfl', 'p.nfl', 'p.adj.nfl', 'p.gc.nfl', 'p.gc.adj.nfl')

overlap3 = merge(abetagc, ptau[c(1,4:7)], by='CpG') #1
colnames(overlap3)[4:9] = c('beta.abeta_ratio', 'SE.abeta_ratio', 'p.abeta_ratio', 'p.adj.abeta_ratio', 'p.gc.abeta_ratio', 'p.gc.adj.abeta_ratio')
colnames(overlap3)[20:23] = c('beta.ptau', 'SE.ptau', 'p.ptau', 'p.adj.ptau')

overlap4 = merge(abetagc, totaltaugc[c(1,4:9)], by='CpG') #3
colnames(overlap4)[4:9] = c('beta.abeta_ratio', 'SE.abeta_ratio', 'p.abeta_ratio', 'p.adj.abeta_ratio', 'p.gc.abeta_ratio', 'p.gc.adj.abeta_ratio')
colnames(overlap4)[20:25] = c('beta.totaltau', 'SE.totaltau', 'p.totaltau', 'p.adj.totaltau', 'p.gc.totaltau', 'p.gc.adj.totaltau')

overlap5 = merge(gfap, nflgc[c(1,4:9)], by='CpG') #31
colnames(overlap5)[4:7] = c('beta.gfap', 'SE.gfap', 'p.gfap', 'p.adj.gfap')
colnames(overlap5)[18:23] = c('beta.nfl', 'SE.nfl', 'p.nfl', 'p.adj.nfl', 'p.gc.nfl', 'p.gc.adj.nfl')

overlap6 = merge(gfap, ptau[c(1,4:7)], by='CpG') #1
colnames(overlap6)[4:7] = c('beta.gfap', 'SE.gfap', 'p.gfap', 'p.adj.gfap')
colnames(overlap6)[18:21] = c('beta.ptau', 'SE.ptau', 'p.ptau', 'p.adj.ptau')

overlap7 = merge(gfap, totaltaugc[c(1,4:9)], by='CpG') #7
colnames(overlap7)[4:7] = c('beta.gfap', 'SE.gfap', 'p.gfap', 'p.adj.gfap')
colnames(overlap7)[18:23] = c('beta.totaltau', 'SE.totaltau', 'p.totaltau', 'p.adj.totaltau', 'p.gc.totaltau', 'p.gc.adj.totaltau')

overlap8 = merge(nflgc, ptau[c(1,4:7)], by='CpG') #1
colnames(overlap8)[4:9] = c('beta.nfl', 'SE.nfl', 'p.nfl', 'p.adj.nfl', 'p.gc.nfl', 'p.gc.adj.nfl')
colnames(overlap8)[20:23] = c('beta.ptau', 'SE.ptau', 'p.ptau', 'p.adj.ptau')

overlap9 = merge(nflgc, totaltaugc[c(1,4:9)], by='CpG') #0
overlap10 = merge(ptau, totaltaugc[c(1,4:9)], by='CpG') #0
overlap11 = merge(overlap1, nflgc[c(1,4:9)], by='CpG') #0

overlap12 = merge(overlap1, ptau[c(1,4:7)], by='CpG') #1
colnames(overlap12)[24:27] = c('beta.ptau', 'SE.ptau', 'p.ptau', 'p.adj.ptau')

overlap13 = merge(overlap1, totaltaugc[c(1,4:9)], by='CpG') #1
colnames(overlap13)[24:29] = c('beta.totaltau', 'SE.totaltau', 'p.totaltau', 'p.adj.totaltau', 'p.gc.totaltau', 'p.gc.adj.totaltau')

overlap14 = merge(overlap2, ptau[c(1,4:7)], by='CpG') #0
overlap15 = merge(overlap2, totaltaugc[c(1,4:9)], by='CpG') #0
overlap16 = merge(overlap3, totaltaugc[c(1,4:9)], by='CpG') #0
overlap17 = merge(overlap5, ptau[c(1,4:7)], by='CpG') #0
overlap18 = merge(overlap5, totaltaugc[c(1,4:9)], by='CpG') #0
overlap19 = merge(overlap6, totaltaugc[c(1,4:9)], by='CpG') #0
overlap20 = merge(overlap8, totaltaugc[c(1,4:9)], by='CpG') #0

overlap_list <- list("abeta_ratio_gc gfap" = overlap1, 
                     "abeta_ratio_gc nfl_gc" = overlap2,
                     "abeta_ratio_gc ptau" = overlap3,
                     "abeta_ratio_gc totaltau_gc" = overlap4,
                     "gfap nfl_gc" = overlap5,
                     "gfap ptau" = overlap6,
                     "gfap totaltau_gc" = overlap7,
                     "nfl_gc ptau" = overlap8,
                     "abeta_ratio_gc gfap ptau" = overlap12,
                     "abeta_ratio_gc gfap totaltau_gc" = overlap13)
write.xlsx(overlap_list, file = "/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/overlap_cpg_gc.xlsx")







#mean methylation for features
load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/LASI_betas_filtered_928074x2290_beadlt4NA_best_detP_Reps.RData')
load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/LASI_phenos_2290_nodups.RData')
anno4 = readRDS('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/EPICv2_reannotated_manifest_v1.0.rds')

eqtm_list = read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_all.csv')
cis_list = read.csv('/net/orion/skardia_lab/treehouse/science/projects/Health_Retirement_Study/Epigenetics/Stress/data/eqtm/eqtm_cis.csv')

wave1 = subset(phenos, wave=='wave1')
beta3w1 = beta3[,wave1$Sentrix_Barcode_SampleSection]

meanmeth = data.frame(IlmnID = rownames(beta3w1), meanmeth = rowMeans(beta3w1, na.rm=T), varmeth = apply(beta3w1, 1, var))

annomean = merge(anno4, meanmeth, by='IlmnID')


annomean$S_Shelf = as.integer(grepl('S_Shelf', annomean$Relation_to_UCSC_CpG_Island))
annomean$S_Shore = as.integer(grepl('S_Shore', annomean$Relation_to_UCSC_CpG_Island))
annomean$Island = as.integer(grepl('Island', annomean$Relation_to_UCSC_CpG_Island))
annomean$N_Shore = as.integer(grepl('N_Shore', annomean$Relation_to_UCSC_CpG_Island))
annomean$N_Shelf = as.integer(grepl('N_Shelf', annomean$Relation_to_UCSC_CpG_Island))
annomean$OpenSea = ifelse(annomean$Relation_to_UCSC_CpG_Island=='',1, 0)
annomean$PC_intron = as.integer(grepl('intron', annomean$GENCODEv47_Feature_Type) & grepl('protein_coding', annomean$GENCODEv47_Gene_Type))
annomean$RNA_intron = as.integer(grepl('intron', annomean$GENCODEv47_Feature_Type) & grepl('lncRNA', annomean$GENCODEv47_Gene_Type))
annomean$exon1_CDS = as.integer(grepl('exon1_CDS', annomean$GENCODEv47_Feature_Type_Specific))
annomean$CDS = as.integer(grepl('CDS', annomean$GENCODEv47_Feature_Type) & !annomean$exon1_CDS)
annomean$RNA_exon = as.integer(grepl('RNA_exon', annomean$GENCODEv47_Feature_Type))
annomean$UTR5 = as.integer(grepl('exon1_UTR', annomean$GENCODEv47_Feature_Type_Specific))
annomean$UTR3 = as.integer(grepl('UTR', annomean$GENCODEv47_Feature_Type) & !annomean$UTR5)
annomean$Promoter = ifelse(annomean$DB_Element_Type=='Promoter_2000bp', 1, 0)
annomean$Enhancer = ifelse(annomean$DB_Element_Type=='Enhancer_5000bp', 1, 0)
annomean$eqtm = ifelse(annomean$Name %in% eqtm_list$cpg, 1, 
                       ifelse(annomean$EPICv1_Loci!='', 0, NA))
annomean$cis = ifelse(annomean$Name %in% cis_list$CpG, 1, 
                      ifelse(annomean$EPICv1_Loci!='', 0, NA))



features = c('S_Shelf','S_Shore','Island','N_Shore','N_Shelf','OpenSea','PC_intron','exon1_CDS','CDS','RNA_exon','UTR5','UTR3','Promoter','Enhancer','eqtm','cis')


meantable = matrix(NA, 16, 7)

for (i in 1:16){
  ttest = t.test(annomean$meanmeth ~ annomean[,features[i]])
  ttest2 = t.test(annomean$varmeth ~ annomean[,features[i]])
  wiltest = wilcox.test(annomean$meanmeth ~ annomean[,features[i]])
  wiltest2 = wilcox.test(annomean$varmeth ~ annomean[,features[i]])
  meantable[i,1] = features[i]
  meantable[i,2:3] = ttest$estimate
  meantable[i,4] = wiltest$p.value
  meantable[i,5:6] = ttest2$estimate
  meantable[i,7] = wiltest2$p.value
}
  
  
colnames(meantable) = c('Feature', 'Mean Methylation 0', 'Mean Methylation 1', 'Wiltest p', 'Mean Methlation Var 0', 'Mean Methylation Var 1', 'Wiltest p')  
  
write.csv(meantable, '/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/EWAS_test/Ruixuan/Feature_meanMeth.csv', row.names = F)






  