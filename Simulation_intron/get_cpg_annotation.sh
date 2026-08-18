#!/bin/bash
bedtools intersect -a cpgs.bed -b annotation_bed/CDS.bed > cpgs_in_annotation/cpgs_in_CDS.bed
bedtools intersect -a cpgs.bed -b annotation_bed/Enhancer.bed > cpgs_in_annotation/cpgs_in_Enhancer.bed
bedtools intersect -a cpgs.bed -b annotation_bed/exon1_CDS.bed > cpgs_in_annotation/cpgs_in_exon1_CDS.bed
bedtools intersect -a cpgs.bed -b annotation_bed/lncRNA_intron.bed > cpgs_in_annotation/cpgs_in_lncRNA_intron.bed
bedtools intersect -a cpgs.bed -b annotation_bed/Promoter.bed > cpgs_in_annotation/cpgs_in_Promoter.bed
bedtools intersect -a cpgs.bed -b annotation_bed/protein_coding_intron.bed > cpgs_in_annotation/cpgs_in_protein_coding_intron.bed
bedtools intersect -a cpgs.bed -b annotation_bed/RNA_exon.bed > cpgs_in_annotation/cpgs_in_RNA_exon.bed
bedtools intersect -a cpgs.bed -b annotation_bed/UTR3.bed > cpgs_in_annotation/cpgs_in_UTR3.bed
bedtools intersect -a cpgs.bed -b annotation_bed/UTR5.bed > cpgs_in_annotation/cpgs_in_UTR5.bed