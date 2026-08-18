#!/bin/bash
#SBATCH --job-name=combined_forest
#SBATCH --partition=main
#SBATCH --time=120:00:00
#SBATCH --mail-user=rxxwang@umich.edu
#SBATCH --mail-type=end,fail
#SBATCH --nodes=1
#SBATCH --mem=15g
#SBATCH --array=1-5
#SBATCH --output=/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/slurm_output/%x_%A_%a.out

module load R/4.6.0

Rscript --vanilla /net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/combined_scatter_plot_reml.R $SLURM_ARRAY_TASK_ID