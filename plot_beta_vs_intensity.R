library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(hexbin)

load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/LASI_betas_filtered_928074x2290_beadlt4NA_best_detP_Reps.RData')
load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/Meth_signal_noob_928074x2290_beadlt4NA.RData')
load('/net/orion/skardia_lab/clubhouse/research/projects/LASI/Methylation_Nov14_2024/Scott_QC_test/Unmeth_signal_noob_928074x2290_beadlt4NA.RData')

cpgs <- rownames(beta3)[1:6]

beta_sub   <- beta3[cpgs, , drop = FALSE]
meth_sub   <- Methx[cpgs, , drop = FALSE]
unmeth_sub <- Unmethx[cpgs, , drop = FALSE]
intensity  <- meth_sub + unmeth_sub

# reshape to long format
df_beta <- as.data.frame(beta_sub) %>%
  mutate(CpG = rownames(beta_sub)) %>%
  pivot_longer(-CpG, names_to = "sample", values_to = "beta")

df_int <- as.data.frame(intensity) %>%
  mutate(CpG = rownames(intensity)) %>%
  pivot_longer(-CpG, names_to = "sample", values_to = "M_plus_U")

plot_df <- inner_join(df_beta, df_int, by = c("CpG", "sample")) %>%
  filter(!is.na(beta), !is.na(M_plus_U))

# panel order follows original CpG order
plot_df$CpG <- factor(plot_df$CpG, levels = cpgs)

p <- ggplot(plot_df, aes(x = M_plus_U, y = beta)) +
  geom_hex(bins = 40) +
  scale_fill_viridis_c(option = "magma", trans = "log10", name = "Count") +
  facet_wrap(~ CpG, ncol = 3, scales = "free_x") +
  labs(
    title = "Beta vs Total Intensity (M + U) — First 6 CpGs",
    x     = "M + U (Total Intensity)",
    y     = "Beta"
  ) +
  theme_bw(base_size = 11)

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/plots/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

ggsave(paste0(outdir, "beta_vs_intensity_6CpGs.png"), p,
       width = 12, height = 8, dpi = 150)

message("Done.")
