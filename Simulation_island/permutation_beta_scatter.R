library(dplyr)
library(ggplot2)
library(ggrepel)

# Scatterplot: original (analytic, single REML fit on the real unshuffled
# locations) significance vs. permutation-test significance, per (biomarker,
# location). Mirrors combined_scatter_plot_reml.R's design exactly:
#   x = sign(beta_obs) * -log10(p)   [analytic REML LRT, H0: V0 = V1]
#   y = sign(beta_obs) * -log10(p)   [permutation test, 1000 shuffles]
# Both axes use the sign of the same beta_obs (V1 - V0) since the two methods
# test the same observed effect and only differ in how the p-value (and CI)
# is derived -- so every point is concordant by construction and no color
# coding is used.

locations <- c("Island", "N_Shore", "N_Shelf", "S_Shore", "S_Shelf", "OpenSea")

sim_dir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/Simulation_island/"
obs_dir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/reml_results/"
outdir  <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/plots/"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

summary_df <- readRDS(paste0(sim_dir, "permutation_test_summary.RDS"))

obs_df <- do.call(rbind, lapply(unique(summary_df$biomarker), function(bm) {
  obs <- readRDS(paste0(obs_dir, "reml_results_", bm, ".RDS"))
  obs <- obs[obs$Feature %in% locations, c("Feature", "neg_log10_p_V0eqV1")]
  obs$biomarker <- bm
  names(obs)[names(obs) == "Feature"] <- "location"
  obs
}))

full_df <- merge(summary_df, obs_df, by = c("biomarker", "location"))
full_df$x <- sign(full_df$beta_obs) * full_df$neg_log10_p_V0eqV1
full_df$y <- sign(full_df$beta_obs) * -log10(full_df$p_perm)

make_scatter <- function(df, title, outfile, label_all = TRUE) {
  # Cap each axis at its 90th percentile of |value| so one extreme point
  # (abeta_ratio's Island) doesn't compress every other point toward the
  # center. Capped points are clipped to the boundary, drawn as triangles,
  # and their true values are listed in the caption so no information is lost.
  cap_pct <- 0.90
  x_cap <- max(quantile(abs(df$x), cap_pct, na.rm = TRUE), 1e-12)
  y_cap <- max(quantile(abs(df$y), cap_pct, na.rm = TRUE), 1e-12)

  df$off_scale <- abs(df$x) > x_cap | abs(df$y) > y_cap
  df$x_plot <- sign(df$x) * pmin(abs(df$x), x_cap)
  df$y_plot <- sign(df$y) * pmin(abs(df$y), y_cap)

  xlim_val <- x_cap * 1.15
  ylim_val <- y_cap * 1.15

  off_scale_df <- df[df$off_scale, ]
  caption_txt <- if (nrow(off_scale_df) > 0) {
    full <- paste0("Triangles are capped at the ", cap_pct * 100,
           "th percentile per axis. True values: ",
           paste0(off_scale_df$label, " (x=", round(off_scale_df$x, 1),
                  ", y=", round(off_scale_df$y, 1), ")", collapse = "; "))
    paste(strwrap(full, width = 110), collapse = "\n")
  } else {
    NULL
  }

  p <- ggplot(df, aes(x = x_plot, y = y_plot)) +
    geom_hline(yintercept = 0, color = "grey60", linetype = "dashed") +
    geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
    geom_point(aes(shape = off_scale), size = 2.5, color = "#4E79A7", show.legend = FALSE) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17)) +
    coord_cartesian(xlim = c(-xlim_val, xlim_val), ylim = c(-ylim_val, ylim_val)) +
    labs(x = "Original REML: sign(V1 - V0) x -log10(p, H0: V0 = V1)",
         y = "Permutation test: sign(V1 - V0) x -log10(p_perm)",
         caption = caption_txt,
         title = paste(strwrap(title, width = 60), collapse = "\n")) +
    theme_bw(base_size = 11) +
    theme(plot.title    = element_text(size = 13, face = "bold", hjust = 0.5),
          plot.caption  = element_text(size = 7, hjust = 0, color = "grey40"))

  if (label_all) {
    p <- p + geom_text_repel(aes(label = label), size = 3.2, show.legend = FALSE, max.overlaps = Inf)
  }

  ggsave(outfile, p, width = 8, height = 7, dpi = 150)
}

# --- combined plot: all 5 biomarkers x 6 locations, faceted by biomarker ---
combined_df <- full_df
combined_df$label <- combined_df$location

p_combined <- ggplot(combined_df, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, color = "grey60", linetype = "dashed") +
  geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
  geom_point(size = 2.5, color = "#4E79A7") +
  geom_text_repel(aes(label = label), size = 3, show.legend = FALSE, max.overlaps = Inf) +
  facet_wrap(~biomarker, scales = "free") +
  labs(x = "Original REML: sign(V1 - V0) x -log10(p, H0: V0 = V1)",
       y = "Permutation test: sign(V1 - V0) x -log10(p_perm)",
       title = "Original REML vs. permutation test significance (CpG island/shore/shelf)") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))

ggsave(paste0(outdir, "scatter_permutation_signedlogp_combined.png"), p_combined,
       width = 12, height = 8, dpi = 150)

# --- one plot per biomarker: 6 locations each ---
for (bm in unique(full_df$biomarker)) {
  df <- full_df[full_df$biomarker == bm, ]
  df$label <- df$location

  make_scatter(
    df,
    title   = paste0(bm, " — Original REML vs. permutation test significance"),
    outfile = paste0(outdir, "scatter_permutation_signedlogp_", bm, ".png")
  )

  # abeta_ratio's Island point (x ~ 4388) dwarfs its other 5 locations (see
  # forest plots), so the 90th-percentile cap is itself dragged out and every
  # other point collapses near the origin. Match the forest-plot convention:
  # also produce an Island-removed version.
  if (bm == "abeta_ratio") {
    make_scatter(
      df[df$location != "Island", ],
      title   = paste0(bm, " — Original REML vs. permutation test significance, Island removed"),
      outfile = paste0(outdir, "scatter_permutation_signedlogp_", bm, "_no_island.png")
    )
  }

  message("Done: ", bm)
}

message("Done. Wrote combined + per-biomarker scatterplots to ", outdir)
