library(forestplot)

# Forest plots for the permutation-test results (permutation_test_summary.R):
# same plot_forest()/make_plot_df() structure and styling as
# submit_enrichment_reml.R, but mean/lower/upper/pval come from the
# permutation test (observed V1-V0 with a recentered-percentile CI and an
# empirical permutation p-value) instead of the analytic Wald/LRT fit.

biomarkers <- c("w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio")
location_labels <- c(
  Island  = "Island",  N_Shore = "N_Shore", N_Shelf = "N_Shelf",
  S_Shore = "S_Shore", S_Shelf = "S_Shelf", OpenSea = "OpenSea"
)

sim_dir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/Simulation_island/"
outdir  <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/"

summary_df <- readRDS(paste0(sim_dir, "permutation_test_summary.RDS"))

make_plot_df <- function(biomarker) {
  df <- summary_df[summary_df$biomarker == biomarker, ]
  df <- df[match(names(location_labels), df$location), ]
  df <- data.frame(
    mean    = df$beta_obs,
    lower   = df$ci_lower,
    upper   = df$ci_upper,
    Feature = location_labels[df$location],
    beta    = df$beta_obs,
    pval    = df$p_perm,
    row.names = NULL
  )
  # FDR within this biomarker's 6 location tests, matching the per-biomarker
  # convention used in submit_enrichment_reml.R (each biomarker plotted
  # separately, so multiplicity is corrected within that biomarker's tests).
  df$fdr      <- p.adjust(df$pval, method = "fdr")
  df$beta_fmt <- format(df$beta, digits = 3, scientific = TRUE)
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

  # highlight rows with a significant (p < 0.05) permutation p-value in red
  # box/line gpar lists need a leading placeholder entry for the header row
  # added by fp_add_header below, and fp_txt_where's row index is likewise
  # offset by 1 for that same header row.
  sig     <- !is.na(plot_df$pval) & plot_df$pval < 0.05
  row_gp  <- function(s) if (s) gpar(fill = "firebrick", col = "firebrick") else gpar(fill = "royalblue", col = "royalblue")
  line_gp_fn <- function(s) if (s) gpar(col = "firebrick") else gpar(col = "darkblue")
  box_gp  <- c(list(gpar(fill = "royalblue", col = "royalblue")), lapply(sig, row_gp))
  line_gp <- c(list(gpar(col = "darkblue")), lapply(sig, line_gp_fn))

  png(filename = outfile, width = 1600, height = 1000, bg = "white", pointsize = 24)
  p <- plot_df |>
    forestplot(labeltext = c(Feature, beta_fmt, pval_fmt, fdr_fmt),
               title     = title,
               ci.vertices = TRUE,
               boxsize   = 0.3,
               zero      = 0,
               xlim      = xlim,
               xticks    = xticks) |>
    fp_set_style(box = box_gp, line = line_gp) |>
    fp_add_header(Feature  = "Feature", beta_fmt = "V1 - V0",
                  pval_fmt = "Permutation p-value", fdr_fmt = "FDR") |>
    fp_set_zebra_style("#EFEFEF") |>
    fp_txt_where(gp = gpar(col = "firebrick"), rows = which(sig) + 1)
  print(p)
  dev.off()
}

for (biomarker in biomarkers) {
  plot_df <- make_plot_df(biomarker)

  plot_forest(
    plot_df,
    title   = paste0(biomarker, " - Permutation test (1000 shuffles): CpG island/shore/shelf enrichment"),
    outfile = paste0(outdir, "forest_permutation_", biomarker, ".png")
  )

  # abeta_ratio's Island effect dominates the CI range (see
  # submit_enrichment_reml.R), so give it a second plot with Island removed.
  if (biomarker == "abeta_ratio") {
    plot_forest(
      plot_df[plot_df$Feature != "Island", ],
      title   = paste0(biomarker, " - Permutation test (1000 shuffles), Island removed"),
      outfile = paste0(outdir, "forest_permutation_", biomarker, "_no_island.png")
    )
  }

  message("Done: ", biomarker)
}
