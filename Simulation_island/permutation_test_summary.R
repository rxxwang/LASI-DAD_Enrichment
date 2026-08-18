biomarkers <- c("w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio")
locations  <- c("Island", "N_Shore", "N_Shelf", "S_Shore", "S_Shelf", "OpenSea")
nperm <- 1000

sim_dir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/Simulation_island/"
obs_dir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/reml_results/"

# Permutation test per (biomarker, location): observed beta = V1 - V0 from the
# real (unshuffled) island/shore/shelf assignment; null beta_perm from the
# same statistic recomputed under 1000 random shufflings of those locations
# across the genome.
#   p-value: two-sided, p = (1 + #{|beta_perm| >= |beta_obs|}) / (n_perm + 1)
#   CI: analytic back-calculation from beta_obs and the p-value alone (not
#       the null distribution's shape) -- invert the p-value to an implied
#       z-stat, use it to back out an implied SE for beta_obs, then build a
#       standard 95% CI from that SE.
results_list <- lapply(biomarkers, function(bm) {
  obs <- readRDS(paste0(obs_dir, "reml_results_", bm, ".RDS"))
  obs <- obs[obs$Feature %in% locations, c("Feature", "beta")]

  null_betas <- setNames(vector("list", length(locations)), locations)
  for (loc in locations) null_betas[[loc]] <- numeric(0)

  for (perm in seq_len(nperm)) {
    f <- paste0(sim_dir, "permutation/results/results_", bm, "_", perm, ".RDS")
    if (!file.exists(f)) next
    perm_res <- readRDS(f)
    for (loc in locations) {
      null_betas[[loc]] <- c(null_betas[[loc]], perm_res[[loc]]$beta)
    }
  }

  do.call(rbind, lapply(locations, function(loc) {
    beta_obs <- obs$beta[obs$Feature == loc]
    null <- null_betas[[loc]]
    n_used <- length(null)
    pval <- (1 + sum(abs(null) >= abs(beta_obs))) / (n_used + 1)
    z  <- qnorm(1 - pval / 2)
    se <- if (z > 0) abs(beta_obs) / z else NA_real_
    ci <- beta_obs + c(-1, 1) * qnorm(0.975) * se
    data.frame(
      biomarker     = bm, location = loc,
      beta_obs      = beta_obs,
      beta_perm_mean = mean(null),
      beta_perm_sd   = sd(null),
      p_perm        = pval,
      ci_lower      = ci[1], ci_upper = ci[2],
      n_perm_used   = n_used,
      row.names     = NULL
    )
  }))
})

results_df <- do.call(rbind, results_list)
rownames(results_df) <- NULL
results_df$fdr <- p.adjust(results_df$p_perm, method = "fdr")

print(results_df)
saveRDS(results_df, paste0(sim_dir, "permutation_test_summary.RDS"))
write.csv(results_df, paste0(sim_dir, "permutation_test_summary.csv"), row.names = FALSE)
message("Done. Wrote permutation_test_summary.RDS / .csv")
