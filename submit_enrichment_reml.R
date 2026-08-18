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

# =============================================================================
# Random-effects (nlme::lme) model:
#   beta_hat_i = a0i + a1i * Feature_i + eps_i
#   a0i ~ N(0, V0), a1i ~ N(0, V1)   (random intercept & slope, one "group" per CpG)
#   eps_i ~ N(0, SE_i^2)            (known sampling variance, fixed via varFixed)
# Equivalent to a bivariate random-effects meta-regression: the marginal
# variance of beta_hat_i is V0 + 2*Cov01*Feature_i + V1*Feature_i^2 + SE_i^2.
# =============================================================================

# -----------------------------------------------------------------------------
# Coarse grid search + tight-tolerance local refinement for REML variance-
# component optimization.
#
# Bug this fixes: a single-shot optim(method="L-BFGS-B") started from the raw
# within-group variance of y. For imbalanced groups (e.g. UTR5 on abeta_ratio:
# n0=897,909 vs n1=4,592) a handful of low-precision points inflate that raw
# variance far past the true optimum (start=(17.6, 36.5) vs a true optimum
# near (0.035, 0.04)). Starting that far off, combined with the objective's
# large absolute magnitude (summed over ~900k CpGs, so values are ~1e6),
# caused L-BFGS-B's default relative-improvement tolerance (factr=1e7) to
# report false "convergence" at a point that isn't even a local minimum —
# confirmed by a negative Hessian eigenvalue there (a saddle point), which is
# exactly why sqrt(solve(hessian)) produced NaN standard errors.
#
# Fix: (1) a rough multiplicative grid anchored on a method-of-moments
# variance estimate brackets the right order of magnitude for each parameter,
# then (2) a tighter-tolerance L-BFGS-B refinement polishes from there to the
# true optimum.
# -----------------------------------------------------------------------------
reml_grid_refine <- function(negloglik, anchor, ..., hessian = length(anchor) > 1,
                              mult = 10^seq(-3, 3, length.out = 7)) {
  grids <- lapply(anchor, function(a) pmax(a, 1e-8) * mult)
  grid  <- as.matrix(do.call(expand.grid, grids))
  nll   <- apply(grid, 1, function(par) negloglik(par, ...))
  nll[!is.finite(nll)] <- Inf
  start <- as.numeric(grid[which.min(nll), ])

  optim(par = start, fn = negloglik, ...,
        method  = "L-BFGS-B", lower = rep(1e-8, length(anchor)),
        control = list(factr = 1e3, pgtol = 1e-12, maxit = 500),
        hessian = hessian)
}

reml_fixed_effect_test <- function(y, feature, s2, test = c("wald", "lrt")) {
  test <- match.arg(test)
  feature <- as.numeric(feature)

  # --- filter out NAs (in y, feature, or s2) ---
  keep <- !is.na(y) & !is.na(feature) & !is.na(s2)
  y       <- y[keep]
  feature <- feature[keep]
  s2      <- s2[keep]

  stopifnot(all(feature %in% c(0, 1)))

  # need both groups represented, and enough obs to estimate 2 variance
  # components + 2 fixed effects
  n0 <- sum(feature == 0); n1 <- sum(feature == 1)
  if (n0 < 2 || n1 < 2) {
    return(list(
      V0 = NA, V1 = NA, se_V0 = NA, se_V1 = NA, se_diff_V1V0 = NA,
      intercept = NA, se_intercept = NA,
      feature_effect = NA, se_feature = NA,
      pval_feature = NA, neg_log10_p = NA, test_used = test,
      V_pooled = NA, lrt_V0eqV1 = NA,
      pval_V0eqV1 = NA, neg_log10_p_V0eqV1 = NA,
      convergence = NA, n_used = length(y), n0 = n0, n1 = n1
    ))
  }

  X <- model.matrix(~ factor(feature))   # intercept + feature effect
  n <- length(y); p <- ncol(X)

  # --- REML profile likelihood over (V0, V1), fixed effects concentrated out ---
  reml_negloglik <- function(par, y, X, s2, feature) {
    V0 <- par[1]; V1 <- par[2]
    var_i <- V0 + (V1 - V0) * feature + s2
    if (any(var_i <= 0)) return(1e10)

    Winv <- 1 / var_i
    XtWX <- t(X) %*% (X * Winv)
    XtWy <- t(X) %*% (Winv * y)
    beta_hat <- tryCatch(solve(XtWX, XtWy), error = function(e) return(NULL))
    if (is.null(beta_hat)) return(1e10)

    resid <- y - X %*% beta_hat
    quad  <- sum(Winv * resid^2)
    logdetS <- sum(log(var_i))
    logdetXtWX <- as.numeric(determinant(XtWX, logarithm = TRUE)$modulus)

    0.5 * (logdetS + logdetXtWX + quad + (n - p) * log(2 * pi))
  }

  # method-of-moments anchor: observed group variance minus mean sampling
  # variance approximates the true (signal) variance component; the grid
  # search only needs this to be in the right ballpark since it scans several
  # orders of magnitude around it.
  anchor <- c(
    var(y[feature == 0], na.rm = TRUE) - mean(s2[feature == 0], na.rm = TRUE),
    var(y[feature == 1], na.rm = TRUE) - mean(s2[feature == 1], na.rm = TRUE)
  )
  anchor[!is.finite(anchor) | anchor <= 1e-6] <- var(y, na.rm = TRUE)

  fit <- reml_grid_refine(reml_negloglik, anchor = anchor,
                           y = y, X = X, s2 = s2, feature = feature)

  V0_hat <- fit$par[1]
  V1_hat <- fit$par[2]

  hess_inv <- tryCatch(solve(fit$hessian), error = function(e) NULL)
  if (is.null(hess_inv) || any(diag(hess_inv) < 0)) {
    warning("Hessian not positive-definite for (V0,V1) — variance component SEs unavailable.")
    se_V0 <- se_V1 <- se_diff_V1V0 <- NA
  } else {
    se_V0 <- sqrt(hess_inv[1, 1]); se_V1 <- sqrt(hess_inv[2, 2])
    # Wald SE of the contrast V1 - V0 from the joint (V0,V1) curvature at the
    # optimum: Var(V1-V0) = Var(V0) + Var(V1) - 2*Cov(V0,V1).
    se_diff_V1V0 <- sqrt(hess_inv[1, 1] + hess_inv[2, 2] - 2 * hess_inv[1, 2])
  }

  # --- recover fixed effects at the optimum ---
  var_i <- V0_hat + (V1_hat - V0_hat) * feature + s2
  Winv  <- 1 / var_i
  XtWX  <- t(X) %*% (X * Winv)
  XtWy  <- t(X) %*% (Winv * y)
  beta_hat <- solve(XtWX, XtWy)
  se_beta  <- sqrt(diag(solve(XtWX)))

  intercept_hat <- beta_hat[1, 1]
  feature_hat   <- beta_hat[2, 1]
  se_intercept  <- se_beta[1]
  se_feature    <- se_beta[2]

  # --- H0: beta_feature = 0 (fixed effect of feature on the mean) ---
  # neg_log10_p is computed via log.p=TRUE so it stays finite (and accurate)
  # even when the linear-scale p-value would underflow to exactly 0 — the
  # same class of issue that silently dropped points in the VLM scatterplot.
  if (test == "wald") {
    z <- feature_hat / se_feature
    pval <- 2 * pnorm(-abs(z))
    neg_log10_p <- -(log(2) + pnorm(-abs(z), log.p = TRUE)) / log(10)
  } else {  # LRT: refit with feature excluded from the mean model (intercept-only)
    X0 <- model.matrix(~ 1, data = data.frame(feature))
    reml_negloglik_null <- function(par, y, X0, s2, feature) {
      V0 <- par[1]; V1 <- par[2]
      var_i <- V0 + (V1 - V0) * feature + s2
      if (any(var_i <= 0)) return(1e10)
      Winv <- 1 / var_i
      XtWX <- t(X0) %*% (X0 * Winv)
      XtWy <- t(X0) %*% (Winv * y)
      beta_hat <- solve(XtWX, XtWy)
      resid <- y - X0 %*% beta_hat
      quad  <- sum(Winv * resid^2)
      logdetS <- sum(log(var_i))
      logdetXtWX <- as.numeric(determinant(XtWX, logarithm = TRUE)$modulus)
      n <- length(y); p0 <- ncol(X0)
      0.5 * (logdetS + logdetXtWX + quad + (n - p0) * log(2 * pi))
    }
    fit0 <- reml_grid_refine(reml_negloglik_null, anchor = anchor,
                              y = y, X0 = X0, s2 = s2, feature = feature,
                              hessian = FALSE)
    lrt_stat <- max(2 * (fit0$value - fit$value), 0)
    pval <- pchisq(lrt_stat, df = 1, lower.tail = FALSE)
    neg_log10_p <- -pchisq(lrt_stat, df = 1, lower.tail = FALSE, log.p = TRUE) / log(10)
  }

  # --- H0: V0 = V1 (random-effect variance is the same in both groups) ---
  # Refit under a single pooled variance component and compare via REML LRT.
  # Nested, interior equality constraint (not a boundary test like V=0), so
  # the usual 1-df chi-square reference distribution applies.
  reml_negloglik_pooled <- function(V, y, X, s2) {
    var_i <- V + s2
    if (any(var_i <= 0)) return(1e10)
    Winv <- 1 / var_i
    XtWX <- t(X) %*% (X * Winv)
    XtWy <- t(X) %*% (Winv * y)
    beta_hat <- tryCatch(solve(XtWX, XtWy), error = function(e) return(NULL))
    if (is.null(beta_hat)) return(1e10)
    resid <- y - X %*% beta_hat
    quad  <- sum(Winv * resid^2)
    logdetS <- sum(log(var_i))
    logdetXtWX <- as.numeric(determinant(XtWX, logarithm = TRUE)$modulus)
    0.5 * (logdetS + logdetXtWX + quad + (n - p) * log(2 * pi))
  }

  # NOTE: fit via optim(L-BFGS-B), NOT optimize(). optimize()'s golden-section
  # search over a wide interval (spanning several orders of magnitude, as V
  # components here typically do) reliably fails to reach a true minimum that
  # sits at or near the lower boundary — it stops well short, reporting an
  # inflated objective. Since the full 2-parameter fit above already uses
  # L-BFGS-B (which correctly walks to a boundary optimum via its gradient/box
  # handling), a mismatched optimizer here spuriously inflates the null
  # model's negloglik and hence the LRT statistic — collapsing pval_V0eqV1 to
  # ~0 even when V0 and V1 converged to the identical value.
  fit_pooled <- reml_grid_refine(reml_negloglik_pooled, anchor = mean(anchor),
                                  y = y, X = X, s2 = s2, hessian = FALSE)
  V_pooled     <- fit_pooled$par
  lrt_V0eqV1   <- max(2 * (fit_pooled$value - fit$value), 0)
  pval_V0eqV1  <- pchisq(lrt_V0eqV1, df = 1, lower.tail = FALSE)
  neg_log10_p_V0eqV1 <- -pchisq(lrt_V0eqV1, df = 1, lower.tail = FALSE, log.p = TRUE) / log(10)

  list(
    V0 = V0_hat, V1 = V1_hat, se_V0 = se_V0, se_V1 = se_V1,
    se_diff_V1V0 = se_diff_V1V0,
    intercept = intercept_hat, se_intercept = se_intercept,
    feature_effect = feature_hat, se_feature = se_feature,
    pval_feature = pval, neg_log10_p = neg_log10_p, test_used = test,
    V_pooled = V_pooled, lrt_V0eqV1 = lrt_V0eqV1,
    pval_V0eqV1 = pval_V0eqV1, neg_log10_p_V0eqV1 = neg_log10_p_V0eqV1,
    convergence = fit$convergence,
    n_used = n, n0 = n0, n1 = n1
  )
}

feature_names <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf",
                   "OpenSea", "PC_intron", "RNA_intron", "CDS", "exon1_CDS",
                   "RNA_exon", "UTR5", "UTR3", "Promoter", "Enhancer",
                   "eqtm", "cis")
results2$SE2 = results2$SE^2
c = median(results2$SE)
results2$scaled_beta = results2$beta/c
results2$scaled_SE2 = results2$SE2/c^2
feat_matrix = as.matrix(results2[, feature_names])
results_reml <- apply(feat_matrix, 2, function(col) {
  reml_fixed_effect_test(y = results2$scaled_beta, feature = col, s2 = results2$scaled_SE2, test = "wald")
})

res_df <- data.frame(
  feature        = colnames(feat_matrix),
  feature_effect = sapply(results_reml, `[[`, "feature_effect"),
  se_feature     = sapply(results_reml, `[[`, "se_feature"),
  pval           = sapply(results_reml, `[[`, "pval_feature"),
  neg_log10_p    = sapply(results_reml, `[[`, "neg_log10_p")
)
rownames(res_df) = NULL



feature_labels <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf",
                    "OpenSea", "PC_intron", "RNA_intron", "CDS", "exon1_CDS",
                    "RNA_exon", "5'UTR", "3'UTR", "Promoter", "Enhancer",
                    "eQTM", "eQTM_cis")

run_enrichment <- function(feature_name, results_df, reml_fit) {
  # Forest-plot effect is now the random-effect contrast V1 - V0 (variance in
  # the feature-present group minus the feature-absent group), with a Wald CI
  # from the joint (V0,V1) Hessian and a p-value from the REML LRT of
  # H0: V0 = V1 (see se_diff_V1V0 / pval_V0eqV1 in reml_fixed_effect_test).
  b  <- reml_fit$V1 - reml_fit$V0
  se <- reml_fit$se_diff_V1V0
  list(
    beta  = b, se = se,
    lower = b - 1.96 * se, upper = b + 1.96 * se,
    pval  = reml_fit$pval_V0eqV1,
    neg_log10_p = reml_fit$neg_log10_p_V0eqV1,
    V0 = reml_fit$V0, V1 = reml_fit$V1,
    pval_V0eqV1 = reml_fit$pval_V0eqV1,
    neg_log10_p_V0eqV1 = reml_fit$neg_log10_p_V0eqV1,
    mean_out_1 = mean(results_df$beta[results_df[[feature_name]] == 1], na.rm = TRUE),
    mean_out_0 = mean(results_df$beta[results_df[[feature_name]] == 0], na.rm = TRUE)
  )
}

enrichment_results <- lapply(feature_names, function(fn) {
  run_enrichment(fn, results_df = results2, reml_fit = results_reml[[fn]])
})
names(enrichment_results) <- feature_names

# -----------------------------------------------------------------------------
# Forest plots
# -----------------------------------------------------------------------------

library(forestplot)

make_plot_df <- function(results_list) {
  df  <- data.frame(
    mean        = sapply(results_list, "[[", "beta"),
    lower       = sapply(results_list, "[[", "lower"),
    upper       = sapply(results_list, "[[", "upper"),
    Feature     = feature_labels,
    beta        = sapply(results_list, "[[", "beta"),
    se          = sapply(results_list, "[[", "se"),
    pval        = sapply(results_list, "[[", "pval"),
    neg_log10_p = sapply(results_list, "[[", "neg_log10_p"),
    V0          = sapply(results_list, "[[", "V0"),
    V1          = sapply(results_list, "[[", "V1"),
    pval_V0eqV1 = sapply(results_list, "[[", "pval_V0eqV1"),
    neg_log10_p_V0eqV1 = sapply(results_list, "[[", "neg_log10_p_V0eqV1"),
    mean_1      = sapply(results_list, "[[", "mean_out_1"),
    mean_0      = sapply(results_list, "[[", "mean_out_0"),
    row.names = NULL
  )
  df$fdr      <- p.adjust(df$pval, method = "fdr")
  df$beta_fmt <- format(df$beta, digits = 3, scientific = TRUE)
  df$se_fmt   <- format(df$se,   digits = 3, scientific = TRUE)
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

  # highlight rows with a significant (p < 0.05) LRT p-value in red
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
    forestplot(labeltext = c(Feature, beta_fmt, se_fmt, pval_fmt, fdr_fmt),
               title     = title,
               ci.vertices = TRUE,
               boxsize   = 0.3,
               zero      = 0,
               xlim      = xlim,
               xticks    = xticks) |>
    fp_set_style(box = box_gp, line = line_gp) |>
    fp_add_header(Feature  = "Feature", beta_fmt = "V1 - V0",
                  se_fmt   = "SE",      pval_fmt = "P-value (LRT)", fdr_fmt = "FDR") |>
    fp_set_zebra_style("#EFEFEF") |>
    fp_txt_where(gp = gpar(col = "firebrick"), rows = which(sig) + 1)
  print(p)
  dev.off()
}

outdir <- "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/"

reml_plot_df <- make_plot_df(enrichment_results)

plot_forest(
  reml_plot_df,
  title   = paste0(biomarker, " - REML LRT: H0 V0 = V1 (random-effect variance homogeneity by location)"),
  outfile = paste0(outdir, "forest_lme_unadj_", biomarker, ".png")
)

# abeta_ratio gets a second plot with the Island feature removed, since it
# dominates the CI range and makes the other features hard to read.
if (biomarker == "abeta_ratio") {
  plot_forest(
    reml_plot_df[reml_plot_df$Feature != "Island", ],
    title   = paste0(biomarker, " - REML LRT: H0 V0 = V1 (random-effect variance homogeneity by location), Island removed"),
    outfile = paste0(outdir, "forest_lme_unadj_", biomarker, "_no_island.png")
  )
}

# =============================================================================
# Persist results (REML fit is expensive — ~900k CpGs x 17 features via optim
# — so downstream scripts, e.g. the crosstable-vs-REML scatterplot, read this
# RDS instead of refitting).
# =============================================================================

reml_outdir <- paste0(outdir, "reml_results/")
dir.create(reml_outdir, showWarnings = FALSE, recursive = TRUE)
saveRDS(reml_plot_df, paste0(reml_outdir, "reml_results_", biomarker, ".RDS"))

message("Done: ", biomarker)
