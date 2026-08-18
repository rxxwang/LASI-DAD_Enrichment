library(missMethyl)
library(gmodels)
library(stringr)
library(grid)
library(gridExtra)
library(dplyr)
library(qqman)
library(locfdr)
library(nlme)

results <- readRDS(snakemake@input[["result_ewas"]])

add_location_flag <- function(results_df, input_key, col_name) {
  cpgs <- read.table(snakemake@input[[input_key]])
  cpgs <- cpgs[, -3]
  names(cpgs) <- c("chr", "pos")
  cpgs$chr <- as.numeric(sub("^chr", "", cpgs$chr))
  cpgs$pos <- as.numeric(cpgs$pos)
  cpgs <- cpgs[!is.na(cpgs$chr) & cpgs$chr %in% 1:22, ]
  cpgs[[col_name]] <- 1
  out <- left_join(results_df, cpgs, by = c("chr", "pos"))
  out[[col_name]][is.na(out[[col_name]])] <- 0
  out
}

location_cols <- c(
  cpgsinisland = "Island",
  cpgsinnshore = "N_Shore",
  cpgsinnshelf = "N_Shelf",
  cpgsinsshore = "S_Shore",
  cpgsinsshelf = "S_Shelf"
)

results2 <- results
for (i in seq_along(location_cols)) {
  results2 <- add_location_flag(results2, names(location_cols)[i], location_cols[i])
}

results2$OpenSea <- as.integer(rowSums(results2[, location_cols]) == 0)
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

feature_names <- c("S_Shelf", "S_Shore", "Island", "N_Shore", "N_Shelf", "OpenSea")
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

saveRDS(enrichment_results, file = snakemake@output[["results"]])
