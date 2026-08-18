# --- REML fit for Var(y_i) = v0 + (v1 - v0)*feature_i + s2_i ---
# now with a fixed effect for factor(feature) in the mean model
# i.e. fixed = beta_hat ~ factor(feature)

reml_negloglik <- function(par, y, X, s2, feature) {
  v0 <- par[1]; v1 <- par[2]
  var_i <- v0 + (v1 - v0) * feature + s2
  if (any(var_i <= 0)) return(1e10)

  Winv <- 1 / var_i
  XtWX <- t(X) %*% (X * Winv)
  XtWy <- t(X) %*% (Winv * y)
  beta_hat <- solve(XtWX, XtWy)

  resid   <- y - X %*% beta_hat
  quad    <- sum(Winv * resid^2)
  logdetS <- sum(log(var_i))
  logdetXtWX <- as.numeric(determinant(XtWX, logarithm = TRUE)$modulus)

  n <- length(y); p <- ncol(X)
  0.5 * (logdetS + logdetXtWX + quad + (n - p) * log(2 * pi))
}

# --- fit ---
X <- model.matrix(~ factor(feature), data = dat)   # intercept + feature effect

start <- c(
  var(dat$beta_hat[dat$feature == 0], na.rm = TRUE),
  var(dat$beta_hat[dat$feature == 1], na.rm = TRUE)
)

fit <- optim(
  par = start, fn = reml_negloglik,
  y = dat$beta_hat, X = X, s2 = dat$s2, feature = dat$feature,
  method = "L-BFGS-B", lower = c(1e-8, 1e-8), hessian = TRUE
)

v0_hat <- fit$par[1]
v1_hat <- fit$par[2]
se_v   <- sqrt(diag(solve(fit$hessian)))

# recover fixed effects (intercept, feature effect) and their SEs
var_i <- v0_hat + (v1_hat - v0_hat) * dat$feature + dat$s2
Winv  <- 1 / var_i
XtWX  <- t(X) %*% (X * Winv)
XtWy  <- t(X) %*% (Winv * dat$beta_hat)
beta_hat <- solve(XtWX, XtWy)
se_beta  <- sqrt(diag(solve(XtWX)))

cat("v0 hat:", v0_hat, " (se", se_v[1], ")\n")
cat("v1 hat:", v1_hat, " (se", se_v[2], ")\n")
cat("Coefficients:\n")
print(cbind(estimate = beta_hat, se = se_beta))