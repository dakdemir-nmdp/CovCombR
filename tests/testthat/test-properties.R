# Audit P9: property tests. Each reference is independent of the package's formulas:
# exact simulation, a base-R Wishart density, a general-purpose optimiser, Monte Carlo.
# They replace tests that recomputed the code's own formula (see audit_package/P9_tests.md).

# Wishart log-density, base R (Anderson 2003, Theorem 7.2.2)
pr_ldwish <- function(W, nu, S) {
  p <- nrow(W)
  ld <- function(A) as.numeric(determinant(A, logarithm = TRUE)$modulus)
  lmg <- p * (p - 1) / 4 * log(pi) + sum(lgamma((nu + 1 - seq_len(p)) / 2))
  (nu - p - 1) / 2 * ld(W) - sum(diag(solve(S, W))) / 2 - nu * p / 2 * log(2) - nu / 2 * ld(S) - lmg
}
# Observed-data log-likelihood of the inputs (S_k = W_k / nu_k), base R
pr_loglik <- function(Sigma, S_list, nu, alpha = NULL) {
  sum(vapply(names(S_list), function(k) {
    o <- rownames(S_list[[k]]); a <- if (is.null(alpha)) 1 else alpha[[k]]
    pr_ldwish(nu[[k]] * S_list[[k]], nu[[k]], a * Sigma[o, o])
  }, numeric(1)))
}
pr_vars <- function(p) sprintf("v%d", seq_len(p))
pr_data <- function(Sigma, sets, nu, alpha = NULL, seed = 1) {
  set.seed(seed)
  v <- pr_vars(nrow(Sigma)); dimnames(Sigma) <- list(v, v)
  S <- lapply(seq_along(sets), function(k) {
    o <- v[sets[[k]]]; a <- if (is.null(alpha)) 1 else alpha[k]
    W <- stats::rWishart(1, nu[k], a * Sigma[o, o])[, , 1] / nu[k]
    dimnames(W) <- list(o, o); W
  })
  names(S) <- sprintf("s%d", seq_along(sets)); names(nu) <- names(S)
  list(S = S, nu = nu, Sigma = Sigma)
}
# Largest gain a general optimiser (BFGS, numerical gradient) finds from `par`: zero at a maximum.
pr_gain <- function(f, par) {
  f0 <- f(par)
  o <- stats::optim(par, function(x) -f(x), method = "BFGS",
                    control = list(maxit = 2000, reltol = 1e-15, ndeps = rep(1e-5, length(par))))
  max(-o$value - f0, 0)
}
pr_chol_par <- function(Sigma) { L <- t(chol(Sigma)); L[lower.tri(L, diag = TRUE)] }
pr_chol_sig <- function(x, p) { L <- matrix(0, p, p); L[lower.tri(L, diag = TRUE)] <- x; tcrossprod(L) }

test_that("E-step equals the exact conditional mean E[W_M. | W_OO] (simulation, Gaussian regression)", {
  # W = X'X with X (nu x p) Gaussian rows. Given X_O, X_M = X_O B' + E with E rows
  # N(0, Delta), so E[W_MO | X_O] = B W_OO and E[W_MM | X_O] = B W_OO B' + nu Delta; both
  # depend on X_O only through W_OO. Simulated here, not computed by formula.
  set.seed(91)
  p <- 5; O <- 1:3; M <- 4:5; nu <- 20; R <- 20000
  A <- matrix(rnorm(p * p), p); Sigma <- crossprod(A) / p + diag(0.5, p)
  B <- Sigma[M, O] %*% solve(Sigma[O, O]); Delta <- Sigma[M, M] - B %*% Sigma[O, M]
  XO <- matrix(rnorm(nu * 3), nu) %*% chol(Sigma[O, O]); WOO <- crossprod(XO)
  Ch <- chol(Delta)
  sumMO <- matrix(0, 2, 3); sumMM <- matrix(0, 2, 2); sqMO <- sumMO; sqMM <- sumMM
  for (r in seq_len(R)) {
    XM <- XO %*% t(B) + matrix(rnorm(nu * 2), nu) %*% Ch
    a <- crossprod(XM, XO); b <- crossprod(XM)
    sumMO <- sumMO + a; sqMO <- sqMO + a^2; sumMM <- sumMM + b; sqMM <- sqMM + b^2
  }
  mMO <- sumMO / R; mMM <- sumMM / R
  seMO <- sqrt((sqMO / R - mMO^2) / R); seMM <- sqrt((sqMM / R - mMM^2) / R)
  Wt <- CovCombR:::.e_step_k(Sigma, list(O_k = O, M_k = M, W_k = WOO, nu = nu), ridge = 1e-10)
  expect_equal(Wt[O, O], WOO, tolerance = 1e-12)
  expect_lt(max(abs(Wt[M, O] - mMO) / seMO), 4.5)
  expect_lt(max(abs(Wt[M, M] - mMM) / seMM), 4.5)
})

test_that("log-likelihood equals the base-R Wishart density, with and without alpha", {
  Sigma <- matrix(c(2, .6, .3, .2, .6, 1.5, .4, .1, .3, .4, 1, .3, .2, .1, .3, 1.2), 4)
  d <- pr_data(Sigma, list(1:4, c(1, 3), 2:4), c(30, 12, 20), seed = 3)
  int <- CovCombR:::.preprocess_data(d$S, d$nu, "none", "geometric")
  Sg <- d$Sigma[int$all_ids, int$all_ids]
  expect_equal(as.numeric(CovCombR:::.compute_loglik(Sg, int)), pr_loglik(Sg, d$S, d$nu), tolerance = 1e-10)
  al <- c(s1 = 1.3, s2 = 0.8, s3 = 1 / 1.04)
  for (k in names(al)) int$samples[[k]]$alpha_k <- al[[k]]
  expect_equal(as.numeric(CovCombR:::.compute_loglik(Sg, int)), pr_loglik(Sg, d$S, d$nu, al), tolerance = 1e-10)
})

test_that("free fit with missing data is a maximum of the independent likelihood", {
  Sigma <- matrix(.4, 5, 5) + diag(.6, 5); Sigma[1, 5] <- Sigma[5, 1] <- -.2
  sets <- list(1:4, 3:5, c(1, 2, 5))                      # every pair observed
  d <- pr_data(Sigma, sets, c(100, 100, 100), seed = 5)
  fit <- suppressWarnings(fit_covcomb(d$S, d$nu, n_factors = NULL, se_method = "none",
                                      control = list(max_iter = 20000, tol = 1e-12)))
  v <- pr_vars(5); Sh <- fit$Sigma_hat[v, v]
  f <- function(x) pr_loglik(pr_chol_sig(x, 5) |> `dimnames<-`(list(v, v)), d$S, d$nu)
  expect_lt(pr_gain(f, pr_chol_par(Sh)), 1e-6)
  # complete data: closed form sum W_k / sum nu_k
  d2 <- pr_data(Sigma, list(1:5, 1:5), c(40, 60), seed = 6)
  fit2 <- fit_covcomb(d2$S, d2$nu, n_factors = NULL, se_method = "none")
  expect_equal(unname(fit2$Sigma_hat[v, v]),
               unname((40 * d2$S$s1[v, v] + 60 * d2$S$s2[v, v]) / 100), tolerance = 1e-8)
})

test_that("scale estimation: (Sigma, alpha) is a maximum of the independent likelihood", {
  Sigma <- matrix(.3, 5, 5) + diag(.7, 5)
  sets <- list(1:4, 2:5, c(1, 3, 5))
  d <- pr_data(Sigma, sets, c(150, 150, 150), alpha = c(1.4, 0.8, 1), seed = 7)
  fit <- suppressWarnings(fit_covcomb(d$S, d$nu, n_factors = NULL, scale_method = "estimate",
                                      se_method = "none", control = list(max_iter = 20000, tol = 1e-12)))
  v <- pr_vars(5); Sh <- fit$Sigma_hat[v, v]
  expect_equal(prod(fit$alpha_hat), 1, tolerance = 1e-8)       # geometric normalisation
  f <- function(x) {
    la <- c(x[16:17], -sum(x[16:17]))
    pr_loglik(pr_chol_sig(x[1:15], 5) |> `dimnames<-`(list(v, v)), d$S, d$nu,
              stats::setNames(exp(la), names(d$S)))
  }
  expect_lt(pr_gain(f, c(pr_chol_par(Sh), log(fit$alpha_hat[1:2]))), 1e-6)
})

test_that("one-factor fit with never-observed pairs is a maximum of the independent likelihood", {
  l <- c(.9, .8, .7, .8, .6, .7); Sigma <- tcrossprod(l) + diag(.4, 6)
  d <- pr_data(Sigma, list(1:4, 3:6), c(200, 200), seed = 8)
  fit <- suppressWarnings(suppressMessages(fit_covcomb(
    d$S, d$nu, n_factors = 1L, se_method = "none",
    control = list(max_iter = 20000, tol = 1e-12, n_check_starts = 0L))))
  v <- pr_vars(6)
  f <- function(x) pr_loglik((tcrossprod(x[1:6]) + diag(exp(x[7:12]))) |> `dimnames<-`(list(v, v)), d$S, d$nu)
  expect_lt(pr_gain(f, c(fit$Lambda_hat[v, 1], log(fit$Psi_hat[match(v, rownames(fit$Lambda_hat))]))), 1e-6)
  # EM for the factor model never lowers the likelihood
  expect_true(all(diff(fit$history$log_likelihood) > -1e-8))
})

test_that("plug-in SE equals the Monte Carlo sd for complete data, unequal nu", {
  # Var(S_ij) under Wishart: (sigma_ij^2 + sigma_ii sigma_jj) / nu; pooled over studies
  # with weights nu_k / sum nu: / sum nu. Checked by simulation, not by the formula.
  Sigma <- matrix(c(1, .6, .2, .6, 1.5, -.4, .2, -.4, .8), 3)
  nu <- c(30, 90); v <- pr_vars(3); dimnames(Sigma) <- list(v, v)
  set.seed(9)
  est <- replicate(3000, {
    W <- lapply(nu, function(n) stats::rWishart(1, n, Sigma)[, , 1])
    (W[[1]] + W[[2]]) / sum(nu)
  })
  sd_mc <- apply(est, 1:2, stats::sd)
  S <- list(s1 = Sigma, s2 = Sigma)
  fit <- fit_covcomb(S, c(s1 = 30, s2 = 90), n_factors = NULL, se_method = "plugin")
  expect_lt(max(abs(fit$Sigma_se[v, v] / sd_mc - 1)), 0.06)
})
