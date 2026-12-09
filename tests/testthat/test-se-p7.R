# Audit step P7 (2026-11-29): standard errors. Theory: theory/audit/T9_standard_errors.md
# (sections 1, 3-5, 7), T6 E (bootstrap with nu < p), T8 (identified entries).
# References are base R and never call package code.

q7 <- function(e) suppressWarnings(suppressMessages(e))
rspd7 <- function(p) { A <- matrix(rnorm(p * (p + 3)), p); tcrossprod(A) / (p + 3) }
make7 <- function(Sig, sets, nu, al = rep(1, length(sets))) {
  v <- sprintf("v%02d", seq_len(nrow(Sig)))
  S <- lapply(seq_along(sets), function(k) { o <- sets[[k]]; n <- max(ceiling(nu[k]), length(o))
    X <- matrix(rnorm(n * length(o)), n) %*% chol(al[k] * Sig[o, o]); M <- crossprod(X) / n; dimnames(M) <- list(v[o], v[o]); M })
  names(S) <- sprintf("s%d", seq_along(sets)); list(S = S, nu = setNames(nu, names(S)))
}
# Expected information on the jointly observed entries (and log alpha_k when estimated, with
# the geometric constraint sum log alpha_k = 0), from numerical Jacobians of
# phi -> alpha_k Sigma[O_k, O_k]: I = sum_k nu_k / 2 J_k' (P_k x P_k) J_k.
refse7 <- function(Sig, sets, nu, alpha = NULL) {
  p <- nrow(Sig); obs <- matrix(FALSE, p, p); for (o in sets) obs[o, o] <- TRUE
  idx <- which(obs & upper.tri(obs, diag = TRUE), arr.ind = TRUE); m <- nrow(idx); K <- length(sets)
  est <- !is.null(alpha)
  phi0 <- c(Sig[idx], if (est) log(alpha)[-K])
  model <- function(phi, k) { S <- matrix(0, p, p); S[idx] <- phi[1:m]; S[idx[, 2:1]] <- phi[1:m]
    a <- if (est) { b <- phi[m + seq_len(K - 1)]; c(b, -sum(b)) } else rep(0, K)
    exp(a[k]) * S[sets[[k]], sets[[k]]] }
  I <- 0
  for (k in seq_len(K)) {
    J <- sapply(seq_along(phi0), function(j) { h <- 1e-6 * max(1, abs(phi0[j])); e <- replace(numeric(length(phi0)), j, h)
      c(model(phi0 + e, k) - model(phi0 - e, k)) / (2 * h) })
    P <- solve(model(phi0, k)); I <- I + nu[k] / 2 * t(J) %*% kronecker(P, P) %*% J
  }
  v <- sqrt(diag(solve(I)))[1:m]; se <- matrix(NA_real_, p, p); se[idx] <- v; se[idx[, 2:1]] <- v; se
}
sets_missing <- list(1:3, 3:5, c(1, 4), c(2, 5), c(1, 5), c(2, 4))   # every pair observed (T9)
sets_gap <- list(1:3, 3:5)                                           # 4 pairs never observed
unname7 <- function(M) { dimnames(M) <- NULL; M }

test_that("information SEs equal the expected-information reference (alpha fixed; T9 section 1)", {
  for (sets in list(list(1:5, 1:5), sets_missing, sets_gap)) {
    set.seed(91); d <- make7(rspd7(5), sets, rep(150, length(sets)))
    f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "information", control = list(tol = 1e-10)))
    ref <- refse7(f$Sigma_hat, sets, d$nu)
    expect_equal(unname7(f$Sigma_se), ref, tolerance = 1e-6)          # NA exactly where ref is NA
  }
})

test_that("information SEs include the uncertainty in estimated scales (T9 section 3)", {
  # Two studies sharing one variable: the plug-in ignores alpha and under-covers (T9: 0.92).
  set.seed(92); sets <- list(1:3, 3:5); d <- make7(rspd7(5), sets, c(200, 300), al = c(.7, 1.4))
  f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", scale_method = "estimate", se_method = "information",
                      control = list(tol = 1e-10)))
  ref <- refse7(f$Sigma_hat, sets, d$nu, alpha = f$alpha_hat[names(d$S)])
  expect_equal(unname7(f$Sigma_se), ref, tolerance = 1e-5)
  # larger than with alpha treated as known, for the variances of unshared variables
  fixed <- refse7(f$Sigma_hat, sets, d$nu)
  expect_true(all(diag(f$Sigma_se)[-3] > diag(fixed)[-3] * 1.05))
})

test_that("SEM: correct with missing data and NA for never-observed pairs (T9 section 4)", {
  # 1.7.1 / 1.7.x: I_obs = (I - R) I_com instead of I_com (I - R); relative error 7e5 at nu = 1e4.
  set.seed(93); d <- make7(rspd7(5), sets_missing, rep(10000, 6))
  f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "sem", control = list(tol = 1e-12)))
  ref <- refse7(f$Sigma_hat, sets_missing, d$nu)
  expect_lt(max(abs(unname7(f$Sigma_se) / ref - 1)), 0.05)
  # never-observed pairs: I_obs singular, values wrong on observed entries too (T9 check C:
  # 45x at nu = 100), so SEM refuses and points to "information"
  set.seed(94); d <- make7(rspd7(5), sets_gap, c(500, 500))
  expect_error(q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "sem")), "se_method = 'information'")
  # deprecated in favour of "information" (decision 2026-11-29)
  set.seed(93); d <- make7(rspd7(5), sets_missing, rep(200, 6))
  expect_warning(suppressMessages(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "sem")),
                 "'sem' is deprecated")
})

test_that("bootstrap: NA for entries the design does not identify (T9 section 5, T8)", {
  set.seed(95); d <- make7(rspd7(5), sets_gap, c(200, 200))
  f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "bootstrap",
                      control = list(bootstrap = list(B = 10, seed = 1))))
  expect_true(all(is.na(f$Sigma_se[1:2, 4:5])))
  expect_true(all(is.finite(f$Sigma_se[1:3, 1:3])))
  # one-factor chain {1,2}, {2,3}: sigma_13 is not identified (1.7.1: se 0.012)
  L <- c(.8, .7, .6); Sig <- tcrossprod(L) + diag(1 - L^2)
  set.seed(96); d <- make7(Sig, list(1:2, 2:3), c(300, 300))
  g <- q7(fit_covcomb(d$S, d$nu, n_factors = 1, se_method = "bootstrap",
                      control = list(bootstrap = list(B = 10, seed = 1))))
  expect_true(is.na(g$Sigma_se[1, 3]) && is.na(g$Sigma_se[3, 1]))
  expect_true(all(is.finite(diag(g$Sigma_se))))
})

test_that("bootstrap runs when a study has nu < |O_k| (T6 E)", {
  # 1.7.1 / bf1ee4a: rWishart stops with "inconsistent degrees of freedom and dimension".
  set.seed(66); d <- make7(rspd7(5), list(1:5, 2:5), c(3, 40))
  f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "bootstrap",
                      control = list(bootstrap = list(B = 10, seed = 1))))
  expect_true(all(is.finite(f$Sigma_se)))
  # non-integer nu <= |O_k| - 1: no Wishart distribution to simulate from, clear error
  d$nu["s1"] <- 2.5
  expect_error(q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "bootstrap",
                              control = list(bootstrap = list(B = 5, seed = 1)))), "no Wishart distribution")
})

test_that("bootstrap keeps non-converged replicates and reports them (T9 section 5)", {
  # 1.7.1: replicates that hit max_iter are dropped (a selected sample); all dropped -> error.
  set.seed(97); d <- make7(rspd7(5), sets_missing, rep(100, 6))
  f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "bootstrap",
                      control = list(max_iter = 2, bootstrap = list(B = 8, seed = 1))))
  expect_equal(f$bootstrap$successes, 8)
  expect_equal(f$bootstrap$not_converged, 8)
  expect_true(all(is.finite(f$Sigma_se)))
  expect_warning(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "bootstrap",
                             control = list(max_iter = 2, bootstrap = list(B = 8, seed = 1))),
                 "8 of 8 bootstrap replicates did not converge")
})

test_that("plug-in is described as an upper bound (alpha fixed), not as anti-conservative (T9 section 3)", {
  set.seed(98); d <- make7(rspd7(4), list(1:3, 2:4), c(100, 100))
  expect_message(suppressWarnings(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "plugin")), "upper bound")
  # the bound itself: plug-in >= information SE on every observed entry
  f <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "plugin"))
  g <- q7(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "information"))
  ok <- !is.na(g$Sigma_se)
  expect_true(all(f$Sigma_se[ok] >= g$Sigma_se[ok] * (1 - 1e-8)))
})
