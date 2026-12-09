# Audit step P5 (2026-11-29): factor-model fit. Theory: theory/audit/T4_factor_mstep.md,
# T7_scale.md section 8 (ECME alpha update), T3 section 5 / P4 (stopping rule, floors).

vn5 <- function(i) paste0("V", i)
p5_data <- function(sets, nu, Sig, seed, sc = 1, scales = rep(1, length(sets))) {
  set.seed(seed)
  S <- Map(function(o, n, a) {
    X <- matrix(rnorm(n * length(o)), n) %*% chol(Sig[o, o])
    W <- a * sc * crossprod(X) / n; dimnames(W) <- list(vn5(o), vn5(o)); W
  }, sets, nu, scales)
  names(S) <- paste0("s", seq_along(sets))
  list(S = S, nu = setNames(nu, names(S)))
}
p5_sigma <- function(p, seed) {
  set.seed(seed); L <- matrix(rnorm(p * 2), p); Sig <- L %*% t(L) + diag(.3, p)
  dimnames(Sig) <- list(vn5(1:p), vn5(1:p)); Sig
}
p5_warnings <- function(expr) {
  w <- character()
  val <- withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  list(value = val, warnings = w)
}
q5 <- function(e) suppressWarnings(suppressMessages(e))
no_check <- list(n_check_starts = 0L)

test_that("factor fit with estimated scales is stationary in alpha (ECME update)", {
  # d loglik / d log alpha_k = (nu_k / 2) (tr(Sigma_OO^{-1} S_k) / alpha_k - |O_k|) = 0 at the MLE.
  # 1.7.1 updates alpha from the unrestricted T / N, not from the factor Sigma (T4 section 5).
  Sig <- p5_sigma(5, 11)
  d <- p5_data(list(1:4, 2:5, c(1, 2, 4, 5)), c(80, 120, 100), Sig, 12, scales = c(.7, 1, 1.4))
  for (k in 1:2) {
    f <- q5(fit_fa_em(d$S, d$nu, k = k, scale_method = "estimate",
                      control = c(no_check, list(tol = 1e-12, max_iter = 5000))))
    score <- sapply(names(d$S), function(id) {
      o <- rownames(d$S[[id]])
      sum(solve(f$Sigma_hat[o, o]) * d$S[[id]]) / f$alpha_hat[[id]] / length(o) - 1
    })
    expect_lt(max(abs(score)), 1e-6)
  }
})

test_that("free fit with estimated scales stays stationary in alpha", {
  Sig <- p5_sigma(5, 11)
  d <- p5_data(list(1:4, 2:5, c(1, 2, 4, 5)), c(80, 120, 100), Sig, 12, scales = c(.7, 1, 1.4))
  f <- q5(fit_covcomb(d$S, d$nu, n_factors = "free", scale_method = "estimate", se_method = "none",
                      control = list(tol = 1e-12, max_iter = 5000)))
  score <- sapply(names(d$S), function(id) {
    o <- rownames(d$S[[id]])
    sum(solve(f$Sigma_hat[o, o]) * d$S[[id]]) / f$alpha_hat[[id]] / length(o) - 1
  })
  expect_lt(max(abs(score)), 1e-6)
})

test_that("factor fit stops close to the fixed point, not on step size", {
  # One-factor truth, uniquenesses 0.4 to 0.7 (no boundary). Step-size rule (70dd4f2):
  # converged at 8.8 x tol from the answer; seeds 1-6 gave 5.4 to 10.2 x tol.
  lam <- c(.9, .8, .7, .6, .5)
  Sig <- lam %o% lam + diag(c(.4, .5, .5, .6, .7)); dimnames(Sig) <- list(vn5(1:5), vn5(1:5))
  d <- p5_data(list(1:3, 3:5, c(1, 4, 5), c(2, 4, 5)), rep(60, 4), Sig, 1)
  f <- q5(fit_fa_em(d$S, d$nu, k = 1, control = no_check))
  r <- q5(fit_fa_em(d$S, d$nu, k = 1, control = c(no_check, list(tol = 1e-13, max_iter = 4000))))
  expect_true(r$convergence$converged)
  expect_true(f$convergence$converged)
  dist <- norm(f$Sigma_hat - r$Sigma_hat, "F") / norm(r$Sigma_hat, "F")
  expect_lt(dist, 2 * 1e-7)
  expect_true(all(c("rate", "est_distance") %in% names(f$convergence)))
})

test_that("a fit at a Heywood boundary converges to the bound and is reported", {
  # Psi_V4 -> 0. 70dd4f2 (absolute floor 1e-8): "converged" after 266 iterations, 1.5e-4
  # from the fit after 4000 iterations, which is itself still moving (sublinear EM).
  # With the factanal-style bound (Psi >= 0.005 x variance) the fit converges at the bound.
  d <- p5_data(list(1:3, 3:5, c(1, 4, 5), c(2, 4, 5)), rep(60, 4), p5_sigma(5, 1), 3)
  r <- p5_warnings(fit_fa_em(d$S, d$nu, k = 1, control = no_check))
  ref <- q5(fit_fa_em(d$S, d$nu, k = 1, control = c(no_check, list(tol = 1e-13, max_iter = 4000))))
  expect_true(r$value$convergence$converged)
  expect_true(ref$convergence$converged)
  expect_identical(r$value$convergence$heywood, "V4")
  expect_true(any(grepl("Heywood", r$warnings)))
  expect_lt(norm(r$value$Sigma_hat - ref$Sigma_hat, "F") / norm(ref$Sigma_hat, "F"), 2 * 1e-7)
})

test_that("factor fit warns when max_iter is reached", {
  d <- p5_data(list(1:3, 3:5, c(1, 4, 5), c(2, 4, 5)), rep(60, 4), p5_sigma(5, 1), 3)
  r <- p5_warnings(fit_fa_em(d$S, d$nu, k = 1, control = c(no_check, list(max_iter = 3))))
  expect_false(r$value$convergence$converged)
  expect_true(any(grepl("did not converge", r$warnings)))
  r2 <- p5_warnings(fit_covcomb(d$S, d$nu, n_factors = 1, se_method = "none",
                                control = c(no_check, list(max_iter = 3))))
  expect_true(any(grepl("did not converge", r2$warnings)))
})

test_that("factor fit is scale equivariant (relative Psi floor)", {
  # 1.7.1 (after P3): relative change 0.19 at 1e-8 and 3e3 at 1e-12 from the absolute Psi floor.
  d <- p5_data(list(1:3, 3:5, c(1, 4, 5), c(2, 4, 5)), rep(60, 4), p5_sigma(5, 1), 3)
  ctl <- c(no_check, list(tol = 1e-12, max_iter = 300))  # the EM path itself is equivariant
  a <- q5(fit_fa_em(d$S, d$nu, k = 1, control = ctl))
  for (sc in c(1e-8, 1e-12)) {
    b <- q5(fit_fa_em(lapply(d$S, `*`, sc), d$nu, k = 1, control = ctl))
    expect_lt(max(abs(b$Sigma_hat / sc - a$Sigma_hat)) / max(abs(a$Sigma_hat)), 1e-6)
  }
})

test_that("a Heywood case (unique variance going to zero) is reported", {
  # Exact one-factor matrix with Psi_1 = 0. 1.7.1 stops at Psi_1 = 0.002, says converged, no warning.
  lam <- c(1, .8, .7, .6)
  Sh <- lam %o% lam + diag(c(0, .36, .51, .64)); dimnames(Sh) <- list(vn5(1:4), vn5(1:4))
  r <- p5_warnings(fit_fa_em(list(a = Sh), c(a = 100), k = 1))
  expect_true(any(grepl("Heywood", r$warnings)))
  expect_true(r$value$convergence$converged)
  expect_identical(r$value$convergence$heywood, "V1")
  expect_equal(unname(r$value$Psi_hat[1] / r$value$Sigma_hat[1, 1]), 0.005, tolerance = 0.02)
  # same at a small scale: the bound is relative
  r2 <- p5_warnings(fit_fa_em(list(a = Sh * 1e-6), c(a = 100), k = 1))
  expect_identical(r2$value$convergence$heywood, "V1")
  expect_equal(r2$value$Psi_hat / 1e-6, r$value$Psi_hat, tolerance = 1e-8)
})

test_that("auto reports which candidates converged and warns about non-converged ones", {
  d <- p5_data(list(1:3, 3:5, c(1, 4, 5), c(2, 4, 5)), rep(60, 4), p5_sigma(5, 1), 3)
  r <- p5_warnings(fit_covcomb(d$S, d$nu, n_factors = "auto", se_method = "none",
                               control = list(max_iter = 3, n_check_starts = 0L)))
  expect_true("converged" %in% names(r$value$ic_table))
  expect_false(any(r$value$ic_table$converged))
  expect_true(any(grepl("candidate", r$warnings) & grepl("converge", r$warnings)))
})
