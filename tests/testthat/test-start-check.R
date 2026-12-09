# P2 audit (2026-11-29): start dependence as an empirical identification check.
# Expected behaviour derived from the theory (T8): a 1-factor model on the chain
# {V1,V2},{V2,V3} does not identify sigma_13; a 2-factor model with one shared
# variable has two or more solutions; design B below is identified.

vn <- function(i) paste0("V", i)
sim_S <- function(Sig, des, nu, seed) {
  set.seed(seed)
  setNames(lapply(seq_along(des), function(k) { O <- des[[k]]
    W <- stats::rWishart(1, nu[k], Sig[O, O])[, , 1] / nu[k]; dimnames(W) <- list(vn(O), vn(O)); W }),
    paste0("s", seq_along(des)))
}
nuv <- function(nu) setNames(nu, paste0("s", seq_along(nu)))
quiet <- function(e) suppressMessages(e)

test_that("1-factor chain: sigma_13 is flagged as not determined by the data", {
  L <- c(.8, .7, .6); Sig <- L %o% L + diag(1 - L^2); dimnames(Sig) <- list(vn(1:3), vn(1:3))
  S <- sim_S(Sig, list(1:2, 2:3), c(200, 200), 7)
  expect_warning(f <- quiet(fit_fa_em(S, nuv(c(200, 200)), k = 1)), "starting value")
  expect_true(f$start_check$not_determined["V1", "V3"])
  expect_gt(f$start_check$spread["V1", "V3"], 0.05)
})

test_that("2 factors with one shared variable: flagged", {
  set.seed(1); p <- 8
  L <- matrix(rnorm(p * 2), p) * .8; Sig <- L %*% t(L) + diag(p) * .5; dimnames(Sig) <- list(vn(1:p), vn(1:p))
  S <- sim_S(Sig, list(1:5, 5:8), c(300, 300), 2)
  # With the default 4 starts this design is flagged in 17/20 simulated data sets
  # (audit_package/P2_rates_tol1e-2.log). On this data set EM needs ~15000
  # iterations; at max_iter = 500 the fits agree only because none has moved far.
  # The check must then say "inconclusive", never pass silently.
  expect_warning(f <- quiet(fit_fa_em(S, nuv(c(300, 300)), k = 2)), "starting value|inconclusive")
  expect_true(f$start_check$n_not_determined > 0 ||
                f$start_check$n_converged < f$start_check$n_starts)
})

test_that("identified design with never-observed pairs: no flag, no warning", {
  # V3 is never observed with V6, V7, V8, V9; one factor, studies of 5 with
  # odd cycles in the co-observation graph: identified (T8).
  set.seed(9); p <- 9
  L <- rnorm(p) * .8 + .3; Sig <- L %o% L + diag(p) * .5; dimnames(Sig) <- list(vn(1:p), vn(1:p))
  S <- sim_S(Sig, list(1:5, 4:8, c(1, 2, 7, 8, 9)), c(150, 150, 150), 9)
  expect_no_warning(f <- quiet(fit_fa_em(S, nuv(c(150, 150, 150)), k = 1)))
  expect_equal(f$start_check$n_not_determined, 0)
})

test_that("start check is reproducible and leaves the global RNG untouched", {
  L <- c(.8, .7, .6); Sig <- L %o% L + diag(1 - L^2); dimnames(Sig) <- list(vn(1:3), vn(1:3))
  S <- sim_S(Sig, list(1:2, 2:3), c(200, 200), 7)
  set.seed(42); before <- .Random.seed
  f1 <- suppressWarnings(quiet(fit_fa_em(S, nuv(c(200, 200)), k = 1)))
  expect_identical(.Random.seed, before)
  set.seed(7)
  f2 <- suppressWarnings(quiet(fit_fa_em(S, nuv(c(200, 200)), k = 1)))
  expect_identical(f1$start_check$spread, f2$start_check$spread)
})

test_that("n_check_starts = 0 disables the check", {
  L <- c(.8, .7, .6); Sig <- L %o% L + diag(1 - L^2); dimnames(Sig) <- list(vn(1:3), vn(1:3))
  S <- sim_S(Sig, list(1:2, 2:3), c(200, 200), 7)
  expect_no_warning(f <- quiet(fit_fa_em(S, nuv(c(200, 200)), k = 1, control = list(n_check_starts = 0))))
  expect_null(f$start_check)
})

test_that("fit_covcomb with a fixed k carries the check", {
  L <- c(.8, .7, .6); Sig <- L %o% L + diag(1 - L^2); dimnames(Sig) <- list(vn(1:3), vn(1:3))
  S <- sim_S(Sig, list(1:2, 2:3), c(200, 200), 7)
  expect_warning(f <- quiet(fit_covcomb(S, nuv(c(200, 200)), n_factors = 1, se_method = "none")), "starting value")
  expect_true(f$start_check$not_determined["V1", "V3"])
})
