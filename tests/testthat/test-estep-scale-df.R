# P3 audit (2026-11-29): E-step numerics and degrees-of-freedom conditions.
# References (derived; theory/audit T2, T6):
# - the model is scale-equivariant: fitting c*S gives c*Sigma_hat;
# - E[W_full | W_OO] = [[W, W B'], [B W, nu Delta + B W B']] with B = S_MO S_OO^-1;
# - the likelihood uses studies with the same observed set only through
#   sum nu_k S_k and sum nu_k, so no condition on a single nu_k can matter;
# - a maximiser need not exist when the pooled scatter of an observed set is
#   singular (T6, necessary condition).

vn <- function(i) paste0("V", i)
mk <- function(Sig, des, nu, seed) {
  set.seed(seed)
  S <- lapply(seq_along(des), function(k) { O <- des[[k]]
    W <- stats::rWishart(1, nu[k], Sig[O, O])[, , 1] / nu[k]; dimnames(W) <- list(vn(O), vn(O)); W })
  list(S = setNames(S, paste0("s", seq_along(des))), nu = setNames(nu, paste0("s", seq_along(des))))
}
fitq <- function(S, nu, ...) suppressWarnings(suppressMessages(
  fit_covcomb(S, nu, n_factors = "free", se_method = "none", ...)))
set.seed(11); L <- matrix(rnorm(8), 4); Sig4 <- L %*% t(L) + diag(4); dimnames(Sig4) <- list(vn(1:4), vn(1:4))
# every pair observed somewhere, but each study misses variables: the E-step is used
d <- mk(Sig4, list(1:3, 2:4, c(1, 4)), c(80, 80, 80), 1)

test_that("free fit is scale-equivariant down to covariances of 1e-8", {
  ref <- fitq(d$S, d$nu, control = list(max_iter = 5000, tol = 1e-12))$Sigma_hat
  for (cc in c(1e-8, 1e-4, 1e4)) {
    Sc <- lapply(d$S, function(M) M * cc)
    f <- fitq(Sc, d$nu, control = list(max_iter = 5000, tol = 1e-12))
    expect_equal(f$Sigma_hat / cc, ref, tolerance = 1e-6, info = paste("scale", cc))
  }
})

test_that("one E-step at small scale matches the closed form", {
  cc <- 1e-8
  Sig <- Sig4 * cc; O <- 1:2; M <- 3:4; nu <- 50
  set.seed(2); W <- stats::rWishart(1, nu, Sig[O, O])[, , 1]
  s <- list(O_k = O, M_k = M, W_k = W, nu = nu, alpha_k = 1)
  got <- CovCombR:::.e_step_k(Sig, s, ridge = 1e-8)
  B <- Sig[M, O] %*% solve(Sig[O, O]); D <- Sig[M, M] - B %*% Sig[O, M]
  ref <- matrix(0, 4, 4); ref[O, O] <- W; ref[M, O] <- B %*% W; ref[O, M] <- t(ref[M, O])
  ref[M, M] <- nu * D + B %*% W %*% t(B)
  expect_equal(unname(got), ref, tolerance = 1e-10)
})

test_that("studies with nu_k below their size are allowed; replicates equal the pooled study", {
  # three studies on V1..V4 with nu = 2 each (nu_k < |O_k| = 4), plus a study on V3..V5
  set.seed(3); L <- matrix(rnorm(10), 5); Sig5 <- L %*% t(L) + diag(5); dimnames(Sig5) <- list(vn(1:5), vn(1:5))
  # W = X'X with 2 observations (singular, rank 2): rWishart refuses nu < dim
  set.seed(4); R5 <- chol(Sig5)
  small <- lapply(1:3, function(k) { X <- matrix(rnorm(2 * 5), 2) %*% R5; W <- crossprod(X[, 1:4]) / 2
    dimnames(W) <- list(vn(1:4), vn(1:4)); W })
  big <- mk(Sig5, list(3:5), 100, 5)$S[[1]]
  rep3 <- list(S = list(s1 = small[[1]], s2 = small[[2]], s3 = small[[3]], s4 = big), nu = c(s1 = 2, s2 = 2, s3 = 2, s4 = 100))
  pooled <- list(S = list(p = Reduce(`+`, lapply(1:3, function(k) 2 * rep3$S[[k]])) / 6, s4 = rep3$S$s4),
                 nu = c(p = 6, s4 = 100))
  f1 <- fitq(rep3$S, rep3$nu, unobserved = "start", control = list(max_iter = 5000, tol = 1e-12))
  f2 <- fitq(pooled$S, pooled$nu, unobserved = "start", control = list(max_iter = 5000, tol = 1e-12))
  expect_equal(f1$Sigma_hat, f2$Sigma_hat, tolerance = 1e-8)
})

test_that("no 'rank-deficient' warning when nu_k < p", {
  d2 <- mk(Sig4, list(1:2, 2:4), c(3, 3), 5)
  w <- character()
  withCallingHandlers(suppressMessages(fit_covcomb(d2$S, d2$nu, n_factors = "free", se_method = "none")),
                      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("rank-deficient", w)))
})

test_that("singular pooled scatter of an observed set gives a warning; regular data do not", {
  # centre each study's matrix within the study: S 1 = 0, and no other study covers that set
  ctr <- function(M) { n <- nrow(M); J <- diag(n) - 1 / n; X <- J %*% M %*% J; dimnames(X) <- dimnames(M); (X + t(X)) / 2 }
  dc <- d; dc$S <- lapply(d$S, ctr)
  w <- character()
  withCallingHandlers(suppressMessages(fit_covcomb(dc$S, dc$nu, n_factors = "free", se_method = "none")),
                      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") },
                      error = function(e) NULL)
  expect_true(any(grepl("pooled", w)))
  w2 <- character()
  withCallingHandlers(suppressMessages(fit_covcomb(d$S, d$nu, n_factors = "free", se_method = "none")),
                      warning = function(cnd) { w2 <<- c(w2, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("pooled", w2)))
})
