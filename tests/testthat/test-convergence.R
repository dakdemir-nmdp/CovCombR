# P4 audit (2026-11-29): stopping rule, non-convergence, boundary fits, floors, alpha.
# References (theory/audit T3, T7): EM converges linearly, so the step size
# understates the distance to the fixed point by a factor 1/(1 - rate); a
# singular observed block means the fit is on the boundary and no interior
# maximiser was found; the model is scale-equivariant; alpha is identified only
# within connected components of the study graph.

ids5 <- paste0("v", 1:5)
d5 <- local({
  set.seed(3)
  Sig <- 0.5^abs(outer(1:5, 1:5, "-")); dimnames(Sig) <- list(ids5, ids5)
  osets <- list(a = 1:3, b = 3:5, c = c(1, 4, 5), d = c(2, 4, 5)); onu <- c(a = 40, b = 90, c = 60, d = 50)
  S <- lapply(names(osets), function(k) { o <- osets[[k]]; M <- stats::rWishart(1, onu[k], Sig[o, o])[, , 1] / onu[k]
    dimnames(M) <- list(ids5[o], ids5[o]); M })
  list(S = setNames(S, names(osets)), nu = onu)
})
fitq <- function(S, nu, ...) suppressWarnings(suppressMessages(
  fit_covcomb(S, nu, n_factors = "free", se_method = "none", ...)))
warnings_of <- function(expr) { w <- character()
  withCallingHandlers(suppressMessages(expr), warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  w }

test_that("default stop is within 10 x tol of the fixed point (distance, not step size)", {
  ref <- fitq(d5$S, d5$nu, control = list(tol = 1e-13, max_iter = 1e5))$Sigma_hat
  f <- fitq(d5$S, d5$nu)
  expect_true(f$convergence$converged)
  expect_lt(norm(f$Sigma_hat - ref, "F") / norm(ref, "F"), 1e-6)
})

test_that("reaching max_iter gives a warning", {
  w <- warnings_of(fit_covcomb(d5$S, d5$nu, n_factors = "free", se_method = "none", control = list(max_iter = 3)))
  expect_true(any(grepl("did not converge", w)))
})

test_that("eigenvalue floor is relative to the scale of the matrix", {
  A <- crossprod(matrix(c(2, 1, 0, 1, 3, 1, 0, 1, 2), 3))
  for (cc in c(1, 1e-12, 1e6)) {
    expect_equal(CovCombR:::.project_to_pd(cc * A, 1e-10) / cc, A, tolerance = 1e-10, info = paste(cc))
  }
})

test_that("free fit is scale-equivariant at covariances of 1e-12", {
  ref <- fitq(d5$S, d5$nu, control = list(tol = 1e-12, max_iter = 1e5))$Sigma_hat
  Sc <- lapply(d5$S, function(M) M * 1e-12)
  f <- fitq(Sc, d5$nu, control = list(tol = 1e-12, max_iter = 1e5))
  expect_equal(f$Sigma_hat / 1e-12, ref, tolerance = 1e-6)
})

test_that("singular observed blocks (no interior maximiser) are not reported as converged", {
  g <- paste0("L", 1:8)
  set.seed(3)
  grm <- function(m) { Z <- scale(matrix(stats::rbinom(8 * m, 2, .3), 8)); Z[is.nan(Z)] <- 0
    M <- tcrossprod(Z) / m; dimnames(M) <- list(g, g); M }
  G <- list(x = grm(200), y = grm(300))
  w <- warnings_of(f <- fit_covcomb(G, c(x = 200, y = 300), n_factors = "free", se_method = "none"))
  expect_false(f$convergence$converged)
  expect_true(isTRUE(f$convergence$boundary))
  expect_true(any(grepl("boundary", w)))
})

test_that("disconnected studies with estimated scales: warning names alpha", {
  set.seed(4)
  ids <- paste0("v", 1:4); Sig <- diag(4) + .3; dimnames(Sig) <- list(ids, ids)
  mk <- function(o, n) { M <- stats::rWishart(1, n, Sig[o, o])[, , 1] / n; dimnames(M) <- list(ids[o], ids[o]); M }
  S <- list(a = mk(1:2, 50), b = mk(3:4, 50), c = mk(1:2, 50))
  w <- warnings_of(fit_covcomb(S, c(a = 50, b = 50, c = 50), n_factors = "free", se_method = "none",
                               scale_method = "estimate"))
  expect_true(any(grepl("alpha", w) & grepl("component", w)))
})

test_that("with estimated scales the stop also covers alpha", {
  set.seed(5)
  ref <- fitq(d5$S, d5$nu, scale_method = "estimate", control = list(tol = 1e-13, max_iter = 1e5))
  f <- fitq(d5$S, d5$nu, scale_method = "estimate")
  expect_lt(max(abs(log(f$alpha_hat) - log(ref$alpha_hat))), 1e-6)
})
