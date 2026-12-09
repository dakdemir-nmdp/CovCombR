# P1 audit (2026-11-29): input handling. Each test states what the model requires;
# none of them uses the package's own output as the reference.

make_inputs <- function(seed = 1) {
  set.seed(seed)
  p <- 6; ids <- paste0("V", 1:p)
  L <- matrix(rnorm(p), p); Sig <- L %*% t(L) + diag(p); dimnames(Sig) <- list(ids, ids)
  mk <- function(O, n) { W <- stats::rWishart(1, n, Sig[O, O])[, , 1] / n; dimnames(W) <- list(ids[O], ids[O]); W }
  list(S = list(a = mk(1:4, 200), b = mk(3:6, 150)), nu = c(a = 200, b = 150), Sig = Sig, ids = ids)
}
fit_free <- function(S, nu, ...) suppressWarnings(suppressMessages(
  fit_covcomb(S, nu, se_method = "none", n_factors = "free", ...)))

test_that("a named init_sigma is matched by name, not by position", {
  d <- make_inputs()
  rev_ids <- rev(d$ids)
  f1 <- fit_free(d$S, d$nu, init_sigma = d$Sig)
  f2 <- fit_free(d$S, d$nu, init_sigma = d$Sig[rev_ids, rev_ids])
  # Never-observed entries depend on the start, so a positional match changes them.
  expect_equal(f2$Sigma_hat, f1$Sigma_hat, tolerance = 1e-8)
})

test_that("init_sigma with names that do not match the variables is rejected", {
  d <- make_inputs()
  X <- d$Sig; dimnames(X) <- list(paste0("W", 1:6), paste0("W", 1:6))
  expect_error(fit_free(d$S, d$nu, init_sigma = X), "init_sigma")
})

test_that("a duplicated variable name inside a study is rejected", {
  d <- make_inputs(); S <- d$S
  rownames(S$a)[2] <- colnames(S$a)[2] <- "V1"
  expect_error(fit_free(S, d$nu), "duplicated")
  expect_error(suppressWarnings(suppressMessages(fit_covcomb(S, d$nu, se_method = "none"))), "duplicated")
})

test_that("duplicated or empty study names are rejected", {
  d <- make_inputs(); S <- d$S
  names(S) <- c("a", "a")
  expect_error(fit_free(S, c(a = 200, a = 150)), "unique")
  names(S) <- c("a", "")
  expect_error(fit_free(S, c(a = 200, 150)), "name")
})

test_that("a study without row and column names is rejected with a clear message", {
  d <- make_inputs(); S <- d$S; dimnames(S$a) <- NULL
  expect_error(fit_free(S, d$nu), "names")
})

test_that("row and column names in a different order are aligned, not rejected", {
  d <- make_inputs(); S <- d$S
  o <- c(2, 1, 4, 3)
  S$a <- S$a[o, ]  # rows permuted, columns not: same matrix, different labelling of rows
  f0 <- fit_free(d$S, d$nu)
  f1 <- fit_free(S, d$nu)
  expect_equal(f1$Sigma_hat, f0$Sigma_hat, tolerance = 1e-10)
})

test_that("a non-symmetric study matrix is rejected", {
  d <- make_inputs(); S <- d$S
  S$a[1, 2] <- S$a[1, 2] + 0.5
  expect_error(fit_free(S, d$nu), "symmetric")
  expect_error(suppressWarnings(suppressMessages(fit_covcomb(S, d$nu, se_method = "none"))), "symmetric")
})

test_that("rounding-level asymmetry is accepted", {
  d <- make_inputs(); S <- d$S
  S$a[1, 2] <- S$a[1, 2] * (1 + 1e-12)
  expect_no_error(fit_free(S, d$nu))
})

test_that("non-positive variances and missing values are rejected", {
  d <- make_inputs(); S <- d$S
  S$a[1, 1] <- -1
  expect_error(fit_free(S, d$nu), "variance")
  S <- d$S; S$a[1, 2] <- S$a[2, 1] <- NA
  expect_error(fit_free(S, d$nu), "finite")
})

test_that("a data frame is accepted as a matrix", {
  d <- make_inputs(); S <- d$S
  S$a <- as.data.frame(S$a)
  expect_equal(fit_free(S, d$nu)$Sigma_hat, fit_free(d$S, d$nu)$Sigma_hat, tolerance = 1e-12)
})

test_that("nu with duplicated names is rejected", {
  d <- make_inputs()
  expect_error(fit_free(d$S, c(a = 200, a = 100, b = 150)), "unique")
})

test_that("fit_fa_em uses the same validation", {
  d <- make_inputs(); S <- d$S
  S$a[1, 2] <- S$a[1, 2] + 0.5
  expect_error(suppressWarnings(fit_fa_em(S, d$nu, k = 1)), "symmetric")
})
