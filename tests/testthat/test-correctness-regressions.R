audit_cov <- function(values, ids) {
  matrix(values, length(ids), length(ids), dimnames = list(ids, ids))
}

audit_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

test_that("factor dimension is generic at ranks five and six", {
  set.seed(12)
  rng <- .Random.seed
  for (k in 5:6) {
    p <- 18L
    expect_equal(as.numeric(.n_params_identified(matrix(TRUE, p, p), k)),
                 p + p * k - k * (k - 1) / 2)
  }
  expect_identical(.Random.seed, rng)
  L <- matrix(rnorm(90), 18)
  S <- audit_cov(tcrossprod(L) + diag(18), sprintf("v%02d", 1:18))
  f <- audit_quiet(fit_fa_em(list(a = S, b = S), c(a = 20, b = 30), 5,
                             control = list(max_iter = 1)))
  expect_equal(f$n_params, 98)
  expect_equal(compute_aic(f), -2 * tail(f$history$log_likelihood, 1) + 196)
})

test_that("materially indefinite inputs fail and valid singular matrices pass", {
  bad <- audit_cov(c(1, 2, 2, 1), letters[1:2])
  psd <- audit_cov(c(1, -1, -1, 1), letters[1:2])
  full <- audit_cov(diag(2), letters[1:2])
  nu <- c(a = 20, b = 30)
  expect_error(fit_covcomb(list(a = bad, b = full), nu), "positive semidefinite")
  expect_error(fit_fa_em(list(a = bad, b = full), nu, 1), "positive semidefinite")
  f <- audit_quiet(fit_covcomb(list(a = psd, b = full), nu, n_factors = "free",
                             se_method = "none"))
  expect_true(f$convergence$converged)
  expect_equal(f$Sigma_hat, (20 * psd + 30 * full) / 50)
})

test_that("a confined scatter null direction excludes a converged free MLE", {
  a <- audit_cov(diag(3) - matrix(1/3, 3, 3), letters[1:3])
  b <- audit_cov(diag(3), letters[2:4])
  f <- audit_quiet(fit_covcomb(list(a = a, b = b), c(a = 50, b = 50),
                             n_factors = "free", se_method = "plugin", unobserved = "maxdet"))
  expect_true(f$convergence$unbounded)
  expect_false(f$convergence$converged)
  expect_null(f$Sigma_se)
  expect_identical(f$unobserved, "na")

  d <- audit_cov(diag(4), letters[1:4])
  regular <- audit_quiet(fit_covcomb(list(a = a, b = b, d = d),
                                    c(a = 50, b = 50, d = 100),
                                    n_factors = "free", se_method = "none"))
  expect_false(regular$convergence$unbounded)
  expect_true(regular$convergence$converged)
})

test_that("convergence is invariant to rescaling covariance and start", {
  a <- audit_cov(c(2, .4, .4, 1), c("a", "b"))
  b <- audit_cov(c(2, .7, .7, 1), c("b", "c"))
  S <- list(a = a, b = b)
  estimate <- function(S, start) audit_quiet(fit_covcomb(S, c(a = 100, b = 100),
                   init_sigma = start, n_factors = "free", se_method = "none"))
  large <- estimate(S, diag(3))
  small <- estimate(lapply(S, `*`, 1e-32), 1e-32 * diag(3))
  expect_true(small$convergence$converged)
  expect_equal(small$Sigma_hat / 1e-32, large$Sigma_hat, tolerance = 1e-7)
  expect_equal(small$convergence$iterations, large$convergence$iterations)
})

test_that("rank and iteration controls reject invalid values before fitting", {
  S <- list(a = audit_cov(diag(2), letters[1:2]))
  nu <- c(a = 20)
  for (k in list(1.9, 0, NA_real_, Inf, c(1, 2))) {
    expect_error(fit_covcomb(S, nu, n_factors = k), "positive integer")
    expect_error(fit_fa_em(S, nu, k), "positive integer")
  }
  for (max_iter in list(0, -1, 1.5, Inf)) {
    expect_error(fit_covcomb(S, nu, control = list(max_iter = max_iter)), "max_iter")
    expect_error(fit_fa_em(S, nu, 1, control = list(max_iter = max_iter)), "max_iter")
  }
})

test_that("a fitted zero loading cannot connect active factor blocks", {
  sets <- list(c(1L, 2L, 3L), c(2L, 4L, 5L))
  L <- matrix(c(.8, 0, .6, .75, .65), 5, 1)
  other <- L
  other[4:5, ] <- -other[4:5, ]
  for (o in sets) expect_equal(tcrossprod(L[o, , drop = FALSE]),
                               tcrossprod(other[o, , drop = FALSE]))
  expect_identical(.ident_status(sets, 5, 1)[1, 4], "identified")
  expect_identical(.ident_status(sets, 5, 1, Lambda = L)[1, 4], "not identified")
})

test_that("a scalar Wishart draw retains dimensions throughout bootstrap", {
  S <- list(a = audit_cov(2, "a"), b = audit_cov(3, "a"))
  f <- fit_covcomb(S, c(a = 20, b = 30), n_factors = "free", se_method = "bootstrap",
                   control = list(bootstrap = list(B = 12, seed = 45, retain_samples = TRUE)))
  expect_equal(dim(f$Sigma_se), c(1L, 1L))
  expect_gt(f$Sigma_se[[1]], 0)
  expect_equal(dim(f$bootstrap_samples), c(1L, 1L, 12L))
})

test_that("BIC and model comparison validate fitted study degrees of freedom", {
  S <- list(a = audit_cov(diag(2), letters[1:2]), b = audit_cov(2 * diag(2), letters[1:2]))
  nu <- c(a = 20, b = 30)
  f <- fit_covcomb(S, nu, n_factors = "free", se_method = "none")
  g <- fit_covcomb(S, 2 * nu, n_factors = "free", se_method = "none")
  expect_equal(compute_bic(f, rev(nu)), compute_bic(f, nu))
  expect_error(compute_bic(f, 2 * nu), "used to fit")
  expect_error(compute_bic(f, c(nu, unused = 1000)), "used to fit")
  expect_error(compare_models(f, g), "same degrees of freedom")
})

test_that("auto selected row describes the returned fit after its start check", {
  set.seed(19)
  L <- matrix(rnorm(18), 6)
  W <- audit_cov(tcrossprod(L) + diag(6), letters[1:6])
  S <- list(a = W[1:4, 1:4], b = W[3:6, 3:6])
  nu <- c(a = 100, b = 100)
  f <- audit_quiet(fit_covcomb(S, nu, n_factors = "auto", se_method = "none",
                             control = list(max_iter = 8)))
  row <- f$ic_table[f$ic_table$selected, ]
  expect_equal(row$loglik, tail(f$history$log_likelihood, 1))
  expect_equal(row$AIC, compute_aic(f))
  expect_equal(row$BIC, compute_bic(f, nu))
  expect_identical(row$converged, f$convergence$converged)
})

test_that("single fully observed study has an identified free covariance and S3 methods", {
  S <- audit_cov(c(2, .3, .3, 1), letters[1:2])
  expect_no_warning(f <- fit_covcomb(list(a = S), c(a = 20),
                                    n_factors = "free", se_method = "none"))
  expect_equal(coef(f), S)
  expect_equal(fitted(f), S)
  expect_output(print(f), "Status: converged")
  expect_output(summary(f), "All variable pairs are jointly observed")
  invisible(capture.output(printed <- withVisible(print(f))))
  expect_false(printed$visible)
  expect_identical(printed$value, f)
  report <- identifiability_report(list(a = S), n_factors = "free")
  expect_output(print(report), "Every variable pair is jointly observed")
})

test_that("SEM Q is finite for singular scatter because its determinant is constant", {
  a <- audit_cov(c(1, 1, 1, 1), letters[1:2])
  d <- .preprocess_data(list(a = a), c(a = 3), "none")
  q <- compute_Q_function(rep(0, 3), rep(0, 3), d)
  expect_equal(q, -3)
})

test_that("factor likelihood and returned covariance describe the same iterate", {
  S <- audit_cov(diag(c(100, 1, .1)), letters[1:3])
  blocks <- list(a = S, b = S)
  nu <- c(a = 20, b = 30)
  f <- audit_quiet(fit_fa_em(blocks, nu, 1, control = list(min_eigen = .1, max_iter = 5)))
  expect_equal(unname(f$Sigma_hat), tcrossprod(unname(f$Lambda_hat)) + diag(f$Psi_hat))
  d <- .preprocess_data(blocks, nu, "none")
  expect_equal(tail(f$history$log_likelihood, 1), as.numeric(.compute_loglik(f$Sigma_hat, d)))
})

test_that("unbounded likelihood may require a combination of null vectors", {
  contrast <- diag(2) - matrix(.5, 2, 2)
  A <- matrix(0, 4, 4)
  A[1:2, 1:2] <- A[3:4, 3:4] <- contrast
  S <- list(a = audit_cov(A, letters[1:4]),
            b = audit_cov(diag(2), letters[1:2]),
            c = audit_cov(diag(2), letters[3:4]))
  d <- .preprocess_data(S, c(a = 10, b = 20, c = 30), "none")
  expect_true(audit_quiet(.check_pooled_rank(d))$unbounded)
})

test_that("two-factor anchor must survive deletion of each row", {
  L <- rbind(c(.5, 0), c(.7, 0), c(0, .6), c(.8, 0), c(0, .5), c(0, .4))
  alternative <- L
  alternative[5L, 2L] <- L[5L, 2L] * 1.1
  alternative[c(3L, 6L), 2L] <- L[c(3L, 6L), 2L] / 1.1
  obs <- list(1:5, c(4L, 5L, 6L))
  a <- tcrossprod(L)
  b <- tcrossprod(alternative)
  diag(a) <- diag(b) <- 1
  for (i in obs) expect_equal(a[i, i], b[i, i])
  expect_gt(abs(a[3, 6] - b[3, 6]), .01)
  expect_false(.has_row_deletion_rank(L[1:5, ], 1e-6))
  expect_true(.has_row_deletion_rank(cbind(1, 1:5), 1e-6))
  expect_identical(.ident_status(obs, 6, 2, Lambda = L)[3, 6], "not established")
})
