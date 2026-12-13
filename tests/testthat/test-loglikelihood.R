test_that("complete-data likelihood agrees with its diagonal Wishart reference", {
  ids <- c("a", "b")
  S <- diag(c(2, 3))
  dimnames(S) <- list(ids, ids)
  nu <- 20
  fit <- fit_covcomb(list(one = S), c(one = nu),
                    n_factors = "free", se_method = "none")
  # At the MLE, W = nu * S and trace(S^-1 W) = 2 * nu.
  log_multigamma <- lgamma(nu / 2) + lgamma((nu - 1) / 2) + log(pi) / 2
  expected <- (nu - 3) / 2 * log(6 * nu^2) - nu -
    nu / 2 * log(6) - nu * log(2) - log_multigamma
  expect_equal(tail(fit$history$log_likelihood, 1), expected)
})

test_that("EM increases the observed likelihood within a fixed model", {
  A <- matrix(c(1, .45, .45, 1.5), 2, dimnames = list(c("a", "b"), c("a", "b")))
  B <- matrix(c(1.2, .35, .35, 1), 2, dimnames = list(c("b", "c"), c("b", "c")))
  S <- list(a = A, b = B)
  nu <- c(a = 40, b = 70)
  kernel <- function(Sigma) {
    sum(vapply(names(S), function(id) {
      block <- Sigma[rownames(S[[id]]), rownames(S[[id]]), drop = FALSE]
      -nu[[id]] / 2 * (as.numeric(determinant(block)$modulus) +
                       sum(diag(solve(block, S[[id]]))))
    }, numeric(1L)))
  }
  for (rank in list("free", 1L)) {
    fit_at <- function(iterations) suppressWarnings(suppressMessages(fit_covcomb(
      S, nu, n_factors = rank, se_method = "none", unobserved = "start",
      control = list(max_iter = iterations, n_check_starts = 0L)
    )))
    first <- fit_at(1)
    last <- fit_at(70)
    history <- last$history$log_likelihood
    expect_gt(length(history), 1)
    expect_true(all(diff(history) >= -1e-9))
    expect_equal(tail(history, 1) - history[1],
                 kernel(last$Sigma_hat) - kernel(first$Sigma_hat), tolerance = 1e-9)
  }
})
