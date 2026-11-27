test_that(".e_step_k() missing block is unbiased: E over W_OO equals nu * Sigma_MM", {
  Sigma <- 0.5 * diag(6) + 0.5
  O <- 1:4
  M <- 5:6
  nu <- 10
  # E[W_OO] = nu * Sigma_OO and the E-step is linear in W_OO, so plugging in
  # the expectation must return nu * Sigma exactly on the missing block.
  s <- list(O_k = O, M_k = M, W_k = nu * Sigma[O, O], nu = nu, alpha_k = 1)
  W_tilde <- suppressWarnings(.e_step_k(Sigma, s, ridge = 0))
  expect_equal(W_tilde[M, M], nu * Sigma[M, M], tolerance = 1e-8)
})

test_that('n_factors = "free" is accepted, as documented', {
  v <- paste0("v", 1:4)
  S <- 0.5 * diag(4) + 0.5
  dimnames(S) <- list(v, v)
  S_list <- list(a = S[1:3, 1:3], b = S[2:4, 2:4])
  nu <- c(a = 50, b = 50)
  f1 <- suppressWarnings(fit_covcomb(S_list, nu, n_factors = "free", se_method = "none"))
  f2 <- suppressWarnings(fit_covcomb(S_list, nu, n_factors = NULL, se_method = "none"))
  expect_equal(f1$Sigma_hat, f2$Sigma_hat)
})
