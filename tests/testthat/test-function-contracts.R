contract_matrix <- function(x, ids) {
  matrix(x, length(ids), length(ids), dimnames = list(ids, ids))
}

contract_fit <- function(...) suppressMessages(suppressWarnings(fit_covcomb(...)))

test_that("validation aligns columns and weights before preprocessing", {
  a <- contract_matrix(c(2, .5, .5, 1), c("b", "a"))
  b <- contract_matrix(c(3, .75, .75, 1), c("c", "a"))
  valid <- .validate_inputs(list(x = a[, 2:1], y = b), c(y = 30, x = 10))
  expect_identical(valid$S_list$x, a)
  expect_identical(valid$nu, c(x = 10, y = 30))
  d <- .preprocess_data(valid$S_list, valid$nu, "none")
  expect_identical(d$all_ids, c("a", "b", "c"))
  expect_equal(d$samples$x$W_k, 10 * a)
  expect_equal(unname(d$samples$x$O_k), c(2, 1))
  expect_equal(unname(d$samples$x$M_k), 3)
  expect_equal(.compute_coverage(d), matrix(c(40, 10, 30, 10, 10, 0, 30, 0, 30), 3))
  expect_equal(.initialize_sigma(d, "avg_padded"),
               contract_matrix(c(1, .5, .75, .5, 2, 0, .75, 0, 3), letters[1:3]))
  expect_error(.validate_inputs(list(x = matrix(numeric(), 0, 0)), c(x = 10)), "nonempty")
  expect_error(.validate_fit_control(list(max_iter = 2, max_iter = 3)), "unique")
  expect_error(.validate_fit_control(list(n_check_starts = -1)), "nonnegative integer")
  expect_error(.validate_fit_control(list(tol = -1)), "nonnegative")
  expect_no_error(.validate_fit_control(list(tol = 0)))
  expect_identical(.positive_integer(4, "rank"), 4L)
})

test_that("linear algebra helpers satisfy solve and reconstruction identities", {
  S <- matrix(c(2, .4, .4, 1), 2)
  inv <- .safe_chol_inverse(S, return_chol = TRUE)
  expect_equal(inv$ridge_used, 0)
  expect_equal(inv$inverse %*% S, diag(2))
  expect_equal(crossprod(inv$chol), S)
  singular <- matrix(1, 2, 2)
  reg <- .safe_chol_inverse(singular, ridge = .01, return_chol = TRUE)
  expect_gt(reg$ridge_used, 0)
  expect_equal(reg$inverse %*% (singular + diag(reg$ridge_used, 2)), diag(2))
  root <- matrix_sqrt(S)
  expect_equal(root %*% root, S)
  expect_equal(matrix_sqrt(matrix(4)), matrix(2))
  expect_equal(matrix_sqrt(singular) %*% matrix_sqrt(singular), singular)
  expect_error(matrix_sqrt(diag(c(1, -1))), "positive semidefinite")
  A <- matrix(c(2, 2, 0, 1), 2)
  expect_equal(.symmetrize(A)[1, 2], 1)
  expect_true(all(eigen(.project_to_pd(-S), symmetric = TRUE)$values > 0))
  expect_equal(.relative_covariance_change(2 * S, S, matrix(TRUE, 2, 2)), 1)
  expect_true(.linear_convergence_check(c(.01, .001, .0001), tol = .01)$converged)
  expect_false(.linear_convergence_check(c(.01, .01, .01), tol = .01)$converged)
})

test_that("E step and maximum determinant completion solve independent conditional cases", {
  S <- matrix(c(1, .6, .3, .6, 1, .5, .3, .5, 1), 3)
  completed <- .maxdet_completion(S, list(1:2, 2:3))
  expect_equal(completed[1, 3], .3, tolerance = 1e-8)
  expect_equal(solve(completed)[1, 3], 0, tolerance = 1e-8)
  study <- list(O_k = 2L, M_k = c(1L, 3L), W_k = matrix(9), nu = 5, alpha_k = 2)
  res <- .e_step_k(S, study, ridge = 0)
  # Conditional regression gives X_1 | X_2 = .6 X_2 with residual variance 1.28.
  expect_equal(res[1, 1], 5 * 1.28 + .6^2 * 9)
  expect_equal(res[2, 1], 5.4)
  expect_equal(res[2, 2], 9)
})

test_that("M-step and scale updates preserve the complete-data reference", {
  S <- contract_matrix(c(2, .5, .5, 1), letters[1:2])
  d <- .preprocess_data(list(a = S, b = 4 * S), c(a = 10, b = 20), "none")
  step <- .m_step(lapply(d$samples, `[[`, "W_k"), d, S)
  expect_equal(step$sigma_new, 3 * S)
  scales <- .update_alpha(S, d)
  expect_equal(scales$g, 2)
  expect_equal(vapply(scales$internal_data$samples, `[[`, numeric(1), "alpha_k"),
               c(a = .5, b = 2))
  expect_false(.on_boundary(S, d, 1e-8))
  expect_true(.on_boundary(matrix(1, 2, 2), d, 1e-8))
  expect_false(.check_pooled_rank(d)$unbounded)
})

test_that("Wishart density conditions and scalar draw respect their support", {
  expect_true(.wishart_density_exists(diag(2), 2))
  expect_false(.wishart_density_exists(diag(2), 1))
  expect_false(.wishart_density_exists(matrix(1, 2, 2), 4))
  expect_warning(.loglik_omitted_warning("a"), "Singular S_k")
  expect_no_warning(.loglik_omitted_warning(character()))
  set.seed(51)
  expect_identical(dim(.r_wishart(5, matrix(2))), c(1L, 1L))
  draw <- .r_wishart(1, diag(3))
  expect_equal(qr(draw)$rank, 1L)
  fractional <- .r_wishart(2.5, diag(3))
  expect_true(all(eigen(fractional, symmetric = TRUE)$values > 0))
  expect_error(.r_wishart(1.5, diag(3), "platform"), "no Wishart distribution")
})

test_that("identified coordinates and diagnostics agree with graph structure", {
  ids <- letters[1:4]
  S <- list(a = contract_matrix(diag(3), ids[1:3]), b = contract_matrix(diag(2), ids[3:4]))
  r <- identifiability_report(S, n_factors = "free")
  expect_equal(r$n_unidentified_pairs, 2)
  expect_equal(r$n_components, 1)
  expect_identical(r$status["a", "d"], "not identified")
  expect_equal(.ident_counts(r$status)[["n_not_identified"]], 2)
  expect_equal(.unidentified_from_coverage(r$co_observation, ids)$fraction, 1/3)
  expect_match(.format_pairs(r$unidentified_pairs, 1), "a~d, ...", fixed = TRUE)
  expect_identical(.check_graph_connectivity(4, list(1:2, 3:4))$num_components, 2L)
  expect_equal(.k_max(6), 3)
  expect_true(.is_free_model(NULL))
  expect_false(.is_free_model(1))
  expect_output(print(r, max_pairs = 1), "1 more")
  expect_error(identifiability_report(S, n_factors = 1.1), "positive integer")
  one <- identifiability_report(list(a = contract_matrix(2, "a")), n_factors = "free")
  expect_equal(one$n_total_pairs, 0)
  set.seed(32)
  saved <- .Random.seed
  expect_equal(qr(.generic_loadings(18, 7))$rank, 7)
  expect_identical(.Random.seed, saved)
})

test_that("likelihood and information derivatives match a scalar closed form", {
  S <- contract_matrix(2, "a")
  studies <- list(x = S, y = S)
  nu <- c(x = 10, y = 20)
  d <- .preprocess_data(studies, nu, "none")
  theta <- sigma_to_logchol(S)
  expect_equal(logchol_to_sigma(theta), unname(S))
  expect_equal(jacobian_logchol_to_sigma(theta), matrix(4), tolerance = 1e-7)
  expect_equal(compute_complete_data_info(theta, d), matrix(60), tolerance = 3e-4)
  expect_equal(compute_em_rate_matrix(theta, studies, nu, "none", "geometric"), matrix(0))
  expect_equal(em_map_one_step(theta + .2, studies, nu, "none", "geometric"), theta)
  expect_equal(as.numeric(.compute_loglik(S, d)),
               sum(stats::dgamma(nu * 2, shape = nu / 2, scale = 4, log = TRUE)))
  expected_se <- 2 * sqrt(2/30)
  expect_equal(compute_se_information(S, S_list = studies, nu = nu)$Sigma_se[[1]], expected_se)
  expect_equal(compute_se_plugin(S, matrix(30))[[1]], expected_se)
  f <- fit_covcomb(studies, nu, n_factors = "free", se_method = "none")
  sem <- compute_se_sem(f, studies, nu)
  expect_equal(sem$Sigma_se[[1]], expected_se, tolerance = 3e-4)

  boot <- compute_se_bootstrap(studies, nu, Sigma_hat = S,
                         bootstrap_ctrl = list(B = 6, seed = 91, retain_samples = TRUE))
  expect_equal(boot$meta$successes, 6)
  expect_equal(boot$Sigma_se[[1]], stats::sd(boot$samples[1, 1, ]))
  expect_error(compute_se_bootstrap(studies, nu, Sigma_hat = S,
                                   bootstrap_ctrl = list(B = 1.2)), "positive integer")
})

test_that("fit outputs and model comparisons retain their documented contracts", {
  S <- contract_matrix(c(2, .4, .4, 1), letters[1:2])
  study <- list(a = S, b = 2 * S)
  nu <- c(a = 100, b = 100)
  fixed <- fit_covcomb(study, nu, n_factors = "free", se_method = "none")
  scaled <- fit_covcomb(study, nu, n_factors = "free", scale_method = "estimate", se_method = "none")
  expect_identical(coef(fixed), fixed$Sigma_hat)
  expect_identical(fitted(fixed), fixed$S_hat)
  expect_output(summary(fixed), "Eigenvalue spectrum")
  expect_output(print(scaled), "Estimated scale factors")
  expect_equal(.n_params(fixed), 3)
  expect_true(.same_degrees_of_freedom(nu, rev(nu)))
  expect_false(.same_degrees_of_freedom(nu, c(a = 105, b = 95)))
  comparison <- compare_models(fixed, scaled)
  expect_equal(comparison$df, 1)
  expect_equal(comparison$chi_square_stat, -2 * comparison$log_likelihood_diff)
  expect_equal(comparison$p_value,
               stats::pchisq(comparison$chi_square_stat, 1, lower.tail = FALSE))
  scaled$convergence$converged <- FALSE
  expect_true(is.na(compare_models(fixed, scaled)$p_value))
  expect_true(is.na(compare_models(fixed, scaled)$chi_square_stat))
  fake <- list(Sigma_hat = diag(2), convergence = list(unbounded = TRUE),
               history = data.frame(log_likelihood = -4))
  class(fake) <- "covcomb"
  expect_true(is.na(compute_aic(fake)))
  expect_true(is.na(compute_bic(fake, nu)))
  expect_error(compare_models(fixed, fake, "AIC"), "finite information criteria")

  attached <- .attach_se(fixed, "information", study, nu, "none", "geometric",
                         "identity", list(), list(), matrix(sum(nu), 2, 2))
  expect_gt(attached$Sigma_se["a", "b"], 0)
})

test_that("auto-selection chooses an eligible row and start checks preserve RNG", {
  L <- c(.8, .6, .55, .65, .7)
  S <- contract_matrix(tcrossprod(L) + diag(1 - L^2), letters[1:5])
  samples <- list(a = S[1:4, 1:4], b = S[2:5, 2:5])
  nu <- c(a = 90, b = 100)
  controls <- list(max_iter = 80L, n_check_starts = 1L, tol = 1e-5)
  set.seed(13)
  saved <- .Random.seed
  auto <- contract_fit(samples, nu, n_factors = "auto", se_method = "none", control = controls)
  selected <- auto$ic_table[auto$ic_table$selected, ]
  expect_true(selected$eligible)
  expect_equal(selected$BIC, min(auto$ic_table$BIC[auto$ic_table$eligible]))
  d <- .preprocess_data(samples, nu, "none")
  start <- suppressWarnings(fit_fa_em(samples, nu, 1,
                       control = list(max_iter = 80L, n_check_starts = 0L, tol = 1e-5)))
  refit <- suppressWarnings(.start_check(start, samples, nu, 1, "none", "geometric",
              controls, list(max_iter = 80L, n_check_starts = 1L,
                             check_seed = 1L, check_tol = .01, check_ll_tol = .05), d))
  expect_equal(refit$start_check$n_starts, 2)
  expect_identical(.Random.seed, saved)
})
