# Reference data sets with known answers (audit step F1).
# Answers are computed in base R by data-raw/reference_cases.R (closed forms or noise-free inputs); see that
# file for each case. These tests are fast and deterministic and run on every change (R CMD check, CI).

ref <- readRDS(test_path("fixtures", "reference_cases.rds"))

fit_ref <- function(case, ...) {
  # Free model: tight tolerance (fast). Factor model: default tolerance (error ~1e-7 here) and no multi-start
  # check, which is tested elsewhere and takes >90% of the time.
  ctl <- if (is.null(case$args$n_factors)) list(max_iter = 20000, tol = 1e-12) else list(n_check_starts = 0L)
  a <- utils::modifyList(c(list(S_list = case$S_list, nu = case$nu, se_method = "none", control = ctl),
                           case$args), list(...))
  if (is.null(a$n_factors)) a$n_factors <- "free"
  suppressWarnings(do.call(fit_covcomb, a))
}
same_entries <- function(fit, expected, tol) {
  H <- fit$Sigma_hat[rownames(expected), colnames(expected)]
  expect_identical(is.na(H), is.na(expected))
  expect_lt(max(abs(H - expected), na.rm = TRUE), tol)
}

test_that("R1: complete data, unequal nu: the nu-weighted pooled matrix", {
  same_entries(fit_ref(ref$R1_complete), ref$R1_complete$expected, 1e-10)
})

test_that("R2: monotone design, two studies: closed-form MLE", {
  same_entries(fit_ref(ref$R2_monotone2), ref$R2_monotone2$expected, 1e-7)
})

test_that("R3: monotone design, three nested studies: closed-form MLE", {
  same_entries(fit_ref(ref$R3_monotone3), ref$R3_monotone3$expected, 1e-7)
})

test_that("R4: chain design: identified entries exact; Sigma_13 NA, or the max-det value", {
  same_entries(fit_ref(ref$R4_chain_na), ref$R4_chain_na$expected, 1e-7)
  same_entries(fit_ref(ref$R4_chain_maxdet), ref$R4_chain_maxdet$expected, 1e-7)
})

test_that("R5: one common nu: the MLE does not depend on nu", {
  f1 <- fit_ref(ref$R5_common_nu_10); f2 <- fit_ref(ref$R5_common_nu_10000)
  same_entries(f1, ref$R5_common_nu_10$expected, 1e-7)
  same_entries(f2, ref$R5_common_nu_10000$expected, 1e-7)
  expect_lt(max(abs(f1$Sigma_hat - f2$Sigma_hat)), 1e-7)
})

test_that("R6: scale factors, noise-free: alpha_k Sigma_hat = c_k Sigma on each study", {
  case <- ref$R6_scale; f <- fit_ref(case)
  for (k in names(case$S_list)) {
    O <- rownames(case$S_list[[k]])
    expect_lt(max(abs(f$alpha_hat[[k]] * f$Sigma_hat[O, O] - case$c[[k]] * case$expected[O, O])), 1e-6)
  }
})

test_that("R7: one-factor model, noise-free, never-observed pairs identified: Sigma recovered", {
  same_entries(fit_ref(ref$R7_factor1), ref$R7_factor1$expected, 1e-4)
})

test_that("R8: one-factor chain: identified entries exact, sigma_13 not identified (NA)", {
  same_entries(fit_ref(ref$R8_factor1_chain), ref$R8_factor1_chain$expected, 1e-4)
})

test_that("R9: reported log-likelihood at the MLE equals the Wishart log-density sum", {
  f <- fit_ref(ref$R9_loglik)
  expect_equal(utils::tail(f$history$log_likelihood, 1), ref$R9_loglik$expected, tolerance = 1e-8)
})

test_that("R10: complete data: plug-in and information SEs equal the exact Wishart SE", {
  for (m in c("plugin", "information")) {
    f <- suppressMessages(fit_ref(ref$R10_se_complete, se_method = m))
    E <- ref$R10_se_complete$expected
    expect_lt(max(abs(f$Sigma_se[rownames(E), colnames(E)] - E)), 1e-8)
  }
})
