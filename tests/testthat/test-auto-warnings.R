# Audit P11: n_factors = "auto" reports the warnings of the selected model only.
# The free candidate's "never jointly observed" warning describes the free model;
# when a factor model is selected it is misleading (P10 finding).
aw_data <- function(Sig, sets, nu, seed) {
  set.seed(seed)
  v <- paste0("v", seq_len(nrow(Sig))); dimnames(Sig) <- list(v, v)
  S <- lapply(sets, function(o) {
    W <- stats::rWishart(1, nu, Sig[o, o])[, , 1] / nu; dimnames(W) <- list(v[o], v[o]); W
  })
  names(S) <- paste0("s", seq_along(sets))
  list(S = S, nu = stats::setNames(rep(nu, length(sets)), names(S)))
}
aw_fit <- function(d) {
  msgs <- character()
  fit <- withCallingHandlers(
    fit_covcomb(d$S, d$nu, se_method = "none", control = list(n_check_starts = 0L)),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(fit = fit, msgs = msgs)
}

test_that("auto selecting a factor model does not repeat the free candidate's warning", {
  l <- c(.9, .8, .7, .8, .7, .6)
  d <- aw_data(tcrossprod(l) + diag(1 - l^2), list(1:4, 3:6), 300, 11)
  r <- aw_fit(d)
  expect_identical(r$fit$model, "factor")
  expect_false(any(grepl("Under the free-Sigma model", r$msgs)))
})

test_that("auto selecting the free model keeps its never-observed warning", {
  set.seed(12)
  A <- matrix(rnorm(16), 4); Sig <- crossprod(A) + diag(4)
  d <- aw_data(Sig, list(1:3, 2:4), 2000, 12)
  r <- aw_fit(d)
  expect_identical(r$fit$model, "free")
  expect_true(any(grepl("Under the free-Sigma model", r$msgs)))
})

test_that("print does not report a rescaled S_hat: the scales have mean 1 (T1, T7)", {
  set.seed(21)
  v <- paste0("v", 1:4); Sig <- matrix(.4, 4, 4) + diag(.6, 4); dimnames(Sig) <- list(v, v)
  mk <- function(o, nu, a) { W <- stats::rWishart(1, nu, a * Sig[o, o])[, , 1] / nu; dimnames(W) <- list(v[o], v[o]); W }
  S <- list(a = mk(1:4, 80, 1.3), b = mk(1:4, 90, 0.7), c = mk(1:4, 70, 1.1))
  fit <- suppressWarnings(fit_covcomb(S, c(a = 80, b = 90, c = 70), n_factors = NULL, se_method = "none",
                                      scale_method = "estimate", alpha_normalization = "arithmetic"))
  expect_equal(mean(fit$alpha_hat), 1, tolerance = 1e-12)
  expect_equal(fit$S_hat, fit$Sigma_hat, tolerance = 1e-12)
  expect_false(any(grepl("rescaled", capture.output(print(fit)))))
})
