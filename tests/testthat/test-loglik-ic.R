# Audit step P6 (2026-11-29): log-likelihood, parameter counts, information criteria,
# compare_models. Theory: theory/audit/T5_loglik.md (section 5), T6_df_conditions.md (E),
# T10_model_choice.md (sections 4-7), T7 (scale parameters per component).

q6 <- function(e) suppressWarnings(suppressMessages(e))
nm6 <- function(M, o) { v <- sprintf("v%02d", o); dimnames(M) <- list(v, v); M }
make6 <- function(Sig, sets, nu) {
  S <- Map(function(o, n) { X <- matrix(rnorm(n * length(o)), n) %*% chol(Sig[o, o]); nm6(crossprod(X) / n, o) }, sets, nu)
  names(S) <- sprintf("s%d", seq_along(sets)); list(S = S, nu = setNames(nu, names(S)))
}
rspd6 <- function(p) { A <- matrix(rnorm(p * (p + 3)), p); tcrossprod(A) / (p + 3) }
fsig6 <- function(p, k) { L <- matrix(runif(p * k, .4, .9) * sample(c(-1, 1), p * k, TRUE), p); tcrossprod(L) + diag(.5, p) }
# Reference (T10_check.R): identified dimension = p + generic rank of the Jacobian of the
# co-observed off-diagonal entries of Lambda Lambda' in Lambda (k = 0: free model).
dimid6 <- function(sets, p, k) {
  obs <- matrix(FALSE, p, p); for (o in sets) obs[o, o] <- TRUE
  E <- which(obs & upper.tri(obs), arr.ind = TRUE)
  if (k == 0) return(p + nrow(E))
  L <- matrix(rnorm(p * k), p); J <- matrix(0, nrow(E), p * k)
  for (f in 1:k) {
    J[cbind(1:nrow(E), E[, 1] + (f - 1) * p)] <- L[E[, 2], f]
    J[cbind(1:nrow(E), E[, 2] + (f - 1) * p)] <- L[E[, 1], f]
  }
  d <- svd(J, 0, 0)$d; p + sum(d > 1e-8 * d[1])
}
# Parameter-dependent part of the log-likelihood (base R)
kernel6 <- function(Sig, S, nu) sum(mapply(function(Sk, n) {
  o <- rownames(Sk); R <- chol(Sig[o, o]); -n / 2 * (2 * sum(log(diag(R))) + sum(chol2inv(R) * Sk))
}, S, nu[names(S)]))
ll6 <- function(f) utils::tail(f$history$log_likelihood, 1)

test_that("a complete study with nu < p: auto returns finite criteria (T6 E)", {
  # 1.7.1 / bf1ee4a: auto stops with "arguments imply differing number of rows".
  for (seed in c(65, 6)) {
    set.seed(seed); e <- make6(rspd6(5), list(1:5, 2:5), c(2, 20))
    a <- q6(fit_covcomb(e$S, e$nu, se_method = "none"))
    expect_true(all(is.finite(a$ic_table$BIC[a$ic_table$eligible])))
    free <- a$ic_table[is.na(a$ic_table$n_factors), ]
    expect_false(free$eligible)
    expect_true(is.na(free$BIC))
  }
})

test_that("a duplicated variable (singular S_k) gives finite, comparable log-likelihoods (T5 section 5)", {
  # A variable entered twice in one study: log|W_k| = -Inf in 1.7.1, so every candidate has
  # BIC = Inf and auto picks the first one (k = 1).
  set.seed(5); Sig <- fsig6(6, 2); e <- make6(Sig, list(1:6, 3:6), c(200, 200))
  X <- e$S$s1; X <- rbind(cbind(X, X[, 6]), c(X[6, ], X[6, 6])); X <- nm6(X, 1:7); e$S$s1 <- X
  f1 <- q6(fit_covcomb(e$S, e$nu, n_factors = 1, se_method = "none"))
  f2 <- q6(fit_covcomb(e$S, e$nu, n_factors = 2, se_method = "none"))
  expect_true(is.finite(ll6(f1)) && is.finite(ll6(f2)))
  # differences between models on the same data are the kernel differences
  expect_equal(ll6(f2) - ll6(f1), kernel6(f2$Sigma_hat, e$S, e$nu) - kernel6(f1$Sigma_hat, e$S, e$nu), tolerance = 1e-8)
  expect_true("s1" %in% f1$loglik_constant_omitted)
  # singular S_k although nu_k > |O_k| - 1: a data problem, so it is reported
  expect_warning(fit_covcomb(e$S, e$nu, n_factors = "free", se_method = "none"), "^Singular S_k")
  a <- q6(fit_covcomb(e$S, e$nu, se_method = "none"))
  expect_true(all(is.finite(a$ic_table$BIC[a$ic_table$eligible])))
  free <- a$ic_table[is.na(a$ic_table$n_factors), ]
  expect_false(free$eligible)
  expect_true(is.na(free$BIC))
})

test_that("no Wishart density (nu <= p - 1, full-rank S): kernel used and recorded", {
  set.seed(66); e <- make6(rspd6(5), list(1:5, 2:5), c(20, 30)); e$nu["s1"] <- 2.5
  a <- q6(fit_covcomb(e$S, e$nu, n_factors = "free", se_method = "none"))
  expect_identical(a$loglik_constant_omitted, "s1")
  # ordinary (a small study), so no warning (T6 check C: splitting a study must not warn)
  w <- character(0)
  withCallingHandlers(fit_covcomb(e$S, e$nu, n_factors = "free", se_method = "none"),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("Singular S_k", w)))
})

test_that("log-likelihood does not depend on study names (unnamed sample list)", {
  # bf1ee4a + first P6 draft: an unnamed list gave log-likelihood 0 (T5 check A).
  set.seed(9); Sig <- rspd6(4)
  s <- lapply(list(1:3, 2:4), function(o) list(W_k = crossprod(matrix(rnorm(30 * length(o)), 30) %*% chol(Sig[o, o])),
                                              O_k = o, nu = 30, alpha_k = 1))
  named <- setNames(s, c("a", "b"))
  expect_equal(as.numeric(.compute_loglik(Sig, list(samples = s))), as.numeric(.compute_loglik(Sig, list(samples = named))))
  expect_lt(as.numeric(.compute_loglik(Sig, list(samples = s))), 0)
})

test_that("log-likelihood is still the full Wishart density when it exists", {
  set.seed(7); e <- make6(rspd6(4), list(1:4, 2:4), c(50, 40))
  f <- q6(fit_covcomb(e$S, e$nu, n_factors = "free", se_method = "none", control = list(tol = 1e-10)))
  dens <- sum(mapply(function(Sk, n) {
    o <- rownames(Sk); p <- length(o); W <- n * Sk; Sg <- f$Sigma_hat[o, o]
    -n * p / 2 * log(2) - p * (p - 1) / 4 * log(pi) - sum(lgamma((n + 1 - 1:p) / 2)) +
      (n - p - 1) / 2 * c(determinant(W)$modulus) - n / 2 * c(determinant(Sg)$modulus) - sum(solve(Sg) * W) / 2
  }, e$S, e$nu))
  expect_equal(ll6(f), dens, tolerance = 1e-8)
  expect_length(f$loglik_constant_omitted, 0)
})

test_that("parameter counts are the identified dimension (T10 section 4)", {
  # Two blocks of 8 sharing 2 (p = 14): counted 64 / 105 for k = 4 / free, identified 63 / 69.
  sets <- list(1:8, 7:14); set.seed(110); e <- make6(fsig6(14, 2), sets, c(200, 200))
  set.seed(1)
  for (k in c(1, 4)) {
    f <- q6(fit_covcomb(e$S, e$nu, n_factors = k, se_method = "none", control = list(max_iter = 5, n_check_starts = 0L)))
    expect_equal(f$n_params, dimid6(sets, 14, k))
  }
  f <- q6(fit_covcomb(e$S, e$nu, n_factors = "free", se_method = "none", control = list(max_iter = 5)))
  expect_equal(f$n_params, 69)
  expect_equal(compute_aic(f), -2 * ll6(f) + 2 * 69)
  expect_equal(compute_bic(f, e$nu), -2 * ll6(f) + log(400) * 69)
})

test_that("scale parameters count K - (number of components) (T7)", {
  set.seed(8); Sig <- rspd6(6)
  e <- make6(Sig, list(1:3, 1:3, 4:6, 4:6), c(50, 60, 70, 80))
  f <- q6(fit_covcomb(e$S, e$nu, n_factors = "free", scale_method = "estimate", se_method = "none"))
  expect_equal(f$n_params, 6 + 6 + 2)    # two 3 x 3 blocks, 4 studies in 2 components
})

test_that("compare_models: nested df from identified dimensions; favoured model by criterion", {
  sets <- list(1:5, 4:8); p <- 8; set.seed(104); e <- make6(fsig6(p, 1), sets, c(200, 200))
  a <- q6(fit_covcomb(e$S, e$nu, n_factors = "free", se_method = "none"))
  b <- q6(fit_covcomb(e$S, e$nu, n_factors = 1, se_method = "none"))
  m <- compare_models(a, b)
  set.seed(1); expect_equal(m$df, dimid6(sets, p, 0) - dimid6(sets, p, 1))
  # The 1-factor model is true: the raw log-likelihood always favours the larger model,
  # the criterion need not.
  expect_identical(m$favored_model, if (compute_bic(a, e$nu) < compute_bic(b, e$nu)) "Model 1" else "Model 2")
  expect_identical(m$favored_model, "Model 2")
  # between two factor models the chi-square reference is not valid (T10 section 1.5)
  c2 <- q6(fit_covcomb(e$S, e$nu, n_factors = 2, se_method = "none"))
  expect_true(is.na(compare_models(c2, b)$p_value))
})

test_that("factor fit: likelihood history is monotone (fixed Psi bound; T5 section C)", {
  # With the bound recomputed from each E-step's T (bf1ee4a), designs 21 and 23 of T5
  # section C decreased (by 2.9e-5 and 8.3e-6).
  nm <- function(S, v) { dimnames(S) <- list(v, v); S }
  for (i in c(21, 23)) {
    set.seed(1000 + i); p <- sample(4:7, 1); ids <- paste0("v", 1:p); Sig <- rspd6(p)
    repeat { sets <- replicate(3, sample(p, sample(2:(p - 1), 1)), simplify = FALSE); if (length(unique(unlist(sets))) == p) break }
    nu <- setNames(lengths(sets) + rexp(3, 1 / 8), c("a", "b", "c")); al <- exp(rnorm(3, 0, .5))
    S <- lapply(1:3, function(k) { o <- sets[[k]]; n <- max(ceiling(nu[k]), length(o))
      X <- matrix(rnorm(n * length(o)), ncol = length(o)) %*% chol(al[k] * Sig[o, o]); nm(crossprod(X) / n, ids[o]) })
    names(S) <- names(nu)
    f <- q6(fit_covcomb(S, nu, n_factors = 1, se_method = "none", control = list(max_iter = 150)))
    expect_gt(min(diff(f$history$log_likelihood)), -1e-8)
  }
})
