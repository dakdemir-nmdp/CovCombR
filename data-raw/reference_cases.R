# Reference data sets with known answers (audit step F1).
#
# Writes tests/testthat/fixtures/reference_cases.rds. Run from the package root:
#   Rscript data-raw/reference_cases.R
#
# Every expected answer here is computed in base R from a closed form or from noise-free inputs. This script
# does not load CovCombR, so an error in the package cannot leak into the reference. The tests in
# tests/testthat/test-reference.R only compare the package with these stored answers.
#
# Cases
#   R1 complete data, unequal nu: MLE = sum(nu_k S_k) / sum(nu_k).
#   R2 monotone design, two studies ({1..4} and {1,2}), Wishart noise: closed-form MLE (Anderson 1957).
#   R3 monotone design, three nested studies ({1..5} > {1..3} > {1,2}), Wishart noise: closed-form MLE.
#   R4 chain {1,2}, {2,3}, noise-free: identified entries equal Sigma exactly; Sigma_13 is not identified
#      (NA by default); the max-det completion is Sigma_12 Sigma_23 / Sigma_22.
#   R5 nu-invariance: R2's inputs with one common nu; the MLE does not depend on that nu.
#   R6 scale factors, noise-free: S_1 = c_1 Sigma (all), S_2 = c_2 Sigma_AA, S_3 = c_3 Sigma; then
#      alpha_k Sigma_hat = c_k Sigma on each study's block, whatever the normalisation of alpha.
#   R7 one-factor model, noise-free, with never-jointly-observed pairs: Sigma = lambda lambda' + diag(psi),
#      studies {1..4}, {3..6}; the one-factor MLE is Sigma itself, including the never-observed pairs.
#   R8 one-factor model with a direction that is not identified (one shared variable): reported as such.

set.seed(20261202)
vn <- function(i) paste0("V", i)
named <- function(M, idx) { dimnames(M) <- list(vn(idx), vn(idx)); M }
rwish_S <- function(Sig, nu) rWishart(1, nu, Sig)[, , 1] / nu

# Monotone MLE for nested observation sets (Anderson 1957; Little and Rubin, ch. 7).
# sets: list of index vectors V_1 subset V_2 subset ... (V_1 = observed by every study);
# W: list of nu_k S_k on each study's own variables (named); nu: degrees of freedom.
monotone_mle <- function(W, nu, sets) {
  p <- length(sets[[length(sets)]]); Sig <- matrix(0, p, p); ids <- vn(sets[[length(sets)]])
  dimnames(Sig) <- list(ids, ids)
  pool <- function(V) {                           # studies that observe all of V
    use <- vapply(W, function(w) all(vn(V) %in% rownames(w)), logical(1))
    list(T = Reduce(`+`, lapply(W[use], function(w) w[vn(V), vn(V)])), n = sum(nu[use]))
  }
  P <- vn(sets[[1]]); pl <- pool(sets[[1]]); Sig[P, P] <- pl$T / pl$n
  for (j in seq_along(sets)[-1]) {
    V <- vn(sets[[j]]); D <- setdiff(V, P); pl <- pool(sets[[j]]); T <- pl$T
    beta <- T[D, P, drop = FALSE] %*% solve(T[P, P])
    res <- (T[D, D, drop = FALSE] - beta %*% T[P, D, drop = FALSE]) / pl$n
    Sig[D, P] <- beta %*% Sig[P, P]; Sig[P, D] <- t(Sig[D, P])
    Sig[D, D] <- res + beta %*% Sig[P, P] %*% t(beta)
    P <- V
  }
  (Sig + t(Sig)) / 2
}

truth <- function(p) { M <- matrix(rnorm(p * p), p); S <- crossprod(M) / p + diag(p); d <- sqrt(diag(S))
  named(S / outer(d, d), seq_len(p)) }

cases <- list()

# R1
Sig <- truth(4); nu <- c(s1 = 30, s2 = 75, s3 = 140)
S <- lapply(nu, function(n) named(rwish_S(Sig, n), 1:4))
cases$R1_complete <- list(S_list = S, nu = nu, args = list(),
  expected = Reduce(`+`, Map(`*`, S, nu)) / sum(nu))

# R2
Sig <- truth(4); nu <- c(s1 = 60, s2 = 200)
S <- list(s1 = named(rwish_S(Sig, nu[[1]]), 1:4), s2 = named(rwish_S(Sig[1:2, 1:2], nu[[2]]), 1:2))
cases$R2_monotone2 <- list(S_list = S, nu = nu, args = list(),
  expected = monotone_mle(Map(`*`, S, nu), nu, list(1:2, 1:4)))

# R3
Sig <- truth(5); nu <- c(s1 = 50, s2 = 90, s3 = 160)
S <- list(s1 = named(rwish_S(Sig, nu[[1]]), 1:5), s2 = named(rwish_S(Sig[1:3, 1:3], nu[[2]]), 1:3),
          s3 = named(rwish_S(Sig[1:2, 1:2], nu[[3]]), 1:2))
cases$R3_monotone3 <- list(S_list = S, nu = nu, args = list(),
  expected = monotone_mle(Map(`*`, S, nu), nu, list(1:2, 1:3, 1:5)))

# R4
Sig <- named(matrix(c(1, .5, .3, .5, 1, .5, .3, .5, 1), 3), 1:3)
S <- list(s1 = Sig[1:2, 1:2], s2 = Sig[2:3, 2:3]); nu <- c(s1 = 50, s2 = 80)
e_na <- Sig; e_na[1, 3] <- e_na[3, 1] <- NA
e_md <- Sig; e_md[1, 3] <- e_md[3, 1] <- Sig[1, 2] * Sig[2, 3] / Sig[2, 2]
cases$R4_chain_na <- list(S_list = S, nu = nu, args = list(unobserved = "na"), expected = e_na)
cases$R4_chain_maxdet <- list(S_list = S, nu = nu, args = list(unobserved = "maxdet"), expected = e_md)

# R5 (common nu; R2's inputs)
for (n in c(10, 1e4)) {
  S <- cases$R2_monotone2$S_list; nuc <- c(s1 = n, s2 = n)
  cases[[sprintf("R5_common_nu_%g", n)]] <- list(S_list = S, nu = nuc, args = list(),
    expected = monotone_mle(Map(`*`, S, nuc), nuc, list(1:2, 1:4)))
}

# R6
Sig <- truth(4); cc <- c(s1 = 0.6, s2 = 1.8, s3 = 1.1)
S <- list(s1 = cc[[1]] * Sig, s2 = cc[[2]] * Sig[1:2, 1:2], s3 = cc[[3]] * Sig)
cases$R6_scale <- list(S_list = S, nu = c(s1 = 40, s2 = 70, s3 = 55), args = list(scale_method = "estimate"),
  expected = Sig, c = cc)   # checked as alpha_k * Sigma_hat[O_k, O_k] == c_k * Sigma[O_k, O_k]

# R7
lam <- c(.9, .8, .7, .75, .6, .85); psi <- 1 - lam^2
Sig <- named(tcrossprod(lam) + diag(psi), 1:6)
S <- list(s1 = Sig[1:4, 1:4], s2 = Sig[3:6, 3:6])
cases$R7_factor1 <- list(S_list = S, nu = c(s1 = 100, s2 = 120), args = list(n_factors = 1L), expected = Sig)

# R8: one-factor chain {1,2}, {2,3}, noise-free. Co-observation graph 1-2-3 is bipartite with 1 and 3 on the same
# side, so sigma_13 = lambda_1 lambda_3 is not identified (lambda_2^2 is not: psi_2 is free) (T8 section 2).
# Expected: identified entries exact, sigma_13 NA. (With three variables per window, as in R7, a one-factor model
# is identified in each window, lambda_i^2 = s_ij s_ik / s_jk, and the never-observed pairs are identified.)
S <- list(s1 = Sig[1:2, 1:2], s2 = Sig[2:3, 2:3]); e8 <- Sig[1:3, 1:3]; e8[1, 3] <- e8[3, 1] <- NA
cases$R8_factor1_chain <- list(S_list = S, nu = c(s1 = 100, s2 = 120), args = list(n_factors = 1L), expected = e8)

# R9: reported log-likelihood at the MLE of R2 = sum of Wishart log-densities of W_k = nu_k S_k
# (Anderson 2003, Thm 7.2.2), with Sigma = the closed-form MLE.
ldwish <- function(W, nu, S) {
  p <- nrow(W); ld <- function(A) as.numeric(determinant(A, logarithm = TRUE)$modulus)
  (nu - p - 1) / 2 * ld(W) - sum(diag(solve(S, W))) / 2 - nu * p / 2 * log(2) - nu / 2 * ld(S) -
    (p * (p - 1) / 4 * log(pi) + sum(lgamma((nu + 1 - seq_len(p)) / 2)))
}
cs <- cases$R2_monotone2; E <- cs$expected
cases$R9_loglik <- list(S_list = cs$S_list, nu = cs$nu, args = list(),
  expected = sum(vapply(names(cs$S_list), function(k) { O <- rownames(cs$S_list[[k]])
    ldwish(cs$nu[[k]] * cs$S_list[[k]], cs$nu[[k]], E[O, O]) }, numeric(1))))

# R10: complete data: the pooled estimator sum(W_k) / sum(nu_k) has exact variance
# (sigma_ij^2 + sigma_ii sigma_jj) / sum(nu) (Wishart moments, Anderson 2003 Thm 7.3.1/Cor.); its SE at the MLE.
cs <- cases$R1_complete; E <- cs$expected
cases$R10_se_complete <- list(S_list = cs$S_list, nu = cs$nu, args = list(),
  expected = sqrt((E^2 + outer(diag(E), diag(E))) / sum(cs$nu)))

dir.create("tests/testthat/fixtures", showWarnings = FALSE, recursive = TRUE)
attr(cases, "generated") <- "data-raw/reference_cases.R (seed 20261202), base R only"
saveRDS(cases, "tests/testthat/fixtures/reference_cases.rds", version = 2)
cat(length(cases), "reference cases written\n")
