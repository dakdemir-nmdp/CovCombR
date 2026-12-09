# Decision 2026-11-29 (Deniz): under the free model, entries for pairs never
# observed jointly are NA by default; "maxdet" fills them with the max-det
# completion (conditional independence given the rest), "start" keeps 1.7.1.
# References are derived, not taken from package output:
# - the log-likelihood does not depend on these entries (T5/T8);
# - max-det completion <=> zero precision at the unspecified pairs (Dempster 1972);
#   for the chain {1,2},{2,3}: sigma13 = sigma12 sigma23 / sigma22.

vn <- function(i) paste0("V", i)
mk_data <- function(Sig, des, nu, seed) {
  set.seed(seed)
  S <- lapply(seq_along(des), function(k) { O <- des[[k]]
    W <- stats::rWishart(1, nu[k], Sig[O, O])[, , 1] / nu[k]; dimnames(W) <- list(vn(O), vn(O)); W })
  list(S = setNames(S, paste0("s", seq_along(des))), nu = setNames(nu, paste0("s", seq_along(des))))
}
fitq <- function(...) suppressWarnings(suppressMessages(fit_covcomb(..., n_factors = "free")))
Sig3 <- matrix(c(1, .6, .5, .6, 1, .6, .5, .6, 1), 3, dimnames = list(vn(1:3), vn(1:3)))
chain <- mk_data(Sig3, list(1:2, 2:3), c(200, 200), 1)
set.seed(3); L8 <- matrix(rnorm(8), 8); Sig8 <- L8 %*% t(L8) + diag(8); dimnames(Sig8) <- list(vn(1:8), vn(1:8))
d8 <- mk_data(Sig8, list(1:4, 3:6, 5:8), c(300, 300, 300), 2)
never8 <- function() { C <- matrix(FALSE, 8, 8); for (O in list(1:4, 3:6, 5:8)) C[O, O] <- TRUE; !C }

test_that("default: never-observed entries are NA in Sigma_hat, S_hat and SEs; others unchanged", {
  f_na <- fitq(chain$S, chain$nu)
  f_st <- fitq(chain$S, chain$nu, unobserved = "start")
  expect_true(is.na(f_na$Sigma_hat["V1", "V3"]) && is.na(f_na$Sigma_hat["V3", "V1"]))
  expect_true(is.na(f_na$S_hat["V1", "V3"]))
  expect_true(is.na(f_na$Sigma_se["V1", "V3"]))
  ok <- !is.na(f_na$Sigma_hat)
  expect_equal(f_na$Sigma_hat[ok], f_st$Sigma_hat[ok], tolerance = 1e-12)
  expect_equal(sum(is.na(f_na$Sigma_hat)), 2)
})

test_that("maxdet: chain closed form sigma13 = sigma12 sigma23 / sigma22", {
  f <- fitq(chain$S, chain$nu, unobserved = "maxdet")
  S <- f$Sigma_hat
  expect_equal(S["V1", "V3"], S["V1", "V2"] * S["V2", "V3"] / S["V2", "V2"], tolerance = 1e-8)
})

test_that("maxdet: zero precision at never-observed pairs; observed entries unchanged", {
  f_md <- fitq(d8$S, d8$nu, unobserved = "maxdet")
  f_st <- fitq(d8$S, d8$nu, unobserved = "start")
  K <- solve(f_md$Sigma_hat); nv <- never8()
  expect_lt(max(abs(K[nv])) / max(abs(diag(K))), 1e-8)
  expect_equal(f_md$Sigma_hat[!nv], f_st$Sigma_hat[!nv], tolerance = 1e-10)
  expect_true(all(is.na(f_md$Sigma_se[nv])))
})

test_that("maxdet does not depend on init_sigma; start does", {
  I2 <- Sig8 * 0.5 + diag(8) * 0.5
  a <- fitq(d8$S, d8$nu, unobserved = "maxdet")
  b <- fitq(d8$S, d8$nu, unobserved = "maxdet", init_sigma = I2)
  expect_equal(a$Sigma_hat, b$Sigma_hat, tolerance = 1e-6)
  c1 <- fitq(d8$S, d8$nu, unobserved = "start"); c2 <- fitq(d8$S, d8$nu, unobserved = "start", init_sigma = I2)
  expect_gt(max(abs(c1$Sigma_hat - c2$Sigma_hat)), 1e-3)
})

test_that("no never-observed pairs: all three options agree", {
  set.seed(5); d <- mk_data(Sig3, list(1:3, 1:2), c(100, 100), 5)
  a <- fitq(d$S, d$nu); b <- fitq(d$S, d$nu, unobserved = "maxdet"); c <- fitq(d$S, d$nu, unobserved = "start")
  expect_false(anyNA(a$Sigma_hat))
  expect_equal(a$Sigma_hat, b$Sigma_hat, tolerance = 1e-12)
  expect_equal(a$Sigma_hat, c$Sigma_hat, tolerance = 1e-12)
})

test_that("print and summary work with NA entries", {
  f <- fitq(chain$S, chain$nu)
  expect_no_error(utils::capture.output(print(f)))
  expect_no_error(utils::capture.output(summary(f)))
})

test_that("bootstrap SEs run and are NA at never-observed pairs", {
  f <- suppressWarnings(suppressMessages(fit_covcomb(chain$S, chain$nu, n_factors = "free", se_method = "bootstrap",
         control = list(bootstrap = list(B = 10, seed = 1)))))
  expect_true(is.na(f$Sigma_se["V1", "V3"]))
  expect_false(is.na(f$Sigma_se["V1", "V2"]))
})

test_that("n_factors = 'auto' passes the option to the free candidate", {
  f <- suppressWarnings(suppressMessages(fit_covcomb(d8$S, d8$nu, se_method = "none", unobserved = "na")))
  if (identical(f$model, "free")) expect_true(anyNA(f$Sigma_hat)) else expect_false(anyNA(f$Sigma_hat))
  expect_error(fit_covcomb(d8$S, d8$nu, unobserved = "bogus"))
})
