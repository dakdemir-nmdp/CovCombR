# Audit P8 (theory/audit/T8_identifiability.md): which never-observed entries a
# k-factor model determines. Reference: base R, independent of the package. All exact
# solutions Lambda of (Lambda Lambda')[E] = s at a random true Lambda are found from many
# starts (Levenberg-Marquardt, as T8_check.R); an entry is identified when it takes the
# same value in every exact solution found.

p8_jac <- function(E, L) {
  p <- nrow(L); k <- ncol(L); m <- nrow(E); J <- matrix(0, m, p * k)
  for (f in seq_len(k)) {
    J[cbind(seq_len(m), E[, 1] + (f - 1) * p)] <- L[E[, 2], f]
    J[cbind(seq_len(m), E[, 2] + (f - 1) * p)] <- L[E[, 1], f]
  }
  J
}
p8_solve <- function(E, s, L) {
  p <- nrow(L); k <- ncol(L); mu <- 1e-2
  res <- function(L) rowSums(L[E[, 1], , drop = FALSE] * L[E[, 2], , drop = FALSE]) - s
  r <- res(L)
  for (it in 1:400) {
    J <- p8_jac(E, L)
    step <- tryCatch(solve(crossprod(J) + diag(mu, p * k), crossprod(J, r)), error = function(e) NULL)
    if (is.null(step)) { mu <- mu * 10; next }
    Ln <- L - matrix(step, p, k); rn <- res(Ln)
    if (sum(rn^2) < sum(r^2)) { L <- Ln; r <- rn; mu <- max(mu / 5, 1e-8) } else mu <- mu * 5
    if (max(abs(r)) < 1e-11 || mu > 1e8) break
  }
  list(L = L, err = max(abs(r)))
}
# TRUE where every exact solution found gives the same (Lambda Lambda')_ij
p8_reference <- function(sets, L0, starts = 40, seed = 1) {
  set.seed(seed)
  p <- nrow(L0); k <- ncol(L0)
  E <- unique(do.call(rbind, lapply(sets, function(o) t(utils::combn(sort(o), 2)))))
  s <- rowSums(L0[E[, 1], , drop = FALSE] * L0[E[, 2], , drop = FALSE])
  sols <- list(tcrossprod(L0))
  for (i in seq_len(starts)) {
    st <- if (i <= starts / 2) matrix(stats::runif(p * k, -1.2, 1.2), p) else
      L0 %*% qr.Q(qr(matrix(stats::rnorm(k * k), k))) + matrix(stats::rnorm(p * k, 0, .3), p)
    z <- p8_solve(E, s, st)
    if (z$err < 1e-9) sols <- c(sols, list(tcrossprod(z$L)))
  }
  spread <- Reduce(pmax, lapply(sols, function(M) abs(M - sols[[1]])))
  list(id = spread < 1e-5, n = length(sols) - 1L)
}
p8_loads <- function(p, k, seed) {
  set.seed(seed)
  matrix(stats::runif(p * k, .4, .9) * sample(c(-1, 1), p * k, TRUE), p)
}
p8_vars <- function(p) sprintf("v%02d", seq_len(p))
p8_slist <- function(Sig, sets) {
  v <- p8_vars(nrow(Sig)); dimnames(Sig) <- list(v, v)
  S <- lapply(sets, function(o) Sig[o, o, drop = FALSE])
  names(S) <- sprintf("s%d", seq_along(sets))
  S
}
p8_status <- function(sets, p, k) {
  Sig <- diag(p)
  identifiability_report(p8_slist(Sig, sets), n_factors = k)$status
}
# Soundness: "identified" must be identified in the reference, "not identified" must not be.
p8_check_sound <- function(st, ref) {
  up <- upper.tri(st)
  list(false_id = sum(up & st == "identified" & !ref),
       false_unid = sum(up & st == "not identified" & ref))
}

test_that("k = 1: status equals the exact graph rule, checked against all exact solutions (T8 section 2)", {
  designs <- list(
    chain = list(1:2, 2:3),                                     # sigma_13 not identified
    cycle5 = list(1:2, 2:3, 3:4, 4:5, c(1, 5)),                  # odd cycle: all identified
    two_triangles_joined = list(1:3, 4:6, 3:4),                  # all identified
    even_cycle = list(1:2, 2:3, 3:4, c(1, 4)),                   # bipartite: same side not identified
    triangle_tail = list(1:3, 3:4, 4:5),                         # odd component: all identified
    star = list(c(1, 2), c(1, 3), c(1, 4))                       # tree: leaves same side, not identified
  )
  for (nm in names(designs)) {
    sets <- designs[[nm]]; p <- max(unlist(sets))
    st <- p8_status(sets, p, 1L)
    expect_true(is.matrix(st), info = nm)
    ref <- p8_reference(sets, p8_loads(p, 1, 11), starts = 30)
    expect_gt(ref$n, 5)
    up <- upper.tri(ref$id)
    expect_equal(st[up] %in% c("observed", "identified"), ref$id[up], info = nm)
  }
  st <- p8_status(list(1:2, 2:3), 3, 1L)
  expect_equal(st[1, 3], "not identified")
  st <- p8_status(list(1:2, 2:3, 3:4, c(1, 4)), 4, 1L)
  expect_equal(c(st[1, 3], st[2, 4]), c("not identified", "not identified"))
  # Two separate triangles: |sigma_14| is determined, its sign is not (T8 section 2).
  st <- p8_status(list(1:3, 4:6), 6, 1L)
  expect_equal(st[1, 4], "not identified")
})

test_that("k = 1: graph rule on 25 random designs agrees with the exact solutions", {
  set.seed(81)
  mism <- 0
  for (r in 1:25) {
    p <- sample(4:6, 1); all <- t(utils::combn(p, 2))
    repeat {
      E <- all[sort(sample(nrow(all), sample(2:(p + 1), 1))), , drop = FALSE]
      if (length(unique(c(E))) == p) break
    }
    sets <- lapply(seq_len(nrow(E)), function(i) E[i, ])
    st <- p8_status(sets, p, 1L)
    if (!is.matrix(st)) { mism <- mism + 1; next }
    ref <- p8_reference(sets, p8_loads(p, 1, 100 + r), starts = 24, seed = r)
    up <- upper.tri(ref$id)
    mism <- mism + sum((st[up] %in% c("observed", "identified")) != ref$id[up])
  }
  expect_equal(mism, 0)
})

test_that("k = 2: overlap k identified, k - 1 not established, 0 not identified; a small study joins (T8 section 3)", {
  b1 <- 1:6
  cases <- list(
    ov2 = list(sets = list(b1, 5:10), expect = "identified"),
    ov1 = list(sets = list(b1, 6:11), expect = "not established"),
    ov0 = list(sets = list(b1, 7:12), expect = "not identified"),
    # study 2 has 4 < 2k + 1 = 5 variables but shares 2 with an identified block:
    # its new variables' loadings follow by regression (Lambda_N' = Lambda_I^+ Sigma_IN).
    join = list(sets = list(1:5, 4:7), expect = "identified")
  )
  for (nm in names(cases)) {
    sets <- cases[[nm]]$sets; p <- max(unlist(sets))
    st <- p8_status(sets, p, 2L)
    expect_equal(st[1, p], cases[[nm]]$expect, info = nm)
    ref <- p8_reference(sets, p8_loads(p, 2, 21), starts = 30)
    expect_gt(ref$n, 5)
    snd <- p8_check_sound(st, ref$id)
    expect_equal(snd$false_id, 0, info = nm)
    expect_equal(snd$false_unid, 0, info = nm)
    if (nm == "ov1") expect_false(ref$id[1, p])  # two solutions: really not identified
  }
})

test_that("k = 2: statuses are sound on 12 random multi-study designs", {
  set.seed(82)
  bad <- 0; n_id <- 0
  for (r in 1:12) {
    p <- sample(8:10, 1)
    sets <- lapply(1:3, function(i) sort(sample(p, sample(3:6, 1))))
    miss <- setdiff(seq_len(p), unlist(sets))
    if (length(miss)) sets[[1]] <- sort(c(sets[[1]], miss))
    st <- p8_status(sets, p, 2L)
    ref <- p8_reference(sets, p8_loads(p, 2, 200 + r), starts = 24, seed = r)
    snd <- p8_check_sound(st, ref$id)
    bad <- bad + snd$false_id + snd$false_unid
    n_id <- n_id + sum(st[upper.tri(st)] == "identified")
  }
  expect_equal(bad, 0)
  expect_gt(n_id, 0)
})

test_that("fit, k = 1 chain: sigma_13 NA with an explicit warning, no claim that factors identify it", {
  l <- c(.8, .7, .9); Sig <- tcrossprod(l) + diag(1 - l^2)
  S <- p8_slist(Sig, list(1:2, 2:3)); nu <- c(s1 = 500, s2 = 500)
  msgs <- character()
  fit <- withCallingHandlers(
    fit_covcomb(S, nu, n_factors = 1L, se_method = "plugin"),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_false(any(grepl("identifies these entries through shared", msgs)))
  expect_true(any(grepl("not identified", msgs)))
  expect_equal(fit$identifiability$status["v01", "v03"], "not identified")
  expect_true(is.na(fit$Sigma_hat["v01", "v03"]))
  expect_true(is.na(fit$Sigma_se["v01", "v03"]))
  expect_false(anyNA(fit$Sigma_hat[1:2, 1:2]))
  fit_s <- suppressWarnings(suppressMessages(
    fit_covcomb(S, nu, n_factors = 1L, se_method = "none", unobserved = "start")))
  expect_false(is.na(fit_s$Sigma_hat["v01", "v03"]))
})

test_that("fit, k = 1, two triangles joined by a pair: never-observed entries identified, finite", {
  L <- p8_loads(6, 1, 31); Sig <- tcrossprod(L) + diag(.4, 6)
  S <- p8_slist(Sig, list(1:3, 4:6, 3:4)); nu <- c(s1 = 1e4, s2 = 1e4, s3 = 1e4)
  msgs <- character()
  fit <- withCallingHandlers(
    fit_covcomb(S, nu, n_factors = 1L, se_method = "none", control = list(max_iter = 3000)),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_true(is.matrix(fit$identifiability$status))
  expect_true(all(fit$identifiability$status[upper.tri(Sig)] %in% c("observed", "identified")))
  expect_false(any(grepl("not identified|not established", msgs)))
  expect_equal(unname(fit$Sigma_hat[1, 6]), Sig[1, 6], tolerance = 0.02)
})

test_that("fit, k = 2, overlap 2 with a rank-1 true overlap: fitted check demotes to not established", {
  # Rows 5 and 6 (the overlap) proportional: Lambda_I has rank 1 < k, so the relative
  # rotation of the two blocks is not determined (T8 section 3, weak overlap).
  L <- p8_loads(10, 2, 41); L[6, ] <- 0.9 * L[5, ]
  sets <- list(1:6, 5:10)
  ref <- p8_reference(sets, L, starts = 30)
  expect_false(ref$id[1, 10])
  expect_equal(p8_status(sets, 10, 2L)[1, 10], "identified")        # generic design: identified
  S <- p8_slist(tcrossprod(L) + diag(.4, 10), sets); nu <- c(s1 = 1e4, s2 = 1e4)
  fit <- suppressWarnings(suppressMessages(
    fit_covcomb(S, nu, n_factors = 2L, se_method = "none", control = list(max_iter = 3000))))
  expect_equal(fit$identifiability$status["v01", "v10"], "not established")
})

test_that("auto: ic_table marks candidates whose never-observed entries are not established (T8 E)", {
  L <- p8_loads(11, 2, 91); Sig <- tcrossprod(L) + diag(.4, 11)
  S <- p8_slist(Sig, list(1:6, 6:11)); nu <- c(s1 = 1000, s2 = 1000)
  msgs <- character()
  fit <- withCallingHandlers(
    fit_covcomb(S, nu, se_method = "none", control = list(max_iter = 200, n_check_starts = 0L)),
    warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  tab <- fit$ic_table
  expect_true(all(c("n_not_identified", "n_not_established") %in% names(tab)))
  rep <- identifiability_report(S, n_factors = "auto")
  k2 <- which(tab$n_factors %in% 2L)
  expect_equal(tab$n_not_established[k2] + tab$n_not_identified[k2], 25L)
  expect_equal(rep$by_k$n_not_established[rep$by_k$k == 2], 25L)
  sel <- which(tab$selected)
  if (tab$n_not_established[sel] + tab$n_not_identified[sel] > 0)
    expect_true(any(grepl("not established|not identified", msgs)))
})

test_that("report: factor advice states the conditions instead of claiming identification", {
  S <- p8_slist(diag(5), list(1:3, 3:5))
  out <- capture.output(print(identifiability_report(S, n_factors = 2L)))
  expect_false(any(grepl("These entries are identified through the factor", out)))
  expect_true(any(grepl("not identified", out)))
  S2 <- p8_slist(diag(10), list(1:6, 5:10))
  out2 <- capture.output(print(identifiability_report(S2, n_factors = 2L)))
  expect_true(any(grepl("identified", out2)))
  expect_true(any(grepl("rest on that assumption", out2)))
})
