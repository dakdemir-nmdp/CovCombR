#' Fit Factor-Model Wishart EM
#'
#' @description
#' Estimates a k-factor covariance model Sigma = Lambda Lambda^T + Psi
#' (Psi diagonal) from incomplete sample covariance matrices using a
#' Wishart EM algorithm with Rubin-Thayer factor-analytic M-step.
#'
#' @param S_list Named list of sample covariance matrices.
#' @param nu Named numeric vector of degrees of freedom.
#' @param k Integer number of latent factors.
#' @param scale_method Scaling method: \code{"none"} (default) or \code{"estimate"}.
#' @param alpha_normalization Normalization for scale factors: \code{"geometric"}
#'   (default) or \code{"arithmetic"}.
#' @param init_sigma Initial covariance matrix or method (\code{"identity"} or
#'   \code{"avg_padded"}).
#'   A matrix with dimnames is matched to the variables by name; an unnamed
#'   matrix is taken in the order of the sorted variable names (the order of
#'   \code{Sigma_hat}). Under the free model, entries for pairs never observed
#'   together keep values determined by this start.
#' @param control List of control parameters (max_iter, tol, ridge, min_eigen),
#'   and for the start-dependence check: \code{n_check_starts} (default 4; 0
#'   turns it off), \code{check_seed} (1), \code{check_tol} (0.01, relative to
#'   \eqn{\sqrt{\Sigma_{ii}\Sigma_{jj}}}) and \code{check_ll_tol} (0.05
#'   log-likelihood units). When some pair of variables is never observed
#'   jointly, the model is refitted from random starts; entries that differ
#'   between fits of equal log-likelihood are not determined by the data under
#'   this model. They are flagged with a warning and returned in
#'   \code{fit$start_check}. Passing the check does not prove identification.
#'
#' @return An object of class \code{"covcomb"} with the same fields as
#'   \code{fit_covcomb()} plus:
#'   \itemize{
#'     \item \code{Lambda_hat}: p x k factor loadings matrix (varimax-rotated when k > 1)
#'     \item \code{Psi_hat}: length-p vector of unique variances
#'     \item \code{n_factors}: k
#'     \item \code{model}: \code{"factor"}
#'   }
#'
#' @export
fit_fa_em <- function(S_list, nu, k,
                      scale_method = "none",
                      alpha_normalization = "geometric",
                      init_sigma = "identity",
                      control = list()) {
  call <- match.call()

  scale_method       <- match.arg(scale_method, c("none", "estimate"))
  alpha_normalization <- match.arg(alpha_normalization, c("geometric", "arithmetic"))

  # Validate and normalise inputs (shared with fit_covcomb)
  v <- .validate_inputs(S_list, nu)
  S_list <- v$S_list
  nu <- v$nu

  k <- as.integer(k)
  if (k < 1L) stop("k must be >= 1", call. = FALSE)

  # Set controls
  ctrl <- list(max_iter = 500L, tol = 1e-7, ridge = 1e-8, min_eigen = 1e-10,
               psi_floor = 0.005, n_check_starts = 4L, check_seed = 1L, check_tol = 1e-2,
               check_ll_tol = 0.05)
  ctrl[names(control)] <- control

  # Pre-process data
  internal_data <- .preprocess_data(S_list, nu, scale_method, alpha_normalization)
  p <- internal_data$p

  if (k > p) {
    stop(sprintf("k (%d) cannot exceed p (%d).", k, p), call. = FALSE)
  }

  # Check graph connectivity (warning only, same as fit_covcomb)
  observed_sets <- lapply(internal_data$samples, function(s) s$O_k)
  connectivity  <- .check_graph_connectivity(p, observed_sets)
  if (!connectivity$is_connected) {
    warning(
      sprintf(
        "The observation pattern creates %d disconnected component%s. ",
        connectivity$num_components,
        if (connectivity$num_components > 1L) "s" else ""
      ),
      "Variables in different components cannot be jointly estimated. ",
      "Consider using only samples that observe overlapping variable sets.",
      call. = FALSE
    )
  }

  # Initialize full covariance Sigma from which we derive Lambda, Psi.
  # For "identity" init we use avg_padded to get sensible starting loadings,
  # then run the outer EM from the factor reconstruction of that avg matrix.
  # This avoids the degenerate case where identity's eigenvectors point along
  # coordinate axes, creating Psi=0 for one variable on the first iteration.
  init_for_loadings <- if (identical(init_sigma, "identity")) "avg_padded" else init_sigma
  sigma_init <- .initialize_sigma(internal_data, init_for_loadings)
  sigma_init  <- .project_to_pd(sigma_init, ctrl$min_eigen)

  # Derive initial Lambda and Psi from sigma_init via eigen-decomposition
  eig_init    <- eigen(sigma_init, symmetric = TRUE)
  # Use top-k eigenvectors scaled by sqrt(eigenvalue) as initial loadings
  Lambda_cur  <- eig_init$vectors[, seq_len(k), drop = FALSE] %*%
                   diag(sqrt(pmax(eig_init$values[seq_len(k)], 0)),
                        nrow = k)
  # Clamp Psi: each diagonal element must be at least 0.01 * diagonal of sigma_init
  # to avoid degenerate near-zero unique variances at initialization (relative to
  # each variable's scale; audit P5).
  min_psi_init <- pmax(0.01, ctrl$psi_floor) * diag(sigma_init)

  # Lower bound on unique variances: Psi_i >= psi_floor * v_i, with v_i the pooled
  # observed variance of variable i (sum_k W_k,ii / alpha_k over the studies observing
  # i, divided by their sum of nu_k). psi_floor = 0.005 is the bound stats::factanal
  # uses on the correlation scale. Without it a Heywood case (Psi_i -> 0) converges
  # sublinearly and never meets the stopping rule. The bound is relative to the data,
  # so the fit is scale equivariant (an absolute 1e-8 changed fits of covariances of
  # 1e-8 by 19%), and it is fixed across iterations, so the likelihood history is
  # monotone (a bound recomputed from each E-step's T moves the constraint set and
  # decreased the likelihood in 3 of 100 one-factor fits; audit P6, T5 section C).
  # Under the ECME rescaling (Sigma -> g Sigma) the bound is rescaled with Psi.
  v_num <- numeric(p); v_den <- numeric(p)
  for (s in internal_data$samples) {
    v_num[s$O_k] <- v_num[s$O_k] + diag(s$W_k) / s$alpha_k
    v_den[s$O_k] <- v_den[s$O_k] + s$nu
  }
  psi_floor <- ctrl$psi_floor * v_num / v_den
  Psi_cur      <- pmax(diag(sigma_init) - rowSums(Lambda_cur^2), min_psi_init, psi_floor)

  # Reconstruct starting Sigma from factor structure
  sigma_current <- Lambda_cur %*% t(Lambda_cur) + diag(Psi_cur, nrow = p)
  sigma_current <- .project_to_pd(sigma_current, ctrl$min_eigen)

  # EM loop
  history <- data.frame(
    iteration            = integer(),
    rel_change           = numeric(),
    log_likelihood       = numeric(),
    log_likelihood_per_df = numeric()
  )
  converged      <- FALSE
  rel_change     <- NA_real_
  iterations_used <- 0L
  total_nu       <- sum(sapply(internal_data$samples, function(s) s$nu))
  sample_ids     <- names(internal_data$samples)

  # Stopping rule as in fit_covcomb (audit P4/P5): steps on co-observed entries
  # and on log alpha; stop when step and estimated distance are both below tol.
  co_obs <- .compute_coverage(internal_data) > 0
  steps <- numeric(0)
  rate <- NA_real_
  est_distance <- NA_real_

  for (i in seq_len(ctrl$max_iter)) {
    alpha_old <- vapply(internal_data$samples, function(s) s$alpha_k, numeric(1L))

    # ---- E-step (uses full p x p Sigma) ----
    w_tilde_list <- lapply(internal_data$samples, function(s) {
      .e_step_k(sigma_current, s, ctrl$ridge)
    })

    # ---- Sufficient statistic T = (sum_k W_tilde_k / alpha_k) / sum_k nu_k ----
    w_sum <- Reduce(`+`, lapply(sample_ids, function(id) {
      w_tilde_list[[id]] / internal_data$samples[[id]]$alpha_k
    }))
    T_mat <- .symmetrize(w_sum / total_nu)

    # ---- FA M-step: Rubin-Thayer 1982 inner iterations (generalised EM) ----
    # The inner loop maximises Q for this T. It uses the same distance-based stop as
    # the outer loop (a small step is not a small distance: near a Heywood bound the
    # inner rate is about 0.99), to tol / 10, capped at max_fa_inner steps.
    max_fa_inner <- 200L
    tol_fa       <- ctrl$tol / 10
    inner_steps  <- numeric(0)

    for (fa_iter in seq_len(max_fa_inner)) {
      Lambda_old <- Lambda_cur
      Psi_old    <- Psi_cur

      Psi_inv    <- diag(1 / Psi_cur, nrow = p)

      # Phi (k x p) = (Lambda' Psi^{-1} Lambda + I_k)^{-1} Lambda' Psi^{-1}
      LtPsiInv   <- t(Lambda_cur) %*% Psi_inv        # k x p
      LtPsiInvL  <- LtPsiInv %*% Lambda_cur          # k x k
      Phi        <- .safe_chol_inverse(LtPsiInvL + diag(k),
                                        ridge = ctrl$ridge) %*% LtPsiInv  # k x p

      # Lambda_new = T Phi' (Phi T Phi' + I_k - Phi Lambda)^{-1}
      PhiT       <- Phi %*% T_mat                     # k x p
      PhiTPhi_t  <- PhiT %*% t(Phi)                   # k x k
      rhs_mat    <- PhiTPhi_t + diag(k) - Phi %*% Lambda_cur   # k x k
      Lambda_new <- T_mat %*% t(Phi) %*% .safe_chol_inverse(rhs_mat,
                                                              ridge = ctrl$ridge)

      # Psi_new = diag(T - Lambda_new Phi T), at least the fixed bound psi_floor
      Psi_new    <- pmax(diag(T_mat - Lambda_new %*% PhiT), psi_floor)

      Lambda_cur <- Lambda_new
      Psi_cur    <- Psi_new

      fa_change <- max(
        max(abs(Lambda_cur - Lambda_old)) / max(max(abs(Lambda_old)), .Machine$double.xmin),
        max(abs(Psi_cur    - Psi_old) / Psi_old)
      )
      inner_steps[fa_iter] <- fa_change
      if (.linear_convergence_check(inner_steps, tol_fa)$converged) break
    }

    # Reconstruct Sigma from factor model
    sigma_new <- Lambda_cur %*% t(Lambda_cur) + diag(Psi_cur, nrow = p)
    sigma_new <- .project_to_pd(sigma_new, ctrl$min_eigen)

    # ---- alpha given the factor Sigma (ECME; audit P5, T4 section 5, T7 section 8) ----
    if (internal_data$scale_method == "estimate") {
      scaled        <- .update_alpha(sigma_new, internal_data, ctrl$ridge)
      internal_data <- scaled$internal_data
      sigma_new     <- sigma_new * scaled$g
      Lambda_cur    <- Lambda_cur * sqrt(scaled$g)
      Psi_cur       <- Psi_cur * scaled$g
      psi_floor     <- psi_floor * scaled$g
    }

    denom      <- max(sqrt(sum(sigma_current[co_obs]^2)), .Machine$double.eps)
    rel_change <- sqrt(sum((sigma_new - sigma_current)[co_obs]^2)) / denom
    if (internal_data$scale_method == "estimate") {
      alpha_new  <- vapply(internal_data$samples, function(s) s$alpha_k, numeric(1L))
      rel_change <- max(rel_change, max(abs(log(alpha_new) - log(alpha_old))))
    }
    steps[i] <- rel_change

    loglik         <- as.numeric(.compute_loglik(sigma_new, internal_data))
    loglik_per_df  <- loglik / total_nu
    history[i, ]   <- list(
      iteration            = i,
      rel_change           = rel_change,
      log_likelihood       = loglik,
      log_likelihood_per_df = loglik_per_df
    )

    sigma_current <- sigma_new
    iterations_used <- i

    conv_i <- .linear_convergence_check(steps, ctrl$tol)
    rate <- conv_i$rate
    est_distance <- conv_i$est_distance
    if (conv_i$converged) {
      converged <- TRUE
      break
    }
  }

  # Heywood (boundary) cases: unique variances at their lower bound.
  heywood <- internal_data$all_ids[Psi_cur <= psi_floor * (1 + 1e-8)]
  if (length(heywood) > 0L) {
    ex <- paste(utils::head(heywood, 5L), collapse = ", ")
    if (length(heywood) > 5L) ex <- paste0(ex, ", ...")
    warning(sprintf(paste0(
      "Heywood case: the unique variance of %d variable%s (%s) is at its lower bound, ",
      "control$psi_floor = %.3g times the pooled observed variance (as in stats::factanal). The unconstrained ",
      "%d-factor maximum has Psi = 0 there; estimates at the bound depend on psi_floor, and ",
      "standard errors and information criteria are unreliable."),
      length(heywood), if (length(heywood) > 1L) "s" else "", ex, ctrl$psi_floor, k), call. = FALSE)
  }
  if (!converged) {
    warning(sprintf(paste0(
      "EM (%d-factor model) did not converge in %d iterations (last relative step %.2e, ",
      "estimated distance to the fixed point %.2e, rate %.4f). Increase control$max_iter."),
      k, iterations_used, rel_change, est_distance, rate), call. = FALSE)
  }

  # Apply varimax rotation to Lambda for identifiability.
  # Guard against all-zero rows (variables never observed in any study), which
  # cause varimax to produce NaN via 0/0 in its internal row-normalization step.
  Lambda_hat <- Lambda_cur
  if (k > 1L) {
    row_norms  <- sqrt(rowSums(Lambda_hat^2))
    active     <- row_norms > .Machine$double.eps
    if (any(active)) {
      rot              <- stats::varimax(Lambda_hat[active, , drop = FALSE])
      Lambda_hat[active, ] <- rot$loadings[]
    }
  }
  Psi_hat <- Psi_cur

  # Reconstruct final Sigma (after possible varimax rotation; rotation preserves LL'=LL')
  Sigma_hat <- Lambda_hat %*% t(Lambda_hat) + diag(Psi_hat, nrow = p)
  dimnames(Sigma_hat) <- list(internal_data$all_ids, internal_data$all_ids)
  rownames(Lambda_hat) <- internal_data$all_ids

  # Compute alpha_hat
  sample_names <- names(S_list)
  if (is.null(sample_names)) sample_names <- as.character(seq_along(S_list))
  alpha_hat <- if (scale_method == "estimate") {
    setNames(sapply(internal_data$samples, `[[`, "alpha_k"), sample_names)
  } else {
    setNames(rep(1, length(S_list)), sample_names)
  }

  # S_hat and S_hat_scale
  if (scale_method == "estimate") {
    if (alpha_normalization == "geometric") {
      S_hat_scale <- 1
    } else {
      S_hat_scale <- mean(alpha_hat)
    }
    S_hat <- S_hat_scale * Sigma_hat
  } else {
    S_hat_scale <- 1
    S_hat       <- Sigma_hat
  }
  dimnames(S_hat) <- dimnames(Sigma_hat)

  result <- list(
    Sigma_hat  = Sigma_hat,
    S_hat      = S_hat,
    S_hat_scale = S_hat_scale,
    alpha_hat  = alpha_hat,
    scale_method = scale_method,
    se_method  = "none",
    Sigma_se   = NULL,
    S_hat_se   = NULL,
    bootstrap  = NULL,
    bootstrap_samples = NULL,
    convergence = list(
      converged    = converged,
      iterations   = iterations_used,
      final_rel_change = rel_change,
      rate         = rate,
      est_distance = est_distance,
      heywood      = heywood
    ),
    history    = history,
    # Factor model extras
    Lambda_hat = Lambda_hat,
    Psi_hat    = Psi_hat,
    n_factors  = k,
    model      = "factor",
    call       = call
  )
  result$nu <- nu
  np <- .n_params_identified(
    co_obs, k = k, scale_method = scale_method, K = length(internal_data$samples),
    n_components = connectivity$num_components)
  result$n_params <- as.numeric(np)
  if (isTRUE(attr(np, "approximate"))) result$n_params_approximate <- TRUE
  ll_final <- .compute_loglik(sigma_current, internal_data)
  result$loglik_constant_omitted <- attr(ll_final, "omitted")
  result$loglik_singular_input <- attr(ll_final, "singular")
  .loglik_omitted_warning(result$loglik_singular_input)
  result <- structure(result, class = "covcomb")

  if (ctrl$n_check_starts > 0L) {
    result <- .start_check(result, S_list, nu, k, scale_method, alpha_normalization,
                           control, ctrl, internal_data)
  }
  result
}

# Start-dependence check for a factor fit (audit step P2).
#
# A factor model can leave entries for never-jointly-observed pairs undetermined
# (e.g. one factor on a chain of two studies, or k factors with an overlap of
# loading rank < k). The observed-data likelihood is then flat along a set of
# Sigma values, and the fitted value depends on the start. Refit from
# ctrl$n_check_starts random starts (fixed seed; the global RNG is restored).
# Among fits within ctrl$check_ll_tol (0.05: 2 * delta = 0.1, negligible on the
# chi-square scale, and wide enough for EM's slow progress along flat directions)
# of the best log-likelihood, entries whose
# range relative to sqrt(Sigma_ii Sigma_jj) exceeds ctrl$check_tol are flagged.
# A start that reaches a higher log-likelihood replaces the fit. Runs only when
# some pair is never observed jointly: that is where extrapolation happens.
.start_check <- function(fit, S_list, nu, k, scale_method, alpha_normalization,
                         control, ctrl, internal_data) {
  cover <- .compute_coverage(internal_data)
  if (all(cover > 0)) return(fit)
  p <- internal_data$p
  ids <- internal_data$all_ids

  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (has_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (has_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(ctrl$check_seed)

  sd0 <- sqrt(pmax(diag(fit$Sigma_hat), .Machine$double.eps))
  ctrl_sub <- control
  ctrl_sub$n_check_starts <- 0L
  fits <- list(fit)
  for (r in seq_len(ctrl$n_check_starts)) {
    A <- matrix(stats::rnorm(p * p), p)
    R0 <- stats::cov2cor(crossprod(A) / p + diag(0.2, p))
    S0 <- R0 * (sd0 %o% sd0)
    dimnames(S0) <- list(ids, ids)
    f_r <- tryCatch(
      suppressWarnings(suppressMessages(fit_fa_em(
        S_list, nu, k = k, scale_method = scale_method,
        alpha_normalization = alpha_normalization, init_sigma = S0, control = ctrl_sub))),
      error = function(e) NULL)
    if (!is.null(f_r)) fits[[length(fits) + 1L]] <- f_r
  }

  lls <- vapply(fits, function(f) utils::tail(f$history$log_likelihood, 1L), numeric(1L))
  ll_tol <- ctrl$check_ll_tol
  best <- which.max(lls)
  replaced <- lls[best] > lls[1L] + ll_tol
  if (replaced) {
    keep_check <- fit
    fit <- fits[[best]]
    fit$call <- keep_check$call
    warning(sprintf(
      "The default start reached a lower log-likelihood (%.4f) than a random start (%.4f); the better fit is returned.",
      lls[1L], lls[best]), call. = FALSE)
  }
  top <- fits[lls >= lls[best] - ll_tol]
  arr <- vapply(top, function(f) f$Sigma_hat[ids, ids], matrix(0, p, p))
  spread <- apply(arr, c(1, 2), function(x) diff(range(x)))
  sdb <- sqrt(pmax(diag(fit$Sigma_hat), .Machine$double.eps))
  rel <- spread / (sdb %o% sdb)
  nd <- rel > ctrl$check_tol
  dimnames(spread) <- dimnames(nd) <- list(ids, ids)
  n_nd <- sum(nd[upper.tri(nd, diag = TRUE)])

  conv <- vapply(fits, function(f) isTRUE(f$convergence$converged), logical(1L))
  fit$start_check <- list(
    n_starts = length(fits),
    n_converged = sum(conv),
    n_at_top = length(top),
    log_likelihoods = lls,
    spread = spread,
    not_determined = nd,
    n_not_determined = n_nd,
    replaced_default = replaced
  )
  if (n_nd > 0L) {
    w <- which(nd & upper.tri(nd, diag = TRUE), arr.ind = TRUE)
    ex <- paste(sprintf("%s~%s", ids[w[, 1]], ids[w[, 2]]), collapse = ", ")
    if (nchar(ex) > 80) ex <- paste0(substr(ex, 1, 77), "...")
    warning(sprintf(paste0(
      "%d entr%s of Sigma_hat (e.g. %s) differ across starting values with equal log-likelihood: ",
      "the %d-factor model does not determine them from these data. See fit$start_check."),
      n_nd, if (n_nd == 1L) "y" else "ies", ex, k), call. = FALSE)
  } else if (!all(conv)) {
    # Along a flat or nearly flat direction EM moves slowly; unconverged fits
    # can agree only because none has travelled far. Do not report a pass.
    warning(sprintf(paste0(
      "Start-dependence check inconclusive: %d of %d fits did not converge within max_iter = %d, ",
      "so agreement across starts does not show that the %d-factor model determines the ",
      "never-observed entries. Increase control$max_iter."),
      sum(!conv), length(conv), as.integer(ctrl$max_iter), k), call. = FALSE)
  }
  fit
}
