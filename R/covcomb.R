#' CovCombR: EM Algorithm for Combining Incomplete Covariance Matrices
#'
#' @description
#' This package implements the Expectation-Maximization (EM) algorithm to recover
#' a combined covariance (or genetic relationship) matrix from incomplete covariance
#' inputs. The algorithm estimates the Wishart scale parameter (per-df covariance)
#' and provides an aggregated estimate suitable for downstream prediction tasks.
#'
#' @details
#' The main function is \code{\link{fit_covcomb}}, which estimates a covariance
#' matrix from a collection of incomplete Wishart matrices. The algorithm uses:
#' \itemize{
#'   \item E-step: Conditional expectations for partitioned Wishart distributions
#'   \item M-step: Maximum likelihood updates for covariance and scale parameters
#'   \item Numerical stability: Cholesky decomposition for matrix inversions
#' }
#'
#' @references
#' McLachlan, G. J., & Krishnan, T. (2008). The EM Algorithm and Extensions (2nd ed.).
#' Wiley Series in Probability and Statistics.
#'
#' @importFrom stats cov2cor setNames
#' @keywords internal
"_PACKAGE"

# -- S3 Methods --------------------------------

#' Print method for covcomb objects
#'
#' @param x An object of class \code{covcomb}
#' @param ... Additional arguments (unused)
#' @return Invisibly returns the input object
#' @export
#' @method print covcomb
print.covcomb <- function(x, ...) {
  cat("Wishart EM Covariance Combination\n")
  cat("Call: ")
  print(x$call)

  status <- if (x$convergence$converged) "converged" else "did not converge"
  cat(sprintf(
    "\nStatus: %s in %d iterations\n",
    status, x$convergence$iterations
  ))
  cat(sprintf("Final relative change: %.2e\n", x$convergence$final_rel_change))
  cat(sprintf(
    "\nCombined covariance matrix (Sigma_hat): %d x %d\n",
    nrow(x$Sigma_hat), ncol(x$Sigma_hat)
  ))
  cat(sprintf("  Mean diagonal: %.4f\n", mean(diag(x$Sigma_hat))))
  n_na <- sum(is.na(x$Sigma_hat[upper.tri(x$Sigma_hat)]))
  if (n_na > 0L) {
    cat(sprintf("  %d never-jointly-observed pairs returned as NA (see $identifiability)\n", n_na))
  } else {
    cat(sprintf("  Condition number: %.2e\n", kappa(x$Sigma_hat, exact = FALSE)))
  }
  if (!is.null(x$Sigma_se)) {
    cat(sprintf("  Mean SE: %.4f\n", mean(x$Sigma_se, na.rm = TRUE)))
  }
  if (abs(x$S_hat_scale - 1) > 1e-10) {
    cat(sprintf("\nS_hat (rescaled): %d x %d\n", nrow(x$S_hat), ncol(x$S_hat)))
    cat(sprintf("  S_hat_scale: %.4f\n", x$S_hat_scale))
    cat(sprintf("  Mean diagonal: %.4f\n", mean(diag(x$S_hat))))
  }
  if (!is.null(x$alpha_hat) && !all(abs(x$alpha_hat - 1) < 1e-10)) {
    cat("\nEstimated scale factors (alpha_hat):\n")
    print(round(sort(x$alpha_hat), 4))
  }

  invisible(x)
}

#' Summary method for covcomb objects
#'
#' @param object An object of class \code{covcomb}
#' @param ... Additional arguments (unused)
#' @return Invisibly returns the input object
#' @export
#' @method summary covcomb
summary.covcomb <- function(object, ...) {
  print(object)

  if (!anyNA(object$Sigma_hat)) {
    cat("\nEigenvalue spectrum (Sigma_hat):\n")
    eig_sigma <- eigen(object$Sigma_hat, symmetric = TRUE, only.values = TRUE)$values
    print(summary(eig_sigma))
  }

  if (!is.null(object$Sigma_se)) {
    cat(sprintf("\nStandard errors (method: %s):\n", object$se_method))
    print(summary(as.numeric(object$Sigma_se)))
  }

  idf <- object$identifiability
  if (!is.null(idf)) {
    cat("\nIdentifiability:\n")
    if (idf$n_unidentified_pairs == 0L) {
      cat("  All variable pairs are jointly observed in at least one sample.\n")
    } else {
      cat(sprintf(
        "  %d of %d pairs (%.1f%%) are never jointly observed.\n",
        idf$n_unidentified_pairs, idf$n_total_pairs,
        100 * idf$fraction_unidentified
      ))
      if (identical(idf$model, "free")) {
        cat(switch(if (is.null(object$unobserved)) "start" else object$unobserved,
          na = "  Under free Sigma the data say nothing about them; returned as NA.\n",
          maxdet = "  Filled by max-det completion (conditional independence assumed).\n",
          start = "  Under free Sigma these entries reflect init_sigma, not data.\n"))
      } else {
        cat("  These entries rest on the factor assumption, not observation.\n")
      }
      cat("  See $identifiability$unidentified_pairs.\n")
    }
  }

  invisible(object)
}

#' Extract covariance matrix from covcomb object
#'
#' @param object An object of class \code{covcomb}
#' @param ... Additional arguments (unused)
#' @return The estimated covariance matrix
#' @export
#' @method coef covcomb
coef.covcomb <- function(object, ...) {
  object$Sigma_hat
}

#' Fitted covariance matrix for covcomb object
#'
#' @param object An object of class \code{covcomb}
#' @param ... Additional arguments (unused)
#' @return The combined covariance estimate on the aggregated scale (S_hat)
#' @export
#' @method fitted covcomb
fitted.covcomb <- function(object, ...) {
  object$S_hat
}

# -- Main Function --------------------------------

#' Fit Wishart EM Model
#'
#' @description
#' Estimates a common covariance matrix from incomplete sample covariance matrices using
#' the EM algorithm. Handles missing data patterns and heterogeneous scaling.
#'
#' @param S_list Named list of sample covariance matrices (e.g., from \code{cov(X)}).
#'   Each matrix is a positive semidefinite principal submatrix with row/column
#'   names identifying observed variables.
#' @param nu Named numeric vector of degrees of freedom for each sample (for a sample
#'   covariance matrix, the sample size minus 1). A single sample may have fewer degrees of
#'   freedom than variables (a singular input); what matters is that, for each sample's
#'   variable set, the total \code{nu} of the samples observing all of it is at least its
#'   size (the fit warns otherwise). Estimates, standard errors and model choice depend on
#'   \code{nu}; for inputs without an exact value (e.g. genomic relationship matrices),
#'   check how results change with it.
#' @param scale_method Scaling method: \code{"none"} (default) or \code{"estimate"}
#' @param alpha_normalization Normalization method for scale factors when
#'   \code{scale_method = "estimate"}. Options:
#'   \itemize{
#'     \item \code{"geometric"} (default): Constrains the geometric mean to 1,
#'           i.e., \eqn{(\prod_{k=1}^K \alpha_k)^{1/K} = 1}. Preferred for multiplicative effects.
#'     \item \code{"arithmetic"}: Constrains the arithmetic mean to 1,
#'           i.e., \eqn{(1/K) \sum_{k=1}^K \alpha_k = 1}.
#'   }
#'   This parameter is ignored when \code{scale_method = "none"}.
#' @param init_sigma Initial covariance matrix or initialization method
#'   (\code{"avg_padded"} or \code{"identity"})
#'   A matrix with dimnames is matched to the variables by name; an unnamed
#'   matrix is taken in the order of the sorted variable names (the order of
#'   \code{Sigma_hat}). Under the free model, entries for pairs never observed
#'   together keep values determined by this start.
#' @param control List of control parameters:
#'   \itemize{
#'     \item \code{max_iter}: Maximum iterations (default: 500)
#'     \item \code{tol}: Convergence tolerance (default: 1e-7)
#'     \item \code{ridge}: Ridge parameter for stability (default: 1e-8)
#'     \item \code{min_eigen}: Minimum eigenvalue threshold (default: 1e-10)
#'     \item \code{overlap_tol}: Factor models: smallest ratio of the \eqn{k}-th to
#'       the first singular value of the fitted loadings of a study or of an overlap
#'       for it to count in the identification check (default: 1e-6, numerical rank
#'       deficiency only; a warning is given when the smallest ratio used is below 0.1); see
#'       \code{\link{identifiability_report}}
#'     \item \code{bootstrap}: Optional list controlling bootstrap SE computation with elements:
#'       \itemize{
#'         \item \code{B}: Number of bootstrap replicates (minimum: 2, default: 200)
#'         \item \code{seed}: Optional RNG seed for reproducibility
#'         \item \code{progress}: Logical; print simple progress updates if \code{TRUE}
#'         \item \code{verbose}: Logical; emit messages for failed replicates when \code{TRUE}
#'         \item \code{retain_samples}: Logical; keep the bootstrap sample array in the result when \code{TRUE}
#'         \item \code{init_sigma}: Initialization passed to bootstrap fits (defaults to the converged \code{Sigma_hat})
#'       }
#'     \item \code{sem}: Optional list controlling SEM SE computation with elements:
#'       \itemize{
#'         \item \code{h}: Finite difference step size for computing EM rate matrix (default: 1e-6)
#'         \item \code{ridge}: Ridge parameter for numerical stability (default: uses \code{control$ridge})
#'       }
#'   }
#' @param se_method Standard error method: \code{"none"}, \code{"plugin"} (default),
#'   \code{"information"} (free model; exact expected information),
#'   \code{"bootstrap"}, or \code{"sem"} (deprecated; use \code{"information"}). Entries the design does not identify
#'   (never-observed pairs in the free model; for factor models, entries not
#'   determined by the co-observed ones) get \code{NA} under every method.
#' @param n_factors Number of latent factors for the covariance model. Controls
#'   how the combined covariance is parameterized:
#'   \itemize{
#'     \item \code{"auto"} (default): Automatically selects the number of factors by
#'           fitting models for \eqn{k = 1, 2, \ldots, k_{\max}} plus the unconstrained
#'           free-\eqn{\Sigma} model, then choosing the best by BIC (or AIC if
#'           \code{control$ic = "AIC"}). Selection prefers converged candidates with
#'           finite scores. If none converged, the result is provisional and a
#'           warning is issued. Large problems may be better suited to explicit ranks.
#'     \item Integer \eqn{k \geq 1}: Fit a k-factor model
#'           \eqn{\Sigma = \Lambda\Lambda^\top + \Psi} with Rubin-Thayer EM.
#'           A factor model can determine covariances between variables never
#'           jointly observed, depending on \eqn{k} and the overlaps: for \eqn{k = 1},
#'           when the co-observation graph has an odd cycle (e.g. a study of three
#'           variables) in the relevant component; for \eqn{k \ge 2}, for example
#'           studies of at least \eqn{2k+1} variables linked by overlaps of at least
#'           \eqn{k}. \code{fit$identifiability$status} gives each entry's status;
#'           entries "not identified" are \code{NA} (see \code{unobserved}) and
#'           a warning lists those "not established".
#'     \item \code{NULL} or \code{"free"}: Fit the unconstrained free-\eqn{\Sigma}
#'           model. This is the original CovCombR algorithm. It is only identifiable
#'           when every variable pair \eqn{(i,j)} is jointly observed in at least
#'           one study. Use with caution on chain-pattern designs.
#'   }
#' @param unobserved What the free model returns for pairs of variables never
#'   observed in the same study. The observed-data likelihood does not depend
#'   on these entries, so the data say nothing about them.
#'   \itemize{
#'     \item \code{"na"} (default): \code{NA} in \code{Sigma_hat},
#'           \code{S_hat} and the standard errors.
#'     \item \code{"maxdet"}: the maximum-determinant completion of the
#'           identified entries. Its precision matrix is zero at these pairs,
#'           so it assumes the two variables are conditionally independent
#'           given all others. An assumption, not an estimate; standard errors
#'           there are \code{NA}.
#'     \item \code{"start"}: the values the EM iteration leaves from
#'           \code{init_sigma} (behaviour up to 1.7.1). The default identity
#'           start shrinks them towards 0. Standard errors there are \code{NA}.
#'   }
#'   Factor models: \code{"na"} returns \code{NA} for entries the k-factor model
#'   does not identify (\code{fit$identifiability$status}); the other two keep
#'   the fitted value.
#'   The saturation point (beyond which additional factors add no new parameters
#'   relative to free-\eqn{\Sigma}) is \eqn{k_{\max} = \lfloor(2p+1-\sqrt{8p+1})/2\rfloor}.
#'
#' @section Standard Error Method Selection:
#'
#' \describe{
#'   \item{\strong{plugin} (default)}{Closed form, instant; free and factor models. Upper
#'     bound on the exact SE with fixed scales (exact with complete data); can be too small
#'     with \code{scale_method = "estimate"}.}
#'   \item{\strong{information}}{Exact (expected information), including the scale factors
#'     when estimated. Free model only.}
#'   \item{\strong{bootstrap}}{Parametric Wishart bootstrap; free and factor models. The only
#'     method giving SEs for never-observed entries that a factor model identifies; valid
#'     only under the fitted model.}
#'   \item{\strong{sem}}{Deprecated; use \code{"information"}.}
#' }
#' Every method returns \code{NA} for entries the design does not identify.
#'
#' See \code{vignette("standard-errors")} for detailed comparison and selection guide.
#'
#' @details
#' The EM algorithm iterates between:
#' \itemize{
#'   \item \strong{E-step}: Computes conditional expectations of missing Wishart blocks
#'   \item \strong{M-step}: Updates covariance matrix and optional scale factors
#' }
#'
#' \strong{Standard Errors:}
#' Under every method, entries the design does not identify get \code{NA}: pairs never
#' observed together in the free model; for a factor model, never-observed entries not
#' determined by the co-observed ones (for example \eqn{\sigma_{13}} in a one-factor fit
#' of the chain \{1, 2\}, \{2, 3\}).
#' \itemize{
#'   \item \code{"plugin"}: closed-form Wishart variance with per-entry coverage
#'         weights, \eqn{(\Sigma_{ij}^2 + \Sigma_{ii}\Sigma_{jj}) / N_{ij}}. With the scales
#'         fixed this is an upper bound on the asymptotic standard error: exact for
#'         completely observed data, conservative with missing data (the pooled
#'         estimator it describes is unbiased, and the maximum likelihood estimator is at
#'         least as precise). With \code{scale_method = "estimate"} it ignores the
#'         uncertainty in the scales and can be too small.
#'   \item \code{"information"} (free model): exact expected information of the
#'         observed-data likelihood in the jointly observed entries, and in the scales when
#'         they are estimated (with the normalisation as a constraint). Closed form; the
#'         cost grows with the square of the number of observed entries (limit 5000).
#'   \item \code{"bootstrap"}: parametric bootstrap that simulates new incomplete Wishart
#'         samples from the fitted model \code{B} times and refits the same model.
#'         Replicates that do not converge are kept and counted
#'         (\code{fit$bootstrap$not_converged}). Model selection under
#'         \code{n_factors = "auto"} is not repeated, so its uncertainty is not included.
#'   \item \code{"sem"} (deprecated; use \code{"information"}): Supplemented EM
#'         (Meng & Rubin, 1991), observed information from finite differences of the EM
#'         map in a log-Cholesky parameterisation.
#' }
#'
#' Bootstrap behaviour can be customised through \code{control$bootstrap}; see the
#' argument details. SEM controls: \code{control$sem} with \code{h} (finite difference
#' step, default 1e-6) and \code{ridge}.
#'
#' @return Object of class \code{covcomb} containing:
#' \item{Sigma_hat}{Estimated combined covariance matrix. This is the primary output,
#'   at the same scale as the input sample covariances. Use this for downstream analysis
#'   and prediction, or with \code{Sigma_se} for inference.}
#' \item{S_hat}{Equal to \code{Sigma_hat} (kept for compatibility). The scale factors are
#'   normalised to geometric or arithmetic mean 1, so \code{S_hat_scale} is 1.}
#' \item{S_hat_scale}{Always 1 (see \code{S_hat}).}
#' \item{alpha_hat}{Scale factors for each input sample. Equals 1 when \code{scale_method != "estimate"}.}
#' \item{Sigma_se}{Standard error matrix on the per-df scale (if \code{se_method != "none"}).
#'   This provides standard errors for \code{Sigma_hat}.}
#' \item{S_hat_se}{Standard error matrix on the data scale (if \code{se_method != "none"})}
#' \item{bootstrap}{Bootstrap metadata (if \code{se_method = "bootstrap"})}
#' \item{bootstrap_samples}{Bootstrap covariance estimates (if \code{retain_samples = TRUE})}
#' \item{sem}{SEM diagnostics (if \code{se_method = "sem"}, deprecated), including:
#'   \itemize{
#'     \item \code{I_obs}: Observed information matrix in log-Cholesky parameterization
#'     \item \code{I_com}: Complete-data information matrix
#'     \item \code{R}: EM rate matrix
#'     \item \code{condition_number}: Condition number of observed information (for diagnostics)
#'     \item \code{min_eigenvalue}: Smallest eigenvalue of observed information (for diagnostics)
#'   }}
#' \item{convergence}{Convergence information (status, iterations, final change).
#'   Free fits distinguish an observed boundary (\code{boundary}) and a detected
#'   unbounded likelihood (\code{unbounded}). The \code{pooled_rank_deficient_sets} field
#'   records observed sets with numerically deficient pooled scatter. A fit with an
#'   unbounded likelihood has no fitted standard errors or max-det completion.}
#' \item{history}{Iteration history data frame with columns:
#'   \itemize{
#'     \item \code{iteration}: Iteration number
#'     \item \code{rel_change}: Relative change in Frobenius norm
#'     \item \code{log_likelihood}: Observed-data log-likelihood (includes normalizing constants)
#'     \item \code{log_likelihood_per_df}: Normalized log-likelihood per degree of freedom
#'           (interpretable metric for comparing models across different sample sizes)
#'   }}
#' \item{model}{Character string: \code{"factor"} for a k-factor fit,
#'   \code{"free"} for the unconstrained model (set when \code{n_factors = NULL}).}
#' \item{n_factors}{Integer number of factors, or \code{NA} for the free model.}
#' \item{Lambda_hat}{p x k factor loadings matrix (varimax-rotated), present when
#'   a factor model was fitted.}
#' \item{Psi_hat}{Length-p vector of unique variances, present when a factor model
#'   was fitted.}
#' \item{ic_table}{Data frame comparing all candidate models when
#'   \code{n_factors = "auto"}, with columns \code{n_factors}, \code{loglik},
#'   \code{n_params}, \code{AIC}, \code{BIC}, \code{converged}, \code{eligible},
#'   \code{n_not_established} and \code{n_not_identified} (never-observed pairs
#'   the candidate does not determine; see \code{\link{identifiability_report}}),
#'   \code{selected}. Nonfinite scores are excluded, and unconverged fits are
#'   excluded when a converged candidate has a finite score.}
#' \item{candidate_errors}{Named error messages from failed automatic candidates.}
#' \item{call}{Matched call}
#'
#' @section Understanding Outputs:
#'
#' \strong{PRIMARY OUTPUT:}
#' \itemize{
#'   \item \code{$Sigma_hat} - Combined covariance matrix. \strong{Use this for most applications.}
#'     Access via \code{coef(fit)}.
#'   \item \code{$Sigma_se} - Standard errors on Sigma_hat (if \code{se_method != "none"}).
#' }
#'
#' \strong{S_hat:} \code{$S_hat} (\code{fitted(fit)}) and \code{$S_hat_se} equal
#' \code{Sigma_hat} and \code{Sigma_se}: the scale factors are normalised to mean 1.
#'
#' \strong{SCALE PARAMETERS (when scale_method = "estimate"):}
#' \itemize{
#'   \item \code{$alpha_hat} - Per-study scale factors showing relative scaling across studies.
#'   \item Interpretation: Study k's data contributes with scale alpha_k × common Sigma.
#'   \item Ratios alpha_k / alpha_l are identified only for studies connected through shared variables.
#'   \item All equal to 1 when \code{scale_method = "none"}.
#'   \item Normalized by geometric mean (default) or arithmetic mean.
#' }
#'
#' \strong{Which output to use:}
#' \itemize{
#'   \item For most applications: Use \code{Sigma_hat} (via \code{coef(fit)})
#'   \item For genomic prediction, GWAS, downstream analysis: Use \code{Sigma_hat}
#'   \item For hypothesis testing with SEs: Use \code{Sigma_hat} with \code{Sigma_se}
#'   \item \code{S_hat} is primarily for compatibility and alternative presentations
#' }
#'
#' See \code{vignette("advanced-configuration")} for detailed explanation of the dual-scale system.
#'
#' @examples
#' # Simulate incomplete sample covariance matrices
#' set.seed(2025)
#' p <- 8
#' var_names <- paste0("V", 1:p)
#' true_Sigma <- diag(p)
#' dimnames(true_Sigma) <- list(var_names, var_names)
#' true_Sigma[1:4, 1:4] <- 0.7
#' diag(true_Sigma) <- 1
#'
#' # Generate 3 sample covariances with different missing patterns
#' # Simulate from Wishart, then convert to sample covariances
#' W1 <- stats::rWishart(1, 50, true_Sigma[1:5, 1:5])[, , 1]
#' S1 <- W1 / 50
#' dimnames(S1) <- list(var_names[1:5], var_names[1:5])
#'
#' W2 <- stats::rWishart(1, 60, true_Sigma[3:8, 3:8])[, , 1]
#' S2 <- W2 / 60
#' dimnames(S2) <- list(var_names[3:8], var_names[3:8])
#'
#' W3 <- stats::rWishart(1, 55, true_Sigma[c(1, 3, 5, 7), c(1, 3, 5, 7)])[, , 1]
#' S3 <- W3 / 55
#' dimnames(S3) <- list(var_names[c(1, 3, 5, 7)], var_names[c(1, 3, 5, 7)])
#'
#' S_list <- list(sample1 = S1, sample2 = S2, sample3 = S3)
#' nu <- c(sample1 = 50, sample2 = 60, sample3 = 55)
#'
#' # Which never-observed pairs can a model determine?
#' identifiability_report(S_list, n_factors = 1)
#'
#' # Free model with exact standard errors; never-observed pairs are NA
#' fit <- fit_covcomb(S_list, nu, n_factors = NULL, se_method = "information")
#' print(fit)
#' round(fit$Sigma_hat, 2)
#' round(fit$Sigma_se, 3)
#'
#' # One-factor model: also estimates the never-observed pairs it identifies.
#' # (The multi-start check, control$n_check_starts, is switched off here for speed;
#' # the report above shows these pairs are identified.)
#' fit1 <- fit_covcomb(S_list, nu, n_factors = 1, se_method = "plugin",
#'                     control = list(n_check_starts = 0))
#' fit1$identifiability$status
#'
#' \donttest{
#' # Automatic choice of the number of factors by BIC (fits k = 1, ..., k_max and
#' # the free model; slower)
#' fit_auto <- fit_covcomb(S_list, nu, se_method = "none")
#' fit_auto$ic_table
#' }

#'
#' @export

fit_covcomb <- function(S_list, nu,
                        scale_method = "none",
                        alpha_normalization = "geometric",
                        init_sigma = "identity",
                        control = list(),
                        se_method = "plugin",
                        n_factors = "auto",
                        unobserved = "na") {
  call <- match.call()
  if (identical(n_factors, "free")) n_factors <- NULL
  if (!is.null(n_factors) && !identical(n_factors, "auto")) {
    n_factors <- .positive_integer(n_factors, "n_factors")
  }
  .validate_fit_control(control)
  unobserved <- match.arg(unobserved, c("na", "maxdet", "start"))

  scale_method <- match.arg(scale_method, c("none", "estimate"))
  alpha_normalization <- match.arg(alpha_normalization, c("geometric", "arithmetic"))
  se_method <- match.arg(se_method, c("none", "plugin", "information", "bootstrap", "sem"))

  # Validate and normalise inputs (shared with fit_fa_em)
  v <- .validate_inputs(S_list, nu)
  S_list <- v$S_list
  nu <- v$nu

  # Dispatch to factor model if n_factors requested
  if (!is.null(n_factors)) {
    if (identical(n_factors, "auto")) {
      fa_result <- .fit_fa_auto(
        S_list = S_list, nu = nu,
        scale_method = scale_method,
        alpha_normalization = alpha_normalization,
        init_sigma = init_sigma,
        control = control,
        unobserved = unobserved
      )
    } else {
      k <- n_factors
      fa_result <- fit_fa_em(
        S_list = S_list, nu = nu, k = k,
        scale_method = scale_method,
        alpha_normalization = alpha_normalization,
        init_sigma = init_sigma,
        control = control
      )
    }

    fa_result$se_method <- se_method
    fa_result$call <- call

    # Recompute controls and coverage for SE computation (fit_fa_em/.fit_fa_auto
    # don't expose these, so we rebuild them the same way fit_covcomb does below)
    ctrl <- list(max_iter = 500, tol = 1e-7, ridge = 1e-8, min_eigen = 1e-10)
    ctrl[names(control)] <- control
    internal_data_fa <- .preprocess_data(S_list, nu, scale_method, alpha_normalization)
    coverage_mat_fa <- .compute_coverage(internal_data_fa)

    se_n_factors <- if (identical(fa_result$model, "factor")) fa_result$n_factors else NULL

    # Identification status of each entry (audit P8, T8): design rule, then the
    # sufficient condition rechecked with the fitted loadings.
    is_factor <- identical(fa_result$model, "factor")
    ident_fa <- NULL
    if (is_factor) {
      sets_fa <- lapply(internal_data_fa$samples, function(s) s$O_k)
      ids_fa <- internal_data_fa$all_ids
      ov_tol <- if (!is.null(control$overlap_tol)) control$overlap_tol else 1e-6
      status_fa <- .ident_status(sets_fa, internal_data_fa$p, fa_result$n_factors,
                                 Lambda = fa_result$Lambda_hat[ids_fa, , drop = FALSE],
                                 tol = ov_tol)
      dimnames(status_fa) <- list(ids_fa, ids_fa)
      ident_fa <- status_fa != "not identified"
    }

    fa_result <- .attach_se(
      fa_result,
      se_method = se_method,
      S_list = S_list,
      nu = nu,
      scale_method = scale_method,
      alpha_normalization = alpha_normalization,
      init_sigma = init_sigma,
      control = control,
      ctrl = ctrl,
      coverage_mat = coverage_mat_fa,
      n_factors = se_n_factors,
      ident = ident_fa
    )

    # The auto path may return the free candidate, which carries its own report.
    if (!is_factor) return(fa_result)

    unid_fa <- .unidentified_from_coverage(coverage_mat_fa, ids_fa)
    cnt <- .ident_counts(status_fa)
    if (nrow(unid_fa$pairs) > 0L) {
      unid_fa$pairs$status <- status_fa[cbind(unid_fa$pairs$var1, unid_fa$pairs$var2)]
    }
    fa_result$identifiability <- list(
      n_unidentified_pairs = unid_fa$n,
      n_total_pairs = unid_fa$total,
      fraction_unidentified = unid_fa$fraction,
      unidentified_pairs = unid_fa$pairs,
      never_mask = unid_fa$mask,
      status = status_fa,
      n_identified = cnt[["n_identified"]],
      n_not_established = cnt[["n_not_established"]],
      n_not_identified = cnt[["n_not_identified"]],
      min_overlap_ratio = attr(status_fa, "min_overlap_ratio"),
      model = "factor"
    )

    # Entries the k-factor model does not identify: NA by default, as for the free
    # model (decision 2026-11-29); unobserved = "maxdet" or "start" keep the fitted value.
    if (unobserved == "na" && cnt[["n_not_identified"]] > 0L) {
      bad <- status_fa == "not identified"
      fa_result$Sigma_hat[bad] <- NA_real_
      fa_result$S_hat[bad] <- NA_real_
    }

    if (unid_fa$n > 0L) {
      k_fa <- fa_result$n_factors
      head_txt <- sprintf(
        "%d of %d variable pairs (%.1f%%) are never jointly observed. Under the %d-factor model: ",
        unid_fa$n, unid_fa$total, 100 * unid_fa$fraction, k_fa)
      parts <- character()
      pick <- function(val) unid_fa$pairs[unid_fa$pairs$status == val, , drop = FALSE]
      if (cnt[["n_identified"]] > 0L) parts <- c(parts, sprintf(
        "%d identified by the observed entries (they rest on the factor assumption)",
        cnt[["n_identified"]]))
      if (cnt[["n_not_established"]] > 0L) parts <- c(parts, sprintf(
        "%d not established (e.g. %s): locally determined, but the overlaps are too small or too weak to exclude a second solution with the same fit",
        cnt[["n_not_established"]], .format_pairs(pick("not established"))))
      if (cnt[["n_not_identified"]] > 0L) parts <- c(parts, sprintf(
        "%d not identified (e.g. %s): the observed entries leave them free; %s",
        cnt[["n_not_identified"]], .format_pairs(pick("not identified")),
        if (unobserved == "na") "returned as NA" else "their values depend on the start; do not interpret them"))
      mor <- attr(status_fa, "min_overlap_ratio")
      weak <- cnt[["n_identified"]] > 0L && !is.null(mor) && mor < 0.1
      txt <- paste0(head_txt, paste(parts, collapse = "; "),
                    if (weak) sprintf(paste0(". The identified entries rest on a weak overlap (smallest ",
                      "singular-value ratio of overlap loadings %.3f): they are estimated imprecisely, and ",
                      "the data cannot rule out an overlap of lower rank, under which they are not identified"), mor) else "",
                    ". See fit$identifiability$status and identifiability_report().")
      if (cnt[["n_not_established"]] + cnt[["n_not_identified"]] > 0L || weak) {
        warning(txt, call. = FALSE)
      } else {
        message("Note: ", txt)
      }
    }

    return(fa_result)
  }

  # Set controls
  ctrl <- list(max_iter = 500, tol = 1e-7, ridge = 1e-8, min_eigen = 1e-10)
  ctrl[names(control)] <- control

  # Pre-process data
  # Convert sample covariances to Wishart matrices internally
  internal_data <- .preprocess_data(S_list, nu, scale_method, alpha_normalization)

  # Check graph connectivity
  observed_sets <- lapply(internal_data$samples, function(s) s$O_k)
  connectivity <- .check_graph_connectivity(internal_data$p, observed_sets)

  if (!connectivity$is_connected) {
    warning(
      sprintf(
        "The observation pattern creates %d disconnected component%s. ",
        connectivity$num_components,
        if (connectivity$num_components > 1) "s" else ""
      ),
      "Variables in different components cannot be jointly estimated. ",
      "Consider using only samples that observe overlapping variable sets.",
      if (scale_method == "estimate") paste0(
        " With scale_method = \"estimate\", the scale factors alpha_k are identified only ",
        "within each component: their ratios across components depend on the start.") else "",
      call. = FALSE
    )
  }

  # Existence of a maximiser (T6)
  rank_check <- .check_pooled_rank(internal_data)

  # Initialize
  sigma_current <- .initialize_sigma(internal_data, init_sigma)
  sigma_current <- .project_to_pd(sigma_current, ctrl$min_eigen)

  # EM loop
  history <- data.frame(
    iteration = integer(), rel_change = numeric(),
    log_likelihood = numeric(),
    log_likelihood_per_df = numeric()
  )
  converged <- FALSE
  rel_change <- NA_real_
  iterations_used <- 0L

  # Compute total degrees of freedom for normalization
  total_nu <- sum(sapply(internal_data$samples, function(s) s$nu))

  # Stopping rule (audit P4, T3 section 5). EM converges linearly; the step
  # size understates the distance to the fixed point by about 1/(1 - rate).
  # Steps are measured on entries of co-observed pairs only (the others are
  # not determined by the data) and on log alpha when scales are estimated.
  co_obs <- .compute_coverage(internal_data) > 0
  steps <- numeric(0)
  rate <- NA_real_
  est_distance <- NA_real_

  for (i in seq_len(ctrl$max_iter)) {
    alpha_old <- vapply(internal_data$samples, function(s) s$alpha_k, numeric(1))
    # E-step
    w_tilde_list <- lapply(internal_data$samples, function(s) {
      .e_step_k(sigma_current, s, ctrl$ridge)
    })

    # M-step
    m_result <- .m_step(w_tilde_list, internal_data, sigma_current, ridge = ctrl$ridge)
    sigma_new <- m_result$sigma_new
    internal_data <- m_result$internal_data

    # Ensure PD
    sigma_new <- .project_to_pd(sigma_new, ctrl$min_eigen)

    rel_change <- .relative_covariance_change(sigma_new, sigma_current, co_obs)
    if (scale_method == "estimate") {
      alpha_new <- vapply(internal_data$samples, function(s) s$alpha_k, numeric(1))
      rel_change <- max(rel_change, max(abs(log(alpha_new) - log(alpha_old))))
    }
    steps[i] <- rel_change
    loglik <- as.numeric(.compute_loglik(sigma_new, internal_data))
    loglik_per_df <- loglik / total_nu
    history[i, ] <- list(
      iteration = i,
      rel_change = rel_change,
      log_likelihood = loglik,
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

  # Boundary: a singular observed block means no interior maximiser was found
  # (T3 section 5.3, T6). Not reported as convergence.
  boundary <- .on_boundary(sigma_current, internal_data, ctrl$min_eigen)
  if (boundary || rank_check$unbounded) converged <- FALSE

  # Format output
  Sigma_hat <- sigma_current
  dimnames(Sigma_hat) <- list(internal_data$all_ids, internal_data$all_ids)

  # Compute alpha_hat
  sample_names <- names(S_list)
  if (is.null(sample_names)) sample_names <- as.character(seq_along(S_list))
  alpha_hat <- if (scale_method == "estimate") {
    setNames(sapply(internal_data$samples, `[[`, "alpha_k"), sample_names)
  } else {
    setNames(rep(1, length(S_list)), sample_names)
  }

  # Compute S_hat on data scale
  if (scale_method == "estimate") {
    # With geometric normalization, mean(alpha_hat) ≈ 1 by construction
    # so S_hat_scale adds no information. Set to 1 for clarity.
    if (alpha_normalization == "geometric") {
      S_hat_scale <- 1
    } else {
      # With arithmetic normalization, use the mean for rescaling
      S_hat_scale <- mean(alpha_hat)
    }
    S_hat <- S_hat_scale * Sigma_hat
  } else {
    S_hat_scale <- 1
    S_hat <- Sigma_hat
  }
  dimnames(S_hat) <- dimnames(Sigma_hat)

  coverage_mat <- .compute_coverage(internal_data)

  # Identifiability of individual entries. Graph connectivity, checked above,
  # is strictly weaker: a fully connected design can still leave most pairs
  # never jointly observed. The free-Sigma log-likelihood is exactly flat in
  # every such entry, so its fitted value comes from init_sigma, not the data.
  unid <- .unidentified_from_coverage(coverage_mat, internal_data$all_ids)
  if (rank_check$unbounded && unid$n > 0L && unobserved == "maxdet") {
    warning("Max-det completion is unavailable for an unbounded fit. ",
            "Never-observed entries are returned as NA.", call. = FALSE)
    unobserved <- "na"
  }
  identifiability <- list(
    n_unidentified_pairs = unid$n,
    n_total_pairs = unid$total,
    fraction_unidentified = unid$fraction,
    unidentified_pairs = unid$pairs,
    never_mask = unid$mask,
    model = "free"
  )

  if (unid$n > 0L) {
    warning(
      sprintf(
        paste0(
          "%d of %d variable pairs (%.1f%%) are never jointly observed: %s. ",
          "Under the free-Sigma model these entries are not identified because ",
          "the observed-data log-likelihood does not depend on them. %s ",
          "A factor model (n_factors = \"auto\") may identify them; ",
          "identifiability_report() lists them all."
        ),
        unid$n, unid$total, 100 * unid$fraction, .format_pairs(unid$pairs),
        switch(unobserved,
          na = "They are returned as NA (unobserved = \"na\").",
          maxdet = paste0("They are filled by the max-det completion (unobserved = \"maxdet\"), ",
                          "which assumes conditional independence given the other variables."),
          start = paste0("Their values are set by init_sigma, not by the data (unobserved = \"start\"); ",
                         "do not interpret them.")
        )
      ),
      call. = FALSE
    )
  }

  # Convergence and boundary warnings (audit P4)
  if (boundary) {
    warning(
      "Sigma_hat is on the boundary: an observed block is singular to within min_eigen. ",
      "The likelihood has no interior maximum here (for example, relationship matrices ",
      "centred within each study); estimates, the log-likelihood and AIC/BIC depend on ",
      "the eigenvalue floor. Not reported as converged.",
      call. = FALSE
    )
  } else if (rank_check$unbounded) {
    warning("The free-model likelihood is unbounded in a pooled scatter null direction. ",
            "The numerical iterate is not a maximum-likelihood estimate.", call. = FALSE)
  } else if (!converged) {
    warning(sprintf(paste0(
      "EM did not converge in %d iterations (last relative step %.2e, estimated ",
      "distance to the fixed point %.2e, rate %.4f). Increase control$max_iter."),
      iterations_used, rel_change, est_distance, rate), call. = FALSE)
  } else {
    # Conditioning of the identified part only: never-observed entries are not data.
    cond_num <- max(vapply(internal_data$samples, function(s) {
      kappa(Sigma_hat[s$O_k, s$O_k, drop = FALSE], exact = FALSE) }, numeric(1)))
    if (cond_num > 1e6) {
      warning("An observed block of Sigma_hat is very ill-conditioned (condition number ",
        sprintf("%.2e", cond_num), "): near-collinear variables or a nearly singular fit.",
        call. = FALSE
      )
    }
  }

  result <- list(
    Sigma_hat = Sigma_hat,
    S_hat = S_hat,
    S_hat_scale = S_hat_scale,
    alpha_hat = alpha_hat,
    scale_method = scale_method,
    se_method = se_method,
    Sigma_se = NULL,
    S_hat_se = NULL,
    bootstrap = NULL,
    bootstrap_samples = NULL,
    convergence = list(
      converged = converged,
      iterations = iterations_used,
      final_rel_change = rel_change,
      rate = rate,
      est_distance = est_distance,
      boundary = boundary,
      unbounded = rank_check$unbounded,
      pooled_rank_deficient_sets = rank_check$deficient
    ),
    history = history,
    identifiability = identifiability,
    call = call
  )
  result$nu <- nu
  np <- .n_params_identified(
    co_obs, k = NULL, scale_method = scale_method, K = length(internal_data$samples),
    n_components = connectivity$num_components)
  result$n_params <- as.numeric(np)
  if (isTRUE(attr(np, "approximate"))) result$n_params_approximate <- TRUE
  ll_final <- .compute_loglik(sigma_current, internal_data)
  result$loglik_constant_omitted <- attr(ll_final, "omitted")
  result$loglik_singular_input <- attr(ll_final, "singular")
  .loglik_omitted_warning(result$loglik_singular_input)

  if (!rank_check$unbounded) {
    result <- .attach_se(
      result,
      se_method = se_method,
      S_list = S_list,
      nu = nu,
      scale_method = scale_method,
      alpha_normalization = alpha_normalization,
      init_sigma = init_sigma,
      control = control,
      ctrl = ctrl,
      coverage_mat = coverage_mat,
      n_factors = NULL
    )
  }

  # Entries for never-jointly-observed pairs (decision 2026-11-29): NA by
  # default, max-det completion on request, start values only if asked for.
  result$unobserved <- unobserved
  if (unid$n > 0L) {
    nv <- unid$mask
    if (unobserved == "maxdet") {
      Sfull <- .maxdet_completion(result$Sigma_hat,
                                  lapply(internal_data$samples, function(s) s$O_k))
      dimnames(Sfull) <- dimnames(result$Sigma_hat)
      result$Sigma_hat <- Sfull
      result$S_hat <- S_hat_scale * Sfull
      dimnames(result$S_hat) <- dimnames(Sfull)
    } else if (unobserved == "na") {
      result$Sigma_hat[nv] <- NA_real_
      result$S_hat[nv] <- NA_real_
    }
    if (!is.null(result$Sigma_se)) result$Sigma_se[nv] <- NA_real_
    if (!is.null(result$S_hat_se)) result$S_hat_se[nv] <- NA_real_
  }

  structure(result, class = "covcomb")
}

# Maximum-determinant completion (Dempster 1972, covariance selection).
# Keeps Sigma[i, j] for every pair inside some observed block O_k and chooses
# the rest so that det is maximal; equivalently the precision is zero outside
# the blocks. Iterative proportional fitting on the precision: for each block
# C, K[C, C] <- K[C, C] + solve(Sigma[C, C]) - solve(solve(K)[C, C]). Each
# update leaves K zero outside the blocks and matches block C exactly.
.maxdet_completion <- function(Sigma, blocks, tol = 1e-10, max_sweeps = 5000L) {
  p <- nrow(Sigma)
  blocks <- lapply(blocks, function(b) sort(unique(as.integer(b))))
  blocks <- blocks[lengths(blocks) > 0L]
  inv_spec <- lapply(blocks, function(C) solve(Sigma[C, C, drop = FALSE]))
  K <- diag(1 / diag(Sigma), p)
  scale <- max(abs(diag(Sigma)))
  for (sweep in seq_len(max_sweeps)) {
    for (j in seq_along(blocks)) {
      C <- blocks[[j]]
      Scur <- solve(K)
      K[C, C] <- K[C, C] + inv_spec[[j]] - solve(Scur[C, C, drop = FALSE])
      K <- (K + t(K)) / 2
    }
    Scur <- solve(K)
    err <- max(vapply(blocks, function(C) max(abs(Scur[C, C] - Sigma[C, C])), numeric(1L)))
    if (err < tol * scale) break
  }
  if (err >= tol * scale) {
    warning(sprintf("Max-det completion did not converge in %d sweeps (block error %.2e).",
                    max_sweeps, err), call. = FALSE)
  }
  Scur <- (Scur + t(Scur)) / 2
  # Specified entries are returned exactly.
  for (C in blocks) Scur[C, C] <- Sigma[C, C]
  Scur
}

#' Attach Standard Errors to a Fitted covcomb Result
#'
#' @description
#' Shared SE-computation logic used by both the free-\eqn{\Sigma} fitting path
#' and the k-factor fitting path in \code{fit_covcomb()}. Computes plugin,
#' bootstrap, or SEM standard errors and attaches them (plus any diagnostic
#' metadata) to the result list.
#'
#' @param result Partially built \code{covcomb} result list (must contain at
#'   least \code{Sigma_hat}, \code{alpha_hat}, \code{S_hat_scale}).
#' @param n_factors Number of factors used for the fit (\code{NULL} for the
#'   free model, an integer for a k-factor model). Used so that bootstrap
#'   replicates refit the same model class as the original fit. SEM is only
#'   supported for the free model (\code{n_factors = NULL}).
#' @inheritParams fit_covcomb
#' @param ctrl Fully-resolved control list (defaults merged in).
#' @param coverage_mat Coverage matrix required for plugin SEs.
#'
#' @keywords internal
.attach_se <- function(result, se_method, S_list, nu, scale_method,
                       alpha_normalization, init_sigma, control, ctrl,
                       coverage_mat, n_factors = NULL, ident = NULL) {
  if (se_method == "none") {
    return(result)
  }

  if (se_method == "plugin") {
    result$Sigma_se <- compute_se_plugin(result$Sigma_hat, coverage_mat)
    # Audit P7 (T9 section 3): with alpha fixed this is an upper bound on the
    # asymptotic standard error (Cramer-Rao against the pooled unbiased estimator);
    # with alpha estimated it ignores the scale uncertainty and can be too small.
    if (identical(scale_method, "estimate")) {
      message(
        "Note: plug-in standard errors ignore the uncertainty in the estimated scales ",
        "alpha_k and can be too small (coverage 0.92 in a two-study example). ",
        "Use se_method = 'information' (free model) or 'bootstrap'."
      )
    } else {
      message(
        "Note: plug-in standard errors are an upper bound on the asymptotic standard ",
        "errors (exact for completely observed data, conservative with missing data). ",
        "For the free model, se_method = 'information' gives the exact values."
      )
    }
  } else if (se_method == "information") {
    if (!is.null(n_factors)) {
      stop(
        "se_method = 'information' is only available for the free-Sigma model ",
        "(n_factors = \"free\"). Use se_method = 'plugin' or 'bootstrap' with a factor model.",
        call. = FALSE
      )
    }
    info_res <- compute_se_information(
      Sigma_hat = result$Sigma_hat, alpha_hat = result$alpha_hat, S_list = S_list, nu = nu,
      scale_method = scale_method, alpha_normalization = alpha_normalization)
    result$Sigma_se <- info_res$Sigma_se
    result$information <- info_res$information
  } else if (se_method == "bootstrap") {
    boot_res <- compute_se_bootstrap(
      S_list = S_list,
      nu = nu,
      scale_method = scale_method,
      alpha_normalization = alpha_normalization,
      init_sigma = init_sigma,
      control = control,
      bootstrap_ctrl = ctrl$bootstrap,
      Sigma_hat = result$Sigma_hat,
      alpha_hat = result$alpha_hat,
      n_factors = n_factors
    )
    result$Sigma_se <- boot_res$Sigma_se
    result$bootstrap <- boot_res$meta
    if (!is.null(boot_res$samples)) {
      result$bootstrap_samples <- boot_res$samples
    }
  } else if (se_method == "sem") {
    if (!is.null(n_factors)) {
      stop(
        "se_method = 'sem' is only supported for the free-Sigma model ",
        "(n_factors = NULL). The SEM asymptotic-information derivation has ",
        "not been extended to the constrained factor parameterization. ",
        "Use se_method = 'plugin' or 'bootstrap' with a factor model, or ",
        "fit with n_factors = NULL to use SEM.",
        call. = FALSE
      )
    }

    # Deprecated (audit P7, decision 2026-11-29): 'information' is exact, closed form
    # and includes the scale parameters; SEM uses finite differences of the EM map.
    warning(
      "se_method = 'sem' is deprecated and will be removed in a future release; ",
      "use se_method = 'information' (exact expected information).",
      call. = FALSE
    )
    # With never-observed pairs I_obs is singular in the log-Cholesky parameters and
    # SEM's values are wrong on the observed entries too (T9 check C: 45x / 634x).
    if (any(coverage_mat == 0)) {
      stop(
        "se_method = 'sem' is not available when some pairs are never observed together ",
        "(its information matrix is singular). Use se_method = 'information'.",
        call. = FALSE
      )
    }

    sem_ctrl <- if (!is.null(ctrl$sem)) ctrl$sem else list()
    sem_h <- if (!is.null(sem_ctrl$h)) sem_ctrl$h else 1e-6
    sem_ridge <- if (!is.null(sem_ctrl$ridge)) sem_ctrl$ridge else ctrl$ridge

    sem_res <- compute_se_sem(
      fit_result = result,
      S_list = S_list,
      nu = nu,
      scale_method = scale_method,
      alpha_normalization = alpha_normalization,
      h = sem_h,
      ridge = sem_ridge
    )

    result$Sigma_se <- sem_res$Sigma_se
    result$sem <- list(
      I_obs = sem_res$I_obs,
      I_com = sem_res$I_com,
      R = sem_res$R,
      condition_number = sem_res$condition_number,
      min_eigenvalue = sem_res$min_eigenvalue
    )
  }

  # Entries the design does not identify have no standard error (audit P7, T9
  # section 5, T8): never-observed pairs in the free model; for a k-factor model the
  # entries with status "not identified" (.ident_status, audit P8), passed as `ident`.
  if (!is.null(result$Sigma_se)) {
    if (is.null(ident)) {
      ident <- coverage_mat > 0
      diag(ident) <- TRUE
    }
    result$Sigma_se[!ident] <- NA_real_
    result$S_hat_se <- result$S_hat_scale * result$Sigma_se
  }

  result
}

# -- Internal Functions --------------------------------

# -- Helper Functions for Numerical Stability --------------------------------

#' Safe Cholesky Decomposition and Inversion
#'
#' @param A Matrix to invert via Cholesky
#' @param ridge Initial ridge value for regularization
#' @param max_attempts Maximum number of ridge increase attempts
#' @param return_chol Logical; if TRUE, return a list with both inverse and Cholesky factor
#' @return If return_chol=FALSE (default), returns the inverse of A.
#'   If return_chol=TRUE, returns a list with components:
#'   \itemize{
#'     \item inverse: Inverse of A computed as chol2inv(chol(A + ridge*I))
#'     \item chol: Upper triangular Cholesky factor
#'     \item ridge_used: Final ridge value applied
#'   }
#' @keywords internal
.safe_chol_inverse <- function(A, ridge = 1e-8, max_attempts = 5, return_chol = FALSE,
                               rcond_min = 1e-12) {
  # Audit P3 (T2 section 5): 1.7.1 always added an absolute ridge, which
  # distorts inputs on a small scale (33% error for covariances of 1e-8).
  # Now: exact Cholesky when A is numerically positive definite; otherwise a
  # ridge relative to the scale of A (mean absolute diagonal), increased
  # tenfold per attempt.
  p <- nrow(A)
  sc <- mean(abs(diag(A)))
  if (!is.finite(sc) || sc <= 0) sc <- 1
  R0 <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(R0)) {
    dR <- diag(R0)
    if (all(dR > 0) && (min(dR) / max(dR))^2 > rcond_min) {
      inv <- chol2inv(R0)
      if (return_chol) return(list(inverse = inv, chol = R0, ridge_used = 0))
      return(inv)
    }
  }
  ridge_current <- ridge * sc

  for (attempt in seq_len(max_attempts)) {
    chol_try <- tryCatch(
      chol(A + diag(ridge_current, p)),
      error = function(e) NULL
    )
    if (!is.null(chol_try)) {
      inv <- chol2inv(chol_try)
      if (return_chol) {
        return(list(inverse = inv, chol = chol_try, ridge_used = ridge_current))
      } else {
        return(inv)
      }
    }
    if (attempt < max_attempts) {
      ridge_current <- ridge_current * 10
    }
  }

  stop(sprintf(
    "Failed Cholesky decomposition after %d attempts; final ridge value tried was %.2e",
    max_attempts, ridge_current
  ))
}

# Existence check (audit T6, P3). For each distinct observed set A, the pooled
# scatter T_A = sum over studies j with O_j containing A of nu_j S_j[A, A].
# T_A positive definite for every A is sufficient for a maximiser of the
# free-model likelihood; T_A singular in a direction whose support is a
# subset of A can make the likelihood unbounded (necessary condition fails
# when the support is exactly A, or a subset that no other study covers).
# A failed sufficient condition alone does not establish an unbounded likelihood.
# The separate null-direction check records stronger evidence.
.check_pooled_rank <- function(internal_data, rel_tol = 1e-10) {
  sets <- unique(lapply(internal_data$samples, function(s) sort(unname(s$O_k))))
  bad <- character()
  unbounded <- FALSE
  for (A in sets) {
    TA <- matrix(0, length(A), length(A))
    for (s in internal_data$samples) {
      Ok <- unname(s$O_k)
      if (all(A %in% Ok)) {
        pos <- match(A, Ok)
        TA <- TA + s$W_k[pos, pos, drop = FALSE] / s$alpha_k
      }
    }
    eig <- eigen(.symmetrize(TA), symmetric = TRUE)
    ev <- eig$values
    # A null direction can send one or more observed determinants to zero
    # while all blocks that do not contain its support remain positive definite.
    # Use a rounding-level threshold for this stronger diagnosis.
    null <- which(abs(ev) <= 8 * .Machine$double.eps * length(A) * max(abs(ev)))
    if (!unbounded && length(null)) {
      outside <- Filter(function(O) !all(A %in% O), sets)
      # A generic linear combination of null vectors has the union of their
      # supports. Testing basis directions alone can miss an uncovered union.
      magnitude <- sqrt(rowSums(eig$vectors[, null, drop = FALSE]^2))
      support <- A[magnitude > 8 * .Machine$double.eps * length(A) * max(magnitude)]
      unbounded <- length(support) > 0L &&
        !any(vapply(outside, function(O) all(support %in% O), logical(1)))
    }
    if (min(ev) <= rel_tol * max(abs(ev))) {
      bad <- c(bad, sprintf("{%s}", paste(internal_data$all_ids[A], collapse = ", ")))
    }
  }
  if (length(bad)) {
    ex <- paste(utils::head(bad, 3), collapse = "; ")
    if (length(bad) > 3) ex <- paste0(ex, "; ...")
    warning(sprintf(paste0(
      "The pooled scatter (sum of nu_k * S_k over studies containing the set) is singular for ",
      "%d observed variable set%s: %s. The free-model likelihood may then have no maximum, ",
      "and the fit can approach a singular Sigma. Typical cause: relationship matrices ",
      "centred within each study."),
      length(bad), if (length(bad) > 1) "s" else "", ex), call. = FALSE)
  }
  invisible(list(deficient = bad, unbounded = unbounded))
}

# -- Input validation -------------------------------------------------------

.positive_integer <- function(x, label) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < 1 || x > .Machine$integer.max || x != trunc(x)) {
    stop(sprintf("%s must be a positive integer.", label), call. = FALSE)
  }
  as.integer(x)
}

.validate_fit_control <- function(control) {
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || anyNA(names(control)) ||
       any(names(control) == "") || anyDuplicated(names(control))))) {
    stop("control must be a named list with unique entries.", call. = FALSE)
  }
  if ("max_iter" %in% names(control)) .positive_integer(control$max_iter, "control$max_iter")
  for (name in intersect(c("tol", "ridge", "min_eigen", "psi_floor",
                            "check_tol", "check_ll_tol", "overlap_tol"), names(control))) {
    value <- control[[name]]
    lower_ok <- if (name %in% c("tol", "ridge", "check_tol", "check_ll_tol")) 0 else .Machine$double.xmin
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < lower_ok) {
      stop(sprintf("control$%s must be a finite %s number.", name,
                   if (lower_ok == 0) "nonnegative" else "positive"), call. = FALSE)
    }
  }
  if ("n_check_starts" %in% names(control)) {
    n <- control$n_check_starts
    if (!is.numeric(n) || length(n) != 1L || !is.finite(n) ||
        n < 0 || n > .Machine$integer.max || n != trunc(n)) {
      stop("control$n_check_starts must be a nonnegative integer.", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Checks and normalises S_list and nu before any fitting. Returns the cleaned
# inputs: matrices with columns ordered as rows and exact symmetry, nu reordered
# to match S_list. Called by fit_covcomb() and fit_fa_em().
.validate_inputs <- function(S_list, nu, sym_tol = 1e-8) {
  if (!is.list(S_list) || length(S_list) == 0L) {
    stop("S_list must be a non-empty list of covariance matrices.", call. = FALSE)
  }
  sn <- names(S_list)
  if (is.null(sn) || any(is.na(sn) | sn == "")) {
    stop("Every element of S_list must have a name.", call. = FALSE)
  }
  if (anyDuplicated(sn)) {
    stop(sprintf("Study names in S_list must be unique; duplicated: %s.",
                 paste(unique(sn[duplicated(sn)]), collapse = ", ")), call. = FALSE)
  }
  if (!is.numeric(nu) || is.null(names(nu))) {
    stop("nu must be a named numeric vector, one entry per study.", call. = FALSE)
  }
  if (anyDuplicated(names(nu))) {
    stop(sprintf("Names of nu must be unique; duplicated: %s.",
                 paste(unique(names(nu)[duplicated(names(nu))]), collapse = ", ")), call. = FALSE)
  }
  miss <- setdiff(sn, names(nu))
  if (length(miss)) {
    stop(sprintf("Degrees of freedom vector must include entries for all samples in S_list (missing: %s).",
                 paste(miss, collapse = ", ")), call. = FALSE)
  }
  nu <- nu[sn]
  bad_nu <- sn[!is.finite(nu) | nu <= 0]
  if (length(bad_nu)) {
    stop(sprintf("Degrees of freedom for sample '%s' must be positive and finite.", bad_nu[1]), call. = FALSE)
  }
  if (!is.finite(sum(nu))) stop("Total degrees of freedom must be finite.", call. = FALSE)

  for (id in sn) {
    S <- S_list[[id]]
    if (is.data.frame(S)) S <- as.matrix(S)
    if (!is.matrix(S) || !is.numeric(S)) {
      stop(sprintf("Study '%s': must be a numeric matrix.", id), call. = FALSE)
    }
    if (nrow(S) == 0L || ncol(S) == 0L) {
      stop(sprintf("Study '%s': matrix must be nonempty.", id), call. = FALSE)
    }
    if (nrow(S) != ncol(S)) {
      stop(sprintf("Study '%s': matrix is %d x %d, must be square.", id, nrow(S), ncol(S)), call. = FALSE)
    }
    rn <- rownames(S); cn <- colnames(S)
    if (is.null(rn) && !is.null(cn)) rn <- cn
    if (is.null(cn) && !is.null(rn)) cn <- rn
    if (is.null(rn) || any(is.na(rn) | rn == "")) {
      stop(sprintf("Study '%s': rows and columns must carry variable names (dimnames); variables are matched across studies by name.", id),
           call. = FALSE)
    }
    if (anyDuplicated(rn) || anyDuplicated(cn)) {
      d <- unique(c(rn[duplicated(rn)], cn[duplicated(cn)]))
      stop(sprintf("Study '%s': duplicated variable names: %s.", id, paste(d, collapse = ", ")), call. = FALSE)
    }
    if (!setequal(rn, cn)) {
      stop(sprintf("Study '%s': row names and column names are different sets of variables.", id), call. = FALSE)
    }
    dimnames(S) <- list(rn, cn)
    S <- S[rn, rn, drop = FALSE]
    if (any(!is.finite(S))) {
      stop(sprintf("Study '%s': all entries must be finite (no NA, NaN or Inf).", id), call. = FALSE)
    }
    if (any(diag(S) <= 0)) {
      stop(sprintf("Study '%s': every variance (diagonal entry) must be positive; failing: %s.",
                   id, paste(rn[diag(S) <= 0], collapse = ", ")), call. = FALSE)
    }
    asym <- max(abs(S - t(S)))
    if (asym > sym_tol * max(abs(S))) {
      stop(sprintf("Study '%s': matrix is not symmetric (largest |S - t(S)| = %.3g).", id, asym), call. = FALSE)
    }
    S <- .symmetrize(S)
    # The shifted test admits roundoff on singular PSD scatter matrices and
    # avoids modifying the covariance used by the likelihood.
    check <- S / max(abs(S))
    diag(check) <- diag(check) + sym_tol
    if (is.null(tryCatch(chol(check), error = function(e) NULL))) {
      stop(sprintf("Study '%s': matrix must be positive semidefinite.", id), call. = FALSE)
    }
    S_list[[id]] <- S
  }
  list(S_list = S_list, nu = nu)
}

# -- Data Processing Functions --------------------------------

.preprocess_data <- function(S_list, nu, scale_method, alpha_normalization = "geometric") {
  sample_ids <- names(S_list)
  all_ids <- sort(unique(unlist(lapply(S_list, rownames))))
  p <- length(all_ids)
  id_map <- setNames(1:p, all_ids)

  samples <- lapply(sample_ids, function(id) {
    S_k_samp <- S_list[[id]]
    stopifnot(all(rownames(S_k_samp) == colnames(S_k_samp)))
    nu_k <- nu[[id]]
    if (is.null(nu_k) || !is.finite(nu_k) || nu_k <= 0) {
      stop(sprintf("Degrees of freedom for sample '%s' must be positive.", id), call. = FALSE)
    }

    # Convert sample covariance to Wishart matrix: W = nu * S_samp
    # This allows the algorithm to work with E[W] = nu * Sigma
    W_k <- nu_k * S_k_samp
    if (any(!is.finite(W_k))) {
      stop(sprintf("Study '%s': multiplication by nu overflows its scatter matrix.", id),
           call. = FALSE)
    }

    list(
      id = id,
      W_k = W_k, # Store Wishart matrix for internal EM algorithm
      O_k = id_map[rownames(S_k_samp)],
      M_k = setdiff(1:p, id_map[rownames(S_k_samp)]),
      nu = nu_k,
      alpha_k = 1.0
    )
  })

  list(
    p = p, K = length(S_list), all_ids = all_ids, id_map = id_map,
    samples = setNames(samples, sample_ids), scale_method = scale_method,
    alpha_normalization = alpha_normalization
  )
}

.initialize_sigma <- function(internal_data, method) {
  p <- internal_data$p

  if (is.data.frame(method)) method <- as.matrix(method)
  if (is.matrix(method) && anyNA(method)) {
    # e.g. Sigma_hat of an earlier free fit with unobserved = "na"
    method[is.na(method)] <- 0
  }
  if (is.matrix(method)) {
    if (nrow(method) != p || ncol(method) != p) {
      stop(sprintf("init_sigma must be %d x %d (one row and column per variable).", p, p), call. = FALSE)
    }
    rn <- rownames(method); cn <- colnames(method)
    if (!is.null(rn) || !is.null(cn)) {
      # Named start: match by name. An unnamed start is taken in the order of
      # the sorted variable names (the order of Sigma_hat).
      if (is.null(rn)) rn <- cn
      if (is.null(cn)) cn <- rn
      ids <- internal_data$all_ids
      if (!setequal(rn, ids) || !setequal(cn, ids) || anyDuplicated(rn) || anyDuplicated(cn)) {
        stop("init_sigma has dimnames that do not match the variable names in S_list.", call. = FALSE)
      }
      dimnames(method) <- list(rn, cn)
      method <- method[ids, ids, drop = FALSE]
    }
    return(method)
  }

  if (method == "identity") {
    return(diag(p))
  }

  if (method == "avg_padded") {
    sum_mat <- count_mat <- matrix(0, p, p)

    for (s in internal_data$samples) {
      idx <- s$O_k
      # s$W_k is the Wishart matrix (nu * sample_cov)
      # Divide by nu to get back to sample covariance scale for initialization
      S_k_unname <- unname(s$W_k) / s$nu
      sum_mat[idx, idx] <- sum_mat[idx, idx] + S_k_unname
      count_mat[idx, idx] <- count_mat[idx, idx] + 1
    }

    avg_mat <- sum_mat / pmax(count_mat, 1)

    # Find a reasonable scale from the observed variances
    obs_vars <- diag(avg_mat)[diag(count_mat) > 0]
    mean_obs_var <- if (length(obs_vars) > 0) mean(obs_vars, na.rm = TRUE) else 1.0

    # Create a full-rank "filler" matrix (scaled identity)
    filler_mat <- diag(mean_obs_var, p)

    # Find all entries (diag and off-diag) that were never observed
    unobs_idx <- which(count_mat == 0)

    if (length(unobs_idx) > 0) {
      # Replace all zero-count entries with the filler values
      avg_mat[unobs_idx] <- filler_mat[unobs_idx]
    }

    avg_mat <- .symmetrize(avg_mat)

    # Check for unobserved variables and warn
    unobs <- which(diag(count_mat) == 0)
    if (length(unobs) > 0) {
      warning(
        sprintf(
          "Variables %s are never observed in any sample. Their covariance parameters will not be identifiable. Consider removing these variables or providing additional samples.",
          paste(internal_data$all_ids[unobs], collapse = ", ")
        ),
        call. = FALSE
      )
    }

    dimnames(avg_mat) <- list(internal_data$all_ids, internal_data$all_ids)
    return(avg_mat)
  }

  stop("Invalid initialization method")
}

.e_step_k <- function(sigma, s, ridge) {
  p <- nrow(sigma)
  O_k <- s$O_k
  M_k <- s$M_k
  W_k <- s$W_k # Wishart matrix for observed block
  nu_k <- s$nu
  if (is.null(nu_k) || !is.finite(nu_k)) {
    stop("Sample information must include a finite 'nu' value.", call. = FALSE)
  }
  alpha_k <- if (is.null(s$alpha_k)) 1 else s$alpha_k

  mk <- length(M_k)

  if (mk == 0L) {
    W_tilde <- matrix(0, p, p)
    W_tilde[O_k, O_k] <- W_k
    return(.symmetrize(W_tilde))
  }

  Sigma_OO <- sigma[O_k, O_k, drop = FALSE]
  Sigma_MO <- sigma[M_k, O_k, drop = FALSE]
  Sigma_MM <- sigma[M_k, M_k, drop = FALSE]

  Sigma_OO_inv <- .safe_chol_inverse(Sigma_OO, ridge = ridge)

  B_k <- Sigma_MO %*% Sigma_OO_inv
  Delta_k <- Sigma_MM - B_k %*% t(Sigma_MO)

  # Audit P3 (T6): 1.7.1 stopped if nu_k < |O_k| and warned of a
  # "rank-deficient" conditional distribution if nu_k < p. The expectation
  # below needs neither; what matters is the pooled rank checked in
  # .check_pooled_rank().

  E_W_OO <- W_k
  E_W_MO <- B_k %*% W_k
  # nu_k, not nu_k - p_O: the Schur complement contributes (nu_k - p_O) * Delta
  # and the regression term W_MO W_OO^{-1} W_OM contributes another p_O * Delta.
  E_W_MM <- nu_k * alpha_k * Delta_k + B_k %*% W_k %*% t(B_k)

  W_tilde <- matrix(0, p, p)
  W_tilde[O_k, O_k] <- E_W_OO
  W_tilde[M_k, O_k] <- E_W_MO
  W_tilde[O_k, M_k] <- t(E_W_MO)
  W_tilde[M_k, M_k] <- E_W_MM

  .symmetrize(W_tilde)
}

.m_step <- function(w_tilde_list, internal_data, sigma_old, ridge = 1e-8) {
  sample_ids <- names(internal_data$samples)
  nu_total <- sum(sapply(internal_data$samples, `[[`, "nu"))

  # Sigma given the current alpha: maximises the expected complete-data log-likelihood.
  w_sum <- Reduce(`+`, lapply(sample_ids, function(id) {
    w_tilde_list[[id]] / internal_data$samples[[id]]$alpha_k
  }))
  sigma_new <- .symmetrize(w_sum / nu_total)

  # alpha given Sigma (ECME step, audit P5 / T7 section 8)
  if (internal_data$scale_method == "estimate") {
    scaled <- .update_alpha(sigma_new, internal_data, ridge)
    internal_data <- scaled$internal_data
    sigma_new <- sigma_new * scaled$g
  }

  list(sigma_new = sigma_new, internal_data = internal_data)
}

# alpha given Sigma, maximising the observed-data likelihood (ECME step; audit P5,
# T7 section 8): alpha_k = tr(Sigma_OO^{-1} W_k) / (nu_k |O_k|), with W_k = nu_k S_k.
# The normalised alpha_k is alpha_k / g; the caller multiplies Sigma by g, so every
# alpha_k Sigma_OO, and hence the likelihood, is unchanged by the normalisation.
# Used by both the free and the factor fit (the factor model is closed under scaling).
.update_alpha <- function(sigma, internal_data, ridge = 1e-8) {
  alpha <- vapply(internal_data$samples, function(s) {
    O_k <- s$O_k
    inv <- .safe_chol_inverse(sigma[O_k, O_k, drop = FALSE], ridge = ridge)
    sum(inv * s$W_k) / (s$nu * length(O_k))
  }, numeric(1))
  alpha <- pmax(alpha, .Machine$double.xmin)
  g <- if (internal_data$alpha_normalization == "geometric") exp(mean(log(alpha))) else mean(alpha)
  for (id in names(alpha)) internal_data$samples[[id]]$alpha_k <- alpha[[id]] / g
  list(internal_data = internal_data, g = g)
}

# Observed-data log-likelihood: sum over studies of the Wishart log-density of
# W_k = nu_k S_k (Anderson 2003, Theorem 7.2.2). The density exists only when
# nu_k > p_k - 1 and W_k is positive definite. For any other study (nu_k < p_k, or a
# singular S_k, e.g. a duplicated individual) only the parameter-dependent part
#   -(nu_k / 2) log|alpha_k Sigma_OO| - tr((alpha_k Sigma_OO)^{-1} W_k) / 2
# is used; the omitted terms do not involve the parameters, so differences between
# models fitted to the same data, and AIC/BIC comparisons, are unchanged (audit P6,
# T5 section 5, T6 E). The studies concerned are returned as attribute "omitted".
.compute_loglik <- function(sigma, internal_data) {
  samples <- internal_data$samples
  ids <- names(samples)
  if (is.null(ids)) ids <- as.character(seq_along(samples))
  omitted <- character(0)
  singular <- character(0)
  terms <- numeric(length(samples))
  for (j in seq_along(samples)) {
    s <- samples[[j]]
    W_k <- s$W_k
    O_k <- s$O_k
    nu_k <- s$nu
    pk <- length(O_k)
    alpha_k <- s$alpha_k

    Sigma_OO_sym <- .symmetrize(sigma[O_k, O_k, drop = FALSE])
    chol_result <- .safe_chol_inverse(Sigma_OO_sym, ridge = 1e-10, return_chol = TRUE)
    log_det_Sigma <- 2 * sum(log(diag(chol_result$chol)))
    tr_term <- sum(chol_result$inverse * W_k)
    kernel <- -0.5 * nu_k * (pk * log(alpha_k) + log_det_Sigma) - 0.5 * (tr_term / alpha_k)

    if (.wishart_density_exists(W_k, nu_k)) {
      log_det_W <- 2 * sum(log(diag(chol(.symmetrize(W_k)))))
      log_const <- -nu_k * pk / 2 * log(2) - pk * (pk - 1) / 4 * log(pi) -
        sum(lgamma((nu_k + 1 - seq_len(pk)) / 2))
      terms[j] <- log_const + 0.5 * (nu_k - pk - 1) * log_det_W + kernel
    } else {
      # Parameter-free terms omitted (audit P6, T5 section 5): the kernel alone.
      terms[j] <- kernel
      omitted <- c(omitted, ids[j])
      if (nu_k > pk - 1) singular <- c(singular, ids[j])
    }
  }
  structure(sum(terms), omitted = omitted, singular = singular)
}

# TRUE when W ~ Wishart(nu, .) has a density at W: nu > p - 1 and W numerically
# positive definite (same pivot criterion as .safe_chol_inverse).
.wishart_density_exists <- function(W, nu) {
  pk <- nrow(W)
  if (!(nu > pk - 1)) return(FALSE)
  R <- tryCatch(suppressWarnings(chol(.symmetrize(W), pivot = TRUE)), error = function(e) NULL)
  if (is.null(R) || attr(R, "rank") < pk) return(FALSE)
  d <- abs(diag(R))
  (min(d) / max(d))^2 > 1e-12
}

# Warns only for a singular S_k although nu_k > |O_k| - 1 (a data problem such as a
# duplicated individual). Studies with nu_k <= |O_k| - 1 have no density either, but
# that is ordinary (small studies); they are recorded in fit$loglik_constant_omitted.
.loglik_omitted_warning <- function(singular) {
  if (length(singular) == 0L) return(invisible(NULL))
  warning(sprintf(paste0(
    "Singular S_k for %d stud%s (%s) although nu_k > |O_k| - 1 (for example a duplicated ",
    "individual or variable). The parameter-free terms of %s are left out of the log-likelihood ",
    "(see fit$loglik_constant_omitted). Differences between models fitted to the same data, and ",
    "AIC/BIC comparisons, are unaffected; the absolute value is not a density."),
    length(singular), if (length(singular) == 1L) "y" else "ies", paste(singular, collapse = ", "),
    if (length(singular) == 1L) "that study" else "those studies"), call. = FALSE)
}

# Identified dimension of a fitted model (audit P6, T10 section 4): the free model
# determines exactly the co-observed entries; a k-factor model determines p unique
# variances plus the generic rank of the Jacobian of the co-observed off-diagonal
# entries of Lambda Lambda' in Lambda (evaluated at a fixed generic Lambda). Scale
# factors add K - c, c = number of connected components of the study graph (T7).
# For large problems the rank is not computed; the usual count, capped at the number
# of co-observed entries, is returned with attribute "approximate" = TRUE.
.n_params_identified <- function(co_obs, k = NULL, scale_method = "none", K = 1L, n_components = 1L) {
  p <- nrow(co_obs)
  up <- upper.tri(co_obs)
  n_co <- p + sum(co_obs & up)
  approx <- FALSE
  if (is.null(k) || is.na(k)) {
    d <- n_co
  } else {
    E <- which(co_obs & up, arr.ind = TRUE)
    if (nrow(E) == 0L) {
      d <- p
    } else if (as.numeric(nrow(E)) * p * k <= 2e7) {
      L <- .generic_loadings(p, k)
      J <- matrix(0, nrow(E), p * k)
      for (f in seq_len(k)) {
        J[cbind(seq_len(nrow(E)), E[, 1] + (f - 1) * p)] <- L[E[, 2], f]
        J[cbind(seq_len(nrow(E)), E[, 2] + (f - 1) * p)] <- L[E[, 1], f]
      }
      sv <- svd(J, 0, 0)$d
      d <- p + sum(sv > 1e-8 * sv[1])
    } else {
      d <- min(p * k - k * (k - 1) / 2 + p, n_co)
      approx <- TRUE
    }
  }
  if (identical(scale_method, "estimate")) d <- d + max(K - n_components, 0L)
  structure(d, approximate = approx)
}

# Parameter count used by compute_aic / compute_bic / compare_models: the stored
# identified dimension when present (fits from this version), else the formula.
.n_params <- function(fit) {
  if (!is.null(fit$n_params)) return(as.numeric(fit$n_params))
  p_var <- nrow(fit$Sigma_hat)
  if (!is.null(fit$model) && fit$model == "factor") {
    k_fa <- fit$n_factors
    k <- p_var * k_fa - k_fa * (k_fa - 1L) / 2L + p_var
  } else {
    k <- p_var * (p_var + 1L) / 2L
  }
  if (!is.null(fit$scale_method) && fit$scale_method == "estimate") {
    k <- k + max(length(fit$alpha_hat) - 1L, 0L)
  }
  k
}

.compute_coverage <- function(internal_data) {
  p <- internal_data$p
  coverage <- matrix(0, p, p)
  for (s in internal_data$samples) {
    idx <- s$O_k
    if (length(idx) == 0L) next
    nu_k <- s$nu
    coverage[idx, idx] <- coverage[idx, idx] + nu_k
  }
  coverage
}

#' Check Graph Connectivity of Observation Pattern
#'
#' @description
#' Performs a connectivity analysis on the observation pattern to determine
#' whether all variables can be estimated jointly. Variables are connected if
#' they appear together in at least one observation set, either directly or
#' through a chain of observations.
#'
#' @param p Integer. Total number of variables.
#' @param observed_sets List of integer vectors. Each element contains the
#'   indices of variables observed together in one sample.
#'
#' @return A list with components:
#'   \item{is_connected}{Logical. TRUE if all variables form a single connected component.}
#'   \item{num_components}{Integer. Number of connected components.}
#'   \item{component_map}{Integer vector of length p. Maps each variable to its component number.}
#'
#' @details
#' This function constructs an undirected graph where:
#' \itemize{
#'   \item Vertices represent variables (1 to p)
#'   \item An edge exists between variables i and j if they appear together in any observation set
#' }
#'
#' The function uses breadth-first search (BFS) to identify connected components.
#' A connected graph (num_components == 1) is required for identifiable parameter estimation.
#'
#' Variables that never appear in any observation set form singleton components.
#'
#' @keywords internal
.check_graph_connectivity <- function(p, observed_sets) {
  # Input validation
  if (!is.numeric(p) || length(p) != 1L || p < 1L) {
    stop("p must be a positive integer.", call. = FALSE)
  }
  p <- as.integer(p)

  if (!is.list(observed_sets)) {
    stop("observed_sets must be a list of integer vectors.", call. = FALSE)
  }

  # Initialize adjacency matrix (p x p)
  adjacency_matrix <- matrix(0L, nrow = p, ncol = p)

  # Build adjacency matrix from observed sets
  for (obs_set in observed_sets) {
    # Skip empty observation sets
    if (length(obs_set) == 0L) next

    # Add edges for all pairs in this observation set
    if (length(obs_set) >= 2L) {
      for (i in seq_along(obs_set)) {
        for (j in seq_along(obs_set)) {
          if (i != j) {
            adjacency_matrix[obs_set[i], obs_set[j]] <- 1L
            adjacency_matrix[obs_set[j], obs_set[i]] <- 1L
          }
        }
      }
    }
  }

  # Initialize BFS data structures
  num_components <- 0L
  visited <- logical(p) # All FALSE initially
  component_map <- integer(p)

  # Run BFS from each unvisited node
  for (start_node in seq_len(p)) {
    if (visited[start_node]) next

    # Start a new component
    num_components <- num_components + 1L

    # BFS queue (using a simple vector, front pointer for efficiency)
    queue <- integer(p)
    queue_front <- 1L
    queue_back <- 1L

    # Initialize with start node
    queue[queue_back] <- start_node
    queue_back <- queue_back + 1L
    visited[start_node] <- TRUE
    component_map[start_node] <- num_components

    # BFS traversal
    while (queue_front < queue_back) {
      # Dequeue
      current_node <- queue[queue_front]
      queue_front <- queue_front + 1L

      # Visit all unvisited neighbors
      for (neighbor in seq_len(p)) {
        if (adjacency_matrix[current_node, neighbor] == 1L && !visited[neighbor]) {
          visited[neighbor] <- TRUE
          component_map[neighbor] <- num_components

          # Enqueue
          queue[queue_back] <- neighbor
          queue_back <- queue_back + 1L
        }
      }
    }
  }

  # Return results
  list(
    is_connected = (num_components == 1L),
    num_components = num_components,
    component_map = component_map
  )
}

.symmetrize <- function(A) {
  A / 2 + t(A) / 2
}

.relative_covariance_change <- function(new, old, observed) {
  old <- old[observed]
  new <- new[observed]
  scale <- max(abs(old))
  sqrt(sum(((new - old) / scale)^2)) / sqrt(sum((old / scale)^2))
}

.project_to_pd <- function(A, min_eigen = 1e-10) {
  if (nrow(A) == 0 || ncol(A) == 0) {
    return(A)
  }
  A_sym <- .symmetrize(A)
  dn <- dimnames(A_sym) # Save dimnames before eigen decomposition
  eig <- eigen(A_sym, symmetric = TRUE)
  # Audit P4: the floor is relative to the scale of A (mean absolute
  # diagonal); an absolute 1e-10 distorted covariances of size 1e-12.
  sc <- mean(abs(diag(A_sym)))
  if (!is.finite(sc) || sc <= 0) sc <- 1
  floor_val <- min_eigen * sc
  if (min(eig$values) >= floor_val) return(A_sym)
  eig$values <- pmax(eig$values, floor_val)
  # Fix: Use diag(x, nrow=length(x)) to handle 1x1 matrices correctly
  # R's diag(scalar) interprets scalar as dimension, not diagonal value
  A_pd <- eig$vectors %*% diag(eig$values, nrow = length(eig$values)) %*% t(eig$vectors)
  if (!is.null(dn)) dimnames(A_pd) <- dn # Restore dimnames
  A_pd
}

# Stopping rule for linearly convergent EM (audit P4). steps[i] is the relative
# step at iteration i. The rate is estimated from the last three steps
# (largest ratio, capped at 0.9999); the remaining distance is about
# step * rate / (1 - rate). Stop when both the step and the estimated distance
# are below tol, or when the step is at rounding level.
.linear_convergence_check <- function(steps, tol) {
  n <- length(steps)
  s <- steps[n]
  if (!is.finite(s)) return(list(converged = FALSE, rate = NA_real_, est_distance = NA_real_))
  if (s <= 1e-14) return(list(converged = TRUE, rate = NA_real_, est_distance = s))
  if (n < 3L) return(list(converged = FALSE, rate = NA_real_, est_distance = NA_real_))
  r <- max(steps[n] / steps[n - 1L], steps[n - 1L] / steps[n - 2L])
  if (!is.finite(r)) r <- 0.9999
  r <- min(max(r, 0), 0.9999)
  est <- s * r / (1 - r)
  list(converged = s < tol && est < tol, rate = r, est_distance = est)
}

# TRUE if some observed block of sigma is singular to within min_eigen
# (relative to the block's mean diagonal).
.on_boundary <- function(sigma, internal_data, min_eigen) {
  for (s in internal_data$samples) {
    B <- sigma[s$O_k, s$O_k, drop = FALSE]
    ev <- eigen((B + t(B)) / 2, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) <= 10 * min_eigen * mean(abs(diag(B)))) return(TRUE)
  }
  FALSE
}

# -- Model Comparison and Information Criteria --------------------------------

#' Compute Akaike Information Criterion (AIC) for a fitted covcomb model
#'
#' @param fit A fitted object of class "covcomb" from fit_covcomb()
#' @return Numeric value of AIC, or \code{NA} for a detected unbounded likelihood.
#' @details
#' AIC is computed as -2 * log_likelihood + 2 * k, where k is the number of
#' identified parameters (\code{fit$n_params}): for the free model the entries of
#' co-observed pairs; for a factor model the dimension of what the observed blocks
#' determine (equal to \eqn{pk - k(k-1)/2 + p} when every pair is observed and k is
#' small); plus \eqn{K - c} scale factors with \code{scale_method = "estimate"} (c =
#' connected components of the study graph). Criteria are comparable only between
#' fits to the same data with the same \code{nu}.
#'
#' @examples
#' \dontrun{
#' fit <- fit_covcomb(S_list, nu_vec)
#' aic <- compute_aic(fit)
#' }
#' @importFrom utils tail
#' @export
compute_aic <- function(fit) {
  if (!inherits(fit, "covcomb")) {
    stop("fit must be an object of class 'covcomb'", call. = FALSE)
  }
  if (isTRUE(fit$convergence$unbounded)) return(NA_real_)
  # Number of identified parameters (audit P6): see .n_params_identified().
  k <- .n_params(fit)
  ll <- tail(fit$history$log_likelihood, 1)
  aic <- -2 * ll + 2 * k
  return(aic)
}

#' Compute Bayesian Information Criterion (BIC) for a fitted covcomb model
#'
#' @param fit A fitted object of class "covcomb" from fit_covcomb()
#' @param nu Named numeric vector of degrees of freedom used in fitting
#' @return Numeric value of BIC, or \code{NA} for a detected unbounded likelihood.
#' @details
#' BIC is computed as -2 * log_likelihood + log(n) * k, where k is the number
#' of identified parameters (see \code{compute_aic}) and n is the total sample size
#' (sum of degrees of freedom). Criteria are comparable only between fits to the same
#' data with the same \code{nu}; they cannot be used to choose \code{nu}.
#'
#' @examples
#' \dontrun{
#' fit <- fit_covcomb(S_list, nu_vec)
#' bic <- compute_bic(fit, nu_vec)
#' }
#' @importFrom utils tail
#' @export
compute_bic <- function(fit, nu) {
  if (!inherits(fit, "covcomb")) {
    stop("fit must be an object of class 'covcomb'", call. = FALSE)
  }
  if (!is.numeric(nu) || !length(nu) || is.null(names(nu)) ||
      anyNA(names(nu)) || any(names(nu) == "") || anyDuplicated(names(nu)) ||
      any(!is.finite(nu) | nu <= 0) || !is.finite(sum(nu))) {
    stop("nu must be a named numeric vector of positive, finite degrees of freedom.", call. = FALSE)
  }
  if (!is.null(fit$nu) && !.same_degrees_of_freedom(fit$nu, nu)) {
    stop("nu must match the degrees of freedom used to fit the model.", call. = FALSE)
  }
  if (isTRUE(fit$convergence$unbounded)) return(NA_real_)
  # Number of identified parameters (audit P6): see .n_params_identified().
  k <- .n_params(fit)
  total_nu <- sum(nu)
  ll <- tail(fit$history$log_likelihood, 1)
  bic <- -2 * ll + log(total_nu) * k
  return(bic)
}

.same_degrees_of_freedom <- function(a, b) {
  length(a) == length(b) && setequal(names(a), names(b)) &&
    isTRUE(all(a == b[names(a)]))
}

#' Compare two fitted covcomb models
#'
#' @param fit1 First fitted object of class "covcomb"
#' @param fit2 Second fitted object of class "covcomb", fitted to the same data and \code{nu}
#' @param criterion \code{"BIC"} (default) or \code{"AIC"}; decides \code{favored_model}
#' @return A list with components:
#'   \item{log_likelihood_diff}{Log-likelihood difference (fit1 - fit2)}
#'   \item{criterion, ic1, ic2}{The criterion and its values (lower is better)}
#'   \item{favored_model}{The model with the lower criterion ("Model 1" or "Model 2")}
#'   \item{strength}{From the criterion difference: > 10 "Very strong", 6 to 10
#'     "Strong", 2 to 6 "Moderate", otherwise "Weak" (Kass and Raftery, 1995, for BIC)}
#'   \item{chi_square_stat}{Likelihood-ratio statistic for a regular nested comparison,
#'     or \code{NA} when its chi-square reference is unavailable}
#'   \item{df}{Difference in identified parameters (\code{fit$n_params}); NA if equal}
#'   \item{p_value}{Chi-square p-value, only for nested pairs where the chi-square
#'     reference holds (see Details); NA otherwise}
#' @details
#' At the optimum the larger of two nested models has a likelihood at least
#' as high as the smaller model. The favoured model is chosen by the information criterion.
#'
#' For regular, converged, nested fits with a defined Wishart density, the test
#' is available for (a) a factor model against the free model with the same
#' scale method and (b) the same covariance model with \code{scale_method = "none"}
#' against \code{"estimate"}. Degrees of freedom are the difference in identified
#' dimension, which is smaller than the difference in counted parameters when some
#' pairs are never observed. Between factor models with different k the
#' likelihood-ratio statistic is not chi-square when the smaller model is true (the
#' extra loadings are not identified under it), so no p-value is given.
#'
#' @examples
#' \dontrun{
#' fit1 <- fit_covcomb(S_list, nu_vec, n_factors = 1)
#' fit2 <- fit_covcomb(S_list, nu_vec, n_factors = "free")
#' compare_models(fit1, fit2)
#' }
#' @importFrom utils tail
#' @importFrom stats pchisq
#' @export
compare_models <- function(fit1, fit2, criterion = c("BIC", "AIC")) {
  if (!inherits(fit1, "covcomb") || !inherits(fit2, "covcomb")) {
    stop("Both fit1 and fit2 must be objects of class 'covcomb'", call. = FALSE)
  }
  criterion <- match.arg(criterion)
  if (!is.null(fit1$nu) && !is.null(fit2$nu) &&
      !.same_degrees_of_freedom(fit1$nu, fit2$nu)) {
    stop("Both models must be fitted with the same degrees of freedom.", call. = FALSE)
  }

  ll1 <- tail(fit1$history$log_likelihood, 1)
  ll2 <- tail(fit2$history$log_likelihood, 1)
  diff <- ll1 - ll2

  ic_of <- function(fit) {
    if (criterion == "AIC") return(compute_aic(fit))
    if (is.null(fit$nu)) stop("BIC needs fit$nu (fits from CovCombR >= 1.7.2); use criterion = \"AIC\".", call. = FALSE)
    compute_bic(fit, fit$nu)
  }
  ic1 <- ic_of(fit1)
  ic2 <- ic_of(fit2)
  if (!is.finite(ic1) || !is.finite(ic2)) {
    stop("Both fits must have finite information criteria.", call. = FALSE)
  }
  d_ic <- abs(ic1 - ic2)
  strength <- if (d_ic > 10) "Very strong" else if (d_ic > 6) "Strong" else if (d_ic > 2) "Moderate" else "Weak"

  k1 <- .n_params(fit1)
  k2 <- .n_params(fit2)
  df <- abs(k1 - k2)
  if (df == 0) df <- NA_integer_

  is_factor <- function(f) !is.null(f$model) && identical(f$model, "factor")
  sm <- function(f) if (is.null(f$scale_method)) "none" else f$scale_method
  same_cov_model <- (is_factor(fit1) == is_factor(fit2)) &&
    (!is_factor(fit1) || identical(fit1$n_factors, fit2$n_factors))
  nested <- (xor(is_factor(fit1), is_factor(fit2)) && identical(sm(fit1), sm(fit2))) ||
    (same_cov_model && !identical(sm(fit1), sm(fit2)))
  larger <- if (xor(is_factor(fit1), is_factor(fit2))) {
    if (is_factor(fit1)) -1 else 1
  } else if (sm(fit1) == "estimate") 1 else -1
  signed_difference <- larger * diff
  regular <- function(f) isTRUE(f$convergence$converged) &&
    !length(f$convergence$heywood) && !isTRUE(f$convergence$boundary) &&
    !isTRUE(f$convergence$unbounded) && !isTRUE(f$n_params_approximate) &&
    !length(f$loglik_constant_omitted)
  valid_test <- nested && !is.na(df) && regular(fit1) && regular(fit2) &&
    signed_difference >= -sqrt(.Machine$double.eps)
  chi_square_stat <- if (valid_test) 2 * max(signed_difference, 0) else NA_real_
  p_value <- if (valid_test) stats::pchisq(chi_square_stat, df = df, lower.tail = FALSE) else NA_real_
  note <- if (valid_test) {
    "Nested pair: chi-square p-value with df = difference in identified parameters."
  } else if (nested) {
    "Nested pair, but a regular converged likelihood-ratio test is unavailable."
  } else if (is_factor(fit1) && is_factor(fit2)) {
    "Two factor models: no chi-square p-value (not valid when the smaller model is true). Use the criterion."
  } else {
    "Not a nested pair handled here: no p-value. Use the criterion."
  }

  list(
    log_likelihood_diff = diff,
    criterion = criterion,
    ic1 = ic1,
    ic2 = ic2,
    favored_model = if (ic1 <= ic2) "Model 1" else "Model 2",
    strength = strength,
    chi_square_stat = chi_square_stat,
    df = df,
    p_value = p_value,
    note = note
  )
}

# -- Auto factor-selection helper (n_factors = "auto") --------------------------------

.fit_fa_auto <- function(S_list, nu, scale_method, alpha_normalization,
                         init_sigma, control, unobserved = "na") {
  p <- length(sort(unique(unlist(lapply(S_list, rownames)))))

  # Maximum identifiable k: floor((2p+1 - sqrt(8p+1)) / 2)
  k_max <- floor((2 * p + 1 - sqrt(8 * p + 1)) / 2)
  k_max <- max(k_max, 1L)

  ic_method <- if (!is.null(control$ic)) control$ic else "BIC"
  ic_method  <- match.arg(ic_method, c("BIC", "AIC"))

  candidates <- list()
  failed <- character()

  # Candidates are fitted without the start check; it runs on the selected one.
  control_cand <- control
  control_cand$n_check_starts <- 0L

  # Fit k = 1, ..., k_max
  # Per-candidate non-convergence warnings are collected into one warning below.
  # Candidate Heywood warnings are repeated only for the selected model.
  nonconv_muffle <- function(expr) withCallingHandlers(expr, warning = function(w) {
    if (grepl("did not converge|^Heywood case|^Singular S_k", conditionMessage(w))) invokeRestart("muffleWarning")
  })

  for (kk in seq_len(k_max)) {
    fit_k <- tryCatch(
      nonconv_muffle(fit_fa_em(S_list, nu, k = kk,
                scale_method = scale_method,
                alpha_normalization = alpha_normalization,
                init_sigma = init_sigma,
                control = control_cand)),
      error = function(e) {
        failed[paste0("k = ", kk)] <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(fit_k)) {
      candidates[[length(candidates) + 1L]] <- fit_k
    }
  }

  # Fit free model (k = NULL = unconstrained). Its own warnings (e.g. never-observed
  # pairs under the free model) are held back and repeated only if it is selected
  # (audit P11).
  free_warnings <- character()
  fit_free <- tryCatch(
    withCallingHandlers(nonconv_muffle(fit_covcomb(S_list, nu,
                scale_method = scale_method,
                alpha_normalization = alpha_normalization,
                init_sigma = init_sigma,
                control = control,
                se_method = "none",
                n_factors = NULL,
                unobserved = unobserved)),
      warning = function(w) {
        free_warnings <<- c(free_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) {
      failed["free"] <<- conditionMessage(e)
      NULL
    }
  )
  if (!is.null(fit_free)) {
    fit_free$model    <- "free"
    fit_free$n_factors <- NA_integer_
    candidates[[length(candidates) + 1L]] <- fit_free
  }

  if (length(candidates) == 0L) {
    stop("All candidate models failed to fit: ",
         paste(names(failed), failed, sep = ": ", collapse = " | "), call. = FALSE)
  }
  if (length(failed)) {
    warning("Candidate models failed: ", paste(names(failed), collapse = ", "),
            ". See fit$candidate_errors.", call. = FALSE)
  }

  # Build IC table
  ic_vals <- vapply(candidates, function(fit) {
    if (ic_method == "BIC") compute_bic(fit, nu) else compute_aic(fit)
  }, numeric(1L))

  n_params_vals <- vapply(candidates, .n_params, numeric(1L))

  ll_vals <- vapply(candidates, function(fit) {
    utils::tail(fit$history$log_likelihood, 1L)
  }, numeric(1L))

  nf_vals <- vapply(candidates, function(fit) {
    if (!is.null(fit$n_factors) && !is.na(fit$n_factors)) fit$n_factors else NA_integer_
  }, integer(1L))

  conv_vals <- vapply(candidates, function(fit) isTRUE(fit$convergence$converged), logical(1L))

  # An unbounded free likelihood is not a valid candidate, even if the
  # numerical iterate produces a finite-looking information criterion.
  eligible <- is.finite(ic_vals) &
    !vapply(candidates, function(f) isTRUE(f$convergence$unbounded), logical(1L))
  if (!any(eligible)) stop("No candidate has a finite information criterion.", call. = FALSE)
  if (any(eligible & conv_vals)) eligible <- eligible & conv_vals
  best_idx <- which(eligible)[which.min(ic_vals[eligible])]

  # A candidate that has not converged has a log-likelihood below its maximum, so its
  # criterion is too high (T10 section 7, item 4). It is flagged, not dropped.
  if (!all(conv_vals)) {
    lab <- ifelse(is.na(nf_vals), "free", paste0("k = ", nf_vals))
    warning(sprintf(paste0(
      "%d of %d candidate models did not converge (%s); their log-likelihoods are below the ",
      "maximum and their %s may be too high%s. See ic_table$converged and ic_table$eligible. ",
      "Increase control$max_iter."),
      sum(!conv_vals), length(conv_vals), paste(lab[!conv_vals], collapse = ", "), ic_method,
      if (!conv_vals[best_idx]) "; no finite candidate converged" else ""), call. = FALSE)
  }

  # Identification of the never-observed pairs under each candidate (audit P8, T8
  # section 7 item 4): marked, not used to exclude candidates.
  ids_all <- sort(unique(unlist(lapply(S_list, rownames))))
  sets_ix <- lapply(S_list, function(S) match(rownames(S), ids_all))
  ov_tol <- if (!is.null(control$overlap_tol)) control$overlap_tol else 1e-6
  id_cnt <- vapply(candidates, function(fit) {
    if (identical(fit$model, "factor")) {
      .ident_counts(.ident_status(sets_ix, p, fit$n_factors,
                                  Lambda = fit$Lambda_hat[ids_all, , drop = FALSE], tol = ov_tol))
    } else {
      .ident_counts(.ident_status(sets_ix, p, NULL))
    }
  }, numeric(3L))

  ic_table <- data.frame(
    n_factors = nf_vals,
    loglik    = ll_vals,
    n_params  = n_params_vals,
    AIC       = vapply(candidates, compute_aic, numeric(1L)),
    BIC       = vapply(candidates, function(f) compute_bic(f, nu), numeric(1L)),
    converged = conv_vals,
    eligible = eligible,
    n_not_established = as.integer(id_cnt["n_not_established", ]),
    n_not_identified  = as.integer(id_cnt["n_not_identified", ]),
    selected  = seq_along(candidates) == best_idx,
    stringsAsFactors = FALSE
  )

  result          <- candidates[[best_idx]]
  result$ic_table <- ic_table
  if (identical(result$model, "free")) {
    for (w in unique(free_warnings)) warning(w, call. = FALSE)
  }
  .loglik_omitted_warning(result$loglik_singular_input)
  hw <- result$convergence$heywood
  if (length(hw) > 0L) {
    warning(sprintf(paste0(
      "Heywood case in the selected %d-factor model: the unique variance of %s is at its lower bound ",
      "(control$psi_floor times the variance). See fit$convergence$heywood."),
      result$n_factors, paste(utils::head(hw, 5L), collapse = ", ")), call. = FALSE)
  }

  n_chk <- if (!is.null(control$n_check_starts)) control$n_check_starts else 4L
  if (identical(result$model, "factor") && n_chk > 0L) {
    ctrl_chk <- list(max_iter = 500L, tol = 1e-7, ridge = 1e-8, min_eigen = 1e-10,
                     n_check_starts = 4L, check_seed = 1L, check_tol = 1e-2,
               check_ll_tol = 0.05)
    ctrl_chk[names(control)] <- control
    v <- .validate_inputs(S_list, nu)
    internal_data <- .preprocess_data(v$S_list, v$nu, scale_method, alpha_normalization)
    result <- .start_check(result, v$S_list, v$nu, result$n_factors, scale_method,
                           alpha_normalization, control, ctrl_chk, internal_data)
    ic_table$loglik[best_idx] <- utils::tail(result$history$log_likelihood, 1L)
    ic_table$AIC[best_idx] <- compute_aic(result)
    ic_table$BIC[best_idx] <- compute_bic(result, nu)
    ic_table$converged[best_idx] <- isTRUE(result$convergence$converged)
    if (ic_table$converged[best_idx]) ic_table$eligible <- ic_table$eligible & ic_table$converged
    status <- .ident_status(sets_ix, p, result$n_factors,
                           Lambda = result$Lambda_hat[ids_all, , drop = FALSE], tol = ov_tol)
    counts <- .ident_counts(status)
    ic_table$n_not_established[best_idx] <- counts[["n_not_established"]]
    ic_table$n_not_identified[best_idx] <- counts[["n_not_identified"]]
  }
  result$ic_table <- ic_table
  result$candidate_errors <- failed
  result
}
