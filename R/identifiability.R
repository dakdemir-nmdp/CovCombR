#' Report Which Covariance Entries a Design Can Identify
#'
#' @description
#' Determines, from the observation design alone and without fitting anything,
#' which entries of the combined covariance matrix are determined by the data
#' and which are not.
#'
#' A pair of variables \eqn{(i,j)} that is never jointly observed in any input
#' sample carries no information about \eqn{\Sigma_{ij}}. Under the
#' free-\eqn{\Sigma} model the observed-data log-likelihood is exactly flat in
#' that coordinate: the Fisher information is zero, no unbiased estimator
#' exists, and the value the EM algorithm returns there is a deterministic
#' function of the starting value \code{init_sigma} rather than of the data.
#' Different initializations agree to machine precision on every jointly
#' observed entry and disagree on these.
#'
#' A k-factor model can determine some of these entries, depending on \eqn{k}
#' and on how the studies overlap. Where it does, the value rests on the factor
#' assumption rather than on direct observation, and should be reported that way.
#'
#' @param S_list Named list of covariance submatrices, as passed to
#'   \code{\link{fit_covcomb}}. Only the \code{rownames} are used.
#' @param n_factors The model that will be fitted, using the same encoding as
#'   \code{\link{fit_covcomb}}: \code{"auto"} or an integer \eqn{k \ge 1} for a
#'   factor model, \code{NULL} or \code{"free"} for the unconstrained model.
#'   Affects only the advice printed, never the design facts computed.
#'
#' @return An object of class \code{covcomb_identifiability}, a list with:
#'   \item{variables}{Character vector of all variables, in the order used by
#'     \code{fit_covcomb} (the sorted union of \code{rownames}).}
#'   \item{p}{Number of variables.}
#'   \item{n_samples}{Number of input samples.}
#'   \item{co_observation}{Integer matrix; entry \eqn{(i,j)} counts the samples
#'     observing both \eqn{i} and \eqn{j}.}
#'   \item{never_mask}{Logical matrix, \code{TRUE} where an off-diagonal pair is
#'     never jointly observed.}
#'   \item{unidentified_pairs}{Data frame of those pairs.}
#'   \item{n_unidentified_pairs, n_total_pairs, fraction_unidentified}{Counts and
#'     the proportion of off-diagonal entries not determined by the data.}
#'   \item{unobserved_variables}{Variables absent from every sample.}
#'   \item{is_connected, n_components}{Connectivity of the co-observation graph.
#'     Note that connectivity is strictly weaker than pairwise co-observation:
#'     a fully connected design can still leave most pairs unidentified.}
#'   \item{k_max}{Saturation point \eqn{\lfloor(2p+1-\sqrt{8p+1})/2\rfloor},
#'     beyond which a factor model adds no parameters relative to free-\eqn{\Sigma}.}
#'   \item{n_factors}{The model encoding that was passed in.}
#'   \item{status}{For the free model or an integer \code{n_factors}: character
#'     matrix giving each entry's status, \code{"observed"}, \code{"identified"}
#'     (never observed, but determined by the observed entries under the model),
#'     \code{"not established"} (locally determined; a second solution with the
#'     same fit is not excluded) or \code{"not identified"}. See Details.}
#'   \item{by_k}{For \code{n_factors = "auto"}: for each \eqn{k} up to
#'     \code{k_max}, the number of never-observed pairs in each status.}
#'
#' The data frame \code{unidentified_pairs} lists the pairs never jointly
#' observed (the name is historical) and, for a given model, their \code{status}.
#'
#' @details
#' \strong{Status under a factor model.} The statements are about generic
#' loadings (no zero loadings, no exactly collinear rows).
#' \itemize{
#'   \item \eqn{k = 1} (exact): a never-observed pair \eqn{(i,j)} is identified
#'     if and only if \eqn{i} and \eqn{j} are in the same connected component
#'     of the co-observation graph and that component contains an odd cycle (for
#'     example, any study with three or more variables), or \eqn{i} and \eqn{j}
#'     lie on opposite sides of a bipartite component. Chains and stars of pairs
#'     do not identify their unobserved pairs.
#'   \item \eqn{k \ge 2} (sufficient): start from the studies with at least
#'     \eqn{2k+1} variables; a study, or another such group, joins a group when
#'     they share at least \eqn{k} variables (whose loadings must have rank
#'     \eqn{k}). Pairs within one group are identified. Pairs outside every group
#'     are "not identified" when a local (Jacobian) test shows that the observed
#'     entries leave them free, and "not established" otherwise: with an overlap
#'     of \eqn{k-1} variables there are two different solutions with the same
#'     fit, which no local test can see.
#' }
#' \code{\link{fit_covcomb}} repeats the check with the fitted loadings: overlaps
#' whose loadings are numerically rank deficient do not count, and the smallest
#' ratio of the \eqn{k}-th to the first singular value among the overlaps used is
#' reported (\code{fit$identifiability$min_overlap_ratio}). A small ratio means
#' the identified entries rest on a weak overlap and are estimated imprecisely;
#' with sampling noise it cannot tell a weak overlap from a rank-deficient one.
#'
#' One boundary case is worth knowing. If either conditional variance entering
#' the feasible interval for \eqn{\Sigma_{ij}} is exactly zero, the entry is
#' identified after all, forced by the positive-definiteness constraint alone.
#' That situation is not generic and this function does not attempt to detect
#' it; a pair reported here as unidentified is unidentified except in that
#' degenerate case.
#'
#' Connectivity of the co-observation graph, which
#' \code{fit_covcomb} already checks, is a much weaker requirement. A chain
#' design in which sample 1 observes variables 1-8, sample 2 observes 6-15 and
#' sample 3 observes 13-20 is fully connected, yet every pair spanning the first
#' and third blocks is never jointly observed: half the off-diagonal entries.
#'
#' @examples
#' set.seed(1)
#' mk <- function(ids) {
#'   m <- diag(length(ids))
#'   dimnames(m) <- list(ids, ids)
#'   m
#' }
#' # A connected chain design that nonetheless leaves pairs unidentified.
#' S_list <- list(
#'   a = mk(c("v1", "v2", "v3")),
#'   b = mk(c("v3", "v4", "v5"))
#' )
#' identifiability_report(S_list, n_factors = NULL)
#'
#' @seealso \code{\link{fit_covcomb}}
#' @export
identifiability_report <- function(S_list, n_factors = "auto") {
  if (!is.list(S_list) || length(S_list) == 0L) {
    stop("S_list must be a non-empty list of covariance matrices.", call. = FALSE)
  }

  id_sets <- lapply(S_list, function(S_k) {
    ids <- rownames(S_k)
    if (is.null(ids) || !length(ids) || anyNA(ids) || any(ids == "") || anyDuplicated(ids)) {
      stop(
        "Every element of S_list must have nonempty, unique rownames identifying its variables.",
        call. = FALSE
      )
    }
    unique(ids)
  })

  # Same variable universe and ordering that .preprocess_data() builds, so that
  # indices here line up with the rows/columns of a fitted Sigma_hat.
  all_ids <- sort(unique(unlist(id_sets)))
  p <- length(all_ids)
  if (p == 0L) stop("At least one distinct variable is required.", call. = FALSE)
  id_map <- stats::setNames(seq_len(p), all_ids)

  co_obs <- matrix(0L, p, p, dimnames = list(all_ids, all_ids))
  for (ids in id_sets) {
    idx <- id_map[ids]
    co_obs[idx, idx] <- co_obs[idx, idx] + 1L
  }

  never_mask <- co_obs == 0L
  diag(never_mask) <- FALSE

  # Variables absent from every sample: their diagonal was never incremented.
  unobserved <- all_ids[diag(co_obs) == 0L]

  upper <- upper.tri(never_mask)
  hits <- which(never_mask & upper, arr.ind = TRUE)
  unidentified_pairs <- data.frame(
    var1 = all_ids[hits[, "row"]],
    var2 = all_ids[hits[, "col"]],
    stringsAsFactors = FALSE
  )
  if (nrow(unidentified_pairs) > 1L) {
    ord <- order(unidentified_pairs$var1, unidentified_pairs$var2)
    unidentified_pairs <- unidentified_pairs[ord, , drop = FALSE]
    rownames(unidentified_pairs) <- NULL
  }

  n_total_pairs <- p * (p - 1L) / 2L
  n_unid <- nrow(unidentified_pairs)

  observed_sets <- lapply(id_sets, function(ids) unname(id_map[ids]))
  connectivity <- .check_graph_connectivity(p, observed_sets)

  # Status of each entry under the model (audit P8)
  k_max <- .k_max(p)
  status <- NULL
  by_k <- NULL
  if (identical(n_factors, "auto")) {
    ks <- seq_len(max(k_max, 1L))
    cnt <- t(vapply(ks, function(kk) .ident_counts(.ident_status(observed_sets, p, kk)),
                    numeric(3L)))
    by_k <- data.frame(k = ks, cnt, row.names = NULL)
  } else {
    kk <- if (.is_free_model(n_factors)) NULL else .positive_integer(n_factors, "n_factors")
    if (!is.null(kk) && kk > p) stop("n_factors cannot exceed the number of variables.", call. = FALSE)
    status <- .ident_status(observed_sets, p, kk)
    dimnames(status) <- list(all_ids, all_ids)
  }
  if (!is.null(status) && nrow(unidentified_pairs) > 0L) {
    unidentified_pairs$status <- status[cbind(unidentified_pairs$var1, unidentified_pairs$var2)]
  }

  structure(
    list(
      variables = all_ids,
      p = p,
      n_samples = length(S_list),
      co_observation = co_obs,
      never_mask = never_mask,
      unidentified_pairs = unidentified_pairs,
      n_unidentified_pairs = n_unid,
      n_total_pairs = n_total_pairs,
      fraction_unidentified = if (n_total_pairs > 0L) n_unid / n_total_pairs else 0,
      unobserved_variables = unobserved,
      is_connected = connectivity$is_connected,
      n_components = connectivity$num_components,
      k_max = k_max,
      n_factors = n_factors,
      status = status,
      by_k = by_k
    ),
    class = "covcomb_identifiability"
  )
}


#' Print an Identifiability Report
#'
#' @param x An object of class \code{covcomb_identifiability}.
#' @param max_pairs Maximum number of unidentified pairs to list individually.
#' @param ... Unused.
#' @return Invisibly returns \code{x}.
#' @export
#' @method print covcomb_identifiability
print.covcomb_identifiability <- function(x, max_pairs = 10L, ...) {
  cat("CovCombR identifiability report\n")
  cat(sprintf(
    "Variables: %d   Samples: %d   Off-diagonal entries: %d\n",
    x$p, x$n_samples, x$n_total_pairs
  ))

  cat(sprintf(
    "Co-observation graph: %s (%d component%s)\n",
    if (x$is_connected) "connected" else "DISCONNECTED",
    x$n_components,
    if (x$n_components == 1L) "" else "s"
  ))

  if (length(x$unobserved_variables) > 0L) {
    cat(sprintf(
      "\nVariables never observed in any sample (%d): %s\n",
      length(x$unobserved_variables),
      paste(x$unobserved_variables, collapse = ", ")
    ))
  }

  if (x$n_unidentified_pairs == 0L) {
    cat("\nEvery variable pair is jointly observed in at least one sample.\n")
    cat("All entries are determined by the data under either model.\n")
    return(invisible(x))
  }

  cat(sprintf(
    "\nPairs NEVER jointly observed: %d of %d (%.1f%%)\n",
    x$n_unidentified_pairs, x$n_total_pairs, 100 * x$fraction_unidentified
  ))

  shown <- utils::head(x$unidentified_pairs, max_pairs)
  cat(paste0(
    "  ", shown$var1, " ~ ", shown$var2,
    collapse = "\n"
  ), "\n", sep = "")
  if (x$n_unidentified_pairs > nrow(shown)) {
    cat(sprintf(
      "  ... and %d more (see $unidentified_pairs)\n",
      x$n_unidentified_pairs - nrow(shown)
    ))
  }

  if (identical(x$n_factors, "auto")) {
    cat("\nNever-observed pairs by status, for each number of factors k:\n")
    print(x$by_k, row.names = FALSE)
    cat(paste0(
      "\nidentified: determined by the observed entries under the k-factor model; they rest on\n",
      "that assumption. not established: a second solution with the same fit is not excluded.\n",
      "not identified: the observed entries leave them free. Use n_factors = k for the pairs.\n"))
  } else if (.is_free_model(x$n_factors)) {
    cat(
      "\nModel: free Sigma. The log-likelihood is exactly flat in these ",
      "entries.\nTheir fitted values are determined by init_sigma, not by the ",
      "data, and\nwill change if you change the starting value. Do not ",
      "interpret them, and\ndo not read conditional independence off the ",
      "corresponding precision entries.\n",
      sep = ""
    )
    cat(sprintf(
      "\nA k-factor model identifies some of them only under conditions on k and the\noverlaps; identifiability_report(S_list, n_factors = k) checks them (k_max here\nis %d). Or add a sample observing the pairs above.\n",
      x$k_max
    ))
  } else {
    cnt <- .ident_counts(x$status)
    cat(sprintf(
      "\nModel: %d factor%s. Of the never-observed pairs:\n  identified:      %d\n  not established: %d\n  not identified:  %d\n",
      as.integer(x$n_factors), if (as.integer(x$n_factors) == 1L) "" else "s",
      cnt[["n_identified"]], cnt[["n_not_established"]], cnt[["n_not_identified"]]))
    if (cnt[["n_identified"]] > 0L) cat(paste0(
      "Identified entries are determined by the observed ones under the factor model, not by\n",
      "direct observation, so they rest on that assumption. Report them as such.\n"))
    if (cnt[["n_not_established"]] > 0L) cat(paste0(
      "Not established: locally determined, but the overlaps are too small to exclude a second\n",
      "solution with the same fit (e.g. an overlap of k - 1 variables).\n"))
    if (cnt[["n_not_identified"]] > 0L) cat(paste0(
      "Not identified: the observed entries leave them free; fit_covcomb returns NA there.\n"))
    cat("See $unidentified_pairs$status.\n")
  }

  invisible(x)
}


#' Saturation Point for the Number of Factors
#'
#' @param p Number of variables.
#' @return Largest k beyond which a k-factor model adds no parameters relative
#'   to the free-\eqn{\Sigma} model.
#' @keywords internal
.k_max <- function(p) {
  as.integer(floor((2 * p + 1 - sqrt(8 * p + 1)) / 2))
}


#' Is This n_factors Encoding the Free-Sigma Model?
#'
#' @param n_factors Value using \code{fit_covcomb}'s encoding.
#' @return \code{TRUE} for \code{NULL} and \code{"free"}.
#' @keywords internal
.is_free_model <- function(n_factors) {
  is.null(n_factors) || identical(n_factors, "free")
}


#' Summarize Unidentified Pairs From a Coverage Matrix
#'
#' @description
#' Internal counterpart to \code{\link{identifiability_report}} for use inside
#' \code{fit_covcomb}, where the nu-weighted coverage matrix has already been
#' computed. Since every \code{nu_k} is required to be positive, a zero
#' off-diagonal coverage entry is exactly a never-jointly-observed pair.
#'
#' @param coverage_mat Coverage matrix from \code{.compute_coverage}.
#' @param all_ids Character vector of variable names, in matrix order.
#' @return List with \code{n}, \code{total}, \code{fraction} and \code{pairs}.
#' @keywords internal
.unidentified_from_coverage <- function(coverage_mat, all_ids) {
  p <- nrow(coverage_mat)
  never <- coverage_mat == 0
  diag(never) <- FALSE
  hits <- which(never & upper.tri(never), arr.ind = TRUE)

  pairs <- data.frame(
    var1 = all_ids[hits[, "row"]],
    var2 = all_ids[hits[, "col"]],
    stringsAsFactors = FALSE
  )
  total <- p * (p - 1L) / 2L

  list(
    n = nrow(pairs),
    total = total,
    fraction = if (total > 0L) nrow(pairs) / total else 0,
    pairs = pairs,
    mask = never
  )
}


#' Format a Few Example Pairs for a Warning Message
#'
#' @param pairs Data frame with \code{var1} and \code{var2}.
#' @param n_show Number of pairs to name.
#' @return A single string.
#' @keywords internal
.format_pairs <- function(pairs, n_show = 3L) {
  shown <- utils::head(pairs, n_show)
  txt <- paste0(shown$var1, "~", shown$var2, collapse = ", ")
  if (nrow(pairs) > nrow(shown)) {
    txt <- paste0(txt, ", ...")
  }
  txt
}


# Probe the generic Jacobian away from special low-rank loading matrices.
# Fix the generator and seed without altering the caller's RNG state.
.generic_loadings <- function(p, k) {
  previous_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(previous_kind))
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(26507, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  matrix(stats::rnorm(p * k), p, k)
}

# -- Identification status of every entry (audit P8, T8) ------------------------
#
# Status of each entry of Sigma under the free model (k = NULL) or a k-factor model,
# from the observation design `sets` (list of integer index vectors into 1..p):
#   "observed"         the pair (or variance) is in some study;
#   "identified"       never observed, determined by the observed entries:
#                        k = 1: exact rule (T8 section 2): same connected component of the
#                               co-observation graph, and the component has an odd cycle
#                               or i, j lie on opposite sides of a bipartite component;
#                        k >= 2: sufficient condition (T8 section 3, extended): groups start
#                               from studies with >= 2k + 1 variables (Anderson-Rubin, generic);
#                               a group absorbs a study, or merges with a group, sharing
#                               variables I with rank(Lambda_I) = k (generic: |I| >= k).
#                               A study joining a group gets its new loadings by regression,
#                               Lambda_N' = (Lambda_I' Lambda_I)^-1 Lambda_I' Sigma_IN, so any
#                               pair inside one group is determined;
#   "not identified"   free model: every never-observed pair; k = 1: the rule fails;
#                      k >= 2: the gradient of (Lambda Lambda')_ij is outside the row space
#                      of the Jacobian of the observed off-diagonal entries at a generic
#                      Lambda (then the fibre of equal fits moves the entry);
#   "not established"  k >= 2, neither: locally identified, but a second solution with the
#                      same fit (overlap of rank k - 1, T8) is not excluded.
# With fitted loadings `Lambda` (k >= 2), a study counts as a starting group only if
# it passes the row-deletion check. Overlaps require numeric rank k under tol.
# An entry without these sufficient conditions may remain "not established".
# The default tolerance (1e-6) catches only
# numerical rank deficiency: with sampling noise a rank-deficient true overlap and a
# full-rank but ill-conditioned one give similar fitted ratios (both ~0.04 at nu = 100), so
# no threshold separates them. The smallest ratio used is returned as an attribute.
.ident_status <- function(sets, p, k = NULL, Lambda = NULL, tol = 1e-6,
                          max_jac = 2e7) {
  co <- matrix(FALSE, p, p)
  for (o in sets) co[o, o] <- TRUE
  st <- matrix("observed", p, p)
  st[!co] <- "not identified"
  never <- !co & upper.tri(co)
  if (is.null(k) || is.na(k) || !any(never)) return(st)
  k <- as.integer(k)
  U <- which(never, arr.ind = TRUE)
  set_pair <- function(P, val) {
    st[P] <<- val
    st[P[, 2:1, drop = FALSE]] <<- val
  }
  adj <- co
  diag(adj) <- FALSE

  if (k == 1L) {
    active <- rep(TRUE, p)
    if (!is.null(Lambda)) {
      active <- abs(Lambda[, 1L]) > tol * max(abs(Lambda[, 1L]))
      adj[!active, ] <- FALSE
      adj[, !active] <- FALSE
    }
    comp <- side <- integer(p)
    odd <- logical()
    for (v in seq_len(p)) if (!comp[v]) {
      cc <- length(odd) + 1L
      odd <- c(odd, FALSE)
      comp[v] <- cc
      side[v] <- 1L
      q <- v
      while (length(q)) {
        u <- q[1]; q <- q[-1]
        for (w in which(adj[u, ])) {
          if (!comp[w]) { comp[w] <- cc; side[w] <- -side[u]; q <- c(q, w) }
          else if (side[w] == side[u]) odd[cc] <- TRUE
        }
      }
    }
    i <- U[, 1]; j <- U[, 2]
    obs_var <- diag(co)
    ok <- comp[i] == comp[j] & (odd[comp[i]] | side[i] != side[j]) & obs_var[i] & obs_var[j]
    set_pair(U[ok & active[i] & active[j], , drop = FALSE], "identified")
    if (!is.null(Lambda)) {
      anchored <- rowSums(adj) > 0L
      forced_zero <- !active & drop(co %*% anchored) > 0
      set_pair(U[forced_zero[i] | forced_zero[j], , drop = FALSE], "identified")
      weak <- !forced_zero[i] & !forced_zero[j] & (!anchored[i] | !anchored[j])
      set_pair(U[weak, , drop = FALSE], "not established")
    }
    return(st)
  }

  # k >= 2. Generic local test.
  E <- which(co & upper.tri(co), arr.ind = TRUE)
  loc <- rep(NA, nrow(U))
  if (as.numeric(nrow(E) + nrow(U)) * p * k <= max_jac) {
    L <- .generic_loadings(p, k)
    grad <- function(P) {
      J <- matrix(0, nrow(P), p * k)
      for (f in seq_len(k)) {
        J[cbind(seq_len(nrow(P)), P[, 1] + (f - 1) * p)] <- L[P[, 2], f]
        J[cbind(seq_len(nrow(P)), P[, 2] + (f - 1) * p)] <- L[P[, 1], f]
      }
      J
    }
    G <- grad(U)
    res <- G
    if (nrow(E) > 0L) {
      sv <- svd(grad(E), nu = 0)
      V <- sv$v[, sv$d > 1e-8 * sv$d[1], drop = FALSE]
      res <- G - (G %*% V) %*% t(V)
    }
    loc <- sqrt(rowSums(res^2)) <= 1e-6 * pmax(sqrt(rowSums(G^2)), .Machine$double.eps)
  }

  # Sufficient condition: grow groups.
  min_ratio <- Inf
  full_rank <- function(I) {
    if (length(I) < k) return(FALSE)
    if (is.null(Lambda)) return(TRUE)
    d <- svd(Lambda[I, , drop = FALSE], 0, 0)$d
    ok <- length(d) >= k && d[1] > 0 && d[k] / d[1] >= tol
    if (ok) min_ratio <<- min(min_ratio, d[k] / d[1])
    ok
  }
  groups <- Filter(function(o) {
    length(o) >= 2L * k + 1L &&
      (is.null(Lambda) || .has_row_deletion_rank(Lambda[o, , drop = FALSE], tol))
  }, lapply(sets, unique))
  for (group in groups) full_rank(group)
  changed <- length(groups) > 0L
  while (changed) {
    changed <- FALSE
    # merge groups
    g <- 1L
    while (g < length(groups)) {
      h <- g + 1L
      while (h <= length(groups)) {
        if (full_rank(intersect(groups[[g]], groups[[h]]))) {
          groups[[g]] <- union(groups[[g]], groups[[h]])
          groups[[h]] <- NULL
          changed <- TRUE
        } else h <- h + 1L
      }
      g <- g + 1L
    }
    # studies join groups
    for (g in seq_along(groups)) for (o in sets) {
      if (all(o %in% groups[[g]])) next
      if (full_rank(intersect(o, groups[[g]]))) {
        groups[[g]] <- union(groups[[g]], o)
        changed <- TRUE
      }
    }
  }
  in_group <- rep(FALSE, nrow(U))
  for (gr in groups) in_group <- in_group | (U[, 1] %in% gr & U[, 2] %in% gr)

  stat <- ifelse(in_group, "identified",
                 ifelse(!is.na(loc) & !loc, "not identified", "not established"))
  for (val in unique(stat)) set_pair(U[stat == val, , drop = FALSE], val)
  # Smallest sigma_k / sigma_1 of fitted loadings among the studies and overlaps used
  # (weak overlaps: the entries rest on a nearly rank-deficient overlap).
  if (!is.null(Lambda) && any(in_group)) attr(st, "min_overlap_ratio") <- min_ratio
  st
}

# A fitted anchor must satisfy a row-deletion condition. After dropping
# any row, two disjoint rank-k submatrices suffice. A pivoted search is
# conservative: failure with the chosen bases leaves identification unresolved.
.has_row_deletion_rank <- function(Lambda, tol) {
  k <- ncol(Lambda)
  ids <- seq_len(nrow(Lambda))
  if (length(ids) < 2L * k + 1L) return(FALSE)
  full_rank <- function(rows) {
    d <- svd(Lambda[rows, , drop = FALSE], 0, 0)$d
    length(d) == k && d[1L] > 0 && d[k] >= tol * d[1L]
  }
  bases <- function(rows) {
    pivots <- qr(t(Lambda[rows, , drop = FALSE]), LAPACK = TRUE)$pivot
    first <- rows[pivots[seq_len(k)]]
    rest <- setdiff(rows, first)
    if (!full_rank(first)) return(integer())
    pivots <- qr(t(Lambda[rest, , drop = FALSE]), LAPACK = TRUE)$pivot
    second <- rest[pivots[seq_len(k)]]
    if (!full_rank(second)) return(integer())
    c(first, second)
  }
  anchors <- bases(ids)
  length(anchors) > 0L &&
    all(vapply(anchors, function(row) length(bases(ids[ids != row])) > 0L, logical(1)))
}

# Counts of the never-observed pairs by status.
.ident_counts <- function(st) {
  up <- st[upper.tri(st)]
  up <- up[up != "observed"]
  c(n_identified = sum(up == "identified"),
    n_not_established = sum(up == "not established"),
    n_not_identified = sum(up == "not identified"))
}
