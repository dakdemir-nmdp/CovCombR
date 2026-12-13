# CovCombR development

- Correct generic factor dimension and local identification calculations at ranks five and above.
- Report detectable unbounded free-model likelihoods separately from numerical convergence.
- Validate covariance definiteness, whole-number ranks, iteration limits and BIC degrees of freedom.
- Keep automatic selection diagnostics aligned with the returned multistart fit and flag failed candidates.
- Preserve matrix dimensions in scalar bootstrap draws and omit scatter determinants from the SEM Hessian objective.
- Use scale-relative convergence and retain the factor covariance in the likelihood calculations.
- Suppress likelihood-ratio p-values when the fitted comparison fails the regularity checks.

# CovCombR 1.8.0

A full audit of the theory, the code and the documentation (November 2026). Several results of
1.7.x change; the main points are under "Changes in behaviour".

## Which earlier versions give wrong results

* **GitHub, every commit from `bc6b78e` (2025-10-22) to `a11eb8f` (1.7.0, 2026-09-28)**, which
  includes everything labelled 1.5.0, 1.6.0 or 1.7.0: the E-step error fixed in 1.7.1. Free and factor
  estimates are wrong whenever a study does not observe every variable. The error is largest at small
  `nu` (0.19 on a correlation scale at `nu = 10` in `test-reference.R`; 0.02 for a one-factor fit at
  `nu` of about 100) and shrinks roughly as 1/`nu`. Complete data are not affected. Every copy
  reporting version 1.5.0, 1.6.0 or 1.7.0 is affected (all ten code states were tested;
  `packageDescription("CovCombR")$RemoteSha` gives the exact commit), or run the check below.
* **GitHub 1.7.1** (`468dcf6`): estimates correct at ordinary scales. Never-observed pairs are
  returned as numbers that depend on the start (with a warning). Absolute floors distort inputs on a
  small scale: relative error about 1e-8 divided by the variance scale (1% at variances of 1e-6, 16%
  at 1e-8).
* **CRAN 1.0** (2020, `CovComb()`, archived 2025-07-10): not affected by the E-step error. Point
  estimates are correct. But never-observed pairs are returned as start-dependent numbers without a
  warning, and the off-diagonal standard errors from `GetVarCov()` are wrong (95% intervals covered
  the truth in 12% of simulations).

Check an installation of any GitHub version (about one second; the right answer is `S` itself):

```r
S <- matrix(c(1, .5, .3,  .5, 1, .4,  .3, .4, 1), 3, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
args <- list(S_list = list(s1 = S, s2 = S[1:2, 1:2]), nu = c(s1 = 20, s2 = 20), se_method = "none",
             control = list(max_iter = 5000, tol = 1e-10))
if ("n_factors" %in% names(formals(fit_covcomb))) args["n_factors"] <- list(NULL)   # free model
fit <- suppressWarnings(do.call(fit_covcomb, args))
max(abs(fit$Sigma_hat[rownames(S), colnames(S)] - S))   # affected: 0.075; corrected: below 1e-8
```

## Changes in behaviour

* **Never-observed pairs are `NA` by default.** Under the free model the likelihood does not depend on
  a pair never observed in the same study; 1.7.1 returned what the iteration left from the start
  (shrunk towards 0). New argument `fit_covcomb(unobserved = c("na", "maxdet", "start"))`. Under a
  factor model, entries the design does not identify are also `NA` (see below).
* **Factor models identify never-observed pairs only under conditions**, now checked:
  `identifiability_report()` and `fit$identifiability$status` give each pair the status
  "identified", "not established" or "not identified". One factor: exact rule (an odd cycle in the
  connecting studies, e.g. any study of three variables). k factors: studies of at least 2k + 1
  variables joined by overlaps of at least k. The fit warns about pairs not established or not
  identified; the `auto` table marks candidates (`n_not_established`, `n_not_identified`).
* **Standard errors are `NA` for entries the design does not identify**, under every method.
* **Plug-in standard errors** are unchanged, but correctly described: with fixed scales an upper bound
  on the exact SE (exact with complete data); with `scale_method = "estimate"` they can be too small.
* **Convergence.** The fit stops when the estimated remaining distance (not only the last step) is
  below `tol`, and warns when `max_iter` is reached. Factor fits, especially with estimated scales,
  can need many more iterations than before.
* **Factor models:** unique variances are bounded below by 0.005 times the pooled observed variance
  (as `stats::factanal`), not 1e-8; Heywood cases are reported. Scale factors are updated by an ECME
  step (1.7.1's update was wrong for factor models and could lower the likelihood).
* **Information criteria** count the parameters the design identifies; `compare_models()` reports the
  model favoured by the criterion and gives a likelihood-ratio p-value only for nested pairs.
* **Inputs are validated** before fitting (duplicated names, asymmetric matrices, non-positive
  variances); a named `init_sigma` is matched by name.

## New

* `se_method = "information"`: exact standard errors from the expected information (free model),
  including the scale factors when they are estimated.
* Start-dependence check for factor fits with never-observed pairs (`fit$start_check`). On by
  default: it refits from 4 random starts, so such fits take about five times as long. Switch it off
  with `control = list(n_check_starts = 0)`.
* `compare_models(criterion = c("BIC", "AIC"))` chooses the criterion that decides `favored_model`.
* `control$psi_floor` (default 0.005): lower bound on the factor model's unique variances, relative to
  the pooled observed variance.
* Warning when the pooled scatter of an observed set is singular (the free-model likelihood may have no
  maximum).

## Deprecated

* `se_method = "sem"`: wrong with missing data in 1.7.x (order of a matrix product; errors up to 7e5);
  fixed, but it now warns and stops when pairs are never observed. Use `"information"`. It will be
  removed in a later release.

## Bug fixes

* E-step ridge is relative to the scale of the input (an absolute 1e-8 distorted small-scale inputs by
  up to 33%); no ridge when not needed. Positive-definiteness floor likewise relative.
* E-step no longer stops when `nu_k` is smaller than the number of variables in a study; only the
  pooled condition matters.
* Log-likelihood for studies without a Wishart density (`nu_k <= |O_k| - 1`, singular `S_k`): the
  parameter-free constant is omitted instead of returning `-Inf`/`NaN`, so `auto` and AIC/BIC work.
* Bootstrap: works when `nu_k` is smaller than the number of variables; replicates that do not converge
  are kept and counted instead of dropped.
* `n_factors = "auto"` repeats the free candidate's warnings only when the free model is selected.

## Documentation

* All vignettes, the README and the help pages corrected against the audit; two vignettes use
  precomputed results (`vignettes/precompute-*.R`). The "Power Analysis" document is withdrawn: its
  central theorem (identification of never-observed entries under the free model) is false.
* Tests: tests that re-computed the package's own formulas were replaced by property tests with
  independent references.
* Reference data sets with known answers (`tests/testthat/test-reference.R`, made by
  `data-raw/reference_cases.R` in base R from closed forms or noise-free inputs): complete data,
  monotone designs (closed-form MLE), a chain with an unidentified pair, invariance to a common `nu`,
  scale factors, and one-factor designs with an identified and an unidentified never-observed pair.
  They take seconds and run in every check and in a separate quick CI job. Versions 1.5.0-1.7.0 fail
  four of them (error up to 0.19).

# CovCombR 1.7.1

## Bug fixes

* The E-step used `(nu_k - p_O) * Delta` for the conditional expectation of the
  missing block; the correct value is `nu_k * Delta` (as in Akdemir et al. 2023,
  eq. 2). The error biased missing-block variances downwards and could make the
  observed-data log-likelihood decrease between iterations.
  It was present in every commit from the first (`bc6b78e`, 2025-10-22) to 1.7.0
  (`a11eb8f`), in the free and the factor model. See the 1.8.0 entry for who is
  affected and a quick check. (Note added in 1.8.0.)
* `fit_covcomb(n_factors = "free")` no longer errors.

# CovCombR 1.7.0

## Identifiability reporting

* **New `identifiability_report()`.** Determines, from the observation design
  alone and without fitting, which entries of the combined covariance matrix
  the data can determine. A variable pair never jointly observed in any sample
  carries no information about its covariance: under the free-Sigma model the
  observed-data log-likelihood is exactly flat in that coordinate, so the value
  the EM algorithm returns there is a deterministic function of `init_sigma`
  rather than of the data.

* **`fit_covcomb()` now warns** when a free-Sigma fit leaves entries
  unidentified, naming the count, the proportion, and example pairs. Under a
  factor model it emits a message instead, since the factor structure is a
  genuine identifying assumption; the point there is that such entries rest on
  the assumption rather than on direct observation, and should be reported that
  way.

* **Results carry an `$identifiability` component** and `summary()` reports it.

* This closes a real gap. The previously documented requirement that the
  free-Sigma model "is only identifiable when every variable pair is jointly
  observed in at least one study" was never checked at runtime. The existing
  graph-connectivity check is strictly weaker: a chain design observing
  variables 1-8, 6-15 and 13-20 is fully connected, yet 95 of its 190
  off-diagonal entries (50%) are never jointly observed. Such fits previously
  returned initialization-determined values silently.

* One boundary case is documented but not detected: if either conditional
  variance entering the feasible interval is exactly zero, the entry is
  identified after all, forced by positive-definiteness. That case is not
  generic.

# CovCombR 1.6.0

## Highlights

* **Factor-analytic GRM combination is now the primary documented workflow.**
  Documentation, README, and DESCRIPTION have been rewritten to foreground the
  FA model (Σ = ΛΛ⊤ + Ψ) as the recommended approach for combining incomplete
  genomic relationship matrices across multi-platform genotyping scenarios.

## New Vignettes

* `combining-grms-factor-model`: Comprehensive vignette demonstrating FA-model
  GRM combination with the BGLR wheat dataset, including:
  - Chain-overlap cohort design with unobserved pairs
  - Model comparison by BIC (2-factor, 3-factor, 5-factor, free)
  - Recovery metrics separated by observed vs. unobserved pairs
  - Downstream genomic prediction (GBLUP) with the combined GRM

## Documentation

* README rewritten to stress FA methods for GRM combination as the key
  differentiator — particularly the ability to predict relatedness for
  individual pairs never jointly observed.
* DESCRIPTION updated: title and description now emphasize factor-analytic
  models and genomic relationship matrices.
* Added BGLR, ggplot2, reshape2, gridExtra to Suggests for the new vignette.

---

# CovCombR 1.5.0

## Breaking Changes

* **Package renamed from WishartEM to CovCombR**
* **Main function renamed**: `fit_wishart_em()` → `fit_covcomb()`
* **S3 class renamed**: `wishart_em` → `covcomb`
* All S3 methods updated accordingly: `print.covcomb()`, `summary.covcomb()`, `coef.covcomb()`, `fitted.covcomb()`

## Migration Guide

### Old code (WishartEM):
```r
library(WishartEM)
result <- fit_wishart_em(S_list, nu, se_method = "plugin")
class(result)  # "wishart_em"
```

### New code (CovCombR):
```r
library(CovCombR)
result <- fit_covcomb(S_list, nu, se_method = "plugin")
class(result)  # "covcomb"
```

All other functionality remains unchanged.

---

# CovCombR 1.4.0

(Released as WishartEM 1.4.0.)

* Enhanced bootstrap standard error computation
* Improved convergence diagnostics
* Added vignettes for statistical methods

# CovCombR 1.3.0

(Released as WishartEM 1.3.0; initial CRAN release.)

* Core EM algorithm implementation
* Support for heterogeneous scaling
