# CovCombR: Combining Incomplete Genomic Relationship Matrices via Factor-Analytic EM

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Version](https://img.shields.io/badge/version-1.8.0-blue)](https://github.com/dakdemir-nmdp/CovCombR)
[![R](https://img.shields.io/badge/R-%3E%3D4.0.0-blue)](https://www.r-project.org/)

> **Notice (December 2026).** GitHub versions 1.5.0, 1.6.0 and 1.7.0 (October 2025 to November 2026)
> had an error in the E-step. Their estimates are wrong whenever a study does not
> observe every variable, most of all at small `nu`. Please update and rerun. CRAN 1.0 does not have
> this error. [NEWS.md](NEWS.md) lists the affected commits, what changed in 1.8.0, and a
> one-second check of an installed copy.

## Overview

**CovCombR** combines incomplete covariance matrices — especially **Genomic Relationship Matrices (GRMs)** — from multiple studies into a single estimate using the Expectation-Maximization (EM) algorithm. A **factor-analytic (FA) model** can also estimate pairwise relatedness for individuals that never appeared in the same study, when the design allows it.

**Key capability:** When cohorts are genotyped on different SNP platforms with only partial individual overlap, the FA model (Σ = ΛΛ⊤ + Ψ) can determine relationships between individuals never observed together, provided the cohorts are large enough and share enough individuals for the chosen number of factors (below). `identifiability_report()` checks this for a given design; values it cannot determine are returned as `NA`.

### Why Factor-Analytic Models for GRMs?

GRMs are inherently low-rank: population structure is driven by a small number of principal axes. A factor model exploits this by estimating per-individual loadings (Λ) on k latent factors, so that:

- each cohort of at least 2k + 1 individuals determines its own loadings (up to a rotation),
- two cohorts sharing at least k individuals (with loadings of rank k) are put in the same rotation,
- so the relatedness σᵢⱼ = Λ[i,·] · Λ[j,·] of individuals in different cohorts is **identified** under the k-factor model — even though *i* and *j* never appeared in the same GRM. With fewer shared individuals it is not (with k − 1 shared there are two different solutions with the same fit).

Such values rest on the factor model, not on observation, and should be reported that way.

This makes CovCombR uniquely suited for:

- **Multi-platform genomic prediction** across cohorts genotyped on different SNP chips
- **Meta-analysis of breeding values** from independent trials with partial individual overlap
- **Imputation-free workflows** where raw genotypes are unavailable but per-platform GRMs are

## Installation

```r
# Install development version from GitHub
# install.packages("devtools")
devtools::install_github("dakdemir-nmdp/CovCombR", build_vignettes = TRUE)
```

## Quick Start: Combining GRMs with a Factor Model

```r
library(CovCombR)

# Three cohorts genotyped on different SNP platforms
# Cohort 1: individuals 1-20 on Chip A
# Cohort 2: individuals 16-35 on Chip B (overlap: 16-20)
# Cohort 3: individuals 31-40 + 1-5 on Chip C (overlap: 31-35, 1-5)
# → Many pairs (e.g., individual 10 & 38) are NEVER jointly observed

# Combine with a 3-factor model
fit <- fit_covcomb(
  S_list = list(GRM1 = G1, GRM2 = G2, GRM3 = G3),
  nu = c(GRM1 = 799, GRM2 = 878, GRM3 = 878),
  n_factors = 3,
  se_method = "plugin"
)

# Which never-observed pairs does the 3-factor model determine?
identifiability_report(list(GRM1 = G1, GRM2 = G2, GRM3 = G3), n_factors = 3)

# Combined GRM: never-observed pairs are estimated where identified, NA otherwise
GRM_combined <- coef(fit)

# Factor loadings reveal population structure
fit$Lambda_hat   # p x 3 loadings matrix
fit$Psi_hat      # per-individual unique variances
```

### Choosing the Number of Factors

```r
# Compare models by BIC
fit_2f <- fit_covcomb(S_list, nu, n_factors = 2, se_method = "none")
fit_3f <- fit_covcomb(S_list, nu, n_factors = 3, se_method = "none")
fit_5f <- fit_covcomb(S_list, nu, n_factors = 5, se_method = "none")

# Or use automatic selection (best for small problems)
fit_auto <- fit_covcomb(S_list, nu, n_factors = "auto")
fit_auto$ic_table   # BIC, convergence, never-observed pairs not determined
```

**Rule of thumb:** Set k equal to the number of major population subgroups. For large GRMs, compare 2–3 values of k by BIC rather than using `n_factors = "auto"`. Two cautions: BIC does not check identification (check `identifiability_report()` for each k), and the choice of k depends on ν — for GRMs, whose effective degrees of freedom are uncertain, refit over a range of ν and report whether the choice changes.

## When to Use CovCombR

**✓ Use CovCombR if you have:**
- Multiple GRMs (or covariance matrices) with overlapping but non-identical individuals/variables
- Cohorts genotyped on different SNP platforms
- Need to predict relatedness for pairs never jointly observed (**→ use FA model**)
- Need a unified positive-definite GRM for downstream genomic prediction

**Minimum requirements:**

| Requirement | Value | Why |
|-------------|-------|-----|
| Studies (K) | ≥ 2 | Need multiple sources to combine |
| Connectivity | All variables connected | Pairs across components are never identified |
| Degrees of freedom | For each study's variable set, the total ν of the studies observing all of it ≥ its size | Existence of the estimate; a single study may have ν_k < p_k |
| FA model, k factors | Studies of ≥ 2k + 1 variables sharing ≥ k | Identifies never-observed pairs (sufficient; `identifiability_report()`) |

**✗ When NOT to use CovCombR:**
- You have a complete GRM from one study → use standard methods
- Individuals are completely disjoint across studies → cannot combine (no anchors)
- Single study with random missingness → use imputation methods
- You need sparse precision matrix estimation → use graphical lasso

## Two Model Types

CovCombR offers two approaches for combining matrices:

### 1. Factor-Analytic Model (Recommended for GRMs)

```r
# Σ = ΛΛ⊤ + Ψ  (k latent factors, diagonal unique variances)
fit <- fit_covcomb(S_list, nu, n_factors = 3)
```

**Advantages:**
- ✅ Estimates never-observed pairwise relationships via shared factor loadings, where the design identifies them
- ✅ Parsimonious: fewer parameters than free model
- ✅ Biologically interpretable (factors ≈ population structure axes)
- ✅ Regularized by construction (low-rank + diagonal)

**When to use:** Multi-platform GRM combination, breeding programs, any setting with unobserved pairs.

### 2. Free (Unconstrained) Model

```r
# Σ estimated freely (no structural constraint)
fit <- fit_covcomb(S_list, nu, n_factors = NULL)
```

**Advantages:**
- ✅ No assumption about covariance structure
- ✅ Appropriate when all pairs are observed in at least one study

**Limitation:** Pairs never jointly observed are not identified; they are returned as `NA` (or, with `unobserved = "maxdet"`, filled by the maximum-determinant completion, which assumes conditional independence).

## Main Function Reference

### fit_covcomb()

```r
fit <- fit_covcomb(
  S_list,                  # List of sample covariances / GRMs
  nu,                      # Degrees of freedom (n_markers - 1 for GRMs)
  n_factors = "auto",      # "auto" (default), integer k, or NULL/"free"
  scale_method = "none",   # "none" or "estimate"
  se_method = "plugin",    # "none", "plugin", "information", "bootstrap"
  control = list()         # Advanced options
)
```

### Key Parameters

**n_factors** — Model selection (NEW)
- `"auto"` (default): fits k = 1, 2, … plus the free model and selects the best by BIC
- Integer `k`: k-factor model Σ = ΛΛ⊤ + Ψ
- `NULL` or `"free"`: unconstrained (free) model

**S_list** — Named list of sample covariance matrices / GRMs
- Row/column names identify individuals (or variables)
- Can have different dimensions (partial overlap)

**nu** — Named vector of degrees of freedom
- For covariance matrices: sample size - 1
- For GRMs: there is no exact value. The number of markers overstates the information (linkage disequilibrium); estimates, standard errors and the BIC choice of k depend on ν, so report how results change over a plausible range.

**se_method** — Standard error computation

| Method | Speed | Use For | Caveat |
|--------|-------|---------|--------|
| `"none"` | Instant | Exploration only | No SEs computed |
| `"plugin"` (default) | Instant | Free and factor models | Upper bound with fixed scales (exact with complete data); can be too small with `scale_method = "estimate"` |
| `"information"` | Fast | Free model | Exact (expected information), scale factors included |
| `"bootstrap"` | Slow | Factor models: never-observed but identified pairs | Valid only under the fitted model |
| `"sem"` | — | Deprecated | Use `"information"` |

Every method returns `NA` for entries the design does not identify.

### Return Value

```r
# Common outputs
fit$Sigma_hat      # Combined covariance / GRM
fit$Sigma_se       # Standard errors (if requested)
fit$convergence    # Convergence diagnostics

# Factor model outputs
fit$Lambda_hat     # p × k factor loadings (varimax-rotated)
fit$Psi_hat        # Per-variable unique variances
fit$n_factors      # Number of factors used
fit$model          # "factor" or "free"

# Scale estimation
fit$alpha_hat      # Scale factors (if scale_method = "estimate")

coef(fit)          # Extract Sigma_hat
fitted(fit)        # Extract S_hat (equal to Sigma_hat)
fit$identifiability$status   # observed / identified / not established / not identified
```

## Complete Workflow: Two Cohorts with Partial Overlap

The variables of a GRM are individuals.

```r
library(CovCombR)

set.seed(2025)
p <- 12
ids <- paste0("ind", 1:p)

# True relationship matrix: two families (a two-factor structure)
true_GRM <- diag(p)
true_GRM[1:6, 1:6] <- 0.4
true_GRM[7:12, 7:12] <- 0.35
diag(true_GRM) <- 1
dimnames(true_GRM) <- list(ids, ids)

# Cohort 1: individuals 1-8; cohort 2: individuals 5-12 (4 shared).
# Pairs (1-4, 9-12) are never genotyped in the same cohort.
G1 <- rWishart(1, 1000, true_GRM[1:8, 1:8])[, , 1] / 1000
G2 <- rWishart(1, 1200, true_GRM[5:12, 5:12])[, , 1] / 1200
dimnames(G1) <- list(ids[1:8], ids[1:8])
dimnames(G2) <- list(ids[5:12], ids[5:12])
S_list <- list(Cohort1 = G1, Cohort2 = G2)
nu <- c(Cohort1 = 1000, Cohort2 = 1200)

# Cohorts of 8 >= 2k + 1 sharing 4 >= k: the cross pairs are identified for k = 1, 2, 3
identifiability_report(S_list, n_factors = "auto")$by_k

fit <- fit_covcomb(S_list, nu, n_factors = 2, se_method = "bootstrap",
                   control = list(bootstrap = list(B = 200, seed = 2025)))

fit$identifiability$status["ind1", "ind10"]          # "identified"
c(estimate = fit$Sigma_hat["ind1", "ind10"],
  se = fit$Sigma_se["ind1", "ind10"],
  truth = true_GRM["ind1", "ind10"])
```

The estimate for `ind1`–`ind10` comes from the two-factor model, and its bootstrap SE assumes that model
and the stated ν.

### GRM inputs: limits

- **Centring.** Centre and scale all cohorts' genotypes with a common reference (the same allele
  frequencies). GRMs centred within each cohort do not follow this model.
- **Degrees of freedom.** The marker count is not the precision of a GRM; see `nu` above.
- **Which Σ.** State whether the combined matrix is meant as the relationship matrix of these individuals
  under the common reference, and that never-observed entries rest on the factor model.

## Documentation

Comprehensive vignettes cover all aspects:

```r
# Getting started
vignette("CovCombR-vignette")                # Quick introduction
vignette("iris-example")                     # Beginner-friendly example

# Factor-analytic GRM combination
vignette("combining-grms-factor-model")      # ★ FA models for GRMs with unobserved pairs

# Choosing methods
vignette("standard-errors")                  # SE method selection guide
vignette("study-design-guide")               # Design recommendations

# Methods and power
vignette("statistical-methods")              # Mathematical foundations
vignette("power-analysis-3x3")               # Simulation: bias, coverage and power

# Reference
?fit_covcomb                                 # Complete function documentation
```

## Common Workflows

### Factor-Analytic GRM Combination (Primary Use Case)
```r
# Combine partial GRMs with a k-factor model
fit <- fit_covcomb(S_list, nu, n_factors = 3, se_method = "plugin")
GRM_combined <- coef(fit)
Lambda <- fit$Lambda_hat  # Inspect population structure
```

### Exploratory Analysis
```r
# Quick fit without SEs
fit <- fit_covcomb(S_list, nu, se_method = "none")
print(fit)
```

### Publication-Quality Inference
```r
# Free model, exact SEs
fit <- fit_covcomb(S_list, nu, n_factors = NULL, se_method = "information")

# Factor model: bootstrap SEs, valid under the fitted model
fit <- fit_covcomb(S_list, nu, n_factors = 3, se_method = "bootstrap",
                  control = list(bootstrap = list(B = 200)))
```

### Heterogeneous Scales (e.g., Multi-Platform GRMs)
```r
# Estimate scale factors when platforms differ in scale
fit <- fit_covcomb(S_list, nu, n_factors = 3, scale_method = "estimate")
print(fit$alpha_hat)  # Relative scales per platform (identified only for connected cohorts)
```

## Statistical Background

### Free Model

Given K studies observing overlapping variable subsets:

$$\nu_k \mathbf{S}_k \sim \text{Wishart}(\nu_k, \alpha_k \boldsymbol{\Sigma}_{\mathcal{O}_k})$$

The EM algorithm iterates between:
- **E-step**: Compute conditional expectations of missing blocks
- **M-step**: Update covariance (and optionally scale factors)

### Factor-Analytic Model

The FA model constrains the covariance as:

$$\boldsymbol{\Sigma} = \boldsymbol{\Lambda}\boldsymbol{\Lambda}^\top + \boldsymbol{\Psi}$$

where:
- **Λ** (p × k) = factor loadings (population structure axes)
- **Ψ** (diagonal) = individual-specific unique variances
- **k** = number of latent factors (population subgroups)

The M-step uses **Rubin & Thayer (1982)** inner iterations to update Λ and Ψ, followed by varimax rotation for interpretability. This low-rank structure enables:
1. **Estimates for never-observed pairs** via the inner product Λ[i,·] · Λ[j,·], where the design identifies them
2. **Regularization** through the rank-k + diagonal constraint
3. **Biological interpretability** of factors as population structure axes

See `vignette("statistical-methods")` and `vignette("combining-grms-factor-model")` for complete mathematical details.

## Performance

**Computational complexity:** O(K × p³) per iteration

**Convergence:** EM converges linearly; sparse designs and factor models with `scale_method = "estimate"` can need thousands of iterations. Check `fit$convergence` (the fit warns when `max_iter` is reached).

**For large GRMs (p > 100):**
- Use factor model (`n_factors = k`) — fewer parameters, faster convergence
- Start with `se_method = "none"` to assess convergence
- Set `n_factors` manually rather than `"auto"`

## Troubleshooting

**Convergence issues?**
- Increase `max_iter` or relax `tol`
- Try `init_sigma = "identity"`
- Use `init_sigma = "avg_padded"` for a data-based start

**Non-positive definite estimates?**
- Check overlap: are all individuals connected through shared individuals?
- Increase ridge regularization
- Use `scale_method = "estimate"` if heterogeneous scaling
- Try factor model — it's regularized by construction

**Factor model: how many factors?**
- Start with k = number of known population subgroups
- Compare 2–3 values by BIC, for each check `identifiability_report(S_list, n_factors = k)`
- The choice depends on ν; check it over a plausible range
- Use `n_factors = "auto"` for small problems only

See `vignette("study-design-guide")` for comprehensive diagnostics.

## Contributing

Contributions are welcome! Please submit issues or pull requests at:
https://github.com/dakdemir-nmdp/CovCombR

## License

MIT License. See [LICENSE](LICENSE) for details.

## Citation

If you use CovCombR in your research, please cite:

```
Akdemir, D. (2025). CovCombR: Combining Incomplete Covariance Matrices
with Factor-Analytic EM. R package version 1.8.0.
https://github.com/dakdemir-nmdp/CovCombR
```

## References

- Rubin, D. B. & Thayer, D. T. (1982). EM algorithms for ML factor analysis. *Psychometrika*, 47(1), 69–76.
- VanRaden, P. M. (2008). Efficient methods to compute genomic predictions. *Journal of Dairy Science*, 91(11), 4414–4423.
- Perez, P. & de los Campos, G. (2014). Genome-wide regression and prediction with the BGLR statistical package. *Genetics*, 198(2), 483–495.

## Contact

- **Author:** Deniz Akdemir
- **Email:** dakdemir@nmdp.org
- **GitHub:** https://github.com/dakdemir-nmdp/CovCombR
- **Issues:** https://github.com/dakdemir-nmdp/CovCombR/issues

---

**Quick Links:**
- [Installation](#installation)
- [Quick Start](#quick-start-combining-grms-with-a-factor-model)
- [Factor-Analytic vs. Free Models](#two-model-types)
- [Documentation](#documentation)
- [Vignettes](https://dakdemir-nmdp.github.io/CovCombR/)
