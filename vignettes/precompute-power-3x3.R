# Precompute the simulation for power-analysis-3x3.Rmd.
# Run from the vignettes/ folder with the package installed:  Rscript precompute-power-3x3.R
# Uses the helper functions defined in the vignette itself (chunks before "Precomputed Results").
suppressPackageStartupMessages({ library(CovCombR); library(tidyverse); library(parallel) })
rmd <- readLines("power-analysis-3x3.Rmd")
rmd <- rmd[seq_len(grep("^## Precomputed Results", rmd) - 1L)]
tmp <- tempfile(fileext = ".Rmd"); writeLines(rmd, tmp)
code <- knitr::purl(tmp, output = tempfile(fileext = ".R"), quiet = TRUE)
source(code, local = TRUE)

# Estimates, exact (information) and plug-in SEs: M = 200 per scenario (no bootstrap).
# Bootstrap SEs: the first M_boot = 50 replicates of each scenario, B = 50 (same seeds, so the
# same data sets). The bootstrap is costly at small nu, where some replicates need thousands of
# EM iterations.
M <- 200; M_boot <- 50; B <- 50
cores <- max(1L, min(8L, parallel::detectCores() - 1L))
run <- function(i, se, MM) {
  sc <- design[i, ]
  simulate_one_scenario(true_Sigma = true_Sigma, nu_per_study = sc$nu, se_method = se,
                        target_pair = sc$target_pair[[1]], M = MM, B = B, seed = 2025 + i * 100000L) %>%
    mutate(pair_label = sc$pair_label, sigma_true_design = sc$sigma_true)
}
t0 <- Sys.time()
results      <- bind_rows(mclapply(seq_len(nrow(design)), run, se = "plugin",    MM = M,      mc.cores = cores))
results_boot <- bind_rows(mclapply(seq_len(nrow(design)), run, se = "bootstrap", MM = M_boot, mc.cores = cores))
Sigma_null <- diag(5); dimnames(Sigma_null) <- list(paste0("V", 1:5), paste0("V", 1:5))
null_results <- simulate_one_scenario(Sigma_null, nu_per_study = 80, se_method = "plugin",
                                      target_pair = c("V1", "V4"), M = M, B = B, seed = 9999)
null_boot    <- simulate_one_scenario(Sigma_null, nu_per_study = 80, se_method = "bootstrap",
                                      target_pair = c("V1", "V4"), M = M_boot, B = B, seed = 9999)
saveRDS(list(results = results, results_boot = results_boot,
             null_results = null_results, null_boot = null_boot,
             info = list(package_version = as.character(packageVersion("CovCombR")),
                         date = as.character(Sys.Date()), M = M, M_boot = M_boot, B = B,
                         minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))),
        "power-analysis-3x3-results.rds")
cat("done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
