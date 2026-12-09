# Precompute the fits for combining-grms-factor-model.Rmd.
# Run from the vignettes/ folder with the package installed:  Rscript precompute-grm.R
# Uses the data and design chunks of the vignette itself (before "Which pairs can a factor model determine?").
suppressPackageStartupMessages({ library(CovCombR); library(BGLR); library(parallel) })
rmd <- readLines("combining-grms-factor-model.Rmd")
rmd <- rmd[seq_len(grep("^## Which pairs can a factor model determine", rmd) - 1L)]
tmp <- tempfile(fileext = ".Rmd"); writeLines(rmd, tmp)
source(knitr::purl(tmp, output = tempfile(fileext = ".R"), quiet = TRUE), local = TRUE)

ctrl <- list(max_iter = 5000, n_check_starts = 0L)
specs <- list(k2 = 2L, k3 = 3L, k5 = 5L, free = NULL)
t0 <- Sys.time()
fits <- mclapply(specs, function(k) fit_covcomb(S_list, nu_vec, n_factors = k, se_method = "none",
                                                control = ctrl),
                 mc.cores = length(specs))
saveRDS(list(fits = fits,
             info = list(package_version = as.character(packageVersion("CovCombR")),
                         date = as.character(Sys.Date()), control = ctrl,
                         minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1))),
        "combining-grms-results.rds")
cat("done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
