## =============================================================================
## 03_run_transport.R
## Driver: simulate data (or load real data), estimate the LGBT-standardized
## CVD disparity in the source survey, transport it to the US population
## using NHANES 2021-2023 sampling weights, pooled and by survey year.
## =============================================================================
source("00_get_target_data.R")
source("01_simulate_data.R")
source("02_transport_functions.R")

## ---- A. data -----------------------------------------------------------------
## target_source: "nhis"       NHIS Sample Adult 2021-2023, downloaded from CDC
##                             (default; sexual orientation asked of all adults 18+)
##                "nhanes2015" NHANES 2015-2016, the last cycle with a sexual-
##                             identity item (ages 18-59 only)
##                "sim"        simulated NHANES-like target with known truth
## NHANES 2021-2023 sexual identity is restricted (RDC only), see 00_get_target_data.R.
target_source <- if (length(a <- commandArgs(TRUE))) a[1] else "nhis"

sim       <- simulate_transport_data(seed = 2026)
source_df <- sim$source                  # repeated cross-sections 2021-2023 with cvd
                                         # (replace with the real source survey)
target_df <- switch(target_source,
  sim        = sim$target,
  nhis       = get_nhis_target(2021:2023),
  nhanes2015 = get_nhanes_2015_target(),
  stop("unknown target_source"))
if (target_source == "nhanes2015") {     # orientation item asked at ages 18-59
  source_df <- source_df[source_df$age <= 59, ]
}

## ---- B. estimates ------------------------------------------------------------
B <- 200                      # bootstrap replicates (matching option is slow: ~1 s each)
res_allow <- run_pooled_and_by_year(source_df, target_df, B = B, standard = "allow")
res_allow$standard <- "allowability weights"

res_match <- run_pooled_and_by_year(source_df, target_df, B = B, standard = "match")
res_match$standard <- "matching"

res <- rbind(res_allow, res_match)

## attach the simulation truth (only meaningful for the simulated target)
truth <- data.frame(analysis = names(sim$truth_target),
                    truth_target = sim$truth_target,
                    truth_source = sim$truth_source)
res <- merge(res, truth, by = "analysis", sort = FALSE)
res$truth <- ifelse(res$estimator == "source_std", res$truth_source,
             ifelse(res$estimator %in% c("gcomp", "iow", "dr") & target_source == "sim",
                    res$truth_target, NA))
est_order <- c("crude", "source_std", "gcomp", "iow", "dr")
res <- res[order(res$standard, res$analysis != "pooled", res$analysis,
                 match(res$estimator, est_order)), ]
res <- res[, c("standard", "analysis", "estimator", "estimate", "se", "lcl", "ucl", "truth")]

num <- c("estimate", "se", "lcl", "ucl", "truth")
res[num] <- lapply(res[num], function(x) round(100 * x, 3))   # percentage points
print(res, row.names = FALSE)

dir.create("output", showWarnings = FALSE)
write.csv(res, sprintf("output/transported_disparity_%s.csv", target_source), row.names = FALSE)
