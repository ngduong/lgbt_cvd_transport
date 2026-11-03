## =============================================================================
## 01_simulate_data.R
## Synthetic data for transporting an LGBT vs heterosexual incident-CVD
## disparity from a repeated cross-sectional survey (2021-2023) to the US
## adult population represented by an NHANES-like survey with sampling weights.
##
## Data-generating structure
##   1. A finite US adult "population" (N_pop rows) with age, sex,
##      race/ethnicity, sexual orientation (lgbt = 1/0).
##   2. Source survey: three independent cross-sections (2021, 2022, 2023),
##      drawn from the population with selection that over-represents LGBT
##      adults, younger adults and NH White adults (so the source covariate
##      distribution differs from the US population).  Incident CVD (0/1) is
##      generated from a common outcome model that includes LGBT-by-age and
##      LGBT-by-race effect modification, so the standardized disparity in the
##      source LGBT population differs from the one in the US LGBT population.
##   3. Target survey (NHANES-like): one sample drawn with unequal selection
##      probabilities (over-sampling of NH Black, Hispanic, Other and 60+),
##      with sampling weight = 1 / inclusion probability.  No outcome.
##   4. The TRUE target estimand is computed on the population, so the
##      estimators in 02_transport_functions.R can be checked against it.
##
## Variables (all three data sets share the same names)
##   age   : years (18-85)
##   sex   : factor "Male"/"Female"
##   race  : factor "NH White","NH Black","Hispanic","Other"
##   lgbt  : 1 = LGBT, 0 = heterosexual
##   year  : survey year (source only)
##   cvd   : incident CVD in past year, 0/1 (source only)
##   wt    : sampling weight (target only)
## =============================================================================

simulate_transport_data <- function(N_pop        = 2e6,
                                    n_source_yr  = 10000,     # per year
                                    n_target     = 8000,
                                    years        = 2021:2023,
                                    seed         = 2026) {
  set.seed(seed)

  ## ---- 1. finite US adult population ---------------------------------------
  age  <- pmin(pmax(round(rnorm(N_pop, 47, 17)), 18), 85)
  sex  <- factor(ifelse(rbinom(N_pop, 1, 0.51) == 1, "Female", "Male"),
                 levels = c("Male", "Female"))
  race <- factor(sample(c("NH White", "NH Black", "Hispanic", "Other"), N_pop,
                        replace = TRUE, prob = c(0.60, 0.12, 0.18, 0.10)),
                 levels = c("NH White", "NH Black", "Hispanic", "Other"))
  ## LGBT identification is more common at younger ages (~8% overall)
  p_lgbt <- plogis(-2.3 - 0.045 * (age - 45) + 0.20 * (sex == "Female") +
                     0.15 * (race == "Other"))
  lgbt <- rbinom(N_pop, 1, p_lgbt)

  pop <- data.frame(id = seq_len(N_pop), age, sex, race, lgbt)

  ## ---- 2. outcome model (shared by source and population -> transportable) --
  ## logit P(incident CVD = 1 | age, sex, race, lgbt, year)
  ## Effect modification: LGBT excess risk grows with age and is larger among
  ## NH Black adults, so the disparity depends on the standard population.
  cvd_logit <- function(d, year) {
    with(d,
         -4.0 + 0.070 * (age - 45) - 0.35 * (sex == "Female") +
           0.35 * (race == "NH Black") + 0.10 * (race == "Hispanic") -
           0.10 * (race == "Other") +
           lgbt * (0.45 + 0.012 * (age - 45) + 0.30 * (race == "NH Black")) +
           0.04 * (year - 2021))
  }
  risk <- function(d, year, g) { d$lgbt <- g; plogis(cvd_logit(d, year)) }

  ## ---- 3. source survey: repeated cross-sections -----------------------------
  ## selection favours LGBT (~x2.5 odds), younger and NH White adults
  s_src <- exp(0.9 * lgbt - 0.020 * (age - 45) -
                 0.30 * (race %in% c("Hispanic", "Other")))
  source <- do.call(rbind, lapply(years, function(yr) {
    idx <- sample.int(N_pop, n_source_yr, replace = FALSE, prob = s_src)
    d <- pop[idx, ]
    d$year <- yr
    d$cvd  <- rbinom(nrow(d), 1, plogis(cvd_logit(d, yr)))
    d
  }))
  rownames(source) <- NULL

  ## ---- 4. NHANES-like target survey with sampling weights -------------------
  ## over-sample NH Black / Hispanic / Other and adults 60+
  s_tgt <- exp(0.8 * (race != "NH White") + 0.4 * (age >= 60))
  pi_tgt <- n_target * s_tgt / sum(s_tgt)        # approx. inclusion prob.
  idx    <- sample.int(N_pop, n_target, replace = FALSE, prob = s_tgt)
  target <- pop[idx, ]
  target$wt <- 1 / pi_tgt[idx]                   # sums to ~ N_pop
  ## pseudo design variables, only so the code mirrors real NHANES files
  target$strata <- sample(1:30, n_target, replace = TRUE)
  target$psu    <- sample(1:2,  n_target, replace = TRUE)
  rownames(target) <- NULL

  ## ---- 5. true target estimands -------------------------------------------
  ## LGBT-standardized disparity in the US LGBT population:
  ##   psi_T(year) = E_T[ m1(X) - m0(X) | lgbt = 1 ]
  pop_l <- pop[pop$lgbt == 1, ]
  truth_year <- sapply(years, function(yr)
    mean(risk(pop_l, yr, 1) - risk(pop_l, yr, 0)))
  names(truth_year) <- years
  ## the pooled analysis treats the three years as one prevalence: with equal
  ## samples per year this corresponds to the equal-weight average over years
  truth <- c(pooled = mean(truth_year), truth_year)

  ## for reference: same quantity in the SOURCE LGBT population (not transported)
  src_l <- source[source$lgbt == 1, ]
  truth_source <- c(pooled = mean(sapply(years, function(yr)
    mean(risk(src_l, yr, 1) - risk(src_l, yr, 0)))),
    sapply(years, function(yr) {
      d <- src_l[src_l$year == yr, ]; mean(risk(d, yr, 1) - risk(d, yr, 0)) }))
  names(truth_source)[-1] <- years

  list(source = source, target = target,
       truth_target = truth, truth_source = truth_source)
}

if (sys.nframe() == 0L) {           # run only when sourced as a script
  sim <- simulate_transport_data()
  dir.create("data", showWarnings = FALSE)
  saveRDS(sim, "data/sim_data.rds")
  cat("Source survey:", nrow(sim$source), "rows;",
      "LGBT:", sum(sim$source$lgbt), "; CVD events:", sum(sim$source$cvd), "\n")
  cat("Target (NHANES-like):", nrow(sim$target), "rows; weighted N =",
      format(sum(sim$target$wt), big.mark = ","), "\n")
  cat("True target disparity (risk difference):\n"); print(round(sim$truth_target, 4))
  cat("Same disparity standardized to the SOURCE LGBT population:\n")
  print(round(sim$truth_source, 4))
}
