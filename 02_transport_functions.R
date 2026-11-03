## =============================================================================
## 02_transport_functions.R
## Estimate an LGBT vs heterosexual disparity standardized to the LGBT
## covariate distribution (outcome-allowability weights or matching), then
## transport it to the US population (NHANES with sampling weights) by
## g-computation, inverse-odds weighting (IOW) or a doubly robust estimator.
##
## Notation
##   S = 1 source survey (has outcome), S = 0 target survey (NHANES, no outcome)
##   G = lgbt (1/0), X = age, sex, race/ethnicity, Y = incident CVD
##   m_g(x) = E[Y | G = g, X = x, S = 1]
##
## Estimands
##   Source LGBT-standardized disparity
##       psi_S = sum_x [m_1(x) - m_0(x)] P_S(x | G = 1)
##   Target (US) LGBT-standardized disparity        <- transported quantity
##       psi_T = sum_x [m_1(x) - m_0(x)] P_T(x | G = 1)
##   P_T(x | G = 1) is estimated from NHANES LGBT respondents using the
##   NHANES sampling weights (Ackerman, Siddique, Stuart et al.).
##
## Identification assumptions: conditional exchangeability of the group
## contrast across S given X (m_g(x) same in source and target), positivity
## (every target LGBT covariate pattern appears in both source groups), and
## consistent measurement of X, G across the two surveys.
## =============================================================================

## ---- helpers ----------------------------------------------------------------
wmean <- function(y, w) sum(w * y) / sum(w)

## default model formulas (right-hand sides); edit to taste
rhs_x <- "age + I(age^2) + sex + race"

## ---- 1. Outcome-allowability weights (within the source survey) --------------
## Model P(G = 1 | X, S = 1). Heterosexuals get odds weights p/(1-p) so their
## weighted X distribution matches the LGBT group; LGBT weight = 1 (ATT-type).
## (Jackson 2021: age, sex, race are treated as "allowable" covariates whose
##  distributional differences are removed from the disparity.)
allowability_weights <- function(src, rhs = rhs_x, trim = NULL) {
  fit <- glm(as.formula(paste("lgbt ~", rhs)), family = binomial, data = src)
  p   <- fitted(fit)
  a   <- ifelse(src$lgbt == 1, 1, p / (1 - p))
  if (!is.null(trim)) a <- pmin(a, quantile(a[src$lgbt == 0], trim))
  a
}

## Standardized (source-LGBT) disparity with allowability weights
standardized_disparity <- function(src, a) {
  mu1 <- wmean(src$cvd[src$lgbt == 1], a[src$lgbt == 1])
  mu0 <- wmean(src$cvd[src$lgbt == 0], a[src$lgbt == 0])
  c(mu_lgbt = mu1, mu_het_std = mu0, disparity = mu1 - mu0)
}

## Alternative: matching heterosexuals to the LGBT age-sex-race distribution
## (1:k nearest-neighbour on age within exact sex x race strata, ATT).
## Returns matching weights usable exactly like allowability weights.
matching_weights <- function(src, ratio = 2, caliper = 0.1) {
  if (!requireNamespace("MatchIt", quietly = TRUE))
    stop("install.packages('MatchIt') for the matching option")
  m <- MatchIt::matchit(lgbt ~ age, data = src, method = "nearest",
                        exact = ~ sex + race, ratio = ratio, caliper = caliper,
                        estimand = "ATT", replace = TRUE)
  m$weights                     # 1 for matched LGBT, k-weights for controls
}

## ---- 2. Transport (inverse-odds) weights ------------------------------------
## Stack source LGBT (S = 1, weight 1) with NHANES LGBT (S = 0, sampling
## weight).  Fit P(S = 1 | X) with the survey weights in the likelihood
## (Ackerman et al. 2021) and take t(x) = (1 - p) / p for source rows.
## t(x) is proportional to P_T(x | G = 1) / P_S(x | G = 1).
## Survey weights are rescaled to sum to the source LGBT n so that p is not
## pushed to the boundary; the rescaling cancels after normalization.
transport_weights <- function(src, tgt, rhs = rhs_x) {
  s_l <- src[src$lgbt == 1, c("age", "sex", "race")]; s_l$S <- 1; s_l$w <- 1
  t_l <- tgt[tgt$lgbt == 1, c("age", "sex", "race")]; t_l$S <- 0
  t_l$w <- tgt$wt[tgt$lgbt == 1] * nrow(s_l) / sum(tgt$wt[tgt$lgbt == 1])
  stk <- rbind(s_l, t_l)
  fit <- glm(as.formula(paste("S ~", rhs)), family = quasibinomial,
             data = stk, weights = w)
  p <- predict(fit, newdata = src, type = "response")
  (1 - p) / p
}

## ---- 3. Transported disparity: g-computation, IOW, DR ------------------------
## a   : allowability (or matching) weights, length nrow(src)
## t   : transport weights, length nrow(src)
## Both groups receive a_i * t_i, i.e. heterosexuals are first re-weighted to
## the source LGBT X-distribution, then everyone is re-weighted from the source
## LGBT to the US LGBT X-distribution:
##   G = 1:  t(x)        ~ P_T(x|1) / P_S(x|1)
##   G = 0:  a(x) t(x)   ~ P_T(x|1) / P_S(x|0)
transport_disparity <- function(src, tgt, a = NULL, t = NULL,
                                rhs_out = paste0("lgbt * (", rhs_x, ")"),
                                methods = c("gcomp", "iow", "dr")) {
  if (is.null(a)) a <- allowability_weights(src)
  if (is.null(t)) t <- transport_weights(src, tgt)
  tl  <- tgt[tgt$lgbt == 1, ]                       # standard population
  res <- c()

  ## outcome model fitted in the source, predictions for target LGBT rows
  if (any(c("gcomp", "dr") %in% methods)) {
    om  <- glm(as.formula(paste("cvd ~", rhs_out)), family = binomial, data = src)
    m1t <- predict(om, newdata = transform(tl, lgbt = 1), type = "response")
    m0t <- predict(om, newdata = transform(tl, lgbt = 0), type = "response")
    m_s <- predict(om, newdata = src, type = "response")   # own-group fitted
    gc1 <- wmean(m1t, tl$wt); gc0 <- wmean(m0t, tl$wt)
  }
  if ("gcomp" %in% methods) res["gcomp"] <- gc1 - gc0

  ## IOW: Hajek-normalized weighted means in the source
  w  <- a * t
  i1 <- src$lgbt == 1; i0 <- src$lgbt == 0
  if ("iow" %in% methods)
    res["iow"] <- wmean(src$cvd[i1], w[i1]) - wmean(src$cvd[i0], w[i0])

  ## DR: outcome-model mean in target + IOW-weighted residual correction
  if ("dr" %in% methods) {
    dr1 <- gc1 + wmean(src$cvd[i1] - m_s[i1], w[i1])
    dr0 <- gc0 + wmean(src$cvd[i0] - m_s[i0], w[i0])
    res["dr"] <- dr1 - dr0
  }
  res
}

## ---- 4. One call that returns everything for a given source data set --------
## standard = "allow" (allowability weights) or "match" (MatchIt weights)
estimate_all <- function(src, tgt, standard = c("allow", "match"), ...) {
  standard <- match.arg(standard)
  a <- if (standard == "allow") allowability_weights(src) else matching_weights(src)
  t <- transport_weights(src, tgt)
  c(crude     = mean(src$cvd[src$lgbt == 1]) - mean(src$cvd[src$lgbt == 0]),
    source_std = unname(standardized_disparity(src, a)["disparity"]),
    transport_disparity(src, tgt, a = a, t = t, ...))
}

## ---- 5. Bootstrap CIs --------------------------------------------------------
## Resample the source within lgbt x year strata and the target rows (with
## their weights).  With real NHANES, replace the target resampling by the
## survey design (e.g. survey::as.svrepdesign bootstrap replicate weights, or
## resample PSUs within strata) to respect the complex design.
boot_estimates <- function(src, tgt, B = 200, seed = 1, ...) {
  set.seed(seed)
  est <- estimate_all(src, tgt, ...)
  strat <- interaction(src$lgbt, src$year, drop = TRUE)
  idx_by <- split(seq_len(nrow(src)), strat)
  bs <- sapply(seq_len(B), function(b) {
    si <- unlist(lapply(idx_by, function(ii) sample(ii, length(ii), TRUE)))
    ti <- sample.int(nrow(tgt), nrow(tgt), TRUE)
    estimate_all(src[si, ], tgt[ti, ], ...)
  })
  data.frame(estimator = names(est), estimate = est,
             se = apply(bs, 1, sd),
             lcl = apply(bs, 1, quantile, 0.025),
             ucl = apply(bs, 1, quantile, 0.975), row.names = NULL)
}

## ---- 6. Pooled (three years as one prevalence) and year-specific ------------
## If the target has a `year` column (e.g. stacked NHIS 2021-2023) and
## match_target_year = TRUE, each year-specific analysis uses that year's
## target; otherwise the whole target is used for every year.
run_pooled_and_by_year <- function(src, tgt, B = 200, match_target_year = TRUE, ...) {
  out <- list(pooled = boot_estimates(src, tgt, B = B, ...))
  for (yr in sort(unique(src$year))) {
    tg <- if (match_target_year && "year" %in% names(tgt) && yr %in% tgt$year)
      tgt[tgt$year == yr, ] else tgt
    out[[as.character(yr)]] <- boot_estimates(src[src$year == yr, ], tg, B = B, ...)
  }
  res <- do.call(rbind, Map(function(d, nm) cbind(analysis = nm, d), out, names(out)))
  rownames(res) <- NULL
  res
}
