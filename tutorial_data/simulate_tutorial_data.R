# Simulates the two data sets used in tutorial_transport_disparity.Rmd:
#   tutorial_data/source.csv   source survey (has the outcome, no sampling weights)
#   tutorial_data/target.csv   NHIS-like target survey (sampling weights, no outcome)
# and prints the true disparities in the simulated population.
#
# Run from the project root:  Rscript tutorial_data/simulate_tutorial_data.R

set.seed(2)

# ---- The US adult population ------------------------------------------------
N <- 1000000                                  # finite population size

age  <- pmin(pmax(round(rnorm(N, 47, 17)), 18), 85)
sex  <- factor(ifelse(rbinom(N, 1, 0.51) == 1, "Female", "Male"),
               levels = c("Male", "Female"))
race <- factor(sample(c("NH White", "NH Black", "Hispanic", "Other"), N,
                      replace = TRUE, prob = c(0.60, 0.12, 0.18, 0.10)),
               levels = c("NH White", "NH Black", "Hispanic", "Other"))

# sexual-minority identification is more common at younger ages (~8% overall)
logit_lgbt <- -2.3 - 0.045 * (age - 45) + 0.20 * (sex == "Female") +
              0.15 * (race == "Other")
lgbt <- rbinom(N, 1, plogis(logit_lgbt))

# socioeconomic position: college degree and low income.
# Sexual-minority adults have more low income at the same age, sex and race.
minority <- race %in% c("NH Black", "Hispanic")
college <- rbinom(N, 1, plogis(-0.5 - 0.6 * minority - 0.01 * (age - 45) + 0.1 * lgbt))
lowinc  <- rbinom(N, 1, plogis(-1.0 - 1.2 * college + 0.6 * minority -
                                 0.01 * (age - 45) + 0.8 * lgbt))

pop <- data.frame(age, sex, race, lgbt, college, lowinc)

# ---- The outcome mechanism --------------------------------------------------
# Incident CVD within one year. The same mechanism applies to everyone, so the
# outcome regression given group, allowable covariates and SES is transportable.
# The sexual-minority excess risk grows with age and is larger among NH Black adults.
cvd_logit <- function(d) {
  with(d, -3.3 + 0.070 * (age - 45) - 0.35 * (sex == "Female") +
          0.35 * (race == "NH Black") + 0.10 * (race == "Hispanic") -
          0.10 * (race == "Other") + 0.80 * lowinc - 0.60 * college +
          lgbt * (0.30 + 0.012 * (age - 45) + 0.30 * (race == "NH Black")))
}

# ---- The source survey ------------------------------------------------------
# Over-recruits sexual-minority adults, younger adults, NH White adults and the
# better-off, more so among sexual-minority respondents. Poisson sampling.
n_source <- 100000
score_source <- exp(0.9 * pop$lgbt - 0.02 * (pop$age - 45) -
                    0.3 * (pop$race %in% c("Hispanic", "Other")) +
                    1.0 * pop$college - 0.8 * pop$lowinc +
                    0.8 * pop$lgbt * pop$college - 0.6 * pop$lgbt * pop$lowinc)
prob_source <- pmin(1, n_source * score_source / sum(score_source))  # inclusion probability
in_source   <- rbinom(N, 1, prob_source) == 1
source_survey <- pop[in_source, ]
source_survey$cvd <- rbinom(nrow(source_survey), 1, plogis(cvd_logit(source_survey)))

# ---- The target survey (NHIS-like) ------------------------------------------
# Over-samples minority and older adults. The sampling weight is the inverse of
# the inclusion probability, so the weights sum to about the population size.
n_target <- 20000
score_target <- exp(0.8 * (pop$race != "NH White") + 0.4 * (pop$age >= 60))
prob_target <- pmin(1, n_target * score_target / sum(score_target))  # inclusion probability
in_target   <- rbinom(N, 1, prob_target) == 1
target_survey <- pop[in_target, ]
target_survey$wt <- 1 / prob_target[in_target]

# ---- The truth in the simulated population ----------------------------------
# psi_T: sexual-minority mean risk minus heterosexual risk standardized to the
# sexual-minority distribution of age, sex and race (heterosexual adults keep
# their own SES). The exact population odds of being a sexual minority given X
# play the role of the allowability weight.
risk <- plogis(cvd_logit(pop))
is_lgbt <- pop$lgbt == 1
odds_lgbt_given_x <- exp(logit_lgbt)          # P(G=1|x)/P(G=0|x), known here

truth_lgbt <- mean(risk[is_lgbt])
truth_het_standardized <- sum(odds_lgbt_given_x[!is_lgbt] * risk[!is_lgbt]) /
                          sum(odds_lgbt_given_x[!is_lgbt])
truth_psi_T <- truth_lgbt - truth_het_standardized

# SES-equalized version: heterosexual adults also get the sexual-minority SES
# distribution (set G = 0 for sexual-minority adults).
pop_lgbt_as_het <- pop[is_lgbt, ]; pop_lgbt_as_het$lgbt <- 0
truth_psi_T_eq <- truth_lgbt - mean(plogis(cvd_logit(pop_lgbt_as_het)))

# ---- Write the two data sets ------------------------------------------------
write.csv(source_survey, "tutorial_data/source.csv", row.names = FALSE)
write.csv(target_survey, "tutorial_data/target.csv", row.names = FALSE)

cat("source rows:", nrow(source_survey), "\n")
cat("target rows:", nrow(target_survey), " sum of weights:", sum(target_survey$wt), "\n")
cat("truth_psi_T    =", format(truth_psi_T, digits = 10), "\n")
cat("truth_psi_T_eq =", format(truth_psi_T_eq, digits = 10), "\n")
