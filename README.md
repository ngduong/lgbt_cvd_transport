# Transporting an LGBT vs heterosexual CVD disparity to the US population

Simulation and analysis code for estimating an LGBT vs heterosexual incident-CVD
disparity in a repeated cross-sectional survey (2021-2023), standardizing it to the
LGBT age-sex-race/ethnicity distribution, and transporting that standardized disparity
to the US adult population using NHANES 2021-2023 covariates and sampling weights.

## Files

| File | Purpose |
|---|---|
| `00_get_target_data.R` | Downloads NHIS 2021-2023 Sample Adult files (or NHANES 2015-2016) from CDC and builds the target data set with harmonized age, sex, race/ethnicity, sexual orientation, weights and design variables. |
| `01_simulate_data.R` | Simulates a finite US population, three source cross-sections with incident CVD, and an NHANES-like target sample with sampling weights. Also returns the true target and source estimands. |
| `02_transport_functions.R` | Estimators: allowability weights, matching weights, transport (inverse-odds) weights, g-computation / IOW / doubly robust transported disparity, bootstrap, pooled and year-specific wrapper. |
| `03_run_transport.R` | Driver. Runs everything on the simulated data and writes `output/transported_disparity.csv`. Contains a commented template for loading real NHANES files. |

Run with `Rscript 03_run_transport.R` from the repository root. Base R plus `haven` for the
NHANES option and `MatchIt` for the matching option.

## Estimands

Let G = LGBT indicator, X = (age, sex, race/ethnicity), Y = incident CVD, S = 1 for the
source survey and S = 0 for NHANES, and m_g(x) = E[Y | G = g, X = x, S = 1].

* Source LGBT-standardized disparity: sum over x of [m_1(x) - m_0(x)] P_S(x | G = 1).
  This is the "outcome-allowability" disparity in which differences in the allowable
  covariates X are removed by re-weighting heterosexuals to the LGBT distribution.
* Transported (US) disparity: sum over x of [m_1(x) - m_0(x)] P_T(x | G = 1), where
  P_T(x | G = 1) is the covariate distribution of LGBT adults in the US, estimated from
  NHANES LGBT respondents with their sampling weights.

Assumptions: the conditional group contrast is the same in both populations given X,
positivity (every US LGBT covariate pattern is represented in both source groups), and
comparable measurement of X and sexual orientation in the two surveys.

## Estimators

1. **Allowability weights.** Fit P(G = 1 | X) in the source. LGBT weight 1, heterosexual
   weight p/(1 - p). Matching (MatchIt, nearest neighbour on age within exact sex by
   race strata, ATT) is offered as an alternative that gives weights of the same form.
2. **Transport weights.** Stack source LGBT rows (S = 1, weight 1) with NHANES LGBT rows
   (S = 0, sampling weight). Fit a weighted logistic model for S and take
   t(x) = (1 - p)/p for source rows. Including the sampling weights in this model is the
   step recommended by Ackerman, Siddique, Stuart et al. (Stat Med 2021).
3. **Transported disparity.**
   * g-computation: fit Y ~ G * X in the source, predict m_1 and m_0 for NHANES LGBT
     rows, average with sampling weights.
   * IOW: weight source LGBT rows by t(x) and heterosexual rows by a(x) t(x), then take
     the difference of Hajek-normalized weighted means.
   * DR: g-computation mean plus the IOW-weighted mean residual from the outcome model
     in each group (consistent if either the outcome model or the weight models are right).
4. **Inference.** Nonparametric bootstrap resampling the source within LGBT by year
   strata and the target rows. With real NHANES, respect the complex design instead
   (resample PSUs within strata or use `survey` replicate weights).
5. **Pooled and year-specific.** The pooled analysis treats the three cross-sections as one
   prevalence. The year-specific analyses use each year's source data with the same NHANES
   target.

## Target population data: NHIS 2021-2023, not NHANES 2021-2023

NHANES 2021-2023 did ask sexual identity (`SXQ295` women, `SXQ296` men, self-administered
by ACASI, ages 18-59), but only in the restricted file `SXQ_L_R`, which can be analysed only
through the NCHS Research Data Center (RDC). The same holds for 2017-2018 (`SXQ_J_R`);
2015-2016 is the last cycle with a public file. The public 2021-2023 files contain no usable
proxy: there is no relationship-to-householder or partner-sex variable, so a same-sex-couple
flag cannot be built, and the only related item is "ever tested for HIV", which is not a valid
or acceptable proxy. Predicting LGB+ status for public NHANES respondents from an NHIS model of
age, sex and race reproduces the NHIS target almost exactly, so it adds nothing over using NHIS
directly.

**Survey mode matters.** NHANES asks the item privately by ACASI; NHIS is interviewer-
administered. At ages 18-59, LGB+ identification is roughly twice as high in NHANES 2021-2023
(codebook counts: 17% of women, 10% of men, unweighted) as in NHIS 2021-2023 (9% of women,
5% of men, weighted). The transported estimand depends on the covariate distribution of the
target LGB+ group, so choose the target survey whose measurement of sexual orientation best
matches the source survey's. If that is NHANES, the code runs unchanged inside the RDC on a
target built from `DEMO_L` plus `SXQ_L_R` with the MEC exam weight `WTMEC2YR`.

`00_get_target_data.R` therefore downloads, directly from CDC, either

* **NHIS Sample Adult 2021, 2022, 2023** (default). Sexual orientation (`ORIENT_A`) is asked
  of all adults 18+, with weights `WTFA_A` and design variables `PSTRAT`, `PPSU`. The three
  years match the source survey years, so the year-specific analyses use the matching NHIS
  year as the target; the pooled analysis stacks the three years with weights divided by 3.
* **NHANES 2015-2016** (`DEMO_I` + `SXQ_I`), the last NHANES cycle with the item (`SXQ295`
  for women, `SXQ296` for men), asked at ages 18-59 only. The driver restricts the source
  survey to ages 18-59 when this target is used.

Both surveys measure sexual identity only, so `lgbt` is really LGB+ (gay/lesbian, bisexual,
something else) versus straight; respondents who refused or did not know are dropped.
Race/ethnicity is harmonized to NH White, NH Black, Hispanic, Other.

Run from the repository root:

```
Rscript 03_run_transport.R            # NHIS 2021-2023 target (default)
Rscript 03_run_transport.R nhanes2015 # NHANES 2015-2016 target
Rscript 03_run_transport.R sim        # simulated target with known truth
```

Downloads are cached in `raw_data/` (git-ignored). The source survey in the driver is the
simulated one; swap in the real repeated cross-sectional data with the same variable names.
