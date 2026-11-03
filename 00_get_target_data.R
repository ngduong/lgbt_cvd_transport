## =============================================================================
## 00_get_target_data.R
## Download public NCHS survey files and build the target data set with the
## variables used by 02_transport_functions.R:
##   age, sex ("Male"/"Female"), race ("NH White","NH Black","Hispanic","Other"),
##   lgbt (1 = sexual minority, 0 = heterosexual), wt (sampling weight),
##   strata, psu, year.
##
## Why NHIS and not NHANES 2021-2023
##   NHANES 2021-2023 did ask sexual identity (SXQ295 women, SXQ296 men,
##   self-administered by ACASI, ages 18-59), but only in the restricted file
##   SXQ_L_R, which can be analysed only through the NCHS Research Data Center.
##   The same holds for 2017-2018 (SXQ_J_R); 2015-2016 is the last cycle with a
##   public file.  The public 2021-2023 files contain no usable proxy (no
##   relationship-to-householder or partner-sex variable; checked 2026-11-03).
##   The NHIS Sample Adult files for 2021, 2022 and 2023 ask sexual orientation
##   (ORIENT_A) of all adults 18+ in the public files and come with sampling
##   weights and design variables, so they are the default target here.
##   NHANES 2015-2016 (DEMO_I + SXQ_I) is kept as an option.
##
##   Mode matters: NHANES asks privately by ACASI, NHIS is interviewer-
##   administered.  At ages 18-59, LGB+ identification is roughly twice as high
##   in NHANES 2021-2023 (codebook counts) as in NHIS 2021-2023, so choose the
##   target whose measurement of sexual orientation best matches the source.
##
## Both surveys measure sexual identity, not gender identity, so "lgbt" here is
## really LGB+ (gay/lesbian, bisexual, something else) vs straight.
## =============================================================================

raw_dir <- "raw_data"

download_if_missing <- function(url, dest) {
  if (!file.exists(dest)) {
    dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
    message("downloading ", basename(dest))
    download.file(url, dest, mode = "wb", quiet = TRUE)
  }
  dest
}

## ---- NHIS Sample Adult 2021-2023 ----------------------------------------------
## Codes: ORIENT_A 1 gay/lesbian, 2 straight, 3 bisexual, 4 something else,
##        5 don't know the answer, 7 refused, 8 not ascertained
##        SEX_A 1 male, 2 female; HISPALLP_A 1 Hispanic, 2 NH White, 3 NH Black,
##        4 NH Asian, 5 NH AIAN, 6 NH AIAN+other, 7 other/multiple
##        AGEP_A top-coded at 85 (97/98/99 are missing codes)
get_nhis_target <- function(years = 2021:2023, pool_weights = TRUE) {
  out <- lapply(years, function(yr) {
    yy  <- substr(yr, 3, 4)
    zip <- download_if_missing(
      sprintf("https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NHIS/%d/adult%scsv.zip", yr, yy),
      file.path(raw_dir, sprintf("adult%scsv.zip", yy)))
    csv <- file.path(raw_dir, sprintf("adult%s.csv", yy))
    if (!file.exists(csv)) unzip(zip, exdir = raw_dir)
    d <- read.csv(csv)
    d <- d[d$AGEP_A <= 85 & d$ORIENT_A %in% 1:4 & d$SEX_A %in% 1:2, ]
    data.frame(
      age  = d$AGEP_A,
      sex  = factor(d$SEX_A, 1:2, c("Male", "Female")),
      race = factor(ifelse(d$HISPALLP_A == 2, "NH White",
                    ifelse(d$HISPALLP_A == 3, "NH Black",
                    ifelse(d$HISPALLP_A == 1, "Hispanic", "Other"))),
                    levels = c("NH White", "NH Black", "Hispanic", "Other")),
      lgbt = as.integer(d$ORIENT_A %in% c(1, 3, 4)),
      wt   = d$WTFA_A,
      strata = d$PSTRAT, psu = d$PPSU, year = yr)
  })
  tgt <- do.call(rbind, out)
  ## pooled weights: each year's weights sum to the US adult population, so
  ## divide by the number of years when the years are stacked
  if (pool_weights) tgt$wt <- tgt$wt / length(years)
  tgt
}

## ---- NHANES 2015-2016 (last cycle with a sexual-identity item) ---------------
## SXQ295 (women) / SXQ296 (men): 1 lesbian/gay, 2 heterosexual, 3 bisexual,
## 4 something else, 6 not sure, 7 refused, 9 don't know; asked at ages 18-59.
## RIDRETH3: 1-2 Hispanic, 3 NH White, 4 NH Black, 6 NH Asian, 7 other/multi.
get_nhanes_2015_target <- function() {
  if (!requireNamespace("haven", quietly = TRUE)) stop("install.packages('haven')")
  base <- "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/"
  demo <- haven::read_xpt(download_if_missing(paste0(base, "DEMO_I.xpt"),
                                              file.path(raw_dir, "DEMO_I.xpt")))
  sxq  <- haven::read_xpt(download_if_missing(paste0(base, "SXQ_I.xpt"),
                                              file.path(raw_dir, "SXQ_I.xpt")))
  d <- merge(demo, sxq[, c("SEQN", "SXQ295", "SXQ296")], by = "SEQN")
  so <- ifelse(d$RIAGENDR == 2, d$SXQ295, d$SXQ296)
  d  <- d[!is.na(so) & so %in% 1:4, ]; so <- so[!is.na(so) & so %in% 1:4]
  data.frame(
    age  = d$RIDAGEYR,
    sex  = factor(d$RIAGENDR, 1:2, c("Male", "Female")),
    race = factor(ifelse(d$RIDRETH3 == 3, "NH White",
                  ifelse(d$RIDRETH3 == 4, "NH Black",
                  ifelse(d$RIDRETH3 %in% 1:2, "Hispanic", "Other"))),
                  levels = c("NH White", "NH Black", "Hispanic", "Other")),
    lgbt = as.integer(so %in% c(1, 3, 4)),
    wt   = d$WTINT2YR,
    strata = d$SDMVSTRA, psu = d$SDMVPSU, year = 2015L)
}

if (sys.nframe() == 0L) {
  nhis <- get_nhis_target()
  cat("NHIS 2021-2023 adults with sexual orientation:", nrow(nhis), "\n")
  print(with(nhis, tapply(wt * lgbt, year, sum) / tapply(wt, year, sum)))
  dir.create("data", showWarnings = FALSE)
  saveRDS(nhis, "data/nhis_target_2021_2023.rds")
}
