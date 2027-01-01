Ohune_1995_etoposide_carboplatin_plt_nadir <- function() {
  description <- paste0(
    "Log-linear exposure-toxicity regression predicting the natural logarithm of the platelet nadir count ",
    "(x10^4/uL) from the pretreatment platelet count and the free-platinum serum level 6 h after the start of ",
    "the carboplatin infusion, in patients with inoperable or relapsed lung cancer given daily oral etoposide ",
    "(days 1-21) plus intravenous carboplatin on day 1 (Ohune 1995, Pharmacodynamics, p.496; stepwise multiple ",
    "linear regression, n = 29 evaluable courses from 22 patients, observed-vs-predicted correlation 0.83). ",
    "ln(Pltnadir) = 1.428*ln(Pre Plt) - 0.45*[CBDCA C6] - 1.137. There is no PK layer and no ODE: the ",
    "pretreatment platelet count enters as the PLT_BASE column and exposure as the CONC_PLATINUM_FREE_6H (ug/mL) ",
    "column. One of three myelosuppression regressions in the Ohune_1995_etoposide_carboplatin_* family."
  )
  reference <- paste(
    "Ohune T, Fujiwara Y, Sumiyoshi H, Yamaoka N, Yamakido M.",
    "Phase I Study and Clinical Pharmacological Evaluation of Daily Oral Etoposide Combined with Carboplatin",
    "in Patients with Lung Cancer.",
    "Jpn J Cancer Res. 1995;86(5):490-500. doi:10.1111/j.1349-7006.1995.tb03083.x. PMID: 7790322. PMCID: PMC5920854.",
    "Pharmacodynamics, p.496 (ln Pltnadir regression); Results, p.497 (predictive performance).",
    sep = " "
  )
  vignette <- "Ohune_1995_etoposide_carboplatin_myelosuppression"
  units <- list(
    time = "n/a (static exposure-toxicity regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as covariate columns)",
    concentration = "nadir_platelet_count (platelet nadir count, x10^4/uL, i.e. 10^4 cells/uL, the paper's Pre Plt / nadir unit)"
  )

  covariateData <- list(
    PLT_BASE = list(
      description = "Per-subject pretreatment (baseline) platelet count, time-fixed. Enters the regression log-transformed, as the paper's 'Pre Plt'.",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Ohune 1995 'Pre Plt'. The published coefficient (1.428) and intercept (-1.137) were fitted with the pretreatment count in the paper's unit of x10^4/uL; this model carries PLT_BASE in the register's canonical 10^9/L and converts to x10^4/uL inside model() (PLT_BASE / 10, since 1 x10^4/uL = 10 x10^9/L) so the printed coefficients apply verbatim.",
      source_name = "Pre Plt"
    ),
    CONC_PLATINUM_FREE_6H = list(
      description = "Ultrafilterable (free) platinum serum concentration 6 h after the start of the 1 h intravenous carboplatin infusion, measured by flameless atomic absorption spectrometry. Supplied as data; this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Ohune 1995 'CBDCA C6'. Observed range about 1-6 ug/mL (Fig. 1E x-axis).",
      source_name = "CBDCA C6"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    n_observations = "29 evaluable treatment courses from 22 patients used for the PD correlation analysis",
    age_range = "Median 58 years (range 42-75) for the 28 enrolled patients",
    weight_range = "Not reported",
    sex_female_pct = 32.1,
    disease_state = "Inoperable or relapsed lung cancer (19 adenocarcinoma, 5 squamous, 3 small cell, 1 large cell); ECOG performance status 0-1.",
    dose_range = "Oral etoposide 40-60 mg/m2/day on days 1-21 plus intravenous carboplatin 300-400 mg/m2 on day 1 (dose levels 300/40 to 400/60).",
    regions = "Single centre, Hiroshima University Hospital, Japan (enrolled July 1992-July 1993).",
    notes = "Phase I dose-finding study. MTD 50 mg/m2/day oral etoposide for 21 days plus 400 mg/m2 carboplatin on day 1 (350/40 recommended for heavily pretreated patients). Myelosuppression, nausea and vomiting were the dose-limiting toxicities."
  )

  # The regression INTERCEPT is a fitted constant of this paper's own
  # stepwise log-nadir regression, not a shared library concept, so it is
  # declared paper-specific rather than registered as canonical vocabulary.
  paper_specific_parameters <- c("lnadir_platelet_count_ref")

  ini({
    # Ohune 1995, Pharmacodynamics (p.496): stepwise multiple linear
    # regression of the natural log of the platelet nadir on the pretreatment
    # platelet count and free-platinum C6,
    #
    #   ln(Pltnadir) = 1.428*ln(Pre Plt) - 0.45*[CBDCA C6] - 1.137
    #
    # Pltnadir and Pre Plt are in x10^4/uL; CBDCA C6 is the free platinum serum
    # level 6 h post-infusion (ug/mL). The coefficients are carried verbatim;
    # PLT_BASE is converted from 10^9/L to x10^4/uL in model().
    lnadir_platelet_count_ref <- -1.137
    label("ln platelet nadir intercept; ln(x10^4/uL) (unitless)") # Pharmacodynamics: ln Pltnadir intercept -1.137
    cov_pltbase_lnadir_platelet_count <- 1.428
    label("Effect of ln pretreatment platelet count on the ln platelet nadir (unitless)") # Pharmacodynamics: 1.428*ln(Pre Plt)
    cov_ptfree6_lnadir_platelet_count <- -0.45
    label("Effect of free-platinum C6 on the ln platelet nadir; per ug/mL (unitless)") # Pharmacodynamics: -0.45*[CBDCA C6]

    # No residual SD is reported. The proportional SD below is the model's
    # test-set root-mean-squared prediction error for the platelet nadir
    # (Results: RMSE 54.5%).
    propSd_nadir_platelet_count <- 0.545
    label("Proportional residual SD of the platelet nadir (fraction)") # Results: test-set RMSE 54.5%; no separate residual SD reported
  })

  model({
    # PLT_BASE (10^9/L) -> paper's Pre Plt unit (x10^4/uL): 1 x10^4/uL = 10 x10^9/L
    prePlt_1e4 <- PLT_BASE / 10
    lnadir_platelet_count <-
      lnadir_platelet_count_ref +
      cov_pltbase_lnadir_platelet_count * log(prePlt_1e4) +
      cov_ptfree6_lnadir_platelet_count * CONC_PLATINUM_FREE_6H
    nadir_platelet_count <- exp(lnadir_platelet_count)
    nadir_platelet_count ~ prop(propSd_nadir_platelet_count)
  })
}
