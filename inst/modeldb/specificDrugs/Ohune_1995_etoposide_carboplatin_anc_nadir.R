Ohune_1995_etoposide_carboplatin_anc_nadir <- function() {
  description <- paste0(
    "Log-linear exposure-toxicity regression predicting the natural logarithm of the neutrophil nadir count ",
    "(absolute neutrophil count, /uL) from the free-platinum serum level 24 h after the start of the carboplatin ",
    "infusion and the day-1 oral etoposide AUC, in patients with inoperable or relapsed lung cancer given daily ",
    "oral etoposide (days 1-21) plus intravenous carboplatin on day 1 (Ohune 1995, Pharmacodynamics, p.496; ",
    "stepwise multiple linear regression, n = 29 evaluable courses from 22 patients, observed-vs-predicted ",
    "correlation 0.87). ",
    "ln(ANCnadir) = 8.072 - 4.226*[CBDCA C24] - 0.039*[VP-16 AUC d1]. There is no PK layer and no ODE: exposure ",
    "is supplied as the CONC_PLATINUM_FREE_24H (ug/mL) and AUC_ETOPOSIDE (ug*h/mL) data columns. One of three ",
    "myelosuppression regressions in the Ohune_1995_etoposide_carboplatin_* family."
  )
  reference <- paste(
    "Ohune T, Fujiwara Y, Sumiyoshi H, Yamaoka N, Yamakido M.",
    "Phase I Study and Clinical Pharmacological Evaluation of Daily Oral Etoposide Combined with Carboplatin",
    "in Patients with Lung Cancer.",
    "Jpn J Cancer Res. 1995;86(5):490-500. doi:10.1111/j.1349-7006.1995.tb03083.x. PMID: 7790322. PMCID: PMC5920854.",
    "Pharmacodynamics, p.496 (ln ANCnadir regression); Results, p.497 (predictive performance).",
    sep = " "
  )
  vignette <- "Ohune_1995_etoposide_carboplatin_myelosuppression"
  units <- list(
    time = "n/a (static exposure-toxicity regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as covariate columns)",
    concentration = "nadir_neutrophil_count (absolute neutrophil nadir count, /uL)"
  )

  covariateData <- list(
    CONC_PLATINUM_FREE_24H = list(
      description = "Ultrafilterable (free) platinum serum concentration 24 h after the start of the 1 h intravenous carboplatin infusion, measured by flameless atomic absorption spectrometry. Supplied as data; this model has no PK layer.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Ohune 1995 'CBDCA C24'. The Methods/equation text states the serum Pt levels in ug/mL (observed range about 0-0.3 ug/mL); Figure 1B draws the C24 x-axis in ng/mL over 0-300, the same range. The ug/mL reading is authoritative for the coefficient.",
      source_name = "CBDCA C24"
    ),
    AUC_ETOPOSIDE = list(
      description = "Plasma AUC of oral etoposide over the first dosing day (day 1), noncompartmental (trapezoidal with exponential extrapolation, program MULTI). Supplied as data; this model has no PK layer.",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Ohune 1995 'VP-16 AUC d1'. Specifically the DAY-1 value; the authors built the PD model on day-1 PK because intrapatient AUC variability was small (~20%). Table III day-1 means: 15.7 (50 mg), 18.0 (75 mg) ug*h/mL.",
      source_name = "VP-16 AUC d1"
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
  paper_specific_parameters <- c("lnadir_neutrophil_count_ref")

  ini({
    # Ohune 1995, Pharmacodynamics (p.496): stepwise multiple linear
    # regression of the natural log of the neutrophil nadir on free-platinum
    # C24 and day-1 etoposide AUC,
    #
    #   ln(ANCnadir) = 8.072 - 4.226*[CBDCA C24] - 0.039*[VP-16 AUC d1]
    #
    # ANCnadir is the absolute neutrophil nadir in /uL; CBDCA C24 is the free
    # platinum serum level 24 h post-infusion (ug/mL); VP-16 AUC d1 is the
    # day-1 oral etoposide AUC (ug*h/mL).
    lnadir_neutrophil_count_ref <- 8.072
    label("ln neutrophil nadir at zero free-platinum and etoposide exposure; ln cells/uL (unitless)") # Pharmacodynamics: ln ANCnadir intercept 8.072
    cov_ptfree24_lnadir_neutrophil_count <- -4.226
    label("Effect of free-platinum C24 on the ln neutrophil nadir; per ug/mL (unitless)") # Pharmacodynamics: -4.226*[CBDCA C24]
    cov_etoauc_lnadir_neutrophil_count <- -0.039
    label("Effect of day-1 etoposide AUC on the ln neutrophil nadir; per ug*h/mL (unitless)") # Pharmacodynamics: -0.039*[VP-16 AUC d1]

    # No residual SD is reported. The additive SD below is the model's
    # test-set root-mean-squared prediction error for the neutrophil nadir,
    # reported in absolute units (Results: RMSE 1048 cells/uL).
    addSd_nadir_neutrophil_count <- 1048
    label("Residual SD of the neutrophil nadir (cells/uL)") # Results: test-set RMSE 1048 cells/uL; no separate residual SD reported
  })

  model({
    lnadir_neutrophil_count <-
      lnadir_neutrophil_count_ref +
      cov_ptfree24_lnadir_neutrophil_count * CONC_PLATINUM_FREE_24H +
      cov_etoauc_lnadir_neutrophil_count * AUC_ETOPOSIDE
    nadir_neutrophil_count <- exp(lnadir_neutrophil_count)
    nadir_neutrophil_count ~ add(addSd_nadir_neutrophil_count)
  })
}
