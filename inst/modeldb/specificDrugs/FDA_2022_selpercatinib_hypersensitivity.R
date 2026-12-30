FDA_2022_selpercatinib_hypersensitivity <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for time to the first",
    "hypersensitivity adverse event on oral selpercatinib in LIBRETTO-001 (N = 767,",
    "12 events; data cut-off 15 June 2021), sponsor analysis printed in the",
    "FDA multi-disciplinary review of NDA 213246 SUPPL-8 (2022). Predictors:",
    "dose reduction (yes vs no). Returns the hazard ratio",
    "against the reference patient (no baseline hazard is reported).",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. NDA/BLA Multi-disciplinary Review and Evaluation:",
    "NDA 213246 SUPPL-8, Retevmo (selpercatinib) capsules, for adult",
    "patients with locally advanced or metastatic RET fusion-positive",
    "solid tumors. Review (Reference ID 5048789); decision date",
    "2022-09-21. Section 19.4.2.4 ER (safety) Assessment Summary, Figures 19-15 and 19-16.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2026/213246Orig1s008.pdf",
    sep = " "
  )
  vignette <- "FDA_2022_selpercatinib"
  units <- list(time = "h", dosing = "mg")

  covariateData <- list(
    DOSE_REDUCED = list(
      description = "Subject had a selpercatinib dose reduction during the study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dose reduction)",
      notes = paste(
        "FDA review Table 18-14 'Dose reduction status': 'Subject had dose",
        "reduced during the study (Yes) or did not have a dose reduction",
        "(No)'. R factor REDUCEDF with reference level 'No'; the coxph term",
        "REDUCEDFReduction is DOSE_REDUCED = 1. The review notes the higher",
        "risk with a dose reduction 'may be due to the dose reductions when",
        "AEs occurred', so the coefficient is not causal.",
        sep = " "
      ),
      source_name = "REDUCEDF"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 767,
    n_events = 12,
    n_studies = 1,
    studies = "LIBRETTO-001 (LOXO-RET-17001, NCT03157128), all patients, data cut-off 15 June 2021.",
    age_range = "15-92 years (median 58.0); no patients under 12 years",
    weight_range = "26.8-179 kg (median 67.4)",
    sex_female_pct = 48.9,
    race_ethnicity = "White 67.8%, Asian 23.9%, Black 3.3%, other 5.1%.",
    disease_state = paste(
      "Advanced or metastatic RET-altered solid tumors (RET-mutant MTC,",
      "RET fusion-positive NSCLC and thyroid cancer, and 37 patients with",
      "tissue-agnostic RET fusion-positive solid tumors).",
      sep = " "
    ),
    dose_range = "Starting doses 20, 40, 60, 80, 120, 160, 200 and 240 mg; 160 mg twice daily in phase 2.",
    notes = paste(
      "Sponsor (Eli Lilly / Loxo Oncology) analysis Safety-ER-Analysis-04MAR2022,",
      "reviewed and accepted by the FDA Office of Clinical Pharmacology.",
      "Endpoint: time to the first hypersensitivity adverse event. Cox proportional-hazards",
      "model (R survival::coxph); the baseline hazard is not reported, so",
      "the model returns the hazard ratio against the reference patient",
      "only. Exploratory logistic regression preceded the Cox analysis.",
      "Exposure and dose reduction are both recorded at or before the AE,",
      "and the review cautions that the dose-reduction effect may reflect",
      "reductions made because of the AE.",
      sep = " "
    )
  )

  ini({
    # Figures 19-15 and 19-16: coxph coefficients ('coef' column, log-hazard scale).
    # No baseline hazard, no IIV, no residual error.
    cov_dose_reduced_haz <- 2.701; label("Log hazard ratio, dose reduction vs none (unitless)") # Figure 19-15 'REDUCEDFReduction' coef 2.701, se 1.044; HR 14.896 (1.923, 115.4)
  })

  model({
    lhr <- cov_dose_reduced_haz * DOSE_REDUCED
    hr <- exp(lhr)
  })
}
