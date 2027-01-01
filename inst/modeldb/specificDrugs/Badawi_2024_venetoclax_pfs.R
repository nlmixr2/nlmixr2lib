Badawi_2024_venetoclax_pfs <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-response model for progression-free",
    "survival (PFS) versus the venetoclax steady-state AUC in patients with",
    "t(11;14)-positive relapsed/refractory multiple myeloma treated with",
    "carfilzomib 70 mg/m2 and dexamethasone with (VenKd) or without (Kd",
    "control) venetoclax 400 or 800 mg once daily (phase 2 study",
    "NCT02899052; n = 57). The log hazard is linear in AUCss: hazard ratio",
    "0.8836 per 1 ug*day/mL (95% CI 0.553-1.41, p = 0.605; not",
    "significant). No covariate was retained. A semiparametric Cox model",
    "has no baseline hazard, so the model returns the relative hazard hr",
    "against a patient with zero venetoclax exposure, not a survival curve.",
    "There is no PK layer and no ODE: the exposure is supplied as a data",
    "column, derived in the source from the companion population PK model",
    "packaged as Badawi_2024_venetoclax.",
    sep = " "
  )
  reference <- paste(
    "Badawi MA, Engelhardt B, Dobkowska E, Deng R, Kaufman JL, Menon R,",
    "Salem AH. Exposure-response relationships of venetoclax in combination",
    "with carfilzomib and dexamethasone in relapsed/refractory t(11;14)",
    "multiple myeloma patients. Invest New Drugs. 2024;42(6):635-643.",
    "doi:10.1007/s10637-024-01471-x. Hazard ratio from Supplementary",
    "Table S3 (Exposure-Response Model).",
    sep = " "
  )
  vignette <- "Badawi_2024_venetoclax"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the AUC_VENETOCLAX_SS covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    AUC_VENETOCLAX_SS = list(
      description = "Individual venetoclax steady-state AUC over one day at the cohort (nominal) dose, from the empirical Bayes post hoc parameters of the companion population PK model; 0 for patients in the Kd control arm.",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data: this model has no PK layer. Badawi 2024 derived",
        "AUCss from the companion population PK model (packaged as",
        "Badawi_2024_venetoclax) and the patient's designated cohort dose.",
        "Enters the log hazard linearly and uncentred, per 1 ug*day/mL.",
        "Table S3 labels the predictor 'AUCss (ug*h/mL)', but the exposure",
        "values of this analysis are in mg*day/L (= ug*day/mL): the VenKd",
        "quartile bounds are 0.782-4.07 and the 400 mg median is 1.19",
        "(Figures 2-4), which only a per-day AUC with CL/F = 467 L/day",
        "gives. Table S3 does not state whether the Kd control arm entered",
        "this fit at zero exposure, as it did the logistic models."
      ),
      source_name = "AUCss"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 57L,
    n_studies = 1L,
    n_observations = "57 patients with PFS follow-up (Figure 3: 18 Kd control, 20 low-AUCss and 19 high-AUCss VenKd patients at risk at time zero)",
    age_range = "45-84 years (mean 68, median 71)",
    weight_range = "not reported",
    sex_female_pct = 47,
    race_ethnicity = c(White = 86, Black = 14),
    disease_state = paste(
      "t(11;14)-positive relapsed/refractory multiple myeloma. Prior",
      "therapies 1 / 2-3 / >= 4: 37 / 47 / 16%. ISS stage 1 / 2 / 3 /",
      "missing: 35 / 32 / 26 / 7%."
    ),
    dose_range = paste(
      "39 patients on venetoclax 400 or 800 mg orally once daily with",
      "carfilzomib 70 mg/m2 and dexamethasone (VenKd), and 18 patients on",
      "carfilzomib 70 mg/m2 and dexamethasone alone (Kd control)."
    ),
    regions = "Not reported (multicentre phase 2 study NCT02899052)",
    notes = paste(
      "Median follow-up 22.6 months (1.8-69.7) for Kd and 16.8 months",
      "(0.0-35.4) for VenKd (Discussion). Table S3 also prints a treatment",
      "Cox model (VenKd vs Kd, HR 0.489, 95% CI 0.193-1.24, p = 0.132),",
      "which has no exposure term and is not encoded here."
    )
  )

  ini({
    # Badawi 2024 Supplementary Table S3, 'Exposure-Response Model' row:
    # PFS, predictor AUCss, hazard ratio 0.8836 (95% CI 0.553-1.41),
    # p = 0.605. A Cox model estimates on the log-hazard scale, so the
    # coefficient is log(0.8836). NO BASELINE HAZARD IS ENCODED: the
    # semiparametric fit does not produce one. No variance components, no
    # IIV, no residual error and no observation endpoint.
    cov_auc_haz <- log(0.8836); label("Log hazard ratio of progression or death per 1 ug*day/mL of venetoclax AUCss (mL/(ug*day))") # Table S3 'AUCss' hazard ratio 0.8836 (0.553-1.41), p = 0.605
  })

  model({
    # Relative hazard against a patient with zero venetoclax exposure; the
    # subject hazard is h(t) = h0(t) * hr with h0(t) unspecified.
    lhr <- cov_auc_haz * AUC_VENETOCLAX_SS
    hr <- exp(lhr)
  })
}
