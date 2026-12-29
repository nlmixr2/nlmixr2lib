Rodier_2022_osimertinib_os_auc <- function() {
  description <- paste(
    "Relative-hazard layer of the multivariable Cox proportional-hazards",
    "exposure-EFFICACY model for overall survival (OS) in adults with",
    "advanced EGFR-mutant non-small cell lung cancer on SECOND-LINE",
    "osimertinib (Rodier 2022, n = 45), with the steady-state",
    "dosing-interval AUC as the exposure metric. The log hazard of death",
    "rises with the natural log of the patient's mean model-predicted",
    "osimertinib AUC (HR 11.61 per log unit) and linearly with baseline",
    "C-reactive protein (HR 1.03 per mg/L). The model returns hr against a",
    "reference patient with an AUC of 5266 ng*h/mL (the cohort median) and",
    "CRP 3.5 mg/L (the second-line median). NO BASELINE HAZARD IS ENCODED:",
    "a Cox regression leaves h0(t) unspecified, so only ratios of hr are",
    "meaningful. Exposure enters as the AUC_OSIMERTINIB data column (nmol*h/L),",
    "derived upstream from Rodier_2022_osimertinib; the trough",
    "parameterisation of the same endpoint is Rodier_2022_osimertinib_os_cmin."
  )
  reference <- paste(
    "Rodier T, Puszkiel A, Cardoso E, Balakirouchenane D, Narjoz C,",
    "Arrondeau J, Fallet V, Khoudour N, Guidi M, Vidal M, Decleves X,",
    "Csajka C, Alexandre J, Cadranel J, Fabre E, Wislez M, Goldwasser F,",
    "Blanchet B. Exposure-Response Analysis of Osimertinib in Patients with",
    "Advanced Non-Small-Cell Lung Cancer. Pharmaceutics. 2022;14(9):1844.",
    "doi:10.3390/pharmaceutics14091844.",
    "Hazard ratios from Table 6 (multivariate models, risk of death)."
  )
  vignette <- "Rodier_2022_egfr_tki_exposure_response"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the AUC_OSIMERTINIB data column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    AUC_OSIMERTINIB = list(
      description = "Mean individual model-predicted steady-state osimertinib AUC over the 24 h dosing interval, over the whole treatment period",
      units = "nmol*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rodier 2022 Methods 2.5.4: AUC was integrated from the individual",
        "empirical-Bayes concentration-time profile of the final",
        "population PK model (modellib('Rodier_2022_osimertinib')) at every",
        "sampling occasion, and the mean of all occasions was used for the",
        "survival analysis. The paper works in ng*h/mL; the register column",
        "is nmol*h/L, so the model converts with the osimertinib molar mass",
        "499.62 g/mol (1 nmol*h/L = 0.49962 ng*h/mL). From a model returning",
        "CL/F in L/h: AUC_OSIMERTINIB = dose_mg / cl * 1e6 / 499.62. Enters",
        "as the natural log, centred here at the cohort median of 5266",
        "ng*h/mL (Results 3.3); the centring does not change the coefficient."
      ),
      source_name = "AUC"
    ),
    CRP = list(
      description = "Baseline serum C-reactive protein (standard assay)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline value. Enters linearly (Table 6 labels the row 'CRP', not",
        "'Log CRP' as for the exposure metrics), centred here at the",
        "second-line median of 3.5 mg/L (Table 1)."
      ),
      source_name = "CRP"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    age_range = "median 68.0 years (IQR 56.5-78.5) in the 47 second-line patients (Table 1)",
    sex_female_pct = 72.3,
    race_ethnicity = c(Caucasian = 66.0, African = 23.4, Asian = 10.6),
    disease_state = "Advanced EGFR-mutant non-small cell lung cancer treated with osimertinib in the second line",
    dose_range = "Osimertinib 40-80 mg orally once daily at start (80 mg in 91.5%)",
    regions = "France (Paris)",
    notes = paste(
      "47 second-line patients entered the survival analysis and 2 were",
      "lost to follow-up, leaving 45 (Figure 1, Results 3.5); demographics",
      "are those of the 47 (Table 1). Median OS 18.0 months (95% CI",
      "15.5-29.3); 80% of patients died."
    )
  )

  ini({
    # Rodier 2022 Table 6, 'Multivariate Models', risk-of-death column,
    # first block (log AUC + CRP). Only hazard ratios with 95% CIs are
    # printed, so each coefficient is the natural log of the printed HR and
    # carries its two-decimal rounding.
    #
    # NO BASELINE HAZARD IS ENCODED; see the description.
    cov_auc_haz <- log(11.61); label("Log hazard ratio for death per natural-log unit of the mean steady-state osimertinib AUC; HR 11.61 (unitless)") # Table 6, multivariate, risk of death: 'Log AUC' HR 11.61 (1.98-68.13), p = 0.007
    cov_crp_haz <- log(1.03); label("Log hazard ratio for death per mg/L of baseline C-reactive protein; HR 1.03 (1/(mg/L))") # Table 6, multivariate, risk of death (AUC model): 'CRP' HR 1.03 (1.01-1.06), p = 0.008
  })

  model({
    # AUC_OSIMERTINIB (nmol*h/L) x 499.62 / 1000 = ng*h/mL, the unit of the
    # paper. Linear predictor against the reference patient (AUC 5266
    # ng*h/mL, CRP 3.5 mg/L); h(t) = h0(t) * hr for an unspecified h0(t).
    auc_ngml <- AUC_OSIMERTINIB * 499.62 / 1000

    lhr <- cov_auc_haz * log(auc_ngml / 5266) +
      cov_crp_haz * (CRP - 3.5)

    hr <- exp(lhr)
  })
}
