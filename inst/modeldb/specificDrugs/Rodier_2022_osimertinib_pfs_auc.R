Rodier_2022_osimertinib_pfs_auc <- function() {
  description <- paste(
    "Relative-hazard layer of the multivariable Cox proportional-hazards",
    "exposure-EFFICACY model for progression-free survival (PFS) in adults with",
    "advanced EGFR-mutant non-small cell lung cancer on SECOND-LINE",
    "osimertinib (Rodier 2022, n = 45), with the steady-state",
    "dosing-interval AUC as the exposure metric. The log hazard of progression or death",
    "rises with the natural log of the patient's mean model-predicted",
    "osimertinib AUC (HR 2.73 per log unit) and is higher in ex- or",
    "current smokers than in non-smokers (HR 2.41). The model returns hr",
    "against a non-smoking reference patient with an AUC of 5266 ng*h/mL",
    "(the cohort median). NO BASELINE HAZARD IS ENCODED:",
    "a Cox regression leaves h0(t) unspecified, so only ratios of hr are",
    "meaningful. Exposure enters as the AUC_OSIMERTINIB data column (nmol*h/L),",
    "derived upstream from Rodier_2022_osimertinib; the trough",
    "parameterisation of the same endpoint is Rodier_2022_osimertinib_pfs_cmin."
  )
  reference <- paste(
    "Rodier T, Puszkiel A, Cardoso E, Balakirouchenane D, Narjoz C,",
    "Arrondeau J, Fallet V, Khoudour N, Guidi M, Vidal M, Decleves X,",
    "Csajka C, Alexandre J, Cadranel J, Fabre E, Wislez M, Goldwasser F,",
    "Blanchet B. Exposure-Response Analysis of Osimertinib in Patients with",
    "Advanced Non-Small-Cell Lung Cancer. Pharmaceutics. 2022;14(9):1844.",
    "doi:10.3390/pharmaceutics14091844.",
    "Hazard ratios from Table 6 (multivariate models, risk of progression)."
  )
  vignette <- "Rodier_2022_egfr_tki_exposure_response"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the AUC_OSIMERTINIB data column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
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
    SMOKE_NEVER = list(
      description = "Never-smoker indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (non-smoker) is the paper's reference; the ever-smoker side (0 = ex- or current smoker) carries the coefficient",
      notes = paste(
        "Rodier 2022 codes smoking status as non-smoker versus ex-smoker",
        "or current smoker (Methods 2.8), and Table 6 states the hazard",
        "ratio on the ever-smoker side, so the model applies it to",
        "(1 - SMOKE_NEVER), unpaired, as Claret_2014_motesanib_tumorsize_OS",
        "does."
      ),
      source_name = "Smoking status"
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
      "are those of the 47 (Table 1). Median PFS 6.6 months (95% CI",
      "5.1-9.5); 96% of patients progressed or died."
    )
  )

  ini({
    # Rodier 2022 Table 6, 'Multivariate Models', risk-of-progression
    # column, first block (log AUC + smoking status). Only hazard ratios
    # with 95% CIs are printed, so each coefficient is the natural log of
    # the printed HR and carries its two-decimal rounding.
    #
    # NO BASELINE HAZARD IS ENCODED; see the description.
    cov_auc_haz <- log(2.73); label("Log hazard ratio for progression or death per natural-log unit of the mean steady-state osimertinib AUC; HR 2.73 (unitless)") # Table 6, multivariate, risk of progression: 'Log AUC' HR 2.73 (1.11-6.70), p = 0.029
    cov_smoke_ever_haz <- log(2.41); label("Log hazard ratio for progression or death in ex- or current smokers versus non-smokers; HR 2.41 (unitless)") # Table 6, multivariate, risk of progression (AUC model): 'Smoking status (ex-smoker and current smoker vs. non-smoker)' HR 2.41 (1.16-5.03), p = 0.019
  })

  model({
    # AUC_OSIMERTINIB (nmol*h/L) x 499.62 / 1000 = ng*h/mL, the unit of the
    # paper. Linear predictor against a non-smoking reference patient with
    # an AUC of 5266 ng*h/mL; h(t) = h0(t) * hr for an unspecified h0(t).
    auc_ngml <- AUC_OSIMERTINIB * 499.62 / 1000

    lhr <- cov_auc_haz * log(auc_ngml / 5266) +
      cov_smoke_ever_haz * (1 - SMOKE_NEVER)

    hr <- exp(lhr)
  })
}
