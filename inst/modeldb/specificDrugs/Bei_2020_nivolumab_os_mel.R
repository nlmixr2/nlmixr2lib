Bei_2020_nivolumab_os_mel <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-response model (Bei 2020) for death ",
    "(overall survival) in advanced melanoma with nivolumab monotherapy, ",
    "refitted after adding Japanese patients to the global BMS exposure- ",
    "response data. Exposure enters as the natural log of the nivolumab ",
    "average concentration over the first 28 days (Cavgd28; CAV, ug/mL). The ",
    "model returns the RELATIVE hazard hr = exp(lhr) against a reference ",
    "patient with every covariate term at zero. NO BASELINE HAZARD IS ",
    "ENCODED: the semiparametric Cox fit leaves h0(t) unspecified, so only ",
    "ratios of hr between two covariate settings are meaningful. No ODE, no ",
    "PK layer (exposure and baseline clearance are data from ",
    "modellib('Bajaj_2017_nivolumab')), no random effect and no residual ",
    "error."
  )
  reference <- paste0(
    "Bei D, Osawa M, Uemura S, Ohno T, Gobburu J, Roy A, Hasegawa M. Benefit- ",
    "risk assessment of nivolumab 240 mg flat dose relative to 3 mg/kg Q2W ",
    "regimen in Japanese patients with advanced cancers. Cancer Sci. ",
    "2020;111(2):528-535. doi:10.1111/cas.14252. PMCID PMC7004547. ",
    "Correction: Cancer Sci. 2021;112(5):2063. doi:10.1111/cas.14893 ",
    "(corrects the patient count of the ORR model only; no coefficient ",
    "changes). Coefficients are transcribed from Supplementary Table S4. The ",
    "Cavgd28 exposures and baseline clearances came from the nivolumab ",
    "population PK model packaged as modellib('Bajaj_2017_nivolumab')."
  )
  vignette <- "Bei_2020_nivolumab_japanese_flat_dose"
  units <- list(
    time = "n/a (semiparametric Cox regression; the baseline hazard and hence the time scale are left unspecified by the method)",
    dosing = "n/a (no dose events; exposure enters as the CAV data column)",
    concentration = "hr (relative hazard of death against the all-zero reference patient, unitless; also lhr, the linear predictor)"
  )

  covariateData <- list(
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Printed as 'Performance score (>0:0)', 'ECOG PS (>0:0)' or 'ECOG (>0:0)'.",
      source_name = "Performance status"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the paper's reference; the male level (SEXF = 0) carries the coefficient",
      notes = "Printed as 'Sex (male:female)'; applied as the coefficient times (1 - SEXF).",
      source_name = "Sex"
    ),
    PRIOR_IPI = list(
      description = "Prior anti-CTLA-4 (ipilimumab) treatment indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior anti-CTLA-4)",
      notes = "Printed as 'Prior anti-CTLA-4 treatment (yes:no)'; in the melanoma studies pooled here (CheckMate 037 enrolled patients after ipilimumab) the anti-CTLA-4 agent is ipilimumab.",
      source_name = "Prior anti-CTLA-4 treatment"
    ),
    PRIOR_SYSTEMIC = list(
      description = "Prior systemic anticancer treatment indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (treatment-naive)",
      notes = "Table S4 row 'Prior treatment (yes:no)'.",
      source_name = "Prior treatment"
    ),
    LDHR = list(
      description = "Baseline serum lactate dehydrogenase divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as its natural log (printed 'log(LDH/LDH_ULN)'), so a patient at the upper limit of normal contributes nothing.",
      source_name = "LDH/LDH_ULN"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per year, uncentred.",
      source_name = "Age"
    ),
    CAV = list(
      description = "Model-predicted nivolumab average serum concentration over the first 28 days (Cavgd28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cavgd28 = AUC(0-28 days) / 28, i.e. the time-averaged concentration over the first two every-2-weeks doses, from the maximum a posteriori individual parameters of the nivolumab population PK model (Bajaj 2017 lineage; Methods). Enters on the NATURAL-LOG scale, uncentred (Methods: 'The E-R analyses used log-transformed Cavgd28'). Japanese geometric means 32.5 ug/mL at 3 mg/kg every 2 weeks and 44.6 ug/mL at 240 mg every 2 weeks (Table 1).",
      source_name = "Cavgd28"
    ),
    CLI = list(
      description = "Baseline (first-dose) posthoc nivolumab clearance from the nivolumab population PK model",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical L/h; the model multiplies by 1000 because the coefficient is printed per mL/h ('Clearance (mL/h)' / 'Baseline clearance (mL/h)'). Linear and uncentred. The Bajaj 2017 reference-patient baseline clearance is about 9.4 mL/h (0.0094 L/h).",
      source_name = "Baseline clearance"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per kg, uncentred.",
      source_name = "Body weight"
    ),
    TUMSZ = list(
      description = "Baseline tumour size (sum of target-lesion diameters)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in mm; the model divides by 10 because the coefficient is printed per cm ('Baseline tumor size (cm)').",
      source_name = "Baseline tumor size"
    ),
    TNM_M1C = list(
      description = "Melanoma distant-metastasis category M1c at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (M0, M1a or M1b)",
      notes = "Printed as 'M-stage (M1C:M0/M1A/M1B)'; no separate M1a/M1b term is fitted.",
      source_name = "M-stage"
    ),
    RACE_JAPANESE = list(
      description = "Japanese ethnicity indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Japanese)",
      notes = "Printed as 'Ethnicity (Japanese:non-Japanese)'.",
      source_name = "Ethnicity"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    age_range = "not reported",
    weight_range = "not reported",
    disease_state = "Advanced melanoma (CheckMate 003, 037, 066 and the Japanese CA209-315 / ONO-4538-08)",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (dose-ranging CA209-003) and 3 mg/kg every 2 weeks (phase 2/3 studies)",
    regions = "Global CheckMate studies plus the Japanese regional study ONO-4538-08 (CA209-315)",
    notes = "Melanoma overall-survival Cox model. The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
  )

  ini({
    # ==================================================================
    # Bei 2020 Supplementary Table S4 'Variable estimates for overall survival'.
    # Each row prints the estimate (log-hazard scale), its SE, the RSE
    # and the hazard ratio exp(estimate); the estimates are
    # transcribed as printed. A Cox regression has no intercept and
    # no baseline hazard is encoded; see the vignette.
    # No IIV, no residual error and no observation endpoint.
    # ==================================================================
    cov_ecog_ge1_haz <- 0.326; label("Log hazard ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S4, ECOG PS (>0:0): 0.326 (SE 0.214; HR 1.39)
    cov_sex_male_haz <- -0.056; label("Log hazard ratio for male versus female (unitless)") # Table S4, Sex (male:female): -0.056 (SE 0.228; HR 0.95)
    cov_prior_ipi_haz <- -0.093; label("Log hazard ratio for prior anti-CTLA-4 treatment (unitless)") # Table S4, Prior anti-CTLA-4 treatment (yes:no): -0.093 (SE 0.291; HR 0.91)
    cov_prior_systemic_haz <- 0.081; label("Log hazard ratio for prior systemic treatment (unitless)") # Table S4, Prior treatment (yes:no): 0.081 (SE 0.289; HR 1.08)
    cov_ldhr_haz <- 0.755; label("Log hazard ratio per unit natural-log LDH/ULN (unitless)") # Table S4, log(LDH/LDH_ULN): 0.755 (SE 0.174; HR 2.13)
    cov_age_haz <- -0.006; label("Log hazard ratio per year of age (1/year)") # Table S4, Age (year): -0.006 (SE 0.007; HR 0.99)
    cov_cav_haz <- 0.492; label("Log hazard ratio per unit natural-log Cavgd28 (unitless)") # Table S4, log(Cavgd28) (ug/mL): 0.492 (SE 0.168; HR 1.64)
    cov_cli_haz <- 0.169; label("Log hazard ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S4, Baseline clearance (mL/h): 0.169 (SE 0.022; HR 1.18)
    cov_wt_haz <- -0.034; label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table S4, Body weight (kg): -0.034 (SE 0.007; HR 0.97)
    cov_tumsz_haz <- -0.003; label("Log hazard ratio per cm of baseline tumour size (1/cm)") # Table S4, Baseline tumor size (cm): -0.003 (SE 0.013; HR 1.00)
    cov_tnm_m1c_haz <- 0.121; label("Log hazard ratio for M-stage M1c versus M0/M1a/M1b (unitless)") # Table S4, M-stage (M1C:M0/M1A/M1B): 0.121 (SE 0.240; HR 1.13)
    cov_race_japanese_haz <- 0.097; label("Log hazard ratio for Japanese versus non-Japanese (unitless)") # Table S4, Ethnicity (Japanese:non-Japanese): 0.097 (SE 0.385; HR 1.10)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    tumsz_cm <- TUMSZ / 10

    # Linear predictor against the all-zero reference patient. Only
    # differences in lhr between two covariate settings are meaningful.
    lhr <- cov_ecog_ge1_haz * ECOG_GE1 +
      cov_sex_male_haz * (1 - SEXF) +
      cov_prior_ipi_haz * PRIOR_IPI +
      cov_prior_systemic_haz * PRIOR_SYSTEMIC +
      cov_ldhr_haz * log(LDHR) +
      cov_age_haz * AGE +
      cov_cav_haz * log(CAV) +
      cov_cli_haz * cli_mlh +
      cov_wt_haz * WT +
      cov_tumsz_haz * tumsz_cm +
      cov_tnm_m1c_haz * TNM_M1C +
      cov_race_japanese_haz * RACE_JAPANESE

    hr <- exp(lhr)
  })
}
