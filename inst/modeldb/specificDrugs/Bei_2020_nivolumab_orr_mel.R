Bei_2020_nivolumab_orr_mel <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model (Bei 2020) for the ",
    "probability of objective response in advanced melanoma with nivolumab ",
    "monotherapy, refitted after adding Japanese patients to the global BMS ",
    "exposure-response data. Exposure enters as the nivolumab average ",
    "concentration over the first 28 days (Cavgd28; CAV, ug/mL, natural log). ",
    "NO INTERCEPT IS PRINTED anywhere in the paper or its supplement, so the ",
    "model returns the RELATIVE log-odds lor and the odds ratio odds_ratio = ",
    "exp(lor) against a reference patient with every covariate term at zero; ",
    "only ratios between two covariate settings (for example 240 mg versus 3 ",
    "mg/kg every 2 weeks in the same patient) are meaningful, and an absolute ",
    "probability needs an intercept the user supplies. No ODE, no PK layer ",
    "(exposure and baseline clearance are data from ",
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
    "changes). Coefficients are transcribed from Supplementary Table S5. The ",
    "Cavgd28 exposures and baseline clearances came from the nivolumab ",
    "population PK model packaged as modellib('Bajaj_2017_nivolumab')."
  )
  vignette <- "Bei_2020_nivolumab_japanese_flat_dose"
  units <- list(
    time = "n/a (logistic regression of a binary outcome over the study; no time axis)",
    dosing = "n/a (no dose events; exposure enters as the CAV data column)",
    concentration = "odds_ratio (odds ratio of the event against the all-zero reference patient, unitless; also lor, the log odds ratio)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted nivolumab average serum concentration over the first 28 days (Cavgd28)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Cavgd28 = AUC(0-28 days) / 28, i.e. the time-averaged concentration over the first two every-2-weeks doses, from the maximum a posteriori individual parameters of the nivolumab population PK model (Bajaj 2017 lineage; Methods). Enters on the NATURAL-LOG scale, uncentred (Methods: 'The E-R analyses used log-transformed Cavgd28'). Japanese geometric means 32.5 ug/mL at 3 mg/kg every 2 weeks and 44.6 ug/mL at 240 mg every 2 weeks (Table 1).",
      source_name = "Cavgd28"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female) is the paper's reference; the male level (SEXF = 0) carries the coefficient",
      notes = "Printed as 'Sex (male:female)'; applied as the coefficient times (1 - SEXF).",
      source_name = "Sex"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Printed as 'Performance score (>0:0)', 'ECOG PS (>0:0)' or 'ECOG (>0:0)'.",
      source_name = "Performance status"
    ),
    PRIOR_IPI = list(
      description = "Prior anti-CTLA-4 (ipilimumab) treatment indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior anti-CTLA-4)",
      notes = "Printed as 'Prior anti-CTLA-4 treatment (yes:no)'; in the melanoma studies pooled here (CheckMate 037 enrolled patients after ipilimumab) the anti-CTLA-4 agent is ipilimumab.",
      source_name = "Prior anti-CTLA-4 treatment"
    ),
    TUM_BRAF_MUT = list(
      description = "Tumour BRAF-mutant indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (BRAF mutant) is the paper's reference level",
      notes = "BRAF-mutant tumours are the reference: the wild-type term is applied to 1 - TUM_BRAF_MUT - TUM_BRAF_MUT_MISSING.",
      source_name = "BRAF mutant status"
    ),
    TUM_BRAF_MUT_MISSING = list(
      description = "Tumour BRAF status unknown indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (BRAF status known)",
      notes = "Printed as 'BRAF mutant status (unknown:mutant)'. Set TUM_BRAF_MUT = 0 when TUM_BRAF_MUT_MISSING = 1.",
      source_name = "BRAF mutant status"
    ),
    TUMSZ = list(
      description = "Baseline tumour size (sum of target-lesion diameters)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in mm; the model divides by 10 because the coefficient is printed per cm ('Baseline tumor size (cm)').",
      source_name = "Baseline tumor size"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per year, uncentred.",
      source_name = "Age"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear on the logit / log-hazard, per kg, uncentred.",
      source_name = "Body weight"
    ),
    LDHR = list(
      description = "Baseline serum lactate dehydrogenase divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as its natural log (printed 'log(LDH/LDH_ULN)'), so a patient at the upper limit of normal contributes nothing.",
      source_name = "LDH/LDH_ULN"
    ),
    CLI = list(
      description = "Baseline (first-dose) posthoc nivolumab clearance from the nivolumab population PK model",
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical L/h; the model multiplies by 1000 because the coefficient is printed per mL/h ('Clearance (mL/h)' / 'Baseline clearance (mL/h)'). Linear and uncentred. The Bajaj 2017 reference-patient baseline clearance is about 9.4 mL/h (0.0094 L/h).",
      source_name = "Baseline clearance"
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
    notes = "Melanoma ORR logistic model. The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
  )

  ini({
    # ==================================================================
    # Bei 2020 Supplementary Table S5 'Variable estimates for ORR'.
    # Each row prints the estimate (log-odds scale), its SE, the RSE
    # and the odds ratio exp(estimate); the estimates are
    # transcribed as printed. No intercept (beta0 of the Methods
    # equation) is printed, so none is encoded; see the vignette.
    # No IIV, no residual error and no observation endpoint.
    # ==================================================================
    cov_cav_logit <- -0.304; label("Log odds ratio per unit natural-log Cavgd28 (unitless)") # Table S5, log(Cavgd28) (ug/mL): -0.304 (SE 0.301; OR 0.74)
    cov_sex_male_logit <- -0.026; label("Log odds ratio for male versus female (unitless)") # Table S5, Sex (male:female): -0.026 (SE 0.274; OR 0.97)
    cov_ecog_ge1_logit <- 0.02; label("Log odds ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S5, ECOG (>0 : 0): 0.020 (SE 0.279; OR 1.02)
    cov_prior_ipi_logit <- -0.249; label("Log odds ratio for prior anti-CTLA-4 treatment (unitless)") # Table S5, Prior anti-CTLA-4 Ttreatment (yes:no): -0.249 (SE 0.292; OR 0.78)
    cov_tum_braf_mut_missing_logit <- -0.761; label("Log odds ratio for BRAF status unknown versus BRAF mutant (unitless)") # Table S5, BRAF mutant status (unknown:mutant): -0.761 (SE 0.613; OR 0.47)
    cov_tum_braf_wildtype_logit <- -0.348; label("Log odds ratio for BRAF wild type versus BRAF mutant (unitless)") # Table S5, BRAF mutant status (wild-type:mutant): -0.348 (SE 0.484; OR 0.71)
    cov_tumsz_logit <- -0.015; label("Log odds ratio per cm of baseline tumour size (1/cm)") # Table S5, Baseline tumor size (cm): -0.015 (SE 0.022; OR 0.98)
    cov_age_logit <- 0.006; label("Log odds ratio per year of age (1/year)") # Table S5, Age (years): 0.006 (SE 0.009; OR 1.01)
    cov_wt_logit <- 0.029; label("Log odds ratio per kg of baseline body weight (1/kg)") # Table S5, Body weight (kg): 0.029 (SE 0.009; OR 1.03)
    cov_ldhr_logit <- -0.4; label("Log odds ratio per unit natural-log LDH/ULN (unitless)") # Table S5, log(LDH/LDH_ULN): -0.400 (SE 0.281; OR 0.67)
    cov_cli_logit <- -0.176; label("Log odds ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S5, Baseline clearance (mL/hr): -0.176 (SE 0.047; OR 0.84)
    cov_tnm_m1c_logit <- -0.181; label("Log odds ratio for M-stage M1c versus M0/M1a/M1b (unitless)") # Table S5, M-stage (M1C:M0/M1A/M1B): -0.181 (SE 0.260; OR 0.83)
    cov_race_japanese_logit <- -0.494; label("Log odds ratio for Japanese versus non-Japanese (unitless)") # Table S5, Ethnicity (Japanese:non-Japanese): -0.494 (SE 0.514; OR 0.61)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    tumsz_cm <- TUMSZ / 10
    braf_wildtype <- 1 - TUM_BRAF_MUT - TUM_BRAF_MUT_MISSING

    # Linear predictor against the all-zero reference patient. Only
    # differences in lor between two covariate settings are meaningful.
    lor <- cov_cav_logit * log(CAV) +
      cov_sex_male_logit * (1 - SEXF) +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_prior_ipi_logit * PRIOR_IPI +
      cov_tum_braf_mut_missing_logit * TUM_BRAF_MUT_MISSING +
      cov_tum_braf_wildtype_logit * braf_wildtype +
      cov_tumsz_logit * tumsz_cm +
      cov_age_logit * AGE +
      cov_wt_logit * WT +
      cov_ldhr_logit * log(LDHR) +
      cov_cli_logit * cli_mlh +
      cov_tnm_m1c_logit * TNM_M1C +
      cov_race_japanese_logit * RACE_JAPANESE

    odds_ratio <- exp(lor)
  })
}
