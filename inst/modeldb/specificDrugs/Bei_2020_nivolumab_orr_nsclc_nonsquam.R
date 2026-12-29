Bei_2020_nivolumab_orr_nsclc_nonsquam <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model (Bei 2020) for the ",
    "probability of objective response in previously treated non-squamous ",
    "non-small-cell lung cancer with nivolumab monotherapy, refitted after ",
    "adding Japanese patients to the global BMS exposure-response data. ",
    "Exposure enters as the nivolumab average concentration over the first 28 ",
    "days (Cavgd28; CAV, ug/mL, natural log). NO INTERCEPT IS PRINTED ",
    "anywhere in the paper or its supplement, so the model returns the ",
    "RELATIVE log-odds lor and the odds ratio odds_ratio = exp(lor) against a ",
    "reference patient with every covariate term at zero; only ratios between ",
    "two covariate settings (for example 240 mg versus 3 mg/kg every 2 weeks ",
    "in the same patient) are meaningful, and an absolute probability needs ",
    "an intercept the user supplies. No ODE, no PK layer (exposure and ",
    "baseline clearance are data from modellib('Bajaj_2017_nivolumab')), no ",
    "random effect and no residual error."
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
    TUM_EGFR_MUT = list(
      description = "Tumour EGFR-mutant indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (EGFR mutant) is the paper's reference level",
      notes = "EGFR-mutant tumours are the reference: the wild-type term is applied to 1 - TUM_EGFR_MUT - TUM_EGFR_MUT_MISSING.",
      source_name = "EGFR mutation status"
    ),
    TUM_EGFR_MUT_MISSING = list(
      description = "Tumour EGFR status unknown indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (EGFR status known)",
      notes = "Printed as 'EGFR mutation status (unknown:mutant)'. Set TUM_EGFR_MUT = 0 when TUM_EGFR_MUT_MISSING = 1.",
      source_name = "EGFR mutation status"
    ),
    LINE_2L = list(
      description = "Second-line-therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (third line or later in these cohorts)",
      notes = "Printed as 'Line of therapy (2nd:>2nd)'. The NSCLC cohorts (CheckMate 017, 057, 063, ONO-4538-05 / -06) enrolled previously treated patients only, so 0 means third line or later.",
      source_name = "Line of therapy"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Printed as 'Performance score (>0:0)', 'ECOG PS (>0:0)' or 'ECOG (>0:0)'.",
      source_name = "Performance status"
    ),
    PDL1_TUM_POS = list(
      description = "Baseline tumour PD-L1 positive indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PD-L1 negative when PDL1_TUM_MISSING is also 0)",
      notes = "Printed as 'PD-L1 expression level (positive:negative)'. Set to 0 when PD-L1 status is unknown.",
      source_name = "PD-L1 expression level"
    ),
    PDL1_TUM_MISSING = list(
      description = "Baseline tumour PD-L1 status unknown indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (PD-L1 status known)",
      notes = "Printed as 'PD-L1 expression level (unknown:negative)'.",
      source_name = "PD-L1 expression level"
    ),
    SMOKE_NEVER = list(
      description = "Never-smoker indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (current or former smoker)",
      notes = "Printed as 'Smoking (never:current/former)'.",
      source_name = "Smoking"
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
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply in the canonical g/L; the model divides by 10 because the coefficient is printed per g/dL ('Baseline albumin (g/dL)').",
      source_name = "Baseline albumin"
    ),
    TUMSZ = list(
      description = "Baseline tumour burden (sum of target-lesion diameters)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Per mm as printed ('Baseline tumor burden (mm)').",
      source_name = "Baseline tumor burden"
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
    disease_state = "Previously treated advanced non-squamous NSCLC (CheckMate 003 and 057 plus the Japanese ONO-4538-06 / CA209-132)",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (dose-ranging CA209-003) and 3 mg/kg every 2 weeks (phase 2/3 studies)",
    regions = "Global CheckMate studies plus the Japanese regional study ONO-4538-06 (CA209-132)",
    notes = "Non-squamous NSCLC ORR logistic model. The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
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
    cov_cav_logit <- 0.19; label("Log odds ratio per unit natural-log Cavgd28 (unitless)") # Table S5, log(Cavgd28) (ug/mL): 0.190 (SE 0.340; OR 1.21)
    cov_sex_male_logit <- 0.14; label("Log odds ratio for male versus female (unitless)") # Table S5, Sex (male:female): 0.140 (SE 0.314; OR 1.15)
    cov_tum_egfr_mut_missing_logit <- 0.518; label("Log odds ratio for EGFR status unknown versus EGFR mutant (unitless)") # Table S5, EGFR mutant status (unknown:mutant): 0.518 (SE 0.538; OR 1.68)
    cov_tum_egfr_wildtype_logit <- 0.228; label("Log odds ratio for EGFR wild type versus EGFR mutant (unitless)") # Table S5, EGFR mutant status (wild type:mutant): 0.228 (SE 0.514; OR 1.26)
    cov_line_2l_logit <- 0.786; label("Log odds ratio for second line versus later lines (unitless)") # Table S5, Line of therapy (2nd:>2nd): 0.786 (SE 0.341; OR 2.19)
    cov_ecog_ge1_logit <- 0.022; label("Log odds ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S5, ECOG (>0:0): 0.022 (SE 0.297; OR 1.02)
    cov_pdl1_tum_pos_logit <- 1.438; label("Log odds ratio for PD-L1 positive versus negative (unitless)") # Table S5, PD-L1 expression level (positive:negative): 1.438 (SE 0.322; OR 4.21)
    cov_pdl1_tum_missing_logit <- 0.658; label("Log odds ratio for PD-L1 unknown versus negative (unitless)") # Table S5, PD-L1 expression level (unknown:negative): 0.658 (SE 0.412; OR 1.93)
    cov_smoke_never_logit <- -1.122; label("Log odds ratio for never smoker versus current or former smoker (unitless)") # Table S5, Smoking (never:current/former): -1.122 (SE 0.450; OR 0.33)
    cov_ldhr_logit <- -0.59; label("Log odds ratio per unit natural-log LDH/ULN (unitless)") # Table S5, log(LDH/LDH_ULN): -0.590 (SE 0.365; OR 0.55)
    cov_age_logit <- -0.001; label("Log odds ratio per year of age (1/year)") # Table S5, Age (years): -0.001 (SE 0.014; OR 1.00)
    cov_cli_logit <- -0.14; label("Log odds ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S5, Baseline clearance (mL/hr): -0.140 (SE 0.052; OR 0.87)
    cov_wt_logit <- 0.025; label("Log odds ratio per kg of baseline body weight (1/kg)") # Table S5, Body weight (kg): 0.025 (SE 0.011; OR 1.02)
    cov_alb_logit <- -0.133; label("Log odds ratio per g/dL of baseline albumin (dL/g)") # Table S5, Baseline albumin (g/dL): -0.133 (SE 0.297; OR 0.88)
    cov_tumsz_logit <- 0.006; label("Log odds ratio per mm of baseline tumour burden (1/mm)") # Table S5, Baseline tumor burden (mm): 0.006 (SE 0.003; OR 1.01)
    cov_race_japanese_logit <- 0.483; label("Log odds ratio for Japanese versus non-Japanese (unitless)") # Table S5, Ethnicity (Japanese:non-Japanese): 0.483 (SE 0.444; OR 1.62)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    alb_gdl <- ALB / 10
    egfr_wildtype <- 1 - TUM_EGFR_MUT - TUM_EGFR_MUT_MISSING

    # Linear predictor against the all-zero reference patient. Only
    # differences in lor between two covariate settings are meaningful.
    lor <- cov_cav_logit * log(CAV) +
      cov_sex_male_logit * (1 - SEXF) +
      cov_tum_egfr_mut_missing_logit * TUM_EGFR_MUT_MISSING +
      cov_tum_egfr_wildtype_logit * egfr_wildtype +
      cov_line_2l_logit * LINE_2L +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_pdl1_tum_pos_logit * PDL1_TUM_POS +
      cov_pdl1_tum_missing_logit * PDL1_TUM_MISSING +
      cov_smoke_never_logit * SMOKE_NEVER +
      cov_ldhr_logit * log(LDHR) +
      cov_age_logit * AGE +
      cov_cli_logit * cli_mlh +
      cov_wt_logit * WT +
      cov_alb_logit * alb_gdl +
      cov_tumsz_logit * TUMSZ +
      cov_race_japanese_logit * RACE_JAPANESE

    odds_ratio <- exp(lor)
  })
}
