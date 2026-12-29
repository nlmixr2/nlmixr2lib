Bei_2020_nivolumab_orr_nsclc_squam <- function() {
  description <- paste0(
    "Logistic-regression exposure-response model (Bei 2020) for the ",
    "probability of objective response in previously treated squamous non- ",
    "small-cell lung cancer with nivolumab monotherapy, refitted after adding ",
    "Japanese patients to the global BMS exposure-response data. Exposure ",
    "enters as the nivolumab average concentration over the first 28 days ",
    "(Cavgd28; CAV, ug/mL, natural log). NO INTERCEPT IS PRINTED anywhere in ",
    "the paper or its supplement, so the model returns the RELATIVE log-odds ",
    "lor and the odds ratio odds_ratio = exp(lor) against a reference patient ",
    "with every covariate term at zero; only ratios between two covariate ",
    "settings (for example 240 mg versus 3 mg/kg every 2 weeks in the same ",
    "patient) are meaningful, and an absolute probability needs an intercept ",
    "the user supplies. No ODE, no PK layer (exposure and baseline clearance ",
    "are data from modellib('Bajaj_2017_nivolumab')), no random effect and no ",
    "residual error."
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
    TUM_STAGE_IV = list(
      description = "Overall disease stage IV indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage II, III or IIIB)",
      notes = "Printed as 'Disease stage (IV:II/III/IIIB)'.",
      source_name = "Disease stage"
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
      reference_category = "1 (never smoker) is the paper's reference level",
      notes = "Never smoker is the reference: the ever-smoker (current or former) term is applied to 1 - SMOKE_NEVER - SMOKE_UNKNOWN.",
      source_name = "Smoking"
    ),
    SMOKE_UNKNOWN = list(
      description = "Smoking status unknown indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (smoking status known)",
      notes = "Unknown smoking history, fitted as its own level against never smokers. Set SMOKE_NEVER = 0 when SMOKE_UNKNOWN = 1.",
      source_name = "Smoking"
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
    LDHR = list(
      description = "Baseline serum lactate dehydrogenase divided by the laboratory upper limit of normal",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table S5 prints this row as 'Log-transformed baseline LDH' without the '/LDH_ULN' that every other model carries. Encoded as log(LDH / ULN) for consistency with the sibling models; log(LDH) differs from it by log(ULN), which moves only the reference patient when the ULN is common to all patients.",
      source_name = "Log-transformed baseline LDH"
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
    disease_state = "Previously treated advanced squamous NSCLC (CheckMate 003, 017 and 063 plus the Japanese ONO-4538-05 / CA209-131)",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (dose-ranging CA209-003) and 3 mg/kg every 2 weeks (phase 2/3 studies)",
    regions = "Global CheckMate studies plus the Japanese regional study ONO-4538-05 (CA209-131)",
    notes = "Squamous NSCLC ORR logistic model. The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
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
    cov_cav_logit <- 0.412; label("Log odds ratio per unit natural-log Cavgd28 (unitless)") # Table S5, log(Cavgd28) (ug/mL): 0.412 (SE 0.406; OR 1.51)
    cov_sex_male_logit <- 0.676; label("Log odds ratio for male versus female (unitless)") # Table S5, Sex (male:female): 0.676 (SE 0.442; OR 1.96)
    cov_line_2l_logit <- 0.15; label("Log odds ratio for second line versus later lines (unitless)") # Table S5, Line of therapy (2nd:>2nd): 0.150 (SE 0.412; OR 1.16)
    cov_ecog_ge1_logit <- -0.522; label("Log odds ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S5, ECOG (>0:0): -0.522 (SE 0.340; OR 0.59)
    cov_tum_stage_iv_logit <- 0.395; label("Log odds ratio for disease stage IV versus II/III/IIIB (unitless)") # Table S5, Disease stage (IV:II/III/IIIB): 0.395 (SE 0.424; OR 1.48)
    cov_pdl1_tum_pos_logit <- 0.499; label("Log odds ratio for PD-L1 positive versus negative (unitless)") # Table S5, PD-L1 expression level (positive:negative): 0.499 (SE 0.361; OR 1.65)
    cov_pdl1_tum_missing_logit <- 0.493; label("Log odds ratio for PD-L1 unknown versus negative (unitless)") # Table S5, PD-L1 expression level (unknown:negative): 0.493 (SE 0.455; OR 1.64)
    cov_smoke_unknown_logit <- 0.415; label("Log odds ratio for unknown smoking status versus never smoker (unitless)") # Table S5, row printed 'Smoking (unknown:current/former)': 0.415 (SE 0.514; OR 1.51); reference read as never smoker, see vignette
    cov_smoke_ever_logit <- 0.563; label("Log odds ratio for current or former smoker versus never smoker (unitless)") # Table S5, row printed 'Smoking (yes:never/unknown)': 0.563 (SE 0.476; OR 1.76); reference read as never smoker, see vignette
    cov_age_logit <- -0.005; label("Log odds ratio per year of age (1/year)") # Table S5, Age (yrs): -0.005 (SE 0.019; OR 0.99)
    cov_cli_logit <- -0.148; label("Log odds ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S5, Baseline clearance (mL/hr): -0.148 (SE 0.062; OR 0.86)
    cov_wt_logit <- 0.017; label("Log odds ratio per kg of baseline body weight (1/kg)") # Table S5, Body weight (kg): 0.017 (SE 0.012; OR 1.02)
    cov_alb_logit <- -0.219; label("Log odds ratio per g/dL of baseline albumin (dL/g)") # Table S5, Baseline albumin (g/dL): -0.219 (SE 0.341; OR 0.80)
    cov_tumsz_logit <- 0.001; label("Log odds ratio per mm of baseline tumour burden (1/mm)") # Table S5, Baseline tumor burden (mm): 0.001 (SE 0.003; OR 1.00)
    cov_ldhr_logit <- -0.726; label("Log odds ratio per unit natural-log LDH/ULN (unitless)") # Table S5, Log-transformed baseline LDH: -0.726 (SE 0.464; OR 0.48)
    cov_race_japanese_logit <- 0.251; label("Log odds ratio for Japanese versus non-Japanese (unitless)") # Table S5, Ethnicity (Japanese:non-Japanese): 0.251 (SE 0.511; OR 1.29)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    alb_gdl <- ALB / 10
    smoke_ever <- 1 - SMOKE_NEVER - SMOKE_UNKNOWN

    # Linear predictor against the all-zero reference patient. Only
    # differences in lor between two covariate settings are meaningful.
    lor <- cov_cav_logit * log(CAV) +
      cov_sex_male_logit * (1 - SEXF) +
      cov_line_2l_logit * LINE_2L +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_tum_stage_iv_logit * TUM_STAGE_IV +
      cov_pdl1_tum_pos_logit * PDL1_TUM_POS +
      cov_pdl1_tum_missing_logit * PDL1_TUM_MISSING +
      cov_smoke_unknown_logit * SMOKE_UNKNOWN +
      cov_smoke_ever_logit * smoke_ever +
      cov_age_logit * AGE +
      cov_cli_logit * cli_mlh +
      cov_wt_logit * WT +
      cov_alb_logit * alb_gdl +
      cov_tumsz_logit * TUMSZ +
      cov_ldhr_logit * log(LDHR) +
      cov_race_japanese_logit * RACE_JAPANESE

    odds_ratio <- exp(lor)
  })
}
