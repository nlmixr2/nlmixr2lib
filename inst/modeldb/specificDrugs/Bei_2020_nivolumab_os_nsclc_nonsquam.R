Bei_2020_nivolumab_os_nsclc_nonsquam <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-response model (Bei 2020) for death ",
    "(overall survival) in previously treated non-squamous non-small-cell ",
    "lung cancer with nivolumab monotherapy, refitted after adding Japanese ",
    "patients to the global BMS exposure-response data. Exposure enters as ",
    "the natural log of the nivolumab average concentration over the first 28 ",
    "days (Cavgd28; CAV, ug/mL). The model returns the RELATIVE hazard hr = ",
    "exp(lhr) against a reference patient with every covariate term at zero. ",
    "NO BASELINE HAZARD IS ENCODED: the semiparametric Cox fit leaves h0(t) ",
    "unspecified, so only ratios of hr between two covariate settings are ",
    "meaningful. No ODE, no PK layer (exposure and baseline clearance are ",
    "data from modellib('Bajaj_2017_nivolumab')), no random effect and no ",
    "residual error."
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
    notes = "Non-squamous NSCLC overall-survival Cox model. The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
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
    cov_ecog_ge1_haz <- 0.203; label("Log hazard ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S4, ECOG PS (>0:0): 0.203 (SE 0.150; HR 1.23)
    cov_sex_male_haz <- -0.044; label("Log hazard ratio for male versus female (unitless)") # Table S4, sex (male:female): -0.044 (SE 0.144; HR 0.96)
    cov_tum_egfr_mut_missing_haz <- -0.173; label("Log hazard ratio for EGFR status unknown versus EGFR mutant (unitless)") # Table S4, EGFR mutation status (unknown:mutant): -0.173 (SE 0.215; HR 0.84)
    cov_tum_egfr_wildtype_haz <- -0.199; label("Log hazard ratio for EGFR wild type versus EGFR mutant (unitless)") # Table S4, EGFR mutation status (wild type:mutant): -0.199 (SE 0.204; HR 0.82)
    cov_line_2l_haz <- -0.495; label("Log hazard ratio for second line versus later lines (unitless)") # Table S4, Line of therapy (2nd:>2nd): -0.495 (SE 0.150; HR 0.61)
    cov_pdl1_tum_pos_haz <- -0.424; label("Log hazard ratio for PD-L1 positive versus negative (unitless)") # Table S4, PD-L1 expression level (positive:negative): -0.424 (SE 0.146; HR 0.65)
    cov_pdl1_tum_missing_haz <- 0.165; label("Log hazard ratio for PD-L1 unknown versus negative (unitless)") # Table S4, PD-L1 expression level (unknown:negative): 0.165 (SE 0.165; HR 1.18)
    cov_smoke_never_haz <- 0.08; label("Log hazard ratio for never smoker versus current or former smoker (unitless)") # Table S4, Smoking (never:current/former): 0.080 (SE 0.164; HR 1.08)
    cov_ldhr_haz <- 0.931; label("Log hazard ratio per unit natural-log LDH/ULN (unitless)") # Table S4, log(LDH/LDH_ULN): 0.931 (SE 0.144; HR 2.54)
    cov_age_haz <- 0.006; label("Log hazard ratio per year of age (1/year)") # Table S4, Age (year): 0.006 (SE 0.007; HR 1.01)
    cov_cav_haz <- -0.006; label("Log hazard ratio per unit natural-log Cavgd28 (unitless)") # Table S4, log(Cavgd28) (ug/mL): -0.006 (SE 0.160; HR 0.99)
    cov_cli_haz <- 0.165; label("Log hazard ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S4, Baseline clearance (mL/h): 0.165 (SE 0.023; HR 1.18)
    cov_wt_haz <- -0.024; label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table S4, Body weight (kg): -0.024 (SE 0.005; HR 0.98)
    cov_alb_haz <- -0.399; label("Log hazard ratio per g/dL of baseline albumin (dL/g)") # Table S4, Baseline albumin (g/dL): -0.399 (SE 0.148; HR 0.67)
    cov_tumsz_haz <- -0.003; label("Log hazard ratio per mm of baseline tumour burden (1/mm)") # Table S4, Baseline tumor burden (mm): -0.003 (SE 0.001; HR 1.00)
    cov_race_japanese_haz <- -0.452; label("Log hazard ratio for Japanese versus non-Japanese (unitless)") # Table S4, Ethnicity (Japanese:non-Japanese): -0.452 (SE 0.215; HR 0.64)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    alb_gdl <- ALB / 10
    egfr_wildtype <- 1 - TUM_EGFR_MUT - TUM_EGFR_MUT_MISSING

    # Linear predictor against the all-zero reference patient. Only
    # differences in lhr between two covariate settings are meaningful.
    lhr <- cov_ecog_ge1_haz * ECOG_GE1 +
      cov_sex_male_haz * (1 - SEXF) +
      cov_tum_egfr_mut_missing_haz * TUM_EGFR_MUT_MISSING +
      cov_tum_egfr_wildtype_haz * egfr_wildtype +
      cov_line_2l_haz * LINE_2L +
      cov_pdl1_tum_pos_haz * PDL1_TUM_POS +
      cov_pdl1_tum_missing_haz * PDL1_TUM_MISSING +
      cov_smoke_never_haz * SMOKE_NEVER +
      cov_ldhr_haz * log(LDHR) +
      cov_age_haz * AGE +
      cov_cav_haz * log(CAV) +
      cov_cli_haz * cli_mlh +
      cov_wt_haz * WT +
      cov_alb_haz * alb_gdl +
      cov_tumsz_haz * TUMSZ +
      cov_race_japanese_haz * RACE_JAPANESE

    hr <- exp(lhr)
  })
}
