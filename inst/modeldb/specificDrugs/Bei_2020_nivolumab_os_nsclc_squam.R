Bei_2020_nivolumab_os_nsclc_squam <- function() {
  description <- paste0(
    "Cox proportional-hazards exposure-response model (Bei 2020) for death ",
    "(overall survival) in previously treated squamous non-small-cell lung ",
    "cancer with nivolumab monotherapy, refitted after adding Japanese ",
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
    TUM_STAGE_IV = list(
      description = "Overall disease stage IV indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage II, III or IIIB)",
      notes = "Printed as 'Disease stage (IV:II/III/IIIB)'.",
      source_name = "Disease stage"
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
    disease_state = "Previously treated advanced squamous NSCLC (CheckMate 003, 017 and 063 plus the Japanese ONO-4538-05 / CA209-131)",
    dose_range = "Nivolumab 0.1-10 mg/kg IV every 2 weeks (dose-ranging CA209-003) and 3 mg/kg every 2 weeks (phase 2/3 studies)",
    regions = "Global CheckMate studies plus the Japanese regional study ONO-4538-05 (CA209-131)",
    notes = "Squamous NSCLC overall-survival Cox model. The overall-survival and ORR models together drew on 1749 patients, 134 of them Japanese (Methods, as corrected by the 2021 correction); the per-tumour count is not printed."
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
    cov_ecog_ge1_haz <- 0.627; label("Log hazard ratio for ECOG performance status >= 1 versus 0 (unitless)") # Table S4, ECOG PS (>0:0): 0.627 (SE 0.195; HR 1.87)
    cov_sex_male_haz <- -0.176; label("Log hazard ratio for male versus female (unitless)") # Table S4, Sex (male:female): -0.176 (SE 0.185; HR 0.84)
    cov_tum_stage_iv_haz <- -0.001; label("Log hazard ratio for disease stage IV versus II/III/IIIB (unitless)") # Table S4, Disease stage (IV:II/III/IIIB): -0.001 (SE 0.190; HR 1.00)
    cov_line_2l_haz <- -0.033; label("Log hazard ratio for second line versus later lines (unitless)") # Table S4, Line of therapy (2nd:>2nd): -0.033 (SE 0.199; HR 0.97)
    cov_pdl1_tum_pos_haz <- 0.044; label("Log hazard ratio for PD-L1 positive versus negative (unitless)") # Table S4, PD-L1 expression level (positive:negative): 0.044 (SE 0.165; HR 1.05)
    cov_pdl1_tum_missing_haz <- 0.165; label("Log hazard ratio for PD-L1 unknown versus negative (unitless)") # Table S4, PD-L1 expression level (unknown:negative): 0.165 (SE 0.210; HR 1.18)
    cov_smoke_unknown_haz <- 0.216; label("Log hazard ratio for unknown smoking status versus never smoker (unitless)") # Table S4, Smoking (unknown:never): 0.216 (SE 0.233; HR 1.24)
    cov_smoke_ever_haz <- 0.144; label("Log hazard ratio for current or former smoker versus never smoker (unitless)") # Table S4, Smoking (yes:never): 0.144 (SE 0.224; HR 1.16)
    cov_ldhr_haz <- 0.91; label("Log hazard ratio per unit natural-log LDH/ULN (unitless)") # Table S4, log(LDH/LDH_ULN): 0.910 (SE 0.174; HR 2.48)
    cov_age_haz <- 0.004; label("Log hazard ratio per year of age (1/year)") # Table S4, Age (year): 0.004 (SE 0.009; HR 1.00)
    cov_cav_haz <- -0.243; label("Log hazard ratio per unit natural-log Cavgd28 (unitless)") # Table S4, log(Cavgd28) (ug/mL): -0.243 (SE 0.188; HR 0.79)
    cov_cli_haz <- 0.048; label("Log hazard ratio per mL/h of baseline nivolumab clearance (1/(mL/h))") # Table S4, Baseline clearance (mL/h): 0.048 (SE 0.018; HR 1.05)
    cov_wt_haz <- -0.013; label("Log hazard ratio per kg of baseline body weight (1/kg)") # Table S4, Body weight (kg): -0.013 (SE 0.005; HR 0.99)
    cov_alb_haz <- -0.558; label("Log hazard ratio per g/dL of baseline albumin (dL/g)") # Table S4, Baseline albumin (g/dL): -0.558 (SE 0.154; HR 0.57)
    cov_tumsz_haz <- 0.001; label("Log hazard ratio per mm of baseline tumour burden (1/mm)") # Table S4, Baseline tumor burden (mm): 0.001 (SE 0.001; HR 1.00)
    cov_race_japanese_haz <- -0.349; label("Log hazard ratio for Japanese versus non-Japanese (unitless)") # Table S4, Ethnicity (Japanese:non-Japanese): -0.349 (SE 0.254; HR 0.71)
  })

  model({
    # Unit conversions and derived indicators: canonical covariate
    # columns -> the units and levels the table prints.
    cli_mlh <- CLI * 1000
    alb_gdl <- ALB / 10
    smoke_ever <- 1 - SMOKE_NEVER - SMOKE_UNKNOWN

    # Linear predictor against the all-zero reference patient. Only
    # differences in lhr between two covariate settings are meaningful.
    lhr <- cov_ecog_ge1_haz * ECOG_GE1 +
      cov_sex_male_haz * (1 - SEXF) +
      cov_tum_stage_iv_haz * TUM_STAGE_IV +
      cov_line_2l_haz * LINE_2L +
      cov_pdl1_tum_pos_haz * PDL1_TUM_POS +
      cov_pdl1_tum_missing_haz * PDL1_TUM_MISSING +
      cov_smoke_unknown_haz * SMOKE_UNKNOWN +
      cov_smoke_ever_haz * smoke_ever +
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
