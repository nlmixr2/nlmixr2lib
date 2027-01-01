Laffont_2022_buprenorphine_dropout <- function() {
  description <- paste(
    "Gompertz time-to-event model of treatment discontinuation (dropout) in",
    "adults with moderate-to-severe opioid use disorder receiving monthly",
    "subcutaneous extended-release buprenorphine (BUP-XR, SUBLOCADE) or",
    "placebo in the pivotal phase 3 study NCT02357901 (489 participants).",
    "BUP-XR: hazard(t) = beta0 * beta1[craving category] * beta2^RACE_BLACK",
    "* exp(-ke * t). Placebo: the same form with its own beta0, craving",
    "multipliers and ke, times (AGE/38)^beta3 and beta4^(SCORE_CGIS <= 3).",
    "The craving category is the last observed Opioid Craving VAS category",
    "carried forward (0, 1-5, 6-20, >20 mm), supplied as a time-varying",
    "covariate; craving above 20 mm raises the hazard about 3-fold over",
    "craving of 1-5 mm. Active treatment (300/100 or 300/300 mg) enters as",
    "one group because the two regimens had similar dropout. Survival =",
    "exp(-cumhaz)."
  )
  reference <- paste(
    "Laffont CM, Ngaimisi E, Gopalakrishnan M, Ivaturi V, Young M,",
    "Greenwald MK, Heidbreder C (2022). Buprenorphine exposure levels to",
    "optimize treatment outcomes in opioid use disorder. Front Pharmacol.",
    "13:1052113. doi:10.3389/fphar.2022.1052113.",
    "Parameter estimates from Table 4; model equations from the",
    "Supplementary Material ('Modeling of dropout (Phase 3 study)').",
    "Sister models from the same paper:",
    "modellib('Laffont_2022_buprenorphine_opioidUse'),",
    "modellib('Laffont_2022_buprenorphine_craving'),",
    "modellib('Laffont_2022_buprenorphine_hydromorphoneReinforcement')."
  )
  vignette <- "Laffont_2022_buprenorphine"

  units <- list(
    time = "day",
    dosing = "N/A (time-to-event model; no dosing compartment)",
    concentration = "N/A (survival probability output)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of treatment discontinuation",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    OPIOID_CRAVING_CAT = list(
      description = "Last observed current-craving category on the 0-100 mm Opioid Craving VAS, carried forward: 1 = 0 mm, 2 = 1-5 mm, 3 = 6-20 mm, 4 = >20 mm.",
      units = "(categorical)",
      type = "categorical",
      reference_category = "1 (0 mm, no craving)",
      notes = "Time-varying, last observation carried forward from the start of the trial (Methods 2.4; Supplementary Material). Same coding as the `opioid_craving_cat` endpoint of Laffont_2022_buprenorphine_craving, so a simulated category can be fed in directly. Multiplies the hazard by 0.869 / 1.29 / 2.60 (BUP-XR) or 0.472 / 0.534 / 1.72 (placebo) for categories 2 / 3 / 4 (Table 4).",
      source_name = "Craving LOCF"
    ),
    RACE_BLACK = list(
      description = "Self-identified Black / African American race (1 = yes, 0 = otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (other participants, mainly White)",
      notes = "Multiplies the hazard by 0.602 in both treatment groups ('baseline hazard reduced by approximately 40% in African Americans', Results).",
      source_name = "RACE"
    ),
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power model (AGE/38)^-1.64 on the placebo hazard only (38 years = cohort median; Supplementary Material). Age was not a significant predictor under BUP-XR.",
      source_name = "Age"
    ),
    SCORE_CGIS = list(
      description = "Clinical Global Impression - Severity score at baseline (1 = normal, 7 = among the most extremely ill).",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only as the dichotomy SCORE_CGIS <= 3 (normal, borderline or mildly ill), which multiplies the placebo hazard by 3.86 (Table 4); moderately to severely ill placebo participants (>= 4) stayed in the trial longer (Results). Missing in 5-12% of participants per arm (Supplementary Table S3); the paper does not say how missing values were handled.",
      source_name = "CGI-S <= 3"
    ),
    PLACEBO = list(
      description = "Placebo-treated participant = 1; BUP-XR-treated participant (300/100 or 300/300 mg) = 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (BUP-XR)",
      notes = "Selects the placebo baseline hazard, craving multipliers and hazard-decline rate, and switches on the placebo-only age and CGI-S effects (Table 4). Active treatment replaces buprenorphine concentration as the covariate because dropout was similar between the two BUP-XR regimens (Methods 2.4).",
      source_name = "TRT / PBO"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 489L,
    n_studies = 1L,
    age_range = "18-65 years",
    age_mean = "300/100 mg 40.4 (SD 11.2), 300/300 mg 39.3 (SD 11.0), placebo 39.2 (SD 11.0) years",
    sex_female_pct = 33.6,
    race_ethnicity = c(White = 71.3, `Black/African American` = 26.1, Other = 2.0),
    disease_state = "Treatment-seeking adults with moderate-to-severe opioid use disorder (DSM-5); average reported opioid use 11-12 years.",
    dose_range = "BUP-XR 300/300 mg, 300/100 mg, or placebo every 4 weeks for 24 weeks (six injections).",
    regions = "USA",
    notes = "Phase 3 study NCT02357901 (Haight 2019); 194 (300/100 mg), 196 (300/300 mg) and 99 (placebo) participants after excluding one non-compliant site. Observed dropout 33-34% with BUP-XR and 64% with placebo (Results). Baseline characteristics in Supplementary Table S3."
  )

  ini({
    # Baseline hazard and its exponential decrease (Gompertz), by treatment
    lhaz_base_drug <- log(0.00459); label("Baseline dropout hazard beta0 with BUP-XR (1/day)") # Table 4 'beta0,TRT' = 0.00459 (RSE 17%)
    lhaz_base_placebo <- log(0.0102); label("Baseline dropout hazard beta0 with placebo (1/day)") # Table 4 'beta0,PBO' = 0.0102 (RSE 35%)
    lkdecay_haz_drug <- log(0.00763); label("Rate of exponential decrease of the hazard with BUP-XR (1/day)") # Table 4 'ke TRT' = 0.00763 (RSE 22%)
    lkdecay_haz_placebo <- log(0.00895); label("Rate of exponential decrease of the hazard with placebo (1/day)") # Table 4 'ke PBO' = 0.00895 (RSE 37%)

    # Craving (LOCF) hazard multipliers, category 1 (0 mm) = 1
    cov_opioid_craving_cat2_haz_drug <- 0.869; label("Hazard multiplier for craving 1-5 mm vs 0 mm with BUP-XR (unitless)") # Table 4 'beta1,TRT 2' = 0.869 (RSE 23%)
    cov_opioid_craving_cat3_haz_drug <- 1.29; label("Hazard multiplier for craving 6-20 mm vs 0 mm with BUP-XR (unitless)") # Table 4 'beta1,TRT 3' = 1.29 (RSE 28%)
    cov_opioid_craving_cat4_haz_drug <- 2.60; label("Hazard multiplier for craving >20 mm vs 0 mm with BUP-XR (unitless)") # Table 4 'beta1,TRT 4' = 2.60 (RSE 26%)
    cov_opioid_craving_cat2_haz_placebo <- 0.472; label("Hazard multiplier for craving 1-5 mm vs 0 mm with placebo (unitless)") # Table 4 'beta1,PBO 2' = 0.472 (RSE 37%)
    cov_opioid_craving_cat3_haz_placebo <- 0.534; label("Hazard multiplier for craving 6-20 mm vs 0 mm with placebo (unitless)") # Table 4 'beta1,PBO 3' = 0.534 (RSE 43%)
    cov_opioid_craving_cat4_haz_placebo <- 1.72; label("Hazard multiplier for craving >20 mm vs 0 mm with placebo (unitless)") # Table 4 'beta1,PBO 4' = 1.72 (RSE 32%)

    # Other covariate effects on the hazard
    cov_race_black_haz <- 0.602; label("Hazard multiplier for African Americans, both groups (unitless)") # Table 4 'beta2' = 0.602 (RSE 19%)
    cov_age_haz_placebo <- -1.64; label("Power exponent of AGE/38 on the placebo hazard (unitless)") # Table 4 'beta3,PBO' = -1.64 (RSE 27%)
    cov_score_cgis_haz_placebo <- 3.86; label("Hazard multiplier for CGI-S <= 3 vs >= 4 with placebo (unitless)") # Table 4 'beta4,PBO' = 3.86 (RSE 27%)
  })

  model({
    haz0 <- exp(lhaz_base_drug) * (1 - PLACEBO) + exp(lhaz_base_placebo) * PLACEBO
    kdecay_haz <- exp(lkdecay_haz_drug) * (1 - PLACEBO) + exp(lkdecay_haz_placebo) * PLACEBO

    # beta1^(Craving LOCF): one multiplier per category and group,
    # category 1 (0 mm) = 1
    hr_craving <- 1
    if (OPIOID_CRAVING_CAT == 2) hr_craving <- cov_opioid_craving_cat2_haz_drug * (1 - PLACEBO) + cov_opioid_craving_cat2_haz_placebo * PLACEBO
    if (OPIOID_CRAVING_CAT == 3) hr_craving <- cov_opioid_craving_cat3_haz_drug * (1 - PLACEBO) + cov_opioid_craving_cat3_haz_placebo * PLACEBO
    if (OPIOID_CRAVING_CAT == 4) hr_craving <- cov_opioid_craving_cat4_haz_drug * (1 - PLACEBO) + cov_opioid_craving_cat4_haz_placebo * PLACEBO

    # Placebo-only effects: age power model and CGI-S <= 3
    cgis_le3 <- 0
    if (SCORE_CGIS <= 3) cgis_le3 <- 1
    hr_placebo <- (AGE / 38)^(cov_age_haz_placebo * PLACEBO) *
      cov_score_cgis_haz_placebo^(cgis_le3 * PLACEBO)

    hazard <- haz0 * hr_craving * cov_race_black_haz^RACE_BLACK * hr_placebo *
      exp(-kdecay_haz * t)
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)
  })
}
