Zheng_2018_durvalumab_dropout <- function() {
  description <- paste(
    "Exponential dropout model (time to leaving the study for any reason,",
    "death included) for locally advanced or metastatic urothelial carcinoma",
    "treated with durvalumab 10 mg/kg every 2 weeks (Zheng 2018, study 1108).",
    "The constant baseline dropout hazard is multiplied by exp() of the",
    "model-predicted sum of longest diameters (SLD_PRED), its percent change",
    "from baseline, the predicted SLD-progression status at the previous scan",
    "(PROGRESSION_SLD) and the time since that progression, and by tumor-cell",
    "and immune-cell PD-L1 expression, albumin, LDH, prior chemotherapy within 3",
    "months and liver metastasis. The tumor inputs come from",
    "modellib('Zheng_2018_durvalumab_tk'); the output sur is the probability of",
    "remaining in the study.",
    sep = " "
  )
  reference <- paste(
    "Zheng Y, Narwal R, Jin C, Baverel PG, Jin X, Gupta A, Ben Y, Wang B,",
    "Mukhopadhyay P, Higgs BW, Roskos L. Population Modeling of Tumor Kinetics",
    "and Overall Survival to Identify Prognostic and Predictive Biomarkers of",
    "Efficacy for Durvalumab in Patients With Urothelial Carcinoma. Clin",
    "Pharmacol Ther. 2018;103(4):643-652. doi:10.1002/cpt.986.",
    "Final estimates and hazard equation are in Supplemental Table S2. Sister",
    "model files from the same paper: modellib('Zheng_2018_durvalumab_tk') and",
    "modellib('Zheng_2018_durvalumab_os').",
    sep = " "
  )
  vignette <- "Zheng_2018_durvalumab"

  units <- list(
    time = "week",
    dosing = "n/a (no dose events; durvalumab acts through the tumor-model covariates)",
    concentration = "probability (sur is the probability of not having dropped out, 0-1)"
  )

  compartmentData <- list(
    cumhaz_drop = list(
      analyte = "cumulative hazard of dropout",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    SLD_PRED = list(
      description = "Model-predicted sum of longest diameters of the target lesions at the record's time.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      source_name = "TS(t) (Eq. 4; Table S2)",
      notes = "Time-varying. The individual prediction of modellib('Zheng_2018_durvalumab_tk') (output tumor_size). Supply it on a fine time grid: rxode2 holds a covariate constant between records."
    ),
    TUM_SLD = list(
      description = "Observed baseline sum of longest diameters; the denominator of the predicted percent change PC(t).",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      source_name = "TS(0) = TBSL (Eq. 4; Supplementary Information)",
      notes = "PC(t) = (SLD_PRED / TUM_SLD - 1) * 100 (Methods)."
    ),
    PROGRESSION_SLD = list(
      description = "Predicted SLD-progression status at the most recent scan: 1 when the predicted SLD at that scan is more than 20% and more than 5 mm above its nadir so far (baseline included), 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no predicted progression at the previous scan)",
      source_name = "PD(t_prev) (Eq. 4; Table S2)",
      notes = "Computed from the tumor-kinetic prediction at the scheduled scans (weeks 6, 12 and 16, then every 8 weeks; Methods) and carried forward to the next scan, so the hazard between two scans uses the status at the earlier one."
    ),
    T_PROGRESSION = list(
      description = "Time of the scan at which the predicted SLD-progression status switched from 0 to 1.",
      units = "week",
      type = "continuous",
      reference_category = NULL,
      source_name = "implicit in TPD(t) (Eq. 4; Table S2)",
      notes = paste(
        "TPD(t), 'the duration since last time when PD is switched from 0 to 1 when the current PD status is 1' (Methods), is computed in model() as (t - T_PROGRESSION) * PROGRESSION_SLD, in weeks.",
        "Any value may be supplied for a patient who never progresses, because PROGRESSION_SLD = 0 removes the term.",
        "Here the time is that of a predicted, SLD-based progression rather than a documented RECIST progression.",
        sep = " "
      )
    ),
    PDL1_TUM = list(
      description = "Baseline PD-L1 expression on tumor-cell membranes (TC), percent of tumor cells (0-100).",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      source_name = "TC (Table 1, Table S2)",
      notes = "Median 5%. Enters as (1 + theta * (PDL1_TUM / 100 - 0.05)). Missing values (14 of 186) are not addressed in the paper; set to the median (5)."
    ),
    PDL1_IC = list(
      description = "Baseline PD-L1 expression on tumor-infiltrating immune cells (IC), percent of tumor area (0-100).",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      source_name = "IC (Table 1, Table S2)",
      notes = "Median 20%. Enters as (1 + theta * (PDL1_IC / 100 - 0.20)). Missing values (40 of 186) are not addressed in the paper; set to the median (20)."
    ),
    ALB = list(
      description = "Baseline serum albumin.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "ALB (Table 1, Table S2; reported in g/dL)",
      notes = "Reported in g/dL (median 3.81); the power term is (ALB / 38.1)^theta with ALB in g/L."
    ),
    LDH = list(
      description = "Baseline lactate dehydrogenase.",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "LDH (Table 1, Table S2)",
      notes = "Median 227 U/L, range 89-4260 (Table 1). Power term (LDH / 227)^theta."
    ),
    PRIOR_CHEMO_LE3M = list(
      description = "Most recent prior chemotherapy ended 3 months or less before the first durvalumab dose (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (more than 3 months, or none)",
      source_name = "PR3M (Table 1, Table S2)",
      notes = "43% of the cohort (Table 1). Hazard multiplied by (1 - 0.45 * PRIOR_CHEMO_LE3M)."
    ),
    LMET = list(
      description = "Liver metastasis at baseline (1 = present, 0 = absent).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver metastasis)",
      source_name = "LM (Table S2)",
      notes = "Hazard multiplied by (1 + 1.27 * LMET)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 186L,
    n_studies = 1L,
    age_range = "34-88 years",
    age_median = "67 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "Locally advanced or metastatic urothelial carcinoma that progressed on, was ineligible for, or refused prior chemotherapy (dose-expansion cohort of study 1108, NCT01693562)",
    dose_range = "durvalumab 10 mg/kg IV every 2 weeks",
    regions = "not reported",
    n_dropouts = 100L,
    notes = "At the October 2016 data cutoff 100 of 186 patients had left the study, 67 of them by death (Results). Fitted after, and on the individual predictions of, the tumor kinetic model (Methods, Model fitting)."
  )

  ini({
    # Supplemental Table S2 (final dropout model); hazards per week.
    lhaz_base_drop <- log(0.0105)
    label("Constant baseline dropout hazard h0_DO (1/week)") # Table S2: h0_DO = 0.0105
    cov_sld_pred_haz <- 0.00726
    label("Change in the log dropout hazard per mm of predicted SLD (1/mm)") # Table S2: theta TS_DO = 0.00726
    cov_pchg_sld_haz <- 0.00601
    label("Change in the log dropout hazard per percent change in predicted SLD from baseline (1/%)") # Table S2: theta PC_DO = 0.00601
    cov_progression_sld_haz <- 0.492
    label("Change in the log dropout hazard with predicted SLD progression at the previous scan (unitless)") # Table S2: theta PD_DO = 0.492
    cov_t_since_progression_haz <- 0.092
    label("Change in the log dropout hazard per week since predicted SLD progression (1/week)") # Table S2: theta TPD_DO = 0.092
    cov_pdl1_tum_haz <- -0.605
    label("Linear change in the dropout hazard per unit fraction of tumor-cell PD-L1 from 0.05 (unitless)") # Table S2: theta TC_DO = -0.605
    cov_pdl1_ic_haz <- -0.876
    label("Linear change in the dropout hazard per unit fraction of immune-cell PD-L1 from 0.20 (unitless)") # Table S2: theta IC_DO = -0.876
    cov_alb_haz <- -3.05
    label("Power exponent of albumin (relative to the median) on the dropout hazard (unitless)") # Table S2: theta ALB_DO = -3.05
    cov_prior_chemo_le3m_haz <- -0.45
    label("Fractional change in the dropout hazard with prior chemotherapy within 3 months (unitless)") # Table S2: theta PR3M_DO = -0.45
    cov_ldh_haz <- 0.428
    label("Power exponent of LDH (relative to 227 U/L) on the dropout hazard (unitless)") # Table S2: theta LDH_DO = 0.428
    cov_lmet_haz <- 1.27
    label("Fractional change in the dropout hazard with liver metastasis (unitless)") # Table S2: theta LM_DO = 1.27

    # The likelihood is the time-to-event density; the placeholder residual
    # only lets nlmixr2 accept the survival output.
    addSd_sur <- fixed(0.001)
    label("Placeholder additive residual SD on the probability of remaining in the study; the source likelihood is time-to-event (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    haz_base_drop <- exp(lhaz_base_drop)

    # Eq. 4 and the Table S2 final equation. TPD(t) is the time since the
    # predicted progression while the status is 1.
    pchg_sld <- (SLD_PRED / TUM_SLD - 1) * 100
    t_since_progression <- (t - T_PROGRESSION) * PROGRESSION_SLD
    hazard <- haz_base_drop *
      exp(cov_sld_pred_haz * SLD_PRED + cov_pchg_sld_haz * pchg_sld +
        cov_progression_sld_haz * PROGRESSION_SLD +
        cov_t_since_progression_haz * t_since_progression) *
      (1 + cov_pdl1_tum_haz * (PDL1_TUM / 100 - 0.05)) *
      (1 + cov_pdl1_ic_haz * (PDL1_IC / 100 - 0.20)) *
      (ALB / 38.1)^cov_alb_haz *
      (LDH / 227)^cov_ldh_haz *
      (1 + cov_prior_chemo_le3m_haz * PRIOR_CHEMO_LE3M) *
      (1 + cov_lmet_haz * LMET)

    cumhaz_drop(0) <- 0
    d/dt(cumhaz_drop) <- hazard
    sur <- exp(-cumhaz_drop)

    sur ~ add(addSd_sur)
  })
}
