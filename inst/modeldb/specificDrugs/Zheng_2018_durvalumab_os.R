Zheng_2018_durvalumab_os <- function() {
  description <- paste(
    "Exponential overall-survival (OS) model for locally advanced or metastatic",
    "urothelial carcinoma treated with durvalumab 10 mg/kg every 2 weeks (Zheng",
    "2018, study 1108). The constant baseline hazard of death is multiplied by",
    "exp() of the model-predicted sum of longest diameters (SLD_PRED) and its",
    "percent change from baseline, and by tumor-cell and immune-cell PD-L1",
    "expression (linear), albumin and hemoglobin (power) and liver metastasis.",
    "SLD_PRED comes from modellib('Zheng_2018_durvalumab_tk'); the output sur is",
    "the survival probability.",
    sep = " "
  )
  reference <- paste(
    "Zheng Y, Narwal R, Jin C, Baverel PG, Jin X, Gupta A, Ben Y, Wang B,",
    "Mukhopadhyay P, Higgs BW, Roskos L. Population Modeling of Tumor Kinetics",
    "and Overall Survival to Identify Prognostic and Predictive Biomarkers of",
    "Efficacy for Durvalumab in Patients With Urothelial Carcinoma. Clin",
    "Pharmacol Ther. 2018;103(4):643-652. doi:10.1002/cpt.986.",
    "Final estimates and hazard equation are in Supplemental Table S1. Sister",
    "model files from the same paper: modellib('Zheng_2018_durvalumab_tk') and",
    "modellib('Zheng_2018_durvalumab_dropout').",
    sep = " "
  )
  vignette <- "Zheng_2018_durvalumab"

  units <- list(
    time = "week",
    dosing = "n/a (no dose events; durvalumab acts through the tumor-model covariate SLD_PRED)",
    concentration = "probability (sur is the survival probability, 0-1)"
  )

  compartmentData <- list(
    cumhaz_os = list(
      analyte = "cumulative hazard of death",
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
      source_name = "TS(t) (Eq. 3; Table S1)",
      notes = paste(
        "Time-varying. The individual prediction of the tumor kinetic model, modellib('Zheng_2018_durvalumab_tk') output tumor_size (RECIST 1.1 target lesions).",
        "The OS model was fitted on the TS(t) predicted from the individual tumor-kinetic parameters (Methods, Model fitting). Supply it on a fine time grid: rxode2 holds a covariate constant between records.",
        sep = " "
      )
    ),
    TUM_SLD = list(
      description = "Observed baseline sum of longest diameters; the denominator of the predicted percent change PC(t).",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      source_name = "TS(0) = TBSL (Eq. 3; Supplementary Information)",
      notes = "PC(t) = (SLD_PRED / TUM_SLD - 1) * 100 (Methods, Eq. 3); the tumor kinetic model starts at TS(0) = TBSL, so TUM_SLD is the predicted baseline."
    ),
    PDL1_TUM = list(
      description = "Baseline PD-L1 expression on tumor-cell membranes (TC), percent of tumor cells (0-100).",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      source_name = "TC (Table 1, Table S1)",
      notes = "Population median 5%, range 0-100%, available in 172 of 186 patients (Table 1). Enters as (1 + theta * (PDL1_TUM / 100 - 0.05)), a fraction centred on the median. The paper does not say how missing values were handled or name the assay; set a missing value to the median (5) to give no effect."
    ),
    PDL1_IC = list(
      description = "Baseline PD-L1 expression on tumor-infiltrating immune cells (IC), percent of tumor area (0-100).",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      source_name = "IC (Table 1, Table S1)",
      notes = "Population median 20%, range 0-100%, available in 146 of 186 patients (Table 1). Enters as (1 + theta * (PDL1_IC / 100 - 0.20)). Missing values: as for PDL1_TUM, set to the median (20)."
    ),
    ALB = list(
      description = "Baseline serum albumin.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      source_name = "ALB (Table 1, Table S1; reported in g/dL)",
      notes = "The paper reports albumin in g/dL (median 3.81, range 2-4.6; Table 1). The canonical unit is g/L, so the power term is (ALB / 38.1)^theta, numerically identical to (ALB_g/dL / 3.81)^theta."
    ),
    HGB = list(
      description = "Baseline hemoglobin.",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      source_name = "HGB (Table 1, Table S1)",
      notes = "Median 11.3 g/dL, range 8-15.3 (Table 1). Power term (HGB / 11.3)^theta."
    ),
    LMET = list(
      description = "Liver metastasis at baseline (1 = present, 0 = absent).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver metastasis)",
      source_name = "LM (Table S1)",
      notes = "Hazard multiplied by (1 + 1.06 * LMET)."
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
    n_deaths = 67L,
    notes = paste(
      "At the October 2016 data cutoff 100 of 186 patients had left the study, 67 of them by death (Results).",
      "The OS model was fitted after, and on the individual predictions of, the tumor kinetic model (Methods, Model fitting).",
      sep = " "
    )
  )

  ini({
    # Supplemental Table S1 (final survival model). Hazards per week: model
    # time is in weeks throughout the paper (Table 2 rate constants in 1/week).
    lhaz_base_os <- log(0.0064)
    label("Constant baseline hazard of death h0_OS (1/week)") # Table S1: h0_OS = 0.0064
    cov_sld_pred_haz <- 0.00709
    label("Change in the log hazard of death per mm of predicted SLD (1/mm)") # Table S1: theta TS_OS = 0.00709
    cov_pchg_sld_haz <- 0.0117
    label("Change in the log hazard of death per percent change in predicted SLD from baseline (1/%)") # Table S1: theta PC_OS = 0.0117
    cov_pdl1_tum_haz <- -0.696
    label("Linear change in the hazard of death per unit fraction of tumor-cell PD-L1 from 0.05 (unitless)") # Table S1: theta TC_OS = -0.696
    cov_pdl1_ic_haz <- -0.774
    label("Linear change in the hazard of death per unit fraction of immune-cell PD-L1 from 0.20 (unitless)") # Table S1: theta IC_OS = -0.774
    cov_alb_haz <- -1.83
    label("Power exponent of albumin (relative to the median) on the hazard of death (unitless)") # Table S1: theta ALB_OS = -1.83 (printed with a doubled minus sign; 95% CI -3.28 to -0.345)
    cov_hgb_haz <- -2.48
    label("Power exponent of hemoglobin (relative to 11.3 g/dL) on the hazard of death (unitless)") # Table S1: theta HGB_OS = -2.48 (printed with a doubled minus sign; 95% CI -4.61 to -0.723)
    cov_lmet_haz <- 1.06
    label("Fractional change in the hazard of death with liver metastasis (unitless)") # Table S1: theta LM_OS = 1.06

    # The likelihood is the time-to-event density; the placeholder residual
    # only lets nlmixr2 accept the survival output.
    addSd_sur <- fixed(0.001)
    label("Placeholder additive residual SD on the survival probability; the source likelihood is time-to-event (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    haz_base_os <- exp(lhaz_base_os)

    # Eq. 3 and the Table S1 final equation. PC(t) = (TS(t) / TS(0) - 1) * 100;
    # TC and IC enter as fractions centred on their medians (5% and 20%);
    # albumin and hemoglobin as powers of the ratio to their medians.
    pchg_sld <- (SLD_PRED / TUM_SLD - 1) * 100
    hazard <- haz_base_os *
      exp(cov_sld_pred_haz * SLD_PRED + cov_pchg_sld_haz * pchg_sld) *
      (1 + cov_pdl1_tum_haz * (PDL1_TUM / 100 - 0.05)) *
      (1 + cov_pdl1_ic_haz * (PDL1_IC / 100 - 0.20)) *
      (ALB / 38.1)^cov_alb_haz *
      (HGB / 11.3)^cov_hgb_haz *
      (1 + cov_lmet_haz * LMET)

    cumhaz_os(0) <- 0
    d/dt(cumhaz_os) <- hazard
    sur <- exp(-cumhaz_os)

    sur ~ add(addSd_sur)
  })
}
