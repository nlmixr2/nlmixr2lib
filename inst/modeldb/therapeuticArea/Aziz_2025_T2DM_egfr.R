Aziz_2025_T2DM_egfr <- function() {
  description <- paste(
    "Linear disease-progression model of estimated glomerular filtration",
    "rate (eGFR) in Malaysian adults with type 2 diabetes mellitus, with and",
    "without diabetic nephropathy (Aziz 2025). eGFR declines from an",
    "estimated baseline by a constant fractional rate per year since the",
    "diagnosis of type 2 diabetes, S(t) = S0 * (1 + slope_dp * t), and the",
    "whole trajectory is scaled by a linear covariate factor",
    "(1 + sum of theta * covariate) for concomitant metformin, fasting blood",
    "sugar above 7.4 mmol/L, concomitant angiotensin II receptor blockers,",
    "concomitant statins and cardiovascular disease. Exponential",
    "between-subject variability on baseline and on the progression rate;",
    "additive residual error. Algebraic model with no dosing: the drug",
    "classes enter as concomitant-medication indicator columns."
  )
  reference <- paste(
    "Aziz S, Harun SN, Sheikh Ghadzi SM.",
    "Disease Progression Modeling of Estimated Glomerular Filtration Rate",
    "(eGFR): A Pharmacometrics Approach.",
    "J Diabetes. 2025;17(6):e70104. doi:10.1111/1753-0407.70104.",
    "PMID 40474699; PMCID PMC12141788.",
    "Structural equation from Table 5 (rows 2-11); parameter values are the",
    "final estimates in Table 6."
  )
  vignette <- "Aziz_2025_T2DM_egfr"

  units <- list(
    time = "year",
    dosing = "(no dose events; concomitant drug classes enter as indicator covariates)",
    concentration = "mL/min/1.73 m^2 (eGFR, a renal-function endpoint, not a drug concentration)"
  )

  compartmentData <- list(
    egfr = list(
      analyte = "estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONMED_METFORMIN = list(
      description = "Concomitant metformin use (1 = on metformin at the record, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no metformin)",
      notes = paste(
        "Aziz 2025 Methods: the final model incorporated both time-constant",
        "and time-varying covariates, including pharmacological treatments,",
        "so the flag may change between visits; supply it per record.",
        "Dose was not modelled (Discussion: 'irrespective of the",
        "administered dosage'). Multiplicative linear factor",
        "(1 + cov_conmed_metformin_rbase * CONMED_METFORMIN) on the eGFR",
        "trajectory, Table 5 row 6. Prevalence in the cohort is not reported."
      ),
      source_name = "Metformin"
    ),
    FPG = list(
      description = "Fasting blood sugar at the record",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per visit (Aziz 2025 Methods lists FBS among the",
        "time-varying covariates; missing values, < 5% per variable, were",
        "multiply imputed). Enters CENTRED at 7.4 mmol/L as",
        "(1 + cov_fpg_rbase * (FPG - 7.4)), Table 5 row 3. Cohort means",
        "8.2 +/- 2.9 mmol/L (non-DN) and 9.1 +/- 3.1 mmol/L (DN), Table 1."
      ),
      source_name = "FBS"
    ),
    CONMED_ARB = list(
      description = "Concomitant angiotensin II receptor blocker use (1 = on an ARB at the record, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ARB)",
      notes = paste(
        "ARBs only: ACE inhibitors were screened separately (Table 4) and",
        "not retained, so do not code ACE-inhibitor use here and do not",
        "substitute the pooled CONMED_RAS_INHIBITOR column. Individual",
        "agents and prevalence are not reported. Treated as time-varying",
        "per record like the other pharmacological covariates (Methods).",
        "Factor (1 + cov_conmed_arb_rbase * CONMED_ARB), Table 5 row 4."
      ),
      source_name = "ARBs"
    ),
    CONMED_STATIN = list(
      description = "Concomitant statin (HMG-CoA reductase inhibitor) use (1 = on a statin at the record, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no statin)",
      notes = paste(
        "Any statin at any dose; Aziz 2025 does not itemise agents, doses or",
        "prevalence. Treated as time-varying per record like the other",
        "pharmacological covariates (Methods). Factor",
        "(1 + cov_conmed_statin_rbase * CONMED_STATIN), Table 5 row 5."
      ),
      source_name = "Statin"
    ),
    DIS_CVD = list(
      description = "Cardiovascular disease comorbidity (1 = cardiovascular disorder present, 0 = absent)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no cardiovascular disease)",
      notes = paste(
        "Aziz 2025 abbreviates the covariate 'CVD, cardiovascular",
        "disorders' (Table 4-6 footnotes) without defining which diagnoses",
        "it includes. Hypertension was screened as a separate covariate",
        "(Table 4) and not retained, so it is not part of this flag.",
        "Prevalence is not reported. Factor",
        "(1 + cov_dis_cvd_rbase * DIS_CVD), Table 5 row 6."
      ),
      source_name = "CVD"
    )
  )

  covariatesDataExcluded <- list(
    HBA1C = list(
      description = "Glycated haemoglobin",
      units = "%",
      type = "continuous",
      notes = "Significant in the univariate screen (Table 4: dOFV -20, theta -0.0079) but not retained in the forward-addition step (Table 5), which kept FBS as the glycaemic covariate."
    ),
    CONMED_ACEI = list(
      description = "Concomitant angiotensin-converting enzyme inhibitor use",
      units = "(binary)",
      type = "binary",
      notes = "Significant in the univariate screen (Table 4: dOFV -14, theta 0.0192) but not retained in the forward-addition step (Table 5)."
    ),
    CONMED_CCB = list(
      description = "Concomitant calcium channel blocker use",
      units = "(binary)",
      type = "binary",
      notes = "Univariate screen (Table 4: dOFV -16.12, theta -0.023); not retained in the forward-addition step (Table 5)."
    ),
    DIS_HYPERT = list(
      description = "Hypertension comorbidity",
      units = "(binary)",
      type = "binary",
      notes = "Univariate screen (Table 4: dOFV -6.15, theta 0.018, p = 0.04); not retained in the forward-addition step (Table 5). Kept distinct from the retained DIS_CVD flag."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Not significant in the univariate screen (Table 4: dOFV -1.15, p = 0.28)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 251L,
    n_studies = 1L,
    n_observations = 3241L,
    age_range = "18-65 years (inclusion criterion); mean 49.9 +/- 9.6 (non-DN) and 48.9 +/- 9.7 (DN) years",
    sex_female_pct = 38.2,
    race_ethnicity = c(Malay = 70.1, Indian = 21.9, Chinese = 8.0),
    disease_state = "Type 2 diabetes mellitus, with (n = 96) or without (n = 155) diabetic nephropathy; excluded proteinuria at T2DM diagnosis and non-diabetic nephropathy",
    dose_range = "Not applicable (no drug dosing modelled; metformin, ARB and statin use enter as indicators)",
    regions = "Malaysia (Hospital Sultan Abdul Halim, Kedah; Hospital Pulau Pinang, Penang)",
    renal_function = "Mean eGFR 87.4 +/- 16.1 (non-DN) and 82.6 +/- 17.6 (DN) mL/min/1.73 m^2 (Table 1)",
    notes = paste(
      "Retrospective cohort from diabetes clinic records, March 2011 to",
      "December 2019; visits every 6 months for up to 6.6 years after the",
      "T2DM diagnosis. Sex and ethnicity percentages are computed from the",
      "Table 1 counts over both groups (96/251 female; Malay 176, Indian 55,",
      "Chinese 20). Mean BMI 25.2 +/- 2.3 (non-DN) and 26.8 +/- 2.5 (DN)",
      "kg/m^2; mean FBS 8.2 +/- 2.9 and 9.1 +/- 3.1 mmol/L. External",
      "validation cohort of 109 patients (same design, 7-year follow-up)."
    )
  )

  ini({
    lrbase <- log(84.6); label("Typical baseline eGFR at T2DM diagnosis, S0 (mL/min/1.73 m^2)") # Table 6 'Baseline eGFR (mL/min/1.73 m2)' = 84.6 (RSE 2%)

    # Table 6 'Rate of DP (mL/min/1.73 m2)' = -0.0041 (RSE 20%). Table 5
    # writes the final model as S0 * (1 + alpha * t) * (...), which makes
    # alpha a fractional rate per year (t in years since diagnosis), not
    # the absolute mL/min/1.73 m^2/year the Table 6 row label and the prose
    # state. Signed, so kept on the bare scale.
    slope_dp <- -0.0041; label("Fractional linear rate of eGFR change per year since T2DM diagnosis, alpha (1/year)") # Table 6 'Rate of DP' = -0.0041 (RSE 20%)

    cov_conmed_metformin_rbase <- 0.029; label("Fractional change in eGFR with concomitant metformin (unitless)") # Table 6 'Metformin' = 0.029 (RSE 28%)
    cov_fpg_rbase <- -0.0038; label("Fractional change in eGFR per mmol/L of fasting blood sugar above 7.4 mmol/L (L/mmol)") # Table 6 'FBS' = -0.0038 (RSE 34%)
    cov_conmed_arb_rbase <- 0.0361; label("Fractional change in eGFR with concomitant angiotensin II receptor blocker (unitless)") # Table 6 'ARBs' = 0.0361 (RSE 32%)
    cov_conmed_statin_rbase <- 0.0314; label("Fractional change in eGFR with concomitant statin (unitless)") # Table 6 'Statin' = 0.0314 (RSE 33%)
    cov_dis_cvd_rbase <- -0.0925; label("Fractional change in eGFR with cardiovascular disease (unitless)") # Table 6 'CVD' = -0.0925 (RSE 25%)

    # Exponential BSV (Data S1 Equation 2, P_i = TVP_i * exp(eta)). The
    # paper does not state how its BSV % was computed from omega^2, so the
    # default CV = sqrt(exp(omega^2) - 1) is inverted for both etas.
    etalrbase ~ log(1 + 0.187^2) # Table 6 'BSV base %' = 18.7 (RSE 9%)
    etaslope_dp ~ log(1 + 1.578^2) # Table 6 'BSV alpha %' = 157.8 (RSE 16%)

    # Table 6 labels this row 'Proportional residual error'; Table 2 selected
    # the additive error model and Table 3 reports the base-model additive
    # error 6.46 with the same 3% RSE, so the row is read as additive.
    addSd <- 6.29; label("Additive residual SD of eGFR (mL/min/1.73 m^2)") # Table 6 residual error = 6.29 (RSE 3%)
  })

  model({
    rbase <- exp(lrbase + etalrbase)
    slope_dp_i <- slope_dp * exp(etaslope_dp)

    # Linear covariate factor on the whole trajectory, Table 5 row 6 (and
    # rows 7-11, which drop one term each and confirm the final set).
    cov_factor <- 1 + cov_conmed_metformin_rbase * CONMED_METFORMIN +
      cov_fpg_rbase * (FPG - 7.4) +
      cov_conmed_arb_rbase * CONMED_ARB +
      cov_conmed_statin_rbase * CONMED_STATIN +
      cov_dis_cvd_rbase * DIS_CVD

    # S(t) = S0 * (1 + alpha * t) * (1 + covariates), t in years since the
    # T2DM diagnosis.
    egfr <- rbase * (1 + slope_dp_i * t) * cov_factor
    egfr ~ add(addSd)
  })
}
