Marshall_2021_ertugliflozin_auc <- function() {
  description <- paste(
    "Dose-proportionality model for ertugliflozin AUC (Marshall 2021, full",
    "model): a linear regression, without ODEs, of the noncompartmental",
    "AUC (AUCinf after a single dose, AUCtau at steady state) on the oral",
    "dose, AUC = intercept + slope x DOSE, pooled from 17 phase 1 studies",
    "(309 subjects, 344 records, 0.5-300 mg). Multiplicative covariate",
    "effects on the slope for oral suspension and oral solution (tablet",
    "reference) and for a light meal (fasted reference). Exponential",
    "between-subject variability on the slope (variance not reported, held",
    "at zero) and additive residual error."
  )
  reference <- paste(
    "Marshall JC, Liang Y, Sahasrabudhe V, Tensfeldt T, Fediuk DJ, Zhou S,",
    "Krishna R, Dawra VK, Wood LS, Sweeney K (2021). Meta-Analysis of",
    "Noncompartmental Pharmacokinetic Parameters of Ertugliflozin to",
    "Evaluate Dose Proportionality and UGT1A9 Polymorphism Effect on",
    "Exposure. Journal of Clinical Pharmacology 61(9):1220-1231.",
    "doi:10.1002/jcph.1866."
  )
  vignette <- "Marshall_2021_ertugliflozin"
  units <- list(
    time = "n/a (static dose-exposure regression; no time dimension)",
    dosing = "mg (carried in the DOSE covariate; no dose events)",
    concentration = "n/a (output AUC in ng*h/mL)",
    AUC = "ng*h/mL"
  )

  covariateData <- list(
    DOSE = list(
      description = "Oral ertugliflozin dose of the record",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Independent variable of the regression (Methods, Structural Model:",
        "'DOSE is the ertugliflozin dose in milligrams'). Each record is one",
        "subject-dose AUC; the single dose for AUCinf records, the once-daily",
        "dose for AUCtau records. Data set range 0.5-300 mg (Table 1)."
      ),
      source_name = "DOSE"
    ),
    FORM_ERTUGLIFLOZIN_SUSP = list(
      description = "1 = dose given as the ertugliflozin oral suspension, 0 = tablet or oral solution",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet when FORM_SOLUTION is also 0)",
      notes = paste(
        "FLG1 in the source, derived from FORM (2 = tablet, 3 = suspension,",
        "4 = solution): FLG1 = 1 when FORM = 3 (Methods, Full Model). The",
        "suspension was used in the first-in-human single- and multiple-dose",
        "studies (Table S1 footnote c)."
      ),
      source_name = "FLG1"
    ),
    FORM_SOLUTION = list(
      description = "1 = dose given as the ertugliflozin oral solution, 0 = tablet or oral suspension",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet when FORM_ERTUGLIFLOZIN_SUSP is also 0)",
      notes = paste(
        "FLG2 in the source: FLG2 = 1 when FORM = 4 (Methods, Full Model).",
        "The oral solution was used for the 0.5, 1 and 2.5 mg first-in-human",
        "cohorts (Table 1; Table S1 footnote b)."
      ),
      source_name = "FLG2"
    ),
    FED = list(
      description = "1 = dosed with a light meal, 0 = fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "'Food was coded as 0 and 1 for fasted and fed (light meal) states'",
        "(Methods, Full Model). Only light-meal administration entered the",
        "dose-proportionality data set (Methods, Specific Data",
        "Inclusion/Exclusion Criteria); high-fat-meal data were not used."
      ),
      source_name = "Food"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 309L,
    n_studies = 17L,
    n_observations = 344L,
    age_range = "not reported",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Healthy subjects (one renal-impairment study contributed its normal-renal-function",
      "subjects with type 2 diabetes, Table S1)"
    ),
    dose_range = "0.5-300 mg oral ertugliflozin, single dose or once daily to steady state",
    regions = "United States, Belgium, Singapore, United Kingdom (Table S1)",
    notes = paste(
      "Meta-analysis of noncompartmental AUC values (one AUCinf or AUCtau per subject-dose)",
      "from the reference arms of 17 phase 1 studies (Table S1). Records by",
      "formulation: 259 tablet, 61 suspension, 24 solution; by food: 306 fasted, 38",
      "light meal; 256 single-dose and 88 steady-state records (Table 1). Demographics",
      "of the pooled data set are not reported."
    )
  )

  ini({
    lslope <- log(94.1); label("Typical AUC increase per mg of dose, tablet fasted (ng*h/mL/mg)") # Table 2, AUC full model: Slope = 94.1 (RSE 1.76%)
    e0 <- -33.7; label("Intercept: typical AUC at a dose of zero (ng*h/mL)") # Table 2, AUC full model: Intercept = -33.7 (RSE 33.2%)
    cov_form_ertugliflozin_susp_slope <- 1.04; label("Fold change in slope for the oral suspension (unitless)") # Table 2, AUC full model: Suspension = 1.04 (RSE 3.44%)
    cov_form_solution_slope <- 1.16; label("Fold change in slope for the oral solution (unitless)") # Table 2, AUC full model: Solution = 1.16 (RSE 6.35%)
    cov_fed_slope <- 0.896; label("Fold change in slope with a light meal (unitless)") # Table 2, AUC full model: Food (light meal) = 0.896 (RSE 4.98%)

    etalslope ~ fixed(0) # Methods, Random-Effects Model: SLPi = thetaSlope * exp(eta1,i); omega^2 not reported, held at zero

    addSd <- 44.5; label("Additive residual error on AUC (ng*h/mL)") # Table 2 footnote c: AUC residual error 44.5 ng*h/mL for the full model (square root sigma)
  })
  model({
    slope <- exp(lslope + etalslope) *
      cov_form_ertugliflozin_susp_slope^FORM_ERTUGLIFLOZIN_SUSP *
      cov_form_solution_slope^FORM_SOLUTION *
      cov_fed_slope^FED

    AUC <- e0 + slope * DOSE
    AUC ~ add(addSd)
  })
}
