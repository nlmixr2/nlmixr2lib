Marshall_2021_ertugliflozin_cmax <- function() {
  description <- paste(
    "Dose-proportionality model for ertugliflozin Cmax (Marshall 2021, full",
    "model): a linear regression through the origin, without ODEs, of the",
    "noncompartmental Cmax after the first dose on the oral dose,",
    "Cmax = slope x DOSE, pooled from 17 phase 1 studies (260 subjects, 307",
    "records, 0.5-300 mg). Multiplicative covariate effects on the slope for",
    "oral suspension and oral solution (tablet reference) and for a light",
    "meal (fasted reference). Exponential between-subject variability on the",
    "slope (variance not reported, held at zero) and additive residual error."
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
    concentration = "ng/mL (output Cmax, the observed maximum plasma concentration)",
    Cmax = "ng/mL"
  )

  covariateData <- list(
    DOSE = list(
      description = "Oral ertugliflozin dose of the record",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Independent variable of the regression (Methods, Structural Model).",
        "Each record is one subject's Cmax after the first dose ('All Cmax",
        "data were obtained after administration of the first dose', Table 1",
        "footnote). Data set range 0.5-300 mg (Table 1)."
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
        "4 = solution): FLG1 = 1 when FORM = 3 (Methods, Full Model)."
      ),
      source_name = "FLG1"
    ),
    FORM_SOLUTION = list(
      description = "1 = dose given as the ertugliflozin oral solution, 0 = tablet or oral suspension",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet when FORM_ERTUGLIFLOZIN_SUSP is also 0)",
      notes = "FLG2 in the source: FLG2 = 1 when FORM = 4 (Methods, Full Model).",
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
        "dose-proportionality data set."
      ),
      source_name = "Food"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 260L,
    n_studies = 17L,
    n_observations = 307L,
    age_range = "not reported",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Healthy subjects (one renal-impairment study contributed its normal-renal-function",
      "subjects with type 2 diabetes, Table S1)"
    ),
    dose_range = "0.5-300 mg oral ertugliflozin (Cmax after the first dose)",
    regions = "United States, Belgium, Singapore, United Kingdom (Table S1)",
    notes = paste(
      "Meta-analysis of noncompartmental Cmax values from the reference arms of the",
      "dose-proportionality studies (Table S1). Records by formulation: 222 tablet, 61",
      "suspension, 24 solution; by food: 269 fasted, 38 light meal (Table 1).",
      "Demographics of the pooled data set are not reported."
    )
  )

  ini({
    lslope <- log(17.7); label("Typical Cmax increase per mg of dose, tablet fasted (ng/mL/mg)") # Table 2, Cmax full model: Slope = 17.7 (RSE 1.92%)
    cov_form_ertugliflozin_susp_slope <- 0.897; label("Fold change in slope for the oral suspension (unitless)") # Table 2, Cmax full model: Suspension = 0.897 (RSE 4.77%)
    cov_form_solution_slope <- 0.821; label("Fold change in slope for the oral solution (unitless)") # Table 2, Cmax full model: Solution = 0.821 (RSE 7.08%)
    cov_fed_slope <- 0.539; label("Fold change in slope with a light meal (unitless)") # Table 2, Cmax full model: Food (light meal) = 0.539 (RSE 8.09%)

    etalslope ~ fixed(0) # Methods, Random-Effects Model: SLPi = thetaSlope * exp(eta1,i); omega^2 not reported, held at zero

    addSd <- 24.5; label("Additive residual error on Cmax (ng/mL)") # Table 2 footnote d: Cmax residual error 24.5 ng/mL for the full model (square root sigma)
  })
  model({
    slope <- exp(lslope + etalslope) *
      cov_form_ertugliflozin_susp_slope^FORM_ERTUGLIFLOZIN_SUSP *
      cov_form_solution_slope^FORM_SOLUTION *
      cov_fed_slope^FED

    # No intercept: the likelihood-ratio test did not support one for Cmax
    # (Methods, Structural Model: dOFV < 3.841).
    Cmax <- slope * DOSE
    Cmax ~ add(addSd)
  })
}
