Tang_2020_nintedanib_exacerbation_baseline <- function() {
  description <- paste(
    "Parametric time-to-event model for the first acute exacerbation of",
    "idiopathic pulmonary fibrosis (IPF) in the pooled phase III INPULSIS-1",
    "and INPULSIS-2 trials of nintedanib versus placebo, using only",
    "covariates available at baseline (Tang 2020, final baseline covariate",
    "model, Equation 7). Constant (exponential) baseline hazard with",
    "proportional log-linear effects of age, baseline FVC percent predicted",
    "and supplemental oxygen use at baseline. No random effects. Time is in",
    "years; the trials censored at day 372. Sibling model that adds the",
    "predicted 52-week FVC decline:",
    "modellib('Tang_2020_nintedanib_exacerbation')."
  )
  reference <- paste(
    "Tang F, Weber B, Stowasser S, Korell J.",
    "Parametric Time-to-Event Model for Acute Exacerbations in Idiopathic",
    "Pulmonary Fibrosis.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):87-95.",
    "doi:10.1002/psp4.12485. PMCID PMC7020291.",
    "Parameter values are the final estimates in Table 3 (upper block,",
    "'Model with baseline variables'); the model equation is Equation 7.",
    sep = " "
  )
  vignette <- "Tang_2020_nintedanib_acute_exacerbation"

  units <- list(
    time = "year",
    dosing = "(no dose events; the treatment arm is not a covariate of this model)",
    concentration = "probability (the output `sur` is the probability of remaining free of a first acute exacerbation, not a drug concentration)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of a first acute exacerbation of IPF",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Log-linear effect centred at 67 years, the cohort median: exp(cov_age_haz * (AGE - 67)) (Equation 7).",
      source_name = "AGE"
    ),
    FVC_PCTPRED = list(
      description = "Observed baseline FVC as percent of the predicted value",
      units = "% predicted",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Log-linear effect centred at 77.36 %, the cohort median:",
        "exp(cov_fvcpp_haz * (FVC_PCTPRED - 77.36)) (Equation 7). The OBSERVED",
        "baseline spirometry value. Baseline absolute FVC was also",
        "significant univariately but was dropped from the stepwise search",
        "because it is highly correlated with FVC percent predicted",
        "(R^2 = 0.6)."
      ),
      source_name = "B0FVCPP"
    ),
    OXYSUP_LOW = list(
      description = "Supplemental oxygen use at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no supplemental oxygen at baseline)",
      notes = paste(
        "Equation 7: 'OXYGEN equals 1 for supplemental oxygen use and 0 for",
        "no supplemental oxygen use'; 8.67 % of patients (Table 1). The",
        "stepwise search removed oxygen in the backward step, but the",
        "authors kept it because the VPC stratified by oxygen use missed the",
        "observed data without it (Figure S2). Flow rate is not stated; the",
        "low-flow indicator is used as for outpatient IPF oxygen generally."
      ),
      source_name = "OXYGEN"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1061L,
    n_events = 63L,
    n_studies = 2L,
    age_range = "mean 66.8 years (SD 8.03); median 67 years",
    age_median = "67 years",
    weight_range = "not reported (BMI mean 27.9 kg/m^2, SD 4.57; BSA mean 1.88 m^2, SD 0.22)",
    sex_female_pct = 20.7,
    race_ethnicity = "Asian 30.35 %; others (white / black / missing) 69.65 %",
    disease_state = "Idiopathic pulmonary fibrosis. Baseline FVC 2.72 L (SD 0.78); FVC 79.6 % predicted (SD 17.8; median 77.36 %); DLCO 47.2 % predicted (SD 13.5); supplemental oxygen 8.67 %.",
    dose_range = "Nintedanib 150 mg twice daily (n = 638; dose reduction to 100 mg twice daily allowed) or placebo (n = 423), randomised 3:2, for 52 weeks",
    regions = "Multinational (INPULSIS-1, NCT01335464; INPULSIS-2, NCT01335477)",
    notes = "Same analysis set as modellib('Tang_2020_nintedanib_exacerbation'): the INPULSIS treated set, 63 first exacerbations, censored at day 372 (Tang 2020 Table 1)."
  )

  # Implementation notes:
  # * Time is in YEARS (Table 3 base hazard in year^-1).
  # * Table 3 prints the bootstrap median of theta OXYGEN as
  #   '0.0755 (0.156, 1.32)'. A median below its own 2.5th percentile is
  #   impossible, so 0.0755 is a misprint of 0.755; the point estimate
  #   0.763 used here is unaffected.
  # * No random effects and no residual error, as in the final model
  #   (whose control stream fixes the only ETA to 0 and fits the survival
  #   likelihood directly).
  ini({
    lhaz_base <- log(0.0458); label("Baseline hazard of a first acute exacerbation at the reference covariates (1/year)") # Table 3 upper block 'lambda (year-1)' = 0.0458 (RSE 16.5%)
    cov_age_haz <- 0.0431; label("Log-hazard change per year of age above 67 years (1/year)") # Table 3 upper block 'theta AGE (year-1)' = 0.0431 (RSE 34.4%)
    cov_fvcpp_haz <- -0.0435; label("Log-hazard change per percent of baseline FVC percent predicted above 77.36 % (1/%)") # Table 3 upper block 'theta B0FVCPP (%-1)' = -0.0435 (RSE 23.3%)
    cov_oxysup_haz <- 0.763; label("Log-hazard change with supplemental oxygen use at baseline (unitless)") # Table 3 upper block 'theta OXYGEN' = 0.763 (RSE 38.2%)
  })
  model({
    # Equation 7: proportional hazards, continuous covariates centred at
    # their cohort medians.
    hazard <- exp(
      lhaz_base +
        cov_age_haz * (AGE - 67) +
        cov_fvcpp_haz * (FVC_PCTPRED - 77.36) +
        cov_oxysup_haz * OXYSUP_LOW
    )

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)
  })
}
