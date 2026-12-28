Tang_2020_nintedanib_exacerbation <- function() {
  description <- paste(
    "Parametric time-to-event model for the first acute exacerbation of",
    "idiopathic pulmonary fibrosis (IPF) in the pooled phase III INPULSIS-1",
    "and INPULSIS-2 trials of nintedanib versus placebo (Tang 2020, final",
    "covariate model, Equation 8). Constant (exponential) baseline hazard",
    "with proportional log-linear effects of age, baseline FVC percent",
    "predicted, supplemental oxygen use at baseline and the model-predicted",
    "decline in FVC from baseline to week 52. The treatment arm itself is",
    "not a covariate: nintedanib acts only through the predicted FVC",
    "decline, which comes from the companion disease-progression model",
    "modellib('Tang_2020_nintedanib_fvc'). No random effects. Time is in",
    "years; the trials censored at day 372. Sibling model with baseline",
    "covariates only: modellib('Tang_2020_nintedanib_exacerbation_baseline')."
  )
  reference <- paste(
    "Tang F, Weber B, Stowasser S, Korell J.",
    "Parametric Time-to-Event Model for Acute Exacerbations in Idiopathic",
    "Pulmonary Fibrosis.",
    "CPT Pharmacometrics Syst Pharmacol. 2020;9(2):87-95.",
    "doi:10.1002/psp4.12485. PMCID PMC7020291.",
    "Parameter values are the final estimates in Table 3 (lower block,",
    "'Model with baseline variables + deltaFVC'); the model equation is",
    "Equation 8 and the final NONMEM control stream in the Supplementary",
    "Material ('Final Model').",
    sep = " "
  )
  vignette <- "Tang_2020_nintedanib_acute_exacerbation"

  units <- list(
    time = "year",
    dosing = "(no dose events; the drug acts only through the FVC_DECLINE_WEEK52 covariate)",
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
      notes = paste(
        "Log-linear effect centred at 67 years, the cohort median:",
        "exp(cov_age_haz * (AGE - 67)) (Equation 8; control stream",
        "BASEAGE = EXP(THETA(5)*(AGE-(67.00))))."
      ),
      source_name = "AGE"
    ),
    FVC_PCTPRED = list(
      description = "Observed baseline FVC as percent of the predicted value",
      units = "% predicted",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Log-linear effect centred at 77.36 %, the cohort median:",
        "exp(cov_fvcpp_haz * (FVC_PCTPRED - 77.36)) (Equation 8; control stream",
        "BASEB0FVCPP = EXP(THETA(2)*(B0FVCPP-(77.36)))). The OBSERVED",
        "baseline spirometry value, not a model prediction. Missing values",
        "were imputed with the median (Methods)."
      ),
      source_name = "B0FVCPP"
    ),
    OXYSUP_LOW = list(
      description = "Supplemental oxygen use at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no supplemental oxygen at baseline)",
      notes = paste(
        "Equation 8: 'OXYGEN equals 1 for supplemental oxygen use and 0 for",
        "no supplemental oxygen use'; 8.67 % of patients used oxygen at",
        "baseline (Table 1). The paper does not state the flow rate; oxygen",
        "in outpatient IPF trials is ambulatory or long-term low-flow",
        "oxygen, so the low-flow indicator is used. The control stream sets",
        "the factor to 1 when OXYGEN is missing (-9999), i.e. missing is",
        "treated as no oxygen."
      ),
      source_name = "OXYGEN"
    ),
    FVC_DECLINE_WEEK52 = list(
      description = "Model-predicted decline in absolute FVC from baseline to week 52 (positive = loss of lung volume)",
      units = "L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Log-linear effect centred at 0.15 L, the cohort median:",
        "exp(cov_fvcdecline_haz * (FVC_DECLINE_WEEK52 - 0.15)) (Equation 8,",
        "'PFW52 represents deltaFVC baseline->wk52 in liters'; control stream",
        "BASEPFW52 = EXP(THETA(4)*(PFW52-(0.15)))). POSITIVE values are a",
        "LOSS of FVC: the Results describe 'a decline of FVC of 150 mL' at",
        "the reference and a hazard that rises with every 100 mL of",
        "additional decline. Time-fixed per subject although it describes",
        "the whole first year. It is NOT an observed change: Tang 2020",
        "computed it from the individual predictions of the linear FVC",
        "disease-progression model (Table S1), without residual error.",
        "Reproduce it as FVC(0) - FVC(52 weeks) from",
        "modellib('Tang_2020_nintedanib_fvc'). Because the decline over the",
        "first year is used to predict events in the same year, the paper",
        "notes the association may be partly self-fulfilling (Discussion)."
      ),
      source_name = "PFW52"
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
    height = "mean 168 cm (SD 9.24)",
    sex_female_pct = 20.7,
    race_ethnicity = "Asian 30.35 %; others (white / black / missing) 69.65 %",
    disease_state = "Idiopathic pulmonary fibrosis. Baseline FVC 2.72 L (SD 0.78); FVC 79.6 % predicted (SD 17.8; median 77.36 %); DLCO 47.2 % predicted (SD 13.5); emphysema 39.59 %; supplemental oxygen 8.67 %; ex- or current smokers 72.10 %.",
    dose_range = "Nintedanib 150 mg twice daily (n = 638; dose reduction to 100 mg twice daily allowed for adverse events) or placebo (n = 423), randomised 3:2, for 52 weeks",
    regions = "Multinational (INPULSIS-1, NCT01335464; INPULSIS-2, NCT01335477)",
    notes = paste(
      "Treated set of both INPULSIS trials (Tang 2020 Table 1). Time to",
      "the first investigator-reported acute exacerbation up to day 372;",
      "patients without an exacerbation were censored at day 372.",
      "63 first exacerbations in 1061 patients. Fitted in NONMEM 7.4.3",
      "with the Laplace method."
    )
  )

  # Implementation notes:
  # * Time is in YEARS. Table 3 gives the base hazard in year^-1 and the
  #   control stream censors at TIME = 1.0192 (= 372/365).
  # * The control stream codes $OMEGA 0 FIX on an ETA labelled 'the ETA is
  #   a placeholder here', so the model has no between-subject variability.
  # * Table 3 prints theta_PFW52 per DECILITRE (0.369 dL^-1, 'per
  #   deciliter above the median of 1.5 dL'); the control stream and
  #   Equation 8 use litres centred at 0.15 L, so the coefficient is
  #   0.369 * 10 = 3.69 L^-1 (control stream initial estimate 3.73878).
  # * No residual error: NONMEM fitted the survival likelihood directly
  #   ($ESTIMATION ... LIKE). `hazard`, `cumhaz` and `sur` are exposed for
  #   simulation.
  ini({
    lhaz_base <- log(0.0300); label("Baseline hazard of a first acute exacerbation at the reference covariates (1/year)") # Table 3 lower block 'lambda (year-1)' = 0.0300 (RSE 17.8%); control stream THETA(1) initial 0.029999
    cov_age_haz <- 0.0474; label("Log-hazard change per year of age above 67 years (1/year)") # Table 3 lower block 'theta AGE (year-1)' = 0.0474 (RSE 36.2%); control stream THETA(5) initial 0.0476843
    cov_fvcpp_haz <- -0.0366; label("Log-hazard change per percent of baseline FVC percent predicted above 77.36 % (1/%)") # Table 3 lower block 'theta B0FVCPP (%-1)' = -0.0366 (RSE 28.5%); control stream THETA(2) initial -0.0370536
    cov_oxysup_haz <- 1.06; label("Log-hazard change with supplemental oxygen use at baseline (unitless)") # Table 3 lower block 'theta OXYGEN' = 1.06 (RSE 28.7%); control stream THETA(3) initial 1.05349
    cov_fvcdecline_haz <- 3.69; label("Log-hazard change per litre of predicted FVC decline to week 52 above 0.15 L (1/L)") # Table 3 lower block 'theta PFW52 (dL-1)' = 0.369 (RSE 12.3%), x 10 dL/L = 3.69 per L; control stream THETA(4) initial 3.73878 per L
  })
  model({
    # Equation 8 / control stream BASECOV: proportional hazards with every
    # continuous covariate centred at its cohort median.
    hazard <- exp(
      lhaz_base +
        cov_age_haz * (AGE - 67) +
        cov_fvcpp_haz * (FVC_PCTPRED - 77.36) +
        cov_oxysup_haz * OXYSUP_LOW +
        cov_fvcdecline_haz * (FVC_DECLINE_WEEK52 - 0.15)
    )

    # Control stream $DES DADT(1) = BASE; SUR = EXP(-CHZ).
    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)
  })
}
