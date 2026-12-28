Faelens_2022_tacrolimus_covariates <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption (ka",
    "fixed at 4.5 1/h) and time-dependent apparent clearance for oral",
    "tacrolimus in de novo adult kidney transplant recipients during days",
    "0-14 after transplantation (Faelens 2022 'full model', the end of the",
    "stepwise covariate search). CL/F rises from zero towards CL0/F as",
    "CL0/F * (1 - exp(log(0.5) / T50 * t)), with t the time since midnight",
    "on the day of transplantation; CL0/F carries median-normalised power",
    "effects of time-varying hematocrit (reference 28.5%) and body weight",
    "(reference 70 kg), and V/F a power effect of body weight. Lognormal IIV",
    "on V/F, CL0/F and T50 with correlated V/F and CL0/F; proportional",
    "residual error."
  )
  reference <- paste(
    "Faelens R, Luyckx N, Kuypers D, Bouillon T, Annaert P (2022).",
    "Predicting model-informed precision dosing: A test-case in tacrolimus",
    "dose adaptation for kidney transplant recipients.",
    "CPT Pharmacometrics Syst Pharmacol 11(3):348-361.",
    "doi:10.1002/psp4.12758."
  )
  vignette <- "Faelens_2022_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    HCT = list(
      description = "Hematocrit, as a volume fraction times 100",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying (Monolix regressor, last observation carried",
        "forward). Enters CL0/F as (HCT / 28.5)^-0.461. The source data and",
        "the deposited code carry hematocrit as a volume FRACTION and",
        "rescale it in the model (Hc * 100 / 28.5), so the canonical percent",
        "column with reference 28.5 reproduces the deposited formula",
        "exactly. Supply percent values (e.g. 30, not 0.30)."
      ),
      source_name = "Hc"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying (Monolix regressor). Enters CL0/F as (WT / 70)^0.571 and V/F as (WT / 70)^0.536.",
      source_name = "Weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Table S1): significant in forward rounds 1-3 but not retained once weight on V/F entered (round 4 dOFV +13.91)."
    ),
    FORM_TAC_IR = list(
      description = "Immediate-release (Prograft) vs prolonged-release (Advagraf) tacrolimus",
      units = "(binary)",
      type = "binary",
      notes = "Screened as a fold-change on F (Table S1): never significant (round 1 dOFV -1.75)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 315L,
    n_studies = 1L,
    age_range = "adults (median age 56.2 years, the age normaliser in the deposited Monolix covariate model)",
    weight_range = "33.5-125 kg (Discussion)",
    disease_state = "De novo kidney allograft recipients transplanted 2004-2014, standard-of-care tacrolimus dosing targeting troughs of 12-15 ng/mL",
    dose_range = "Oral loading dose then daily (Advagraf) or twice-daily (Prograft) doses adapted by transplant physicians",
    regions = "Belgium (UZ Leuven)",
    sampling_design = "Routine whole-blood trough concentrations on days 0-14 after transplantation",
    notes = paste(
      "Retrospective cohort of Vanhove et al. (Br J Clin Pharmacol 2017)",
      "repurposed for modelling. Hematocrit normaliser 28.5% and weight",
      "normaliser 70 kg are those of the deposited Monolix and RxODE code.",
      "Missing covariates were imputed as the population median."
    )
  )

  ini({
    # Faelens 2022 Table 1, 'Full model' column (OFV 19,560.72); identical
    # to Table S1 round 3 selected model and to the deposited model_fullOral.R.
    lka <- fixed(log(4.5)); label("Absorption rate constant ka (1/h)") # Table 1: Ka 4.5 /h, fix
    lcl <- log(27.2); label("Asymptotic apparent clearance CL0/F at HCT 28.5% and WT 70 kg (L/h)") # Table 1 full model: CL0 27.2 L/h (RSE 2.5%)
    lvc <- log(760); label("Apparent volume of distribution V/F at WT 70 kg (L)") # Table 1 full model: V 760 L (RSE 3.1%)
    lcl_t50 <- log(25.7); label("Time to 50% of maximum clearance, T50 (h)") # Table 1 full model: T50 25.7 h (RSE 6.3%)

    cov_hct_cl <- -0.461; label("Power exponent of (HCT / 28.5%) on CL0/F (unitless)") # Table 1 full model: hematocrit on CL -0.461 (RSE 0.33%)
    cov_wt_cl <- 0.571; label("Power exponent of (WT / 70 kg) on CL0/F (unitless)") # Table 1 full model: weight on CL 0.571 (RSE NaN%); model_fullOral.R 0.57125556317279
    cov_wt_vc <- 0.536; label("Power exponent of (WT / 70 kg) on V/F (unitless)") # Table 1 full model: weight on V 0.536 (RSE 0.21%); model_fullOral.R 0.53571159594447

    # IIV variance = log(1 + CV)^2 (Table 1 footnote: CV% = exp(omega) - 1).
    etalvc + etalcl ~ c(
      0.224436,
      0.136788, 0.180297
    ) # Table 1 full model: V 60.6%, CL0 52.9%, corr V-CL0 0.68 -> log(1.606)^2, 0.68*log(1.606)*log(1.529), log(1.529)^2
    etalcl_t50 ~ 0.643207 # Table 1 full model: T50 123% -> log(2.23)^2

    propSd <- 0.185; label("Proportional residual error (fraction)") # Table 1 full model: proportional 0.185 (RSE 1.3%)
  })
  model({
    ka <- exp(lka)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl_t50 <- exp(lcl_t50 + etalcl_t50)
    # Eqs. 4 and 6; t is the time since midnight on the day of
    # transplantation (deposited model_fullOral.R).
    cl <- exp(lcl + etalcl) * (HCT / 28.5)^cov_hct_cl * (WT / 70)^cov_wt_cl *
      (1 - exp(log(0.5) / cl_t50 * t))
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
