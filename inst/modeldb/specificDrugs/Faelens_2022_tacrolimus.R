Faelens_2022_tacrolimus <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption (ka",
    "fixed at 4.5 1/h) and time-dependent apparent clearance for oral",
    "tacrolimus (Prograft or Advagraf) in de novo adult kidney transplant",
    "recipients during days 0-14 after transplantation, fitted to routine",
    "whole-blood trough concentrations (Faelens 2022 'base model', Monolix",
    "2019 SAEM). CL/F rises from zero towards CL0/F as",
    "CL0/F * (1 - exp(log(0.5) / T50 * t)), with t the time since midnight",
    "on the day of transplantation. Lognormal IIV on V/F, CL0/F and T50 with",
    "correlated V/F and CL0/F; proportional residual error. No covariates:",
    "the authors selected this model over the covariate model for",
    "model-informed precision dosing because the covariates did not improve",
    "predictive performance."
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

  # Methods 'Source data': trough concentrations measured in whole blood.
  # The deposited model code (supplementary simulation archive,
  # model_baseOral.R) predicts Cwb = A1 / V1 * 1000 from a dose in mg.
  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  # Covariates screened by the stepwise covariate search (Supplementary
  # Table S1) but not part of this base model. The full covariate model is
  # packaged separately as Faelens_2022_tacrolimus_covariates.
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Retained on CL/F and V/F in the full model (Faelens_2022_tacrolimus_covariates); omitted from the base model the authors used for precision dosing."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "% (volume fraction times 100)",
      type = "continuous",
      notes = "Retained on CL/F in the full model (Faelens_2022_tacrolimus_covariates); omitted from the base model the authors used for precision dosing."
    ),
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
      "repurposed for modelling. Missing covariates were imputed as the",
      "population median. CYP3A5 genotype was not considered because it",
      "is not routinely measured at the centre."
    )
  )

  ini({
    # Faelens 2022 Table 1, 'Base model' column (OFV 19,669.68).
    lka <- fixed(log(4.5)); label("Absorption rate constant ka (1/h)") # Table 1: Ka 4.5 /h, fix (Methods: cannot be estimated from troughs)
    lcl <- log(27.6); label("Asymptotic apparent clearance CL0/F (L/h)") # Table 1 base model: CL0 27.6 L/h (RSE 2.6%)
    lvc <- log(767); label("Apparent volume of distribution V/F (L)") # Table 1 base model: V 767 L (RSE 3.2%)
    lcl_t50 <- log(26.4); label("Time to 50% of maximum clearance, T50 (h)") # Table 1 base model: T50 26.4 h (RSE 5.6%)

    # IIV: Table 1 footnote 'Interindividual CV% was calculated as
    # exp(omega)-1', so omega (SD on the log scale) = log(1 + CV) and the
    # variance is log(1 + CV)^2; the deposited model code converts the same way.
    # Covariance = rho * omega_V * omega_CL.
    etalvc + etalcl ~ c(
      0.237512,
      0.144789, 0.196037
    ) # Table 1 base model: V 62.8%, CL0 55.7%, corr V-CL0 0.671 -> log(1.628)^2, 0.671*log(1.628)*log(1.557), log(1.557)^2
    etalcl_t50 ~ 0.600202 # Table 1 base model: T50 117% -> log(2.17)^2

    propSd <- 0.187; label("Proportional residual error (fraction)") # Table 1 base model: proportional 0.187 (RSE 1.3%)
  })
  model({
    ka <- exp(lka)
    vc <- exp(lvc + etalvc)
    cl_t50 <- exp(lcl_t50 + etalcl_t50)
    # Eq. 4; t is the time since midnight on the day of transplantation,
    # the time origin of the source dataset and of the deposited code.
    cl <- exp(lcl + etalcl) * (1 - exp(log(0.5) / cl_t50 * t))
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L * 1000 = ng/mL (deposited code: Cwb = A1/V1 * 1000)
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
