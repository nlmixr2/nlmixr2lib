Rowland_2026_favipiravir <- function() {
  description <- "One-compartment IV infusion population PK model for favipiravir in hospitalized adults with COVID-19"
  reference <- paste(
    "Rowland T, FitzGerald R, Challenger E, et al. (2026)",
    "Optimal Dose and Safety of Intravenous Favipiravir in Hospitalized Patients With COVID-19:",
    "A Dose-Escalating, Randomized Controlled Phase Ib Study.",
    "Clin Pharmacol Ther 119(6):1650-1661. doi:10.1002/cpt.70261"
  )
  vignette <- "Rowland_2026_favipiravir"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight used for allometric scaling referenced to 70 kg with fixed exponents 0.75 on CL and 1 on Vc (Methods, Pharmacokinetic modeling). Evaluable favipiravir cohort (N = 16, Table 1): median 78.6 kg (IQR 60.5-93.9, range 52.1-125.0 kg; mean 79.8 kg per Data S3 header).",
      source_name        = "BW"
    )
  )

  compartmentData <- list(
    central = list(analyte = "favipiravir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 16L,
    n_studies      = 1L,
    age_range      = "52-93 years",
    age_median     = "76.5 years (IQR 70.5-86.0)",
    weight_range   = "52.1-125.0 kg",
    weight_median  = "78.6 kg (IQR 60.5-93.9; mean 79.8 kg per Data S3)",
    bmi_range      = "19.1-43.4 kg/m^2 (median 27.8, IQR 24.5-30.2)",
    sex_female_pct = 43.8,
    race_ethnicity = c("White - British/Irish" = 93.8, "White - other" = 6.3),
    disease_state  = "Hospitalized adults with PCR-confirmed SARS-CoV-2 infection (COVID-19), WHO Clinical Progression Scale grades 4-5 (median 5.0), median 11 listed comorbidities (range 5-19)",
    dose_range     = "600, 1200, 1800, or 2400 mg IV over 1 h twice daily for 7 days (n = 4 per cohort)",
    regions        = "UK (NIHR Liverpool Clinical Research Facility, Liverpool University Hospitals Foundation Trust)",
    notes          = "AGILE Phase Ib Candidate Specific Trial 6 (CST-6; NCT04746183; EudraCT 2020-001860-27). Baseline demographics from Table 1 (evaluable favipiravir population, N = 16 of 24 randomized; 8 received standard of care; 13 of 16 favipiravir participants completed the full 7-day course and 3 were discharged early). Plasma sampled on days 1, 3, and 5; BLQ (<1 ug/mL) imputed as 500 ng/mL except day 1 pre-dose (0); one day 3 sample in the 600 mg cohort excluded due to sampling error. Fitted in nlmixr2 v3.0.2."
  )

  ini({
    # Structural parameters -- 70 kg reference (Data S2)
    lcl     <- log(3.21);       label("Clearance at 70 kg (L/h)")                    # Data S2 'Cl70kg (L/h)' = 3.21 (95% CI 2.08, 4.95)
    lvc     <- log(29.3);       label("Central volume of distribution at 70 kg (L)") # Data S2 'Vd, 70kg (L)' = 29.3 (95% CI 25.3, 33.9)

    # Allometric scaling exponents (Methods, Pharmacokinetic modeling)
    e_wt_cl <- fixed(0.75);     label("Allometric exponent on CL (unitless)")        # Methods eq. 1: Cl = Cl70kg * (BW / 70)^0.75
    e_wt_vc <- fixed(1);        label("Allometric exponent on Vc (unitless)")        # Methods eq. 2: Vd = Vd70kg * (BW / 70)^1

    # Inter-individual variability -- log-normal variances omega^2 (Data S2)
    etalcl  ~ 0.765                                                                  # Data S2 'Cl70kg' omega^2 = 0.765 (shrinkage -1.1%)
    etalvc  ~ 0.036                                                                  # Data S2 'Vd, 70kg' omega^2 = 0.036 (shrinkage 46.1%)

    # Residual error -- proportional error variance sigma^2 = 0.202 (Data S2)
    propSd  <- sqrt(0.202);     label("Proportional residual error SD (fraction)")   # Data S2 'Proportional error (sigma^2)' = 0.202; SD = sqrt(0.202) = 0.4494
  })

  model({
    # Individual PK parameters (allometric scaling to 70 kg)
    cl  <- exp(lcl + etalcl) * (WT / 70)^e_wt_cl
    vc  <- exp(lvc + etalvc) * (WT / 70)^e_wt_vc

    # Micro-constant
    kel <- cl / vc

    # One-compartment IV ODE system (dose in mg into central over 1 h infusion)
    d/dt(central) <- -kel * central

    # Observation (mg / L == ug/mL) and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
