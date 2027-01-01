ElHassani_2026_ciprofloxacin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "first-order elimination for oral ciprofloxacin in hospitalized older",
    "adults aged >=75 years (median age 82 years, weight 75 kg, CrCl 46 mL/min).",
    "Developed in NONMEM v7.6 (SAEM/IMP with $PRIOR; prior values not reported)",
    "from 42 plasma concentrations in 15 patients, with ka held at 2.5 1/h",
    "(Junkert et al. 2024), exponential IIV on CL/F and V/F (unreported IIV on",
    "ka encoded as fixed(0)), proportional residual error, and no retained",
    "covariates. Extracted from PAGE 34 (2026) Abstr 12009.",
    sep = " "
  )
  reference <- paste(
    "El Hassani M, Thirion DJG, Yaliniz A, Desforges K, Verdon J, McDonald EG, Marsot A.",
    "MAKING SPARSE DATA INFORMATIVE: POPULATION PHARMACOKINETICS AND D-OPTIMAL DESIGN FOR ORAL CIPROFLOXACIN IN ADULTS >=75 YEARS.",
    "PAGE 34 (2026) Abstr 12009 [www.page-meeting.org/?abstract=12009].",
    sep = " "
  )
  vignette <- "ElHassani_2026_ciprofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ciprofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  # Covariates explicitly named in Methods as screened via stepwise selection
  # (none were retained in the final model; documented here rather than in
  # covariateData so checkModelConventions() does not flag unused entries).
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (cohort median 82 years, all >=75 years); not retained in the final model.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex indicator: 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in stepwise covariate search; not retained in the final model.",
      source_name = "sex"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (cohort median 75 kg); not retained in the final model.",
      source_name = "weight"
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (units not reported in abstract); not retained in the final model.",
      source_name = "serum creatinine"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault, un-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (cohort median Cockcroft-Gault CrCl 46 mL/min); not retained in the final model.",
      source_name = "creatinine clearance"
    ),
    CRP = list(
      description = "C-reactive protein concentration",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate search (assay type and units not reported in abstract); not retained in the final model.",
      source_name = "C-reactive protein"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_observations = 42L,
    n_studies = 1L,
    age_range = ">=75 years (inclusion criterion; exact min-max not reported in abstract)",
    age_median = "82 years",
    weight_median = "75 kg",
    renal_function = "median Cockcroft-Gault creatinine clearance 46 mL/min",
    comorbidity = "median Charlson Comorbidity Index 7",
    disease_state = "Hospitalized older adults (>=75 years) receiving oral ciprofloxacin in a tertiary care teaching center prospective pilot study",
    dose_range = "Oral ciprofloxacin (specific pilot dose levels not reported in abstract; typical pilot sampling times 1.5, 6.0, and 12 h post-dose)",
    regions = "Canada (tertiary care teaching center; University of Montreal)",
    notes = paste(
      "Prospective pilot study in 15 hospitalized adults aged >=75 years",
      "contributing 42 ciprofloxacin plasma concentrations (three samples per",
      "patient at typical times 1.5, 6.0, and 12 h post-dose). Modelled in",
      "NONMEM v7.6 using SAEM and importance-sampling (IMP) with $PRIOR",
      "(prior specification not reported in abstract). Covariates screened",
      "(age, sex, weight, serum creatinine, creatinine clearance, C-reactive",
      "protein) were not retained in the final model. Source is PAGE 34 (2026)",
      "Abstr 12009; a later full paper (J Antimicrob Chemother 2026;81(9),",
      "doi:10.1093/jac/dkag283) was not used for this extraction.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- PAGE 34 (2026) Abstr 12009 Results
    lka <- fixed(log(2.5)); label("First-order absorption rate constant, from Junkert 2024 (1/h)") # PAGE 34 (2026) Abstr 12009 Results: ka not identifiable, held at 2.5 h-1 (ref 4, Junkert et al. 2024)
    lcl <- log(14.3);       label("Apparent clearance CL/F (L/h)")                                # PAGE 34 (2026) Abstr 12009 Results: typical CL/F = 14.3 L/h
    lvc <- log(247);        label("Apparent central volume of distribution V/F (L)")              # PAGE 34 (2026) Abstr 12009 Results: typical V/F = 247 L

    # Exponential IIV -- PAGE 34 (2026) Abstr 12009 Methods and Results
    # omega^2 = log(1 + CV^2); single quotes only in trailing comments
    etalka ~ fixed(0) # PAGE 34 (2026) Abstr 12009 Results: IIV on ka not reported in abstract; encoded as zero
    etalcl ~ 0.448208 # PAGE 34 (2026) Abstr 12009 Results: exponential IIV on CL/F = 75.2%, log(1 + 0.752^2)
    etalvc ~ 0.121864 # PAGE 34 (2026) Abstr 12009 Results: exponential IIV on V/F = 36.0%, log(1 + 0.360^2)

    # Residual unexplained variability -- PAGE 34 (2026) Abstr 12009 Results
    propSd <- 0.161; label("Proportional residual error (fraction)") # PAGE 34 (2026) Abstr 12009 Results: proportional error model = 16.1%
  })

  model({
    # Individual PK parameters (exponential IIV; no retained covariates)
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    # Micro-constant
    kel <- cl / vc

    # One-compartment oral ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Observation and proportional residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
