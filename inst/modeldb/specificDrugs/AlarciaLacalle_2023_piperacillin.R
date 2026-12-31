AlarciaLacalle_2023_piperacillin <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous piperacillin",
    "(given as piperacillin/tazobactam 4/0.5 g q6h by 4-hour extended",
    "infusion) in critically ill adults (interim analysis of an ongoing",
    "study; 10 patients, 50 steady-state plasma samples; PAGE 31, 2023,",
    "Abstr 10496). First-order linear elimination from the central",
    "compartment with log-normal inter-individual variability on clearance",
    "and central volume; no covariates were retained after stepwise",
    "covariate modelling. The abstract reports that a CL-V IIV correlation",
    "and a combined (proportional and additive) residual error model were",
    "included, without publishing their numeric values; all three",
    "unreported variance/error terms are encoded as fixed(0). Predicts",
    "total plasma piperacillin; tazobactam was not modelled.",
    sep = " "
  )
  reference <- paste(
    "Alarcia Lacalle A, Valdazo C, Canut A, Barrasa H, Rodriguez Gascon A,",
    "Isla A. Population pharmacokinetic modelling and Monte Carlo",
    "simulation of piperacillin administered as extended infusion in",
    "critically ill patients. PAGE 31 (2023) Abstr 10496",
    "[www.page-meeting.org/?abstract=10496].",
    sep = " "
  )
  vignette <- "AlarciaLacalle_2023_piperacillin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "piperacillin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the Monolix stepwise covariate model (SCM) procedure (Results) but did not produce a relevant reduction in OFV and was not retained. Distribution not reported in abstract."
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened as 'creatinine clearance' in SCM (Results) but not retained; estimating equation and distribution are not reported in the abstract.",
      source_name = "creatinine clearance"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened as 'albumin' in SCM (Results) but not retained; distribution not reported in abstract.",
      source_name = "albumin"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'gender' in SCM (Results) but not retained; sex balance not reported in abstract.",
      source_name = "gender"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as 'body weight' in SCM (Results) but not retained; distribution not reported in abstract.",
      source_name = "body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    n_observations = 50L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = paste(
      "Critically ill adults admitted to the Intensive Care Unit at Araba",
      "University Hospital (Vitoria-Gasteiz, Spain) receiving intravenous",
      "piperacillin/tazobactam as extended infusion. Interim analysis of an",
      "ongoing prospective study (Basque Clinical Research Ethics Committee",
      "CEIm-E protocol EOM2021078).",
      sep = " "
    ),
    dose_range = "Piperacillin/tazobactam 4/0.5 g (4000 mg piperacillin) IV q6h as a 4-hour extended infusion.",
    regions = "Spain (Araba University Hospital, Vitoria-Gasteiz).",
    notes = paste(
      "Conference abstract source (PAGE 31, 2023, Abstr 10496; Poster:",
      "Clinical Applications). Interim analysis of 10 critically ill",
      "patients contributing 50 steady-state plasma samples (5 samples per",
      "patient across a 6-hour dosing interval), assayed for piperacillin",
      "by validated HPLC-UV. Fitted in Monolix 2023R1 with SAEM; covariates",
      "screened by SCM included age, creatinine clearance, albumin,",
      "glucose, gender, APACHE, body weight, and other unspecified",
      "variables (none retained; glucose and APACHE lack a retained model",
      "definition or units in the abstract and are noted here rather than",
      "mapped to regressor/specific columns). Demographic summaries are not",
      "reported in the abstract.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- PAGE 31 (2023) Abstr 10496 Results section
    lcl <- log(15.36); label("Clearance (L/h)") # Results: CL = 15.36 L/h (RSE 17.1%)
    lvc <- log(13.25); label("Central volume of distribution (L)") # Results: V = 13.25 L (RSE 9.13%)

    # Inter-individual variability -- log-normal variance omega^2 = log(CV^2 + 1).
    # Results report CL IIV 50.14% CV (RSE 33.5%) -> log(0.5014^2 + 1) = 0.224264,
    # and V IIV 26.31% CV (RSE 30.5%) -> log(0.2631^2 + 1) = 0.066931.
    # The abstract states that correlation between CL and V was included in the
    # Monolix model but does not publish the correlation/covariance value; the
    # off-diagonal covariance is encoded as fixed(0) (see vignette Errata).
    etalcl + etalvc ~ c(0.224264, fixed(0), 0.066931) # Results: IIV CL 50.14% CV (RSE 33.5%), V 26.31% CV (RSE 30.5%); CL-V correlation not reported, off-diagonal set to fixed(0)

    # Combined (proportional and additive) residual error model -- Results
    # state a combined error model was estimated, but neither magnitude is
    # published in the abstract; both are encoded as fixed(0) (see vignette
    # Errata).
    propSd <- fixed(0); label("Proportional residual error; not reported in abstract (fraction)") # Results: combined error model, proportional value not reported
    addSd  <- fixed(0); label("Additive residual error; not reported in abstract (mg/L)") # Results: combined error model, additive value not reported
  })

  model({
    # 1. Individual parameters (no covariates retained after SCM)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment ODE system; doses are IV infusions into central
    #    (4000 mg piperacillin over 4 hours q6h in the study)
    d/dt(central) <- -kel * central

    # 4. Observation (total plasma piperacillin, mg / L = mg/L) and combined
    #    residual error model
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
