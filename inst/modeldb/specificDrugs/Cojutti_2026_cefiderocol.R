Cojutti_2026_cefiderocol <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for cefiderocol in",
    "critically ill adults receiving a 2 g loading dose over 3 h followed by",
    "therapeutic-drug-monitoring-guided continuous infusion. The volume of",
    "distribution is fixed at 13.5 L from earlier data; clearance rises",
    "exponentially with CKD-EPI 2021 estimated glomerular filtration rate. The",
    "eGFR effect is UNCENTRED, so exp(lcl) is the clearance extrapolated to",
    "eGFR = 0, not the clearance of a typical patient. Proportional residual",
    "error (Cojutti 2026).",
    sep = " "
  )
  reference <- paste(
    "Cojutti PG, De Paola R, Giorgi B, Rinaldi M, Ambretti S, Giannella M,",
    "Viale P, Pea F. Continuous infusion delivery may maximize cefiderocol",
    "effectiveness in treating carbapenem-resistant Acinetobacter baumannii",
    "and Pseudomonas aeruginosa infections in critically ill patients.",
    "J Antimicrob Chemother. 2026. doi:10.1093/jac/dkag379.",
    sep = " "
  )
  vignette <- "Cojutti_2026_cefiderocol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # A single state: the paper fitted a one-compartment model to steady-state
  # concentrations only (Methods, 'Population PK modelling'; Figure S1).
  compartmentData <- list(
    central = list(analyte = "cefiderocol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "CKD-EPI 2021 estimated glomerular filtration rate, BSA-normalized",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column eGFR. Methods: 'The CKD-EPI formula was used to",
        "estimate patient eGFR'; the Table 2 footnote names the 2021 CKD-EPI",
        "equation and gives the units mL/min/1.73 m^2. Applied UNCENTRED and",
        "EXPONENTIALLY, per the equation printed under Table 2:",
        "CLi = CLFDC x exp(beta_CLFDC x eGFRi + etaCL,i), where 'CLFDC is the",
        "typical clearance at an eGFR of zero'. Cohort median 74 mL/min/1.73 m^2",
        "(Table 1, IQR 26-109). eGFR was the only covariate retained; age,",
        "gender, weight and height were screened on CL (Methods). The Monte",
        "Carlo strata span eGFR 0-150 mL/min/1.73 m^2 (Figure 1).",
        sep = " "
      ),
      source_name = "eGFR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL and not retained (Methods; Figure S4). Cohort median 62, IQR 54-69 years (Table 1)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "male (0)",
      notes = "Screened on CL as 'gender' and not retained (Methods; Figure S4). 17 of 65 patients female (Table 1)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL and not retained (Methods; Figure S4). Cohort median 74, IQR 65-85 kg (Table 1)."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL and not retained (Methods; Figure S4). Not summarised in Table 1."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 1L,
    n_observations = 125L,
    age_range = "IQR 54-69 years (median 62)",
    weight_range = "IQR 65-85 kg (median 74)",
    sex_female_pct = 26.2,
    race_ethnicity = "not reported",
    disease_state = paste(
      "Critically ill adults with suspected or documented Gram-negative",
      "infections: hospital-acquired pneumonia 40%, bloodstream infection",
      "38.5%, bone and joint 7.7%, skin and soft tissue 4.6%,",
      "ventilator-associated pneumonia 3.1%, other 6.1%. 59/65 had an isolate,",
      "mostly carbapenem-resistant or -susceptible Acinetobacter baumannii,",
      "Pseudomonas aeruginosa and Stenotrophomonas maltophilia.",
      sep = " "
    ),
    renal_function = "CKD-EPI 2021 eGFR median 74, IQR 26-109 mL/min/1.73 m^2; serum creatinine median 1.04, IQR 0.60-2.54 mg/dL.",
    dose_range = paste(
      "2 g IV loading dose over 3 h, immediately followed by a continuous",
      "infusion initially chosen by eGFR and then adjusted by TDM; median",
      "maintenance dose 6000 mg/day (IQR 3000-6000).",
      sep = " "
    ),
    regions = "Italy (single centre: IRCCS Azienda Ospedaliero Universitaria di Bologna)",
    notes = paste(
      "Retrospective, February 2022 to February 2026. 125 steady-state total",
      "plasma concentrations by LC-MS/MS (median 50.6, range 4.7-375.4 mg/L),",
      "median 2 (range 1-8) TDM samples per patient, first sample at least",
      "2 days after the start of therapy. Fitted in Monolix 2024R1 (SAEM).",
      "Free concentrations were computed with a fixed 58% plasma protein",
      "binding (unbound fraction 0.42).",
      sep = " "
    )
  )

  ini({
    # Table 2 'Fixed effects'. Monolix estimated individual parameters on the
    # log scale ('All individual parameters were assumed to be log-normally
    # distributed', Methods); the linear values are log-transformed here.
    lcl <- log(1.24); label("Clearance at CRCL = 0, the uncentred intercept of the eGFR relationship (L/h)") # Table 2 CLFDC = 1.24 L/h (RSE 14.7%); footnote 'typical clearance at an eGFR of zero'
    lvc <- fixed(log(13.5)); label("Volume of distribution (L)") # Table 2 VFDC = 13.5 L, no RSE; Methods 'fixed at 13.5 L, based on previous data' (ref 23)

    # Table 2 'Covariate effect', applied as exp(beta * eGFR) per the equation
    # printed below Table 2.
    cov_crcl_cl <- 0.013; label("Exponential coefficient of CRCL on CL, uncentred (1/(mL/min/1.73 m^2))") # Table 2 beta_CLFDC = 0.013 (RSE 12.4%)

    # Table 2 'SD (CV%) of the random effects': a Monolix omega, the SD of the
    # normal random effect on log(CL); nlmixr2 takes the variance. The CV
    # column agrees: sqrt(exp(0.47^2) - 1) = 49.7% against the printed 49.35%,
    # which corresponds to an unrounded omega of 0.467.
    etalcl ~ 0.2209 # 0.47^2; Table 2 omega CLFDC = 0.47 (CV 49.35%, RSE 12.8%)

    # Table 2 'Error model': 'b, proportional residual error model'.
    propSd <- 0.32; label("Proportional residual error (fraction)") # Table 2 b = 0.32 (RSE 10.6%)
  })

  model({
    # Equation below Table 2: CLi = CLFDC x exp(beta_CLFDC x eGFRi + etaCL,i)
    cl <- exp(lcl + etalcl + cov_crcl_cl * CRCL)
    vc <- exp(lvc)

    kel <- cl / vc

    # One-compartment model with zero-order (infusion) input and linear
    # elimination (Methods; Figure S1)
    d/dt(central) <- -kel * central

    # Total cefiderocol plasma concentration (mg/L)
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
