Larsson_2024_azd4604 <- function() {
  description <- paste(
    "Two-compartment linear population PK model for inhaled AZD4604",
    "(selective JAK1 inhibitor) in healthy participants and patients with",
    "asthma, with rapid inhalation absorption represented as an IV bolus",
    "input into the central compartment (PAGE 32, 2024, Abstr 11032)"
  )
  reference <- paste(
    "Larsson J, Nilsson M, Hasselberg A, Gurcan E, Hughes R, Hedstrom U,",
    "Riff C. Pharmacokinetics of inhaled AZD4604 supports lack of JAK1",
    "systemic activity at therapeutic dose. PAGE 32 (2024) Abstr 11032",
    "[www.page-meeting.org/?abstract=11032]."
  )
  vignette <- "Larsson_2024_azd4604"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "AZD4604",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "AZD4604",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 31L,
    n_observations = 1150L,
    n_studies = 1L,
    age_range = "not reported in abstract",
    weight_range = "not reported in abstract",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in abstract",
    disease_state = paste(
      "Healthy participants (n = 18; ~700 plasma PK observations) and",
      "patients with asthma (n = 13; ~450 plasma PK observations) in a",
      "3-part phase 1 study (NCT04769869)"
    ),
    dose_range = paste(
      "0.4-3 mg inhaled AZD4604 twice daily (BID) for 7 days (healthy",
      "participants) and 10 days (patients)"
    ),
    regions = "not reported in abstract",
    notes = paste(
      "Pooled phase 1 multiple-dose study NCT04769869 (3-part study).",
      "Approximately 700 observations from 18 healthy participants and",
      "450 observations from 13 patients (total ~1150 observations from",
      "31 subjects; Larsson 2024 PAGE 32 Results). Baseline demographics",
      "(age, weight, sex, race) are not reported in the abstract.",
      "Developed in NONMEM 7.4.4 with PsN 4.9.0; profiles simulated in R 4.4.1."
    )
  )

  ini({
    # Structural apparent PK parameters (/F). After inhalation, absorption was
    # very fast (Cmax at the first post-dose sample, 5 min) and was modeled as
    # an IV bolus input into the central compartment; bioavailability F is not
    # separable, so all clearance and volume parameters are apparent (/F).
    lcl <- log(21.4)
    label("Apparent clearance CL/F (L/h)") # Larsson 2024 PAGE 32 Results: CL/F 21.4 L/hr
    lvc <- log(106.1)
    label("Apparent central volume of distribution Vc/F (L)") # Larsson 2024 PAGE 32 Results: Vc/F 106.1 L
    lq <- log(1230)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Larsson 2024 PAGE 32 Results: Q/F 1230 L/hr
    lvp <- log(1000)
    label("Apparent peripheral volume of distribution Vp/F (L)") # Larsson 2024 PAGE 32 Results: Vp/F 1000 L

    # Inter-individual variability (log-normal). Abstract assigns IIV to the
    # clearance parameters (CL/F, Q/F) and central volume (Vc/F), reported as
    # omega (SD): 0.24, 0.54, and 0.29; Vp/F has no IIV ('-'). Encoded here as
    # OMEGA variances omega^2 (24.4%, 58.2%, and 29.6% CV). Off-diagonal
    # covariances were not reported and are omitted (diagonal OMEGA).
    etalcl ~ 0.24^2 # Larsson 2024 PAGE 32 Results: CL/F IIV omega = 0.24 -> variance 0.0576 (24.4% CV)
    etalvc ~ 0.54^2 # Larsson 2024 PAGE 32 Results: Vc/F IIV omega = 0.54 -> variance 0.2916 (58.2% CV)
    etalq ~ 0.29^2 # Larsson 2024 PAGE 32 Results: Q/F IIV omega = 0.29 -> variance 0.0841 (29.6% CV)

    # Residual error: additive on natural-log scale (sigma = 0.15).
    expSd <- 0.15
    label("Additive residual error on natural-log scale (unitless)") # Larsson 2024 PAGE 32 Results: residual error sigma = 0.15
  })

  model({
    # Individual apparent PK parameters (/F; no covariates in final model)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear ODEs (inhaled dose administered as IV bolus into central)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma concentration (mg/L = ug/mL) and log-additive residual error
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
