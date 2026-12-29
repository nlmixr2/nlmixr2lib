Zahr_2021b_hydroxychloroquine_plasma <- function() {
  description <- paste0(
    "One-compartment population PK model for PLASMA hydroxychloroquine in ",
    "adults hospitalised with COVID-19 (Zahr 2021, Therapie; n = 104, 149 ",
    "plasma samples). First-order oral absorption with ka fixed to 1.15 1/h; ",
    "CL/F and V/F scale allometrically with body weight (exponents fixed to ",
    "0.75 and 1, reference 70 kg), with exponential IIV on both and an ",
    "additive residual error. Doses are labelled milligrams of ",
    "hydroxychloroquine sulfate. The paper's separately fitted whole-blood ",
    "model is Zahr_2021b_hydroxychloroquine_blood."
  )
  reference <- paste(
    "Zahr N, Urien S, Llopis B, Pourcher V, Paccoud O, Bleibtreu A, Mayaux J,",
    "Gandjbakhch E, Hekimian G, Combes A, Benveniste O, Saadoun D, Allenbach Y,",
    "Pinna B, Cacoub P, Funck-Brentano C, Salem JE.",
    "Pharmacokinetics and pharmacodynamics of",
    "hydroxychloroquine in hospitalized patients with COVID-19. Therapie.",
    "2021;76(4):285-295. doi:10.1016/j.therap.2021.01.056"
  )
  vignette <- "Zahr_2021b_hydroxychloroquine_covid19"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power on CL/F, (WT/70)^0.75, and on V/F, (WT/70)^1, both exponents fixed (Methods; Table 3 and its footnote). Table 2: mean 79 +/- 16 kg, range 40-150 kg, recorded at the time of HCQ sampling.",
      source_name = "BW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on CL/F and V/F; not retained (Results, Pharmacokinetic modelling)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Tested; not retained. 32% female (Table 2)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Tested (Methods); not retained."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Hepatic-function covariate tested; not retained. Source name ALAT."
    ),
    CRCL = list(
      description = "Renal function estimated by the MDRD equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Tested; not retained. Table 2: mean 86.0 +/- 33.6."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Tested; not retained."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested (Methods); not retained."
    ),
    PLT = list(
      description = "Platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Tested; retained only in the whole-blood model (Zahr_2021b_hydroxychloroquine_blood), not in the plasma model."
    ),
    WBC = list(
      description = "White blood cell count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Tested (Methods); not retained."
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      notes = "Tested (Methods); not retained."
    ),
    CONMED_AZITHROMYCIN = list(
      description = "Azithromycin co-prescription, 1 = yes",
      units = "(binary)",
      type = "binary",
      notes = "Co-prescription of azithromycin or of any macrolide was tested; not retained. 29 patients received a macrolide, 6 of them azithromycin. Intensive care vs medical ward was also tested and not retained."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 104L,
    n_studies = 1L,
    n_observations = "149 plasma hydroxychloroquine concentrations",
    age_range = "25-99 years (mean 63.0 +/- 14.4)",
    weight_range = "40-150 kg (mean 79 +/- 16; median 79)",
    sex_female_pct = 32,
    race_ethnicity = "Not reported (French single-centre cohort)",
    disease_state = paste0(
      "COVID-19 confirmed by RT-PCR, hospitalised: 31 in intensive care and ",
      "73 in medical wards. 10/104 had GFR < 30 mL/min/1.73 m^2 and 34/104 ",
      "ALAT above 3 times the upper limit of normal; 29 received a macrolide ",
      "(6 azithromycin)."
    ),
    dose_range = "Oral hydroxychloroquine sulfate (Plaquenil) 200-800 mg/day (mean 563 +/- 99), usually 200 mg t.i.d., for 1 to 11 days; 3 patients received an 800 mg loading dose",
    regions = "France (single centre, Paris)",
    assay = "Plasma U-HPLC with fluorometric detection",
    notes = paste0(
      "Retrospective therapeutic-drug-monitoring data (Table 2). Sampling ",
      "16.2 +/- 30 h after the last dose. Monolix 2019R2. The absorption ",
      "phase was not informed by the data, so ka was fixed from the ",
      "literature."
    )
  )

  ini({
    lka <- fixed(log(1.15)); label("First-order absorption rate constant (1/h)") # Table 3 'ka, h-1' = 1.15 Fixed; Methods: fixed as previously reported
    lcl <- log(45.9); label("Apparent clearance CL/F for a 70 kg patient (L/h)") # Table 3 'CL/F' = 45.9 (RSE 21.2%)
    lvc <- log(6690); label("Apparent volume of distribution V/F for a 70 kg patient (L)") # Table 3 'V/F, L' = 6690 (RSE 16.1%)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 3 'beta, CL/F*(BW/70)^beta' = 0.75 Fixed
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Table 3 'beta, V/F*(BW/70)^beta' = 1 Fixed

    # Monolix reports omega as the SD of the log-normal random effect; the
    # variances below are the squares. The SD reading reproduces the paper's
    # target-attainment claim (vignette).
    etalcl ~ 0.4761 # Table 3 'eta CL/F' = 0.69 (SD; RSE 25.1%) -> 0.69^2
    etalvc ~ 0.3721 # Table 3 'eta V/F' = 0.61 (SD; RSE 18.9%) -> 0.61^2

    # Table 3 prints the residual as 'sigma, ng/mL' = 64.1; an error in ng/mL
    # is additive. Methods and the footnote say 'proportional' (vignette Errata).
    addSd <- 64.1; label("Additive residual error on the plasma concentration (ng/mL)") # Table 3 'sigma, ng/mL' = 64.1 (RSE 9.76%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the unit of Table 3.
    Cc <- 1000 * central / vc
    Cc ~ add(addSd)
  })
}
