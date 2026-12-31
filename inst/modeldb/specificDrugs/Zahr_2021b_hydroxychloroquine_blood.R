Zahr_2021b_hydroxychloroquine_blood <- function() {
  description <- paste0(
    "One-compartment population PK model for WHOLE-BLOOD hydroxychloroquine ",
    "in adults hospitalised with COVID-19 (Zahr 2021, Therapie; Table 4, 98 ",
    "patients). First-order oral absorption with ka fixed to 0.75 1/h; CL/F ",
    "and V/F scale allometrically with body weight (exponents fixed to 0.75 ",
    "and 1, reference 70 kg) and V/F falls with platelet count (power ",
    "-0.726, reference 300 x 10^9/L). Proportional residual error. The ",
    "between-subject variances are not reported and are fixed to zero. ",
    "Doses are labelled milligrams of hydroxychloroquine sulfate. The ",
    "paper's separately fitted plasma model is ",
    "Zahr_2021b_hydroxychloroquine_plasma."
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
      notes = "Allometric power on CL/F, (WT/70)^0.75, and on V/F, (WT/70)^1, both exponents fixed (Methods; Table 4 and its footnote). Table 2: mean 79 +/- 16 kg, range 40-150 kg, recorded at the time of HCQ sampling.",
      source_name = "BW"
    ),
    PLT = list(
      description = "Platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on V/F, (PLT/300)^-0.726 (Table 4 and its footnote). The paper prints the normaliser as 300,000 (platelets per uL), the same value as 300 x 10^9/L. Table 2: mean 313 +/- 134, range 52-753 x 10^9/L, recorded at the time of HCQ sampling.",
      source_name = "PLAT"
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
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 98L,
    n_studies = 1L,
    n_observations = "135 whole-blood hydroxychloroquine concentrations (Table 1 footnote, which gives 96 patients; the Table 4 title gives 98)",
    age_range = "25-99 years (mean 63.0 +/- 14.4; whole 104-patient cohort, Table 2)",
    weight_range = "40-150 kg (mean 79 +/- 16; whole cohort)",
    sex_female_pct = 32,
    race_ethnicity = "Not reported (French single-centre cohort)",
    disease_state = paste0(
      "COVID-19 confirmed by RT-PCR, hospitalised in intensive care or ",
      "medical wards (whole cohort: 31 intensive care, 73 ward)."
    ),
    dose_range = "Oral hydroxychloroquine sulfate (Plaquenil) 200-800 mg/day (mean 563 +/- 99), usually 200 mg t.i.d., for 1 to 11 days",
    regions = "France (single centre, Paris)",
    assay = "Whole-blood U-HPLC with fluorometric detection",
    notes = paste0(
      "Retrospective therapeutic-drug-monitoring data; Table 2 describes the ",
      "104-patient cohort, of whom 96-98 contributed blood samples. Blood ",
      "concentrations 586 +/- 457 ng/mL (range 50-2792); blood/plasma ratio ",
      "4.0 +/- 2.3. Monolix 2019R2."
    )
  )

  ini({
    lka <- fixed(log(0.75)); label("First-order absorption rate constant (1/h)") # Table 4 'ka, h-1' = 0.75 fixed; Methods: fixed as previously reported
    lcl <- log(14.7); label("Apparent whole-blood clearance CL/F for a 70 kg patient (L/h)") # Table 4 'CL/F' = 14.7 (RSE 13.5%)
    lvc <- log(1990); label("Apparent whole-blood volume of distribution V/F for a 70 kg patient with 300 x 10^9/L platelets (L)") # Table 4 'V/F, L' printed 1.990 (RSE 15.9%) = 1990 L per Table 1 'Blood COVID-19 V/F, L' = 1990
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 4 'beta, CL/F*(BW/70)^beta' = 0.75 fixed
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on V/F (unitless)") # Table 4 'beta, V/F*(BW/70)^beta' = 1 fixed
    cov_plt_vc <- -0.726; label("Power exponent of platelet count on V/F (unitless)") # Table 4 'beta, V/F*(PLAT/300,000)^beta' = -0.726 (RSE 37%)

    # Methods: between-subject variability estimated on CL/F and V/F, but the
    # Table 4 eta cells are blank; fixed to zero (vignette Errata).
    etalcl ~ fixed(0) # Table 4 'eta CL/F' blank (not reported)
    etalvc ~ fixed(0) # Table 4 'eta V/F' blank (not reported)

    propSd <- 0.272; label("Proportional residual error on the whole-blood concentration (fraction)") # Table 4 'sigma, proportional' = 0.272 (RSE 12.2%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (PLT / 300)^cov_plt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # mg / L = ug/mL; x 1000 gives ng/mL, the unit of Table 2.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
