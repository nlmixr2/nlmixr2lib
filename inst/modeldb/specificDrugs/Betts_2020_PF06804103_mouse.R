Betts_2020_PF06804103_mouse <- function() {
  description <- paste(
    "Preclinical (mouse; non-tumor-bearing female athymic nu/nu). Two-compartment",
    "linear PK model for the antibody-drug conjugate (ADC) PF-06804103, a",
    "site-specific anti-HER2 ADC, fitted to mean ADC concentrations after a",
    "single 3 mg/kg IV bolus (Betts 2020). Doses and volumes are per kg body",
    "weight. These are the mouse PK parameters held fixed when the",
    "PF-06804103 xenograft tumor-growth-inhibition models",
    "(Betts_2020_PF06804103_*_mouse_tgi) were fitted; the simulated Cc is the",
    "concentration input those models take."
  )
  reference <- paste(
    "Betts A, Clark T, Jasper P, Tolsma J, van der Graaf PH, Graziani EI,",
    "Rosfjord E, Sung M, Ma D, Barletta F. Use of translational modeling and",
    "simulation for quantitative comparison of PF-06804103, a new generation",
    "HER2 ADC, with Trastuzumab-DM1. J Pharmacokinet Pharmacodyn.",
    "2020;47(5):513-526. doi:10.1007/s10928-020-09702-3. Parameters from",
    "Table 1 (mouse column).",
    sep = " "
  )
  vignette <- "Betts_2020_her2_adc_translation"
  units <- list(time = "day", dosing = "mg/kg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "PF-06804103 (conjugated ADC)", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "PF-06804103 (conjugated ADC)", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (female athymic nu/nu, non-tumor-bearing)",
    n_subjects = 4L,
    n_studies = 1L,
    sex_female_pct = 100,
    disease_state = "healthy (non-tumor-bearing)",
    dose_range = "3 mg/kg single IV bolus",
    regions = "preclinical (Pfizer)",
    notes = paste(
      "n = 4 per dose; blood sampled pre-dose and at 0.083, 6, 24, 48, 96,",
      "168 and 336 h. ADC (antibody with at least one conjugated payload)",
      "measured by Gyrolab immunoassay. The mean concentrations were fitted,",
      "so no between-animal variability was estimated."
    )
  )

  ini({
    lvc <- log(61.0); label("Central volume of distribution Vc (mL/kg)") # Table 1, mouse: Vc = 61.0 mL/kg
    lcl <- log(22.8); label("Clearance CL (mL/day/kg)") # Table 1, mouse: CL = 22.8 mL/day/kg
    lvp <- log(56.2); label("Peripheral volume of distribution Vp (mL/kg)") # Table 1, mouse: Vp = 56.2 mL/kg
    lq <- log(35.0); label("Intercompartmental clearance Q (mL/day/kg)") # Table 1, mouse: Q = 35.0 mL/day/kg

    # Mean data were fitted and no residual error is reported (Table 1
    # footnote b). Held at zero so the model simulates the typical curve.
    propSd <- fixed(0); label("Proportional residual error; not reported in the source (fraction)")
  })
  model({
    vc <- exp(lvc)
    cl <- exp(lcl)
    vp <- exp(lvp)
    q <- exp(lq)

    # Table 1 footnote a: kel = CL/Vc, k12 = Q/Vc, k21 = Q/Vp.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg divided by mL/kg is mg/mL; x 1000 gives ug/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
