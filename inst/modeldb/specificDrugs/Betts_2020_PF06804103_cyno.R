Betts_2020_PF06804103_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). Two-compartment linear population PK",
    "model for the site-specific anti-HER2 antibody-drug conjugate (ADC)",
    "PF-06804103 after repeated IV bolus doses of 3, 6 and 12 mg/kg every",
    "3 weeks (Betts 2020). Doses and volumes are per kg body weight;",
    "between-animal variability on the central volume and clearance and a",
    "proportional residual error (Monolix). PK was linear because cynomolgus",
    "monkeys have no shed HER2 extracellular domain. These are the parameters",
    "scaled allometrically to the human PF-06804103 TMDD prediction",
    "(Betts_2020_PF06804103_human_tmdd)."
  )
  reference <- paste(
    "Betts A, Clark T, Jasper P, Tolsma J, van der Graaf PH, Graziani EI,",
    "Rosfjord E, Sung M, Ma D, Barletta F. Use of translational modeling and",
    "simulation for quantitative comparison of PF-06804103, a new generation",
    "HER2 ADC, with Trastuzumab-DM1. J Pharmacokinet Pharmacodyn.",
    "2020;47(5):513-526. doi:10.1007/s10928-020-09702-3. Parameters from",
    "Table 1 (cynomolgus monkey column and footnote c).",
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
    species = "cynomolgus monkey",
    n_subjects = 22L,
    n_studies = 1L,
    sex_female_pct = 50,
    disease_state = "healthy",
    dose_range = "3, 6 and 12 mg/kg IV bolus every 3 weeks for 3 doses",
    regions = "preclinical (Pfizer)",
    notes = paste(
      "3 and 6 mg/kg: 3 males + 3 females each; 12 mg/kg: 5 males + 5",
      "females. Blood sampled pre-dose and at 0.083, 6, 24, 72, 168, 336 and",
      "504 h post-dose. ADC measured by Gyrolab immunoassay. The terminal",
      "half-life was about 7 days."
    )
  )

  ini({
    lvc <- log(38.1); label("Central volume of distribution Vc (mL/kg)") # Table 1, cynomolgus monkey: Vc = 38.1 mL/kg (CV 3%)
    lcl <- log(7.2); label("Clearance CL (mL/day/kg)") # Table 1, cynomolgus monkey: CL = 7.2 mL/day/kg (CV 5%)
    lvp <- log(20.2); label("Peripheral volume of distribution Vp (mL/kg)") # Table 1, cynomolgus monkey: Vp = 20.2 mL/kg (CV 7%)
    lq <- log(19.2); label("Intercompartmental clearance Q (mL/day/kg)") # Table 1, cynomolgus monkey: Q = 19.2 mL/day/kg (CV 18%)

    # Monolix reports omega as the standard deviation of the log-normal
    # random effect; the variances below are its square.
    etalvc ~ 0.00346921 # Table 1 footnote c: 'Omega V1' = 0.0589 (SD; 0.0589^2)
    etalcl ~ 0.0484 # Table 1 footnote c: 'Omega CL' = 0.22 (SD; 0.22^2)

    propSd <- 0.131; label("Proportional residual error (fraction)") # Table 1 footnote c: proportional error = 0.131
  })
  model({
    vc <- exp(lvc + etalvc)
    cl <- exp(lcl + etalcl)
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
