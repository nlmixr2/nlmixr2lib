Noh_2017_succinylMacrolactinA_dog <- function() {
  description <- paste(
    "Preclinical (dog). Two-compartment population PK model for",
    "7-O-succinyl macrolactin A (SMA) after single intravenous bolus",
    "administration of Tris SMA salt (25 mg/kg salt; 20.14 mg/kg SMA",
    "free-acid equivalent) in male beagle dogs, with linear elimination and",
    "no inter-individual variability (omitted by authors due to small sample",
    "size, n = 3) (Noh and Kang 2017). Parameters are body-weight normalised",
    "(L/h/kg, L/kg) to match mg/kg SMA free-acid equivalent dosing.",
    sep = " "
  )
  reference <- paste(
    "Noh K, Kang W. Calculation of a First-In-Man Dose of 7-O-Succinyl",
    "Macrolactin A Based on Allometric Scaling of Data from Mice, Rats, and",
    "Dogs. Biomol Ther (Seoul). 2017;25(6):648-658.",
    "doi:10.4062/biomolther.2016.192.",
    sep = " "
  )
  vignette <- "Noh_2017_succinylMacrolactinA"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "7-O-succinyl macrolactin A",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "7-O-succinyl macrolactin A",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "dog (beagle, male)",
    n_subjects = 3,
    n_studies = 1,
    sex_female_pct = 0,
    disease_state = "Healthy male beagle dogs",
    dose_range = "25 mg/kg Tris SMA salt single IV bolus (20.14 mg/kg SMA free-acid equivalent)",
    notes = paste(
      "Materials and Methods ('Pharmacokinetic experiments') and Results",
      "('Compartmental analysis'): 3 male beagle dogs contributing 27 plasma",
      "samples from the jugular vein at 2, 5, 15, 30, 45, 60, 90, 120, 180,",
      "240, and 360 min (LLOQ 20 ng/mL). Body weight not explicitly stated in",
      "text (~9.0-9.5 kg from Figs. 5-6 log10(WT) ~= 0.95). Inter-individual",
      "variability was omitted by the authors because the sample size was",
      "small. Dosing was specified as Tris SMA salt (MW 623.74 g/mol;",
      "free-acid factor 0.8058).",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Table 4)
    lcl <- log(1.7)
    label("Total body clearance (L/h/kg)") # Table 4, row 'CL (L/h/kg)' = 1.7 (6% RSE); text typo prints 1.4, refuted by Table 4, Discussion, Fig. 4B, and Fig. 5A
    lvc <- log(0.31)
    label("Central volume of distribution (L/kg)") # Table 4, row 'V1 (L/kg)' = 0.31 (6% RSE)
    lvp <- log(0.108)
    label("Peripheral volume of distribution (L/kg)") # Table 4, row 'V2 (L/kg)' = 0.108 (2% RSE); text omits '/kg'
    lq <- log(0.068)
    label("Intercompartmental clearance (L/h/kg)") # Table 4, row 'Q (L/h/kg)' = 0.068 (3% RSE)

    # Residual error (Table 4; proportional SD only, no IIV)
    propSd <- 0.288
    label("Proportional residual error SD (fraction)") # Table 4, row 'sigma_prop for SMA' = 0.288 (7% RSE)
  })

  model({
    # Structural parameters (no IIV reported in Table 4)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ODE system (Figure 3C)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Observation and residual error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
