Noh_2017_succinylMacrolactinA_rat <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment population PK model with saturable",
    "Michaelis-Menten elimination for 7-O-succinyl macrolactin A (SMA) after",
    "single intravenous bolus administration of Tris SMA salt (10, 30, and",
    "90 mg/kg salt; 8.06, 24.17, and 72.52 mg/kg SMA free-acid equivalent)",
    "in male Sprague-Dawley rats (Noh and Kang 2017). Parameters are",
    "body-weight normalised (mg/h/kg, L/h/kg, L/kg) to match mg/kg SMA",
    "free-acid equivalent dosing.",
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
    species = "rat (Sprague-Dawley, male)",
    n_subjects = 15,
    n_studies = 1,
    sex_female_pct = 0,
    disease_state = "Healthy male Sprague-Dawley rats",
    dose_range = "10, 30, and 90 mg/kg Tris SMA salt single IV bolus (n = 5 per dose; 8.06, 24.17, and 72.52 mg/kg SMA free-acid equivalent)",
    notes = paste(
      "Materials and Methods ('Pharmacokinetic experiments') and Results",
      "('Compartmental analysis'): 15 male Sprague-Dawley rats contributing",
      "141 plasma samples from the jugular vein at 2, 5, 10, 20, 30, 45, 60,",
      "75, 90, and 120 min (LLOQ 20 ng/mL). Body weight not explicitly stated",
      "in text (~0.30 kg from Figs. 5-6 log10(WT) ~= -0.52). Dosing was",
      "specified as Tris SMA salt (MW 623.74 g/mol; free-acid factor 0.8058).",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Table 3)
    lvmax <- log(260)
    label("Maximum elimination rate Vmax (mg/h/kg)") # Table 3, row 'Vmax (mg/h/kg)' = 260 (20% RSE)
    lkm <- log(78.1)
    label("Michaelis-Menten constant Km (mg/L)") # Table 3, row 'Km (mg/L)' = 78.1 (28% RSE)
    lvc <- log(0.173)
    label("Central volume of distribution (L/kg)") # Table 3, row 'V1 (L/kg)' = 0.173 (14% RSE)
    lvp <- log(0.201)
    label("Peripheral volume of distribution (L/kg)") # Table 3, row 'V2 (L/kg)' = 0.201 (9% RSE)
    lq <- log(1.31)
    label("Intercompartmental clearance (L/h/kg)") # Table 3, row 'Q (L/h/kg)' = 1.31 (20% RSE)

    # Inter-individual variability (Table 3; omega^2 = log(CV^2 + 1))
    etalvmax ~ 0.02109 # Table 3, row 'omega_vmax' = 14.6% (33% RSE); variance = log(0.146^2 + 1) = 0.02109

    # Residual error (Table 3; combined additive + proportional SD)
    addSd <- 0.0466
    label("Additive residual error SD (mg/L)") # Table 3, row 'sigma_add for SMA' = 0.0466 (26% RSE)
    propSd <- 0.192
    label("Proportional residual error SD (fraction)") # Table 3, row 'sigma_prop for SMA' = 0.192 (15% RSE)
  })

  model({
    # Individual parameters
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # Micro-constants
    k12 <- q / vc
    k21 <- q / vp

    # Concentration and ODE system (Figure 3B)
    Cc <- central / vc
    d/dt(central) <- -vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Residual error
    Cc ~ add(addSd) + prop(propSd)
  })
}
