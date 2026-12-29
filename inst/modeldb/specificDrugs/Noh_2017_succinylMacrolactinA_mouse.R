Noh_2017_succinylMacrolactinA_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment population PK model for",
    "7-O-succinyl macrolactin A (SMA) after single intraperitoneal injection",
    "of Tris SMA salt (100 mg/kg salt; 80.58 mg/kg SMA free-acid equivalent)",
    "in male ICR mice, with first-order absorption, fixed bioavailability",
    "(F = 0.2), and linear elimination (Noh and Kang 2017). Parameters are",
    "body-weight normalised (L/h/kg, L/kg) to match mg/kg SMA free-acid",
    "equivalent dosing.",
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
    depot = list(
      analyte = "7-O-succinyl macrolactin A",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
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
    species = "mouse (ICR, male)",
    n_subjects = 25,
    n_studies = 1,
    weight_range = "28-34 g",
    sex_female_pct = 0,
    disease_state = "Healthy male ICR mice",
    dose_range = "100 mg/kg Tris SMA salt single IP injection (80.58 mg/kg SMA free-acid equivalent)",
    notes = paste(
      "Materials and Methods ('Animals', 'Pharmacokinetic experiments') and",
      "Results ('Compartmental analysis'): 25 male ICR mice contributing 45",
      "plasma samples (1-2 retro-orbital samples per mouse at 2, 5, 10, 15,",
      "30, 45, 60, 90, and 120 min; LLOQ 20 ng/mL). Dosing was specified as",
      "100 mg/kg Tris SMA salt (MW 623.74 g/mol), corresponding to 80.58 mg/kg",
      "SMA free acid (MW 502.60 g/mol; factor 0.8058).",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Table 2; Methods 'Model-dependent analysis')
    lka <- log(15.3)
    label("Intraperitoneal absorption rate constant (1/h)") # Table 2, row 'ka (h-1)' = 15.3 (7% RSE)
    lcl <- log(2.39)
    label("Total body clearance (L/h/kg)") # Table 2, row 'CL (L/h/kg)' = 2.39 (4% RSE)
    lvc <- log(0.296)
    label("Central volume of distribution (L/kg)") # Table 2, row 'V2 (L/kg)' = 0.296 (9% RSE)
    lvp <- log(0.384)
    label("Peripheral volume of distribution (L/kg)") # Table 2, row 'V3 (L/kg)' = 0.384 (6% RSE); text omits '/kg'
    lq <- log(1.57)
    label("Intercompartmental clearance (L/h/kg)") # Table 2, row 'Q (L/h/kg)' = 1.57 (14% RSE)
    lfdepot <- fixed(log(0.2))
    label("Intraperitoneal bioavailability, from Jung et al. 2014 (fraction)") # Methods ('Model-dependent analysis'): F = 0.2

    # Inter-individual variability (Table 2; omega^2 = log(CV^2 + 1))
    etalcl ~ 0.01914 # Table 2, row 'omega_CL' = 13.9% (21% RSE); variance = log(0.139^2 + 1) = 0.01914

    # Residual error (Table 2; combined additive + proportional SD)
    addSd <- 0.0111
    label("Additive residual error SD (mg/L)") # Table 2, row 'sigma_add for SMA' = 0.0111 (16% RSE)
    propSd <- 0.216
    label("Proportional residual error SD (fraction)") # Table 2, row 'sigma_prop for SMA' = 0.216 (22% RSE)
  })

  model({
    # Individual parameters
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    fdepot <- exp(lfdepot)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ODE system (Figure 3A)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Bioavailability
    f(depot) <- fdepot

    # Observation and residual error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
