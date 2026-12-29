Georgiou_2026_taniborbactam_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment population PK model for taniborbactam",
    "(VNRX-5133) after subcutaneous dosing in neutropenic CD-1 mice (Georgiou",
    "2026). Parameters are reported per kg because all mice were assumed to",
    "weigh 1 kg. First-order absorption with the absorption rate fixed;",
    "interindividual variability on clearance and intercompartmental clearance;",
    "an additive residual error on log-transformed concentrations. Developed in",
    "NONMEM to simulate free-drug exposures for the thigh-infection PK/PD",
    "analysis."
  )
  reference <- paste(
    "Georgiou P, Tsala M, Rossati A, Katsani G, Tsaganos T, Kavatha D, et al.",
    "Pharmacodynamic studies of taniborbactam (VNRX-5133) combined with",
    "cefepime against beta-lactamase-producing Gram-negative bacteria in a",
    "neutropenic murine thigh infection model. J Antimicrob Chemother.",
    "2026. doi:10.1093/jac/dkaf431.",
    "Parameter values from the supplement (Table S1); structure from the",
    "supplement ('Population pharmacokinetic model of taniborbactam').",
    sep = " "
  )
  vignette <- "Georgiou_2026_cefepime_taniborbactam_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "taniborbactam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "taniborbactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "taniborbactam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1)",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Neutropenic (cyclophosphamide-induced) female CD-1 mice, 7-8 weeks old,",
      "20-25 g, with a thigh infection; parameters expressed per kg because all",
      "mice were assumed to weigh 1 kg."
    ),
    dose_range = paste(
      "Six 2-fold increasing single subcutaneous doses of 2-64 mg/kg for the",
      "pharmacokinetic study (fractionated dosing up to 768 mg/kg total daily",
      "dose in the pharmacodynamic study)"
    ),
    notes = paste(
      "Two infection models (two bacterial strains) were pooled; place of",
      "infection and dose were screened as covariates on CL and Q but none was",
      "retained. Protein binding of taniborbactam was 19.6% (free fraction",
      "0.804). Plasma concentrations measured by LC-MS/MS 0-8 h after a single",
      "subcutaneous dose, 2 animals per timepoint."
    )
  )

  ini({
    # Structural parameters (per kg; all mice assumed to weigh 1 kg)
    lka <- fixed(log(20)); label("Absorption rate constant (1/h)") # Table S1 'Absorption rate (h-1)' = 20 (fixed)
    lcl <- log(1.49); label("Clearance (L/h/kg)") # Table S1 'Clearance (L/h/Kg)' = 1.49 (3% RSE)
    lvc <- log(0.628); label("Central volume of distribution (L/kg)") # Table S1 'Central volume of distribution (L/Kg)' = 0.628 (4% RSE)
    lvp <- log(0.926); label("Peripheral volume of distribution (L/kg)") # Table S1 'Peripheral volume of distribution (L/Kg)' = 0.926 (1% RSE)
    lq <- log(0.109); label("Intercompartmental clearance (L/h/kg)") # Table S1 'Intercompartmental clearance (L/h)' = 0.109 (10% RSE)

    # IIV (exponential eta model); omega^2 = log(1 + CV^2) from the reported CV%
    etalcl ~ 0.019939 # Table S1 'IPV (%)' on clearance = 14.2% CV -> log(1 + 0.142^2)
    etalq ~ 0.307392 # Table S1 'IPV (%)' on intercompartmental clearance = 60.7% CV -> log(1 + 0.607^2)

    # Residual error: additive on log-transformed concentrations (log-normal)
    expSd <- 0.155; label("Additive residual SD on log-transformed concentrations (unitless)") # Table S1 'Residual error' = 0.155 (15% RSE)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
