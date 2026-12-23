Georgiou_2026_cefepime_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment population PK model for cefepime after",
    "subcutaneous dosing in neutropenic CD-1 mice (Georgiou 2026). Parameters",
    "are reported per kg because all mice were assumed to weigh 1 kg. The model",
    "described the plasma profile well up to 2 h, the dosing interval used in",
    "the thigh-infection pharmacodynamic study. The source reports only typical",
    "values (no interindividual or residual variability), so those are encoded",
    "as fixed at zero."
  )
  reference <- paste(
    "Georgiou P, Tsala M, Rossati A, Katsani G, Tsaganos T, Kavatha D, et al.",
    "Pharmacodynamic studies of taniborbactam (VNRX-5133) combined with",
    "cefepime against beta-lactamase-producing Gram-negative bacteria in a",
    "neutropenic murine thigh infection model. J Antimicrob Chemother.",
    "2026. doi:10.1093/jac/dkaf431.",
    "Parameters from the Results ('Pharmacokinetics'): cefepime one-compartment",
    "model with Ka = 15 /h, Vc = 0.486 L/kg, CL = 3.024 L/h/kg.",
    sep = " "
  )
  vignette <- "Georgiou_2026_cefepime_taniborbactam_mouse"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "cefepime", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cefepime", units = "mg", specimen = "plasma", verified = TRUE)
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
      "Six 2-fold increasing single subcutaneous doses of 4-128 mg/kg for the",
      "pharmacokinetic study (q2h regimens of 48-1536 mg/kg total daily dose in",
      "the pharmacodynamic study)"
    ),
    notes = paste(
      "The one-compartment model described the cefepime profile well up to 2 h,",
      "the cefepime dosing interval in the pharmacodynamic study. Protein",
      "binding of cefepime was 20% (free fraction 0.80). Plasma concentrations",
      "measured by LC-MS/MS 0-8 h after a single subcutaneous dose, 2 animals",
      "per timepoint. The source reports no variability estimates."
    )
  )

  ini({
    # Structural parameters (per kg; all mice assumed to weigh 1 kg)
    lka <- log(15); label("Absorption rate constant (1/h)") # Results 'Pharmacokinetics': cefepime Ka = 15 h-1
    lcl <- log(3.024); label("Clearance (L/h/kg)") # Results 'Pharmacokinetics': cefepime CL = 3.024 (L/h/kg)
    lvc <- log(0.486); label("Central volume of distribution (L/kg)") # Results 'Pharmacokinetics': cefepime Vc = 0.486 L/kg

    # The source reports only typical values; no IIV or residual error is given.
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)")
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
