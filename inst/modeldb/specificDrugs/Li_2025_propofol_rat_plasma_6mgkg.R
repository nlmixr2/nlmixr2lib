Li_2025_propofol_rat_plasma_6mgkg <- function() {
  description <- paste(
    "Preclinical (rat). Two-compartment intravenous bolus pharmacokinetic",
    "model for plasma propofol (Cp-pro) in mechanically ventilated male",
    "Sprague-Dawley rats receiving the low-dose 6 mg/kg (1 ED50; mean 2.07 mg)",
    "bolus (Group BL, n = 6; Li 2025 Table 1). Parameters are the arithmetic",
    "means of individual two-step least-squares fits in Phoenix WinNonlin",
    "(V1, K10, K12, K21); no population mixed-effects inter-individual",
    "variability or residual error model was reported, so no etas are included",
    "and propSd is held at 0 for deterministic typical-value simulation.",
    "Companion models from the same paper package the medium- and high-dose",
    "plasma fits (Li_2025_propofol_rat_plasma_12mgkg,",
    "Li_2025_propofol_rat_plasma_24mgkg) and the three independent exhaled",
    "breath fits (Li_2025_propofol_rat_breath_6mgkg,",
    "Li_2025_propofol_rat_breath_12mgkg, Li_2025_propofol_rat_breath_24mgkg).",
    sep = " "
  )
  reference <- paste(
    "Li X, Chang P, Liu X, Kang Y, Zhao Z, Duan Y, Zhang W. (2025).",
    "Exhaled propofol monitoring for plasma drug prediction in rats.",
    "Frontiers in Veterinary Science 12:1540413.",
    "doi:10.3389/fvets.2025.1540413. PMID: 40012751. PMCID: PMC11862916.",
    sep = " "
  )
  vignette <- "Li_2025_propofol_rat"
  units <- list(time = "min", dosing = "mg", concentration = "ug/mL")

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "propofol",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "propofol",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "12-15 weeks",
    weight_range = "mean (SD) 344 (21) g in Group BL (overall 18-rat cohort 350 +/- 50 g)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy mechanically ventilated rats under pentobarbital sodium",
      "anesthesia (35 mg/kg IP induction, one-third dose every 30 min",
      "maintenance; pure O2, 60 breaths/min, tidal volume 1.5 mL/100 g,",
      "I:E 1:1, 0.9% saline 8 mL/kg/h, rectal temperature 36.5 +/- 0.5 degC)"
    ),
    dose_range = paste(
      "Single IV bolus of 6 mg/kg (1 ED50; mean administered dose 2.07 +/- 0.13 mg)",
      "via tail vein at 0.4 mL per 30 s (Group BL, low-dose group)"
    ),
    regions = "China (West China Hospital, Sichuan University, Chengdu)",
    notes = paste(
      "Femoral artery blood (0.2 mL) sampled at 0, 1, 3, 5, 10, 20, 30, 60, 90,",
      "and 120 min post-administration and assayed for plasma propofol by",
      "HPLC-fluorescence (ex 276 nm, em 310 nm; thymol internal standard).",
      "Phoenix WinNonlin two-step individual least-squares two-compartment",
      "fits (Table 1, Group BL Cp-pro): mean (SD) V1 = 0.25 (0.05) L,",
      "CL = 0.06 (0.01) L/min, K10 = 0.23 (0.05) 1/min, K12 = 0.16 (0.05) 1/min,",
      "K21 = 0.05 (0.02) 1/min, T1/2alpha = 1.81 (0.49) min,",
      "T1/2beta = 29.57 (10.96) min, AUC0-120 = 38.08 (6.92) min*ug/mL,",
      "Cmax = 5.71 (0.94) ug/mL, Tmax = 1.00 (0.00) min.",
      sep = " "
    )
  )

  ini({
    # Phoenix WinNonlin two-compartment IV bolus primary micro-rate parameters
    # (means of n = 6 individual least-squares fits; Table 1, Group BL Cp-pro).
    # V1 is reported in mg/(ug/mL) = L (mg / L = ug/mL).
    lvc  <- log(0.25); label("Central apparent volume of distribution V1 (L)")               # Table 1, Group BL Cp-pro: V1 = 0.25 (0.05) mg/(ug/mL) = L
    lkel <- log(0.23); label("Elimination rate constant K10 (1/min)")                        # Table 1, Group BL Cp-pro: K10 = 0.23 (0.05) 1/min
    lk12 <- log(0.16); label("Central-to-peripheral distribution rate constant K12 (1/min)") # Table 1, Group BL Cp-pro: K12 = 0.16 (0.05) 1/min
    lk21 <- log(0.05); label("Peripheral-to-central redistribution rate constant K21 (1/min)") # Table 1, Group BL Cp-pro: K21 = 0.05 (0.02) 1/min

    # Not reported: WinNonlin two-step individual least-squares fits report no
    # residual-error magnitude; set to 0 for typical-value simulation.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)") # Li 2025 Methods & Table 1: no residual-error model reported
  })

  model({
    vc  <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    d/dt(central)     <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma propofol concentration Cp-pro: dose in mg / V1 in L = ug/mL (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
