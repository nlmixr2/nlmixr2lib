Li_2025_propofol_rat_breath_12mgkg <- function() {
  description <- paste(
    "Preclinical (rat). Empirical two-compartment intravenous bolus",
    "pharmacokinetic model for exhaled breath propofol (Ce-pro, ppbv) in",
    "mechanically ventilated male Sprague-Dawley rats receiving the",
    "medium-dose 12 mg/kg (2 ED50; mean 4.76 mg) bolus (Group BM, n = 6;",
    "Li 2025 Table 1). Li 2025 fitted Ce-pro and Cp-pro independently in",
    "Phoenix WinNonlin via a two-step individual least-squares approach;",
    "V1 (mg/ppbv) is an apparent scaling volume mapping the IV bolus dose",
    "amount (mg) directly to exhaled breath concentration (ppbv, represented",
    "by Cc). No population mixed-effects inter-individual variability or",
    "residual error model was reported, so no etas are included and propSd is",
    "held at 0 for deterministic typical-value simulation. Companion models",
    "package the low- and high-dose exhaled breath fits",
    "(Li_2025_propofol_rat_breath_6mgkg, Li_2025_propofol_rat_breath_24mgkg)",
    "and the three independent plasma fits (Li_2025_propofol_rat_plasma_6mgkg,",
    "Li_2025_propofol_rat_plasma_12mgkg, Li_2025_propofol_rat_plasma_24mgkg).",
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
  units <- list(time = "min", dosing = "mg", concentration = "ppbv")

  covariateData <- list()

  # Exhaled breath is not a member of conventions$specimenVocabulary, and this
  # empirical WinNonlin fit doses mg directly into central and scales to ppbv
  # via apparent V1 (mg/ppbv); both states use specimen = "not applicable".
  compartmentData <- list(
    central = list(
      analyte = "propofol",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "propofol",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "12-15 weeks",
    weight_range = "mean (SD) 330 (32) g in Group BM (overall 18-rat cohort 350 +/- 50 g)",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy mechanically ventilated rats under pentobarbital sodium",
      "anesthesia (35 mg/kg IP induction, one-third dose every 30 min",
      "maintenance; pure O2, 60 breaths/min, tidal volume 1.5 mL/100 g,",
      "I:E 1:1, 0.9% saline 8 mL/kg/h, rectal temperature 36.5 +/- 0.5 degC)"
    ),
    dose_range = paste(
      "Single IV bolus of 12 mg/kg (2 ED50; mean administered dose 4.76 +/- 0.39 mg)",
      "via tail vein at 0.4 mL per 30 s (Group BM, medium-dose group)"
    ),
    regions = "China (West China Hospital, Sichuan University, Chengdu)",
    notes = paste(
      "Mixed expiratory breath propofol (Ce-pro, ppbv) monitored online at",
      "20-s intervals from 0 to 120 min via vacuum ultraviolet time-of-flight",
      "mass spectrometry (VUV-TOF MS, m/z 177.6; LOD 0.04 ppbv, LOQ 0.12 ppbv).",
      "Phoenix WinNonlin two-step individual least-squares two-compartment",
      "fits (Table 1, Group BM Ce-pro): mean (SD) V1 = 0.22 (0.12) mg/ppbv,",
      "CL = 0.02 (0.01) mg/(min*ppbv), K10 = 0.12 (0.05) 1/min,",
      "K12 = 0.18 (0.07) 1/min, K21 = 0.05 (0.01) 1/min,",
      "T1/2alpha = 2.31 (0.70) min, T1/2beta = 40.67 (10.88) min,",
      "AUC0-120 = 194.48 (34.72) min*ppbv, Cmax = 16.54 (7.22) ppbv,",
      "Tmax = 1.28 (0.13) min.",
      sep = " "
    )
  )

  ini({
    # Phoenix WinNonlin two-compartment IV bolus primary micro-rate parameters
    # (means of n = 6 individual least-squares fits; Table 1, Group BM Ce-pro).
    # Table 1 reports V1 in mg/ppbv; 1 ppbv = 1e-3 ppm.
    lvc  <- log(0.22); label("Apparent central scaling volume for exhaled breath V1 (mg/(1e-3 ppm))") # Table 1, Group BM Ce-pro: V1 = 0.22 (0.12) mg/ppbv
    lkel <- log(0.12); label("Elimination rate constant K10 (1/min)")                                  # Table 1, Group BM Ce-pro: K10 = 0.12 (0.05) 1/min
    lk12 <- log(0.18); label("Central-to-peripheral distribution rate constant K12 (1/min)")           # Table 1, Group BM Ce-pro: K12 = 0.18 (0.07) 1/min
    lk21 <- log(0.05); label("Peripheral-to-central redistribution rate constant K21 (1/min)")         # Table 1, Group BM Ce-pro: K21 = 0.05 (0.01) 1/min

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

    # Exhaled breath propofol concentration Ce-pro: dose in mg / V1 in (mg/ppbv) = ppbv
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
