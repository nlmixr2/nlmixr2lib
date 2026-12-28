Nishioka_2024_3hydroxybutyrate <- function() {
  description <- paste(
    "One-compartment oral PK model for 3-hydroxybutyrate (3-HB) in healthy",
    "Japanese men (Nishioka 2024), combining parallel saturable",
    "(Michaelis-Menten) and non-saturable (first-order) gastrointestinal",
    "absorption, constant endogenous biosynthesis (CL * C0), and linear",
    "systemic elimination. Fitted by nonlinear least squares to mean serum",
    "3-HB profiles after 2 g and 4 g oral doses; no inter-individual",
    "variability or residual error was estimated (addSd is held at 0)."
  )
  reference <- paste(
    "Nishioka K, Ishimoto T, Sato M, Yasuda R, Nakamura Y, Watanabe H,",
    "Suzuki T, Araragi Y, Kato Y, Yoshida K, Murayama N (2024). Optimizing",
    "oral 3-hydroxybutyrate dosage using pharmacokinetic model to improve",
    "cognitive function and mood in healthy subjects. Front Nutr 11:1470331",
    "(epub 2025-01-08). doi:10.3389/fnut.2024.1470331"
  )
  vignette <- "Nishioka_2024_3hydroxybutyrate"
  units <- list(
    time = "min",
    dosing = "mmol",
    concentration = "mmol/L"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "3-hydroxybutyrate",
      units = "mmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "3-hydroxybutyrate",
      units = "mmol",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10,
    n_studies = 1,
    age_range = "40-60 years (inclusion criterion); mean 49.1 +/- 5.8 years (Table 5; text states 49.1 +/- 6.1 years)",
    weight_mean = "67.8 +/- 8.0 kg",
    height_mean = "171.7 +/- 6.6 cm",
    bmi_mean = "22.9 +/- 1.9 kg/m^2",
    sex_female_pct = 0,
    race_ethnicity = c(Japanese = 100),
    disease_state = "healthy adults (fasted overnight since 22:00)",
    dose_range = paste(
      "2 g (19.21 mmol) and 4 g (38.42 mmol) oral 3-HB beverage (280 mL PET",
      "bottle consumed within 3 min), sequential 2-week washout; model used",
      "to select 3.5 g (33.62 mmol) for a separate n = 40 efficacy crossover study"
    ),
    regions = "Japan (Suntory World Research Center, Kyoto)",
    notes = paste(
      "Baseline demographics from Table 5 (n = 10 healthy Japanese men).",
      "Table 5 prints Sex (male/female) as '10/10', a typographical error for",
      "10/0 (Subjects inclusion criterion 2 and Discussion confirm a male-only",
      "cohort). Serum 3-HB was sampled at 0, 5, 15, 30, 45, 60, and 120 min",
      "post-dose (3HB-L Reagent KAINOS). Parameters were estimated by",
      "simultaneous nonlinear least-squares fitting to the mean serum 3-HB",
      "profiles at 2 g and 4 g in Napp v2.3.1 (Supplementary Table S1).",
      "Free-acid 3-hydroxybutyric acid (C4H8O3) MW = 104.105 g/mol."
    )
  )

  ini({
    # Structural PK parameters (Supplementary Table S1, col 1: saturable and
    # non-saturable pathways, Figure 1A; simultaneous NLS fit in Napp v2.3.1
    # to mean serum 3-HB profiles at 2 g and 4 g).
    lkt_abs <- log(0.000999); label("Half-saturation amount for saturable GI absorption Km' (mmol)") # Supplement Table S1: Km' = 0.000999 +/- 0.000994 mmol
    ltmax_abs <- log(0.562); label("Maximum rate of saturable GI absorption Vmax (mmol/min)") # Supplement Table S1: Vmax = 0.562 +/- 0.151 mmol/min
    lvc <- log(85.7); label("Central volume of distribution Vd (L)") # Supplement Table S1: Vd = 85.7 +/- 23.0 L
    lcl <- log(1.82); label("Systemic clearance CL (L/min)") # Supplement Table S1: CL = 1.82 +/- 0.42 L/min
    lka <- log(0.00855); label("Non-saturable first-order absorption rate constant ka (1/min)") # Supplement Table S1: ka = 0.00855 +/- 0.00633 min^-1
    lc0 <- log(0.0628); label("Baseline endogenous serum 3-HB concentration C0 (mmol/L)") # Supplement Table S1: C0 = 0.0628 +/- 0.0130 mM (1 mM = 1 mmol/L)

    # Residual error: deterministic mean-profile NLS fit (Supplement Table S1
    # reports Final SS = 0.00561 and AIC = -60.6, with no residual-error SD).
    addSd <- fixed(0); label("Additive residual SD; not reported (mmol/L)") # Not reported; placeholder for deterministic mean-profile NLS fit
  })

  model({
    # 1. Structural parameters
    kt_abs <- exp(lkt_abs)
    tmax_abs <- exp(ltmax_abs)
    vc <- exp(lvc)
    cl <- exp(lcl)
    ka <- exp(lka)
    c0 <- exp(lc0)

    # 2. Micro-constant and endogenous synthesis rate (Eq. 4: ksyn = CL * C0)
    kel <- cl / vc
    ksyn <- cl * c0

    # 3. Initial condition: pre-dose serum 3-HB is at endogenous steady state
    # C(0) = C0 (Eq. 2), so central(0) = C0 * Vd in mmol.
    central(0) <- c0 * vc

    # 4. ODE system (Eq. 3-4; Figure 1A). Parallel saturable (Michaelis-Menten)
    # and non-saturable (first-order) GI absorption from depot (X, mmol) into
    # central (C * Vd, mmol), constant endogenous biosynthesis (CL * C0), and
    # linear elimination (CL * C = kel * central). Clamp depot at >= 0 so
    # tiny LSODA undershoots past the rapid emptying cusp cannot push
    # kt_abs + depot near zero.
    depot_pos <- max(depot, 0)
    abs_rate <- tmax_abs * depot_pos / (kt_abs + depot_pos) + ka * depot_pos
    d/dt(depot) <- -abs_rate
    d/dt(central) <- ksyn + abs_rate - kel * central

    # 5. Observation and error (mmol / L = mmol/L = mM)
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
