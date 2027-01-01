Thrasher_2026_naloxone_in8mg <- function() {
  description <- paste(
    "Two-compartment population PK with two absorption transit",
    "compartments for 8 mg intranasal (IN) naloxone hydrochloride nasal",
    "spray, the high-dose antagonist layer added in Thrasher 2026 to the",
    "FDA mechanistic opioid-overdose rescue model. Absorption is a depot",
    "feeding a two-transit chain (rate ktr) into the central compartment",
    "(terminal rate kin), with the bioavailable fraction F entering the",
    "chain. Disposition is linear two-compartment (CL, Q, V1, V2).",
    "Typical values were fit to mean data by covariance matrix",
    "adaptation evolution strategy (CMA-ES), and a Bayesian hierarchical",
    "Markov-chain Monte Carlo fit to individual-subject data gave the",
    "log-normal population standard deviations used to generate the 2000",
    "virtual patients; those SDs are encoded here as log-scale IIV.",
    "Parameterised against an FDA-approved 8 mg naloxone HCl nasal spray.",
    "Output is plasma naloxone Cc in ng/mL."
  )
  reference <- paste(
    "Thrasher B, Mann J, et al. Modeling Supports Combinatorial Effects",
    "Between Pharmacological and Non-Pharmacological Interventions to",
    "Prevent Opioid-Induced Cardiac Arrest. Clin Pharmacol Ther.",
    "2026;119(6):1466-1475. doi:10.1002/cpt.70186. PMID 41520183.",
    "8 mg IN naloxone PK: Supporting Information Supplemental Methods",
    "(equations 5-10) and Table S2; parameterised against the FDA-",
    "approved KLOXXADO (naloxone hydrochloride) 8 mg nasal spray",
    "(FDA label, application 212045s000).",
    "Part of the FDA mechanistic PK-PD opioid-overdose rescue model",
    "family (see Mann_2022_fentanyl_iv,",
    "Mann_2022_respiratory_physiology); FDA code repository:",
    "https://github.com/FDA/Mechanistic-PK-PD-Model-to-Rescue-Opioid-Overdose"
  )
  vignette <- "Thrasher_2026_opioid_overdose_pk"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against Thrasher 2026 Supplement equations
  # 5-10 (state variables D, T1, T2, C, P are amounts of naloxone).
  compartmentData <- list(
    depot = list(analyte = "naloxone", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "naloxone", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "naloxone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "naloxone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "naloxone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    # Thrasher 2026 8 mg IN naloxone carries only structural parameters
    # and log-normal population SDs; no covariates are used.
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NULL,
    disease_state = "Healthy adult volunteers (FDA-approved 8 mg IN naloxone product clinical data)",
    dose_range = "Single 8 mg IN naloxone HCl (FDA-approved 8 mg nasal spray).",
    regions = NA_character_,
    notes = paste(
      "Typical structural parameters were fit by CMA-ES to mean data;",
      "a Bayesian hierarchical model (MCMC) on individual-subject data",
      "gave the log-normal population SDs in Table S2, which Thrasher",
      "2026 used to generate 2000 virtual patients. Those SDs are the",
      "log-scale standard deviations of each parameter, so the IIV",
      "variances here are SD^2. Rate constants (ktr, kin) are tabulated",
      "in s^-1 and clearances (CL, Q) in L/s; both are converted to a",
      "minute time base here (x 60) to match the opioid-overdose model",
      "family. The bioavailable fraction F was also assigned a log-normal",
      "population SD in the source; encoded faithfully, a log-normal F",
      "can exceed 1 for a small fraction of virtual subjects (see the",
      "vignette Assumptions and deviations). No residual error is",
      "reported."
    )
  )

  ini({
    # Structural 8 mg IN naloxone PK parameters (Thrasher 2026 Table S2,
    # Typical Subject column). Rate constants converted from per-second to
    # per-minute (x 60); clearances from L/s to L/min (x 60).
    lcl <- log(1.56)
    label("Clearance CL (L/min)") # Table S2: CL_IN8 = 0.026 L/s x 60 = 1.56 L/min
    lq <- log(4.476)
    label("Inter-compartmental clearance Q (L/min)") # Table S2: Q_IN8 = 0.0746 L/s x 60 = 4.476 L/min
    lvc <- log(77.2)
    label("Central volume of distribution V1 (L)") # Table S2: V1_IN8 = 77.2 L
    lvp <- log(74.9)
    label("Peripheral volume of distribution V2 (L)") # Table S2: V2_IN8 = 74.9 L
    lktr <- log(0.816)
    label("Transit-chain rate constant ktr (1/min)") # Table S2: ktr_IN8 = 0.0136 1/s x 60 = 0.816 1/min
    lka <- log(0.129)
    label("Terminal absorption rate constant kin, last transit to central (1/min)") # Table S2: kin_IN8 = 0.00215 1/s x 60 = 0.129 1/min
    lfdepot <- log(0.205)
    label("Bioavailable fraction F entering the transit chain (fraction)") # Table S2: F_IN8 = 0.205

    # IIV -- Table S2 'SD' column gives the log-normal population standard
    # deviation of each parameter; the IIV variance is SD^2.
    etalcl ~ 0.106929
    # Table S2: SD CL = 0.327; variance = 0.327^2 = 0.106929
    etalq ~ 0.758641
    # Table S2: SD Q = 0.871; variance = 0.871^2 = 0.758641
    etalvc ~ 0.5776
    # Table S2: SD V1 = 0.760; variance = 0.760^2 = 0.5776
    etalvp ~ 0.628849
    # Table S2: SD V2 = 0.793; variance = 0.793^2 = 0.628849
    etalktr ~ 0.4761
    # Table S2: SD ktr = 0.690; variance = 0.690^2 = 0.4761
    etalka ~ 2.8224
    # Table S2: SD kin = 1.68; variance = 1.68^2 = 2.8224
    etalfdepot ~ 0.162409
    # Table S2: SD F = 0.403; variance = 0.403^2 = 0.162409
  })

  model({
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    ktr <- exp(lktr + etalktr)
    ka <- exp(lka + etalka)
    f <- exp(lfdepot + etalfdepot)

    # Depot plus two transit compartments feeding the central compartment
    # (Thrasher 2026 Supplement equations 5-8). The depot drains at ktr;
    # only the bioavailable fraction f enters the transit chain (the
    # (1 - f) fraction in equation 5 is not absorbed). The chain transfers
    # at ktr, and the terminal transit-to-central step uses kin (ka here).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- f * ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ka * transit2
    d/dt(central) <- ka * transit2 + (q / vp) * peripheral1 -
      (q / vc) * central - (cl / vc) * central
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1

    # Output plasma naloxone (equation 10: Cp = C / V1). Amounts in mg,
    # volume in L, so central/vc is mg/L; x 1000 gives ng/mL.
    Cc <- (central / vc) * 1000
  })
}
