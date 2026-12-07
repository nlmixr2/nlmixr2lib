Swierczek_2020_GRMS55 <- function() {
  description <- paste(
    "Preclinical (rat). PK/PD/disease-progression model of the",
    "anti-arthritic effect of the PDE7 inhibitor GRMS-55 in female Lewis",
    "rats with collagen-induced arthritis (CIA) (Swierczek 2020). PK: a",
    "two-compartment model with first-order absorption after extravascular",
    "(IP) dosing, parameters fixed from the female-Lewis fit. Disease",
    "progression: a modified type-I indirect-response model in which an",
    "empirical time-declining production rate kin(t) (first-order loss",
    "kdeg, representing the natural remission of arthritis after onset)",
    "drives, from the disease-onset time tonset, a precursor of relative",
    "paw edema that is inhibited by GRMS-55 (Imax fixed to 1) and fed",
    "through four signal-transduction transit compartments to the observed",
    "relative paw swelling; a zero-order kgrow term adds natural paw",
    "growth. Relative paw swelling is normalized to 1 at immunization",
    "(day 0) so every pool starts at 1. Deterministic typical-value model",
    "(ADAPT weighted least squares; no IIV or residual error reported).",
    "Time is expressed in days; the fixed PK rate constants are the",
    "minute-based female-Lewis estimates converted to 1/day (x1440)."
  )
  reference <- paste(
    "Swierczek A, Pociecha K, Slusarczyk M, Chlon-Rzepa G, Bas S,",
    "Mlynarski J, Wieckowski K, Zadrozna M, Nowak B, Wyska E.",
    "Comparative Assessment of the New PDE7 Inhibitor - GRMS-55 and",
    "Lisofylline in Animal Models of Immune-Related Disorders:",
    "A PK/PD Modeling Approach. Pharm Res. 2020;37(2):19.",
    "doi:10.1007/s11095-019-2727-z.",
    "Erratum: Pharm Res. 2020;37(3):37. doi:10.1007/s11095-020-2764-7.",
    sep = " "
  )
  vignette <- "Swierczek_2020_lisofylline"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L (GRMS-55); the paw output is relative paw swelling (dimensionless, baseline 1)"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "GRMS-55", units = "mg (per kg body weight)", specimen = "administration site", verified = TRUE),
    central = list(analyte = "GRMS-55", units = "mg (per kg body weight)", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "GRMS-55", units = "mg (per kg body weight)", specimen = "plasma", verified = TRUE),
    kprod = list(analyte = "time-declining precursor production-rate variable kin(t)", units = "1/day", specimen = "not applicable", verified = TRUE),
    precursor1 = list(analyte = "hypothetical precursor of relative paw edema", units = "relative paw swelling (dimensionless)", specimen = "not applicable", verified = TRUE),
    transit1 = list(analyte = "paw-edema signal-transduction intermediate", units = "relative paw swelling (dimensionless)", specimen = "not applicable", verified = TRUE),
    transit2 = list(analyte = "paw-edema signal-transduction intermediate", units = "relative paw swelling (dimensionless)", specimen = "not applicable", verified = TRUE),
    transit3 = list(analyte = "paw-edema signal-transduction intermediate", units = "relative paw swelling (dimensionless)", specimen = "not applicable", verified = TRUE),
    transit4 = list(analyte = "paw-edema signal-transduction intermediate", units = "relative paw swelling (dimensionless)", specimen = "not applicable", verified = TRUE),
    paw = list(analyte = "relative paw swelling (Area_overall / Area_zero)", units = "dimensionless (baseline 1)", specimen = "not applicable", verified = TRUE)
  )

  # kprod is the empirical, first-order-declining production-rate variable
  # kin(t) carried as an ODE state (Swierczek 2020 Eq 22); it is a latent
  # bookkeeping state, not a biological matrix.
  paper_specific_compartments <- c("kprod")

  population <- list(
    species = "rat (female Lewis)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "10-12 weeks",
    sex_female_pct = 100,
    disease_state = "collagen-induced arthritis (porcine type II collagen in IFA; disease onset ~day 20)",
    dose_range = paste(
      "GRMS-55 50 mg/kg IP once daily from day 20 to day 40; relative paw",
      "swelling measured on days 0, 5, 7, 11, 15, 18, 20, 22, 26, 30, 33, 36"
    ),
    regions = "Poland (Jagiellonian University Medical College)",
    notes = paste(
      "Methods 'Induction of Arthritis', 'Measurement of Edema' and",
      "'PK/PD/Arthritis Progression Modeling'. Relative paw swelling",
      "(Paw = Area_overall / Area_zero) normalized to 1 at the day of first",
      "immunization. GRMS-55 PK was estimated separately in female Lewis",
      "rats and fixed during the PK/PD/DIS fit. kgrow was calculated from a",
      "previous healthy-Lewis-rat study (reference 22) and fixed."
    )
  )

  ini({
    # --- PK: fixed from Swierczek 2020 Table II (Female Lewis column, as
    # corrected by the 2020 erratum: clearances in L/min/kg, V1 = volume of
    # the central compartment). Minute-based estimates converted to 1/day
    # (x1440) so the whole model runs on a single day timescale.
    # V1 = 1.60 L/kg, ka = 0.045/min, Clt = 0.053 L/min/kg,
    # Cld = 0.080 L/min/kg, V2 = 2.14 L/kg.
    lvc <- fixed(log(1.60))
    label("Volume of the GRMS-55 central compartment V1 (L/kg)") # Table II Female Lewis: V1(GRMS-55) = 1.60 (CV 15.4%)
    lka <- fixed(log(0.045 * 1440))
    label("First-order absorption rate constant ka (1/day; = 0.045/min x1440)") # Table II Female Lewis: ka(GRMS-55) = 0.045/min (CV 17.6%)
    lkel <- fixed(log((0.053 / 1.60) * 1440))
    label("Elimination rate constant kel = Clt/V1 (1/day; Clt 0.053 L/min/kg)") # Table II Female Lewis: Clt(GRMS-55) = 0.053 L/min/kg (CV 10.8%)
    lk12 <- fixed(log((0.080 / 1.60) * 1440))
    label("Central->peripheral rate constant k12 = Cld/V1 (1/day; Cld 0.080 L/min/kg)") # Table II Female Lewis: Cld(GRMS-55) = 0.080 L/min/kg (CV 28.6%)
    lk21 <- fixed(log((0.080 / 2.14) * 1440))
    label("Peripheral->central rate constant k21 = Cld/V2 (1/day; V2 2.14 L/kg)") # Table II Female Lewis: V2(GRMS-55) = 2.14 L/kg (CV 29.6%)
    lfdepot <- fixed(log(0.23))
    label("Bioavailability following IP dosing F (fraction)") # Results 'Pharmacokinetics': F = 23% following IP administration of GRMS-55

    # --- PK/PD/DIS: estimated typical values (Swierczek 2020 Table IV,
    # GRMS-55 column). No IIV or residual error reported.
    lkout <- log(0.281)
    label("Degradation of precursor rate constant kout (1/day)") # Table IV GRMS-55: kout = 0.281 (CV 1.6%)
    lkdeg <- log(0.0127)
    label("Loss of production rate constant kdeg (1/day)") # Table IV GRMS-55: kdeg = 0.0127 (CV 15.4%)
    ltonset <- log(13.3)
    label("Time of disease onset tonset (day)") # Table IV GRMS-55: tonset = 13.3 (CV 2.3%)
    lmtt <- log(0.257)
    label("Mean transit time of the signal-transduction chain tau (day)") # Table IV GRMS-55: tau = 0.257 (CV 16.8%)
    lic50 <- log(0.26)
    label("GRMS-55 concentration for 50% of maximal inhibition IC50 (mg/L)") # Table IV GRMS-55: IC50 = 0.26 (CV 45.0%)
    lkin0 <- log(0.521)
    label("Initial value of the precursor production variable kin(0) (1/day)") # Table IV GRMS-55: kin(0) = 0.521 (CV 1.5%)
    kgrow <- fixed(0.004)
    label("Natural paw growth rate constant kgrow (1/day)") # Table IV: kgrow = 0.004 fixed (calculated from reference 22)
    imax <- fixed(1)
    label("Maximal inhibitory potency Imax (unitless)") # Table IV: Imax fixed to 1

    # No IIV or residual error was reported (ADAPT weighted least squares,
    # deterministic typical-value fit). A nominal proportional residual error
    # is supplied for simulation only; it is NOT a paper-derived value.
    propSd <- 0.05
    label("Proportional residual error on relative paw swelling (fraction) -- nominal simulation default, not reported in the paper")
  })

  model({
    # --- PK parameters (fixed; day timescale)
    vc <- exp(lvc)
    ka <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # --- PK/PD/DIS parameters
    kout <- exp(lkout)
    kdeg <- exp(lkdeg)
    tonset <- exp(ltonset)
    mtt <- exp(lmtt)
    ic50 <- exp(lic50)
    kin0 <- exp(lkin0)

    # --- GRMS-55 two-compartment IP PK (Swierczek 2020 Eqs 13-15; amounts
    # per kg, concentration in mg/L).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)
    Cc <- central / vc

    # --- Modified type-I indirect-response disease-progression model
    # (Swierczek 2020 Eqs 21-25). The production variable kin(t) declines
    # first-order from kin(0); production of the precursor starts at tonset
    # and is inhibited by GRMS-55 (Imax fixed to 1). Natural paw growth
    # kgrow adds to the terminal paw equation. All pools start at 1.
    d/dt(kprod) <- -kdeg * kprod
    onset <- (t >= tonset)
    d/dt(precursor1) <- onset * (kprod * (1 - imax * Cc / (ic50 + Cc)) - kout * precursor1)
    d/dt(transit1) <- (precursor1 - transit1) / mtt
    d/dt(transit2) <- (transit1 - transit2) / mtt
    d/dt(transit3) <- (transit2 - transit3) / mtt
    d/dt(transit4) <- (transit3 - transit4) / mtt
    d/dt(paw) <- (transit4 - paw) / mtt + kgrow

    kprod(0) <- kin0
    precursor1(0) <- 1
    transit1(0) <- 1
    transit2(0) <- 1
    transit3(0) <- 1
    transit4(0) <- 1
    paw(0) <- 1

    paw ~ prop(propSd)
  })
}
