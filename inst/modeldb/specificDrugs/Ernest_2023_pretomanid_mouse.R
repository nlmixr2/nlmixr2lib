Ernest_2023_pretomanid_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of pretomanid in aerosol-infected",
    "BALB/c mice: two-compartment PK with first-order absorption, dose-dependent (saturable)",
    "bioavailability and Michaelis-Menten (CLint/Km) elimination driving a direct sigmoidal",
    "Emax kill of Mycobacterium tuberculosis in the lung.",
    "Kill is added to a bacterial-infection model with growth, natural death and",
    "bacterial-number- and time-dependent adaptive-immune inhibition of growth",
    "(supplement Eq. S1-S2), re-estimated on the drug's own untreated controls. Typical-value",
    "model (no between-animal variability); time zero is the aerosol infection."
  )
  reference <- paste(
    "Ernest JP, Goh JJN, Strydom N, Wang Q, van Wijk RC, Zhang N, Deitchman A,",
    "Nuermberger E, Savic RM. Translational predictions of phase 2a first-in-patient",
    "efficacy studies for antituberculosis drugs. Eur Respir J. 2023;62(3):2300165.",
    "doi:10.1183/13993003.00165-2023"
  )
  vignette <- "Ernest_2023_tuberculosis_eba"
  units <- list(
    time = "h",
    dosing = "mg (per mouse; doses are mg/kg x body weight)",
    concentration = "mg/L (Cc); log10 CFU per lung (log_cfu)"
  )
  dosing <- c("depot", "bacteria")
  covariateData <- list(
    DOSE_PRETOMANID_MGKG = list(
      description = "Oral pretomanid dose of the treatment group in mg per kg body weight; selects the dose-dependent bioavailability",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the saturable bioavailability of supplement Eq. S12 above a reference dose of 6 mg/kg, the lowest PK dose (the paper does not print the PMD reference dose).",
      source_name = "Dose (mg/kg)"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "pretomanid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pretomanid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pretomanid", units = "mg", specimen = "plasma", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (subacute infection model; 13-17 day incubation before treatment)",
    n_observations = "215 plasma concentrations (PK) and 283 lung CFU counts (PD), Table S1",
    dose_range = "PK: 6 to 486 mg/kg single oral doses and 100 mg/kg daily for 4 or 8 weeks. PD: 50 and 100 mg/kg orally once daily, 5 days per week, for 14-28 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). Human/mouse unbound-fraction ratio 0.71 (Table 1; Table S1 prints 0.99)."
  )

  ini({
    lka <- log(2.94); label("Absorption rate constant (1/h)") # Table 1 PMD 'Ka 2.94 (31%) per hour'
    lclint <- log(0.0392); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 PMD 'CLint 0.0392 (9%) L/h'
    lkm <- log(2.74); label("Michaelis-Menten constant (mg/L)") # Table 1 PMD 'Km 2.74 (24%) mg/L'
    lvc <- log(0.158); label("Central volume (L)") # Table 1 PMD 'Vc 0.158 (7%) L'
    lvp <- log(0.00568); label("Peripheral volume (L)") # Table 1 PMD 'Vp 0.00568 (71%) L'
    lq <- log(0.00009); label("Intercompartmental clearance (L/h)") # Table 1 PMD 'Q 0.00009 (18%) L/h'
    fdepot_dosespan <- fixed(1); label("Maximal reduction in bioavailability above the reference dose (fraction)") # Table 1 PMD 'Fdif 1 (fixed)'
    lfdepot_dose50 <- log(363); label("Dose excess over the reference dose giving half the maximal reduction (mg/kg)") # Table 1 PMD 'FD50 363 mg/kg'
    fdepot_dosehill <- fixed(1); label("Hill coefficient of the dose-dependent bioavailability (unitless)") # Table 1 PMD 'gamma 1 (fixed)'

    lemax <- log(0.429); label("Maximal kill rate (1/day)") # Table 2 PMD 'Emax 0.429 (0.1%) per day'
    lec50 <- log(3.46); label("Plasma concentration giving half-maximal kill (mg/L)") # Table 2 PMD 'EC50 3.46 (0.3%) mg/L'
    hill <- 0.375; label("Hill coefficient of the kill-rate function (unitless)") # Table 2 PMD 'gamma 0.375 (1%)'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.423)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 PMD 'Kg (day-1) (<= 4 days)' = 0.423
    lkgrow_late <- fixed(log(1.1935)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 PMD 'Kg (day-1) (> 4 days)' = 1.1935
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 PMD 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.68937); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 PMD 'KB (%)' = 68.937
    lkgrow_bacteria50 <- fixed(log(10^7.7610)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 PMD 'B50 (log10 CFU)' = 7.7610
    kgrow_bacteria_hill <- fixed(0.20574); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 PMD 'gammaB' = 0.20574
    kgrow_time_max <- fixed(0.63763); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 PMD 'KT (%)' = 63.763
    lkgrow_t50 <- fixed(log(18.816)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 PMD 'T50 (day)' = 18.816
    kgrow_time_hill <- fixed(5.7651); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 PMD 'gammaT' = 5.7651

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
    addSd <- fixed(0); label("Additive residual SD on Cc; not reported (mg/L)")
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 lung CFU; not reported (log10 CFU)")
  })
  model({
    ka <- exp(lka)
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    fdepot_dose50 <- exp(lfdepot_dose50)
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    # Supplement Eq. S12 with the PMD steepness: F = 1 at and below the
    # reference dose (6 mg/kg, the lowest PK dose).
    doseAbove <- max(DOSE_PRETOMANID_MGKG - 6, 0)
    f(depot) <- 1 - fdepot_dosespan * doseAbove^fdepot_dosehill / (doseAbove^fdepot_dosehill + fdepot_dose50^fdepot_dosehill)

    emax <- exp(lemax)
    ec50 <- exp(lec50)
    eff <- emax * Cc^hill / (ec50^hill + Cc^hill)

    # Bacterial infection model, supplement Eq. S1-S2. Time zero is the aerosol
    # infection; the rates are per day while the solver runs in hours.
    kgrow_early <- exp(lkgrow_early)
    kgrow_late <- exp(lkgrow_late)
    kdeath <- exp(lkdeath)
    kgrow_bacteria50 <- exp(lkgrow_bacteria50)
    kgrow_t50 <- exp(lkgrow_t50)
    tday <- t / 24
    kgrow <- kgrow_late
    if (tday <= 4) kgrow <- kgrow_early
    inh_bacteria <- kgrow_bacteria_max * bacteria^kgrow_bacteria_hill / (kgrow_bacteria50^kgrow_bacteria_hill + bacteria^kgrow_bacteria_hill)
    inh_time <- kgrow_time_max * tday^kgrow_time_hill / (kgrow_t50^kgrow_time_hill + tday^kgrow_time_hill)
    d/dt(bacteria) <- (kgrow * (1 - inh_bacteria) * (1 - inh_time) - kdeath - eff) * bacteria / 24
    log_cfu <- log10(bacteria)

    Cc ~ add(addSd) + prop(propSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
