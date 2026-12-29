Ernest_2023_pyrazinamide_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of pyrazinamide in aerosol-infected",
    "BALB/c mice: two-compartment PK with first-order absorption, dose-dependent (saturable)",
    "bioavailability and Michaelis-Menten (CLint/Km) elimination; the kill is a delayed Emax",
    "function of the cumulative plasma AUC from the first dose.",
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
    DOSE_PYRAZINAMIDE_MGKG = list(
      description = "Oral pyrazinamide dose of the treatment group in mg per kg body weight; selects the dose-dependent bioavailability",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the saturable bioavailability of supplement Eq. S12 above the reference dose of 7 mg/kg (Table 1 'F7mg/kg (fixed)').",
      source_name = "Dose (mg/kg)"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "pyrazinamide", units = "mg*day/L", specimen = "not applicable", verified = TRUE),
    auc_central = list(analyte = "pyrazinamide", units = "mg*h/L", specimen = "plasma", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (subacute infection model; 13-17 day incubation before treatment)",
    n_observations = "100 plasma concentrations (PK) and 84 lung CFU counts (PD), Table S1",
    dose_range = "PK: 7 to 900 mg/kg single oral doses. PD: 3 to 900 (15 levels) mg/kg orally once daily, 5 days per week, for 28-56 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). The effect is driven by cumulative AUC because the PZA effect depends on the phagosomal pH early in treatment. Human/mouse unbound-fraction ratio 0.925 (Table 1)."
  )

  ini({
    lka <- fixed(log(100)); label("Absorption rate constant (1/h)") # Table 1 PZA 'Ka 100 per hour (fixed)'
    lclint <- log(0.0144); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 PZA 'CLint 14.4 (12%) mL/h'
    lkm <- log(82.9); label("Michaelis-Menten constant (mg/L)") # Table 1 PZA 'Km 82.9 (61%) ug/mL'
    lvc <- log(0.0133); label("Central volume (L)") # Table 1 PZA 'Vc 13.3 (49%) mL'
    lq <- log(0.00311); label("Intercompartmental clearance (L/h)") # Table 1 PZA 'Q 3.11 (19%) mL/h'
    lvp <- log(0.0109); label("Peripheral volume (L)") # Table 1 PZA 'Vp 10.9 (37%) mL'
    fdepot_dosespan <- 0.574; label("Maximal reduction in bioavailability above the reference dose (fraction)") # Table 1 PZA 'Fdif 0.574 (34%)'
    lfdepot_dose50 <- log(18.2); label("Dose excess over the reference dose giving half the maximal reduction (mg/kg)") # Table 1 PZA 'FD50 18.2 (23%) mg/kg'

    lemax <- log(0.34); label("Maximal kill rate (1/day)") # Table 2 PZA 'Emax 0.34 (10%) per day'
    lauc50 <- log(13.6); label("Delayed cumulative AUC giving half-maximal kill (mg*day/L)") # Table 2 PZA 'EC50 (AUC) 13.6 (42%) mg*day/L'
    lke0 <- log(0.797); label("Delay rate constant Kdelay (1/day)") # Table 2 PZA 'Kdelay 0.797 (0.2%) per day'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.512)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 PZA 'Kg (day-1) (<= 4 days)' = 0.512
    lkgrow_late <- fixed(log(1.2168)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 PZA 'Kg (day-1) (> 4 days)' = 1.2168
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 PZA 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.24174); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 PZA 'KB (%)' = 24.174
    lkgrow_bacteria50 <- fixed(log(10^7.0512)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 PZA 'B50 (log10 CFU)' = 7.0512
    kgrow_bacteria_hill <- fixed(2.1939); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 PZA 'gammaB' = 2.1939
    kgrow_time_max <- fixed(0.66319); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 PZA 'KT (%)' = 66.319
    lkgrow_t50 <- fixed(log(19.33)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 PZA 'T50 (day)' = 19.33
    kgrow_time_hill <- fixed(5.3599); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 PZA 'gammaT' = 5.3599

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
    addSd <- fixed(0); label("Additive residual SD on Cc; not reported (mg/L)")
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 lung CFU; not reported (log10 CFU)")
  })
  model({
    ka <- exp(lka)
    clint <- exp(lclint)
    km <- exp(lkm)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    fdepot_dose50 <- exp(lfdepot_dose50)
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    # Supplement Eq. S12; F = 1 at and below the reference dose of 7 mg/kg.
    doseAbove <- max(DOSE_PYRAZINAMIDE_MGKG - 7, 0)
    f(depot) <- 1 - fdepot_dosespan * doseAbove / (doseAbove + fdepot_dose50)

    emax <- exp(lemax)
    auc50 <- exp(lauc50)
    ke0 <- exp(lke0)
    # Cumulative plasma AUC from the first dose (mg*h/L), delayed through the
    # Kdelay compartment (supplement Eq. S3 with AUC in mg*day/L as the input).
    d/dt(auc_central) <- Cc
    d/dt(effect) <- ke0 / 24 * (auc_central / 24 - effect)
    eff <- emax * effect / (auc50 + effect)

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
