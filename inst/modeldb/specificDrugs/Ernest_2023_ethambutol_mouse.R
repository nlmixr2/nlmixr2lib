Ernest_2023_ethambutol_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of ethambutol in aerosol-infected",
    "BALB/c mice: two-compartment PK with lagged first-order absorption, bioavailability and",
    "linear elimination (taken from a published mouse PK model) driving a direct Emax kill of",
    "Mycobacterium tuberculosis in the lung.",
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
  compartmentData <- list(
    depot = list(analyte = "ethambutol", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ethambutol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ethambutol", units = "mg", specimen = "plasma", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (acute infection model; 7 day incubation before treatment)",
    n_observations = "186 plasma concentrations (PK) and 54 lung CFU counts (PD), Table S1",
    dose_range = "PK: 10 to 1000 mg/kg (published data, Table S1). PD: 100, 200, 400, 800 and 1600 mg/kg orally once daily, 5 days per week, for 28 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "The PK model was taken from a published mouse PK model (Table 1 reference 7) rather than fitted by the authors; the PK-PD model was fitted in NONMEM 7.4 (FOCE-I). Human/mouse unbound-fraction ratio 1.0 (Table 1)."
  )

  ini({
    lka <- log(0.869); label("Absorption rate constant (1/h)") # Table 1 EMB 'Ka 0.869 (9.9%) per hour'
    lcl <- log(0.0512); label("Clearance (L/h)") # Table 1 EMB 'CL 0.0512 (5.9%) L/h'
    lvc <- log(0.0436); label("Central volume (L)") # Table 1 EMB 'Vc 0.0436 (12.8%) L'
    lvp <- log(0.0982); label("Peripheral volume (L)") # Table 1 EMB 'Vp 0.0982 (7.6%) L'
    lq <- log(0.0352); label("Intercompartmental clearance (L/h)") # Table 1 EMB 'Q 0.0352 (13.5%) L/h'
    lfdepot <- log(0.64); label("Oral bioavailability (fraction)") # Table 1 EMB 'F 0.64 (6.7%)'
    ltlag <- log(0.0577); label("Absorption lag time (h)") # Table 1 EMB 'Alag 0.0577 (11.1) h'

    lemax <- log(0.527); label("Maximal kill rate (1/day)") # Table 2 EMB 'Emax 0.527 (2%) per day'
    lec50 <- log(0.150); label("Plasma concentration giving half-maximal kill (mg/L)") # Table 2 EMB 'EC50 0.150 (17%) mg/L'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(1.11)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 EMB 'Kg (day-1) (<= 4 days)' = 1.11
    lkgrow_late <- fixed(log(1.11)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 EMB 'Kg (day-1) (> 4 days)' = 1.11
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 EMB 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.203); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 EMB 'KB (%)' = 20.3
    lkgrow_bacteria50 <- fixed(log(10^7.86)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 EMB 'B50 (log10 CFU)' = 7.86
    kgrow_bacteria_hill <- fixed(0.203); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 EMB 'gammaB' = 0.203
    kgrow_time_max <- fixed(0.702); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 EMB 'KT (%)' = 70.2
    lkgrow_t50 <- fixed(log(17.4)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 EMB 'T50 (day)' = 17.4
    kgrow_time_hill <- fixed(0.702); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 EMB 'gammaT' = 0.702

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
    addSd <- fixed(0); label("Additive residual SD on Cc; not reported (mg/L)")
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 lung CFU; not reported (log10 CFU)")
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    fdepot <- exp(lfdepot)
    tlag <- exp(ltlag)
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    f(depot) <- fdepot
    alag(depot) <- tlag

    emax <- exp(lemax)
    ec50 <- exp(lec50)
    eff <- emax * Cc / (ec50 + Cc)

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
