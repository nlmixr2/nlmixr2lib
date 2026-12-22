Ernest_2023_moxifloxacin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of moxifloxacin in aerosol-infected",
    "BALB/c mice: two-compartment PK with first-order absorption and linear elimination driving",
    "a delayed (effect-compartment) Emax kill of Mycobacterium tuberculosis in the lung. The",
    "absorption rate constant printed as 0.0723 per hour is carried as 0.0723 per minute, which",
    "reproduces the published visual predictive check. Warning: the printed Table 2 PD",
    "values over-predict mouse lung CFU kill against Figure S2 (about 4 log10 at day 28)",
    "and should not be used to predict mouse CFU (see vignette Errata).",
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
    depot = list(analyte = "moxifloxacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "moxifloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "moxifloxacin", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "moxifloxacin", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (subacute infection model; 13-17 day incubation before treatment)",
    n_observations = "74 plasma concentrations (PK) and 63 lung CFU counts (PD), Table S1",
    dose_range = "PK: 100, 200 and 400 mg/kg orally once daily for 32 days. PD: 25, 50 and 100 mg/kg orally once daily, 5 days per week, for 28-56 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). Human/mouse unbound-fraction ratio 0.797 (Table 1)."
  )

  ini({
    lka <- log(0.0723 * 60); label("Absorption rate constant (1/h)") # Table 1 MXF 'Ka 0.0723 (10%) per hour', read as per minute: only that reading reproduces the Figure S1 peaks (see vignette Errata)
    lcl <- log(0.119); label("Clearance (L/h)") # Table 1 MXF 'CL 0.119 (12%) L/h'
    lvc <- log(0.09423); label("Central volume (L)") # Table 1 MXF 'Vc 0.09423 (7%) L'
    lvp <- log(0.3504); label("Peripheral volume (L)") # Table 1 MXF 'Vp 0.3504 (25%) L'
    lq <- log(0.1269); label("Intercompartmental clearance (L/h)") # Table 1 MXF 'Q 0.1269 (20%) L/h'

    lemax <- log(0.553); label("Maximal kill rate (1/day)") # Table 2 MXF 'Emax 0.553 (10%) per day'
    lec50 <- log(0.0000586); label("Effect-compartment concentration giving half-maximal kill (mg/L)") # Table 2 MXF 'EC50 0.0000586 (44%) mg/L'
    lke0 <- log(0.0000708); label("Delay rate constant Kdelay (1/day)") # Table 2 MXF 'Kdelay 0.0000708 (0.07%) per day'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.461)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 MXF 'Kg (day-1) (<= 4 days)' = 0.461
    lkgrow_late <- fixed(log(1.1055)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 MXF 'Kg (day-1) (> 4 days)' = 1.1055
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 MXF 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.27478); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 MXF 'KB (%)' = 27.478
    lkgrow_bacteria50 <- fixed(log(10^6.9136)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 MXF 'B50 (log10 CFU)' = 6.9136
    kgrow_bacteria_hill <- fixed(1.7883); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 MXF 'gammaB' = 1.7883
    kgrow_time_max <- fixed(0.6515); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 MXF 'KT (%)' = 65.15
    lkgrow_t50 <- fixed(log(19.602)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 MXF 'T50 (day)' = 19.602
    kgrow_time_hill <- fixed(5.5605); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 MXF 'gammaT' = 5.5605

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
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp

    emax <- exp(lemax)
    ec50 <- exp(lec50)
    ke0 <- exp(lke0)
    # Supplement Eq. S3: delayed concentration (Kdelay per day, solver in hours).
    d/dt(effect) <- ke0 / 24 * (Cc - effect)
    eff <- emax * effect / (ec50 + effect)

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
