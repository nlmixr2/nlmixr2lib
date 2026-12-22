Ernest_2023_linezolid_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of linezolid in aerosol-infected",
    "BALB/c mice: two-compartment PK with first-order absorption (or intravenous bolus) and",
    "Michaelis-Menten (CLint/Km) elimination driving a delayed (effect-compartment) sigmoidal",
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
  dosing <- c("depot", "central", "bacteria")
  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "linezolid", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (acute infection model; 5 day incubation before treatment)",
    n_observations = "238 plasma concentrations (PK) and 261 lung CFU counts (PD), Table S1",
    dose_range = "PK: 3 and 5 mg/kg intravenous and 100, 250 and 500 mg/kg oral single doses. PD: 7.2 to 1000 (13 levels) mg/kg orally once daily, 5 days per week, for 28 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK fitted in Monolix 5.0 (no RSEs reported for the PK estimates); PK-PD fitted in NONMEM 7.4 (FOCE-I). Data from JHU and TB Alliance. Human/mouse unbound-fraction ratio 0.986 (Table 1)."
  )

  ini({
    lka <- fixed(log(10)); label("Absorption rate constant (1/h)") # Table 1 LZD 'Ka 10 per hour (fixed)'
    lclint <- log(0.0526); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 LZD 'CLint 0.0526 L/h'
    lkm <- log(8.03); label("Michaelis-Menten constant (mg/L)") # Table 1 LZD 'Km 8.03 mg/L'
    lvc <- log(0.0178); label("Central volume (L)") # Table 1 LZD 'Vc 0.0178 L'
    lvp <- log(0.00836); label("Peripheral volume (L)") # Table 1 LZD 'Vp 0.00836 L'
    lq <- log(0.00175); label("Intercompartmental clearance (L/h)") # Table 1 LZD 'Q 0.00175 L/h'

    lemax <- fixed(log(1)); label("Maximal kill rate (1/day)") # Table 2 LZD 'Emax 1 per day (fixed)'
    lec50 <- log(2.77); label("Effect-compartment concentration giving half-maximal kill (mg/L)") # Table 2 LZD 'EC50 2.77 (1%) mg/L'
    hill <- 0.21; label("Hill coefficient of the kill-rate function (unitless)") # Table 2 LZD 'gamma 0.21 (3%)'
    lke0 <- log(6.75); label("Delay rate constant Kdelay (1/day)") # Table 2 LZD 'Kdelay 6.75 (0%) per day'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.845)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 LZD 'Kg (day-1) (<= 4 days)' = 0.845
    lkgrow_late <- fixed(log(1.50968)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 LZD 'Kg (day-1) (> 4 days)' = 1.50968
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 LZD 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.39); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 LZD 'KB (%)' = 39
    lkgrow_bacteria50 <- fixed(log(10^8.3385)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 LZD 'B50 (log10 CFU)' = 8.3385
    kgrow_bacteria_hill <- fixed(2.9); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 LZD 'gammaB' = 2.9
    kgrow_time_max <- fixed(0.696); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 LZD 'KT (%)' = 69.6
    lkgrow_t50 <- fixed(log(17.5)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 LZD 'T50 (day)' = 17.5
    kgrow_time_hill <- fixed(5.13); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 LZD 'gammaT' = 5.13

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
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp

    emax <- exp(lemax)
    ec50 <- exp(lec50)
    ke0 <- exp(lke0)
    # Supplement Eq. S3: delayed concentration (Kdelay per day, solver in hours).
    d/dt(effect) <- ke0 / 24 * (Cc - effect)
    eff <- emax * effect^hill / (ec50^hill + effect^hill)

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
