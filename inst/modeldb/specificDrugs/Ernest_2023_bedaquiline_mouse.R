Ernest_2023_bedaquiline_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of bedaquiline in aerosol-infected",
    "BALB/c mice: two-compartment PK with first-order absorption and linear elimination driving",
    "a direct Emax kill of Mycobacterium tuberculosis in the lung.",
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
    depot = list(analyte = "bedaquiline", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "bedaquiline", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bedaquiline", units = "mg", specimen = "plasma", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (subacute infection model; 13-17 day incubation before treatment)",
    n_observations = "90 plasma concentrations (PK) and 57 lung CFU counts (PD), Table S1",
    dose_range = "PK: 12.5 and 25 mg/kg single oral doses. PD: 12.5, 25 and 50 mg/kg orally once daily, 5 days per week, for 70 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). The mouse exposure-response was translated to human early bactericidal activity with a human/mouse unbound-fraction ratio of 1.0 (Table 1). The active metabolite M2 was not modelled."
  )

  ini({
    lka <- log(3.24); label("Absorption rate constant (1/h)") # Table 1 BDQ 'Ka 3.24 (15.1%) per hour'
    lcl <- log(0.0243); label("Clearance (L/h)") # Table 1 BDQ 'CL 0.0243 (5.9%) L/h'
    lvc <- log(0.24); label("Central volume (L)") # Table 1 BDQ 'Vc 0.24 (11.4%) L'
    lvp <- log(0.822); label("Peripheral volume (L)") # Table 1 BDQ 'Vp 0.822 (29.3%) L'
    lq <- log(0.0127); label("Intercompartmental clearance (L/h)") # Table 1 BDQ 'Q 0.0127 (11.5%) L/h'

    lemax <- log(0.515); label("Maximal kill rate (1/day)") # Table 2 BDQ 'Emax 0.515 (1%) per day'
    lec50 <- log(0.228); label("Plasma concentration giving half-maximal kill (mg/L)") # Table 2 BDQ 'EC50 0.228 (5%) mg/L'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.509)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 BDQ 'Kg (day-1) (<= 4 days)' = 0.509
    lkgrow_late <- fixed(log(1.2)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 BDQ 'Kg (day-1) (> 4 days)' = 1.2
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 BDQ 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.23695); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 BDQ 'KB (%)' = 23.695
    lkgrow_bacteria50 <- fixed(log(10^6.9914)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 BDQ 'B50 (log10 CFU)' = 6.9914
    kgrow_bacteria_hill <- fixed(2.3276); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 BDQ 'gammaB' = 2.3276
    kgrow_time_max <- fixed(0.664); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 BDQ 'KT (%)' = 66.4
    lkgrow_t50 <- fixed(log(19.308)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 BDQ 'T50 (day)' = 19.308
    kgrow_time_hill <- fixed(5.5277); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 BDQ 'gammaT' = 5.5277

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
