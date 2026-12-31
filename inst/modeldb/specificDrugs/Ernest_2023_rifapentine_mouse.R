Ernest_2023_rifapentine_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of rifapentine in aerosol-infected",
    "BALB/c mice: one-compartment PK with first-order absorption and Michaelis-Menten",
    "(Vmax/Km) elimination driving a direct sigmoidal Emax kill of Mycobacterium tuberculosis",
    "in the lung (chronic infection model).",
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
    depot = list(analyte = "rifapentine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifapentine", units = "mg", specimen = "plasma", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (chronic infection model; 41 day incubation before treatment)",
    n_observations = "69 plasma concentrations (PK) and 75 lung CFU counts (PD), Table S1",
    dose_range = "PK: 5, 10 and 20 mg/kg orally once daily for 16 days. PD: 5, 10 and 20 mg/kg orally once daily, 5 days per week, for 56 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). Inoculum below 3.5 log10 CFU. Human/mouse unbound-fraction ratio 0.422 (Table 1)."
  )

  ini({
    lka <- log(0.894); label("Absorption rate constant (1/h)") # Table 1 RPT 'Ka 0.894 (31%) per hour'
    lvc <- log(0.0139); label("Central volume (L)") # Table 1 RPT 'V 0.0139 (6%) L'
    lkm <- log(75.8); label("Michaelis-Menten constant (mg/L)") # Table 1 RPT 'Km 75.8 (31%) ug/mL'
    lvmax <- log(0.0333); label("Maximal elimination rate (mg/h)") # Table 1 RPT 'Vmax 0.0333 (24%) ug/h', read as mg/h (see vignette Errata)

    lemax <- log(0.299); label("Maximal kill rate (1/day)") # Table 2 RPT 'Emax 0.299 (1%) per day'
    lec50 <- log(6.02); label("Plasma concentration giving half-maximal kill (mg/L)") # Table 2 RPT 'EC50 6.02 (0%) mg/L'
    hill <- 2.36; label("Hill coefficient of the kill-rate function (unitless)") # Table 2 RPT 'gamma 2.36 (7%)'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.509)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 RPT 'Kg (day-1) (<= 4 days)' = 0.509
    lkgrow_late <- fixed(log(1.11)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 RPT 'Kg (day-1) (> 4 days)' = 1.11
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 RPT 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.23695); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 RPT 'KB (%)' = 23.695
    lkgrow_bacteria50 <- fixed(log(10^6.9914)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 RPT 'B50 (log10 CFU)' = 6.9914
    kgrow_bacteria_hill <- fixed(2.3276); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 RPT 'gammaB' = 2.3276
    kgrow_time_max <- fixed(0.664); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 RPT 'KT (%)' = 66.4
    lkgrow_t50 <- fixed(log(19.308)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 RPT 'T50 (day)' = 19.308
    kgrow_time_hill <- fixed(5.5277); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 RPT 'gammaT' = 5.5277

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
    addSd <- fixed(0); label("Additive residual SD on Cc; not reported (mg/L)")
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 lung CFU; not reported (log10 CFU)")
  })
  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    km <- exp(lkm)
    vmax <- exp(lvmax)

    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc)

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
