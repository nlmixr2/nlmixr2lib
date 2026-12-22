Ernest_2023_rifampicin_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of rifampicin in aerosol-infected",
    "BALB/c mice: two-compartment PK with first-order absorption, dose-level-specific",
    "bioavailability and Michaelis-Menten (Vmax/Km) elimination driving a delayed",
    "(effect-compartment) sigmoidal Emax kill of Mycobacterium tuberculosis in the lung.",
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
    DOSE_RIFAMPICIN_MGKG = list(
      description = "Oral rifampicin dose of the treatment group in mg per kg body weight; selects the dose-dependent bioavailability",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Selects the bioavailability estimated for the highest PK dose level (10, 15, 20 or 40 mg/kg) not above the dose; below 15 mg/kg the 10 mg/kg reference (F = 1) applies.",
      source_name = "Dose (mg/kg)"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "rifampicin", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (subacute infection model; 13-17 day incubation before treatment)",
    n_observations = "66 plasma concentrations (PK) and 203 lung CFU counts (PD), Table S1",
    dose_range = "PK: 10, 15, 20 and 40 mg/kg orally once daily for 2 weeks. PD: 2.5 to 640 (9 levels) mg/kg orally once daily, 5 days per week, for 14-56 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). Human/mouse unbound-fraction ratio 4.545 (Table 1)."
  )

  ini({
    lka <- log(0.272); label("Absorption rate constant (1/h)") # Table 1 RIF 'Ka 0.272 (10%) per hour'
    lvmax <- log(0.0152); label("Maximal elimination rate (mg/h)") # Table 1 RIF 'Vmax 15.2 (6%) ug/h'
    lkm <- log(1.16); label("Michaelis-Menten constant (mg/L)") # Table 1 RIF 'Km 1.16 (20%) ug/mL'
    lvc <- log(0.00339); label("Central volume (L)") # Table 1 RIF 'V1 3.39 (12%) mL'
    lq <- log(0.000725); label("Intercompartmental clearance (L/h)") # Table 1 RIF 'Q 0.725 (6%) mL/h'
    lvp <- log(0.0274); label("Peripheral volume (L)") # Table 1 RIF 'V2 27.4 (39%) mL'
    lfdepot_dose10mgkg <- fixed(log(1)); label("Relative bioavailability at 10 mg/kg, reference (fraction)") # Table 1 RIF 'F10mg/kg (fixed)'
    lfdepot_dose15mgkg <- log(0.743); label("Relative bioavailability at 15 mg/kg (fraction)") # Table 1 RIF 'F15mg/kg 0.743 (0%)'
    lfdepot_dose20mgkg <- log(0.845); label("Relative bioavailability at 20 mg/kg (fraction)") # Table 1 RIF 'F20mg/kg 0.845 (1%)'
    lfdepot_dose40mgkg <- log(0.493); label("Relative bioavailability at 40 mg/kg (fraction)") # Table 1 RIF 'F40mg/kg 0.493 (2%)'

    lemax <- log(0.678); label("Maximal kill rate (1/day)") # Table 2 RIF 'Emax 0.678 (16%) per day'
    lec50 <- log(1.92); label("Effect-compartment concentration giving half-maximal kill (mg/L)") # Table 2 RIF 'EC50 1.92 (39%) mg/L'
    hill <- 1.38; label("Hill coefficient of the kill-rate function (unitless)") # Table 2 RIF 'gamma 1.38 (24%)'
    lke0 <- log(1.34); label("Delay rate constant Kdelay (1/day)") # Table 2 RIF 'Kdelay 1.34 (79%) per day'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.512)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 RIF 'Kg (day-1) (<= 4 days)' = 0.512
    lkgrow_late <- fixed(log(1.2168)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 RIF 'Kg (day-1) (> 4 days)' = 1.2168
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 RIF 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.24174); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 RIF 'KB (%)' = 24.174
    lkgrow_bacteria50 <- fixed(log(10^7.0512)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 RIF 'B50 (log10 CFU)' = 7.0512
    kgrow_bacteria_hill <- fixed(2.1939); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 RIF 'gammaB' = 2.1939
    kgrow_time_max <- fixed(0.66319); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 RIF 'KT (%)' = 66.319
    lkgrow_t50 <- fixed(log(19.33)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 RIF 'T50 (day)' = 19.33
    kgrow_time_hill <- fixed(5.3599); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 RIF 'gammaT' = 5.3599

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
    addSd <- fixed(0); label("Additive residual SD on Cc; not reported (mg/L)")
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 lung CFU; not reported (log10 CFU)")
  })
  model({
    ka <- exp(lka)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp
    fdepot <- exp(lfdepot_dose10mgkg)
    if (DOSE_RIFAMPICIN_MGKG >= 15) fdepot <- exp(lfdepot_dose15mgkg)
    if (DOSE_RIFAMPICIN_MGKG >= 20) fdepot <- exp(lfdepot_dose20mgkg)
    if (DOSE_RIFAMPICIN_MGKG >= 40) fdepot <- exp(lfdepot_dose40mgkg)
    f(depot) <- fdepot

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
