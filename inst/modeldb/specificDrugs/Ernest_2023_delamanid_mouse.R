Ernest_2023_delamanid_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, BALB/c). Integrated PK-PD model of delamanid in aerosol-infected",
    "BALB/c mice: one-compartment PK with first-order absorption and linear elimination (with a",
    "relative bioavailability for the 3 mg/kg literature dataset) driving a delayed",
    "(effect-compartment) Emax kill of Mycobacterium tuberculosis in the lung.",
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
    DOSE_DELAMANID_MGKG = list(
      description = "Oral delamanid dose of the treatment group in mg per kg body weight; selects the dose-dependent bioavailability",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Only the value 3 changes the model: the 3 mg/kg PK data were digitised from a published study and carry their own relative bioavailability (Table 1 'F3mg/kg').",
      source_name = "Dose (mg/kg)"
    )
  )
  compartmentData <- list(
    depot = list(analyte = "delamanid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "delamanid", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "delamanid", units = "mg/L", specimen = "not applicable", verified = TRUE),
    bacteria = list(analyte = "Mycobacterium tuberculosis", units = "CFU", specimen = "tissue", verified = TRUE)
  )
  population <- list(
    species = "mouse (BALB/c)",
    disease_state = "Aerosol infection with Mycobacterium tuberculosis (subacute infection model; 13-17 day incubation before treatment)",
    n_observations = "29 plasma concentrations (PK) and 56 lung CFU counts (PD), Table S1",
    dose_range = "PK: 2.5 and 3 mg/kg single oral doses (3 mg/kg digitised from a published study). PD: 3, 10, 30 and 100 mg/kg orally once daily, 5 days per week, for 56 days (Table S1)",
    regions = "Johns Hopkins University, Baltimore, MD, USA (Table S1 data source)",
    notes = "PK and PK-PD fitted in NONMEM 7.4 (FOCE-I). Human/mouse unbound-fraction ratio 1.0 (Table 1)."
  )

  ini({
    lka <- log(0.446); label("Absorption rate constant (1/h)") # Table 1 DLM 'Ka 0.446 (25%) per hour'
    lcl <- log(0.0092); label("Clearance (L/h)") # Table 1 DLM 'CL 0.0092 (8%) L/h'
    lvc <- log(0.0747); label("Central volume (L)") # Table 1 DLM 'Vc 0.0747 (1%) L'
    lfdepot_dose3mgkg <- log(0.758); label("Relative bioavailability of the 3 mg/kg dose (fraction)") # Table 1 DLM 'F3mg/kg 0.758 (5%)'

    lemax <- log(0.248); label("Maximal kill rate (1/day)") # Table 2 DLM 'Emax 0.248 (23%) per day'
    lec50 <- log(1.02); label("Effect-compartment concentration giving half-maximal kill (mg/L)") # Table 2 DLM 'EC50 1.02 (63%) mg/L'
    lke0 <- log(91.4); label("Delay rate constant Kdelay (1/day)") # Table 2 DLM 'Kdelay 91.4 (0.2%) per day'

    # Bacterial-infection model (supplement Eq. S1-S2), re-estimated per drug on
    # the untreated controls and held fixed in the PK-PD fit (no RSE reported).
    lkgrow_early <- fixed(log(0.370)); label("Bacterial growth rate up to day 4 after infection (1/day)") # Table S2 DLM 'Kg (day-1) (<= 4 days)' = 0.370
    lkgrow_late <- fixed(log(0.88104)); label("Bacterial growth rate after day 4 after infection (1/day)") # Table S2 DLM 'Kg (day-1) (> 4 days)' = 0.88104
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 DLM 'Kd (day-1)' = 0.41
    kgrow_bacteria_max <- fixed(0.28511); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 DLM 'KB (%)' = 28.511
    lkgrow_bacteria50 <- fixed(log(10^7.0241)); label("Bacterial number at half-maximal number-dependent inhibition (CFU)") # Table S2 DLM 'B50 (log10 CFU)' = 7.0241
    kgrow_bacteria_hill <- fixed(1.2316); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 DLM 'gammaB' = 1.2316
    kgrow_time_max <- fixed(0.64722); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 DLM 'KT (%)' = 64.722
    lkgrow_t50 <- fixed(log(19.725)); label("Time after infection at half-maximal time-dependent inhibition (day)") # Table S2 DLM 'T50 (day)' = 19.725
    kgrow_time_hill <- fixed(5.7879); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 DLM 'gammaT' = 5.7879

    propSd <- fixed(0); label("Proportional residual SD on Cc; not reported (fraction)")
    addSd <- fixed(0); label("Additive residual SD on Cc; not reported (mg/L)")
    addSd_log_cfu <- fixed(0); label("Additive residual SD on log10 lung CFU; not reported (log10 CFU)")
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * Cc
    fdepot <- 1
    if (DOSE_DELAMANID_MGKG == 3) fdepot <- exp(lfdepot_dose3mgkg)
    f(depot) <- fdepot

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
