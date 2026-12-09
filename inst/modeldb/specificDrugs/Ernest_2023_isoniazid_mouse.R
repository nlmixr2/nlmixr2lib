Ernest_2023_isoniazid_mouse <- function() {
  description <- "Preclinical (mouse, BALB/c). Integrated PK-PD model of isoniazid in aerosol-infected BALB/c mice: two-compartment PK with first-order absorption and Michaelis-Menten (CLint/Km) elimination, driving a delayed (effect-compartment) Emax kill of Mycobacterium tuberculosis in the lung on top of a bacterial-infection model with growth, natural death and bacterial-number- and time-dependent adaptive-immune inhibition of growth. Typical-value model; time zero is the aerosol infection."
  reference <- "Ernest JP, Goh JJN, Strydom N, Wang Q, van Wijk RC, Zhang N, Deitchman A, Nuermberger E, Savic RM. Translational predictions of phase 2a first-in-patient efficacy studies for antituberculosis drugs. Eur Respir J. 2023;62(3):2300165. doi:10.1183/13993003.00165-2023"
  vignette <- "Ernest_2023_tuberculosis_eba"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "bacteria")
  population <- list(species = "mouse (BALB/c)")
  ini({
    lka <- log(7.89); label("Absorption rate constant (1/h)") # Table 1 INH 'Ka 7.89 (89.4%) per hour'
    lclint <- log(0.0315); label("Intrinsic clearance CLint = Vmax/Km (L/h)") # Table 1 INH 'CLint 31.5 (8.1%) mL/h'
    lkm <- log(13.1); label("Michaelis-Menten constant (mg/L)") # Table 1 INH 'Km 13.1 (23.2%) ug/mL'
    lvc <- log(0.0186); label("Central volume (L)") # Table 1 INH 'Vc 18.6 (45.0%) mL'
    lq <- log(0.0133); label("Intercompartmental clearance (L/h)") # Table 1 INH 'Q 13.3 (97.7%) mL/h'
    lvp <- log(0.00977); label("Peripheral volume (L)") # Table 1 INH 'Vp 9.77 (66.4%) mL'

    lkgrowth_early <- fixed(log(0.512)); label("Bacterial growth rate, days 0-4 after infection (1/day)") # Table S2 INH 'Kg (<= 4 days) 0.512'
    lkgrowth <- fixed(log(1.2168)); label("Bacterial growth rate after day 4 (1/day)") # Table S2 INH 'Kg (> 4 days) 1.2168'
    lkdeath <- fixed(log(0.41)); label("Bacterial natural death rate (1/day)") # Table S2 INH 'Kd 0.41'
    kgrowth_bact_max <- fixed(0.24174); label("Maximal bacterial-number-dependent immune inhibition of growth (fraction)") # Table S2 INH 'KB 24.174 %'
    lkgrowth_bact50 <- fixed(log(10^7.0512)); label("Bacterial number giving half of the maximal number-dependent inhibition (CFU)") # Table S2 INH 'B50 7.0512 log10 CFU'
    kgrowth_bact_hill <- fixed(2.1939); label("Hill coefficient of the number-dependent immune inhibition (unitless)") # Table S2 INH 'gammaB 2.1939'
    kgrowth_time_max <- fixed(0.66319); label("Maximal time-dependent immune inhibition of growth (fraction)") # Table S2 INH 'KT 66.319 %'
    lkgrowth_t50 <- fixed(log(19.33)); label("Time after infection giving half of the maximal time-dependent inhibition (day)") # Table S2 INH 'T50 19.33 day'
    kgrowth_time_hill <- fixed(5.3599); label("Hill coefficient of the time-dependent immune inhibition (unitless)") # Table S2 INH 'gammaT 5.3599'

    lemax <- log(0.901); label("Maximal kill rate (1/day)") # Table 2 INH 'Emax 0.901 (7.5%) per day'
    lec50 <- log(0.00404); label("Effect-compartment concentration giving half-maximal kill (mg/L)") # Table 2 INH 'EC50 0.00404 (55%) mg/L'
    lke0 <- log(7.51); label("Effect-compartment (delay) rate constant Kdelay (1/day)") # Table 2 INH 'Kdelay 7.51 (20%) per day'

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

    kgrowth_early <- exp(lkgrowth_early)
    kgrowth <- exp(lkgrowth)
    kdeath <- exp(lkdeath)
    kgrowth_bact50 <- exp(lkgrowth_bact50)
    kgrowth_t50 <- exp(lkgrowth_t50)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    ke0 <- exp(lke0)

    Cc <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - clint * km / (km + Cc) * Cc - q * Cc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * Cc - q * peripheral1 / vp

    # Rates in Tables 2 and S2 are per day; the solver runs in hours.
    d/dt(effect) <- ke0 / 24 * (Cc - effect)
    eff <- emax * effect / (ec50 + effect)

    tday <- t / 24
    kg <- kgrowth
    if (tday <= 4) kg <- kgrowth_early
    inh_bact <- kgrowth_bact_max * bacteria^kgrowth_bact_hill / (kgrowth_bact50^kgrowth_bact_hill + bacteria^kgrowth_bact_hill)
    inh_time <- kgrowth_time_max * tday^kgrowth_time_hill / (kgrowth_t50^kgrowth_time_hill + tday^kgrowth_time_hill)
    d/dt(bacteria) <- (kg * (1 - inh_bact) * (1 - inh_time) - kdeath - eff) * bacteria / 24

    log_cfu <- log10(bacteria)
    Cc ~ add(addSd) + prop(propSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
