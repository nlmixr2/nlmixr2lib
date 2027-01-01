Shekhtman_2024_bulevirtide <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). HDV, HBsAg and ALT kinetics in",
    "chronic HBV/HDV coinfection under the entry inhibitor bulevirtide",
    "2 mg/day (Shekhtman 2024, Eq. 1). Six ODE states: HDV-free",
    "HBsAg-producing target cells 'target'; fast and slow HDV-clearing",
    "infected cells 'infected_fast' and 'infected_slow', infected at",
    "(1 - eta)*beta*V*T, cured non-cytolytically back to target cells at",
    "q1 / q2 and dying at kappa*delta; serum HDV RNA 'virus', produced at",
    "(1 - eps)*p by both infected populations and cleared at",
    "(1 - theta)*cV; serum HBsAg 'hbsag', produced by all three cell",
    "populations; and serum ALT 'alt', released by infected-cell death",
    "(sigma), target-cell death (phi) and a constant extra-model source",
    "sx. Bulevirtide is a constant efficacy from time zero (start of",
    "treatment): eta = 1 (entry block) and theta = 0.1 (slowed HDV",
    "clearance); eps (production block), epsH (HBsAg production block)",
    "and kappa (death-rate multiplier) are the hooks for add-on therapies",
    "and are 0, 0 and 1 under bulevirtide monotherapy. Initial conditions",
    "are the pre-treatment steady state. The paper fits each patient",
    "separately (no population model); ini() holds the 'Med.' row of",
    "Table 1, and the per-patient values are in Table 1 and the vignette."
  )
  reference <- paste(
    "Shekhtman L, Cotler SJ, Degasperi E, Anolli MP, Uceda Renteria SC,",
    "Sambarino D, Borghi M, Perbellini R, Facchetti F, Ceriotti F,",
    "Lampertico P, Dahari H. Modelling HDV kinetics under the entry",
    "inhibitor bulevirtide suggests the existence of two HDV-infected cell",
    "populations. JHEP Rep. 2024;6(2):100966.",
    "doi:10.1016/j.jhepr.2023.100966"
  )
  vignette <- "Shekhtman_2024_bulevirtide"

  paper_specific_compartments <- c("infected_fast", "infected_slow", "hbsag")
  paper_specific_parameters <- c(
    "fold_kdeg_infected",
    "kcure_fast",
    "kcure_slow",
    "lfold_alt_infected",
    "lkprol_target",
    "lprod_virus_fast",
    "lprod_virus_slow"
  )

  units <- list(
    time = "day",
    dosing = "no dosing (bulevirtide 2 mg/day SC enters as constant efficacies eta and theta from time zero)",
    concentration = "IU/mL for virus (HDV RNA) and hbsag (HBsAg); cells/mL for target, infected_fast and infected_slow; U/L for alt (ALT); log10_viral_load and log10_hbsag in log10 IU/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "HDV-free HBsAg-producing hepatocytes (HBV-infected target cells)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_fast = list(
      analyte = "fast HDV-clearing HDV-infected hepatocytes (I1)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected_slow = list(
      analyte = "slow HDV-clearing HDV-infected hepatocytes (I2)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HDV RNA",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    ),
    hbsag = list(
      analyte = "hepatitis B surface antigen (HBsAg)",
      units = "IU/mL",
      specimen = "serum",
      verified = TRUE
    ),
    alt = list(
      analyte = "alanine aminotransferase (ALT)",
      units = "U/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "mean 51 +/- 14 years (Table S1: 29-77 years)",
    sex_female_pct = 33.3,
    race_ethnicity = c(White = 100),
    bmi = "mean 24 kg/m^2",
    disease_state = paste(
      "HBeAg-negative chronic hepatitis D (HDV genotype 1) with compensated",
      "cirrhosis and clinically significant portal hypertension, on",
      "tenofovir disoproxil fumarate or entecavir for HBV. Baseline median",
      "HDV RNA 4.9 log IU/mL, HBsAg 3.7 log IU/mL, ALT 106 U/L."
    ),
    dose_range = "bulevirtide 2 mg/day subcutaneous monotherapy for 48 weeks",
    regions = "Italy (Foundation IRCCS Ca' Granda Ospedale Maggiore Policlinico, Milan)",
    notes = paste(
      "Kinetics measured at baseline and weeks 4, 8, 16, 24, 32, 40 and 48.",
      "The model was fitted per patient to the 16 virological responders",
      "(Table 1); the two non-responders (patients 7 and 9) were not",
      "modelled. Least-squares fit in Python 3.7 / SciPy 1.0 on log10 HDV",
      "RNA, log10 HBsAg and linear ALT, with HDV RNA errors weighted 100x."
    )
  )

  ini({
    # Fixed physiological and treatment constants (Methods, Model parameter
    # estimations and initial conditions; Table 1 footnote)
    lkinfect_fast <- fixed(log(1e-8))
    label("Infection rate of target cells into fast HDV-clearing cells beta1 (mL/(IU*day))") # Methods: 'beta1=1e-8 virions-1 day-1' fixed
    lprod_virus_fast <- fixed(log(10))
    label("HDV production rate of fast-clearing infected cells p1 (IU/cell/day)") # Methods: 'p2=p1=10 virions cell-1 day-1' fixed
    lprod_virus_slow <- fixed(log(10))
    label("HDV production rate of slow-clearing infected cells p2 (IU/cell/day)") # Methods: 'p2=p1=10 virions cell-1 day-1' fixed
    lkdeg_infected <- fixed(log(0.002))
    label("Death rate of HDV-infected cells delta (1/day)") # Methods: 'delta=0.002 day-1' fixed
    lkprol_target <- fixed(log(0.001))
    label("Target cell production rate pT (1/day)") # Methods: 'pT = deltaT = 0.001 day-1'
    lkdeg_target <- fixed(log(0.001))
    label("Target cell death rate deltaT (1/day)") # Methods: 'pT = deltaT = 0.001 day-1'
    lkdeg_virus <- fixed(log(0.42))
    label("HDV RNA clearance rate cV (1/day)") # Methods: 'cV=0.42 day-1'; Table 1 footnote cV = 0.42
    lkdeg_hbsag <- fixed(log(0.53))
    label("HBsAg clearance rate cH (1/day)") # Methods: 'cH=0.53 day-1'; Table 1 footnote cH = 0.53
    lkdeg_alt <- fixed(log(2.5))
    label("ALT clearance rate cA (1/day)") # Methods: 'cA=2.5 day-1'; Table 1 footnote cA = 2.5
    lksyn_alt_extra <- fixed(log(20))
    label("Constant ALT production from unmodelled hepatocytes and extrahepatic tissue sx (U/L/day)") # Methods: 'sx=20 IU/ml/day' fixed (printed IU/ml; ALT is in U/L)

    imax_entry <- fixed(1)
    label("Bulevirtide efficacy in blocking HDV entry eta (fraction)") # Methods: 'BLV blocks HDV infection eta~1'; Table 1 footnote eta = 1
    imax_clear_virus <- fixed(0.1)
    label("Bulevirtide efficacy in reducing HDV clearance theta (fraction)") # Methods: 'theta=0.1'; Table 1 footnote theta = 0.1
    imax_prod_virus <- fixed(0)
    label("Add-on efficacy in blocking HDV production eps (fraction)") # Methods: 'HDV RNA (eps = 0)'; Table 1 footnote eps = 0; Fig. 4 uses 0.99
    imax_prod_hbsag <- fixed(0)
    label("Add-on efficacy in blocking HBsAg production epsH (fraction)") # Methods: 'blocking of HBsAg (epsH = 0)'; Table 1 footnote epsH = 0
    fold_kdeg_infected <- fixed(1)
    label("Multiplier on the infected-cell death rate kappa (unitless)") # Methods: 'increase of HDV-infected-cell death (kappa = 1)'; Table 1 footnote kappa = 1

    # Per-patient estimates: Table 1 'Med.' row (median across the 16
    # fitted patients; not a single patient's fit)
    lrbase_virus <- log(10^4.6)
    label("Pre-treatment HDV RNA V0 (IU/mL)") # Table 1 'Med.' row V0 = 4.6 log IU/mL
    lrbase_hbsag <- log(10^3.8)
    label("Pre-treatment HBsAg H0 (IU/mL)") # Table 1 'Med.' row H0 = 3.8 log IU/mL
    lrbase_alt <- fixed(log(106))
    label("Pre-treatment ALT A0, set to the measured value (U/L)") # Table 1 'Med.' row A0 = 106; Methods: 'A0 was set per each patient's measured value'
    kcure_fast <- 0.056
    label("Non-cytolytic HDV clearance rate of fast-clearing cells q1 (1/day)") # Table 1 'Med.' row q1 = 0.056 (t1/2 12.6 d)
    kcure_slow <- 0.014
    label("Non-cytolytic HDV clearance rate of slow-clearing cells q2 (1/day)") # Table 1 'Med.' row q2 = 0.014 (t1/2 47.5 d)
    frac_infected_slow <- 0.020
    label("Pre-treatment fraction of HDV-infected cells that clear HDV slowly I2_frac (fraction)") # Table 1 'Med.' row I2_frac = 2.0 percent
    lfold_alt_infected <- log(443)
    label("Excess ALT release of infected over target cells sigma*delta/(phi*deltaT) (unitless)") # Table 1 'Med.' row sigma*delta/phi*deltaT = 443

    # Residual error: the paper fitted by unweighted least squares on log10
    # HDV RNA (errors x100), log10 HBsAg and linear ALT and reports no
    # residual magnitude; the SDs are fixed to 0.
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual error on log10 HDV RNA (log10 IU/mL)") # not reported (least-squares fit, Methods)
    addSd_log10_hbsag <- fixed(0)
    label("Additive residual error on log10 HBsAg (log10 IU/mL)") # not reported (least-squares fit, Methods)
    addSd_alt <- fixed(0)
    label("Additive residual error on ALT (U/L)") # not reported (least-squares fit, Methods)
  })

  model({
    beta_fast <- exp(lkinfect_fast)
    prod_fast <- exp(lprod_virus_fast)
    prod_slow <- exp(lprod_virus_slow)
    kdeg_infected <- exp(lkdeg_infected)
    kprol_target <- exp(lkprol_target)
    kdeg_target <- exp(lkdeg_target)
    kdeg_virus <- exp(lkdeg_virus)
    kdeg_hbsag <- exp(lkdeg_hbsag)
    kdeg_alt <- exp(lkdeg_alt)
    ksyn_alt_extra <- exp(lksyn_alt_extra)
    v0 <- exp(lrbase_virus)
    h0 <- exp(lrbase_hbsag)
    a0 <- exp(lrbase_alt)
    fold_alt <- exp(lfold_alt_infected)

    # Pre-treatment steady state (Methods, Model parameter estimations and
    # initial conditions). Iratio = I10 / I20 from the reported slow fraction
    # I2_frac = I20 / (I10 + I20); the printed 'I20 = C V0 / (...)' uses
    # C = cV, the pre-treatment balance of d/dt(V) with eps = theta = 0.
    i_ratio <- (1 - frac_infected_slow) / frac_infected_slow
    i20 <- kdeg_virus * v0 / (i_ratio * prod_fast + prod_slow)
    i10 <- i_ratio * i20
    t0 <- i10 * (kcure_fast + kdeg_infected) / (beta_fast * v0)
    beta_slow <- i20 * (kcure_slow + kdeg_infected) / (t0 * v0)
    prod_hbsag <- kdeg_hbsag * h0 / (i10 + i20 + t0)
    # ALT release per infected-cell death (sigma) and per target-cell death
    # (phi). The paper estimates sigma and reports the ratio
    # R = sigma*delta / (phi*deltaT); substituting phi*deltaT = sigma*delta/R
    # into phi = [cA*A0 - sigma*delta*(I10 + I20) - sx] / (deltaT*T0) gives
    # sigma*delta = (cA*A0 - sx) / (T0/R + I10 + I20).
    sigma_delta <- (kdeg_alt * a0 - ksyn_alt_extra) / (t0 / fold_alt + i10 + i20)
    rel_alt_infected <- sigma_delta / kdeg_infected
    rel_alt_target <- sigma_delta / (fold_alt * kdeg_target)

    infect_term <- (1 - imax_entry) * virus * target

    # Eq. 1
    d/dt(target) <- kcure_fast * infected_fast + kcure_slow * infected_slow -
      beta_fast * infect_term - beta_slow * infect_term +
      (kprol_target - kdeg_target) * target
    d/dt(hbsag) <- (1 - imax_prod_hbsag) * prod_hbsag *
      (infected_fast + infected_slow + target) - kdeg_hbsag * hbsag
    d/dt(infected_fast) <- beta_fast * infect_term -
      (kcure_fast + fold_kdeg_infected * kdeg_infected) * infected_fast
    d/dt(infected_slow) <- beta_slow * infect_term -
      (kcure_slow + fold_kdeg_infected * kdeg_infected) * infected_slow
    d/dt(virus) <- (1 - imax_prod_virus) * prod_fast * infected_fast +
      (1 - imax_prod_virus) * prod_slow * infected_slow -
      (1 - imax_clear_virus) * kdeg_virus * virus
    d/dt(alt) <- ksyn_alt_extra +
      rel_alt_infected * fold_kdeg_infected * kdeg_infected * (infected_fast + infected_slow) +
      rel_alt_target * kdeg_target * target - kdeg_alt * alt

    target(0) <- t0
    hbsag(0) <- h0
    infected_fast(0) <- i10
    infected_slow(0) <- i20
    virus(0) <- v0
    alt(0) <- a0

    log10_viral_load <- log10(virus)
    log10_hbsag <- log10(hbsag)

    log10_viral_load ~ add(addSd_log10_viral_load)
    log10_hbsag ~ add(addSd_log10_hbsag)
    alt ~ add(addSd_alt)
  })
}
