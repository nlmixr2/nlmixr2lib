Esmaeili_2025_molnupiravir_covid19 <- function() {
  description <- paste(
    "QSP clinical-trial-simulation model of Esmaeili et al. (2025) combining a",
    "SARS-CoV-2 within-host viral-dynamics (VID) model, a 2-compartment",
    "molnupiravir PK model, and a Hill pharmacodynamic model that converts a",
    "fraction of newly produced virions into drug-mutated, non-infectious",
    "virions. The VID model (Owens/Ke refractory-cell structure) has target",
    "cells 'target' infected by infectious virus 'virus' at rate beta into an",
    "eclipse pool 'eclipse', which becomes productively infected cells",
    "'infected' at rate k. Productively infected cells drive susceptible cells",
    "into a 'refractory' state at rate phi (reverting at rate rho), are cleared",
    "at rate delta, and after time tau an acquired immune response adds",
    "clearance at rate m. Infected cells produce virions at rate pi; a fraction",
    "eps (drug efficacy) are mutated, non-infectious 'virus_mut' and the rest",
    "are non-mutated infectious 'virus', both cleared at rate c=gamma. Virus",
    "production is switched off once fewer than one productively infected cell",
    "remains. Molnupiravir is given orally (depot->central->peripheral1); the",
    "plasma-to-peripheral rate kPL depends on the dose",
    "(kPL = kPL1 * DOSE_MOLNUPIRAVIR_MG^alpha). Plasma concentration Cc (uMol)",
    "= central * 1e6 / Vol / MolMass drives eps through a Hill equation whose",
    "in vivo EC50 is the in vitro EC50 scaled by the potency adjustment factor",
    "paf. Time is days since INFECTION (one susceptible pool, Vzero = 97",
    "copies/mL inoculum); symptom onset is tzero days later and treatment,",
    "immunity and observations are placed relative to it. Outputs: Cc, total",
    "viral load log10(virus+virus_mut) (what PCR detects) and non-mutated",
    "viral load log10(virus). PK fixed from a phase I fit (Supplemental Table",
    "1); PD fixed from an in vitro Hill fit (Supplemental Table 2); VID + paf",
    "estimated jointly on NBA-cohort, PLATCOV and PANORAMIC Omicron viral loads",
    "(Supplemental Table 4)."
  )
  reference <- paste(
    "Esmaeili S, Owens K, Avila-Ponce de Leon U, Standing JF, Lowe DM, Zhang S,",
    "Watson JA, Schilling WHK, Wagoner J, Polyak SJ, Schiffer JT. Molnupiravir",
    "clinical trial simulation suggests that polymerase chain reaction",
    "underestimates antiviral potency against SARS-CoV-2. J Clin Invest.",
    "2025;135(21):e192052. doi:10.1172/JCI192052. Full-precision parameter",
    "values from the authors' deposit https://github.com/sEsmaeili/MolnupiravirModeling"
  )
  vignette <- "Esmaeili_2025_molnupiravir_covid19"

  # Refractory, eclipse, productively-infected and the infectious /
  # drug-mutated virion pools are states of this viral-dynamics framework
  # with no register entry (target is canonical).
  paper_specific_compartments <- c(
    "refractory",
    "eclipse",
    "infected",
    "virus",
    "virus_mut"
  )
  paper_specific_parameters <- c(
    "lk_peripheral_plasma",
    "lk_plasma_peripheral",
    "lkcl",
    "log10beta",
    "log10paf",
    "log10phi",
    "log10pi",
    "log10rho",
    "logitt_symptom_onset",
    "molmass",
    "t0",
    "vzero",
    "pow_dose_k_plasma_peripheral"
  )

  units <- list(
    time = "day",
    dosing = "mg (oral molnupiravir administered into the depot (GI) compartment)",
    concentration = paste(
      "cells (target, refractory, eclipse, infected) and virions (virus,",
      "virus_mut) per mL; plasma molnupiravir Cc in uMol; viral loads observed",
      "as log10 copies/mL"
    )
  )

  covariateData <- list(
    DOSE_MOLNUPIRAVIR_MG = list(
      description = "Molnupiravir dose per administration (mg)",
      units = "mg",
      type = "continuous",
      notes = paste(
        "Drives the dose-dependent plasma-to-peripheral transition rate",
        "kPL = kPL1 * DOSE_MOLNUPIRAVIR_MG^alpha (Supplemental Table 1):",
        "kPL decreases as the dose increases. All three simulated trials used",
        "800 mg twice daily; the phase I PK data span 50-800 mg. Must be > 0",
        "wherever kPL is evaluated; set it to the planned dose even on",
        "control (untreated) subjects, who simply receive no dosing events so",
        "the central compartment and the efficacy eps stay zero."
      ),
      source_name = "Dose (mg)"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "molnupiravir in the GI tract (oral absorption compartment)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "molnupiravir (NHC) in plasma",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "molnupiravir in the peripheral (respiratory-tract / tissue) compartment",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(
      analyte = "susceptible (uninfected) target epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    refractory = list(
      analyte = "cells rendered refractory to infection by the innate response",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (not yet productive) infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "non-mutated (infectious) SARS-CoV-2 virions",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus_mut = list(
      analyte = "molnupiravir-mutated, non-infectious SARS-CoV-2 virions",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1252L,
    n_studies = 3L,
    age_range = "Adults; phase I PK in healthy adults aged 19-60 years (mean 39.6)",
    weight_range = "Not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Symptomatic SARS-CoV-2 infection. The joint viral-dynamic + PKPD fit",
      "(Supplemental Table 4) used Omicron-infected individuals from the NBA",
      "cohort (n = 1023, untreated, informing the viral-expansion slope) plus",
      "149 PLATCOV participants (65 molnupiravir, 84 control; low-risk, young,",
      "vaccinated, Omicron) and 80 PANORAMIC participants (38 molnupiravir, 42",
      "control; high-risk, vaccinated, Omicron). The MOVe-OUT comparison",
      "(1093 high-risk, unvaccinated, pre-Omicron) used a matched virtual",
      "cohort rather than individual fits."
    ),
    dose_range = "Molnupiravir 800 mg twice daily for 5 days in all three trials (phase I PK: 50-800 mg twice daily)",
    regions = "International (MOVe-OUT, PLATCOV, PANORAMIC)",
    notes = paste(
      "Clinical-trial-simulation platform merging a previously developed",
      "SARS-CoV-2 viral-dynamics model (Owens et al. 2024; NBA cohort of",
      "1510 infections) with a molnupiravir 2-compartment PK model (phase I,",
      "Painter et al.) and an in vitro Hill PD model (Delta variant, Calu-3",
      "cells, in vitro EC50 177 nMol). The potency adjustment factor paf =",
      "in vivo EC50 / in vitro EC50 was estimated per trial (endpoint fits:",
      "PLATCOV 0.13, PANORAMIC 0.19, MOVe-OUT 2.64) and jointly across the",
      "Omicron individual fits (paf 0.162, shipped as the typical value)."
    )
  )

  ini({
    # --- Viral-dynamics parameters (Supplemental Table 4 / deposit
    # NBAOmicron_PLATCOV_PANORAMIC_populationParameters.txt). beta, pi, rho and
    # phi are estimated on the log10 scale (normal random effects); delta, m
    # and tau are log-normal; tzero is logit-normal on [0.75, 20] days. Typical
    # values are the clinical-trial (PLATCOV/PANORAMIC) reference category.
    log10beta <- -7.30231
    label("log10 viral infectivity rate beta (log10 mL/copy/day)") # Table S4: log10beta = -7.3023

    log10pi <- 2.77486
    label("log10 viral production rate per infected cell pi (log10 copies/cell/day)") # Table S4: log10pi = 2.7749

    log10rho <- -1.47225
    label("log10 reversion rate of refractory to susceptible cells rho (log10 1/day)") # Table S4: log10rho = -1.4723

    log10phi <- -4.99541
    label("log10 rate of susceptible-to-refractory conversion phi (log10 mL/cell/day)") # Table S4: log10phi = -4.9954

    lkdeath_infected <- log(1.64431)
    label("Productively infected cell loss rate delta (1/day)") # Table S4: delta = 1.6443 /day (log-normal)

    lm_adapt <- log(19.0863)
    label("Added infected-cell clearance from acquired immunity m (1/day)") # Table S4: m = 19.086 /day (log-normal)

    ltdelay_adapt <- log(8.33893)
    label("Onset of acquired immunity relative to symptom onset tau (day)") # Table S4: tau = 8.3389 days (log-normal)

    logitt_symptom_onset <- -3.10604
    label("Logit of the infection-to-symptom-onset delay tzero, bounded 0.75-20 days (unitless)") # Table S4: tzero = 1.5750 days; logit on [0.75,20] = -3.1060

    log10paf <- -0.78978
    label("log10 potency adjustment factor paf = in vivo EC50 / in vitro EC50 (unitless)") # Table S4: log10paf (log10prf) = -0.7898; paf = 0.162

    # --- Viral-dynamics constants held fixed (Supplemental Table 4; Methods)
    lktr_eclipse <- fixed(log(4))
    label("Eclipse-to-productive transition rate k (1/day)") # Table S4: 1/k = 1/4 day, k = 4 /day (Ke et al.)
    lkel_virus <- fixed(log(15))
    label("Virion clearance rate c = gamma (1/day)") # Table S4: gamma = 15 /day (Goyal et al.)
    vzero <- fixed(97)
    label("Initial viral inoculum at infection (copies/mL)") # Table S4: V0 = 97 copies/mL (fixed)
    t0 <- fixed(1e7)
    label("Initial number of susceptible target cells (cells/mL)") # Table S4: S0 = 1e7 cells (Ortiz et al.)

    # --- Molnupiravir PK, fixed from the phase I population fit (Supplemental
    # Table 1 / deposit MPVpopulationParameters.txt). No IIV in the combined
    # model: population PK values were assigned to every simulated subject.
    lka <- fixed(log(21.7626))
    label("First-order absorption rate ka (1/day)") # Table S1: ka_pop = 21.763 /day
    lk_peripheral_plasma <- fixed(log(1.30550))
    label("Peripheral-to-plasma transfer rate kLP (1/day)") # Table S1: kLP_pop = 1.3055 /day
    lkcl <- fixed(log(19.0391))
    label("Plasma elimination rate kCL (1/day)") # Table S1: kCL_pop = 19.039 /day
    lk_plasma_peripheral <- fixed(log(324.14))
    label("Dose coefficient of the plasma-to-peripheral rate kPL, evaluated at 1 mg (1/day)") # Table S1 (800 mg row): kPL1 = 324.14; kPL = kPL1*Dose^alpha
    pow_dose_k_plasma_peripheral <- fixed(-1.01304)
    label("Dose exponent of the plasma-to-peripheral rate alpha (unitless)") # Table S1: alpha = -1.013
    lv_plasma <- fixed(log(133944))
    label("Apparent plasma volume Vol (mL)") # Table S1: Vol_pop = 133944 mL
    molmass <- fixed(329.31)
    label("Molnupiravir molar mass for the mg/mL-to-uMol conversion (g/mol)") # Deposit: MolMass = 329.31 g/mol

    # --- Pharmacodynamics, fixed from the in vitro Hill fit (Supplemental
    # Table 2). SDs in Table S2 represent assay accuracy, not IIV, so they are
    # not encoded (see the vignette).
    emax <- fixed(1)
    label("Maximum drug efficacy Emax (fraction)") # Table S2: Emax = 100%
    ec50 <- fixed(0.177)
    label("In vitro EC50 (umol/L)") # Table S2: EC50 = 177 nMol = 0.177 umol/L
    hill <- fixed(2.05)
    label("Hill coefficient n (unitless)") # Table S2: n = 2.05

    # --- Between-subject variability (Supplemental Table 4). Monolix omegas
    # (SD of the random effects). log10pi, log10phi and delta are a correlated
    # block; tau and log10rho are a correlated pair; the rest are diagonal.
    etalog10beta ~ 0.000647704 # Table S4: omega_log10beta 0.02545; 0.02545^2
    etalm_adapt ~ 0.297494 # Table S4: omega_m 0.54543 (log scale); 0.54543^2
    etalogitt_symptom_onset ~ 0.227018 # Table S4: omega_tzero 0.47646 (logit scale); 0.47646^2
    etalog10paf ~ 0.288184 # Table S4: omega_log10paf 0.53683; 0.53683^2

    # Correlated block {log10pi, log10phi, delta}: variances from omegas
    # (0.33289, 1.16449, 0.51954) and off-diagonals from the Table S4
    # correlations corr_pi_phi 0.2492, corr_pi_delta 0.4448, corr_phi_delta -0.0287.
    etalog10pi + etalog10phi + etalkdeath_infected ~ c(
      0.110813,
      0.0965869, 1.35603,
      0.0769197, -0.0173451, 0.269925
    )

    # Correlated pair {tau, log10rho}: variances from omegas (0.41274, 0.78882)
    # and off-diagonal from corr_tau_rho -0.4309.
    etaltdelay_adapt + etalog10rho ~ c(
      0.170355,
      -0.140297, 0.622232
    )

    # --- Residual error
    propSd <- 0.406
    label("Proportional residual error on plasma molnupiravir Cc (fraction)") # Table S1 / deposit PK error model b = 0.406
    addSd_log10_viral_load <- 0.4
    label("Additive residual error on total log10 viral load (log10 copies/mL)") # Table S4: constant error a = 0.4
    addSd_log10_viral_load_nonmutated <- 0.4
    label("Additive residual error on non-mutated log10 viral load (log10 copies/mL)") # Projection; same assay error as the total
  })

  model({
    # Individual viral-dynamics parameters
    beta <- 10^(log10beta + etalog10beta)
    pit <- 10^(log10pi + etalog10pi)
    rho <- 10^(log10rho + etalog10rho)
    phi <- 10^(log10phi + etalog10phi)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    m_adapt <- exp(lm_adapt + etalm_adapt)
    tdelay_adapt <- exp(ltdelay_adapt + etaltdelay_adapt)
    # tzero logit-normal, bounded to (0.75, 20) days (deposit sampling bounds)
    t_symptom_onset <- 0.75 + (20 - 0.75) * expit(logitt_symptom_onset + etalogitt_symptom_onset)
    paf <- 10^(log10paf + etalog10paf)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)

    # Molnupiravir PK (no IIV)
    ka <- exp(lka)
    k_peripheral_plasma <- exp(lk_peripheral_plasma)
    kcl <- exp(lkcl)
    k_plasma_peripheral <- exp(lk_plasma_peripheral)
    v_plasma <- exp(lv_plasma)
    # Dose-dependent plasma-to-peripheral rate (Supplemental Table 1)
    kpl <- k_plasma_peripheral * DOSE_MOLNUPIRAVIR_MG^pow_dose_k_plasma_peripheral

    # Plasma concentration in uMol; convert amount (mg) in vol (mL) with the
    # molar mass (deposit: conc = central*1e6/Vol/MolMass)
    conc <- central * 1e6 / v_plasma / molmass
    # Floor keeps conc^hill finite before any drug has been absorbed
    concf <- max(conc, 1e-8)

    # Drug efficacy: Hill equation with the in vivo EC50 = paf * in vitro EC50
    eps <- emax * concf^hill / ((paf * ec50)^hill + concf^hill)

    # Acquired immunity activates tau days after symptom onset (symptom onset
    # is tzero days after infection, which is model time t = 0)
    m_ai <- m_adapt * (t > (t_symptom_onset + tdelay_adapt))

    # Virion production is switched off once fewer than one productively
    # infected cell remains (deposit I >= 1 guard; load-bearing - prevents
    # regrowth from an infinitesimal infected-cell count)
    prodon <- (infected >= 1)

    # PK (Equation 2): depot -> central -> peripheral1
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k_peripheral_plasma * peripheral1 - (kcl + kpl) * central
    d/dt(peripheral1) <- kpl * central - k_peripheral_plasma * peripheral1

    # Viral dynamics (Equations 1A-1D with the Equation 4 production split)
    d/dt(target) <- -beta * target * virus - phi * infected * target + rho * refractory
    d/dt(refractory) <- phi * infected * target - rho * refractory
    d/dt(eclipse) <- beta * target * virus - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected - m_ai * infected
    d/dt(virus) <- prodon * (1 - eps) * pit * infected - kel_virus * virus
    d/dt(virus_mut) <- prodon * eps * pit * infected - kel_virus * virus_mut

    # Initial conditions at infection (t = 0): susceptible pool and inoculum
    target(0) <- t0
    virus(0) <- vzero

    # Days since symptom onset, for plotting against trial time
    tsymptom <- t - t_symptom_onset

    # Outputs. The 1e-10 floors keep the logs finite once the virus clears.
    Cc <- conc
    log10_viral_load <- log10(max(virus + virus_mut, 1e-10))
    log10_viral_load_nonmutated <- log10(max(virus, 1e-10))

    Cc ~ prop(propSd)
    log10_viral_load ~ add(addSd_log10_viral_load)
    log10_viral_load_nonmutated ~ add(addSd_log10_viral_load_nonmutated)
  })
}
