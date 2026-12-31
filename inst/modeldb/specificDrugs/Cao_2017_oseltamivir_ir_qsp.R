Cao_2017_oseltamivir_ir_qsp <- function() {
  description <- paste(
    "QSP. Within-host influenza A virus dynamic model with innate (interferon)",
    "and adaptive (CD8+ T-cell and B-cell / antibody) immune responses (the IR",
    "model), coupled to a one-compartment oral oseltamivir / plasma oseltamivir",
    "carboxylate (OC) pharmacokinetic model (Cao and McCaw 2017). Extends the",
    "TIV model by adding virus-resistant epithelial cells (refractory),",
    "interferon-mediated innate immunity (ifn) driving both epithelial",
    "protection and NK-cell killing of infected cells, naive and effector CD8+",
    "T cells (cd8_naive, cd8_effector) activated with a 6-day delay (tau_c),",
    "and naive B cells, plasma B cells, and short- and long-lived antibodies",
    "(bcell_naive, plasma_b, ab_short, ab_long) activated with a 4-day delay",
    "(tau_b). Oral oseltamivir dosed into depot (mg; standard regimen 75 mg",
    "every 12 h starting 28 h post-infection) produces plasma OC concentration",
    "Cc = omega_oc * central (ng/mL), reducing viral production by",
    "1 - emax * Cc / (Cc + ec50). A delay differential equation model (rxode2",
    "delay()); solve with method = 'dop853' and a large maxsteps. Deterministic",
    "typical-value model: no between-subject variability and no residual error.",
    "Time 0 is the start of infection; EC50 defaults to 30 ng/mL as in the",
    "authors' supplementary MATLAB code and is varied across 10-800 ng/mL in",
    "the paper's analyses. The viral-immune parameters are adopted from Cao et",
    "al. (2016) calibrated to murine influenza infection (Miao et al. 2010),",
    "coupled to human adult OC PK parameters. The companion target-cell-limited",
    "model without immune responses is",
    "modellib('Cao_2017_oseltamivir_tiv_qsp').",
    sep = " "
  )
  reference <- paste(
    "Cao P, McCaw JM. (2017). The Mechanisms for Within-Host Influenza Virus",
    "Control Affect Model-Based Assessment and Prediction of Antiviral",
    "Treatment. Viruses 9(8):197. doi:10.3390/v9080197.",
    "Equations (4)-(16), parameter values from Table 1 and Sections 2.2-2.3,",
    "and the authors' MATLAB implementation in Supplementary Material Section 3",
    "(with Table 1 pB = 2.08 rather than the supplement code typo pB = 20.8).",
    "Viral-immune parameters were adopted from Cao et al. (2016) PLoS Comput",
    "Biol 12:e1005272 (fitted to murine data from Miao et al. 2010 J Virol",
    "84:6687-6698); human OC PK parameters from Canini et al. (2014) PLoS",
    "Comput Biol 10:e1003568 and Wattanagoon et al. (2009) Antimicrob Agents",
    "Chemother 53:945-952.",
    sep = " "
  )
  vignette <- "Cao_2017_oseltamivir_influenza"

  dosing <- "depot"

  # Paper-mechanistic innate and adaptive immune states without canonical
  # analogues in data-raw/registers/compartments/ (`depot`, `central`,
  # `virus`, `target`, and `infected` are canonical).
  paper_specific_compartments <- c(
    "refractory",
    "ifn",
    "cd8_naive",
    "cd8_effector",
    "bcell_naive",
    "plasma_b",
    "ab_short",
    "ab_long"
  )

  paper_specific_parameters <- c(
    "bcell_naive0",
    "kstim_bcell_naive",
    "kstim_cd8_naive",
    "kuptake_virus",
    "cd8_naive0",
    "kneut_ab_long",
    "kneut_ab_short",
    "sf_cc_oc",
    "k_target_refractory",
    "k_refractory_target",
    "prod_virus",
    "pow_expansion_cd8",
    "pow_expansion_bcell"
  )
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL for plasma oseltamivir carboxylate Cc; EID50/mL for free virus; pg/mL for ab_short and ab_long; unitless for ifn; cells for epithelial and immune-cell states"
  )

  # Verified against Cao 2017 Sections 2.2-2.3, Table 1, and Supplementary
  # Material Section 3 (MATLAB code).
  compartmentData <- list(
    depot = list(
      analyte = "oseltamivir",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "oseltamivir carboxylate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    virus = list(
      analyte = "free influenza A virus",
      units = "EID50/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(
      analyte = "uninfected susceptible upper respiratory tract epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "virus-infected upper respiratory tract epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    refractory = list(
      analyte = "interferon-induced virus-resistant upper respiratory tract epithelial cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ifn = list(
      analyte = "interferon (non-dimensionalised innate immune response)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    cd8_naive = list(
      analyte = "naive CD8+ T cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    cd8_effector = list(
      analyte = "effector CD8+ T cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell_naive = list(
      analyte = "naive B cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    plasma_b = list(
      analyte = "antibody-secreting plasma B cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ab_short = list(
      analyte = "short-lived influenza-specific antibodies (e.g. IgM)",
      units = "pg/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ab_long = list(
      analyte = "long-lived influenza-specific antibodies (e.g. IgG and IgA)",
      units = "pg/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Deterministic typical-value QSP model; no subject-level covariates.
  covariateData <- list()

  population <- list(
    species = "human + mouse",
    n_subjects = "Typical-value simulation model (no individual-level fitting in Cao 2017)",
    age_range = "13 years and older (recommended age range for standard 75 mg twice-daily oseltamivir PK regimen)",
    disease_state = "Within-host influenza A virus infection of the upper respiratory tract in an immunocompetent host (IR immune-response model)",
    dose_range = "Oseltamivir 75 mg orally every 12 h starting at 28 h post-infection (varied from 12 to 96 h post-infection in timing analyses; no-drug control uses zero dose)",
    notes = paste(
      "Hybrid mechanistic QSP simulation study. Viral-immune parameters",
      "(Table 1) were adopted from Cao et al. (2016), where the IR model was",
      "fitted to murine influenza infection data (Miao et al. 2010). The",
      "one-compartment oral oseltamivir / plasma oseltamivir carboxylate PK",
      "model (Section 2.3) uses human adult parameters (ka = 11.04 /day,",
      "ke = 2.64 /day, omega = 4.63 1/kL) reproducing the observed human",
      "steady-state plasma OC range of 167-332 ng/mL (Wattanagoon et al. 2009;",
      "Canini et al. 2014). EC50 is varied across 10-800 ng/mL (within a",
      "plausible 0.2-9900 ng/mL range) to examine antiviral efficacy.",
      sep = " "
    )
  )

  ini({
    # ==================================================================
    # Pharmacokinetic parameters -- Section 2.3 and Supplement Section 3.
    # All parameters in Cao 2017 are literature simulation inputs (not
    # estimated in this paper) and are wrapped in fixed().
    # ==================================================================
    lka <- fixed(log(11.04))
    label("Oseltamivir absorption rate constant, ka (1/day)") # Section 2.3: ka = 11.04 /day; Supplement Section 3 line 12
    lkel <- fixed(log(2.64))
    label("Oseltamivir carboxylate elimination rate constant, ke (1/day)") # Section 2.3: ke = 2.64 /day; Supplement Section 3 line 13
    sf_cc_oc <- fixed(4.63)
    label("Dose-to-plasma OC concentration conversion factor, omega (1/kL)") # Section 2.3: omega = 4.63 1/kL (1 mg/kL = 1 ng/mL); Supplement Section 3 line 16

    # ==================================================================
    # Antiviral pharmacodynamic parameters -- Section 2.3 and Supplement
    # Section 3. EC50 defaults to 30 ng/mL as in the authors' MATLAB code
    # and is varied across 10-800 ng/mL in Figures 6-9.
    # ==================================================================
    emax <- fixed(0.98)
    label("Maximum antiviral inhibition of viral production, epsilon_max (fraction)") # Section 2.3: epsilon_max = 0.98; Supplement Section 3 line 15
    lec50 <- fixed(log(30))
    label("Plasma OC concentration for half-maximal antiviral effect, EC50 (ng/mL)") # Supplement Section 3 line 14: EC50 = 30 ng/mL (varied 10-800 ng/mL in Figures 6-9)

    # ==================================================================
    # Viral-dynamic parameters (shared with TIV model) -- Table 1,
    # Section 2.2, and Supplement Section 3. Viral load unit [uV] is
    # EID50/mL (encoded as U/mL in the unit slot).
    # ==================================================================
    target0 <- fixed(7e7)
    label("Initial and carrying-capacity number of URT epithelial cells, T0 (cells)") # Table 1: T0 = 7e7 cells; Supplement Section 3 line 7
    virus0 <- fixed(1e4)
    label("Initial free influenza virus load at infection, V0; EID50/mL (U/mL)") # Section 2.2: V(0) = 1e4; Supplement Section 3 line 7
    kgrow_target <- fixed(0.8)
    label("Basal regrowth rate of healthy target cells, gT (1/day)") # Table 1: gT = 0.8 /day; Supplement Section 3 line 7
    prod_virus <- fixed(210)
    label("Viral production rate per infected cell, pV; EID50/mL per cell per day ((U/mL)/cell/day)") # Table 1: pV = 210 [uV]/cell/day; Supplement Section 3 line 5
    kel_virus <- fixed(5)
    label("Nonspecific free-virus clearance rate, deltaV (1/day)") # Table 1: deltaV = 5 /day; Supplement Section 3 line 8
    kdeath_infected <- fixed(2)
    label("Nonspecific death rate of infected cells, deltaI (1/day)") # Table 1: deltaI = 2 /day; Supplement Section 3 line 8
    kuptake_virus <- fixed(5e-7)
    label("Rate of viral consumption by binding to target cells, beta (1/cell/day)") # Table 1: beta = 5e-7 /cell/day; Supplement Section 3 line 5
    kinfect <- fixed(3e-8)
    label("Rate of target-cell infection by free virus, beta'; per EID50/mL per day (1/(U/mL)/day)") # Table 1: beta' = 3e-8 /[uV]/day; Supplement Section 3 line 5

    # ==================================================================
    # Innate (interferon / NK) immune-response parameters -- Table 1 and
    # Supplement Section 3. IFN is non-dimensionalised so [uF] = 1.
    # ==================================================================
    kprod_ifn <- fixed(1e-5)
    label("Interferon production rate per infected cell, pF (1/cell/day)") # Table 1: pF = 1e-5 [uF]/cell/day (non-dimensionalised IFN); Supplement Section 3 line 5
    kdeg_ifn <- fixed(2)
    label("Interferon degradation rate, deltaF (1/day)") # Table 1: deltaF = 2 /day; Supplement Section 3 line 9
    k_target_refractory <- fixed(0.33)
    label("Rate of target-cell conversion to virus-resistant state, phi (1/day)") # Table 1: phi = 0.33 /[uF]/day; Supplement Section 3 line 8
    k_refractory_target <- fixed(2.6)
    label("Rate of recovery from virus-resistant to susceptible state, rho (1/day)") # Table 1: rho = 2.6 /day; Supplement Section 3 line 9
    kkill_nk <- fixed(2.5)
    label("Killing rate of infected cells by IFN-activated NK cells, kappaN (1/day)") # Table 1: kappaN = 2.5 /[uF]/day; Supplement Section 3 line 8

    # ==================================================================
    # Adaptive (CD8+ T-cell and B-cell / antibody) immune-response
    # parameters -- Table 1, Section 2.2, and Supplement Section 3.
    # Note: Table 1 prints pB = 2.08 (and unit d^-1 on pC and pB, which
    # are dimensionless exponents in exp(pC) and exp(pB)); Supplement
    # Section 3 line 8 contains a decimal-point typo pB = 20.8. Numerical
    # verification confirms pB = 2.08 reproduces Figures 3B, 6, 7, 8B/D,
    # 9B/D, and S2.
    # ==================================================================
    kkill_cd8_effector <- fixed(5e-5)
    label("Killing rate of infected cells by effector CD8+ T cells, kappaE (1/cell/day)") # Table 1: kappaE = 5e-5 /cell/day; Supplement Section 3 line 5
    kneut_ab_short <- fixed(0.8)
    label("Viral neutralization rate by short-lived antibodies, kappaS (1/(pg/mL)/day)") # Table 1: kappaS = 0.8 /[uA]/day; Supplement Section 3 line 5
    kneut_ab_long <- fixed(0.4)
    label("Viral neutralization rate by long-lived antibodies, kappaL (1/(pg/mL)/day)") # Table 1: kappaL = 0.4 /[uA]/day; Supplement Section 3 line 6
    kstim_cd8_naive <- fixed(1)
    label("Maximum stimulation rate of naive CD8+ T cells by virus, betaCn (1/day)") # Table 1: betaCn = 1 /day; Supplement Section 3 line 9
    kstim_bcell_naive <- fixed(0.03)
    label("Maximum stimulation rate of naive B cells by virus, betaBn (1/day)") # Table 1: betaBn = 0.03 /day; Supplement Section 3 line 6
    ec50_virus_cd8 <- fixed(1e4)
    label("Half-maximal stimulating viral load for naive CD8+ T cells, hC; EID50/mL (U/mL)") # Table 1: hC = 1e4 [uV]; Supplement Section 3 line 7
    ec50_virus_bcell <- fixed(1e4)
    label("Half-maximal stimulating viral load for naive B cells, hB; EID50/mL (U/mL)") # Table 1: hB = 1e4 [uV]; Supplement Section 3 line 7
    pow_expansion_cd8 <- fixed(7.2)
    label("Exponent of CD8+ T-cell multiplication factor, pC (unitless)") # Table 1: pC = 7.2 (dimensionless exponent in exp(pC)); Supplement Section 3 line 8
    pow_expansion_bcell <- fixed(2.08)
    label("Exponent of B-cell multiplication factor, pB (unitless)") # Table 1: pB = 2.08 (dimensionless exponent in exp(pB); Supplement code typo 20.8)
    kdeath_cd8_effector <- fixed(0.57)
    label("Death rate of effector CD8+ T cells, deltaE (1/day)") # Table 1: deltaE = 0.57 /day; Supplement Section 3 line 9
    kdeath_plasma_b <- fixed(0.5)
    label("Death rate of plasma B cells, deltaP (1/day)") # Table 1: deltaP = 0.5 /day; Supplement Section 3 line 6
    kprod_ab_short <- fixed(12)
    label("Short-lived antibody production rate per plasma B cell, pS ((pg/mL)/cell/day)") # Table 1: pS = 12 [uA]/cell/day; Supplement Section 3 line 6
    kprod_ab_long <- fixed(4)
    label("Long-lived antibody production rate per plasma B cell, pL ((pg/mL)/cell/day)") # Table 1: pL = 4 [uA]/cell/day; Supplement Section 3 line 6
    kdeg_ab_short <- fixed(2)
    label("Short-lived antibody consumption rate, deltaS (1/day)") # Table 1: deltaS = 2 /day; Supplement Section 3 line 6
    kdeg_ab_long <- fixed(0.015)
    label("Long-lived antibody consumption rate, deltaL (1/day)") # Table 1: deltaL = 0.015 /day; Supplement Section 3 line 7
    tdelay_cd8 <- fixed(6)
    label("Delay for effector CD8+ T-cell production, tauC (day)") # Table 1: tauC = 6 d; Supplement Section 3 line 9
    tdelay_bcell <- fixed(4)
    label("Delay for plasma B-cell production, tauB (day)") # Table 1: tauB = 4 d; Supplement Section 3 line 9
    cd8_naive0 <- fixed(100)
    label("Initial naive CD8+ T-cell count, Cn(0) (cells)") # Section 2.2: Cn(0) = 100; Supplement Section 3 line 26
    bcell_naive0 <- fixed(100)
    label("Initial naive B-cell count, Bn(0) (cells)") # Section 2.2: Bn(0) = 100; Supplement Section 3 line 27
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    ec50 <- exp(lec50)

    # ------------------------------------------------------------------
    # PK model -- Equation (15) and Supplement Section 3 (IRmodel lines
    # 18-19). central holds amount in mg; Cc = omega_oc * central in ng/mL.
    # ------------------------------------------------------------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- sf_cc_oc * central

    # Antiviral inhibition of viral production -- Equation (16).
    cc_pos <- max(Cc, 0)
    eps_drug <- emax * cc_pos / (cc_pos + ec50)

    # ------------------------------------------------------------------
    # Delayed antigen stimulation for adaptive immune responses --
    # Equations (10) and (12). Before t = tau_c (6 d) or t = tau_b (4 d),
    # no prior viral exposure occurred (V(t - tau) = 0), so stimulation
    # is zero, matching the authors' MATLAB history initialization.
    # ------------------------------------------------------------------
    virus_lag_c <- max(delay(virus, tdelay_cd8), 0)
    cd8_naive_lag_c <- max(delay(cd8_naive, tdelay_cd8), 0)
    virus_lag_b <- max(delay(virus, tdelay_bcell), 0)
    bcell_naive_lag_b <- max(delay(bcell_naive, tdelay_bcell), 0)

    stim_cd8 <- ifelse(
      t < tdelay_cd8,
      0,
      kstim_cd8_naive * (virus_lag_c / (virus_lag_c + ec50_virus_cd8)) * cd8_naive_lag_c * exp(pow_expansion_cd8)
    )
    stim_bcell <- ifelse(
      t < tdelay_bcell,
      0,
      kstim_bcell_naive * (virus_lag_b / (virus_lag_b + ec50_virus_bcell)) * bcell_naive_lag_b * exp(pow_expansion_bcell)
    )

    virus_pos <- max(virus, 0)

    # ------------------------------------------------------------------
    # IR viral-dynamic and immune-response DDEs -- Equations (4)-(14)
    # and Supplement Section 3 (IRmodel lines 5-15).
    # ------------------------------------------------------------------
    d/dt(virus) <- (1 - eps_drug) * prod_virus * infected - kel_virus * virus -
      kneut_ab_short * virus * ab_short - kneut_ab_long * virus * ab_long - kuptake_virus * virus * target
    d/dt(target) <- kgrow_target * (target + refractory) * (1 - (target + refractory + infected) / target0) -
      kinfect * virus * target + k_refractory_target * refractory - k_target_refractory * ifn * target
    d/dt(infected) <- kinfect * virus * target - kdeath_infected * infected -
      kkill_nk * infected * ifn - kkill_cd8_effector * infected * cd8_effector
    d/dt(refractory) <- k_target_refractory * ifn * target - k_refractory_target * refractory
    d/dt(ifn) <- kprod_ifn * infected - kdeg_ifn * ifn
    d/dt(cd8_naive) <- -kstim_cd8_naive * (virus_pos / (virus_pos + ec50_virus_cd8)) * cd8_naive
    d/dt(cd8_effector) <- stim_cd8 - kdeath_cd8_effector * cd8_effector
    d/dt(bcell_naive) <- -kstim_bcell_naive * (virus_pos / (virus_pos + ec50_virus_bcell)) * bcell_naive
    d/dt(plasma_b) <- stim_bcell - kdeath_plasma_b * plasma_b
    d/dt(ab_short) <- kprod_ab_short * plasma_b - kdeg_ab_short * ab_short
    d/dt(ab_long) <- kprod_ab_long * plasma_b - kdeg_ab_long * ab_long

    # Initial conditions -- Section 2.2:
    # (V, T, I, F, R, Cn, E, Bn, P, AS, AL) = (1e4, T0, 0, 0, 0, 100, 0, 100, 0, 0, 0).
    virus(0) <- virus0
    target(0) <- target0
    infected(0) <- 0
    refractory(0) <- 0
    ifn(0) <- 0
    cd8_naive(0) <- cd8_naive0
    cd8_effector(0) <- 0
    bcell_naive(0) <- bcell_naive0
    plasma_b(0) <- 0
    ab_short(0) <- 0
    ab_long(0) <- 0

    # Derived log10 viral load (plotted in Figures 6, 8B, 9B, S2).
    log10_virus <- log10(max(virus, 1e-12))
  })
}
