Schuh_2024_covid19_reinfection_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Four-state ODE model of human",
    "within-host SARS-CoV-2 acute infection, post-acute recovery, immune",
    "waning and variant reinfection (Schuh et al. 2024). States: susceptible",
    "upper-respiratory epithelial cells 'target' (S, cells) maintained at",
    "homeostasis pS = S0*dS with death rate dS; infected epithelial cells",
    "'infected' (I, cells) formed at rate beta0*(1 - B)*S*V and lost at rate",
    "dI; free virus particles in the nasal swab sample 'virus' (V, particles)",
    "produced at rate pV*I, cleared at rate dV, and consumed upon infection;",
    "and normalized immune capacity 'immune' (B, unitless in [0, 1]) activated",
    "by virus at rate pB*(1 - B)*V and waning toward the minimal protective",
    "threshold Bthres = 1 - dI*dV/(beta0*S0*(pV - dI)) at rate",
    "dB*(B - Bthres)*B. Five parameters (S0, dS, beta0, dI, dV) and initial",
    "conditions (S(0) = S0, I(0) = 1, V(0) = 0, B(0) = 0) are fixed from the",
    "literature (Table 2); individual-specific pV, pB, dB and additive RT-qPCR",
    "cycle-number (CN) measurement noise sigma were estimated for 56 human",
    "nasal-swab profiles from Ke et al. (2022) (Supplementary Table 1). The",
    "population typical values and 3x3 correlated log-normal IIV block on",
    "(pV, pB, dB) encode the authors' 42-individual multivariate log10-normal",
    "simulation distribution (obtained by removing 14 outliers outside +/-2 SD",
    "in log10 space; Methods 'Numerical results' and Figure 3), and addSd is",
    "the cohort median CN noise SD. Observed output is RT-qPCR cycle number",
    "pcr_ct (paper symbol CN) = -(log10(V) - 11.35)/0.25 (Eq. 6). Reinfection",
    "with an increased-infectivity or immune-escape variant (Figure 5) is",
    "simulated by updating lbeta or immune0 from the post-acute day-90 state.",
    "No drug: natural-history model."
  )
  reference <- paste(
    "Schuh L, Markov PV, Veliov VM, Stilianakis NI. (2024).",
    "A mathematical model for the within-host (re)infection dynamics of",
    "SARS-CoV-2. Math Biosci 371:109178.",
    "doi:10.1016/j.mbs.2024.109178. PMID: 38490360; PMCID: PMC11636724.",
    "ODEs from Eq. 1-4 and 6-7; fixed literature parameters and initial",
    "conditions from Table 2; 56 individual MLE parameter estimates from",
    "Supplementary material MMC S1 Table 1; 42-individual multivariate",
    "log10-normal simulation distribution from Methods 'Numerical results'."
  )
  vignette <- "Schuh_2024_covid19_reinfection_qsp"

  # target, infected and virus are canonical viral-dynamics states; immune is
  # the paper-specific normalized immune capacity B(t) in [0, 1].
  paper_specific_compartments <- c("immune")
  paper_specific_parameters <- c(
    "infected0",
    "immune0",
    "ld_target",
    "ld_immune"
  )

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history viral dynamics)",
    concentration = paste(
      "virus: sampled nasal-swab viral particles (observed as RT-qPCR cycle",
      "number pcr_ct = -(log10(V) - 11.35)/0.25); target and infected: cells;",
      "immune: unitless capacity in [0, 1]"
    )
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "susceptible upper-respiratory epithelial cells (S)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "SARS-CoV-2-infected upper-respiratory epithelial cells (I)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 virus particles in nasal swab sample (V)",
      units = "particles",
      specimen = "tissue",
      verified = TRUE
    ),
    immune = list(
      analyte = "normalized host immune capacity combining innate, adaptive and memory immunity (B)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 56L,
    n_subjects_simulation_distribution = 42L,
    n_studies = 1L,
    age_range = "Not reported (university faculty, staff and students).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Untreated primary SARS-CoV-2 infection detected by high-frequency",
      "RT-qPCR nasal-swab screening (early SARS-CoV-2 variants, Fall 2020 to",
      "Spring 2021)."
    ),
    dose_range = "No drug.",
    regions = "United States (University of Illinois at Urbana-Champaign, Ke et al. 2022 cohort).",
    notes = paste(
      "Daily nasal swab RT-qPCR cycle-number (CN) profiles for up to 14 days",
      "from 60 individuals collected by Ke et al. (2022); 4 individuals with",
      "very low or undetectable viral loads were excluded, leaving N = 56",
      "fitted individually by multi-start MLE in log10 parameter space",
      "(MATLAB fmincon/ode45; Supplementary material MMC S1 Table 1). Relative",
      "sampling times were shifted assuming peak viral load at day 6 post",
      "infection. For the population simulation study (Figure 3, Table 1), 14",
      "individuals outside +/-2 SD of any standardized log10(pV, pB, dB)",
      "distribution were removed, leaving N = 42 individuals whose log10",
      "parameters pass Kolmogorov-Smirnov normality tests (p = 0.48, 0.99,",
      "0.19)."
    )
  )

  ini({
    # Literature-fixed initial conditions and structural rate constants
    # (Table 2; identical across all individuals).
    target0 <- fixed(8e7)
    label("Homeostatic and initial susceptible epithelial cell count S0 (cells)") # Table 2: S0 = 8 x 10^7 (from Ke et al. [8])
    infected0 <- fixed(1)
    label("Initial infected epithelial cell count I0 (cells)") # Table 2: I0 = 1
    virus0 <- fixed(0)
    label("Initial measured free virus count V0 (particles)") # Table 2: V0 = 0
    immune0 <- fixed(0)
    label("Initial relative immune capacity B0; 0 for primary infection (unitless)") # Table 2: B0 = 0 (overridden for Figure 5 reinfection)

    ld_target <- fixed(log(0.091))
    label("Natural death rate constant of susceptible epithelial cells dS (1/day)") # Table 2: dS = 0.091 /day (Ref [12], [36]); pS = S0*dS
    lkinfect <- fixed(log(4.92e-9))
    label("Viral infectivity rate constant beta0 (1/(particles*day))") # Table 2: beta0 = 4.92 x 10^-9 /day (Ref [8])
    lkdeath_infected <- fixed(log(2.45))
    label("Virus-induced death rate constant of infected epithelial cells dI (1/day)") # Table 2: dI = 2.45 /day (Ref [8])
    lkel_virus <- fixed(log(10))
    label("Free-virus clearance rate constant dV (1/day)") # Table 2: dV = 10 /day (Ref [37], [38])

    # Population typical values (geometric means) of the 42-individual
    # multivariate log10-normal distribution (Methods 'Numerical results',
    # computed from Supplementary Table 1 after excluding the 14 individuals
    # with |Z| > 2 on any standardized log10(pV, pB, dB) parameter):
    #   mean(log10 pV) =  2.2894020 -> exp(5.2715429) = 194.716 /day
    #   mean(log10 pB) = -7.0325797 -> exp(-16.1931132) = 9.27727e-8 /day
    #   mean(log10 dB) = -1.1677790 -> exp(-2.6889106) = 0.0679549 /day
    lprod_virus <- 5.2715429277
    label("Viral production rate constant pV (particles/(cells*day))") # Supp Table 1 (N=42 retained): mean(log10 pV) = 2.289402 * log(10); Table 2 bounds [1e2, 1e3] /day
    lkact_immune <- -16.1931131804
    label("Immune-capacity activation rate constant pB (1/(particles*day))") # Supp Table 1 (N=42 retained): mean(log10 pB) = -7.032580 * log(10); Table 2 bounds [1e-10, 1e-4] /day
    ld_immune <- -2.6889105865
    label("Immune-capacity waning rate constant dB (1/day)") # Supp Table 1 (N=42 retained): mean(log10 dB) = -1.167779 * log(10); Table 2 bounds [1e-4, 1] /day

    # Correlated 3x3 log-normal IIV covariance matrix on (pV, pB, dB), exact
    # sample covariance of (ln pV, ln pB, ln dB) across the N = 42 retained
    # individuals in Supplementary Table 1 (= log(10)^2 * cov(log10 params);
    # SDs in log10 space: 0.1027, 0.8042, 0.3861; correlations: r(pV,pB) =
    # -0.6611, r(pV,dB) = 0.2578, r(pB,dB) = -0.0618).
    etalprod_virus + etalkact_immune + etald_immune ~ c(
      0.0559106054,
      -0.2894603067, 3.4291542958,
      0.0541896714, -0.1017694890, 0.7904468356
    ) # Supp Table 1 (N=42 retained) multivariate Gaussian in log10 space, converted to natural-log covariance

    # Additive Gaussian measurement noise SD on RT-qPCR cycle number pcr_ct
    # (paper symbol CN; Methods 'Parameter estimation'; Supp Table 1
    # individual sigma range 1.5-6.0, median 3.0 across both N=56 and N=42,
    # mean 3.005 across N=42).
    addSd <- 3.0
    label("Additive Gaussian measurement noise SD on nasal swab CN (unitless)") # Supp Table 1: median individual sigma = 3.0 (mean 3.005 for N=42, bounds [1e-2, 10])
  })

  model({
    # 1. Back-transform rate constants and compute homeostatic cell production
    d_target <- exp(ld_target)
    p_target <- target0 * d_target
    kinfect <- exp(lkinfect)
    kdeath_infected <- exp(lkdeath_infected)
    kel_virus <- exp(lkel_virus)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    kact_immune <- exp(lkact_immune + etalkact_immune)
    d_immune <- exp(ld_immune + etald_immune)

    # 2. Eq. 2 / Eq. 4: minimal protective immune threshold Bthres ensuring
    # permanent viral clearance (valid when p_virus > delta).
    b_thres <- 1 - (kdeath_infected * kel_virus) / (kinfect * target0 * (prod_virus - kdeath_infected))

    # 3. Eq. 1 immune capacity effect function r(t) = 1 - B(t) and Eq. 3
    # time-dependent effective reproduction number R(t).
    r_eff <- 1 - immune
    R_eff <- (prod_virus * kinfect * r_eff * target0) /
      (kdeath_infected * (kel_virus + kinfect * r_eff * target0))

    # Guard against solver round-off driving virus slightly below zero after
    # viral clearance (identical to virus wherever virus >= 0).
    virus_pos <- max(virus, 0)

    # 4. Eq. 1: four-state within-host SARS-CoV-2 ODE system
    d/dt(target) <- p_target - d_target * target - kinfect * r_eff * target * virus_pos
    d/dt(infected) <- kinfect * r_eff * target * virus_pos - kdeath_infected * infected
    d/dt(virus) <- prod_virus * infected - kel_virus * virus - kinfect * r_eff * target * virus_pos
    d/dt(immune) <- kact_immune * (1 - immune) * virus_pos - d_immune * (immune - b_thres) * immune

    # 5. Table 2 initial conditions (t = 0 is day of infection)
    target(0) <- target0
    infected(0) <- infected0
    virus(0) <- virus0
    immune(0) <- immune0

    # 6. Derived viral load and Eq. 6 RT-qPCR cycle number (pcr_ct; paper CN)
    # calibration from Ke et al. (2022). The 1e-12 floor prevents -Inf at t = 0
    # (V0 = 0) and after complete viral clearance.
    log10_viral_load <- log10(max(virus, 1e-12))
    pcr_ct <- -(log10_viral_load - 11.35) / 0.25
    pcr_ct ~ add(addSd)
  })
}
