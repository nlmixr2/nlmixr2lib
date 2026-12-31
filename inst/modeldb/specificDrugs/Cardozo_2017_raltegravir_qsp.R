Cardozo_2017_raltegravir_qsp <- function() {
  description <- paste(
    "QSP. Slow and Rapid Integration (SRI) mechanistic HIV-1 viral-dynamics ODE",
    "model comparing integrase strand transfer inhibitor (raltegravir, RAL)",
    "regimens against protease and reverse transcriptase inhibitor (RTI+PI)",
    "quad therapy over the first month of antiretroviral treatment (Cardozo 2017,",
    "final model Eq. S.13 with deltaM2 = delta2 and deltaM1 = 0.02 /day). The",
    "three-state system tracks rescaled pre-integration short-lived infected cells",
    "(i1_hat = p*I1, fast integration k = 2.6 /day), rescaled pre-integration",
    "long-lived infected cells (m1_hat = p1*M1, slow integration k1 = 0.017 /day),",
    "and total plasma HIV-1 RNA (virus = V, under virion quasi-steady state with",
    "clearance c = 23 /day), where both pre-integration pools integrate into a",
    "single short-lived productively infected cell population lost at rate delta2",
    "= 0.85 /day. No PK layer is included: antiretroviral effects enter as constant",
    "efficacies from treatment start (time = 0): default values encode",
    "RAL-combination therapy (eff_rti = 0.95, eff_pi = 0, eff_insti = 0.94);",
    "override eff_rti/eff_pi/eff_insti in ini() to simulate quad therapy",
    "(0.95, 0.95, 0), RAL monotherapy (0, 0, 0.997), or untreated pre-therapy",
    "steady state (0, 0, 0). Fitted simultaneously to 613 viral load measurements",
    "from 47 chronically HIV-1-infected adults in MONOLIX; population random-effect",
    "variances and residual error SD are not published, so all four etas and",
    "addSd_log10_viral_load are fixed to 0 (typical-value simulations).",
    sep = " "
  )
  reference <- paste(
    "Cardozo EF, Andrade A, Mellors JW, Kuritzkes DR, Perelson AS, Ribeiro RM.",
    "(2017). Treatment with integrase inhibitor suggests a new interpretation of",
    "HIV RNA decay curves that reveals a subset of cells with slow integration.",
    "PLoS Pathogens 13(7):e1006478. doi:10.1371/journal.ppat.1006478.",
    "SRI ODE system from Main Text Eq. (1) with deltaM2 = delta2 and S1 Text",
    "Eq. (S.13); pre-therapy steady state from S1 Text Eq. (S.4); final best-AIC",
    "parameter estimates (deltaM1 = 0.02 /day, AIC = 44.28) from S1 Text Table C,",
    "Main Text Table 1, and Figure 3 caption.",
    sep = " "
  )
  vignette <- "Cardozo_2017_raltegravir_qsp"

  # Paper-specific rescaled pre-integration HIV-1 infected cell states (S1 Text
  # Eq. S.2 and Eq. S.13: i1_hat = p * I1, m1_hat = p1 * M1). `virus` is canonical.
  paper_specific_compartments <- c("i1_hat", "m1_hat")

  paper_specific_parameters <- c("eff_insti", "eff_pi", "eff_rti", "f_short", "lk_int_fast", "lk_int_slow")
  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; constant antiretroviral efficacies from time 0, the start of treatment)",
    concentration = "copies/mL for plasma HIV-1 RNA (virus); log10 copies/mL for log10_viral_load; copies/mL/day for rescaled pre-integration states i1_hat and m1_hat"
  )

  # Verified against Cardozo 2017 Main Text Eq. (1), Fig 2B, and S1 Text Eqs. (S.1)-(S.4), (S.13).
  compartmentData <- list(
    i1_hat = list(
      analyte = "short-lived HIV-1-infected cells pre-integration, rescaled by virion production rate (p * I1)",
      units = "copies/mL/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    m1_hat = list(
      analyte = "long-lived HIV-1-infected cells with slow integration pre-integration, rescaled by virion production rate (p1 * M1)",
      units = "copies/mL/day",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "HIV-1 RNA (total plasma virions V = VI + VM)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # No subject-level covariates; regimen-specific constant drug efficacies
  # (eff_rti, eff_pi, eff_insti) are encoded as fixed parameters in ini().
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 47L,
    n_studies = 3L,
    disease_state = "Adults with chronic HIV-1 infection initiating antiretroviral therapy",
    dose_range = paste(
      "Quad therapy (n = 8): lopinavir/ritonavir 1066/266 mg/day + efavirenz 600 mg/day +",
      "lamivudine 300 mg/day + tenofovir DF 300 mg/day;",
      "RAL-combination therapy (n = 11, ACTG A5249s/A5248): emtricitabine/tenofovir DF 200/300 mg daily +",
      "raltegravir 400 mg twice daily;",
      "RAL-monotherapy (n = 28): raltegravir 100, 200, 400, or 600 mg twice daily for 9 days",
      sep = " "
    ),
    notes = paste(
      "Pooled analysis of 613 plasma HIV-1 RNA observations from 47 chronically HIV-1-infected",
      "participants across three clinical studies (Methods 'HIV-1 treatment clinical data'):",
      "quad therapy (n = 8 analyzed of 9; LoQ 50 copies/mL; q6h for 72 h, daily to day 10,",
      "weekly to day 28; S3 Data), RAL-combination therapy (n = 11, ACTG A5249s; LoQ 50 copies/mL;",
      "0, 2, 4, 6, 12, 18, 24, 30, 36, 42, 48 h and days 3, 4, 7, 10, 14, 21, 28; S4 Data), and",
      "RAL-monotherapy (n = 28; LoQ 400 / 50 copies/mL; 0, 6, 12 h and days 1, 2, 3, 4, 7, 9;",
      "all doses pooled because decay kinetics did not differ across doses). Baseline demographics",
      "(age, weight, sex, race) are not tabulated in Cardozo 2017.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # Estimated population viral-kinetic parameters (S1 Text Table C, row
    # deltaM1 = 0.02 /day, lowest AIC = 44.28, deltaAIC = 0; Main Text Fig 3
    # caption and S2 Movie legend). All four are strictly positive and modelled
    # as log-normal in MONOLIX (Methods 'Data fitting': mu_i = theta * exp(phi_i)).
    # =========================================================================
    lrbase <- log(10^4.80)
    label("Baseline (pre-treatment) plasma HIV-1 RNA viral load V0 (copies/mL)") # S1 Text Table C (deltaM1 = 0.02): log10 V0 = 4.80 (SE 0.07) log10 copies/mL; Fig 3 caption: 4.8 (0.07)
    lkdeath_preintegration_short <- log(0.23)
    label("Pre-integration loss rate of short-lived infected cells delta1 (1/day)") # S1 Text Table C (deltaM1 = 0.02) and Fig 3 caption: delta1 = 0.23 (SE 0.04) /day
    lkdeath_infected <- log(0.85)
    label("Death rate of productively infected cells delta2 = deltaM2 (1/day)") # S1 Text Table C (deltaM1 = 0.02): delta2 = 0.85 (SE 0.03) /day; Fig 3 caption prints 0.85 (0.07)
    lk_int_slow <- log(0.017)
    label("Proviral integration rate in long-lived infected cells k1 (1/day)") # S1 Text Table C (deltaM1 = 0.02) and Fig 3 caption: k1 = 0.017 (SE 0.01) /day

    # =========================================================================
    # Fixed viral-kinetic parameters (S1 Text Section 4.2 'Fixed Parameters',
    # Table C, and Main Text Fig 3 caption).
    # =========================================================================
    lkdeath_preintegration_long <- fixed(log(0.02))
    label("Pre-integration loss rate of long-lived infected cells deltaM1 (1/day)") # S1 Text Table C (best AIC = 44.28) and Fig 3 caption: deltaM1 = 0.02 /day
    lk_int_fast <- fixed(log(2.6))
    label("Proviral integration rate in short-lived infected cells k; from Andrade 2015 (1/day)") # S1 Text Section 4.2, Table C, and Fig 3 caption: k = 2.6 /day
    lkel_virus <- fixed(log(23))
    label("Free plasma virion clearance rate c; from Ramratnam 1999 (1/day)") # S1 Text Section 4.2, Table C, and Fig 3 caption: c = 23 /day
    f_short <- fixed(0.98)
    label("Pre-therapy fraction of total plasma virus from short-lived infected cells fI = VI(0)/V(0) (fraction)") # S1 Text Section 4.2, Table C, and Fig 3 caption: VI(0)/V(0) = 0.98

    # =========================================================================
    # Constant regimen-specific antiretroviral efficacies (S1 Text Section 4.2,
    # Table C, Fig 3 caption, S2 Movie legend). Defaults encode the headline
    # RAL-combination therapy arm (FTC/TDF + RAL 400 mg BID: eta = 0.95,
    # eps = 0, omega = 0.94). Override in ini() for quad therapy (0.95, 0.95, 0),
    # RAL monotherapy (0, 0, 0.997), or untreated steady state (0, 0, 0).
    # =========================================================================
    eff_rti <- fixed(0.95)
    label("Reverse transcriptase inhibitor efficacy eta; default RAL-combination arm (fraction)") # S1 Text Section 4.2 and Fig 3 caption: eta = 0.95 (RAL-combo, quad), 0 (RAL-mono)
    eff_pi <- fixed(0)
    label("Protease inhibitor efficacy epsilon; default RAL-combination arm (fraction)") # S1 Text Section 4.2 and Fig 3 caption: eps = 0 (RAL-combo, RAL-mono), 0.95 (quad)
    eff_insti <- fixed(0.94)
    label("Integrase strand transfer inhibitor (raltegravir) efficacy omega; default RAL-combination arm (fraction)") # S1 Text Section 4.2 and Fig 3 caption: omega = 0.94 (RAL-combo), 0.997 (RAL-mono), 0 (quad)

    # =========================================================================
    # Between-subject variability: Methods 'Data fitting' and S1 Text Table E
    # show individual random effects were estimated on all four fitted
    # parameters (V0, delta1, delta2, k1) in MONOLIX, but the population
    # random-effect variances are not reported in the main text or S1 Text.
    # =========================================================================
    etalrbase ~ fixed(0) # Methods 'Data fitting' and S1 Text Table E: random effect on V0 estimated in MONOLIX; population variance not published
    etalkdeath_preintegration_short ~ fixed(0) # Methods 'Data fitting' and S1 Text Table E: random effect on delta1 estimated in MONOLIX; population variance not published
    etalkdeath_infected ~ fixed(0) # Methods 'Data fitting' and S1 Text Table E: random effect on delta2 estimated in MONOLIX; population variance not published
    etalk_int_slow ~ fixed(0) # Methods 'Data fitting' and S1 Text Table E: random effect on k1 estimated in MONOLIX; population variance not published

    # =========================================================================
    # Residual error: plasma HIV-1 RNA was fitted on the log10 scale in MONOLIX
    # (S3/S4 Data column 'log10VL', S1 Text Table C AIC = -2logL + 2*9), but
    # the residual error SD is not reported in the main text or S1 Text.
    # =========================================================================
    addSd_log10_viral_load <- fixed(0)
    label("Additive residual SD on log10 HIV-1 RNA viral load; not published (log10 copies/mL)") # Methods 'Data fitting': fitted on log10 HIV-1 RNA in MONOLIX; SD not published
  })

  model({
    # 1. Individual viral-kinetic parameters (log-normal random effects)
    v0 <- exp(lrbase + etalrbase)
    kdeath_preintegration_short <- exp(lkdeath_preintegration_short + etalkdeath_preintegration_short)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    k_int_slow <- exp(lk_int_slow + etalk_int_slow)
    kdeath_preintegration_long <- exp(lkdeath_preintegration_long)
    k_int_fast <- exp(lk_int_fast)
    c_vir <- exp(lkel_virus)

    # 2. Pre-therapy steady-state target-cell scaling factors (S1 Text Eq. S.4, deltaM2 = delta2)
    f_long <- 1 - f_short
    t_hat <- c_vir * kdeath_infected * (k_int_fast + kdeath_preintegration_short) * f_short / k_int_fast
    m_hat <- c_vir * kdeath_infected * (k_int_slow + kdeath_preintegration_long) * f_long / k_int_slow

    # 3. Unblocked infection and integration fractions: (1 - xi) = (1 - eta)*(1 - eps)
    unblocked_rti_pi <- (1 - eff_rti) * (1 - eff_pi)
    unblocked_insti <- 1 - eff_insti

    # 4. Slow and Rapid Integration (SRI) ODE system (Main Text Eq. 1 with deltaM2 = delta2; S1 Text Eq. S.13)
    d/dt(i1_hat) <- unblocked_rti_pi * t_hat * virus - kdeath_preintegration_short * i1_hat - k_int_fast * unblocked_insti * i1_hat
    d/dt(m1_hat) <- unblocked_rti_pi * m_hat * virus - kdeath_preintegration_long * m1_hat - k_int_slow * unblocked_insti * m1_hat
    d/dt(virus) <- (k_int_fast / c_vir) * unblocked_insti * i1_hat + (k_int_slow / c_vir) * unblocked_insti * m1_hat - kdeath_infected * virus

    # 5. Pre-therapy steady-state initial conditions (S1 Text Eq. S.4)
    i1_hat(0) <- c_vir * kdeath_infected * f_short * v0 / k_int_fast
    m1_hat(0) <- c_vir * kdeath_infected * f_long * v0 / k_int_slow
    virus(0) <- v0

    # 6. Observation variable and residual error (floor prevents log10(<=0))
    log10_viral_load <- log10(max(virus, 1e-12))
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
