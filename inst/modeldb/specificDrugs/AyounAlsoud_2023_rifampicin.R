AyounAlsoud_2023_rifampicin <- function() {
  description <- "Combined quantitative tuberculosis biomarker model for rifampicin, colony-forming-unit (CFU) arm: the Svensson 2018 HIGHRIF1 plasma PK model (Erlang transit absorption + Michaelis-Menten clearance + enzyme-pool autoinduction + dose-dependent bioavailability anchored at 450 mg) linked by plasma concentration to the Clewe 2016 three-state Multistate Tuberculosis Pharmacometric (MTP) model (fast-, slow-, and non-multiplying Mycobacterium tuberculosis sub-states), with rifampicin exposure-response re-estimated against the HIGHRIF1 CFU and time-to-positivity data: a linear (second-order) death of the fast-multiplying sub-state and Emax death of the slow- and non-multiplying sub-states, and no significant effect on fast-multiplying growth. All MTP transfer/growth rates and the initial fast/slow bacterial numbers are fixed to the Clewe 2016 in vitro estimates; the system carrying capacity Bmax (with 83.4% CV IIV) and the three exposure-response relationships are estimated. CFU is the natural log of the fast- plus slow-multiplying sub-states (see vignette Errata: the printed Eq. 5 log10 contradicts the paper's own Figure 2, which is reproduced only on the natural-log scale). Time unit is days; the Svensson 2018 PK rates (reported per hour) are multiplied by 24. The companion time-to-positivity arm is AyounAlsoud_2023_rifampicin_ttp."
  reference <- paste(
    "Ayoun Alsoud R, Svensson RJ, Svensson EM, Gillespie SH, Boeree MJ,",
    "Diacon AH, Dawson R, Aarnoutse RE, Simonsson USH. (2023).",
    "Combined quantitative tuberculosis biomarker model for",
    "time-to-positivity and colony forming unit to support tuberculosis",
    "drug development. Front Pharmacol 14:1067295.",
    "doi:10.3389/fphar.2023.1067295.",
    "Component-model sources retained inline:",
    "PK structure and parameter values: Svensson RJ et al. (2018)",
    "Clin Pharmacol Ther 103(4):674-683 doi:10.1002/cpt.778 (HIGHRIF1).",
    "MTP three-state disease model and growth/transfer rates:",
    "Clewe O et al. (2016) J Antimicrob Chemother 71(4):964-974",
    "doi:10.1093/jac/dkv416.",
    sep = " "
  )
  vignette <- "AyounAlsoud_2023_rifampicin"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L for plasma Cc; CFU/mL for the bacterial states (the log_cfu observation is on the natural-log scale, see Errata)"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c(
    "lnd_ec50",
    "lnd_emax",
    "lsd_ec50",
    "lsd_emax",
    "lk_fast_nonm",
    "lk_slow_fast",
    "lk_slow_nonm",
    "lk_nonm_slow",
    "lk_fast_slow_time_slope"
  )

  compartmentData <- list(
    depot = list(analyte = "Rifampicin", units = "mg", specimen = "administration site", verified = FALSE),
    central = list(analyte = "Rifampicin", units = "mg", specimen = "plasma", verified = FALSE),
    enzyme = list(analyte = "Autoinduced enzyme", units = "mg", specimen = "not applicable", verified = FALSE),
    fast = list(
      analyte = "Mycobacterium tuberculosis (fast-multiplying sub-state)",
      units = "1/mL",
      specimen = "not applicable",
      verified = FALSE
    ),
    slow = list(
      analyte = "Mycobacterium tuberculosis (slow-multiplying sub-state)",
      units = "1/mL",
      specimen = "not applicable",
      verified = FALSE
    ),
    nonm = list(
      analyte = "Mycobacterium tuberculosis (non-multiplying sub-state)",
      units = "1/mL",
      specimen = "not applicable",
      verified = FALSE
    )
  )

  covariateData <- list(
    DOSE = list(
      description = "Per-record administered rifampicin dose (mg) used as the input to the saturable dose-dependent bioavailability function bio = 1 + femax * max(DOSE - 450, 0) / (fed50 + max(DOSE - 450, 0)).",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference dose 450 mg (the standard adult rifampicin dose) where",
        "bio = 1 by construction. The Svensson 2018 HIGHRIF1 calibration spans",
        "600-2100 mg (10-35 mg/kg in adults); the HIGHRIF1 cohort analysed here",
        "received 10-40 mg/kg once daily. Below 450 mg the saturable increase is",
        "clamped to zero (max(DOSE - 450, 0) guard); the Svensson 2018 function",
        "describes the increase ABOVE the 450 mg reference dose, not behaviour",
        "below it."
      ),
      source_name = "DOSE"
    ),
    FFM = list(
      description = "Fat-free mass (Janmahasatian formula), driving the Anderson-Holford allometric scaling on Vmax and central volume inherited from Svensson 2018.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on a 70 kg reference fat-free mass: Vmax scales",
        "(FFM/70)^0.75, central volume scales (FFM/70)^1. Both exponents are",
        "theory-based (Anderson & Holford), not estimated. The HIGHRIF1 cohort",
        "had a typical weight of ~53.9 kg (Supplementary Table S2), giving a",
        "typical FFM near 45 kg for the predominantly male cohort."
      ),
      source_name = "FFM"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 83L,
    n_studies = 1L,
    age_range = "18-59 years (Supplementary Table S2 overall range; median 31 years)",
    weight_range = "40.2-84.2 kg (Supplementary Table S2 overall range; median 53.9 kg)",
    sex_female_pct = NA_real_,
    race_ethnicity = "South African 'Coloured' (54.2%) and 'Black' (45.8%) (Supplementary Table S2)",
    disease_state = "Newly diagnosed drug-susceptible pulmonary tuberculosis; 3.6% HIV-positive. Patients assumed to be in the stationary phase of infection (treatment started 150 days after the modelled infection time).",
    dose_range = "Oral rifampicin monotherapy at 10 (n=8), 20, 25, 30, 35, or 40 (n=15/arm) mg/kg once daily for the first 7 days (PanACEA HIGHRIF1, NCT01392911).",
    regions = "South Africa (PanACEA HIGHRIF1 trial sites).",
    notes = paste(
      "Baseline demographics from Ayoun Alsoud 2023 Supplementary Table S2.",
      "The exposure-response model used an individual-PK-parameter (IPP)",
      "approach: individual rifampicin PK estimates from the Svensson 2018",
      "HIGHRIF1 model were fixed as the drug-exposure input to the CFU/TTP",
      "analysis. This library model inlines the Svensson 2018 typical PK",
      "(fixed, no PK inter-individual variability) so it is self-contained;",
      "users wanting subject-specific exposure can override the PK parameters.",
      "Sputum CFU was sampled daily over the first treatment week; 681 CFU",
      "observations were analysed. The companion time-to-positivity arm is",
      "the separate model AyounAlsoud_2023_rifampicin_ttp."
    )
  )

  ini({
    # =========================================================================
    # Svensson 2018 plasma PK (HIGHRIF1), fixed at the typical values used as
    # the individual-PK-parameter input to the Ayoun Alsoud 2023 CFU/TTP fit.
    # Time unit is DAYS; Svensson 2018 reports rate constants in 1/h and the
    # time constant MTT in h, so rate constants are multiplied by 24 and MTT is
    # divided by 24. Vmax and the central volume are standardised to 70 kg FFM.
    # Values carried from Svensson_2018_rifampicin.R (DDMODEL00000244 final
    # estimates); the PK is held fixed because Ayoun Alsoud 2023 did not
    # re-estimate it.
    # =========================================================================
    lvmax <- fixed(log(525 * 24)); label("Michaelis-Menten Vmax of clearance at FFM = 70 kg (mg/day)") # Svensson 2018 THETA1 = 525 mg/h * 24
    lkm <- fixed(log(35.3)); label("Michaelis-Menten Km of clearance (mg/L)") # Svensson 2018 THETA2 = 35.3 mg/L
    lvc <- fixed(log(87.2)); label("Apparent central volume of distribution at FFM = 70 kg (L)") # Svensson 2018 THETA3 = 87.2 L
    lka <- fixed(log(1.77 * 24)); label("First-order absorption rate constant ka (1/day)") # Svensson 2018 THETA4 = 1.77/h * 24
    emax <- fixed(1.16); label("Autoinduction Emax; multiplier on enzyme synthesis (unitless)") # Svensson 2018 THETA5 = 1.16
    ec50 <- fixed(0.0699); label("Autoinduction EC50 on rifampicin Cc (mg/L)") # Svensson 2018 THETA6 = 0.0699 mg/L
    kenz <- fixed(0.00603 * 24); label("First-order enzyme turnover rate constant (1/day)") # Svensson 2018 THETA7 = 0.00603/h * 24
    lmtt <- fixed(log(0.513 / 24)); label("Mean transit time through the absorption chain MTT (day)") # Svensson 2018 THETA8 = 0.513 h / 24
    lntr <- fixed(log(23.8)); label("Erlang transit-chain shape parameter NN (unitless)") # Svensson 2018 THETA9 = 23.8
    fdepot_dosemax <- fixed(0.504); label("Dose-dependent bioavailability Emax (fraction)") # Svensson 2018 THETA10 = 0.504
    fdepot_dose50 <- fixed(67); label("Dose-dependent bioavailability EC50 offset above 450 mg (mg)") # Svensson 2018 THETA11 = 67 mg

    # =========================================================================
    # MTP disease model (Clewe 2016 in vitro estimates, fixed; Ayoun Alsoud
    # 2023 Table 1 'MTP model' block). All transfer/growth rates and the
    # initial fast/slow bacterial numbers were unidentifiable from the
    # short-duration clinical data and were fixed; only Bmax was estimated.
    # Time unit DAYS.
    # =========================================================================
    lkgrow <- fixed(log(0.206)); label("Fast-multiplying bacterial growth rate kG (1/day)") # Table 1 kG = 0.206 FIX
    lk_fast_slow_time_slope <- fixed(log(0.00166)); label("Time-dependent slope of the fast-to-slow transfer rate kFSlin (1/day^2)") # Table 1 kFSLin = 0.00166 FIX
    lk_fast_nonm <- fixed(log(8.97e-7)); label("Transfer rate from fast- to non-multiplying state kFN (1/day)") # Table 1 kFN = 8.97e-7 FIX
    lk_slow_fast <- fixed(log(0.0145)); label("Transfer rate from slow- to fast-multiplying state kSF (1/day)") # Table 1 kSF = 0.0145 FIX
    lk_slow_nonm <- fixed(log(0.186)); label("Transfer rate from slow- to non-multiplying state kSN (1/day)") # Table 1 kSN = 0.186 FIX
    lk_nonm_slow <- fixed(log(0.00123)); label("Transfer rate from non- to slow-multiplying state kNS (1/day)") # Table 1 kNS = 0.00123 FIX
    lbmax <- log(4.997e4); label("System carrying capacity Bmax; estimated typical value (1/mL)") # Table 1 Bmax = 4.997e4 (RSE 5.27%); only MTP structural parameter estimated
    lrbase_fast <- fixed(log(4.1)); label("Initial bacterial number of fast-multiplying state F0 (1/mL)") # Table 1 F0 = 4.1 FIX (Clewe 2016)
    lrbase <- fixed(log(9770)); label("Initial bacterial number of slow-multiplying state S0 (1/mL)") # Table 1 S0 = 9770 FIX (Clewe 2016)

    # =========================================================================
    # Rifampicin exposure-response on the bacterial sub-states (Ayoun Alsoud
    # 2023 Table 1 'Exposure-response' block). All driven by plasma Cc (mg/L).
    # Fast: linear (second-order) death FDk * Cc. Slow and non-multiplying:
    # Emax death. No significant effect on fast-multiplying growth was found,
    # so fast growth carries no drug term.
    # =========================================================================
    lkkill_fast <- log(16.5); label("Second-order fast-multiplying state death rate FDk; estimated (L/mg/day)") # Table 1 FDk = 16.5 (RSE 333%)
    lsd_emax <- log(0.30); label("Maximum drug-induced slow-multiplying state kill rate SDEmax; estimated (1/day)") # Table 1 SDEmax = 0.30 (RSE 18.3%)
    lsd_ec50 <- log(24.9); label("Rifampicin Cc at half SDEmax; estimated (mg/L)") # Table 1 SDEC50 = 24.9 (RSE 36.5%)
    lnd_emax <- log(1.93); label("Maximum drug-induced non-multiplying state kill rate NDEmax; estimated (1/day)") # Table 1 NDEmax = 1.93 (RSE 10.8%)
    lnd_ec50 <- log(4.83); label("Rifampicin Cc at half NDEmax; estimated (mg/L)") # Table 1 NDEC50 = 4.83 (RSE 30.5%)

    # =========================================================================
    # IIV. Only Bmax carries between-subject variability (Ayoun Alsoud 2023
    # Table 1 'IIV Bmax 83.4%'); IIV on the exposure-response parameters was
    # evaluated but not supported by the data. The PK carries no IIV here
    # (individual-PK-parameter approach, see population notes).
    # =========================================================================
    etalbmax ~ 0.5281 # Table 1 IIV Bmax = 83.4% CV; omega^2 = log(1 + 0.834^2) = 0.5281

    # =========================================================================
    # Residual error on log(F+S). Ayoun Alsoud 2023 Table 1 reports two
    # additive-on-log-scale components: a main component (59.4% CV) and a
    # between-replicate component (19.1% CV) absorbing correlation between the
    # two sputum replicates. nlmixr2lib has no idiomatic encoding for the
    # L2-style nested residual, so the two are folded into a single additive
    # SD on the natural-log CFU scale, sqrt(0.594^2 + 0.191^2) = 0.624 (same
    # treatment as Svensson_2016_rifampicin.R). The plasma PK residual is
    # carried from Svensson 2018 for stochastic simulation of Cc.
    # =========================================================================
    addSd_log_cfu <- 0.624; label("Combined additive residual SD on natural-log(F+S)/mL CFU (unitless)") # Table 1 eps = 59.4% + eps_repl = 19.1%, combined sqrt(0.594^2 + 0.191^2)
    expSd <- 0.2356; label("Residual SD on the log scale, plasma rifampicin Cc (unitless)") # carried from Svensson 2018 SIGMA(1,1) = 0.2356^2 (additive on log concentration)
  })

  model({
    # --- 1. Individual PK parameters (fixed; FFM allometric scaling on a
    #        70 kg reference, exponents 0.75 on Vmax and 1.0 on central volume).
    vmax <- exp(lvmax) * (FFM / 70)^0.75
    km <- exp(lkm)
    vc <- exp(lvc) * (FFM / 70)
    ka <- exp(lka)
    mtt <- exp(lmtt)
    ntr <- exp(lntr)

    # --- 2. Saturable dose-dependent bioavailability (Svensson 2018), clamped
    #        at bio = 1 for DOSE <= 450 mg.
    dose_excess <- 0
    if (DOSE > 450) {
      dose_excess <- DOSE - 450
    }
    bio <- 1 + fdepot_dosemax * dose_excess / (fdepot_dose50 + dose_excess)

    # --- 3. Plasma concentration and autoinduction driver.
    Cc <- central / vc
    eff <- emax * Cc / (ec50 + Cc)

    # --- 4. PK ODE system (Svensson 2018). The rxode2 closed-form
    #        transit(nn, mtt, bio) returns the Erlang gamma-density input from
    #        the most recent dose; f(depot) <- 0 disables normal depot
    #        accumulation so transit() is the only depot input. The MTT is very
    #        short (0.513 h), so simulations must sample densely in the first
    #        hour after each dose to resolve the absorption pulse (see vignette).
    d/dt(depot) <- transit(ntr, mtt, bio) - ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) * enzyme
    d/dt(enzyme) <- kenz * (1 + eff) - kenz * enzyme
    central(0) <- 0.0001
    enzyme(0) <- 1
    f(depot) <- 0

    # --- 5. MTP individual parameters.
    kgrow <- exp(lkgrow)
    k_fast_slow_time_slope <- exp(lk_fast_slow_time_slope)
    k_fast_nonm <- exp(lk_fast_nonm)
    k_slow_fast <- exp(lk_slow_fast)
    k_slow_nonm <- exp(lk_slow_nonm)
    k_nonm_slow <- exp(lk_nonm_slow)
    bmax <- exp(lbmax + etalbmax)
    kkill_fast <- exp(lkkill_fast)
    sd_emax <- exp(lsd_emax)
    sd_ec50 <- exp(lsd_ec50)
    nd_emax <- exp(lnd_emax)
    nd_ec50 <- exp(lnd_ec50)

    # --- 6. Time-dependent fast-to-slow transfer kFS(t) = kFSlin * t. `t` is
    #        elapsed simulation time in days (time since infection). Ayoun
    #        Alsoud 2023 assumes infection at t = 0 and treatment start at
    #        t = 150 days, so user event tables should set the first dose at
    #        t = 150 day.
    k_fast_slow <- k_fast_slow_time_slope * t

    # --- 7. Rifampicin drug effects (Ayoun Alsoud 2023 Table 1). Linear
    #        (second-order) death on fast; Emax death on slow and
    #        non-multiplying. No effect on fast-multiplying growth.
    fd_drug <- kkill_fast * Cc
    sd_drug <- sd_emax * Cc / (sd_ec50 + Cc)
    nd_drug <- nd_emax * Cc / (nd_ec50 + Cc)

    # --- 8. MTP three-state ODE system (Clewe 2016 / Ayoun Alsoud 2023
    #        Eqs. 1-4). Gompertz growth of the fast sub-state saturates the
    #        total population at bmax. The 1e-6 floor avoids log(0).
    bact_total <- fast + slow + nonm + 1e-6
    d/dt(fast) <- kgrow * fast * log(bmax / bact_total) -
      k_fast_slow * fast - k_fast_nonm * fast + k_slow_fast * slow - fd_drug * fast
    d/dt(slow) <- k_fast_slow * fast - k_slow_fast * slow - k_slow_nonm * slow + k_nonm_slow * nonm - sd_drug * slow
    d/dt(nonm) <- k_fast_nonm * fast + k_slow_nonm * slow - k_nonm_slow * nonm - nd_drug * nonm
    fast(0) <- exp(lrbase_fast)
    slow(0) <- exp(lrbase)
    nonm(0) <- 0

    # --- 9. Observations.
    #     - Cc: plasma rifampicin concentration (mg/L), lognormal residual.
    #     - log_cfu: NATURAL log of the culturable (fast + slow) sub-states.
    #       Ayoun Alsoud 2023 Eq. 5 prints log10(F + S), but that reading sits
    #       ~3.3 log10 units below the paper's own Figure 2; the natural-log
    #       reading reproduces the Figure 2 median and 95% prediction interval
    #       across all six dose arms (see vignette Errata). The non-multiplying
    #       state is non-culturable and excluded, per Clewe 2016 / Svensson 2016.
    log_cfu <- log(fast + slow + 1e-6)
    Cc ~ lnorm(expSd)
    log_cfu ~ add(addSd_log_cfu)
  })
}
