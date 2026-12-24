Stott_2026_moxidectin_wombat <- function() {
  description <- paste(
    "Preclinical (bare-nosed wombat, Vombatus ursinus). Two-compartment",
    "population PK model for moxidectin after intravenous, subcutaneous (SC)",
    "and transdermal (TD) administration, with weight-normalised disposition",
    "and a dual parallel first-order absorption for each extravascular route:",
    "a bioavailable fraction F of each dose is split into a fast-absorbed",
    "fraction and a slowly absorbed remainder that drain into the central",
    "compartment at separate rates. Bioavailabilities and fast-absorbed",
    "fractions are logit-normal; the log-normal residual SD differs between",
    "the IV study phase and the SC/TD study phase. Fitted by Bayesian",
    "hierarchical modelling in Stan; values are posterior medians."
  )
  reference <- paste(
    "Stott EK, Skerratt LF, Whittem T, Leeming M, Pillay K, Doran GS,",
    "Gardner B, Lynch M, Klein M, Holz P, Chen T, Hufschmid J, Woodward AP.",
    "Pharmacokinetics of Moxidectin in Bare-Nosed Wombats (Vombatus ursinus)",
    "After Intravenous, Sub-Cutaneous and Transdermal Administration.",
    "J Vet Pharmacol Ther. 2026;49(2):533-547. doi:10.1111/jvp.70074.",
    "Parameter values from Table 1 (posterior medians); model structure from",
    "the Statistical Analysis section and the R/deSolve code of Data S5."
  )
  vignette <- "Stott_2026_moxidectin_wombat"

  # Every dose and every disposition parameter is per kg of body weight, as in
  # the source (Table 1 volumes in mL/kg, clearances in mL/min/kg; Data S5 doses
  # in ng/kg). Doses are given here in mg/kg, so central / vc is mg/mL and
  # model() multiplies by 1e6 to report ng/mL, the assay unit.
  units <- list(time = "min", dosing = "mg/kg", concentration = "ng/mL")

  # An SC administration is TWO records at the same time carrying the full
  # dose, one into `depot` (fast) and one into `depot2` (slow); f() splits it.
  # A TD administration is likewise two records into `depot3` and `depot4`.
  # An IV bolus is one record into `central`. Data S5 (dual_PK_mod) loads the
  # same split as initial conditions: y_init = c(dose * F1 * frac1,
  # dose * F1 * (1 - frac1), 0, 0).
  dosing <- c("central", "depot", "depot2", "depot3", "depot4")

  compartmentData <- list(
    depot = list(analyte = "moxidectin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "moxidectin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    depot3 = list(analyte = "moxidectin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    depot4 = list(analyte = "moxidectin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "moxidectin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "moxidectin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    ROUTE_IV = list(
      description = "Subject belongs to the intravenous study phase (Phase 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SC/TD study phase, Phase 2)",
      notes = paste(
        "Per-subject indicator of the study phase. The design had no",
        "crossover between phases: the Phase 1 wombats received only an IV",
        "bolus and the Phase 2 wombats received SC then TD moxidectin",
        "(Methods, Sampling). It selects only the log-normal residual SD,",
        "which was estimated separately by phase to accommodate the two",
        "analytical methods (Methods, Statistical Analysis; Table 1 rows",
        "'Residual error scale, SC/TD study' and 'IV study'). The route of",
        "each dose is carried by the dose record's compartment, not by this",
        "column. The reference category here is the pooled SC/TD phase, not",
        "SC alone."
      ),
      source_name = "STUDY (Data S4/S5: STUDY = 2 for the IV phase, 1 for SC/TD)"
    )
  )

  population <- list(
    species = "bare-nosed wombat (Vombatus ursinus)",
    n_subjects = 12L,
    n_studies = 2L,
    age_range = "sub-adults (hand-reared, in care) and adults (4-19 years, zoo-housed)",
    weight_range = "8-28.8 kg",
    sex_female_pct = 16.7,
    disease_state = "healthy (no sarcoptic mange), captive; inhalant isoflurane anaesthesia for dosing and sampling",
    dose_range = paste(
      "IV 0.25 mg/kg single bolus (Phase 1, n = 4 analysed);",
      "SC 0.15 or 0.25 mg/kg (Cydectin Injection 10 g/L) followed 28 days later",
      "by TD 5 mg/kg (sub-adults) or 10 mg/kg (adults) (Cydectin Pour-on 5 g/L)",
      "(Phase 2, n = 8)"
    ),
    regions = "Victoria and New South Wales, Australia",
    notes = paste(
      "13 wombats enrolled; one Phase 1 animal (W13) was excluded because its",
      "IV dose was judged to have been given extravascularly, leaving 4 IV",
      "subjects (3 male, 1 female; 8.8-18.7 kg) and 8 SC/TD subjects (7 male,",
      "1 female; 8-28.8 kg). Phase 1 samples: 13 over 21 days; Phase 2: 13",
      "over 56 days. 5/49 IV-phase observations were below the limit of",
      "quantification and were treated as left-censored. Two Phase 2",
      "observations judged contaminated were removed. Methods (Sampling),",
      "Results and Data S2."
    )
  )

  ini({
    # Disposition (per kg body weight). Table 1 prints 'mL h-1 kg-1' for the
    # clearances and 'h-1' for the rates, but the Abstract, Results half-lives,
    # Figure 5 axis labels and the Data S5 row names all give per-minute units.
    lcl <- log(1.48); label("Plasma clearance (mL/min/kg)") # Table 1, 'Plasma clearance' 50% = 1.48
    lq <- log(1.36); label("Intercompartmental clearance (mL/min/kg)") # Table 1, 'Intercompartmental clearance' 50% = 1.36
    lvc <- log(720); label("Central volume of distribution (mL/kg)") # Table 1, 'Central volume of distribution' 50% = 720
    lvp <- log(2163); label("Peripheral volume of distribution (mL/kg)") # Table 1, 'Peripheral volume of distribution' 50% = 2163

    # Subcutaneous dual absorption
    lka_fast_sc <- log(4.86e-3); label("SC fast absorption rate constant (1/min)") # Table 1, 'SC fast absorption rate' 50% = 4.86e-3 (t1/2 143 min, Results)
    lka_slow_sc <- log(1.83e-5); label("SC slow absorption rate constant (1/min)") # Table 1, 'SC slow absorption rate' 50% = 1.83e-5 (t1/2 631 h, Results)
    logitfdepot_sc <- qlogis(0.957); label("SC bioavailability, logit scale (unitless)") # Table 1, 'SC bioavailability' 50% = 95.7%
    logitfrel_sc <- qlogis(0.151); label("SC fast-absorbed fraction of the bioavailable dose, logit scale (unitless)") # Table 1, 'SC fast-absorbed fraction' 50% = 15.1%

    # Transdermal dual absorption
    lka_fast_td <- log(5.30e-4); label("TD fast absorption rate constant (1/min)") # Table 1, 'TD fast absorption rate' 50% = 5.30e-4 (t1/2 1306 min, Results)
    lka_slow_td <- log(4.16e-5); label("TD slow absorption rate constant (1/min)") # Table 1, 'TD slow absorption rate' 50% = 4.16e-5
    logitfdepot_td <- qlogis(0.0059); label("TD bioavailability, logit scale (unitless)") # Table 1, 'TD bioavailability' 50% = 0.59%
    logitfrel_td <- qlogis(0.459); label("TD fast-absorbed fraction of the bioavailable dose, logit scale (unitless)") # Table 1, 'TD fast-absorbed fraction' 50% = 45.9%

    # Between-subject variability: Table 1 gives SDs on the linear-predictor
    # (log or logit) scale; variances below are SD^2.
    etalcl ~ 0.1369 # Table 1 BSV 'Plasma clearance' 50% SD = 0.37
    etalq ~ 0.0625 # Table 1 BSV 'Intercompartmental clearance' 50% SD = 0.25
    etalvc ~ 0.0289 # Table 1 BSV 'Central volume of distribution' 50% SD = 0.17
    etalvp ~ 0.0729 # Table 1 BSV 'Peripheral volume of distribution' 50% SD = 0.27

    # Slow absorption rates were estimated as ka_slow = ka_fast * exp(-ka2_dif)
    # with independent normal random effects on log ka_fast and on ka2_dif
    # (Data S5: ka2_SC_mu = log(exp(ka1_SC_mu) * exp(-ka2_dif_SC_mu)); Table 1
    # rows 'SC/TD slow absorption rate' report ka2_dif_SC_sd / ka2_dif_TD_sd).
    # So eta(log ka_slow) = eta(log ka_fast) - eta(ka2_dif), giving
    # var(log ka_slow) = sd_fast^2 + sd_dif^2 and cov = sd_fast^2.
    etalka_fast_sc + etalka_slow_sc ~ c(0.0441, 0.0441, 0.0925) # Table 1 BSV SC fast 0.21, SC slow (difference) 0.22: c(0.21^2, 0.21^2, 0.21^2 + 0.22^2)
    etalka_fast_td + etalka_slow_td ~ c(0.5184, 0.5184, 0.6628) # Table 1 BSV TD fast 0.72, TD slow (difference) 0.38: c(0.72^2, 0.72^2, 0.72^2 + 0.38^2)

    etalogitfdepot_sc ~ 0.1024 # Table 1 BSV 'SC bioavailability' 50% SD = 0.32 (logit scale)
    etalogitfdepot_td ~ 0.0529 # Table 1 BSV 'TD bioavailability' 50% SD = 0.23 (logit scale)
    etalogitfrel_sc ~ 0.5625 # Table 1 BSV 'SC fast-absorbed fraction' 50% SD = 0.75 (logit scale)
    etalogitfrel_td ~ 0.1296 # Table 1 BSV 'TD fast-absorbed fraction' 50% SD = 0.36 (logit scale)

    # Log-normal residual error, scale estimated separately by study phase
    expSd_Cc_phase1 <- 0.46; label("Log-normal residual SD, IV study phase (Phase 1) (unitless)") # Table 1, 'Residual error scale, IV study' 50% = 0.46
    expSd_Cc_phase2 <- 0.57; label("Log-normal residual SD, SC/TD study phase (Phase 2) (unitless)") # Table 1, 'Residual error scale, SC/TD study' 50% = 0.57
  })
  model({
    # Individual disposition parameters (per kg)
    cl <- exp(lcl + etalcl)
    q <- exp(lq + etalq)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)

    # Individual absorption rate constants
    ka_fast_sc <- exp(lka_fast_sc + etalka_fast_sc)
    ka_slow_sc <- exp(lka_slow_sc + etalka_slow_sc)
    ka_fast_td <- exp(lka_fast_td + etalka_fast_td)
    ka_slow_td <- exp(lka_slow_td + etalka_slow_td)

    # Logit-normal bioavailabilities and fast-absorbed fractions
    logitfdepot_sc_ind <- logitfdepot_sc + etalogitfdepot_sc
    logitfdepot_td_ind <- logitfdepot_td + etalogitfdepot_td
    logitfrel_sc_ind <- logitfrel_sc + etalogitfrel_sc
    logitfrel_td_ind <- logitfrel_td + etalogitfrel_td
    fdepot_sc <- expit(logitfdepot_sc_ind)
    fdepot_td <- expit(logitfdepot_td_ind)
    frel_sc <- expit(logitfrel_sc_ind)
    frel_td <- expit(logitfrel_td_ind)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Data S5 interdose_dual: two parallel first-order depots feeding a
    # two-compartment disposition model.
    d/dt(depot) <- -ka_fast_sc * depot
    d/dt(depot2) <- -ka_slow_sc * depot2
    d/dt(depot3) <- -ka_fast_td * depot3
    d/dt(depot4) <- -ka_slow_td * depot4
    d/dt(central) <- ka_fast_sc * depot + ka_slow_sc * depot2 +
      ka_fast_td * depot3 + ka_slow_td * depot4 -
      kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot_sc * frel_sc
    f(depot2) <- fdepot_sc * (1 - frel_sc)
    f(depot3) <- fdepot_td * frel_td
    f(depot4) <- fdepot_td * (1 - frel_td)

    # mg/kg divided by mL/kg is mg/mL; 1e6 converts to ng/mL
    Cc <- 1e6 * central / vc

    expSd <- expSd_Cc_phase1 * ROUTE_IV + expSd_Cc_phase2 * (1 - ROUTE_IV)
    Cc ~ lnorm(expSd)
  })
}
