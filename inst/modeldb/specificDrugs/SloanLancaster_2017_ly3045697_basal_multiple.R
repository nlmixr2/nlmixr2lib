SloanLancaster_2017_ly3045697_basal_multiple <- function() {
  description <- paste0(
    "Direct-effect (hyperbolic Imax / Emax) concentration-response model for ",
    "basal plasma aldosterone concentration (PAC) and basal serum potassium ",
    "after MULTIPLE (8 days once-daily) oral dosing of LY3045697 (a selective ",
    "aldosterone synthase / CYP11B2 inhibitor), from study ASEB in healthy ",
    "volunteers. The two endpoints were fitted jointly and share the time-matched ",
    "LY3045697 plasma concentration as the driver (covariate CP_LY3045697_NGML). ",
    "PAC falls hyperbolically with concentration, ",
    "pac = (rbase_pac + Delta_SPN_pac) * (1 - Imax * C/(C + IC50)); serum ",
    "potassium rises hyperbolically by an ADDITIVE amount, ",
    "potassium = (rbase_potassium + Delta_SPN_potassium) + Emax * C/(C + EC50). ",
    "Study ASEB included a 25 mg/day spironolactone active-comparator arm; its ",
    "estimated additive shift on each placebo baseline (Delta_SPN) is switched on ",
    "by the TRT_SPIRONOLACTONE indicator and is zero for placebo and LY3045697. ",
    "There is no PK component and no dosing: exposure enters only through ",
    "CP_LY3045697_NGML (0 for placebo and spironolactone). Parameters are the ",
    "Sloan-Lancaster 2017 Table 2 'Basal / Multiple dose' column. Compared with ",
    "the single-dose fit the PAC potency drops sharply (IC50 0.60 -> 28 ng/mL) ",
    "while the potassium effect grows (Emax 0.12 -> 0.70 mmol/L). IIV on the ",
    "placebo responses existed in the fit but its variance was not reported, so ",
    "the model is deterministic (typical-value) with residual SD fixed at 0. One ",
    "of three concentration-response siblings from this paper (_basal_single, ",
    "_basal_multiple, _stimulated); the upstream PK model is ",
    "SloanLancaster_2017_ly3045697."
  )
  reference <- paste(
    "Sloan-Lancaster J, Raddad E, Deeg MA, Eli C, Flynt A, Tang WHW, Lan K,",
    "Wiese H, Miller JW, Mather O, Ruotolo G, Mitchell M, Rehmel J, Krishnan V,",
    "Rodriguez A, Konrad RJ.",
    "LY3045697: Results from two randomized clinical trials of a novel inhibitor",
    "of aldosterone synthase.",
    "J Renin Angiotensin Aldosterone Syst. 2017;18(3):1470320317717883.",
    "doi:10.1177/1470320317717883. PMCID: PMC5843917.",
    "Model equations: Supplementary Material, 'Concentration Response Modeling",
    "Methods'. Parameter estimates: Table 2, 'Basal / Multiple dose' column.",
    sep = " "
  )
  vignette <- "SloanLancaster_2017_ly3045697"

  units <- list(
    time = "h",
    dosing = "none (LY3045697 exposure supplied as the CP_LY3045697_NGML covariate)",
    concentration = "PAC in pg/mL (output pac); serum potassium in mmol/L (output potassium)"
  )

  depends <- c("CP_LY3045697_NGML", "TRT_SPIRONOLACTONE")

  covariateData <- list(
    CP_LY3045697_NGML = list(
      description = "Time-matched LY3045697 plasma concentration driving the direct-effect PAC and serum-potassium responses after multiple dosing",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Sloan-Lancaster 2017 Supplementary Material 'Concentration Response ",
        "Modeling Methods': the hyperbolic Imax / Emax models use the LY3045697 ",
        "plasma concentration temporally associated with the PD observation. ",
        "Because no concentration was drawn on Day 7 of study ASEB when basal PAC ",
        "was measured, the Day 8 time-matched concentration was used, assuming ",
        "steady state (short ~10 h half-life). Set to 0 for placebo and ",
        "spironolactone records so both drug terms vanish. Values below the ",
        "0.05 ng/mL quantitation limit were set to 0.01 ng/mL in the source ",
        "analysis."
      ),
      source_name = "C_ij (Sloan-Lancaster 2017 Supplementary Material, concentration-response equations)"
    ),
    TRT_SPIRONOLACTONE = list(
      description = "Spironolactone active-comparator-arm indicator: 1 = spironolactone arm (25 mg/day), 0 = placebo or LY3045697",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo or LY3045697)",
      notes = paste0(
        "Switches on the estimated additive spironolactone shift Delta_SPN on each ",
        "placebo baseline (Sloan-Lancaster 2017 Supplementary Material: 'Delta_SPN ",
        "is set to zero when treatment is placebo or LY3045697'). A spironolactone ",
        "record also carries CP_LY3045697_NGML = 0. Table 2 heads the comparator ",
        "'Spironolactone (50 mg)' whereas the Methods and Supplementary Material ",
        "give 25 mg/day; the indicator is dose-agnostic."
      ),
      source_name = "Delta_SPN indicator (Sloan-Lancaster 2017 Supplementary Material, concentration-response equations)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "18-65 years",
    sex_female_pct = 25,
    disease_state = "healthy volunteers",
    dose_range = "0.1-100 mg once daily for 8 days (fed state), study ASEB; 25 mg/day spironolactone comparator",
    regions = "conducted by PRA Health Sciences",
    notes = paste(
      "Study ASEB (multiple ascending dose) enrolled 24 subjects (18 men, 6 women",
      "of non-child-bearing potential) randomised within each period 4:1:1 to",
      "LY3045697:placebo:spironolactone under a double-dummy design. Subjects",
      "consumed a controlled metabolic diet (Na+ 125 mEq/day, K+ 125 mEq/day).",
      "Basal (unstimulated) PAC was measured after 7 days of dosing; 5% of basal",
      "PAC values were below the 10 pg/mL quantitation limit after multiple dosing.",
      "Aldosterone and potassium endpoints were fitted jointly (bivariate) in",
      "S-PLUS 6.2 (nlme)."
    )
  )

  ini({
    # =================================================================
    # Sloan-Lancaster 2017 Table 2, 'Basal / Multiple dose' column.
    # PAC: hyperbolic Imax (fractional reduction) model.
    # Serum K+: hyperbolic Emax (additive, mmol/L above placebo) model.
    # Both baselines carry an additive spironolactone shift (Delta_SPN)
    # switched on by TRT_SPIRONOLACTONE. The CV% in Table 2 is the
    # uncertainty (RSE) of each estimate, not inter-individual variability.
    # =================================================================
    lrbase_pac <- log(98)
    label("Basal plasma aldosterone concentration under placebo (pg/mL)") # Table 2 Basal/Multiple dose, PAC placebo response = 98 (8.3%)

    limax_pac <- log(0.94)
    label("Maximum fractional reduction in PAC by LY3045697 Imax (fraction)") # Table 2 Basal/Multiple dose, PAC maximum effect = 0.94 (1.4%)

    lec50_pac <- log(28)
    label("LY3045697 concentration at half the maximal PAC inhibition IC50 (ng/mL)") # Table 2 Basal/Multiple dose, PAC C50 = 28 ng/mL (20%)

    cov_trt_spironolactone_rbase_pac <- 49
    label("Additive shift in basal PAC for the spironolactone comparator arm (pg/mL)") # Table 2 Basal/Multiple dose, PAC spironolactone (50 mg) effect = 49 (19%)

    lrbase_potassium <- log(4.3)
    label("Basal serum potassium under placebo (mmol/L)") # Table 2 Basal/Multiple dose, K+ placebo response = 4.3 (1.2%)

    lemax_potassium <- log(0.70)
    label("Maximum additive rise in serum potassium by LY3045697 Emax (mmol/L)") # Table 2 Basal/Multiple dose, K+ maximum effect = 0.70 mM (14%)

    lec50_potassium <- log(4.3)
    label("LY3045697 concentration at half the maximal potassium rise EC50 (ng/mL)") # Table 2 Basal/Multiple dose, K+ C50 = 4.3 ng/mL (46%)

    cov_trt_spironolactone_rbase_potassium <- 0.02
    label("Additive shift in basal serum potassium for the spironolactone comparator arm (mmol/L)") # Table 2 Basal/Multiple dose, K+ spironolactone (50 mg) effect = 0.02 mM (232%)

    # -----------------------------------------------------------------
    # Residual error. IIV on the placebo responses (eta_Ai, eta_Pi) was
    # part of the fitted structure but the source reports no variance for
    # it and no PD residual SD, so both are held at 0 for deterministic
    # typical-value simulation.
    # -----------------------------------------------------------------
    addSd_pac <- fixed(0)
    label("Additive residual SD on PAC; not reported (pg/mL)") # Sloan-Lancaster 2017: PD residual error magnitude not reported

    addSd_potassium <- fixed(0)
    label("Additive residual SD on serum potassium; not reported (mmol/L)") # Sloan-Lancaster 2017: PD residual error magnitude not reported
  })

  model({
    rbase_pac <- exp(lrbase_pac)
    imax_pac <- exp(limax_pac)
    ec50_pac <- exp(lec50_pac)
    rbase_potassium <- exp(lrbase_potassium)
    emax_potassium <- exp(lemax_potassium)
    ec50_potassium <- exp(lec50_potassium)

    cp <- CP_LY3045697_NGML

    # Placebo baselines plus the additive spironolactone shift (zero for
    # placebo and LY3045697 arms, where TRT_SPIRONOLACTONE = 0).
    base_pac <- rbase_pac + cov_trt_spironolactone_rbase_pac * TRT_SPIRONOLACTONE
    base_potassium <- rbase_potassium + cov_trt_spironolactone_rbase_potassium * TRT_SPIRONOLACTONE

    # Direct-effect hyperbolic models (Supplementary Material equations).
    # PAC: fractional inhibition; serum K+: additive stimulation.
    pac <- base_pac * (1 - imax_pac * cp / (cp + ec50_pac))
    potassium <- base_potassium + emax_potassium * cp / (cp + ec50_potassium)

    # No ODE states: observation records must be tagged with dvid rather
    # than cmt.
    pac ~ add(addSd_pac)
    potassium ~ add(addSd_potassium)
  })
}
