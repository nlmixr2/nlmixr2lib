SloanLancaster_2017_ly3045697_basal_single <- function() {
  description <- paste0(
    "Direct-effect (hyperbolic Imax / Emax) concentration-response model for ",
    "basal plasma aldosterone concentration (PAC) and basal serum potassium ",
    "after a SINGLE oral dose of LY3045697 (a selective aldosterone synthase / ",
    "CYP11B2 inhibitor), from study ASEA in healthy volunteers. The two ",
    "endpoints were fitted jointly and share the time-matched LY3045697 plasma ",
    "concentration as the driver, supplied as the covariate CP_LY3045697_NGML. ",
    "PAC falls hyperbolically with concentration, ",
    "pac = rbase_pac * (1 - Imax * C/(C + IC50)); serum potassium rises ",
    "hyperbolically by an ADDITIVE amount (mmol/L above placebo), ",
    "potassium = rbase_potassium + Emax * C/(C + EC50). There is no PK ",
    "component and no dosing: exposure enters only through CP_LY3045697_NGML ",
    "(0 for placebo). Study ASEA had no spironolactone comparator arm, so this ",
    "model carries no spironolactone term. Parameters are the Sloan-Lancaster ",
    "2017 Table 2 'Basal / Single dose' column. Inter-individual variability on ",
    "the placebo responses existed in the fit but its variance was not reported, ",
    "so the model is deterministic (typical-value) with residual SD fixed at 0. ",
    "One of three concentration-response siblings from this paper ",
    "(_basal_single, _basal_multiple, _stimulated); the upstream PK model is ",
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
    "Methods'. Parameter estimates: Table 2, 'Basal / Single dose' column.",
    sep = " "
  )
  vignette <- "SloanLancaster_2017_ly3045697"

  units <- list(
    time = "h",
    dosing = "none (LY3045697 exposure supplied as the CP_LY3045697_NGML covariate)",
    concentration = "PAC in pg/mL (output pac); serum potassium in mmol/L (output potassium)"
  )

  depends <- c("CP_LY3045697_NGML")

  covariateData <- list(
    CP_LY3045697_NGML = list(
      description = "Time-matched LY3045697 plasma concentration driving the direct-effect PAC and serum-potassium responses after a single dose",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Sloan-Lancaster 2017 Supplementary Material 'Concentration Response ",
        "Modeling Methods': the hyperbolic Imax / Emax models use the LY3045697 ",
        "plasma concentration temporally associated with the PD observation. In ",
        "study ASEA, single-dose peak concentrations ranged from about 0.32 ng/mL ",
        "at 0.1 mg to 951 ng/mL at 300 mg (Table 1). Set to 0 for placebo records ",
        "so both drug terms vanish and the predictions reduce to the placebo ",
        "baselines. Values below the 0.05 ng/mL quantitation limit were set to ",
        "0.01 ng/mL in the source analysis."
      ),
      source_name = "C_ij (Sloan-Lancaster 2017 Supplementary Material, concentration-response equations)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    age_range = "18-65 years",
    sex_female_pct = 26,
    disease_state = "healthy volunteers",
    dose_range = "0.1-300 mg single oral dose (fed state), study ASEA",
    regions = "conducted by PRA Health Sciences",
    notes = paste(
      "Study ASEA (first-in-human single ascending dose) enrolled 27 subjects",
      "(20 men, 7 women of non-child-bearing potential). Basal (unstimulated)",
      "PAC was measured pre-dose and at 4, 12 and 24 h post dose. A large",
      "fraction of basal PAC values at high doses were below the 10 pg/mL",
      "quantitation limit (25% after single dosing) and imputed at half the",
      "quantitation limit. Aldosterone and potassium endpoints were fitted",
      "jointly (bivariate) in S-PLUS 6.2 (nlme)."
    )
  )

  ini({
    # =================================================================
    # Sloan-Lancaster 2017 Table 2, 'Basal / Single dose' column.
    # PAC: hyperbolic Imax (fractional reduction) model.
    # Serum K+: hyperbolic Emax (additive, mmol/L above placebo) model.
    # The CV% in Table 2 is the uncertainty (RSE) of each estimate, not
    # inter-individual variability.
    # =================================================================
    lrbase_pac <- log(52)
    label("Basal plasma aldosterone concentration under placebo (pg/mL)") # Table 2 Basal/Single dose, PAC placebo response = 52 (5.9%)

    limax_pac <- log(0.90)
    label("Maximum fractional reduction in PAC by LY3045697 Imax (fraction)") # Table 2 Basal/Single dose, PAC maximum effect = 0.90 (0.8%)

    lec50_pac <- log(0.60)
    label("LY3045697 concentration at half the maximal PAC inhibition IC50 (ng/mL)") # Table 2 Basal/Single dose, PAC C50 = 0.60 ng/mL (18%)

    lrbase_potassium <- log(4.5)
    label("Basal serum potassium under placebo (mmol/L)") # Table 2 Basal/Single dose, K+ placebo response = 4.5 (0.8%)

    lemax_potassium <- log(0.12)
    label("Maximum additive rise in serum potassium by LY3045697 Emax (mmol/L)") # Table 2 Basal/Single dose, K+ maximum effect = 0.12 mM (47%)

    lec50_potassium <- log(1.3)
    label("LY3045697 concentration at half the maximal potassium rise EC50 (ng/mL)") # Table 2 Basal/Single dose, K+ C50 = 1.3 ng/mL (180%, poorly estimated due to low maximum response)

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

    # Direct-effect hyperbolic models (Supplementary Material equations).
    # PAC: fractional inhibition; serum K+: additive stimulation.
    pac <- rbase_pac * (1 - imax_pac * cp / (cp + ec50_pac))
    potassium <- rbase_potassium + emax_potassium * cp / (cp + ec50_potassium)

    # No ODE states: observation records must be tagged with dvid rather
    # than cmt.
    pac ~ add(addSd_pac)
    potassium ~ add(addSd_potassium)
  })
}
