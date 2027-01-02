Park_2026_DMD_TMW_FFVL <- function() {
  description <- "Natural-history multivariate disease-progression model of the 10-m walk/run velocity (TMW velocity) and the vastus lateralis fat fraction (FF-VL, MR spectroscopy) versus age in ambulatory boys with Duchenne muscular dystrophy (DMD) from the ImagingNMD study (Park 2026, TMW-VL model). The TFT velocity follows a Chapman-Richards growth term multiplied by a sigmoid Imax function of age (maximum fractional decrease fixed to 1); the fat fraction rises along a sigmoid Emax function of age; the two endpoints are fitted jointly and linked through correlated random effects. Baseline values of both endpoints enter as power covariates whose exponents and centring medians differ between boys younger and older than 7 years at baseline. No drug input; the model time is the subject's age in years."
  reference <- paste(
    "Park M, Yoon DY, Willcocks RJ, Triplett WT, Daniels MJ, Belfiore-Oshan R,",
    "Walter GA, Rooney WD, Vandenborne K, Kim S. (2026). Informing Ambulatory",
    "Duchenne Muscular Dystrophy Study Design Using Models Bridging Timed",
    "Function Tests and Fat Fraction Imaging Biomarkers. CPT Pharmacometrics",
    "Syst Pharmacol 15(12):e70378. doi:10.1002/psp4.70378.",
    "Parameter estimates: Table 2 ('TMW-VL' column); structure: Equations 1-2;",
    "covariate model: Supplement S1 Equation S1.4; transforms and two of the five",
    "covariate centring pairs: Supplement S2 (Monolix code).",
    sep = " "
  )
  vignette <- "Park_2026_DMD_TFT_FF"
  units <- list(
    time = "year (the subject's age; the model time IS age, not time since a dose)",
    dosing = "n/a (natural-history model, no drug input)",
    concentration = "m/s (walk_run_vel) and fraction 0-1 (ff_vl)"
  )

  covariateData <- list(
    WALK_RUN_VEL_BL = list(
      description = "Subject's own baseline 10-m walk/run velocity",
      units = "m/s",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured at the (derived) baseline visit, the first visit with complete data on all modelled endpoints (Methods 'Data Formatting Criteria'). The timed test is converted to a velocity (m/s). Enters as power terms with an exponent and centring median per baseline-age group: (WALK_RUN_VEL_BL / 1.818)^beta for boys younger than 7 years at baseline and (WALK_RUN_VEL_BL / 1.724)^beta for older boys. Centring values: Supplement S2 Monolix code: 'logtBSTMWYOUNG = log(BSTMWYOUNG/1.818)', 'logtBSTMWOLD = log(BSTMWOLD/1.724)'. Effects: rmax_walk_run_vel old 0.85; rmax_walk_run_vel young 0.9.",
      source_name = "BSTMW, split into BSTMWYOUNG / BSTMWOLD"
    ),
    FF_VL_BL = list(
      description = "Subject's own baseline vastus lateralis fat fraction (MR spectroscopy)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Same baseline visit as WALK_RUN_VEL_BL. Fraction 0-1. Enters as power terms with group-specific centring: (FF_VL_BL / 0.04)^beta young, (FF_VL_BL / 0.17)^beta old. Centring values: not printed; recovered by the maintainers from Figure 4C (CFS-VL young curves at the printed FF-VL Q1/Q3 of 0.03/0.12 give 0.037-0.039, rounded to 0.04) and Figure 4E (STS-VL old curve at FF-VL 0.1 gives 0.171, rounded to 0.17); both equal the medians Kim 2023 printed for the same muscle. Effects: hill_ff_vl old -0.25; e0_ff_vl young 0.93.",
      source_name = "BSVL, split into BSVLYOUNG / BSVLOLD"
    ),
    AGE_BASE = list(
      description = "Age at the subject's (derived) baseline visit, time-fixed",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only to assign the baseline-age group that selects the exponent and centring value of each baseline-score effect: young if AGE_BASE < 7 years, old otherwise (Methods 'Model Development': cutoff of 7 years; Figure 4 legend '< 7 yrs' / '>= 7 yrs'). The model time is the subject's current age.",
      source_name = "BAGE (BAGECAT for the group)"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_STEROID = list(
      description = "Steroid use (1 = steroid user, 0 = non-user)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Evaluated as a categorical covariate in every model (Methods 'Model Development') but not retained in the TMW-VL model: Table 2 prints no steroid effect in the 'TMW-VL' column.",
      source_name = "STERUSE"
    )
  )

  paper_specific_parameters <- c(
    "cov_ff_vl_bl_old_hill_ff_vl",
    "cov_ff_vl_bl_young_e0_ff_vl",
    "cov_walk_run_vel_bl_old_rmax_walk_run_vel",
    "cov_walk_run_vel_bl_young_rmax_walk_run_vel",
    "lk_growth_walk_run_vel"
  )

  population <- list(
    species = "human",
    n_subjects = 128L,
    n_studies = 1L,
    n_observations = "Training set: 608-614 observations per TFT velocity and 586/609 for FF-VL/FF-SOL (Table 1); TFT values missing because a boy could no longer perform the test were censored (M4).",
    age_range = "5-20 years at assessment; baseline 5.10-17.80 years (mean 8.52)",
    sex_female_pct = 0,
    disease_state = "Duchenne muscular dystrophy, ambulatory at the derived baseline visit (completed the 10-m walk/run within 45 s without assistance); exon 3-7 deletions (likely Becker) and unknown steroid use excluded.",
    dose_range = "Not applicable -- natural-history model, no drug.",
    regions = "United States (ImagingNMD, NCT01484678: University of Florida, Oregon Health & Science University, Children's Hospital of Philadelphia)",
    notes = "Steroid use: 110 users (85.9%) and 18 non-users in the training set (Table 1). External validation (not used for estimation) on 87 boys aged 4-20 years from the tadalafil (NCT01865084, placebo arm), ezutromid (NCT02858362) and edasalonexent (NCT02439216) trials. Fitted in Monolix 2023R1 (SAEM)."
  )

  ini({
    # Final TMW-VL multivariate model, Park 2026 Table 2 ('TMW-VL' column).
    # Supplement S2 <PARAMETER> values are initial values of a run and are
    # not used; it supplies the parameter transforms and the FIXED DPmax,TFT.

    # TMW velocity: Chapman-Richards growth x sigmoid Imax of age (Equation 1)
    lrmax_walk_run_vel <- log(1.71); label("Maximum attainable TMW velocity, Gmax,TFT (m/s)") # Table 2 'TMW-VL' column, row 'Gmax,TFT_pop' = 1.71 (RSE 1.73%)
    lk_growth_walk_run_vel <- log(1.03); label("Chapman-Richards growth rate constant of TMW velocity, g (1/year)") # Table 2 'TMW-VL' column, row 'g_pop' = 1.03 (RSE 30.1%)
    limax_walk_run_vel <- fixed(log(1)); label("Maximum fractional decrease in TMW velocity, DPmax,TFT (unitless)") # Table 2 'TMW-VL' column, row 'DPmax,TFT_pop' = 1 (Fixed); Supplement S2 'Imax_pop = {value=1, method=FIXED}'
    lt50max_walk_run_vel <- log(12.97); label("Age at half of the maximum TMW velocity decrease, DPT50,TFT (year)") # Table 2 'TMW-VL' column, row 'DPT50,TFT_pop' = 12.97 (RSE 2.40%)
    lhill_walk_run_vel <- log(29.43); label("Hill coefficient of the TMW velocity decline, gammaTFT (unitless)") # Table 2 'TMW-VL' column, row 'gammaTFT_pop' = 29.43 (RSE 16.5%)

    # FF-VL: sigmoid Emax of age (Equation 2)
    le0_ff_vl <- log(0.036); label("FF-VL extrapolated to age 0, S0FF (fraction)") # Table 2 'TMW-VL' column, row 'S0FF_pop' = 0.036 (RSE 5.42%)
    lemax_ff_vl <- log(0.64); label("Maximum increase in FF-VL, DPmax,FF (fraction)") # Table 2 'TMW-VL' column, row 'DPmax,FF_pop' = 0.64 (RSE 3.73%)
    lt50max_ff_vl <- log(11.04); label("Age at half of the maximum FF-VL increase, DPT50,FF (year)") # Table 2 'TMW-VL' column, row 'DPT50,FF_pop' = 11.04 (RSE 1.93%)
    lhill_ff_vl <- log(7.26); label("Hill coefficient of the FF-VL rise, gammaFF (unitless)") # Table 2 'TMW-VL' column, row 'gammaFF_pop' = 7.26 (RSE 4.82%)

    # Covariate effects (Supplement S1 Equation S1.4): power terms of the
    # baseline scores centred on the age-group medians, exp(beta) for steroid use.
    cov_walk_run_vel_bl_old_rmax_walk_run_vel <- 0.85; label("Power exponent of baseline TMW velocity (old group) on Gmax,TFT (unitless)") # Table 2 'TMW-VL' column, row 'beta_Gmax,TFT_logtBSTFTOLD' = 0.85 (RSE 6.26%)
    cov_walk_run_vel_bl_young_rmax_walk_run_vel <- 0.9; label("Power exponent of baseline TMW velocity (young group) on Gmax,TFT (unitless)") # Table 2 'TMW-VL' column, row 'beta_Gmax,TFT_logtBSTFTYOUNG' = 0.9 (RSE 10.9%)
    cov_ff_vl_bl_old_hill_ff_vl <- -0.25; label("Power exponent of baseline FF-VL (old group) on gammaFF (unitless)") # Table 2 'TMW-VL' column, row 'beta_gammaFF_logtBSFFOLD' = -0.25 (RSE 22.0%)
    cov_ff_vl_bl_young_e0_ff_vl <- 0.93; label("Power exponent of baseline FF-VL (young group) on S0FF (unitless)") # Table 2 'TMW-VL' column, row 'beta_S0FF_logtBSFFYOUNG' = 0.93 (RSE 7.32%)

    # Between-subject variability: Table 2 prints omega as the SD of the
    # log-normal random effect; variances are omega^2. Correlated etas are one block.
    etalt50max_walk_run_vel ~ 0.2^2 # Table 2 'TMW-VL' column, row 'omega_DPT50,TFT' = 0.2 (RSE 8.60%)
    etalemax_ff_vl ~ 0.24^2 # Table 2 'TMW-VL' column, row 'omega_DPmax,FF' = 0.24 (RSE 11.9%)
    etalhill_ff_vl ~ 0.32^2 # Table 2 'TMW-VL' column, row 'omega_gammaFF' = 0.32 (RSE 12.0%)
    etale0_ff_vl ~ 0.25^2 # Table 2 'TMW-VL' column, row 'omega_S0FF' = 0.25 (RSE 23.2%)
    etalhill_walk_run_vel + etalrmax_walk_run_vel + etalt50max_ff_vl ~ c(
      1.31^2,
      -0.82 * 0.11 * 1.31, 0.11^2,
      -0.18 * 0.17 * 1.31, 0.4 * 0.17 * 0.11, 0.17^2
    )
    # Block: 'omega_gammaTFT' = 1.31 (RSE 9.00%); 'omega_Gmax,TFT' = 0.11 (RSE 17.6%); 'omega_DPT50,FF' = 0.17 (RSE 8.76%)
    # correlations 'corr_gammaTFT_Gmax,TFT' = -0.82 (RSE 14.0%); 'corr_gammaTFT_DPT50,FF' = -0.18 (RSE 88.7%); 'corr_Gmax,TFT_DPT50,FF' = 0.4 (RSE 33.6%) (Table 2 'TMW-VL' column)

    # Residual error: proportional for the TFT velocity, Monolix combined1 for
    # the fat fraction (Table 2 note; Supplement S2 'errorModel=proportional(b1)',
    # 'combined1(a11, b11)').
    propSd_walk_run_vel <- 0.15; label("Proportional residual SD, TMW velocity (fraction)") # Table 2 'TMW-VL' column, row 'b1' = 0.15 (RSE 4.10%)
    addSd_ff_vl <- 0.0066; label("Additive residual SD, FF-VL (fraction)") # Table 2 'TMW-VL' column, row 'a11' = 0.0066 (RSE 22.8%)
    propSd_ff_vl <- 0.12; label("Proportional residual SD, FF-VL (fraction)") # Table 2 'TMW-VL' column, row 'b11' = 0.12 (RSE 8.23%)
  })
  model({
    # The model time is the subject's age in years (Monolix regressor TIME).
    age <- t

    # Baseline-age group: young below 7 years at baseline (Figure 4 legend
    # 'Young in their baseline (< 7 yrs)', 'Old at baseline (>= 7 yrs)'). The
    # power term of the other group is 1.
    young <- 0
    if (AGE_BASE < 7) {
      young <- 1
    }
    old <- 1 - young

    rmax_walk_run_vel <- exp(lrmax_walk_run_vel + etalrmax_walk_run_vel) *
      (WALK_RUN_VEL_BL / 1.724)^(cov_walk_run_vel_bl_old_rmax_walk_run_vel * old) *
      (WALK_RUN_VEL_BL / 1.818)^(cov_walk_run_vel_bl_young_rmax_walk_run_vel * young)
    k_growth_walk_run_vel <- exp(lk_growth_walk_run_vel)
    imax_walk_run_vel <- exp(limax_walk_run_vel)
    t50max_walk_run_vel <- exp(lt50max_walk_run_vel + etalt50max_walk_run_vel)
    hill_walk_run_vel <- exp(lhill_walk_run_vel + etalhill_walk_run_vel)
    e0_ff_vl <- exp(le0_ff_vl + etale0_ff_vl) *
      (FF_VL_BL / 0.04)^(cov_ff_vl_bl_young_e0_ff_vl * young)
    emax_ff_vl <- exp(lemax_ff_vl + etalemax_ff_vl)
    t50max_ff_vl <- exp(lt50max_ff_vl + etalt50max_ff_vl)
    hill_ff_vl <- exp(lhill_ff_vl + etalhill_ff_vl) *
      (FF_VL_BL / 0.17)^(cov_ff_vl_bl_old_hill_ff_vl * old)

    # Park 2026 Equation 1: Gmax * (1 - exp(-g * Age)) * (1 - DPmax * Age^gamma /
    # (DPT50^gamma + Age^gamma)). The age fraction is written 1 / (1 + (DPT50 /
    # Age)^gamma): with Hill coefficients near 20-30 the textbook form overflows
    # to Inf / Inf at old ages, while this form tends cleanly to 0 and 1.
    frac_walk_run_vel <- 1 / (1 + (t50max_walk_run_vel / age)^hill_walk_run_vel)
    walk_run_vel <- rmax_walk_run_vel * (1 - exp(-k_growth_walk_run_vel * age)) * (1 - imax_walk_run_vel * frac_walk_run_vel)

    # Park 2026 Equation 2: S0FF + DPmax * Age^gamma / (DPT50^gamma + Age^gamma).
    frac_ff_vl <- 1 / (1 + (t50max_ff_vl / age)^hill_ff_vl)
    ff_vl <- e0_ff_vl + emax_ff_vl * frac_ff_vl

    walk_run_vel ~ prop(propSd_walk_run_vel)
    ff_vl ~ add(addSd_ff_vl) + prop(propSd_ff_vl) + combined1()
  })
}
