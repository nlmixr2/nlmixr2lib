Park_2026_DMD_TMW_FFSOL <- function() {
  description <- "Natural-history multivariate disease-progression model of the 10-m walk/run velocity (TMW velocity) and the soleus fat fraction (FF-SOL, MR spectroscopy) versus age in ambulatory boys with Duchenne muscular dystrophy (DMD) from the ImagingNMD study (Park 2026, TMW-SOL model). The TFT velocity follows a Chapman-Richards growth term multiplied by a sigmoid Imax function of age (maximum fractional decrease fixed to 1); the fat fraction rises along a sigmoid Emax function of age; the two endpoints are fitted jointly and linked through correlated random effects. Baseline values of both endpoints enter as power covariates whose exponents and centring medians differ between boys younger and older than 7 years at baseline, and steroid use delays the ages at half-maximal change. No drug input; the model time is the subject's age in years."
  reference <- paste(
    "Park M, Yoon DY, Willcocks RJ, Triplett WT, Daniels MJ, Belfiore-Oshan R,",
    "Walter GA, Rooney WD, Vandenborne K, Kim S. (2026). Informing Ambulatory",
    "Duchenne Muscular Dystrophy Study Design Using Models Bridging Timed",
    "Function Tests and Fat Fraction Imaging Biomarkers. CPT Pharmacometrics",
    "Syst Pharmacol 15(12):e70378. doi:10.1002/psp4.70378.",
    "Parameter estimates: Table 2 ('TMW-SOL' column); structure: Equations 1-2;",
    "covariate model: Supplement S1 Equation S1.4; transforms and two of the five",
    "covariate centring pairs: Supplement S2 (Monolix code).",
    sep = " "
  )
  vignette <- "Park_2026_DMD_TFT_FF"
  units <- list(
    time = "year (the subject's age; the model time IS age, not time since a dose)",
    dosing = "n/a (natural-history model, no drug input)",
    concentration = "m/s (walk_run_vel) and fraction 0-1 (ff_sol)"
  )

  covariateData <- list(
    WALK_RUN_VEL_BL = list(
      description = "Subject's own baseline 10-m walk/run velocity",
      units = "m/s",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured at the (derived) baseline visit, the first visit with complete data on all modelled endpoints (Methods 'Data Formatting Criteria'). The timed test is converted to a velocity (m/s). Enters as power terms with an exponent and centring median per baseline-age group: (WALK_RUN_VEL_BL / 1.818)^beta for boys younger than 7 years at baseline and (WALK_RUN_VEL_BL / 1.724)^beta for older boys. Centring values: Supplement S2 Monolix code: 'logtBSTMWYOUNG = log(BSTMWYOUNG/1.818)', 'logtBSTMWOLD = log(BSTMWOLD/1.724)'. Effects: t50max_walk_run_vel old 0.19; t50max_walk_run_vel young 0.63; hill_walk_run_vel old -2.37; hill_walk_run_vel young -2.87; rmax_walk_run_vel old 0.99; rmax_walk_run_vel young 1.05; e0_ff_sol young -0.44.",
      source_name = "BSTMW, split into BSTMWYOUNG / BSTMWOLD"
    ),
    FF_SOL_BL = list(
      description = "Subject's own baseline soleus fat fraction (MR spectroscopy)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Same baseline visit as WALK_RUN_VEL_BL. Fraction 0-1. Enters as power terms with group-specific centring: (FF_SOL_BL / 0.06)^beta young, (FF_SOL_BL / 0.09)^beta old. Centring values: Supplement S2 Monolix code: 'logtBSSOLYOUNG = log(BSSOLYOUNG/0.06)', 'logtBSSOLOLD = log(BSSOLOLD/0.09)'. Effects: emax_ff_sol old 0.38; t50max_ff_sol young -0.18; e0_ff_sol old 0.92; e0_ff_sol young 0.76.",
      source_name = "BSSOL, split into BSSOLYOUNG / BSSOLOLD"
    ),
    AGE_BASE = list(
      description = "Age at the subject's (derived) baseline visit, time-fixed",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Used only to assign the baseline-age group that selects the exponent and centring value of each baseline-score effect: young if AGE_BASE < 7 years, old otherwise (Methods 'Model Development': cutoff of 7 years; Figure 4 legend '< 7 yrs' / '>= 7 yrs'). The model time is the subject's current age.",
      source_name = "BAGE (BAGECAT for the group)"
    ),
    CONMED_STEROID = list(
      description = "Steroid use (1 = steroid user, 0 = non-user)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-fixed steroid-use category (Methods 'Model Development': steroid users vs. nonusers); individuals with unknown steroid use were excluded. Enters as exp(beta * CONMED_STEROID): t50max_ff_sol 0.14.",
      source_name = "STERUSE"
    )
  )

  paper_specific_parameters <- c(
    "cov_ff_sol_bl_old_emax_ff_sol",
    "cov_walk_run_vel_bl_old_hill_walk_run_vel",
    "cov_walk_run_vel_bl_old_rmax_walk_run_vel",
    "cov_walk_run_vel_bl_old_t50max_walk_run_vel",
    "cov_walk_run_vel_bl_young_e0_ff_sol",
    "cov_walk_run_vel_bl_young_hill_walk_run_vel",
    "cov_walk_run_vel_bl_young_rmax_walk_run_vel",
    "cov_walk_run_vel_bl_young_t50max_walk_run_vel",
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
    # Final TMW-SOL multivariate model, Park 2026 Table 2 ('TMW-SOL' column).
    # Supplement S2 <PARAMETER> values are initial values of a run and are
    # not used; it supplies the parameter transforms and the FIXED DPmax,TFT.

    # TMW velocity: Chapman-Richards growth x sigmoid Imax of age (Equation 1)
    lrmax_walk_run_vel <- log(1.72); label("Maximum attainable TMW velocity, Gmax,TFT (m/s)") # Table 2 'TMW-SOL' column, row 'Gmax,TFT_pop' = 1.72 (RSE 1.50%)
    lk_growth_walk_run_vel <- log(1.02); label("Chapman-Richards growth rate constant of TMW velocity, g (1/year)") # Table 2 'TMW-SOL' column, row 'g_pop' = 1.02 (RSE 30.1%)
    limax_walk_run_vel <- fixed(log(1)); label("Maximum fractional decrease in TMW velocity, DPmax,TFT (unitless)") # Table 2 'TMW-SOL' column, row 'DPmax,TFT_pop' = 1 (Fixed); Supplement S2 'Imax_pop = {value=1, method=FIXED}'
    lt50max_walk_run_vel <- log(13); label("Age at half of the maximum TMW velocity decrease, DPT50,TFT (year)") # Table 2 'TMW-SOL' column, row 'DPT50,TFT_pop' = 13 (RSE 2.17%)
    lhill_walk_run_vel <- log(28.36); label("Hill coefficient of the TMW velocity decline, gammaTFT (unitless)") # Table 2 'TMW-SOL' column, row 'gammaTFT_pop' = 28.36 (RSE 12.4%)

    # FF-SOL: sigmoid Emax of age (Equation 2)
    le0_ff_sol <- log(0.067); label("FF-SOL extrapolated to age 0, S0FF (fraction)") # Table 2 'TMW-SOL' column, row 'S0FF_pop' = 0.067 (RSE 2.65%)
    lemax_ff_sol <- log(0.31); label("Maximum increase in FF-SOL, DPmax,FF (fraction)") # Table 2 'TMW-SOL' column, row 'DPmax,FF_pop' = 0.31 (RSE 9.05%)
    lt50max_ff_sol <- log(11.15); label("Age at half of the maximum FF-SOL increase, DPT50,FF (year)") # Table 2 'TMW-SOL' column, row 'DPT50,FF_pop' = 11.15 (RSE 5.05%)
    lhill_ff_sol <- log(9.21); label("Hill coefficient of the FF-SOL rise, gammaFF (unitless)") # Table 2 'TMW-SOL' column, row 'gammaFF_pop' = 9.21 (RSE 4.25%)

    # Covariate effects (Supplement S1 Equation S1.4): power terms of the
    # baseline scores centred on the age-group medians, exp(beta) for steroid use.
    cov_walk_run_vel_bl_old_t50max_walk_run_vel <- 0.19; label("Power exponent of baseline TMW velocity (old group) on DPT50,TFT (unitless)") # Table 2 'TMW-SOL' column, row 'beta_DPT50,TFT_logtBSTFTOLD' = 0.19 (RSE 31.7%)
    cov_walk_run_vel_bl_young_t50max_walk_run_vel <- 0.63; label("Power exponent of baseline TMW velocity (young group) on DPT50,TFT (unitless)") # Table 2 'TMW-SOL' column, row 'beta_DPT50,TFT_logtBSTFTYOUNG' = 0.63 (RSE 36.2%)
    cov_walk_run_vel_bl_old_hill_walk_run_vel <- -2.37; label("Power exponent of baseline TMW velocity (old group) on gammaTFT (unitless)") # Table 2 'TMW-SOL' column, row 'beta_gammaTFT_logBSTFTOLD' = -2.37 (RSE 16.2%)
    cov_walk_run_vel_bl_young_hill_walk_run_vel <- -2.87; label("Power exponent of baseline TMW velocity (young group) on gammaTFT (unitless)") # Table 2 'TMW-SOL' column, row 'beta_gammaTFT_logBSTFTYOUNG' = -2.87 (RSE 43.9%)
    cov_walk_run_vel_bl_old_rmax_walk_run_vel <- 0.99; label("Power exponent of baseline TMW velocity (old group) on Gmax,TFT (unitless)") # Table 2 'TMW-SOL' column, row 'beta_Gmax,TFT_logtBSTFTOLD' = 0.99 (RSE 4.86%)
    cov_walk_run_vel_bl_young_rmax_walk_run_vel <- 1.05; label("Power exponent of baseline TMW velocity (young group) on Gmax,TFT (unitless)") # Table 2 'TMW-SOL' column, row 'beta_Gmax,TFT_logtBSTFTYOUNG' = 1.05 (RSE 10.5%)
    cov_ff_sol_bl_old_emax_ff_sol <- 0.38; label("Power exponent of baseline FF-SOL (old group) on DPmax,FF (unitless)") # Table 2 'TMW-SOL' column, row 'beta_DPmax,FF_logtBSFFOLD' = 0.38 (RSE 31.6%)
    cov_conmed_steroid_t50max_ff_sol <- 0.14; label("Steroid use effect on DPT50,FF, exp(beta) (unitless)") # Table 2 'TMW-SOL' column, row 'beta_DPT50,FF_STERUSE_1' = 0.14 (RSE 39.2%)
    cov_ff_sol_bl_young_t50max_ff_sol <- -0.18; label("Power exponent of baseline FF-SOL (young group) on DPT50,FF (unitless)") # Table 2 'TMW-SOL' column, row 'beta_DPT50,FF_logtBSFFYOUNG' = -0.18 (RSE 36.1%)
    cov_walk_run_vel_bl_young_e0_ff_sol <- -0.44; label("Power exponent of baseline TMW velocity (young group) on S0FF (unitless)") # Table 2 'TMW-SOL' column, row 'beta_S0FF_logtBSTFTYOUNG' = -0.44 (RSE 37.3%)
    cov_ff_sol_bl_old_e0_ff_sol <- 0.92; label("Power exponent of baseline FF-SOL (old group) on S0FF (unitless)") # Table 2 'TMW-SOL' column, row 'beta_S0FF_logtBSFFOLD' = 0.92 (RSE 4.79%)
    cov_ff_sol_bl_young_e0_ff_sol <- 0.76; label("Power exponent of baseline FF-SOL (young group) on S0FF (unitless)") # Table 2 'TMW-SOL' column, row 'beta_S0FF_logtBSFFYOUNG' = 0.76 (RSE 9.81%)

    # Between-subject variability: Table 2 prints omega as the SD of the
    # log-normal random effect; variances are omega^2. Correlated etas are one block.
    etalt50max_walk_run_vel ~ 0.18^2 # Table 2 'TMW-SOL' column, row 'omega_DPT50,TFT' = 0.18 (RSE 8.92%)
    etalt50max_ff_sol ~ 0.16^2 # Table 2 'TMW-SOL' column, row 'omega_DPT50,FF' = 0.16 (RSE 9.79%)
    etalhill_ff_sol ~ 0.18^2 # Table 2 'TMW-SOL' column, row 'omega_gammaFF' = 0.18 (RSE 15.6%)
    etale0_ff_sol ~ 0.14^2 # Table 2 'TMW-SOL' column, row 'omega_S0FF' = 0.14 (RSE 16.0%)
    etalhill_walk_run_vel + etalrmax_walk_run_vel + etalemax_ff_sol ~ c(
      1.03^2,
      -0.88 * 0.11 * 1.03, 0.11^2,
      0.36 * 0.69 * 1.03, -0.31 * 0.69 * 0.11, 0.69^2
    )
    # Block: 'omega_gammaTFT' = 1.03 (RSE 9.64%); 'omega_Gmax,TFT' = 0.11 (RSE 11.8%); 'omega_DPmax,FF' = 0.69 (RSE 9.37%)
    # correlations 'corr_gammaTFT_Gmax,TFT' = -0.88 (RSE 9.08%); 'corr_gammaTFT_DPmax,FF' = 0.36 (RSE 33.8%); 'corr_Gmax,TFT_DPmax,FF' = -0.31 (RSE 54.7%) (Table 2 'TMW-SOL' column)

    # Residual error: proportional for the TFT velocity, Monolix combined1 for
    # the fat fraction (Table 2 note; Supplement S2 'errorModel=proportional(b1)',
    # 'combined1(a11, b11)').
    propSd_walk_run_vel <- 0.15; label("Proportional residual SD, TMW velocity (fraction)") # Table 2 'TMW-SOL' column, row 'b1' = 0.15 (RSE 4.24%)
    addSd_ff_sol <- 0.0066; label("Additive residual SD, FF-SOL (fraction)") # Table 2 'TMW-SOL' column, row 'a11' = 0.0066 (RSE 15.7%)
    propSd_ff_sol <- 0.089; label("Proportional residual SD, FF-SOL (fraction)") # Table 2 'TMW-SOL' column, row 'b11' = 0.089 (RSE 10.2%)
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
    t50max_walk_run_vel <- exp(lt50max_walk_run_vel + etalt50max_walk_run_vel) *
      (WALK_RUN_VEL_BL / 1.724)^(cov_walk_run_vel_bl_old_t50max_walk_run_vel * old) *
      (WALK_RUN_VEL_BL / 1.818)^(cov_walk_run_vel_bl_young_t50max_walk_run_vel * young)
    hill_walk_run_vel <- exp(lhill_walk_run_vel + etalhill_walk_run_vel) *
      (WALK_RUN_VEL_BL / 1.724)^(cov_walk_run_vel_bl_old_hill_walk_run_vel * old) *
      (WALK_RUN_VEL_BL / 1.818)^(cov_walk_run_vel_bl_young_hill_walk_run_vel * young)
    e0_ff_sol <- exp(le0_ff_sol + etale0_ff_sol) *
      (WALK_RUN_VEL_BL / 1.818)^(cov_walk_run_vel_bl_young_e0_ff_sol * young) *
      (FF_SOL_BL / 0.09)^(cov_ff_sol_bl_old_e0_ff_sol * old) *
      (FF_SOL_BL / 0.06)^(cov_ff_sol_bl_young_e0_ff_sol * young)
    emax_ff_sol <- exp(lemax_ff_sol + etalemax_ff_sol) *
      (FF_SOL_BL / 0.09)^(cov_ff_sol_bl_old_emax_ff_sol * old)
    t50max_ff_sol <- exp(lt50max_ff_sol + etalt50max_ff_sol) *
      exp(cov_conmed_steroid_t50max_ff_sol * CONMED_STEROID) *
      (FF_SOL_BL / 0.06)^(cov_ff_sol_bl_young_t50max_ff_sol * young)
    hill_ff_sol <- exp(lhill_ff_sol + etalhill_ff_sol)

    # Park 2026 Equation 1: Gmax * (1 - exp(-g * Age)) * (1 - DPmax * Age^gamma /
    # (DPT50^gamma + Age^gamma)). The age fraction is written 1 / (1 + (DPT50 /
    # Age)^gamma): with Hill coefficients near 20-30 the textbook form overflows
    # to Inf / Inf at old ages, while this form tends cleanly to 0 and 1.
    frac_walk_run_vel <- 1 / (1 + (t50max_walk_run_vel / age)^hill_walk_run_vel)
    walk_run_vel <- rmax_walk_run_vel * (1 - exp(-k_growth_walk_run_vel * age)) * (1 - imax_walk_run_vel * frac_walk_run_vel)

    # Park 2026 Equation 2: S0FF + DPmax * Age^gamma / (DPT50^gamma + Age^gamma).
    frac_ff_sol <- 1 / (1 + (t50max_ff_sol / age)^hill_ff_sol)
    ff_sol <- e0_ff_sol + emax_ff_sol * frac_ff_sol

    walk_run_vel ~ prop(propSd_walk_run_vel)
    ff_sol ~ add(addSd_ff_sol) + prop(propSd_ff_sol) + combined1()
  })
}
