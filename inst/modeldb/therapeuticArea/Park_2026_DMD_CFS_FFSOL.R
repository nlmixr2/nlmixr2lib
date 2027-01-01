Park_2026_DMD_CFS_FFSOL <- function() {
  description <- "Natural-history multivariate disease-progression model of the climb-4-stairs velocity (CFS velocity) and the soleus fat fraction (FF-SOL, MR spectroscopy) versus age in ambulatory boys with Duchenne muscular dystrophy (DMD) from the ImagingNMD study (Park 2026, CFS-SOL model). The TFT velocity follows a Chapman-Richards growth term multiplied by a sigmoid Imax function of age (maximum fractional decrease fixed to 1); the fat fraction rises along a sigmoid Emax function of age; the two endpoints are fitted jointly and linked through correlated random effects. Baseline values of both endpoints enter as power covariates whose exponents and centring medians differ between boys younger and older than 7 years at baseline, and steroid use delays the ages at half-maximal change. No drug input; the model time is the subject's age in years."
  reference <- paste(
    "Park M, Yoon DY, Willcocks RJ, Triplett WT, Daniels MJ, Belfiore-Oshan R,",
    "Walter GA, Rooney WD, Vandenborne K, Kim S. (2026). Informing Ambulatory",
    "Duchenne Muscular Dystrophy Study Design Using Models Bridging Timed",
    "Function Tests and Fat Fraction Imaging Biomarkers. CPT Pharmacometrics",
    "Syst Pharmacol 15(12):e70378. doi:10.1002/psp4.70378.",
    "Parameter estimates: Table 2 ('CFS-SOL' column); structure: Equations 1-2;",
    "covariate model: Supplement S1 Equation S1.4; transforms and two of the five",
    "covariate centring pairs: Supplement S2 (Monolix code).",
    sep = " "
  )
  vignette <- "Park_2026_DMD_TFT_FF"
  units <- list(
    time = "year (the subject's age; the model time IS age, not time since a dose)",
    dosing = "n/a (natural-history model, no drug input)",
    concentration = "1/s = tasks per second (stair_climb_vel) and fraction 0-1 (ff_sol)"
  )

  covariateData <- list(
    STAIR_CLIMB_VEL_BL = list(
      description = "Subject's own baseline climb-4-stairs velocity",
      units = "1/s",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured at the (derived) baseline visit, the first visit with complete data on all modelled endpoints (Methods 'Data Formatting Criteria'). The timed test is converted to a velocity (1/s, tasks per second). Enters as power terms with an exponent and centring median per baseline-age group: (STAIR_CLIMB_VEL_BL / 0.27)^beta for boys younger than 7 years at baseline and (STAIR_CLIMB_VEL_BL / 0.26)^beta for older boys. Centring values: not printed; recovered by the maintainers from Figure 4C (CFS-SOL young curves give 0.27; CFS-VL old curves give 0.26). Effects: t50max_stair_climb_vel young 0.2; hill_stair_climb_vel old -0.65; rmax_stair_climb_vel old 0.96; rmax_stair_climb_vel young 0.81; t50max_ff_sol young 0.22; e0_ff_sol old 0.39.",
      source_name = "BSCFS, split into BSCFSYOUNG / BSCFSOLD"
    ),
    FF_SOL_BL = list(
      description = "Subject's own baseline soleus fat fraction (MR spectroscopy)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Same baseline visit as STAIR_CLIMB_VEL_BL. Fraction 0-1. Enters as power terms with group-specific centring: (FF_SOL_BL / 0.06)^beta young, (FF_SOL_BL / 0.09)^beta old. Centring values: Supplement S2 Monolix code: 'logtBSSOLYOUNG = log(BSSOLYOUNG/0.06)', 'logtBSSOLOLD = log(BSSOLOLD/0.09)'. Effects: emax_ff_sol old 0.51; hill_ff_sol old -0.3; e0_ff_sol old 0.83; e0_ff_sol young 0.96.",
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
      notes = "Time-fixed steroid-use category (Methods 'Model Development': steroid users vs. nonusers); individuals with unknown steroid use were excluded. Enters as exp(beta * CONMED_STEROID): t50max_stair_climb_vel 0.23; t50max_ff_sol 0.16.",
      source_name = "STERUSE"
    )
  )

  paper_specific_parameters <- c(
    "cov_ff_sol_bl_old_emax_ff_sol",
    "cov_ff_sol_bl_old_hill_ff_sol",
    "cov_stair_climb_vel_bl_old_e0_ff_sol",
    "cov_stair_climb_vel_bl_old_hill_stair_climb_vel",
    "cov_stair_climb_vel_bl_old_rmax_stair_climb_vel",
    "cov_stair_climb_vel_bl_young_rmax_stair_climb_vel",
    "cov_stair_climb_vel_bl_young_t50max_ff_sol",
    "cov_stair_climb_vel_bl_young_t50max_stair_climb_vel",
    "lk_growth_stair_climb_vel"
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
    # Final CFS-SOL multivariate model, Park 2026 Table 2 ('CFS-SOL' column).
    # Supplement S2 <PARAMETER> values are initial values of a run and are
    # not used; it supplies the parameter transforms and the FIXED DPmax,TFT.

    # CFS velocity: Chapman-Richards growth x sigmoid Imax of age (Equation 1)
    lrmax_stair_climb_vel <- log(0.28); label("Maximum attainable CFS velocity, Gmax,TFT, in tasks per second (1/s)") # Table 2 'CFS-SOL' column, row 'Gmax,TFT_pop' = 0.28 (RSE 2.91%)
    lk_growth_stair_climb_vel <- log(0.61); label("Chapman-Richards growth rate constant of CFS velocity, g (1/year)") # Table 2 'CFS-SOL' column, row 'g_pop' = 0.61 (RSE 29.1%)
    limax_stair_climb_vel <- fixed(log(1)); label("Maximum fractional decrease in CFS velocity, DPmax,TFT (unitless)") # Table 2 'CFS-SOL' column, row 'DPmax,TFT_pop' = 1 (Fixed); Supplement S2 'Imax_pop = {value=1, method=FIXED}'
    lt50max_stair_climb_vel <- log(9.37); label("Age at half of the maximum CFS velocity decrease, DPT50,TFT (year)") # Table 2 'CFS-SOL' column, row 'DPT50,TFT_pop' = 9.37 (RSE 5.24%)
    lhill_stair_climb_vel <- log(19.45); label("Hill coefficient of the CFS velocity decline, gammaTFT (unitless)") # Table 2 'CFS-SOL' column, row 'gammaTFT_pop' = 19.45 (RSE 10.6%)

    # FF-SOL: sigmoid Emax of age (Equation 2)
    le0_ff_sol <- log(0.059); label("FF-SOL extrapolated to age 0, S0FF (fraction)") # Table 2 'CFS-SOL' column, row 'S0FF_pop' = 0.059 (RSE 3.87%)
    lemax_ff_sol <- log(0.34); label("Maximum increase in FF-SOL, DPmax,FF (fraction)") # Table 2 'CFS-SOL' column, row 'DPmax,FF_pop' = 0.34 (RSE 9.92%)
    lt50max_ff_sol <- log(10.95); label("Age at half of the maximum FF-SOL increase, DPT50,FF (year)") # Table 2 'CFS-SOL' column, row 'DPT50,FF_pop' = 10.95 (RSE 4.48%)
    lhill_ff_sol <- log(7.97); label("Hill coefficient of the FF-SOL rise, gammaFF (unitless)") # Table 2 'CFS-SOL' column, row 'gammaFF_pop' = 7.97 (RSE 5.06%)

    # Covariate effects (Supplement S1 Equation S1.4): power terms of the
    # baseline scores centred on the age-group medians, exp(beta) for steroid use.
    cov_conmed_steroid_t50max_stair_climb_vel <- 0.23; label("Steroid use effect on DPT50,TFT, exp(beta) (unitless)") # Table 2 'CFS-SOL' column, row 'beta_DPT50,TFT_STERUSE_1' = 0.23 (RSE 24.1%)
    cov_stair_climb_vel_bl_young_t50max_stair_climb_vel <- 0.2; label("Power exponent of baseline CFS velocity (young group) on DPT50,TFT (unitless)") # Table 2 'CFS-SOL' column, row 'beta_DPT50,TFT_logtBSTFTYOUNG' = 0.2 (RSE 37.9%)
    cov_stair_climb_vel_bl_old_hill_stair_climb_vel <- -0.65; label("Power exponent of baseline CFS velocity (old group) on gammaTFT (unitless)") # Table 2 'CFS-SOL' column, row 'beta_gammaTFT_logBSTFTOLD' = -0.65 (RSE 34.4%)
    cov_stair_climb_vel_bl_old_rmax_stair_climb_vel <- 0.96; label("Power exponent of baseline CFS velocity (old group) on Gmax,TFT (unitless)") # Table 2 'CFS-SOL' column, row 'beta_Gmax,TFT_logtBSTFTOLD' = 0.96 (RSE 6.65%)
    cov_stair_climb_vel_bl_young_rmax_stair_climb_vel <- 0.81; label("Power exponent of baseline CFS velocity (young group) on Gmax,TFT (unitless)") # Table 2 'CFS-SOL' column, row 'beta_Gmax,TFT_logtBSTFTYOUNG' = 0.81 (RSE 6.49%)
    cov_ff_sol_bl_old_emax_ff_sol <- 0.51; label("Power exponent of baseline FF-SOL (old group) on DPmax,FF (unitless)") # Table 2 'CFS-SOL' column, row 'beta_DPmax,FF_logtBSFFOLD' = 0.51 (RSE 24.3%)
    cov_conmed_steroid_t50max_ff_sol <- 0.16; label("Steroid use effect on DPT50,FF, exp(beta) (unitless)") # Table 2 'CFS-SOL' column, row 'beta_DPT50,FF_STERUSE_1' = 0.16 (RSE 29.5%)
    cov_stair_climb_vel_bl_young_t50max_ff_sol <- 0.22; label("Power exponent of baseline CFS velocity (young group) on DPT50,FF (unitless)") # Table 2 'CFS-SOL' column, row 'beta_DPT50,FF_logtBSTFTYOUNG' = 0.22 (RSE 31.3%)
    cov_ff_sol_bl_old_hill_ff_sol <- -0.3; label("Power exponent of baseline FF-SOL (old group) on gammaFF (unitless)") # Table 2 'CFS-SOL' column, row 'beta_gammaFF_logtBSFFOLD' = -0.3 (RSE 26.7%)
    cov_stair_climb_vel_bl_old_e0_ff_sol <- 0.39; label("Power exponent of baseline CFS velocity (old group) on S0FF (unitless)") # Table 2 'CFS-SOL' column, row 'beta_S0FF_logtBSTFTOLD' = 0.39 (RSE 25.7%)
    cov_ff_sol_bl_old_e0_ff_sol <- 0.83; label("Power exponent of baseline FF-SOL (old group) on S0FF (unitless)") # Table 2 'CFS-SOL' column, row 'beta_S0FF_logtBSFFOLD' = 0.83 (RSE 7.85%)
    cov_ff_sol_bl_young_e0_ff_sol <- 0.96; label("Power exponent of baseline FF-SOL (young group) on S0FF (unitless)") # Table 2 'CFS-SOL' column, row 'beta_S0FF_logtBSFFYOUNG' = 0.96 (RSE 6.04%)

    # Between-subject variability: Table 2 prints omega as the SD of the
    # log-normal random effect; variances are omega^2. Correlated etas are one block.
    etalt50max_stair_climb_vel ~ 0.18^2 # Table 2 'CFS-SOL' column, row 'omega_DPT50,TFT' = 0.18 (RSE 8.94%)
    etalt50max_ff_sol ~ 0.14^2 # Table 2 'CFS-SOL' column, row 'omega_DPT50,FF' = 0.14 (RSE 10.5%)
    etalhill_ff_sol ~ 0.18^2 # Table 2 'CFS-SOL' column, row 'omega_gammaFF' = 0.18 (RSE 24.3%)
    etale0_ff_sol ~ 0.13^2 # Table 2 'CFS-SOL' column, row 'omega_S0FF' = 0.13 (RSE 17.5%)
    etalhill_stair_climb_vel + etalrmax_stair_climb_vel + etalemax_ff_sol ~ c(
      0.75^2,
      -0.78 * 0.12 * 0.75, 0.12^2,
      0.35 * 0.7 * 0.75, -0.52 * 0.7 * 0.12, 0.7^2
    )
    # Block: 'omega_gammaTFT' = 0.75 (RSE 13.8%); 'omega_Gmax,TFT' = 0.12 (RSE 21.6%); 'omega_DPmax,FF' = 0.7 (RSE 12.6%)
    # correlations 'corr_gammaTFT_Gmax,TFT' = -0.78 (RSE 19.3%); 'corr_gammaTFT_DPmax,FF' = 0.35 (RSE 37.5%); 'corr_Gmax,TFT_DPmax,FF' = -0.52 (RSE 31.5%) (Table 2 'CFS-SOL' column)

    # Residual error: proportional for the TFT velocity, Monolix combined1 for
    # the fat fraction (Table 2 note; Supplement S2 'errorModel=proportional(b1)',
    # 'combined1(a11, b11)').
    propSd_stair_climb_vel <- 0.17; label("Proportional residual SD, CFS velocity (fraction)") # Table 2 'CFS-SOL' column, row 'b1' = 0.17 (RSE 4.59%)
    addSd_ff_sol <- 0.0052; label("Additive residual SD, FF-SOL (fraction)") # Table 2 'CFS-SOL' column, row 'a11' = 0.0052 (RSE 19.8%)
    propSd_ff_sol <- 0.1; label("Proportional residual SD, FF-SOL (fraction)") # Table 2 'CFS-SOL' column, row 'b11' = 0.1 (RSE 10.4%)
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

    rmax_stair_climb_vel <- exp(lrmax_stair_climb_vel + etalrmax_stair_climb_vel) *
      (STAIR_CLIMB_VEL_BL / 0.26)^(cov_stair_climb_vel_bl_old_rmax_stair_climb_vel * old) *
      (STAIR_CLIMB_VEL_BL / 0.27)^(cov_stair_climb_vel_bl_young_rmax_stair_climb_vel * young)
    k_growth_stair_climb_vel <- exp(lk_growth_stair_climb_vel)
    imax_stair_climb_vel <- exp(limax_stair_climb_vel)
    t50max_stair_climb_vel <- exp(lt50max_stair_climb_vel + etalt50max_stair_climb_vel) *
      exp(cov_conmed_steroid_t50max_stair_climb_vel * CONMED_STEROID) *
      (STAIR_CLIMB_VEL_BL / 0.27)^(cov_stair_climb_vel_bl_young_t50max_stair_climb_vel * young)
    hill_stair_climb_vel <- exp(lhill_stair_climb_vel + etalhill_stair_climb_vel) *
      (STAIR_CLIMB_VEL_BL / 0.26)^(cov_stair_climb_vel_bl_old_hill_stair_climb_vel * old)
    e0_ff_sol <- exp(le0_ff_sol + etale0_ff_sol) *
      (STAIR_CLIMB_VEL_BL / 0.26)^(cov_stair_climb_vel_bl_old_e0_ff_sol * old) *
      (FF_SOL_BL / 0.09)^(cov_ff_sol_bl_old_e0_ff_sol * old) *
      (FF_SOL_BL / 0.06)^(cov_ff_sol_bl_young_e0_ff_sol * young)
    emax_ff_sol <- exp(lemax_ff_sol + etalemax_ff_sol) *
      (FF_SOL_BL / 0.09)^(cov_ff_sol_bl_old_emax_ff_sol * old)
    t50max_ff_sol <- exp(lt50max_ff_sol + etalt50max_ff_sol) *
      exp(cov_conmed_steroid_t50max_ff_sol * CONMED_STEROID) *
      (STAIR_CLIMB_VEL_BL / 0.27)^(cov_stair_climb_vel_bl_young_t50max_ff_sol * young)
    hill_ff_sol <- exp(lhill_ff_sol + etalhill_ff_sol) *
      (FF_SOL_BL / 0.09)^(cov_ff_sol_bl_old_hill_ff_sol * old)

    # Park 2026 Equation 1: Gmax * (1 - exp(-g * Age)) * (1 - DPmax * Age^gamma /
    # (DPT50^gamma + Age^gamma)). The age fraction is written 1 / (1 + (DPT50 /
    # Age)^gamma): with Hill coefficients near 20-30 the textbook form overflows
    # to Inf / Inf at old ages, while this form tends cleanly to 0 and 1.
    frac_stair_climb_vel <- 1 / (1 + (t50max_stair_climb_vel / age)^hill_stair_climb_vel)
    stair_climb_vel <- rmax_stair_climb_vel * (1 - exp(-k_growth_stair_climb_vel * age)) * (1 - imax_stair_climb_vel * frac_stair_climb_vel)

    # Park 2026 Equation 2: S0FF + DPmax * Age^gamma / (DPT50^gamma + Age^gamma).
    frac_ff_sol <- 1 / (1 + (t50max_ff_sol / age)^hill_ff_sol)
    ff_sol <- e0_ff_sol + emax_ff_sol * frac_ff_sol

    stair_climb_vel ~ prop(propSd_stair_climb_vel)
    ff_sol ~ add(addSd_ff_sol) + prop(propSd_ff_sol) + combined1()
  })
}
