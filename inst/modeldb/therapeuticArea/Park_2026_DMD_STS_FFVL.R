Park_2026_DMD_STS_FFVL <- function() {
  description <- "Natural-history multivariate disease-progression model of the supine-to-stand velocity (STS velocity) and the vastus lateralis fat fraction (FF-VL, MR spectroscopy) versus age in ambulatory boys with Duchenne muscular dystrophy (DMD) from the ImagingNMD study (Park 2026, STS-VL model). The TFT velocity follows a Chapman-Richards growth term multiplied by a sigmoid Imax function of age (maximum fractional decrease fixed to 1); the fat fraction rises along a sigmoid Emax function of age; the two endpoints are fitted jointly and linked through correlated random effects. Baseline values of both endpoints enter as power covariates whose exponents and centring medians differ between boys younger and older than 7 years at baseline, and steroid use delays the ages at half-maximal change. No drug input; the model time is the subject's age in years."
  reference <- paste(
    "Park M, Yoon DY, Willcocks RJ, Triplett WT, Daniels MJ, Belfiore-Oshan R,",
    "Walter GA, Rooney WD, Vandenborne K, Kim S. (2026). Informing Ambulatory",
    "Duchenne Muscular Dystrophy Study Design Using Models Bridging Timed",
    "Function Tests and Fat Fraction Imaging Biomarkers. CPT Pharmacometrics",
    "Syst Pharmacol 15(12):e70378. doi:10.1002/psp4.70378.",
    "Parameter estimates: Table 2 ('STS-VL' column); structure: Equations 1-2;",
    "covariate model: Supplement S1 Equation S1.4; transforms and two of the five",
    "covariate centring pairs: Supplement S2 (Monolix code).",
    sep = " "
  )
  vignette <- "Park_2026_DMD_TFT_FF"
  units <- list(
    time = "year (the subject's age; the model time IS age, not time since a dose)",
    dosing = "n/a (natural-history model, no drug input)",
    concentration = "1/s = tasks per second (supine_stand_vel) and fraction 0-1 (ff_vl)"
  )

  covariateData <- list(
    SUPINE_STAND_VEL_BL = list(
      description = "Subject's own baseline supine-to-stand velocity",
      units = "1/s",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured at the (derived) baseline visit, the first visit with complete data on all modelled endpoints (Methods 'Data Formatting Criteria'). The timed test is converted to a velocity (1/s, tasks per second). Enters as power terms with an exponent and centring median per baseline-age group: (SUPINE_STAND_VEL_BL / 0.22)^beta for boys younger than 7 years at baseline and (SUPINE_STAND_VEL_BL / 0.17)^beta for older boys. Centring values: not printed; recovered by the maintainers from Figure 4B (STS-SOL and STS-VL panels: the plotted mean DPT50 equals the Table 2 typical value times exp(omega^2/2) at the printed Q1/Q3 baseline values), giving 0.215 (young) and 0.174 (old), rounded to 0.22 and 0.17. Effects: t50max_supine_stand_vel old 0.15; t50max_supine_stand_vel young 0.25; rmax_supine_stand_vel young 0.79; t50max_ff_vl young 0.25.",
      source_name = "BSSTS, split into BSSTSYOUNG / BSSTSOLD"
    ),
    FF_VL_BL = list(
      description = "Subject's own baseline vastus lateralis fat fraction (MR spectroscopy)",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Same baseline visit as SUPINE_STAND_VEL_BL. Fraction 0-1. Enters as power terms with group-specific centring: (FF_VL_BL / 0.04)^beta young, (FF_VL_BL / 0.17)^beta old. Centring values: not printed; recovered by the maintainers from Figure 4C (CFS-VL young curves at the printed FF-VL Q1/Q3 of 0.03/0.12 give 0.037-0.039, rounded to 0.04) and Figure 4E (STS-VL old curve at FF-VL 0.1 gives 0.171, rounded to 0.17); both equal the medians Kim 2023 printed for the same muscle. Effects: rmax_supine_stand_vel old -0.26; emax_ff_vl old 0.14; t50max_ff_vl old -0.13; hill_ff_vl old -0.33; e0_ff_vl young 0.83.",
      source_name = "BSVL, split into BSVLYOUNG / BSVLOLD"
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
      notes = "Time-fixed steroid-use category (Methods 'Model Development': steroid users vs. nonusers); individuals with unknown steroid use were excluded. Enters as exp(beta * CONMED_STEROID): t50max_supine_stand_vel 0.12.",
      source_name = "STERUSE"
    )
  )

  paper_specific_parameters <- c(
    "cov_ff_vl_bl_old_emax_ff_vl",
    "cov_ff_vl_bl_old_hill_ff_vl",
    "cov_ff_vl_bl_old_rmax_supine_stand_vel",
    "cov_ff_vl_bl_young_e0_ff_vl",
    "cov_supine_stand_vel_bl_old_t50max_supine_stand_vel",
    "cov_supine_stand_vel_bl_young_rmax_supine_stand_vel",
    "cov_supine_stand_vel_bl_young_t50max_ff_vl",
    "cov_supine_stand_vel_bl_young_t50max_supine_stand_vel",
    "lk_growth_supine_stand_vel"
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
    # Final STS-VL multivariate model, Park 2026 Table 2 ('STS-VL' column).
    # Supplement S2 <PARAMETER> values are initial values of a run and are
    # not used; it supplies the parameter transforms and the FIXED DPmax,TFT.

    # STS velocity: Chapman-Richards growth x sigmoid Imax of age (Equation 1)
    lrmax_supine_stand_vel <- log(0.22); label("Maximum attainable STS velocity, Gmax,TFT, in tasks per second (1/s)") # Table 2 'STS-VL' column, row 'Gmax,TFT_pop' = 0.22 (RSE 2.78%)
    lk_growth_supine_stand_vel <- log(0.95); label("Chapman-Richards growth rate constant of STS velocity, g (1/year)") # Table 2 'STS-VL' column, row 'g_pop' = 0.95 (RSE 45.0%)
    limax_supine_stand_vel <- fixed(log(1)); label("Maximum fractional decrease in STS velocity, DPmax,TFT (unitless)") # Table 2 'STS-VL' column, row 'DPmax,TFT_pop' = 1 (Fixed); Supplement S2 'Imax_pop = {value=1, method=FIXED}'
    lt50max_supine_stand_vel <- log(9.7); label("Age at half of the maximum STS velocity decrease, DPT50,TFT (year)") # Table 2 'STS-VL' column, row 'DPT50,TFT_pop' = 9.7 (RSE 3.89%)
    lhill_supine_stand_vel <- log(24.09); label("Hill coefficient of the STS velocity decline, gammaTFT (unitless)") # Table 2 'STS-VL' column, row 'gammaTFT_pop' = 24.09 (RSE 8.60%)

    # FF-VL: sigmoid Emax of age (Equation 2)
    le0_ff_vl <- log(0.035); label("FF-VL extrapolated to age 0, S0FF (fraction)") # Table 2 'STS-VL' column, row 'S0FF_pop' = 0.035 (RSE 4.58%)
    lemax_ff_vl <- log(0.67); label("Maximum increase in FF-VL, DPmax,FF (fraction)") # Table 2 'STS-VL' column, row 'DPmax,FF_pop' = 0.67 (RSE 3.47%)
    lt50max_ff_vl <- log(11.39); label("Age at half of the maximum FF-VL increase, DPT50,FF (year)") # Table 2 'STS-VL' column, row 'DPT50,FF_pop' = 11.39 (RSE 1.95%)
    lhill_ff_vl <- log(6.63); label("Hill coefficient of the FF-VL rise, gammaFF (unitless)") # Table 2 'STS-VL' column, row 'gammaFF_pop' = 6.63 (RSE 5.72%)

    # Covariate effects (Supplement S1 Equation S1.4): power terms of the
    # baseline scores centred on the age-group medians, exp(beta) for steroid use.
    cov_conmed_steroid_t50max_supine_stand_vel <- 0.12; label("Steroid use effect on DPT50,TFT, exp(beta) (unitless)") # Table 2 'STS-VL' column, row 'beta_DPT50,TFT_STERUSE_1' = 0.12 (RSE 33.1%)
    cov_supine_stand_vel_bl_old_t50max_supine_stand_vel <- 0.15; label("Power exponent of baseline STS velocity (old group) on DPT50,TFT (unitless)") # Table 2 'STS-VL' column, row 'beta_DPT50,TFT_logtBSTFTOLD' = 0.15 (RSE 17.3%)
    cov_supine_stand_vel_bl_young_t50max_supine_stand_vel <- 0.25; label("Power exponent of baseline STS velocity (young group) on DPT50,TFT (unitless)") # Table 2 'STS-VL' column, row 'beta_DPT50,TFT_logtBSTFTYOUNG' = 0.25 (RSE 20.8%)
    cov_supine_stand_vel_bl_young_rmax_supine_stand_vel <- 0.79; label("Power exponent of baseline STS velocity (young group) on Gmax,TFT (unitless)") # Table 2 'STS-VL' column, row 'beta_Gmax,TFT_logtBSTFTYOUNG' = 0.79 (RSE 9.29%)
    cov_ff_vl_bl_old_rmax_supine_stand_vel <- -0.26; label("Power exponent of baseline FF-VL (old group) on Gmax,TFT (unitless)") # Table 2 'STS-VL' column, row 'beta_Gmax,TFT_logtBSFFOLD' = -0.26 (RSE 12.7%)
    cov_ff_vl_bl_old_emax_ff_vl <- 0.14; label("Power exponent of baseline FF-VL (old group) on DPmax,FF (unitless)") # Table 2 'STS-VL' column, row 'beta_DPmax,FF_logtBSFFOLD' = 0.14 (RSE 28.3%)
    cov_supine_stand_vel_bl_young_t50max_ff_vl <- 0.25; label("Power exponent of baseline STS velocity (young group) on DPT50,FF (unitless)") # Table 2 'STS-VL' column, row 'beta_DPT50,FF_logtBSTFTYOUNG' = 0.25 (RSE 20.1%)
    cov_ff_vl_bl_old_t50max_ff_vl <- -0.13; label("Power exponent of baseline FF-VL (old group) on DPT50,FF (unitless)") # Table 2 'STS-VL' column, row 'beta_DPT50,FF_logtBSFFOLD' = -0.13 (RSE 15.0%)
    cov_ff_vl_bl_old_hill_ff_vl <- -0.33; label("Power exponent of baseline FF-VL (old group) on gammaFF (unitless)") # Table 2 'STS-VL' column, row 'beta_gammaFF_logtBSFFOLD' = -0.33 (RSE 21.8%)
    cov_ff_vl_bl_young_e0_ff_vl <- 0.83; label("Power exponent of baseline FF-VL (young group) on S0FF (unitless)") # Table 2 'STS-VL' column, row 'beta_S0FF_logtBSFFYOUNG' = 0.83 (RSE 7.21%)

    # Between-subject variability: Table 2 prints omega as the SD of the
    # log-normal random effect; variances are omega^2. Correlated etas are one block.
    etalhill_supine_stand_vel ~ 0.58^2 # Table 2 'STS-VL' column, row 'omega_gammaTFT' = 0.58 (RSE 12.4%)
    etalemax_ff_vl ~ 0.19^2 # Table 2 'STS-VL' column, row 'omega_DPmax,FF' = 0.19 (RSE 14.3%)
    etalhill_ff_vl ~ 0.38^2 # Table 2 'STS-VL' column, row 'omega_gammaFF' = 0.38 (RSE 10.5%)
    etale0_ff_vl ~ 0.21^2 # Table 2 'STS-VL' column, row 'omega_S0FF' = 0.21 (RSE 18.4%)
    etalt50max_supine_stand_vel + etalrmax_supine_stand_vel + etalt50max_ff_vl ~ c(
      0.16^2,
      0.39 * 0.16 * 0.16, 0.16^2,
      0.82 * 0.17 * 0.16, 0.47 * 0.17 * 0.16, 0.17^2
    )
    # Block: 'omega_DPT50,TFT' = 0.16 (RSE 8.44%); 'omega_Gmax,TFT' = 0.16 (RSE 12.8%); 'omega_DPT50,FF' = 0.17 (RSE 8.24%)
    # correlations 'corr_Gmax,TFT_DPT50,TFT' = 0.39 (RSE 38.8%); 'corr_DPT50,TFT_DPT50,FF' = 0.82 (RSE 6.68%); 'corr_Gmax,TFT_DPT50,FF' = 0.47 (RSE 24.2%) (Table 2 'STS-VL' column)

    # Residual error: proportional for the TFT velocity, Monolix combined1 for
    # the fat fraction (Table 2 note; Supplement S2 'errorModel=proportional(b1)',
    # 'combined1(a11, b11)').
    propSd_supine_stand_vel <- 0.21; label("Proportional residual SD, STS velocity (fraction)") # Table 2 'STS-VL' column, row 'b1' = 0.21 (RSE 5.66%)
    addSd_ff_vl <- 0.0067; label("Additive residual SD, FF-VL (fraction)") # Table 2 'STS-VL' column, row 'a11' = 0.0067 (RSE 21.1%)
    # Table 2 prints b11 = 0.0092 for STS-VL against 0.089-0.12 for the other
    # five models; the Figure 2B obs-vs-IPRED scatter of this model spreads by
    # SD 0.03-0.04 at FF-VL 0.2-0.8, which 0.0092 (SD <= 0.013) cannot produce.
    propSd_ff_vl <- 0.092; label("Proportional residual SD, FF-VL (fraction)") # Table 2 'STS-VL' column, row 'b11' printed 0.0092 (RSE 7.98%), read as 0.092 (decimal-shift misprint; see vignette)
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

    rmax_supine_stand_vel <- exp(lrmax_supine_stand_vel + etalrmax_supine_stand_vel) *
      (SUPINE_STAND_VEL_BL / 0.22)^(cov_supine_stand_vel_bl_young_rmax_supine_stand_vel * young) *
      (FF_VL_BL / 0.17)^(cov_ff_vl_bl_old_rmax_supine_stand_vel * old)
    k_growth_supine_stand_vel <- exp(lk_growth_supine_stand_vel)
    imax_supine_stand_vel <- exp(limax_supine_stand_vel)
    t50max_supine_stand_vel <- exp(lt50max_supine_stand_vel + etalt50max_supine_stand_vel) *
      exp(cov_conmed_steroid_t50max_supine_stand_vel * CONMED_STEROID) *
      (SUPINE_STAND_VEL_BL / 0.17)^(cov_supine_stand_vel_bl_old_t50max_supine_stand_vel * old) *
      (SUPINE_STAND_VEL_BL / 0.22)^(cov_supine_stand_vel_bl_young_t50max_supine_stand_vel * young)
    hill_supine_stand_vel <- exp(lhill_supine_stand_vel + etalhill_supine_stand_vel)
    e0_ff_vl <- exp(le0_ff_vl + etale0_ff_vl) *
      (FF_VL_BL / 0.04)^(cov_ff_vl_bl_young_e0_ff_vl * young)
    emax_ff_vl <- exp(lemax_ff_vl + etalemax_ff_vl) *
      (FF_VL_BL / 0.17)^(cov_ff_vl_bl_old_emax_ff_vl * old)
    t50max_ff_vl <- exp(lt50max_ff_vl + etalt50max_ff_vl) *
      (SUPINE_STAND_VEL_BL / 0.22)^(cov_supine_stand_vel_bl_young_t50max_ff_vl * young) *
      (FF_VL_BL / 0.17)^(cov_ff_vl_bl_old_t50max_ff_vl * old)
    hill_ff_vl <- exp(lhill_ff_vl + etalhill_ff_vl) *
      (FF_VL_BL / 0.17)^(cov_ff_vl_bl_old_hill_ff_vl * old)

    # Park 2026 Equation 1: Gmax * (1 - exp(-g * Age)) * (1 - DPmax * Age^gamma /
    # (DPT50^gamma + Age^gamma)). The age fraction is written 1 / (1 + (DPT50 /
    # Age)^gamma): with Hill coefficients near 20-30 the textbook form overflows
    # to Inf / Inf at old ages, while this form tends cleanly to 0 and 1.
    frac_supine_stand_vel <- 1 / (1 + (t50max_supine_stand_vel / age)^hill_supine_stand_vel)
    supine_stand_vel <- rmax_supine_stand_vel * (1 - exp(-k_growth_supine_stand_vel * age)) * (1 - imax_supine_stand_vel * frac_supine_stand_vel)

    # Park 2026 Equation 2: S0FF + DPmax * Age^gamma / (DPT50^gamma + Age^gamma).
    frac_ff_vl <- 1 / (1 + (t50max_ff_vl / age)^hill_ff_vl)
    ff_vl <- e0_ff_vl + emax_ff_vl * frac_ff_vl

    supine_stand_vel ~ prop(propSd_supine_stand_vel)
    ff_vl ~ add(addSd_ff_vl) + prop(propSd_ff_vl) + combined1()
  })
}
