Choy_2016_T2DM_WHIG <- function() {
  description <- paste0(
    "Semi-mechanistic disease-progression model for type 2 diabetes mellitus ",
    "(WHIG: Weight, HbA1c, Insulin, Glucose). Body-weight turnover under ",
    "diet+exercise and placebo drives insulin sensitivity, which together ",
    "with beta-cell function drives a fasting serum insulin (FSI) and ",
    "fasting plasma glucose (FPG) homeostatic feedback (steady-state ",
    "quadratic). FPG and an additional postprandial-glucose contribution ",
    "feed a three-compartment transit chain producing total HbA1c. Built ",
    "from the placebo arm of NCT00236600 (181 obese newly-diagnosed adults ",
    "with T2DM on diet+exercise for 67 weeks). Includes the full BLOCK(10) ",
    "IIV variance-covariance matrix and the BLOCK(2) FSI/FPG plus HbA1c ",
    "residual-error IIV from Supplementary Appendix S2."
  )
  reference <- paste(
    "Choy S, Kjellsson MC, Karlsson MO, de Winter W.",
    "Weight-HbA1c-Insulin-Glucose Model for Describing Disease Progression",
    "of Type 2 Diabetes.",
    "CPT Pharmacometrics Syst Pharmacol. 2016;5(1):11-19.",
    "doi:10.1002/psp4.12051.",
    "Supplements: Appendix S1 (steady-state quadratic derivation),",
    "Appendix S2 (IIV and residual-error variance-covariance matrix),",
    "and published NONMEM control stream."
  )
  vignette <- "Choy_2016_T2DM_WHIG"
  units <- list(
    time = "day",
    dosing = "n/a (placebo / lifestyle intervention only)",
    concentration = "weight (kg); FSI (uIU/mL); FPG (mmol/L); HbA1c (%)"
  )

  # No subject-level covariates modify a parameter. The model is fully driven
  # by time and a fixed start-of-active-treatment marker (tTRT). The nominal
  # 6-week run-in boundary at tTRT = 42 days is encoded structurally in
  # model(), so no subject indicator column is needed in the event table.
  compartmentData <- list(
    weight = list(
      analyte = "body weight",
      units = "kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "HbA1c",
      units = "%",
      specimen = "blood cell",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "HbA1c",
      units = "%",
      specimen = "blood cell",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "HbA1c",
      units = "%",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 181L,
    n_studies = 1L,
    age_range = "18-75 years",
    age_median = NA_character_,
    weight_range = "72-159 kg (baseline)",
    weight_median = "104 kg (baseline)",
    sex_female_pct = 100 * 114 / 181,
    race_ethnicity = NA_character_,
    disease_state = paste0(
      "Obese (BMI 27-50 kg/m^2), newly diagnosed treatment-naive type 2 ",
      "diabetes mellitus; baseline median FSI 17.8 uIU/mL (range 3.3-79.5), ",
      "FPG 7.6 mmol/L (range 5.0-14.2), HbA1c 6.7% (range 5.3-9.1)."
    ),
    dose_range = paste0(
      "Placebo arm only: 6-week placebo run-in followed by 60-week ",
      "placebo + lifestyle (individualised energy-deficient diet, ",
      "behavioural modification, physical activity) maintenance phase."
    ),
    regions = "Sweden",
    notes = paste0(
      "Placebo arm of NCT00236600 (topiramate T2DM weight-loss study). ",
      "Mean weight change at end of study -4.1 kg; baseline beta-cell ",
      "function 61% of normal; baseline insulin sensitivity 25% of normal."
    )
  )

  # ----- ini(): structural parameters from Table 1; OMEGA from Appendix S2 -----
  # Variability and residual-error conventions verified directly against the
  # published NONMEM control stream ($PK, $OMEGA, $ERROR, $SIGMA 1 FIX) and
  # Supplementary Appendix S2:
  #   - Appendix S2 reports the NONMEM $OMEGA variance-covariance matrix
  #     directly (variances omega^2 on the diagonal, covariances omega_ij off
  #     the diagonal), NOT SDs or correlations.
  #   - Per Appendix S2 footnote and NONMEM $PK: B0, RB, IS0, EFDE, EFP (EFPL)
  #     and EFUP (EFUPS) carry additive normal IIV (THETA + ETA) directly on
  #     their natural scales (logit for IS0 and B0; logit/year for RB;
  #     percentage points for EFDE and EFP; %/year for EFUP). Table 1 footnote b
  #     ('reported as absolute values') prints those omega^2 variances directly
  #     (0.305, 1.4, 0.21, 35.6, 40.2, 74.4; corresponding SDs 0.552, 1.18,
  #     0.458, 5.97%, 6.34%, 8.63%/year).
  #   - All other IIV terms (EFBMAX, PPG, SCALEIS, BLWT, EFB50, RESFSI,
  #     RESFPG, RESHBA) enter exponentially (THETA * exp(ETA)). Table 1 prints
  #     the small-variance CV% approximation 100 * sqrt(omega^2); Appendix S2
  #     provides the exact omega^2 variances and covariances.
  #   - Residual errors in NONMEM $ERROR use transform-both-sides
  #     (IPRED = LOG(pred); Y = IPRED + W * ERR(1); $SIGMA 1 FIX), equivalent
  #     to lnorm(W) on the untransformed scale. Table 1 values (0.00919, 0.262,
  #     0.0688, 0.0241) are log-scale residual SDs (not variances), with
  #     correlated log-normal IIV on FSI and FPG residual SDs (BLOCK(2)) and
  #     independent log-normal IIV on HbA1c residual SD.
  paper_specific_parameters <- c(
    "t_half_wgt",
    "is0",
    "lscaleefs",
    "lefbmax",
    "sefbi",
    "sefbd",
    "lefb50",
    "effect_placebo_weight_input",
    "scaleppg",
    "logitf_beta_cell_function_lost",
    "effect_diet_exercise"
  )

  ini({
    # ----- Weight model (Choy 2016 Eq. 1-4; Table 1) -----
    t_half_wgt <- 96.9     ; label("Half-life of the weight compartment (day)")  # Choy 2016 Table 1
    lrbase_wt  <- log(104) ; label("Typical baseline weight (kg)")               # Choy 2016 Table 1

    # ----- Insulin sensitivity (Choy 2016 Eq. 5-6; Table 1) -----
    is0       <- 1.1         ; label("Baseline insulin sensitivity, logit scale; IS_baseline = expit(-is0) (unitless)")  # Choy 2016 Table 1; 1.1 -> 25% of normal
    lscaleefs <- log(0.0514) ; label("Log scaling factor of change in weight on insulin sensitivity (1/kg)")             # Choy 2016 Table 1

    # ----- beta-cell function and natural disease progression (Choy 2016 Eq. 7; Table 1) -----
    logitf_beta_cell_function_lost <- -0.446 ; label("Baseline beta-cell function, logit scale; B_baseline = expit(-b0) (unitless)")  # Choy 2016 Table 1; -0.446 -> 61% of normal
    slope_beta_cell_function <-  0.209 ; label("Rate of baseline beta-cell function decrease; logits (1/year)")                 # Choy 2016 Table 1

    # ----- Treatment effect on beta-cell function (Choy 2016 Eq. 8-10; Table 1) -----
    lefbmax <- log(0.171) ; label("Log maximal relative increase of beta-cell function during the EFB peak (unitless)")  # Choy 2016 Table 1
    sefbi   <- -3.69      ; label("Shape parameter for the logistic increase of the beta-cell treatment effect (unitless)")  # Choy 2016 Table 1
    sefbd   <-  8.05      ; label("Shape parameter for the logistic decrease of the beta-cell treatment effect (unitless)")  # Choy 2016 Table 1
    lefb50  <- log(190)   ; label("Log time at half of the EFB logistic decline (day)")                                      # Choy 2016 Table 1

    # ----- Weight-input treatment effects (Choy 2016 Eq. 2-3; Table 1) -----
    effect_diet_exercise <- 4.08 ; label("Effect of diet+exercise on weight input, % reduction; active for t > 0 (%)")     # Choy 2016 Table 1
    effect_placebo_weight_input  <- 2.28 ; label("Effect of placebo on weight input, % reduction; active for t > tTRT (%)")        # Choy 2016 Table 1
    slope_weight_input_regain <- 2.99 ; label("Counter-effect on weight input, increase; grows linearly with t (%/year)")       # Choy 2016 Table 1

    # ----- HbA1c model (Choy 2016 Eq. 13-17; Table 1) -----
    lkin_hba1c <- log(0.0129) ; label("Log rate constant for HbA1c-compartment production from FPG (%/day/(mmol/L))")  # Choy 2016 Table 1
    lkin_hba1c_fpg_independent       <- log(0.0709) ; label("Log residual HbA1c production rate independent of FPG (%/day)")                 # Choy 2016 Table 1
    scaleppg   <- 0.963       ; label("Scaling factor on PPG for t > 0 (unitless)")                                    # Choy 2016 Table 1
    lmtt       <- log(38.9)   ; label("Log mean transit time of the HbA1c transit chain (day)")                        # Choy 2016 Table 1

    # ----- Full IIV variance-covariance BLOCK(10) (Choy 2016 Appendix S2; NONMEM $OMEGA BLOCK(10)) -----
    # Row order matches NONMEM ETA(1)..ETA(10) and Appendix S2 rows 1..10:
    #   1: EFBMAX (exp), 2: B0 (add), 3: RB (add), 4: IS0 (add), 5: PPG (exp),
    #   6: SCALEIS (exp), 7: BLWT (exp), 8: EFDE (add), 9: EFP (add), 10: EFUP (add)
    etalefbmax + etalogitf_beta_cell_function_lost + etaslope_beta_cell_function + etais0 + etalkin_hba1c_fpg_independent + etalscaleefs + etalrbase_wt + etaeffect_diet_exercise + etaeffect_placebo_weight_input + etaslope_weight_input_regain ~ c(
      0.249,                                                                                     # Appendix S2 row 1 'EFBMAX' (exp; RSE 41.8%)
      -0.324,  1.4,                                                                              # Appendix S2 row 2 'B0' (add; RSE 15.3%)
       0.0981, -0.224,  0.21,                                                                    # Appendix S2 row 3 'RB' (add; RSE 36.6%)
       0.221,  -0.352,  0.105,  0.305,                                                           # Appendix S2 row 4 'IS0' (add; RSE 12.8%)
       0.0045, -0.0201, -0.0049, -0.0105, 0.0238,                                                # Appendix S2 row 5 'PPG' (exp; RSE 18.0%)
       0.168,  -0.292,  0.119,  0.244,  0.0205, 0.449,                                           # Appendix S2 row 6 'SCALEIS' (exp; RSE 23.4%)
       0.0393, -0.0374, 0.0125, 0.0338, -0.0045, 0.0233, 0.0213,                                 # Appendix S2 row 7 'BLWT' (exp; RSE 10.4%)
       0.0869,  2.15,  -0.988, -0.939,  0.0131, -1.05,  -0.178,  35.6,                           # Appendix S2 row 8 'EFDE' (add; RSE 57.8%)
       0.501,  -1.57,  -0.389,  0.883,  0.0168,  0.47,   0.0868, -15.7,  40.2,                   # Appendix S2 row 9 'EFP' (add; RSE 70.6%)
      -0.0115,  0.212, -1.42,  -0.0276, -0.0352, -1.35, -0.121,   12.8,  28.6,  74.4             # Appendix S2 row 10 'EFUP' (add; RSE 79.4%)
    )

    # ----- Independent IIV on EFB50 (Choy 2016 Appendix S2; NONMEM ETA(14)) -----
    etalefb50 ~ 0.122  # Appendix S2 row 11 'EFB50' (exp; RSE 22.8%)

    # ----- IIV on residual error SDs (Choy 2016 Appendix S2; NONMEM $OMEGA BLOCK(2) + ETA(13)) -----
    etaexpSd_FSI + etaexpSd_FPG ~ c(
      0.0991,          # Appendix S2 row 12 'RESFSI' (exp; RSE 32.6%)
      0.0404, 0.0656   # Appendix S2 row 13 'RESFPG' (exp; RSE 18.4%; cov(RESFSI, RESFPG) = 0.0404, r = 0.501)
    )
    etaexpSd_HbA1c ~ 0.026  # Appendix S2 row 14 'RESHBA' (exp; RSE 47.4%)

    # ----- Log-normal (transform-both-sides) residual error SDs (Choy 2016 Table 1; NONMEM THETA(13..16)) -----
    # NONMEM $ERROR uses Y = LOG(pred) + W * ERR(1) with $SIGMA 1 FIX, so
    # Table 1 reports the log-scale residual SD directly (not variance).
    expSd_WGT   <- 0.00919 ; label("Log-normal residual SD on weight (fraction)")  # Choy 2016 Table 1; NONMEM THETA(13)
    expSd_FSI   <- 0.262   ; label("Log-normal residual SD on FSI (fraction)")     # Choy 2016 Table 1; NONMEM THETA(14)
    expSd_FPG   <- 0.0688  ; label("Log-normal residual SD on FPG (fraction)")     # Choy 2016 Table 1; NONMEM THETA(15)
    expSd_HbA1c <- 0.0241  ; label("Log-normal residual SD on HbA1c (fraction)")   # Choy 2016 Table 1; NONMEM THETA(16)
  })

  model({
    # ===== Fixed structural / HOMA constants =====
    # tTRT: nominal start of active treatment phase = end of 6-week run-in.
    # Methods (Study design, p. 12): placebo run-in is 6 weeks (42 days).
    # In the NONMEM dataset, individual subjects had actual screening-to-
    # treatment intervals (column BSL); tTRT = 42 days is the nominal value.
    tTRT <- 42  # day

    # KinFSI/KoutFSI = 7.8 uIU/mL: fixed by the healthy-subject HOMA2
    # convention (FSI_SS = 7.8 uIU/mL at FPG_SS = 4.5 mmol/L when B = 1,
    # EFB = 1, IS = 1). Choy 2016 Methods p. 14; Appendix S1; NONMEM KIOI.
    KinKoutFSI <- 7.8

    # KinFPG/KoutFPG = 35.1 (mmol/L * uIU/mL): derived as
    # 4.5 mmol/L (healthy FPG_SS) * 7.8 uIU/mL (healthy FSI_SS) = 35.1.
    # Choy 2016 Methods p. 14; Appendix S1; NONMEM KIOG.
    KinKoutFPG <- 35.1

    # FPG floor below which fasting hepatic glucose output no longer
    # stimulates insulin secretion (HOMA convention; Choy 2016 p. 14;
    # Appendix S1; NONMEM THRESH = FPGSS - 1 = 3.5).
    FPG_floor <- 3.5  # mmol/L

    # ===== Individual parameters (NONMEM $PK) =====
    blwt_i       <- exp(lrbase_wt + etalrbase_wt)
    is0_i        <- is0 + etais0
    scaleefs_i   <- exp(lscaleefs + etalscaleefs)
    logitf_beta_cell_function_lost_i         <- logitf_beta_cell_function_lost + etalogitf_beta_cell_function_lost
    efbmax_i     <- exp(lefbmax + etalefbmax)
    efb50_i      <- exp(lefb50 + etalefb50)
    rb_i         <- slope_beta_cell_function + etaslope_beta_cell_function
    kin_hba1c_i  <- exp(lkin_hba1c)
    ppg_i        <- exp(lkin_hba1c_fpg_independent + etalkin_hba1c_fpg_independent)
    mtt_i        <- exp(lmtt)
    efde_i       <- effect_diet_exercise + etaeffect_diet_exercise
    efp_i        <- effect_placebo_weight_input  + etaeffect_placebo_weight_input
    efup_i       <- slope_weight_input_regain + etaslope_weight_input_regain

    # ===== Weight model (Eq. 1-4; NONMEM $PK/$DES) =====
    # EFW_t: net effect on weight input, normalised to 1 at t = 0.
    #   efde_i (% reduction) acts for t > 0 (D&E step; paper p. 13).
    #   efp_i  (% reduction) acts for t > tTRT (placebo step; paper p. 13, NONMEM OCC2).
    #   efup_i (%/year increase) grows linearly with t (time in days).
    efdeP_step <- (100 - efde_i * (t > 0) - efp_i * (t > tTRT)) / 100
    efup_t     <- (100 + efup_i * (t / 365)) / 100
    EFW_t      <- efup_t * efdeP_step

    # Weight turnover. At steady state with EFW_t = 1, weight = blwt_i.
    kout_wgt <- log(2) / t_half_wgt
    d/dt(weight) <- kout_wgt * (EFW_t * blwt_i - weight)
    weight(0)    <- blwt_i

    WGT  <- weight
    # Eq. 5 and NONMEM DWT = BLWT - A(1): positive dwgt = weight loss.
    dwgt <- blwt_i - weight

    # ===== Insulin sensitivity (Eq. 5-6; NONMEM $PK/$DES) =====
    # EFS = 1 + scaleefs * dwgt: weight loss (dwgt > 0) raises IS.
    EFS <- 1 + scaleefs_i * dwgt
    # IS_baseline uses the inverse logit convention of Choy 2016 (Methods p. 14;
    # NONMEM ISS0 = 1 / (1 + EXP(IS0))): IS_baseline = expit(-is0).
    # At is0 = 1.1 this gives 0.25 = 25% of normal, matching paper Results.
    IS_baseline <- expit(-is0_i)
    IS          <- IS_baseline * EFS

    # ===== beta-cell function and disease progression (Eq. 7; NONMEM $PK) =====
    # Natural logistic decline of beta-cell function: with rb > 0 the logit
    # grows over time and B decreases.
    B_logit <- logitf_beta_cell_function_lost_i + rb_i * (t / 365)
    B       <- expit(-B_logit)

    # ===== Treatment effect on beta-cell function (Eq. 8-10; NONMEM $PK) =====
    # Power-logistic (Hill-in-time) composite surge:
    #   EFBI = efbmax / (1 + (t / tTRT)^sefbi)  for t > 0 (sefbi < 0 -> rises to efbmax)
    #   EFBD = EFBI   / (1 + (t / efb50)^sefbd) for t > 0 (sefbd > 0 -> declines to 0)
    #   EFB  = 1 + EFBD (equals 1 at t = 0, peaks around day 105, returns to 1).
    EFBI <- 0
    if (t > 0) {
      EFBI <- efbmax_i / (1 + (t / tTRT)^sefbi)
    }
    EFBD <- 0
    if (t > 0) {
      EFBD <- EFBI / (1 + (t / efb50_i)^sefbd)
    }
    EFB <- 1 + EFBD

    # Combined beta-cell scaling for FSI production (NONMEM BNET).
    Beff <- B * EFB

    # ===== FSI-FPG homeostatic feedback (Eq. 11-12; Appendix S1 Eq. 1-6; NONMEM $DES) =====
    # Under the short-term steady-state assumption (dFSI/dt = dFPG/dt = 0):
    #   FSI^2 + b_quad * FSI + c_quad = 0, with
    #     b_quad = 3.5 * Beff * KinKoutFSI
    #     c_quad = -Beff * KinKoutFSI * KinKoutFPG / IS
    # Positive root gives FSI; FPG = KinKoutFPG / (IS * FSI).
    b_quad <- FPG_floor * Beff * KinKoutFSI
    c_quad <- -Beff * KinKoutFSI * KinKoutFPG / IS
    FSI    <- (-b_quad + sqrt(b_quad * b_quad - 4 * c_quad)) / 2
    FPG    <- KinKoutFPG / (IS * FSI)

    # ===== HbA1c transit chain (Eq. 13-17; NONMEM $PK/$DES) =====
    # Three transit compartments with shared kout = 3 / MTT. Total HbA1c is
    # the sum across compartments (Eq. 13). PPG contribution is scaled by
    # scaleppg for t > 0 (diet+exercise reduces the postprandial fraction).
    kout_hba1c <- 3 / mtt_i
    ppg_eff    <- ppg_i * (1 - (1 - scaleppg) * (t > 0))

    d/dt(transit1) <- (kin_hba1c_i * FPG + ppg_eff) - kout_hba1c * transit1
    d/dt(transit2) <- kout_hba1c * (transit1 - transit2)
    d/dt(transit3) <- kout_hba1c * (transit2 - transit3)

    # Steady-state initial conditions evaluated at t = 0 with baseline FPG
    # (EFB = 1, EFS = 1, B = expit(-b0_i)) and unscaled PPG (NONMEM A_0(4..6)).
    B_baseline_init <- expit(-logitf_beta_cell_function_lost_i)
    b_init <- FPG_floor * B_baseline_init * KinKoutFSI
    c_init <- -B_baseline_init * KinKoutFSI * KinKoutFPG / IS_baseline
    BLFSI  <- (-b_init + sqrt(b_init * b_init - 4 * c_init)) / 2
    BLFPG  <- KinKoutFPG / (IS_baseline * BLFSI)
    BLA1   <- (kin_hba1c_i * BLFPG + ppg_i) / kout_hba1c
    transit1(0) <- BLA1
    transit2(0) <- BLA1
    transit3(0) <- BLA1

    HbA1c <- transit1 + transit2 + transit3

    # ===== Individual residual error SDs and observations (NONMEM $PK/$ERROR) =====
    expSd_FSI_i   <- expSd_FSI   * exp(etaexpSd_FSI)
    expSd_FPG_i   <- expSd_FPG   * exp(etaexpSd_FPG)
    expSd_HbA1c_i <- expSd_HbA1c * exp(etaexpSd_HbA1c)

    WGT   ~ lnorm(expSd_WGT)
    FSI   ~ lnorm(expSd_FSI_i)
    FPG   ~ lnorm(expSd_FPG_i)
    HbA1c ~ lnorm(expSd_HbA1c_i)
  })
}
