Saito_2020_ipragliflozin_fpg <- function() {
  description <- paste(
    "Empirical disease-progression and delayed Emax pharmacodynamic model",
    "for the 52-week time course of fasting plasma glucose (FPG) following",
    "once-daily oral ipragliflozin or placebo in Japanese adults with type 2",
    "diabetes mellitus (Saito 2020). Drug effect is driven by predicted",
    "change from baseline in 24 h urinary glucose excretion (delta UGE24h),",
    "computed inline via the fixed Saito 2019 UGE exposure-response equations",
    "from steady-state ipragliflozin AUC24h (AUC_IPRA), baseline FPG, and",
    "absolute GFR (CRCL), passed through an exponential equilibration delay",
    "normalized to 52 weeks. Companion HbA1c model from the same paper:",
    "Saito_2020_ipragliflozin_hba1c; upstream popPK and UGE models:",
    "Saito_2019_ipragliflozin and Saito_2019_ipragliflozin_uge."
  )
  reference <- paste(
    "Saito M, Kaibara A, Kadokura T, Toyoshima J, Yoshida S, Kazuta K,",
    "Ueyama E. Model-based Prediction of the Long-term Glucose-Lowering",
    "Effects of Ipragliflozin, a Selective Sodium-Glucose Cotransporter 2",
    "(SGLT2) Inhibitor, in Patients with Type 2 Diabetes Mellitus.",
    "Diabetes Ther. 2020;11(4):951-964. doi:10.1007/s13300-020-00785-2.",
    "Upstream ipragliflozin popPK and 24 h UGE exposure-response model from",
    "Saito M, Kaibara A, Kadokura T, Toyoshima J, Yoshida S, Kazuta K,",
    "Ueyama E. Br J Clin Pharmacol. 2019;85(8):1808-1819.",
    "doi:10.1111/bcp.13972; see modellib('Saito_2019_ipragliflozin') and",
    "modellib('Saito_2019_ipragliflozin_uge')."
  )
  vignette <- "Saito_2020_ipragliflozin"
  paper_specific_parameters <- c("luec50", "lumax_hifac")
  units <- list(
    time = "week",
    dosing = "n/a (no dosing events; steady-state ipragliflozin exposure enters as the AUC_IPRA covariate)",
    concentration = "mg/dL (fasting plasma glucose; observation output, not a drug concentration)",
    AUC_IPRA = "ng*h/mL"
  )

  covariateData <- list(
    AUC_IPRA = list(
      description = "Individual steady-state ipragliflozin plasma AUC over 24 h (AUC24h)",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Predicted steady-state AUC24h from the companion popPK model",
        "Saito_2019_ipragliflozin: AUC_IPRA = 1000 x dose (mg) / CL/F (L/h).",
        "Set AUC_IPRA = 0 for placebo, which gives zero UGE and zero drug",
        "effect so only baseline FPG plus disease progression remains."
      ),
      source_name = "AUC"
    ),
    FPG = list(
      description = "Baseline fasting plasma glucose (time-fixed per subject)",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject baseline FPG (FPGB in Saito 2020 Supplement NONMEM",
        "$PRED). Sets the response baseline BASE = FPG, scales FPG Emax as",
        "(FPG / 162)^2.52, and enters the fixed Saito 2019 UGE submodel",
        "through (FPG / 100)^1.37 and the FAC = FPG x CRCL <= 18000 threshold."
      ),
      source_name = "FPGB"
    ),
    CRCL = list(
      description = "Absolute baseline glomerular filtration rate: Japanese-modified MDRD eGFR de-normalised by individual Du Bois body surface area",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline GFR in mL/min, NOT BSA-normalised: Saito 2020 Table 2",
        "footnote b states 'eGFR values were corrected with individual BSA",
        "values' (same convention as Saito 2019: supply eGFR x BSA / 1.73).",
        "Enters the fixed Saito 2019 UGE submodel through (CRCL / 90)^0.623",
        "and the FAC = FPG x CRCL <= 18000 threshold."
      ),
      source_name = "GFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 589L,
    n_studies = 3L,
    n_observations = 3021L,
    studies = paste(
      "Model development: phase II/III studies D (NCT00621868, 12 weeks,",
      "placebo/12.5/25/50/100 mg q.d.), E (NCT01057628, 16 weeks,",
      "placebo/50 mg q.d.), and F (NCT01054092, 52 weeks, 50 mg q.d. with",
      "escalation; dose-escalated patients excluded from model building),",
      "contributing 3021 FPG records from 589 patients after removing 131",
      "outlier records. External validation: study G (NCT01316094, 52 weeks,",
      "renal impairment, n = 164). Long-term simulation cohort: all 887 T2DM",
      "patients across studies B-G (Table 1 and Table 2)."
    ),
    age_range = "26-86 years (Studies D-F mean 57.3, SD 10.3; Total B-G mean 58.7, SD 10.1; Table 2)",
    weight_range = "43.7-128.0 kg (Studies D-F mean 68.06, SD 12.31; Total B-G 41.5-128.0 kg; Table 2)",
    sex_female_pct = 34.2,
    race_ethnicity = "Japanese",
    disease_state = "Type 2 diabetes mellitus; normal renal function to moderate renal impairment (eGFR >= 30 mL/min/1.73 m^2)",
    dose_range = "Placebo or ipragliflozin 12.5, 25, 50, or 100 mg orally once daily for 12-52 weeks",
    regions = "Japan",
    fpg_range = "96-342 mg/dL (Studies D-F, mean 175.2, SD 38.0); 73-342 mg/dL (Total B-G, mean 168.3, SD 37.9) (Table 2)",
    renal_function = "Absolute GFR 50.5-175.4 mL/min (Studies D-F, mean 90.18, SD 21.65); 24.1-181.5 mL/min (Total B-G, mean 84.46, SD 23.91) (Table 2)",
    notes = "Demographics from Saito 2020 Table 2 (Studies D-F enrolled n = 670: 534 active, 136 placebo, 34.2% female; 589 retained after excluding dose-escalated patients; Total B-G n = 887: 695 active, 192 placebo, 31.7% female)."
  )

  ini({
    # -------------------------------------------------------------------------
    # FPG drug-effect and disease-progression parameters (Saito 2020 ESM Table
    # S1, final estimates; structural equations in main text Results 'Models
    # for FPG' and ESM p. 2 NONMEM $PRED).
    # -------------------------------------------------------------------------
    lec50 <- log(39.4)
    label("Effective delta UGE24h giving half-maximal FPG reduction, EC50 (g/24 h)") # ESM Table S1 'EC50 (g/24h)' = 39.4 (RSE 21.4%)
    lemax <- log(45.3)
    label("Maximum FPG reduction Emax at reference baseline FPG 162 mg/dL (mg/dL)") # ESM Table S1 'Emax (mg/dL)' = 45.3 (RSE 8.30%)
    cov_fpg_emax <- 2.52
    label("Power exponent of baseline FPG (ref 162 mg/dL) on Emax (unitless)") # ESM Table S1 'FPGB effect on Emax' = 2.52 (RSE 5.30%)
    lke0 <- log(0.283)
    label("Effect-compartment equilibration rate constant keq for FPG delay (1/week)") # ESM Table S1 'keq (1/week)' = 0.283 (RSE 14.5%)

    # Bare linear scale because DP carries an additive eta (DP_i = DP + eta_DP)
    # and individual disease progression can be negative or positive.
    pmax <- 5.48
    label("Asymptotic exponential disease-progression rise in FPG, DP (mg/dL)") # ESM Table S1 'DP (mg/dL)' = 5.48 (RSE 28.5%)
    lkplacebo <- log(0.553)
    label("Exponential disease-progression rate constant K for FPG (1/week)") # ESM Table S1 'K (1/week)' = 0.553 (RSE 32.7%)

    # -------------------------------------------------------------------------
    # Upstream Saito 2019 UGE exposure-response constants embedded in ESM p. 2
    # NONMEM $PRED (UMAX in mg/24 h divided by 1000 -> g/24 h; see
    # Saito_2019_ipragliflozin_uge).
    # -------------------------------------------------------------------------
    lemax_uge <- fixed(log(72.3))
    label("Maximal delta UGE24h at FPG 100 mg/dL and GFR 90 mL/min when FAC <= 18000, from Saito 2019 (g/24 h)") # ESM p. 2 NONMEM $PRED UMAX = 72300 mg/24 h -> 72.3 g/24 h
    lumax_hifac <- fixed(log(107))
    label("Constant maximal delta UGE24h when FAC > 18000, from Saito 2019 (g/24 h)") # ESM p. 2 NONMEM $PRED UMAX = 107000 mg/24 h -> 107 g/24 h
    luec50 <- fixed(log(1590))
    label("Ipragliflozin AUC24h giving half-maximal delta UGE24h, from Saito 2019 (ng*h/mL)") # ESM p. 2 NONMEM $PRED UEC50 = 1590
    cov_fpg_emax_uge <- fixed(1.37)
    label("Power exponent of baseline FPG (ref 100 mg/dL) on UGE Emax, from Saito 2019 (unitless)") # ESM p. 2 NONMEM $PRED (FPGB/100)**1.37
    cov_crcl_emax_uge <- fixed(0.623)
    label("Power exponent of baseline GFR (ref 90 mL/min) on UGE Emax, from Saito 2019 (unitless)") # ESM p. 2 NONMEM $PRED (GFR/90)**0.623

    # -------------------------------------------------------------------------
    # Inter-individual variability (ESM Table S1 and ESM p. 2 $OMEGA BLOCK(2) +
    # diagonal $OMEGA). etalec50 is exponential on EC50; etapmax is additive on
    # DP (mg/dL); etalkpbo is exponential on K.
    # -------------------------------------------------------------------------
    etalec50 + etapmax ~ c(
      2.16,
      -14.8, 280
    ) # ESM Table S1 'omega2: EC50' = 2.16 (CV 277%), 'Covariance (EC50, DP)' = -14.8 (R = -0.602), 'omega2: DP' = 280 (SD 16.7 mg/dL)
    etalkplacebo ~ 0.816 # ESM Table S1 'omega2: K' = 0.816 (CV 112%)

    # -------------------------------------------------------------------------
    # Residual error. ESM p. 2 NONMEM $PRED sets PROP = SQRT(SIGMA(1,1)),
    # W = PROP * IPRED, Y = IPRED + W * EPS(1) with estimated $SIGMA = 0.0795
    # (NOT 1 FIX), so Var(Y | IPRED) = (SIGMA(1,1) * IPRED)^2 and the fitted
    # proportional residual SD is 0.0795 (7.95% CV). ESM Table S1 and the main
    # text instead print sqrt(0.0795) = 28.2%, but ESM Figure S1 (OBS vs IPRED
    # and |IWRES| vs IPRED around 0.20 ~= sqrt(2/pi) * sqrt(0.0795)), Figure S3,
    # and main Figure 2 confirm the NONMEM code value 0.0795 was fitted.
    # -------------------------------------------------------------------------
    propSd <- 0.0795
    label("Proportional residual error SD on FPG (fraction)") # ESM p. 2 NONMEM $PRED Y = IPRED + SQRT(SIGMA(1,1))*IPRED*EPS(1) with ESM Table S1 SIGMA(1,1) = 0.0795 (RSE 2.2%)
  })

  model({
    # Fixed Saito 2019 UGE exposure-response submodel (ESM p. 2 NONMEM $PRED).
    # Evaluated in g/24 h directly (equivalent to NONMEM UGED / 1000).
    fac <- FPG * CRCL
    emax_uge <- exp(lemax_uge) * (FPG / 100)^cov_fpg_emax_uge * (CRCL / 90)^cov_crcl_emax_uge
    if (fac > 18000) {
      emax_uge <- exp(lumax_hifac)
    }
    uec50 <- exp(luec50)
    uged <- emax_uge * AUC_IPRA / (uec50 + AUC_IPRA)

    # Effect-compartment equilibration delay normalized to T = 52 weeks.
    ke0 <- exp(lke0)
    ce <- uged * (1 - exp(-ke0 * t)) / (1 - exp(-ke0 * 52))

    # Individual drug-effect and disease-progression parameters.
    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax) * (FPG / 162)^cov_fpg_emax
    de <- emax * ce / (ce + ec50)

    dp <- pmax + etapmax
    kplacebo <- exp(lkplacebo + etalkplacebo)
    st <- dp * (1 - exp(-kplacebo * t))

    # Predicted fasting plasma glucose (mg/dL).
    fpg <- FPG + st - de
    fpg ~ prop(propSd)
  })
}
