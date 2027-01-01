Saito_2020_ipragliflozin_hba1c <- function() {
  description <- paste(
    "Empirical disease-progression and delayed Emax pharmacodynamic model",
    "for the 52-week time course of hemoglobin A1c (HbA1c) following",
    "once-daily oral ipragliflozin or placebo in Japanese adults with type 2",
    "diabetes mellitus (Saito 2020). Drug effect is driven by predicted",
    "change from baseline in 24 h urinary glucose excretion (delta UGE24h),",
    "computed inline via the fixed Saito 2019 UGE exposure-response equations",
    "from steady-state ipragliflozin AUC24h (AUC_IPRA), baseline FPG, and",
    "absolute GFR (CRCL), scaled linearly over the 52-week assessment window",
    "(t / 52; calibrated for 0-52 weeks). Disease progression combines an",
    "early exponential rise and a linear long-term slope. Companion FPG model",
    "from the same paper: Saito_2020_ipragliflozin_fpg; upstream popPK and",
    "UGE models: Saito_2019_ipragliflozin and Saito_2019_ipragliflozin_uge."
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
    concentration = "% (HbA1c NGSP; observation output, not a drug concentration)",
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
        "effect so only baseline HbA1c plus disease progression remains."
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
        "$PRED). Enters the fixed Saito 2019 UGE submodel through",
        "(FPG / 100)^1.37 and the FAC = FPG x CRCL <= 18000 threshold."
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
    ),
    HBA1C = list(
      description = "Baseline glycated hemoglobin (HbA1c, NGSP; time-fixed per subject)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject baseline HbA1c in NGSP % (HBA1CB in Saito 2020 Supplement",
        "NONMEM $PRED). Sets the response baseline BASE = HBA1C and scales",
        "HbA1c Emax as (HBA1C / 7.9)^3.36. Units: NGSP."
      ),
      source_name = "HBA1CB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 589L,
    n_studies = 3L,
    n_observations = 2674L,
    studies = paste(
      "Model development: phase II/III studies D (NCT00621868, 12 weeks,",
      "placebo/12.5/25/50/100 mg q.d.), E (NCT01057628, 16 weeks,",
      "placebo/50 mg q.d.), and F (NCT01054092, 52 weeks, 50 mg q.d. with",
      "escalation; dose-escalated patients excluded from model building),",
      "contributing 2674 HbA1c records from 589 patients after removing 131",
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
    hba1c_range = "6.7-11.4% NGSP (Studies D-F, mean 8.22, SD 0.82); 5.8-14.0% (Total B-G, mean 8.08, SD 0.87) (Table 2)",
    fpg_range = "96-342 mg/dL (Studies D-F, mean 175.2, SD 38.0); 73-342 mg/dL (Total B-G, mean 168.3, SD 37.9) (Table 2)",
    renal_function = "Absolute GFR 50.5-175.4 mL/min (Studies D-F, mean 90.18, SD 21.65); 24.1-181.5 mL/min (Total B-G, mean 84.46, SD 23.91) (Table 2)",
    notes = "Demographics from Saito 2020 Table 2 (Studies D-F enrolled n = 670: 534 active, 136 placebo, 34.2% female; 589 retained after excluding dose-escalated patients; Total B-G n = 887: 695 active, 192 placebo, 31.7% female)."
  )

  ini({
    # -------------------------------------------------------------------------
    # HbA1c drug-effect and disease-progression parameters (Saito 2020 ESM Table
    # S2, final estimates; structural equations in main text Results 'Models
    # for HbA1c' and ESM p. 3 NONMEM $PRED).
    # -------------------------------------------------------------------------
    lec50 <- log(24.1)
    label("Effective delta UGE24h giving half-maximal HbA1c reduction, EC50 (g/24 h)") # ESM Table S2 'EC50 (g/24h)' = 24.1 (RSE 11.9%)
    lemax <- log(1.56)
    label("Maximum HbA1c reduction Emax at reference baseline HbA1c 7.9% (%)") # ESM Table S2 'Emax (%)' = 1.56 (RSE 9.40%)
    cov_hba1c_emax <- 3.36
    label("Power exponent of baseline HbA1c (ref 7.9%) on Emax (unitless)") # ESM Table S2 'HBA1CB effect on Emax' = 3.36 (RSE 13.8%)

    # Bare linear scale because DP carries an additive eta (DP_i = DP + eta_DP)
    # and individual early progression can be negative or positive.
    pmax <- 0.0229
    label("Asymptotic exponential disease-progression rise in HbA1c, DP (%)") # ESM Table S2 'DP (%)' = 0.0229 (RSE 795%)
    lkplacebo <- log(0.0708)
    label("Exponential disease-progression rate constant K for HbA1c (1/week)") # ESM Table S2 'K (1/week)' = 0.0708 (RSE 22.2%)
    slope_placebo <- 0.0123
    label("Linear long-term disease-progression slope SL for HbA1c (%/week)") # ESM Table S2 'SL (1/week)' = 0.0123 (RSE 15.1%); Discussion clarifies '0.0123% per week (0.64% per year)'

    # -------------------------------------------------------------------------
    # Upstream Saito 2019 UGE exposure-response constants embedded in ESM p. 3
    # NONMEM $PRED (UMAX in mg/24 h divided by 1000 -> g/24 h; see
    # Saito_2019_ipragliflozin_uge).
    # -------------------------------------------------------------------------
    lemax_uge <- fixed(log(72.3))
    label("Maximal delta UGE24h at FPG 100 mg/dL and GFR 90 mL/min when FAC <= 18000, from Saito 2019 (g/24 h)") # ESM p. 3 NONMEM $PRED UMAX = 72300 mg/24 h -> 72.3 g/24 h
    lumax_hifac <- fixed(log(107))
    label("Constant maximal delta UGE24h when FAC > 18000, from Saito 2019 (g/24 h)") # ESM p. 3 NONMEM $PRED UMAX = 107000 mg/24 h -> 107 g/24 h
    luec50 <- fixed(log(1590))
    label("Ipragliflozin AUC24h giving half-maximal delta UGE24h, from Saito 2019 (ng*h/mL)") # ESM p. 3 NONMEM $PRED UEC50 = 1590
    cov_fpg_emax_uge <- fixed(1.37)
    label("Power exponent of baseline FPG (ref 100 mg/dL) on UGE Emax, from Saito 2019 (unitless)") # ESM p. 3 NONMEM $PRED (FPGB/100)**1.37
    cov_crcl_emax_uge <- fixed(0.623)
    label("Power exponent of baseline GFR (ref 90 mL/min) on UGE Emax, from Saito 2019 (unitless)") # ESM p. 3 NONMEM $PRED (GFR/90)**0.623

    # -------------------------------------------------------------------------
    # Inter-individual variability (ESM Table S2 and ESM p. 3 diagonal $OMEGA).
    # ESM p. 3 $OMEGA fixes omega-Emax to 0 FIX and Table S2 omits it, so no
    # Emax random effect is included. etalec50 is exponential on EC50; etapmax
    # is additive on DP (%); etalkpbo is exponential on K.
    # -------------------------------------------------------------------------
    etalec50 ~ 0.593 # ESM Table S2 'omega2: EC50' = 0.593 (CV 90.0%)
    etapmax ~ 0.404 # ESM Table S2 'omega2: DP' = 0.404 (SD 0.636 %)
    etalkplacebo ~ 1.10 # ESM Table S2 'omega2: K' = 1.10 (CV 142%)

    # -------------------------------------------------------------------------
    # Residual error. ESM p. 3 NONMEM $PRED sets PROP = SQRT(SIGMA(1,1)),
    # W = PROP * IPRED, Y = IPRED + W * EPS(1) with estimated $SIGMA = 0.0235
    # (NOT 1 FIX), so Var(Y | IPRED) = (SIGMA(1,1) * IPRED)^2 and the fitted
    # proportional residual SD is 0.0235 (2.35% CV). ESM Table S2 and the main
    # text instead print sqrt(0.0235) = 15.3%, but ESM Figure S2 (OBS vs IPRED
    # and |IWRES| vs IPRED around 0.11 ~= sqrt(2/pi) * sqrt(0.0235)), Figure S4,
    # and main Figure 2 confirm the NONMEM code value 0.0235 was fitted.
    # -------------------------------------------------------------------------
    propSd <- 0.0235
    label("Proportional residual error SD on HbA1c (fraction)") # ESM p. 3 NONMEM $PRED Y = IPRED + SQRT(SIGMA(1,1))*IPRED*EPS(1) with ESM Table S2 SIGMA(1,1) = 0.0235 (RSE 3.34%)
  })

  model({
    # Fixed Saito 2019 UGE exposure-response submodel (ESM p. 3 NONMEM $PRED).
    # Evaluated in g/24 h directly (equivalent to NONMEM UGED / 1000).
    fac <- FPG * CRCL
    emax_uge <- exp(lemax_uge) * (FPG / 100)^cov_fpg_emax_uge * (CRCL / 90)^cov_crcl_emax_uge
    if (fac > 18000) {
      emax_uge <- exp(lumax_hifac)
    }
    uec50 <- exp(luec50)
    uged <- emax_uge * AUC_IPRA / (uec50 + AUC_IPRA)

    # Linear effect-compartment delay over the 52-week assessment period
    # (ESM p. 3 NONMEM $PRED: CE = (UGED / 1000) * VISIT / 52).
    ce <- uged * t / 52

    # Individual drug-effect and disease-progression parameters.
    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax) * (HBA1C / 7.9)^cov_hba1c_emax
    de <- emax * ce / (ce + ec50)

    dp <- pmax + etapmax
    kplacebo <- exp(lkplacebo + etalkplacebo)
    st <- dp * (1 - exp(-kplacebo * t)) + slope_placebo * t

    # Predicted hemoglobin A1c (% NGSP).
    Hba1c <- HBA1C + st - de
    Hba1c ~ prop(propSd)
  })
}
