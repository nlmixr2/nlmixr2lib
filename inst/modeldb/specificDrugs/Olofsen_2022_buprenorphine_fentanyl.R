Olofsen_2022_buprenorphine_fentanyl <- function() {
  description <- paste(
    "Integrated population PK/PD model of buprenorphine reduction of",
    "fentanyl-induced respiratory depression in opioid-naive volunteers and",
    "individuals with chronic high-dose opioid use (Olofsen 2022). Couples",
    "three-compartment intravenous PK models for buprenorphine (unsuffixed",
    "parent) and fentanyl (_fentanyl-suffixed) -- both allometrically scaled",
    "by body weight ((WT/70)^0.75 on clearances, (WT/70) on volumes) with",
    "interindividual and interoccasion variability -- to drug-specific",
    "biophase (effect-site) equilibration compartments and a competitive",
    "mu-opioid receptor association/dissociation model. Slow buprenorphine",
    "receptor binding follows d(RL_op)/dt = kon * effect * R - koff * RL_op",
    "with R = (1 - RL_op) / (1 + effect_fentanyl / ec50_fentanyl), while",
    "rapidly equilibrating fentanyl occupies",
    "fr = (1 - RL_op) * (effect_fentanyl / ec50_fentanyl) / (1 + effect_fentanyl / ec50_fentanyl).",
    "Isohypercapnic minute ventilation follows the linear transduction",
    "function vent_raw = e0 * (1 - imax * RL_op - imax_fentanyl * fr),",
    "floored at zero (apnea) as the simulation analogue of M3 censoring.",
    "Chronic opioid use (OPIOID_PATIENT_TYPE = 1) reduces buprenorphine",
    "association rate kon (0.085 vs 0.26 mL/(ng*min)), lowers buprenorphine",
    "intrinsic activity imax (0.48 vs 0.81), and shifts fentanyl potency",
    "ec50_fentanyl 3.3-fold higher (2.23 vs 0.68 ng/mL). Final Table 3",
    "Kalman-filter model parameters are encoded; rxode2 residual error",
    "combines measurement noise and stationary Ornstein-Uhlenbeck process",
    "noise into the pointwise marginal SD (temporal autocorrelation is not",
    "native to rxode2 and is demonstrated in the validation vignette)."
  )
  reference <- paste(
    "Olofsen E, Algera MH, Moss L, Dobbins RL, Groeneveld GJ, van Velzen M,",
    "Niesters M, Dahan A, Laffont CM.",
    "Modeling buprenorphine reduction of fentanyl-induced respiratory",
    "depression. JCI Insight. 2022;7(9):e156973.",
    "doi:10.1172/jci.insight.156973. PMID 35316224; PMCID PMC9090248."
  )
  vignette <- "Olofsen_2022_buprenorphine_fentanyl"
  paper_specific_parameters <- c(
    "lprocSd_vent"
  )

  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- c("central", "central_fentanyl")

  compartmentData <- list(
    central = list(
      analyte = "buprenorphine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "buprenorphine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "buprenorphine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect = list(
      analyte = "buprenorphine biophase (effect-site) concentration",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_fentanyl = list(
      analyte = "fentanyl",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_fentanyl = list(
      analyte = "fentanyl",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2_fentanyl = list(
      analyte = "fentanyl",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    effect_fentanyl = list(
      analyte = "fentanyl biophase (effect-site) concentration",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    RL_op = list(
      analyte = "fractional buprenorphine occupancy of the mu-opioid receptor pool",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight (allometric scaling of clearances and volumes for both drugs; reference 70 kg)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods, Pharmacokinetic model development: clearances (CL, Q2, Q3)",
        "scaled by (WT/70)^0.75 and volumes (V1, V2, V3) scaled by (WT/70)",
        "for both buprenorphine and fentanyl. Study doses were administered",
        "per 70 kg (Table 1)."
      ),
      source_name = "body weight"
    ),
    OPIOID_PATIENT_TYPE = list(
      description = "Opioid-use status selecting receptor kinetics and potency (0 = opioid-naive, 1 = chronic high-dose opioid use)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (opioid-naive)",
      notes = paste(
        "Table 3: chronic opioid use modifies buprenorphine association rate",
        "kON,B (0.26 -> 0.085 mL/(ng*min)), buprenorphine intrinsic activity",
        "alphaB (0.81 -> 0.48), and fentanyl potency C50,F (0.68 -> 2.23",
        "ng/mL). Encoded as log-scale shifts so OPIOID_PATIENT_TYPE = 1",
        "reproduces every chronic-use Table 3 typical value exactly."
      ),
      source_name = "opioid-use state"
    ),
    OCC = list(
      description = "Integer study occasion index (1-5) carrying PK/PD interoccasion variability and residual-noise scaling",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table 3 footnote: Occ1 = opioid-naive placebo + fentanyl; Occ2 =",
        "opioid-naive buprenorphine + fentanyl; Occ3 = opioid-naive",
        "buprenorphine only; Occ4 = chronic opioid use placebo + fentanyl;",
        "Occ5 = chronic opioid use buprenorphine + fentanyl. OCC = 1 uses",
        "the reference residual and process noise SDs (1.37 and 0.95 L/min);",
        "OCC in 2:5 scales them by 0.69 and 0.65, respectively. For a",
        "single-occasion simulation in chronic users, set OCC = 4 (placebo)",
        "or OCC = 5 (buprenorphine)."
      ),
      source_name = "Occ"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "18-55 years (inclusion: opioid-naive 18-45, mean 24; chronic users 18-55, mean 42)",
    bmi_range = "18-32 kg/m^2 (inclusion: opioid-naive 18-30; chronic users 18-32)",
    sex_female_pct = 54.5,
    race_ethnicity = NULL,
    disease_state = paste(
      "14 healthy nonsmoking opioid-naive volunteers (Part A: 7 men / 7",
      "women) and 8 individuals with chronic high-dose opioid use (Part B:",
      "3 men / 5 women; chronic pain n = 6, opioid use disorder n = 2;",
      "baseline opioid use 220 +/- 134 mg oral morphine equivalents/day for",
      "mean 7 years [range 3 months to 29 years], transitioned to mean 114",
      "mg/day [range 50-315 mg] oral oxycodone with last dose >= 15 h prior",
      "to each period)."
    ),
    dose_range = paste(
      "6-hour IV buprenorphine infusion (15-min load + 5.75-h maintenance)",
      "or placebo: opioid-naive 0.05/0.125 mg/70 kg load then 0.02/0.05",
      "mg/70 kg/h (targets 0.2 and 0.5 ng/mL); chronic users 0.25/0.5/1.25",
      "mg/70 kg load then 0.1/0.2/0.5 mg/70 kg/h (targets 1, 2, 5 ng/mL).",
      "Up to 4 escalating 90-second IV fentanyl infusions at t = 120, 180,",
      "240, 300 min: 0.075-0.35 mg/70 kg (opioid-naive) and 0.25-0.70",
      "mg/70 kg (chronic users); Table 1."
    ),
    regions = "The Netherlands (Leiden University Medical Center and Centre for Human Drug Research)",
    notes = paste(
      "Trialregister.nl NL7028 (March 2018 - January 2019). Sequential PK/PD",
      "analysis in NONMEM 7.4.4 (SAEM + IMP for PD with M3 censoring at",
      "zero ventilation and a Kalman filter for correlated 1-min",
      "ventilation noise). Isohypercapnic baseline ventilation was held at",
      ">= 20 L/min via end-tidal forcing (end-tidal O2 = 13.5 vol%).",
      "Buprenorphine and fentanyl PK did not differ between populations.",
      "Two opioid-naive volunteers completed Period 1 only (1 placebo, 1",
      "buprenorphine); 5 completed optional Period 3 (buprenorphine alone);",
      "all 8 chronic opioid users completed Periods 1 and 2 (Figure 1)."
    )
  )

  ini({
    # --- Buprenorphine 3-compartment PK (Table 2, Buprenorphine block) ---
    lvc <- log(5.6)
    label("Buprenorphine central volume V1 at 70 kg (L)") # Table 2: V1 = 5.6 +/- 1.6 L/70 kg (29% RSE)
    lvp <- log(6.4)
    label("Buprenorphine first peripheral volume V2 at 70 kg (L)") # Table 2: V2 = 6.4 +/- 0.82 L/70 kg (13% RSE)
    lvp2 <- log(130)
    label("Buprenorphine second peripheral volume V3 at 70 kg (L)") # Table 2: V3 = 130 +/- 6.4 L/70 kg (4.9% RSE)
    lcl <- log(1.3)
    label("Buprenorphine clearance CL at 70 kg (L/min)") # Table 2: CL = 1.3 +/- 0.055 L/min/70 kg (4.1% RSE)
    lq <- log(1.8)
    label("Buprenorphine intercompartmental clearance Q2 at 70 kg (L/min)") # Table 2: Q2 = 1.8 +/- 0.43 L/min/70 kg (24% RSE)
    lq2 <- log(1.4)
    label("Buprenorphine intercompartmental clearance Q3 at 70 kg (L/min)") # Table 2: Q3 = 1.4 +/- 0.093 L/min/70 kg (6.8% RSE)

    # --- Fentanyl 3-compartment PK (Table 2, Fentanyl block) ---
    lvc_fentanyl <- log(10.5)
    label("Fentanyl central volume V1 at 70 kg (L)") # Table 2: V1 = 10.5 +/- 1.5 L/70 kg (14% RSE)
    lvp_fentanyl <- log(14.4)
    label("Fentanyl first peripheral volume V2 at 70 kg (L)") # Table 2: V2 = 14.4 +/- 2.7 L/70 kg (18% RSE)
    lvp2_fentanyl <- log(166)
    label("Fentanyl second peripheral volume V3 at 70 kg (L)") # Table 2: V3 = 166 +/- 9.6 L/70 kg (5.8% RSE)
    lcl_fentanyl <- log(1.3)
    label("Fentanyl clearance CL at 70 kg (L/min)") # Table 2: CL = 1.3 +/- 0.080 L/min/70 kg (6.3% RSE)
    lq_fentanyl <- log(2.0)
    label("Fentanyl intercompartmental clearance Q2 at 70 kg (L/min)") # Table 2: Q2 = 2.0 +/- 0.29 L/min/70 kg (14% RSE)
    lq2_fentanyl <- log(2.3)
    label("Fentanyl intercompartmental clearance Q3 at 70 kg (L/min)") # Table 2: Q3 = 2.3 +/- 0.17 L/min/70 kg (7.6% RSE)

    # --- Allometric scaling exponents (Methods, Pharmacokinetic model development) ---
    cov_wt_cl <- fixed(0.75)
    label("Body-weight allometric exponent on clearances CL, Q2, Q3 for both drugs (unitless)") # Methods: exponents of 0.75 for clearances
    cov_wt_vc <- fixed(1)
    label("Body-weight allometric exponent on volumes V1, V2, V3 for both drugs (unitless)") # Methods: exponent of 1 for volumes of distribution

    # --- Integrated PD: receptor kinetics, biophase & transduction (Table 3, final Kalman-filter model) ---
    le0 <- log(20.2)
    label("Baseline isohypercapnic minute ventilation VB (L/min)") # Table 3: VB = 20.2 +/- 0.35 L/min (1.7% RSE)
    lkon <- log(0.26)
    label("Buprenorphine MOR association rate constant kON,B in opioid-naive subjects (mL/(ng*min))") # Table 3: kON,B opioid-naive = 0.26 +/- 0.023 (9.0% RSE)
    cov_opioid_kon <- log(0.085 / 0.26)
    label("Log fold-change in buprenorphine kON,B for chronic opioid use vs opioid-naive (unitless)") # Table 3: kON,B chronic = 0.085 +/- 0.0086 (10% RSE); log(0.085/0.26) = -1.1180
    lkoff <- log(0.019)
    label("Buprenorphine MOR dissociation rate constant kOFF,B (1/min)") # Table 3: kOFF,B = 0.019 +/- 0.0014 min-1 (7.5% RSE)
    lke0 <- log(0.0028)
    label("Buprenorphine plasma-effect-site equilibration rate constant ke0,B (1/min)") # Table 3: ke0,B = 0.0028 +/- 0.00020 min-1 (7.1% RSE)
    limax <- log(0.81)
    label("Buprenorphine intrinsic activity alphaB in opioid-naive subjects (unitless)") # Table 3: alphaB opioid-naive = 0.81 +/- 0.030 (3.7% RSE)
    cov_opioid_imax <- log(0.48 / 0.81)
    label("Log fold-change in buprenorphine alphaB for chronic opioid use vs opioid-naive (unitless)") # Table 3: alphaB chronic = 0.48 +/- 0.027 (5.6% RSE); log(0.48/0.81) = -0.5232
    lec50_fentanyl <- log(0.68)
    label("Fentanyl effect-site potency C50,F in opioid-naive subjects (ng/mL)") # Table 3: C50,F opioid-naive = 0.68 +/- 0.13 ng/mL (18% RSE)
    cov_opioid_ec50_fentanyl <- log(2.23 / 0.68)
    label("Log fold-change in fentanyl C50,F for chronic opioid use vs opioid-naive (unitless)") # Table 3: C50,F chronic = 2.23 +/- 0.53 ng/mL (24% RSE); log(2.23/0.68) = 1.1877
    limax_fentanyl <- fixed(log(1))
    label("Fentanyl intrinsic activity alphaF (unitless)") # Table 3: alphaF = FIXED to 1
    lke0_fentanyl <- log(0.10)
    label("Fentanyl plasma-effect-site equilibration rate constant ke0,F (1/min)") # Table 3: ke0,F = 0.10 +/- 0.024 min-1 (24% RSE)

    # --- Interindividual variability: PK (Table 2, omega^2 column) ---
    # Buprenorphine V1, V2, Q2 omega^2 were not estimable and fixed to zero ('-' in Table 2).
    etalvp2 ~ 0.029 # Table 2: buprenorphine omega^2 V3 = 0.029 (17% CV)
    etalcl ~ 0.028 # Table 2: buprenorphine omega^2 CL = 0.028 (17% CV)
    etalq2 ~ 0.041 # Table 2: buprenorphine omega^2 Q3 = 0.041 (20% CV)
    etalvc_fentanyl ~ 0.43 # Table 2: fentanyl omega^2 V1 = 0.43 (73% CV)
    etalvp_fentanyl ~ 0.52 # Table 2: fentanyl omega^2 V2 = 0.52 (82% CV)
    etalvp2_fentanyl ~ 0.058 # Table 2: fentanyl omega^2 V3 = 0.058 (25% CV)
    etalcl_fentanyl ~ 0.087 # Table 2: fentanyl omega^2 CL = 0.087 (30% CV)
    etalq_fentanyl ~ 0.39 # Table 2: fentanyl omega^2 Q2 = 0.39 (69% CV)
    etalq2_fentanyl ~ 0.098 # Table 2: fentanyl omega^2 Q3 = 0.098 (32% CV)

    # --- Interindividual variability: PD (Table 3, omega^2 column) ---
    # Table 3 holds omega^2 FIXED to 0.001 (3.2% CV) for SAEM MU-referenced parameters without estimable IIV.
    etale0 ~ fixed(0.001) # Table 3: VB omega^2 = 0.001 (3.2% CV)
    etalkon ~ fixed(0.001) # Table 3: kON,B omega^2 = 0.001 (3.2% CV)
    etalkoff ~ fixed(0.001) # Table 3: kOFF,B omega^2 = 0.001 (3.2% CV)
    etalke0 ~ fixed(0.001) # Table 3: ke0,B omega^2 = 0.001 (3.2% CV)
    etalimax ~ fixed(0.001) # Table 3: alphaB omega^2 = 0.001 (3.2% CV)
    etalec50_fentanyl ~ 0.37 # Table 3: C50,F omega^2 = 0.37 +/- 0.25 (67% CV)
    etalimax_fentanyl ~ fixed(0.001) # Table 3: alphaF omega^2 = 0.001 (3.2% CV)
    etalke0_fentanyl ~ 1.16 # Table 3: ke0,F omega^2 = 1.16 +/- 0.30 (148% CV)

    # --- Interoccasion variability across OCC = 1..5 (Tables 2 and 3, nu^2 column) ---
    # Occasions 2..5 fixed to the Occ1 variance per NONMEM $OMEGA BLOCK(1) SAME.
    etaiov_vc_1 ~ 0.50 # Table 2: buprenorphine nu^2 V1 = 0.50 +/- 0.25 (80% CV)
    etaiov_vc_2 ~ fixed(0.50) # shared occasion variance (NONMEM SAME)
    etaiov_vc_3 ~ fixed(0.50) # shared occasion variance (NONMEM SAME)
    etaiov_vc_4 ~ fixed(0.50) # shared occasion variance (NONMEM SAME)
    etaiov_vc_5 ~ fixed(0.50) # shared occasion variance (NONMEM SAME)

    etaiov_cl_1 ~ 0.0053 # Table 2: buprenorphine nu^2 CL = 0.0053 +/- 0.0030 (7.3% CV)
    etaiov_cl_2 ~ fixed(0.0053) # shared occasion variance (NONMEM SAME)
    etaiov_cl_3 ~ fixed(0.0053) # shared occasion variance (NONMEM SAME)
    etaiov_cl_4 ~ fixed(0.0053) # shared occasion variance (NONMEM SAME)
    etaiov_cl_5 ~ fixed(0.0053) # shared occasion variance (NONMEM SAME)

    etaiov_q2_1 ~ 0.036 # Table 2: buprenorphine nu^2 Q3 = 0.036 +/- 0.023 (19% CV)
    etaiov_q2_2 ~ fixed(0.036) # shared occasion variance (NONMEM SAME)
    etaiov_q2_3 ~ fixed(0.036) # shared occasion variance (NONMEM SAME)
    etaiov_q2_4 ~ fixed(0.036) # shared occasion variance (NONMEM SAME)
    etaiov_q2_5 ~ fixed(0.036) # shared occasion variance (NONMEM SAME)

    etaiov_vc_fentanyl_1 ~ 0.047 # Table 2: fentanyl nu^2 V1 = 0.047 +/- 0.020 (22% CV)
    etaiov_vc_fentanyl_2 ~ fixed(0.047) # shared occasion variance (NONMEM SAME)
    etaiov_vc_fentanyl_3 ~ fixed(0.047) # shared occasion variance (NONMEM SAME)
    etaiov_vc_fentanyl_4 ~ fixed(0.047) # shared occasion variance (NONMEM SAME)
    etaiov_vc_fentanyl_5 ~ fixed(0.047) # shared occasion variance (NONMEM SAME)

    etaiov_cl_fentanyl_1 ~ 0.0088 # Table 2: fentanyl nu^2 CL = 0.0088 +/- 0.0032 (9.4% CV)
    etaiov_cl_fentanyl_2 ~ fixed(0.0088) # shared occasion variance (NONMEM SAME)
    etaiov_cl_fentanyl_3 ~ fixed(0.0088) # shared occasion variance (NONMEM SAME)
    etaiov_cl_fentanyl_4 ~ fixed(0.0088) # shared occasion variance (NONMEM SAME)
    etaiov_cl_fentanyl_5 ~ fixed(0.0088) # shared occasion variance (NONMEM SAME)

    etaiov_q_fentanyl_1 ~ 0.022 # Table 2: fentanyl nu^2 Q2 = 0.022 +/- 0.018 (15% CV)
    etaiov_q_fentanyl_2 ~ fixed(0.022) # shared occasion variance (NONMEM SAME)
    etaiov_q_fentanyl_3 ~ fixed(0.022) # shared occasion variance (NONMEM SAME)
    etaiov_q_fentanyl_4 ~ fixed(0.022) # shared occasion variance (NONMEM SAME)
    etaiov_q_fentanyl_5 ~ fixed(0.022) # shared occasion variance (NONMEM SAME)

    etaiov_q2_fentanyl_1 ~ 0.018 # Table 2: fentanyl nu^2 Q3 = 0.018 +/- 0.0067 (14% CV)
    etaiov_q2_fentanyl_2 ~ fixed(0.018) # shared occasion variance (NONMEM SAME)
    etaiov_q2_fentanyl_3 ~ fixed(0.018) # shared occasion variance (NONMEM SAME)
    etaiov_q2_fentanyl_4 ~ fixed(0.018) # shared occasion variance (NONMEM SAME)
    etaiov_q2_fentanyl_5 ~ fixed(0.018) # shared occasion variance (NONMEM SAME)

    etaiov_e0_1 ~ 0.0064 # Table 3: VB nu^2 = 0.0064 +/- 0.0016 (8.0% CV)
    etaiov_e0_2 ~ fixed(0.0064) # shared occasion variance (NONMEM SAME)
    etaiov_e0_3 ~ fixed(0.0064) # shared occasion variance (NONMEM SAME)
    etaiov_e0_4 ~ fixed(0.0064) # shared occasion variance (NONMEM SAME)
    etaiov_e0_5 ~ fixed(0.0064) # shared occasion variance (NONMEM SAME)

    # --- Residual error & Kalman-filter process noise (Tables 2 and 3) ---
    expSd <- sqrt(0.019)
    label("Log-scale residual SD on buprenorphine plasma concentration (unitless)") # Table 2: buprenorphine log-additive sigma^2 = 0.019 +/- 0.0023; sqrt(0.019) = 0.1378
    expSd_fentanyl <- sqrt(0.021)
    label("Log-scale residual SD on fentanyl plasma concentration (unitless)") # Table 2: fentanyl log-additive sigma^2 = 0.021 +/- 0.0028; sqrt(0.021) = 0.1449

    addSd_vent <- 1.37
    label("Measurement residual error SD sigma on minute ventilation in Occ1 (L/min)") # Table 3: sigma Occ1 = 1.37 +/- 0.12 L/min (9.1% RSE)
    cov_occ_addSd_vent <- 0.69
    label("Multiplicative ratio of ventilation residual SD sigma for Occ2-5 vs Occ1 (unitless)") # Table 3: sigma Occ2-5/Occ1 = 0.69 +/- 0.063 (9.1% RSE)
    etaaddSd_vent ~ fixed(0.001) # Table 3: sigma omega^2 = 0.001 (3.2% CV)
    etaiov_addSd_vent_1 ~ 0.17 # Table 3: sigma nu^2 = 0.17 +/- 0.054 (44% CV)
    etaiov_addSd_vent_2 ~ fixed(0.17) # shared occasion variance (NONMEM SAME)
    etaiov_addSd_vent_3 ~ fixed(0.17) # shared occasion variance (NONMEM SAME)
    etaiov_addSd_vent_4 ~ fixed(0.17) # shared occasion variance (NONMEM SAME)
    etaiov_addSd_vent_5 ~ fixed(0.17) # shared occasion variance (NONMEM SAME)

    lprocSd_vent <- log(0.95)
    label("Kalman-filter parallel process noise SD sigma_nu in Occ1; per sqrt(min) (L/min)") # Table 3: sigma_nu Occ1 = 0.95 +/- 0.026 (2.8% RSE)
    cov_occ_procSd_vent <- 0.65
    label("Multiplicative ratio of process noise SD sigma_nu for Occ2-5 vs Occ1 (unitless)") # Table 3: sigma_nu Occ2-5/Occ1 = 0.65 +/- 0.024 (3.7% RSE)
    etalprocSd_vent ~ fixed(0.001) # Table 3: sigma_nu omega^2 = 0.001 (3.2% CV)
    etaiov_procSd_vent_1 ~ fixed(0.001) # Table 3: sigma_nu nu^2 = 0.001 (3.2% CV)
    etaiov_procSd_vent_2 ~ fixed(0.001) # shared occasion variance (NONMEM SAME)
    etaiov_procSd_vent_3 ~ fixed(0.001) # shared occasion variance (NONMEM SAME)
    etaiov_procSd_vent_4 ~ fixed(0.001) # shared occasion variance (NONMEM SAME)
    etaiov_procSd_vent_5 ~ fixed(0.001) # shared occasion variance (NONMEM SAME)

    ltime_constant_noise <- log(28.7)
    label("Kalman-filter process noise correlation time constant tau (min)") # Table 3: tau = 28.7 +/- 2.7 min (9.3% RSE)
    etaltime_constant_noise ~ fixed(0.001) # Table 3: tau omega^2 = 0.001 (3.2% CV)
  })

  model({
    # 1. Allometric weight scaling (70 kg reference) and occasion indicators
    wt_ratio <- WT / 70
    wt_cl <- wt_ratio^cov_wt_cl
    wt_v <- wt_ratio^cov_wt_vc

    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    occ_gt1 <- (OCC > 1)

    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3 +
      oc4 * etaiov_vc_4 + oc5 * etaiov_vc_5
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4 + oc5 * etaiov_cl_5
    iov_q2 <- oc1 * etaiov_q2_1 + oc2 * etaiov_q2_2 + oc3 * etaiov_q2_3 +
      oc4 * etaiov_q2_4 + oc5 * etaiov_q2_5

    iov_vc_fentanyl <- oc1 * etaiov_vc_fentanyl_1 + oc2 * etaiov_vc_fentanyl_2 +
      oc3 * etaiov_vc_fentanyl_3 + oc4 * etaiov_vc_fentanyl_4 + oc5 * etaiov_vc_fentanyl_5
    iov_cl_fentanyl <- oc1 * etaiov_cl_fentanyl_1 + oc2 * etaiov_cl_fentanyl_2 +
      oc3 * etaiov_cl_fentanyl_3 + oc4 * etaiov_cl_fentanyl_4 + oc5 * etaiov_cl_fentanyl_5
    iov_q_fentanyl <- oc1 * etaiov_q_fentanyl_1 + oc2 * etaiov_q_fentanyl_2 +
      oc3 * etaiov_q_fentanyl_3 + oc4 * etaiov_q_fentanyl_4 + oc5 * etaiov_q_fentanyl_5
    iov_q2_fentanyl <- oc1 * etaiov_q2_fentanyl_1 + oc2 * etaiov_q2_fentanyl_2 +
      oc3 * etaiov_q2_fentanyl_3 + oc4 * etaiov_q2_fentanyl_4 + oc5 * etaiov_q2_fentanyl_5

    iov_e0 <- oc1 * etaiov_e0_1 + oc2 * etaiov_e0_2 + oc3 * etaiov_e0_3 +
      oc4 * etaiov_e0_4 + oc5 * etaiov_e0_5
    iov_addSd_vent <- oc1 * etaiov_addSd_vent_1 + oc2 * etaiov_addSd_vent_2 +
      oc3 * etaiov_addSd_vent_3 + oc4 * etaiov_addSd_vent_4 + oc5 * etaiov_addSd_vent_5
    iov_procSd_vent <- oc1 * etaiov_procSd_vent_1 + oc2 * etaiov_procSd_vent_2 +
      oc3 * etaiov_procSd_vent_3 + oc4 * etaiov_procSd_vent_4 + oc5 * etaiov_procSd_vent_5

    # 2. Individual PK parameters (Table 2)
    vc <- exp(lvc + iov_vc) * wt_v
    vp <- exp(lvp) * wt_v
    vp2 <- exp(lvp2 + etalvp2) * wt_v
    cl <- exp(lcl + etalcl + iov_cl) * wt_cl
    q <- exp(lq) * wt_cl
    q2 <- exp(lq2 + etalq2 + iov_q2) * wt_cl

    vc_fentanyl <- exp(lvc_fentanyl + etalvc_fentanyl + iov_vc_fentanyl) * wt_v
    vp_fentanyl <- exp(lvp_fentanyl + etalvp_fentanyl) * wt_v
    vp2_fentanyl <- exp(lvp2_fentanyl + etalvp2_fentanyl) * wt_v
    cl_fentanyl <- exp(lcl_fentanyl + etalcl_fentanyl + iov_cl_fentanyl) * wt_cl
    q_fentanyl <- exp(lq_fentanyl + etalq_fentanyl + iov_q_fentanyl) * wt_cl
    q2_fentanyl <- exp(lq2_fentanyl + etalq2_fentanyl + iov_q2_fentanyl) * wt_cl

    # 3. Individual PD parameters (Table 3)
    e0 <- exp(le0 + etale0 + iov_e0)
    kon <- exp(lkon + etalkon + cov_opioid_kon * OPIOID_PATIENT_TYPE)
    koff <- exp(lkoff + etalkoff)
    ke0 <- exp(lke0 + etalke0)
    imax <- exp(limax + etalimax + cov_opioid_imax * OPIOID_PATIENT_TYPE)
    ec50_fentanyl <- exp(lec50_fentanyl + etalec50_fentanyl +
      cov_opioid_ec50_fentanyl * OPIOID_PATIENT_TYPE)
    imax_fentanyl <- exp(limax_fentanyl + etalimax_fentanyl)
    ke0_fentanyl <- exp(lke0_fentanyl + etalke0_fentanyl)

    # 4. Three-compartment IV disposition: buprenorphine (amounts in mg)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Plasma buprenorphine concentration (ng/mL): (mg / L) * 1000
    Cc <- central / vc * 1000

    # Buprenorphine biophase (effect-site) equilibration (ng/mL)
    d/dt(effect) <- ke0 * (Cc - effect)

    # 5. Three-compartment IV disposition: fentanyl (amounts in mg)
    kel_fentanyl <- cl_fentanyl / vc_fentanyl
    k12_fentanyl <- q_fentanyl / vc_fentanyl
    k21_fentanyl <- q_fentanyl / vp_fentanyl
    k13_fentanyl <- q2_fentanyl / vc_fentanyl
    k31_fentanyl <- q2_fentanyl / vp2_fentanyl

    d/dt(central_fentanyl) <- -(kel_fentanyl + k12_fentanyl + k13_fentanyl) * central_fentanyl +
      k21_fentanyl * peripheral1_fentanyl + k31_fentanyl * peripheral2_fentanyl
    d/dt(peripheral1_fentanyl) <- k12_fentanyl * central_fentanyl - k21_fentanyl * peripheral1_fentanyl
    d/dt(peripheral2_fentanyl) <- k13_fentanyl * central_fentanyl - k31_fentanyl * peripheral2_fentanyl

    # Plasma fentanyl concentration (ng/mL): (mg / L) * 1000
    Cc_fentanyl <- central_fentanyl / vc_fentanyl * 1000

    # Fentanyl biophase (effect-site) equilibration (ng/mL)
    d/dt(effect_fentanyl) <- ke0_fentanyl * (Cc_fentanyl - effect_fentanyl)

    # 6. Competitive MOR binding (Methods, PK/PD model development; Figure 5)
    # Quasi-steady-state fentanyl occupancy with R_tot = [R] + [BR] + [FR] = 1:
    #   [R]  = (1 - RL_op) / (1 + effect_fentanyl / ec50_fentanyl)
    #   [FR] = (1 - RL_op) * (effect_fentanyl / ec50_fentanyl) / (1 + effect_fentanyl / ec50_fentanyl)
    fent_ratio <- effect_fentanyl / ec50_fentanyl
    target_unbound <- (1 - RL_op) / (1 + fent_ratio)
    fr <- (1 - RL_op) * fent_ratio / (1 + fent_ratio)
    d/dt(RL_op) <- kon * effect * target_unbound - koff * RL_op

    # 7. Linear transduction to isohypercapnic minute ventilation (L/min)
    # Floored at zero (apnea) as the simulation analogue of M3 censoring.
    vent_raw <- e0 * (1 - imax * RL_op - imax_fentanyl * fr)
    vent <- vent_raw * (vent_raw > 0)

    # 8. Observation error models
    # Kalman-filter parallel process noise follows the Ornstein-Uhlenbeck SDE
    # dw = -(1/tau)*w*dt + sigma_nu*dW with stationary variance sigma_nu^2 * tau / 2.
    # Because rxode2 observation noise is independent across records, sd_vent
    # combines measurement error and stationary process-noise variances to match
    # the marginal pointwise spread; temporal autocorrelation is simulated
    # explicitly in the validation vignette.
    sigma_vent <- addSd_vent * (1 + (cov_occ_addSd_vent - 1) * occ_gt1) *
      exp(etaaddSd_vent + iov_addSd_vent)
    sigma_nu_vent <- exp(lprocSd_vent + etalprocSd_vent + iov_procSd_vent) *
      (1 + (cov_occ_procSd_vent - 1) * occ_gt1)
    time_constant_noise <- exp(ltime_constant_noise + etaltime_constant_noise)
    sd_vent <- sqrt(sigma_vent^2 + sigma_nu_vent^2 * time_constant_noise / 2)

    Cc ~ lnorm(expSd)
    Cc_fentanyl ~ lnorm(expSd_fentanyl)
    vent ~ add(sd_vent)
  })
}
