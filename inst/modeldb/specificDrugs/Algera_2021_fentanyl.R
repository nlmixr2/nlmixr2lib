Algera_2021_fentanyl <- function() {
  description <- paste(
    "Three-compartment intravenous fentanyl population PK coupled to a",
    "biophase (effect-site) equilibration model and an inhibitory Emax",
    "model of isohypercapnic minute ventilation, quantifying tolerance to",
    "opioid-induced respiratory depression (Algera 2021). Fentanyl plasma",
    "concentration Cc (ng/mL) drives an effect compartment that equilibrates",
    "with the plasma-effect-site half-life t1/2ke0 (17.2 min); the",
    "effect-site concentration drives receptor occupancy RF = CE/(CE + C50)",
    "and minute ventilation vent = VB * (1 - alpha * RF). The source symbol",
    "alpha (combining receptor reserve and intrinsic ligand activity) is the",
    "inhibitory Imax of the ventilation model, fixed to a typical value of 1",
    "but allowed to exceed 1 in individual subjects (so ventilation can fall",
    "to zero = apnea). Opioid-tolerance status (OPIOID_PATIENT_TYPE: 0 =",
    "opioid-naive, 1 = chronic high-dose opioid user) multiplies C50, giving",
    "a 4.3-fold lower sensitivity in chronic users (C50 0.42 vs 1.82 ng/mL).",
    "Allometric scaling: CL and inter-compartmental clearances on (WT/70)^",
    "0.75, volumes on (WT/70). PK includes interoccasion variability on V1,",
    "CL, Q2 and Q3 across the two fentanyl challenge sessions."
  )
  reference <- paste(
    "Algera MH, Olofsen E, Moss L, Dobbins RL, Niesters M, van Velzen M,",
    "Groeneveld GJ, Heuberger J, Laffont CM, Dahan A.",
    "Tolerance to Opioid-Induced Respiratory Depression in Chronic",
    "High-Dose Opioid Users: A Model-Based Comparison With Opioid-Naive",
    "Individuals. Clin Pharmacol Ther. 2021;109(3):637-645.",
    "doi:10.1002/cpt.2027. PMID 32865832."
  )
  vignette <- "Algera_2021_fentanyl"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "fentanyl", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight (allometric scaling of clearances and volumes; reference 70 kg)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Methods, Population PK analysis: CL = CL_TV * (WT/70)^0.75 for",
        "clearance and inter-compartmental clearances, and V = V_TV *",
        "(WT/70) for all compartment volumes. Reference weight 70 kg. Cohort",
        "mean weight 72 +/- 4 kg (opioid-naive) and 77 +/- 11 kg (chronic",
        "users)."
      ),
      source_name = "weight"
    ),
    OPIOID_PATIENT_TYPE = list(
      description = "Opioid-tolerance status selecting the ventilatory-sensitivity C50 (0 = opioid-naive, 1 = chronic high-dose opioid user)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (opioid-naive)",
      notes = paste(
        "Table 2: C50 = 0.42 ng/mL in opioid-naive individuals (reference)",
        "and 1.82 ng/mL in chronic opioid users, a 4.3-fold lower",
        "sensitivity. Encoded as a multiplicative covariate on C50:",
        "ec50 = exp(lec50 + cov_opioid_ec50 * OPIOID_PATIENT_TYPE) so that",
        "OPIOID_PATIENT_TYPE = 1 reproduces 1.82 ng/mL exactly",
        "(cov_opioid_ec50 = log(1.82/0.42)). The same interindividual",
        "variability (omega^2 = 0.620) applies to both groups."
      ),
      source_name = "opioid-naive vs chronic opioid user"
    ),
    OCC = list(
      description = "Integer PK sampling-occasion index (1 or 2) carrying the between-occasion variability on V1, CL, Q2 and Q3",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Methods, Population PK/PD analyses: the PK analysis pooled data",
        "from both the placebo and buprenorphine sessions, allowing",
        "interoccasion variability (Table 2, nu^2 column) to be estimated.",
        "OCC = 1 for the first fentanyl challenge session and OCC = 2 for",
        "the second; a single-occasion simulation may use OCC = 1",
        "throughout. The present PD model uses the placebo-arm ventilation",
        "data only."
      ),
      source_name = "occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "20-53 years (opioid-naive 20-35; chronic users 31-53)",
    weight_range = "opioid-naive 72 +/- 4 kg; chronic users 77 +/- 11 kg",
    sex_female_pct = 54.5,
    race_ethnicity = NULL,
    disease_state = paste(
      "14 healthy opioid-naive volunteers and 8 chronic high-dose opioid",
      "users (daily dose >= 90 mg oral morphine equivalents for at least 3",
      "months; mean morphine-equivalent dose 220 +/- 134 mg/day). Chronic",
      "users were bridged to oral oxycodone before the fentanyl challenge.",
      "Two opioid-naive subjects withdrew after the first session; their",
      "data were retained (PK/PD for one, PK only for the other)."
    ),
    dose_range = paste(
      "Escalating 90-second IV fentanyl infusions per 70 kg. Opioid-naive:",
      "75 ug at 120 min, 150 ug at 180 min, 250 ug at 240 min, 350 ug at",
      "300 min. Chronic users: 250, 350, 500 and 700 ug at the same times.",
      "Dosing stopped early on apnea or desaturation."
    ),
    regions = "The Netherlands (Leiden University Medical Center)",
    notes = paste(
      "Secondary analysis of the placebo arm of a buprenorphine-vs-placebo",
      "crossover trial (EudraCT 2017-004858-42). PK was a three-compartment",
      "model fit with FOCE on log-transformed concentrations; the PD model",
      "used an effect compartment and an inhibitory Emax model fit with",
      "SAEM. Isohypercapnic ventilation was held at a pre-drug baseline of",
      "about 20 L/min. Apnea (>= 60 s pause) was handled with M3 censoring",
      "at zero ventilation in the original NONMEM fit; this packaged model",
      "reproduces the structural ventilation and floors it at zero, which",
      "is the simulation analogue of that censoring."
    )
  )

  ini({
    # --- Structural pharmacokinetics (Table 2, PK block; CL and Q in L/min) ---
    lcl <- log(1.26)
    label("Clearance CL at 70 kg (L/min)") # Table 2: CL = 1.26 L/min
    lvc <- log(10.5)
    label("Central volume V1 at 70 kg (L)") # Table 2: V1 = 10.5 L
    lvp <- log(14.4)
    label("First peripheral volume V2 at 70 kg (L)") # Table 2: V2 = 14.4 L
    lvp2 <- log(166)
    label("Second peripheral volume V3 at 70 kg (L)") # Table 2: V3 = 166 L
    lq <- log(2.03)
    label("Inter-compartmental clearance Q2 at 70 kg (L/min)") # Table 2: Q2 = 2.03 L/min
    lq2 <- log(2.29)
    label("Inter-compartmental clearance Q3 at 70 kg (L/min)") # Table 2: Q3 = 2.29 L/min

    # Fixed allometric exponents (Methods, Population PK analysis)
    cov_wt_cl <- fixed(0.75)
    label("Body-weight allometric exponent on CL, Q2, Q3 (unitless)") # Methods: CL = CL_TV * (WT/70)^0.75
    cov_wt_vc <- fixed(1)
    label("Body-weight allometric exponent on V1, V2, V3 (unitless)") # Methods: V = V_TV * (WT/70)

    # --- Pharmacodynamics (Table 2, PK/PD block) ---
    lke0 <- log(log(2) / 17.2)
    label("Effect-site equilibration rate constant ke0 (1/min)") # Table 2: t1/2ke0 = 17.2 min; ke0 = ln(2)/17.2 = 0.0403/min
    le0 <- log(22.9)
    label("Baseline isohypercapnic minute ventilation VB (L/min)") # Table 2: VB = 22.9 L/min
    lec50 <- log(0.42)
    label("Effect-site fentanyl concentration causing 50% ventilatory depression C50 in opioid-naive subjects (ng/mL)") # Table 2: C50 (opioid-naive) = 0.42 ng/mL
    cov_opioid_ec50 <- 1.4663
    label("Log fold-change in C50 for chronic opioid users vs opioid-naive (unitless)") # Table 2: C50 ratio 1.82/0.42; log(1.82/0.42) = 1.4663
    limax <- fixed(log(1))
    label("Maximal ventilatory inhibition Imax; source symbol alpha; receptor reserve, may exceed 1 in individuals (unitless)") # Table 2: alpha = 1 (FIX)

    # --- Between-subject (interindividual) variability (Table 2, omega^2 column) ---
    etalcl ~ 0.087
    # Table 2: omega^2 CL = 0.087 (30% CV)
    etalvc ~ 0.430
    # Table 2: omega^2 V1 = 0.430 (73% CV)
    etalvp ~ 0.518
    # Table 2: omega^2 V2 = 0.518 (82% CV)
    etalvp2 ~ 0.060
    # Table 2: omega^2 V3 = 0.060 (25% CV)
    etalq ~ 0.388
    # Table 2: omega^2 Q2 = 0.388 (69% CV)
    etalq2 ~ 0.098
    # Table 2: omega^2 Q3 = 0.098 (32% CV)
    etale0 ~ 0.014
    # Table 2: omega^2 VB = 0.014 (12% CV)
    etalke0 ~ 0.636
    # Table 2: omega^2 t1/2ke0 = 0.636 (94% CV); variance of log(ke0) = variance of log(t1/2ke0)

    # Correlated C50 / Imax(alpha) interindividual variability (Table 2 plus
    # 'Covariance between C50 and alpha was 0.17'; rho = 0.74).
    etalec50 + etalimax ~ c(
      0.620,
      0.17, 0.080
    )
    # Table 2: omega^2 C50 = 0.620 (93% CV), omega^2 alpha = 0.080 (29% CV), cov(C50, alpha) = 0.17

    # --- Between-occasion variability (Table 2, nu^2 column) ---
    etaiov_cl_1 ~ 0.009
    # Table 2: nu^2 CL = 0.009 (9.4% CV)
    etaiov_cl_2 ~ fixed(0.009)
    # shared occasion variance (NONMEM SAME)
    etaiov_vc_1 ~ 0.047
    # Table 2: nu^2 V1 = 0.047 (22% CV)
    etaiov_vc_2 ~ fixed(0.047)
    # shared occasion variance (NONMEM SAME)
    etaiov_q_1 ~ 0.022
    # Table 2: nu^2 Q2 = 0.022 (15% CV)
    etaiov_q_2 ~ fixed(0.022)
    # shared occasion variance (NONMEM SAME)
    etaiov_q2_1 ~ 0.018
    # Table 2: nu^2 Q3 = 0.018 (14% CV)
    etaiov_q2_2 ~ fixed(0.018)
    # shared occasion variance (NONMEM SAME)

    # --- Residual error ---
    expSd <- 0.15
    label("Residual SD on the log scale, fentanyl plasma concentration (unitless)") # Table 2: PK sigma = 0.15, additive residual on log-transformed concentrations
    addSd_vent <- 2.54
    label("Additive residual error on minute ventilation (L/min)") # Table 2: PD sigma = 2.54 L/min
  })

  model({
    # Allometric weight scaling (70 kg reference)
    wt_ratio <- WT / 70

    # Interoccasion variability multiplexed over the occasion index
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2
    iov_q <- oc1 * etaiov_q_1 + oc2 * etaiov_q_2
    iov_q2 <- oc1 * etaiov_q2_1 + oc2 * etaiov_q2_2

    # Individual structural PK parameters
    cl <- exp(lcl + etalcl + iov_cl) * wt_ratio^cov_wt_cl
    vc <- exp(lvc + etalvc + iov_vc) * wt_ratio^cov_wt_vc
    vp <- exp(lvp + etalvp) * wt_ratio^cov_wt_vc
    vp2 <- exp(lvp2 + etalvp2) * wt_ratio^cov_wt_vc
    q <- exp(lq + etalq + iov_q) * wt_ratio^cov_wt_cl
    q2 <- exp(lq2 + etalq2 + iov_q2) * wt_ratio^cov_wt_cl
    ke0 <- exp(lke0 + etalke0)

    # Individual PD parameters. C50 is shifted by opioid-tolerance status;
    # Imax (source alpha) is fixed-typical 1 with correlated IIV so that
    # individual Imax > 1 can drive ventilation to zero (apnea).
    e0 <- exp(le0 + etale0)
    ec50 <- exp(lec50 + etalec50 + cov_opioid_ec50 * OPIOID_PATIENT_TYPE)
    imax <- exp(limax + etalimax)

    # Three-compartment IV disposition (amounts in mg)
    d/dt(central) <- -(cl + q + q2) / vc * central +
      q / vp * peripheral1 +
      q2 / vp2 * peripheral2
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2

    # Plasma fentanyl concentration (ng/mL): (mg/L) * 1000
    Cc <- central / vc * 1000

    # Biophase (effect-site) equilibration with the plasma concentration
    d/dt(effect) <- ke0 * (Cc - effect)

    # Inhibitory Emax ventilation model (Eqs. 1-2). RF is the receptor-bound
    # fraction CE/(CE + C50); ventilation is floored at zero (apnea).
    rf <- effect / (effect + ec50)
    vent_raw <- e0 * (1 - imax * rf)
    vent <- vent_raw * (vent_raw > 0)

    Cc ~ lnorm(expSd)
    vent ~ add(addSd_vent)
  })
}
