Goulooze_2021_iatrogenicWithdrawal <- function() {
  description <- "Mechanism-based PKPD model of iatrogenic withdrawal syndrome (IWS) severity, scored on the 0-10 NRSwithdrawal numeric rating scale, in critically ill children (1 month to 18 years) receiving continuous infusions of morphine, fentanyl and ketamine (Goulooze 2021). Each drug's plasma concentration comes from a fixed literature paediatric PK model (two-compartment; oral and rectal morphine and intramuscular ketamine depots), and feeds a hypothetical dependence compartment, dC_dep/dt = kdep * (C_plasma - C_dep). The concentration shortage max(0, C_dep - C_plasma) of each drug raises the expected score linearly above a log-normally varying baseline. The score follows a generalized Poisson distribution truncated to 0-10, with Markovian probability inflation of repeating the previous score or moving 1 or 2 points from it."
  reference <- paste(
    "Goulooze SC, Ista E, van Dijk M, Tibboel D, Krekels EHJ, Knibbe CAJ.",
    "Towards Evidence-Based Weaning: a Mechanism-Based Pharmacometric Model",
    "to Characterize Iatrogenic Withdrawal Syndrome in Critically Ill Children.",
    "AAPS J. 2021;23(4):71. doi:10.1208/s12248-021-00586-w"
  )
  vignette <- "Goulooze_2021_iatrogenicWithdrawal"
  dosing <- c(
    "central_morphine",
    "depot_morphine",
    "depot2_morphine",
    "central_fentanyl",
    "central_ketamine",
    "depot_ketamine"
  )
  units <- list(
    time = "h",
    dosing = "ug (morphine and fentanyl); mg (ketamine)",
    concentration = "ng/mL (morphine, fentanyl); ug/mL (ketamine); NRSwithdrawal score 0-10"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Scales every PK parameter of the three literature PK models (Supplemental Material 1): morphine linearly with a body-weight-dependent exponent on clearance (Wang 2013), fentanyl and ketamine with exponent 1 on volumes and 0.75 on clearances. Reference weight 70 kg, or 92 kg for the adult fentanyl parameters.",
      source_name = "WGT"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Selects the fentanyl PK model only: the paediatric Van Driest 2016 parameters below 5 years, the adult Choi 2016 parameters (allometrically scaled to 92 kg) from 5 years (Supplemental Material 1, fentanyl Table 1). Age was tested on the baseline score and not retained.",
      source_name = "AGE"
    ),
    PDV = list(
      description = "NRSwithdrawal score observed at the subject's previous observation (integer 0-10), with the sentinel -99 at the subject's first observation",
      units = "(score)",
      type = "count",
      reference_category = NULL,
      notes = "Markov-state covariate of the observation likelihood (Supplemental Material 3 $ERROR). The source stream carries the previous score in PDV and a separate first-observation flag FIRST; here FIRST = 1 is encoded as PDV = -99 (any negative value), which, as FIRST does in the source, sets all three probability inflations to zero. PDV affects only the likelihood (ll()) and not the typical-value probability outputs. Units: integer 0-10; -99 = no previous observation.",
      source_name = "PDV (and FIRST)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested on the IIV of the baseline score (forward inclusion, p < 0.01) and not retained (Results)."
    ),
    PRISM3 = list(
      description = "Pediatric Risk of Mortality Score III",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on the IIV of the baseline score and not retained (Results)."
    )
  )

  compartmentData <- list(
    depot_morphine = list(analyte = "morphine", units = "ug", specimen = "administration site", verified = TRUE),
    depot2_morphine = list(analyte = "morphine", units = "ug", specimen = "administration site", verified = TRUE),
    central_morphine = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_morphine = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE),
    central_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_fentanyl = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    depot_ketamine = list(analyte = "ketamine", units = "mg", specimen = "administration site", verified = TRUE),
    central_ketamine = list(analyte = "ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_ketamine = list(analyte = "ketamine", units = "mg", specimen = "plasma", verified = TRUE),
    effect_morphine = list(analyte = "morphine", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    effect_fentanyl = list(analyte = "fentanyl", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    effect_ketamine = list(analyte = "ketamine", units = "ug/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 81L,
    n_studies = 1L,
    n_observations = 1782L,
    age_range = "1.4-228 months",
    age_median = "22 months (IQR 6-75)",
    weight_range = "2.4-70 kg",
    weight_median = "11 kg (IQR 6-20)",
    sex_female_pct = 49.4,
    disease_state = "Critically ill children in a paediatric intensive care unit who received opioids or sedatives by continuous infusion for 5 days or more; diagnosis respiratory 40%, cardiac/circulatory 19%, surgical/postoperative 14%, trauma 9%, congenital defects 1%, other 19%. PRISM III median 9 (0-30).",
    dose_range = "Clinical care dosing of up to eight opioids and sedatives; median cumulative intravenous-equivalent doses morphine 1.5 mg/kg, fentanyl 11 ug/kg, ketamine 2.2 mg/kg (Table I).",
    regions = "The Netherlands (Erasmus MC-Sophia Children's Hospital, Rotterdam), March 2009 - September 2010",
    notes = "Secondary analysis of the prospective observational study of Ista et al. (154 children); infants younger than 1 month and children on ECMO were excluded. 1782 NRSwithdrawal scores, 198 (11.1%) above 3; median PICU stay 16 days (IQR 10-34). Table I."
  )

  paper_specific_compartments <- c("nrs_withdrawal")

  paper_specific_parameters <- c(
    "dispersion_gp",
    "logitpin00",
    "logitpin0x",
    "logitpin12",
    "kmax_bde_morphine",
    "khal_bde_morphine",
    "lfdepot2_morphine"
  )

  ini({
    # Baseline expected NRSwithdrawal (Eq. 3), estimated on the log scale
    # (stream: BASE = EXP(MU_2 + ETA(2))).
    lrbase <- log(0.564); label("Typical baseline expected NRSwithdrawal score lambda (unitless)") # Table II 'Typical baseline' 0.564 (0.384-0.828)

    # Generalized Poisson dispersion (stream: DELTA = MU_1, linear scale).
    dispersion_gp <- 0.428; label("Generalized Poisson coefficient of dispersion delta (unitless)") # Table II delta 0.428 (0.350-0.506)

    # Markov probability inflations, estimated on the logit scale
    # (stream: PIN = EXP(LGPIN)/(1 + EXP(LGPIN))).
    logitpin00 <- logit(0.401); label("Probability inflation of repeating the previous score when it was 0, pi_0|0; logit scale (unitless)") # Table II pi_0|0 0.401 (0.321-0.486)
    logitpin0x <- logit(0.216); label("Probability inflation of repeating a non-zero previous score, pi_0|x; logit scale (unitless)") # Table II pi_0|x 0.216 (0.179-0.258)
    logitpin12 <- logit(0.0698); label("Probability inflation split equally over scores 1 and 2 points from the previous score, pi_+-1 = pi_+-2; logit scale (unitless)") # Table II pi_+-1 = pi_+-2 0.0698 (0.0422-0.113)

    # Dependence rate constants kdep (Eq. 1) and linear slopes (Eq. 2), both
    # estimated on the log scale (stream: KDEP = EXP(MU), SLOPE = EXP(MU)).
    lke0_fentanyl <- log(0.242); label("Fentanyl dependence rate constant kdep (1/h)") # Table II fentanyl kdep 0.242 h-1 (0.109-0.527)
    lslope_fentanyl <- log(5.93); label("Fentanyl slope of the expected score on the concentration shortage (mL/ng)") # Table II Slope_fentanyl 5.93 mL/ng (2.73-12.87)
    lke0_morphine <- log(0.00848); label("Morphine dependence rate constant kdep (1/h)") # Table II morphine kdep 0.00848 h-1 (0.00378-0.0190)
    lslope_morphine <- log(0.0687); label("Morphine slope of the expected score on the concentration shortage (mL/ng)") # Table II Slope_morphine 0.0687 mL/ng (0.0276-0.171)
    lke0_ketamine <- log(0.0180); label("Ketamine dependence rate constant kdep (1/h)") # Table II ketamine kdep 0.0180 h-1 (0.00668-0.0482)
    lslope_ketamine <- log(1.59); label("Ketamine slope of the expected score on the concentration shortage (mL/ug)") # Table II Slope_ketamine 1.59 mL/ug (0.768-3.29)

    # Morphine PK, Wang 2013, fixed (Supplemental Material 1, morphine Table 1).
    lcl_lin_morphine <- fixed(log(3.6)); label("Morphine clearance arm scaled linearly with body weight, at 70 kg (L/h)") # SM1 morphine Table 1 CL '3.6 x (BW/70)'
    lcl_morphine <- fixed(log(100.2)); label("Morphine clearance arm scaled with the body-weight-dependent exponent, at 70 kg (L/h)") # SM1 morphine Table 1 CL '+ 100.2 x (BW/70)^(...)'
    kmax_bde_morphine <- fixed(1.56); label("Morphine BDE clearance exponent as body weight approaches 0 (unitless)") # SM1 morphine Table 1 CL exponent '1.56 - ...'
    kdec_bde_morphine <- fixed(0.67); label("Morphine maximal decrease of the BDE clearance exponent (unitless)") # SM1 morphine Table 1 CL exponent '0.67 x BW^3.61 / (3.89^3.61 + BW^3.61)'
    khal_bde_morphine <- fixed(3.89); label("Morphine body weight at half the BDE exponent decrease (kg)") # SM1 morphine Table 1 CL exponent '3.89^3.61'
    hill_bde_morphine <- fixed(3.61); label("Morphine Hill coefficient of the BDE exponent (unitless)") # SM1 morphine Table 1 CL exponent 'BW^3.61'
    lvc_morphine <- fixed(log(29.3)); label("Morphine central volume at 70 kg (L)") # SM1 morphine Table 1 Vc '29.3 x (BW/70)'
    lvp_morphine <- fixed(log(155)); label("Morphine peripheral volume at 70 kg (L)") # SM1 morphine Table 1 Vp '155 x (BW/70)'
    lq_morphine <- fixed(log(252)); label("Morphine intercompartmental clearance at 70 kg (L/h)") # SM1 morphine Table 1 Qc-p '252 x (BW/70)'
    lka_morphine <- fixed(log(6.0)); label("Morphine oral absorption rate constant (1/h)") # SM1 morphine Table 1 Ka,oral 6.0; SM3 'K2T1 = 6'
    lfdepot_morphine <- fixed(log(0.34)); label("Morphine oral bioavailability (fraction)") # SM1 morphine Table 1 Foral 0.34; SM3 'F2 = 0.34'
    lka_rectal_morphine <- fixed(log(1.0)); label("Morphine rectal absorption rate constant (1/h)") # SM1 morphine Table 1 Ka,rectal 1.0; SM3 'K3T1 = 1'
    lfdepot2_morphine <- fixed(log(0.533)); label("Morphine rectal bioavailability (fraction)") # SM1 morphine Table 1 Frectal 0.533; SM3 'F3 = 0.533'

    # Fentanyl PK, fixed (Supplemental Material 1, fentanyl Table 1): Van
    # Driest 2016 below 5 years, Choi 2016 scaled to 92 kg from 5 years.
    lcl_fentanyl <- fixed(log(39.6)); label("Fentanyl clearance at 70 kg, age < 5 years (L/h)") # SM1 fentanyl Table 1 CL 'age < 5 years; 39.6 x (BW/70)^0.75'
    lvc_fentanyl <- fixed(log(529.1)); label("Fentanyl central volume at 70 kg, age < 5 years (L)") # SM1 fentanyl Table 1 Vc 'age < 5 years; 529.1 x BW/70'
    lvp_fentanyl <- fixed(log(227.3)); label("Fentanyl peripheral volume at 70 kg, age < 5 years (L)") # SM1 fentanyl Table 1 Vp 'age < 5 years; 227.3 x BW/70'
    lq_fentanyl <- fixed(log(7.8)); label("Fentanyl intercompartmental clearance at 70 kg, age < 5 years (L/h)") # SM1 fentanyl Table 1 Qc-p 'age < 5 years; 7.8 x (BW/70)^0.75'
    lcl_adult_fentanyl <- fixed(log(35)); label("Fentanyl clearance at 92 kg, age >= 5 years (L/h)") # SM1 fentanyl Table 1 CL 'age >= 5 years; 35 x (BW/92)^0.75'
    lvc_adult_fentanyl <- fixed(log(203)); label("Fentanyl central volume at 92 kg, age >= 5 years (L)") # SM1 fentanyl Table 1 Vc 'age >= 5 years; 203 x BW/92'
    lvp_adult_fentanyl <- fixed(log(523)); label("Fentanyl peripheral volume at 92 kg, age >= 5 years (L)") # SM1 fentanyl Table 1 Vp 'age >= 5 years; 523 x BW/92'
    lq_adult_fentanyl <- fixed(log(55)); label("Fentanyl intercompartmental clearance at 92 kg, age >= 5 years (L/h)") # SM1 fentanyl Table 1 Qc-p 'age >= 5 years; 55 x (BW/92)^0.75'

    # Ketamine PK, Elkomy 2015 with Brunette 2011 intramuscular absorption,
    # fixed (Supplemental Material 1, ketamine Table 1).
    lcl_ketamine <- fixed(log(60.6)); label("Ketamine clearance at 70 kg (L/h)") # SM1 ketamine Table 1 CL '60.6 x (BW/70)^0.75'
    lvc_ketamine <- fixed(log(57.3)); label("Ketamine central volume at 70 kg (L)") # SM1 ketamine Table 1 Vc '57.3 x (BW/70)'
    lvp_ketamine <- fixed(log(152)); label("Ketamine peripheral volume at 70 kg (L)") # SM1 ketamine Table 1 Vp '152 x (BW/70)'
    lq_ketamine <- fixed(log(73.2)); label("Ketamine intercompartmental clearance at 70 kg (L/h)") # SM1 ketamine Table 1 Qc-p '73.2 x (BW/70)^0.75'
    lka_ketamine <- fixed(log(1.98)); label("Ketamine intramuscular absorption rate constant (1/h)") # SM1 ketamine Table 1 Ka 1.98; SM3 'K17T16 = 1.98'
    lfdepot_ketamine <- fixed(log(1.0)); label("Ketamine intramuscular bioavailability (fraction)") # SM1 ketamine Table 1 F 1.0; SM3 'F17 = 1'

    # IIV on the baseline only; every other $OMEGA is 0 FIX in the stream.
    # Table II gives CV 114% (60.6-170); omega^2 = log(1 + 1.14^2) = 0.833,
    # the reading under which the printed CI is symmetric in omega^2.
    etalrbase ~ 0.833 # Table II 'Inter-individual variability baseline (CV%)' 114% (60.6-170)
  })

  model({
    # Individual baseline and PD parameters
    rbase <- exp(lrbase + etalrbase)
    pin00 <- expit(logitpin00)
    pin0x <- expit(logitpin0x)
    pin12 <- expit(logitpin12)
    ke0_fentanyl <- exp(lke0_fentanyl)
    slope_fentanyl <- exp(lslope_fentanyl)
    ke0_morphine <- exp(lke0_morphine)
    slope_morphine <- exp(lslope_morphine)
    ke0_ketamine <- exp(lke0_ketamine)
    slope_ketamine <- exp(lslope_ketamine)

    # Morphine PK (Wang 2013 body-weight-dependent exponent on clearance)
    bde_morphine <- kmax_bde_morphine - kdec_bde_morphine * WT^hill_bde_morphine /
      (khal_bde_morphine^hill_bde_morphine + WT^hill_bde_morphine)
    cl_morphine <- exp(lcl_lin_morphine) * (WT / 70) + exp(lcl_morphine) * (WT / 70)^bde_morphine
    vc_morphine <- exp(lvc_morphine) * (WT / 70)
    vp_morphine <- exp(lvp_morphine) * (WT / 70)
    q_morphine <- exp(lq_morphine) * (WT / 70)
    ka_morphine <- exp(lka_morphine)
    ka_rectal_morphine <- exp(lka_rectal_morphine)

    # Fentanyl PK (paediatric parameters below 5 years, adult from 5 years)
    if (AGE < 5) {
      cl_fentanyl <- exp(lcl_fentanyl) * (WT / 70)^0.75
      vc_fentanyl <- exp(lvc_fentanyl) * (WT / 70)
      vp_fentanyl <- exp(lvp_fentanyl) * (WT / 70)
      q_fentanyl <- exp(lq_fentanyl) * (WT / 70)^0.75
    } else {
      cl_fentanyl <- exp(lcl_adult_fentanyl) * (WT / 92)^0.75
      vc_fentanyl <- exp(lvc_adult_fentanyl) * (WT / 92)
      vp_fentanyl <- exp(lvp_adult_fentanyl) * (WT / 92)
      q_fentanyl <- exp(lq_adult_fentanyl) * (WT / 92)^0.75
    }

    # Ketamine PK
    cl_ketamine <- exp(lcl_ketamine) * (WT / 70)^0.75
    vc_ketamine <- exp(lvc_ketamine) * (WT / 70)
    vp_ketamine <- exp(lvp_ketamine) * (WT / 70)
    q_ketamine <- exp(lq_ketamine) * (WT / 70)^0.75
    ka_ketamine <- exp(lka_ketamine)

    # Micro-constants
    kel_morphine <- cl_morphine / vc_morphine
    k12_morphine <- q_morphine / vc_morphine
    k21_morphine <- q_morphine / vp_morphine
    kel_fentanyl <- cl_fentanyl / vc_fentanyl
    k12_fentanyl <- q_fentanyl / vc_fentanyl
    k21_fentanyl <- q_fentanyl / vp_fentanyl
    kel_ketamine <- cl_ketamine / vc_ketamine
    k12_ketamine <- q_ketamine / vc_ketamine
    k21_ketamine <- q_ketamine / vp_ketamine

    # Plasma concentrations: ug/L = ng/mL for morphine and fentanyl, mg/L =
    # ug/mL for ketamine, the units of the Table II slopes.
    Cc_morphine <- central_morphine / vc_morphine
    Cc_fentanyl <- central_fentanyl / vc_fentanyl
    Cc_ketamine <- central_ketamine / vc_ketamine

    d/dt(depot_morphine) <- -ka_morphine * depot_morphine
    d/dt(depot2_morphine) <- -ka_rectal_morphine * depot2_morphine
    d/dt(central_morphine) <- ka_morphine * depot_morphine + ka_rectal_morphine * depot2_morphine -
      kel_morphine * central_morphine - k12_morphine * central_morphine + k21_morphine * peripheral1_morphine
    d/dt(peripheral1_morphine) <- k12_morphine * central_morphine - k21_morphine * peripheral1_morphine
    d/dt(central_fentanyl) <- -kel_fentanyl * central_fentanyl - k12_fentanyl * central_fentanyl +
      k21_fentanyl * peripheral1_fentanyl
    d/dt(peripheral1_fentanyl) <- k12_fentanyl * central_fentanyl - k21_fentanyl * peripheral1_fentanyl
    d/dt(depot_ketamine) <- -ka_ketamine * depot_ketamine
    d/dt(central_ketamine) <- ka_ketamine * depot_ketamine - kel_ketamine * central_ketamine -
      k12_ketamine * central_ketamine + k21_ketamine * peripheral1_ketamine
    d/dt(peripheral1_ketamine) <- k12_ketamine * central_ketamine - k21_ketamine * peripheral1_ketamine

    # Dependence compartments (Eq. 1): the concentration the patient is
    # dependent on, equilibrating with plasma at rate kdep.
    d/dt(effect_fentanyl) <- ke0_fentanyl * (Cc_fentanyl - effect_fentanyl)
    d/dt(effect_morphine) <- ke0_morphine * (Cc_morphine - effect_morphine)
    d/dt(effect_ketamine) <- ke0_ketamine * (Cc_ketamine - effect_ketamine)

    f(depot_morphine) <- exp(lfdepot_morphine)
    f(depot2_morphine) <- exp(lfdepot2_morphine)
    f(depot_ketamine) <- exp(lfdepot_ketamine)

    # Concentration shortage and IWS severity (Eqs. 2 and 3)
    lack_fentanyl <- max(effect_fentanyl - Cc_fentanyl, 0)
    lack_morphine <- max(effect_morphine - Cc_morphine, 0)
    lack_ketamine <- max(effect_ketamine - Cc_ketamine, 0)
    lambda_nrs <- rbase + slope_fentanyl * lack_fentanyl + slope_morphine * lack_morphine +
      slope_ketamine * lack_ketamine

    # Generalized Poisson probabilities of scores 0-10 (Supplemental
    # Material 3), P(k) = theta (theta + k delta)^(k - 1) exp(-theta - k delta) / k!
    # with theta = lambda (1 - delta), so that the untruncated mean is lambda.
    theta_gp <- lambda_nrs * (1 - dispersion_gp)
    p0_nrs <- exp(-theta_gp)
    p1_nrs <- theta_gp * exp(-theta_gp - dispersion_gp)
    p2_nrs <- theta_gp * (theta_gp + 2 * dispersion_gp) * exp(-theta_gp - 2 * dispersion_gp) / 2
    p3_nrs <- theta_gp * (theta_gp + 3 * dispersion_gp)^2 * exp(-theta_gp - 3 * dispersion_gp) / 6
    p4_nrs <- theta_gp * (theta_gp + 4 * dispersion_gp)^3 * exp(-theta_gp - 4 * dispersion_gp) / 24
    p5_nrs <- theta_gp * (theta_gp + 5 * dispersion_gp)^4 * exp(-theta_gp - 5 * dispersion_gp) / 120
    p6_nrs <- theta_gp * (theta_gp + 6 * dispersion_gp)^5 * exp(-theta_gp - 6 * dispersion_gp) / 720
    p7_nrs <- theta_gp * (theta_gp + 7 * dispersion_gp)^6 * exp(-theta_gp - 7 * dispersion_gp) / 5040
    p8_nrs <- theta_gp * (theta_gp + 8 * dispersion_gp)^7 * exp(-theta_gp - 8 * dispersion_gp) / 40320
    p9_nrs <- theta_gp * (theta_gp + 9 * dispersion_gp)^8 * exp(-theta_gp - 9 * dispersion_gp) / 362880
    p10_nrs <- theta_gp * (theta_gp + 10 * dispersion_gp)^9 * exp(-theta_gp - 10 * dispersion_gp) / 3628800
    ptot_nrs <- p0_nrs + p1_nrs + p2_nrs + p3_nrs + p4_nrs + p5_nrs + p6_nrs + p7_nrs +
      p8_nrs + p9_nrs + p10_nrs

    # Without a previous score (the paper's typical-patient simulations):
    # probability of NRSwithdrawal > 3 and the expected score (Eq. 4).
    prob_nrs_withdrawal_gt3 <- 1 - (p0_nrs + p1_nrs + p2_nrs + p3_nrs) / ptot_nrs
    nrs_expected <- (p1_nrs + 2 * p2_nrs + 3 * p3_nrs + 4 * p4_nrs + 5 * p5_nrs + 6 * p6_nrs +
      7 * p7_nrs + 8 * p8_nrs + 9 * p9_nrs + 10 * p10_nrs) / ptot_nrs

    # Markovian probability inflation (Supplemental Material 3 $ERROR).
    # PDV < 0 marks the first observation (the source's FIRST = 1).
    first_obs <- 0
    if (PDV < 0) first_obs <- 1
    pin0 <- pin0x
    if (PDV == 0) pin0 <- pin00
    pin0 <- pin0 * (1 - first_obs)
    pin1 <- 0.5 * pin12 * (1 - pin0) * (1 - first_obs)
    pin1d <- 2 * pin1
    if (PDV == 0 || PDV == 10) pin1d <- pin1
    pin2 <- 0.5 * pin12 * (1 - pin0 - pin1d) * (1 - first_obs)
    pin2d <- 2 * pin2
    if (PDV <= 1 || PDV >= 9) pin2d <- pin2
    pinfl <- pin0 + pin1d + pin2d

    # Likelihood of the observed score DV
    prdv_nrs <- theta_gp * (theta_gp + DV * dispersion_gp)^(DV - 1) *
      exp(-theta_gp - DV * dispersion_gp - lgamma(DV + 1))
    dif_nrs <- DV - PDV
    lik_nrs <- (1 - pinfl) * prdv_nrs / ptot_nrs
    if (dif_nrs == 0) lik_nrs <- lik_nrs + pin0
    if (dif_nrs == 1 || dif_nrs == -1) lik_nrs <- lik_nrs + pin1
    if (dif_nrs == 2 || dif_nrs == -2) lik_nrs <- lik_nrs + pin2
    if (lik_nrs < 1e-100) lik_nrs <- 1e-100
    ll(nrs_withdrawal) ~ log(lik_nrs)
  })
}
