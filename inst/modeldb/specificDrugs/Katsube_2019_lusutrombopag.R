Katsube_2019_lusutrombopag <- function() {
  description <- paste(
    "Sequential population PK/PD model of oral lusutrombopag, a",
    "thrombopoietin-receptor agonist, in healthy adults and in",
    "thrombocytopenic patients with chronic liver disease (CLD)",
    "(Katsube 2019). PK: three-compartment model with first-order",
    "absorption and an absorption lag time; body weight (allometric on",
    "CL/F, V2/F and V3/F), sex, Japanese ethnicity and subject population",
    "(CLD patient vs healthy) on CL/F, subject population on V2/F; relative",
    "bioavailability and absorption parameters by formulation and food",
    "condition. PD (CLD patients only): four transit compartments of",
    "platelet precursors feeding a circulating-platelet compartment, with",
    "the plasma lusutrombopag concentration stimulating the zero-order",
    "precursor production rate through a linear slope that is higher for",
    "a Child-Pugh score of 9 or more.",
    sep = " "
  )
  reference <- paste(
    "Katsube T, Shimizu R, Fukuhara T, Kano T, Wajima T.",
    "Pharmacokinetic/Pharmacodynamic Modelling and Simulation of",
    "Lusutrombopag, a Novel Thrombopoietin Receptor Agonist, for the",
    "Treatment of Thrombocytopenia in Patients with Chronic Liver Disease",
    "Undergoing Invasive Procedures. Clin Pharmacokinet.",
    "2019;58(11):1469-1482. doi:10.1007/s40262-019-00770-4.",
    sep = " "
  )
  vignette <- "Katsube_2019_lusutrombopag"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL",
    PLT = "10^4/uL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F (exponent 0.75, fixed), V2/F and V3/F (exponent 1, fixed), normalised to the analysis-population median of 64.0 kg (Table 1 'All subjects'; Table 2 footnote equations).",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplicative factor 0.874 on CL/F for females (Table 2; Methods Eq. 2 codes sex 0 = male, 1 = female, the same orientation as SEXF).",
      source_name = "SEX"
    ),
    RACE_JAPANESE = list(
      description = "Japanese ethnicity, 1 = Japanese, 0 = non-Japanese",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplicative factor 0.868 on CL/F for Japanese subjects (Table 2; Methods Eq. 2 codes ethnicity 0 = non-Japanese, 1 = Japanese).",
      source_name = "Ethnicity"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-subject indicator, 1 = healthy subject, 0 = thrombocytopenic CLD patient",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Katsube 2019 codes 'subject population' as 0 = healthy subject and",
        "1 = thrombocytopenic CLD patient (Methods Eq. 2), the complement of",
        "DIS_HEALTHY, so the paper's indicator is (1 - DIS_HEALTHY). Factors",
        "0.870 on CL/F and 1.46 on V2/F apply to CLD patients (DIS_HEALTHY = 0).",
        "The platelet PD model was fitted to CLD patients only."
      ),
      source_name = "Subject population"
    ),
    SCORE_CHILD_PUGH = list(
      description = "Child-Pugh numerical score (5-15) of hepatic impairment",
      units = "(score)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Enters only as the indicator CPS2 = 1 for a score >= 9, 0 for a score",
        "< 9 (Table 2 footnote), multiplying the PD slope SLOP by 1.69. Only 20",
        "of the 347 PD patients had a score >= 9 (Discussion). Used only by the",
        "PD model, which was fitted to CLD patients; healthy subjects can carry",
        "any value below 9."
      ),
      source_name = "CPS"
    ),
    FORM_LUSUTROMBOPAG_SOLFED = list(
      description = "Dose given as the oral solution in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "One of seven mutually exclusive formulation/food indicators; all",
        "seven = 0 is the oral solution in the fasted state, the F1 = 1",
        "reference (Methods 'Pharmacokinetic Modelling'). Relative F1 0.884",
        "(fixed), and its own KA 0.166 /h and lag time 0.568 h (Table 2).",
        "Used in healthy-subject study 0806M0613 (0.25 and 0.5 mg)."
      ),
      source_name = "F1 formulation/food category"
    ),
    FORM_LUSUTROMBOPAG_TAB025 = list(
      description = "Dose given as 0.25 mg tablet(s) in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Relative F1 0.725 (fixed; Methods: 0.820 x F1 of the solution in the fed state, 0.820 x 0.884 = 0.725). Used in studies 0823M0615 and 1017M0623. CLD-patient tablets were taken irrespective of meals and are classed as fed in Table 2.",
      source_name = "F1 formulation/food category"
    ),
    FORM_LUSUTROMBOPAG_TAB1 = list(
      description = "Dose given as 1 mg tablet(s) in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Relative F1 0.973 (estimated, Table 2). Used in study 1208M0626 (2, 3 and 4 mg as 1 mg tablets).",
      source_name = "F1 formulation/food category"
    ),
    FORM_LUSUTROMBOPAG_TAB2 = list(
      description = "Dose given as 2 mg tablet(s) in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Relative F1 0.857 (fixed from the relative bioavailability/food effect studies, Methods). Used in studies 0806M0613 (2 mg) and 1112M0625 (4 mg).",
      source_name = "F1 formulation/food category"
    ),
    FORM_LUSUTROMBOPAG_TAB3 = list(
      description = "Dose given as the 3 mg tablet in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Relative F1 0.843 (estimated, Table 2). The marketed tablet; used in the phase 3 studies 1304M0631, 1338M0633 and 1423M0634 and in study 1525M0627. Set this indicator to 1 to simulate the approved 3 mg once-daily regimen.",
      source_name = "F1 formulation/food category"
    ),
    FORM_LUSUTROMBOPAG_MIX25 = list(
      description = "2.5 mg dose given as 2 x 0.25 mg tablets plus 1 x 2 mg tablet in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Relative F1 0.831 (fixed, Table 2), the dose-weighted mean of the 0.25 mg and 2 mg tablet values. Used in study 1112M0625.",
      source_name = "F1 formulation/food category"
    ),
    FORM_LUSUTROMBOPAG_MIX30 = list(
      description = "3.0 mg dose given as 4 x 0.25 mg tablets plus 1 x 2 mg tablet in the fed state",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Relative F1 0.813 (fixed, Table 2), the dose-weighted mean of the 0.25 mg and 2 mg tablet values. Used in study 1112M0625.",
      source_name = "F1 formulation/food category"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "lusutrombopag", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lusutrombopag", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lusutrombopag", units = "mg", specimen = "not applicable", verified = TRUE),
    peripheral2 = list(analyte = "lusutrombopag", units = "mg", specimen = "not applicable", verified = TRUE),
    precursor1 = list(analyte = "platelets", units = "10^4/uL", specimen = "not applicable", verified = TRUE),
    precursor2 = list(analyte = "platelets", units = "10^4/uL", specimen = "not applicable", verified = TRUE),
    precursor3 = list(analyte = "platelets", units = "10^4/uL", specimen = "not applicable", verified = TRUE),
    precursor4 = list(analyte = "platelets", units = "10^4/uL", specimen = "not applicable", verified = TRUE),
    circ = list(analyte = "platelets", units = "10^4/uL", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 427L,
    n_studies = 9L,
    age_range = "19-84 years (median 63.0)",
    weight_range = "34.9-142.0 kg (median 64.0)",
    sex_female_pct = 38.4,
    race_ethnicity = c(
      White = 23.2,
      Asian = 74.2,
      Black = 0.9,
      AmericanIndianAlaskaNative = 0.5,
      Other = 0.7,
      NotProvided = 0.5
    ),
    disease_state = "78 healthy adults (54 Japanese, 24 non-Japanese) and 349 thrombocytopenic patients with chronic liver disease (248 Japanese, 101 non-Japanese; Child-Pugh class A 207, B 135, C 7) scheduled for invasive procedures.",
    dose_range = "Healthy: 1-50 mg single dose (solution, fasted) and 0.25-2 mg once daily for 14 days. CLD patients: 0.25-4 mg once daily for up to 7 days (tablets).",
    regions = "Japan and multinational (non-Japanese CLD patients in study 1423M0634).",
    observations = "4196 plasma lusutrombopag concentrations from 427 subjects; 3526 platelet counts from 347 CLD patients.",
    notes = "Nine studies (supplementary Table S1): three phase 1 healthy-subject studies, and six CLD-patient studies (phase 2b/3). Estimation by FOCE-I in NONMEM 7.3; the PK/PD model was fitted sequentially on the empirical Bayes PK estimates. Platelet PD applies only to the CLD population."
  )

  ini({
    # ---- PK structural parameters (Table 2, 'PK parameters') ----
    lcl <- log(0.874); label("Apparent clearance CL/F for a 64 kg male non-Japanese healthy subject (L/h)") # Table 2 'Typical CL/F' 0.874 L/h (RSE 3.9%)
    lvc <- log(12.2); label("Apparent central volume V2/F for a 64 kg healthy subject (L)") # Table 2 'Typical V2/F' 12.2 L (RSE 5.9%)
    lq <- log(0.872); label("Apparent intercompartmental clearance Q3/F (L/h)") # Table 2 'Q3/F' 0.872 L/h (RSE 8.0%)
    lvp <- log(9.04); label("Apparent first peripheral volume V3/F for a 64 kg subject (L)") # Table 2 'Typical V3/F' 9.04 L (RSE 6.6%)
    lq2 <- log(0.0265); label("Apparent intercompartmental clearance Q4/F (L/h)") # Table 2 'Q4/F' 0.0265 L/h (RSE 9.7%)
    lvp2 <- log(3.48); label("Apparent second peripheral volume V4/F (L)") # Table 2 'V4/F' 3.48 L (RSE 15.2%)
    lka <- log(0.218); label("Absorption rate constant KA, all formulations except the solution fed (1/h)") # Table 2 'KA Others' 0.218 /h (RSE 6.7%)
    lka_solfed <- log(0.166); label("Absorption rate constant KA, oral solution in the fed state (1/h)") # Table 2 'KA Solution in the fed state' 0.166 /h (RSE 8.6%)
    ltlag <- log(0.193); label("Absorption lag time ALAG1, all formulations except the solution fed (h)") # Table 2 'Lag time Others' 0.193 h (RSE 3.3%)
    ltlag_solfed <- log(0.568); label("Absorption lag time ALAG1, oral solution in the fed state (h)") # Table 2 'Lag time Solution in the fed state' 0.568 h (RSE 6.0%)

    # ---- Relative bioavailability F1 by formulation and food (Table 2) ----
    lfdepot <- fixed(log(1)); label("Relative bioavailability F1, oral solution fasted (reference) (unitless)") # Table 2 'F1 of solution in the fasted state' 1.00 (fixed)
    lfdepot_solfed <- fixed(log(0.884)); label("Relative bioavailability F1, oral solution fed (unitless)") # Table 2 'Solution in the fed state' 0.884 (fixed)
    lfdepot_tab025 <- fixed(log(0.725)); label("Relative bioavailability F1, 0.25 mg tablet fed (unitless)") # Table 2 '0.25 mg tablet in the fed state' 0.725 (fixed)
    lfdepot_tab1 <- log(0.973); label("Relative bioavailability F1, 1 mg tablet fed (unitless)") # Table 2 '1 mg tablet in the fed state' 0.973 (RSE 5.2%)
    lfdepot_tab2 <- fixed(log(0.857)); label("Relative bioavailability F1, 2 mg tablet fed (unitless)") # Table 2 '2 mg tablet in the fed state' 0.857 (fixed)
    lfdepot_tab3 <- log(0.843); label("Relative bioavailability F1, 3 mg tablet fed (unitless)") # Table 2 '3 mg tablet in the fed state' 0.843 (RSE 4.2%)
    lfdepot_mix25 <- fixed(log(0.831)); label("Relative bioavailability F1, 2.5 mg as 2 x 0.25 mg + 1 x 2 mg tablets fed (unitless)") # Table 2 '2.5 mg (2 x 0.25 mg tablets and 1 x 2 mg tablet) in the fed state' 0.831 (fixed)
    lfdepot_mix30 <- fixed(log(0.813)); label("Relative bioavailability F1, 3.0 mg as 4 x 0.25 mg + 1 x 2 mg tablets fed (unitless)") # Table 2 '3.0 mg (4 x 0.25 mg tablets and 1 x 2 mg tablet) in the fed state' 0.813 (fixed)

    # ---- PK covariate effects (Table 2 and its footnote equations) ----
    cov_wt_cl <- fixed(0.75); label("Power exponent of (WT/64.0) on CL/F (unitless)") # Table 2 'CL/F Effect of WT' 0.750 (fixed)
    cov_wt_vc <- fixed(1); label("Power exponent of (WT/64.0) on V2/F (unitless)") # Table 2 'V2/F Effect of WT' 1.00 (fixed)
    cov_wt_vp <- fixed(1); label("Power exponent of (WT/64.0) on V3/F (unitless)") # Table 2 'V3/F Effect of WT' 1.00 (fixed)
    cov_sexf_cl <- log(0.874); label("Log multiplicative effect of female sex on CL/F (unitless)") # Table 2 'CL/F Effect of sex' 0.874 (RSE 3.5%)
    cov_race_japanese_cl <- log(0.868); label("Log multiplicative effect of Japanese ethnicity on CL/F (unitless)") # Table 2 'CL/F Effect of ethnicity' 0.868 (RSE 4.1%)
    cov_cld_cl <- log(0.870); label("Log multiplicative effect of CLD-patient population on CL/F (unitless)") # Table 2 'CL/F Effect of subject population' 0.870 (RSE 4.9%)
    cov_cld_vc <- log(1.46); label("Log multiplicative effect of CLD-patient population on V2/F (unitless)") # Table 2 'V2/F Effect of subject population' 1.46 (RSE 7.1%)

    # ---- PD structural parameters (Table 2, 'PD parameters') ----
    lktr <- log(0.0320); label("Platelet-precursor maturation (transit) rate constant KM (1/h)") # Table 2 'KM' 0.0320 /h (RSE 5.3%)
    lkout <- log(0.00863); label("Platelet elimination rate constant KL (1/h)") # Table 2 'KL' 0.00863 /h (RSE 10.2%)
    lslope <- log(9.08); label("Linear drug-effect slope SLOP on plasma lusutrombopag (mL/ug)") # Table 2 'Typical SLOP' 9.08 mL/ug (RSE 4.8%)
    cov_cps_ge9_slope <- log(1.69); label("Log multiplicative effect of Child-Pugh score >= 9 on SLOP (unitless)") # Table 2 'Effect of CPS >= 9' 1.69 (RSE 12.7%)
    lrbase <- log(3.92); label("Baseline platelet count PLT0 (10^4/uL)") # Table 2 'PLT0' 3.92 x 10^4/uL (RSE 1.6%)

    # ---- Interindividual variability (Table 2, variances) ----
    etalcl ~ 0.0880 # Table 2 'Variance for CL/F' 0.0880 (CV 29.7%)
    etalvc ~ 0.104 # Table 2 'Variance for V2/F' 0.104 (CV 32.2%)
    etalka ~ 0.169 # Table 2 'Variance for KA' 0.169 (CV 41.1%)
    etalktr ~ 0.109 # Table 2 'Variance for KM' 0.109 (CV 33.0%)
    etalkout ~ 0.423 # Table 2 'Variance for KL' 0.423 (CV 65.0%)
    etalslope ~ 0.287 # Table 2 'Variance for SLOP' 0.287 (CV 53.6%)
    etalrbase ~ 0.0703 # Table 2 'Variance for PLT0' 0.0703 (CV 26.5%)

    # ---- Residual error (Table 2, 'Intraindividual variability') ----
    propSd <- 0.180; label("Proportional residual error on lusutrombopag concentration (fraction)") # Table 2 PK 'Standard deviation for proportional residual error' 0.180
    propSd_PLT <- 0.106; label("Proportional residual error on platelet count (fraction)") # Table 2 PD 'Standard deviation for proportional residual error' 0.106
    addSd_PLT <- 0.245; label("Additive residual error on platelet count (10^4/uL)") # Table 2 PD 'Standard deviation for additive residual error' 0.245 x 10^4/uL
  })

  model({
    # ---- Indicators ----
    # Subject population of Methods Eq. 2: 1 = thrombocytopenic CLD patient.
    cld <- 1 - DIS_HEALTHY
    # Table 2 footnote: CPS2 = 1 for a Child-Pugh score >= 9.
    cps_ge9 <- 0
    if (SCORE_CHILD_PUGH >= 9) cps_ge9 <- 1
    # Formulation/food: the seven indicators are mutually exclusive; all zero
    # is the oral solution in the fasted state (F1 = 1 reference).
    form_ref <- 1 - FORM_LUSUTROMBOPAG_SOLFED - FORM_LUSUTROMBOPAG_TAB025 -
      FORM_LUSUTROMBOPAG_TAB1 - FORM_LUSUTROMBOPAG_TAB2 -
      FORM_LUSUTROMBOPAG_TAB3 - FORM_LUSUTROMBOPAG_MIX25 -
      FORM_LUSUTROMBOPAG_MIX30

    # ---- Individual PK parameters (Table 2 footnote equations) ----
    cl <- exp(lcl + etalcl + cov_sexf_cl * SEXF + cov_race_japanese_cl * RACE_JAPANESE + cov_cld_cl * cld) *
      (WT / 64.0)^cov_wt_cl
    vc <- exp(lvc + etalvc + cov_cld_vc * cld) * (WT / 64.0)^cov_wt_vc
    vp <- exp(lvp) * (WT / 64.0)^cov_wt_vp
    q <- exp(lq)
    vp2 <- exp(lvp2)
    q2 <- exp(lq2)
    # The solution in the fed state has its own KA and lag time; IIV on KA is
    # shared by both.
    ka <- exp(lka * (1 - FORM_LUSUTROMBOPAG_SOLFED) + lka_solfed * FORM_LUSUTROMBOPAG_SOLFED + etalka)
    tlag <- exp(ltlag * (1 - FORM_LUSUTROMBOPAG_SOLFED) + ltlag_solfed * FORM_LUSUTROMBOPAG_SOLFED)
    fdepot <- exp(lfdepot) * form_ref +
      exp(lfdepot_solfed) * FORM_LUSUTROMBOPAG_SOLFED +
      exp(lfdepot_tab025) * FORM_LUSUTROMBOPAG_TAB025 +
      exp(lfdepot_tab1) * FORM_LUSUTROMBOPAG_TAB1 +
      exp(lfdepot_tab2) * FORM_LUSUTROMBOPAG_TAB2 +
      exp(lfdepot_tab3) * FORM_LUSUTROMBOPAG_TAB3 +
      exp(lfdepot_mix25) * FORM_LUSUTROMBOPAG_MIX25 +
      exp(lfdepot_mix30) * FORM_LUSUTROMBOPAG_MIX30

    # ---- Individual PD parameters ----
    ktr <- exp(lktr + etalktr)
    kout <- exp(lkout + etalkout)
    slope <- exp(lslope + etalslope + cov_cps_ge9_slope * cps_ge9)
    rbase <- exp(lrbase + etalrbase)
    # Steady-state production rate KPR = PLT0 x KL (Methods).
    kin <- rbase * kout

    # ---- Micro-constants ----
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # ---- PK ODEs (Figure 1: Comp1 depot, Comp2 central, Comp3/Comp4 peripheral) ----
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1 -
      k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    alag(depot) <- tlag
    f(depot) <- fdepot

    # Doses in mg and volumes in L give mg/L (= ug/mL); x 1000 for ng/mL.
    Cc <- 1000 * central / vc

    # ---- PD ODEs (Methods Eqs. 3-8) ----
    # SLOP is in mL/ug, so the drug effect uses the concentration in ug/mL.
    eff <- slope * Cc / 1000
    d/dt(precursor1) <- kin * (1 + eff) - ktr * precursor1
    d/dt(precursor2) <- ktr * precursor1 - ktr * precursor2
    d/dt(precursor3) <- ktr * precursor2 - ktr * precursor3
    d/dt(precursor4) <- ktr * precursor3 - ktr * precursor4
    d/dt(circ) <- ktr * precursor4 - kout * circ

    # Steady-state initial conditions (Methods): P1(0)-P4(0) = KPR/KM, PLT(0) = PLT0.
    precursor1(0) <- kin / ktr
    precursor2(0) <- kin / ktr
    precursor3(0) <- kin / ktr
    precursor4(0) <- kin / ktr
    circ(0) <- rbase

    PLT <- circ

    Cc ~ prop(propSd)
    PLT ~ add(addSd_PLT) + prop(propSd_PLT)
  })
}
