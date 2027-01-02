Zhao_2022_rivaroxaban_healthy <- function() {
  description <- paste(
    "Population PK/PD model for oral rivaroxaban in healthy Chinese adults",
    "(Zhao 2022, 'Healthy volunteers model' columns of Table 2; single 10,",
    "15 or 20 mg doses, fasted or postprandial). PK: two-compartment model",
    "with sequential zero-order (duration D1) and first-order absorption after",
    "an absorption lag, dose-level-specific relative bioavailability (10, 15",
    "and 20 mg), postprandial effects on bioavailability, D1 and ka, and a",
    "body-mass-index power effect on Vc/F. PD, fitted sequentially on the",
    "individual PK predictions: direct power-law effects of the plasma",
    "concentration on prothrombin time, PT = E0 + K1 * Cc^P1 (body weight and",
    "total cholesterol on E0), and on rivaroxaban-calibrated anti-factor Xa",
    "activity, antiFXa = K2 * Cc^P2 (postprandial effect on K2). The sibling",
    "Zhao_2022_rivaroxaban carries the integrated healthy-volunteer plus",
    "atrial-fibrillation fit with creatinine clearance on CL/F."
  )
  reference <- paste(
    "Zhao N, Liu Z, Xie Q, Wang Z, Sun Z, Xiang Q, Cui Y. A Combined",
    "Pharmacometrics Analysis of Biomarker Distribution Under Treatment With",
    "Standard- or Low-Dose Rivaroxaban in Real-World Chinese Patients With",
    "Nonvalvular Atrial Fibrillation. Front Pharmacol. 2022;13:814724.",
    "doi:10.3389/fphar.2022.814724"
  )
  vignette <- "Zhao_2022_rivaroxaban"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE = list(
      description = "Rivaroxaban dose of the current administration",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Selects the dose-level-specific relative bioavailability factor:",
        "1 (FIX) at 10 mg, 0.867 at 15 mg and 0.608 at 20 mg (Zhao 2022",
        "Table 2). The paper assigned factors only to the 10, 15 and 20 mg",
        "levels; any DOSE other than 15 or 20 receives the 10 mg factor of 1.",
        "Set it equal to the amt of the dose record and carry it on every",
        "record of the dosing interval."
      ),
      source_name = "DOSE"
    ),
    FED = list(
      description = "Postprandial (fed) dosing indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "1 = dose taken postprandially, 0 = fasted ('diet status', Zhao 2022",
        "Table 1). Multiplies relative bioavailability by 1.244, the",
        "zero-order absorption duration D1 by 4.90 and ka by 0.830, and the",
        "anti-factor Xa slope K2 by 1.116 (Table 2 and Results 3.2.1)."
      ),
      source_name = "diet status"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on Vc/F, (BMI / 22.85)^1.364 (Supplementary Table S3",
        "footnote b; Table 2 prints 1.36)."
      ),
      source_name = "BMI"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the PT baseline E0, (WT / 62.8)^-0.159. The reference",
        "62.8 kg is the healthy-volunteer median of Table 1; the paper does",
        "not print the reference value."
      ),
      source_name = "BW"
    ),
    TCHOL = list(
      description = "Total serum cholesterol",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on the PT baseline E0, (TCHOL / 4.30)^-0.0794. The",
        "reference 4.30 mmol/L is the healthy-volunteer median of Table 1;",
        "the paper does not print the reference value. Supply in mmol/L",
        "(divide mg/dL by 38.67)."
      ),
      source_name = "TCHO"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "rivaroxaban", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rivaroxaban", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 304L,
    n_studies = 5L,
    age_range = "18-62 years",
    age_median = "30 years",
    weight_range = "47.0-83.0 kg",
    weight_median = "62.8 kg",
    sex_female_pct = 33.6,
    race_ethnicity = "Chinese (all subjects)",
    disease_state = "Healthy volunteers",
    dose_range = paste(
      "Single oral 10 mg (n = 185), 15 mg (n = 72) or 20 mg (n = 47)",
      "rivaroxaban (Xarelto), fasted (54.9%) or postprandial (45.1%)."
    ),
    regions = "China (Peking University First Hospital and participating centres)",
    renal_function = "CrCL median 103 (71.5-568) mL/min (Zhao 2022 Table 1)",
    notes = paste(
      "Baseline characteristics from Zhao 2022 Table 1 (healthy-volunteer",
      "column); five bioequivalence studies (Supplementary Table S1) in which",
      "PT and anti-factor Xa were sampled during the reference-product",
      "(Xarelto) periods. 4,726 concentrations (16-19 samples over 0-48 h;",
      "4.15% below the LLOQ excluded), 1,213 PT and 861 anti-factor Xa",
      "observations (0, 3, 8 and 12 h). PT by Thromborel S (Siemens);",
      "anti-factor Xa by the BIOPHEN DiXaI chromogenic assay calibrated in",
      "rivaroxaban ng/mL."
    )
  )

  ini({
    # ---- PK (Zhao 2022 Table 2, 'Healthy volunteers model' column)
    lka <- log(0.406)
    label("First-order absorption rate constant ka, fasted (1/h)") # Table 2 Ka = 0.406 (RSE 3.12%)
    ld1 <- log(0.101)
    label("Zero-order absorption duration D1, fasted (h)") # Table 2 D1 = 0.101 (RSE 20.6%)
    ltlag <- log(0.164)
    label("Absorption lag time ALAG1 (h)") # Table 2 ALAG1 = 0.164 (RSE 1.74%)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F1 at the 10 mg reference dose, fasted (fraction)") # Table 2 '10 mg specific factor of F1' = 1, FIX
    lcl <- log(9.1)
    label("Apparent clearance CL/F (L/h)") # Table 2 CL/F = 9.1 (RSE 2.50%)
    lvc <- log(10.9)
    label("Apparent central volume Vc/F at BMI 22.85 kg/m^2 (L)") # Table 2 Vc/F = 10.9 (RSE 4.85%)
    lq <- log(4.40)
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 Q/F = 4.40 (RSE 5.07%)
    lvp <- log(50.9)
    label("Apparent peripheral volume Vp/F (L)") # Table 2 Vp/F = 50.9 (RSE 4.78%)

    cov_dose_15mg_fdepot <- 0.867
    label("Multiplier on relative bioavailability for a 15 mg dose vs 10 mg (fraction)") # Table 2 '15 mg specific factor of F1' = 0.867 (RSE 24.3%)
    cov_dose_20mg_fdepot <- 0.608
    label("Multiplier on relative bioavailability for a 20 mg dose vs 10 mg (fraction)") # Table 2 '20 mg specific factor of F1' = 0.608 (RSE 6.10%)
    cov_fed_fdepot <- 0.244
    label("Fractional increase in relative bioavailability when postprandial (fraction)") # Table 2 'Impact of postprandial status on F1' = 0.244 (RSE 12.1%); Results 3.2.1 'F1 ... of postprandial participants were 24.4% ... greater'
    cov_fed_d1 <- 4.90
    label("Multiplier on D1 when postprandial (unitless)") # Table 2 'Impact of postprandial status on D1' = 4.90 (RSE 15.7%); Results 3.2.1 '4.90-fold greater'
    cov_fed_ka <- 0.830
    label("Multiplier on ka when postprandial (unitless)") # Table 2 'Impact of postprandial status on Ka' = 0.830 (RSE 19.7%); Results 3.2.1 '0.8294-fold'
    cov_bmi_vc <- 1.364
    label("Power exponent of (BMI / 22.85) on Vc/F (unitless)") # Supplementary Table S3 footnote b 'V=exp(2.392+ln(BMI/22.85)*1.364)'; Table 2 'Impact of BMI on Vc/F' = 1.36 (RSE 31.1%)

    # ---- PT (s): PT = E0 + K1 * Cc^P1 (Supplementary Table S4 'Structural model')
    lrbase_PT <- log(11.4)
    label("PT baseline E0 at WT 62.8 kg and TCHOL 4.30 mmol/L (s)") # Table 2 PT E0 = 11.4 (RSE 0.5%)
    lslope_PT <- log(0.00180)
    label("PT power-law coefficient K1, multiplying Cc^P1; unit as printed in Table 2 (s/(ng/mL))") # Table 2 K1 = 0.00180 (RSE 17%)
    lpow_drug_effect_PT <- log(1.37)
    label("Shape factor P1, power on the concentration in the PT model (unitless)") # Table 2 P1 = 1.37 (RSE 2.3%)
    cov_wt_rbase_PT <- -0.159
    label("Power exponent of (WT / 62.8) on the PT baseline (unitless)") # Table 2 'Effect of bodyweight on E0' = -0.159 (RSE 22.6%)
    cov_tchol_rbase_PT <- -0.0794
    label("Power exponent of (TCHOL / 4.30) on the PT baseline (unitless)") # Table 2 'Effect of TCHO on E0' = -0.0794 (RSE 32.6%)

    # ---- Anti-factor Xa activity (ng/mL, rivaroxaban-calibrated):
    # ---- antiFXa = K2 * Cc^P2 (Supplementary Figure S1)
    lslope_antiFXa <- log(0.513)
    label("Anti-factor Xa power-law coefficient K2, fasted, multiplying Cc^P2 (not stated)") # Table 2 K2 = 0.513 (RSE 8.1%)
    lpow_drug_effect_antiFXa <- log(1.10)
    label("Shape factor P2, power on the concentration in the anti-factor Xa model (unitless)") # Table 2 P2 = 1.10 (RSE 1.60%); IIV '0, FIX'
    cov_fed_slope_antiFXa <- 0.116
    label("Fractional increase in K2 when postprandial (fraction)") # Table 2 'Effect of postprandial status on slope' = 0.116 (RSE 22.8%)

    # ---- IIV. Table 2 reports IIV as %CV; converted with log(1 + CV^2) because
    # ---- the paper does not define its CV.
    etald1 ~ log(1 + 1.83^2) # Table 2 D1 IIV 183% (RSE 8.91%)
    etalfdepot ~ log(1 + 0.155^2) # Table 2 '10 mg specific factor of F1' IIV 15.5% (RSE 17.1%), applies at every dose level
    etalcl ~ log(1 + 0.219^2) # Table 2 CL/F IIV 21.9% (RSE 11.0%)
    etalvc ~ log(1 + 0.538^2) # Table 2 Vc/F IIV 53.8% (RSE 6.10%)
    etalq ~ log(1 + 0.779^2) # Table 2 Q/F IIV 77.9% (RSE 7.08%)
    etalvp ~ log(1 + 0.681^2) # Table 2 Vp/F IIV 68.1% (RSE 8.03%)
    etalrbase_PT ~ log(1 + 0.069^2) # Table 2 PT E0 IIV 6.90% (RSE 4.6%)
    etalslope_PT ~ log(1 + 0.249^2) # Table 2 PT K1 IIV 24.9% (RSE 7.7%)
    etalslope_antiFXa ~ log(1 + 0.110^2) # Table 2 anti-Xa K2 IIV 11.0% (RSE 16%)

    # ---- Residual error (Table 2 healthy-volunteer column)
    propSd <- 0.210
    label("Proportional residual error on rivaroxaban concentration (fraction)") # Table 2 'Proportional residual error (%)' = 21.0 (RSE 0.766%)
    addSd <- 1.87
    label("Additive residual error on rivaroxaban concentration (ng/mL)") # Table 2 'Additive residual error (ng/ml)' = 1.87 (RSE 3.89%)
    addSd_PT <- 0.363
    label("Additive residual error on PT (s)") # Table 2 PT 'Additive residual error (s)' = 0.363 (RSE 1.85%)
    propSd_antiFXa <- 0.166
    label("Proportional residual error on anti-factor Xa activity (fraction)") # Table 2 anti-Xa 'Proportional residual error (%)' = 16.6 (RSE 7.60%)
    addSd_antiFXa <- 13.6
    label("Additive residual error on anti-factor Xa activity (ng/mL)") # Table 2 anti-Xa 'Additive residual error (ng/ml)' = 13.6 (RSE 4.30%)
  })
  model({
    # Dose-level-specific relative bioavailability (Table 2): 1 at 10 mg, the
    # tabulated factors at 15 and 20 mg. Postprandial effects are multipliers
    # as the Results text states them (F1 +24.4%, D1 x4.90, ka x0.830).
    f_dose <- 1 + (cov_dose_15mg_fdepot - 1) * (DOSE == 15) +
      (cov_dose_20mg_fdepot - 1) * (DOSE == 20)

    ka <- exp(lka) * cov_fed_ka^FED
    d1 <- exp(ld1 + etald1) * cov_fed_d1^FED
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot + etalfdepot) * f_dose * (1 + cov_fed_fdepot * FED)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (BMI / 22.85)^cov_bmi_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Supplementary Figure S1: the dose enters the depot as a zero-order input
    # of duration D1 after the lag, then moves to the central compartment by
    # first-order absorption. Dose records need rate = -2.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag
    dur(depot) <- d1
    f(depot) <- fdepot

    # mg / L -> ng/mL
    Cc <- 1000 * central / vc

    # Direct power-law PD on the plasma concentration (ng/mL). max(Cc, 0)
    # keeps the non-integer power finite if integration noise takes the
    # concentration slightly below zero.
    cpos <- max(Cc, 0)
    rbase_PT <- exp(lrbase_PT + etalrbase_PT) *
      (WT / 62.8)^cov_wt_rbase_PT * (TCHOL / 4.30)^cov_tchol_rbase_PT
    slope_PT <- exp(lslope_PT + etalslope_PT)
    pow_drug_effect_PT <- exp(lpow_drug_effect_PT)
    PT <- rbase_PT + slope_PT * cpos^pow_drug_effect_PT

    slope_antiFXa <- exp(lslope_antiFXa + etalslope_antiFXa) *
      (1 + cov_fed_slope_antiFXa * FED)
    pow_drug_effect_antiFXa <- exp(lpow_drug_effect_antiFXa)
    antiFXa <- slope_antiFXa * cpos^pow_drug_effect_antiFXa

    Cc ~ add(addSd) + prop(propSd)
    PT ~ add(addSd_PT)
    antiFXa ~ add(addSd_antiFXa) + prop(propSd_antiFXa)
  })
}
