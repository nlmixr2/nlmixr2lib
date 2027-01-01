Zhao_2022_rivaroxaban <- function() {
  description <- paste(
    "Integrated population PK/PD model for oral rivaroxaban in healthy Chinese",
    "adults and Chinese adults with non-valvular atrial fibrillation (Zhao",
    "2022, 'Integrated model' columns of Table 2). PK: two-compartment model",
    "with sequential zero-order (duration D1) and first-order absorption after",
    "an absorption lag, dose-level-specific relative bioavailability (10, 15",
    "and 20 mg), postprandial effects on bioavailability, D1 and ka, a",
    "creatinine-clearance power effect on CL/F and a body-mass-index power",
    "effect on Vc/F; only CL/F, its covariate effect and IIV and the residual",
    "errors were re-estimated, everything else was held at the",
    "healthy-volunteer estimates. PD: direct power-law effects of the plasma",
    "concentration on prothrombin time, PT = E0 + K1 * Cc^P1 (body weight and",
    "total cholesterol on E0), and on rivaroxaban-calibrated anti-factor Xa",
    "activity, antiFXa = K2 * Cc^P2 (postprandial effect on K2). The sibling",
    "Zhao_2022_rivaroxaban_healthy carries the healthy-volunteer-only fit."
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
        "levels and states that other doses cannot be simulated; any DOSE",
        "other than 15 or 20 receives the 10 mg factor of 1. Set it equal to",
        "the amt of the dose record and carry it on every record of the",
        "dosing interval."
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
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cockcroft-Gault creatinine clearance (Zhao 2022 Discussion), raw",
        "mL/min. Power effect on CL/F, (CRCL / 95)^0.61003, as written out in",
        "Supplementary Table S3 footnote a; the Table 2 entry 1.84 is",
        "exp(0.61003)."
      ),
      source_name = "CrCL"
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
        "62.8 kg is the healthy-volunteer median of Table 1 (the PT model was",
        "built on the healthy-volunteer data and held fixed in the integrated",
        "fit); the paper does not print the reference value."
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
    n_subjects = 527L,
    n_studies = 6L,
    age_range = "18-62 years (healthy volunteers); 34-91 years (patients)",
    age_median = "30 years (healthy volunteers); 70 years (patients)",
    weight_range = "47.0-83.0 kg (healthy volunteers); 38-112 kg (patients)",
    weight_median = "62.8 kg (healthy volunteers); 68.2 kg (patients)",
    sex_female_pct = 39.3,
    race_ethnicity = "Chinese (all subjects)",
    disease_state = "304 healthy volunteers and 223 adults with non-valvular atrial fibrillation (NVAF)",
    dose_range = paste(
      "Healthy volunteers: single oral 10 mg (n = 185), 15 mg (n = 72) or",
      "20 mg (n = 47) rivaroxaban (Xarelto), fasted or postprandial.",
      "Patients: 5 mg (n = 1), 10 mg (n = 28), 15 mg (n = 69), 20 mg",
      "(n = 124) or 30 mg (n = 1) once daily at steady state."
    ),
    regions = "China (Peking University First Hospital and participating centres)",
    renal_function = "CrCL median 103 (71.5-568) mL/min in healthy volunteers and 76.3 (26.1-178) mL/min in patients (Zhao 2022 Table 1)",
    notes = paste(
      "Baseline characteristics from Zhao 2022 Table 1; study designs in",
      "Supplementary Table S1 (five bioequivalence studies in healthy",
      "volunteers and one real-world observational study in NVAF). PK data:",
      "4,726 concentrations from the healthy volunteers only (16-19 samples",
      "over 0-48 h); the patients contributed no PK. PD data: 1,213 PT and",
      "861 anti-factor Xa observations from healthy volunteers (0, 3, 8 and",
      "12 h) and 408 PT and 392 anti-factor Xa observations from patients",
      "(pre-dose and 3 h post-dose at steady state). PT by Thromborel S",
      "(Siemens); anti-factor Xa by the BIOPHEN DiXaI chromogenic assay",
      "calibrated in rivaroxaban ng/mL. Female percentage pooled from Table 1",
      "(102 + 105 of 527)."
    )
  )

  ini({
    # ---- PK (Zhao 2022 Table 2, 'Integrated model' column). Everything except
    # ---- CL/F, its CrCL effect and IIV, and the residual errors is FIX at the
    # ---- healthy-volunteer estimates (Results 3.3).
    lka <- fixed(log(0.406))
    label("First-order absorption rate constant ka, fasted (1/h)") # Table 2 Ka = 0.406, FIX
    ld1 <- fixed(log(0.101))
    label("Zero-order absorption duration D1, fasted (h)") # Table 2 D1 = 0.101, FIX
    ltlag <- fixed(log(0.164))
    label("Absorption lag time ALAG1 (h)") # Table 2 ALAG1 = 0.164, FIX
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F1 at the 10 mg reference dose, fasted (fraction)") # Table 2 '10 mg specific factor of F1' = 1, FIX
    lcl <- log(7.39)
    label("Apparent clearance CL/F at CRCL 95 mL/min (L/h)") # Table 2 CL/F = 7.39 (RSE 2.33%); Supplementary Table S2 95% CI 7.10-7.77
    lvc <- fixed(log(10.9))
    label("Apparent central volume Vc/F at BMI 22.85 kg/m^2 (L)") # Table 2 Vc/F = 10.9, FIX
    lq <- fixed(log(4.4))
    label("Apparent intercompartmental clearance Q/F (L/h)") # Table 2 Q/F = 4.4, FIX
    lvp <- fixed(log(50.9))
    label("Apparent peripheral volume Vp/F (L)") # Table 2 Vp/F = 50.9, FIX

    cov_dose_15mg_fdepot <- fixed(0.867)
    label("Multiplier on relative bioavailability for a 15 mg dose vs 10 mg (fraction)") # Table 2 '15 mg specific factor of F1' = 0.867, FIX
    cov_dose_20mg_fdepot <- fixed(0.608)
    label("Multiplier on relative bioavailability for a 20 mg dose vs 10 mg (fraction)") # Table 2 '20 mg specific factor of F1' = 0.608, FIX
    cov_fed_fdepot <- fixed(0.244)
    label("Fractional increase in relative bioavailability when postprandial (fraction)") # Table 2 'Impact of postprandial status on F1' = 0.244, FIX; Results 3.2.1 'F1 ... of postprandial participants were 24.4% ... greater'
    cov_fed_d1 <- fixed(4.90)
    label("Multiplier on D1 when postprandial (unitless)") # Table 2 'Impact of postprandial status on D1' = 4.90, FIX; Results 3.2.1 '4.90-fold greater'
    cov_fed_ka <- fixed(0.830)
    label("Multiplier on ka when postprandial (unitless)") # Table 2 'Impact of postprandial status on Ka' = 0.830, FIX; Results 3.2.1 '0.8294-fold'
    cov_crcl_cl <- 0.61003
    label("Power exponent of (CRCL / 95) on CL/F (unitless)") # Supplementary Table S3 footnote a 'CL=exp(2.00409+ln(CRCL/95)*0.61003)'; Table 2 'Impact of CrCL on CL/F' = 1.84 (RSE 5.72%) = exp(0.61003)
    cov_bmi_vc <- fixed(1.364)
    label("Power exponent of (BMI / 22.85) on Vc/F (unitless)") # Supplementary Table S3 footnote b 'V=exp(2.392+ln(BMI/22.85)*1.364)'; Table 2 'Impact of BMI on Vc/F' = 1.36, FIX

    # ---- PT (s): PT = E0 + K1 * Cc^P1 (Supplementary Table S4 'Structural model')
    lrbase_PT <- fixed(log(11.4))
    label("PT baseline E0 at WT 62.8 kg and TCHOL 4.30 mmol/L (s)") # Table 2 PT E0 = 11.4, FIX
    lslope_PT <- fixed(log(0.00180))
    label("PT power-law coefficient K1, multiplying Cc^P1; unit as printed in Table 2 (s/(ng/mL))") # Table 2 K1 = 0.00180, FIX
    lpow_drug_effect_PT <- fixed(log(1.37))
    label("Shape factor P1, power on the concentration in the PT model (unitless)") # Table 2 P1 = 1.37, FIX
    cov_wt_rbase_PT <- fixed(-0.159)
    label("Power exponent of (WT / 62.8) on the PT baseline (unitless)") # Table 2 'Effect of bodyweight on E0' = -0.159, FIX
    cov_tchol_rbase_PT <- fixed(-0.0794)
    label("Power exponent of (TCHOL / 4.30) on the PT baseline (unitless)") # Table 2 'Effect of TCHO on E0' = -0.0794, FIX

    # ---- Anti-factor Xa activity (ng/mL, rivaroxaban-calibrated):
    # ---- antiFXa = K2 * Cc^P2 (Supplementary Figure S1)
    lslope_antiFXa <- fixed(log(0.513))
    label("Anti-factor Xa power-law coefficient K2, fasted, multiplying Cc^P2 (not stated)") # Table 2 K2 = 0.513, FIX
    lpow_drug_effect_antiFXa <- fixed(log(1.10))
    label("Shape factor P2, power on the concentration in the anti-factor Xa model (unitless)") # Table 2 P2 = 1.10, FIX
    cov_fed_slope_antiFXa <- fixed(0.116)
    label("Fractional increase in K2 when postprandial (fraction)") # Table 2 'Effect of postprandial status on slope' = 0.116, FIX

    # ---- IIV. Table 2 reports IIV as %CV; converted with log(1 + CV^2) because
    # ---- the paper does not define its CV.
    etald1 ~ fixed(log(1 + 1.83^2)) # Table 2 D1 IIV 183%, FIX
    etalfdepot ~ fixed(log(1 + 0.155^2)) # Table 2 '10 mg specific factor of F1' IIV 15.5%, FIX (applies at every dose level)
    etalcl ~ log(1 + 0.471^2) # Table 2 integrated CL/F IIV 47.1% (RSE 3.07%)
    etalvc ~ fixed(log(1 + 0.538^2)) # Table 2 Vc/F IIV 53.8%, FIX
    etalq ~ fixed(log(1 + 0.779^2)) # Table 2 Q/F IIV 77.9%, FIX
    etalvp ~ fixed(log(1 + 0.681^2)) # Table 2 Vp/F IIV 68.1%, FIX
    etalrbase_PT ~ fixed(log(1 + 0.069^2)) # Table 2 PT E0 IIV 6.90%, FIX
    etalslope_PT ~ fixed(log(1 + 0.249^2)) # Table 2 PT K1 IIV 24.9%, FIX
    etalslope_antiFXa ~ fixed(log(1 + 0.110^2)) # Table 2 anti-Xa K2 IIV 11.0%, FIX

    # ---- Residual error (Table 2 integrated column; Supplementary Table S2)
    propSd <- 0.210
    label("Proportional residual error on rivaroxaban concentration (fraction)") # Table 2 integrated 'Proportional residual error (%)' = 21.0 (RSE 0.648%)
    addSd <- 1.95
    label("Additive residual error on rivaroxaban concentration (ng/mL)") # Table 2 integrated 'Additive residual error (ng/ml)' = 1.95 (RSE 7.20%)
    addSd_PT <- 0.372
    label("Additive residual error on PT (s)") # Table 2 integrated PT 'Additive residual error (s)' = 0.372 (RSE 2.55%)
    propSd_antiFXa <- 0.220
    label("Proportional residual error on anti-factor Xa activity (fraction)") # Table 2 integrated anti-Xa 'Proportional residual error (%)' = 22.0 (RSE 3.48%)
    addSd_antiFXa <- 12.0
    label("Additive residual error on anti-factor Xa activity (ng/mL)") # Table 2 integrated anti-Xa 'Additive residual error (ng/ml)' = 12.0 (RSE 8.30%)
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
    cl <- exp(lcl + etalcl) * (CRCL / 95)^cov_crcl_cl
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
