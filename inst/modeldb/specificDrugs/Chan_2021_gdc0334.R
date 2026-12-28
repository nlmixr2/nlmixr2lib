Chan_2021_gdc0334 <- function() {
  description <- paste(
    "Two-compartment population PK model for oral GDC-0334, a small-molecule",
    "TRPA1 inhibitor, in healthy adult volunteers of the first-in-human phase 1",
    "trial, with first-order absorption after a lag time. Food raises the",
    "absorption rate constant, lengthens the lag time and raises relative",
    "bioavailability by 46%; ka and the lag time are estimated separately for",
    "the fasted and fed states. Linked to a direct sigmoid inhibitory Emax",
    "model of the allyl isothiocyanate (AITC)-induced dermal blood flow",
    "response (baseline-normalised AUC over 0-10 min after topical AITC), in",
    "which the drug-free response and the maximum inhibition both scale with",
    "the pre-challenge dermal blood flow (Chan 2021).",
    sep = " "
  )
  reference <- paste(
    "Chan P, Ding HT, Liederer BM, Mao J, Belloni P, Chen L, Gao SS,",
    "Joseph V, Yang X, Lin JS, Mitra MS, Putnam WS, Quartino A, Bauer RN,",
    "Pan L.",
    "Translational and pharmacokinetic-pharmacodynamic application for the",
    "clinical development of GDC-0334, a novel TRPA1 inhibitor.",
    "Clin Transl Sci. 2021;14(5):1945-1954. doi:10.1111/cts.13049.",
    "PopPK estimates in Table 4 and the Data S1 NONMEM code; PK-PD estimates",
    "in Data S1 Table S12 and the Data S1 NONMEM code.",
    sep = " "
  )
  vignette <- "Chan_2021_gdc0334"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    FED = list(
      description = paste(
        "Fed-versus-fasted indicator carried on the DOSE record: 1 = dose",
        "taken with food (high-fat or low-fat meal), 0 = dose taken fasted.",
        "Selects between the separately estimated fasted and fed absorption",
        "rate constants and lag times, and applies the fed relative",
        "bioavailability.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted)",
      notes = paste(
        "Data S1 NONMEM code: FED = FOOD - 1, so the source FOOD column is",
        "coded 1 = fasted, 2 = fed. Time-varying within a subject in the",
        "food-effect part of the trial, where the same 12 subjects received",
        "300 mg fasted, after a high-fat meal and after a low-fat meal with a",
        "washout between periods (Table S1, Figure S1). The model pools the",
        "high-fat and low-fat meals into one fed level; the NCA showed the two",
        "meals raised exposure to the same extent (Table S7), so FED_HIGHFAT",
        "and FED_LOWFAT are deliberately not used.",
        sep = " "
      ),
      source_name = "FOOD"
    ),
    DERMAL_BLOOD_FLOW_BL = list(
      description = paste(
        "Pre-challenge (baseline) dermal blood flow on the forearm, measured",
        "by laser speckle contrast imaging over the 2 minutes before topical",
        "AITC application, on the same image as the PD response.",
        sep = " "
      ),
      units = "(not stated)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the drug-free response and the maximum inhibition as power",
        "terms (DERMAL_BLOOD_FLOW_BL / 40)^theta (Data S1 PK-PD NONMEM code,",
        "BL/40). Image-level: one value per AITC application site, arm and",
        "occasion, so it differs between the screening and post-dose",
        "challenges of the same subject. Median 39.51, range 22.41-72.43",
        "over 390 images (Table S11). The source reports the measurement",
        "only as '(unit)'; laser speckle perfusion units.",
        sep = " "
      ),
      source_name = "BL"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Tested on CL/F, Vc/F and Vp/F in the PopPK forward-addition step",
        "(Table S10 models 105-107) and not retained; also screened for the",
        "PK-PD model (Table S11) and not significant.",
        sep = " "
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Sex on Vp/F entered the full PopPK model (Table S10 model 111) but",
        "was removed in backward elimination (model 115, p = 0.007 against",
        "the p < 0.001 threshold). Not significant for the PK-PD model.",
        sep = " "
      ),
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL/F and Vc/F (Table S10 models 110b-110c) and on the PK-PD model; not retained.",
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "GDC-0334",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "GDC-0334",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "GDC-0334",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 67,
    n_studies = 1,
    n_observations = 1901,
    age_range = "19-56 years",
    age_median = "35.5 years",
    weight_range = "51.2-101 kg",
    weight_median = "72.2 kg",
    sex_female_pct = 35.8,
    race_ethnicity = c(White = 92.5, Other = 7.5),
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Single oral doses of 25-600 mg fasted, 300 mg after a high- or low-fat",
      "meal, 600 mg fed, 1200 mg as 400 mg three times in one day with a",
      "low-fat meal; once-daily oral doses for 28 days of 100 mg fasted or",
      "125 mg with a low-fat meal",
      sep = " "
    ),
    regions = "United Kingdom (single site, Nottingham)",
    notes = paste(
      "First-in-human double-blind, randomised, placebo-controlled phase 1",
      "trial GB40223 (NCT03381144) with single ascending dose, food-effect and",
      "multiple ascending dose parts (Figure S1, Table S1). The PopPK dataset",
      "holds the 67 subjects who received GDC-0334, 24 female and 43 male,",
      "62 White (Table S9; the 2116 samples collected from all 90 enrolled",
      "subjects include placebo). 5.7% of concentrations were below the 1",
      "ng/mL LLOQ and were dropped. The PK-PD analysis used the 50 subjects",
      "with both PK and AITC-challenge data (390 images; 35 female, 44",
      "Caucasian; age 20-56 years, weight 50.8-102.8 kg; Table S11), from",
      "the SAD cohorts and the 100 mg once-daily MAD cohort, with challenges",
      "at screening (drug-free) and after dosing.",
      sep = " "
    )
  )

  ini({
    # --- PopPK: two-compartment disposition (Table 4, column exp(theta)) ---
    # Data S1 NONMEM code: CL = EXP(THETA(1) + ETA(1)) etc., so every
    # structural parameter is log-normal and Table 4 prints exp(theta).
    # All disposition parameters are apparent (divided by the unknown F).
    lcl <- log(16.0)
    label("Apparent clearance CL/F (L/h)")
    # Table 4 row 'CL/F (L/h)' = 16.0 (95% CI 14.4-17.8)
    lvc <- log(141)
    label("Apparent central volume of distribution Vc/F (L)")
    # Table 4 row 'Vc/F (L)' = 141 (95% CI 102-196)
    lq <- log(62.1)
    label("Apparent intercompartmental clearance Q/F (L/h)")
    # Table 4 row 'Q/F (L/h)' = 62.1 (95% CI 55.5-69.4)
    lvp <- log(2650)
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Table 4 row 'Vp/F (L)' = 2650 (95% CI 2350-2980)

    # --- Absorption: separate fasted and fed estimates ---
    # Data S1 code: KA = EXP(THETA(5)*(1-FED) + THETA(10)*FED + ETA(5)) and
    # ALAG1 = EXP(THETA(6)*(1-FED) + THETA(11)*FED + ETA(6)); ETA(6) is
    # $OMEGA 0 FIX, so the lag time carries no IIV.
    lka_fasted <- log(0.0932)
    label("Absorption rate constant ka, fasted dose, FED = 0 (1/h)")
    # Table 4 row 'Ka_fasted (1/h)' = 0.0932 (95% CI 0.0801-0.108)
    lka_fed <- log(0.201)
    label("Absorption rate constant ka, fed dose, FED = 1 (1/h)")
    # Table 4 row 'Ka_fed (1/h)' = 0.201 (95% CI 0.170-0.238)
    ltlag_fasted <- log(0.872)
    label("Absorption lag time, fasted dose, FED = 0 (h)")
    # Table 4 row 'Tlag_fasted (h)' = 0.872 (95% CI 0.830-0.915)
    ltlag_fed <- log(0.959)
    label("Absorption lag time, fed dose, FED = 1 (h)")
    # Table 4 row 'Tlag_fed (h)' = 0.959 (95% CI 0.935-0.983)
    cov_fed_fdepot <- log(1.46)
    label("Food effect on relative bioavailability, log scale (unitless)")
    # Table 4 row 'Frel_fed' = 1.46 (95% CI 1.30-1.65) = exp(THETA(9)); Data S1 code F1 = 1*EXP(FED*THETA(9)), fasted F1 = 1

    # --- PK-PD: direct sigmoid inhibitory Emax (Data S1 Table S12) ---
    # Data S1 PK-PD code: IPRED = E0 - DEMAX * PKCONC**DGAM / (DEC50 +
    # PKCONC**DGAM), with TVE0 = THETA(1) * (BL/40)**THETA(6) and TVDEMAX =
    # THETA(2) * (BL/40)**THETA(7).
    le0 <- log(247)
    label("Drug-free AITC-induced dermal blood flow response DE0 at DERMAL_BLOOD_FLOW_BL = 40, AUC0-10 response units (not stated)")
    # Table S12 row 'DE0 (unit in AUC0-10)' = 247 (95% CI 212 to 285)
    lemax <- log(332)
    label("Maximum inhibition of the dermal blood flow response DEmax at DERMAL_BLOOD_FLOW_BL = 40, AUC0-10 response units (not stated)")
    # Table S12 row 'DEmax (unit in AUC0-10)' = 332 (95% CI 224 to 1080)
    hill <- 1.48
    label("Hill coefficient of the concentration-inhibition relationship (unitless)")
    # Table S12 row 'Gamma' = 1.48 (95% CI 0.809 to 9.61); natural-scale THETA(4) in the Data S1 code
    ec50_hill <- 1480
    label("EC50 raised to the Hill coefficient, DEC50 ((ng/mL)^1.48)")
    # Table S12 row 'DEC50 (ng/mL)' = 1480 (95% CI 191 to 4.25E17); natural-scale THETA(3) in the Data S1 code. The fitted term is DEC50 + PKCONC**DGAM, so DEC50 is in (ng/mL)^gamma, not ng/mL; the equivalent EC50 is 1480^(1/1.48) = 138.7 ng/mL
    cov_dermal_blood_flow_bl_e0 <- -1.22
    label("Power exponent of DERMAL_BLOOD_FLOW_BL / 40 on DE0 (unitless)")
    # Table S12 row 'Baseline on DE0' = -1.22 (95% CI -1.78 to -0.673)
    cov_dermal_blood_flow_bl_emax <- -0.793
    label("Power exponent of DERMAL_BLOOD_FLOW_BL / 40 on DEmax (unitless)")
    # Table S12 row 'Baseline on DEmax' = -0.793 (95% CI -1.94 to 0.0764)

    # --- Between-subject variability ---
    # Table 4 omega^2 column; correlations quoted in the Results (15.4% and
    # 73.1%) are reproduced by these covariances.
    etalcl + etalvc ~ c(
      0.0931,
      0.0531, 1.28
    )
    # Table 4 rows 'CL/F' omega2 = 0.0931, 'Vc/F' omega2 = 1.28, 'CL/F:Vc/F' = 0.0531
    etalq + etalvp ~ c(
      0.104,
      0.0817, 0.120
    )
    # Table 4 rows 'Q/F' omega2 = 0.104, 'Vp/F' omega2 = 0.120, 'Q/F:Vp/F' = 0.0817
    etalka ~ 0.0405
    # Table 4 rows 'Ka_fasted' and 'Ka_fed' omega2 = 0.0405, one ETA(5) shared by both food states
    etale0 ~ 0.1296
    # Table S12 row 'DE0' omega2 = 0.0324 for ETA(1); the Data S1 PK-PD code applies ETA(1) twice (TVE0 = THETA(1)*EXP(ETA(1)) then E0 = TVE0*EXP(ETA(1))), so the fitted log-scale variance of E0 is 4 x 0.0324 = 0.1296

    # --- Residual error ---
    # Data S1 PopPK code: W = SQRT(THETA(7)**2 + THETA(8)**2 * F * F) with
    # $SIGMA 1 FIX, i.e. combined additive + proportional on the SD scale
    # in variance form (combined2).
    addSd <- 3.70
    label("Additive residual error on plasma GDC-0334 (ng/mL)")
    # Table 4 row 'Additive error (ng/ml)' = 3.70 (95% CI 2.72-4.69)
    propSd <- 0.255
    label("Proportional residual error on plasma GDC-0334 (fraction)")
    # Table 4 row 'Proportional error' = 0.255 (95% CI 0.235-0.275)
    addSd_aitc_dermal_blood_flow_auc <- 133
    label("Additive residual error on the dermal blood flow response, AUC0-10 response units (not stated)")
    # Table S12 row 'Additive error (unit in AUC0-10)' = 133 (95% CI 111 to 154); Data S1 code W = THETA(5) with $SIGMA 1 FIX
  })

  model({
    # --- 1. Individual PK parameters ---
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka_fasted * (1 - FED) + lka_fed * FED + etalka)
    tlag <- exp(ltlag_fasted * (1 - FED) + ltlag_fed * FED)
    fdepot <- exp(cov_fed_fdepot * FED)

    # --- 2. Micro-constants ---
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # --- 3. ODEs (ADVAN4 TRANS4) ---
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # --- 4. Plasma concentration ---
    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL (Data S1
    # code S2 = V2/1000).
    Cc <- 1000 * central / vc

    # --- 5. PD: AITC-induced dermal blood flow response ---
    # Driven by the time-matched individual plasma concentration (the
    # source PK-PD dataset carried PopPK post hoc predictions as PKCONC).
    # The response at Cc = 0 is DE0, the screening / placebo response.
    e0 <- exp(le0 + etale0) * (DERMAL_BLOOD_FLOW_BL / 40)^cov_dermal_blood_flow_bl_e0
    emax <- exp(lemax) * (DERMAL_BLOOD_FLOW_BL / 40)^cov_dermal_blood_flow_bl_emax
    aitc_dermal_blood_flow_auc <- e0 - emax * Cc^hill / (ec50_hill + Cc^hill)

    Cc ~ add(addSd) + prop(propSd) + combined2()
    aitc_dermal_blood_flow_auc ~ add(addSd_aitc_dermal_blood_flow_auc)
  })
}
