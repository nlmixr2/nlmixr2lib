Krishnatry_2022_molibresib_platelets <- function() {
  description <- "Semimechanistic PK/PD model of thrombocytopenia for oral molibresib (GSK525762, a BET bromodomain inhibitor) in adults with advanced solid tumours. The PK layer is the Krishnatry 2021 liver-compartment autoinduction model of molibresib and its active metabolite composite GSK3529246 (all PK values fixed, as the platelet fit used individual post hoc PK parameters from that model). The PD layer is a Friberg myelosuppression model: a proliferating megakaryocyte pool, three maturation transit compartments and circulating platelets, with one shared rate constant ktr = kprol. The total active moiety concentration (molibresib plus GSK3529246, umol/L, equal potency assumed) inhibits proliferation through an Emax function with Emax fixed near 1, and circulating platelets feed back on proliferation as (baseline / circ)^gamma. Tumour type changes the feedback exponent gamma: +37% for gastrointestinal stromal tumour and -31% for NUT carcinoma or prostate cancer. Log-normal IIV on baseline, ktr, gamma and EC50; additive residual error on log platelet count."
  reference <- paste(
    "Krishnatry AS, Hanze E, Bergsma T, Dhar A, Prohn M, Ferron-Brady G",
    "(2022). Exposure-response analysis of adverse events associated with",
    "molibresib and its active metabolites in patients with solid tumors.",
    "CPT Pharmacometrics Syst Pharmacol 11(5):556-568.",
    "doi:10.1002/psp4.12724. Platelet structure from the final NONMEM",
    "control stream (Supplementary Text S1) and Figure 1; platelet",
    "parameter values from Table 3b. PK layer from Krishnatry AS et al.",
    "(2021) CPT Pharmacometrics Syst Pharmacol 10(7):709-722,",
    "doi:10.1002/psp4.12639 (Table 3, Run 32), packaged as",
    "Krishnatry_2021_molibresib.",
    sep = " "
  )
  vignette <- "Krishnatry_2022_molibresib_adverse_events"
  # The PK layer runs in molar units (Krishnatry 2021 Methods); the platelet
  # EC50 is in umol/L of total active moiety (Krishnatry 2022 Table 3).
  # Dose in umol = dose in mg / 424 * 1000 (molibresib 424 g/mol).
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "PK layer only: power scaling of the molibresib and GSK3529246 central volumes normalised at 70 kg (Krishnatry 2021 Table 3 and Supplementary Text S2). The platelet fit took individual post hoc PK parameters, which already carried each patient's weight.",
      source_name = "WT"
    ),
    AST = list(
      description = "Aspartate aminotransferase, time-varying",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "PK layer only: power scaling of GSK3529246 clearance normalised at 28 U/L with exponent -0.194. The platelet control stream (Krishnatry 2022 Supplementary Text S1) applies it explicitly: POWAST = -0.194, COVAST_MCL = (AST/28)**POWAST, MCL = IMCL*COVAST_MCL.",
      source_name = "AST"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumour indicator (1 = GIST, 0 = other tumour type)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream CANCER = 3 (Supplementary Text S1: IF(CANCER.EQ.3) COVCAN_FB = (1+THETA(6))). Multiplies the feedback exponent gamma by (1 + 0.370). 13 of 193 patients (7%), all in Part 2 (Table S1). Mutually exclusive with TUMTP_NUT and TUMTP_HRPC.",
      source_name = "CANCER"
    ),
    TUMTP_NUT = list(
      description = "NUT (nuclear protein in testis) carcinoma indicator (1 = NUT carcinoma, 0 = other tumour type)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream CANCER = 7. Shares one estimated effect with prostate cancer (CANCER = 8): Supplementary Text S1 IF(CANCER.GE.7) COVCAN_FB = (1+THETA(7)), which multiplies gamma by (1 - 0.306). 30 of 193 patients (16%; Table S1).",
      source_name = "CANCER"
    ),
    TUMTP_HRPC = list(
      description = "Prostate cancer (castration-resistant) indicator (1 = prostate cancer, 0 = other tumour type)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Control stream CANCER = 8; the prostate cohort of study BET115521 was castration-resistant. Shares the NUT-carcinoma effect on gamma (1 - 0.306). 35 of 193 patients (18%; Table S1).",
      source_name = "CANCER"
    )
  )

  covariatesDataExcluded <- list(
    PLT_BL = list(
      description = "Observed baseline platelet count",
      units = "10^9/L",
      type = "continuous",
      notes = "Selected by the GAM screen on ktr and added in forward inclusion, then removed in backward elimination (Results, Covariate analysis).",
      source_name = "BPLT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Selected by the GAM screen on EC50 and added in forward inclusion, then removed in backward elimination.",
      source_name = "AGE"
    ),
    PRIOR_PLATINUM = list(
      description = "Prior platinum-based chemotherapy",
      units = "(binary)",
      type = "binary",
      notes = "Selected by the GAM screen on baseline platelet count and EC50; not retained.",
      source_name = "PPTF"
    ),
    PRIOR_TAXANE = list(
      description = "Prior taxane-based chemotherapy",
      units = "(binary)",
      type = "binary",
      notes = "Selected by the GAM screen on EC50; not retained.",
      source_name = "PTAX"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "molibresib", units = "umol", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "molibresib", units = "umol", specimen = "tissue", verified = TRUE),
    transit1_gsk3529246 = list(
      analyte = "GSK3529246 (active metabolite composite of molibresib)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(analyte = "molibresib", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "molibresib", units = "umol", specimen = "plasma", verified = TRUE),
    enzyme = list(
      analyte = "relative amount of the hepatic enzyme (CYP3A4) that clears molibresib",
      units = "(fraction of baseline)",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_gsk3529246 = list(
      analyte = "GSK3529246 (active metabolite composite of molibresib)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_gsk3529246 = list(
      analyte = "GSK3529246 (active metabolite composite of molibresib)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    prol = list(
      analyte = "platelet precursor (proliferating megakaryocyte pool)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "platelet precursor (transit 1)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "platelet precursor (transit 2)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "platelet precursor (transit 3)",
      units = "10^9/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    circ = list(analyte = "platelet count", units = "10^9/L", specimen = "whole blood", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 193L,
    n_studies = 1L,
    age_range = "16-86 years (median 58; Table S1)",
    weight_range = "34-120 kg (median 69.9 in Table S1; 69.6 in the Results text)",
    sex_female_pct = 53,
    race_ethnicity = c(White = 83, Asian = 6, Black = 6, Missing = 5),
    disease_state = "Advanced solid tumours: breast 23%, colorectal 23%, prostate 18%, NUT carcinoma 16%, lung 12%, gastrointestinal stromal tumour 7%, neuroblastoma 1%, multiple myeloma <1% (Table S1).",
    dose_range = "Part 1: 2-100 mg once daily or 20-40 mg twice daily (amorphous free base), 80 mg once daily besylate substudy; Part 2: 75 mg once daily besylate salt (Table 1).",
    regions = "Not reported.",
    notes = "First-time-in-human phase I/II study BET115521. 2526 platelet counts from 193 patients (Table 1). Dose interruptions, reductions and alternate-day dosing were allowed for grade 3-4 thrombocytopenia. NONMEM 7.4, FOCE with interaction; PK parameters were individual post hoc estimates from the Krishnatry 2021 model."
  )

  ini({
    # ------------------------------------------------------------------
    # PK layer: Krishnatry 2021 Table 3 (Run 32), identical to
    # Krishnatry_2021_molibresib. Every PK value is fixed here because the
    # platelet model was fitted on individual post hoc PK parameters read
    # from the data set (Supplementary Text S1: 'PK from run 32', KA = IKA,
    # CL = ICL, V = IV, ...). The 2021 IIV is carried, also fixed, so that a
    # simulation draws individual PK as the platelet data set held it.
    # ------------------------------------------------------------------
    lka <- fixed(log(4.08))
    label("Molibresib absorption rate constant ka (1/h)") # Krishnatry 2021 Table 3 ka 4.08 /h
    lcl <- fixed(log(9.02))
    label("Molibresib clearance CL/F at baseline enzyme amount (L/h)") # Krishnatry 2021 Table 3 CL/F 9.02 L/h
    lvc <- fixed(log(53.1))
    label("Molibresib central volume V1/F at 70 kg (L)") # Krishnatry 2021 Table 3 V1/F 53.1 L
    lq_liver <- fixed(log(55.0))
    label("Liver plasma flow Qh (L/h)") # Krishnatry 2021 Table 3 Qh 55.0 L/h Fixed; Krishnatry 2022 Text S1 QH = EXP(4.007333)
    lv_liver <- fixed(log(1.50))
    label("Liver volume Vh (L)") # Krishnatry 2021 Table 3 Vh 1.50 L Fixed; Krishnatry 2022 Text S1 VH = EXP(0.4054651)
    lq <- fixed(log(0.999))
    label("Molibresib intercompartmental clearance Q1 (L/h)") # Krishnatry 2021 Table 3 Q1 0.999 L/h
    lvp <- fixed(log(17.4))
    label("Molibresib peripheral volume V2/F (L)") # Krishnatry 2021 Table 3 V2/F 17.4 L
    ltlag <- fixed(log(0.132))
    label("Absorption lag time ALAG (h)") # Krishnatry 2021 Table 3 ALAG 0.132 h
    lslope <- fixed(log(0.922))
    label("Linear induction slope on enzyme production; per umol/L of molibresib in the liver (L/umol)") # Krishnatry 2021 Table 3 Slope 0.922
    lkin <- fixed(log(0.00550))
    label("Enzyme production rate kin; also the enzyme turnover rate kout (1/h)") # Krishnatry 2021 Table 3 kin 0.00550 /h Fixed
    lktr_gsk3529246 <- fixed(log(11.5))
    label("GSK3529246 transit rate constant mka (1/h)") # Krishnatry 2021 Table 3 mka 11.5 /h
    lcl_gsk3529246 <- fixed(log(12.8))
    label("GSK3529246 clearance mCL/F at AST 28 U/L (L/h)") # Krishnatry 2021 Table 3 mCL/F 12.8 L/h
    lvc_gsk3529246 <- fixed(log(62.1))
    label("GSK3529246 central volume mV1/F at 70 kg (L)") # Krishnatry 2021 Table 3 mV1/F 62.1 L
    lq_gsk3529246 <- fixed(log(5.63))
    label("GSK3529246 intercompartmental clearance mQ1 (L/h)") # Krishnatry 2021 Table 3 mQ1 5.63 L/h
    lvp_gsk3529246 <- fixed(log(140))
    label("GSK3529246 peripheral volume mV2/F (L)") # Krishnatry 2021 Table 3 mV2/F 140 L
    cov_wt_vc <- fixed(0.717)
    label("Power exponent of body weight on V1/F and mV1/F, normalised at 70 kg (unitless)") # Krishnatry 2021 Table 3 'WT on V1/F and mV1/F' 0.717
    cov_ast_cl_gsk3529246 <- fixed(-0.194)
    label("Power exponent of AST on GSK3529246 clearance, normalised at 28 U/L (unitless)") # Krishnatry 2021 Table 3 'AST on mCL/F' -0.194; Krishnatry 2022 Text S1 POWAST=-0.194

    etalka ~ fixed(1.65) # Krishnatry 2021 Table 3 omega2 ka 1.65
    etalcl ~ fixed(0.205) # Krishnatry 2021 Table 3 omega2 CL/F 0.205
    etalvc ~ fixed(0.0687) # Krishnatry 2021 Table 3 omega2 V1/F 0.0687
    etalktr_gsk3529246 ~ fixed(0.488) # Krishnatry 2021 Table 3 omega2 mka 0.488
    etalcl_gsk3529246 + etalvc_gsk3529246 ~ fixed(c(0.227, 0.174, 0.206)) # Krishnatry 2021 Table 3 omega2 mCL/F 0.227, covariance 0.174, omega2 mV1/F 0.206

    # ------------------------------------------------------------------
    # Platelet layer: Krishnatry 2022 Table 3b (final platelet model).
    # Supplementary Text S1 estimates THETA(1)-THETA(5) on the log scale
    # (MU_k = THETA(k); parameter = EXP(MU_k + ETA(k))). The $THETA and
    # $OMEGA values printed in Text S1 are the structural-model (Table 3a)
    # values; Table 3b holds the final estimates and is used here.
    # ------------------------------------------------------------------
    lrbase <- log(257)
    label("Baseline platelet count BASE (10^9/L)") # Table 3b 'Baseline platelets' BSLN 257 (95% CI 244-271)
    lktr <- log(0.0347)
    label("Platelet maturation rate constant ktr = kprol (1/h)") # Table 3b 'Maturation rate' ktr 0.0347 /h (95% CI 0.0331-0.0365); MTT = 4/ktr = 115 h (Results)
    lpow_feedback <- log(0.157)
    label("Feedback power gamma on (BASE / circ) for the reference tumour types (unitless)") # Table 3b 'Feedback power term' gamma 0.157 (95% CI 0.137-0.179)
    lec50 <- log(4.85)
    label("Total active moiety concentration at half-maximal inhibition of proliferation EC50 (umol/L)") # Table 3b 'Drug effect EC50' 4.85 uM (95% CI 4.22-5.56); Text S1 '$THETA (-15,1.57) ; EC50; nM; LOG' -- the unit tag 'nM' contradicts Table 3 and the umol/L PK, see vignette
    lemax <- fixed(-0.001)
    label("Maximal fractional inhibition of proliferation Emax, log scale (unitless)") # Text S1 '$THETA -0.001 FIX ; EMAX; -; LOG', EMAX = EXP(-0.001) = 0.999; Table 2a Run 209 'Emax fixed to 1'
    cov_tumtp_gist_pow_feedback <- 0.370
    label("Fractional change in gamma for gastrointestinal stromal tumour (unitless)") # Table 3b 'Feedback GIST' 0.370 (RSE 41.3%, 95% CI 0.0707-0.67); Text S1 COVCAN_FB = (1+THETA(6))
    cov_tumtp_nut_hrpc_pow_feedback <- -0.306
    label("Fractional change in gamma for NUT carcinoma or prostate cancer (unitless)") # Table 3b 'Feedback NC, prostate' -0.306 (RSE 24.7%, 95% CI -0.454 to -0.158); Text S1 COVCAN_FB = (1+THETA(7))

    # Table 3b reports omega^2; CV% = 100*sqrt(omega^2) per its footnote.
    etalrbase ~ 0.121 # Table 3b omega2 baseline 0.121 (CV 34.8%)
    etalktr ~ 0.0171 # Table 3b omega2 ktr 0.0171 (CV 13.1%)
    etalpow_feedback ~ 0.218 # Table 3b omega2 gamma 0.218 (CV 46.7%)
    etalec50 ~ 0.383 # Table 3b omega2 EC50 0.383 (CV 61.9%)

    # Text S1 $ERROR: IPRED = LOG(A(13)), Y = IPRED + EPS(1), so sigma is
    # an additive variance on log platelet count.
    expSd <- sqrt(0.0763)
    label("Additive residual error SD on log platelet count (unitless)") # Table 3b 'Proportional residual error' sigma1.1 0.0763 (a variance); SD = sqrt(0.0763) = 0.276
  })

  model({
    # ---------------- PK layer (Krishnatry 2021) ----------------
    mult_wt_vc <- (WT / 70)^cov_wt_vc
    mult_ast_cl_gsk3529246 <- (AST / 28)^cov_ast_cl_gsk3529246

    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * mult_wt_vc
    q_liver <- exp(lq_liver)
    v_liver <- exp(lv_liver)
    q <- exp(lq)
    vp <- exp(lvp)
    tlag <- exp(ltlag)
    slope <- exp(lslope)
    kin <- exp(lkin)
    kout <- kin

    ktr_gsk3529246 <- exp(lktr_gsk3529246 + etalktr_gsk3529246)
    cl_gsk3529246 <- exp(lcl_gsk3529246 + etalcl_gsk3529246) * mult_ast_cl_gsk3529246
    vc_gsk3529246 <- exp(lvc_gsk3529246 + etalvc_gsk3529246) * mult_wt_vc
    q_gsk3529246 <- exp(lq_gsk3529246)
    vp_gsk3529246 <- exp(lvp_gsk3529246)

    k12 <- q / vc
    k21 <- q / vp
    kel_gsk3529246 <- cl_gsk3529246 / vc_gsk3529246
    k12_gsk3529246 <- q_gsk3529246 / vc_gsk3529246
    k21_gsk3529246 <- q_gsk3529246 / vp_gsk3529246

    # Liver model (Text S1 $DES): EH = CL*A(6)/QH, FH = 1 - EH. The 1E-9
    # numerical guard on the liver concentration is omitted.
    ch <- liver / v_liver
    eh <- cl * enzyme / q_liver
    fh <- 1 - eh
    k_liver_central <- q_liver * fh / v_liver
    k_liver_transit1 <- q_liver * eh / v_liver
    k_central_liver <- q_liver / vc

    enzyme(0) <- 1

    d/dt(depot) <- -ka * depot
    d/dt(liver) <- ka * depot - k_liver_central * liver + k_central_liver * central - k_liver_transit1 * liver
    d/dt(transit1_gsk3529246) <- k_liver_transit1 * liver - ktr_gsk3529246 * transit1_gsk3529246
    d/dt(central) <- k_liver_central * liver - k_central_liver * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(enzyme) <- kin * (1 + slope * ch) - kout * enzyme
    d/dt(central_gsk3529246) <- ktr_gsk3529246 * transit1_gsk3529246 - k12_gsk3529246 * central_gsk3529246 + k21_gsk3529246 * peripheral1_gsk3529246 - kel_gsk3529246 * central_gsk3529246
    d/dt(peripheral1_gsk3529246) <- k12_gsk3529246 * central_gsk3529246 - k21_gsk3529246 * peripheral1_gsk3529246

    alag(depot) <- tlag

    Cc <- central / vc
    Cc_gsk3529246 <- central_gsk3529246 / vc_gsk3529246

    # ---------------- Platelet layer (Krishnatry 2022) ----------------
    # Text S1: COVCAN_FB = 1, (1+THETA(6)) if CANCER = 3 (GIST),
    # (1+THETA(7)) if CANCER >= 7 (NUT carcinoma, prostate).
    tumtp_nut_hrpc <- TUMTP_NUT + TUMTP_HRPC
    cov_tumtp_pow_feedback <- 1 + cov_tumtp_gist_pow_feedback * TUMTP_GIST + cov_tumtp_nut_hrpc_pow_feedback * tumtp_nut_hrpc

    rbase <- exp(lrbase + etalrbase)
    ktr <- exp(lktr + etalktr)
    pow_feedback <- cov_tumtp_pow_feedback * exp(lpow_feedback + etalpow_feedback)
    ec50 <- exp(lec50 + etalec50)
    emax <- exp(lemax)

    # Total active moiety (umol/L): EFFCONC = A(4)/V + A(7)/MV
    ctam <- Cc + Cc_gsk3529246
    edrug <- emax * ctam / (ec50 + ctam)
    feedback <- (rbase / circ)^pow_feedback

    prol(0) <- rbase
    transit1(0) <- rbase
    transit2(0) <- rbase
    transit3(0) <- rbase
    circ(0) <- rbase

    d/dt(prol) <- ktr * prol * (1 - edrug) * feedback - ktr * prol
    d/dt(transit1) <- ktr * prol - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(circ) <- ktr * transit3 - ktr * circ

    circ ~ lnorm(expSd)
  })
}
