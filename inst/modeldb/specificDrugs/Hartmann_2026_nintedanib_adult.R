Hartmann_2026_nintedanib_adult <- function() {
  description <- paste0(
    "Adult population pharmacokinetic meta-model for oral nintedanib in ",
    "chronic fibrosing interstitial lung disease (Hartmann 2026; pooled ",
    "TOMORROW, INPULSIS-1, INPULSIS-2, SENSCIS and INBUILD). ",
    "One-compartment model with an absorption lag time, first-order ",
    "absorption and first-order elimination. Allometric baseline body ",
    "weight on apparent clearance and volume (fixed exponents 0.75 and 1, ",
    "75 kg reference), a study effect on apparent volume (INPULSIS, and ",
    "SENSCIS plus INBUILD, versus TOMORROW), and relative bioavailability ",
    "carrying baseline age, baseline lactate dehydrogenase, ethnicity ",
    "(Korean, and a composite of all non-White non-Korean groups) and ",
    "systemic-sclerosis-associated ILD. IIV on volume, ka and relative ",
    "bioavailability plus five-occasion IOV on relative bioavailability; ",
    "residual error additive on the log scale. Its individual steady-state ",
    "trough predictions are the CTROUGH exposure input of the companion ",
    "FVC exposure-response meta-models ",
    "modellib('Hartmann_2026_nintedanib_adult_fvc'), ",
    "modellib('Hartmann_2026_nintedanib_adult_fvcpp') and ",
    "modellib('Hartmann_2026_nintedanib_adult_fvcz')."
  )
  reference <- paste(
    "Hartmann S, Janssen J, Ribbing J, Stowasser S, Korell J.",
    "Exposure-Efficacy Meta-Model of Nintedanib in Adult Patients With",
    "Chronic Fibrosing Interstitial Lung Diseases.",
    "CPT Pharmacometrics Syst Pharmacol. 2026;15(1):e70132.",
    "doi:10.1002/psp4.70132. PMCID PMC12823292.",
    "Parameter values are the final estimates in Supplementary Table S4",
    "(Data S1); the model equations follow the adult popPK NONMEM control",
    "stream in Data S2, whose $THETA and $OMEGA blocks are initial",
    "estimates and are used for structure only.",
    sep = " "
  )
  vignette <- "Hartmann_2026_nintedanib_adult"
  units <- list(time = "h", dosing = "mg", concentration = "nmol/L")

  compartmentData <- list(
    depot = list(analyte = "nintedanib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nintedanib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight. Allometric power scaling on apparent clearance and apparent volume of distribution.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed BASELINE value: the control stream (Data S2) uses",
        "WTKGBL in WTCL = (WTKGBL/75)**THETA(6) and WTV = (WTKGBL/75)**THETA(7).",
        "Reference 75 kg is hard-coded in the control stream. Exponents",
        "fixed at 0.75 (CL/F) and 1 (V/F) (Table S2 footnotes a and b;",
        "Table S4 footnote a). PK cohort mean 76.7 kg (SD 16.3) (Table S1)."
      ),
      source_name = "WTKGBL"
    ),
    AGE = list(
      description = "Baseline age. Exponential effect on relative bioavailability centred at 65.39 years.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline value: F1AGEYBL = EXP(THETA(8)*(AGEYBL - 65.39))",
        "in the control stream (Data S2). PK cohort mean 64.4 years",
        "(SD 10.3) (Table S1)."
      ),
      source_name = "AGEYBL"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase. Exponential effect on relative bioavailability centred at 206 U/L.",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline value: F1LDHBL = EXP(THETA(11)*(LDHBL - 206))",
        "in the control stream (Data S2). PK cohort mean 214 U/L (SD 51.0)",
        "(Table S1)."
      ),
      source_name = "LDHBL"
    ),
    RACE_WHITE = list(
      description = "White / Caucasian indicator (1 = White). Reference level of the three-level ethnicity effect on relative bioavailability.",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (White) is the reference level itself; the ethnicity multiplier is exactly 1 when RACE_WHITE = 1.",
      notes = paste(
        "The control stream (Data S2) encodes three mutually exclusive",
        "levels: IF(RACEREG1.EQ.1) F1RACEREG = 1 (White);",
        "IF(RACEREG1.EQ.0.AND.RACEREG3.NE.1) F1RACEREG = (1 + THETA(9))",
        "(not White and not Korean); IF(RACEREG3.EQ.1) F1RACEREG =",
        "(1 + THETA(12)) (Korean). The Other level is derived in model() as",
        "(1 - RACE_WHITE) * (1 - RACE_KOREAN). RACEREG is ethnicity derived",
        "from race and study-site location; Table S4 footnote b lists the",
        "Other group as Chinese/Taiwanese/Indian/Japanese/Other Asian/Black/",
        "American Indian/Alaska Native. A subject with missing ethnicity",
        "falls into Other by the control-stream branches."
      ),
      source_name = "RACEREG1"
    ),
    RACE_KOREAN = list(
      description = "Korean-heritage indicator (1 = Korean). Third level of the ethnicity effect on relative bioavailability.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Korean; White is the multiplicative reference).",
      notes = "IF(RACEREG3.EQ.1) F1RACEREG = (1 + THETA(12)) in the control stream (Data S2). 82 of 1510 PK patients (5.4%) were Korean (Table S1).",
      source_name = "RACEREG3"
    ),
    DIS_SSC_ILD = list(
      description = "Systemic-sclerosis-associated ILD diagnosis indicator (1 = SSc-ILD). Fractional effect on relative bioavailability.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other fibrosing ILD; the most common group).",
      notes = paste(
        "Diagnosis, not study membership: the control stream (Data S2)",
        "uses the diagnosis indicator DIAG6 (IF(DIAG6.EQ.1) F1DIAG6 =",
        "(1 + THETA(10))), and Table S1 counts 288 SSc-ILD patients, the",
        "267 of SENSCIS plus 21 of INBUILD."
      ),
      source_name = "DIAG6"
    ),
    STUDY_INPULSIS = list(
      description = "INPULSIS-1 or INPULSIS-2 trial indicator (1 = enrolled in either). Fractional study effect on apparent volume.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW is the reference study for the volume effect).",
      notes = "Control stream (Data S2): VSTUDY = (1 + THETA(13)) for STUDYIDN 11990032 and 11990034; VSTUDY = 1 for TOMORROW (11990030).",
      source_name = "STUDYIDN (11990032, 11990034)"
    ),
    STUDY_SENSCIS = list(
      description = "SENSCIS trial indicator (1 = enrolled in SENSCIS). Shares one fractional effect on apparent volume with INBUILD.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW is the reference study for the volume effect).",
      notes = "Control stream (Data S2): VSTUDY = (1 + THETA(14)) for STUDYIDN 11990214 (SENSCIS) and 11990247 (INBUILD).",
      source_name = "STUDYIDN (11990214)"
    ),
    STUDY_INBUILD = list(
      description = "INBUILD trial indicator (1 = enrolled in INBUILD). Shares one fractional effect on apparent volume with SENSCIS.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (TOMORROW is the reference study for the volume effect).",
      notes = "Control stream (Data S2): VSTUDY = (1 + THETA(14)) for STUDYIDN 11990214 (SENSCIS) and 11990247 (INBUILD).",
      source_name = "STUDYIDN (11990247)"
    ),
    OCC = list(
      description = "Integer occasion index, 1 to 5, indexing the inter-occasion variability on relative bioavailability.",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "The control stream (Data S2) assigns IOVF = ETA(5) to ETA(9) for",
        "OCC 1 to 5, backed by $OMEGA BLOCK(1) and four BLOCK(1) SAME",
        "blocks, so all five occasions share one variance. The paper does",
        "not define an occasion; records with OCC = 0 carry IIV only",
        "(IOVF = 0 in the control stream)."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1510L,
    n_studies = 5L,
    age_range = "adults; PK cohort mean 64.4 years (SD 10.3)",
    weight_range = "PK cohort mean 76.7 kg (SD 16.3)",
    sex_female_pct = NA_real_,
    race_ethnicity = c(
      Caucasian = 73,
      Japanese = 9.9,
      Chinese = 6.6,
      Korean = 5.4,
      Black = 1.7,
      OtherAsian = 1.5,
      Indian = 1.1,
      Taiwanese = 0.33,
      AmericanIndianAlaskaNative = 0.13,
      Missing = 0.26
    ),
    disease_state = "Chronic fibrosing ILD: idiopathic pulmonary fibrosis 61%, systemic-sclerosis-associated ILD 19%, and other progressive fibrosing ILDs (hypersensitivity pneumonitis, iNSIP, unclassifiable IIP, RA-ILD and others) in INBUILD.",
    dose_range = "Oral nintedanib 50, 100 or 150 mg twice daily (TOMORROW) and 150 mg twice daily (INPULSIS-1/2, SENSCIS, INBUILD); dose reduction and interruption permitted.",
    regions = "Multinational",
    study_breakdown = c(TOMORROW = 340, INPULSIS_1 = 284, INPULSIS_2 = 304, SENSCIS = 267, INBUILD = 315),
    notes = paste0(
      "Baseline characteristics are Supplementary Table S1 (mean (SD)); ",
      "the table does not report sex for the PK cohort, which is why ",
      "sex_female_pct is NA (the 2642-patient FVC cohort was 40% female). ",
      "TOMORROW sampled 10 pre- and post-dose samples per patient, the ",
      "phase 3 trials 2 pre-dose samples. HPLC-MS/MS, LLOQ 0.5 ng/mL; ",
      "concentrations below the LLOQ were omitted."
    )
  )

  # Implementation notes (see the vignette 'Assumptions and deviations'):
  # * central is in mg and vc in L; the observation multiplies by 1853
  #   nM per mg/L (nintedanib free base MW 539.6 g/mol), the literal the
  #   control stream uses in its PK-metric block (CMINNA = F1A*1853*...).
  # * Table S4 reports variance terms in a column headed CV. They are the
  #   SQUARE ROOTS of the $OMEGA / $SIGMA variances (the control-stream
  #   initial $OMEGA 1.5 on ka against the Table S4 value 1.25 = sqrt(1.56)
  #   and $SIGMA 0.197 against 0.445 = sqrt(0.198) cannot be read as
  #   log(1 + CV^2)), so the variances below are the squared values.
  # * The control stream carries $OMEGA 0 FIX on CL (no IIV on CL/F); it
  #   is omitted here because a zero variance adds nothing.
  # * Typical relative bioavailability is fixed at 1 (THETA(5) = 1 FIX),
  #   so CL and V are apparent values.
  ini({
    # ----- Structural parameters (Table S4) -----
    lcl <- log(909); label("Apparent clearance CL/F at 75 kg (L/h)") # Table S4 'Apparent clearance (CL/F)' = 909 L/h (RSE 2.35%)
    lvc <- log(11000); label("Apparent volume V/F at 75 kg in TOMORROW (L)") # Table S4 'Apparent volume (V/F)' = 1.10E+04 L (RSE 4.39%)
    lka <- log(2.85); label("First-order absorption rate constant ka (1/h)") # Table S4 'Absorption rate (ka)' = 2.85 /h (RSE 12.9%)
    ltlag <- log(0.675); label("Absorption lag time (h)") # Table S4 'Lag time (tlag)' = 0.675 h (RSE 6.37%)
    lfdepot <- fixed(log(1)); label("Typical relative bioavailability Frel (unitless)") # Data S2 $THETA 5 '1 FIX ; 5. F1'

    # ----- Allometric exponents (fixed) -----
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/75 on CL/F (unitless)") # Table S4 'Bodyweight on CL/F' = 0.750, footnote a fixed; Data S2 $THETA 6 0.75 FIX
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/75 on V/F (unitless)") # Table S4 'Bodyweight on V/F' = 1.00, footnote a fixed; Data S2 $THETA 7 1 FIX

    # ----- Covariate effects on relative bioavailability (Table S4) -----
    cov_age_fdepot <- 0.0115; label("Exponential coefficient on (AGE - 65.39) for Frel (1/year)") # Table S4 'Age on relative bioavailability (Frel)' = 0.0115 (RSE 14.1%); Data S2 F1AGEYBL = EXP(THETA(8)*(AGEYBL - 65.39))
    cov_ldh_fdepot <- 0.00156; label("Exponential coefficient on (LDH - 206) for Frel (1/(U/L))") # Table S4 'LDH on Frel' = 0.00156 (RSE 18.3%); Data S2 F1LDHBL = EXP(THETA(11)*(LDHBL - 206))
    cov_other_fdepot <- 0.327; label("Fractional change in Frel for the non-White non-Korean ethnicity group (unitless)") # Table S4 'Other ethnicities on Frel' = 0.327 (RSE 13.6%); Data S2 F1RACEREG = (1 + THETA(9))
    cov_korean_fdepot <- -0.152; label("Fractional change in Frel for Korean ethnicity (unitless)") # Table S4 'Korean on Frel' = -0.152 (RSE 35.4%); Data S2 F1RACEREG = (1 + THETA(12))
    cov_sscild_fdepot <- -0.164; label("Fractional change in Frel for SSc-ILD (unitless)") # Table S4 'SSc-ILD on Frel' = -0.164 (RSE 24.1%); Data S2 F1DIAG6 = (1 + THETA(10))

    # ----- Study effects on apparent volume (Table S4) -----
    cov_study_inpulsis_vc <- 0.496; label("Fractional change in V/F for INPULSIS-1 and -2 versus TOMORROW (unitless)") # Table S4 'INPULSIS I and II on V/F' = 0.496 (RSE 19.8%); Data S2 VSTUDY = (1 + THETA(13))
    cov_study_senscis_inbuild_vc <- 0.801; label("Fractional change in V/F for SENSCIS and INBUILD versus TOMORROW (unitless)") # Table S4 'SENSCIS and INBUILD on V/F' = 0.801 (RSE 22.1%); Data S2 VSTUDY = (1 + THETA(14))

    # ----- Inter-individual variability (Table S4; variance = value^2) -----
    etalvc ~ 0.083521 # Table S4 'IIV V/F' CV = 0.289 (RSE 10.3%, shrinkage 65.7%); 0.289^2
    etalka ~ 1.5625 # Table S4 'IIV ka' CV = 1.25 (RSE 9.92%, shrinkage 70.9%); 1.25^2
    etalfdepot ~ 0.170569 # Table S4 'IIV Frel' CV = 0.413 (RSE 4.10%, shrinkage 27.0%); 0.413^2

    # ----- Inter-occasion variability on Frel, 5 occasions (BLOCK(1) SAME) -----
    etaiov_fdepot_1 ~ 0.094249 # Table S4 'IOV Frel' CV = 0.307 (RSE 8.14%, shrinkage 37.5%); 0.307^2
    etaiov_fdepot_2 ~ fixed(0.094249) # Data S2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_3 ~ fixed(0.094249) # Data S2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_4 ~ fixed(0.094249) # Data S2 $OMEGA BLOCK(1) SAME
    etaiov_fdepot_5 ~ fixed(0.094249) # Data S2 $OMEGA BLOCK(1) SAME

    # ----- Residual error -----
    expSd <- 0.445; label("Residual SD on the log concentration scale (unitless)") # Table S4 'RUV' CV = 0.445 (RSE 2.47%, shrinkage 25.1%); Data S2 $ERROR Y = LOG(F + DEL) + EPS(1), 'add err on log-scale'
  })
  model({
    ref_wt <- 75 # kg; Data S2 WTCL = (WTKGBL/75)**THETA(6)
    ref_age <- 65.39 # years; Data S2 F1AGEYBL
    ref_ldh <- 206 # U/L; Data S2 F1LDHBL
    cf_nint <- 1853 # nM per mg/L; Data S2 CMINNA = F1A*1853*KA/(V*(KA-KEL))

    # Three-level ethnicity: White (reference), Korean, everyone else.
    race_other <- (1 - RACE_WHITE) * (1 - RACE_KOREAN)

    occ1 <- (OCC == 1)
    occ2 <- (OCC == 2)
    occ3 <- (OCC == 3)
    occ4 <- (OCC == 4)
    occ5 <- (OCC == 5)
    iov_fdepot <- occ1 * etaiov_fdepot_1 + occ2 * etaiov_fdepot_2 +
      occ3 * etaiov_fdepot_3 + occ4 * etaiov_fdepot_4 + occ5 * etaiov_fdepot_5

    # Data S2: TVCL = THETA(1)*WTCL; TVV = THETA(2)*WTV*VSTUDY
    v_study <- 1 + cov_study_inpulsis_vc * STUDY_INPULSIS +
      cov_study_senscis_inbuild_vc * (STUDY_SENSCIS + STUDY_INBUILD)
    cl <- exp(lcl) * (WT / ref_wt)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / ref_wt)^cov_wt_vc * v_study
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)

    # Data S2: F1COV = F1DIAG6*F1LDHBL*F1RACEREG*F1AGEYBL;
    # F1 = THETA(5)*F1COV*EXP(ETA(4))*EXP(IOVF)
    f_race <- 1 + cov_other_fdepot * race_other + cov_korean_fdepot * RACE_KOREAN
    f_sscild <- 1 + cov_sscild_fdepot * DIS_SSC_ILD
    f_ldh <- exp(cov_ldh_fdepot * (LDH - ref_ldh))
    f_age <- exp(cov_age_fdepot * (AGE - ref_age))
    fdepot <- exp(lfdepot + etalfdepot + iov_fdepot) * f_race * f_sscild * f_ldh * f_age

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / vc) * central
    f(depot) <- fdepot
    alag(depot) <- tlag

    Cc <- (central / vc) * cf_nint
    Cc ~ lnorm(expSd)
  })
}
