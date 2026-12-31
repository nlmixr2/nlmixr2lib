Morse_2022_ibuprofen <- function() {
  description <- "Two-compartment population PK model for ibuprofen in healthy adult volunteers given intravenous, tablet, oral-suspension and sachet formulations of an acetaminophen + ibuprofen combination (and intravenous ibuprofen alone) under fasted and fed conditions (Morse 2022). First-order absorption with a lag time from a depot; absorption half-life and lag time carry formulation-specific factors when fasted and formulation-specific factors when fed, all relative to the fasted tablet. Clearances scale allometrically (exponent 3/4) with normal fat mass (Ffat = 0.863) and volumes linearly with normal fat mass (Ffat = 0.718), standardised to a 70 kg, 1.76 m male; fat-free mass is predicted from weight, height and sex (Janmahasatian). Combined additive + proportional residual error with between-subject variability on the residual magnitude."
  reference <- "Morse JD, Stanescu I, Atkinson HC, Anderson BJ. Population Pharmacokinetic Modelling of Acetaminophen and Ibuprofen: the Influence of Body Composition, Formulation and Feeding in Healthy Adult Volunteers. Eur J Drug Metab Pharmacokinet. 2022;47(4):497-507. doi:10.1007/s13318-022-00766-9"
  vignette <- "Morse_2022_acetaminophen_ibuprofen"
  paper_specific_etas <- c("etaltabs", "etaRUV")
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight (TBM / TBW in the source)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the Janmahasatian fat-free-mass prediction (Eq. 2) and the normal fat mass (Eqs. 3-4) used for both clearances and volumes. Standard 70 kg.",
      source_name = "TBM / TBW",
      no_reference = "Input to the normal fat mass NFM = FFM + Ffat * (WT - FFM); the reference belongs to the NFM size effect."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Converted to metres inside model() for the Janmahasatian fat-free-mass equation (Morse 2022 Eq. 2 uses HT in m).",
      source_name = "HT",
      no_reference = "Input to the fat-free mass computed inside model(); the reference belongs to the FFM size effect."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the sex-specific WHSmax / WHS50 constants of the Janmahasatian fat-free-mass equation (men 42.92 / 30.93 kg/m^2, women 37.99 / 35.98 kg/m^2). The standard individual (FFM 56.1 kg) is a 70 kg, 1.76 m male.",
      source_name = "SEX"
    ),
    FED = list(
      description = "Fed-state indicator for the oral dose, 1 = fed, 0 = fasted",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fasted; at least 10 h fast)",
      notes = "Study MX-14b (fed) versus MX-14a / MXIV-01 / MXIV-06 (fasted). When FED = 1 the formulation-specific fed factors REPLACE the fasted formulation factors -- every factor is relative to the fasted tablet (Morse 2022 Table 3 footnote). Ignored for intravenous doses (no absorption).",
      source_name = "fed / fasted study"
    ),
    FORM_APAPIBU_SUSP = list(
      description = "Acetaminophen + ibuprofen ready-to-use oral suspension (Maxigesic Oral Suspension, 160 mg acetaminophen + 48 mg ibuprofen per 5 mL) indicator, 1 = suspension, 0 = other formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (film-coated tablet when FORM_POWDER is also 0)",
      notes = "Mutually exclusive with FORM_POWDER; both 0 selects the film-coated tablet (Maxigesic 500/150 or Maxigesic 325/97.5, pooled as one tablet formulation).",
      source_name = "formulation"
    ),
    FORM_POWDER = list(
      description = "Acetaminophen + ibuprofen sachet (powder dissolved in 200 mL water; Maxigesic Sachet) indicator, 1 = sachet, 0 = other formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (film-coated tablet when FORM_APAPIBU_SUSP is also 0)",
      notes = "Mutually exclusive with FORM_APAPIBU_SUSP. Comparator is the film-coated tablet.",
      source_name = "formulation"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ibuprofen", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibuprofen", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 116L,
    n_studies = 4L,
    n_observations = 6046L,
    age_range = "18-49 years",
    age_median = "24 years",
    weight_range = "49-116 kg",
    weight_median = "70.8 kg",
    height_range = "156-199 cm",
    height_median = "173 cm",
    bmi_range = "18.6-31.4 kg/m^2",
    sex_female_pct = 19.8,
    disease_state = "healthy adult volunteers",
    dose_range = "Single doses: ibuprofen 150, 300 or 400 mg IV (15 or 30 min infusion); 292.5 or 300 mg orally as film-coated tablets, oral suspension or sachet, fasted or fed. Given in fixed combination with acetaminophen in every oral arm and in some IV arms.",
    regions = "Jordan",
    notes = "Pooled from four phase I crossover studies (Morse 2022 Section 2.1): MXIV-01 (n = 30, IV and tablet, fasted), MXIV-06 (n = 30, IV and tablet, fasted), MX-14a (n = 28, tablet / suspension / sachet, fasted) and MX-14b (n = 28, the same treatments fed). Demographics from Morse 2022 Table 1 (93 male / 23 female)."
  )

  ini({
    # Structural parameters standardised to a 70 kg, 1.76 m male (NFM_STD).
    lcl <- log(3.79); label("Clearance CL for the standard individual; for a 70 kg reference (L/h)") # Table 3 CL = 3.79
    lvc <- log(6.05); label("Central volume V1 for the standard individual; for a 70 kg reference (L)") # Table 3 V1 = 6.05 (the abstract's 10.5 is the Q2 value)
    lq <- log(10.5); label("Intercompartmental clearance Q2 for the standard individual; for a 70 kg reference (L/h)") # Table 3 Q2 = 10.5
    lvp <- log(4.37); label("Peripheral volume V2 for the standard individual; for a 70 kg reference (L)") # Table 3 V2 = 4.37
    lfdepot <- log(0.941); label("Oral bioavailability FIBU (fraction)") # Table 3 FIBU = 0.941
    lthalf_abs <- log(26.7); label("Absorption half-life for the fasted tablet (min)") # Table 3 T1/2ABS = 26.7 min
    ltlag <- log(6.66); label("Absorption lag time for the fasted tablet (min)") # Table 3 TLAG = 6.66 min

    # Body-composition (normal fat mass) factors, Eqs. 3-5
    ffat_cl <- 0.863; label("Fat-mass fraction Ffat in the normal fat mass for clearances (unitless)") # Table 3 FFATCL = 0.863
    ffat_v <- 0.718; label("Fat-mass fraction Ffat in the normal fat mass for volumes (unitless)") # Table 3 FFATV = 0.718
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Section 2.3, theory-based exponent fixed at 3/4
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1 and V2 (unitless)") # Section 2.3, theory-based exponent fixed at 1

    # Formulation factors on T1/2ABS and TLAG when fasted (relative to the fasted tablet)
    cov_form_apapibu_susp_tabs <- 0.719; label("Factor on T1/2ABS for the suspension, fasted (unitless)") # Table 3 F_FAST_TABS (Suspension) = 0.719
    cov_form_powder_tabs <- 0.235; label("Factor on T1/2ABS for the sachet, fasted (unitless)") # Table 3 F_FAST_TABS (Sachet) = 0.235
    cov_form_apapibu_susp_tlag <- 0.984; label("Factor on TLAG for the suspension, fasted (unitless)") # Table 3 F_FAST_LAG (Suspension) = 0.984
    cov_form_powder_tlag <- 0.539; label("Factor on TLAG for the sachet, fasted (unitless)") # Table 3 F_FST_LAG (Sachet) = 0.539

    # Formulation factors on T1/2ABS and TLAG when fed (relative to the FASTED tablet)
    cov_fed_tabs_tablet <- 1.59; label("Factor on T1/2ABS for the tablet, fed (unitless)") # Table 3 F_FED_TABS (Tablet) = 1.59
    cov_fed_tabs_susp <- 2.45; label("Factor on T1/2ABS for the suspension, fed (unitless)") # Table 3 F_FED_TABS (Suspension) = 2.45
    cov_fed_tabs_powder <- 3.79; label("Factor on T1/2ABS for the sachet, fed (unitless)") # Table 3 F_FED_TABS (Sachet) = 3.79
    cov_fed_tlag_tablet <- 3.65; label("Factor on TLAG for the tablet, fed (unitless)") # Table 3 F_FED_LAG (Tablet) = 3.65
    cov_fed_tlag_susp <- 2.52; label("Factor on TLAG for the suspension, fed (unitless)") # Table 3 F_FED_LAG (Suspension) = 2.52
    cov_fed_tlag_powder <- 0.178; label("Factor on TLAG for the sachet, fed (unitless)") # Table 3 F_FED_LAG (Sachet) = 0.178

    # IIV. Table 3 PPV% = sqrt(omega^2) * 100, so omega^2 = (PPV/100)^2.
    # Block order CL, V1, Q2, V2; covariances = r * sd_i * sd_j with the
    # correlations of Supplementary Table S2 (ibuprofen).
    # SDs 0.221 (CL), 0.302 (V1), 0.660 (Q2), 0.530 (V2); r(V1,CL) = 0.081,
    # r(Q2,CL) = 0.392, r(Q2,V1) = 0.01, r(V2,CL) = 0.580, r(V2,V1) = -0.346,
    # r(V2,Q2) = 0.532.
    etalcl + etalvc + etalq + etalvp ~ c(
      0.048841,
      0.0054061, 0.091204,
      0.0571771, 0.0019932, 0.4356,
      0.0679354, -0.0553808, 0.186094, 0.2809
    )
    etalfdepot ~ 0.002601 # Table 3 FIBU PPV 5.1% -> 0.051^2
    etalthalf_abs ~ 0.619369 # Table 3 T1/2ABS PPV 78.7% -> 0.787^2
    etaltlag ~ 0.654481 # Table 3 TLAG PPV 80.9% -> 0.809^2
    etaRUV ~ 0.356409 # Table 3 RUV PPV 59.7% -> 0.597^2 (Eq. 8 eta on the residual SD)

    # Residual error (Eq. 8)
    addSd <- 0.422; label("Additive residual SD (mg/L)") # Table 3 RUV ADD = 0.422 mg/L
    propSd <- 0.240; label("Proportional residual SD (fraction)") # Table 3 RUV PROP = 24.0%
  })

  model({
    # Fat-free mass, Janmahasatian (Eq. 2); HT converted from cm to m
    ht_m <- HT / 100
    whs_max <- 42.92 * (1 - SEXF) + 37.99 * SEXF
    whs_50 <- 30.93 * (1 - SEXF) + 35.98 * SEXF
    ffm <- whs_max * ht_m^2 * WT / (whs_50 * ht_m^2 + WT)

    # Normal fat mass (Eqs. 3-4) and its standard value for a 70 kg male
    # with FFM 56.1 kg (Section 2.3)
    nfm_cl <- ffm + ffat_cl * (WT - ffm)
    nfm_v <- ffm + ffat_v * (WT - ffm)
    nfm_std_cl <- 56.1 + ffat_cl * (70 - 56.1)
    nfm_std_v <- 56.1 + ffat_v * (70 - 56.1)
    fsize_cl <- (nfm_cl / nfm_std_cl)^cov_wt_cl
    fsize_v <- (nfm_v / nfm_std_v)^cov_wt_vc

    cl <- exp(lcl + etalcl) * fsize_cl
    q <- exp(lq + etalq) * fsize_cl
    vc <- exp(lvc + etalvc) * fsize_v
    vp <- exp(lvp + etalvp) * fsize_v

    # Absorption: fasted factors (tablet = 1) or, when fed, the fed factors,
    # all relative to the fasted tablet
    form_tab <- 1 - FORM_APAPIBU_SUSP - FORM_POWDER
    f_tabs_fast <- form_tab + cov_form_apapibu_susp_tabs * FORM_APAPIBU_SUSP + cov_form_powder_tabs * FORM_POWDER
    f_tlag_fast <- form_tab + cov_form_apapibu_susp_tlag * FORM_APAPIBU_SUSP + cov_form_powder_tlag * FORM_POWDER
    f_tabs_fed <- cov_fed_tabs_tablet * form_tab + cov_fed_tabs_susp * FORM_APAPIBU_SUSP + cov_fed_tabs_powder * FORM_POWDER
    f_tlag_fed <- cov_fed_tlag_tablet * form_tab + cov_fed_tlag_susp * FORM_APAPIBU_SUSP + cov_fed_tlag_powder * FORM_POWDER
    tabs <- exp(lthalf_abs + etalthalf_abs) * (f_tabs_fast * (1 - FED) + f_tabs_fed * FED)
    tlag <- exp(ltlag + etaltlag) * (f_tlag_fast * (1 - FED) + f_tlag_fed * FED)
    ka <- log(2) / (tabs / 60)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + etalfdepot)
    alag(depot) <- tlag / 60

    Cc <- central / vc

    # Eq. 8: SD = sqrt((Cc * propSd)^2 + addSd^2) * exp(etaRUV)
    ruv_scale <- exp(etaRUV)
    addSd_i <- addSd * ruv_scale
    propSd_i <- propSd * ruv_scale
    Cc ~ add(addSd_i) + prop(propSd_i)
  })
}
