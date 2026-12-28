Cheeti_2013_oncology_physiology <- function() {
  description <- paste(
    "PBPK (Simcyp v10.0) system-parameter (population physiology) model",
    "for adult patients with cancer (Cheeti 2013 Biopharm Drug Dispos).",
    "This is the SYSTEM layer of a whole-body PBPK approach, not a drug",
    "model: it has no drug, no dosing, no compartments and no ODEs, and",
    "every output is an algebraic function of the rxode2 time variable,",
    "which the model interprets as chronological age in YEARS (valid 23",
    "to 92 years). Built from 2,597 patients with cancer across 21",
    "historical Genentech Phase I-III oncology trials (1,279 males and",
    "1,318 females; proportion female 0.51), the model provides",
    "sex-specific equations for the Weibull age probability density",
    "(Equation 1), quadratic height-versus-age relationship (Equation 2),",
    "exponential body-weight-versus-height relationship (Equation 3),",
    "derived body mass index, 3D-plane serum albumin versus age and BMI",
    "(Equation 4), and sex-specific alpha-1-acid glycoprotein (AAG) and",
    "hematocrit distributions, together with the published coefficients",
    "of variation encoded as fixed lognormal virtual-population etas.",
    "Sex (SEXF) is a required covariate because every relationship is",
    "sex-specific. The drug-level PBPK evaluations in Cheeti 2013",
    "(oral midazolam 7.5 mg and oral saquinavir 1200 mg) are NOT",
    "included: they were run using proprietary built-in Simcyp v10.0",
    "compound files and whole-body PBPK physiology without published",
    "drug parameters or ODEs, so the drug layer is not reproducible",
    "outside Simcyp.",
    sep = " "
  )
  reference <- paste(
    "Cheeti S, Budha NR, Rajan S, Dresser MJ, Jin JY.",
    "A physiologically based pharmacokinetic (PBPK) approach to",
    "evaluate pharmacokinetics in patients with cancer.",
    "Biopharm Drug Dispos. 2013;34(3):141-154.",
    "doi:10.1002/bdd.1830.",
    sep = " "
  )
  vignette <- "Cheeti_2013_oncology_physiology"
  units <- list(
    time = "year (chronological age; valid 23 to 92)",
    dosing = "n/a (no exogenous dosing; PBPK system-physiology model)",
    concentration = paste(
      "n/a (no drug concentration). Outputs carry their own units:",
      "age_pdf 1/year, ht cm, wt kg, bmi kg/m^2, hsa g/L,",
      "agp g/L, hct %."
    )
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Time-fixed and REQUIRED: Cheeti 2013 fits every demographic and",
        "laboratory equation separately for males and females (Table 2).",
        "Observed proportion of females in the oncology population",
        "database is 0.51 (1,318 females / 2,597 patients; Tables 1 and 2).",
        "The model selects the female branch when SEXF = 1 and the male",
        "branch when SEXF = 0."
      ),
      source_name = "Gender (Proportion of female = 0.51)"
    )
  )

  paper_specific_parameters <- c(
    "age_scale_f",
    "age_scale_m",
    "age_shape_f",
    "age_shape_m",
    "agp_mean_f",
    "agp_mean_m",
    "hsa_a_f",
    "hsa_a_m",
    "hsa_b_f",
    "hsa_b_m",
    "hsa_y0_f",
    "hsa_y0_m",
    "ht_a_f",
    "ht_a_m",
    "ht_b_f",
    "ht_b_m",
    "ht_y0_f",
    "ht_y0_m",
    "wt_a_f",
    "wt_a_m",
    "wt_x0_f",
    "wt_x0_m"
  )

  population <- list(
    species = "human",
    n_subjects = 2597L,
    n_studies = 21L,
    age_range = "23 to 92 years (Table 2; observed distribution peak at 63 years in both males and females)",
    weight_range = "Approximately 30 to 200 kg in Figure 2c-d (reference body weight 70 kg, Table 2)",
    height_range = "Approximately 120 to 200 cm in Figure 2a-b",
    sex_female_pct = 51,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Adult patients with cancer across 21 historical Genentech clinical",
      "trials (Table 1): 29% Phase I (388 male, 359 female), 30% Phase II",
      "(224 male, 549 female), 41% Phase III (667 male, 410 female);",
      "NSCLC (703 male, 448 female), metastatic breast cancer (352 female),",
      "and other cancers (576 male, 518 female)."
    ),
    dose_range = "n/a (no exogenous drug PK is modelled by this system layer)",
    regions = "Not reported (Genentech clinical trials)",
    ref_body_weight = "70 kg (Table 2, observed)",
    n_male = 1279L,
    n_female = 1318L,
    lab_availability = paste(
      "Albumin available in 99% (1,260 male, 1,304 female; range 3 to 50 g/L),",
      "AAG in 41% (677 male, 399 female; range 0.3 to 4 g/L),",
      "hematocrit in 28% (309 male, 409 female; range 25% to 45%) (Table 1, Results)."
    ),
    notes = paste(
      "Demographic and laboratory relationships were fitted by nonlinear",
      "regression in SigmaPlot v10.0 to 2,597 patients with cancer and",
      "implemented as a custom oncology population profile in Simcyp v10.0",
      "(Methods, Table 2). Table 2 reports coefficients of variation for",
      "height, body weight, AAG, and hematocrit, but omits a residual CV",
      "for albumin. Other cancer-altered physiological factors discussed",
      "by the authors (renal insufficiency, GI transit/pH, transporter",
      "expression, tumor compartment) were not parameterized in this",
      "initial all-comer profile."
    )
  )

  # The etas are the per-subject virtual-population draws corresponding to
  # the published Table 2 coefficients of variation for height, weight,
  # AAG, and hematocrit, rather than popPK between-subject variances on
  # 1-to-1 log-transformed PK parameters.
  paper_specific_etas <- c(
    "etaht",
    "etawt_male",
    "etawt_female",
    "etaagp_male",
    "etaagp_female",
    "etahct_male",
    "etahct_female"
  )

  ini({
    # -----------------------------------------------------------------
    # Cheeti 2013 Table 2 (page 145) and Equations (1)-(4) (page 143).
    # All values are published point estimates from SigmaPlot nonlinear
    # regression or observed summary statistics with no reported SE/RSE,
    # so every parameter is encoded as fixed().
    # -----------------------------------------------------------------

    # ---- Age distribution: Weibull 2-parameter model (Eq. 1, Table 2) ----
    # f(x) = (a / b) * (x / b)^(a - 1) * exp(-(x / b)^a)
    age_shape_m <- fixed(9.63)
    label("Male Weibull age distribution shape parameter a (unitless)")  # Table 2, Age distribution, Male: Distribution parameter- a
    age_scale_m <- fixed(65.1)
    label("Male Weibull age distribution scale parameter b (year)")  # Table 2, Age distribution, Male: Distribution parameter- b
    age_shape_f <- fixed(8.22)
    label("Female Weibull age distribution shape parameter a (unitless)")  # Table 2, Age distribution, Female: Distribution parameter- a
    age_scale_f <- fixed(62.3)
    label("Female Weibull age distribution scale parameter b (year)")  # Table 2, Age distribution, Female: Distribution parameter- b

    # ---- Height vs age: quadratic model (Eq. 2, Table 2) ----
    # height = y0 + a * age + b * age^2
    ht_y0_m <- fixed(193)
    label("Male height-versus-age intercept y0 (cm)")  # Table 2, Height (cm), Male: height vs age (intercept- y0)
    ht_a_m <- fixed(-0.512)
    label("Male height-versus-age linear slope a (cm/year)")  # Table 2, Height (cm), Male: height vs age (slope 1- a)
    ht_b_m <- fixed(0.00333)
    label("Male height-versus-age quadratic slope b (cm/year^2)")  # Table 2, Height (cm), Male: height vs age (slope 2- b)
    ht_y0_f <- fixed(163)
    label("Female height-versus-age intercept y0 (cm)")  # Table 2, Height (cm), Female: height vs age (intercept- y0)
    ht_a_f <- fixed(0.0915)
    label("Female height-versus-age linear slope a (cm/year)")  # Table 2, Height (cm), Female: height vs age (slope 1- a)
    ht_b_f <- fixed(-0.0019)
    label("Female height-versus-age quadratic slope b (cm/year^2)")  # Table 2, Height (cm), Female: height vs age (slope 2- b)

    # ---- Body weight vs height: exponential model (Eq. 3, Table 2) ----
    # Note: Methods Eq. (3) prints f = exp(a + x * x0), but Table 2 labels
    # x0 as intercept (1.86 male, 2.55 female) and a as slope (0.0142 male,
    # 0.0104 female). Using exp(x0 + a * height) reproduces Figure 2c-d
    # (77.1 kg for a 175 cm male); see vignette Assumptions and deviations.
    wt_x0_m <- fixed(1.86)
    label("Male body-weight-versus-height log-scale intercept x0 (unitless)")  # Table 2, Body weight (kg), Male: weight vs height (intercept- x0)
    wt_a_m <- fixed(0.0142)
    label("Male body-weight-versus-height log-scale slope a (1/cm)")  # Table 2, Body weight (kg), Male: weight vs height (slope- a)
    wt_x0_f <- fixed(2.55)
    label("Female body-weight-versus-height log-scale intercept x0 (unitless)")  # Table 2, Body weight (kg), Female: weight vs height (intercept- x0)
    wt_a_f <- fixed(0.0104)
    label("Female body-weight-versus-height log-scale slope a (1/cm)")  # Table 2, Body weight (kg), Female: weight vs height (slope- a)

    # ---- Serum albumin vs age and BMI: 3D plane model (Eq. 4, Table 2) ----
    # albumin = y0 + a * age + b * BMI
    # Note: Figure 3 caption mislabels this equation as 'Equation (5)';
    # it is Equation (4) on page 143.
    hsa_y0_m <- fixed(39.5)
    label("Male serum albumin 3D-plane intercept y0 (g/L)")  # Table 2, Albumin (g/l), Male: y0
    hsa_a_m <- fixed(-0.0568)
    label("Male serum albumin linear slope on age a (g/L/year)")  # Table 2, Albumin (g/l), Male: a
    hsa_b_m <- fixed(0.0846)
    label("Male serum albumin linear slope on BMI b (g*m^2/L/kg)")  # Table 2, Albumin (g/l), Male: b (g/L per kg/m^2)
    hsa_y0_f <- fixed(40.9)
    label("Female serum albumin 3D-plane intercept y0 (g/L)")  # Table 2, Albumin (g/l), Female: y0
    hsa_a_f <- fixed(-0.0499)
    label("Female serum albumin linear slope on age a (g/L/year)")  # Table 2, Albumin (g/l), Female: a
    hsa_b_f <- fixed(0.0219)
    label("Female serum albumin linear slope on BMI b (g*m^2/L/kg)")  # Table 2, Albumin (g/l), Female: b (g/L per kg/m^2)

    # ---- Alpha-1-acid glycoprotein (AAG), g/L (Table 2, observed) ----
    agp_mean_m <- fixed(1.47)
    label("Male mean alpha-1-acid glycoprotein concentration (g/L)")  # Table 2, Alpha-1-acid glycoprotein (g/l), Male: Mean
    agp_mean_f <- fixed(1.38)
    label("Female mean alpha-1-acid glycoprotein concentration (g/L)")  # Table 2, Alpha-1-acid glycoprotein (g/l), Female: Mean

    # ---- Hematocrit, % (Table 2, observed) ----
    hct_mean_m <- fixed(37.7)
    label("Male mean hematocrit (%)")  # Table 2, Hematocrit (%), Male: Mean
    hct_mean_f <- fixed(35.8)
    label("Female mean hematocrit (%)")  # Table 2, Hematocrit (%), Female: Mean

    # -----------------------------------------------------------------
    # Virtual-population variability from Table 2 %CV rows.
    # Encoded as independent lognormal multiplicative etas with
    # omega^2 = log(1 + CV^2), matching the Simcyp convention and
    # guaranteeing strictly positive heights, weights, AAG, and
    # hematocrit. Albumin has no residual CV reported in Table 2.
    # -----------------------------------------------------------------
    etaht ~ fixed(0.0015198)         # Table 2, Male and Female height vs age CV 3.9% -> log(1 + 0.039^2) = 0.0015198
    etawt_male ~ fixed(0.0222506)    # Table 2, Male weight vs height CV 15% -> log(1 + 0.15^2) = 0.0222506
    etawt_female ~ fixed(0.0347338)  # Table 2, Female weight vs height CV 18.8% -> log(1 + 0.188^2) = 0.0347338
    etaagp_male ~ fixed(0.1093933)   # Table 2, Male AAG %CV 34% -> log(1 + 0.34^2) = 0.1093933
    etaagp_female ~ fixed(0.1348802) # Table 2, Female AAG %CV 38% -> log(1 + 0.38^2) = 0.1348802
    etahct_male ~ fixed(0.0167588)   # Table 2, Male Hematocrit %CV 13% -> log(1 + 0.13^2) = 0.0167588
    etahct_female ~ fixed(0.0120274) # Table 2, Female Hematocrit %CV 11% -> log(1 + 0.11^2) = 0.0120274
  })

  model({
    # The rxode2 time variable IS chronological age in years.
    # Supported range: 23 to 92 years (Table 2, observed oncology cohort).
    age <- time

    # ---- 1. Weibull 2-parameter age probability density (Eq. 1) ----
    age_shape <- SEXF * age_shape_f + (1 - SEXF) * age_shape_m
    age_scale <- SEXF * age_scale_f + (1 - SEXF) * age_scale_m
    age_pos <- max(age, 1e-6)
    age_pdf <- (age_shape / age_scale) *
      (age_pos / age_scale)^(age_shape - 1) *
      exp(-(age_pos / age_scale)^age_shape)

    # ---- 2. Height vs age, cm (Eq. 2) ----
    tv_ht_m <- ht_y0_m + ht_a_m * age + ht_b_m * age^2
    tv_ht_f <- ht_y0_f + ht_a_f * age + ht_b_f * age^2
    tv_ht <- SEXF * tv_ht_f + (1 - SEXF) * tv_ht_m
    ht <- tv_ht * exp(etaht)

    # ---- 3. Body weight vs height, kg (Eq. 3, Table 2 labels) ----
    # Table 2 identifies x0 as intercept and a as slope: exp(x0 + a * height).
    # Individual weight conditions on individual height (ht), propagating
    # height variability into weight and BMI as in Simcyp; tv_wt uses tv_ht.
    wt_x0 <- SEXF * wt_x0_f + (1 - SEXF) * wt_x0_m
    wt_a <- SEXF * wt_a_f + (1 - SEXF) * wt_a_m
    tv_wt <- exp(wt_x0 + wt_a * tv_ht)
    wt_m_fac <- exp(etawt_male)
    wt_f_fac <- exp(etawt_female)
    wt <- exp(wt_x0 + wt_a * ht) * (SEXF * wt_f_fac + (1 - SEXF) * wt_m_fac)

    # ---- 4. Body mass index, kg/m^2 ----
    tv_bmi <- tv_wt / (tv_ht / 100)^2
    bmi <- wt / (ht / 100)^2

    # ---- 5. Serum albumin vs age and BMI, g/L (Eq. 4) ----
    # Table 2 reports no residual CV for albumin; individual hsa varies
    # through age and individual bmi only.
    hsa_y0 <- SEXF * hsa_y0_f + (1 - SEXF) * hsa_y0_m
    hsa_a <- SEXF * hsa_a_f + (1 - SEXF) * hsa_a_m
    hsa_b <- SEXF * hsa_b_f + (1 - SEXF) * hsa_b_m
    tv_hsa <- hsa_y0 + hsa_a * age + hsa_b * tv_bmi
    hsa <- hsa_y0 + hsa_a * age + hsa_b * bmi

    # ---- 6. Alpha-1-acid glycoprotein (AAG), g/L (Table 2) ----
    tv_agp <- SEXF * agp_mean_f + (1 - SEXF) * agp_mean_m
    agp_m_fac <- exp(etaagp_male)
    agp_f_fac <- exp(etaagp_female)
    agp <- tv_agp * (SEXF * agp_f_fac + (1 - SEXF) * agp_m_fac)

    # ---- 7. Hematocrit, % (Table 2) ----
    tv_hct <- SEXF * hct_mean_f + (1 - SEXF) * hct_mean_m
    hct_m_fac <- exp(etahct_male)
    hct_f_fac <- exp(etahct_female)
    hct <- tv_hct * (SEXF * hct_f_fac + (1 - SEXF) * hct_m_fac)
  })
}
