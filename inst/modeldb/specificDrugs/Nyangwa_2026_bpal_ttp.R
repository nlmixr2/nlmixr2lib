Nyangwa_2026_bpal_ttp <- function() {
  description <- paste(
    "Linear time-to-positivity (TTP) model of sputum bacillary clearance",
    "over the first weeks of treatment in adolescents and adults with",
    "rifampicin-resistant pulmonary tuberculosis in TB-PRACTECAL",
    "(Nyang'wa 2026): BPaL, BPaLC and BPaLM (bedaquiline, pretomanid,",
    "linezolid, alone or with clofazimine or moxifloxacin) against the",
    "local standard of care. MGIT liquid-culture TTP (days) rises linearly",
    "with time on treatment (h) from a baseline intercept: TTP = slope * t",
    "+ intercept. Baseline smear grade (1+, 2+, 3+) lowers the intercept;",
    "lung cavitation, smear 2+ or 3+, and the study arm (BPaL or BPaLC",
    "pooled, x0.852; BPaLM, x1.204, against standard of care) scale the",
    "slope. Correlated log-normal IIV on slope and intercept; log-normal",
    "residual error. TTP above 42 days was right-censored (M3). A",
    "regression on time with no drug exposure term, no differential",
    "equations and no dosing events."
  )
  reference <- paste(
    "Nyang'wa BT, Motta I, Moodliar R, Solodovnikova V, Rajaram S, Rasool M,",
    "Berry C, Moore DAJ, Davies G, Kloprogge F. Pharmacokinetics,",
    "bactericidal activity and toxicity of short oral regimens for",
    "rifampicin-resistant tuberculosis treatment. Nat Commun. 2026.",
    "doi:10.1038/s41467-026-74335-y."
  )
  vignette <- "Nyangwa_2026_practecal_pkpd"
  units <- list(
    time = "h",
    dosing = "(no dosing)",
    concentration = "day (ttp, MGIT time to positivity); no drug concentration"
  )

  covariateData <- list(
    SPUTUM_SMEAR_1PLUS = list(
      description = "Baseline sputum smear microscopy grade 1+ indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = baseline smear grade 1+, 0 otherwise. The three grade",
        "indicators are mutually exclusive; all three are 0 for the",
        "reference group (smear negative or scanty; 62 and 23 of the 359",
        "patients in the deposited dataset, columns SmearBL0 and",
        "SmearBLScanty, which the model does not use).",
        "Multiplies the TTP intercept by exp(-0.4799) = 0.619 (Table S2)."
      ),
      source_name = "SmearBL1"
    ),
    SPUTUM_SMEAR_2PLUS = list(
      description = "Baseline sputum smear microscopy grade 2+ indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = baseline smear grade 2+. Multiplies the TTP intercept by",
        "exp(-0.8425) = 0.431 and, shared with grade 3+, the TTP slope by",
        "exp(-0.2182) = 0.804 (Table S2)."
      ),
      source_name = "SmearBL2"
    ),
    SPUTUM_SMEAR_3PLUS = list(
      description = "Baseline sputum smear microscopy grade 3+ indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = baseline smear grade 3+. Multiplies the TTP intercept by",
        "exp(-1.0322) = 0.356 and, shared with grade 2+, the TTP slope by",
        "0.804 (Table S2)."
      ),
      source_name = "SmearBL3"
    ),
    LUNG_CAVITY = list(
      description = "Lung cavitation on baseline chest X-ray",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplies the TTP slope by exp(-0.3174) = 0.728 (Table S2).",
      source_name = "CAV"
    ),
    TRT_BPAL = list(
      description = "Randomised to the BPaL arm (bedaquiline, pretomanid, linezolid)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Arm indicators TRT_BPAL, TRT_BPALC and TRT_BPALM are mutually",
        "exclusive; all three are 0 for the standard-of-care arm (the",
        "reference). BPaL and BPaLC share one estimated slope effect,",
        "exp(-0.1607) = 0.852 (Table S2, 'Effect of BPaL or BPaLC')."
      ),
      source_name = "BPaLArm"
    ),
    TRT_BPALC = list(
      description = "Randomised to the BPaLC arm (BPaL plus clofazimine)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Shares the BPaL slope effect, 0.852 (Table S2).",
      source_name = "BPaLCArm"
    ),
    TRT_BPALM = list(
      description = "Randomised to the BPaLM arm (BPaL plus moxifloxacin)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplies the TTP slope by exp(0.1859) = 1.204 (Table S2).",
      source_name = "BPaLMArm"
    )
  )

  covariatesDataExcluded <- list(
    HIV_POS = list(
      description = "HIV-positive indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Tested on baseline TTP and slope (p < 0.01 for 1 df) and not",
        "retained (Modelling methods). 108 of 359 (30%) were living with",
        "HIV (Table 1)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on baseline TTP and slope and not retained (Modelling methods)."
    ),
    AUC_BEDAQUILINE = list(
      description = "Individual bedaquiline AUC0-24 (and AUC/MIC, T>MIC for the other study drugs)",
      units = "mg*h/L",
      type = "continuous",
      notes = paste(
        "Individual AUC0-24, AUC0-24/MIC and T > MIC of bedaquiline,",
        "pretomanid, linezolid, moxifloxacin and clofazimine were",
        "explored against the slope random effect and as fixed-effect",
        "covariates; none correlated (Results, Figures 5 and 6), so the",
        "model has no exposure term."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 359L,
    n_studies = 1L,
    age_range = "Adolescents and adults aged 15 years or older; median 35 years (IQR 27-43)",
    weight_range = "Median 55.9 kg (IQR 48.5-64.1)",
    bmi_range = "Median 19.2 kg/m^2 (IQR 17.5-22.0)",
    sex_female_pct = 41,
    disease_state = paste(
      "Rifampicin-resistant pulmonary tuberculosis. Baseline smear 1+ 16%,",
      "2+ 29%, 3+ 31%; lung cavitation 71%; HIV 30% (Table 1",
      "Mycobacteriology column)."
    ),
    dose_range = paste(
      "TB-PRACTECAL arms for 24 weeks: BPaL (bedaquiline 400 mg daily for",
      "2 weeks then 200 mg three times weekly; pretomanid 200 mg daily;",
      "linezolid 600 mg daily for 16 weeks then 300 mg daily), BPaLC (plus",
      "clofazimine 100 mg daily), BPaLM (plus moxifloxacin 400 mg daily),",
      "or the locally accepted standard of care (9-20 month regimens)."
    ),
    regions = "Belarus and South Africa",
    notes = paste(
      "MGIT 960 TTP of spot and early-morning sputum at day 0, day 7 and",
      "weeks 4, 8 and 12 from 359 patients with at least two TTP samples",
      "(1565 records in the deposited fit). TTP above 42 days (a negative",
      "culture) was handled with the M3 censoring method. Estimation with",
      "FOCEI in nlmixr2 under R 4.1.2."
    )
  )

  ini({
    # Every value is the final estimate stored in the authors' fitted
    # nlmixr2 object deposited as Source Data ('MGIT-TTP_final_model'), at
    # full precision; the trailing comment gives the Table S2 value
    # (back-transformed) as the independent cross-check. Time is in hours
    # and TTP in days (Figure S2 axes).
    lslope <- -3.225335539865294
    label("TTP rise per hour on treatment, standard of care, no cavitation, smear negative or 1+ (day/h)") # deposited fit ta; exp() = 0.03974; Table S2 'MGIT-TTP vs time slope 0.0397'
    lrbase <- 2.663893297154194
    label("Baseline TTP intercept, smear negative or scanty (day)") # deposited fit tb; exp() = 14.35; Table S2 'MGIT-TTP intercept 14.4'

    cov_smear1_rbase <- -0.479879939943692
    label("Log-scale effect of smear 1+ on the TTP intercept (unitless)") # deposited fit beta_b_Smear1; exp() = 0.619; Table S2 0.619
    cov_smear2_rbase <- -0.842451495612444
    label("Log-scale effect of smear 2+ on the TTP intercept (unitless)") # deposited fit beta_b_Smear2; exp() = 0.431; Table S2 0.431
    cov_smear3_rbase <- -1.032225926640682
    label("Log-scale effect of smear 3+ on the TTP intercept (unitless)") # deposited fit beta_b_Smear3; exp() = 0.356; Table S2 0.356
    cov_cavity_slope <- -0.317423513832284
    label("Log-scale effect of lung cavitation on the TTP slope (unitless)") # deposited fit beta_a_CAV; exp() = 0.728; Table S2 0.728
    cov_bpal_slope <- -0.160674422417678
    label("Log-scale effect of the BPaL or BPaLC arm on the TTP slope (unitless)") # deposited fit beta_a_BPaLCMerged; exp() = 0.852; Table S2 0.852
    cov_bpalm_slope <- 0.18594522582417
    label("Log-scale effect of the BPaLM arm on the TTP slope (unitless)") # deposited fit beta_a_BPaLM; exp() = 1.204; Table S2 1.204
    cov_smear23_slope <- -0.218192713792153
    label("Log-scale effect of smear 2+ or 3+ on the TTP slope (unitless)") # deposited fit beta_a_Smear23; exp() = 0.804; Table S2 0.804

    # IIV: log-scale variances with covariance. sqrt(exp(0.09003) - 1) =
    # 30.7% and sqrt(exp(0.03654) - 1) = 19.3% reproduce Table S2.
    etalslope + etalrbase ~ c(
      0.0900349408376406,
      0.038197835536759,
      0.0365372628953374
    ) # deposited fit omega (eta.a, eta.b); Table S2 BSV 30.7% (slope), 19.3% (intercept)

    expSd <- 0.393159331119818
    label("Log-normal residual error; log-scale SD (unitless)") # deposited fit lnorm.sd; Table S2 'Residual unexplained variability 0.393'
  })

  model({
    smear23 <- SPUTUM_SMEAR_2PLUS + SPUTUM_SMEAR_3PLUS
    slope <- exp(lslope + etalslope +
      cov_cavity_slope * LUNG_CAVITY +
      cov_bpal_slope * (TRT_BPAL + TRT_BPALC) +
      cov_bpalm_slope * TRT_BPALM +
      cov_smear23_slope * smear23)
    rbase <- exp(lrbase + etalrbase +
      cov_smear1_rbase * SPUTUM_SMEAR_1PLUS +
      cov_smear2_rbase * SPUTUM_SMEAR_2PLUS +
      cov_smear3_rbase * SPUTUM_SMEAR_3PLUS)

    # TTP in days; time on treatment in hours. Values above 42 days are
    # right-censored in the source data (a negative culture).
    ttp <- slope * time + rbase
    ttp ~ lnorm(expSd)
  })
}
