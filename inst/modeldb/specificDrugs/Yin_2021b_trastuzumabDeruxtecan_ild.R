Yin_2021b_trastuzumabDeruxtecan_ild <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-safety model for adjudicated",
    "drug-related interstitial lung disease (ILD) of any grade in adults",
    "with HER2-expressing solid tumours (80% breast cancer) given",
    "trastuzumab deruxtecan (T-DXd) 0.8-8.0 mg/kg IV every 3 weeks in the",
    "J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b, n =",
    "639). Log relative hazard = 0.00141 * AUC_TRASTUZUMAB_DERUXTECAN_SS + 0.621 *",
    "Asian-Japan - 1.60 * Asian-non-Japan, where AUC_TRASTUZUMAB_DERUXTECAN_SS is the",
    "individual steady-state AUC of INTACT T-DXd over the 21-day dosing",
    "interval (ug*day/mL); the reference is a non-Asian patient at zero",
    "exposure. Final model of Supplementary Table S5. The Cox baseline",
    "hazard is nonparametric and not printed; the baseline cumulative",
    "hazards at the two landmarks Figure 4c plots (100 and 360 days) are",
    "back-solved from its 14 printed probabilities, which they reproduce to",
    "within 0.0005, so the model also returns the probability of a first",
    "ILD event by day 100 and by day 360. It is not valid at other times.",
    "There is no PK layer: exposure is supplied as data and was derived in",
    "the source from the companion population PK model packaged as",
    "Yin_2021_trastuzumabDeruxtecan. One of six exposure-response models in",
    "the Yin_2021b_trastuzumabDeruxtecan_* family."
  )
  reference <- paste(
    "Yin O, Iwata H, Lin CC, Tamura K, Watanabe J, Wada R, Kastrissios H,",
    "AbuTarif M, Garimella T, Lee C, Zhang L, Shahidi J, LaCreta F.",
    "Exposure-Response Relationships in Patients With HER2-Positive",
    "Metastatic Breast Cancer and Other Solid Tumors Treated With",
    "Trastuzumab Deruxtecan. Clin Pharmacol Ther. 2021;110(4):986-996.",
    "doi:10.1002/cpt.2291. Final model from Supplementary Table S5;",
    "landmark baseline cumulative hazards back-solved from Figure 4c.",
    sep = " "
  )
  vignette <- "Yin_2021b_trastuzumabDeruxtecan_exposure_response"
  units <- list(
    time = "days (prob_ild_100d and prob_ild_360d are single landmarks at 100 and 360 days; lhr and hr are time-invariant under proportional hazards)",
    dosing = "n/a (no dose events; exposure enters as the AUC_TRASTUZUMAB_DERUXTECAN_SS covariate column)",
    concentration = "prob_ild_100d, prob_ild_360d (probability of a first any-grade ILD event by day 100 or day 360, 0-1); also hr (relative hazard, unitless) and lhr (its log)"
  )

  covariateData <- list(
    AUC_TRASTUZUMAB_DERUXTECAN_SS = list(
      description = "Individual steady-state AUC of INTACT trastuzumab deruxtecan over the 21-day dosing interval",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the log hazard LINEARLY and UNCENTRED, so hr = 1 at zero",
        "exposure. Figure 4c percentiles of the 639-patient safety set: 5th",
        "458.8, 25th 676, median 846, 75th 1026.5 and 95th 1302.1",
        "ug*day/mL; Figure 3c quartile boundaries 80, 676, 846, 1030 and",
        "1830. Derived in the source from empirical Bayes estimates of the",
        "companion population PK model; for the linear model packaged as",
        "Yin_2021_trastuzumabDeruxtecan, AUC_TRASTUZUMAB_DERUXTECAN_SS = dose (mg) / cl",
        "(L/day)."
      ),
      source_name = "Intact steady-state AUC (AUCintact,SS)"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian, the reference race-country group)",
      notes = "Combined with REGION_JAPAN inside model() into Yin 2021b's three-level race-country covariate: Asian-Japan = RACE_ASIAN * REGION_JAPAN, Asian-non-Japan = RACE_ASIAN * (1 - REGION_JAPAN), non-Asian = 1 - RACE_ASIAN whatever the country. Safety set: Asian-Japan 310 (49%), Asian-non-Japan 84 (13%), non-Asian 245 (38%) (Table S2).",
      source_name = "Race-country"
    ),
    REGION_JAPAN = list(
      description = "Japan enrolment-country indicator (1 = enrolled in Japan, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (enrolled outside Japan)",
      notes = "Only acts through the race-country groups formed with RACE_ASIAN (see that entry): a non-Asian patient enrolled in Japan belongs to the non-Asian reference group. Japan enrolment 312 of 639 (49%) (Table S2).",
      source_name = "Race-country"
    )
  )

  paper_specific_parameters <- c(
    "ch0_ild_100d",
    "ch0_ild_360d"
  )

  population <- list(
    species = "human",
    n_subjects = 639L,
    n_studies = 5L,
    age_range = "23-96 years (median 57)",
    weight_range = "35-125 kg (median 58)",
    sex_female_pct = 87,
    race_ethnicity = c(Asian = 62, White = 33, Black = 2, `Other or unknown` = 3),
    disease_state = "HER2-expressing advanced solid tumours: breast cancer 80%, gastric or gastroesophageal junction cancer 8%, other cancers 12%; HER2-positive 69%; lung metastases 44%.",
    dose_range = "Trastuzumab deruxtecan IV every 3 weeks: 0.8, 1.6 and 3.2 (n = 3 each), 5.4 (n = 312), 6.4 (n = 291), 7.4 (n = 21) or 8.0 mg/kg (n = 6).",
    regions = "Global; enrolment country Japan 49%, other Asia 10%, non-Asia 42%. Race-country Asian-Japan 49%, Asian-non-Japan 13%, non-Asian 38%.",
    notes = "Exposure-safety set of the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b Results; covariates in Table S2). ILD was adjudicated as drug related by an independent committee; 70 of 639 (11%) had any-grade ILD (Table S4). A sensitivity analysis restricted to J101 and DESTINY-Breast01 identified the same covariates."
  )

  ini({
    # Yin 2021b Supplementary Table S5 footnote c (Cox model):
    # h_ILD(t) = h_ILD,0(t) * exp(1.41e-3 * AUC_intact,SS
    #   + 0.621 (if Asian-Japan) - 1.60 (if Asian-non-Japan)).
    # The footnote prints the race-country terms after the closing
    # parenthesis of exp(); the table rows call them effects 'on intercept'
    # and Figure 4c is reproduced only with them inside the exponent.
    cov_auc_haz <- 0.00141; label("Log hazard ratio of any-grade ILD per unit of intact T-DXd AUCss (1/(ug*day/mL))") # Table S5 'Any-grade ILD, Exposure slope' = 1.41e-3 (SE 0.42e-3)
    cov_asian_japan_haz <- 0.621; label("Log hazard ratio of any-grade ILD for Asian-Japan versus non-Asian patients (unitless)") # Table S5 'Any-grade ILD, Asian-Japan on intercept' = 0.621 (SE 0.264)
    cov_asian_nonjapan_haz <- -1.60; label("Log hazard ratio of any-grade ILD for Asian-non-Japan versus non-Asian patients (unitless)") # Table S5 'Any-grade ILD, Asian-non-Japan on intercept' = -1.60 (SE 1.03)

    # Baseline (non-Asian, zero exposure) cumulative hazards at the Figure
    # 4c landmarks, NOT printed. Each is -log(1 - P) / hr over the seven
    # printed rows of its panel (AUCss 846 / 458.8 / 676 / 1026.5 / 1302.1
    # non-Asian, 846 Asian-Japan, 846 Asian-non-Japan).
    # 100 days: P 0.057 / 0.033 / 0.045 / 0.073 / 0.106 / 0.103 / 0.012
    #   -> 0.01780, 0.01757, 0.01775, 0.01783, 0.01787, 0.01772, 0.01814;
    #   least-squares 0.01781.
    # 360 days: P 0.117 / 0.069 / 0.093 / 0.148 / 0.21 / 0.206 / 0.025
    #   -> 0.03775, 0.03744, 0.03763, 0.03767, 0.03759, 0.03760, 0.03804;
    #   least-squares 0.03762.
    ch0_ild_100d <- 0.0178; label("Baseline cumulative hazard of any-grade ILD at 100 days for a non-Asian patient at zero exposure (unitless)") # back-solved from Yin 2021b Figure 4c 'Any ILD, 100-d' (7 rows); no printed value exists
    ch0_ild_360d <- 0.0376; label("Baseline cumulative hazard of any-grade ILD at 360 days for a non-Asian patient at zero exposure (unitless)") # back-solved from Yin 2021b Figure 4c 'Any ILD, 360-d' (7 rows); no printed value exists
  })

  model({
    asian_japan <- RACE_ASIAN * REGION_JAPAN
    asian_nonjapan <- RACE_ASIAN * (1 - REGION_JAPAN)

    lhr <- cov_auc_haz * AUC_TRASTUZUMAB_DERUXTECAN_SS +
      cov_asian_japan_haz * asian_japan +
      cov_asian_nonjapan_haz * asian_nonjapan
    hr <- exp(lhr)

    # Probability of a first ILD event by each landmark. Valid at 100 and
    # 360 days only: the baseline hazard at other times is not recoverable
    # from the paper.
    prob_ild_100d <- 1 - exp(-ch0_ild_100d * hr)
    prob_ild_360d <- 1 - exp(-ch0_ild_360d * hr)
  })
}
