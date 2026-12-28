Yin_2021b_trastuzumabDeruxtecan_anemia_grade3 <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for laboratory-based grade 3",
    "or worse anemia in adults with HER2-expressing solid tumours (80% breast",
    "cancer) given trastuzumab deruxtecan (T-DXd) 0.8-8.0 mg/kg IV every 3",
    "weeks in the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin",
    "2021b, n = 639). logit(P) = -4.52 + (0.694 + 0.476 * Asian-Japan +",
    "0.458 * Asian-non-Japan) * CAV - 0.81 * (ECOG PS >= 1) + 1.47 *",
    "(baseline hemoglobin < 120 g/L) + 0.380 * (age >= 60 years), where CAV",
    "is the individual average plasma concentration of the released PAYLOAD",
    "DXd (ng/mL) from the first dose through the end of the event cycle.",
    "Race-country is formed from Asian race and Japan enrolment; the",
    "reference is non-Asian. Final model of Supplementary Table S5. There is",
    "no PK layer: exposure is supplied as data and was derived in the source",
    "from the released-drug part of the companion population PK analysis,",
    "which the packaged Yin_2021_trastuzumabDeruxtecan does not implement.",
    "One of six exposure-response models in the",
    "Yin_2021b_trastuzumabDeruxtecan_* family."
  )
  reference <- paste(
    "Yin O, Iwata H, Lin CC, Tamura K, Watanabe J, Wada R, Kastrissios H,",
    "AbuTarif M, Garimella T, Lee C, Zhang L, Shahidi J, LaCreta F.",
    "Exposure-Response Relationships in Patients With HER2-Positive",
    "Metastatic Breast Cancer and Other Solid Tumors Treated With",
    "Trastuzumab Deruxtecan. Clin Pharmacol Ther. 2021;110(4):986-996.",
    "doi:10.1002/cpt.2291. Final model from Supplementary Table S5.",
    sep = " "
  )
  vignette <- "Yin_2021b_trastuzumabDeruxtecan_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_anemia (probability of laboratory-based grade 3 or worse anemia, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average plasma concentration of the released PAYLOAD DXd from the first dose through the end of the cycle that included the event",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PAYLOAD (DXd), not the conjugate: the ORR model of the same family",
        "carries an intact T-DXd average concentration in ug/mL under the",
        "same column name. Enters LINEARLY and UNCENTRED. Figure 4b",
        "percentiles for this endpoint: 5th 0.7, 25th 1.1, median 1.4, 75th",
        "1.9 and 95th 2.9 ng/mL (lower than for any-grade anemia because the",
        "averaging window ends with the event cycle). Derived in the source",
        "from empirical Bayes estimates of the released-drug model of the",
        "companion population PK analysis (Yin 2021, doi:10.1002/cpt.2096);",
        "the packaged Yin_2021_trastuzumabDeruxtecan covers intact T-DXd",
        "only."
      ),
      source_name = "Released drug Cavg through event cycle"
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
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status of 1 or more (1 = ECOG 1 or 2, 0 = ECOG 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status 0)",
      notes = "Yin 2021b Table 2 'ECOG PS >= 1 on intercept', with a NEGATIVE coefficient (fewer grade 3 or worse anemia events). 264 of 639 (41%) had ECOG 1 or 2 (Table S2).",
      source_name = "ECOG PS"
    ),
    HGB = list(
      description = "Baseline hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the indicator HGB < 120 g/L, formed inside model() (Yin 2021b Table 2 'Baseline hemoglobin level < 120 g/L on intercept'). Safety-set median 118 g/L (53-163; Table S2). Supply g/L, not g/dL.",
      source_name = "Baseline Hgb level"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the indicator AGE >= 60 years, formed inside model() (Yin 2021b Table 2 'Age >= 60 years on intercept'). Safety-set median 57 years (23-96; Table S2).",
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 639L,
    n_studies = 5L,
    age_range = "23-96 years (median 57)",
    weight_range = "35-125 kg (median 58)",
    sex_female_pct = 87,
    race_ethnicity = c(Asian = 62, White = 33, Black = 2, `Other or unknown` = 3),
    disease_state = "HER2-expressing advanced solid tumours: breast cancer 80%, gastric or gastroesophageal junction cancer 8%, other cancers 12%; HER2-positive 69%.",
    dose_range = "Trastuzumab deruxtecan IV every 3 weeks: 0.8, 1.6 and 3.2 (n = 3 each), 5.4 (n = 312), 6.4 (n = 291), 7.4 (n = 21) or 8.0 mg/kg (n = 6).",
    regions = "Global; enrolment country Japan 49%, other Asia 10%, non-Asia 42%. Race-country Asian-Japan 49%, Asian-non-Japan 13%, non-Asian 38%.",
    notes = "Exposure-safety set of the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b Results; covariates in Table S2). Anemia is laboratory-test based; 90 of 639 (14%) had grade 3 or worse anemia (Table S4)."
  )

  ini({
    # Yin 2021b Supplementary Table S5 footnote b:
    # logit(Prob Grade >= 3 Anemia) = -4.52 + 0.694 * Cavg
    #   - 0.810 (if ECOG PS >= 1) + 1.47 (if baseline Hgb < 120 g/L)
    #   + 0.476 * Cavg (if Asian-Japan) + 0.458 * Cavg (if Asian-non-Japan)
    #   + 0.38 (if age >= 60 years)
    logite0 <- -4.52; label("Logit of the grade 3 or worse anemia probability at zero DXd exposure for the reference patient (unitless)") # Table S5 'Grade >= 3 anemia, Intercept' = -4.52 (SE 0.421)
    cov_cav_logit <- 0.694; label("Change in the logit per unit of released DXd Cavg for non-Asian patients (1/(ng/mL))") # Table S5 'Grade >= 3 anemia, Slope' = 0.694 (SE 0.189)
    cov_ecog_ge1_logit <- -0.81; label("Logit shift for ECOG performance status of 1 or more (unitless)") # Table S5 'Grade >= 3 anemia, ECOG PS on intercept' = -0.81 (SE 0.288)
    cov_hgb_lt120_logit <- 1.47; label("Logit shift for baseline hemoglobin below 120 g/L (unitless)") # Table S5 'Grade >= 3 anemia, Baseline Hgb level on intercept' = 1.47 (SE 0.297)
    cov_asian_japan_cav_logit <- 0.476; label("Additional slope on released DXd Cavg for Asian-Japan patients (1/(ng/mL))") # Table S5 'Grade >= 3 anemia, Asian-Japan on slope' = 0.476 (SE 0.150)
    cov_asian_nonjapan_cav_logit <- 0.458; label("Additional slope on released DXd Cavg for Asian-non-Japan patients (1/(ng/mL))") # Table S5 'Grade >= 3 anemia, Asian-non-Japan on slope' = 0.458 (SE 0.229)
    cov_age_ge60_logit <- 0.380; label("Logit shift for age of 60 years or more (unitless)") # Table S5 'Grade >= 3 anemia, Age on intercept' = 0.380 (SE 0.138); Figure 4b plots 0.047 for this row, see vignette

    # The source likelihood is Bernoulli with no residual error; the
    # placeholder below only lets the nlmixr2 observation machinery accept
    # the model. Not from the source.
    addSd_prob_anemia <- fixed(0.001); label("Placeholder additive residual SD on the anemia probability; the source likelihood is Bernoulli, with no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    asian_japan <- RACE_ASIAN * REGION_JAPAN
    asian_nonjapan <- RACE_ASIAN * (1 - REGION_JAPAN)
    hgb_lt120 <- 0
    if (HGB < 120) hgb_lt120 <- 1
    age_ge60 <- 0
    if (AGE >= 60) age_ge60 <- 1

    slope_cav <- cov_cav_logit +
      cov_asian_japan_cav_logit * asian_japan +
      cov_asian_nonjapan_cav_logit * asian_nonjapan
    logit_anemia <- logite0 + slope_cav * CAV +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_hgb_lt120_logit * hgb_lt120 +
      cov_age_ge60_logit * age_ge60
    prob_anemia <- expit(logit_anemia)
    prob_anemia ~ add(addSd_prob_anemia)
  })
}
