Yin_2021b_trastuzumabDeruxtecan_discontinuation <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for treatment discontinuation",
    "associated with an adverse event in adults with HER2-expressing solid",
    "tumours (80% breast cancer) given trastuzumab deruxtecan (T-DXd)",
    "0.8-8.0 mg/kg IV every 3 weeks in the J101, J102, A103, A104 and",
    "DESTINY-Breast01 studies (Yin 2021b, n = 639). logit(P) = -3.79 +",
    "(0.00154 + 0.000713 * Asian-Japan - 0.00139 * Asian-non-Japan) *",
    "AUC_TRASTUZUMAB_DERUXTECAN_SS + 0.64 * (6 or more prior nonhormonal cancer therapies),",
    "where AUC_TRASTUZUMAB_DERUXTECAN_SS is the individual steady-state AUC of INTACT T-DXd",
    "over the 21-day dosing interval (ug*day/mL). Race-country is formed",
    "from Asian race and Japan enrolment; the reference is non-Asian. Final",
    "model of Supplementary Table S5. There is no PK layer: exposure is",
    "supplied as data and was derived in the source from the companion",
    "population PK model packaged as Yin_2021_trastuzumabDeruxtecan. One of",
    "six exposure-response models in the Yin_2021b_trastuzumabDeruxtecan_*",
    "family."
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
    dosing = "n/a (no dose events; exposure enters as the AUC_TRASTUZUMAB_DERUXTECAN_SS covariate column)",
    concentration = "prob_treatment_discontinuation (probability of a treatment discontinuation associated with an adverse event, 0-1)"
  )

  covariateData <- list(
    AUC_TRASTUZUMAB_DERUXTECAN_SS = list(
      description = "Individual steady-state AUC of INTACT trastuzumab deruxtecan over the 21-day dosing interval",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters LINEARLY and UNCENTRED, so the intercept is the logit at zero",
        "exposure. Figure 4a percentiles of the 639-patient safety set: 5th",
        "459, 25th 676, median 846, 75th 1026.5 and 95th 1302.1 ug*day/mL.",
        "Derived in the source from empirical Bayes estimates of the",
        "companion population PK model; for the linear model packaged as",
        "Yin_2021_trastuzumabDeruxtecan, AUC_TRASTUZUMAB_DERUXTECAN_SS = dose (mg) / cl",
        "(L/day)."
      ),
      source_name = "Intact steady-state AUC (AUCSS,intact)"
    ),
    PRIOR_THERAPY_GE6 = list(
      description = "Indicator of 6 or more prior nonhormonal cancer therapies (1 = 6 or more, 0 = fewer than 6)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fewer than 6 prior nonhormonal cancer therapies)",
      notes = "Yin 2021b covariate 'No. of prior nonhormonal cancer therapies >= 6', supplied directly as the source's indicator. It counts individual nonhormonal therapies, not lines (regimens) of anticancer therapy, so it is not a dichotomised N_PRIOR_LINES. 239 of 639 (37%) safety patients had 6 or more (Table S2).",
      source_name = "No. of prior nonhormonal cancer therapies >= 6"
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
    notes = "Exposure-safety set of the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b Results; covariates in Table S2). 85 of 639 (13%) discontinued treatment because of an adverse event (Table S4)."
  )

  ini({
    # Yin 2021b Supplementary Table S5 footnote a:
    # logit(Prob DISCAE) = -3.79 + 1.54e-3 * AUCSS,intact
    #   + 0.64 (if prior therapies >= 6)
    #   + 7.13e-4 * AUCSS,intact (if Asian-Japan)
    #   - 1.39e-3 * AUCSS,intact (if Asian-non-Japan)
    logite0 <- -3.79; label("Logit of the AE-related discontinuation probability at zero intact T-DXd exposure for the reference patient (unitless)") # Table S5 'Intercept' = -3.79 (SE 0.468)
    cov_auc_logit <- 0.00154; label("Change in the logit per unit of intact T-DXd AUCss for non-Asian patients (1/(ug*day/mL))") # Table S5 'Slope' = 1.54e-3 (SE 0.47e-3)
    cov_prior_therapy_ge6_logit <- 0.64; label("Logit shift for 6 or more prior nonhormonal cancer therapies (unitless)") # Table S5 'No. of prior nonhormonal cancer therapies >= 6 on intercept' = 0.64 (SE 0.251)
    cov_asian_japan_auc_logit <- 0.000713; label("Additional slope on intact T-DXd AUCss for Asian-Japan patients (1/(ug*day/mL))") # Table S5 'Asian-Japan on slope' = 7.13e-4 (SE 2.64e-4)
    cov_asian_nonjapan_auc_logit <- -0.00139; label("Additional slope on intact T-DXd AUCss for Asian-non-Japan patients (1/(ug*day/mL))") # Table S5 'Asian-non-Japan on slope' = -1.39e-3 (SE 0.77e-3)

    # The source likelihood is Bernoulli with no residual error; the
    # placeholder below only lets the nlmixr2 observation machinery accept
    # the model. Not from the source.
    addSd_prob_treatment_discontinuation <- fixed(0.001); label("Placeholder additive residual SD on the discontinuation probability; the source likelihood is Bernoulli, with no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    asian_japan <- RACE_ASIAN * REGION_JAPAN
    asian_nonjapan <- RACE_ASIAN * (1 - REGION_JAPAN)
    slope_auc <- cov_auc_logit +
      cov_asian_japan_auc_logit * asian_japan +
      cov_asian_nonjapan_auc_logit * asian_nonjapan
    logit_discontinuation <- logite0 + slope_auc * AUC_TRASTUZUMAB_DERUXTECAN_SS +
      cov_prior_therapy_ge6_logit * PRIOR_THERAPY_GE6
    prob_treatment_discontinuation <- expit(logit_discontinuation)
    prob_treatment_discontinuation ~ add(addSd_prob_treatment_discontinuation)
  })
}
