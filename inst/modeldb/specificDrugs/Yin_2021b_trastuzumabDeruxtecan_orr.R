Yin_2021b_trastuzumabDeruxtecan_orr <- function() {
  description <- paste(
    "Logistic-regression exposure-efficacy model for confirmed objective",
    "response by independent central review in adults with HER2-positive",
    "metastatic breast cancer previously treated with trastuzumab emtansine",
    "and given trastuzumab deruxtecan (T-DXd) 0.8-8.0 mg/kg IV every 3 weeks",
    "in the J101 and DESTINY-Breast01 studies (Yin 2021b, n = 337).",
    "logit(P) = -0.146 + 0.0224 * CAV, where CAV is the individual average",
    "serum concentration of INTACT T-DXd (ug/mL) from the first dose to the",
    "time of response. No covariate was retained. Yin 2021b prints no",
    "coefficient for this model: the intercept and slope are back-solved",
    "from the five model-predicted probabilities that Figure 1b prints at",
    "the 5th, 25th, 50th, 75th and 95th percentiles of CAV, which a linear",
    "logit reproduces to within 0.0006. There is no PK layer: exposure is",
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
    "doi:10.1002/cpt.2291. Intercept and slope back-solved from Figure 1b;",
    "model form from the Supplementary Methods.",
    sep = " "
  )
  vignette <- "Yin_2021b_trastuzumabDeruxtecan_exposure_response"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_orr_central (probability of a confirmed objective response by independent central review, 0-1)"
  )

  covariateData <- list(
    CAV = list(
      description = "Individual average serum concentration of INTACT trastuzumab deruxtecan from the first dose to the time of response",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "INTACT T-DXd (the conjugate), not the released DXd payload: the",
        "anemia models of the same family carry the payload average",
        "concentration in ng/mL under the same column name. Yin 2021b",
        "Methods: cumulative AUC divided by the time from the start of",
        "treatment to the event, which accounts for dose interruptions and",
        "reductions. Enters LINEARLY and UNCENTRED. Figure 1b percentiles of",
        "the 337-patient analysis set: 5th 16.7, 25th 26.6, median 33.9,",
        "75th 41.4 and 95th 54.4 ug/mL. Derived in the source from empirical",
        "Bayes estimates of the companion population PK model, packaged as",
        "Yin_2021_trastuzumabDeruxtecan, whose Cc is in ug/mL."
      ),
      source_name = "Intact Cavg to time of ORR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 337L,
    n_studies = 2L,
    age_range = "28-96 years (median 56)",
    weight_range = "38-121 kg (median 59)",
    sex_female_pct = 100,
    race_ethnicity = c(Asian = 48, White = 45, Black = 3, Other = 3, Unknown = 1),
    disease_state = "HER2-positive unresectable or metastatic breast cancer previously treated with trastuzumab emtansine; heavily pretreated (53% with 6 or more prior nonhormonal cancer therapies).",
    dose_range = "Trastuzumab deruxtecan IV every 3 weeks: 0.8 (n = 2), 1.6 (n = 1), 5.4 (n = 211), 6.4 (n = 100), 7.4 (n = 21) or 8.0 mg/kg (n = 2).",
    regions = "Global; enrolment country Japan 32%, other Asia 11%, non-Asia 57%. Race-country Asian-Japan 31%, Asian-non-Japan 16%, non-Asian 53%.",
    notes = "Efficacy-evaluable HER2-positive breast cancer patients from J101 (n = 106) and DESTINY-Breast01 (n = 231) (Yin 2021b Results; covariates in Table S1). 218 of 337 had a confirmed central response. Baseline albumin median 40 g/L (22-50); tumour size median 54 mm (11-252)."
  )

  ini({
    # Supplementary Methods linear logistic form, logit(P) = Intercept +
    # Slope * Exposure; Results: no covariate retained. No coefficient is
    # printed. Least squares of expit(a + b * CAV) on the Figure 1b
    # forest-plot rows (CAV 16.7 / 26.6 / 33.9 / 41.4 / 54.4 ug/mL ->
    # P 0.557 / 0.61 / 0.649 / 0.686 / 0.745) gives a = -0.1459 and
    # b = 0.022394 with residuals of at most 0.0006 on the probability scale.
    logite0 <- -0.146; label("Logit of the confirmed central objective-response probability at zero intact T-DXd exposure (unitless)") # back-solved from Yin 2021b Figure 1b (5 rows)
    cov_cav_logit <- 0.0224; label("Change in the logit per unit of intact T-DXd Cavg (1/(ug/mL))") # back-solved from Yin 2021b Figure 1b (5 rows)

    # The source likelihood is Bernoulli with no residual error; the
    # placeholder below only lets the nlmixr2 observation machinery accept
    # the model. Not from the source.
    addSd_prob_orr_central <- fixed(0.001); label("Placeholder additive residual SD on the response probability; the source likelihood is Bernoulli, with no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_orr <- logite0 + cov_cav_logit * CAV
    prob_orr_central <- expit(logit_orr)
    prob_orr_central ~ add(addSd_prob_orr_central)
  })
}
