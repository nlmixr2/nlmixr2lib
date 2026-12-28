Yin_2021b_trastuzumabDeruxtecan_anemia <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for laboratory-based anemia of",
    "any grade in adults with HER2-expressing solid tumours (80% breast",
    "cancer) given trastuzumab deruxtecan (T-DXd) 0.8-8.0 mg/kg IV every 3",
    "weeks in the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin",
    "2021b, n = 639). logit(P) = -0.424 + (1.34 - 0.484 * (WT >= 60 kg)) *",
    "CAV + 17.1 * male + 3.39 * (baseline hemoglobin < 120 g/L), where CAV",
    "is the individual average plasma concentration of the released PAYLOAD",
    "DXd (ng/mL) from the first dose through the end of the event cycle. The",
    "male-sex effect was fixed at 17.1, which makes the probability 1 for",
    "every man. Final model of Supplementary Table S5. There is no PK layer:",
    "exposure is supplied as data and was derived in the source from the",
    "released-drug part of the companion population PK analysis, which the",
    "packaged Yin_2021_trastuzumabDeruxtecan does not implement. One of six",
    "exposure-response models in the Yin_2021b_trastuzumabDeruxtecan_*",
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
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_anemia_anygrade (probability of laboratory-based anemia of any grade, 0-1)"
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
        "percentiles for this endpoint: 5th 0.8, 25th 1.3, median 1.7, 75th",
        "2.3 and 95th 3.5 ng/mL. Derived in the source from empirical Bayes",
        "estimates of the released-drug model of the companion population PK",
        "analysis (Yin 2021, doi:10.1002/cpt.2096); the packaged",
        "Yin_2021_trastuzumabDeruxtecan covers intact T-DXd only."
      ),
      source_name = "Released drug Cavg through event cycle"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the indicator WT >= 60 kg, formed inside model(), which lowers the exposure slope (Yin 2021b Table 2 'Body weight >= 60 kg on slope'). Safety-set median 58 kg (35-125; Table S2).",
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female); the source's male indicator is 1 - SEXF",
      notes = "Yin 2021b encodes male sex as the indicator (Table S5 footnote b, '+ 17.1 (if male)'), so the effect enters as cov_male_logit * (1 - SEXF). Males are 80 of 639 (13%) of the safety set (Table S2).",
      source_name = "Sex"
    ),
    HGB = list(
      description = "Baseline hemoglobin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as the indicator HGB < 120 g/L, formed inside model() (Yin 2021b Table 2 'Baseline hemoglobin level < 120 g/L on intercept'). Safety-set median 118 g/L (53-163; Table S2). Supply g/L, not g/dL.",
      source_name = "Baseline Hgb level"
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
    notes = "Exposure-safety set of the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b Results; covariates in Table S2). Anemia is laboratory-test based; 581 of 639 (91%) had anemia of any grade (Table S4)."
  )

  ini({
    # Yin 2021b Supplementary Table S5 footnote b:
    # logit(Prob Anemia) = -0.424 + 1.34 * Cavg + 17.1 (if male)
    #   + 3.39 (if baseline Hgb < 120 g/L) - 0.484 * Cavg (if WT >= 60 kg)
    logite0 <- -0.424; label("Logit of the any-grade anemia probability at zero DXd exposure for the reference patient (unitless)") # Table S5 'Any anemia, Intercept' = -0.424 (SE 0.419)
    cov_cav_logit <- 1.34; label("Change in the logit per unit of released DXd Cavg for patients under 60 kg (1/(ng/mL))") # Table S5 'Any anemia, Slope' = 1.34 (SE 0.313)
    cov_male_logit <- fixed(17.1); label("Logit shift for male sex (unitless)") # Table S5 'Any anemia, Sex on intercept' = 17.1 (Fixed)
    cov_hgb_lt120_logit <- 3.39; label("Logit shift for baseline hemoglobin below 120 g/L (unitless)") # Table S5 'Any anemia, Baseline Hgb level on intercept' = 3.39 (SE 0.613)
    cov_wt_ge60_cav_logit <- -0.484; label("Additional slope on released DXd Cavg for body weight of 60 kg or more (1/(ng/mL))") # Table S5 'Any anemia, Weight on slope' = -0.484 (SE 0.204)

    # The source likelihood is Bernoulli with no residual error; the
    # placeholder below only lets the nlmixr2 observation machinery accept
    # the model. Not from the source.
    addSd_prob_anemia_anygrade <- fixed(0.001); label("Placeholder additive residual SD on the anemia probability; the source likelihood is Bernoulli, with no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    wt_ge60 <- 0
    if (WT >= 60) wt_ge60 <- 1
    hgb_lt120 <- 0
    if (HGB < 120) hgb_lt120 <- 1

    slope_cav <- cov_cav_logit + cov_wt_ge60_cav_logit * wt_ge60
    logit_anemia <- logite0 + slope_cav * CAV +
      cov_male_logit * (1 - SEXF) +
      cov_hgb_lt120_logit * hgb_lt120
    prob_anemia_anygrade <- expit(logit_anemia)
    prob_anemia_anygrade ~ add(addSd_prob_anemia_anygrade)
  })
}
