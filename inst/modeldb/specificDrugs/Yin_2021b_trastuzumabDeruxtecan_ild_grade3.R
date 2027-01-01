Yin_2021b_trastuzumabDeruxtecan_ild_grade3 <- function() {
  description <- paste(
    "Cox proportional-hazards exposure-safety model for adjudicated",
    "drug-related interstitial lung disease (ILD) of grade 3 or worse in",
    "adults with HER2-expressing solid tumours (80% breast cancer) given",
    "trastuzumab deruxtecan (T-DXd) 0.8-8.0 mg/kg IV every 3 weeks in the",
    "J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b, n =",
    "639). Log relative hazard = 0.0205 * CMAX, where CMAX is the individual",
    "steady-state maximum serum concentration of INTACT T-DXd (ug/mL); no",
    "covariate was retained. Final model of Supplementary Table S5. The Cox",
    "baseline hazard is nonparametric and not printed, and no",
    "covariate-specific prediction is printed to back-solve it, so the",
    "model returns the relative hazard (hr, lhr) versus zero exposure only.",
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
    "doi:10.1002/cpt.2291. Final model from Supplementary Table S5.",
    sep = " "
  )
  vignette <- "Yin_2021b_trastuzumabDeruxtecan_exposure_response"
  units <- list(
    time = "n/a (lhr and hr are time-invariant under proportional hazards; the baseline hazard is not available)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "hr (relative hazard of grade 3 or worse ILD versus zero exposure, unitless) and lhr (its log)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Individual steady-state maximum serum concentration of INTACT trastuzumab deruxtecan",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL (bound plus unbound) intact T-DXd at steady state. Enters the",
        "log hazard LINEARLY and UNCENTRED, so hr = 1 at zero exposure.",
        "Figure 3c quartile boundaries of the 639-patient safety set: 18,",
        "115, 138, 160 and 253 ug/mL. Derived in the source from empirical",
        "Bayes estimates of the companion population PK model packaged as",
        "Yin_2021_trastuzumabDeruxtecan, whose Cc is in ug/mL."
      ),
      source_name = "Intact steady-state Cmax (Cmax intact,SS)"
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
    disease_state = "HER2-expressing advanced solid tumours: breast cancer 80%, gastric or gastroesophageal junction cancer 8%, other cancers 12%; HER2-positive 69%; lung metastases 44%.",
    dose_range = "Trastuzumab deruxtecan IV every 3 weeks: 0.8, 1.6 and 3.2 (n = 3 each), 5.4 (n = 312), 6.4 (n = 291), 7.4 (n = 21) or 8.0 mg/kg (n = 6).",
    regions = "Global; enrolment country Japan 49%, other Asia 10%, non-Asia 42%. Race-country Asian-Japan 49%, Asian-non-Japan 13%, non-Asian 38%.",
    notes = "Exposure-safety set of the J101, J102, A103, A104 and DESTINY-Breast01 studies (Yin 2021b Results; covariates in Table S2). ILD was adjudicated as drug related by an independent committee; 18 of 639 (3%) had grade 3 or worse ILD (Table S4)."
  )

  ini({
    # Yin 2021b Supplementary Table S5 footnote c (Cox model):
    # h_ILD3(t) = h_ILD3,0(t) * exp(0.0205 * Cmax intact,SS).
    # The baseline hazard h_ILD3,0(t) is nonparametric and is not encoded.
    cov_cmax_haz <- 0.0205; label("Log hazard ratio of grade 3 or worse ILD per unit of intact T-DXd steady-state Cmax (1/(ug/mL))") # Table S5 'Grade >= 3 ILD, Exposure slope' = 0.0205 (SE 0.0065)
  })

  model({
    lhr <- cov_cmax_haz * CMAX
    hr <- exp(lhr)
  })
}
