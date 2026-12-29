Rini_2013_axitinib_os <- function() {
  description <- paste0(
    "Multivariate Cox proportional-hazards exposure-efficacy model for ",
    "OVERALL SURVIVAL in adults with cytokine- or sorafenib-refractory ",
    "metastatic renal cell carcinoma on oral axitinib (Rini 2013, Table 5; ",
    "n = 168 patients from three phase II studies). The log relative ",
    "hazard is 0.751 * REFRACTORY_SORAFENIB + 0.861 * ECOG_GE1 - 1.06 * ",
    "(haemoglobin above 13 g/dL in men or 11.5 g/dL in women) - 0.145 per ",
    "100 h*ng/mL of AUC_AXITINIB - 0.303 per 10 mmHg of DBP, where ",
    "AUC_AXITINIB is the mean daily axitinib AUC at the end of 4 weeks of ",
    "treatment and DBP is the maximum post-baseline diastolic blood ",
    "pressure within the first 8 weeks. Sex has no term of its own (it ",
    "was not retained for OS) and only selects the haemoglobin threshold. ",
    "AUC and DBP are centred at the Table 3 medians (375 h*ng/mL and 90 ",
    "mmHg), so hr = 1 for a patient with cytokine-refractory disease, ",
    "ECOG 0 and haemoglobin at or below the threshold at those medians. ",
    "Outputs lhr and hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves ",
    "it nonparametric and the paper does not print it. There is no PK ",
    "layer and no ODE; AUC_AXITINIB derives from the companion population ",
    "PK model Rini_2013_axitinib. Sister model: Rini_2013_axitinib_pfs ",
    "(progression-free survival)."
  )
  reference <- paste(
    "Rini BI, Garrett M, Poland B, Dutcher JP, Rixe O, Wilding G,",
    "Stadler WM, Pithavala YK, Kim S, Tarazi J, Motzer RJ. Axitinib in",
    "metastatic renal cell carcinoma: results of a pharmacokinetic and",
    "pharmacodynamic analysis. J Clin Pharmacol. 2013;53(5):491-504.",
    "doi:10.1002/jcph.73. Coefficients from Table 5 (OS columns).",
    sep = " "
  )
  vignette <- "Rini_2013_axitinib"
  # Sex-specific prognostic haemoglobin thresholds of this Cox model.
  paper_specific_parameters <- c("hemoglobin_threshold_male", "hemoglobin_threshold_female")
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the AUC_AXITINIB covariate column)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Used only to select the sex-specific haemoglobin threshold. Gender itself was not significant for OS univariately (Table 4, HR 1.26, P = .324) and has no Table 5 OS term. 48 of 168 patients female (Table 3).",
      source_name = "Gender"
    ),
    REFRACTORY_SORAFENIB = list(
      description = "Sorafenib-refractory disease indicator (1 = sorafenib-refractory, 0 = cytokine-refractory)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (cytokine-refractory, the Table 4 reference)",
      notes = "Table 5 row 'Prior therapy'. Every patient in the analysis was refractory to one prior first-line therapy: cytokines (studies 2 and 5, 114 patients) or sorafenib (study 4, 54 patients) (Table 3).",
      source_name = "Prior therapy"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Table 5 row 'ECOG PS'. Only ECOG 0 (109) and 1 (59) occur in the analysis set (Table 3), so ECOG_GE1 is ECOG = 1 here.",
      source_name = "ECOG PS"
    ),
    HGB = list(
      description = "Baseline serum haemoglobin",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the sex-specific indicator HGB > hemoglobin_threshold_male (13 g/dL, SEXF = 0) or HGB > hemoglobin_threshold_female (11.5 g/dL, SEXF = 1); the reference is the level at or below the threshold (Methods 'PK/PD Modeling'; Table 4). Median 12.4 g/dL (range 1.1-17.9); 79 of 168 patients above the threshold (Table 3).",
      source_name = "Hemoglobin"
    ),
    AUC_AXITINIB = list(
      description = "Mean daily axitinib AUC at the end of 4 weeks of treatment, total daily dose * F / CL",
      units = "h*ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Methods 'PK/PD Modeling': average total daily dose (accounting for dose reductions and missed doses) times the population mean F, divided by the individual post hoc CL of the population PK model (modellib('Rini_2013_axitinib')). h*ng/mL is numerically equal to the ug*h/L of the AUC_AXITINIB register entry. Enters linearly per 100 h*ng/mL, centred at the Table 3 median of 375 h*ng/mL (range 32.8-1728).",
      source_name = "AUC"
    ),
    DBP = list(
      description = "Maximum post-baseline diastolic blood pressure within the first 8 weeks of treatment",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = "A per-patient summary, not a time-varying value: the maximum in-clinic seated dBP after baseline in the first 8 weeks (Table 3 footnote d; Results 'Correlations between dBP and efficacy'). Enters linearly per 10 mmHg, centred at the Table 3 median of 90 mmHg (range 58-116). Median baseline dBP was 76 mmHg.",
      source_name = "dBP"
    )
  )

  covariatesDataExcluded <- list(
    CALCIUM = list(
      description = "Baseline corrected serum calcium",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened as < 10 vs >= 10 mg/dL (Table 4, univariate OS HR 1.74, P = .038), entered in the OS full model and removed by backward elimination at P < .05 (Results 'Correlation of prognostic factors with efficacy'); no estimate is printed."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened univariately as a continuous covariate (Table 4, OS HR 0.992 per year, P = .480) and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 168L,
    n_studies = 3L,
    n_observations = "168 right-censored overall-survival times (one per patient)",
    age_range = "34-85 years (median 60)",
    weight_range = "not reported for the exposure-response subset (pooled PK dataset median 74 kg, range 37-136)",
    sex_female_pct = 28.6,
    disease_state = "Metastatic renal cell carcinoma refractory to prior cytokine therapy (114) or sorafenib (54)",
    dose_range = "Axitinib 5 mg orally twice daily with titration to 10 mg twice daily permitted",
    regions = "United States, Europe and Japan (studies 2, 4 and 5)",
    notes = "168 of 178 patients enrolled in studies 2 (cytokine-refractory, fasted), 4 (sorafenib-refractory, fed) and 5 (Japanese cytokine-refractory, fed); 10 were excluded for missing haemoglobin, calcium, post-baseline dBP or AUC (Table 3). ECOG 0 in 65%. Karnofsky performance status, one of the second-line mRCC prognostic factors, was not recorded in these studies. Fitted in R 2.12."
  )

  ini({
    # Rini 2013 Table 5, OS columns. 'Parameter estimate' is the Cox
    # regression coefficient (footnote a), i.e. the log hazard ratio. The
    # PDF text layer drops the minus signs of the haemoglobin, AUC and dBP
    # estimates; each sign follows from its printed HR being below 1
    # (exp(-1.06) = 0.346 against 0.348 printed, the coefficient being
    # rounded to three figures; exp(-0.145) = 0.865 against 0.866;
    # exp(-0.303) = 0.739). For AUC the printed coefficient is kept over
    # the printed HR: the 95% CI (0.773, 0.968) is centred on -0.1450 on
    # the log scale, with half-width 1.96 * 0.0574, whereas log(0.866) =
    # -0.1439.
    cov_refractory_sorafenib_haz <- 0.751; label("Log hazard ratio for death, sorafenib- vs cytokine-refractory (unitless)") # Table 5 'Prior therapy': 0.751 (SE 0.232), HR 2.12 (1.35, 3.34)
    cov_ecog_ge1_haz <- 0.861; label("Log hazard ratio for death, ECOG PS 1 vs 0 (unitless)") # Table 5 'ECOG PS': 0.861 (SE 0.231), HR 2.37 (1.50, 3.72)
    cov_hgb_high_haz <- -1.06; label("Log hazard ratio for death, haemoglobin above vs at or below the sex-specific threshold (unitless)") # Table 5 'Hemoglobin, g/dL': -1.06 (SE 0.249), HR 0.348 (0.213, 0.567)
    cov_auc_axitinib_haz <- -0.145; label("Log hazard ratio for death per 100 h*ng/mL of mean daily axitinib AUC (1/(100 h*ng/mL))") # Table 5 'AUC, hxng/mL' (footnote d, per 100): -0.145 (SE 0.0574), HR 0.866 (0.773, 0.968)
    cov_dbp_haz <- -0.303; label("Log hazard ratio for death per 10 mmHg of maximum post-baseline diastolic blood pressure (1/(10 mmHg))") # Table 5 'dBP, mm Hg' (footnote f, per 10): -0.303 (SE 0.118), HR 0.739 (0.586, 0.931)

    # Prognostic haemoglobin thresholds, fixed by design (Methods 'PK/PD
    # Modeling', taken from the second-line mRCC prognostic model the paper
    # cites as reference 22).
    hemoglobin_threshold_male <- fixed(13); label("Haemoglobin threshold for men (g/dL)") # Methods 'PK/PD Modeling'; Tables 3 and 4: '13 for male'
    hemoglobin_threshold_female <- fixed(11.5); label("Haemoglobin threshold for women (g/dL)") # Methods 'PK/PD Modeling'; Tables 3 and 4: '11.5 for female'
  })

  model({
    # Linear predictor of the Cox model. Under proportional hazards hr is
    # constant in time: h(t) = h0(t) * hr for the unreported baseline h0(t)
    # of a patient with cytokine-refractory disease, ECOG 0, haemoglobin at
    # or below the threshold, AUC 375 h*ng/mL and maximum dBP 90 mmHg. The
    # centring changes only what hr = 1 refers to, not any coefficient.
    hemoglobin_threshold <- hemoglobin_threshold_male * (1 - SEXF) + hemoglobin_threshold_female * SEXF
    hgb_high <- (HGB > hemoglobin_threshold)

    lhr <- cov_refractory_sorafenib_haz * REFRACTORY_SORAFENIB +
      cov_ecog_ge1_haz * ECOG_GE1 +
      cov_hgb_high_haz * hgb_high +
      cov_auc_axitinib_haz * (AUC_AXITINIB - 375) / 100 +
      cov_dbp_haz * (DBP - 90) / 10
    hr <- exp(lhr)
  })
}
