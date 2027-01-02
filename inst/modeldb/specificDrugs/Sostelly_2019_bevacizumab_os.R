Sostelly_2019_bevacizumab_os <- function() {
  description <- paste(
    "Week-8 landmark Cox proportional-hazards model for OVERALL SURVIVAL in",
    "platinum-resistant ovarian cancer treated with chemotherapy with or",
    "without bevacizumab in the phase III AURELIA trial (Sostelly 2019,",
    "n = 272 patients alive at week 8). The log relative hazard combines",
    "baseline ECOG performance status, serous histology, ascites and FIGO",
    "stage with two tumor-kinetics metrics of the companion model",
    "modellib('Sostelly_2019_bevacizumab_tgi'): the log of the model-predicted",
    "baseline sum of longest diameters (TUM_SLD) and the predicted early tumor",
    "shrinkage at week 8 (ETS8, percent, = 100 * RCFB8_SLD). Treatment arm is",
    "not a covariate: the bevacizumab effect enters through ETS8. Outputs lhr",
    "and hr. NO BASELINE HAZARD IS ENCODED: the Cox fit leaves it",
    "nonparametric and the paper does not print it."
  )
  reference <- paste(
    "Sostelly A, Mercier F.",
    "Tumor Size and Overall Survival in Patients With Platinum-Resistant",
    "Ovarian Cancer Treated With Chemotherapy and Bevacizumab.",
    "Clin Med Insights Oncol. 2019;13:1179554919852071.",
    "doi:10.1177/1179554919852071.",
    "Hazard ratios from Table 3 (final overall survival model); covariate",
    "coding from the R call in Appendix 2 Table A2.1.",
    sep = " "
  )
  vignette <- "Sostelly_2019_bevacizumab_tgi_os"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; treatment acts through the tumor-kinetics covariates)",
    concentration = "hr (relative hazard of death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status >= 1 (1 = ECOG 1, 2 or 3; 0 = ECOG 0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG 0)",
      notes = "Table 3 row 'ECOG = 1, 2, 3 (ref. = 0)'. The R data column BECOG also had a level 99 (missing, Table A2.1) whose coefficient Table 3 does not print.",
      source_name = "BECOG"
    ),
    TUMTP_OVARIAN_SEROUS = list(
      description = "Serous histology (1 = serous, 0 = any other histological subtype).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-serous histology)",
      notes = "Table 3 row 'Serous = Yes (ref. = no)'. Serous histology in 84% (CT) and 87% (B + CT) of randomized patients (Table 1).",
      source_name = "SEROUS"
    ),
    DIS_ASCITES = list(
      description = "Presence of ascites at baseline (1 = present, 0 = absent).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (absence of ascites)",
      notes = "Table 3 row 'Presence of ascites (ref. = absence)'; the most influential covariate of the model (selected in 100% of bootstrap samples, Table A2.1).",
      source_name = "ASCITES"
    ),
    FIGO_I = list(
      description = "FIGO stage I at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all four FIGO_* indicators 0 is the reference of the fit",
      notes = "One of four mutually exclusive FIGO-stage indicators (FIGO_I, FIGO_II, FIGO_III, FIGO_IV) entered as separate binary factors (R columns FIGO1-FIGO4, Table A2.1). Because all four stages carry a coefficient, the reference (all indicators 0) is a patient whose FIGO stage at baseline was not recorded. A single-paper column; Roman numerals are FIGO's own notation.",
      source_name = "FIGO1"
    ),
    FIGO_II = list(
      description = "FIGO stage II at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all four FIGO_* indicators 0 is the reference of the fit",
      notes = "Mutually exclusive with FIGO_I, FIGO_III and FIGO_IV; see FIGO_I.",
      source_name = "FIGO2"
    ),
    FIGO_III = list(
      description = "FIGO stage III at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all four FIGO_* indicators 0 is the reference of the fit",
      notes = "Mutually exclusive with FIGO_I, FIGO_II and FIGO_IV; see FIGO_I.",
      source_name = "FIGO3"
    ),
    FIGO_IV = list(
      description = "FIGO stage IV at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0; all four FIGO_* indicators 0 is the reference of the fit",
      notes = "Mutually exclusive with FIGO_I, FIGO_II and FIGO_III; see FIGO_I.",
      source_name = "FIGO4"
    ),
    TUM_SLD = list(
      description = "Model-predicted sum of longest diameters of target lesions at treatment onset (Y0 hat, the individual baseline of the tumor-kinetics model).",
      units = "mm",
      type = "continuous",
      notes = "Model-derived: the individual rbase of modellib('Sostelly_2019_bevacizumab_tgi'), equivalently tumor_size at t = 0. Enters as log(TUM_SLD), natural log of mm, uncentered (R column logPREDBASE, Table A2.1). Typical value 55.5 mm (Table A1).",
      source_name = "logPREDBASE (log of PREDBASE)"
    ),
    RCFB8_SLD = list(
      description = "Model-predicted fractional change from baseline in the sum of longest diameters at week 8 (early tumor shrinkage, ETS8 / 100).",
      units = "(fraction)",
      type = "continuous",
      notes = "Model-derived: rcfb8_sld of modellib('Sostelly_2019_bevacizumab_tgi'). The paper's ETS8 is the same quantity in percent (Table 3 footnote 'model-predicted early tumor shrinkage (%) at week 8'; ETS8 = 100 * RCFB8_SLD), entered linearly with reference 0 (no change). Negative values are shrinkage. Median ETS8 -5.0% (CT) and -17.9% (B + CT) (Table 2).",
      source_name = "ETS8"
    )
  )

  covariatesDataExcluded <- list(
    TRT_BEVACIZUMAB = list(
      description = "Randomized arm: 1 = bevacizumab plus chemotherapy, 0 = chemotherapy alone.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (chemotherapy alone)",
      notes = "Tested (R column TRTC) and not retained after adjusting for the other effects; the drug effect is carried by ETS8 (Results; Table A2.1).",
      source_name = "TRTC"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested centered (cAGE) and not retained (Results; Table A2.1).",
      source_name = "cAGE"
    ),
    CA125 = list(
      description = "Baseline CA-125",
      units = "U/mL",
      type = "continuous",
      notes = "Tested (BLCA125) and not retained (Results; Table A2.1).",
      source_name = "BLCA125"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 272L,
    n_studies = 1L,
    n_observations = "272 overall-survival times (one per patient), landmarked at week 8",
    age_range = "median 61 years (range 25-84) in the CT arm and 62 years (range 25-80) in the B + CT arm (all 361 randomized patients, Table 1)",
    weight_range = "not reported",
    sex_female_pct = 100,
    disease_state = "Platinum-resistant epithelial ovarian, fallopian-tube or primary peritoneal cancer (AURELIA).",
    dose_range = "Investigator's choice of chemotherapy (PLD, weekly paclitaxel or topotecan) with or without bevacizumab 10 mg/kg every 2 weeks or 15 mg/kg every 3 weeks.",
    regions = "Multinational (AURELIA, phase III, open label).",
    notes = "272 of the 275 patients of the tumor-kinetics analysis (139 CT, 133 B + CT); any death or censoring before the week-8 landmark was removed. Covariates screened and not retained: histological grade, line of therapy, baseline CA-125, time from diagnosis, age and treatment group (Results)."
  )

  ini({
    # Sostelly 2019 Table 3. Each coefficient is log(exp(theta)) of the
    # printed hazard ratio; the reference patient has ECOG 0, non-serous
    # histology, no ascites, no recorded FIGO stage, log(Y0) = 0 and
    # ETS8 = 0.
    cov_ecog_ge1_haz <- log(1.01); label("Log hazard ratio of death for ECOG 1-3 vs 0 (unitless)") # Table 3 'ECOG = 1, 2, 3 (ref. = 0)': exp(theta) 1.01 [0.99, 1.02]
    cov_tumtp_ovarian_serous_haz <- log(0.77); label("Log hazard ratio of death for serous vs non-serous histology (unitless)") # Table 3 'Serous = Yes (ref. = no)': exp(theta) 0.77 [0.55, 1.06]
    cov_ascites_haz <- log(2.36); label("Log hazard ratio of death for presence vs absence of ascites (unitless)") # Table 3 'Presence of ascites (ref. = absence)': exp(theta) 2.36 [1.71, 3.27]
    cov_figo_i_haz <- log(1.28); label("Log hazard ratio of death for FIGO stage I (unitless)") # Table 3 'FIGO stage I': exp(theta) 1.28 [0.28, 5.76]
    cov_figo_ii_haz <- log(0.77); label("Log hazard ratio of death for FIGO stage II (unitless)") # Table 3 'FIGO stage II': exp(theta) 0.77 [0.14, 4.28]
    cov_figo_iii_haz <- log(1.72); label("Log hazard ratio of death for FIGO stage III (unitless)") # Table 3 'FIGO stage III': exp(theta) 1.72 [0.42, 7.11]
    cov_figo_iv_haz <- log(2.98); label("Log hazard ratio of death for FIGO stage IV (unitless)") # Table 3 'FIGO stage IV': exp(theta) 2.98 [0.71, 12.6]
    cov_tum_sld_haz <- log(1.38); label("Log hazard ratio of death per unit of the natural log of model-predicted baseline SLD in mm (unitless)") # Table 3 'log(Y0) (mm)': exp(theta) 1.38 [1.13, 1.68]
    cov_rcfb8_haz <- log(1.03); label("Log hazard ratio of death per percentage point of ETS8 (1/%)") # Table 3 'ETS8 (ref. = 0)': exp(theta) 1.03 [1.02, 1.04]
  })

  model({
    # ETS8 in percent, as in the paper's data column.
    ets8 <- 100 * RCFB8_SLD

    # Linear predictor of the Cox model; under proportional hazards
    # h(t) = h0(t) * hr for the unreported baseline hazard h0(t) of the
    # reference patient, t from the week-8 landmark.
    lhr <- cov_ecog_ge1_haz * ECOG_GE1 +
      cov_tumtp_ovarian_serous_haz * TUMTP_OVARIAN_SEROUS +
      cov_ascites_haz * DIS_ASCITES +
      cov_figo_i_haz * FIGO_I +
      cov_figo_ii_haz * FIGO_II +
      cov_figo_iii_haz * FIGO_III +
      cov_figo_iv_haz * FIGO_IV +
      cov_tum_sld_haz * log(TUM_SLD) +
      cov_rcfb8_haz * ets8
    hr <- exp(lhr)
  })
}
