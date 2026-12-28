Sheng_2024_sugemalimab_os <- function() {
  description <- paste(
    "Study-specific parametric overall-survival (OS) model linking tumor",
    "growth inhibition to survival in the phase III GEMSTONE-302 trial of",
    "first-line sugemalimab or placebo plus platinum-based chemotherapy in",
    "metastatic non-small cell lung cancer (Sheng 2024, n = 460). Survival",
    "time follows a log-normal accelerated-failure-time distribution whose",
    "log-scale location is linear in the model-derived time to tumor growth",
    "(TTG_SLD, weeks, from modellib('Sheng_2024_sugemalimab_tgi_claret')),",
    "the number of metastatic sites at baseline and the baseline",
    "neutrophil-to-lymphocyte ratio. TTG_SLD is the only treatment-dependent",
    "input: there is no separate arm effect. The model has no ODE state, no",
    "inter-individual random effect and no residual error; it returns the",
    "survival probability surv, the cumulative hazard cumhaz and the median",
    "survival time tmed. Time is in days.",
    sep = " "
  )
  reference <- paste(
    "Sheng Y, Teng S-W, Wang J, Wang H, Tse AN.",
    "Tumor growth inhibition-overall survival modeling in non-small cell lung",
    "cancer: A case study from GEMSTONE-302.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13:437-448.",
    "doi:10.1002/psp4.13094.",
    "Estimates from Table 3 (study-specific model); covariate selection in",
    "Supplementary Tables S1 and S2.",
    sep = " "
  )
  vignette <- "Sheng_2024_sugemalimab_tgi_os"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; treatment enters only through the time-to-tumor-growth covariate TTG_SLD)",
    concentration = "n/a (outputs are the survival probability surv, the cumulative hazard cumhaz and the median survival time tmed in days)"
  )

  covariateData <- list(
    TTG_SLD = list(
      description = "Model-derived time to tumor growth of the sum of the longest diameters: the time after the first dose at which the patient's predicted tumor size reaches its nadir.",
      units = "week",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per patient. Sheng 2024 derives it from the empirical-Bayes individual parameters of the simplified Claret TGI model with Equation 6, TTG = (log KDE - log KL) / lambda; modellib('Sheng_2024_sugemalimab_tgi_claret') returns it as `ttg` (floored at 0 when the tumor grows from the first dose). Enters the log of survival time linearly in weeks, uncentred. It was the most significant TGI metric by AIC (Supplementary Table S2, run 55) and the only treatment-dependent predictor in the model.",
      source_name = "TTG"
    ),
    METASTATIC_SITE_COUNT = list(
      description = "Number of metastatic sites at baseline.",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = "Time-fixed per patient. Enters the log of survival time linearly per site, uncentred (Table 3: -0.112 per site). GEMSTONE-302 observed median 3 (range 1-12), mean 3.35 (SD 1.81) (Table 1). The two categorical encodings tested (1 to 3+ and 1 to 5+) fitted worse by AIC (Supplementary Table S2, runs 56 and 57).",
      source_name = "MetaNO / MetaNo"
    ),
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per patient. Enters the log of survival time linearly per unit ratio, uncentred (Table 3: -0.0680). GEMSTONE-302 observed median 3.29 (range 0.93-31.1) (Table 1).",
      source_name = "NLR"
    )
  )

  covariatesDataExcluded <- list(
    TUM_SLD = list(
      description = "Baseline tumor size (sum of the longest diameters of target lesions).",
      units = "mm",
      type = "continuous",
      notes = "Significant in the univariate Cox screen (Supplementary Table S1, TSBL) but removed by backward elimination (Supplementary Table S2, run 54)."
    ),
    LDH = list(
      description = "Baseline lactate dehydrogenase.",
      units = "U/L",
      type = "continuous",
      notes = "Significant in the univariate Cox screen (Supplementary Table S1) but removed by backward elimination (Supplementary Table S2, run 51)."
    ),
    ALB = list(
      description = "Baseline serum albumin.",
      units = "g/L",
      type = "continuous",
      notes = "Significant in the univariate Cox screen (Supplementary Table S1) but removed by backward elimination (Supplementary Table S2, run 53)."
    ),
    LMET = list(
      description = "Liver metastasis at baseline (1 = yes).",
      units = "(binary)",
      type = "binary",
      notes = "Significant in the univariate Cox screen (Supplementary Table S1, LIVERM) but removed by backward elimination (Supplementary Table S2, run 50)."
    ),
    SEXF = list(
      description = "Sex (1 = female).",
      units = "(binary)",
      type = "binary",
      notes = "Significant in the univariate Cox screen (Supplementary Table S1, male vs female) but removed by backward elimination (Supplementary Table S2, run 55)."
    ),
    ECOG_GE1 = list(
      description = "ECOG performance status 1 at baseline (only 0 and 1 were enrolled).",
      units = "(binary)",
      type = "binary",
      notes = "Significant in the univariate Cox screen (Supplementary Table S1) but removed by backward elimination (Supplementary Table S2, run 52)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 460L,
    n_studies = 1L,
    n_events = 253L,
    age_range = "median 63 years (range 29-75)",
    weight_range = "median 62 kg (range 41-96)",
    sex_female_pct = 20,
    race_ethnicity = "Asian (all patients)",
    disease_state = "Metastatic (stage IV) squamous or non-squamous non-small cell lung cancer, first line.",
    dose_range = "Sugemalimab (n = 308) or placebo (n = 152) in combination with platinum-based chemotherapy; doses are not restated in Sheng 2024.",
    regions = "China (GEMSTONE-302, phase III).",
    notes = "460 of 479 randomized patients with a post-baseline tumor assessment. As of the 22 November 2021 data cut-off, 156 (sugemalimab) and 97 (placebo) of the 479 randomized patients had died; n_events counts those 253 deaths in the full randomized population, as Sheng 2024 does not restate the count in the 460 analysed. OS of the 44 placebo patients who crossed over to sugemalimab was censored at the first sugemalimab dose. Observed median OS 26.9 months (sugemalimab) and 16.8 months (placebo), hazard ratio 0.64 (Table 4). Fitted with survreg in R 4.2.2."
  )

  ini({
    # Sheng 2024 Table 3, study-specific model column: log-normal parametric
    # survival regression fitted with survreg (R 4.2.2) to the GEMSTONE-302
    # OS data. Survival time is in days: exp(6.38) = 590 days for a patient
    # with all covariates at zero, and the paper's companion simulation script
    # (Supporting Information Data S2) draws censoring times from U(30, 1100)
    # days for the same OS outcome.
    lt_median <- 6.38; label("Intercept: log median OS at all covariates zero (day)") # Table 3 study-specific: Intercept = 6.38, SE 0.140

    cov_ttg_sld_tmed <- 0.0318; label("Effect of time to tumor growth on log median OS (1/week)") # Table 3 study-specific: Time-to-tumor growth (week) = 0.0318, SE 0.00326
    cov_metastatic_site_count_tmed <- -0.112; label("Effect of the number of metastatic sites on log median OS, per site (unitless)") # Table 3 study-specific: Number of metastatic sites = -0.112, SE 0.0263
    cov_nlr_tmed <- -0.0680; label("Effect of the neutrophil-to-lymphocyte ratio on log median OS, per unit ratio (unitless)") # Table 3 study-specific: Neutrophil-to-lymphocyte ratio = -0.0680, SE 0.0167

    # survreg estimates the log of the scale; the Table 3 footnote defines the
    # scale as the standard deviation of log(OS): exp(-0.141) = 0.868.
    lsd_log_time <- -0.141; label("Log of the scale sigma of the log-normal OS distribution, the SD of log survival time (unitless)") # Table 3 study-specific: Log(scale) = -0.141, SE 0.0515
  })
  model({
    # Log-normal accelerated-failure-time model: log(T) = mu_logt + sigma * eps,
    # eps ~ N(0, 1), so exp(mu_logt) is the median survival time (days).
    mu_logt <- lt_median +
      cov_ttg_sld_tmed * TTG_SLD +
      cov_metastatic_site_count_tmed * METASTATIC_SITE_COUNT +
      cov_nlr_tmed * NLR
    sd_log_time <- exp(lsd_log_time)

    tmed <- exp(mu_logt)

    # Survival function. The 1e-6 offset keeps log(t) finite at t = 0, where
    # the expression already evaluates to 1.
    surv <- 1 - pnorm((log(t + 1e-6) - mu_logt) / sd_log_time)
    cumhaz <- -log(surv)
  })
}
