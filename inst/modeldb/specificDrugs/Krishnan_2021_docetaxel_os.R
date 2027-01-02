Krishnan_2021_docetaxel_os <- function() {
  description <- paste(
    "Weibull overall-survival (OS) model for HER2-negative metastatic breast",
    "cancer treated with docetaxel 100 mg/m^2 every 3 weeks (Krishnan 2021,",
    "docetaxel arm of AVADO). The hazard of death has a Weibull baseline and is",
    "multiplied by exp(beta * predictor) for the appearance of a new lesion",
    "(NEW_LESION), the model-derived time to tumor growth of the sum of longest",
    "diameters (TTG_SLD) and the log of the model-predicted sum of longest",
    "diameters (SLD_PRED). The tumor inputs come from the lesion model",
    "modellib('Krishnan_2021_docetaxel') and NEW_LESION from new-lesion",
    "appearance (modellib('Krishnan_2021_docetaxel_newlesion')). The output sur",
    "is the survival probability.",
    sep = " "
  )
  reference <- paste(
    "Krishnan SM, Friberg LE, Bruno R, Beyer U, Jin JY, Karlsson MO.",
    "Tumor growth inhibition modeling of individual lesion dynamics and",
    "interorgan variability in HER2-negative breast cancer patients treated",
    "with docetaxel. CPT Pharmacometrics Syst Pharmacol. 2021;10(5):511-521.",
    "doi:10.1002/psp4.12629.",
    "Final estimates are in Supporting Information Table S2. Sister model files",
    "from the same paper: modellib('Krishnan_2021_docetaxel') (lesion model)",
    "and modellib('Krishnan_2021_docetaxel_newlesion') (new lesion and dropout).",
    sep = " "
  )
  vignette <- "Krishnan_2021_docetaxel"

  units <- list(
    time = "week",
    dosing = "n/a (no dose events; docetaxel acts through the lesion-model covariates SLD_PRED and TTG_SLD)",
    concentration = "probability (sur is the survival probability, 0-1)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of death",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    NEW_LESION = list(
      description = "Time-varying indicator that a new lesion has been identified (0 until the scan that first shows a new lesion, 1 from then on).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no new lesion identified yet)",
      source_name = "NewLesion (Methods, Overall survival model)",
      notes = "The paper evaluated it as 'a time-varying categorical covariate (NewLesion = 0 until the new lesion appeared, thereafter NewLesion = 1)'. The number of new lesions did not change the hazard (Results)."
    ),
    TTG_SLD = list(
      description = "Model-derived time to tumor growth of the sum of longest diameters: the time after the first dose at which the patient's predicted SLD reaches its nadir and starts to regrow.",
      units = "week",
      type = "continuous",
      reference_category = NULL,
      source_name = "TTG (Table S2)",
      notes = paste(
        "Time-fixed per patient. Derived from the individual lesion-model predictions (modellib('Krishnan_2021_docetaxel')) of the SLD of the patient's target lesions (RECIST 1.0, up to 10 lesions); 0 when the predicted SLD never decreases.",
        "Enters linearly in weeks: the Supporting Information quotes the analogous largest-lesion coefficient as HR = 0.959 per week.",
        sep = " "
      )
    ),
    SLD_PRED = list(
      description = "Model-predicted sum of longest diameters of the patient's target lesions at the record's time.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      source_name = "TS(t)_SLD (Table S2)",
      notes = paste(
        "Time-varying. The sum over the patient's target lesions (RECIST 1.0, up to 10 lesions) of the lesion-model individual predictions (modellib('Krishnan_2021_docetaxel'), output tumor_size).",
        "Enters the hazard as log(SLD_PRED) with SLD_PRED in mm (Table S1: 'SLD time course (SLDt) (log-transformed)').",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 183L,
    n_studies = 1L,
    age_range = "29-83 years",
    age_median = "55 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "HER2-negative metastatic breast cancer with at least one measurable target lesion (docetaxel arm of the phase III AVADO trial, NCT00333775)",
    dose_range = "docetaxel 100 mg/m^2 as a 1-h infusion on day 1 of each 3-week cycle until progression or intolerable toxicity",
    regions = "not reported (multinational phase III trial)",
    n_deaths = 93L,
    notes = paste(
      "Krishnan 2021 Table 1: 93 of 183 patients (51%) died; survival follow-up median 108 weeks (range 12-160); time to death median 50 weeks (range 12-145).",
      "The OS model was fitted sequentially on the empirical Bayes estimates of the final lesion model (Methods, Overall survival model).",
      sep = " "
    )
  )

  ini({
    # Supporting Information Table S2 (final OS model, Laplace estimation).
    # Table S2 prints the Weibull scale as 1.55 with no unit. With time in
    # weeks, 1.55 per week gives a median survival of about one week; the
    # value is read as 1.55/1000 per week, the THETA/1000 scaling the authors'
    # control stream uses for the lesion-model rate constants. This reading
    # reproduces Figure 3 (see the vignette).
    lhaz_rate <- log(1.55 / 1000)
    label("Weibull scale parameter of the baseline hazard of death, lambda_OS (1/week)") # Table S2: lambda_OS = 1.55 (RSE 49%), read as 1.55e-3 /week
    lhaz_shape <- log(0.993)
    label("Weibull shape parameter of the baseline hazard of death, alpha_OS (unitless)") # Table S2: alpha_OS = 0.993 (RSE 17%)
    cov_new_lesion_haz <- 0.927
    label("Change in the log hazard of death after a new lesion (unitless)") # Table S2: beta New_lesion = 0.927 (RSE 27%)
    cov_ttg_sld_haz <- -0.0134
    label("Change in the log hazard of death per week of time to tumor growth of the SLD (1/week)") # Table S2: beta TTG = -0.0134 (RSE 36%)
    cov_sld_haz <- 0.311
    label("Change in the log hazard of death per unit log of the predicted SLD in mm (unitless)") # Table S2: beta TS(t)_SLD = 0.311 (RSE 40%)

    # The likelihood is the survival / event density; the placeholder residual
    # only lets nlmixr2 accept the survival output.
    addSd_sur <- fixed(0.001)
    label("Placeholder additive residual SD on the survival probability; the source likelihood is time-to-event (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    haz_rate <- exp(lhaz_rate)
    haz_shape <- exp(lhaz_shape)

    # Weibull hazard in the form h0(t) = lambda * alpha * (lambda * t)^(alpha - 1)
    # (cumulative baseline hazard (lambda * t)^alpha). The 1e-6 week offset
    # keeps the power finite at t = 0.
    del <- 1e-6
    hazard <- haz_rate * haz_shape * (haz_rate * (t + del))^(haz_shape - 1) *
      exp(cov_new_lesion_haz * NEW_LESION + cov_ttg_sld_haz * TTG_SLD +
        cov_sld_haz * log(SLD_PRED))

    cumhaz(0) <- 0
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)

    sur ~ add(addSd_sur)
  })
}
