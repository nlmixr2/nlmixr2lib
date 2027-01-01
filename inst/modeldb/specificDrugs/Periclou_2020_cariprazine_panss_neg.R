Periclou_2020_cariprazine_panss_neg <- function() {
  description <- paste(
    "Exposure-response model for the PANSS negative subscale score in adults",
    "with acute schizophrenia treated with oral cariprazine or placebo",
    "(Periclou 2020): the structure of the PANSS total model refitted to the",
    "negative subscale, a Weibull placebo time course and a sigmoid Emax",
    "effect of the average total cariprazine concentration (cariprazine +",
    "desmethyl-cariprazine + didesmethyl-cariprazine, nM) over each",
    "inter-assessment interval, both proportional to the baseline score.",
    "Baseline negative subscale score on the Weibull shape and an indicator",
    "for study RGH-MD-03 on the baseline and the Weibull shape (not on Emax).",
    "The average concentration enters as the CAV covariate column; the",
    "companion population PK model is Periclou_2021_cariprazine. The",
    "between-subject variances are not reported and are held at zero."
  )
  reference <- paste(
    "Periclou A, Willavize S, Jaworowicz D, Passarell J, Carrothers T,",
    "Ghahramani P, Durgam S, Earley W, Kapas M, Khariton T. Relationship",
    "Between Plasma Concentrations and Clinical Effects of Cariprazine in",
    "Patients With Schizophrenia or Bipolar Mania. Clin Transl Sci.",
    "2020;13(2):362. doi:10.1111/cts.12720"
  )
  vignette <- "Periclou_2020_cariprazine"
  units <- list(time = "day", dosing = "mg", concentration = "nM")

  covariateData <- list(
    CAV = list(
      description = "Average total cariprazine concentration (cariprazine + DCAR + DDCAR) over the interval between the previous and the current PANSS assessment",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Periclou 2020 Methods 'Efficacy model development': the total active",
        "moiety AUC over each inter-assessment interval divided by the length",
        "of the interval, predicted from the individual population PK",
        "parameters. Set to 0 for placebo patients and at the baseline",
        "assessment. The companion PK model is",
        "modellib('Periclou_2021_cariprazine'). CAV > 0 also marks a",
        "cariprazine-treated record for the placebo-only random effects."
      ),
      source_name = "TOTCAVE"
    ),
    PANSS_NEG_BL = list(
      description = "Observed baseline PANSS negative subscale score (disease severity)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the Weibull shape normalised to 24 points, WPOW = 1.20 * (PANSS_NEG_BL / 24)^1.23 - 0.456 * STUDY_RGHMD03 (Eq. 1.9b).",
      source_name = "NEGBASE"
    ),
    STUDY_RGHMD03 = list(
      description = "Indicator for enrolment in study RGH-MD-03",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (studies RGH-MD-04, RGH-MD-05 or RGH-MD-16)",
      notes = "Additive shifts on the baseline (-1.61) and the Weibull shape (-0.456) (Eqs. 1.9a, 1.9b; Table S2). Study RGH-MD-03 has no effect on Emax for the negative subscale (Results).",
      source_name = "ST3"
    )
  )

  paper_specific_parameters <- c("lpow_placebo", "lwtscale_placebo")

  population <- list(
    species = "human",
    n_subjects = 1756L,
    n_studies = 4L,
    age_mean = "38 years (SD 11)",
    sex_female_pct = 28.6,
    race_ethnicity = c(White = 42.7, Black = 34.8, Asian = 17.3),
    disease_state = "Adults with an acute exacerbation of schizophrenia",
    dose_range = "Placebo or oral cariprazine 1.5-12 mg once daily for up to 6 weeks",
    regions = "United States (RGH-MD-03); multinational including Eastern Europe and India (RGH-MD-04, RGH-MD-05, RGH-MD-16)",
    notes = "Same patients and studies as the PANSS total model (RGH-MD-03, -04, -05, -16); demographics are those of the PANSS efficacy data set (Results)."
  )

  ini({
    # Table S2, 'PANSS Negative Score' columns; Eqs. 1.9a, 1.9b
    rbase <- 24.4; label("Typical baseline PANSS negative subscale score, studies other than RGH-MD-03; PANSS points (unitless)") # Table S2 'PANSS0' = 24.4; Eq. 1.9a
    pmax <- 0.215; label("Maximum placebo effect as a fractional reduction from baseline (fraction)") # Table S2 'PLmax' = 0.215
    lwtscale_placebo <- log(35.7); label("Weibull time denominator of the placebo effect (day)") # Table S2 'TD (days)' = 35.7
    lpow_placebo <- log(1.20); label("Weibull power of the placebo effect at PANSS_NEG_BL = 24, studies other than RGH-MD-03 (unitless)") # Table S2 'WPOW' = 1.20; Eq. 1.9b
    emax <- 0.0725; label("Maximum cariprazine effect as a fractional reduction of the placebo-adjusted score (fraction)") # Table S2 'Emax' = 0.0725
    lec50 <- log(73.4); label("Average total cariprazine concentration giving half of Emax (nM)") # Table S2 'EC50 (nM)' = 73.4
    lhill <- log(2.14); label("Hill coefficient of the cariprazine exposure-response (unitless)") # Table S2 'gamma' = 2.14

    cov_study_rghmd03_rbase <- -1.61; label("Additive shift in the baseline PANSS negative subscale score for study RGH-MD-03; PANSS points (unitless)") # Table S2 'AS: ST3' under PANSS0 = -1.61; Eq. 1.9a
    cov_panss_neg_bl_pow_placebo <- 1.23; label("Power exponent of (PANSS_NEG_BL / 24) on the Weibull power (unitless)") # Table S2 'ES: DisSev' = 1.23; Eq. 1.9b
    cov_study_rghmd03_pow_placebo <- -0.456; label("Additive shift in the Weibull power for study RGH-MD-03 (unitless)") # Table S2 'AS: ST3' under WPOW = -0.456; Eq. 1.9b

    # Between-subject variability: the PANSS total model structure
    # (Supplementary Material S1); the subscale variances are not reported.
    etarbase ~ fixed(0) # variance not reported in Periclou 2020
    etapmax ~ fixed(0) # variance not reported in Periclou 2020
    etalwtscale_placebo ~ fixed(0) # variance not reported in Periclou 2020
    etalpow_placebo ~ fixed(0) # variance not reported in Periclou 2020
    etaemax ~ fixed(0) # variance not reported in Periclou 2020
    etalec50 ~ fixed(0) # variance not reported in Periclou 2020

    addSd <- 1.863; label("Additive residual error on the PANSS negative subscale score; PANSS points (unitless)") # Table S2 'RV' = 3.47 (variance, as for the total score); sqrt(3.47) = 1.863
  })

  model({
    pla <- 1 - (CAV > 0)

    bl <- rbase + cov_study_rghmd03_rbase * STUDY_RGHMD03 + etarbase
    pmax_i <- pmax + pla * etapmax
    wtscale_placebo <- exp(lwtscale_placebo + pla * etalwtscale_placebo)
    pow_placebo <- (exp(lpow_placebo) * (PANSS_NEG_BL / 24)^cov_panss_neg_bl_pow_placebo +
      cov_study_rghmd03_pow_placebo * STUDY_RGHMD03) * exp(pla * etalpow_placebo)
    emax_i <- emax + etaemax
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill)

    eff_placebo <- pmax_i * (1 - exp(-(t / wtscale_placebo)^pow_placebo))
    eff_drug <- emax_i * CAV^hill / (CAV^hill + ec50^hill)

    PANSS_neg <- bl * (1 - eff_placebo) * (1 - eff_drug)
    PANSS_neg ~ add(addSd)
  })
}
