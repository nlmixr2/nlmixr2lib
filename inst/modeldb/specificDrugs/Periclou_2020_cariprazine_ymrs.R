Periclou_2020_cariprazine_ymrs <- function() {
  description <- paste(
    "Exposure-response model for the Young Mania Rating Scale (YMRS) total",
    "score in adults with manic or mixed episodes of bipolar I disorder",
    "treated with oral cariprazine or placebo (Periclou 2020): a Weibull",
    "placebo time course and an Emax effect of the average total cariprazine",
    "concentration (cariprazine + desmethyl-cariprazine +",
    "didesmethyl-cariprazine, nM) over each inter-assessment interval, both",
    "subtracted from the fraction of the baseline score, YMRS = BL * (1 -",
    "EFFplacebo - EFFcariprazine). Baseline YMRS and Asian race as additive",
    "shifts on the Weibull time denominator. The average concentration",
    "enters as the CAV covariate column; the companion population PK model",
    "is Periclou_2021_cariprazine. The between-subject variances are not",
    "reported and are held at zero."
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
      description = "Average total cariprazine concentration (cariprazine + DCAR + DDCAR) over the interval between the previous and the current YMRS assessment",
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
    YOUNG_MANIA_RATING_SCALE_BL = list(
      description = "Observed baseline YMRS total score (disease severity)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred linear additive shift on the Weibull time denominator, TD = 8.41 + 0.385 * (YOUNG_MANIA_RATING_SCALE_BL - 32) + 2.36 * RACE_ASIAN days (Eq. 2.4; control stream new-final-01, BASEC = TOTBASE - 32, the placebo median).",
      source_name = "TOTBASE"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other races)",
      notes = "Additive shift of 2.36 days on the Weibull time denominator (Eq. 2.4). The Asian patients of studies RGH-MD-32 and RGH-MD-33 were enrolled mostly in India (Discussion).",
      source_name = "RACE == 3 (RACEA)"
    )
  )

  paper_specific_parameters <- c("lpow_placebo", "lwtscale_placebo", "cov_young_mania_rating_scale_bl_wtscale_placebo")

  population <- list(
    species = "human",
    n_subjects = 802L,
    n_studies = 2L,
    n_observations = 4862L,
    age_mean = "40 years (SD 12)",
    sex_female_pct = 42.5,
    race_ethnicity = c(White = 50.4, Black = 24.4, Asian = 23.7),
    disease_state = "Adults with manic or mixed episodes of bipolar I disorder",
    dose_range = "Placebo or oral cariprazine 3-12 mg once daily for 3 weeks",
    regions = "International (United States, Eastern Europe, India and others)",
    notes = paste(
      "Double-blind placebo-controlled phase III studies RGH-MD-32 and",
      "RGH-MD-33 (Table S1). YMRS was rated weekly for up to 3 weeks; sparse",
      "PK samples (up to 8 per patient). NONMEM 7.1.2, FOCE with interaction."
    )
  )

  ini({
    # Table 2, bipolar disorder columns; Eqs. 2.1-2.4
    rbase <- 32.7; label("Typical baseline YMRS total score; YMRS points (unitless)") # Table 2 'YMRS0' = 32.7
    pmax <- 0.433; label("Maximum placebo effect as a fractional reduction from baseline (fraction)") # Table 2 'PLmax' = 0.433
    lwtscale_placebo <- log(8.41); label("Weibull time denominator of the placebo effect at YOUNG_MANIA_RATING_SCALE_BL = 32, non-Asian (day)") # Table 2 'TD (days)' = 8.41; Eq. 2.4
    lpow_placebo <- log(1.53); label("Weibull power of the placebo effect (unitless)") # Table 2 'WPOW' = 1.53
    emax <- 0.250; label("Maximum cariprazine effect as a fractional reduction from baseline (fraction)") # Table 2 'Emax' = 0.250
    lec50 <- log(62.4); label("Average total cariprazine concentration giving half of Emax (nM)") # Table 2 'EC50 (nM)' = 62.4

    cov_young_mania_rating_scale_bl_wtscale_placebo <- 0.385; label("Additive change in the Weibull time denominator per YMRS point of baseline above 32 (day)") # Table 2 'AS: DisSev' = 0.385; Eq. 2.4
    cov_race_asian_wtscale_placebo <- 2.36; label("Additive shift in the Weibull time denominator for Asian patients (day)") # Table 2 'AS: Asian' = 2.36; Eq. 2.4

    # Between-subject variability. Structure of Supplementary Material S1
    # (control stream new-final-01): additive on BL, PLMAX and EMAX,
    # exponential on TD and EC50, with the PLMAX and TD etas switched off
    # for cariprazine-treated patients. The variances are not reported.
    etarbase ~ fixed(0) # variance not reported in Periclou 2020
    etapmax ~ fixed(0) # variance not reported in Periclou 2020
    etalwtscale_placebo ~ fixed(0) # variance not reported in Periclou 2020
    etaemax ~ fixed(0) # variance not reported in Periclou 2020
    etalec50 ~ fixed(0) # variance not reported in Periclou 2020

    addSd <- 3.715; label("Additive residual error on the YMRS total score; YMRS points (unitless)") # Table 2 'RV' = 13.8 (variance; control-stream initial SIGMA 16); sqrt(13.8) = 3.715
  })

  model({
    pla <- 1 - (CAV > 0)

    bl <- rbase + etarbase
    pmax_i <- pmax + pla * etapmax
    wtscale_placebo <- (exp(lwtscale_placebo) + cov_young_mania_rating_scale_bl_wtscale_placebo * (YOUNG_MANIA_RATING_SCALE_BL - 32) + cov_race_asian_wtscale_placebo * RACE_ASIAN) *
      exp(pla * etalwtscale_placebo)
    pow_placebo <- exp(lpow_placebo)
    emax_i <- emax + etaemax
    ec50 <- exp(lec50 + etalec50)

    # t is time since baseline in days
    eff_placebo <- pmax_i * (1 - exp(-(t / wtscale_placebo)^pow_placebo))
    eff_drug <- emax_i * CAV / (CAV + ec50)

    ymrs <- bl * (1 - eff_placebo - eff_drug)
    ymrs ~ add(addSd)
  })
}
