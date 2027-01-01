Periclou_2020_cariprazine_panss <- function() {
  description <- paste(
    "Exposure-response model for the PANSS total score in adults with acute",
    "schizophrenia treated with oral cariprazine or placebo (Periclou 2020):",
    "a Weibull placebo time course and a sigmoid Emax effect of the average",
    "total cariprazine concentration (cariprazine + desmethyl-cariprazine +",
    "didesmethyl-cariprazine, nM) over each inter-assessment interval, both",
    "proportional to the baseline score, PANSS = BL * (1 - EFFplacebo) *",
    "(1 - EFFcariprazine). Baseline PANSS on the Weibull shape and an",
    "indicator for study RGH-MD-03 on the baseline, the Weibull shape and",
    "Emax. The average concentration enters as the CAV covariate column; the",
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
        "parameters. The three analytes are summed on the molar scale because",
        "DCAR and DDCAR are equipotent with cariprazine. Set to 0 for placebo",
        "patients and at the baseline assessment. The companion PK model is",
        "modellib('Periclou_2021_cariprazine') (ng/mL outputs; convert with",
        "molecular weights 427.4, 413.4 and 399.7 g/mol). CAV > 0 also marks",
        "a cariprazine-treated record for the placebo-only random effects."
      ),
      source_name = "TOTCAVE"
    ),
    PANSS_BL = list(
      description = "Observed baseline PANSS total score (disease severity)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the Weibull shape normalised to 95 points, WPOW = 1.14 * (PANSS_BL / 95)^2.41 - 0.392 * STUDY_RGHMD03 (Eq. 1.6). Distinct from the estimated baseline parameter rbase.",
      source_name = "TOTBASE"
    ),
    STUDY_RGHMD03 = list(
      description = "Indicator for enrolment in study RGH-MD-03",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (studies RGH-MD-04, RGH-MD-05 or RGH-MD-16)",
      notes = "RGH-MD-03 was the US-only phase II study whose primary efficacy result did not reach statistical significance. Additive shifts on the baseline (-1.47), the Weibull shape (-0.392) and Emax (-0.087) (Eqs. 1.5-1.7).",
      source_name = "ST3"
    )
  )

  paper_specific_parameters <- c("lpow_placebo", "lwtscale_placebo")

  population <- list(
    species = "human",
    n_subjects = 1756L,
    n_studies = 4L,
    n_observations = 10327L,
    age_mean = "38 years (SD 11)",
    sex_female_pct = 28.6,
    race_ethnicity = c(White = 42.7, Black = 34.8, Asian = 17.3),
    disease_state = "Adults with an acute exacerbation of schizophrenia",
    dose_range = "Placebo or oral cariprazine 1.5-12 mg once daily for up to 6 weeks",
    regions = "United States (RGH-MD-03); multinational including Eastern Europe and India (RGH-MD-04, RGH-MD-05, RGH-MD-16)",
    notes = paste(
      "Double-blind placebo-controlled studies RGH-MD-03 (phase II, US only),",
      "RGH-MD-04 (phase III), RGH-MD-05 (phase III) and RGH-MD-16 (phase IIb)",
      "(Table S1). PANSS was rated weekly for up to about 6 weeks; sparse PK",
      "samples (up to 12 per patient). NONMEM 7.1.2, FOCE with interaction."
    )
  )

  ini({
    # Placebo sub-model (Table 2, schizophrenia columns; Eqs. 1.1, 1.2, 1.5, 1.6)
    rbase <- 96.4; label("Typical baseline PANSS total score, studies other than RGH-MD-03; PANSS points (unitless)") # Table 2 'PANSS0' = 96.4
    pmax <- 0.263; label("Maximum placebo effect as a fractional reduction from baseline (fraction)") # Table 2 'PLmax' = 0.263
    lwtscale_placebo <- log(36.8); label("Weibull time denominator of the placebo effect (day)") # Table 2 'TD (days)' = 36.8
    lpow_placebo <- log(1.14); label("Weibull power of the placebo effect at PANSS_BL = 95, studies other than RGH-MD-03 (unitless)") # Table 2 'WPOW' = 1.14

    # Cariprazine sub-model (Eq. 1.4)
    emax <- 0.118; label("Maximum cariprazine effect as a fractional reduction of the placebo-adjusted score, studies other than RGH-MD-03 (fraction)") # Table 2 'Emax' = 0.118
    lec50 <- log(55.0); label("Average total cariprazine concentration giving half of Emax (nM)") # Table 2 'EC50 (nM)' = 55.0
    lhill <- log(2.11); label("Hill coefficient of the cariprazine exposure-response (unitless)") # Table 2 'gamma' = 2.11

    # Covariate effects
    cov_study_rghmd03_rbase <- -1.47; label("Additive shift in the baseline PANSS total score for study RGH-MD-03; PANSS points (unitless)") # Table 2 'AS: ST3' under PANSS0 = -1.47; Eq. 1.5
    cov_panss_bl_pow_placebo <- 2.41; label("Power exponent of (PANSS_BL / 95) on the Weibull power (unitless)") # Table 2 'ES: DisSev' = 2.41; Eq. 1.6
    cov_study_rghmd03_pow_placebo <- -0.392; label("Additive shift in the Weibull power for study RGH-MD-03 (unitless)") # Table 2 'AS: ST3' under WPOW = -0.392; Eq. 1.6
    cov_study_rghmd03_emax <- -0.087; label("Additive shift in Emax for study RGH-MD-03 (fraction)") # Table 2 'AS: ST3' under Emax = -0.087; Eq. 1.7

    # Between-subject variability. The structure is that of Supplementary
    # Material S1 (control stream final-totpanss-01): additive on BL, PLMAX
    # and EMAX, exponential on TD, WPOW and EC50, with the PLMAX, TD and
    # WPOW etas switched off for cariprazine-treated patients. The paper
    # reports none of the variances (Table 2 lists fixed effects and the
    # residual only), so all six are held at zero.
    etarbase ~ fixed(0) # variance not reported in Periclou 2020
    etapmax ~ fixed(0) # variance not reported in Periclou 2020
    etalwtscale_placebo ~ fixed(0) # variance not reported in Periclou 2020
    etalpow_placebo ~ fixed(0) # variance not reported in Periclou 2020
    etaemax ~ fixed(0) # variance not reported in Periclou 2020
    etalec50 ~ fixed(0) # variance not reported in Periclou 2020

    # Table 2 'RV' = 36.7 is the NONMEM SIGMA of the additive error, a
    # variance in PANSS points^2 (the control-stream initial estimate is
    # 40); SD = sqrt(36.7).
    addSd <- 6.058; label("Additive residual error on the PANSS total score; PANSS points (unitless)") # Table 2 'RV' = 36.7 (variance); sqrt(36.7) = 6.058
  })

  model({
    # Placebo-only random effects apply to placebo-treated records; for a
    # cariprazine-treated patient CAV = 0 only at the baseline assessment,
    # where the placebo effect is zero whatever its parameters.
    pla <- 1 - (CAV > 0)

    bl <- rbase + cov_study_rghmd03_rbase * STUDY_RGHMD03 + etarbase
    pmax_i <- pmax + pla * etapmax
    wtscale_placebo <- exp(lwtscale_placebo + pla * etalwtscale_placebo)
    pow_placebo <- (exp(lpow_placebo) * (PANSS_BL / 95)^cov_panss_bl_pow_placebo +
      cov_study_rghmd03_pow_placebo * STUDY_RGHMD03) * exp(pla * etalpow_placebo)
    emax_i <- emax + cov_study_rghmd03_emax * STUDY_RGHMD03 + etaemax
    ec50 <- exp(lec50 + etalec50)
    hill <- exp(lhill)

    # t is time since baseline in days
    eff_placebo <- pmax_i * (1 - exp(-(t / wtscale_placebo)^pow_placebo))
    eff_drug <- emax_i * CAV^hill / (CAV^hill + ec50^hill)

    panss <- bl * (1 - eff_placebo) * (1 - eff_drug)
    panss ~ add(addSd)
  })
}
