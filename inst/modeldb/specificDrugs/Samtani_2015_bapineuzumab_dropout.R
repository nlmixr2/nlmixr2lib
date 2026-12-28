Samtani_2015_bapineuzumab_dropout <- function() {
  description <- "Grouped-time (complementary log-log) dropout model for the 78-week phase-3 bapineuzumab trials in mild-to-moderate Alzheimer's disease (studies 301 and 302; 2451 patients). The probability of dropping out during each 13-week period, given in the study at its start, is 1 - exp(-exp(alpha_j + 0.039 * ADAS-cog/11 score at the start of the period + 0.038 * (baseline age - 74))), with six period-specific intercepts alpha_j. Encoded as a piecewise-constant hazard so the cumulative hazard and survivor function are also available. Companion disease-progression model: modellib('Samtani_2015_bapineuzumab_adascog')."
  reference <- paste(
    "Samtani MN, Xu SX, Russu A, Adedokun OJ, Lu M, Ito K, Corrigan B, Raje S,",
    "Brashear HR, Styren S, Hu C. (2015).",
    "Alzheimer's disease assessment scale-cognitive 11-item progression model in",
    "mild-to-moderate Alzheimer's disease trials of bapineuzumab.",
    "Alzheimers Dement (N Y) 1(3):157-169.",
    "doi:10.1016/j.trci.2015.09.001. PMID: 29854935. PMCID: PMC5975060.",
    sep = " "
  )
  vignette <- "Samtani_2015_bapineuzumab"
  units <- list(
    time = "year",
    dosing = "n/a (no dose events)",
    concentration = "probability (prob_dropout is the conditional probability of dropping out during the current 13-week period, 0-1)"
  )

  paper_specific_parameters <- c(
    "cloglog_drop_p1",
    "cloglog_drop_p2",
    "cloglog_drop_p3",
    "cloglog_drop_p4",
    "cloglog_drop_p5",
    "cloglog_drop_p6"
  )

  compartmentData <- list(
    cumhaz_drop = list(analyte = "dropout hazard", units = "(unitless)", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    SCORE_ADAS_COG = list(
      description = "ADAS-cog/11 score (0-70) observed at the visit that opens the current 13-week period",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying, last observation carried forward: each record must carry the ADAS-cog/11 score of the most recent scheduled visit (weeks 0, 13, ..., 65), i.e. the score at the start of the 13-week period the record falls in. Equation 2's PD_ij-1 term; coefficient 0.039 per point (hazard ratio 1.04). In a simulation this is the simulated observation (with residual error) from Samtani_2015_bapineuzumab_adascog.",
      source_name = "PD_ij-1"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Linear on the complementary log-log scale, centred at 74 years: 0.038 * (AGE - 74) (hazard ratio 1.04 per year).",
      source_name = "bAge"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2451L,
    n_studies = 2L,
    age_median = "74 years",
    sex_female_pct = NA_real_,
    disease_state = "Mild-to-moderate Alzheimer's disease; study 301 APOE-epsilon4 non-carriers, study 302 APOE-epsilon4 carriers",
    dose_range = "Bapineuzumab 0.5 or 1.0 mg/kg IV every 13 weeks for six infusions, or placebo; 78 weeks",
    notes = "Observations per visit at weeks 0, 13, 26, 39, 52, 65, 78: 2451, 2331, 2215, 2093, 1989, 1870, 1808 (74% completed; Figure 3 legend). Detailed baseline characteristics are in Salloway 2014 (N Engl J Med 370:322-333)."
  )

  ini({
    # Table 4 'Parameter estimates from the dropout model'; Equation 2.
    # alpha_j is the complementary log-log intercept of 13-week period j
    # (periods include the lower and exclude the upper boundary).
    cloglog_drop_p1 <- -4.320; label("Complementary log-log dropout intercept, weeks [0, 13) (unitless)") # Table 4 Period 1 = -4.320
    cloglog_drop_p2 <- -4.031; label("Complementary log-log dropout intercept, weeks [13, 26) (unitless)") # Table 4 Period 2 = -4.031
    cloglog_drop_p3 <- -3.904; label("Complementary log-log dropout intercept, weeks [26, 39) (unitless)") # Table 4 Period 3 = -3.904
    cloglog_drop_p4 <- -4.042; label("Complementary log-log dropout intercept, weeks [39, 52) (unitless)") # Table 4 Period 4 = -4.042
    cloglog_drop_p5 <- -3.865; label("Complementary log-log dropout intercept, weeks [52, 65) (unitless)") # Table 4 Period 5 = -3.865
    cloglog_drop_p6 <- -4.319; label("Complementary log-log dropout intercept, weeks [65, 78) (unitless)") # Table 4 Period 6 = -4.319
    cov_adas_cog_drop <- 0.039; label("Coefficient of the ADAS-cog/11 score at the start of the period; per ADAS-cog point (unitless)") # Table 4 'ADAS-cog/11 score before dropout' = 0.039
    cov_age_drop <- 0.038; label("Coefficient of baseline age minus 74 (1/year)") # Table 4 'Baseline age' = 0.038

    # Placeholder so the probability output is a valid nlmixr2 endpoint; the
    # source fits a binary dropout likelihood with no residual error.
    addSd_prob_dropout <- fixed(0.001); label("Placeholder additive error on prob_dropout; not from the source (unitless)")
  })

  model({
    # Length of one 13-week period in years (time unit of the companion model)
    plen <- 13 * 7 / 365.25
    # Period index from time; 1e-8 keeps a record exactly at a visit in the
    # period that the visit opens.
    tper <- t / plen + 1e-8
    cll_int <- cloglog_drop_p1
    if (tper >= 1) cll_int <- cloglog_drop_p2
    if (tper >= 2) cll_int <- cloglog_drop_p3
    if (tper >= 3) cll_int <- cloglog_drop_p4
    if (tper >= 4) cll_int <- cloglog_drop_p5
    if (tper >= 5) cll_int <- cloglog_drop_p6

    # Equation 2: log(-log(1 - P)) = alpha_j + beta1 * PD_j-1 + beta2 * (bAge - 74)
    cll_drop <- cll_int + cov_adas_cog_drop * SCORE_ADAS_COG + cov_age_drop * (AGE - 74)
    prob_dropout <- 1 - exp(-exp(cll_drop))

    # The same model as a piecewise-constant hazard: integrating it over a
    # period gives exactly exp(cll_drop), so sur is the probability of
    # remaining in the study given the score path.
    hazard_drop <- exp(cll_drop) / plen
    d/dt(cumhaz_drop) <- hazard_drop
    cumhaz_drop(0) <- 0
    sur <- exp(-cumhaz_drop)

    prob_dropout ~ add(addSd_prob_dropout)
  })
}
