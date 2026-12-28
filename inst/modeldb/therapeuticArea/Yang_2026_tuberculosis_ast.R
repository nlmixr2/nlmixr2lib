Yang_2026_tuberculosis_ast <- function() {
  description <- paste(
    "Longitudinal linear-in-time model of serum aspartate aminotransferase",
    "(AST, IU/L) during the intensive phase of standard first-line",
    "tuberculosis treatment (isoniazid, rifampin 10, 15 or 20 mg/kg/day,",
    "pyrazinamide, ethambutol) in adults with drug-susceptible pulmonary",
    "tuberculosis in the HIRIF trial, fitted in NONMEM with a",
    "two-subpopulation mixture: AST(t) = baseline + slope * t (t in days",
    "since treatment start), the slope taking a near-zero value (0.0716",
    "IU/L/day) in the low-elevation subpopulation and 3.91 IU/L/day in",
    "the high-elevation subpopulation (estimated 12.5% of participants).",
    "Log-normal IIV on baseline and on the high-elevation slope, additive",
    "IIV on the low-elevation slope (individual slopes of either sign),",
    "proportional residual error. Drug exposure (AUC0-6h of each drug)",
    "was tested on the slopes and not retained, so the model has no drug",
    "input; trajectories were censored at the first grade 2 or higher",
    "elevation. Companion model: modellib('Yang_2026_tuberculosis_alt')."
  )
  reference <- paste(
    "Yang E, Van Brantegem P, Peloquin CA, Brooks MB, Coit JM,",
    "Vargas Vasquez D, Sanchez Garavito E, Calderon RI, Jimenez J,",
    "Tintaya K, Garcia D, Osso E, Mackay EA, Platt G, Lecca L, Savic RM,",
    "Davies GR, Mitnick CD, Velasquez GE. Pharmacokinetic and",
    "pharmacogenomic predictors of hepatotoxicity in the HIRIF trial for",
    "drug-susceptible tuberculosis. Clin Infect Dis. 2026.",
    "doi:10.1093/cid/ciag141."
  )
  vignette <- "Yang_2026_tuberculosis_hepatotoxicity"

  units <- list(
    time = "day",
    dosing = "(none; the tuberculosis regimen is not an input of the model)",
    concentration = "IU/L (the observation ast is serum AST activity, not a drug concentration)"
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    AUC_PZA = list(
      description = "Pyrazinamide AUC0-6h (observed, non-compartmental).",
      units = "h*mg/L",
      type = "continuous",
      notes = "Tested on the AST slopes by linear regression of the empirical Bayes slopes (Figure 4a, p < 0.05) and in the stepwise covariate search; did not meet the prespecified criteria and was not included in the final longitudinal model (Results 'Longitudinal ALT/AST analysis'; Supplementary Table 4)."
    ),
    AUC_INH = list(
      description = "Isoniazid AUC0-6h (observed, non-compartmental).",
      units = "h*mg/L",
      type = "continuous",
      notes = "Tested as for AUC_PZA (Figure 4b, p < 0.01); not retained."
    ),
    AUC_RIF = list(
      description = "Rifampin AUC0-6h (observed, non-compartmental).",
      units = "h*mg/L",
      type = "continuous",
      notes = "Tested as for AUC_PZA (Figure 4c, p = 0.46); not retained."
    ),
    AUC_EMB = list(
      description = "Ethambutol AUC0-6h (observed, non-compartmental).",
      units = "h*mg/L",
      type = "continuous",
      notes = "Tested as for AUC_PZA (Figure 4d, p < 0.05); not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 168L,
    n_studies = 1L,
    n_observations = 958L,
    age_range = "18-60 years (median 25; Table 1)",
    weight_range = "36.0-90.5 kg (median 54.0; Table 1)",
    sex_female_pct = 36.3,
    race_ethnicity = "not reported (participants enrolled in Lima, Peru)",
    disease_state = "newly diagnosed, smear-positive, drug-susceptible pulmonary tuberculosis",
    dose_range = paste(
      "Rifampin 10, 15 or 20 mg/kg/day (randomised 1:1:1; median 450, 900",
      "and 1,200 mg) with standard isoniazid, pyrazinamide and ethambutol",
      "during the 8-week intensive phase."
    ),
    regions = "Peru (Lima)",
    trial = "HIRIF, NCT01408914 (Phase 2B)",
    baseline_ast = "median 20 (range 11-85) IU/L (Table 1)",
    notes = paste(
      "958 AST values from 168 participants with pharmacokinetic data,",
      "censored at each participant's first grade 2 or higher AST",
      "elevation (Results 'Longitudinal ALT/AST analysis'). The mixture",
      "assigned 148 participants to the low- and 20 to the high-elevation",
      "subpopulation (Supplementary Figure 4b)."
    )
  )

  ini({
    # Supplementary Table 4, AST model column. The baseline and slope rows
    # are the typical values of AST(t) = baseline + slope * t.
    lrbase <- log(23.3)
    label("Log typical baseline AST (IU/L)") # Suppl. Table 4, AST 'Baseline (IU/L)' = 23.3 (RSE 3.5%)
    slope_time_mix1 <- 0.0716
    label("Typical AST slope, low-elevation subpopulation (IU/L/day)") # Suppl. Table 4, AST 'Slope, low elevation (IU/L*day)' = 0.0716 (RSE 20.5%)
    lslope_time_mix2 <- log(3.91)
    label("Log typical AST slope, high-elevation subpopulation (IU/L/day)") # Suppl. Table 4, AST 'Slope, high elevation (IU/L*day)' = 3.91 (RSE 40.9%)

    # Mixture weight. The table reports the high-elevation share (12.5%);
    # the low-elevation subpopulation is listed first, so it is cohort 1 and
    # takes 1 - 0.125.
    p_cohort1 <- 1 - 0.125
    label("Probability of the low-elevation subpopulation (fraction)") # Suppl. Table 4, AST '% Participants with high elevation' = 12.5 (RSE 3.5%)

    # IIV. Baseline and high-elevation slope are log-normal:
    # omega^2 = log(1 + CV^2). The low-elevation slope carries an additive
    # eta (Figure 4 shows negative individual slopes in that subpopulation,
    # which a log-normal eta cannot produce); its CV is relative to the
    # typical value, so SD = 1.574 * 0.0716 = 0.11270 IU/L/day.
    etalrbase ~ 0.087282 # Suppl. Table 4, AST 'IIV Baseline (CV%)' = 30.2; log(1 + 0.302^2)
    etaslope_time_mix1 ~ 0.012701 # Suppl. Table 4, AST 'IIV Slope, low elevation (CV%)' = 157.4; (1.574 * 0.0716)^2
    etalslope_time_mix2 ~ 0.61523 # Suppl. Table 4, AST 'IIV Slope, high elevation (CV%)' = 92.2; log(1 + 0.922^2)

    propSd <- 0.263
    label("Proportional residual SD (fraction)") # Suppl. Table 4, AST 'Proportional residual error (%)' = 26.3 (RSE 2.4%)
  })

  model({
    rbase <- exp(lrbase + etalrbase)

    # Two-subpopulation mixture (Methods 'Statistical analysis'; Supplementary
    # Table 4). mix() draws one subpopulation per subject; a 'mixest' data
    # column (1 = low, 2 = high elevation) pins it.
    slope_low <- slope_time_mix1 + etaslope_time_mix1
    slope_high <- exp(lslope_time_mix2 + etalslope_time_mix2)
    slope_time <- mix(slope_low, p_cohort1, slope_high)

    # Linear model in time since treatment start (Results: 'well described
    # by linear models'); slope units IU/L per day.
    ast <- rbase + slope_time * t
    ast ~ prop(propSd)
  })
}
