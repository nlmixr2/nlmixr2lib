Darwish_2024_trofinetide_rsbq <- function() {
  description <- "Exposure-response model of the Rett Syndrome Behaviour Questionnaire (RSBQ) total score under oral trofinetide in girls and young women with Rett syndrome (Darwish 2024): linear time course from an estimated baseline, with the slope for time made more negative (improvement) by the between-visit average daily trofinetide AUC0-12 and by baseline body weight. The exposure is a data column (AUC_TROFINETIDE) that the user supplies, typically from the companion population PK model modellib('Darwish_2025a_trofinetide'); it is 0 for placebo. Additive between-subject variability on the baseline and on the slope; additive residual error. Companion endpoint models from the same paper: modellib('Darwish_2024_trofinetide_csbs') and modellib('Darwish_2024_trofinetide_rttcomc')."
  reference <- paste(
    "Darwish M, Passarell J, Youakim JM, Bradley H, Bishop KM.",
    "Exposure-Response Efficacy Modeling to Support Trofinetide Dosing in",
    "Individuals with Rett Syndrome. Adv Ther. 2024;41(4):1462-1480.",
    "doi:10.1007/s12325-024-02796-y",
    sep = " "
  )
  vignette <- "Darwish_2024_trofinetide_exposure_response"
  units <- list(
    time = "day",
    dosing = "(none; trofinetide exposure enters as the AUC_TROFINETIDE covariate, not as dosing events)",
    concentration = "(RSBQ total score, points 0-90; the observation rsbq is a questionnaire score, not a drug concentration)"
  )

  covariateData <- list(
    AUC_TROFINETIDE = list(
      description = "Average daily trofinetide AUC over the 12 h dosing interval (AUC0-12) between consecutive efficacy visits",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: each RSBQ record carries the average of the daily AUC0-12 values since the previous visit, predicted from the individual (empirical Bayes) parameters of the trofinetide population PK model (Darwish 2024 Methods 'Dataset Creation', reference 9; the published version of that model is modellib('Darwish_2025a_trofinetide')). Whole-blood trofinetide. Set to 0 for placebo records. Enters linearly and uncentred on the slope for time; the target steady-state range in the LAVENDER study was 800-1200 ug*h/mL.",
      source_name = "AVGAUCT"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed baseline body weight; enters linearly on the slope for time, centred on 26 kg, the median of the RSBQ analysis dataset (Darwish 2024 Eq. 2 'WTKG - 26' and Table 1). Analysis range 13.3-78.2 kg.",
      source_name = "WTKG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 264L,
    n_studies = 2L,
    n_observations = 1022L,
    age_range = "5-20 years (median 10.0)",
    weight_range = "13.3-78.2 kg (median 26.0)",
    sex_female_pct = 100,
    race_ethnicity = "not reported",
    disease_state = "Rett syndrome (classic/typical, documented MECP2 mutation)",
    dose_range = "Placebo (n = 117) or trofinetide (n = 147): 50, 100 or 200 mg/kg BID for 42 days (Neu-2566-Rett-002) or weight-banded 6, 8, 10 or 12 g BID for 12 weeks (LAVENDER, ACP-2566-003)",
    regions = "not reported",
    notes = "RSBQ analysis dataset of Darwish 2024 Table 1 and Results. Studies Neu-2566-Rett-002 (phase 2) and LAVENDER (phase 3) contributed RSBQ data (Supplementary Table S1). Up to 12 weeks after randomization; time zero is the start of double-blind treatment (in Rett-002 all participants received placebo for the first 14 days and treatment baseline was day 14; Supplementary Table S2 footnote a)."
  )

  ini({
    # Darwish 2024 Eq. 1-2 and Table 2 (RSBQ block):
    #   RSBQ_ij  = 41.61 + SLOPE_i * DAY_ij
    #   SLOPE_i  = -0.00908 - 0.00004147 * AUC_ij - 0.002369 * (WTKG_i - 26)
    e0 <- 41.61
    label("Typical baseline RSBQ total score, in points 0-90; BL (unitless)") # Table 2 RSBQ row 'BL Baseline RSBQ total score' = 41.61 (RSE 1.647%); Eq. 1
    slope_placebo <- fixed(-0.00908)
    label("Slope of the RSBQ total score over time without trofinetide, at 26 kg, in points per day; SLP (1/day)") # Table 2 RSBQ row 'SLP Slope for time (1/day)' = -0.009080 FIXED; Eq. 2
    slope_drug <- -4.147e-05
    label("Change in the RSBQ slope per unit of average daily trofinetide AUC0-12; in points per day per ug*h/mL; SLP slope for AVGAUCT (1/day/(ug*h/mL))") # Table 2 RSBQ row 'Slope for AVGAUCT on SLP' = -4.147E-05 (RSE 28.29%); Eq. 2 '-0.00004147 x AUC'
    cov_wt_slope_placebo <- -0.002369
    label("Change in the RSBQ slope per kg of baseline body weight above 26 kg, in points per day per kg (1/day/kg)") # Table 2 RSBQ row 'Slope of (WTKG - 26) on SLP' = -0.002369 (RSE 26.73%); Eq. 2

    # Table 2 reports the IIV as SDs of additive etas ('Magnitude of
    # variability' column); the variances below are their squares.
    etae0 ~ 115.3476 # Table 2 RSBQ row 'BL' IIV = 10.74 SD (RSE 8.892%); 10.74^2 = 115.3476
    etaslope_placebo ~ 0.0027154521 # Table 2 RSBQ rows 'SLP' IIV = 0.05211 SD (RSE 53.52%), one eta on the whole slope; 0.05211^2

    addSd <- 5.165
    label("Additive residual SD of the RSBQ total score, in points (unitless)") # Table 2 RSBQ row 'Additive residual error' = 26.68 (variance, RSE 8.746%) = 5.165 SD
  })
  model({
    # Additive etas (Supplementary Methods 1.1.2): an individual slope may
    # take either sign.
    bl_i <- e0 + etae0
    slope_i <- slope_placebo + slope_drug * AUC_TROFINETIDE +
      cov_wt_slope_placebo * (WT - 26) + etaslope_placebo

    # t is days since the start of double-blind treatment (DAY_ij in Eq. 1).
    rsbq <- bl_i + slope_i * t
    rsbq ~ add(addSd)
  })
}
