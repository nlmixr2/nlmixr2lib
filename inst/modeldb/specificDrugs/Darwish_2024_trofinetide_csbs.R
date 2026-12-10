Darwish_2024_trofinetide_csbs <- function() {
  description <- "Exposure-response model of the Communication and Symbolic Behavior Scales Developmental Profile Infant-Toddler Checklist (CSBS-DP-IT) Social Composite score under oral trofinetide in girls and young women with Rett syndrome (Darwish 2024): exponential time course from an estimated baseline, CSBS = BL * exp(RATE * day), with the rate made less negative (less deterioration) by the between-visit average daily trofinetide Cmax. The exposure is a data column (CMAX) that the user supplies, typically from the companion population PK model modellib('Darwish_2025a_trofinetide'); it is 0 for placebo. Additive between-subject variability on the baseline and on the rate; additive residual error. Companion endpoint models from the same paper: modellib('Darwish_2024_trofinetide_rsbq') and modellib('Darwish_2024_trofinetide_rttcomc')."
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
    dosing = "(none; trofinetide exposure enters as the CMAX covariate, not as dosing events)",
    concentration = "(CSBS-DP-IT Social Composite score, points 0-26; the observation csbs is a rating-scale score, not a drug concentration)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Average daily trofinetide Cmax between consecutive efficacy visits",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: each CSBS-DP-IT record carries the average of the daily maximum concentrations since the previous visit, predicted from the individual (empirical Bayes) parameters of the trofinetide population PK model (Darwish 2024 Methods 'Dataset Creation', reference 9; the published version of that model is modellib('Darwish_2025a_trofinetide')). Total (not unbound) whole-blood trofinetide. Set to 0 for placebo records. Enters linearly and uncentred on the rate; the analysis median was 147 ug/mL (Darwish 2024 Results).",
      source_name = "AVGCMAX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 182L,
    n_studies = 1L,
    n_observations = 679L,
    age_range = "5-20 years (median 10.0)",
    weight_range = "13.3-78.2 kg (median 27.95)",
    sex_female_pct = 100,
    race_ethnicity = "not reported",
    disease_state = "Rett syndrome (classic/typical, documented MECP2 mutation)",
    dose_range = "Placebo or weight-banded trofinetide 6, 8, 10 or 12 g BID for 12 weeks (LAVENDER, ACP-2566-003)",
    regions = "not reported",
    notes = "CSBS-DP-IT analysis dataset of Darwish 2024 Table 1 and Results (baseline Social Composite score mean 8.79, SD 3.28, range 2-16). Only LAVENDER contributed CSBS-DP-IT data (Supplementary Table S1). Up to 12 weeks after randomization; time zero is the start of double-blind treatment. Baseline, weight, age and BMI were tested as covariates and none was retained."
  )

  ini({
    # Darwish 2024 Results equations and Table 2 (CSBS-DP-IT block):
    #   CSBS_ij = 8.67 * exp(RATE_i * DAY_ij)
    #   RATE_i  = -0.0016 + 0.00000777 * Cmax_ij
    # RATE is a linear slope of log(CSBS) on time, so it takes the
    # slope_placebo / slope_drug pair.
    e0 <- 8.67
    label("Typical baseline CSBS-DP-IT Social Composite score, in points 0-26; BL (unitless)") # Table 2 CSBS-DP-IT row 'BL Baseline CSBS-DP-IT Social Composite score' = 8.67 (RSE 2.63%)
    slope_placebo <- fixed(-0.0016)
    label("Exponential rate of change of the CSBS-DP-IT Social Composite score without trofinetide; RATE (1/day)") # Table 2 CSBS-DP-IT row 'RATE Rate of change ... for time (1/day)' = -0.00160 FIXED
    slope_drug <- 7.77e-06
    label("Change in the CSBS-DP-IT rate per unit of average daily trofinetide Cmax; slope for AVGCMAX on RATE (1/day/(ug/mL))") # Table 2 CSBS-DP-IT row 'Slope for AVGCMAX on RATE' = 7.77E-06 (RSE 31.7%); equation '0.00000777 x Cmax'

    # Table 2 reports the IIV as SDs of additive etas; variances are squares.
    etae0 ~ 8.7616 # Table 2 CSBS-DP-IT row 'BL' IIV = 2.96 SD (RSE 10.4%); 2.96^2 = 8.7616
    etaslope_placebo ~ 3.9601e-06 # Table 2 CSBS-DP-IT rows 'RATE' IIV = 0.00199 SD (RSE 21.2%), one eta on the whole rate; 0.00199^2

    addSd <- 1.40
    label("Additive residual SD of the CSBS-DP-IT Social Composite score, in points (unitless)") # Table 2 CSBS-DP-IT row 'Additive residual error' = 1.95 (variance, RSE 8.88%) = 1.40 SD
  })
  model({
    # Additive etas (Supplementary Methods 1.1.2).
    bl_i <- e0 + etae0
    slope_i <- slope_placebo + slope_drug * CMAX + etaslope_placebo

    # t is days since the start of double-blind treatment (DAY_ij).
    csbs <- bl_i * exp(slope_i * t)
    csbs ~ add(addSd)
  })
}
