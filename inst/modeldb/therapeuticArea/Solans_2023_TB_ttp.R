Solans_2023_TB_ttp <- function() {
  description <- "Linear mixed-effects model of longitudinal sputum MGIT time to positivity (TTP, days) over 26 weeks of bedaquiline + pretomanid + high-dose linezolid (BPaL) in adults with pulmonary multidrug-resistant or extensively drug-resistant tuberculosis in the Nix-TB trial. TTP rises linearly in time from its value at the start of treatment; both the starting TTP and the slope are estimated separately for three TB-outcome risk groups (quartiles of a risk score from HIV status, sex, BMI and chest-X-ray cavitation). Correlated exponential IIV on the starting TTP and the slope, proportional residual error; observations at or above the 42-day culture limit are right-censored (M3). No drug-exposure term (none was significant)."
  reference <- paste(
    "Solans BP, Imperial MZ, Olugbosi M, Savic RM. Analysis of Dynamic",
    "Efficacy Endpoints of the Nix-TB Trial. Clin Infect Dis.",
    "2023;76(11):1903-1910. doi:10.1093/cid/ciad051.",
    "Estimates from Table 2; model equation and M3 censoring from the",
    "Supplementary Material 'Model Equations'.",
    sep = " "
  )
  vignette <- "Solans_2023_TB_nixtb"
  units <- list(
    time = "day",
    dosing = "(none; no drug-exposure term in the model)",
    concentration = "day (ttp, MGIT time to positivity); no drug concentration"
  )
  covariateData <- list(
    TB_OUTCOME_RISK_LOW = list(
      description = "Low risk of an unfavourable TB outcome (1 = low-risk group, 0 = moderate or high)",
      units = "(binary)",
      type = "binary",
      reference_category = "Not a reference-plus-effect covariate: it selects the low-risk stratum values; moderate risk = both indicators 0",
      notes = "Risk score from baseline HIV status, sex, BMI and cavities on chest X-ray, following Imperial 2018 (Nat Med, doi:10.1038/s41591-018-0224-2) and Imperial 2021 (Am J Respir Crit Care Med, doi:10.1164/rccm.202101-0117OC). Low risk = first quartile of the Nix-TB cohort's risk-score distribution; the score weights and quartile cut-offs are not printed.",
      source_name = "risk group (low)"
    ),
    TB_OUTCOME_RISK_HIGH = list(
      description = "High risk of an unfavourable TB outcome (1 = high-risk group, 0 = low or moderate)",
      units = "(binary)",
      type = "binary",
      reference_category = "Not a reference-plus-effect covariate: it selects the high-risk stratum values; moderate risk = both indicators 0",
      notes = "High risk = fourth quartile of the Nix-TB cohort's risk-score distribution (same score as TB_OUTCOME_RISK_LOW). TB_OUTCOME_RISK_LOW and TB_OUTCOME_RISK_HIGH must not both be 1.",
      source_name = "risk group (high)"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 93L,
    n_studies = 1L,
    age_range = "17-60 years (median 35)",
    weight_range = "29-112 kg (median 55); BMI 12.4-41.1 kg/m^2 (median 19.7)",
    sex_female_pct = 49,
    race_ethnicity = NULL,
    disease_state = "Smear-positive pulmonary tuberculosis with a positive baseline culture: extensively drug-resistant (67%) or multidrug-resistant (33%, treatment-intolerant or non-responsive). HIV-positive 47%; cavities on chest X-ray in 85% (unilateral 43%, bilateral 42%).",
    dose_range = "Bedaquiline 400 mg once daily for 2 weeks then 200 mg three times weekly for 24 weeks, pretomanid 200 mg daily and linezolid 1200 mg daily for 26 weeks (linezolid reduced or interrupted for adverse events at the investigators' discretion). No exposure term in the model.",
    regions = "South Africa (Nix-TB, NCT02333799)",
    notes = "Solans 2023 Results 'Patient Population' and Table 1: 93 of the 109 Nix-TB participants (85%) had a positive baseline culture and were analysed. Sputum cultured in MGIT at baseline, weeks 1, 2, 4, 6 and 8, then monthly to week 26; TTP censored at 42 days (negative culture). Risk groups are quartiles of the cohort's risk score, so about 25% low, 50% moderate and 25% high."
  )
  paper_specific_parameters <- c("lttp_slope_risk_low", "lttp_slope_risk_moderate", "lttp_slope_risk_high")

  ini({
    # Table 2, 'TTP model'. Time in days, TTP in days. Each risk group has its
    # own starting TTP and slope; the IIV is shared across groups.
    lrbase_ttp_risk_low <- log(25.81); label("Typical TTP at the start of treatment, low-risk group (day)") # Table 2 'Baseline low risk, days 25.81 (23.87) [16.44-41.35]'
    lrbase_ttp_risk_moderate <- log(15.53); label("Typical TTP at the start of treatment, moderate-risk group (day)") # Table 2 'Baseline moderate risk, days 15.53 (14.15) [11.73-20.63]'
    lrbase_ttp_risk_high <- log(11.11); label("Typical TTP at the start of treatment, high-risk group (day)") # Table 2 'Baseline high risk, days 11.11 (19.58) [7.90-16.10]'
    lttp_slope_risk_low <- log(1.75); label("Typical linear rate of TTP rise, low-risk group; day of TTP per day of treatment (day/day)") # Table 2 'Slope low risk, days-1 1.75 (23.18) [1.18-2.78]'
    lttp_slope_risk_moderate <- log(1.13); label("Typical linear rate of TTP rise, moderate-risk group; day of TTP per day of treatment (day/day)") # Table 2 'Slope moderate risk, days-1 1.13 (13.81) [.89-1.53]'
    lttp_slope_risk_high <- log(1.00); label("Typical linear rate of TTP rise, high-risk group; day of TTP per day of treatment (day/day)") # Table 2 'Slope high risk, days-1 1.00 (18.92) [.69-1.45]'
    # IIV as CV% (Table 2 footnote), converted with log(1 + CV^2);
    # covariance = correlation * sqrt(var1 * var2).
    etalrbase_ttp + etalttp_slope ~ c(
      log(1 + 0.7979^2),
      0.6785 * sqrt(log(1 + 0.7979^2) * log(1 + 0.6361^2)),
      log(1 + 0.6361^2)
    ) # Table 2 IIV 'Baseline 79.79 (23.81)', 'Slope 63.61 (36.11)', 'Correlation baseline-slope 67.85 (24.06)'
    propSd <- 0.25; label("Proportional residual error (fraction)") # Table 2 'RUV .25 (7.19) [.21-.28]', footnote 'modeled as proportional error'
  })
  model({
    risk_moderate <- 1 - TB_OUTCOME_RISK_LOW - TB_OUTCOME_RISK_HIGH

    rbase_ttp <- exp(
      lrbase_ttp_risk_low * TB_OUTCOME_RISK_LOW +
        lrbase_ttp_risk_moderate * risk_moderate +
        lrbase_ttp_risk_high * TB_OUTCOME_RISK_HIGH +
        etalrbase_ttp
    )
    ttp_slope <- exp(
      lttp_slope_risk_low * TB_OUTCOME_RISK_LOW +
        lttp_slope_risk_moderate * risk_moderate +
        lttp_slope_risk_high * TB_OUTCOME_RISK_HIGH +
        etalttp_slope
    )

    # Supplementary 'Model Equations': TTP = BASE + ALPHA * t (printed with a
    # stray 'dt'; the text calls it a mixed-effects linear model).
    ttp <- rbase_ttp + ttp_slope * t

    # Fitted with M3 right-censoring at the 42-day MGIT limit: when
    # estimating, give culture-negative records DV = 42 and CENS = -1.
    ttp ~ prop(propSd)
  })
}
