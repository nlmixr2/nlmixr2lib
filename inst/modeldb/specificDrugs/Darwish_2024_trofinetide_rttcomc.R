Darwish_2024_trofinetide_rttcomc <- function() {
  description <- "Exposure-response proportional-odds (cumulative-logit) model of the Rett Syndrome Clinician Rating of Ability to Communicate Choices (RTT-COMC, 0-7, lower is better) under oral trofinetide in girls and young women with Rett syndrome (Darwish 2024). Six ordered categories (score 0-1, 2, 3, 4, 5, 6-7); logit P(score <= m) is the running sum of the thresholds plus a drug term exp(0.00366 * Cmax) plus a subject eta, so higher between-visit average daily trofinetide Cmax raises the probability of lower (better) scores. The drug term equals 1, not 0, at Cmax = 0, as printed. The exposure is a data column (CMAX) that the user supplies, typically from the companion population PK model modellib('Darwish_2025a_trofinetide'); it is 0 for placebo. The eta SD is large (4.20 on the logit), so the population-averaged (marginal) probabilities the paper plots differ from the typical-subject (eta = 0) probabilities. Companion endpoint models from the same paper: modellib('Darwish_2024_trofinetide_rsbq') and modellib('Darwish_2024_trofinetide_csbs')."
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
    concentration = "(ordinal RTT-COMC score; the observation rttcomc is a category 1-6 (score 0-1, 2, 3, 4, 5, 6-7) and the outputs p0-p5 are category probabilities, not a drug concentration)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Average daily trofinetide Cmax between consecutive efficacy visits",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying: each RTT-COMC record carries the average of the daily maximum concentrations since the previous visit, predicted from the individual (empirical Bayes) parameters of the trofinetide population PK model (Darwish 2024 Methods 'Dataset Creation', reference 9; the published version of that model is modellib('Darwish_2025a_trofinetide')). Total (not unbound) whole-blood trofinetide. Set to 0 for placebo records. Enters the cumulative logit as exp(0.00366 * CMAX); the analysis range was 0-270 ug/mL with median 147 ug/mL (Darwish 2024 Results).",
      source_name = "AVGCMAX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 181L,
    n_studies = 1L,
    n_observations = 672L,
    age_range = "5-20 years (median 10.0)",
    weight_range = "13.3-78.2 kg (median 27.9)",
    sex_female_pct = 100,
    race_ethnicity = "not reported",
    disease_state = "Rett syndrome (classic/typical, documented MECP2 mutation)",
    dose_range = "Placebo or weight-banded trofinetide 6, 8, 10 or 12 g BID for 12 weeks (LAVENDER, ACP-2566-003)",
    regions = "not reported",
    notes = "RTT-COMC analysis dataset of Darwish 2024 Table 1 and Results (baseline score mean 3.4, SD 1.7, range 1-7). Only LAVENDER contributed RTT-COMC data (Supplementary Table S1). Age, weight, BMI and baseline score were tested as covariates and none was retained."
  )

  ini({
    # Darwish 2024 Results equations and Table 2 (RTT-COMC block):
    #   logit[P(RTT-COMC_ij <= m)] = sum_{k=1}^{m} B_k + f_drug_ij + eta_i
    #   f_drug_ij = exp(0.00366 * Cmax_ij)
    # B_1 (LG01) is the cumulative logit of the lowest category (score 0 or
    # 1); LG2-LG5 step it to P(score <= 2) ... P(score <= 5). The top
    # category is score 6 or 7 (Figure 6 legend 'P(RTT-COMC <= 6/7)' = 100%).
    logite0 <- -5.07
    label("Cumulative logit of P(RTT-COMC score <= 1) before the drug term; LG01 (unitless)") # Table 2 RTT-COMC row 'LG01 Intercept for RTT-COMC score = 0 or 1 (logit)' = -5.07 (RSE 7.97%)
    logitstep1 <- 1.99
    label("Increment from the logit of P(score <= 1) to the logit of P(score <= 2); LG2 (unitless)") # Table 2 RTT-COMC row 'LG2 Intercept for RTT-COMC score = 2 (logit)' = 1.99 (RSE 10.3%)
    logitstep2 <- 1.96
    label("Increment from the logit of P(score <= 2) to the logit of P(score <= 3); LG3 (unitless)") # Table 2 RTT-COMC row 'LG3 Intercept for RTT-COMC score = 3 (logit)' = 1.96 (RSE 9.34%)
    logitstep3 <- 2.72
    label("Increment from the logit of P(score <= 3) to the logit of P(score <= 4); LG4 (unitless)") # Table 2 RTT-COMC row 'LG4 Intercept for RTT-COMC score = 4 (logit)' = 2.72 (RSE 7.76%)
    logitstep4 <- 3.55
    label("Increment from the logit of P(score <= 4) to the logit of P(score <= 5); LG5 (unitless)") # Table 2 RTT-COMC row 'LG5 Intercept for RTT-COMC score = 5 (logit)' = 3.55 (RSE 9.51%)
    cov_cmax_rttcomc <- 0.00366
    label("Exponent of the drug term exp(theta * Cmax) on the cumulative logit; RATE (1/(ug/mL))") # Table 2 RTT-COMC row 'RATE Exponent for AVGCMAX' = 0.00366 (RSE 25.3%); equation 'f_drug = e^(0.00366 x Cmax)'

    # One additive eta on the logit shared by every threshold ('overall
    # IIV', Table 2 footnote); Table 2 gives its SD.
    etalogite0 ~ 17.64 # Table 2 RTT-COMC rows IIV = 4.20 SD (RSE 15.6%, shrinkage 9.2%); 4.20^2 = 17.64
  })
  model({
    # Drug term as printed: exp(0) = 1 at Cmax = 0, so placebo carries a
    # unit shift on every cumulative logit.
    fdrug <- exp(cov_cmax_rttcomc * CMAX)
    lp <- logite0 + fdrug + etalogite0

    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + logitstep1 + logitstep2)
    pcum3 <- expit(lp + logitstep1 + logitstep2 + logitstep3)
    pcum4 <- expit(lp + logitstep1 + logitstep2 + logitstep3 + logitstep4)

    # Per-category probabilities: p0 = score 0-1, p1 = 2, p2 = 3, p3 = 4,
    # p4 = 5, p5 = 6-7.
    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- pcum4 - pcum3
    p5 <- 1 - pcum4

    # rxode2 ordinal endpoint: simulated category k carries probability
    # p(k-1), so k = 1 is score 0-1, k = 2..5 is score k, k = 6 is 6-7.
    rttcomc ~ c(p0, p1, p2, p3, p4)
  })
}
