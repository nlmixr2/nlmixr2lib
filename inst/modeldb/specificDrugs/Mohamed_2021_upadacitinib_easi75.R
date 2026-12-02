Mohamed_2021_upadacitinib_easi75 <- function() {
  description <- paste0(
    "Landmark logistic exposure-response model for the probability of an ",
    "EASI-75 response (at least 75% improvement from baseline in the Eczema ",
    "Area and Severity Index) at week 16, with non-responder imputation, in ",
    "adults with moderate-to-severe atopic dermatitis treated with ",
    "extended-release upadacitinib 7.5, 15 or 30 mg once daily or placebo ",
    "in the phase 2b dose-ranging study (NCT02925117; 167 subjects). The ",
    "log-odds is an intercept plus an Emax function of the steady-state ",
    "average plasma concentration CAV (ng/mL), which is 0 for placebo: ",
    "logit P = Int + Emax * CAV / (CAV + EC50). Emax and EC50 were estimated ",
    "on an exponential scale. No covariates were retained, and there is no ",
    "between-subject variability or residual error in the source (Bernoulli ",
    "likelihood, R glm/gnm). The exposure metric came from the empirical ",
    "Bayes estimates of the Nader 2020 upadacitinib population PK model, ",
    "which is not part of this file. Companion models from the same paper: ",
    "Mohamed_2021_upadacitinib_easi90 and Mohamed_2021_upadacitinib_iga01."
  )
  reference <- paste(
    "Mohamed M-EF, Gopalakrishnan S, Teixeira HD, Othman AA.",
    "Exposure-Response Analyses for Upadacitinib Efficacy in Subjects With",
    "Atopic Dermatitis-Analyses of Phase 2b Study to Support Selection of",
    "Phase 3 Doses. J Clin Pharmacol. 2021;61(5):628-635.",
    "doi:10.1002/jcph.1782. Coefficients from Table 3 (EASI-75 block); model",
    "form from the Methods 'Exposure-Response Analyses of Upadacitinib",
    "Efficacy' (Emax link). Exposure source: Nader A, Stodtmann S, Friedel A,",
    "Mohamed MF, Othman AA. J Clin Pharmacol. 2020;60(4):528-539.",
    "doi:10.1002/jcph.1550.",
    sep = " "
  )
  vignette <- "Mohamed_2021_upadacitinib"
  units <- list(
    time = "n/a (static week-16 landmark logistic regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV covariate column)",
    concentration = "prob_easi75 (probability of an EASI-75 response at week 16, 0-1; not a drug concentration)"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-estimated steady-state average upadacitinib plasma concentration over the once-daily dosing interval.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters the logit through Emax * CAV / (CAV + EC50), uncentered, so ",
        "the intercept is the logit at zero exposure (the placebo arm; ",
        "Methods: 'Int refers to the intercept (the logit-transformed ",
        "probability of placebo response)'). Individual values were computed ",
        "from the empirical Bayes PK parameters of the Nader 2020 population ",
        "PK model; supply 0 for placebo. Model-predicted medians (5th-95th ",
        "percentiles) in the phase 2b study (Table 2): 7.8 (4.7-15.7), 13.7 ",
        "(9.5-25.5) and 29.7 (19.2-58.6) ng/mL at 7.5, 15 and 30 mg once daily."
      ),
      source_name = "Cavg"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age.",
      units = "years",
      type = "continuous",
      notes = "Screened on intercept, Emax and EC50 (median-centered linear); not retained (Results: 'None of the covariates investigated remained statistically significant'). Table 1 median 37.0, range 18-75."
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. Table 1: 63 of 167 (38%) female."
    ),
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened; not retained. Table 1 median 76.5, range 45-150."
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian).",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'race (Asian vs non-Asian)'; not retained. Table 1: 38 of 167 (23%) Asian."
    ),
    BSA_AFFECTED_PCT = list(
      description = "Baseline percentage of body surface area affected by atopic dermatitis.",
      units = "%",
      type = "continuous",
      notes = "Screened; not retained. Table 1 median 42.0, range 12-99."
    ),
    T_DIAG_AD = list(
      description = "Baseline atopic dermatitis disease duration.",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained. Table 1 median 23.5, range 0-72 (166 of 167 subjects)."
    ),
    SCORE_EASI = list(
      description = "Baseline Eczema Area and Severity Index score.",
      units = "(score)",
      type = "continuous",
      notes = "Screened; not retained. Table 1 median 26.4, range 16.0-69.6."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 167L,
    n_studies = 1L,
    age_range = "18-75 years (median 37.0; mean 39.9, SD 15.8)",
    weight_range = "45-150 kg (median 76.5; mean 79.2, SD 19.5)",
    sex_female_pct = 38,
    race_ethnicity = c(Asian = 23, `Non-Asian` = 77),
    disease_state = "Moderate-to-severe atopic dermatitis (EASI >= 16, affected body surface area >= 10%, IGA >= 3) with inadequate response to, or medical inadvisability of, topical treatments",
    dose_range = "Placebo or extended-release upadacitinib 7.5, 15 or 30 mg once daily as monotherapy for 16 weeks (1:1:1:1 randomization)",
    regions = "Multinational phase 2b study (NCT02925117)",
    baseline_easi = "median 26.4 (range 16.0-69.6)",
    baseline_bsa_affected_pct = "median 42.0 (range 12-99)",
    notes = "Mohamed 2021 Table 1 (all 167 subjects in the exposure-response analysis). One week-16 record per subject; non-responder imputation (NRI). Logistic regression in R 3.4.1 (glm for linear, gnm for Emax links)."
  )

  ini({
    # Mohamed 2021 Table 3, EASI-75 block. Model form (Methods, Emax model):
    #   logit P(Y = 1) = Int + Emax * Cavg / (Cavg + EC50)
    # Table 3 footnote a: Emax and EC50 'estimated on a transformed exponential
    # scale and the %RSE is given on this scale', so both are log-transformed
    # here; the printed point estimates are on the natural scale.
    logite0 <- -2.43
    label("Logit of the probability of an EASI-75 response at week 16 on placebo (unitless logit)") # Table 3 EASI-75 Intercept = -2.43 (23% RSE; 95% CI -3.5 to -1.35)
    lemax <- log(5.35)
    label("Maximal logit shift of the EASI-75 response probability produced by upadacitinib (unitless logit)") # Table 3 EASI-75 Emax = 5.35 (17% RSE on the exponential scale; 95% CI 3.06 to 9.36)
    lec50 <- log(18.6)
    label("Upadacitinib Cavg producing half of the maximal logit shift (ng/mL)") # Table 3 EASI-75 EC50 = 18.6 ng/mL (26% RSE on the exponential scale; 95% CI 4.28 to 81.1)

    # The source maximises a Bernoulli likelihood on a 0/1 outcome; this
    # placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_easi75 <- fixed(0.001)
    label("Placeholder additive residual SD on prob_easi75; not from the source (unitless)") # not from source; see vignette Assumptions and deviations
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    logit_easi75 <- logite0 + emax * CAV / (CAV + ec50)
    prob_easi75 <- expit(logit_easi75)
    prob_easi75 ~ add(addSd_prob_easi75)
  })
}
