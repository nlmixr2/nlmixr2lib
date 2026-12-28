Schmith_2015_alitretinoin_pga <- function() {
  description <- "Longitudinal proportional-odds (cumulative-logit) model of the 5-point Physician's Global Assessment (PGA; 1 = clear, 2 = almost clear, 3 = mild, 4 = moderate, 5 = severe) of chronic hand eczema during and after once-daily oral alitretinoin or placebo (Schmith 2015). Treatment phase (t <= T_TRT): the cumulative logits of P(PGA <= k) are four thresholds plus an asymptotic placebo effect 7.69 * (1 - exp(-0.0401 * t)), a drug effect linear in daily dose times time, and additive covariate terms for baseline PGA (1.25^PGA), baseline mTLSS, duration of the present episode, age and a short (2-4 week or 4-8 week) topical-corticosteroid run-in. Post-treatment phase (t > T_TRT): the same thresholds and the carried placebo plateau plus terms for the PGA at end of treatment (0.674^PGA), treatment duration, age and a placebo- or active-specific linear slope in time since the last dose. A separate additive logit-scale eta per phase. Days. No pharmacokinetic model: the daily dose is a covariate."
  reference <- paste(
    "Schmith GD, Singh R, Gomeni R, Graff O, Hamedani AG, Troughton JS, Learned SM.",
    "Use of Longitudinal Dose-Response Modeling to Support the Efficacy and",
    "Tolerability of Alitretinoin in Severe Refractory Chronic Hand Eczema (CHE).",
    "CPT Pharmacometrics Syst Pharmacol. 2015;4(4):255-262.",
    "doi:10.1002/psp4.24.",
    sep = " "
  )
  vignette <- "Schmith_2015_alitretinoin_che"
  paper_specific_parameters <- c(
    "lkpbo"
  )

  units <- list(
    time = "day",
    dosing = "(none; the alitretinoin daily dose enters as the DOSE_ALITRETINOIN_MG covariate in mg once daily, not as dosing events)",
    concentration = "(ordinal PGA score 1-5; the observation pga is a clinical grade and the outputs p1-p5 are the probabilities of each grade, not a drug concentration)"
  )
  covariateData <- list(
    DOSE_ALITRETINOIN_MG = list(
      description = "Once-daily oral alitretinoin dose of the treatment arm",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "0 for placebo. Phase III doses 10 and 30 mg once daily; the clinical trial simulations also used 20 and 40 mg (Schmith 2015 Methods). Treatment phase: logit term 0.000428 * DOSE * t. Post-treatment phase: DOSE > 0 selects the active-arm slope.",
      source_name = "Dose group"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Additive logit term (AGE / 49)^1.45 in both phases; 49 years is the median (Figure S3).",
      source_name = "AGE"
    ),
    PGA_CHE_BL = list(
      description = "Baseline Physician's Global Assessment of chronic hand eczema, 5-point scale (1 = clear ... 5 = severe)",
      units = "(score)",
      type = "count",
      reference_category = NULL,
      notes = "Treatment-phase additive logit term 1.25^PGA_CHE_BL (Figure S3 'theta(12)^Baseline PGA score'). All subjects in BAP00089 and BAP01346 had PGA 5; BAP00091 subjects 3-5 (Results 'Disease severity').",
      source_name = "Baseline PGA score"
    ),
    MTLSS_BL = list(
      description = "Baseline modified Total Lesion Symptom Score excluding the pruritus/pain item",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Treatment-phase additive logit term -1.67 * MTLSS_BL / 12, 12 being the median (Figure S3). Percentiles 5th/25th/75th/95th = 8/11/14/16 (Table S4).",
      source_name = "Baseline mTLSS (minus pruritus/pain)"
    ),
    T_CHE_EPISODE = list(
      description = "Duration of the present episode of chronic hand eczema at baseline",
      units = "month",
      type = "continuous",
      reference_category = NULL,
      notes = "Treatment-phase additive logit term -0.0313 * T_CHE_EPISODE / 8.48, 8.48 being the median (Figure S3). The unit is read from Table S5, whose 5th/25th/75th/95th percentiles are 1/4/26/200 months.",
      source_name = "duration of present condition"
    ),
    RUNIN_TCS_2WK = list(
      description = "Potent-topical-corticosteroid run-in of about 2 weeks (2 to <4 weeks) before randomisation (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no run-in or a run-in longer than 8 weeks)",
      notes = "Treatment-phase additive logit shift -1.27 (Figure S3 theta(16)); n = 42 (Results 'Run-in period'). Mutually exclusive with RUNIN_TCS_4TO8WK.",
      source_name = "RUN (run-in category)"
    ),
    RUNIN_TCS_4TO8WK = list(
      description = "Potent-topical-corticosteroid run-in of 4-8 weeks before randomisation (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no run-in or a run-in longer than 8 weeks)",
      notes = "Treatment-phase additive logit shift -0.399 (Figure S3 theta(17)); n = 130 (Results 'Run-in period'). Mutually exclusive with RUNIN_TCS_2WK.",
      source_name = "RUN (run-in category)"
    ),
    T_TRT = list(
      description = "Duration of alitretinoin or placebo treatment received",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Sets the phase: t <= T_TRT is the treatment phase and t > T_TRT the post-treatment phase, with t - T_TRT the time since the last dose. Post-treatment additive logit term (T_TRT / 167)^0.547, 167 days being the median (Figure S3). For a treatment-phase-only simulation set it at or beyond the last observation time.",
      source_name = "treatment duration"
    ),
    PGA_EOT = list(
      description = "PGA score of chronic hand eczema at the end of treatment (1-5)",
      units = "(score)",
      type = "count",
      reference_category = NULL,
      notes = "Post-treatment additive logit term 0.674^PGA_EOT (Figure S3 theta(9)); read only when t > T_TRT. In the source data post-treatment PGA was collected in responders (PGA_EOT = 1 or 2) only.",
      source_name = "PGA score at end of treatment"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 1442L,
    n_studies = 3L,
    n_observations = 12196L,
    age_range = "17-81 years (126 subjects >= 65 years); median 49 years",
    weight_range = "42.8-169 kg",
    bmi_range = "14.8-58.4 kg/m^2",
    sex_female_pct = 44,
    race_ethnicity = "not reported",
    disease_state = "severe chronic hand eczema (CHE) refractory to potent topical corticosteroids; about 66% with severe pruritus/pain at baseline",
    dose_range = "alitretinoin 10 or 30 mg once daily or placebo for 12-24 weeks, with up to 24 weeks of post-treatment follow-up in responders",
    regions = "North America and Europe",
    renal_function = "normal or mild/moderate impairment (523 mild, 108 moderate by creatinine clearance)",
    notes = "Schmith 2015 Results ('Efficacy LDR analysis') and Figure 1: phase III studies BAP00089, BAP00091 (double-blind retreatment part A) and BAP01346. The model was developed on a random 70% model-development subset and validated on the remaining 30%. Run-in: none 737, 2-4 weeks 42, 4-8 weeks 130, 8-12 weeks 65, >= 12 weeks 43 subjects."
  )
  ini({
    # Table S3 (logit scale) with the model of Figure S3:
    #   LGk = PEFFk + VARA + BLM + TLS + DUR + BLPT + TREFF + AGEFF + DRUG + RUN
    #   Pk = expit(LGk) = P(PGA <= k), k = 1..4.
    # The four 'baseline intercepts' are the threshold for PGA <= 1 and the
    # increments to the next thresholds (2.28, 2.01, 2.75 must be increments:
    # read as absolute thresholds they would not be ordered).
    logite0 <- -14.6
    label("Cumulative logit of P(PGA <= 1) without placebo, drug or covariate terms (unitless)") # Table S3 baseline intercept '=1' = -14.6 (RSE 2.4%)
    logitstep1 <- 2.28
    label("Increment from the logit of P(PGA <= 1) to the logit of P(PGA <= 2) (unitless)") # Table S3 baseline intercept '=2' = 2.28 (RSE 3.4%)
    logitstep2 <- 2.01
    label("Increment from the logit of P(PGA <= 2) to the logit of P(PGA <= 3) (unitless)") # Table S3 baseline intercept '=3' = 2.01 (RSE 3%)
    logitstep3 <- 2.75
    label("Increment from the logit of P(PGA <= 3) to the logit of P(PGA <= 4) (unitless)") # Table S3 baseline intercept '=4' = 2.75 (RSE 2.7%)

    # Placebo effect AA * (1 - exp(-gamma * t)), t = days since first dose
    lpmax <- log(7.69)
    label("Maximal placebo effect on the cumulative logits; AA (unitless)") # Table S3 'Placebo effect Intercept' = 7.69 (RSE 3.6%)
    lkpbo <- log(0.0401)
    label("Placebo-onset rate constant; gamma (1/day)") # Table S3 'Placebo effect slope related to time' = 0.0401 (RSE 5.3%)

    # Drug and post-treatment time slopes
    slope_drug <- 0.000428
    label("Treatment-phase drug slope on the logits per mg of daily dose per day; theta(8) (1/(mg*day))") # Table S3 'Dose-related slope (during treatment phase)' = 0.000428 (RSE 10.9%)
    slope_placebo_post <- -0.000278
    label("Post-treatment slope on the logits per day since the last dose, placebo arm; theta(7) (1/day)") # Table S3 'Placebo slope (post treatment)' = -0.000278 (RSE 51.4%)
    slope_drug_post <- 0.000883
    label("Post-treatment slope on the logits per day since the last dose, alitretinoin arms; theta(11) (1/day)") # Table S3 'Active slope (post treatment)' = 0.000883 (RSE 14.3%)

    # Covariate terms (each added to every cumulative logit)
    cov_pga_che_bl_pga <- 1.25
    label("Base of the treatment-phase baseline-PGA term e^PGA_CHE_BL; theta(12) (unitless)") # Table S3 'Baseline PGA' = 1.25 (RSE 2.4%)
    cov_mtlss_bl_pga <- -1.67
    label("Treatment-phase logit coefficient of MTLSS_BL / 12; theta(13) (unitless)") # Table S3 'Baseline TLSS (-pruritus/pain)' = -1.67 (RSE 21.1%)
    cov_t_che_episode_pga <- -0.0313
    label("Treatment-phase logit coefficient of T_CHE_EPISODE / 8.48 months; theta(14) (unitless)") # Table S3 'Duration of present illness slope' = -0.0313 (RSE 24.6%)
    cov_age_pga <- 1.45
    label("Exponent of the age term (AGE / 49)^e on the logits, both phases; theta(15) (unitless)") # Table S3 'Age related slope' = 1.45 (RSE 21.1%)
    cov_runin_tcs_2wk_pga <- -1.27
    label("Treatment-phase logit shift for a 2-4 week corticosteroid run-in; theta(16) (unitless)") # Table S3 'Run-in of 2 weeks' = -1.27 (RSE 41.8%)
    cov_runin_tcs_4to8wk_pga <- -0.399
    label("Treatment-phase logit shift for a 4-8 week corticosteroid run-in; theta(17) (unitless)") # Table S3 'Run-in of 4-8 weeks' = -0.399 (RSE 51.2%)
    cov_pga_eot_pga <- 0.674
    label("Base of the post-treatment end-of-treatment-PGA term e^PGA_EOT; theta(9) (unitless)") # Table S3 'PGA at EOT- related slope (post treatment)' = 0.674 (RSE 0.9%)
    cov_t_trt_pga <- 0.547
    label("Exponent of the post-treatment term (T_TRT / 167 days)^e; theta(10) (unitless)") # Table S3 'Treatment duration slope' = 0.547 (RSE 67.3%)

    # Table S3 'Variability during Treatment Phase' 206.2 and 'during
    # Post-treatment' 259.2, read as 100 * SD of the additive logit eta
    # (variances 2.062^2 and 2.592^2). Read as variances, the response rates
    # of Table 1 cannot be reproduced (see the vignette).
    etalogite0 ~ 4.251844 # Table S3 'Variability during Treatment Phase' 206.2 -> SD 2.062
    etalogite0_post ~ 6.718464 # Table S3 'Variability during Post-treatment' 259.2 -> SD 2.592
  })
  model({
    pmax <- exp(lpmax)
    kpbo <- exp(lkpbo)
    # Phase: treatment while t <= T_TRT, then post-treatment with time since
    # the last dose t - T_TRT.
    post <- 0
    if (t > T_TRT) {
      post <- 1
    }
    active <- 0
    if (DOSE_ALITRETINOIN_MG > 0) {
      active <- 1
    }
    tpost <- (t - T_TRT) * post

    # Placebo effect AA * (1 - exp(-gamma * t)); t is time since the first
    # dose, so the plateau carries into the post-treatment phase.
    placebo_eff <- pmax * (1 - exp(-kpbo * t))
    agef <- (AGE / 49)^cov_age_pga

    # Treatment phase (Figure S3): BLM + TLS + DUR + AGEFF + DRUG + RUN + eta
    lp_trt <- cov_pga_che_bl_pga^PGA_CHE_BL +
      cov_mtlss_bl_pga * MTLSS_BL / 12 +
      cov_t_che_episode_pga * T_CHE_EPISODE / 8.48 +
      agef +
      slope_drug * DOSE_ALITRETINOIN_MG * t +
      cov_runin_tcs_2wk_pga * RUNIN_TCS_2WK +
      cov_runin_tcs_4to8wk_pga * RUNIN_TCS_4TO8WK +
      etalogite0
    # Post-treatment phase (Figure S3): BLPT + TREFF + AGEFF + slope * time
    # since the last dose + eta
    lp_post <- cov_pga_eot_pga^PGA_EOT +
      (T_TRT / 167)^cov_t_trt_pga +
      agef +
      (slope_placebo_post * (1 - active) + slope_drug_post * active) * tpost +
      etalogite0_post

    lp <- logite0 + placebo_eff + lp_trt * (1 - post) + lp_post * post
    pcum1 <- expit(lp)
    pcum2 <- expit(lp + logitstep1)
    pcum3 <- expit(lp + logitstep1 + logitstep2)
    pcum4 <- expit(lp + logitstep1 + logitstep2 + logitstep3)
    p1 <- pcum1
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- pcum4 - pcum3
    p5 <- 1 - pcum4
    # rxode2 ordinal endpoint: simulated category k is PGA score k (1-5).
    pga ~ c(p1, p2, p3, p4)
  })
}
