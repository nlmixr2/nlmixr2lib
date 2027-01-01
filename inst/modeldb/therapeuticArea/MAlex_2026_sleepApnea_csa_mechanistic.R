MAlex_2026_sleepApnea_csa_mechanistic <- function() {
  description <- paste0(
    "Static logistic classification model for the probability that sleep ",
    "apnea in a patient with heart failure and reduced ejection fraction is ",
    "predominantly central (CSA) rather than obstructive (OSA), from the five ",
    "mechanistic polysomnographic endotypic traits (M Alex 2026, the ",
    "'mechanistic model', n = 122 LOFT-HF screening participants, 84 CSA / 38 ",
    "OSA). Pr(CSA) = expit(logit_ref + sum of coefficient x trait), with loop ",
    "gain (LGn), muscle compensation (clipped to -25..125 %), and transformed ",
    "passive collapsibility (Vpassive), arousal threshold and ventilatory ",
    "response to arousal; the clipping and square-root transformations of ",
    "Supplementary Table S4 are applied inside model(), so the covariate ",
    "columns carry the untransformed trait values. There is no drug, no dose ",
    "and no time axis. The regression was fitted with inverse-probability ",
    "weighting so CSA and OSA contributed equally, so the intercept describes ",
    "a balanced (1:1) prevalence, not the 69 % CSA of the analysis cohort. The ",
    "published decision threshold for predicted CSA is Pr(CSA) > 0.42. See ",
    "MAlex_2026_sleepApnea_csa_final for the model that adds three novel traits."
  )
  reference <- paste(
    "M Alex R, Javaheri S, Khayat R, Fang JC, Majid R, Patel SR, Parthasarathy S,",
    "Edwards BA, Landry S, Thomson L, Gell LK, Mann DL, Op de Beeck S, Wellman A,",
    "Vader J, Chi L, Teodorescu M, Johnson MR, Zee PC, Badr MS, Mehra R, Shah N,",
    "Mokhlesi B, Lewis EF, Abraham WT, Redline S, Sands SA.",
    "Physiological characteristics of central versus obstructive sleep apnea in",
    "patients with heart failure. Sleep. 2026;49(12):zsag202.",
    "doi:10.1093/sleep/zsag202. PMCID PMC13855205.",
    sep = " "
  )
  vignette <- "MAlex_2026_sleepApnea_csa"

  units <- list(
    time = "n/a (static classification model; no time dimension)",
    dosing = "n/a (no dose events; every input arrives as a covariate column)",
    concentration = "n/a; prob_central_sleep_apnea is a probability (0-1)"
  )

  covariateData <- list(
    SLEEP_LOOP_GAIN = list(
      description = "Ventilatory-control loop gain (LGn) estimated from the nasal-pressure ventilation signal during non-REM sleep",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplementary Table S4 'LGn: Loop gain'. Enters untransformed. Table 1 median [IQR] 0.57 [0.46-0.72] overall, 0.65 [0.48-0.79] CSA, 0.48 [0.42-0.57] OSA.",
      source_name = "LGn"
    ),
    SLEEP_MUSCLE_COMPENSATION = list(
      description = "Upper-airway muscle compensation: ventilation at eupneic drive under active minus passive conditions (Vactive - Vpassive)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilation. Supplementary Table S4 'Vcomp: Compensation (limited to values between -25% and +125%)'. The clipping is applied in model(). Table 1 median [IQR] 14.0 [4.9-33.4] %.",
      source_name = "Vcomp"
    ),
    SLEEP_VENTILATION_PASSIVE = list(
      description = "Pharyngeal collapsibility expressed as ventilation at eupneic ventilatory drive under passive (minimal muscle activity) conditions (Vpassive); higher values mean a less collapsible airway",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilation. Untransformed Vpassive. Supplementary Table S4 'VpassiveT: measure of collapsibility (transformed by clipping values above 100 then y = 100[1 - (1 - x/100)^0.5])'; the transformation is applied in model(). The Table 1 summaries (77.8 [68.5-83.7]) are on the transformed scale (Supplementary Table S1 footnote).",
      source_name = "Vpassive"
    ),
    SLEEP_AROUSAL_THRESHOLD = list(
      description = "Respiratory arousal threshold: the ventilatory drive at which arousal from sleep occurs",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilatory drive. Untransformed arousal threshold. Supplementary Table S4 'ArThresT: arousal threshold (transformed by clipping values below 100 then y = 100[1 + (x/100 - 1)^0.5])'; the transformation is applied in model(). The Table 1 summaries (143.5 [124.7-167.7]) are on the transformed scale.",
      source_name = "ArThres"
    ),
    SLEEP_VENTILATORY_RESPONSE_AROUSAL = list(
      description = "Ventilatory response to arousal: the rise in ventilation that accompanies an arousal from sleep",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilation. Untransformed VRA. Supplementary Table S4 'VRAT: ventilatory response to arousal (transformed using y = 100[x/100]^0.5)'; the transformation is applied in model(). The Table 1 summaries (56.0 [41.5-75.1]) are on the transformed scale.",
      source_name = "VRA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 122L,
    n_studies = 1L,
    n_observations = "122 binary CSA/OSA classifications, one per patient (one home sleep study each)",
    age_range = "mean 61.7 (SD 11.1) years",
    weight_range = "BMI median 30.5 [IQR 26.0-36.0] kg/m^2",
    sex_female_pct = 27.9,
    race_ethnicity = "Black 30, White 86, other 6 (Table 1)",
    disease_state = "Heart failure with reduced left ventricular ejection fraction (LVEF <= 50 %; median 27.5 %), NYHA class II-IV, untreated sleep apnea with AHI (3 % desaturation or arousal) > 15 events/h; 84 predominant CSA (> 50 % central or mixed events), 38 OSA; Cheyne-Stokes breathing in 87.7 %",
    dose_range = "n/a (no drug)",
    regions = "United States and Canada (LOFT-HF, NCT03745898, screening home sleep studies)",
    notes = "Outcome 1 = predominant CSA by expert-annotated home sleep study, 0 = OSA (Materials and methods). Traits from non-REM sleep for the mechanistic traits. Logistic regression with inverse-probability weighting for the 84:38 class imbalance (Supplementary Methods 3)."
  )

  ini({
    # Supplementary Table S4, 'Mechanistic Model':
    # logit (CSA) = 5.08 + 7.91 x LGn + 0.0326 x Vcomp - 0.0205 x VpassiveT
    #               - 0.0623 x ArThresT + 0.0098 x VRAT
    # The odds ratios per SD of Table 3 (mechanistic model column) carry
    # the same signs: Vpassive 0.6 (< 1, negative coefficient) and
    # arousal threshold reported per SD DECREASE '(-)' (negative
    # coefficient). No standard errors are printed for the coefficients
    # and there is no random effect (one record per patient).
    logit_ref <- 5.08; label("Logit of predominant CSA with every transformed trait at zero (unitless)") # Supplementary Table S4, Mechanistic Model, intercept 5.08
    cov_sleep_loop_gain_csa <- 7.91; label("Log-odds of CSA per unit loop gain LGn (unitless)") # Supplementary Table S4, Mechanistic Model, 7.91 x LGn
    cov_sleep_muscle_compensation_csa <- 0.0326; label("Log-odds of CSA per percentage point of muscle compensation (1/%)") # Supplementary Table S4, Mechanistic Model, 0.0326 x Vcomp
    cov_sleep_ventilation_passive_csa <- -0.0205; label("Log-odds of CSA per percentage point of transformed Vpassive (1/%)") # Supplementary Table S4, Mechanistic Model, -0.0205 x VpassiveT
    cov_sleep_arousal_threshold_csa <- -0.0623; label("Log-odds of CSA per percentage point of transformed arousal threshold (1/%)") # Supplementary Table S4, Mechanistic Model, -0.0623 x ArThresT
    cov_sleep_ventilatory_response_arousal_csa <- 0.0098; label("Log-odds of CSA per percentage point of transformed ventilatory response to arousal (1/%)") # Supplementary Table S4, Mechanistic Model, 0.0098 x VRAT

    # The source likelihood is Bernoulli, so there is no residual error
    # to transcribe; rxode2 needs an error model on the output, so the
    # deterministic probability carries a tiny placeholder additive SD
    # (as Komatsu_2016_penicillinG_clinical_success.R).
    addSd_prob_central_sleep_apnea <- fixed(0.001); label("Placeholder additive residual SD on the CSA probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Supplementary Table S4 footnote transformations.
    # Compensation is limited to -25 % .. +125 %.
    comp_clip <- SLEEP_MUSCLE_COMPENSATION
    if (SLEEP_MUSCLE_COMPENSATION < -25) comp_clip <- -25
    if (SLEEP_MUSCLE_COMPENSATION > 125) comp_clip <- 125
    # Vpassive is clipped above 100, then y = 100 * (1 - (1 - x/100)^0.5).
    vpassive_clip <- SLEEP_VENTILATION_PASSIVE
    if (SLEEP_VENTILATION_PASSIVE > 100) vpassive_clip <- 100
    vpassive_t <- 100 * (1 - (1 - vpassive_clip / 100)^0.5)
    # Arousal threshold is clipped below 100, then y = 100 * (1 + (x/100 - 1)^0.5).
    arthres_clip <- SLEEP_AROUSAL_THRESHOLD
    if (SLEEP_AROUSAL_THRESHOLD < 100) arthres_clip <- 100
    arthres_t <- 100 * (1 + (arthres_clip / 100 - 1)^0.5)
    # Ventilatory response to arousal: y = 100 * (x/100)^0.5.
    vra_t <- 100 * (SLEEP_VENTILATORY_RESPONSE_AROUSAL / 100)^0.5

    logit_central_sleep_apnea <- logit_ref +
      cov_sleep_loop_gain_csa * SLEEP_LOOP_GAIN +
      cov_sleep_muscle_compensation_csa * comp_clip +
      cov_sleep_ventilation_passive_csa * vpassive_t +
      cov_sleep_arousal_threshold_csa * arthres_t +
      cov_sleep_ventilatory_response_arousal_csa * vra_t
    prob_central_sleep_apnea <- expit(logit_central_sleep_apnea)

    # Deterministic probability of predominant CSA; predicted CSA when
    # prob_central_sleep_apnea > 0.42 (Supplementary Table S4 footnote).
    prob_central_sleep_apnea ~ add(addSd_prob_central_sleep_apnea)
  })
}
