MAlex_2026_sleepApnea_csa_final <- function() {
  description <- paste0(
    "Static logistic classification model for the probability that sleep ",
    "apnea in a patient with heart failure and reduced ejection fraction is ",
    "predominantly central (CSA) rather than obstructive (OSA) (M Alex 2026, ",
    "the parsimonious 'final model', n = 122 LOFT-HF screening participants, ",
    "84 CSA / 38 OSA; ROC-AUC 0.88). It adds three novel polysomnographic ",
    "traits to the five mechanistic traits of ",
    "MAlex_2026_sleepApnea_csa_mechanistic: event-related ventilatory drive ",
    "reduction, event periodicity (coefficient of variation of event cycle ",
    "length, as a fraction) and the median flow:drive ratio (inverse flow ",
    "limitation). Pr(CSA) = expit(logit_ref + sum of coefficient x trait); ",
    "the clipping and square-root transformations of Supplementary Table S4 ",
    "are applied inside model(), so the covariate columns carry the ",
    "untransformed trait values. There is no drug, no dose and no time axis. ",
    "The regression was fitted with inverse-probability weighting so CSA and ",
    "OSA contributed equally, so the intercept describes a balanced (1:1) ",
    "prevalence. The published decision threshold for predicted CSA is ",
    "Pr(CSA) > 0.48; the paper also uses 0.75 as a stricter threshold."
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
      notes = "Supplementary Table S4 'LGn: Loop gain'. Enters untransformed. Table 1 median [IQR] 0.57 [0.46-0.72] overall.",
      source_name = "LGn"
    ),
    SLEEP_MUSCLE_COMPENSATION = list(
      description = "Upper-airway muscle compensation: ventilation at eupneic drive under active minus passive conditions (Vactive - Vpassive)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilation. Supplementary Table S4 'Vcomp: Compensation (limited to values between -25% and +125%)'. The clipping is applied in model().",
      source_name = "Vcomp"
    ),
    SLEEP_VENTILATION_PASSIVE = list(
      description = "Pharyngeal collapsibility expressed as ventilation at eupneic ventilatory drive under passive conditions (Vpassive); higher values mean a less collapsible airway",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilation. Untransformed Vpassive; Supplementary Table S4 VpassiveT transformation (clip above 100, then y = 100[1 - (1 - x/100)^0.5]) is applied in model().",
      source_name = "Vpassive"
    ),
    SLEEP_AROUSAL_THRESHOLD = list(
      description = "Respiratory arousal threshold: the ventilatory drive at which arousal from sleep occurs",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilatory drive. Untransformed arousal threshold; Supplementary Table S4 ArThresT transformation (clip below 100, then y = 100[1 + (x/100 - 1)^0.5]) is applied in model().",
      source_name = "ArThres"
    ),
    SLEEP_VENTILATORY_RESPONSE_AROUSAL = list(
      description = "Ventilatory response to arousal: the rise in ventilation that accompanies an arousal from sleep",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Units are percent of eupneic ventilation. Untransformed VRA; Supplementary Table S4 VRAT transformation (y = 100[x/100]^0.5) is applied in model().",
      source_name = "VRA"
    ),
    SLEEP_EVENT_DRIVE_REDUCTION = list(
      description = "Event-related ventilatory drive reduction: percent fall in estimated ventilatory drive from the pre-event baseline to the nadir of flow, from the ensemble-averaged respiratory event",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplementary Table S4 'DriveDeltaNadirV: Event-related drive reduction'; Figure 1B defines it. Taken across all sleep stages. Table 1 median [IQR] 41.5 [30.9-53.9] %.",
      source_name = "DriveDeltaNadirV"
    ),
    SLEEP_EVENT_CYCLE_LENGTH_CV = list(
      description = "Event periodicity: coefficient of variation (SD / mean) of the respiratory event cycle length; lower values mean more periodic events",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplementary Table S4 'EvtCov ... values are based on SD/mean (i.e. mean EvtCov in CSA = 0.23 rather than 23%)'. Table 1 reports it as a percentage of the mean (23.9 [19.6-28.1] %), so divide a percentage by 100 before supplying it.",
      source_name = "EvtCov"
    ),
    SLEEP_FLOW_DRIVE_RATIO = list(
      description = "Median flow:drive ratio over all breaths during sleep: actual ventilation as a percentage of intended ventilation (ventilatory drive) from airflow-shape analysis; higher values mean less flow limitation",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplementary Table S4 'FlowDriveMedian'; Materials and methods, Physiological traits. Table 1 median [IQR] 59.8 [46.5-70.4] %.",
      source_name = "FlowDriveMedian"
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
    notes = "Outcome 1 = predominant CSA by expert-annotated home sleep study, 0 = OSA. Novel traits selected by mechanistic sign and LASSO (Supplementary Methods, Parsimonious Final Model Development). Inverse-probability-weighted logistic regression. Externally checked by the paper against esophageal-pressure drive in MADOX (n = 39) and against scored CSA in MESA Exam 7 (n = 454)."
  )

  ini({
    # Supplementary Table S4, 'Final Model':
    # logit (CSA) = 2.80 + 4.68 x LGn + 0.0212 x Vcomp + 0.0077 x VpassiveT
    #               - 0.0539 x ArThresT + 0.0023 x VRAT
    #               + 0.0625 x DriveDeltaNadirV - 7.01 x EvtCov
    #               + 0.0121 x FlowDriveMedian
    # Signs agree with Table 3 (final-model column): Vpassive OR 1.2 (> 1),
    # arousal threshold and event cycle length SD reported per SD
    # DECREASE '(-)'. No standard errors are printed for the coefficients
    # and there is no random effect (one record per patient).
    logit_ref <- 2.80; label("Logit of predominant CSA with every transformed trait at zero (unitless)") # Supplementary Table S4, Final Model, intercept 2.80
    cov_sleep_loop_gain_csa <- 4.68; label("Log-odds of CSA per unit loop gain LGn (unitless)") # Supplementary Table S4, Final Model, 4.68 x LGn
    cov_sleep_muscle_compensation_csa <- 0.0212; label("Log-odds of CSA per percentage point of muscle compensation (1/%)") # Supplementary Table S4, Final Model, 0.0212 x Vcomp
    cov_sleep_ventilation_passive_csa <- 0.0077; label("Log-odds of CSA per percentage point of transformed Vpassive (1/%)") # Supplementary Table S4, Final Model, 0.0077 x VpassiveT
    cov_sleep_arousal_threshold_csa <- -0.0539; label("Log-odds of CSA per percentage point of transformed arousal threshold (1/%)") # Supplementary Table S4, Final Model, -0.0539 x ArThresT
    cov_sleep_ventilatory_response_arousal_csa <- 0.0023; label("Log-odds of CSA per percentage point of transformed ventilatory response to arousal (1/%)") # Supplementary Table S4, Final Model, 0.0023 x VRAT
    cov_sleep_event_drive_reduction_csa <- 0.0625; label("Log-odds of CSA per percentage point of event-related drive reduction (1/%)") # Supplementary Table S4, Final Model, 0.0625 x DriveDeltaNadirV
    cov_sleep_event_cycle_length_cv_csa <- -7.01; label("Log-odds of CSA per unit coefficient of variation of event cycle length (unitless)") # Supplementary Table S4, Final Model, -7.01 x EvtCov
    cov_sleep_flow_drive_ratio_csa <- 0.0121; label("Log-odds of CSA per percentage point of median flow:drive ratio (1/%)") # Supplementary Table S4, Final Model, 0.0121 x FlowDriveMedian

    # Bernoulli source likelihood; placeholder additive SD as in the
    # mechanistic model.
    addSd_prob_central_sleep_apnea <- fixed(0.001); label("Placeholder additive residual SD on the CSA probability; source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Supplementary Table S4 footnote transformations.
    comp_clip <- SLEEP_MUSCLE_COMPENSATION
    if (SLEEP_MUSCLE_COMPENSATION < -25) comp_clip <- -25
    if (SLEEP_MUSCLE_COMPENSATION > 125) comp_clip <- 125
    vpassive_clip <- SLEEP_VENTILATION_PASSIVE
    if (SLEEP_VENTILATION_PASSIVE > 100) vpassive_clip <- 100
    vpassive_t <- 100 * (1 - (1 - vpassive_clip / 100)^0.5)
    arthres_clip <- SLEEP_AROUSAL_THRESHOLD
    if (SLEEP_AROUSAL_THRESHOLD < 100) arthres_clip <- 100
    arthres_t <- 100 * (1 + (arthres_clip / 100 - 1)^0.5)
    vra_t <- 100 * (SLEEP_VENTILATORY_RESPONSE_AROUSAL / 100)^0.5

    logit_central_sleep_apnea <- logit_ref +
      cov_sleep_loop_gain_csa * SLEEP_LOOP_GAIN +
      cov_sleep_muscle_compensation_csa * comp_clip +
      cov_sleep_ventilation_passive_csa * vpassive_t +
      cov_sleep_arousal_threshold_csa * arthres_t +
      cov_sleep_ventilatory_response_arousal_csa * vra_t +
      cov_sleep_event_drive_reduction_csa * SLEEP_EVENT_DRIVE_REDUCTION +
      cov_sleep_event_cycle_length_cv_csa * SLEEP_EVENT_CYCLE_LENGTH_CV +
      cov_sleep_flow_drive_ratio_csa * SLEEP_FLOW_DRIVE_RATIO
    prob_central_sleep_apnea <- expit(logit_central_sleep_apnea)

    # Deterministic probability of predominant CSA; predicted CSA when
    # prob_central_sleep_apnea > 0.48 (Supplementary Table S4 footnote).
    prob_central_sleep_apnea ~ add(addSd_prob_central_sleep_apnea)
  })
}
