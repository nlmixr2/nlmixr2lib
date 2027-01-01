Cheng_2026_exercise_depression_modality_mbma <- function() {
  description <- paste0(
    "MBMA (model-based network meta-analysis, MBNMA). Modality-specific ",
    "quadratic dose-response of the standardized mean difference (SMD, ",
    "Hedges' g scale) in depressive symptoms between a chronic exercise arm ",
    "and its control arm (positive = fewer depressive symptoms with ",
    "exercise), as a function of the weekly exercise dose in MET-min/week, ",
    "in middle-aged and older adults (>= 50 years) with mild cognitive ",
    "impairment. Fitted with MBNMAdose (JAGS) as one Bayesian random-effects ",
    "network with five exercise modalities as separate agents (dancing, ",
    "multicomponent exercise, Tai Chi, walking, yoga - the modalities with at ",
    "least two observed dose levels), each with its own beta1 and beta2: SMD ",
    "= beta1_m * D_m + beta2_m * D_m^2 relative to control (E0 = 0), with one ",
    "between-study SD shared by all modalities. The non-pharmacological ",
    "'agents' are exercise modalities and their doses are weekly ",
    "energy-expenditure prescriptions, not drug amounts. Variability is ",
    "BETWEEN-STUDY only, so the simulation scope is the trial-level contrast, ",
    "NOT an individual participant's depression score. The posterior-mean ",
    "coefficients are not printed in the source; they are back-solved exactly ",
    "from the posterior-mean predictions of S8 Table."
  )

  reference <- paste(
    "Cheng G, Qiu J, Li S. Dose- and modality-specific effects of exercise",
    "on BDNF and depression in middle-aged and older adults with mild",
    "cognitive impairment: A Bayesian network meta-analysis.",
    "PLoS One. 2026;21(10):e0358178. doi:10.1371/journal.pone.0358178.",
    "Structural model: S2 File, sheet 'JAGS model code', model",
    "'depression_modality__quadratic'. Coefficients: back-solved from S8",
    "Table. Between-study SD: S10 Table B / Results section 3.5.",
    sep = " "
  )

  vignette <- "Cheng_2026_exercise_mci_mbma"

  # The random relative treatment effect is a BETWEEN-STUDY effect on the
  # treatment contrast, not a variability on a named fixed effect
  # (Mawdsley_2016_triptans_mbma precedent).
  paper_specific_etas <- c("eta_study_reff")

  # Output `depression_smd` (endpoint first, statistic as a suffix, as in the
  # `<x>_cfb` shape): the standardized mean difference (Hedges' g) in depressive symptoms,
  # exercise arm versus control arm, in pooled within-study SD units; oriented
  # so that positive = FEWER depressive symptoms with exercise (the source's
  # own orientation, S8 Table).
  paper_specific_compartments <- c("depression_smd")

  # The JAGS coefficients beta.1[k] and beta.2[k] of the MBNMAdose
  # dpoly(degree = 2) dose-response, one pair per modality agent.
  paper_specific_parameters <- c(
    "beta1_dancing",
    "beta2_dancing",
    "beta1_multicomponent",
    "beta2_multicomponent",
    "beta1_taichi",
    "beta2_taichi",
    "beta1_walking",
    "beta2_walking",
    "beta1_yoga",
    "beta2_yoga"
  )

  units <- list(
    time = paste0(
      "not applicable (study-level meta-analysis of end-of-intervention ",
      "contrasts; the model has no time term and its prediction is constant ",
      "in time)"
    ),
    dosing = paste0(
      "MET-min/week (weekly exercise dose of the arm's modality, supplied ",
      "through the DOSE_<MODALITY>_METMINWK covariate columns and NOT as ",
      "rxode2 dose events)"
    ),
    concentration = paste0(
      "SD/SD (standardized mean difference in depressive symptoms, oriented ",
      "so that a positive value is an improvement with exercise, in units of ",
      "the pooled within-study SD; depression_smd is NOT a concentration - ",
      "the slash only satisfies checkModelConventions unit parsing)"
    )
  )

  dose_notes <- paste0(
    "MBMA study-ARM-level covariate; 0 for an arm of any other modality and ",
    "for the control arm. The continuous calculated weekly dose (assigned ",
    "MET value x minutes per session x sessions per week, MET values from ",
    "the 2024 Adult Compendium of Physical Activities), not the 250 ",
    "MET-min/week network node."
  )

  covariateData <- list(
    DOSE_DANCING_METMINWK = list(
      description = "Weekly dancing exercise dose of the trial arm, in MET-min/week; 0 for any arm not assigned dancing. The DOSE_ covariate family is extended on purpose to a non-substance agent: exercise is the intervention and MET-min/week its dose.",
      units = "MET-min/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(dose_notes, "S8 Table prediction range for dancing: 0-750 MET-min/week."),
      source_name = "dose with agent 'Dancing' (S2 File R code)"
    ),
    DOSE_MULTICOMPONENT_METMINWK = list(
      description = "Weekly multicomponent exercise dose of the trial arm, in MET-min/week; 0 for any arm not assigned multicomponent exercise. The DOSE_ covariate family is extended on purpose to a non-substance agent: exercise is the intervention and MET-min/week its dose.",
      units = "MET-min/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(dose_notes, "S8 Table prediction range for multicomponent exercise: 0-1000 MET-min/week."),
      source_name = "dose with agent 'Multicomponent exercise' (S2 File R code)"
    ),
    DOSE_TAICHI_METMINWK = list(
      description = "Weekly Tai Chi exercise dose of the trial arm, in MET-min/week; 0 for any arm not assigned Tai Chi. The DOSE_ covariate family is extended on purpose to a non-substance agent: exercise is the intervention and MET-min/week its dose.",
      units = "MET-min/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(dose_notes, "S8 Table prediction range for Tai Chi: 0-500 MET-min/week."),
      source_name = "dose with agent 'Tai Chi' (S2 File R code)"
    ),
    DOSE_WALKING_METMINWK = list(
      description = "Weekly walking exercise dose of the trial arm, in MET-min/week; 0 for any arm not assigned walking. The DOSE_ covariate family is extended on purpose to a non-substance agent: exercise is the intervention and MET-min/week its dose.",
      units = "MET-min/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(dose_notes, "S8 Table prediction range for walking: 0-750 MET-min/week."),
      source_name = "dose with agent 'Walking' (S2 File R code)"
    ),
    DOSE_YOGA_METMINWK = list(
      description = "Weekly yoga exercise dose of the trial arm, in MET-min/week; 0 for any arm not assigned yoga. The DOSE_ covariate family is extended on purpose to a non-substance agent: exercise is the intervention and MET-min/week its dose.",
      units = "MET-min/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(dose_notes, "S8 Table prediction range for yoga: 0-500 MET-min/week."),
      source_name = "dose with agent 'Yoga' (S2 File R code)"
    )
  )

  population <- list(
    species = "human",
    n_studies = NA_integer_,
    n_subjects = NA_integer_,
    age_range = "study mean ages approximately 60.3-86.2 years across the 28 reviewed trials (inclusion: >= 50 years)",
    disease_state = paste0(
      "Middle-aged and older adults with mild cognitive impairment diagnosed ",
      "by standardized criteria (Petersen, NIA-AA, MoCA- or MMSE-based)."
    ),
    dose_range = "control (0) and dancing, multicomponent, Tai Chi, walking or yoga programmes of up to 1000 MET-min/week",
    design = paste0(
      "Subset of the 20-trial depression network restricted to the five ",
      "exercise modalities with at least two observed dose levels (Methods ",
      "2.5); the number of contributing trials per modality is not printed."
    ),
    regions = "Asia, North America, South America and Europe",
    notes = paste0(
      "MBMA AT THE TRIAL-ARM LEVEL. Modality-dose networks were sparse; the ",
      "source treats the modality-specific curves as exploratory, and the ",
      "Tai Chi and yoga curves are convex (beta2 > 0) with credible intervals ",
      "spanning zero at every non-zero dose."
    )
  )

  ini({
    # ========================================================================
    # STRUCTURE (S2 File, 'JAGS model code', depression_modality__quadratic):
    #   DR[i,k] = beta.1[agent] * dose + beta.2[agent] * dose^2  (minus arm 1)
    # with agent 1 = placebo/control (beta.1[1] = beta.2[1] = 0) and agents
    # 2-6 the five modalities, one common between-study SD.
    # ========================================================================

    # Posterior means of beta.1[k] and beta.2[k]. Not printed; each modality's
    # 10 S8 Table posterior means are exactly 0.1666276 + beta1 * D + beta2 *
    # D^2 (least-squares residual < 6e-8). The constant 0.1666276 is the S8
    # Table dose-0 row, identical for all five modalities, and is not part of
    # the fitted model (DR = 0 at dose 0; Methods 'E0 = 0'); see the vignette.
    beta1_dancing <- 1.07031e-3
    label("Linear coefficient of the dancing dose-response on the depressive-symptom SMD per MET-min/week; MET is dimensionless (week/min)") # back-solved from S8 Table, Dancing rows
    beta2_dancing <- -1.17357e-6
    label("Quadratic coefficient of the dancing dose-response on the depressive-symptom SMD per (MET-min/week)^2; MET is dimensionless ((week/min)^2)") # back-solved from S8 Table, Dancing rows
    beta1_multicomponent <- 2.12842e-3
    label("Linear coefficient of the multicomponent-exercise dose-response on the depressive-symptom SMD per MET-min/week; MET is dimensionless (week/min)") # back-solved from S8 Table, Multicomponent exercise rows
    beta2_multicomponent <- -2.03027e-6
    label("Quadratic coefficient of the multicomponent-exercise dose-response on the depressive-symptom SMD per (MET-min/week)^2; MET is dimensionless ((week/min)^2)") # back-solved from S8 Table, Multicomponent exercise rows
    beta1_taichi <- -1.18823e-5
    label("Linear coefficient of the Tai Chi dose-response on the depressive-symptom SMD per MET-min/week; MET is dimensionless (week/min)") # back-solved from S8 Table, Tai Chi rows
    beta2_taichi <- 4.04469e-7
    label("Quadratic coefficient of the Tai Chi dose-response on the depressive-symptom SMD per (MET-min/week)^2; MET is dimensionless ((week/min)^2)") # back-solved from S8 Table, Tai Chi rows
    beta1_walking <- 1.92659e-3
    label("Linear coefficient of the walking dose-response on the depressive-symptom SMD per MET-min/week; MET is dimensionless (week/min)") # back-solved from S8 Table, Walking rows
    beta2_walking <- -2.59722e-6
    label("Quadratic coefficient of the walking dose-response on the depressive-symptom SMD per (MET-min/week)^2; MET is dimensionless ((week/min)^2)") # back-solved from S8 Table, Walking rows
    beta1_yoga <- -4.82225e-4
    label("Linear coefficient of the yoga dose-response on the depressive-symptom SMD per MET-min/week; MET is dimensionless (week/min)") # back-solved from S8 Table, Yoga rows
    beta2_yoga <- 1.14880e-6
    label("Quadratic coefficient of the yoga dose-response on the depressive-symptom SMD per (MET-min/week)^2; MET is dimensionless ((week/min)^2)") # back-solved from S8 Table, Yoga rows

    # Between-study SD of the relative effect, common to all modalities: S10
    # Table B, 'heterogeneity_sd_median' = 0.266231 (95% CrI 0.092-0.549;
    # Results 3.5 '0.266'). Posterior median. Variance 0.266231^2 = 0.070879.
    eta_study_reff ~ 0.070879

    addSd_depression_smd <- fixed(0.001)
    label("Placeholder additive residual SD on the arm-level depressive-symptom SMD; the source likelihood uses each arm's own standard error, so there is no source residual (unitless)")
    # NOT FROM SOURCE. The likelihood is y[i,k] ~ dnorm(psi[i,k], se[i,k]^-2)
    # with study-reported standard errors.
  })

  model({
    # One arm receives at most one modality, so at most one term is nonzero;
    # the control arm (all doses 0) gives an SMD of 0.
    f_dancing <- beta1_dancing * DOSE_DANCING_METMINWK + beta2_dancing * DOSE_DANCING_METMINWK^2
    f_multicomponent <- beta1_multicomponent * DOSE_MULTICOMPONENT_METMINWK +
      beta2_multicomponent * DOSE_MULTICOMPONENT_METMINWK^2
    f_taichi <- beta1_taichi * DOSE_TAICHI_METMINWK + beta2_taichi * DOSE_TAICHI_METMINWK^2
    f_walking <- beta1_walking * DOSE_WALKING_METMINWK + beta2_walking * DOSE_WALKING_METMINWK^2
    f_yoga <- beta1_yoga * DOSE_YOGA_METMINWK + beta2_yoga * DOSE_YOGA_METMINWK^2

    active <- 0
    if (DOSE_DANCING_METMINWK + DOSE_MULTICOMPONENT_METMINWK + DOSE_TAICHI_METMINWK +
      DOSE_WALKING_METMINWK + DOSE_YOGA_METMINWK > 0) {
      active <- 1
    }

    depression_smd <- f_dancing + f_multicomponent + f_taichi + f_walking + f_yoga +
      eta_study_reff * active
    depression_smd ~ add(addSd_depression_smd)
  })
}
