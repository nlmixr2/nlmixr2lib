Cheng_2026_exercise_depression_mbma <- function() {
  description <- paste0(
    "MBMA (model-based network meta-analysis, MBNMA). Quadratic dose-response ",
    "of the standardized mean difference (SMD, Hedges' g scale) in depressive ",
    "symptoms between a chronic exercise arm and its control arm (positive = ",
    "fewer depressive symptoms with exercise), as a function of the weekly exercise dose in ",
    "MET-min/week, in middle-aged and older adults (>= 50 years) with mild ",
    "cognitive impairment. Fitted with MBNMAdose (JAGS) as a Bayesian ",
    "random-effects network of 20 randomized controlled trials, every exercise ",
    "modality pooled into one 'overall exercise' agent: SMD = beta1 * D + ",
    "beta2 * D^2 relative to control (E0 = 0). The non-pharmacological ",
    "'agent' is exercise and its dose is a weekly energy-expenditure ",
    "prescription, not a drug amount. Variability is BETWEEN-STUDY only (a ",
    "random relative treatment effect), so the simulation scope is the ",
    "trial-level contrast, NOT an individual participant's depression score. ",
    "The posterior-mean coefficients are not printed in the source; they are ",
    "back-solved exactly from the posterior-mean predictions of S7 Table."
  )

  reference <- paste(
    "Cheng G, Qiu J, Li S. Dose- and modality-specific effects of exercise on BDNF",
    "and depression in middle-aged and older adults with mild cognitive",
    "impairment: A Bayesian network meta-analysis.",
    "PLoS One. 2026;21(10):e0358178. doi:10.1371/journal.pone.0358178.",
    "Structural model: S2 File, sheet 'JAGS model code', model",
    "'depression_overall__quadratic'. Coefficients: back-solved from S7 Table.",
    "Between-study SD: S10 Table B / Results section 3.5.",
    sep = " "
  )

  vignette <- "Cheng_2026_exercise_mci_mbma"

  # The random relative treatment effect is a BETWEEN-STUDY effect on the
  # treatment contrast, not a variability on a named fixed effect, so it
  # cannot follow the eta<parameter> convention (Mawdsley_2016_triptans_mbma
  # precedent).
  paper_specific_etas <- c("eta_study_reff")

  # Output `depression_smd` (endpoint first, statistic as a suffix, as in the
  # `<x>_cfb` shape): the standardized mean difference (Hedges' g) in depressive symptoms,
  # exercise arm versus control arm, in pooled within-study SD units; oriented
  # so that positive = FEWER depressive symptoms with exercise (the source's
  # own orientation, S7 Table).
  paper_specific_compartments <- c("depression_smd")

  # The JAGS coefficients beta.1 and beta.2 of the MBNMAdose dpoly(degree = 2)
  # dose-response function; specific to this polynomial parameterisation.
  paper_specific_parameters <- c("beta1_exercise", "beta2_exercise")

  units <- list(
    time = paste0(
      "not applicable (study-level meta-analysis of end-of-intervention ",
      "contrasts; the model has no time term and its prediction is constant ",
      "in time)"
    ),
    dosing = paste0(
      "MET-min/week (weekly exercise dose = assigned MET value x minutes per ",
      "session x sessions per week, supplied through the ",
      "DOSE_EXERCISE_METMINWK covariate column and NOT as rxode2 dose events)"
    ),
    concentration = paste0(
      "SD/SD (standardized mean difference in depressive symptoms, oriented so ",
      "that a positive value is an improvement with exercise, in units of the ",
      "pooled within-study SD; depression_smd is NOT a ",
      "concentration - the slash only satisfies checkModelConventions unit ",
      "parsing)"
    )
  )

  covariateData <- list(
    DOSE_EXERCISE_METMINWK = list(
      description = "Weekly exercise dose of the trial arm, in MET-min/week (assigned MET value x minutes per session x sessions per week); 0 for the control arm. The DOSE_ covariate family is extended on purpose to a non-substance agent: exercise is the intervention and MET-min/week its dose.",
      units = "MET-min/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "MBMA study-ARM-level covariate. The continuous calculated dose, not ",
        "the 250 MET-min/week network node (Methods 2.5: 'The original ",
        "continuous dose values, rather than the categorized node values, ",
        "were used for model-based dose-response estimation'). MET values ",
        "from the 2024 Adult Compendium of Physical Activities. Observed ",
        "range 0-1000 MET-min/week; predictions outside it are extrapolation."
      ),
      source_name = "dose (S2 File R code, 'make_network_data')"
    )
  )

  population <- list(
    species = "human",
    n_studies = 20L,
    n_subjects = NA_integer_,
    age_range = "study mean ages approximately 60.3-86.2 years across the 28 reviewed trials (inclusion: >= 50 years)",
    disease_state = paste0(
      "Middle-aged and older adults with mild cognitive impairment diagnosed ",
      "by standardized criteria (Petersen, NIA-AA, MoCA- or MMSE-based)."
    ),
    dose_range = "control (0) and chronic exercise programmes of up to 1000 MET-min/week; 6-52 weeks, 1-4 sessions/week, 30-150 min/session",
    design = paste0(
      "Network of randomized controlled trials of exercise versus a non-",
      "exercise control reporting a depression-related outcome (19 ",
      "depression-only trials plus 1 trial reporting both BDNF and ",
      "depression), part of a 28-trial, ",
      "2,262-participant systematic review."
    ),
    regions = "Asia, North America, South America and Europe",
    notes = paste0(
      "MBMA AT THE TRIAL-ARM LEVEL. The number of participants in the ",
      "depression network is not reported separately from the 2,262 of the ",
      "whole review. Depression was measured on different scales across ",
      "trials (hence the SMD) and baseline severity was not consistently ",
      "reported."
    )
  )

  ini({
    # ========================================================================
    # STRUCTURE (S2 File, 'JAGS model code', depression_overall__quadratic):
    #   psi[i,k]   = (mu[i] + delta[i,k]) * pool.sd[i]
    #   delta[i,k] ~ N(DR[i,k] + sw[i,k], tau-scaled)
    #   DR[i,k]    = beta.1 * dose[i,k] + beta.2 * dose[i,k]^2  (minus arm 1)
    # mu[i] is a per-study nuisance baseline; the contrast versus control
    # (dose 0) is the dose-response with no intercept.
    # ========================================================================

    # Posterior means of beta.1 and beta.2. Not printed; S7 Table posterior
    # means at 10 doses (0-1000 MET-min/week) are exactly
    # 0.1646527 + beta1 * D + beta2 * D^2 (least-squares residual < 4e-8).
    # The constant 0.1646527 is the S7 Table dose-0 row and is not part of the
    # fitted model (DR = 0 at dose 0; Methods 'E0 = 0'); see the vignette.
    beta1_exercise <- 6.20032e-4
    label("Linear coefficient of the quadratic exercise dose-response on the depressive-symptom SMD per MET-min/week; MET is dimensionless (week/min)") # back-solved from S7 Table posterior means
    beta2_exercise <- -4.41429e-7
    label("Quadratic coefficient of the exercise dose-response on the depressive-symptom SMD per (MET-min/week)^2; MET is dimensionless ((week/min)^2)") # back-solved from S7 Table posterior means

    # Between-study SD of the relative effect: S10 Table B,
    # 'heterogeneity_sd_median' = 0.185300 (95% CrI 0.022-0.343; Results 3.5
    # '0.185'). Posterior median. Variance 0.185300^2 = 0.034336.
    eta_study_reff ~ 0.034336

    addSd_depression_smd <- fixed(0.001)
    label("Placeholder additive residual SD on the arm-level depressive-symptom SMD; the source likelihood uses each arm's own standard error, so there is no source residual (unitless)")
    # NOT FROM SOURCE. The likelihood is y[i,k] ~ dnorm(psi[i,k], se[i,k]^-2)
    # with study-reported standard errors; simulate an observed trial contrast
    # by adding a sampling error of SD ~ sqrt(1/n_exercise + 1/n_control).
  })

  model({
    # Active arm indicator: only an exercise arm carries a relative effect
    # versus the control arm.
    active <- 0
    if (DOSE_EXERCISE_METMINWK > 0) {
      active <- 1
    }

    depression_smd <- beta1_exercise * DOSE_EXERCISE_METMINWK +
      beta2_exercise * DOSE_EXERCISE_METMINWK^2 +
      eta_study_reff * active
    depression_smd ~ add(addSd_depression_smd)
  })
}
