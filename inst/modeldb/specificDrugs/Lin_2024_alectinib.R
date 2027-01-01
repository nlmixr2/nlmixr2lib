Lin_2024_alectinib <- function() {
  description <- paste(
    "Bayesian joint model (JMbayes2) of longitudinal alectinib exposure and",
    "progression-free survival (PFS) in adults with ALK-positive non-small",
    "cell lung cancer treated in routine care (Lin 2024, n = 100, 569",
    "trough samples, 46 progression events). The longitudinal outcome is",
    "the TRANSFORMED TROUGH CONCENTRATION ttc = 100 * Ctrough^1.5 /",
    "(600^1.5 + Ctrough^1.5), Ctrough in ng/mL, a fixed sigmoid",
    "normalisation on a 0-100 scale (EC50 600 ng/mL and gamma 1.5 are set,",
    "not estimated). A linear mixed-effects sub-model describes ttc as",
    "intercept + dose effect + linear time slope, with a correlated random",
    "intercept and random time slope per subject and additive residual",
    "error. The survival sub-model is a proportional-hazards model whose",
    "log relative hazard combines prior ALK-inhibitor use, the CURRENT",
    "error-free ttc trajectory value and the AVERAGE ttc since treatment",
    "start (the area under the trajectory divided by time, JMbayes2",
    "area()). This is the final association structure of the paper",
    "(current value + average exposure, smallest WAIC). The model returns",
    "ttc and the relative hazard hr = exp(lhr) against an ALK-inhibitor-",
    "naive patient with zero current and average ttc; NO BASELINE HAZARD",
    "IS ENCODED because JMbayes2 summary output omits the penalised",
    "B-spline baseline log-hazard coefficients, so only hazard RATIOS",
    "between trajectories are meaningful. Time is in months since the",
    "start of alectinib treatment. The dose covariate enters as",
    "DOSE_ALECTINIB_MG / 150 (number of 150 mg capsules per twice-daily",
    "administration, so 600 mg twice daily = 4); that coding is inferred",
    "from the paper's own estimates, not printed (see covariateData)."
  )
  reference <- paste(
    "Lin L, van der Noort V, Steeghs N, Ruiter G, Beijnen JH, Huitema ADR.",
    "A joint model of longitudinal pharmacokinetic and time-to-event data",
    "to study exposure-response relationships: a proof-of-concept study",
    "with alectinib.",
    "Cancer Chemother Pharmacol. 2024;94(3):453-460.",
    "doi:10.1007/s00280-024-04698-w.",
    "Parameter estimates from Supplementary file 1, Figure S7 (JMbayes2",
    "summary of the joint model with current value and average exposure).",
    sep = " "
  )
  vignette <- "Lin_2024_alectinib"
  units <- list(
    time = "month (time since start of alectinib treatment)",
    dosing = "n/a (no dose events; the alectinib dose enters as the DOSE_ALECTINIB_MG covariate)",
    concentration = "ttc (transformed trough concentration, unitless 0-100); hr (relative hazard of progression or death, unitless; also lhr, its log)"
  )

  compartmentData <- list(
    auc_ttc = list(
      analyte = "transformed alectinib trough concentration",
      units = "month",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_ALECTINIB_MG = list(
      description = "Alectinib dose per twice-daily administration in force at the time point, in mg (standard 600 mg; reduced 450, 300 or 150 mg).",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the longitudinal sub-model as dose = DOSE_ALECTINIB_MG / 150,",
        "the number of 150 mg capsules per administration (600 mg twice",
        "daily = 4). Lin 2024 prints no dose levels or units and states in",
        "Methods that all covariates except weight were categorical, yet",
        "Figures S3 and S5-S7 fit 'dose' as a single numeric 1-df term. The",
        "150 mg coding is inferred from the paper's own numbers: in the",
        "Figure S3 lme fit, SE(Intercept) / SE(dose) * |Corr| =",
        "4.1348 / 1.0674 * 0.948 = 3.67, the approximate sample mean of",
        "'dose', which matches a cohort mostly on 4 capsules with some",
        "reductions; and at dose = 4, t = 0 the typical ttc is",
        "20.8122 + 7.2847 * 4 = 49.95, the sigmoid value at Ctrough = EC50",
        "= 600 ng/mL and the centre of Figure S2B. A shifted integer index",
        "(1 = 300 mg, ...) would move ttc by 7.28 units per step. The",
        "coding has not been confirmed by the authors. Time-varying: the",
        "paper uses the dose in force at each plasma sample."
      ),
      source_name = "dose"
    ),
    PRIOR_ALKI = list(
      description = "Prior ALK tyrosine-kinase-inhibitor use before alectinib (e.g. crizotinib, ceritinib): 1 = yes, 0 = no.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior ALK inhibitor)",
      notes = "Only covariate retained in the survival sub-model (Lin 2024 Results; Table 2). 40 of 100 patients had prior ALK-TKI use (Table 1).",
      source_name = "alk (level 'yes'; JMbayes2 term 'alkyes')"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested as a covariate (Lin 2024 Methods, Covariates) but not retained in either sub-model."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a covariate but not retained in either sub-model."
    ),
    ECOG = list(
      description = "ECOG performance status at start of treatment",
      units = "(score)",
      type = "categorical",
      notes = "Tested as a categorical covariate but not retained in either sub-model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    n_observations = "569 alectinib trough concentrations (median 5 per patient, range 1-17); 46 progression events",
    age_range = "mean 58 years (SD 13)",
    weight_range = "not reported",
    sex_female_pct = 53,
    race_ethnicity = "not reported",
    disease_state = "ALK-positive non-small cell lung cancer treated with alectinib in routine care; 40% with prior ALK-TKI use; ECOG PS 0/1/2/3 = 41/49/7/3",
    dose_range = "alectinib orally twice daily, standard 600 mg with dose adaptations (dose levels not reported)",
    regions = "The Netherlands (Netherlands Cancer Institute - Antoni van Leeuwenhoek, Amsterdam)",
    notes = paste(
      "Treatment started February 2017 - December 2021; median follow-up",
      "32.4 months (IQR 22.6-44.3). Trough concentrations were",
      "extrapolated from random samples by log-linear extrapolation with a",
      "32 h half-life (Lin 2024 Methods). Number of previous treatment",
      "lines 0/1/2/3 = 57/27/10/6 (Table 1)."
    )
  )

  paper_specific_compartments <- c("auc_ttc", "ttc")

  ini({
    # Longitudinal sub-model: JMbayes2 'Longitudinal Outcome: effect
    # (family = gaussian, link = identity)', Lin 2024 Supplementary
    # Figure S7. 'effect' is the transformed trough concentration (ttc);
    # 'time' is months since treatment start (Figure S2 axis). Posterior
    # means are reported; they are the point estimates used here.
    e0 <- 20.8122 ; label("Intercept of the transformed trough concentration at time 0 and dose 0; 0 to 100 scale (unitless)") # Figure S7, (Intercept) Mean 20.8122 (StDev 3.9342)
    cov_dose_ttc <- 7.2847 ; label("Change in transformed trough concentration per 150 mg capsule of alectinib per administration; 0 to 100 scale (unitless)") # Figure S7, dose Mean 7.2847 (StDev 1.0003)
    slope_time <- -0.1946 ; label("Linear time slope of the transformed trough concentration; 0 to 100 scale per month (1/month)") # Figure S7, time Mean -0.1946 (StDev 0.0644)

    # Survival sub-model: JMbayes2 'Survival Outcome', Figure S7.
    # Coefficients are log hazard ratios; Table 2 prints the hazard
    # ratios 2.225, 1.094 and 0.891 = exp() of these.
    cov_prior_alki_haz <- 0.7997 ; label("Log hazard ratio of progression for prior ALK-inhibitor use (unitless)") # Figure S7, alkyes Mean 0.7997; Table 2 HR 2.225 (95% CI 1.046-4.853)
    cov_ttc_haz <- 0.0894 ; label("Log hazard ratio of progression per unit of the current transformed trough concentration (unitless)") # Figure S7, value(effect) Mean 0.0894; Table 2 HR 1.094 (0.991-1.202)
    cov_ttcavg_haz <- -0.1150 ; label("Log hazard ratio of progression per unit of the average transformed trough concentration since treatment start (unitless)") # Figure S7, area(effect) Mean -0.1150; Table 2 HR 0.891 (0.805-0.988)

    # Random effects: Figure S7 'Random-effects covariance matrix':
    # StdDev (Intr) 11.4834, time 0.2490, Corr -0.0501.
    # var(e0) = 11.4834^2 = 131.8685; cov = -0.0501 * 11.4834 * 0.2490
    # = -0.14325; var(slope_time) = 0.2490^2 = 0.062001. Additive etas.
    etae0 + etaslope_time ~ c(131.8685, -0.14325, 0.062001)

    addSd <- 8.9946 ; label("Additive residual SD of the transformed trough concentration; 0 to 100 scale (unitless)") # Figure S7, sigma Mean 8.9946 (StDev 0.3117)
  })

  model({
    # Individual (error-free) trajectory of the transformed trough
    # concentration, the JMbayes2 linear predictor. Lin 2024 Figure S7:
    # effect ~ dose + time, random = ~ time | pid. dose is the number of
    # 150 mg capsules per administration (see covariateData).
    dose_caps <- DOSE_ALECTINIB_MG / 150
    e0_i <- e0 + etae0
    slope_time_i <- slope_time + etaslope_time
    ttc_hat <- e0_i + cov_dose_ttc * dose_caps + slope_time_i * t

    # Cumulative area under the trajectory from treatment start; JMbayes2
    # area() divides it by t, giving the average ttc over [0, t] (Lin 2024
    # Methods: 'the area under the historical TTC trajectory divided by
    # the time'). At t = 0 the average is the limit ttc_hat itself.
    d/dt(auc_ttc) <- ttc_hat
    if (t > 0) {
      ttc_avg <- auc_ttc / t
    } else {
      ttc_avg <- ttc_hat
    }

    # Log relative hazard of progression or death (proportional hazards;
    # baseline hazard not published).
    lhr <- cov_prior_alki_haz * PRIOR_ALKI + cov_ttc_haz * ttc_hat + cov_ttcavg_haz * ttc_avg
    hr <- exp(lhr)

    ttc <- ttc_hat
    ttc ~ add(addSd)
  })
}
