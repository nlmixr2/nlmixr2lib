Chang_2021_natalizumab_relapse <- function() {
  description <- paste(
    "Exposure-response model for the probability of a clinical multiple",
    "sclerosis relapse within a 4-week period, as a logistic function of",
    "the trough alpha-4 integrin saturation by natalizumab at the end of",
    "the period (Chang 2021). Fitted by generalized estimating equations",
    "(logit link, binomial, exchangeable working correlation) to RESTORE",
    "patients with relapsing-remitting multiple sclerosis who had been",
    "relapse-free on natalizumab 300 mg IV every 4 weeks for at least 1",
    "year and then continued, interrupted or replaced it for 24 weeks;",
    "relapse periods weeks 0-4, 5-8, 9-12 and 13-16 paired with the",
    "saturation at weeks 4, 8, 12 and 16. The model is static: it has no PK",
    "layer, no dose events and no time dimension. The saturation is supplied",
    "as the ROTROUGH data column. A GEE estimates marginal",
    "(population-average) probabilities with no random effect; the",
    "exchangeable within-subject correlation, which governs the cumulative",
    "probability over several periods, was not reported. Companion models",
    "from the same paper: Chang_2021_natalizumab_cel and",
    "Chang_2021_natalizumab_cel_count (Gd+ MRI lesions)."
  )
  reference <- paste(
    "Chang I, Muralidharan KK, Campbell N, Ho PR.",
    "Modeling the efficacy of natalizumab in multiple sclerosis patients",
    "who switch from every-4-week dosing to extended-interval dosing.",
    "J Clin Pharmacol. 2021;61(3):339. doi:10.1002/jcph.1737.",
    "PMCID PMC7891569."
  )
  vignette <- "Chang_2021_natalizumab"

  units <- list(
    time = "n/a (static exposure-response model evaluated once per period; no time dimension)",
    dosing = "n/a (no dose events; natalizumab acts through the ROTROUGH data column)",
    concentration = "prob_relapse (probability of at least one relapse in the 4-week period, 0-1)"
  )

  covariateData <- list(
    ROTROUGH = list(
      description = "Trough alpha-4 integrin saturation by natalizumab on peripheral blood mononuclear cells at the end of the 4-week period",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Percent (0-100), NOT a fraction: the slope is per percentage point.",
        "Enters the logit linearly and uncentred. In the RESTORE fit it is",
        "the measured saturation at weeks 4, 8, 12 and 16, the END of each",
        "relapse period (Chang 2021 Methods, Model Building). For",
        "prediction the source supplies the steady-state trough saturation",
        "simulated from the Muralidharan 2017 natalizumab PK/PD model",
        "(Supplemental Table S1)."
      ),
      source_name = "x_ij, 'alpha-4 integrin saturation level'"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 175L,
    n_studies = 1L,
    age_range = "not reported in Chang 2021 (adults; RESTORE, Fox 2014)",
    weight_range = "not reported for RESTORE in Chang 2021",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "relapsing-remitting multiple sclerosis, relapse-free on natalizumab 300 mg IV every 4 weeks for at least 1 year before randomisation",
    dose_range = "RESTORE (NCT01071083): randomised 1:1:2 to continue natalizumab 300 mg IV every 4 weeks (n = 45), switch to placebo (n = 42) or switch to an alternate therapy (intramuscular interferon beta-1a, glatiramer acetate or methylprednisolone; n = 88) for 24 weeks, then resume natalizumab at week 28",
    regions = "not reported in Chang 2021",
    notes = "Relapse: new or recurrent neurologic symptoms not associated with fever or infection, lasting at least 24 hours, with specified increases in Expanded Disability Status Scale score (RESTORE protocol, Chang 2021 Methods). External validation against REFINE (NCT01405820) every-4-week (n = 51) and every-12-week (n = 45) arms through week 24 (Chang 2021 Table 1)."
  )

  paper_specific_parameters <- c("logit_relapse_ro0")

  ini({
    # Chang 2021 Results, Modeling Results: 'For the model of relapse
    # probability, the estimates (+/- SE) for the model parameter were
    # beta0 = -2.18 +/- 0.31 and beta1 = -0.02 +/- 0.01 (P < .0001) for
    # the logit response'. The slope is printed to one significant figure;
    # its z-value of 2 is not consistent with P < .0001, so the printed
    # slope is rounded. Checked against the fitted curve of Figure 3:
    # p = 0.097 at 3% saturation and about 0.017 at 100%, matching
    # expit(-2.18 - 0.02 * x) (0.096 and 0.015).
    logit_relapse_ro0 <- -2.18
    label("Logit of the probability of a relapse within a 4-week period at zero alpha-4 integrin saturation (unitless)")
    cov_ro_relapse <- -0.02
    label("Change in the 4-week relapse logit per percentage point of trough alpha-4 integrin saturation (1/%)")

    # Bernoulli likelihood, no random effect or residual error in the
    # source; placeholder additive residual so rxode2 has an observation.
    addSd_prob_relapse <- fixed(0.001)
    label("Placeholder additive residual SD on the 4-week relapse probability; the source likelihood is Bernoulli; no source residual (fraction)")
  })

  model({
    logit_relapse <- logit_relapse_ro0 + cov_ro_relapse * ROTROUGH
    prob_relapse <- expit(logit_relapse)

    # Marginal probability of at least one relapse within the 4-week
    # period ending at the saturation measurement.
    prob_relapse ~ add(addSd_prob_relapse)
  })
}
