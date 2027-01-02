Chang_2021_natalizumab_cel <- function() {
  description <- paste(
    "Exposure-response model for the probability of at least one",
    "gadolinium-enhancing (Gd+, contrast-enhancing) MRI lesion of any size",
    "at a 4-weekly visit, as a logistic function of the trough alpha-4",
    "integrin saturation by natalizumab (Chang 2021). Fitted by generalized",
    "estimating equations (logit link, binomial, exchangeable working",
    "correlation, robust variance) to RESTORE patients with",
    "relapsing-remitting multiple sclerosis who had been relapse-free on",
    "natalizumab 300 mg IV every 4 weeks for at least 1 year and then",
    "continued, interrupted or replaced it for 24 weeks; visits at weeks 4,",
    "8, 12 and 16. The model is static: it has no PK layer, no dose events",
    "and no time dimension. The saturation is supplied as the ROTROUGH data",
    "column, which the source simulated from the Muralidharan 2017",
    "natalizumab PK/PD model. A GEE estimates marginal (population-average)",
    "probabilities, so there is no random effect; the exchangeable",
    "within-subject correlation was not reported. Companion models from the",
    "same paper: Chang_2021_natalizumab_cel_count (number of Gd+ lesions)",
    "and Chang_2021_natalizumab_relapse (relapse within a 4-week period)."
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
    time = "n/a (static exposure-response model evaluated once per visit; no time dimension)",
    dosing = "n/a (no dose events; natalizumab acts through the ROTROUGH data column)",
    concentration = "prob_cel (probability of at least one Gd+ lesion at the visit, 0-1)"
  )

  covariateData <- list(
    ROTROUGH = list(
      description = "Trough alpha-4 integrin saturation by natalizumab on peripheral blood mononuclear cells at the visit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Percent (0-100), NOT a fraction: the slope is per percentage point.",
        "Enters the logit linearly and uncentred. In the RESTORE fit it is",
        "the measured saturation at weeks 4, 8, 12 and 16, paired with the",
        "lesion status at the same visit (Chang 2021 Methods, Model",
        "Building); in patients whose natalizumab was interrupted it falls",
        "from a mean of 89.4% at week 4 to 31.3% at week 12 and plateaus at",
        "about 10-15% from week 16. For prediction the source supplies the",
        "steady-state trough saturation simulated from the Muralidharan 2017",
        "natalizumab PK/PD model (Supplemental Table S1: at 52 weeks of 300",
        "mg every 4 weeks, mean 85.1% at 40-59 kg to 80.3% at 100-120 kg;",
        "every 12 weeks, 13.5% to 9.6%)."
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
    notes = paste(
      "Fitted to RESTORE weeks 4, 8, 12 and 16; later visits were excluded",
      "because many interrupted patients restarted natalizumab after week 16.",
      "Patients who met the protocol disease-recurrence criteria and received",
      "rescue treatment had their response at later visits imputed as 'Y'.",
      "External validation against REFINE (NCT01405820): 300 mg IV every 4",
      "weeks (n = 51) and every 12 weeks (n = 45), outcomes through week 24",
      "(Chang 2021 Table 1)."
    )
  )

  paper_specific_parameters <- c("logit_cel_ro0")

  ini({
    # Chang 2021 Results, Modeling Results: 'the estimates (+/- standard
    # error [SE]) for the model parameter were beta0 = -0.59 +/- 0.28 and
    # beta1 = -0.09 +/- 0.01 (P < .0001) for the logit response', with
    # Methods: g(mu_ij) = beta0 + x_ij * beta1, g = logit.
    # Checked against the fitted curve of Figure 1: p = 0.30 at 3%
    # saturation and about 0.08 at 20%, matching expit(-0.59 - 0.09 * x).
    logit_cel_ro0 <- -0.59
    label("Logit of the probability of at least one Gd+ lesion at zero alpha-4 integrin saturation (unitless)")
    cov_ro_cel <- -0.09
    label("Change in the Gd+ lesion logit per percentage point of trough alpha-4 integrin saturation (1/%)")

    # The GEE has a Bernoulli likelihood and no random effect or residual
    # error. rxode2 requires an observation declaration, so the
    # deterministic probability carries a tiny placeholder additive
    # residual (Du_2019_magnesiumSulfate_eclampsia.R precedent).
    addSd_prob_cel <- fixed(0.001)
    label("Placeholder additive residual SD on the Gd+ lesion probability; the source likelihood is Bernoulli; no source residual (fraction)")
  })

  model({
    logit_cel <- logit_cel_ro0 + cov_ro_cel * ROTROUGH
    prob_cel <- expit(logit_cel)

    # Marginal probability of at least one Gd+ lesion at a visit. Sample a
    # binary outcome with rbinom(n, 1, prob_cel) on the rxSolve output.
    prob_cel ~ add(addSd_prob_cel)
  })
}
