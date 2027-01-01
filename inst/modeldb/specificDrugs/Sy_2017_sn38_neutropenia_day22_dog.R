Sy_2017_sn38_neutropenia_day22_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Static landmark logistic-regression",
    "exposure-safety model relating the probability of neutropenia to the",
    "maximum plasma SN-38 concentration (Cmax) after the FOURTH weekly dose",
    "(Day 22) of irinotecan or etirinotecan pegol in beagle dogs (Sy 2017,",
    "Table 4; N = 82). The probability of neutropenia is",
    "expit(logit_ref + cov_cmax_logit * CMAX), with CMAX the Day-22 SN-38 Cmax",
    "in ng/mL supplied as data. There is no PK layer and no ODE: Cmax enters as",
    "a covariate column. Neutropenia was defined as a neutrophil count below",
    "2 x 10^9 cells/L at any time during the study.",
    sep = " "
  )
  reference <- paste(
    "Sy SKB, Zhang X, Hoch U, Nagapudi K, Eldon MA (2017).",
    "Etirinotecan pegol administration is associated with lower incidences of",
    "neutropenia compared to irinotecan administration.",
    "Cancer Chemother Pharmacol 79(1):57-67.",
    "doi:10.1007/s00280-016-3192-6. PMCID: PMC5225190.",
    "Logistic-regression parameters from Table 4 (Day 22).",
    sep = " "
  )
  vignette <- "Sy_2017_etirinotecanPegol_neutropenia"

  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "prob_neutropenia (probability of neutropenia, 0-1; also logit_neutropenia)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Maximum plasma SN-38 concentration after the Day-22 dose, supplied as data. This model has no PK layer.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total SN-38 Cmax after the fourth weekly dose (Day 22), determined",
        "directly from the observed concentration-time profiles (Sy 2017",
        "Methods, 'Pharmacokinetic analysis'). Enters the logit on the LINEAR,",
        "uncentred scale. Observed group means span about 3.1-6.4 ng/mL after",
        "EP and 11.3-12.7 ng/mL after irinotecan (Table 2). Reproduce the",
        "individual Cmax by simulating the companion PK models",
        "modellib('Sy_2017_etirinotecanPegol_sn38_dog') and",
        "modellib('Sy_2017_irinotecan_sn38_dog')."
      ),
      source_name = "Cmax"
    )
  )

  population <- list(
    species = "beagle dog (Marshall)",
    n_subjects = 82L,
    n_studies = 1L,
    n_observations = "82 binary records (one per dog)",
    age_range = "6-7 months",
    sex_female_pct = 50,
    disease_state = "Healthy laboratory beagle dogs in a repeat-dose toxicology study",
    dose_range = paste(
      "Pooled irinotecan (20 or 25 mg/kg) and etirinotecan pegol (6, 15, 20,",
      "25 or 40/25 mg/kg) once-weekly 1-h intravenous infusions."
    ),
    notes = paste(
      "Logistic regression over 82 dogs (R version 3.0.0). Neutropenia defined",
      "as neutrophil count < 2 x 10^9 cells/L at any point. The Day-22 odds",
      "ratio per 1 ng/mL SN-38 Cmax was exp(0.33) = 1.39, statistically > 1",
      "(p < 0.01). The Day-22 relationship is steeper than Day 1, consistent",
      "with accumulated exposure after repeated EP dosing."
    )
  )

  ini({
    # Linear logistic regression f(Cmax) = alpha + beta * Cmax, fitted to the
    # Day-22 SN-38 Cmax (Sy 2017 Table 4). CMAX is uncentred, so logit_ref is
    # the logit at Cmax = 0 ng/mL, not a reference-animal probability.
    logit_ref <- -3.43
    label("Logit of the neutropenia probability at SN-38 Cmax = 0 ng/mL (unitless)") # Table 4, Day 22, 'alpha' -3.43 (SE 0.714)
    cov_cmax_logit <- 0.33
    label("Log-odds of neutropenia per 1 ng/mL increase in Day-22 SN-38 Cmax (unitless)") # Table 4, Day 22, 'beta' 0.33 (SE 0.093), p < 0.01; odds ratio exp(0.33) = 1.39

    # Binomial logistic regression (R glm): no random effect and no residual
    # error are estimated. The placeholder additive residual exists only so
    # that rxode2 accepts an observation declaration.
    addSd_prob_neutropenia <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_neutropenia <- logit_ref + cov_cmax_logit * CMAX
    prob_neutropenia <- expit(logit_neutropenia)

    prob_neutropenia ~ add(addSd_prob_neutropenia)
  })
}
