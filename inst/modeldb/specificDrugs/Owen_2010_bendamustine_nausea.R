Owen_2010_bendamustine_nausea <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-safety model for the occurrence",
    "of NAUSEA (any treatment-related event during treatment) in adults with",
    "rituximab-refractory indolent B-cell non-Hodgkin's lymphoma receiving",
    "intravenous bendamustine 120 mg/m2 on Days 1 and 2 of 21-day cycles",
    "(Owen 2010, n = 80, 80 percent on prophylactic antiemetics). The",
    "probability is expit(1.1329 + 0.042 * (CMAX - 5878.2) / 100), where",
    "CMAX is the individual Cycle-1 bendamustine Cmax in ng/mL predicted by",
    "the companion parent population PK model (Owen_2010_bendamustine).",
    "Bendamustine Cmax was the only exposure measure significantly related",
    "to any efficacy or safety endpoint (p = 0.013). No ODE, no random",
    "effect, no residual error (Bernoulli likelihood)."
  )
  reference <- paste(
    "Owen JS, Melhem M, Passarell JA, D'Andrea D, Darwish M, Kahl B.",
    "Bendamustine pharmacokinetic profile and exposure-response",
    "relationships in patients with indolent non-Hodgkin's lymphoma.",
    "Cancer Chemother Pharmacol. 2010;66(6):1039-1049.",
    "doi:10.1007/s00280-010-1254-8.",
    "Equation transcribed from the Figure 6 (upper panel) legend."
  )
  vignette <- "Owen_2010_bendamustine"
  units <- list(
    time = "n/a (static landmark safety regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX data column)",
    concentration = "prob_nausea (probability of nausea, 0-1; also logit_nausea)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Model-predicted Cycle-1 maximum plasma bendamustine concentration",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma bendamustine, Cycle 1, from the individual Bayesian",
        "(empirical-Bayes) parameter estimates of the parent population PK",
        "model (modellib('Owen_2010_bendamustine')). Enters LINEARLY,",
        "CENTRED at 5878.2 ng/mL and SCALED PER 100 ng/mL as printed in the",
        "Figure 6 equation. Owen 2010 Results: 25th / 75th percentiles",
        "5001.20 / 6567.20 ng/mL, median 5839 ng/mL."
      ),
      source_name = "CMAX"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 80,
    n_studies = 1,
    age_range = "31-84 years",
    age_median = "57.5 years",
    bsa_median = "2.00 m^2",
    sex_female_pct = 37.5,
    race_ethnicity = c(Caucasian = 88.8, Black = 6.3, Asian = 1.3, Hispanic = 1.3, Other = 2.5),
    disease_state = "Rituximab-refractory indolent B-cell non-Hodgkin's lymphoma",
    dose_range = "Bendamustine HCl 120 mg/m2 as a 60-minute IV infusion on Days 1 and 2 of six 21-day cycles; 25 percent had a dose reduction to 90 or 60 mg/m2",
    regions = "North America (multicentre phase 3 study)",
    notes = paste(
      "Owen 2010 Table 3 (efficacy and safety dataset). 59 of 80 patients",
      "(74 percent) had at least one occurrence of nausea; 64 of 80",
      "received prophylactic antiemetics (mainly 5-HT3 antagonists), which",
      "precluded assessing antiemetic use as a covariate."
    )
  )

  ini({
    # Owen 2010 Figure 6 (upper panel) legend:
    #   P(nausea) = exp[1.1329 + 0.042 * ((CMAX - 5878.2)/100)] /
    #               (1 + exp[...])
    # Cross-check against the Results text: P = 0.68 at Cmax 5001.20 ng/mL
    # and 0.81 at 6567.20 ng/mL (reproduced: 0.682 and 0.806).
    logit_ref <- 1.1329; label("Logit of the probability of nausea at CMAX = 5878.2 ng/mL (unitless)") # Figure 6 equation: intercept 1.1329
    cov_cmax_logit <- 0.042; label("Log-odds of nausea per 100 ng/mL increase in Cycle-1 bendamustine Cmax (unitless)") # Figure 6 equation: slope 0.042 per 100 ng/mL (Results: OR 1.00043 per ng/mL, 95% CI 1.00000-1.00088, p = 0.013)

    addSd_prob_nausea <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_nausea <- logit_ref + cov_cmax_logit * ((CMAX - 5878.2) / 100)
    prob_nausea <- expit(logit_nausea)
    prob_nausea ~ add(addSd_prob_nausea)
  })
}
