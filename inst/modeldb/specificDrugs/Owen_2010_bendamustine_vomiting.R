Owen_2010_bendamustine_vomiting <- function() {
  description <- paste(
    "Binomial logistic-regression model for the occurrence of VOMITING",
    "(any treatment-related event during treatment) in adults with",
    "rituximab-refractory indolent B-cell non-Hodgkin's lymphoma receiving",
    "intravenous bendamustine 120 mg/m2 on Days 1 and 2 of 21-day cycles",
    "(Owen 2010, n = 80). No exposure measure was a significant predictor;",
    "the retained predictors are female sex and the number of prior",
    "(non-bendamustine) treatment courses: P = expit(-1.2435 + 1.4304 *",
    "SEXF - 0.4025 * (N_PRIOR_LINES - 3)). No ODE, no random effect, no",
    "residual error (Bernoulli likelihood)."
  )
  reference <- paste(
    "Owen JS, Melhem M, Passarell JA, D'Andrea D, Darwish M, Kahl B.",
    "Bendamustine pharmacokinetic profile and exposure-response",
    "relationships in patients with indolent non-Hodgkin's lymphoma.",
    "Cancer Chemother Pharmacol. 2010;66(6):1039-1049.",
    "doi:10.1007/s00280-010-1254-8.",
    "Equation transcribed from the Figure 6 (lower panel) legend."
  )
  vignette <- "Owen_2010_bendamustine"
  units <- list(
    time = "n/a (static landmark safety regression; no time dimension)",
    dosing = "n/a (no dose events)",
    concentration = "prob_vomiting (probability of vomiting, 0-1; also logit_vomiting)"
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Figure 6 legend: 'SEX is an indicator variable 1=Female and",
        "0=Male', identical in orientation to the canonical SEXF, so no",
        "recoding."
      ),
      source_name = "SEX"
    ),
    N_PRIOR_LINES = list(
      description = "Number of prior (non-bendamustine) treatment courses at baseline",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Owen 2010 'number of prior treatment courses (non-bendamustine;",
        "at baseline)', range 1-10, median 3 (Table 3). Enters LINEARLY on",
        "the logit, centred at 3 (Figure 6 equation, 'Previous #",
        "Treatments - 3')."
      ),
      source_name = "Previous # Treatments"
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
    dose_range = "Bendamustine HCl 120 mg/m2 as a 60-minute IV infusion on Days 1 and 2 of six 21-day cycles",
    regions = "North America (multicentre phase 3 study)",
    notes = paste(
      "Owen 2010 Table 3 (efficacy and safety dataset). 25 of 80 patients",
      "(31 percent) had at least one occurrence of vomiting; 80 percent",
      "received prophylactic antiemetics. Prior treatment courses: median",
      "3, range 1-10."
    )
  )

  ini({
    # Owen 2010 Figure 6 (lower panel) legend:
    #   P(vomiting) = exp(-1.2435 + 1.4304*SEX - 0.4025*(Previous # Treatments - 3)) /
    #                 (1 + exp(...))
    logit_ref <- -1.2435; label("Logit of the probability of vomiting for a man with 3 prior treatment courses (unitless)") # Figure 6 equation: intercept -1.2435
    cov_sexf_logit <- 1.4304; label("Log-odds of vomiting for women relative to men (unitless)") # Figure 6 equation: SEX coefficient 1.4304
    cov_nprior_logit <- -0.4025; label("Log-odds of vomiting per additional prior treatment course (unitless)") # Figure 6 equation: coefficient -0.4025 on (Previous # Treatments - 3)

    addSd_prob_vomiting <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_vomiting <- logit_ref + cov_sexf_logit * SEXF + cov_nprior_logit * (N_PRIOR_LINES - 3)
    prob_vomiting <- expit(logit_vomiting)
    prob_vomiting ~ add(addSd_prob_vomiting)
  })
}
