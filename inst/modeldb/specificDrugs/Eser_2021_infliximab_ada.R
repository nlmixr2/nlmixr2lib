Eser_2021_infliximab_ada <- function() {
  description <- paste0(
    "Logistic model of anti-drug antibody (ADA) formation at any time after ",
    "baseline versus the individual initial infliximab clearance and body ",
    "weight in adults with rheumatoid arthritis on methotrexate (PLANETRA, ",
    "3 mg/kg infliximab or CT-P13; Eser 2021). Odds ratios 1.78 per ",
    "0.1 L/day of clearance and 1.19 per 10 kg. Clearance is the ",
    "individual baseline clearance from modellib('Eser_2021_infliximab'), ",
    "supplied as the CL_INDIV column. The intercept is not printed and is ",
    "read from Figure 3. Typical-value model."
  )
  reference <- paste(
    "Eser A, Reinisch W, Schreiber S, Ahmad T, Boulos S, Mould DR.",
    "Increased Induction Infliximab Clearance Predicts Early Antidrug",
    "Antibody Detection. J Clin Pharmacol. 2021;61(2):224.",
    "doi:10.1002/jcph.1732.",
    "Clearance supplied by modellib('Eser_2021_infliximab').",
    sep = " "
  )
  vignette <- "Eser_2021_infliximab"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; clearance enters as the CL_INDIV covariate column)",
    concentration = "prob_ada (probability of ADA formation at any post-baseline visit, 0-1)"
  )

  covariateData <- list(
    CL_INDIV = list(
      description = "Individual initial (baseline) infliximab clearance",
      units = "L/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "The individual estimated baseline clearance from the population PK ",
        "model (modellib('Eser_2021_infliximab'), ADA-negative at baseline), ",
        "entering the logit linearly and uncentred. Figure 3A plots it in ",
        "L/hr (0.003-0.017 L/hr = 0.072-0.408 L/day); the odds ratio is ",
        "printed per 0.1 L/day. Mean 0.364 L/day in patients who became ",
        "ADA-positive and 0.264 L/day in those who did not (Results)."
      ),
      source_name = "Initial infliximab clearance"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred; odds ratio 1.19 per 10 kg (Figure 3B table).",
      source_name = "Body weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 602L,
    n_studies = 1L,
    n_observations = "ADA assessed at weeks 0, 14, 30 and 54; 320 of 602 patients (53.2%) ADA-positive at any post-baseline visit",
    age_range = "18-75 years",
    age_mean = "48.8 years",
    weight_range = "36-134 kg",
    weight_mean = "70.3 kg",
    sex_female_pct = 82.6,
    disease_state = "Active rheumatoid arthritis on methotrexate (PLANETRA)",
    dose_range = "3 mg/kg infliximab or CT-P13 as 2-hour IV infusions at weeks 0, 2 and 6, then every 8 weeks to week 54",
    regions = "Europe, Asia, Latin America and the Middle East (19 countries)",
    notes = "Baseline demographics from Eser 2021 Tables 1-2 (PLANETRA column). The Results describe the PK/PD dataset once as 614 patients; Tables 1-2 and the incidence denominator use 602."
  )

  ini({
    # Figure 3 tables: odds ratios per 0.1 L/day clearance and per 10 kg body
    # weight; slopes are their natural logs divided by the increment.
    logite0 <- -2.638; label("Logit of ADA formation at zero clearance and zero body weight (unitless)") # Digitized from Figure 3 (not printed); see vignette 'Intercept from Figure 3'
    cov_cl_indiv_ada <- log(1.78) / 0.1; label("Log-odds of ADA formation per L/day of individual baseline clearance (day/L)") # Figure 3A table 'OR 1.78 per 0.1 L/day increase in clearance'
    cov_wt_ada <- log(1.19) / 10; label("Log-odds of ADA formation per kg of body weight (1/kg)") # Figure 3B table 'OR 1.19 per 10 kg increase in weight'

    addSd_prob_ada <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_ada <- logite0 + cov_cl_indiv_ada * CL_INDIV + cov_wt_ada * WT
    prob_ada <- expit(logit_ada)
    prob_ada ~ add(addSd_prob_ada)
  })
}
