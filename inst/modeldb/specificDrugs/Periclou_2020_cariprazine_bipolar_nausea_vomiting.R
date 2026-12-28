Periclou_2020_cariprazine_bipolar_nausea_vomiting <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of the",
    "first occurrence of nausea and/or vomiting as a treatment-emergent",
    "adverse event in adults with manic or mixed episodes of bipolar I",
    "disorder treated with oral cariprazine or placebo (Periclou 2020). The",
    "logit is linear in TCave, the time-scaled average total cariprazine",
    "concentration (cariprazine + desmethyl-cariprazine +",
    "didesmethyl-cariprazine, nM, divided by the days from the start of",
    "dosing to the event or to the highest exposure) and a centred linear",
    "age term. One record per patient, no random effects and no residual",
    "error (Bernoulli likelihood). TCave enters as the CAV_TIME_SCALED covariate",
    "column; the companion population PK model is Periclou_2021_cariprazine."
  )
  reference <- paste(
    "Periclou A, Willavize S, Jaworowicz D, Passarell J, Carrothers T,",
    "Ghahramani P, Durgam S, Earley W, Kapas M, Khariton T. Relationship",
    "Between Plasma Concentrations and Clinical Effects of Cariprazine in",
    "Patients With Schizophrenia or Bipolar Mania. Clin Transl Sci.",
    "2020;13(2):362. doi:10.1111/cts.12720"
  )
  vignette <- "Periclou_2020_cariprazine"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CAV_TIME_SCALED covariate column)",
    concentration = "prob_nausea_vomiting (probability of nausea and/or vomiting, 0-1; also logit_nausea_vomiting)"
  )

  covariateData <- list(
    CAV_TIME_SCALED = list(
      description = "Time-scaled average total cariprazine concentration (TCave): the average total concentration (cariprazine + DCAR + DDCAR) on the day of the first event, or the highest one over treatment for a patient without the event, divided by the number of days from the start of dosing to that day",
      units = "nM/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Periclou 2020 Methods 'AE model development' and Results 'Modeling of",
        "TEAEs'. The average total concentration (Cave) is the total active",
        "moiety AUC over the day divided by its length, predicted from the",
        "individual population PK parameters, with the three analytes summed on",
        "the molar scale. The column is a per-patient constant. Set to 0 for",
        "placebo patients, so that the logit reduces to the placebo intercept.",
        "The companion PK model is modellib('Periclou_2021_cariprazine') (ng/mL",
        "outputs; convert with molecular weights 427.4, 413.4 and 399.7 g/mol)."
      ),
      source_name = "TWTOTCAV"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred linear term on the logit, -0.0359 * (AGE - 40) (Eq. 2.7; control stream nv1-cov-age-lin-01). Older patients were less likely to report nausea and/or vomiting.",
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 806L,
    n_studies = 2L,
    disease_state = "Adults with manic or mixed episodes of bipolar I disorder",
    dose_range = "Placebo or oral cariprazine 3-12 mg once daily for 3 weeks",
    regions = "International (United States, Eastern Europe, India and others)",
    notes = paste(
      "PK/PD safety data set of 3379 adverse-event records from 806 patients",
      "in studies RGH-MD-32 and RGH-MD-33 (Results; Table S1). Only",
      "treatment-emergent adverse events with an incidence of at least 5% were",
      "modelled; NONMEM 7.1.2, Laplacian estimation. Demographics of the",
      "safety data set are not reported separately; those of the YMRS efficacy",
      "subset are mean age 40 years, 57.5% men, 50.4% white, 24.4% black and",
      "23.7% Asian."
    )
  )

  ini({
    # Table S4 'Nausea and/or Vomiting'; Eq. 2.7. Logit(p) = logit_ref + cov_cav_time_scaled_logit * CAV_TIME_SCALED + cov_age_logit * (AGE - 40)
    logit_ref <- -2.25; label("Logit of the probability of nausea and/or vomiting on placebo (CAV_TIME_SCALED = 0) at age 40 years (unitless)") # Table S4 'Nausea and/or Vomiting', 'Logit intercept' = -2.25; expit = 0.0953
    cov_cav_time_scaled_logit <- 0.0488; label("Change in the logit of the probability of nausea and/or vomiting per nM/day of TCave (1/(nM/day))") # Table S4 'Nausea and/or Vomiting', 'Slope for TCave term' = 0.0488; 'Power for TCave term' = 1 (not estimated)
    cov_age_logit <- -0.0359; label("Change in the logit of the probability of nausea and/or vomiting per year of age above 40 (1/year)") # Table S4 'Nausea and/or Vomiting', 'Slope for Age' = -0.0359; Eq. 2.7

    # The source is a logistic regression with one record per patient
    # (Bernoulli likelihood, no random effect, no residual). This tiny
    # fixed additive residual is not a published quantity; it only gives
    # rxode2 an error model to attach to the probability output.
    addSd_prob_nausea_vomiting <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli without a residual (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    logit_nausea_vomiting <- logit_ref + cov_cav_time_scaled_logit * CAV_TIME_SCALED +
      cov_age_logit * (AGE - 40)
    prob_nausea_vomiting <- expit(logit_nausea_vomiting)

    prob_nausea_vomiting ~ add(addSd_prob_nausea_vomiting)
  })
}
