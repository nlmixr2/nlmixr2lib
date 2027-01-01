Periclou_2020_cariprazine_bipolar_parkinsonism <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of the",
    "first occurrence of the parkinsonism cluster as a treatment-emergent",
    "adverse event in adults with manic or mixed episodes of bipolar I",
    "disorder treated with oral cariprazine or placebo (Periclou 2020). The",
    "logit is linear in TCave, the time-scaled average total cariprazine",
    "concentration (cariprazine + desmethyl-cariprazine +",
    "didesmethyl-cariprazine, nM, divided by the days from the start of",
    "dosing to the event or to the highest exposure). One record per",
    "patient, no random effects and no residual error (Bernoulli",
    "likelihood). TCave enters as the CAV_TIME_SCALED covariate column; the companion",
    "population PK model is Periclou_2021_cariprazine."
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
    concentration = "prob_parkinsonism (probability of the parkinsonism cluster, 0-1; also logit_parkinsonism)"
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
    # Table S4 'Parkinsonism'; Eq. 2.8. Logit(p) = logit_ref + cov_cav_time_scaled_logit * CAV_TIME_SCALED
    logit_ref <- -2.47; label("Logit of the probability of the parkinsonism cluster on placebo (CAV_TIME_SCALED = 0) (unitless)") # Table S4 'Parkinsonism', 'Logit intercept' = -2.47; expit = 0.0780
    cov_cav_time_scaled_logit <- 0.15; label("Change in the logit of the probability of the parkinsonism cluster per nM/day of TCave (1/(nM/day))") # Table S4 'Parkinsonism', 'Slope for TCave term' = 0.15; 'Power for TCave term' = 1 (not estimated)

    # The source is a logistic regression with one record per patient
    # (Bernoulli likelihood, no random effect, no residual). This tiny
    # fixed additive residual is not a published quantity; it only gives
    # rxode2 an error model to attach to the probability output.
    addSd_prob_parkinsonism <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli without a residual (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    # Supplementary Material S1 prints this model's control stream with a
    # RACBO (Black or Other) and RACA (Asian) additive shifts on the logit. Neither the
    # final equation nor the parameter table carries a race term or a
    # value for one, so the race shift is not part of the published final
    # model and is omitted (see the vignette Assumptions and deviations).
    logit_parkinsonism <- logit_ref + cov_cav_time_scaled_logit * CAV_TIME_SCALED
    prob_parkinsonism <- expit(logit_parkinsonism)

    prob_parkinsonism ~ add(addSd_prob_parkinsonism)
  })
}
