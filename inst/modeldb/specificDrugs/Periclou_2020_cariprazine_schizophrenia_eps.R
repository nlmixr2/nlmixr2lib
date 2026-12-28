Periclou_2020_cariprazine_schizophrenia_eps <- function() {
  description <- paste(
    "Logistic-regression exposure-safety model for the probability of the",
    "first occurrence of extrapyramidal symptoms without akathisia or",
    "restlessness as a treatment-emergent adverse event in adults with",
    "schizophrenia treated with oral cariprazine or placebo (Periclou 2020).",
    "The logit is a power function of TCave normalised to 1.52 nM/day, the",
    "time-scaled average total cariprazine concentration (cariprazine +",
    "desmethyl-cariprazine + didesmethyl-cariprazine, nM, divided by the",
    "days from the start of dosing to the event or to the highest exposure).",
    "One record per patient, no random effects and no residual error",
    "(Bernoulli likelihood). TCave enters as the CAV_TIME_SCALED covariate column; the",
    "companion population PK model is Periclou_2021_cariprazine."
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
    concentration = "prob_eps_no_akathisia (probability of extrapyramidal symptoms without akathisia or restlessness, 0-1; also logit_eps_no_akathisia)"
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
    n_subjects = 1887L,
    n_studies = 7L,
    disease_state = "Adults with schizophrenia",
    dose_range = "Placebo or oral cariprazine once daily (1.5-12 mg/day in the efficacy studies)",
    regions = "United States and multinational (Eastern Europe, India and others)",
    notes = paste(
      "PK/PD safety data set of 7548 adverse-event records from 1887 patients",
      "in studies RGH-MD-01, RGH-MD-02, RGH-MD-03, RGH-MD-04, RGH-MD-05,",
      "RGH-MD-16 and RGH-MD-18 (Results; Table S1). Only treatment-emergent",
      "adverse events with an incidence of at least 5% were modelled; NONMEM",
      "7.1.2, Laplacian estimation. Demographics of the safety data set are",
      "not reported separately; those of the PANSS efficacy subset are mean",
      "age 38 years, 71.4% men, 42.7% white, 34.8% black and 17.3% Asian."
    )
  )

  ini({
    # Table S3 'EPS without Akathisia or Restlessness'; Eq. 1.11. Logit(p) = logit_ref + cov_cav_time_scaled_logit * (CAV_TIME_SCALED / 1.52)^cov_cav_time_scaled_logit_pow
    logit_ref <- -2.78; label("Logit of the probability of extrapyramidal symptoms without akathisia or restlessness on placebo (CAV_TIME_SCALED = 0) (unitless)") # Table S3 'EPS without Akathisia or Restlessness', 'Logit intercept' = -2.78; expit = 0.0584
    cov_cav_time_scaled_logit <- 0.787; label("Logit increment of the probability of extrapyramidal symptoms without akathisia or restlessness at TCave = 1.52 nM/day (unitless)") # Table S3 'EPS without Akathisia or Restlessness', 'Slope for TCave term' = 0.787
    cov_cav_time_scaled_logit_pow <- 0.626; label("Power exponent on (TCave / 1.52 nM/day) in the exposure term (unitless)") # Table S3 'EPS without Akathisia or Restlessness', 'Power for TCave term' = 0.626; normaliser 1.52 nM/day from Eq. 1.11 and Supplementary Material S1

    # The source is a logistic regression with one record per patient
    # (Bernoulli likelihood, no random effect, no residual). This tiny
    # fixed additive residual is not a published quantity; it only gives
    # rxode2 an error model to attach to the probability output.
    addSd_prob_eps_no_akathisia <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli without a residual (fraction)") # not from source; see the vignette Assumptions and deviations
  })

  model({
    # Supplementary Material S1 prints this model's control stream with a
    # RACA (Asian) additive shift on the logit. Neither the
    # final equation nor the parameter table carries a race term or a
    # value for one, so the race shift is not part of the published final
    # model and is omitted (see the vignette Assumptions and deviations).
    logit_eps_no_akathisia <- logit_ref + cov_cav_time_scaled_logit * (CAV_TIME_SCALED / 1.52)^cov_cav_time_scaled_logit_pow
    prob_eps_no_akathisia <- expit(logit_eps_no_akathisia)

    prob_eps_no_akathisia ~ add(addSd_prob_eps_no_akathisia)
  })
}
