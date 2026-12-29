Schmulenson_2023_fluorouracil_neuropathy_grade2 <- function() {
  description <- paste(
    "Univariable logistic-regression model for the probability of CTCAE grade >= 2",
    "polyneuropathy as a function of the CT-derived L3 back-muscle (erector spinae +",
    "quadratus lumborum) skeletal muscle index in adult oncology outpatients on",
    "infusional 5-fluorouracil-based chemotherapy (Schmulenson 2023, n = 111). The",
    "probability is expit(-0.778 + log(0.524) * CT_DORSAL_MUSCLE_INDEX), with the",
    "index in cm^2/m^2 entering linearly and uncentred. The slope is the log of the",
    "printed odds ratio 0.524 per 1 cm^2/m^2; the paper prints no intercept, which",
    "was recovered from the fitted curve of Figure 2 (right panel) with the slope",
    "held at the printed value. There is no drug-exposure term and no PK layer. No",
    "between-subject variability and no residual error are estimated (Bernoulli",
    "likelihood)."
  )
  reference <- "Schmulenson E, Zimmermann N, Mueller L, Kapsa S, Sihinevich I, Jaehde U. Influence of the skeletal muscle index on pharmacokinetics and toxicity of fluorouracil. Cancer Med. 2023;12(3):2580-2589. doi:10.1002/cam4.5118"
  vignette <- "Schmulenson_2023_fluorouracil"
  units <- list(
    time = "n/a (static logistic regression; no time dimension)",
    dosing = "n/a (no dose events)",
    concentration = "prob_peripheral_neuropathy_grade2 (probability of CTCAE grade >= 2 polyneuropathy, 0-1; also logit_peripheral_neuropathy_grade2)"
  )

  covariateData <- list(
    CT_DORSAL_MUSCLE_INDEX = list(
      description = "Skeletal muscle index of the back muscle (erector spinae + quadratus lumborum) at the L3 vertebral level: muscle area / height^2",
      units = "cm^2/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred. Measured with sliceOmatic at L3 in a narrow 35-50 HU window (Methods, Image analysis; Supplement S1 Table S1-1), which gives lower absolute values than the conventional -29 to 150 HU window; a value measured with another window is not on this scale. Cohort median 3.78, range 0.94-8.41 cm^2/m^2 (Table 1).",
      source_name = "SMI back muscle"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    n_observations = "One binary grade >= 2 polyneuropathy record per patient; observed 9 events (8.1% of patients; Supplement S4 Table S4-1)",
    age_range = "35-84 years (median 64)",
    sex_female_pct = 100 * 36 / 111,
    disease_state = "Adult cancer patients on infusional 5-FU-based chemotherapy (colorectal, gastroesophageal, pancreatic and other cancers); adverse events graded with CTCAE v5.0 at each visit, grades 0-1 coded 0 and grades 2-4 coded 1. Many regimens included oxaliplatin, cisplatin or paclitaxel, which are themselves neurotoxic; concomitant chemotherapy was not adjusted for.",
    dose_range = "5-FU 1441-3641 mg/m^2 (median 2283) as a 24-h continuous IV infusion, with folinate and other agents by regimen.",
    regions = "Germany (oncological outpatient clinic UnterEms, Leer; 2014-2020)",
    notes = "Retrospective routine-care data. Polyneuropathy grade >= 2 was significantly associated with the back-muscle SMI (OR 0.524, 95% CI 0.287-0.900) and with no other SMI measure (Table S4-2)."
  )

  ini({
    # Figure 2 (right panel): logit(p) = logit_ref + cov_ct_dorsal_muscle_index_logit * CT_DORSAL_MUSCLE_INDEX.
    # The maintainers digitised the fitted (black) curve: axis ticks
    # calibrated, the curve tracked column by column over 0.94-6.68 cm^2/m^2.
    # A free two-parameter fit of logit(p) on the index gives a slope of
    # -0.648, against log(0.524) = -0.646 from the printed odds ratio, which
    # confirms the linear-uncentred form; the intercept is the median over
    # the curve of logit(p) - log(0.524) * x.
    logit_ref <- -0.778; label("Logit of the probability of grade >= 2 polyneuropathy at a back-muscle SMI of zero (unitless)") # figure-derived: Figure 2 right panel fitted curve with the slope fixed at log(0.524); not printed
    cov_ct_dorsal_muscle_index_logit <- log(0.524); label("Log-odds of grade >= 2 polyneuropathy per 1 cm^2/m^2 increase in back-muscle SMI (m^2/cm^2)") # Supplement S4 Table S4-2 'Back muscle / Polyneuropathy' OR 0.524 (95% CI 0.287-0.900); Results '48%' lower probability per 1 cm^2/m^2

    # The source is a binomial logistic regression (Bernoulli likelihood, no
    # random effects). This residual exists only so rxode2 has an error
    # model to attach to the typical-value probability.
    addSd_prob_peripheral_neuropathy_grade2 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Index enters linearly and uncentred (Methods, Equation 2), so logit_ref
    # is the logit at an index of zero, below the observed range.
    logit_peripheral_neuropathy_grade2 <- logit_ref + cov_ct_dorsal_muscle_index_logit * CT_DORSAL_MUSCLE_INDEX

    prob_peripheral_neuropathy_grade2 <- expit(logit_peripheral_neuropathy_grade2)

    prob_peripheral_neuropathy_grade2 ~ add(addSd_prob_peripheral_neuropathy_grade2)
  })
}
