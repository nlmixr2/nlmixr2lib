Krishnan_2021_docetaxel_newlesion <- function() {
  description <- paste(
    "Logistic models for the probability of new-lesion appearance at a",
    "scheduled tumor scan and of dropout from tumor-size follow-up in",
    "HER2-negative metastatic breast cancer treated with docetaxel 100 mg/m^2",
    "every 3 weeks (Krishnan 2021, docetaxel arm of AVADO). The new-lesion logit",
    "increases with the log of the model-predicted diameter of the lesion that",
    "was largest at baseline (LD_LARGEST), with three or more liver target",
    "lesions at baseline (LIVER_LESIONS_GE3) and with log time since the first",
    "dose. The dropout logit increases with a new lesion (NEW_LESION) and with",
    "RECIST-style progression of the sum of longest diameters (PROGRESSION_SLD).",
    "The two logits were estimated jointly; their tumor-size inputs come from the",
    "lesion model modellib('Krishnan_2021_docetaxel'). Outputs are the per-record",
    "probabilities prob_new_lesion and prob_dropout.",
    sep = " "
  )
  reference <- paste(
    "Krishnan SM, Friberg LE, Bruno R, Beyer U, Jin JY, Karlsson MO.",
    "Tumor growth inhibition modeling of individual lesion dynamics and",
    "interorgan variability in HER2-negative breast cancer patients treated",
    "with docetaxel. CPT Pharmacometrics Syst Pharmacol. 2021;10(5):511-521.",
    "doi:10.1002/psp4.12629.",
    "Final estimates are in Table 3. Sister model files from the same paper:",
    "modellib('Krishnan_2021_docetaxel') (lesion model) and",
    "modellib('Krishnan_2021_docetaxel_os') (overall survival).",
    sep = " "
  )
  vignette <- "Krishnan_2021_docetaxel"

  units <- list(
    time = "week",
    dosing = "n/a (no dose events; docetaxel acts through the lesion-model covariate LD_LARGEST)",
    concentration = "probability (prob_new_lesion and prob_dropout are per-record probabilities, 0-1)"
  )

  covariateData <- list(
    LD_LARGEST = list(
      description = "Model-predicted longest diameter, at the record's time, of the target lesion that was largest at baseline.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      source_name = "Largest_lesion(t) (Table 3)",
      notes = paste(
        "Time-varying. The individual prediction of the lesion model (modellib('Krishnan_2021_docetaxel'), output tumor_size) for the patient's largest baseline lesion; the paper fitted this model sequentially on the lesion-model predictions (PPP&D-like approach, Methods).",
        "Enters the logit as log(LD_LARGEST) with LD_LARGEST in mm; the paper does not print the scale of this predictor (see the vignette).",
        sep = " "
      )
    ),
    LIVER_LESIONS_GE3 = list(
      description = "Indicator of three or more liver target lesions at baseline (1 = three or more, 0 = fewer than three).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (fewer than three liver target lesions at baseline, including none)",
      source_name = ">=3 Liver lesion (Table 3)",
      notes = "Time-fixed. The Results report it as a 62% higher risk of a new lesion (HR = 1.62 = exp(0.481))."
    ),
    NEW_LESION = list(
      description = "Time-varying indicator that a new lesion has been identified at or before the record's scan (0 until the scan that first shows a new lesion, 1 from then on).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no new lesion identified yet)",
      source_name = "New_lesion (Table 3)",
      notes = "Used only in the dropout logit. On the scan that first shows a new lesion, NEW_LESION is 1 for the dropout probability of that scan."
    ),
    PROGRESSION_SLD = list(
      description = "Time-varying indicator of disease progression by the sum of longest diameters: 1 when the SLD at the record's scan is at least 20% above its nadir so far and at least 5 mm above it, 0 otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no SLD progression at this scan)",
      source_name = "Disease_progression (Table 3 footnote: '20% increase in SLD from tumor nadir and an absolute increase of 5 mm')",
      notes = "Used only in the dropout logit. The nadir includes the baseline SLD. The SLD is the sum over the patient's target lesions (RECIST 1.0, up to 10 lesions)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 183L,
    n_studies = 1L,
    age_range = "29-83 years",
    age_median = "55 years",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "HER2-negative metastatic breast cancer with at least one measurable target lesion (docetaxel arm of the phase III AVADO trial, NCT00333775)",
    dose_range = "docetaxel 100 mg/m^2 as a 1-h infusion on day 1 of each 3-week cycle until progression or intolerable toxicity",
    regions = "not reported (multinational phase III trial)",
    n_new_lesion = 121L,
    notes = paste(
      "Krishnan 2021 Table 1: 121 of 183 patients (66%) developed a new lesion, at a median of 34.4 weeks (range 5.43-111).",
      "Lesions were measured by CT every 9 weeks for the first 36 weeks and every 12 weeks thereafter (RECIST 1.0).",
      "Dropout was the end of docetaxel treatment for progression, another event, or the scheduled end of the trial (Methods).",
      sep = " "
    )
  )

  paper_specific_parameters <- c("logitprob_new_lesion", "logitprob_dropout")

  ini({
    # Krishnan 2021 Table 3. Both logits were estimated jointly with the
    # Laplace method (Methods, Model development and evaluation).
    logitprob_new_lesion <- -7.07
    label("Logit of the probability of a new lesion at a scan, intercept (unitless)") # Table 3: InterceptNew_lesion = -7.07 (RSE 8.0%)
    cov_ld_largest_prob_new_lesion <- 0.488
    label("Change in the new-lesion logit per unit log of the largest baseline lesion's predicted diameter in mm (unitless)") # Table 3: beta Largest_lesion(t) = 0.488 (RSE 23%)
    cov_liver_lesions_ge3_prob_new_lesion <- 0.481
    label("Change in the new-lesion logit with three or more liver target lesions at baseline (unitless)") # Table 3: beta >3 Liver lesion = 0.481 (RSE 47%)
    cov_time_prob_new_lesion <- 0.502
    label("Change in the new-lesion logit per unit log of time since the first dose in hours (unitless)") # Table 3: beta Time = 0.502 (RSE 24%)

    logitprob_dropout <- -4.59
    label("Logit of the probability of dropout from tumor follow-up at a record, intercept (unitless)") # Table 3: InterceptDropout = -4.59 (RSE 3.0%)
    cov_new_lesion_prob_dropout <- 2.88
    label("Change in the dropout logit after a new lesion (unitless)") # Table 3: beta New_lesion = 2.88 (RSE 7.0%)
    cov_progression_sld_prob_dropout <- 1.99
    label("Change in the dropout logit with SLD progression (unitless)") # Table 3: beta Disease_progression = 1.99 (RSE 14%)

    # The likelihood of both models is Bernoulli; the placeholder residuals
    # only let nlmixr2 accept the two probability outputs.
    addSd_prob_new_lesion <- fixed(0.001)
    label("Placeholder additive residual SD on the new-lesion probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
    addSd_prob_dropout <- fixed(0.001)
    label("Placeholder additive residual SD on the dropout probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    # Time in the new-lesion logit is log(hours since the first dose); model
    # time is in weeks. The paper does not print the unit; hours reproduce the
    # observed Kaplan-Meier curve of Figure 2 and weeks or days do not (see the
    # vignette). The logit is evaluated at scans (t > 0).
    t_hr <- t * 168
    logit_new_lesion <- logitprob_new_lesion +
      cov_ld_largest_prob_new_lesion * log(LD_LARGEST) +
      cov_liver_lesions_ge3_prob_new_lesion * LIVER_LESIONS_GE3 +
      cov_time_prob_new_lesion * log(t_hr)
    prob_new_lesion <- expit(logit_new_lesion)

    logit_dropout <- logitprob_dropout +
      cov_new_lesion_prob_dropout * NEW_LESION +
      cov_progression_sld_prob_dropout * PROGRESSION_SLD
    prob_dropout <- expit(logit_dropout)

    prob_new_lesion ~ add(addSd_prob_new_lesion)
    prob_dropout ~ add(addSd_prob_dropout)
  })
}
