Wang_2020_lanadelumab_conmed_antiinflammatory <- function() {
  description <- "Logistic exposure-response model for the probability that a patient with hereditary angioedema in the HELP open-label extension used concomitant anti-inflammatory or antirheumatic drugs for at least 20% of the treatment duration, as a function of the lanadelumab steady-state AUC over 4 weeks (Wang 2020, Supplementary Figure S43). Coefficients digitised from the fitted curve; no coefficient is printed."
  reference <- paste(
    "Wang Y, Marier JF, Kassir N, Chang C, Martin P.",
    "Pharmacokinetics, pharmacodynamics, and exposure-response of lanadelumab",
    "for hereditary angioedema.",
    "Clin Transl Sci. 2020;13(6):1208-1216. doi:10.1111/cts.12806.",
    "Supplementary Figure S43.",
    sep = " "
  )
  vignette <- "Wang_2020_lanadelumab"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_LANADELUMAB_SS covariate column)",
    concentration = "prob_conmed_antiinflammatory (probability of anti-inflammatory or antirheumatic drug use for >= 20% of the treatment duration, 0-1; also logit_conmed_antiinflammatory)"
  )

  covariateData <- list(
    AUC_LANADELUMAB_SS = list(
      description = "Lanadelumab steady-state plasma AUC over a 4-week interval (AUC0-4weeks,ss)",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters linearly and uncentred on the logit. Derived in the source from the individual",
        "PopPK predictions of modellib('Wang_2020_lanadelumab'); for 300 mg Q2W it is twice the",
        "dosing-interval AUC, 2 * 1000 * 300 / (24 * CL/F in L/h). Quartile boundaries in the",
        "HELP OLE analysis set were 696, 935 and 1130 ug*day/mL (Figure S43)."
      ),
      source_name = "AUC0-4Week,ss"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 1L,
    age_range = "12-75 years",
    weight_range = "36.7-178 kg",
    sex_female_pct = 67.5,
    race_ethnicity = "Predominantly White (93.4%; Supplementary Table S3)",
    disease_state = "Type I or II hereditary angioedema",
    dose_range = "Lanadelumab 300 mg SC Q2W (open-label)",
    regions = "Multinational (HELP OLE; not itemised)",
    notes = paste(
      "HELP OLE (DX-2930-04; NCT02741596), 109 rollover and 103 nonrollover patients; Figure S43",
      "shows 4 exposure quartiles of 53 patients each with 22, 14, 10 and 6 anti-inflammatory or antirheumatic drug users",
      "(52 of 212). Concomitant use was defined as use for >= 20% of the treatment duration."
    )
  )

  ini({
    # Supplementary Figure S43 prints only the curve ('P-value = 0.000438').
    # Least-squares fit of logit(p) on AUC to the 2510 pixel columns of the
    # blue fitted curve (axis ticks located in the image; maximum
    # back-transformed error 0.006). The fit predicts 50.8 users against the
    # 52 observed at the quartile medians, as a maximum-likelihood logistic
    # fit must.
    logit_ref <- 0.6558
    label("Logit of the probability of anti-inflammatory or antirheumatic drug use at zero lanadelumab exposure (unitless)") # figure-derived: Figure S43 fitted curve, p = 0.658 at AUC 0
    cov_auc_logit <- -0.002009
    label("Log-odds of anti-inflammatory or antirheumatic drug use per 1 ug*day/mL increase in AUC_LANADELUMAB_SS (unitless)") # figure-derived: Figure S43 fitted curve, p = 0.205 at AUC 1000 and 0.034 at AUC 2000

    # The source likelihood is Bernoulli; this placeholder exists only so
    # rxode2 has an error model to attach to the typical-value probability.
    addSd_prob_conmed_antiinflammatory <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_conmed_antiinflammatory <- logit_ref + cov_auc_logit * AUC_LANADELUMAB_SS
    prob_conmed_antiinflammatory <- expit(logit_conmed_antiinflammatory)
    prob_conmed_antiinflammatory ~ add(addSd_prob_conmed_antiinflammatory)
  })
}
