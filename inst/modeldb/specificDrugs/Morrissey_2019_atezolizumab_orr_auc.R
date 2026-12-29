Morrissey_2019_atezolizumab_orr_auc <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-efficacy model for OBJECTIVE",
    "RESPONSE versus Cycle-1 AUC (day 0 to 21) in adults with locally",
    "advanced or metastatic non-small cell lung cancer (NSCLC) or urothelial",
    "carcinoma (UC) treated with single-agent intravenous atezolizumab,",
    "pooled from PCD4989g, OAK and IMvigor211 (Morrissey 2019, n = 1042,",
    "Figure 1a). The probability is expit(-1.912 + 0.08358 * (AUC_ATEZO /",
    "1000)). THE EXPOSURE TERM IS NOT STATISTICALLY SIGNIFICANT (Wald P =",
    "0.4195); the flat relationship is the paper's result and the basis of",
    "its exposure-matching argument for the 840 mg every 2 weeks and 1680 mg",
    "every 4 weeks regimens, not a transcription gap. Morrissey 2019 prints",
    "no coefficients: both were recovered from the plotted fitted curve.",
    "There is no PK layer and no ODE; the exposure metric is supplied as a",
    "data column, in the source an individual prediction from the Stroh 2017",
    "atezolizumab phase I popPK model (packaged as the fixed intravenous",
    "layer of Chan_2025_atezolizumab). One of six logistic companion models",
    "plus the overall-survival model Morrissey_2019_atezolizumab_os."
  )
  reference <- paste(
    "Morrissey KM, Marchand M, Patel H, Zhang R, Wu B, Chan HP, Mecke A,",
    "Girish S, Jin JY, Winter HR, Bruno R. Alternative dosing regimens for",
    "atezolizumab: an example of model-informed drug development in the",
    "postmarketing setting. Cancer Chemother Pharmacol. 2019;84(6):1257-1267.",
    "doi:10.1007/s00280-019-03954-8.",
    "Coefficients recovered from Figure 1a."
  )
  vignette <- "Morrissey_2019_atezolizumab"
  units <- list(
    time = "n/a (static Cycle-1 landmark regression; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_ATEZO data column)",
    concentration = "prob_orr_investigator (probability of objective response, 0-1)"
  )

  covariateData <- list(
    AUC_ATEZO = list(
      description = "Model-predicted Cycle-1 atezolizumab AUC over the first 21-day cycle",
      units = "ug*day/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL serum atezolizumab AUC from day 0 to day 21 after the first dose,",
        "computed from individual PK parameters estimated with Cycle-1 data only",
        "and the Stroh 2017 phase I popPK model (Morrissey 2019 Methods, 'ER",
        "evaluations'; packaged as the fixed intravenous layer of",
        "modellib('Chan_2025_atezolizumab')). Enters LINEARLY and UNCENTRED; the",
        "model() block divides by 1000 so the slope is per 1000 ug*day/mL, as in",
        "the Shemesh_2020_atezolizumab_* siblings. Plotted exposure range of the",
        "fitted curve about 538 to 5431 ug*day/mL (Figure 1a). The 1200 mg",
        "every-3-weeks arms dominate the analysis set, so the distribution is",
        "narrow (quartile limits drawn in Figure 1a)."
      ),
      source_name = "Cycle 1 AUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1042,
    n_studies = 3,
    disease_state = "Locally advanced or metastatic non-small cell lung cancer or urothelial carcinoma (OAK and IMvigor211 patients had progressed during or after platinum-containing chemotherapy)",
    dose_range = "Atezolizumab IV every 3 weeks: 1200 mg (OAK, IMvigor211 and part of the PCD4989g UC cohort) or 1, 10, 15 or 20 mg/kg (PCD4989g)",
    regions = "Multinational",
    notes = paste(
      "Exposure-efficacy set: atezolizumab-treated NSCLC or UC patients with",
      "exposure data from PCD4989g (NSCLC and UC cohorts), the first 850",
      "randomized patients of OAK and IMvigor211 (Morrissey 2019 Table S1: 87",
      "+ 90 + 414 + 451 = 1042). ORR did not differ by tumour type, so tumour",
      "type was not included in the logistic regression. Observed event rate:",
      "164 of 1042 evaluable patients (15.7 percent); 15.6 percent of 501",
      "NSCLC and 15.9 percent of 541 UC patients. Morrissey 2019 does not",
      "tabulate age, weight, sex or race for the analysis set. Cycle-1",
      "exposure metrics were used deliberately to minimise confounding with",
      "baseline prognostic factors and with response-dependent time-varying",
      "clearance."
    )
  )

  ini({
    # ==================================================================
    # Source: Morrissey 2019 Figure 1a, the grey solid 'logistic regression
    # slope model' line of a logistic regression with the Cycle-1
    # exposure metric as the only predictor (Methods: 'studied vs
    # exposure as a continuous variable using logistic regression').
    # No coefficient is printed anywhere in the paper or its supplement,
    # so both are recovered from the drawing.
    #
    # The figure is a raster image; the fitted line was traced pixel
    # column by pixel column (26 clean columns; columns crossed by
    # quartile points, error bars or the dashed quartile limits were
    # dropped), the axes calibrated from the tick marks, and the two
    # coefficients fitted on the probability scale (residual SD about
    # 0.001 on the probability scale).
    #
    # Fitted line at the ends of the traced range: AUC_ATEZO = 538
    # -> probability 0.1358; AUC_ATEZO = 5431 -> probability 0.1884.
    #
    # Independent check (vignette): an ML logistic fit satisfies
    # sum(p_i) = number of events, and the curve evaluated at the
    # drawn median exposure reproduces the observed event rate to
    # within 0.5 percentage points.
    #
    # The intercept is the logit at zero exposure, outside the observed
    # range; only differences across the plotted range are supported.
    # ==================================================================
    logit_ref <- -1.912; label("Logit of the probability of objective response (confirmed complete or partial response, investigator-assessed RECIST 1.1) at AUC_ATEZO = 0 (unitless)")  # digitised from Figure 1a (see comment block above)
    cov_auc_atezo_logit <- 0.08358; label("Log-odds of objective response (confirmed complete or partial response, investigator-assessed RECIST 1.1) per 1000 ug*day/mL increase in Cycle-1 AUC (day 0 to 21) (unitless)")  # digitised from Figure 1a; printed Wald P = 0.4195 (not significant)

    # No between-subject variability and no residual error: the source is
    # a Bernoulli-likelihood logistic regression. The placeholder additive
    # term exists only because rxode2 requires an observation declaration;
    # see the vignette Assumptions and deviations.
    addSd_prob_orr_investigator <- fixed(0.001); label("Placeholder additive residual SD on the typical-value event probability; the source likelihood is Bernoulli; no source residual (fraction)")  # not from source; see vignette Assumptions and deviations
  })

  model({
    # Linear predictor, linear and uncentred in the exposure metric.
    logit_orr <- logit_ref + cov_auc_atezo_logit * (AUC_ATEZO / 1000)

    prob_orr_investigator <- expit(logit_orr)

    # Deterministic probability of the event. Downstream callers can
    # sample binary outcomes with rbinom(n, 1, prob_orr_investigator) on the
    # rxSolve output.
    prob_orr_investigator ~ add(addSd_prob_orr_investigator)
  })
}
