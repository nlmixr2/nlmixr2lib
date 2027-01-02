FDA_2014_omalizumab_uas7 <- function() {
  description <- paste(
    "Landmark logistic Emax exposure-response model for the probability of a",
    "complete UAS7 response (urticaria activity score over 7 days = 0) at",
    "week 12 in adolescents and adults with chronic idiopathic (spontaneous)",
    "urticaria treated with placebo or omalizumab 75, 150 or 300 mg SC every",
    "4 weeks, fitted by the sponsor (Genentech, S-PLUS 8.2) to the pooled",
    "phase 3 studies Q4881g and Q4882g and printed in the FDA clinical",
    "pharmacology review of BLA 103976 supplement 5211 (2014).",
    "logit(P) = -2.73 + 0.013 * (WT - 80) + 4.1 * Cp / (Cp + 21.5), where Cp",
    "is the observed week-12 trough total omalizumab concentration (ug/mL;",
    "0 for placebo). There is no PK layer: Cp arrives as the CTROUGH column,",
    "for which modellib('FDA_2014_omalizumab_tmdd') can supply a prediction."
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Pharmacometrics Review, section 3.2",
    "'Sponsors' Exposure-Response Analysis'), Xolair (omalizumab),",
    "BLA 103976 supplement 5211 (chronic idiopathic urticaria), approval",
    "21 March 2014. Drugs@FDA review package 103976Orig1s5211, PDF pages",
    "260-268 (equation on PDF page 265).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/103976Orig1s5211.pdf."
  )
  vignette <- "FDA_2014_omalizumab_ciu"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "prob_uas7_complete (probability of UAS7 = 0 at week 12, 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Observed week-12 trough (pre-dose) serum total omalizumab concentration (Cmin_W12)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Total omalizumab measured before the week-12 dose, after three 4-weekly doses (weeks 0, 4 and 8). Enters uncentred through Cp / (Cp + EC50); placebo patients take 0, so logite0 is the placebo logit. The sponsor used observed troughs, and for patients with no week-12 sample a trough observed at another time (FDA reviewer's comment, review PDF p.268). To drive the model from a simulation, take Cc at day 84 from modellib('FDA_2014_omalizumab_tmdd') before the fourth dose.",
      source_name = "Cp / Cmin_W12"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight; linear effect on the logit centred at 80 kg ('(Weight - 80) x 0.013'). The review's sentence 'For a reference baseline weight of 80 kg' confirms the centring.",
      source_name = "Weight"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    age_range = "12-75 years (Q4881g 12-74, Q4882g 14-75; Oh 2023 Table 1)",
    weight_range = "34.8-188 kg",
    disease_state = "Chronic idiopathic urticaria symptomatic despite approved doses of H1 antihistamines (ASTERIA I = Q4881g, ASTERIA II = Q4882g)",
    dose_range = "Placebo, omalizumab 75, 150 or 300 mg SC every 4 weeks",
    regions = "Multinational (USA, Europe)",
    notes = "The review does not print the number of patients in the exposure-response data set. Q4881g randomised 319 and Q4882g 323 patients (review clinical sections)."
  )

  ini({
    logite0 <- -2.73; label("Logit of the probability of complete UAS7 response at week 12 on placebo at 80 kg (unitless)") # FDA review PDF p.265, 'logit(Complete Responder Percent) = -2.73 + ...'
    cov_wt_logite0 <- 0.013; label("Change in the logit per kg of body weight above 80 kg (1/kg)") # FDA review PDF p.265, '(Weight - 80) x 0.013'
    emax <- 4.1; label("Maximum drug effect on the logit scale (unitless)") # FDA review PDF p.265, '4.1 x Cp/(Cp+21.5)'
    ec50 <- 21.5; label("Week-12 trough omalizumab concentration giving half of emax (ug/mL)") # FDA review PDF p.265, 'Cp/(Cp+21.5)'

    # The source likelihood is Bernoulli: no residual error is estimated. A
    # tiny fixed SD on the probability satisfies the parser only.
    addSd_prob_uas7_complete <- fixed(0.001); label("Placeholder additive residual SD on the response probability; Bernoulli likelihood in the source (fraction)") # not in source; see the article's Assumptions and deviations
  })

  model({
    logit_uas7_complete <- logite0 + cov_wt_logite0 * (WT - 80) +
      emax * CTROUGH / (CTROUGH + ec50)
    prob_uas7_complete <- expit(logit_uas7_complete)
    prob_uas7_complete ~ add(addSd_prob_uas7_complete)
  })
}
