FDA_2014_omalizumab_iss7 <- function() {
  description <- paste(
    "Landmark Emax exposure-response model for the week-12 change from",
    "baseline in the weekly itch severity score (ISS7, 0-21) in adolescents",
    "and adults with chronic idiopathic (spontaneous) urticaria treated with",
    "placebo or omalizumab 75, 150 or 300 mg SC every 4 weeks, fitted by the",
    "sponsor (Genentech, S-PLUS 8.2) to the pooled phase 3 studies Q4881g",
    "and Q4882g and printed in the FDA clinical pharmacology review of",
    "BLA 103976 supplement 5211 (2014). Itch improvement = 4.68 + 0.619 *",
    "(baseline ISS7 - 14) + 9.48 * Cp / (Cp + 20.6), where Cp is the",
    "observed week-12 trough total omalizumab concentration (ug/mL; 0 for",
    "placebo). The model output iss7cfb is the change from baseline, the",
    "negative of the improvement. There is no PK layer: Cp arrives as the",
    "CTROUGH column, for which modellib('FDA_2014_omalizumab_tmdd') can",
    "supply a prediction."
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Clinical Pharmacology Review (Pharmacometrics Review, section 3.2",
    "'Sponsors' Exposure-Response Analysis'), Xolair (omalizumab),",
    "BLA 103976 supplement 5211 (chronic idiopathic urticaria), approval",
    "21 March 2014. Drugs@FDA review package 103976Orig1s5211, PDF pages",
    "260-268 (equation on PDF page 262).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2014/103976Orig1s5211.pdf."
  )
  vignette <- "FDA_2014_omalizumab_ciu"
  units <- list(
    time = "day",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "iss7cfb (change from baseline in weekly itch severity score at week 12, score points)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Observed week-12 trough (pre-dose) serum total omalizumab concentration (Cmin_W12)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Total omalizumab measured before the week-12 dose, after three 4-weekly doses (weeks 0, 4 and 8). Enters uncentred through Cp / (Cp + EC50); placebo patients take 0, so e0 is the placebo response. The sponsor used observed troughs, and for patients with no week-12 sample a trough observed at another time (FDA reviewer's comment, review PDF p.268). To drive the model from a simulation, take Cc at day 84 from modellib('FDA_2014_omalizumab_tmdd') before the fourth dose.",
      source_name = "Cp / Cmin_W12"
    ),
    SCORE_ISS7 = list(
      description = "Baseline weekly itch severity score (ISS7)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Sum of seven daily itch-severity ratings (0-3 each) over the week before randomisation, range 0-21; the itch component of UAS7. Linear covariate centred at 14 on the placebo (intercept) term.",
      source_name = "Baseline Itch"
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
    notes = "The review does not print the number of patients in the exposure-response data set. Q4881g randomised 319 and Q4882g 323 patients (review clinical sections); Oh 2023 Table 1 lists 306 and 308 patients with baseline data in the PK/PD population, with baseline ISS7 median 14 (range 8-21) and 13.5 (8-21)."
  )

  ini({
    e0 <- 4.68; label("Placebo itch improvement at week 12 for baseline ISS7 = 14 (unitless)") # FDA review PDF p.262, 'Itch Improvement = 4.68 + ...'
    cov_score_iss7_e0 <- 0.619; label("Increase in placebo itch improvement per point of baseline ISS7 above 14 (unitless)") # FDA review PDF p.262, '(Baseline Itch - 14) x 0.619'
    emax <- 9.48; label("Maximum drug-related itch improvement over placebo (unitless)") # FDA review PDF p.262, '9.48 x Cp/(Cp+20.6)'
    ec50 <- 20.6; label("Week-12 trough omalizumab concentration giving half of emax (ug/mL)") # FDA review PDF p.262, 'Cp/(Cp+20.6)'

    # The review prints no residual error and no between-subject variability
    # for this regression; zero is a placeholder so the model can be solved.
    addSd_iss7cfb <- fixed(0); label("Residual SD of the week-12 ISS7 change, not reported (unitless)") # not in source; see the article's Assumptions and deviations
  })

  model({
    itch_improvement <- e0 + cov_score_iss7_e0 * (SCORE_ISS7 - 14) +
      emax * CTROUGH / (CTROUGH + ec50)
    # Change from baseline: a reduction in itch is negative.
    iss7cfb <- -itch_improvement
    iss7cfb ~ add(addSd_iss7cfb)
  })
}
