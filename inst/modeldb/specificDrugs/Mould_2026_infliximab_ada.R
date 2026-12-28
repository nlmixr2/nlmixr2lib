Mould_2026_infliximab_ada <- function() {
  description <- paste0(
    "Logistic model of anti-drug antibody (ADA) positivity during ",
    "treatment versus the individual initial infliximab clearance, age ",
    "and infliximab dose in biologic-naive adults with moderately to ",
    "severely active Crohn's disease (CT-P13 3.4 trial, infliximab or ",
    "CT-P13 5 mg/kg; Mould 2026). The logit is -1.88 + 8.28 * CL_INDIV + ",
    "0.0210 * AGE - 0.00407 * DOSE with clearance in L/day, age in years ",
    "and dose in mg, all linear and uncentred; only clearance was ",
    "significant. The individual initial clearance comes from the ",
    "authors' population PK model of the same trial, whose parameter ",
    "values are not published, and is supplied as the CL_INDIV column. ",
    "Typical-value model (no random effects; Bernoulli likelihood). ",
    "Companion time-to-first-ADA model: Mould_2026_infliximab_ada_tte."
  )
  reference <- paste(
    "Mould DR, Kutschera M, Primas C, Reinisch S, Novacek G,",
    "Lichtenberger C, Dervieux T, Bae Y, Lee SH, Lee JH, Reinisch W.",
    "Determination of correlation of clearance with clinical outcomes for",
    "inflammatory bowel disease. World J Gastroenterol.",
    "2026;32(5):113505. doi:10.3748/wjg.v32.i5.113505.",
    sep = " "
  )
  vignette <- "Mould_2026_infliximab"
  units <- list(
    time = "n/a (static logistic regression; no time dimension)",
    dosing = "n/a (no dose events; clearance enters as the CL_INDIV covariate column and dose as the DOSE covariate column)",
    concentration = "prob_ada (probability of ADA positivity during treatment, 0-1)"
  )

  covariateData <- list(
    CL_INDIV = list(
      description = "Individual initial (first-estimated) infliximab clearance",
      units = "L/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "The individual clearance estimated at the first serum infliximab ",
        "sample by the authors' two-compartment population PK model of the ",
        "CT-P13 3.4 trial (parameter values not published). Enters the ",
        "logit linearly and uncentred."
      ),
      source_name = "CL (initial IFX clearance)"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred (coefficient 0.0210 per year, P = 0.0897, not significant but retained in the reported model).",
      source_name = "AGE"
    ),
    DOSE = list(
      description = "Infliximab dose per infusion",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Per-subject infliximab amount per infusion (5 mg/kg x body weight ",
        "in the CT-P13 3.4 trial). Enters the logit linearly and uncentred ",
        "(coefficient -0.00407 per mg, P = 0.105, not significant but ",
        "retained in the reported model). The companion hazard model ",
        "centres the same covariate on 328 mg. In an rxode2 event table ",
        "put the amt column before DOSE, or rxode2 reads DOSE as the dose ",
        "amount."
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 220L,
    n_studies = 1L,
    n_observations = "one binary ADA-status record per patient (complete-case analysis); ADA sampled before dosing at weeks 0, 14, 30 and 54; 57% ADA-positive by week 50",
    disease_state = "Biologic-naive adults with moderately to severely active Crohn's disease (CDAI 220-450)",
    dose_range = "Infliximab (Remicade) or biosimilar CT-P13 5 mg/kg IV at weeks 0, 2 and 6, then every 8 weeks to week 54, with a switch at week 30 in two of four arms",
    regions = "Multinational (CT-P13 3.4, NCT02096861)",
    notes = paste0(
      "Mould 2026 Methods, 'CP-T13 study description'. The endpoint is ",
      "named ADAFL in the source ('Positive for antidrug antibodies'). ",
      "Clearance was a significant predictor of ADA at every time point ",
      "analysed (weeks 14, 30, 54 and end of study); Supplementary Table ",
      "3 gives one set of coefficients, which this model carries."
    )
  )

  ini({
    # Mould 2026 Supplementary Table 3, 'ADAFL Logistic Regression
    # Parameters'. No omega or sigma is estimated.
    logit_ref <- -1.88; label("Logit of ADA positivity at zero clearance, zero age and zero dose (unitless)") # Supplementary Table 3 '(Intercept)' -1.88 (SE 0.823)
    cov_cl_indiv_logit <- 8.28; label("Log-odds of ADA positivity per L/day of individual initial infliximab clearance (day/L)") # Supplementary Table 3 'CL' 8.28 (SE 1.64), P = 4.67E-07
    cov_age_logit <- 0.0210; label("Log-odds of ADA positivity per year of age (1/year)") # Supplementary Table 3 'AGE' 0.0210 (SE 0.0124), P = 0.0897
    cov_dose_logit <- -0.00407; label("Log-odds of ADA positivity per mg of infliximab dose (1/mg)") # Supplementary Table 3 'DOSE' -0.00407 (SE 0.00251), P = 0.105

    addSd_prob_ada <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_ada <- logit_ref + cov_cl_indiv_logit * CL_INDIV +
      cov_age_logit * AGE + cov_dose_logit * DOSE
    prob_ada <- expit(logit_ada)
    prob_ada ~ add(addSd_prob_ada)
  })
}
