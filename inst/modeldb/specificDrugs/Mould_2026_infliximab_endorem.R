Mould_2026_infliximab_endorem <- function() {
  description <- paste0(
    "Logistic model of mucosal healing (simplified endoscopic activity ",
    "score for Crohn's disease, SES-CD <= 2) at week 54 versus the ",
    "individual initial infliximab clearance in biologic-naive adults ",
    "with moderately to severely active Crohn's disease (CT-P13 3.4 ",
    "trial, infliximab or CT-P13 5 mg/kg; Mould 2026). The logit is ",
    "1.70 - 6.75 * CL_INDIV with clearance in L/day, linear and ",
    "uncentred; clearance was the only significant predictor. The ",
    "individual initial clearance comes from the authors' population PK ",
    "model of the same trial, whose parameter values are not published, ",
    "and is supplied as the CL_INDIV column. Typical-value model (no ",
    "random effects; Bernoulli likelihood)."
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
    time = "n/a (static landmark logistic regression at week 54; no time dimension)",
    dosing = "n/a (no dose events; clearance enters as the CL_INDIV covariate column)",
    concentration = "prob_endorem (probability of mucosal healing, SES-CD <= 2, at week 54, 0-1)"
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
        "CT-P13 3.4 trial (covariates albumin, weight, ADA, CRP, serum ",
        "glucose and concomitant immunomodulator on CL; parameter values ",
        "not published). Enters the logit linearly and uncentred. ",
        "Observed range in the analysis set about 0.12-1.36 L/day ",
        "(Figure 1 x-axis)."
      ),
      source_name = "CL (initial IFX clearance)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 220L,
    n_studies = 1L,
    n_observations = "one binary week-54 mucosal-healing record per patient with a week-54 ileo-colonoscopy (complete-case analysis); 22% achieved mucosal healing",
    disease_state = "Biologic-naive adults with moderately to severely active Crohn's disease (CDAI 220-450)",
    dose_range = "Infliximab (Remicade) or biosimilar CT-P13 5 mg/kg IV at weeks 0, 2 and 6, then every 8 weeks to week 54, with a switch at week 30 in two of four arms",
    regions = "Multinational (CT-P13 3.4, NCT02096861)",
    notes = paste0(
      "Mould 2026 Methods, 'CP-T13 study description'. Baseline ",
      "demographics are published with the primary trial report and are ",
      "not restated in Mould 2026. Mucosal healing was centrally read ",
      "SES-CD <= 2 (absence of mucosal ulcers) at the end-of-study ",
      "ileo-colonoscopy. Candidate predictors screened: sex, age, body ",
      "weight, disease duration, infliximab dose and initial clearance."
    )
  )

  ini({
    # Mould 2026 Supplementary Table 1, 'MHEAL logistic regression
    # parameters'. Logistic regression in R 3.6.3 on the individual initial
    # clearance; no omega or sigma is estimated.
    logit_ref <- 1.70; label("Logit of mucosal healing at zero initial clearance (unitless)") # Supplementary Table 1 '(Intercept)' 1.70 (SE 0.654)
    cov_cl_indiv_logit <- -6.75; label("Log-odds of mucosal healing per L/day of individual initial infliximab clearance (day/L)") # Supplementary Table 1 'CL' -6.75 (SE 1.99), P = 0.000697

    addSd_prob_endorem <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_endorem <- logit_ref + cov_cl_indiv_logit * CL_INDIV
    prob_endorem <- expit(logit_endorem)
    prob_endorem ~ add(addSd_prob_endorem)
  })
}
