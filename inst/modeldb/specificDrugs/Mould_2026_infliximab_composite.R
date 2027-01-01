Mould_2026_infliximab_composite <- function() {
  description <- paste0(
    "Logistic model of a week-54 composite endpoint (CDAI at least 150 ",
    "points below baseline AND mucosal healing, SES-CD <= 2, AND CRP ",
    "< 10 mg/L AND faecal calprotectin < 250 ug/g) versus the individual ",
    "initial infliximab clearance in biologic-naive adults with ",
    "moderately to severely active Crohn's disease (CT-P13 3.4 trial, ",
    "infliximab or CT-P13 5 mg/kg; Mould 2026). The logit is ",
    "0.201 - 6.62 * CL_INDIV with clearance in L/day, linear and ",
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
    concentration = "prob_clinresp_endorem_biorem (probability of meeting all four week-54 composite criteria, 0-1)"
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
    )
  )

  population <- list(
    species = "human",
    n_subjects = 220L,
    n_studies = 1L,
    n_observations = "one binary week-54 composite record per patient with complete data (complete-case analysis)",
    disease_state = "Biologic-naive adults with moderately to severely active Crohn's disease (CDAI 220-450)",
    dose_range = "Infliximab (Remicade) or biosimilar CT-P13 5 mg/kg IV at weeks 0, 2 and 6, then every 8 weeks to week 54, with a switch at week 30 in two of four arms",
    regions = "Multinational (CT-P13 3.4, NCT02096861)",
    notes = paste0(
      "Mould 2026 Results, 'CT-P13': the composite requires (1) CDAI at ",
      "week 54 at least 150 points less than baseline, (2) mucosal ",
      "healing at week 54, (3) CRP in the normal range at week 54 and ",
      "(4) faecal calprotectin less than 250 at week 54. Baseline ",
      "demographics are published with the primary trial report and are ",
      "not restated in Mould 2026."
    )
  )

  ini({
    # Mould 2026 Supplementary Table 4, 'Combined Logistic Regression
    # Parameters'. No omega or sigma is estimated.
    logit_ref <- 0.201; label("Logit of the composite endpoint at zero initial clearance (unitless)") # Supplementary Table 4 '(Intercept)' 0.201 (SE 1.00)
    cov_cl_indiv_logit <- -6.62; label("Log-odds of the composite endpoint per L/day of individual initial infliximab clearance (day/L)") # Supplementary Table 4 'CL' -6.62 (SE 3.32), P = 0.0461

    addSd_prob_clinresp_endorem_biorem <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_clinresp_endorem_biorem <- logit_ref + cov_cl_indiv_logit * CL_INDIV
    prob_clinresp_endorem_biorem <- expit(logit_clinresp_endorem_biorem)
    prob_clinresp_endorem_biorem ~ add(addSd_prob_clinresp_endorem_biorem)
  })
}
