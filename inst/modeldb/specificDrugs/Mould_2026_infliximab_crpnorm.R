Mould_2026_infliximab_crpnorm <- function() {
  description <- paste0(
    "Logistic model of C-reactive protein normalisation (CRP < 10 mg/L) ",
    "at week 54 versus the individual initial infliximab clearance, ",
    "Crohn's disease duration and age in biologic-naive adults with ",
    "moderately to severely active Crohn's disease (CT-P13 3.4 trial, ",
    "infliximab or CT-P13 5 mg/kg; Mould 2026). The logit is ",
    "1.73 - 4.37 * CL_INDIV + 0.0510 * T_DIAG_CD - 0.0201 * AGE with ",
    "clearance in L/day and duration and age in years, all linear and ",
    "uncentred; only clearance was significant. The individual initial ",
    "clearance comes from the authors' population PK model of the same ",
    "trial, whose parameter values are not published, and is supplied as ",
    "the CL_INDIV column. Typical-value model (no random effects; ",
    "Bernoulli likelihood)."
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
    concentration = "prob_crpnorm (probability of serum CRP < 10 mg/L at week 54, 0-1)"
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
    T_DIAG_CD = list(
      description = "Crohn's disease duration at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters the logit linearly and uncentred (coefficient 0.0510 per ",
        "year, P = 0.0878, not significant but retained in the reported ",
        "model). The unit is not printed beside the coefficient; years is ",
        "the unit under which the Table 2 probabilities imply a plausible ",
        "population-typical duration (see the vignette)."
      ),
      source_name = "CDDUR"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the logit linearly and uncentred (coefficient -0.0201 per year, P = 0.129, not significant but retained in the reported model).",
      source_name = "AGE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 220L,
    n_studies = 1L,
    n_observations = "one binary week-54 CRP record per patient with complete data (complete-case analysis)",
    disease_state = "Biologic-naive adults with moderately to severely active Crohn's disease (CDAI 220-450)",
    dose_range = "Infliximab (Remicade) or biosimilar CT-P13 5 mg/kg IV at weeks 0, 2 and 6, then every 8 weeks to week 54, with a switch at week 30 in two of four arms",
    regions = "Multinational (CT-P13 3.4, NCT02096861)",
    notes = paste0(
      "Mould 2026 Methods, 'CP-T13 study description'. The endpoint is ",
      "named CRPFL2 in the source ('C-reactive protein normalization ",
      "(less than 10 mg/L) at week 54'). Baseline demographics are ",
      "published with the primary trial report and are not restated in ",
      "Mould 2026."
    )
  )

  ini({
    # Mould 2026 Supplementary Table 2, 'CRPFL2 logistic regression
    # parameters'. No omega or sigma is estimated.
    logit_ref <- 1.73; label("Logit of CRP normalisation at zero clearance, zero disease duration and zero age (unitless)") # Supplementary Table 2 '(Intercept)' 1.73 (SE 0.648)
    cov_cl_indiv_logit <- -4.37; label("Log-odds of CRP normalisation per L/day of individual initial infliximab clearance (day/L)") # Supplementary Table 2 'CL' -4.37 (SE 1.46), P = 0.00276
    cov_t_diag_cd_logit <- 0.0510; label("Log-odds of CRP normalisation per year of Crohn's disease duration (1/year)") # Supplementary Table 2 'CDDUR' 0.0510 (SE 0.0299), P = 0.0878
    cov_age_logit <- -0.0201; label("Log-odds of CRP normalisation per year of age (1/year)") # Supplementary Table 2 'AGE' -0.0201 (SE 0.0132), P = 0.129

    addSd_prob_crpnorm <- fixed(0.001); label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })
  model({
    logit_crpnorm <- logit_ref + cov_cl_indiv_logit * CL_INDIV +
      cov_t_diag_cd_logit * T_DIAG_CD + cov_age_logit * AGE
    prob_crpnorm <- expit(logit_crpnorm)
    prob_crpnorm ~ add(addSd_prob_crpnorm)
  })
}
