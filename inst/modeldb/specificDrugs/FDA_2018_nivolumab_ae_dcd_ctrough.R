FDA_2018_nivolumab_ae_dcd_ctrough <- function() {
  description <- "Logistic-regression exposure-safety model for the probability of an adverse event leading to discontinuation or death (AE-DC/D) in patients with melanoma, NSCLC, RCC, SCCHN, urothelial carcinoma, cHL or other tumors on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 2560), with first-dose Ctrough (linear) as the exposure metric and baseline covariates, tumor type (melanoma reference) and post-hoc clearance. Output prob_ae_discontinuation_death. No random effect or residual error is estimated; exposure and clearance enter as data columns (no PK layer)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 19, PDF pp. 203-204 (review pp. 66-67)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "prob_ae_discontinuation_death (probability of adverse event leading to discontinuation or death (AE-DC/D), 0-1)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Model-predicted nivolumab trough serum concentration at the end of the first dosing interval (Ctrough1st)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL nivolumab serum concentration; landmark = the trough after the first dose ('Cmin after 1st dose'; for 3 mg/kg Q2W the day-14 trough, Table 1 'Ctrough1st'). Empirical-Bayes prediction from the population PK model (review Section 4.3.2); supply it as data -- this model has no PK layer. Enters LINEARLY and UNCENTRED.",
      source_name = "Ctrough1st"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (row 'Weight' / 'Baseline Weight').",
      source_name = "Weight"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (row 'Age').",
      source_name = "Age"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance-status indicator (1 if PS >= 1, else 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status 0)",
      notes = "Row 'ECOG (1+)' / 'Performance Score>0'.",
      source_name = "ECOG / PS"
    ),
    LINE_1L = list(
      description = "First-line therapy indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (first line) is the reference of the source row '2nd line or above'; the model uses (1 - LINE_1L)",
      notes = "Row '2nd line or above': the effect applies to patients previously treated, entered as (1 - LINE_1L).",
      source_name = "line of therapy"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The source coefficient is per g/dL (US convention of the BMS data sets; the review prints no unit, but per-g/L effects of this size would be implausibly strong). The canonical column is in g/L, so the model divides ALB by 10.",
      source_name = "Albumin / BALB"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters LINEARLY and uncentred (row 'Baseline LDH'). The printed coefficient (0.001, SE 0) is rounded to three decimals; see the vignette Errata. The unit is not printed; U/L is assumed.",
      source_name = "Baseline LDH"
    ),
    TUMTP_NSCLC_SQUAM = list(
      description = "Tumor type squamous NSCLC",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:SQ-NSCLC'.",
      source_name = "Type"
    ),
    TUMTP_NSCLC_NONSQUAM = list(
      description = "Tumor type non-squamous NSCLC",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:NSQ-NSCLC'.",
      source_name = "Type"
    ),
    TUMTP_RCC = list(
      description = "Tumor type renal cell carcinoma",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:RCC'.",
      source_name = "Type"
    ),
    TUMTP_SCCHN = list(
      description = "Tumor type squamous cell carcinoma of the head and neck",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:SCCHN'.",
      source_name = "Type"
    ),
    TUMTP_BLADDER = list(
      description = "Tumor type urothelial carcinoma",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:UC'.",
      source_name = "Type"
    ),
    TUMTP_HODGKIN_CLASSICAL = list(
      description = "Tumor type classical Hodgkin lymphoma",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:CHL'.",
      source_name = "Type"
    ),
    TUMTP_OTHER = list(
      description = "Tumor type other than melanoma, squamous or non-squamous NSCLC, RCC, SCCHN, urothelial carcinoma and cHL",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (melanoma when every TUMTP_ indicator is 0)",
      notes = "Row 'Type:Other Tumors'. The safety data set (Table 7) includes an 'Other' group of 200 patients from MDX1106-03 and CA209032 (small-cell lung cancer and other phase 1 tumors).",
      source_name = "Type"
    ),
    CLI = list(
      description = "Individual post-hoc nivolumab clearance",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Row 'Post-hoc Clearance', linear and uncentred. The review prints no unit. mL/h is assumed: the PK model prints CL in L/h (about 0.01), on which scale a coefficient of 0.1 would change the odds by about 0.1% across the whole cohort and could not be significant, whereas per mL/h (about 10) it is a strong effect. Empirical-Bayes baseline clearance of the population PK model (modellib('FDA_2018_nivolumab')); supply it as data.",
      source_name = "Post-hoc Clearance"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2560L,
    n_studies = 13L,
    age_range = "Adults; demographics of the exposure-response analysis population are not printed in the review",
    weight_range = "not printed in the review",
    sex_female_pct = NA_real_,
    disease_state = "Melanoma, squamous and non-squamous NSCLC, RCC, SCCHN, urothelial carcinoma and classical Hodgkin lymphoma, plus an 'other tumors' group (13 of the 19 studies of the population PK data set; Table 7)",
    dose_range = "Nivolumab IV monotherapy: 3 mg/kg (N = 2177, 85%), 0.3 mg/kg (59), 1 mg/kg (86), 2 mg/kg (54) and 10 mg/kg (186)",
    regions = "Global",
    notes = "Section 4.3.2. Final logistic models after backward elimination (p > 0.05) from the pre-specified covariates of Section 4.2.1.1. Reference tumor type melanoma (the only type without a row)."
  )

  paper_specific_compartments <- c("prob_ae_discontinuation_death")

  ini({
    # Table 19, PDF pp. 203-204 (review pp. 66-67): logistic-regression estimates on the logit
    # scale, transcribed as printed.
    logit_ref <- -0.317
    label("Logit of the event probability with all covariate terms at zero (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Intercept': estimate -0.317 (SE 0.636), p = 0.619, OR 0.728 (0.209, 2.532)
    cov_ctrough_logit <- 0.004
    label("Log-odds of the event per ug/mL of first-dose Ctrough (mL/ug)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Ctrough1st': estimate 0.004 (SE 0.004), p = 0.306, OR 1.004 (0.996, 1.013)
    cov_wt_logit <- -0.017
    label("Log-odds of the event per kg of baseline body weight (1/kg)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Baseline Weight': estimate -0.017 (SE 0.003), p = 0, OR 0.983 (0.977, 0.989)
    cov_age_logit <- 0.009
    label("Log-odds of the event per year of age (1/year)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Age': estimate 0.009 (SE 0.004), p = 0.038, OR 1.009 (1.001, 1.018)
    cov_ecog_ge1_logit <- 0.489
    label("Log-odds of the event for ECOG performance status >= 1 (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Performance Score>0': estimate 0.489 (SE 0.108), p = 0, OR 1.63 (1.32, 2.017)
    cov_line_2lplus_logit <- 0.521
    label("Log-odds of the event for second-line-or-later versus first-line therapy (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), '2nd line or above': estimate 0.521 (SE 0.249), p = 0.036, OR 1.683 (1.042, 2.769)
    cov_alb_logit <- -0.612
    label("Log-odds of the event per g/dL of baseline albumin (dL/g)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Baseline Albumin': estimate -0.612 (SE 0.114), p = 0, OR 0.542 (0.433, 0.678)
    cov_ldh_logit <- 0.001
    label("Log-odds of the event per U/L of baseline LDH; printed estimate rounded to 0.001 (L/U)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Baseline LDH': estimate 0.001 (SE 0), p = 0, OR 1.001 (1.001, 1.002)
    cov_tumtp_nsclc_squam_logit <- 0.317
    label("Log-odds of the event for squamous NSCLC versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:SQ-NSCLC': estimate 0.317 (SE 0.192), p = 0.1, OR 1.373 (0.943, 2.005)
    cov_tumtp_nsclc_nonsquam_logit <- 0.241
    label("Log-odds of the event for non-squamous NSCLC versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:NSQ-NSCLC': estimate 0.241 (SE 0.186), p = 0.195, OR 1.273 (0.885, 1.836)
    cov_tumtp_rcc_logit <- -0.286
    label("Log-odds of the event for RCC versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:RCC': estimate -0.286 (SE 0.18), p = 0.112, OR 0.751 (0.529, 1.071)
    cov_tumtp_scchn_logit <- 0.269
    label("Log-odds of the event for SCCHN versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:SCCHN': estimate 0.269 (SE 0.221), p = 0.222, OR 1.309 (0.849, 2.018)
    cov_tumtp_bladder_logit <- 0.596
    label("Log-odds of the event for urothelial carcinoma versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:UC': estimate 0.596 (SE 0.19), p = 0.002, OR 1.815 (1.254, 2.638)
    cov_tumtp_hodgkin_classical_logit <- -1.418
    label("Log-odds of the event for classical Hodgkin lymphoma versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:CHL': estimate -1.418 (SE 0.336), p = 0, OR 0.242 (0.121, 0.456)
    cov_tumtp_other_logit <- 0.622
    label("Log-odds of the event for other tumor types versus melanoma (unitless)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Type:Other Tumors': estimate 0.622 (SE 0.267), p = 0.02, OR 1.862 (1.103, 3.153)
    cov_cli_logit <- 0.113
    label("Log-odds of the event per mL/h of post-hoc nivolumab clearance (h/mL)") # Table 19, PDF pp. 203-204 (review pp. 66-67), 'Post-hoc Clearance': estimate 0.113 (SE 0.014), p = 0, OR 1.119 (1.09, 1.151)
    addSd_prob_ae_discontinuation_death <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_ae_discontinuation_death <- logit_ref +
      cov_ctrough_logit * CTROUGH +
      cov_wt_logit * WT +
      cov_age_logit * AGE +
      cov_ecog_ge1_logit * ECOG_GE1 +
      cov_line_2lplus_logit * (1 - LINE_1L) +
      cov_alb_logit * (ALB / 10) +
      cov_ldh_logit * LDH +
      cov_tumtp_nsclc_squam_logit * TUMTP_NSCLC_SQUAM +
      cov_tumtp_nsclc_nonsquam_logit * TUMTP_NSCLC_NONSQUAM +
      cov_tumtp_rcc_logit * TUMTP_RCC +
      cov_tumtp_scchn_logit * TUMTP_SCCHN +
      cov_tumtp_bladder_logit * TUMTP_BLADDER +
      cov_tumtp_hodgkin_classical_logit * TUMTP_HODGKIN_CLASSICAL +
      cov_tumtp_other_logit * TUMTP_OTHER +
      cov_cli_logit * CLI
    prob_ae_discontinuation_death <- expit(logit_ae_discontinuation_death)
    # Deterministic event probability; sample binary outcomes with
    # rbinom(n, 1, prob_ae_discontinuation_death) on the rxSolve output.
    prob_ae_discontinuation_death ~ add(addSd_prob_ae_discontinuation_death)
  })
}
