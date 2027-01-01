FDA_2018_nivolumab_imae_grade2_cmax <- function() {
  description <- "Logistic-regression exposure-safety model for the probability of an immune-mediated adverse event of grade 2 or higher (AE-IM Grade 2+) in patients with melanoma, NSCLC, RCC, SCCHN, urothelial carcinoma, cHL or other tumors on nivolumab monotherapy (FDA reviewer analysis in BLA 125554/S-048, 2018; N = 2560), with first-dose Cmax (linear) as the exposure metric and baseline covariates, tumor type (melanoma reference) and post-hoc clearance. Output prob_imae_grade2. No random effect or residual error is estimated; exposure and clearance enter as data columns (no PK layer)."
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-048 (Opdivo, nivolumab; 480 mg every 4 weeks dosing regimen) Multi-disciplinary Review, Office of Clinical Pharmacology Review, Appendix 4.3 Exposure Response Analyses (analyses conducted by the FDA reviewer). Reference ID 4228283; approval date March 5, 2018. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2018/125554Orig1s048.pdf Coefficients from Table 21, PDF pp. 207-208 (review pp. 70-71)."
  vignette <- "FDA_2018_nivolumab"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a covariate column)",
    concentration = "prob_imae_grade2 (probability of immune-mediated adverse event of grade 2 or higher (AE-IM Grade 2+), 0-1)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Model-predicted nivolumab peak serum concentration after the first dose (Cmax1st)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "TOTAL nivolumab serum concentration at the end of the first infusion ('Cmax after 1st dose'; Table 1 'Cmax1st'). Empirical-Bayes prediction from the population PK model (review Section 4.3.2); supply it as data. Enters LINEARLY and UNCENTRED.",
      source_name = "Cmax1st"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Row 'Baseline eGFR', linear and uncentred. The review prints no unit; BSA-normalized eGFR as in the population PK model.",
      source_name = "Baseline eGFR"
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

  paper_specific_compartments <- c("prob_imae_grade2")

  ini({
    # Table 21, PDF pp. 207-208 (review pp. 70-71): logistic-regression estimates on the logit
    # scale, transcribed as printed.
    logit_ref <- -0.341
    label("Logit of the event probability with all covariate terms at zero (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Intercept': estimate -0.341 (SE 0.249), p = 0.172, OR 0.711 (0.436, 1.158)
    cov_cmax_logit <- 0.002
    label("Log-odds of the event per ug/mL of first-dose Cmax (mL/ug)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Cmax1st': estimate 0.002 (SE 0.001), p = 0.013, OR 1.002 (1, 1.003)
    cov_crcl_logit <- -0.007
    label("Log-odds of the event per mL/min/1.73 m^2 of baseline eGFR (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Baseline eGFR': estimate -0.007 (SE 0.002), p = 0.002, OR 0.993 (0.989, 0.997)
    cov_tumtp_nsclc_squam_logit <- -0.217
    label("Log-odds of the event for squamous NSCLC versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:SQ-NSCLC': estimate -0.217 (SE 0.171), p = 0.204, OR 0.805 (0.574, 1.122)
    cov_tumtp_nsclc_nonsquam_logit <- -0.19
    label("Log-odds of the event for non-squamous NSCLC versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:NSQ-NSCLC': estimate -0.19 (SE 0.16), p = 0.235, OR 0.827 (0.604, 1.13)
    cov_tumtp_rcc_logit <- 0.279
    label("Log-odds of the event for RCC versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:RCC': estimate 0.279 (SE 0.142), p = 0.05, OR 1.322 (1.001, 1.75)
    cov_tumtp_scchn_logit <- -0.608
    label("Log-odds of the event for SCCHN versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:SCCHN': estimate -0.608 (SE 0.228), p = 0.008, OR 0.545 (0.343, 0.842)
    cov_tumtp_bladder_logit <- 0.062
    label("Log-odds of the event for urothelial carcinoma versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:UC': estimate 0.062 (SE 0.166), p = 0.709, OR 1.064 (0.768, 1.47)
    cov_tumtp_hodgkin_classical_logit <- 0.212
    label("Log-odds of the event for classical Hodgkin lymphoma versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:CHL': estimate 0.212 (SE 0.179), p = 0.235, OR 1.236 (0.869, 1.753)
    cov_tumtp_other_logit <- -0.021
    label("Log-odds of the event for other tumor types versus melanoma (unitless)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Type:Other Tumors': estimate -0.021 (SE 0.253), p = 0.934, OR 0.979 (0.588, 1.594)
    cov_cli_logit <- -0.011
    label("Log-odds of the event per mL/h of post-hoc nivolumab clearance (h/mL)") # Table 21, PDF pp. 207-208 (review pp. 70-71), 'Post-hoc Clearance': estimate -0.011 (SE 0.011), p = 0.314, OR 0.989 (0.969, 1.01)
    addSd_prob_imae_grade2 <- fixed(0.001)
    label("Placeholder additive residual SD on the event probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_imae_grade2 <- logit_ref +
      cov_cmax_logit * CMAX +
      cov_crcl_logit * CRCL +
      cov_tumtp_nsclc_squam_logit * TUMTP_NSCLC_SQUAM +
      cov_tumtp_nsclc_nonsquam_logit * TUMTP_NSCLC_NONSQUAM +
      cov_tumtp_rcc_logit * TUMTP_RCC +
      cov_tumtp_scchn_logit * TUMTP_SCCHN +
      cov_tumtp_bladder_logit * TUMTP_BLADDER +
      cov_tumtp_hodgkin_classical_logit * TUMTP_HODGKIN_CLASSICAL +
      cov_tumtp_other_logit * TUMTP_OTHER +
      cov_cli_logit * CLI
    prob_imae_grade2 <- expit(logit_imae_grade2)
    # Deterministic event probability; sample binary outcomes with
    # rbinom(n, 1, prob_imae_grade2) on the rxSolve output.
    prob_imae_grade2 ~ add(addSd_prob_imae_grade2)
  })
}
