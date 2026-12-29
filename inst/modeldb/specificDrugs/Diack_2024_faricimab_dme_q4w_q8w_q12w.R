Diack_2024_faricimab_dme_q4w_q8w_q12w <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-durability model for the probability",
    "of requiring Q4W, Q8W, or Q12W faricimab dosing at Week 52 (rather than",
    "extending to Q16W) in patients with diabetic macular edema (DME) on the",
    "treat-and-extend personalized treatment interval (PTI) arm of the Phase 3",
    "YOSEMITE and RHINE trials (Diack 2024 Supplementary Table S3, 'Q4W, Q8W,",
    "or Q12W at W52'; n = 576 completers, 280 events). Predictors: individual",
    "vitreous elimination half-life (THALF_VITREOUS, days; derived from",
    "modellib('Diack_2024_faricimab')), baseline central subfield thickness",
    "(um), and history of prior cataract surgery. Static landmark model with",
    "no ODEs, no IIV, and Bernoulli source likelihood.",
    sep = " "
  )
  reference <- paste(
    "Diack C, Gibiansky L, Jaminion F, Gibiansky E, Gaudreault J, Bogman K,",
    "Cosson V. Ocular Pharmacokinetics of Faricimab Following Intravitreal",
    "Administration in Patients With Retinal Disease. Transl Vis Sci Technol.",
    "2024;13(11):14. doi:10.1167/tvst.13.11.14. PMID: 39535744. PMCID: PMC11563007.",
    "Logistic-regression coefficients from Supplementary Table S3.",
    sep = " "
  )
  vignette <- "Diack_2024_faricimab"
  units <- list(
    time = "n/a (static landmark exposure-durability regression at Week 52; no time dimension)",
    dosing = "n/a (no dose events; exposure enters via THALF_VITREOUS from Diack_2024_faricimab)",
    concentration = "prob_q4w_q8w_q12w_w52 (probability of Q4W, Q8W, or Q12W dosing at Week 52, 0-1; also logit_q4w_q8w_q12w_w52)"
  )

  covariateData <- list(
    THALF_VITREOUS = list(
      description = "Individual faricimab vitreous humor elimination half-life (t1/2,kVH = ln(2)/kVH) predicted from the companion population PK model Diack_2024_faricimab",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (days). Phase 3 DME median 6.90 days (95% CI 3.89-12.3 days; Table 1, Results).",
      source_name = "VH t1/2"
    ),
    CENTRAL_SUBFIELD_THICKNESS_BL = list(
      description = "Baseline central subfield thickness (CST)",
      units = "um",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (um). Pooled DME median 457 um (range 234-1170 um; Table 2).",
      source_name = "CST"
    ),
    PRIOR_CATARACT_SURGERY = list(
      description = "History of prior cataract surgery indicator (1 = history of cataract surgery, 0 = no history)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no history of cataract surgery)",
      notes = "44.1% of pooled DME patients had a history of cataract surgery (Table 2). Positive log-odds coefficient (+0.5062) increases the probability of requiring <= Q12W dosing at Week 52 (lower probability of extending to Q16W; Results and Discussion).",
      source_name = "Cataract"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 576L,
    n_studies = 2L,
    n_observations = "576 binary Week-52 regimen records (280 Q4W/Q8W/Q12W events vs 296 Q16W; Supplementary Figure S5 right panel; 34 dropouts before Week 52 excluded)",
    age_range = "24-91 years (pooled DME mean 62.1 years; Table 2)",
    weight_range = "41-209 kg (pooled DME mean 87 kg; Table 2)",
    disease_state = "Center-involving diabetic macular edema (DME) in Phase 3 trials YOSEMITE (NCT03622580) and RHINE (NCT03622593), treat-and-extend PTI arm.",
    dose_range = "Intravitreal faricimab 6.0 mg treat-and-extend PTI (Q4W, Q8W, Q12W, or Q16W at Week 52).",
    notes = "Supplementary Table S3 ('Q4W, Q8W, or Q12W at W52') and Supplementary Figure S5 right panel (71 Q4W + 89 Q8W + 120 Q12W = 280 events vs 296 Q16W among 576 completers)."
  )

  ini({
    # Supplementary Table S3, 'Q4W, Q8W, or Q12W at W52' block (PDF screenshot
    # verified for minus signs dropped by text extraction).
    logit_ref <- -2.553; label("Logit intercept for Q4W, Q8W, or Q12W dosing at Week 52 in DME (unitless)") # Table S3: Intercept = -2.553 (SE 0.5194, RSE 20.34%, 95% CI -3.571 to -1.535, P < 0.0005)
    cov_thalf_vitreous_logit <- -0.1368; label("Log-odds of Q4W/Q8W/Q12W dosing per 1 day increase in VH t1/2 (1/day)") # Table S3: VH t1/2 = -0.1368 (SE 0.04337, RSE 31.7%, 95% CI -0.2218 to -0.0518, P = 0.002)
    cov_central_subfield_thickness_bl_logit <- 0.006959; label("Log-odds of Q4W/Q8W/Q12W dosing per 1 um increase in baseline CST (1/um)") # Table S3: CST = 0.006959 (SE 0.000892, RSE 12.82%, 95% CI 0.005211-0.008707, P < 0.0005)
    cov_prior_cataract_surgery_logit <- 0.5062; label("Log-odds shift for prior cataract surgery vs none in DME (unitless)") # Table S3: Cataract = 0.5062 (SE 0.1839, RSE 36.33%, 95% CI 0.1457-0.8667, P = 0.006)

    # Bernoulli source likelihood (R glm); fixed placeholder additive SD.
    addSd_prob_q4w_q8w_q12w_w52 <- fixed(0.001); label("Placeholder additive residual SD on typical-value event probability; Bernoulli source likelihood; not published (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_q4w_q8w_q12w_w52 <- logit_ref +
      cov_thalf_vitreous_logit * THALF_VITREOUS +
      cov_central_subfield_thickness_bl_logit * CENTRAL_SUBFIELD_THICKNESS_BL +
      cov_prior_cataract_surgery_logit * PRIOR_CATARACT_SURGERY
    prob_q4w_q8w_q12w_w52 <- expit(logit_q4w_q8w_q12w_w52)
    prob_q4w_q8w_q12w_w52 ~ add(addSd_prob_q4w_q8w_q12w_w52)
  })
}
