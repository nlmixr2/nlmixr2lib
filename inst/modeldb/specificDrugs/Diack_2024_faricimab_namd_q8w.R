Diack_2024_faricimab_namd_q8w <- function() {
  description <- paste(
    "Binomial logistic-regression exposure-durability model for the probability",
    "of remaining on every-8-week (Q8W) faricimab dosing at Week 48 (rather",
    "than extending to Q12W or Q16W) in patients with neovascular age-related",
    "macular degeneration (nAMD) treated with faricimab 6.0 mg up to Q16W in",
    "the Phase 3 TENAYA and LUCERNE trials (Diack 2024 Supplementary Table S2;",
    "n = 628, 132 events). Predictors: individual vitreous elimination half-life",
    "(THALF_VITREOUS, days; derived from modellib('Diack_2024_faricimab')),",
    "baseline pigment epithelial detachment thickness (um), and treatment-emergent",
    "ADA status. Static landmark model with no ODEs, no IIV, and Bernoulli",
    "source likelihood.",
    sep = " "
  )
  reference <- paste(
    "Diack C, Gibiansky L, Jaminion F, Gibiansky E, Gaudreault J, Bogman K,",
    "Cosson V. Ocular Pharmacokinetics of Faricimab Following Intravitreal",
    "Administration in Patients With Retinal Disease. Transl Vis Sci Technol.",
    "2024;13(11):14. doi:10.1167/tvst.13.11.14. PMID: 39535744. PMCID: PMC11563007.",
    "Logistic-regression coefficients from Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Diack_2024_faricimab"
  units <- list(
    time = "n/a (static landmark exposure-durability regression at Week 48; no time dimension)",
    dosing = "n/a (no dose events; exposure enters via THALF_VITREOUS from Diack_2024_faricimab)",
    concentration = "prob_q8w_w48 (probability of Q8W dosing at Week 48, 0-1; also logit_q8w_w48)"
  )

  covariateData <- list(
    THALF_VITREOUS = list(
      description = "Individual faricimab vitreous humor elimination half-life (t1/2,kVH = ln(2)/kVH) predicted from the companion population PK model Diack_2024_faricimab",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (days). Chosen because it is independent of response-adjusted dosing schedule. Phase 3 nAMD median 7.78 days (95% CI 4.23-13.7 days; Table 1, Results).",
      source_name = "VH t1/2"
    ),
    PIGMENT_EPITHELIAL_DETACHMENT_THICKNESS_BL = list(
      description = "Baseline pigment epithelial detachment (PED) thickness / size",
      units = "um",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters linearly and uncentred (um). Pooled nAMD median 180 um (range 0-1030 um; Table 2); Phase 3 nAMD mean observed PED 258 um (Results).",
      source_name = "PED"
    ),
    ADA_POS = list(
      description = "Treatment-emergent anti-faricimab antibody (ADA) status indicator (1 = ADA positive, 0 = ADA negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA negative)",
      notes = "Binary indicator ('ADA = Yes' in Supplementary Table S2; coefficient -1.008, P = 0.004).",
      source_name = "ADA = Yes"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 628L,
    n_studies = 2L,
    n_observations = "628 binary Week-48 regimen records (132 Q8W events; Figure 4 title)",
    age_range = "50-99 years (pooled nAMD mean 76 years; Table 2)",
    weight_range = "37-172 kg (pooled nAMD mean 75 kg; Table 2)",
    disease_state = "Treatment-naive neovascular age-related macular degeneration (nAMD) in Phase 3 trials TENAYA (NCT03823287) and LUCERNE (NCT03823300).",
    dose_range = "Intravitreal faricimab 6.0 mg up to Q16W per disease-activity-guided dosing algorithm (Q8W, Q12W, or Q16W at Week 48).",
    notes = "Supplementary Table S2 and Figure 4. Of 628 evaluable Phase 3 nAMD patients, 132 were on Q8W, 210 on Q12W, and 286 on Q16W at Week 48 (Supplementary Figure S5 left panel). No patients dropped out of TENAYA or LUCERNE."
  )

  ini({
    # Supplementary Table S2 (PDF screenshot verified for minus signs dropped
    # by text extraction): logit(p) = 1.234 - 0.4365 * VH_t12 + 0.00305 * PED - 1.008 * ADA.
    logit_ref <- 1.234; label("Logit intercept for Q8W dosing at Week 48 in nAMD (unitless)") # Table S2: Intercept = 1.234 (SE 0.4613, RSE 37.39%, 95% CI 0.3295-2.138, P = 0.007)
    cov_thalf_vitreous_logit <- -0.4365; label("Log-odds of Q8W dosing per 1 day increase in VH t1/2 (1/day)") # Table S2: VH t1/2 = -0.4365 (SE 0.06166, RSE 14.13%, 95% CI -0.5573 to -0.3156, P < 0.0005)
    cov_pigment_epithelial_detachment_thickness_bl_logit <- 0.00305; label("Log-odds of Q8W dosing per 1 um increase in baseline PED (1/um)") # Table S2: PED = 0.00305 (SE 0.00053, RSE 17.38%, 95% CI 0.002011-0.004089, P < 0.0005)
    cov_ada_pos_logit <- -1.008; label("Log-odds shift for ADA-positive vs ADA-negative patients (unitless)") # Table S2: ADA = Yes = -1.008 (SE 0.3514, RSE 34.86%, 95% CI -1.697 to -0.3194, P = 0.004)

    # Bernoulli source likelihood (R glm); fixed placeholder additive SD so
    # rxode2 has a residual-error attachment on the typical-value probability.
    addSd_prob_q8w_w48 <- fixed(0.001); label("Placeholder additive residual SD on typical-value event probability; Bernoulli source likelihood; not published (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    logit_q8w_w48 <- logit_ref +
      cov_thalf_vitreous_logit * THALF_VITREOUS +
      cov_pigment_epithelial_detachment_thickness_bl_logit * PIGMENT_EPITHELIAL_DETACHMENT_THICKNESS_BL +
      cov_ada_pos_logit * ADA_POS
    prob_q8w_w48 <- expit(logit_q8w_w48)
    prob_q8w_w48 ~ add(addSd_prob_q8w_w48)
  })
}
