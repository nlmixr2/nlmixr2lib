Brooks_2024_linezolid_anemia <- function() {
  description <- paste(
    "Static proportional-odds (cumulative-logit) ordinal logistic regression",
    "model of Division of AIDS (DAIDS) anemia severity grade (0 = none,",
    "1 = mild, 2 = moderate, 3 = severe, 4 = potentially life-threatening) in",
    "children and adolescents with rifampicin-resistant or multidrug-resistant",
    "tuberculosis (RR/MDR-TB) treated with or without long-term oral linezolid.",
    "Predictors are baseline hemoglobin (HGB_BL, g/dL) and time-fixed",
    "steady-state daily total plasma linezolid AUC0-24 (AUC_LINEZOLID_TOTAL,",
    "mg*h/L; 0 for no long-term linezolid). Companion popPK model:",
    "modellib('Brooks_2024_linezolid').",
    sep = " "
  )

  reference <- paste(
    "Brooks JT, Solans BP, Beranger A, Schaaf HS, van der Laan L, Sharma S,",
    "Furin J, Draper HR, Hesseling AC, Garcia-Prats AJ, Savic RM.",
    "Linezolid Pharmacokinetic-Anemia Modeling in Children With",
    "Rifampicin-Resistant Tuberculosis.",
    "Clin Infect Dis. 2024;79(6):1495-1502.",
    "doi:10.1093/cid/ciae497. PMID:39422476. PMCID:PMC11650862.",
    sep = " "
  )

  vignette <- "Brooks_2024_linezolid_anemia"

  units <- list(
    time = "day",
    dosing = "(none; steady-state daily total plasma linezolid AUC0-24 enters as the AUC_LINEZOLID_TOTAL covariate in mg*h/L)",
    concentration = "(ordinal DAIDS anemia grade 0-4; anemia_grade is a categorical severity endpoint and p0-p4 are the per-grade probabilities, not a drug concentration)"
  )

  covariateData <- list(
    HGB_BL = list(
      description = "Baseline hemoglobin concentration at enrollment or start of RR/MDR-TB treatment",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject; cohort median 11.6 g/dL (IQR 10.4-12.6 g/dL). Enters linearly (uncentred) in the proportional-odds cumulative logit.",
      source_name = "BASELINEHEMOGLOBIN"
    ),
    AUC_LINEZOLID_TOTAL = list(
      description = "Total (bound + unbound) steady-state daily linezolid plasma area under the concentration-time curve over 0-24 h",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed steady-state daily AUC0-24 predicted from the companion pediatric linezolid popPK model (modellib('Brooks_2024_linezolid')); set to 0 for participants receiving no long-term linezolid (none or single PK dose). Enters linearly (uncentred) in the proportional-odds cumulative logit.",
      source_name = "AVGDAILYAUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 112L,
    n_studies = 4L,
    age_range = "0.3-16.3 years",
    age_median = "7.2 years (IQR 2.2-16.3 years)",
    weight_range = "6.3-57.6 kg",
    weight_median = "17.8 kg",
    sex_female_pct = 57.1,
    disease_state = "Rifampicin-resistant or multidrug-resistant tuberculosis (RR/MDR-TB) in children and adolescents",
    dose_range = "3.4-33.3 mg/kg/day orally (median 13.6 mg/kg/day); 60 long-term linezolid (median duration 18.2 months, range 0.1-25.6 months), 52 no long-term linezolid (12 none, 40 single PK dose)",
    regions = "South Africa (n = 87), India (n = 25)",
    notes = "Demographics from Brooks 2024 Table 1 (Total column, n = 112). Baseline hemoglobin median 11.6 g/dL (IQR 10.4-12.6 g/dL); 2 children (1.8%) HIV-positive; 52 children (46.4%) experienced at least 1 anemia event (146 total events: 62 Grade 1, 39 Grade 2, 29 Grade 3, 16 Grade 4; Supplemental Table 2). Companion popPK model (n = 72): modellib('Brooks_2024_linezolid')."
  )

  paper_specific_compartments <- c("anemia_grade")

  ini({
    # Cumulative-logit thresholds (MASS::polr convention: logit P(Y <= m) = zeta_m - x'beta)
    # Differenced into positive increments per data-raw/registers/parameters/ ('logitstep1..3').
    logite0 <- -9.9834
    label("Cumulative logit threshold P(anemia grade <= 0) at zero covariates; zeta_0 (unitless)") # Brooks 2024 Supplemental Equation 1, threshold 0|1 = -9.9834
    logitstep1 <- 1.2026
    label("Increment from logit P(grade <= 0) to logit P(grade <= 1); zeta_1 - zeta_0 (unitless)") # Brooks 2024 Supplemental Equation 1, (-8.7808) - (-9.9834) = 1.2026
    logitstep2 <- 1.0892
    label("Increment from logit P(grade <= 1) to logit P(grade <= 2); zeta_2 - zeta_1 (unitless)") # Brooks 2024 Supplemental Equation 1, (-7.6916) - (-8.7808) = 1.0892
    logitstep3 <- 1.5024
    label("Increment from logit P(grade <= 2) to logit P(grade <= 3); zeta_3 - zeta_2 (unitless)") # Brooks 2024 Supplemental Equation 1, (-6.1892) - (-7.6916) = 1.5024

    # Covariate log-odds slopes for higher DAIDS anemia grade (beta in polr: OR = exp(beta))
    cov_hgb_bl_anemia <- -0.96964
    label("Log-odds slope of higher anemia grade per baseline hemoglobin increase (dL/g)") # Brooks 2024 Supplemental Equation 1 (-0.96964) and Table 3 Multivariable OR = 0.379 (95% CI 0.276-0.505; P < 0.001)
    cov_auc_linezolid_total_anemia <- 0.01152
    label("Log-odds slope of higher anemia grade per linezolid daily AUC0-24 increase (L/(mg*h))") # Brooks 2024 Supplemental Equation 1 (+0.01152) and Table 3 Multivariable OR = 1.012 (95% CI 1.007-1.017; P = 0.0136)
  })

  model({
    # MASS::polr cumulative-logit parameterization:
    #   logit(P(Y <= m)) = zeta_m - (beta_HGB * HGB_BL + beta_AUC * AUC_LINEZOLID_TOTAL)
    # Higher baseline HGB (negative beta) increases P(Y <= m) (lower anemia risk);
    # higher daily linezolid AUC (positive beta) decreases P(Y <= m) (higher anemia risk).
    lp <- logite0 - (cov_hgb_bl_anemia * HGB_BL + cov_auc_linezolid_total_anemia * AUC_LINEZOLID_TOTAL)
    pcum0 <- expit(lp)
    pcum1 <- expit(lp + logitstep1)
    pcum2 <- expit(lp + logitstep1 + logitstep2)
    pcum3 <- expit(lp + logitstep1 + logitstep2 + logitstep3)
    p0 <- pcum0
    p1 <- pcum1 - pcum0
    p2 <- pcum2 - pcum1
    p3 <- pcum3 - pcum2
    p4 <- 1 - pcum3

    # rxode2 ordinal endpoint: categories 1-5 carry probabilities p0, p1, p2, p3
    # and 1 - (p0 + p1 + p2 + p3) = p4, so simulated category k is DAIDS grade k - 1.
    anemia_grade ~ c(p0, p1, p2, p3)
  })
}
