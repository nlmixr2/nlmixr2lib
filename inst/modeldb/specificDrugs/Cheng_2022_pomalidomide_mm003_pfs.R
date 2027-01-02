Cheng_2022_pomalidomide_mm003_pfs <- function() {
  description <- paste(
    "Weibull parametric progression-free survival (PFS) model in relapsed",
    "and refractory multiple myeloma, fitted to the phase III study",
    "CC-4047-MM-003 (pomalidomide plus low-dose dexamethasone versus",
    "high-dose dexamethasone; Cheng 2022). The survival function is",
    "S(t) = exp(-(t / Te)^p) with log-normal random effects on the scale Te",
    "and the shape p. log(Te) is shifted linearly by the model-predicted",
    "week-4 fractional change from baseline in serum M-protein",
    "(RCFB4_MPROTEIN), by baseline serum beta-2-microglobulin category",
    "(>= 5.5 and < 3.5 mg/L versus 3.5 to < 5.5 mg/L) and by ECOG",
    "performance status 0. RCFB4_MPROTEIN is supplied by the companion TGI",
    "model modellib('Cheng_2022_pomalidomide_mm003_mprotein') (output",
    "rcfb4_mprotein). No ODE state; exposes the progression-free",
    "probability surv, the hazard and the individual median PFS tmed. Time",
    "is in weeks.",
    sep = " "
  )
  reference <- paste(
    "Cheng Y, Hong K, Chen N, Yu X, Peluso T, Zhou S, Li Y.",
    "Aiding early clinical drug development by elucidation of the",
    "relationship between tumor growth inhibition and survival in",
    "relapsed/refractory multiple myeloma patients.",
    "EJHaem. 2022;3(3):815-827. doi:10.1002/jha2.494.",
    "Final-model estimates and covariate equation in Table 3 (footnote a);",
    "base model in Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Cheng_2022_myeloma_mprotein_pfs"

  paper_specific_parameters <- c(
    "lte_haz"
  )

  units <- list(
    time = "week",
    dosing = "n/a (no dose events; treatment enters only through the week-4 M-protein change covariate RCFB4_MPROTEIN)",
    concentration = "n/a (outputs are a progression-free probability, a hazard in 1/week and a median PFS time in weeks)"
  )

  covariateData <- list(
    RCFB4_MPROTEIN = list(
      description = "Individual model-predicted fractional change from baseline in serum M-protein at week 4, (y(week 4) - y0) / y0 (Cheng 2022 Equation 2). Negative values are M-protein reduction.",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. Model-derived: take output rcfb4_mprotein of modellib('Cheng_2022_pomalidomide_mm003_mprotein') per subject and bind it here (two-stage simulation). Enters log(Te) linearly and uncentred. Cheng 2022 Figure 5A tertiles: -0.99 to -0.26, -0.26 to -0.02, -0.01 to 1.28; Table S1 quartiles -0.99, -0.36, -0.14, 0.03, 1.28.",
      source_name = "M-protein week 4 change"
    ),
    B2M = list(
      description = "Baseline serum beta-2-microglobulin concentration.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Used only through the study's stratification categories: indicators (B2M >= 5.5) and (B2M < 3.5) are formed inside model(); the reference category is 3.5 to < 5.5 mg/L (Table 3 footnote a). Table 1 distribution: < 3.5 mg/L 29.9%, 3.5 to < 5.5 mg/L 33.0%, >= 5.5 mg/L 32.5%, missing 21 subjects (4.6%). Cheng 2022 does not say how missing values were handled; a subject supplied with a value in the reference band receives no beta-2-microglobulin effect.",
      source_name = "Baseline serum beta-2-microglobulin level"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance-status indicator: 1 if ECOG >= 1, 0 if ECOG = 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG = 0)",
      notes = "The paper's indicator is 'ECOG = 0' with reference 'ECOG > 0' (Table 3 footnote e), applied here as (1 - ECOG_GE1) so the printed coefficient stays literal. Table 1: ECOG 0 in 32.1%. The printed coefficient (-0.24) shortens Te for ECOG 0, which contradicts the paper's Results and Discussion statement that ECOG 0 was associated with longer PFS; encoded as printed (see the vignette).",
      source_name = "ECOG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 455L,
    n_studies = 1L,
    age_range = "35-87 years (median 64)",
    sex_female_pct = 41.1,
    race_ethnicity = "White 78.5%, Black or African American 1.5%, Asian 0.9%, other 0.9%, not collected 18.2%",
    disease_state = "relapsed and refractory multiple myeloma, late line (median 5 prior anti-myeloma therapies, range 2-17)",
    dose_range = "pomalidomide 4 mg/day days 1-21 + low-dose dexamethasone (n = 302) versus high-dose dexamethasone (n = 153)",
    notes = "Phase III CC-4047-MM-003 (NCT01311687). Weibull selected over exponential, Gompertz, log-logistic and uniform by BIC, parsimony, goodness of fit and VPC. Covariates by stepwise covariate modelling in Monolix (forward p = 0.05, backward p = 0.01); week-4 change was retained over weeks 2, 6, 8, 10 and 12. Discussion: published median PFS 4.0 months in this study."
  )

  ini({
    # Cheng 2022 Table 3, CC-4047-MM-003 column (final model). Te is the
    # Weibull scale and p the shape (Supplementary Table S2 footnote). Omega
    # rows are random-effect standard deviations; nlmixr2 variance = omega^2.
    lte_haz <- log(12.98); label("Weibull scale Te at the reference covariates (week)") # Table 3: Te = 12.98 (RSE 9.3%)
    lhaz_shape <- log(8.45); label("Weibull shape p (unitless)") # Table 3: P = 8.45 (RSE 17.5%)
    cov_rcfb4mprotein_te_haz <- -1.92; label("Effect of the week-4 fractional M-protein change on log(Te); per unit fraction (unitless)") # Table 3: M-protein week 4 change on Te = -1.92 (RSE 8.6%)
    cov_b2m_ge5p5_te_haz <- -0.13; label("Effect of baseline beta-2-microglobulin >= 5.5 mg/L on log(Te) (unitless)") # Table 3: B2M >= 5.5 mg/L on Te = -0.13 (RSE 79.2%)
    cov_b2m_lt3p5_te_haz <- 0.21; label("Effect of baseline beta-2-microglobulin < 3.5 mg/L on log(Te) (unitless)") # Table 3: B2M < 3.5 mg/L on Te = 0.21 (RSE 49.8%)
    cov_ecog0_te_haz <- -0.24; label("Effect of ECOG = 0 on log(Te) (unitless)") # Table 3: ECOG = 0 on Te = -0.24 (RSE 39.3%); reference ECOG > 0 (footnote e)

    etalte_haz ~ 0.4096 # Table 3: Omega(Te) = 0.64 (RSE 6.8%); 0.64^2
    etalhaz_shape ~ 1.2996 # Table 3: Omega(p) = 1.14 (RSE 11.4%); 1.14^2
  })
  model({
    b2m_ge5p5 <- 0
    if (B2M >= 5.5) b2m_ge5p5 <- 1
    b2m_lt3p5 <- 0
    if (B2M < 3.5) b2m_lt3p5 <- 1

    # Table 3 footnote a: log(Te_i) = log(Te_pop) + beta_w4 * (week-4 change)
    #   + beta_B2M>=5.5 + beta_B2M<3.5 + beta_ECOG0 + omega(Te).
    te_haz <- exp(lte_haz + cov_rcfb4mprotein_te_haz * RCFB4_MPROTEIN +
      cov_b2m_ge5p5_te_haz * b2m_ge5p5 + cov_b2m_lt3p5_te_haz * b2m_lt3p5 +
      cov_ecog0_te_haz * (1 - ECOG_GE1) + etalte_haz)
    haz_shape <- exp(lhaz_shape + etalhaz_shape)

    # Monolix Weibull time-to-event: h(t) = (p / Te) * (t / Te)^(p - 1),
    # cumulative hazard (t / Te)^p, survival exp(-(t / Te)^p).
    hazard <- (haz_shape / te_haz) * (t / te_haz)^(haz_shape - 1)
    cumhaz <- (t / te_haz)^haz_shape
    surv <- exp(-cumhaz)
    tmed <- te_haz * log(2)^(1 / haz_shape)
  })
}
