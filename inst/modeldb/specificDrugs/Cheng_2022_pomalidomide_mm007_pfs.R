Cheng_2022_pomalidomide_mm007_pfs <- function() {
  description <- paste(
    "Weibull parametric progression-free survival (PFS) model in relapsed",
    "and refractory multiple myeloma, fitted to the phase III study",
    "CC-4047-MM-007 (pomalidomide plus bortezomib plus low-dose",
    "dexamethasone versus bortezomib plus low-dose dexamethasone; Cheng",
    "2022). The survival function is S(t) = exp(-(t / Te)^p) with",
    "log-normal random effects on the scale Te and the shape p. log(Te) is",
    "shifted linearly by the model-predicted week-4 fractional change from",
    "baseline in serum M-protein (RCFB4_MPROTEIN), by baseline serum",
    "beta-2-microglobulin category (>= 5.5 and 3.5 to < 5.5 mg/L versus",
    "< 3.5 mg/L), by ECOG performance status 0 and by exactly one prior",
    "anti-myeloma regimen (LINE_2L). RCFB4_MPROTEIN is supplied by the",
    "companion TGI model modellib('Cheng_2022_pomalidomide_mm007_mprotein')",
    "(output rcfb4_mprotein). No ODE state; exposes the progression-free",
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
    "Final-model estimates and covariate equation in Table 3 (footnote b);",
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
      notes = "Time-fixed per subject. Model-derived: take output rcfb4_mprotein of modellib('Cheng_2022_pomalidomide_mm007_mprotein') per subject and bind it here (two-stage simulation). Enters log(Te) linearly and uncentred. Cheng 2022 Figure 5B tertiles: -0.98 to -0.54, -0.54 to -0.32, -0.32 to 0.65; Table S1 quartiles -0.98, -0.60, -0.44, -0.27, 0.65.",
      source_name = "M-protein week 4 change"
    ),
    B2M = list(
      description = "Baseline serum beta-2-microglobulin concentration.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Used only through the study's stratification categories: indicators (B2M >= 5.5) and (3.5 <= B2M < 5.5) are formed inside model(); the reference category is < 3.5 mg/L (Table 3 footnote b). Table 1 distribution: < 3.5 mg/L 54.2%, 3.5 to < 5.5 mg/L 28.4%, >= 5.5 mg/L 17.4%.",
      source_name = "Baseline serum beta-2-microglobulin level"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance-status indicator: 1 if ECOG >= 1, 0 if ECOG = 0.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG = 0)",
      notes = "The paper's indicator is 'ECOG = 0' with reference 'ECOG > 0' (Table 3 footnote e), applied here as (1 - ECOG_GE1) so the printed coefficient stays literal. Table 1: ECOG 0 in 51.2%. The printed coefficient (-0.31) shortens Te for ECOG 0, which contradicts the paper's Results and Discussion statement that ECOG 0 was associated with longer PFS; encoded as printed (see the vignette).",
      source_name = "ECOG"
    ),
    LINE_2L = list(
      description = "Second-line-therapy indicator: 1 = exactly one prior anti-myeloma regimen, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (more than one prior regimen)",
      notes = "The paper's indicator is 'prior anti-myeloma regimen = 1' with reference '> 1' (Table 3 footnote f). One prior regimen means the studied treatment is second line, so LINE_2L = as.integer(n_prior == 1). Table 1: median 2 prior therapies (range 1-5); the fraction with exactly one is not reported. The printed coefficient (-0.32) shortens Te for one prior regimen, which contradicts the paper's statement that fewer prior regimens were associated with longer PFS; encoded as printed (see the vignette).",
      source_name = "Prior anti-myeloma regimen"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 559L,
    n_studies = 1L,
    age_range = "27-89 years (median 68)",
    sex_female_pct = 46.0,
    race_ethnicity = "White 84.3%, Black or African American 3.8%, Asian 3.9%, other 7.0%, not collected 1.1%",
    disease_state = "relapsed and refractory multiple myeloma, earlier line (median 2 prior anti-myeloma therapies, range 1-5)",
    dose_range = "pomalidomide 4 mg days 1-14 + bortezomib 1.3 mg/m^2 + low-dose dexamethasone (n = 281) versus bortezomib + low-dose dexamethasone (n = 278)",
    notes = "Phase III CC-4047-MM-007 (NCT01734928). Weibull selected by BIC, parsimony, goodness of fit and VPC; covariates by stepwise covariate modelling in Monolix. Discussion: published median PFS 11.2 months in this study."
  )

  ini({
    # Cheng 2022 Table 3, CC-4047-MM-007 column (final model). Omega rows are
    # random-effect standard deviations; nlmixr2 variance = omega^2.
    lte_haz <- log(31.95); label("Weibull scale Te at the reference covariates (week)") # Table 3: Te = 31.95 (RSE 13.3%)
    lhaz_shape <- log(9.30); label("Weibull shape p (unitless)") # Table 3: P = 9.30 (RSE 14.7%)
    cov_rcfb4mprotein_te_haz <- -2.05; label("Effect of the week-4 fractional M-protein change on log(Te); per unit fraction (unitless)") # Table 3: M-protein week 4 change on Te = -2.05 (RSE 9.0%)
    cov_b2m_ge5p5_te_haz <- -0.90; label("Effect of baseline beta-2-microglobulin >= 5.5 mg/L on log(Te) (unitless)") # Table 3: B2M >= 5.5 mg/L on Te = -0.90 (RSE 14.7%)
    cov_b2m_3p5to5p5_te_haz <- -0.42; label("Effect of baseline beta-2-microglobulin 3.5 to < 5.5 mg/L on log(Te) (unitless)") # Table 3: B2M >= 3.5 and < 5.5 mg/L on Te = -0.42 (RSE 27.2%)
    cov_ecog0_te_haz <- -0.31; label("Effect of ECOG = 0 on log(Te) (unitless)") # Table 3: ECOG = 0 on Te = -0.31 (RSE 32.2%); reference ECOG > 0 (footnote e)
    cov_line2l_te_haz <- -0.32; label("Effect of exactly one prior anti-myeloma regimen on log(Te) (unitless)") # Table 3: Prior anti-myeloma regimen = 1 = -0.32 (RSE 32.4%); reference > 1 (footnote f)

    etalte_haz ~ 0.8836 # Table 3: Omega(Te) = 0.94 (RSE 4.8%); 0.94^2
    etalhaz_shape ~ 0.9604 # Table 3: Omega(p) = 0.98 (RSE 10.1%); 0.98^2
  })
  model({
    b2m_ge5p5 <- 0
    if (B2M >= 5.5) b2m_ge5p5 <- 1
    b2m_3p5to5p5 <- 0
    if (B2M >= 3.5 && B2M < 5.5) b2m_3p5to5p5 <- 1

    # Table 3 footnote b.
    te_haz <- exp(lte_haz + cov_rcfb4mprotein_te_haz * RCFB4_MPROTEIN +
      cov_b2m_ge5p5_te_haz * b2m_ge5p5 + cov_b2m_3p5to5p5_te_haz * b2m_3p5to5p5 +
      cov_ecog0_te_haz * (1 - ECOG_GE1) + cov_line2l_te_haz * LINE_2L + etalte_haz)
    haz_shape <- exp(lhaz_shape + etalhaz_shape)

    # Monolix Weibull time-to-event: h(t) = (p / Te) * (t / Te)^(p - 1).
    hazard <- (haz_shape / te_haz) * (t / te_haz)^(haz_shape - 1)
    cumhaz <- (t / te_haz)^haz_shape
    surv <- exp(-cumhaz)
    tmed <- te_haz * log(2)^(1 / haz_shape)
  })
}
