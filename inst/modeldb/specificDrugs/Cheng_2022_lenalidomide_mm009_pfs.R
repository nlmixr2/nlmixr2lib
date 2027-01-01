Cheng_2022_lenalidomide_mm009_pfs <- function() {
  description <- paste(
    "Weibull parametric progression-free survival (PFS) model in previously",
    "treated multiple myeloma, fitted to the phase III study CC-5013-MM-009",
    "(lenalidomide plus dexamethasone versus placebo plus dexamethasone;",
    "Cheng 2022). The survival function is S(t) = exp(-(t / Te)^p) with",
    "log-normal random effects on the scale Te and the shape p. log(Te) is",
    "shifted linearly by the model-predicted week-4 change from baseline in",
    "serum M-protein, expressed in percent (100 * RCFB4_MPROTEIN; see the",
    "vignette for why), by baseline serum beta-2-microglobulin > 2.5 mg/L",
    "and by exactly one prior anti-myeloma regimen (LINE_2L).",
    "RCFB4_MPROTEIN is supplied by the companion TGI model",
    "modellib('Cheng_2022_lenalidomide_mm009_mprotein') (output",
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
    "Final-model estimates and covariate equation in Table 3 (footnote c);",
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
      notes = "Time-fixed per subject. Model-derived: take output rcfb4_mprotein of modellib('Cheng_2022_lenalidomide_mm009_mprotein') per subject and bind it here (two-stage simulation). Supplied as a fraction like the sibling models, and multiplied by 100 inside model() because the printed coefficient (-0.03, RSE 8.3%) is per percentage point: per unit fraction it would imply a standard error of 0.0025, about 70 times smaller than in the two larger sibling studies, and an effect too small to separate the Figure 5C tertiles. Cheng 2022 Figure 5C tertiles: -0.89 to -0.55, -0.55 to -0.28, -0.28 to 0.90; Table S1 quartiles -0.89, -0.60, -0.44, -0.21, 0.90.",
      source_name = "M-protein week 4 change"
    ),
    B2M = list(
      description = "Baseline serum beta-2-microglobulin concentration.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed. Used only through the study's stratification category: indicator (B2M > 2.5) is formed inside model(); the reference category is <= 2.5 mg/L (Table 3 footnote d). Table 1 distribution: <= 2.5 mg/L 29.2%, > 2.5 mg/L 70.8%.",
      source_name = "Baseline serum beta-2-microglobulin level"
    ),
    LINE_2L = list(
      description = "Second-line-therapy indicator: 1 = exactly one prior anti-myeloma regimen, 0 = otherwise.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (more than one prior regimen)",
      notes = "The paper's indicator is 'prior anti-myeloma regimen = 1' with reference '> 1' (Table 3 footnote f), so LINE_2L = as.integer(n_prior == 1). Table 1: median 2 prior therapies (range 0-8); the fraction with exactly one is not reported, and the paper does not say how the few subjects with no prior therapy were classified (here they fall in the reference). The printed coefficient (-0.30) shortens Te for one prior regimen, which contradicts the paper's statement that fewer prior regimens were associated with longer PFS; encoded as printed (see the vignette).",
      source_name = "Prior anti-myeloma regimen"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 353L,
    n_studies = 1L,
    age_range = "36-86 years (median 64)",
    sex_female_pct = 40.5,
    race_ethnicity = "White 81.9%, Black or African American 11.9%, Asian 2.0%, other 4.2%",
    disease_state = "previously treated multiple myeloma (median 2 prior anti-myeloma therapies, range 0-8)",
    dose_range = "lenalidomide 25 mg once daily days 1-21 + dexamethasone (n = 177) versus placebo + dexamethasone (n = 176)",
    notes = "Phase III CC-5013-MM-009 (NCT00056160). Weibull selected by BIC, parsimony, goodness of fit and VPC; covariates by stepwise covariate modelling in Monolix. ECOG was not retained in this study's final model."
  )

  ini({
    # Cheng 2022 Table 3, CC-5013-MM-009 column (final model). Omega rows are
    # random-effect standard deviations; nlmixr2 variance = omega^2.
    lte_haz <- log(28.03); label("Weibull scale Te at the reference covariates (week)") # Table 3: Te = 28.03 (RSE 16.1%)
    lhaz_shape <- log(7.31); label("Weibull shape p (unitless)") # Table 3: P = 7.31 (RSE 13.1%)
    cov_rcfb4mprotein_te_haz <- -0.03; label("Effect of the week-4 M-protein change on log(Te); per percentage point (1/%)") # Table 3: M-protein week 4 change on Te = -0.03 (RSE 8.3%); applied per percent, see covariateData notes
    cov_b2m_gt2p5_te_haz <- -0.53; label("Effect of baseline beta-2-microglobulin > 2.5 mg/L on log(Te) (unitless)") # Table 3: B2M > 2.5 mg/L on Te = -0.53 (RSE 24.0%); reference <= 2.5 (footnote d)
    cov_line2l_te_haz <- -0.30; label("Effect of exactly one prior anti-myeloma regimen on log(Te) (unitless)") # Table 3: Prior anti-myeloma regimen = 1 = -0.30 (RSE 40.8%); reference > 1 (footnote f)

    etalte_haz ~ 1.44 # Table 3: Omega(Te) = 1.2 (RSE 5.2%); 1.2^2
    etalhaz_shape ~ 0.64 # Table 3: Omega(p) = 0.8 (RSE 15.5%); 0.8^2
  })
  model({
    b2m_gt2p5 <- 0
    if (B2M > 2.5) b2m_gt2p5 <- 1

    # Week-4 change in percent of baseline (see covariateData notes).
    pct_rcfb4_mprotein <- 100 * RCFB4_MPROTEIN

    # Table 3 footnote c.
    te_haz <- exp(lte_haz + cov_rcfb4mprotein_te_haz * pct_rcfb4_mprotein +
      cov_b2m_gt2p5_te_haz * b2m_gt2p5 + cov_line2l_te_haz * LINE_2L + etalte_haz)
    haz_shape <- exp(lhaz_shape + etalhaz_shape)

    # Monolix Weibull time-to-event: h(t) = (p / Te) * (t / Te)^(p - 1).
    hazard <- (haz_shape / te_haz) * (t / te_haz)^(haz_shape - 1)
    cumhaz <- (t / te_haz)^haz_shape
    surv <- exp(-cumhaz)
    tmed <- te_haz * log(2)^(1 / haz_shape)
  })
}
