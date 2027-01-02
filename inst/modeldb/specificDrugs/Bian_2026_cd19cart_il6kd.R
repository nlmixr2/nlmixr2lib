Bian_2026_cd19cart_il6kd <- function() {
  description <- "Population cellular kinetic model for an IL-6-knockdown CD19-targeting CAR-T cell product in Chinese adults and adolescents with relapsed or refractory B-cell acute lymphoblastic leukemia (Bian 2026). Analytical expansion-then-biexponential-decline model adapted from Stein 2019: CAR transgene copies grow exponentially up to Tmax and then decline with a rapid contraction (alpha) and a slow persistence (beta, fixed) phase. The CD4+/CD8+ T-cell ratio of the infused product is a power covariate on Tmax."
  reference <- paste(
    "Bian Y, Yuan J, Huang C, Zhang K, Xue L, Xia F, Kang L, Wang Y, Zhang H,",
    "Yu L, Wu D, Miao L. Population cellular kinetics and exposure-CSR analysis",
    "of CAR-T cells in Chinese patients with relapsed/refractory B-ALL.",
    "Front Pharmacol. 2026;17:1878984. doi:10.3389/fphar.2026.1878984.",
    sep = " "
  )
  vignette <- "Bian_2026_cd19cart_il6kd"
  units <- list(
    time = "day",
    dosing = "transgene copies/ug genomic DNA",
    concentration = "transgene copies/ug genomic DNA"
  )

  covariateData <- list(
    CD4CD8_RATIO = list(
      description = "CD4+/CD8+ T-cell ratio of the infused CAR-T cell product",
      units = "(unitless)",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured on the manufactured CAR-T cell product (not on patient blood), one value per patient. Enters Tmax as a median-normalised power term (CD4CD8_RATIO / 1.95)^cov_cd4cd8_tmax; 1.95 is the cohort median of Bian 2026 Table 1 (range 0.05-25.17). Methods state that continuous covariates were centred at their median value; the power form is the Phoenix NLME default for a centred continuous covariate and is the form consistent with the Figure 2 Tmax-eta trend (see vignette Assumptions and deviations).",
      source_name = "CD4+/CD8+ T Cell ratio"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in the stepwise covariate search (Methods, Covariate screening) and not retained in the final model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the stepwise covariate search and not retained."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Figure 2) and not retained."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in the stepwise covariate search and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 131,
    n_studies = 1,
    n_observations = 2184,
    age_range = "11-68 years",
    age_median = "36 years",
    weight_range = "22-110 kg",
    weight_median = "61 kg",
    sex_female_pct = 45.04,
    race_ethnicity = c(Chinese = 100),
    disease_state = "Relapsed or refractory CD19-positive B-cell acute lymphoblastic leukemia (r/r B-ALL) after fludarabine plus cyclophosphamide lymphodepletion.",
    dose_range = "Target 5-10 x 10^6 CAR-T cells/kg (median 5 x 10^6 cells/kg; total 1.10-9.60 x 10^8 cells), given as three fractions on consecutive days (10%, 30%, 60%).",
    regions = "China (single centre; NCT03919240).",
    notes = "Bian 2026 Table 1. Product CD4+/CD8+ ratio median 1.95 (range 0.05-25.17); transduction efficiency median 44.6%; tumour burden median 1.00%; 10 patients (7.63%) received corticosteroids and 2 (1.53%) tocilizumab. CAR transgene copies quantified by qPCR (LLOQ 10 copies/ug DNA) within 90 days of infusion; 88.8% of samples fell between day 1 and day 28."
  )

  ini({
    # Final-model fixed effects, Bian 2026 Table 2 ('Final model' Estimate
    # column). Each parameter is constrained positive and carries exponential
    # (log-normal) IIV in Phoenix NLME, so it is held on the log scale here.
    lcmax <- log(46960); label("Maximum CAR transgene level at Tmax (copies/ug)") # Table 2, Cmax = 4.696 x 10^4 copies/ug
    ltpeak_expansion <- log(12.950); label("Time to maximal expansion at CD4CD8_RATIO = 1.95 (day)") # Table 2, Tmax = 12.950 days
    lfoldx <- log(127.480); label("Fold expansion from baseline to Cmax (unitless)") # Table 2, Foldx = 127.480
    lalpha <- log(0.225); label("Rapid contraction rate constant after Tmax (1/day)") # Table 2, Alpha = 0.225 1/day
    lbeta <- fixed(log(0.001)); label("Slow persistence rate constant after Tmax (1/day)") # Table 2, Beta = 0.001 1/day, fixed (Results, CAR-T cellular kinetics)
    lf_peak_persistent <- log(0.050); label("Fraction of Cmax declining at the slow rate beta (unitless)") # Table 2, FB = 0.050

    cov_cd4cd8_tpeak_expansion <- 0.092; label("Power exponent of product CD4+/CD8+ ratio on Tmax (unitless)") # Table 2, 'Covariate effect on Tmax' CD4+/CD8+ T Cell ratio = 0.092

    # IIV: Table 2 omega values are standard deviations of the exponential
    # random effects (squared here to variances); see vignette for the
    # Figure 2 eta-range check that settles the scale. No IIV on alpha,
    # beta or FB (Results: shrinkage > 0.5).
    etalcmax ~ 1.327104 # Table 2, omega Cmax = 1.152 (SD); 1.152^2
    etaltpeak_expansion ~ 0.085264 # Table 2, omega Tmax = 0.292 (SD); 0.292^2
    etalfoldx ~ 3.268864 # Table 2, omega Foldx = 1.808 (SD); 1.808^2

    # Additive error on natural-log-transformed copies (Equation 7,
    # Eobs = E * exp(EEps)), i.e. log-normal error in linear space.
    expSd <- 1.295; label("Additive residual SD on log-transformed transgene copies (unitless)") # Table 2, Epsilon = 1.295
  })

  model({
    # Individual parameters (Phoenix exponential random effects)
    cmax <- exp(lcmax + etalcmax)
    tpeak_expansion <- exp(ltpeak_expansion + etaltpeak_expansion) * (CD4CD8_RATIO / 1.95)^cov_cd4cd8_tpeak_expansion
    foldx <- exp(lfoldx + etalfoldx)
    alpha <- exp(lalpha)
    beta <- exp(lbeta)
    FB <- exp(lf_peak_persistent)

    # Derived quantities (Bian 2026 Equations 2-5)
    rho <- log(foldx) / tpeak_expansion # Equation 5: Foldx = exp(rho * Tmax)
    R0 <- cmax / foldx # Equation 2: R0 = Cmax / exp(rho * Tmax)
    AA <- cmax * (1 - FB) # Equation 3
    BB <- cmax * FB # Equation 4

    # Equation 1: exponential expansion until Tmax, biexponential decline after.
    # t is the time after CAR-T infusion used by the paper (TAD).
    if (t < tpeak_expansion) {
      Cc <- R0 * exp(rho * t)
    } else {
      Cc <- AA * exp(-alpha * (t - tpeak_expansion)) + BB * exp(-beta * (t - tpeak_expansion))
    }

    Cc ~ lnorm(expSd)
  })
}
