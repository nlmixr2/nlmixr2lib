Mu_2022_equecabtageneAutoleucel_comedication <- function() {
  description <- "Cellular kinetic model for the fully human anti-BCMA CAR T-cell product CT103A (equecabtagene autoleucel) in adults with relapsed or refractory multiple myeloma, testing the effect of cytokine-release-syndrome co-medication on expansion (Mu 2022, F1/F2 model). Same expansion-then-biexponential-contraction analytical model as the base model, with the expansion rate rho multiplied by F1 = 0.966 from the first tocilizumab administration and by F2 = 0.944 from the first corticosteroid administration up to Tmax. Both factors are close to 1; the authors concluded that neither co-medication affects CT103A expansion and did not carry them into the final model."
  reference <- paste(
    "Mu W, Long X, Cai H, Chen C, Hu G, Lou Y, Xing S, Wang D, Wang J, Xiao M,",
    "Wang K, Sun Z, Li C, Zhou J, Chen L. A Model Perspective Explanation of the",
    "Long-Term Sustainability of a Fully Human BCMA-Targeting CAR (CT103A)",
    "T-Cell Immunotherapy. Front Pharmacol. 2022;13:803693.",
    "doi:10.3389/fphar.2022.803693.",
    "Estimates from Supplementary Table S3; structure from Eq. 3.",
    sep = " "
  )
  vignette <- "Mu_2022_equecabtageneAutoleucel"
  units <- list(
    time = "day",
    dosing = "none (analytical model of the transgene level after a single CAR T-cell infusion at time 0; no dose records are needed)",
    concentration = "CAR transgene copies/ug genomic DNA"
  )

  covariateData <- list(
    T_TOCILIZUMAB = list(
      description = "Time of the first tocilizumab administration after the CAR T-cell infusion",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Static per-subject switch time (Ttoci, Eq. 3; T1 in the text). The expansion rate is multiplied by F1 for t >= T_TOCILIZUMAB. A patient who never received tocilizumab, or received it only after Tmax, takes any value at or beyond Tmax (e.g. 1e6). 11/18 patients received tocilizumab 8 mg/kg IV for CRS.",
      source_name = "Ttoci (with indicator toci)"
    ),
    T_CORTICOSTEROID = list(
      description = "Time of the first systemic corticosteroid administration after the CAR T-cell infusion",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = "Static per-subject switch time (Tster, Eq. 3; T2 in the text). The expansion rate is multiplied by F2 for t >= T_CORTICOSTEROID. A patient who never received corticosteroids, or received them only after Tmax, takes any value at or beyond Tmax (e.g. 1e6). 12/18 patients received IV dexamethasone or methylprednisolone for CRS.",
      source_name = "Tster (with indicator ster)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18L,
    n_studies = 1L,
    n_observations = 469L,
    age_range = "38-66 years (median 53.5, mean 54)",
    sex_female_pct = 44.4,
    race_ethnicity = c(Han = 100),
    disease_state = "Relapsed or refractory multiple myeloma; 5/18 (27.8%) with extramedullary disease, 6/18 (33.3%) prior autologous HSCT, 4/18 (22.2%) prior murine anti-BCMA CAR T-cell therapy, 3-6 prior lines of therapy.",
    dose_range = "Single intravenous infusion of 1, 3 or 6 x 10^6 CAR-positive T cells/kg (9, 6 and 3 patients).",
    regions = "China (phase 1 study ChiCTR1800018137; Wang et al. 2021)",
    notes = "Peripheral CAR transgene measured by droplet digital PCR; 41 of the 469 measurements were below the limit of quantitation (20 copies/ug genomic DNA). 11 patients received tocilizumab (8 mg/kg IV, maximum 720 mg) and 12 corticosteroids (median cumulative dexamethasone-equivalent dose 40 mg, median duration 3 days) for CRS (Results)."
  )

  ini({
    lfoldx <- log(4111)
    label("Fold expansion of transgene from time 0 to Tmax, foldx (unitless)") # Table S3 'foldx' = 4111
    lf_peak_persistent <- log(0.1304)
    label("Fraction of the transgene at Tmax contracting at the slow rate beta, fb (unitless)") # Table S3 'fb' = 0.1304
    lalpha <- log(0.0946)
    label("Rapid (effector) contraction rate constant, alpha (1/day)") # Table S3 'alpha' = 0.0946 1/day
    lbeta <- log(0.004866)
    label("Slow (memory) contraction rate constant, beta (1/day)") # Table S3 'beta' = 0.004866 1/day
    lcmax <- log(60330)
    label("Maximal peripheral transgene level, Cmax, per ug of genomic DNA (copies/ug)") # Table S3 'C max' = 60330 Copies/ug
    ltpeak_expansion <- log(8.354)
    label("Time of maximal expansion, Tmax (day)") # Table S3 'T max' = 8.354 Days
    cov_tocilizumab_rho <- 0.9663
    label("Multiplicative factor on the expansion rate from the first tocilizumab dose, F1 (unitless)") # Table S3 'F1' = 0.9663
    cov_corticosteroid_rho <- 0.9435
    label("Multiplicative factor on the expansion rate from the first corticosteroid dose, F2 (unitless)") # Table S3 'F2' = 0.9435

    # IIV: Table S3's random-effect column is 100*sqrt(omega^2), the same
    # convention as Table 2 (whose values equal 100*sqrt of the control
    # stream $OMEGA), so omega^2 = (value/100)^2.
    etalfoldx ~ 5.438224 # Table S3 random effect 'foldx' = 233.2; (2.332)^2
    etalf_peak_persistent ~ 2.238016 # Table S3 random effect 'fb' = 149.6; (1.496)^2
    etalalpha ~ 0.9343156 # Table S3 random effect 'alpha' = 96.66; (0.9666)^2
    etalbeta ~ 0.9735689 # Table S3 random effect 'beta' = 98.67; (0.9867)^2
    etalcmax ~ 0.632025 # Table S3 random effect 'C max' = 79.5; (0.795)^2
    etaltpeak_expansion ~ 0.08462281 # Table S3 random effect 'T max' = 29.09; (0.2909)^2

    propSd <- 0.4693
    label("Proportional residual error (fraction)") # Table S3 'sigma proportional' = 46.93
    addSd <- 0.332
    label("Additive residual error, per ug of genomic DNA (copies/ug)") # Table S3 'sigma additive' = 0.332
  })

  model({
    foldx <- exp(lfoldx + etalfoldx)
    f_peak_persistent <- exp(lf_peak_persistent + etalf_peak_persistent)
    alpha <- exp(lalpha + etalalpha)
    beta <- exp(lbeta + etalbeta)
    cmax <- exp(lcmax + etalcmax)
    tpeak_expansion <- exp(ltpeak_expansion + etaltpeak_expansion)
    rho <- log(foldx) / tpeak_expansion

    # Eq. 3: from each first co-medication dose onward the expansion rate is
    # multiplied by its factor (F1 tocilizumab, F2 corticosteroid; both
    # factors apply after both doses). Eq. 3 is printed for tocilizumab
    # first; the effective expansion time below applies the same rule in
    # either order.
    if (T_TOCILIZUMAB <= T_CORTICOSTEROID) {
      tsw1 <- T_TOCILIZUMAB
      tsw2 <- T_CORTICOSTEROID
      fsw1 <- cov_tocilizumab_rho
    } else {
      tsw1 <- T_CORTICOSTEROID
      tsw2 <- T_TOCILIZUMAB
      fsw1 <- cov_corticosteroid_rho
    }
    if (t < tsw1) {
      texp <- t
    } else if (t < tsw2) {
      texp <- tsw1 + fsw1 * (t - tsw1)
    } else {
      texp <- tsw1 + fsw1 * (tsw2 - tsw1) +
        cov_tocilizumab_rho * cov_corticosteroid_rho * (t - tsw2)
    }

    # Eq. 3: after Tmax the contraction starts from Cmax itself, so with a
    # co-medication switch before Tmax the profile is discontinuous at Tmax,
    # exactly as printed.
    if (t < tpeak_expansion) {
      Cc <- cmax / foldx * exp(rho * texp)
    } else {
      Cc <- cmax * (1 - f_peak_persistent) * exp(-alpha * (t - tpeak_expansion)) +
        cmax * f_peak_persistent * exp(-beta * (t - tpeak_expansion))
    }

    Cc ~ add(addSd) + prop(propSd)
  })
}
