Mu_2022_equecabtageneAutoleucel <- function() {
  description <- "Cellular kinetic model for the fully human anti-BCMA CAR T-cell product CT103A (equecabtagene autoleucel) in adults with relapsed or refractory multiple myeloma (Mu 2022, final 'modified' model). Single-infusion expansion-then-biexponential-contraction analytical model fitted in NONMEM $PRED: peripheral transgene grows exponentially from Cmax/foldx at rate rho = ln(foldx)/Tmax up to Tmax, after which a fraction 1 - fb contracts at rate alpha and a fraction fb persists at rate beta. Extramedullary multiple myeloma multiplies Cmax by 0.468. Also returns the effector (rapidly contracting) and memory (persistent) CAR T-cell components of the transgene signal."
  reference <- paste(
    "Mu W, Long X, Cai H, Chen C, Hu G, Lou Y, Xing S, Wang D, Wang J, Xiao M,",
    "Wang K, Sun Z, Li C, Zhou J, Chen L. A Model Perspective Explanation of the Long-Term Sustainability",
    "of a Fully Human BCMA-Targeting CAR (CT103A) T-Cell Immunotherapy.",
    "Front Pharmacol. 2022;13:803693. doi:10.3389/fphar.2022.803693.",
    "Final estimates from Table 2 and the NONMEM control stream in the",
    "Supplementary Material (whose initial estimates are the final values).",
    sep = " "
  )
  vignette <- "Mu_2022_equecabtageneAutoleucel"
  units <- list(
    time = "day",
    dosing = "none (analytical model of the transgene level after a single CAR T-cell infusion at time 0; no dose records are needed)",
    concentration = "CAR transgene copies/ug genomic DNA"
  )

  covariateData <- list(
    DIS_EMD = list(
      description = "Extramedullary multiple myeloma (soft-tissue masses in extraosseous locations from haematogenous spread, not contiguous to involved bone) at baseline",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no extramedullary spreading)",
      notes = "Power-form effect on Cmax: Cmax * 0.46805^DIS_EMD (control stream CMAX = THETA(5)*THETA(7)**Extramedullary). 5 of 18 patients (27.8%) had extramedullary disease (Table 1).",
      source_name = "Extramedullary"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened by stepwise covariate modelling; not retained (Table S2, p = 0.6362 on eta Cmax)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened by stepwise covariate modelling; not retained (Table S2)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'Gender'; not retained (Table S2)."
    ),
    HCT_PRIOR = list(
      description = "Prior autologous haematopoietic stem cell transplantation",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'Autotransplant'; not retained on any parameter (Table S2), although AUC0-28 was lower with prior auto-HSCT (Figure 1E, p = 0.036)."
    ),
    PRIOR_CART = list(
      description = "Prior murine anti-BCMA CAR T-cell therapy",
      units = "(binary)",
      type = "binary",
      notes = "Screened as 'otherCART'; not retained (Table S2)."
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
    notes = "Peripheral CAR transgene measured by droplet digital PCR; 41 of the 469 measurements were below the limit of quantitation (20 copies/ug genomic DNA). 17/18 patients had cytokine release syndrome; 11 received tocilizumab and 12 corticosteroids (Table 1)."
  )

  ini({
    # Final estimates from the Supplementary NONMEM control stream ($THETA),
    # which carries the Table 2 values at full precision.
    lfoldx <- log(5460.4)
    label("Fold expansion of transgene from time 0 to Tmax, foldx (unitless)") # Control stream THETA(1) = 5460.4; Table 2 'foldx' = 5,460
    lf_peak_persistent <- log(0.117207)
    label("Fraction of the transgene at Tmax contracting at the slow rate beta, fb (unitless)") # Control stream THETA(2) = 0.117207; Table 2 'fb' = 0.1172
    lalpha <- log(0.109265)
    label("Rapid (effector) contraction rate constant, alpha (1/day)") # Control stream THETA(3) = 0.109265; Table 2 'Alpha' = 0.1093 1/day
    lbeta <- log(0.00612234)
    label("Slow (memory) contraction rate constant, beta (1/day)") # Control stream THETA(4) = 0.00612234; Table 2 'Beta' = 0.006122 1/day
    lcmax <- log(67060.5)
    label("Maximal peripheral transgene level, Cmax, per ug of genomic DNA (copies/ug)") # Control stream THETA(5) = 67060.5; Table 2 'Cmax' = 67,060 Copy/ug
    ltpeak_expansion <- log(8.65658)
    label("Time of maximal expansion, Tmax (day)") # Control stream THETA(6) = 8.65658; Table 2 'Tmax' = 8.657 Days
    cov_emd_cmax <- 0.46805
    label("Multiplicative factor on Cmax for extramedullary disease (unitless)") # Control stream THETA(7) = 0.46805; Table 2 'Extramedullary spreading' = 0.468

    # IIV: exponential (log-normal) on every parameter. The control stream
    # $OMEGA carries the final variances; Table 2's random-effect column
    # is 100*sqrt(omega^2) (e.g. 100*sqrt(4.64825) = 215.6).
    etalfoldx ~ 4.64825 # Control stream $OMEGA PPV_foldx = 4.64825; Table 2 random effect 'foldx' = 215.6
    etalf_peak_persistent ~ 2.37135 # Control stream $OMEGA PPV_fb = 2.37135; Table 2 random effect 'fb' = 154
    etalalpha ~ 0.540133 # Control stream $OMEGA PPV_alpha = 0.540133; Table 2 random effect 'Alpha' = 73.49
    etalbeta ~ 1.1511 # Control stream $OMEGA PPV_beta = 1.1511; Table 2 random effect 'Beta' = 107.3
    etalcmax ~ 0.353954 # Control stream $OMEGA PPV_Cmax = 0.353954; Table 2 random effect 'Cmax' = 59.49
    etaltpeak_expansion ~ 0.084185 # Control stream $OMEGA PPV_Tmax = 0.084185; Table 2 random effect 'Tmax' = 29.01

    # Residual error Y = IPRED*(1+EPS(1)) + EPS(2); $SIGMA holds variances.
    propSd <- 0.470091
    label("Proportional residual error (fraction)") # Control stream $SIGMA RUV_CV = 0.220986 (variance); sqrt = 0.4701; Table 2 'Sigma proportional' = 47.01
    addSd <- 0.318967
    label("Additive residual error, per ug of genomic DNA (copies/ug)") # Control stream $SIGMA RUV_SD = 0.10174 (variance); sqrt = 0.3190; Table 2 'Sigma additive' = 0.319
  })

  model({
    # Individual parameters (control stream $PRED)
    foldx <- exp(lfoldx + etalfoldx)
    f_peak_persistent <- exp(lf_peak_persistent + etalf_peak_persistent)
    alpha <- exp(lalpha + etalalpha)
    beta <- exp(lbeta + etalbeta)
    cmax <- exp(lcmax + etalcmax) * cov_emd_cmax^DIS_EMD
    tpeak_expansion <- exp(ltpeak_expansion + etaltpeak_expansion)

    # Expansion rate (Eq. 2; control stream P = log(foldx)/TMAX)
    rho <- log(foldx) / tpeak_expansion

    # Analytical transgene profile (Eq. 2). fb is log-normal without an
    # upper bound, so an individual fb can exceed 1 (Table S4 has two such
    # patients); the control stream applies no truncation and neither does
    # this file.
    if (t < tpeak_expansion) {
      Cc <- cmax / foldx * exp(rho * t)
      effector <- Cc
      memory <- 0
    } else {
      Cc <- cmax * (1 - f_peak_persistent) * exp(-alpha * (t - tpeak_expansion)) +
        cmax * f_peak_persistent * exp(-beta * (t - tpeak_expansion))
      # Effector / memory split (Methods 'Calculation of effector and memory
      # CT103A'): the effector pool decays at alpha from Cmax and feeds the
      # memory pool at fb*(alpha - beta)*effector, which decays at beta.
      # Their sum equals Cc.
      effector <- cmax * exp(-alpha * (t - tpeak_expansion))
      memory <- cmax * f_peak_persistent * (exp(-beta * (t - tpeak_expansion)) - exp(-alpha * (t - tpeak_expansion)))
    }

    Cc ~ add(addSd) + prop(propSd)
  })
}
