Lao_2012_sorla_qsp <- function() {
  description <- paste(
    "QSP. In vitro (cultured cells). Lao 2012 multi-compartment model of",
    "amyloid precursor protein (APP) processing by alpha- and beta-secretase",
    "and its inhibition by the sorting receptor SORLA. APP, alpha-secretase",
    "and beta-secretase each partition between a monomer-processing and a",
    "dimer-processing pathway; APP moves from the trans-Golgi network (TGN,",
    "where SORLA binds it) to the cell surface (alpha-secretase cleavage to",
    "sAPPalpha) and on to the endosomes (beta-secretase cleavage to",
    "sAPPbeta). Every transport, dimerisation and SORLA-binding step is in",
    "quasi-equilibrium and the secretase-APP complexes are in quasi-steady",
    "state, so the published model is algebraic: given the conserved totals",
    "of APP and SORLA it solves three conservation equations numerically",
    "(the authors' MATLAB fzero steps, here bisection loops) and returns the",
    "sAPPalpha and sAPPbeta production rates, which this file also",
    "integrates into accumulated product amounts. Amounts in fmol, time in",
    "hours. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Lao A, Schmidt V, Schmitz Y, Willnow TE, Wolkenhauer O (2012).",
    "Multi-compartmental modeling of SORLA's influence on amyloidogenic",
    "processing in Alzheimer's disease. BMC Syst Biol 6:74.",
    "doi:10.1186/1752-0509-6-74. PMCID: PMC3483162.",
    "Reduced equations from Additional file 1 sections 1.3-1.4 (Equations",
    "1-18); parameter values from Additional file 1 Table S4.",
    sep = " "
  )
  vignette <- "Lao_2012_sorla_qsp"
  dosing <- c("app_total", "sorla_total")

  # Every state is a species of the published reaction network; none maps
  # onto a canonical PK compartment role. app_tot and sorla_tot hold the
  # conserved totals (APP_Tot and SORLA_Tot of Additional file 1 Equations
  # 3-4) and are set by a bolus; the four product states integrate the
  # production rates of Equations 16-17.
  paper_specific_compartments <- c(
    "app_total",
    "sorla_total",
    "sappa1",
    "sappa2",
    "sappb1",
    "sappb2"
  )

  paper_specific_parameters <- c(
    "alpha_secretase_total",
    "beta_secretase_total",
    "keq_b1",
    "keq_b2",
    "keq_b3",
    "keq_c1",
    "keq_c2",
    "keq_c3",
    "keq_cs1",
    "keq_cs2",
    "keq_e1",
    "keq_e2",
    "keq_g1",
    "keq_g2",
    "keq_g3",
    "keq_s1",
    "keq_s2",
    "sorla_dim",
    "sorla_mono"
  )
  units <- list(
    time = "h",
    dosing = "fmol (bolus of total APP into app_tot and of total SORLA into sorla_tot)",
    concentration = "fmol (all species are amounts; production rates are fmol/h)"
  )

  covariateData <- list()

  compartmentData <- list(
    app_total = list(
      analyte = "total amyloid precursor protein (APP), all forms (conserved, APP_Tot)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    sorla_total = list(
      analyte = "total sorting receptor SORLA, free and APP-bound (conserved, SORLA_Tot)",
      units = "fmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    sappa1 = list(
      analyte = "soluble APP-alpha produced by monomer processing (sAPPalpha1)",
      units = "fmol",
      specimen = "culture medium",
      verified = TRUE
    ),
    sappa2 = list(
      analyte = "soluble APP-alpha produced by dimer processing (sAPPalpha2)",
      units = "fmol",
      specimen = "culture medium",
      verified = TRUE
    ),
    sappb1 = list(
      analyte = "soluble APP-beta produced by monomer processing (sAPPbeta1)",
      units = "fmol",
      specimen = "culture medium",
      verified = TRUE
    ),
    sappb2 = list(
      analyte = "soluble APP-beta produced by dimer processing (sAPPbeta2)",
      units = "fmol",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (cultured cells; data of Schmidt et al. 2012, EMBO J 31:187)",
    n_subjects = NA_integer_,
    n_studies = 9L,
    disease_state = paste(
      "Cell model of Alzheimer's disease APP processing: cells expressing",
      "increasing amounts of APP, without or with the AD risk factor SORLA.",
      sep = " "
    ),
    dose_range = paste(
      "Total APP 0-400 nM (Figures 2, 4-8); SORLA at 0, 3%, 12%, 30% and",
      "100% of SORLA_Tot = 2.43e5 fmol (Figures 4-7), up to 5000% in",
      "Additional file 1 Figure S1.",
      sep = " "
    ),
    notes = paste(
      "Fitted by weighted nonlinear least squares (MATLAB lsqnonlin, 500",
      "random-start global estimates; best residual 21.5) to four",
      "biologically independent dose-response series without SORLA and five",
      "with SORLA, 64 data points each, from Schmidt et al. 2012. Fitted",
      "quantities were total sAPPalpha and sAPPbeta production without and",
      "with SORLA and total APP with SORLA. 27 parameters were estimated; no",
      "estimation uncertainty is reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All 27 values are the Additional file 1 Table S4 estimates (the best
    # of 500 global fits, residual 2.15e1). No uncertainty is reported, so
    # every value is fixed. Amounts are fmol and rate constants 1/h.
    # Equilibrium constants KX of the paper are written keq_x here so they
    # do not collide with the lower-case rate constants.
    # =====================================================================

    # --- Conserved secretase totals and the SORLA partition at 100%
    #     SORLA_Tot (Equations 1, 2, 4).
    alpha_secretase_total <- fixed(5.52e3) ; label("Total alpha-secretase, alpha_Tot (fmol)")  # Table S4 alpha_Tot = 5.52 x 10^3 fmol
    beta_secretase_total <- fixed(1.31e1) ; label("Total beta-secretase, beta_Tot (fmol)")  # Table S4 beta_Tot = 1.31 x 10^1 fmol
    sorla_mono <- fixed(1.23e1) ; label("SORLA assigned to monomer processing at 100% SORLA_Tot (fmol)")  # Table S4 SORLA_monomer = 1.23 x 10^1 fmol
    sorla_dim <- fixed(2.43e5) ; label("SORLA assigned to dimer processing at 100% SORLA_Tot (fmol)")  # Table S4 SORLA_dimer = 2.43 x 10^5 fmol

    # --- TGN: partition of initial APP into the two pathways, APP
    #     dimerisation, and SORLA binding (Equations 1, 3, 8).
    keq_g1 <- fixed(1.19e-9) ; label("Equilibrium constant APP_init -> APP_G1, K_G1 (unitless)")  # Table S4 KG1 = 1.19 x 10^-9
    keq_g2 <- fixed(2.00e-7) ; label("Equilibrium constant APP_init -> APP_G2, K_G2 (unitless)")  # Table S4 KG2 = 2.00 x 10^-7
    keq_g3 <- fixed(4.45e11) ; label("Association constant of APP dimerisation, K_G3 (1/fmol)")  # Table S4 KG3 = 4.45 x 10^11 fmol-1
    keq_s1 <- fixed(3.16e-9) ; label("Association constant APP_G1-SORLA_G1, K_S1 (1/fmol)")  # Table S4 KS1 = 3.16 x 10^-9 fmol-1
    keq_s2 <- fixed(8.35e3) ; label("Association constant APP_G2-SORLA_G2, K_S2 (1/fmol)")  # Table S4 KS2 = 8.35 x 10^3 fmol-1

    # --- Transport TGN -> cell surface -> endosome (Equations 1, 2).
    keq_cs1 <- fixed(2.01e8) ; label("Equilibrium constant APP_G1 -> APP_CS1, K_CS1 (unitless)")  # Table S4 KCS1 = 2.01 x 10^8
    keq_cs2 <- fixed(2.38) ; label("Equilibrium constant APP_G2d -> APP_CS2d, K_CS2 (unitless)")  # Table S4 KCS2 = 2.38 x 10^0
    keq_e1 <- fixed(7.33e-2) ; label("Equilibrium constant APP_CS1 -> APP_E1, K_E1 (unitless)")  # Table S4 KE1 = 7.33 x 10^-2
    keq_e2 <- fixed(2.41) ; label("Equilibrium constant APP_CS2d -> APP_E2d, K_E2 (unitless)")  # Table S4 KE2 = 2.41 x 10^0

    # --- Alpha-secretase partition and dimerisation (Equations 1, 3).
    keq_c1 <- fixed(1.80) ; label("Equilibrium constant alpha_init -> alpha_1, K_C1 (unitless)")
    # ^^ Table S4 prints KC1 = 1.80 x 10^1. The value used is 1.80 x 10^0:
    #    at APP_Tot = 0 the free monomer-pathway alpha-secretase is
    #    K_C1 * alpha_init and depends only on K_C1, K_C2, K_C3 and alpha_Tot.
    #    Figure 5A shows it at about 5.2 fmol; 1.80 gives 5.3 fmol and
    #    1.80 x 10^1 gives 52 fmol. With 1.80 x 10^1 the dimer-pathway
    #    sAPPalpha rate cannot exceed about 3 fmol/h at any APP amount,
    #    against about 200 fmol/h in Figure 2A; with 1.80 the model
    #    reproduces Figures 2, 4 and 5. See the vignette Errata.
    keq_c2 <- fixed(1.64e3) ; label("Equilibrium constant alpha_init -> alpha_2, K_C2 (unitless)")  # Table S4 KC2 = 1.64 x 10^3
    keq_c3 <- fixed(1.52e-5) ; label("Association constant of alpha-secretase dimerisation, K_C3 (1/fmol)")  # Table S4 KC3 = 1.52 x 10^-5 fmol-1

    # --- Beta-secretase partition and dimerisation (Equations 2, 3).
    keq_b1 <- fixed(2.37e1) ; label("Equilibrium constant beta_init -> beta_1, K_B1 (unitless)")  # Table S4 KB1 = 2.37 x 10^1
    keq_b2 <- fixed(1.90e2) ; label("Equilibrium constant beta_init -> beta_2, K_B2 (unitless)")  # Table S4 KB2 = 1.90 x 10^2
    keq_b3 <- fixed(2.55e-2) ; label("Association constant of beta-secretase dimerisation, K_B3 (1/fmol)")  # Table S4 KB3 = 2.55 x 10^-2 fmol-1

    # --- Secretase cleavage: catalytic constants and Michaelis constants
    #     of the quasi-steady-state complexes (Equations 4, 16, 17).
    kcat_a1 <- fixed(7.29e-4) ; label("alpha-secretase cleavage of monomeric APP, k6 (1/h)")  # Table S4 k6 = 7.29 x 10^-4 h-1
    km_a1 <- fixed(1.37e-2) ; label("Michaelis constant alpha_1-APP_CS1, KM_alpha1 (fmol)")  # Table S4 KM_alpha1 = 1.37 x 10^-2 fmol
    kcat_a2 <- fixed(1.77e1) ; label("alpha-secretase-dimer cleavage of APP dimer, k61 (1/h)")  # Table S4 k61 = 1.77 x 10^1 h-1
    km_a2d <- fixed(5.91e3) ; label("Michaelis constant alpha_2d-APP_CS2d, KM_alpha2d (fmol)")  # Table S4 KM_alpha2d = 5.91 x 10^3 fmol
    kcat_b1 <- fixed(5.25e2) ; label("beta-secretase cleavage of monomeric APP, k4 (1/h)")  # Table S4 k4 = 5.25 x 10^2 h-1
    km_b1 <- fixed(2.23e2) ; label("Michaelis constant beta_1-APP_E1, KM_beta1 (fmol)")  # Table S4 KM_beta1 = 2.23 x 10^2 fmol
    kcat_b2 <- fixed(6.59e-1) ; label("beta-secretase-dimer cleavage of APP dimer, k41 (1/h)")  # Table S4 k41 = 6.59 x 10^-1 h-1
    km_b2d <- fixed(6.50e1) ; label("Michaelis constant beta_2d-APP_E2d, KM_beta2d (fmol)")  # Table S4 KM_beta2d = 6.50 x 10^1 fmol
  })
  model({
    # Additional file 1 section 1.3.5. Each quadratic of the form
    # A*x^2 + B*x - T = 0 (Equations 8, 9, 13, 15) is solved for its
    # positive root in the cancellation-free form 2*T / (B + sqrt(B^2 +
    # 4*A*T)), algebraically identical to the printed (-B + sqrt(...))/(2A).
    # The three equations the authors solved with MATLAB fzero (Equations 6
    # and 11, the latter split into its monomer and dimer halves by the
    # per-pathway conservation of properties III-IV) are solved by
    # bisection on the log of the unknown; each total is strictly
    # increasing in its free APP, so the root is unique.

    # SORLA at the dosed total, split between the pathways in the Table S4
    # proportion (Equation 4; the paper's 3%-100% levels scale both halves).
    sorla_g1_total <- sorla_total * sorla_mono / (sorla_mono + sorla_dim)
    sorla_g2_total <- sorla_total * sorla_dim / (sorla_mono + sorla_dim)

    if (app_total > 0) {
      # --- Without SORLA: solve Equation 6 for free initial APP, APP_init.
      lhi <- log(app_total)
      llo <- lhi - 80
      while (lhi - llo > 1e-12) {
        lmid <- 0.5 * (llo + lhi)
        x0 <- exp(lmid)
        g1 <- keq_g1 * x0
        g2 <- keq_g2 * x0
        g2d <- keq_g3 * g2^2
        cs1 <- keq_cs1 * g1
        cs2d <- keq_cs2 * g2d
        e1 <- keq_e1 * cs1
        e2d <- keq_e2 * cs2d
        aqa <- 2 * keq_c3 * keq_c2^2 * (1 + cs2d / km_a2d)
        aqb <- 1 + keq_c1 * (1 + cs1 / km_a1) + keq_c2
        ainit <- 2 * alpha_secretase_total / (aqb + sqrt(aqb^2 + 4 * aqa * alpha_secretase_total))
        bqa <- 2 * keq_b3 * keq_b2^2 * (1 + e2d / km_b2d)
        bqb <- 1 + keq_b1 * (1 + e1 / km_b1) + keq_b2
        binit <- 2 * beta_secretase_total / (bqb + sqrt(bqb^2 + 4 * bqa * beta_secretase_total))
        f_total <- x0 + g1 + cs1 + e1 + keq_c1 * ainit * cs1 / km_a1 +
          keq_b1 * binit * e1 / km_b1 + g2 +
          2 * (g2d + cs2d + e2d + keq_c3 * (keq_c2 * ainit)^2 * cs2d / km_a2d +
            keq_b3 * (keq_b2 * binit)^2 * e2d / km_b2d)
        if (f_total > app_total) {
          lhi <- lmid
        } else {
          llo <- lmid
        }
      }
      app_init <- exp(0.5 * (llo + lhi))

      # Partition without SORLA (Equations 1-5, 8, 9).
      g1 <- keq_g1 * app_init
      g2 <- keq_g2 * app_init
      g2d <- keq_g3 * g2^2
      cs1 <- keq_cs1 * g1
      cs2d <- keq_cs2 * g2d
      e1 <- keq_e1 * cs1
      e2d <- keq_e2 * cs2d
      aqa <- 2 * keq_c3 * keq_c2^2 * (1 + cs2d / km_a2d)
      aqb <- 1 + keq_c1 * (1 + cs1 / km_a1) + keq_c2
      alpha_init <- 2 * alpha_secretase_total / (aqb + sqrt(aqb^2 + 4 * aqa * alpha_secretase_total))
      bqa <- 2 * keq_b3 * keq_b2^2 * (1 + e2d / km_b2d)
      bqb <- 1 + keq_b1 * (1 + e1 / km_b1) + keq_b2
      beta_init <- 2 * beta_secretase_total / (bqb + sqrt(bqb^2 + 4 * bqa * beta_secretase_total))
      a1n <- keq_c1 * alpha_init
      a2dn <- keq_c3 * (keq_c2 * alpha_init)^2
      b1n <- keq_b1 * beta_init
      b2dn <- keq_b3 * (keq_b2 * beta_init)^2
      alpha_mono <- a1n * (1 + cs1 / km_a1)
      alpha_dim <- keq_c2 * alpha_init + 2 * a2dn * (1 + cs2d / km_a2d)
      beta_mono <- b1n * (1 + e1 / km_b1)
      beta_dim <- keq_b2 * beta_init + 2 * b2dn * (1 + e2d / km_b2d)
      app_mono <- g1 + cs1 + e1 + a1n * cs1 / km_a1 + b1n * e1 / km_b1
      app_dim <- g2 + 2 * (g2d + cs2d + e2d + a2dn * cs2d / km_a2d + b2dn * e2d / km_b2d)

      # --- With SORLA, monomer pathway: solve the monomer half of
      #     Equation 11 for free APP_G1 at conserved APP_monomer, using
      #     Equations 12 and 14 for alpha_1 and beta_1.
      lhi <- log(app_mono)
      llo <- lhi - 80
      while (lhi - llo > 1e-12) {
        lmid <- 0.5 * (llo + lhi)
        x1 <- exp(lmid)
        cs1 <- keq_cs1 * x1
        e1 <- keq_e1 * cs1
        a1 <- alpha_mono / (1 + cs1 / km_a1)
        b1 <- beta_mono / (1 + e1 / km_b1)
        f_total <- x1 + cs1 + e1 + a1 * cs1 / km_a1 + b1 * e1 / km_b1 +
          keq_s1 * x1 * sorla_g1_total / (1 + keq_s1 * x1)
        if (f_total > app_mono) {
          lhi <- lmid
        } else {
          llo <- lmid
        }
      }
      app_g1 <- exp(0.5 * (llo + lhi))

      # --- With SORLA, dimer pathway: solve the dimer half of Equation 11
      #     for free APP_G2 at conserved APP_dimer, using Equations 13 and
      #     15 for alpha_2 and beta_2.
      lhi <- log(app_dim)
      llo <- lhi - 80
      while (lhi - llo > 1e-12) {
        lmid <- 0.5 * (llo + lhi)
        x2 <- exp(lmid)
        g2d <- keq_g3 * x2^2
        cs2d <- keq_cs2 * g2d
        e2d <- keq_e2 * cs2d
        aqa <- 2 * keq_c3 * (1 + cs2d / km_a2d)
        a2 <- 2 * alpha_dim / (1 + sqrt(1 + 4 * aqa * alpha_dim))
        bqa <- 2 * keq_b3 * (1 + e2d / km_b2d)
        b2 <- 2 * beta_dim / (1 + sqrt(1 + 4 * bqa * beta_dim))
        f_total <- x2 + 2 * (g2d + cs2d + e2d + keq_c3 * a2^2 * cs2d / km_a2d +
          keq_b3 * b2^2 * e2d / km_b2d) +
          keq_s2 * x2 * sorla_g2_total / (1 + keq_s2 * x2)
        if (f_total > app_dim) {
          lhi <- lmid
        } else {
          llo <- lmid
        }
      }
      app_g2 <- exp(0.5 * (llo + lhi))

      # --- Species at the solution (Equations 1-4, 8, 10, 12-15).
      app_cs1 <- keq_cs1 * app_g1
      app_e1 <- keq_e1 * app_cs1
      alpha_1 <- alpha_mono / (1 + app_cs1 / km_a1)
      beta_1 <- beta_mono / (1 + app_e1 / km_b1)
      app_g2d <- keq_g3 * app_g2^2
      app_cs2d <- keq_cs2 * app_g2d
      app_e2d <- keq_e2 * app_cs2d
      aqa <- 2 * keq_c3 * (1 + app_cs2d / km_a2d)
      alpha_2 <- 2 * alpha_dim / (1 + sqrt(1 + 4 * aqa * alpha_dim))
      bqa <- 2 * keq_b3 * (1 + app_e2d / km_b2d)
      beta_2 <- 2 * beta_dim / (1 + sqrt(1 + 4 * bqa * beta_dim))
      alpha_2d <- keq_c3 * alpha_2^2
      beta_2d <- keq_b3 * beta_2^2
      c_app_alpha1 <- alpha_1 * app_cs1 / km_a1
      c_app_beta1 <- beta_1 * app_e1 / km_b1
      c_app_alpha2d <- alpha_2d * app_cs2d / km_a2d
      c_app_beta2d <- beta_2d * app_e2d / km_b2d
      c_app_sorla1 <- keq_s1 * app_g1 * sorla_g1_total / (1 + keq_s1 * app_g1)
      c_app_sorla2 <- keq_s2 * app_g2 * sorla_g2_total / (1 + keq_s2 * app_g2)
    } else {
      app_init <- 0
      app_g1 <- 0
      app_g2 <- 0
      app_mono <- 0
      app_dim <- 0
      c_app_alpha1 <- 0
      c_app_beta1 <- 0
      c_app_alpha2d <- 0
      c_app_beta2d <- 0
      c_app_sorla1 <- 0
      c_app_sorla2 <- 0
    }

    # --- Production rates (Equations 16-18), fmol/h.
    rate_sappa1 <- kcat_a1 * c_app_alpha1
    rate_sappa2 <- 2 * kcat_a2 * c_app_alpha2d
    rate_sappb1 <- kcat_b1 * c_app_beta1
    rate_sappb2 <- 2 * kcat_b2 * c_app_beta2d
    rate_sappa <- rate_sappa1 + rate_sappa2
    rate_sappb <- rate_sappb1 + rate_sappb2

    # --- Conserved totals and accumulated products (Additional file 1
    #     section 1.2, 'products').
    d/dt(app_total) <- 0
    d/dt(sorla_total) <- 0
    d/dt(sappa1) <- rate_sappa1
    d/dt(sappa2) <- rate_sappa2
    d/dt(sappb1) <- rate_sappb1
    d/dt(sappb2) <- rate_sappb2
    sappa <- sappa1 + sappa2
    sappb <- sappb1 + sappb2
  })
}
