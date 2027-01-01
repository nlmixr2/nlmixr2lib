FelixGarza_2017_psoriasis_bluelight_qsp <- function() {
  description <- paste(
    "QSP. BLISS (Blue Light Irradiation of pSoriatic Skin) model of",
    "epidermal keratinocyte dynamics in mild plaque psoriasis treated with",
    "453 nm blue light (Felix Garza et al. 2017). Healthy and psoriatic",
    "(diseased) keratinocytes coexist and move through six differentiation",
    "stages (stem, transit-amplifying, growth-arrested, spinous, granular,",
    "corneocyte) by self-proliferation, symmetric and asymmetric division,",
    "differentiation, apoptosis and desquamation. Healthy stem cell",
    "proliferation is negatively regulated by the total transit-amplifying",
    "population, both stem cell pools share a logistic growth capacity, and",
    "psoriatic stem cells are removed by a saturable immune response, which",
    "makes the system bistable (healthy vs diseased skin). Blue light lowers",
    "the self-proliferation rate of all stem and transit-amplifying cells by",
    "a fluence-dependent exponential factor on the epidermis-absorbed",
    "fluence, and at fluences of 500 J/cm^2 and above also adds a",
    "cytotoxic apoptosis rate. The local psoriasis severity index (LPSI)",
    "scales with the relative change in total keratinocyte density. The",
    "light fluence of the session in force enters as the time-varying",
    "covariate DOSE_BLUELIGHT_JCM2. Deterministic: no IIV and no residual",
    "error. Structure and constants follow the authors' deposited MATLAB",
    "code where it differs from the printed equations; see the vignette.",
    sep = " "
  )
  reference <- paste(
    "Felix Garza ZC, Liebmann J, Born M, Hilbers PAJ, van Riel NAW (2017).",
    "A Dynamic Model for Prediction of Psoriasis Management by Blue Light",
    "Irradiation. Front Physiol 8:28. doi:10.3389/fphys.2017.00028.",
    "PMCID: PMC5266737.",
    "Model code: authors' MATLAB implementation deposited at",
    "https://github.com/ZFelixGarza/BLISS (cellDensity_Psoriasis_BL_piecewise.m",
    "and the generateBLTreatedPsorSkin*.m drivers) and BioModels",
    "MODEL1701090001 (BIOMD0000000695).",
    "Keratinocyte kinetic structure and most healthy/psoriatic rate constants",
    "originate with Zhang H, Hou W, Henrot L, Schnebert S, Dumas M, Heusele C,",
    "Yang J (2015) Modelling epidermis homoeostasis and psoriasis",
    "pathogenesis. J R Soc Interface 12:20141071; every value used here is",
    "restated in Felix Garza 2017 Table 1 and in the deposited code.",
    sep = " "
  )
  vignette <- "FelixGarza_2017_psoriasis_bluelight_qsp"

  # Every state is a keratinocyte population of one differentiation stage in
  # one phenotype (_h healthy, _d psoriatic/diseased); none maps onto a
  # canonical PK compartment role. Psoriatic granular cells are absent:
  # Felix Garza 2017 Eq. 11 sets dPgc_d/dt = 0 with Pgc_d(0) = 0 (Table 3),
  # so that identically-zero state is not carried.
  paper_specific_compartments <- c(
    "stem_h",
    "transamp_h",
    "grarrest_h",
    "spinous_h",
    "granular_h",
    "corneo_h",
    "stem_d",
    "transamp_d",
    "grarrest_d",
    "spinous_d",
    "corneo_d"
  )

  paper_specific_parameters <- c(
    "psc_max",
    "kprol_sc_hom",
    "kdivs_sc_hom",
    "kdiva_sc_hom",
    "kprol_ta",
    "kdivs_ta",
    "kdiva_ta",
    "kdiff_ga",
    "kdiff_sp",
    "kdiff_gc",
    "kback_ta",
    "kback_ga",
    "f_apoptotic_epidermis_healthy",
    "kdesq",
    "sf_psoriasis_sc",
    "sf_psoriasis_ta",
    "sf_psoriasis_transit",
    "sf_psoriasis_desquamation",
    "sf_psoriasis_popmax_sc",
    "f_apoptotic_epidermis_psoriatic",
    "kmax_immune",
    "khalf_immune",
    "a_prol",
    "b_prol",
    "fabs_epidermis",
    "kapop_bluelight_500",
    "kapop_bluelight_750"
  )

  units <- list(
    time = "day",
    dosing = "none (blue light enters as the DOSE_BLUELIGHT_JCM2 covariate, in J/cm^2; no dosing events)",
    concentration = "cell/mm^2 (keratinocyte density per unit skin area)"
  )

  covariateData <- list(
    DOSE_BLUELIGHT_JCM2 = list(
      description = paste(
        "Nominal blue light fluence (dose) of the irradiation session in",
        "force, in J/cm^2; 0 when no treatment is given. Time-varying."
      ),
      units = "J/cm^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The deposited code applies the session fluence as a constant input",
        "over whole treatment periods (the full day for daily sessions; a",
        "2-day-on / 0.5-day-off half-day pattern for the 'three sessions per",
        "week' phase), not only during the 30-min irradiation. Multiplied by",
        "the epidermal absorbance fabs_epidermis inside the model before",
        "entering the proliferation factor; the apoptosis thresholds (500",
        "and 750 J/cm^2) act on the nominal value. Paper Table 2 base",
        "regimen: 90 J/cm^2."
      ),
      source_name = "F (Eq. 14); fluence / doseBL / fluenceBL in the deposited code"
    )
  )

  compartmentData <- list(
    stem_h = list(analyte = "healthy epidermal stem cells", units = "cell/mm^2", specimen = "tissue", verified = TRUE),
    transamp_h = list(
      analyte = "healthy transit-amplifying keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    grarrest_h = list(
      analyte = "healthy growth-arrested keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    spinous_h = list(
      analyte = "healthy spinous keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    granular_h = list(
      analyte = "healthy granular keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    corneo_h = list(analyte = "healthy corneocytes", units = "cell/mm^2", specimen = "tissue", verified = TRUE),
    stem_d = list(
      analyte = "psoriatic epidermal stem cells",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    transamp_d = list(
      analyte = "psoriatic transit-amplifying keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    grarrest_d = list(
      analyte = "psoriatic growth-arrested keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    spinous_d = list(
      analyte = "psoriatic spinous keratinocytes",
      units = "cell/mm^2",
      specimen = "tissue",
      verified = TRUE
    ),
    corneo_d = list(analyte = "psoriatic corneocytes", units = "cell/mm^2", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2L,
    disease_state = paste(
      "Mild plaque psoriasis (psoriasis vulgaris, PASI 0-10), low-perfused",
      "Fitzpatrick skin types 1-3; a 1 mm^2 lesional epidermis whose initial",
      "keratinocyte density (217,556 cells/mm^2) is about twice that of",
      "healthy skin."
    ),
    dose_range = paste(
      "Blue light (453 nm), 90 J/cm^2 per session for 30 min (Table 2);",
      "daily for 4 weeks then three times per week for 8 weeks (Pfaff 2015",
      "regimen). Fluences 0-750 J/cm^2 explored by simulation (Figure 7)."
    ),
    notes = paste(
      "Mechanistic model; no individual data were fitted. Rate constants are",
      "from the epidermal-kinetics literature (mostly via Zhang 2015). The",
      "two blue-light proliferation coefficients were estimated from the in",
      "vitro keratinocyte data of Liebmann et al. (2010) (33, 66 and 100",
      "J/cm^2). Clinical verification against the local psoriasis severity",
      "index of the Pfaff et al. (2015) pulsed-light study (initial LPSI 5.52",
      "low-intensity and 5.17 high-intensity arm)."
    )
  )

  ini({
    # ===================================================================
    # Felix Garza 2017 Table 1. Time in days, densities in cells per mm^2
    # of skin. Values sourced from the literature (Zhang 2015 and the
    # references Table 1 cites) or computed from an optical model are
    # fixed(); only the two blue-light proliferation coefficients were
    # estimated (from the Liebmann 2010 in vitro data). Every value below
    # also appears verbatim in the deposited MATLAB code
    # cellDensity_Psoriasis_BL_piecewise.m.
    # ===================================================================

    # --- Healthy keratinocytes
    psc_max <- fixed(4500); label("Growth capacity of stem cells (cell/mm^2)") # Table 1 Pscmax = 4.5 x 10^3 mm^-2 (Zhang 2015); code Pscmax = 4500
    kprol_sc_hom <- fixed(3.30e-3); label("Minimal (homeostatic) healthy stem cell self-proliferation rate constant (1/day)") # Table 1 gamma1hom = 3.30 x 10^-3 d^-1; code gamma1h
    kdivs_sc_hom <- fixed(1.64e-3); label("Minimal (homeostatic) healthy stem cell symmetric division rate constant (1/day)") # Table 1 k1shom = 1.64 x 10^-3 d^-1; code k1sh
    kdiva_sc_hom <- fixed(1.31e-2); label("Minimal (homeostatic) healthy stem cell asymmetric division rate constant (1/day)") # Table 1 k1ahom = 1.31 x 10^-2 d^-1; code k1ah
    kprol_ta <- fixed(1.40e-2); label("Healthy transit-amplifying cell self-proliferation rate constant (1/day)") # Table 1 gamma2h = 1.40 x 10^-2 d^-1; code gamma2
    kdivs_ta <- fixed(1.73e-2); label("Healthy transit-amplifying cell symmetric division rate constant (1/day)") # Table 1 k2sh = 1.73 x 10^-2 d^-1; code k2s
    kdiva_ta <- fixed(1.38e-1); label("Healthy transit-amplifying cell asymmetric division rate constant (1/day)") # Table 1 k2ah = 1.38 x 10^-1 d^-1; code k2a
    kdiff_ga <- fixed(2.16e-1); label("Healthy growth-arrested to spinous differentiation rate constant (1/day)") # Table 1 k3h = 2.16 x 10^-1 d^-1; code k3
    kdiff_sp <- fixed(5.56e-2); label("Healthy spinous to granular differentiation rate constant (1/day)") # Table 1 k4h = 5.56 x 10^-2 d^-1; code k4
    kdiff_gc <- fixed(1.11e-1); label("Healthy granular to corneocyte differentiation rate constant (1/day)") # Table 1 k5h = 1.11 x 10^-1 d^-1; code k5
    kback_ta <- fixed(1.00e-6); label("Back-conversion rate constant, transit-amplifying to stem cells (1/day)") # Table 1 k-1h = 1.00 x 10^-6 d^-1; code km1 (also used for psoriatic cells, kmps1 = km1)
    kback_ga <- fixed(1.00e-6); label("Back-conversion rate constant, growth-arrested to transit-amplifying cells (1/day)") # Table 1 k-2h = 1.00 x 10^-6 d^-1; code km2 (also used for psoriatic cells, kmps2 = km2)
    emax_kprol_sc <- fixed(100); label("Maximum fold increase of stem cell proliferation rate (unitless)") # Table 1 omega = 100; code omega
    hill_sc <- fixed(3); label("Steepness of stem cell proliferation regulation by transit-amplifying cells (unitless)") # Table 1 n = 3; code n
    f_apoptotic_epidermis_healthy <- fixed(0.0012); label("Epidermal apoptosis index, healthy skin (fraction)") # Table 1 AIh = 0.12%; code AIh = 0.0012
    kdesq <- fixed(7.14e-2); label("Healthy corneocyte desquamation rate constant (1/day)") # Table 1 alphah = 7.14 x 10^-2 d^-1; code alpha

    # --- Psoriatic (diseased) keratinocytes: fold changes on the healthy
    #     rates. Table 1 prints a separate column of 'calculated' psoriatic
    #     rates whose values do not equal the stated products (e.g. gamma1d
    #     1.16e-2 vs rho_sc x gamma1hom = 1.32e-2); the deposited code (and
    #     the deposited SBML) computes them from these fold changes, which
    #     is what is done in model(). See the vignette.
    sf_psoriasis_sc <- fixed(4); label("Fold change of stem cell proliferation in psoriasis (unitless)") # Table 1 rho_sc = 4; code rhoSC
    sf_psoriasis_ta <- fixed(4); label("Fold change of transit-amplifying cell proliferation in psoriasis (unitless)") # Table 1 rho_ta = 4; code rhoTA
    sf_psoriasis_transit <- fixed(5); label("Fold change of psoriatic cell transit (differentiation) rate (unitless)") # Table 1 rho_tr = 5; code rhoTr
    sf_psoriasis_desquamation <- fixed(4); label("Fold change of psoriatic corneocyte desquamation (unitless)") # Table 1 rho_de = 4; code rhoDe
    sf_psoriasis_popmax_sc <- fixed(3.5); label("Fold change of stem cell growth capacity in psoriasis (unitless)") # Table 1 lambda = 3.5; code lambda
    f_apoptotic_epidermis_psoriatic <- fixed(0.00035); label("Epidermal apoptosis index, psoriatic skin (fraction)") # Table 1 AId = 0.035%; code AId = 0.00035
    kmax_immune <- fixed(6); label("Maximum immune removal rate of psoriatic stem cells (cell/mm^2/day)") # Table 1 Kp = 6; code Kp (mm^-2 d^-1)
    khalf_immune <- fixed(380); label("Psoriatic stem cell density for half-maximal immune activation, before activation switch (cell/mm^2)") # Table 1 Ka = 380; code Ka = 380, overwritten by sqrt(3) x Psch / 10 once Psc_d >= 0.1 x Psc_h (see model())

    # --- Blue light effect
    a_prol <- 1; label("Blue light proliferation-factor coefficient a_gamma (unitless)") # Table 1 a_gamma = 1, estimated from Liebmann 2010; code aProl = 1
    b_prol <- -0.003404; label("Blue light proliferation-factor exponent coefficient b_gamma (cm^2/J)") # Table 1 b_gamma = -3.40 x 10^-3 (rounded), estimated from Liebmann 2010; unrounded value from code bProl = -0.003404 and deposited SBML
    fabs_epidermis <- fixed(0.579); label("Epidermal blue light energy absorbance, low-perfused skin types 1-3 (fraction)") # Table 1 xi_abs = 57.9% (unpublished optical model); code st(2) = 0.579
    kapop_bluelight_500 <- fixed(0.039); label("Blue light apoptosis rate increment at fluences 500 to <750 J/cm^2 (1/day)") # Table 1 thetaBLbeta 500-750 = 3.9 x 10^-2 (Awakowicz 2009); code apopFBL = 0.039
    kapop_bluelight_750 <- fixed(0.05); label("Blue light apoptosis rate increment at fluences >= 750 J/cm^2 (1/day)") # Table 1 thetaBLbeta >750 = 5 x 10^-2 (Awakowicz 2009); code apopFBL = 0.05

    # --- Initial keratinocyte densities of the psoriatic epidermis
    #     (Table 3; identical to x0 in the deposited driver scripts).
    bl_stem_h <- fixed(362); label("Initial healthy stem cell density (cell/mm^2)") # Table 3 Healthy stem cells = 362
    bl_transamp_h <- fixed(77); label("Initial healthy transit-amplifying cell density (cell/mm^2)") # Table 3 Healthy transit amplifying cells = 77
    bl_grarrest_h <- fixed(61); label("Initial healthy growth-arrested cell density (cell/mm^2)") # Table 3 Healthy growth arrested cells = 61
    bl_spinous_h <- fixed(238); label("Initial healthy spinous cell density (cell/mm^2)") # Table 3 Healthy spinous cells = 238
    bl_granular_h <- fixed(119); label("Initial healthy granular cell density (cell/mm^2)") # Table 3 Healthy granular cells = 119
    bl_corneo_h <- fixed(185); label("Initial healthy corneocyte density (cell/mm^2)") # Table 3 Healthy corneocytes = 185
    bl_stem_d <- fixed(6459); label("Initial psoriatic stem cell density (cell/mm^2)") # Table 3 Psoriatic stem cells = 6459
    bl_transamp_d <- fixed(32098); label("Initial psoriatic transit-amplifying cell density (cell/mm^2)") # Table 3 Psoriatic transit amplifying cells = 32,098
    bl_grarrest_d <- fixed(20536); label("Initial psoriatic growth-arrested cell density (cell/mm^2)") # Table 3 Psoriatic growth arrested cells = 20,536
    bl_spinous_d <- fixed(79788); label("Initial psoriatic spinous cell density (cell/mm^2)") # Table 3 Psoriatic spinous cells = 79,788
    bl_corneo_d <- fixed(77633); label("Initial psoriatic corneocyte density (cell/mm^2)") # Table 3 Psoriatic corneocytes = 77,633

    # --- Initial local psoriasis severity index. The paper uses 5.52 (low
    #     peak intensity arm) and 5.17 (high peak intensity arm) from Pfaff
    #     2015 for Figure 3B and 5.17 for Figure 7A; the deposited driver
    #     uses 5.34 for Figure 6A, kept here as the default.
    bl_lpsi <- fixed(5.34); label("Local psoriasis severity index at the start of the simulation, score 0-12 (unitless)") # Fig 6A driver LPSI0 = 5.34 (deposited FelixGarza2017-BlueLightTreatmentofPsoriasis_main.m); Results: 5.52 LI / 5.17 HI
  })

  model({
    # ===================================================================
    # 1. Blue light inputs. The proliferation factor acts on the
    #    epidermis-ABSORBED fluence (code: fluence = fluenceBL * st(2)),
    #    Eq. 14. The apoptosis increment depends on the nominal fluence,
    #    0 below 500 J/cm^2 (text after Eq. 15 and the driver scripts). It
    #    is applied here only while a session fluence is in force.
    # ===================================================================
    fluence_abs <- fabs_epidermis * DOSE_BLUELIGHT_JCM2
    theta_prol <- a_prol * exp(b_prol * fluence_abs) # Eq. 14
    theta_apop <- 0
    if (DOSE_BLUELIGHT_JCM2 >= 500) {
      theta_apop <- kapop_bluelight_500
    }
    if (DOSE_BLUELIGHT_JCM2 >= 750) {
      theta_apop <- kapop_bluelight_750
    }

    # ===================================================================
    # 2. Healthy apoptosis rates, Eq. 16 without the light term (the light
    #    term theta_apop is added separately in every ODE, as in the code).
    #    beta1 uses the homeostatic symmetric division rate.
    # ===================================================================
    beta_sc_h <- f_apoptotic_epidermis_healthy * kdivs_sc_hom / (1 - f_apoptotic_epidermis_healthy)
    beta_ta_h <- f_apoptotic_epidermis_healthy * kdivs_ta / (1 - f_apoptotic_epidermis_healthy)
    beta_ga_h <- f_apoptotic_epidermis_healthy * kdiff_ga / (1 - f_apoptotic_epidermis_healthy)
    beta_sp_h <- f_apoptotic_epidermis_healthy * kdiff_sp / (1 - f_apoptotic_epidermis_healthy)
    beta_gc_h <- f_apoptotic_epidermis_healthy * kdiff_gc / (1 - f_apoptotic_epidermis_healthy)

    # ===================================================================
    # 3. Homeostatic healthy stem and transit-amplifying densities (the
    #    healthy-only steady state; code Psch, Ptah). Ptah is P_ta,hom of
    #    Eq. 13; Psch sets the activated immune half-saturation.
    # ===================================================================
    den_ta <- kback_ta + kdivs_ta + beta_ta_h - kprol_ta -
      kback_ga * (kdiva_ta + 2 * kdivs_ta) / (kback_ga + kdiff_ga + beta_ga_h)
    psc_hom <- psc_max * (1 - (1 / kprol_sc_hom) * (kdivs_sc_hom + beta_sc_h -
      kback_ta * (kdiva_sc_hom + 2 * kdivs_sc_hom) / den_ta))
    pta_hom <- (kdiva_sc_hom + 2 * kdivs_sc_hom) / den_ta * psc_hom

    # ===================================================================
    # 4. Psoriatic rates: fold changes on the healthy rates (code). The
    #    psoriatic stem cell rates are NOT regulated by the transit-
    #    amplifying population. The psoriatic transit-amplifying
    #    self-proliferation rate carries the light factor theta_prol here
    #    AND again in its ODE (code: gamma2ps = rhoTA*gamma2*thetaBLprol,
    #    then gamma2ps*thetaBLprol in f(8)); kept as deposited.
    # ===================================================================
    kprol_sc_d <- sf_psoriasis_sc * kprol_sc_hom
    kdivs_sc_d <- sf_psoriasis_sc * kdivs_sc_hom
    kdiva_sc_d <- sf_psoriasis_sc * kdiva_sc_hom
    kprol_ta_d <- sf_psoriasis_ta * kprol_ta * theta_prol
    kdivs_ta_d <- sf_psoriasis_ta * kdivs_ta
    kdiva_ta_d <- sf_psoriasis_ta * kdiva_ta
    kdiff_ga_d <- sf_psoriasis_transit * kdiff_ga
    kdiff_sp_d <- sf_psoriasis_transit * kdiff_sp
    kdesq_d <- sf_psoriasis_desquamation * kdesq
    beta_sc_d <- f_apoptotic_epidermis_psoriatic * kdivs_sc_d / (1 - f_apoptotic_epidermis_psoriatic) # Eq. 17
    beta_ta_d <- f_apoptotic_epidermis_psoriatic * kdivs_ta_d / (1 - f_apoptotic_epidermis_psoriatic)
    beta_ga_d <- f_apoptotic_epidermis_psoriatic * kdiff_ga_d / (1 - f_apoptotic_epidermis_psoriatic)
    beta_sp_d <- f_apoptotic_epidermis_psoriatic * kdiff_sp_d / (1 - f_apoptotic_epidermis_psoriatic)

    # ===================================================================
    # 5. Healthy stem cell regulation by the TOTAL transit-amplifying
    #    population (Eq. 13).
    # ===================================================================
    reg_sc <- emax_kprol_sc / (1 + (emax_kprol_sc - 1) * ((transamp_h + transamp_d) / pta_hom)^hill_sc)
    kprol_sc_h <- reg_sc * kprol_sc_hom
    kdivs_sc_h <- reg_sc * kdivs_sc_hom
    kdiva_sc_h <- reg_sc * kdiva_sc_hom

    # Immune activation (code): once psoriatic stem cells reach 10% of the
    # healthy stem cells, Ka switches from 380 to sqrt(3) * Psch / 10
    # (= 392.8 cells/mm^2). Table 1 prints only 380.
    khalf_imm <- khalf_immune
    if (stem_d >= 0.1 * stem_h) {
      khalf_imm <- sqrt(3) * psc_hom / 10
    }

    # ===================================================================
    # 6. ODEs (code f(1)-f(12); paper Eqs. 1-12). Logistic terms follow
    #    the code: the healthy stem cells see Psc_h + Psc_d / lambda
    #    against Pscmax, the psoriatic stem cells see Psc_h + Psc_d against
    #    lambda * Pscmax. Psoriatic granular cells are absent (Eq. 11 = 0),
    #    so psoriatic spinous cells feed the psoriatic corneocytes directly
    #    (code f(12)).
    # ===================================================================
    d/dt(stem_h) <- (kprol_sc_h * theta_prol * (1 - (stem_h + stem_d / sf_psoriasis_popmax_sc) / psc_max) -
      kdivs_sc_h - beta_sc_h - theta_apop) * stem_h + kback_ta * transamp_h
    d/dt(transamp_h) <- (2 * kdivs_sc_h + kdiva_sc_h) * stem_h +
      (kprol_ta * theta_prol - kdivs_ta - beta_ta_h - kback_ta - theta_apop) * transamp_h +
      kback_ga * grarrest_h
    d/dt(grarrest_h) <- (2 * kdivs_ta + kdiva_ta) * transamp_h -
      (kdiff_ga + beta_ga_h + kback_ga + theta_apop) * grarrest_h
    d/dt(spinous_h) <- kdiff_ga * grarrest_h - (kdiff_sp + beta_sp_h + theta_apop) * spinous_h
    d/dt(granular_h) <- kdiff_sp * spinous_h - (kdiff_gc + beta_gc_h + theta_apop) * granular_h
    d/dt(corneo_h) <- kdiff_gc * granular_h - (kdesq + theta_apop) * corneo_h

    d/dt(stem_d) <- (kprol_sc_d * theta_prol * (1 - (stem_h + stem_d) / (sf_psoriasis_popmax_sc * psc_max)) -
      kdivs_sc_d - beta_sc_d - theta_apop) * stem_d -
      kmax_immune * stem_d^2 / (khalf_imm^2 + stem_d^2) + kback_ta * transamp_d
    d/dt(transamp_d) <- (2 * kdivs_sc_d + kdiva_sc_d) * stem_d +
      (kprol_ta_d * theta_prol - kdivs_ta_d - beta_ta_d - kback_ta - theta_apop) * transamp_d +
      kback_ga * grarrest_d
    d/dt(grarrest_d) <- (2 * kdivs_ta_d + kdiva_ta_d) * transamp_d -
      (kdiff_ga_d + beta_ga_d + kback_ga + theta_apop) * grarrest_d
    d/dt(spinous_d) <- kdiff_ga_d * grarrest_d - (kdiff_sp_d + beta_sp_d + theta_apop) * spinous_d
    d/dt(corneo_d) <- kdiff_sp_d * spinous_d - (kdesq_d + theta_apop) * corneo_d

    stem_h(0) <- bl_stem_h
    transamp_h(0) <- bl_transamp_h
    grarrest_h(0) <- bl_grarrest_h
    spinous_h(0) <- bl_spinous_h
    granular_h(0) <- bl_granular_h
    corneo_h(0) <- bl_corneo_h
    stem_d(0) <- bl_stem_d
    transamp_d(0) <- bl_transamp_d
    grarrest_d(0) <- bl_grarrest_d
    spinous_d(0) <- bl_spinous_d
    corneo_d(0) <- bl_corneo_d

    # ===================================================================
    # 7. Outputs. Total keratinocyte density and LPSI. Eq. 18 as printed
    #    (LPSI0 - LPSI0 * dP/P0) would RAISE the score as cells fall; the
    #    deposited driver computes LPSI0 + LPSI0 * (Ptot - Ptot0) / Ptot0,
    #    i.e. LPSI proportional to total density, which is used here.
    # ===================================================================
    p_total <- stem_h + transamp_h + grarrest_h + spinous_h + granular_h + corneo_h +
      stem_d + transamp_d + grarrest_d + spinous_d + corneo_d
    p0_total <- bl_stem_h + bl_transamp_h + bl_grarrest_h + bl_spinous_h + bl_granular_h +
      bl_corneo_h + bl_stem_d + bl_transamp_d + bl_grarrest_d + bl_spinous_d + bl_corneo_d
    lpsi <- bl_lpsi * p_total / p0_total
  })
}
