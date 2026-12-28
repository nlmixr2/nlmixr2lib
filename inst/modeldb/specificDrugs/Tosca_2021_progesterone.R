Tosca_2021_progesterone <- function() {
  description <- paste(
    "Population in vitro-in vivo correlation (IVIVC) model for progesterone",
    "released from a silicone matrix vaginal ring (ITFE-2068) in healthy",
    "premenopausal women with endogenous progesterone suppressed by a GnRH",
    "agonist (Tosca 2021). The in vitro cumulative release of each ring batch",
    "is an immediate burst P0 plus two first-order phases (amounts A and",
    "B = DOSE - P0 - A, in vitro rates alpha and beta), fitted per charged",
    "dose (125, 375, 750 and 1500 mg; batches A-D) and held fixed. In vivo,",
    "both release rates are divided by 1 + gamma, where the in vitro-in vivo",
    "inhibitory factor gamma is a fixed quadratic in the charged dose with",
    "log-normal between-subject variability. The burst is absorbed from one",
    "vaginal-fluid depot and the bi-exponential release from a second, into",
    "a two-compartment disposition with linear elimination (apparent volume",
    "V/F). Two endpoints: serum progesterone concentration (baseline",
    "corrected) and the cumulative amount released from the ring, each with",
    "additive residual error. The release is computed from the most recent",
    "ring insertion; ring removal is not modelled."
  )
  reference <- paste(
    "Tosca EM, Rocchetti M, Perez E, Nieto C, Bettica P, Moscoso del Prado J,",
    "Magni P, De Nicolao G. In Vitro-In Vivo Correlation (IVIVC) Population",
    "Modeling for the In Silico Bioequivalence of a Long-Acting Release",
    "Formulation of Progesterone. Pharmaceutics. 2021;13(2):255.",
    "doi:10.3390/pharmaceutics13020255. In vitro release parameters from",
    "Table 5; gamma polynomial from Section 3.1.2; population estimates from",
    "Table 7 (final model on all four dose levels)."
  )
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # The ring insertion is one dose record into depot2 with amt = the charged
  # dose. f(depot2) passes only the immediate burst P0 into depot2; the rest
  # of the charge is delivered to depot by the in vivo release function,
  # which is computed from the time since that dose.
  dosing <- "depot2"

  paper_specific_etas <- c("etaivivc_inhib")

  # Release-phase amounts of the Eq. 1 in vitro profile, one set per charged
  # dose, and the coefficients of the Eq. 7 dose polynomial.
  paper_specific_parameters <- c(
    "lamt_burst_125",
    "lamt_fast_125",
    "lamt_burst_375",
    "lamt_fast_375",
    "lamt_burst_750",
    "lamt_fast_750",
    "lamt_burst_1500",
    "lamt_fast_1500",
    "ivivc_inhib_c0",
    "ivivc_inhib_c1",
    "ivivc_inhib_c2"
  )

  compartmentData <- list(
    depot2 = list(analyte = "progesterone", units = "mg", specimen = "administration site", verified = TRUE),
    depot = list(analyte = "progesterone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "progesterone", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "progesterone", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    DOSE_PROGESTERONE_MG = list(
      description = "Amount of progesterone charged in the vaginal ring, in mg.",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the in vitro-in vivo inhibitory factor gamma = c0 + c1 * DOSE",
        "+ c2 * DOSE^2 (Eq. 7-8), the slow-phase amount B = DOSE - P0 - A",
        "(Eq. 1), and f(depot2) = P0 / DOSE. It also selects the fixed in",
        "vitro release set of Table 5: 125 mg = batch A, 375 mg = batch B,",
        "750 mg = batch C, 1500 mg = batch D. Any other value returns NA for",
        "the release parameters (no in vitro profile was published for it);",
        "a new batch is simulated by overriding the 375 mg (or another) set",
        "in ini(). The ring dose record must carry amt equal to this value.",
        "Constant within a subject."
      ),
      source_name = "DOSE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 46L,
    n_studies = 2L,
    studies = paste(
      "ITFE-2068-C1 (n = 30; 375, 750 and 1500 mg rings, 10 each) and",
      "ITFE-2068-C1b (n = 16; 125 and 375 mg rings, 8 each): phase I-II",
      "single-centre, randomised, active-controlled, parallel-group",
      "dose-response trials (Table 2)."
    ),
    sex_female_pct = 100,
    disease_state = paste(
      "Healthy premenopausal women; endogenous progesterone and estradiol",
      "suppressed with leuprorelin acetate depot 3.75 mg and endometrial",
      "proliferation induced with estradiol patches (75 ug/day) before ring",
      "insertion."
    ),
    dose_range = paste(
      "Single progesterone vaginal ring charged with 125, 375, 750 or",
      "1500 mg, worn for 18 +/- 1 days (serum sampled to 408 h)."
    ),
    regions = "Spain",
    notes = paste(
      "Age and body weight are not reported. Serum progesterone was baseline",
      "corrected (median pre-insertion 0.387 ng/mL) before modelling. The",
      "in vitro release parameters come from 6-12 rings per batch (Table 1)",
      "released into isopropanol/water 60/40 at 37 C."
    )
  )

  ini({
    # In vitro release, Eq. 1: Pvitro(t) = P0 + A(1 - exp(-alpha t)) + B(1 - exp(-beta t)),
    # B = DOSE - P0 - A. One fixed set per charged dose (batch); Section 2.2.3
    # holds them fixed in the population fit.
    lamt_burst_125 <- fixed(log(6.62)); label("125 mg ring (batch A): immediate in vitro burst release P0 (mg)") # Table 5, 125 mg: P0 = 6.62 [5]
    lamt_fast_125 <- fixed(log(26.1)); label("125 mg ring (batch A): amount in the fast in vitro release phase A (mg)") # Table 5, 125 mg: A = 26.1 [3]
    lkrel_fast_125 <- fixed(log(0.0843)); label("125 mg ring (batch A): fast in vitro release rate constant alpha (1/h)") # Table 5, 125 mg: alpha = 0.0843 [4]
    lkrel_slow_125 <- fixed(log(0.013)); label("125 mg ring (batch A): slow in vitro release rate constant beta (1/h)") # Table 5, 125 mg: beta = 0.013 [1]

    lamt_burst_375 <- fixed(log(9.45)); label("375 mg ring (batch B): immediate in vitro burst release P0 (mg)") # Section 3.1.1: P0 = 9.45 mg estimated for 375 mg (Table 5 prints 9.5; B = 375 - 9.45 - 59.1 = 306.45)
    lamt_fast_375 <- fixed(log(59.1)); label("375 mg ring (batch B): amount in the fast in vitro release phase A (mg)") # Table 5, 375 mg: A = 59.1 [1]
    lkrel_fast_375 <- fixed(log(0.0846)); label("375 mg ring (batch B): fast in vitro release rate constant alpha (1/h)") # Table 5, 375 mg: alpha = 0.0846 [1]
    lkrel_slow_375 <- fixed(log(0.0059)); label("375 mg ring (batch B): slow in vitro release rate constant beta (1/h)") # Table 5, 375 mg: beta = 0.0059 [<1]

    lamt_burst_750 <- fixed(log(9.45)); label("750 mg ring (batch C): immediate in vitro burst release P0 (mg)") # Section 3.1.1 / Table 5, 750 mg: P0 = 9.5 [fix] (9.45, the 375 mg estimate)
    lamt_fast_750 <- fixed(log(130)); label("750 mg ring (batch C): amount in the fast in vitro release phase A (mg)") # Table 5, 750 mg: A = 130 [1]
    lkrel_fast_750 <- fixed(log(0.0721)); label("750 mg ring (batch C): fast in vitro release rate constant alpha (1/h)") # Table 5, 750 mg: alpha = 0.0721 [1]
    lkrel_slow_750 <- fixed(log(0.00361)); label("750 mg ring (batch C): slow in vitro release rate constant beta (1/h)") # Table 5, 750 mg: beta = 0.00361 [1]

    lamt_burst_1500 <- fixed(log(9.45)); label("1500 mg ring (batch D): immediate in vitro burst release P0 (mg)") # Section 3.1.1 / Table 5, 1500 mg: P0 = 9.5 [fix] (9.45, the 375 mg estimate)
    lamt_fast_1500 <- fixed(log(318)); label("1500 mg ring (batch D): amount in the fast in vitro release phase A (mg)") # Table 5, 1500 mg: A = 318 [1]
    lkrel_fast_1500 <- fixed(log(0.0656)); label("1500 mg ring (batch D): fast in vitro release rate constant alpha (1/h)") # Table 5, 1500 mg: alpha = 0.0656 [3]
    lkrel_slow_1500 <- fixed(log(0.0033)); label("1500 mg ring (batch D): slow in vitro release rate constant beta (1/h)") # Table 5, 1500 mg: beta = 0.0033 [<1]

    # In vitro-in vivo inhibitory factor, Eq. 7-8: gamma = (c0 + c1 DOSE + c2 DOSE^2) exp(eta),
    # coefficients fitted by OLS to the per-dose gamma of Table 6 and fixed in
    # the population fit.
    ivivc_inhib_c0 <- fixed(2.116); label("Intercept c0 of the dose polynomial of the in vitro-in vivo inhibitory factor gamma (unitless)") # Section 3.1.2: c0 = 2.116
    ivivc_inhib_c1 <- fixed(0.020); label("Linear coefficient c1 of the gamma dose polynomial (1/mg)") # Section 3.1.2: c1 = 0.020
    ivivc_inhib_c2 <- fixed(2e-5); label("Quadratic coefficient c2 of the gamma dose polynomial (1/mg^2)") # Section 3.1.2: c2 = 2 x 10^-5

    # Absorption and disposition (Table 7)
    lka_depot2 <- log(0.7180); label("Absorption rate constant of the immediately released amount Kabs,P0 (1/h)") # Table 7: Kabs,P0 = 0.7180 (16)
    lka <- log(0.1990); label("Absorption rate constant of the bi-exponentially released amount Kabs (1/h)") # Table 7: Kabs = 0.1990 (24)
    lkel <- log(0.0241); label("Elimination rate constant from the central compartment Kel (1/h)") # Table 7: Kel = 0.0241 (5)
    lvc <- log(3450); label("Apparent central volume of distribution V/F (L)") # Table 7: V/F = 3450 (9)
    lk12 <- log(0.0259); label("Central-to-peripheral transfer rate constant K12 (1/h)") # Table 7: K12 = 0.0259 (19)
    lk21 <- log(0.0264); label("Peripheral-to-central transfer rate constant K21 (1/h)") # Table 7: K21 = 0.0264 (59)

    # IIV: log-normal, variances from Table 7 (no covariances reported).
    # Kabs carries no IIV in the final model (Section 3.1.3).
    etaivivc_inhib ~ 0.0579 # Table 7: gamma inter-individual variance 0.0579 (12)
    etalka_depot2 ~ 0.2770 # Table 7: Kabs,P0 inter-individual variance 0.2770 (17)
    etalkel ~ 0.0092 # Table 7: Kel inter-individual variance 0.0092 (64)
    etalvc ~ 0.0596 # Table 7: V/F inter-individual variance 0.0596 (22)
    etalk12 ~ 0.1570 # Table 7: K12 inter-individual variance 0.1570 (45)
    etalk21 ~ 3.8600 # Table 7: K21 inter-individual variance 3.8600 (28)

    # Residual error: additive on each endpoint (Section 2.2.3); Table 7
    # prints variances.
    addSd <- sqrt(0.2040); label("Additive residual error, serum progesterone (ng/mL)") # Table 7: varconc = 0.2040 (2); SD = sqrt(variance)
    addSd_a_released <- sqrt(0.0002); label("Additive residual error, cumulative amount released from the ring (mg)") # Table 7: varamount = 0.0002 (71); SD = sqrt(variance)
  })

  model({
    # Select the in vitro release set of the charged dose (Table 5).
    is_125 <- DOSE_PROGESTERONE_MG == 125
    is_375 <- DOSE_PROGESTERONE_MG == 375
    is_750 <- DOSE_PROGESTERONE_MG == 750
    is_1500 <- DOSE_PROGESTERONE_MG == 1500
    amt_burst <- is_125 * exp(lamt_burst_125) + is_375 * exp(lamt_burst_375) +
      is_750 * exp(lamt_burst_750) + is_1500 * exp(lamt_burst_1500)
    amt_fast <- is_125 * exp(lamt_fast_125) + is_375 * exp(lamt_fast_375) +
      is_750 * exp(lamt_fast_750) + is_1500 * exp(lamt_fast_1500)
    krel_fast <- is_125 * exp(lkrel_fast_125) + is_375 * exp(lkrel_fast_375) +
      is_750 * exp(lkrel_fast_750) + is_1500 * exp(lkrel_fast_1500)
    krel_slow <- is_125 * exp(lkrel_slow_125) + is_375 * exp(lkrel_slow_375) +
      is_750 * exp(lkrel_slow_750) + is_1500 * exp(lkrel_slow_1500)
    if (is_125 + is_375 + is_750 + is_1500 == 0) {
      amt_burst <- NA
      amt_fast <- NA
      krel_fast <- NA
      krel_slow <- NA
    }
    # Eq. 1: B is the remainder of the charge.
    amt_slow <- DOSE_PROGESTERONE_MG - amt_burst - amt_fast

    # Eq. 8: individual in vitro-in vivo inhibitory factor.
    ivivc_inhib <- (ivivc_inhib_c0 + ivivc_inhib_c1 * DOSE_PROGESTERONE_MG +
      ivivc_inhib_c2 * DOSE_PROGESTERONE_MG^2) * exp(etaivivc_inhib)

    # Eq. 4: in vivo release rates.
    krel_fast_vivo <- krel_fast / (1 + ivivc_inhib)
    krel_slow_vivo <- krel_slow / (1 + ivivc_inhib)

    ka_depot2 <- exp(lka_depot2 + etalka_depot2)
    ka <- exp(lka)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)

    # Time since ring insertion; no release before the first insertion.
    t_ring <- tad(depot2)
    ring_on <- 1
    if (is.na(t_ring)) {
      t_ring <- 0
      ring_on <- 0
    }

    # Eq. 4 without the burst term: the delayed bi-exponential in vivo release.
    rel_vivo <- ring_on * (amt_fast * krel_fast_vivo * exp(-krel_fast_vivo * t_ring) +
      amt_slow * krel_slow_vivo * exp(-krel_slow_vivo * t_ring))

    d/dt(depot2) <- -ka_depot2 * depot2
    d/dt(depot) <- rel_vivo - ka * depot
    d/dt(central) <- ka_depot2 * depot2 + ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # The burst P0 goes into depot2 at insertion (the delta term of Eq. 4).
    f(depot2) <- amt_burst / DOSE_PROGESTERONE_MG

    # Eq. 5: cumulative in vivo release.
    a_released <- ring_on * (amt_burst + amt_fast * (1 - exp(-krel_fast_vivo * t_ring)) +
      amt_slow * (1 - exp(-krel_slow_vivo * t_ring)))

    # Dose in mg and V/F in L give mg/L; x 1000 for ng/mL.
    Cc <- 1000 * central / vc

    Cc ~ add(addSd)
    a_released ~ add(addSd_a_released)
  })
}
