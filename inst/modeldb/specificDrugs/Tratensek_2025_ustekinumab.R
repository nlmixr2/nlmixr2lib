Tratensek_2025_ustekinumab <- function() {
  description <- paste(
    "Two-compartment quasi-equilibrium target-mediated drug disposition",
    "(QE-TMDD) population PK model for intravenous induction and subcutaneous",
    "maintenance ustekinumab in adults with ulcerative colitis (PAGE 33, 2025,",
    "Abstr 11707). Free ustekinumab distributes between central and peripheral",
    "compartments, is cleared linearly from central, and binds free central",
    "IL-12/IL-23 p40 target under the Gibiansky quasi-equilibrium approximation",
    "with drug-target complex internalisation. No covariates in the final model;",
    "IIV on CL, Vc, and SC bioavailability F; combined additive and proportional",
    "residual error."
  )
  reference <- paste(
    "Tratensek A, Aguiar Zdovc J, Grabnar I, Locatelli I, Drobne D, Vovk T.",
    "Target-mediated drug disposition model of ustekinumab in patients with",
    "ulcerative colitis. PAGE 33 (2025) Abstr 11707",
    "[www.page-meeting.org/?abstract=11707]."
  )
  vignette <- "Tratensek_2025_ustekinumab"
  units <- list(time = "day", dosing = "nmol", concentration = "nmol/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(
      analyte = "ustekinumab",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ustekinumab (total: free + target-bound complex)",
      units = "nmol",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ustekinumab (free)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    target_total = list(
      analyte = "IL-12/IL-23 p40 target (total: free + ustekinumab-bound complex)",
      units = "nmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_observations = 337L,
    n_studies = 1L,
    age_range = "adults >= 18 years; median 40 years (IQR 33-52)",
    age_median = "40 years",
    weight_range = "median 81 kg (IQR 68-92)",
    weight_median = "81 kg",
    height_range = "median 173 cm (IQR 169-181)",
    bmi_range = "median 26 kg/m^2 (IQR 23-29)",
    sex_female_pct = 46,
    race_ethnicity = "Not reported (single-center Slovenian cohort)",
    disease_state = paste(
      "Ulcerative colitis (prospective observational cohort; Mayo endoscopic",
      "score 2 [moderate] 40%, score 3 [severe] 37.1%, not available 22.9%;",
      "median disease duration 6 years [IQR 3-8])"
    ),
    dose_range = paste(
      "Weight-based single IV induction (1 h infusion at week 0: 260 mg if",
      "<= 55 kg [5.7%], 390 mg if > 55 to <= 85 kg [54.3%], 520 mg if > 85 kg",
      "[37.1%]; 1 patient [2.9%] received 800 mg) followed by 90 mg SC",
      "maintenance every 8 weeks"
    ),
    regions = "Single-center, University Medical Centre Ljubljana, Slovenia",
    albumin_baseline = "median 42 g/L (IQR 39-46)",
    crp_baseline = "median 5 mg/L (IQR 5-11)",
    fecal_calprotectin_baseline = "median 278 mg/kg (IQR 104-500), n = 30",
    prior_biologic_pct = 60.0,
    smoking_status = "active 8.6% (3/35), previous 11.4% (4/35), never 80% (28/35)",
    ibdq_baseline = "median 125 (IQR 103-182), n = 17",
    samples = paste(
      "337 serum ustekinumab concentrations (up to 11 PK samples/patient:",
      "baseline, 1 h post-IV infusion, weeks 2, 4, 8, 8+1 day, 9, 10, 12, 16,",
      "20, and 24)"
    ),
    notes = paste(
      "Prospective observational study (June 2020 - February 2024) in adults",
      "with ulcerative colitis initiating ustekinumab. Baseline demographics",
      "from PAGE 33 (2025) poster Table I; final QE-TMDD parameter estimates",
      "from poster Table II (Model parametrization). No covariates were",
      "included in the final model."
    )
  )

  ini({
    # Structural PK parameters (PAGE 33 poster Table II 'Model parametrization')
    lka <- log(0.293); label("First-order subcutaneous absorption rate constant (1/day)") # Poster Table II 'Ka (day-1)' = 0.293 (9% RSE)
    lcl <- log(0.182); label("Linear ustekinumab clearance (L/day)")                      # Poster Table II 'CL (L/day)' = 0.182 (12% RSE)
    lvc <- log(2.77);  label("Central volume of distribution (L)")                        # Poster Table II 'Vc (L)' = 2.77 (7% RSE)
    lvp <- log(1.01);  label("Peripheral volume of distribution (L)")                     # Poster Table II 'Vp (L)' = 1.01 (23% RSE)
    lq  <- log(0.686); label("Inter-compartmental clearance (L/day)")                     # Poster Table II 'Q (L/day)' = 0.686 (24% RSE)

    # Subcutaneous bioavailability encoded on the logit scale so F remains
    # bounded in (0, 1) under the large reported IIV F (115.3% CV); see
    # vignette Assumptions and deviations.
    logitfdepot <- log(0.848 / (1 - 0.848)); label("Logit of subcutaneous bioavailability F; typical F = 0.848 (unitless)") # Poster Table II 'F (%)' = 84.8 (8% RSE)

    # Quasi-equilibrium TMDD parameters (Gibiansky 2008 / 2009 approximation)
    lksyn <- log(21.2);   label("Zero-order target synthesis rate constant (nmol/L/day)")               # Poster Table II 'ksyn (nmol/(L x day))' = 21.2 (25% RSE)
    lkdeg <- log(950.4);  label("First-order free-target degradation rate constant (1/day)")            # Poster Table II 'kdeg (day-1)' = 950.4 (51% RSE)
    lkd   <- log(0.0185); label("Equilibrium dissociation constant for drug-target binding (nmol/L)")   # Poster Table II 'Kd (nmol/L)' = 0.0185 (41% RSE)
    lkint <- log(0.0152); label("First-order drug-target complex internalisation rate constant (1/day)") # Poster Table II 'kint (day-1)' = 0.0152 (27% RSE)

    # Inter-individual variability (diagonal omega; Poster Table II)
    # Converted from %CV via omega^2 = log(CV^2 + 1).
    etalcl         ~ log(1 + 0.47^2)   # Poster Table II 'IIV CL (%, CV)' = 47 (33% RSE); omega^2 = 0.19959
    etalvc         ~ log(1 + 0.106^2)  # Poster Table II 'IIV Vc (%, CV)' = 10.6 (107% RSE); omega^2 = 0.01117
    etalogitfdepot ~ log(1 + 1.153^2)  # Poster Table II 'IIV F (%, CV)' = 115.3 (67% RSE); logit-scale variance omega^2 = 0.84561

    # Residual unexplained variability (combined additive + proportional)
    addSd  <- 1.28;  label("Additive residual error on free ustekinumab concentration (nmol/L)")    # Poster Table II 'Additive RUV (nmol/L)' = 1.28 (28% RSE)
    propSd <- 0.222; label("Proportional residual error on free ustekinumab concentration (fraction)") # Poster Table II 'Proportional RUV (%)' = 22.2 (4% RSE)
  })

  model({
    # Individual PK and TMDD parameters (no covariates in final model)
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl)
    vc     <- exp(lvc + etalvc)
    vp     <- exp(lvp)
    q      <- exp(lq)
    fdepot <- expit(logitfdepot + etalogitfdepot)

    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kd   <- exp(lkd)
    kint <- exp(lkint)

    # Baseline free target concentration at drug-free steady state (nmol/L)
    t0 <- ksyn / kdeg

    # Quasi-equilibrium (QE) TMDD algebraic relations in central compartment
    # (Gibiansky et al. 2008, Eq. 7; Poster Figure 1).
    # central holds total ustekinumab amount (free + complex, nmol);
    # total_target holds total target concentration (free + complex, nmol/L).
    Cc_total    <- central / vc
    qe_disc <- Cc_total - target_total - kd
    Cc_unbound   <- 0.5 * (qe_disc + sqrt(qe_disc * qe_disc + 4 * kd * Cc_total))
    complex <- Cc_total - Cc_unbound
    target_unbound   <- target_total - complex

    # ODE system
    d/dt(depot)        <- -ka * depot
    d/dt(central)      <-  ka * depot -
                           cl * Cc_unbound -
                           q  * Cc_unbound +
                           q  * peripheral1 / vp -
                           kint * complex * vc
    d/dt(peripheral1)  <-  q * Cc_unbound - q * peripheral1 / vp
    d/dt(target_total) <-  ksyn - kdeg * target_unbound - kint * complex

    # Initial condition: target at pre-dose steady state (R0 = ksyn / kdeg)
    target_total(0) <- t0

    # Bioavailability for SC maintenance depot; IV induction doses enter central
    # directly with f(central) = 1.
    f(depot) <- fdepot

    # Observation: free (unbound) ustekinumab serum concentration (nmol/L)
    Cc <- Cc_unbound
    Cc ~ add(addSd) + prop(propSd)
  })
}
