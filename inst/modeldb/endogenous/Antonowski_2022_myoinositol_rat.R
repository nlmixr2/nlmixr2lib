Antonowski_2022_myoinositol_rat <- function() {
  description <- paste(
    "Preclinical (Wistar rat). One-compartment population PK model for",
    "orally administered myo-inositol with first-order absorption and a",
    "zero-order endogenous input that sustains the pre-dose baseline serum",
    "concentration. The apparent disposition parameters (CL/F, V/F) absorb",
    "the uncertain oral bioavailability. A constant endogenous input",
    "kin = C0 * CL/F balances first-order elimination so the serum",
    "concentration relaxes back to the endogenous baseline C0 rather than to",
    "zero after an oral dose (Antonowski 2022, Int J Mol Sci)."
  )
  reference <- paste(
    "Antonowski T, Osowski A, Szczesny D, Szablinska-Piernik J,",
    "Juskiewicz J, Lahuta LB, Bieganowski P, Wiczkowski W.",
    "Pharmacokinetics of Myo-Inositol in a Wistar Rat Animal Model.",
    "Int J Mol Sci. 2022 Sep 23;23(19):11246.",
    "doi:10.3390/ijms231911246."
  )
  vignette <- "Antonowski_2022_myoinositol_rat"
  units <- list(
    time = "h",
    dosing = "mg",
    # Table 1 reports C0 in mg/L; Table 2 reports serum concentrations in
    # ug/mL. 1 mg/L == 1 ug/mL, so the model is kept in mg/L throughout.
    concentration = "mg/L"
  )

  # No covariate affects a structural parameter in the final model: Table 1
  # reports only typical values. Body weight is used in the vignette solely to
  # set each rat's oral dose (2 g/kg * body weight), not as a model covariate,
  # so it is deliberately absent from covariateData.
  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "myo-inositol",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "myo-inositol",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar, male)",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "6 weeks (all animals)",
    weight_range = "302-391 g (Table 2)",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "2 g/kg myo-inositol, single oral gavage",
    regions = "Poland (Olsztyn)",
    notes = paste(
      "Nine male Wistar rats, 6 weeks old, fasted 12 h before dosing.",
      "Each received 2 g/kg myo-inositol in distilled water by oral gavage.",
      "To limit per-animal blood volume the rats were split into three",
      "sparse-sampling groups (n = 3): group 1 at 0, 0.25, 0.5, 1, 24 h;",
      "group 2 at 0, 2, 4, 8, 12, 24 h; group 3 at 0, 1.5, 36, 48 h",
      "(Table 2). Serum myo-inositol measured by TMS-derivative GC with",
      "xylitol internal standard. Fit in NONMEM 7.3.0 (Wings for NONMEM)."
    )
  )

  ini({
    # Structural typical values -- Antonowski 2022 Table 1 (final PK parameter
    # estimates; % CV in parentheses is the estimation precision / RSE).
    lka <- log(1.89)
    label("Absorption rate constant Ka (1/h)") # Table 1: Ka = 1.89 1/h (10.7% CV)
    lcl <- log(0.853)
    label("Apparent elimination clearance CL/F (L/h)") # Table 1: CL/F = 0.853 L/h (10.1% CV)
    lvc <- log(5.1)
    label("Apparent central volume of distribution V/F (L)") # Table 1: V/F = 5.1 L (6.5% CV)
    lrbase <- log(10)
    label("Endogenous myo-inositol serum concentration at t = 0, C0 (mg/L)") # Table 1: C0 = 10 mg/L (4.0% CV)

    # Residual error -- proportional (Antonowski 2022 Section 4.3:
    # Cobs = C*(1 + eps), eps ~ N(0, sigma)). Table 1 tabulates the proportional
    # residual as 'sigma2 (%) = 24.3', i.e. a variance of 0.243, so the
    # proportional residual SD is sqrt(0.243) = 0.4930. The alternative reading
    # (24.3% CV, propSd = 0.243) is recorded in the vignette Errata; the choice
    # changes only the VPC band width, not the typical-value predictions.
    propSd <- 0.4930
    label("Proportional residual error (fraction)") # Table 1: sigma2 = 24.3% (11.6% CV) -> SD sqrt(0.243)
  })

  model({
    # Individual parameters. No IIV was reported (Table 1 lists typical values
    # only), so these are the population typical values.
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    c0 <- exp(lrbase)

    # Micro-constants. kel is the first-order elimination rate; kin is the
    # zero-order endogenous input that holds the baseline steady state
    # (Antonowski 2022 Section 4.3: kin = C0 * CL/F, so at baseline
    # kin - kel * central(0) = 0).
    kel <- cl / vc
    kin <- c0 * cl

    # Central compartment starts at the endogenous steady state:
    # central(0) = C0 * V/F (Section 4.3: X(0) = C0 * V/F).
    central(0) <- c0 * vc

    # ODE system (Antonowski 2022 Section 4.3 and Figure 4). The oral dose is
    # administered into depot via the event table; CL/F and V/F already absorb
    # bioavailability, so no separate f(depot) is applied.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + kin - kel * central

    # Observation: serum myo-inositol concentration (mg/L).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
