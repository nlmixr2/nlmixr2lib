Nolan_2024_adalimumab <- function() {
  description <- "Two-compartment PK model with first-order subcutaneous absorption and full target-mediated drug disposition (explicit TNF-alpha binding, target turnover and complex elimination) for adalimumab given intravenously or subcutaneously, with or without recombinant human hyaluronidase PH20 (rHuPH20), in humans; typical-value fit to digitised mean clinical profiles (Nolan 2024)"
  reference <- "Nolan RP, Printz MA. Modeling the subcutaneous pharmacokinetics of antibodies co-administered with rHuPH20. Clin Transl Sci. 2024;17(4):e13788. doi:10.1111/cts.13788"
  vignette <- "Nolan_2024_rHuPH20_antibodies"
  units <- list(time = "day", dosing = "nmol", concentration = "nM")
  dosing <- c("depot", "central")

  covariateData <- list(
    CONMED_HYALURONIDASE = list(
      description = "Coadministration of recombinant human hyaluronidase PH20 (rHuPH20) with the subcutaneous adalimumab dose",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (subcutaneous dose without rHuPH20)",
      notes = paste(
        "Selects the subcutaneous absorption rate and bioavailability: Nolan 2024 Table 1 reports",
        "ka and F for SC administration without rHuPH20 and kaPH20 and FPH20 for SC administration",
        "with rHuPH20 as separate values. Only the depot (subcutaneous) dose is affected; the",
        "value on intravenous dose records is irrelevant. Time-fixed per dosing occasion."
      ),
      source_name = "SC vs PH20 route of administration (Figure 2 legend)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "adalimumab", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "adalimumab", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "adalimumab", units = "nmol", specimen = "tissue", verified = TRUE),
    target = list(analyte = "TNF-alpha", units = "nmol", specimen = "plasma", verified = TRUE),
    complex = list(analyte = "adalimumab-TNF-alpha complex", units = "nmol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "rheumatoid arthritis and healthy volunteers (published mean profiles of Weisman 2003, Puri 2017 and Eichling 2018)",
    dose_range = "0.25, 0.5 and 1 mg/kg IV; 0.6 and 2.3 mg/kg SC without, and 2.3 mg/kg SC with rHuPH20 (Figure 2)",
    notes = paste(
      "Fit by least squares (MATLAB) to mean concentration-time data digitised by the authors from the",
      "publications listed in Nolan 2024 Table 1 (Adalimumab column); no individual data, covariates, IIV or",
      "residual error. Ten antibodies were fit separately with the same model structure; this file is",
      "one of the ten. The number of subjects behind each published mean profile is not stated."
    )
  )

  ini({
    # Two-compartment disposition (Nolan 2024 Table 1, Adalimumab column). Values
    # marked [F] were fit to the pooled mean profiles; values taken from a
    # cited publication were held at the published value (Methods, Parameter
    # fitting) and are wrapped in fixed().
    lvc <- fixed(log(3.10)); label("Central volume of distribution V1 (L)") # Table 1, V1 = 3.10 [20] taken from reference 20
    lvp <- fixed(log(2.80)); label("Peripheral volume of distribution V2 (L)") # Table 1, V2 = 2.80 [20] taken from reference 20
    lcl <- fixed(log(0.31)); label("Central clearance CL (L/day)") # Table 1, CL = 0.31 [20] taken from reference 20; kel = CL/V1 printed as 0.10
    lq <- fixed(log(0.79)); label("Intercompartmental clearance Q (L/day)") # Table 1, Q = 0.79 [20] taken from reference 20

    # Subcutaneous absorption, reported separately without (ka, F) and with
    # (kaPH20, FPH20) rHuPH20 co-administration (Table 1).
    lka_nohyaluronidase <- fixed(log(0.26)); label("SC absorption rate constant without rHuPH20, ka (1/day)") # Table 1, ka = 0.26 [37] taken from reference 37
    lka_hyaluronidase <- log(0.30); label("SC absorption rate constant with rHuPH20, kaPH20 (1/day)") # Table 1, kaPH20 = 0.30 [F] fit from data
    lfdepot_nohyaluronidase <- log(0.70); label("SC bioavailability without rHuPH20, F (fraction)") # Table 1, F = 0.70 [F] fit from data
    lfdepot_hyaluronidase <- log(0.85); label("SC bioavailability with rHuPH20, FPH20 (fraction)") # Table 1, FPH20 = 0.85 [F] fit from data

    # Target and binding kinetics, defined a priori from the literature and
    # fixed (Methods, Initial parameter estimates).
    lrbase_target <- fixed(log(0.0003)); label("Target steady-state concentration Tss (nM)") # Table 1, Tss = 0.0003 from reference 43 (measured soluble target)
    lkdeg <- fixed(log(33.3)); label("Free target degradation rate constant kdeg (1/day)") # Table 1, kdeg = 33.3 [C] = ln(2)/t1/2 with target half-life t1/2 = 0.02 day from reference 50 (printed t1/2 is rounded; the printed kdeg is used)
    lkd <- fixed(log(0.10)); label("Equilibrium dissociation constant Kd (nM)") # Table 1, Kd = 0.10 from reference 59
    lkon <- fixed(log(86.4)); label("Antibody-target association rate constant kon (1/(nM*day))") # Table 1, kon = 86.4, footnote c: assumed diffusion-limited rate of 1e6 1/(M*s)
  })

  model({
    # Typical-value model: Nolan 2024 reports no IIV and no residual error.
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    ka <- exp(lka_nohyaluronidase) * (1 - CONMED_HYALURONIDASE) +
      exp(lka_hyaluronidase) * CONMED_HYALURONIDASE
    fdepot <- exp(lfdepot_nohyaluronidase) * (1 - CONMED_HYALURONIDASE) +
      exp(lfdepot_hyaluronidase) * CONMED_HYALURONIDASE
    rbase_target <- exp(lrbase_target)
    kdeg <- exp(lkdeg)
    kd <- exp(lkd)
    kon <- exp(lkon)

    # Table 1 derivations: kel = CL/V1, k12 = Q/V1, k21 = Q/V2,
    # ksyn = Tss*kdeg, koff = Kd*kon.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    ksyn <- rbase_target * kdeg
    k2 <- kd * kon
    # Soluble target: the complex is eliminated like the antibody,
    # kdeg2 = kel (Methods; Table 1 kdeg2 = 0.10).
    kint <- kel

    # Figure 1 writes the system in concentrations (A1, A2, T, AT in nM; A0
    # an amount). The states below are AMOUNTS in nmol: central, target and
    # complex within V1 and peripheral1 within V2, so A1 = central/vc,
    # A2 = peripheral1/vp, T = target/vc and AT = complex/vc. The
    # k21*A2*(V2/V1) term of dA1/dt becomes k21*peripheral1 in amounts.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - kel * central -
      kon * central * target / vc + k2 * complex
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(target) <- -kon * central * target / vc + k2 * complex + ksyn * vc - kdeg * target
    d/dt(complex) <- kon * central * target / vc - k2 * complex - kint * complex

    f(depot) <- fdepot

    # The target starts at its steady state Tss (Figure 1).
    target(0) <- rbase_target * vc

    # Figure 2 plots total (free plus target-bound) antibody in plasma, nM.
    Cc <- (central + complex) / vc
    Cc_unbound <- central / vc
    target_unbound <- target / vc
  })
}
