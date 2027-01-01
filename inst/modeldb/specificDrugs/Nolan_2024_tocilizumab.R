Nolan_2024_tocilizumab <- function() {
  description <- "Two-compartment PK model with first-order subcutaneous absorption and full target-mediated drug disposition (explicit soluble IL-6 receptor binding, target turnover and complex elimination) for tocilizumab given intravenously or subcutaneously, with or without recombinant human hyaluronidase PH20 (rHuPH20), in humans; typical-value fit to digitised mean clinical profiles (Nolan 2024)"
  reference <- "Nolan RP, Printz MA. Modeling the subcutaneous pharmacokinetics of antibodies co-administered with rHuPH20. Clin Transl Sci. 2024;17(4):e13788. doi:10.1111/cts.13788"
  vignette <- "Nolan_2024_rHuPH20_antibodies"
  units <- list(time = "day", dosing = "nmol", concentration = "nM")
  dosing <- c("depot", "central")

  covariateData <- list(
    CONMED_HYALURONIDASE = list(
      description = "Coadministration of recombinant human hyaluronidase PH20 (rHuPH20) with the subcutaneous tocilizumab dose",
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
    depot = list(analyte = "tocilizumab", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tocilizumab", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tocilizumab", units = "nmol", specimen = "tissue", verified = TRUE),
    target = list(analyte = "soluble IL-6 receptor", units = "nmol", specimen = "plasma", verified = TRUE),
    complex = list(
      analyte = "tocilizumab-soluble IL-6 receptor complex",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "healthy volunteers (published mean profiles of Zhang 2013 and Morcos 2013)",
    dose_range = "1.15 and 2.3 mg/kg IV; 1.15 and 2.3 mg/kg SC without, and 2.3, 4.6 and 9.2 mg/kg SC with rHuPH20 (Figure 2)",
    notes = paste(
      "Fit by least squares (MATLAB) to mean concentration-time data digitised by the authors from the",
      "publications listed in Nolan 2024 Table 1 (Tocilizumab column); no individual data, covariates, IIV or",
      "residual error. Ten antibodies were fit separately with the same model structure; this file is",
      "one of the ten. The number of subjects behind each published mean profile is not stated."
    )
  )

  ini({
    # Two-compartment disposition (Nolan 2024 Table 1, Tocilizumab column). Values
    # marked [F] were fit to the pooled mean profiles; values taken from a
    # cited publication were held at the published value (Methods, Parameter
    # fitting) and are wrapped in fixed().
    lvc <- log(3.50); label("Central volume of distribution V1 (L)") # Table 1, V1 = 3.50 [F] fit from data
    lvp <- fixed(log(2.80)); label("Peripheral volume of distribution V2 (L)") # Table 1, V2 = 2.80 [20] taken from reference 20
    lcl <- log(0.40); label("Central clearance CL (L/day)") # Table 1, CL = 0.40 [F] fit from data; kel = CL/V1 printed as 0.11
    lq <- fixed(log(0.79)); label("Intercompartmental clearance Q (L/day)") # Table 1, Q = 0.79 [20] taken from reference 20

    # Subcutaneous absorption, reported separately without (ka, F) and with
    # (kaPH20, FPH20) rHuPH20 co-administration (Table 1).
    lka_nohyaluronidase <- fixed(log(0.23)); label("SC absorption rate constant without rHuPH20, ka (1/day)") # Table 1, ka = 0.23 [36] taken from reference 36
    lka_hyaluronidase <- log(0.40); label("SC absorption rate constant with rHuPH20, kaPH20 (1/day)") # Table 1, kaPH20 = 0.40 [F] fit from data
    lfdepot_nohyaluronidase <- fixed(log(0.80)); label("SC bioavailability without rHuPH20, F (fraction)") # Table 1, F = 0.80 [36] taken from reference 36
    lfdepot_hyaluronidase <- log(0.90); label("SC bioavailability with rHuPH20, FPH20 (fraction)") # Table 1, FPH20 = 0.90 [F] fit from data

    # Target and binding kinetics, defined a priori from the literature and
    # fixed (Methods, Initial parameter estimates).
    lrbase_target <- fixed(log(0.87)); label("Target steady-state concentration Tss (nM)") # Table 1, Tss = 0.87 from reference 41 (measured soluble target)
    lkdeg <- fixed(log(8.32)); label("Free target degradation rate constant kdeg (1/day)") # Table 1, kdeg = 8.32 [C] = ln(2)/t1/2 with target half-life t1/2 = 0.08 day from reference 49 (printed t1/2 is rounded; the printed kdeg is used)
    lkd <- fixed(log(1.34)); label("Equilibrium dissociation constant Kd (nM)") # Table 1, Kd = 1.34 from reference 58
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
    # Table 1 footnote b says (s)IL6R was treated as a soluble target, for
    # which the Methods set kdeg2 = kel; Table 1 nevertheless prints
    # kdeg2 = 8.32 1/day = kdeg, the cell-surface rule. The printed value is
    # used.
    kint <- kdeg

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
