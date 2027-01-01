Xie_2019_thymol_inhalation_net <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment net-inhalation pharmacokinetic model",
    "for thymol in CD-1 mice, with first-order absorption from a depot and",
    "first-order elimination (Xie 2019). 16 mice breathed 0.5% thymol HFA",
    "aerosol (69.0 ug/L) for 10 minutes (nominal 15.5 ug, ~0.47 mg/kg), and the",
    "apparent inhalation serum profile was corrected for fur/skin absorption",
    "(net = apparent - 0.25 x fur/skin, Equation 5; lambda = 0.25 chosen by",
    "lowest goodness-of-fit). Population parameters were fitted by nonlinear",
    "mixed-effects modelling (QRPEM) in Phoenix/WinNonlin. A bioavailability",
    "factor (f(depot) = 0.2961) reconciles the Table 2 net-inhalation absolute",
    "Vd/Clt -- which the authors derived on the net systemically-absorbed amount",
    "-- with the nominal inhaled dose; it is a back-solve flagged as an author",
    "query (see the ini() comment and the vignette Errata). No between-subject",
    "variability or residual error was reported, so both are encoded as fixed(0).",
    "The companion unadjusted fit is Xie_2019_thymol_inhalation_apparent.",
    sep = " "
  )
  reference <- paste(
    "Xie K, Tashkin DP, Luo MZ, Zhang JY.",
    "Pharmacokinetic study of thymol after intravenous injection and high-dose",
    "inhalation in mouse model. Pharmacol Res Perspect. 2019;7(5):e00515.",
    "doi:10.1002/prp2.515.",
    "Net inhalation (two-compartment, lambda = 0.25) parameters from Table 2;",
    "study design from Methods ('Inhalation administration', 'Net inhalation').",
    sep = " "
  )
  vignette <- "Xie_2019_thymol_mouse_pk"
  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  # Issue #482: depot = inhaled thymol at the administration site; central and
  # peripheral1 hold thymol distributing to/from serum. State amounts are in ug;
  # Cc = central / Vc is converted from ug/mL to ng/mL in model().
  compartmentData <- list(
    depot = list(
      analyte = "thymol",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "thymol",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "thymol",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (CD-1, male, outbred)",
    n_subjects = 16,
    n_studies = 1,
    age_range = "~8 weeks",
    weight_range = "31-37 g",
    weight_median = "33.6 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "thymol nominal 15.5 ug (15 sprays of 0.5% thymol HFA into a 21.5 L tank,",
      "69.0 ug/L, 10 min breathing, ~0.47 mg/kg) by inhalation"
    ),
    notes = paste(
      "Methods, 'Inhalation administration': 16 male CD-1 mice inhaled thymol",
      "aerosol for 10 min; inhaled amount computed from air concentration",
      "(69.0 ug/L), breathing time (10 min) and minute volume (22.5 mL/min).",
      "Serum sampled destructively in two subgroups of 8 (0/2/10/30 min and",
      "0/5/20/60 min). The net profile removes the fur/skin contribution with",
      "lambda = 0.25 (Figure S1). No covariates assessed.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Table 2, 'Inhalation / Net, lambda = 0.25' column.
    lka <- log(1.61)
    label("Absorption rate constant Ka (1/min)")
    # Table 2, Net inhalation: 'Absorption constant Ka' = 1.61 /min

    lvc <- log(64.7)
    label("Central volume of distribution Vc (mL)")
    # Table 2, Net inhalation: 'Vd, for first compartment' = 64.7 mL

    lcl <- log(9.48)
    label("Clearance Clt (mL/min)")
    # Table 2, Net inhalation: 'Clt for first compartment' = 9.48 mL/min
    #   -> kel = Clt/Vc = 9.48/64.7 = 0.147 /min ~ reported Ke = 0.15 /min

    lq <- log(14.6)
    label("Intercompartmental clearance Q (mL/min)")
    # Table 2, Net inhalation: 'Clt for second compartment' = 14.6 mL/min

    lvp <- log(75.4)
    label("Peripheral volume of distribution Vp (mL)")
    # Table 2, Net inhalation: 'Vd, for second compartment' = 75.4 mL
    #   -> k12 = Q/Vc = 0.226, k21 = Q/Vp = 0.194; with kel these give the
    #      reported hybrid constants alpha = 0.51, beta = 0.056 /min (Table 2).

    # Bioavailability back-solved to reconcile Table 2: with the nominal 15.5 ug
    # dose and f(depot) = 1, the reported absolute Vc/Clt overshoot the reported
    # Cmax (42.3 ng/mL) and AUC0-inf (484.2 ng/mL*min) by a constant 3.38x. The
    # authors derived these absolute Vd/Clt on the net systemically-absorbed
    # amount, not the nominal inhaled dose. The reconciling fraction is
    # over-determined and figure-consistent:
    #   F = AUC0-inf * Clt / dose = 484.2 * 9.48 / 15500        = 0.2961, and
    #   F = Cmax_reported / Cmax(F=1) = 42.3 / 142.7            = 0.296, and
    #   F ~ net/apparent dose ratio = (15.5 - 10.9)/15.5         = 0.297.
    # Applying it reproduces Table 2 Cmax/AUC, Table S1 and Figure 4 exactly.
    # Not directly reported; operator ruling 2026-12-25 (sidecar q1 = A) keeps
    # the Table 2 Vd/Clt verbatim and adds this fixed F; flagged as an author
    # query (operator_followups). See vignette Errata.
    lfdepot <- fixed(log(0.2961))
    label("Net systemic bioavailability Fdepot; back-solved from Table 2 (fraction)")

    # Residual error was not reported (see Errata); fixed at zero per policy.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # No between-subject variability is estimable from destructive sampling.
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    q <- exp(lq)
    vp <- exp(lvp)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- exp(lfdepot)
    # Serum concentration: ug/mL -> ng/mL to match the reported data.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
