Xie_2019_thymol_inhalation_apparent <- function() {
  description <- paste(
    "Preclinical (mouse). Two-compartment apparent-inhalation pharmacokinetic",
    "model for thymol in CD-1 mice, with first-order absorption from a depot and",
    "first-order elimination (Xie 2019). This is the uncorrected ('apparent')",
    "inhalation fit (lambda = 0): the serum profile after 16 mice breathed 0.5%",
    "thymol HFA aerosol (69.0 ug/L) for 10 minutes (15.5 ug, ~0.47 mg/kg),",
    "before the fur/skin-absorption contribution is subtracted. Population",
    "parameters were fitted by nonlinear mixed-effects modelling (QRPEM) in",
    "Phoenix/WinNonlin. Unlike the net fit it is self-consistent at full",
    "bioavailability (AUC0-inf = dose/Clt). Its goodness-of-fit (4.8) is poorer",
    "than the fur/skin-corrected net fit (2.3), which is the model the paper",
    "carries forward (Xie_2019_thymol_inhalation_net). No between-subject",
    "variability or residual error was reported, so both are encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Xie K, Tashkin DP, Luo MZ, Zhang JY.",
    "Pharmacokinetic study of thymol after intravenous injection and high-dose",
    "inhalation in mouse model. Pharmacol Res Perspect. 2019;7(5):e00515.",
    "doi:10.1002/prp2.515.",
    "Apparent inhalation (two-compartment, lambda = 0) parameters from Table 2;",
    "study design from Methods ('Inhalation administration').",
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
      "thymol 15.5 ug (15 sprays of 0.5% thymol HFA into a 21.5 L tank,",
      "69.0 ug/L, 10 min breathing, ~0.47 mg/kg) by inhalation"
    ),
    notes = paste(
      "Methods, 'Inhalation administration': 16 male CD-1 mice inhaled thymol",
      "aerosol for 10 min. Serum sampled destructively in two subgroups of 8",
      "(0/2/10/30 min and 0/5/20/60 min). This fit is the uncorrected apparent",
      "profile (lambda = 0); the fur/skin-corrected net fit is the companion",
      "model. No covariates assessed.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Table 2, 'Inhalation / Apparent, lambda = 0' column.
    lka <- log(1.79)
    label("Absorption rate constant Ka (1/min)")
    # Table 2, Apparent inhalation: 'Absorption constant Ka' = 1.79 /min

    lvc <- log(125.9)
    label("Central volume of distribution Vc (mL)")
    # Table 2, Apparent inhalation: 'Vd, for first compartment' = 125.9 mL

    lcl <- log(26.9)
    label("Clearance Clt (mL/min)")
    # Table 2, Apparent inhalation: 'Clt for first compartment' = 26.9 mL/min
    #   -> kel = Clt/Vc = 26.9/125.9 = 0.214 /min ~ reported Ke = 0.21 /min.
    #      Self-consistent at F = 1: AUC0-inf = dose/Clt = 15500/26.9 = 576
    #      ng/mL*min ~ Table 2 575.6.

    lq <- log(52.1)
    label("Intercompartmental clearance Q (mL/min)")
    # Table 2, Apparent inhalation: 'Clt for second compartment' = 52.1 mL/min

    lvp <- log(283.3)
    label("Peripheral volume of distribution Vp (mL)")
    # Table 2, Apparent inhalation: 'Vd, for second compartment' = 283.3 mL
    #   -> k12 = Q/Vc = 0.414, k21 = Q/Vp = 0.184; with kel these give the
    #      reported hybrid constants alpha = 0.76, beta = 0.052 /min (Table 2).

    # Residual error was not reported (see Errata); fixed at zero per policy.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # No between-subject variability is estimable from destructive sampling.
    # F is apparent at 1 (AUC0-inf = dose/Clt reproduces Table 2), so no
    # separate f(depot) is applied -- unlike the net fit.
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
    # Serum concentration: ug/mL -> ng/mL to match the reported data.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
