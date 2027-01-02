Xie_2019_thymol_furskin <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment fur/skin-absorption pharmacokinetic",
    "model for thymol in CD-1 mice, with first-order absorption from a depot and",
    "first-order elimination (Xie 2019). 48 mice (24 x 2) were exposed in a",
    "reversed position so only fur and skin (not the airway) contacted 0.5%",
    "thymol HFA aerosol (69.0 ug/L) for 10 minutes while breathing fresh air;",
    "the fur/skin dose cannot be measured directly and was estimated per AUC",
    "relative to inhalation (10.9 ug in Table 1 and Figures 3-4, the basis that",
    "reproduces the published curve; Table 2 prints 10.4). Serum thymol was",
    "quantified by LC-MS/MS",
    "and population parameters were fitted by nonlinear mixed-effects modelling",
    "(QRPEM) in Phoenix/WinNonlin. The small Ka (0.064 /min) reproduces the",
    "sustained-absorption profile (tmax ~20 min). No between-subject variability",
    "or residual error was reported, so both are encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Xie K, Tashkin DP, Luo MZ, Zhang JY.",
    "Pharmacokinetic study of thymol after intravenous injection and high-dose",
    "inhalation in mouse model. Pharmacol Res Perspect. 2019;7(5):e00515.",
    "doi:10.1002/prp2.515.",
    "Fur/skin (one-compartment, first-order absorption) parameters from Table 2;",
    "study design from Methods ('Fur-skin absorption').",
    sep = " "
  )
  vignette <- "Xie_2019_thymol_mouse_pk"
  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  # Issue #482: depot = thymol on the fur/skin administration site; central
  # holds thymol measured in serum. State amounts are in ug; Cc = central / Vd
  # is converted from ug/mL to ng/mL in model().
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
    )
  )

  population <- list(
    species = "mouse (CD-1, male, outbred)",
    n_subjects = 48,
    n_studies = 1,
    age_range = "~8 weeks",
    weight_range = "31-37 g",
    weight_median = "33.6 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "thymol ~10.9 ug (fur/skin exposure to 69.0 ug/L aerosol for 10 min,",
      "~0.33 mg/kg; dose estimated per AUC relative to inhalation; Table 2",
      "prints 10.4 ug)"
    ),
    notes = paste(
      "Methods, 'Fur-skin absorption': 48 male CD-1 mice (24 x 2) exposed in a",
      "reversed position so fur/skin but not the airway contacted thymol vapour.",
      "Serum sampled destructively at 0/2/5/10/20/30/60 min. The absorbed dose",
      "cannot be measured directly and was estimated per AUC relative to",
      "inhalation. No covariates assessed.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Table 2, 'Fur/skin' column.
    lka <- log(0.064)
    label("Absorption rate constant Ka (1/min)")
    # Table 2, Fur/skin: 'Absorption constant Ka' = 0.064 /min

    lvc <- log(647.5)
    label("Central volume of distribution Vd (mL)")
    # Table 2, Fur/skin: 'Vd, for first compartment' = 647.5 mL

    lcl <- log(23.0)
    label("Clearance Clt (mL/min)")
    # Table 2, Fur/skin: 'Clt for first compartment' = 23.0 mL/min
    #   -> kel = Clt/Vd = 23.0/647.5 = 0.0355 /min ~ reported Ke = 0.036 /min.
    #      With Ka = 0.064 this gives tmax = ln(Ka/kel)/(Ka-kel) ~ 20 min and
    #      a terminal half-life ~ ln(2)/kel ~ 19.5 min (Table 2).

    # Residual error was not reported (see Errata); fixed at zero per policy.
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # No between-subject variability is estimable from destructive sampling.
    # F is apparent (absorbed into Vd/Clt) because the fur/skin dose is itself
    # an AUC-based estimate, so no separate f(depot) is applied.
    ka <- exp(lka)
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    # Serum concentration: ug/mL -> ng/mL to match the reported data.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
