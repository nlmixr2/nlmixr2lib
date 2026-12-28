Xie_2019_thymol_iv <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment intravenous pharmacokinetic model",
    "for thymol after a single tail-vein bolus in CD-1 mice, with first-order",
    "elimination (Xie 2019). 0.16 mL of 0.1 mg/mL thymol in saline (16 ug,",
    "~0.48 mg/kg) was injected into 16 mice and serum thymol was quantified by",
    "LC-MS/MS at 2, 5, 10, 20, 30 and 60 minutes with a destructive",
    "two-subgroup sampling design. Population parameters were fitted by",
    "nonlinear mixed-effects modelling (QRPEM) in Phoenix/WinNonlin. No",
    "between-subject variability or residual error was reported for this",
    "naive-pooled destructive-sampling profile, so both are encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Xie K, Tashkin DP, Luo MZ, Zhang JY.",
    "Pharmacokinetic study of thymol after intravenous injection and high-dose",
    "inhalation in mouse model. Pharmacol Res Perspect. 2019;7(5):e00515.",
    "doi:10.1002/prp2.515.",
    "Intravenous (one-compartment) parameters from Table 2; study design from",
    "Methods ('Intravenous (IV) injection').",
    sep = " "
  )
  vignette <- "Xie_2019_thymol_mouse_pk"
  units <- list(time = "min", dosing = "ug", concentration = "ng/mL")

  # Issue #482: the single disposition state holds thymol measured in serum.
  # The state amount is in ug (the dose unit); Cc = central / Vd is converted
  # from ug/mL to ng/mL in model() to match the reported serum concentrations.
  compartmentData <- list(
    central = list(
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
      "thymol 16 ug (0.16 mL of 0.1 mg/mL in saline, ~0.48 mg/kg) as a single",
      "IV tail-vein bolus"
    ),
    notes = paste(
      "Methods, 'Test animals' and 'Intravenous (IV) injection': 16 male CD-1",
      "mice, average body weight 33.6 g. Serum sampled destructively in two",
      "subgroups of 8 (0/2/10/30 min and 0/5/20/60 min). No covariates assessed.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Table 2, 'Intravenous' column.
    lvc <- log(136.4)
    label("Central volume of distribution Vd (mL)")
    # Table 2, Intravenous: 'Vd, for first compartment' = 136.4 mL

    lcl <- log(27.6)
    label("Clearance Clt (mL/min)")
    # Table 2, Intravenous: 'Clt for first compartment' = 27.6 mL/min
    #   -> kel = Clt/Vd = 27.6/136.4 = 0.202 /min, matching the reported
    #      Ke = 0.20 /min (Table 2, 'Elimination constant Ke'). D/Vd at t=2 min
    #      = 16000/136.4 * exp(-0.202*2) = 78.3 ng/mL = reported Cmax.

    # Residual error was not reported: Table 2 lists only structural parameters
    # and the naive-pooled destructive sampling supports no residual estimate.
    # Fixed at zero per the standing policy for unreported RUV (see Errata).
    propSd <- fixed(0)
    label("Proportional residual error; ZERO - not reported in source (fraction)")
  })

  model({
    # No between-subject variability is estimable from destructive sampling, so
    # no etas are declared.
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc
    d/dt(central) <- -kel * central
    # Serum concentration: ug/mL -> ng/mL to match the reported data.
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
