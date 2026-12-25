Li_2018_paclitaxel_nab_mouse <- function() {
  description <- paste(
    "Preclinical (mouse, CD-1 IGS). Two-compartment population PK of",
    "paclitaxel delivered as nanoparticle albumin-bound paclitaxel",
    "(nab-paclitaxel, Abraxane) after a single 10 mg/kg IV bolus (Li 2018,",
    "Table 1). Linear disposition: central and peripheral compartments with",
    "linear intercompartmental clearance Q and linear blood clearance CL from",
    "the central compartment. Parameters are body-weight-normalised (volumes",
    "in L/kg, clearances in L/h/kg), so compartment amounts are expressed per",
    "kilogram of body weight and the plasma observation Cc is in ng/mL",
    "(ug/L). The companion KoEL-paclitaxel fit is",
    "Li_2018_paclitaxel_koel_mouse; both share this structure and were fitted",
    "to separate single-formulation cohorts. Relative to KoEL-paclitaxel,",
    "nab-paclitaxel shows larger volumes (V1, V2) and a higher distribution",
    "clearance Q, consistent with more extensive tissue distribution; but the",
    "blood clearance CL still exceeds Q, so in mice elimination continues to",
    "dominate the rapid decline in plasma paclitaxel. No interindividual or",
    "residual variability is reported (destructive sampling, n = 3 mice per",
    "time point), so no etas are declared and the residual SD is fixed(0);",
    "see the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Li YF, Zhang C, Zhou S, He M, Zhang H, Chen N, Li F, Luan X, Pai M,",
    "Yuan H, Sun D, Li Y. (2018). Species difference in paclitaxel disposition",
    "correlated with poor pharmacological efficacy translation from mice to",
    "humans. Clinical Pharmacology: Advances and Applications 10:165-174.",
    "doi:10.2147/CPAA.S185449. Mouse PK parameters from Table 1",
    "(nab-paclitaxel column); study design from Methods ('Animal experiments',",
    "'Mouse PK model development').",
    sep = " "
  )
  vignette <- "Li_2018_paclitaxel_mouse"
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")
  dosing <- "central"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Amounts are per kilogram of body weight because the
  # dose (mg/kg) and the fitted volumes (L/kg) are both weight-normalised; the
  # concentration unit is then ug/L = ng/mL (Table 1 units; Figure 1).
  compartmentData <- list(
    central = list(analyte = "paclitaxel", units = "ug/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "paclitaxel", units = "ug/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1 IGS)",
    n_subjects = 42L,
    n_studies = 1L,
    age_range = "6-8 weeks",
    disease_state = "non-tumour-bearing (plasma PK cohort)",
    dose_range = "Single 10 mg/kg IV bolus of nab-paclitaxel (Abraxane)",
    notes = paste(
      "Destructive sampling: 3 mice euthanised at each of 14 time points",
      "(0, 0.08, 0.17, 0.25, 0.5, 0.75, 1, 2, 4, 7, 16, 24, 48, 72 h), so",
      "n = 42 observations drive a naive-pooled-style population fit. Plasma",
      "paclitaxel measured by LC-MS/MS (LLOQ 5 ng/mL); below LLOQ after 7 h.",
      "NONMEM 7.2, FOCE-I, natural-log-transformed concentrations."
    )
  )

  ini({
    # Structural PK, estimated (Li 2018 Table 1, nab-paclitaxel column).
    # No RSE / uncertainty reported for any parameter.
    lvc <- log(3.03)
    label("Central volume of distribution V1 (L/kg)") # Table 1: V1 = 3.03 L/kg
    lvp <- log(3.57)
    label("Peripheral volume of distribution V2 (L/kg)") # Table 1: V2 = 3.57 L/kg
    lq <- log(1.93)
    label("Intercompartmental clearance Q (L/h/kg)") # Table 1: Q = 1.93 L/h/kg
    lcl <- log(3.9)
    label("Blood clearance CL (L/h/kg)") # Table 1: CL = 3.9 L/h/kg

    # Residual error. Methods state an exponential (log) residual error
    # structure for the mouse model, but Table 1 reports no value and no IIV
    # (destructive sampling), so the residual SD is fixed at zero per the
    # standing policy for unreported RUV; see the vignette Errata.
    expSd <- fixed(0)
    label("Residual SD on the log concentration scale; ZERO - not reported in source (unitless)")
  })

  model({
    # Individual parameters. No between-subject variability is reported for the
    # destructive-sampling mouse cohort, so no etas are declared.
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl <- exp(lcl)

    # Micro-constants from the clearance parameterisation.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV disposition; dose enters central as a bolus.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Plasma paclitaxel: amount (ug/kg) / volume (L/kg) = ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
