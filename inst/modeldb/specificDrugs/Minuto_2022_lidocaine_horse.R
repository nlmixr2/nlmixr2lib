Minuto_2022_lidocaine_horse <- function() {
  description <- paste(
    "Veterinary (horse). Two-compartment linear intravenous pharmacokinetic",
    "model for lidocaine in healthy adult horses following a single 1.3 mg/kg",
    "(1300 ug/kg) 10-minute intravenous infusion (Minuto 2022). Individual",
    "plasma concentration-time profiles (n = 5 horses) were fitted in Phoenix",
    "WinNonlin v8.3 using a two-compartment model (Ct = A*exp(-alpha*t) +",
    "B*exp(-beta*t); Equation 3) and summarized as arithmetic means +/- SD",
    "(Table 3). Parameters are normalized to body weight: central volume Vc in",
    "L/kg, micro-rate constants K10 (kel), K12 and K21 in 1/h, doses in ug/kg,",
    "and plasma concentrations in ug/L. Because the authors fitted each horse",
    "individually rather than via nonlinear mixed-effects modeling, no",
    "between-subject variability (eta) or residual-error parameters are",
    "reported; proportional residual error is fixed at zero. Nebulized",
    "lidocaine (1.0 mg/kg, n = 6 horses) was evaluated by non-compartmental",
    "analysis only (Table 4) and is not encoded as a compartmental absorption",
    "model."
  )
  reference <- paste(
    "Minuto J, Bedenice D, Ceresia M, Zaghloul I, Bohlke M, Mazan MR (2022).",
    "Clinical effects and pharmacokinetics of nebulized lidocaine in healthy",
    "horses. Front Vet Sci. 9:984108. doi:10.3389/fvets.2022.984108"
  )
  vignette <- "Minuto_2022_lidocaine_horse"
  units <- list(time = "h", dosing = "ug/kg", concentration = "ug/L")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "lidocaine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "lidocaine",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "horse (adult; Quarter Horse, Standardbred, Paint Horse, Morgan)",
    n_subjects = 5L,
    n_studies = 1L,
    age_median = "19 years (IQR 13 years; overall study cohort, n = 10)",
    weight_mean = "495 +/- 59 kg (overall study cohort, n = 10)",
    sex_female_pct = 50,
    disease_state = paste(
      "healthy adult horses (normal physical examination and serum amyloid A,",
      "no history of lower airway disease within 6 months)"
    ),
    dose_range = "1.3 mg/kg (1300 ug/kg) single intravenous infusion over 10 min",
    regions = "United States (North Grafton, MA)",
    notes = paste(
      "Minuto 2022 Methods (Experimental design, Pharmacokinetics) and Results",
      "(Horses): 10 healthy client- and university-owned adult horses (5 mares,",
      "5 geldings; 5 Quarter Horses, 2 Standardbreds, 2 Paint Horses, 1 Morgan)",
      "enrolled overall, with 6 completing each of 4 experimental arms and 5",
      "completing the intravenous lidocaine pharmacokinetic arm (at least",
      "1-week washout after prior lidocaine administration). Jugular venous",
      "EDTA plasma samples were collected at -10 min (pre-infusion), 0 (end of",
      "10-min infusion), 5, 10, 15, 20, 30, 45, 60 min and 2, 3, 4, 6, 8, 10,",
      "and 12 h post-infusion and assayed by HPLC-MS/MS (LLOQ 2 ng/mL, LOD",
      "0.5 ng/mL). Individual IV profiles were fitted to a two-compartment",
      "model in Phoenix WinNonlin v8.3 (Table 3). Nebulized lidocaine",
      "(1.0 mg/kg via Flexineb mask, n = 6; adjusted administered dose",
      "0.64 +/- 0.19 mg/kg after mask condensate loss) was analyzed by NCA",
      "only (Table 4)."
    )
  )

  ini({
    # Arithmetic means of individual two-compartment fits in Phoenix WinNonlin
    # v8.3 (n = 5 horses; Table 3). No population mixed-effects variances (IIV)
    # were estimated, so no eta terms are included.
    lvc <- log(1.01); label("Central volume of distribution (L/kg)")  # Table 3: Vc = 1.01 +/- 0.31 L/kg (mean +/- SD, n = 5)
    lkel <- log(2.54); label("Elimination rate constant from central compartment (1/h)")  # Table 3: K10 = 2.54 +/- 0.56 /h (mean +/- SD, n = 5)
    lk12 <- log(0.29); label("Transfer rate constant central to peripheral1 (1/h)")  # Table 3: K12 = 0.29 +/- 0.09 /h (mean +/- SD, n = 5)
    lk21 <- log(0.29); label("Transfer rate constant peripheral1 to central (1/h)")  # Table 3: K21 = 0.29 +/- 0.04 /h (mean +/- SD, n = 5)

    # Residual error: not reported for individual WinNonlin fits.
    propSd <- fixed(0); label("Proportional residual error; not reported (fraction)")  # Not reported: individual Phoenix WinNonlin v8.3 fits (n = 5); no residual-error SD published
  })

  model({
    # 1. Structural parameters (typical values from Table 3 means)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # 2. Two-compartment ODE system (Equation 3, Table 3)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Observation and residual error (ug/kg divided by L/kg gives ug/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
