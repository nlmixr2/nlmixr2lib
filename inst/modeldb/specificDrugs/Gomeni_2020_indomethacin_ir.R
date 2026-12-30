Gomeni_2020_indomethacin_ir <- function() {
  description <- paste(
    "Two-compartment PK model for oral immediate-release (IR) indomethacin in",
    "adults, fitted to digitised mean concentrations after single 25, 50, 75 and",
    "100 mg doses, with an absorption lag time followed by zero-order input of",
    "duration D1 directly into the central compartment and first-order elimination.",
    "Parameterised as apparent central volume V/F and the rate constants kel, k12",
    "and k21. Fitted to mean data, so it carries no between-subject variability.",
    "Used by the authors to compute the time per day above the effective",
    "antiviral concentration for 25 mg and 50 mg three-times-a-day and 25 mg",
    "four-times-a-day regimens."
  )
  reference <- paste(
    "Gomeni R, Xu T, Gao X, Bressolle-Gomeni F. Model based approach for estimating",
    "the dosage regimen of indomethacin a potential antiviral treatment of patients",
    "infected with SARS CoV-2. J Pharmacokinet Pharmacodyn. 2020;47(3):189-198.",
    "doi:10.1007/s10928-020-09690-4. Parameter estimates: Table 2 ('Human-IR'",
    "column). Source PK data: Emori HW et al. Ann Rheum Dis. 1976;35(4):333-338",
    "(doi:10.1136/ard.35.4.333)."
  )
  vignette <- "Gomeni_2020_indomethacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    disease_state = "Healthy volunteers (25-75 mg, n = 8; 100 mg, n = 4) and patients with rheumatoid arthritis (100 mg, n = 4)",
    dose_range = "Single oral IR doses of 25, 50, 75 and 100 mg",
    notes = paste(
      "Fitted in NONMEM 7.4 to mean concentration-time profiles digitised from",
      "Emori et al. 1976 (sampling up to 7.5 h post-dose). The source study",
      "reported no major PK differences between healthy subjects and patients.",
      "Age, weight and sex are not reported in Gomeni 2020."
    )
  )

  ini({
    # Table 2, 'Human-IR' column. All estimates had a standard error < 0.001
    # (Table 2 footnote), reflecting the fit to mean data.
    ld1 <- log(0.965)
    label("Duration of zero-order input into the central compartment, D1 (h)") # Table 2: D1 = 0.965 h (Human-IR)
    lvc <- log(11.90)
    label("Apparent central volume of distribution, V/F (L)") # Table 2: V/F = 11.90 L (Human-IR)
    lkel <- log(0.51)
    label("Elimination rate constant from the central compartment (1/h)") # Table 2: kel = 0.51 1/h (Human-IR)
    lk12 <- log(0.35)
    label("Central-to-peripheral rate constant (1/h)") # Table 2: k12 = 0.35 1/h (Human-IR)
    lk21 <- log(0.56)
    label("Peripheral-to-central rate constant (1/h)") # Table 2: k21 = 0.56 1/h (Human-IR)
    ltlag <- log(0.08)
    label("Absorption lag time (h)") # Table 2: Lag time = 0.08 h (Human-IR)

    # Combined additive + proportional residual error; Table 2 footnote defines
    # both as standard deviations.
    addSd <- 0.03
    label("Additive residual error SD (mg/L)") # Table 2: Add = 0.03 (Human-IR)
    propSd <- 0.10
    label("Proportional residual error SD (fraction)") # Table 2: Prop = 0.10 (Human-IR)
  })
  model({
    d1 <- exp(ld1)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    tlag <- exp(ltlag)

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Immediate-release input: lag time, then zero-order release of duration D1
    # straight into the central compartment (dose records need rate = -2).
    alag(central) <- tlag
    dur(central) <- d1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
