Gomeni_2020_indomethacin_sr <- function() {
  description <- paste(
    "Two-compartment PK model for oral sustained-release (SR) indomethacin 75 mg in",
    "adults, fitted to digitised mean concentrations after a single dose, with an",
    "absorption lag time, first-order absorption from a depot and first-order",
    "elimination. Parameterised as apparent central volume V/F and the rate",
    "constants ka, kel, k12 and k21. Fitted to mean data, so it carries no",
    "between-subject variability. Used by the authors to compute the time per day",
    "above the effective antiviral concentration for 75 mg once- and twice-a-day",
    "regimens."
  )
  reference <- paste(
    "Gomeni R, Xu T, Gao X, Bressolle-Gomeni F. Model based approach for estimating",
    "the dosage regimen of indomethacin a potential antiviral treatment of patients",
    "infected with SARS CoV-2. J Pharmacokinet Pharmacodyn. 2020;47(3):189-198.",
    "doi:10.1007/s10928-020-09690-4. Parameter estimates: Table 2 ('Human-SR'",
    "column). Source PK data: Yeh KC. Am J Med. 1985;79(4C):3-12",
    "(doi:10.1016/0002-9343(85)90510-8)."
  )
  vignette <- "Gomeni_2020_indomethacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "indomethacin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    disease_state = "Not stated in Gomeni 2020 (subjects of the Yeh 1985 SR indomethacin study)",
    dose_range = "Single oral 75 mg dose of the SR formulation (25 mg immediate release plus 50 mg delayed release)",
    notes = paste(
      "Fitted in NONMEM 7.4 to the mean concentration-time profile digitised from",
      "Yeh 1985 (sampling up to 12 h post-dose). Age, weight and sex are not",
      "reported in Gomeni 2020."
    )
  )

  ini({
    # Table 2, 'Human-SR' column. All estimates had a standard error < 0.001
    # (Table 2 footnote), reflecting the fit to mean data.
    lka <- log(0.561)
    label("First-order absorption rate constant (1/h)") # Table 2: ka = 0.561 1/h (Human-SR)
    lvc <- log(15.10)
    label("Apparent central volume of distribution, V/F (L)") # Table 2: V/F = 15.10 L (Human-SR)
    lkel <- log(0.05)
    label("Elimination rate constant from the central compartment (1/h)") # Table 2: kel = 0.05 1/h (Human-SR)
    lk12 <- log(0.52)
    label("Central-to-peripheral rate constant (1/h)") # Table 2: k12 = 0.52 1/h (Human-SR)
    lk21 <- log(0.01)
    label("Peripheral-to-central rate constant (1/h)") # Table 2: k21 = 0.01 1/h (Human-SR)
    ltlag <- log(0.29)
    label("Absorption lag time (h)") # Table 2: Lag time = 0.29 h (Human-SR)

    # Combined additive + proportional residual error; the additive component
    # was held at zero (Table 2 '0#', footnote '#fixed value').
    addSd <- fixed(0)
    label("Additive residual error SD (mg/L)") # Table 2: Add = 0, fixed (Human-SR)
    propSd <- 0.10
    label("Proportional residual error SD (fraction)") # Table 2: Prop = 0.10 (Human-SR)
  })
  model({
    ka <- exp(lka)
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    tlag <- exp(ltlag)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
