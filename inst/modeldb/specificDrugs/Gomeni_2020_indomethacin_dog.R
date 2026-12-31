Gomeni_2020_indomethacin_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment PK model for oral immediate-release",
    "indomethacin fitted to digitised mean concentrations after a single 25 mg dose,",
    "with an absorption lag time followed by zero-order input of duration D1 directly",
    "into the central compartment and first-order elimination. Parameterised as",
    "apparent central volume V/F and the rate constants kel, k12 and k21. Fitted to",
    "mean data, so it carries no between-animal variability. Used by the authors to",
    "derive the 2.5 h/day that the 1 mg/kg/day dog regimen spends above the",
    "0.358 mg/L effective concentration (the in vitro SARS-CoV-2 IC50)."
  )
  reference <- paste(
    "Gomeni R, Xu T, Gao X, Bressolle-Gomeni F. Model based approach for estimating",
    "the dosage regimen of indomethacin a potential antiviral treatment of patients",
    "infected with SARS CoV-2. J Pharmacokinet Pharmacodyn. 2020;47(3):189-198.",
    "doi:10.1007/s10928-020-09690-4. Parameter estimates: Table 2 ('Dog' column).",
    "Source PK data: Ji C et al. J Drug Target. 2007;15(2):123-131",
    "(doi:10.1080/10611860601143727)."
  )
  vignette <- "Gomeni_2020_indomethacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "indomethacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "8-10 kg",
    disease_state = "Healthy animals (PK study); the derived exposure was applied to canine coronavirus (CCoV)-infected dogs dosed at 1 mg/kg/day (mean weight 8.5 kg)",
    dose_range = "Single oral 25 mg dose of uncoated indomethacin pellets",
    notes = paste(
      "Fitted in NONMEM 7.4 to the mean concentration-time profile digitised from",
      "Ji et al. 2007 (samples at 0.333, 0.667, 1, 1.5, 2-4, 6, 8, 10 and 12 h).",
      "The number of dogs in the source study is not stated in Gomeni 2020."
    )
  )

  ini({
    # Table 2, 'Dog' column. All estimates had a standard error < 0.001 (Table 2
    # footnote), reflecting the fit to mean data.
    ld1 <- log(1.36)
    label("Duration of zero-order input into the central compartment, D1 (h)") # Table 2: D1 = 1.36 h (Dog)
    lvc <- log(3.79)
    label("Apparent central volume of distribution, V/F (L)") # Table 2: V/F = 3.79 L (Dog)
    lkel <- log(0.77)
    label("Elimination rate constant from the central compartment (1/h)") # Table 2: kel = 0.77 1/h (Dog)
    lk12 <- log(0.21)
    label("Central-to-peripheral rate constant (1/h)") # Table 2: k12 = 0.21 1/h (Dog)
    lk21 <- log(0.41)
    label("Peripheral-to-central rate constant (1/h)") # Table 2: k21 = 0.41 1/h (Dog)
    ltlag <- log(0.16)
    label("Absorption lag time (h)") # Table 2: Lag time = 0.16 h (Dog)

    # Combined additive + proportional residual error; Table 2 footnote defines
    # both as standard deviations.
    addSd <- 0.02
    label("Additive residual error SD (mg/L)") # Table 2: Add = 0.02 (Dog)
    propSd <- 0.10
    label("Proportional residual error SD (fraction)") # Table 2: Prop = 0.10 (Dog)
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
