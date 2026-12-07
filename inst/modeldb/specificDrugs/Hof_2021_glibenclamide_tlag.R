Hof_2021_glibenclamide_tlag <- function() {
  description <- "Single-subject deterministic PK model for oral glibenclamide (glyburide): one-compartment model with first-order absorption after a pure absorption lag time (the time-lag comparator of Hof and Bridge 2021). Least-squares fit to the same single 3.5 mg dose profile digitised from Savic 2007 as Hof_2021_glibenclamide; no between-subject variability."
  reference <- paste(
    "Hof F, Bridge LJ. Exact solutions and equi-dosing regimen regions for",
    "multi-dose pharmacokinetics models with transit compartments.",
    "J Pharmacokinet Pharmacodyn. 2021;48(1):99.",
    "doi:10.1007/s10928-020-09719-8. PMID 33040255. PMC7979639.",
    "Data digitised from Savic RM, Jonker DM, Kerbusch T, Karlsson MO.",
    "J Pharmacokinet Pharmacodyn. 2007;34(5):711-726. doi:10.1007/s10928-007-9066-0."
  )
  vignette <- "Hof_2021_transit_equidosing"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "glibenclamide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    disease_state = "Not reported by Hof 2021; the single-dose glibenclamide profile is one individual from the data set of Savic 2007.",
    dose_range = "Single 3.5 mg oral dose (Hof 2021 Fig. 5 caption).",
    regions = "Not reported.",
    notes = paste(
      "Individual-level least-squares fit, not a population model, of the same 19 digitised",
      "points as Hof_2021_glibenclamide (Fig. 5c). The lag model fits worse than the",
      "10-transit-compartment model: sum of squared errors 0.38 mg^2 against 0.059 mg^2."
    )
  )

  ini({
    lka <- log(5.67); label("Absorption rate constant (1/h)") # Hof 2021 Fig. 5 caption, time-lag model 'ka = 5.67 h^-1'
    lkel <- log(0.92); label("First-order elimination rate constant from central (1/h)") # Hof 2021 Fig. 5 caption, time-lag model 'ke = 0.92 h^-1'
    ltlag <- log(0.78); label("Absorption lag time before the dose enters the absorption compartment (h)") # Hof 2021 Fig. 5 caption, time-lag model 'tlag = 0.78 h'
    lfdepot <- log(0.63); label("Bioavailability F (fraction)") # Hof 2021 Fig. 5 caption, time-lag model 'F = 0.63'
    lvc <- fixed(log(3.79)); label("Central volume used to convert concentration to amount (L)") # Hof 2021 Fig. 5 caption 'volume of distribution of 3.79l [44]' (taken from Savic 2007, not estimated by Hof)

    # Derived, not printed: sigma = sqrt(SSE / (N - p)) on the amount scale,
    # SSE = 0.38 mg^2 (Fig. 5 caption, time-lag model), N = 19 points
    # (Fig. 5c), p = 4 (ka, ke, tlag, F) -> 0.15916 mg; / 3.79 L for mg/L.
    addSd <- fixed(0.041996); label("Additive residual SD on Cc; derived from the printed sum of squared errors (mg/L)")
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)
    vc <- exp(lvc)

    # Hof 2021 Table 1 model M2 with the dose delayed by tlag ('pure delay to
    # absorption compartment', Fig. 4 caption).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag
    f(depot) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
