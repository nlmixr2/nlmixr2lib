Hof_2021_glibenclamide_subject2 <- function() {
  description <- "Single-subject deterministic PK model for oral glibenclamide (glyburide): a cascade of 10 transit compartments, an absorption compartment and a central compartment with first-order elimination (Hof and Bridge 2021 model Mt). Least-squares fit to a second individual's single 3.5 mg dose profile digitised from Savic 2007 (Hof 2021 Fig. 7c); no between-subject variability and no residual error (the fit's sum of squared errors is not reported)."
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

  # Doses enter the first transit compartment (Hof 2021 Eq 2.6b-c, input g1
  # into a1). `depot` is the absorption compartment a_b that the last transit
  # compartment empties into, and it empties into `central` at ka.
  dosing <- "transit1"

  compartmentData <- list(
    transit1 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit8 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit9 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    transit10 = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    depot = list(analyte = "glibenclamide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "glibenclamide", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    disease_state = "Not reported by Hof 2021; the single-dose glibenclamide profile is one individual from the data set of Savic 2007.",
    dose_range = "Single 3.5 mg oral dose (Hof 2021 Fig. 7 caption, panel c).",
    regions = "Not reported.",
    notes = paste(
      "Individual-level least-squares fit, not a population model, for a different individual",
      "from the Savic 2007 glibenclamide data than Hof_2021_glibenclamide, by the same method",
      "(Fig. 5 description: MATLAB fminsearch on the unweighted sum of squared errors on the",
      "amount scale, amount = concentration x 3.79 L). n = 10 gave the best fit (Fig. 7c",
      "caption). The sum of squared errors of this fit is not printed."
    )
  )

  ini({
    lktr <- log(17.59); label("Transit rate constant k between successive transit compartments (1/h)") # Hof 2021 Fig. 7 caption, panel c, n = 10 best fit 'k = 17.59 h^-1'
    lka <- log(0.87); label("Absorption rate constant from the absorption compartment to central (1/h)") # Hof 2021 Fig. 7 caption, panel c 'ka = 0.87 h^-1'
    lkel <- log(0.48); label("First-order elimination rate constant from central (1/h)") # Hof 2021 Fig. 7 caption, panel c 'ke = 0.48 h^-1'
    lfdepot <- log(0.37); label("Bioavailability F applied to the dose entering the first transit compartment (fraction)") # Hof 2021 Fig. 7 caption, panel c 'F = 0.37'
    lvc <- fixed(log(3.79)); label("Central volume used to convert concentration to amount (L)") # Hof 2021 Fig. 5 caption 'volume of distribution of 3.79l [44]' (taken from Savic 2007, not estimated by Hof)
  })

  model({
    ktr <- exp(lktr)
    ka <- exp(lka)
    kel <- exp(lkel)
    fdepot <- exp(lfdepot)
    vc <- exp(lvc)

    # Hof 2021 Eq 2.6a-b: n = 10 transit compartments a1..a10 with common rate
    # k, absorption compartment a_b, central a_c. Mean transit time n / k.
    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7
    d/dt(transit8) <- ktr * transit7 - ktr * transit8
    d/dt(transit9) <- ktr * transit8 - ktr * transit9
    d/dt(transit10) <- ktr * transit9 - ktr * transit10
    d/dt(depot) <- ktr * transit10 - ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Hof 2021 section 'Model assumptions': F scales the dose entering the
    # first compartment of the cascade (input F x dose).
    f(transit1) <- fdepot

    # Hof 2021 does not report the residual error of this fit, so the model
    # carries no error model.
    Cc <- central / vc
  })
}
