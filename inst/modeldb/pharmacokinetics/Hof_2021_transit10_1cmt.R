Hof_2021_transit10_1cmt <- function() {
  description <- "Methodology reference. Hypothetical-drug one-compartment PK model with an absorption compartment fed by a cascade of 10 transit compartments (Hof and Bridge 2021 models M1, M2 and Mt), on the drug-amount scale. Dosing into central gives the IV model M1, into depot the oral model M2, and into transit1 the transit model Mt. Author-chosen constants (ke 0.0692 1/h, ka 0.7 1/h, F 1, mean transit time 3 h); no molecule, no patients, no fitted estimates."
  reference <- paste(
    "Hof F, Bridge LJ. Exact solutions and equi-dosing regimen regions for",
    "multi-dose pharmacokinetics models with transit compartments.",
    "J Pharmacokinet Pharmacodyn. 2021;48(1):99.",
    "doi:10.1007/s10928-020-09719-8. PMID 33040255. PMC7979639.",
    "Rate constants of the hypothetical drug from Brocks DR, Mehvar R. Clin Pharmacokinet.",
    "2010;49(7):421-438. doi:10.2165/11531190-000000000-00000."
  )
  vignette <- "Hof_2021_transit_equidosing"
  # Hof 2021 works on drug amounts ('drug level', mg) throughout and gives the
  # hypothetical drug no volume, so the model has no concentration output.
  units <- list(time = "h", dosing = "mg", amount = "mg")
  dosing <- c("transit1", "depot", "central")

  compartmentData <- list(
    transit1 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit7 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit8 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit9 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    transit10 = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    depot = list(analyte = "hypothetical drug", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hypothetical drug", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "None (methodology paper; hypothetical drug with author-chosen rate constants, no patients, no fitted estimates).",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "N/A (analytical and simulation study of equi-dosing regimens; not a fit of any real molecule).",
    dose_range = "Equi-bolus 500 mg every 8 or 12 h, loading doses up to 800 mg, and IV infusions at 41.67 mg/h (Hof 2021 Figs. 3, 4, 7a, 9-11, 13, 21).",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ (not specificDrugs/) because the running example",
      "of Hof 2021 is a hypothetical drug. Its elimination and absorption rate constants are taken",
      "from Brocks and Mehvar 2010; F = 1 throughout."
    ),
    notes = paste(
      "The chain length and the mean transit time are design choices in the paper, not estimates:",
      "Fig. 4 uses n = 3, 20, 60, 100 with MTT = 3 h; Fig. 7a uses n = 10 with MTT = 3 h; Fig. 11a",
      "uses MTT = 4.4 h and Fig. 11b k = 0.45 1/h for several n. This file encodes the Fig. 7a chain",
      "(n = 10, MTT = 3 h, so k = n / MTT = 3.333 1/h). Change lktr to move the mean transit time",
      "of the 10-compartment chain. The therapeutic range used for the equi-dosing regimen regions",
      "is 300-1000 mg on the amount scale (Figs. 9-11, 13, 21)."
    )
  )

  ini({
    lkel <- fixed(log(0.0692)); label("First-order elimination rate constant from central (1/h)") # Hof 2021 Fig. 3 caption 'ke = 0.0692 h^-1 (taken from [10])'; also Figs. 4, 7a, 9-11, 13, 21
    lka <- fixed(log(0.7)); label("Absorption rate constant from the absorption compartment to central (1/h)") # Hof 2021 Fig. 3d caption 'ka = 0.7 h^-1'; also Figs. 4, 7a, 10, 11
    lktr <- fixed(log(10 / 3)); label("Transit rate constant k between successive transit compartments (1/h)") # Hof 2021 Fig. 7a caption 'n = 10 transit compartments with MTT = 3 h'; k = n / MTT (Eq 2.2)
    lfdepot <- fixed(log(1)); label("Bioavailability F applied to the dose (fraction)") # Hof 2021 Figs. 3, 4, 7a captions 'F = 1'
  })

  model({
    kel <- exp(lkel)
    ka <- exp(lka)
    ktr <- exp(lktr)
    fdepot <- exp(lfdepot)

    # Hof 2021 Eq 2.6a-b with n = 10 (model Mt); Table 1 models M1 and M2 are
    # the same equations dosed into central or depot.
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

    # F multiplies the dose wherever it enters (Hof 2021 Eqs 2.3-2.5).
    f(transit1) <- fdepot
    f(depot) <- fdepot
    f(central) <- fdepot
  })
}
