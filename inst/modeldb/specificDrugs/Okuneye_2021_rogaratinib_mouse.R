Okuneye_2021_rogaratinib_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Okuneye 2021 three-compartment oral pharmacokinetic",
    "model of the anti-FGFR3 small-molecule inhibitor rogaratinib, fit to",
    "mouse plasma concentrations after oral administration (data from Nakanishi",
    "2017, reference [25] of the source paper). A gut (depot) compartment feeds",
    "a central (plasma) compartment with first-order absorption rate ka and",
    "bioavailability F; the central compartment exchanges with one peripheral",
    "(tissue) compartment at rates k12 / k21 and is eliminated at rate k. The",
    "published parameterisation is purely in first-order rate constants and",
    "carries NO distribution volume, so the plasma 'concentration' (central",
    "state) is in units proportional to the administered dose rather than an",
    "absolute concentration. Baseline parameters are the 75 mg/kg best-fit",
    "column of Table B-1; the 50 and 25 mg/kg columns are given in the",
    "vignette. This PK model supplies the systemic rogaratinib exposure that",
    "drives the FGFR3 receptor-complex dynamics of the combination model",
    "(paper Appendix C); the FGFR3 / immune tumor model is a separate file",
    "(Okuneye_2021_bladder_fgfr3_qsp_mouse). Deterministic: the source reports",
    "point best-fit values only, with no IIV and no residual-error magnitude,",
    "so no etas and no error model are encoded.",
    sep = " "
  )
  reference <- paste(
    "Okuneye K, Bergman D, Bloodworth JC, Pearson AT, Sweis RF, Jackson TL",
    "(2021). A validated mathematical model of FGFR3-mediated tumor growth",
    "reveals pathways to harness the benefits of combination targeted therapy",
    "and immunotherapy in bladder cancer. Comput Syst Oncol 1(4):e1019.",
    "doi:10.1002/cso2.1019. PMCID: PMC8722426.",
    "Pharmacokinetic model and parameters from Appendix B (Equation B-1 and",
    "Table B-1); plasma data originally from reference [25].",
    sep = " "
  )
  vignette <- "Okuneye_2021_bladder_fgfr3_qsp"

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/kg-equivalent (the published rate-constant fit carries no distribution volume, so plasma concentration is in units proportional to the administered dose)"
  )

  dosing <- "depot"

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "rogaratinib",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rogaratinib",
      units = "mg/kg-equivalent",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "rogaratinib",
      units = "mg/kg-equivalent",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Rogaratinib plasma pharmacokinetics in mice; the fit uses previously",
      "published oral-dosing data (reference [25] of the source paper). The",
      "tumor-bearing mouse model it feeds is subcutaneous MB49-FGFR3(G370C)",
      "bladder carcinoma in female C57BL/6 mice.",
      sep = " "
    ),
    dose_range = "25-75 mg/kg orally (25 mg/kg QD or BID, 50 mg/kg QD, 75 mg/kg QD)",
    notes = paste(
      "Parameters fit by least squares (MATLAB lsqcurvefit with ode15s) to the",
      "analytical central-compartment solution of Equation B-1. Table B-1",
      "reports a separate best-fit parameter set per dose level (75, 50 and",
      "25 mg/kg); this file carries the 75 mg/kg column, the dose used for the",
      "monotherapy, combination and dose-scheduling simulations.",
      sep = " "
    )
  )

  ini({
    # Okuneye 2021 Table B-1, 75 mg/kg best-fit column. Time is in HOURS.
    # Deterministic simulation model: all parameters fixed() (no data, no IIV,
    # no residual error). The model is a rate-constant parameterisation with
    # no volume term, so these are the primary fitted quantities.
    lka     <- fixed(log(0.4815)); label("Absorption rate constant (1/h)")                 # Table B-1, 75 mg/kg: ka = 0.4815 h^-1 (best fit); 50 mg/kg 0.3597, 25 mg/kg 0.4942
    lfdepot <- fixed(log(0.42))  ; label("Oral bioavailability (fraction)")                # Table B-1: F = 0.42, from reference [27]; identical across dose levels
    lk12    <- fixed(log(577.44)); label("Central-to-peripheral (plasma-tissue) transfer rate (1/h)")  # Table B-1, 75 mg/kg: k12 = 577.44 h^-1 (best fit); 50 mg/kg 423.11, 25 mg/kg 47.915
    lk21    <- fixed(log(1.2478)); label("Peripheral-to-central (tissue-plasma) transfer rate (1/h)")  # Table B-1, 75 mg/kg: k21 = 1.2478 h^-1 (best fit); 50 mg/kg 2.6785, 25 mg/kg 0.2864
    lkel    <- fixed(log(193.53)); label("Elimination rate constant (1/h)")                # Table B-1, 75 mg/kg: k = 193.53 h^-1 (best fit); 50 mg/kg 202.95, 25 mg/kg 309.15
  })

  model({
    ka <- exp(lka)
    fdepot <- exp(lfdepot)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- exp(lkel)

    # Equation B-1. Only the bioavailable fraction F of the gut amount reaches
    # the central compartment; F is applied in the central inflow term exactly
    # as the source writes it (not via rxode2 f(depot)), and dose records enter
    # the gut (depot) state in full.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- fdepot * ka * depot - k12 * central + k21 * peripheral1 -
      kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Central-compartment plasma level (no distribution volume in the source
    # parameterisation; units proportional to the administered dose).
    Cc <- central
  })
}
