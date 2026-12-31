Karvaly_2021_atorvastatin_plusMetabolites <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption for the",
    "SUM of the serum concentrations of atorvastatin, atorvastatin lactone,",
    "2-hydroxyatorvastatin, 2-hydroxyatorvastatin lactone, 4-hydroxyatorvastatin",
    "and 4-hydroxyatorvastatin lactone (ATR+MET), modelled as one molar analyte,",
    "after oral atorvastatin (Atoris film-coated tablets) in",
    "39 Hungarian cardiology outpatients treated for hyperlipidaemia. Fitted",
    "nonparametrically (Pmetrics NPAG, 19 support points); the typical values",
    "are the paper's population medians of Ka, Ke and V/F, with oral",
    "bioavailability fixed at 0.125 so that V = 0.125 * V/F. The NPAG joint",
    "density is multimodal and is approximated here by independent log-normal",
    "etas whose variances were computed from the support-point marginals",
    "digitised from Figure 3H. Residual error is the Pmetrics lambda model on",
    "the published assay-SD polynomial. No covariates were retained. Sibling",
    "file Karvaly_2021_atorvastatin_acidLactone carries the model of the summed",
    "atorvastatin acid and lactone concentrations alone.",
    sep = " "
  )
  reference <- paste(
    "Karvaly GB, Karadi I, Vincze I, Neely MN, Trojnar E, Prohaszka Z,",
    "Imreh E, Vasarhelyi B, Zsary A. A pharmacokinetics-based approach to the",
    "monitoring of patient adherence to atorvastatin therapy. Pharmacol Res",
    "Perspect. 2021;9(5):e00856. doi:10.1002/prp2.856.",
    sep = " "
  )
  vignette <- "Karvaly_2021_atorvastatin"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "atorvastatin",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = paste(
        "atorvastatin + atorvastatin lactone + 2- and 4-hydroxyatorvastatin",
        "(acid and lactone forms; summed molar amount)"
      ),
      units = "umol",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 128L,
    age_range = "29-88 years",
    age_median = "75 years",
    bmi_range = "17.1-44.1 kg/m^2",
    bmi_median = "28.4 kg/m^2",
    disease_state = paste(
      "Adults prescribed atorvastatin for hyperlipidaemia at a cardiology",
      "unit; 29 took their first dose at the visit and 10 had a history of",
      "atorvastatin treatment",
      sep = " "
    ),
    dose_range = "Atorvastatin 20 mg (n = 28) or 40 mg (n = 11) orally, single witnessed dose",
    regions = "Hungary (Semmelweis University, Budapest)",
    notes = paste(
      "Model training set of Karvaly 2021 Table 1 (median serum creatinine",
      "102 umol/L, LDL-C 2.28 mmol/L). Serum sampled before the witnessed",
      "dose and at 2, 4 and 6 h after it. Sex distribution is not reported.",
      "A separate adherence-testing set of 26 patients on chronic therapy was",
      "not used for fitting.",
      sep = " "
    )
  )

  ini({
    # Structural parameters. Table 2 reports the population medians of the
    # NPAG density; for a log-normal the median is exp(mu), so log(median).
    lka <- log(1.12)
    label("Absorption rate constant Ka (1/h)")
    # Table 2, ATR+MET column, 'Median Ka (range, 1/h)' = 1.12 (0.048-4.00).
    lkel <- log(0.110)
    label("Elimination rate constant Ke (1/h)")
    # Table 2, ATR+MET column, 'Median Ke (range, 1/h)' = 0.110 (0.063-0.357).
    lvc <- log(27.5)
    label("Volume of distribution V, apparent V/F = V / 0.125 (L)")
    # Table 2, ATR+MET column, 'Median V/F (range, L)' = 220 (57.3-589);
    # V = 220 * 0.125 = 27.5 L, since Methods state 'The apparent volume of
    # distribution was calculated as V/F, equal to V/0.125' and the fitted
    # parameter is V (Supporting Information 2B #Pri 'V, 5, 80').
    lfdepot <- fixed(log(0.125))
    label("Oral bioavailability F (fraction)")
    # Methods, Pharmacokinetic modeling: 'F was included as a fixed effect
    # (F = 0.125)'; Supporting Information 2B #Pri 'FA1, 0.125!' (fixed).

    # Between-subject variability. The paper reports no CV%; these are the
    # probability-weighted variances of log(parameter) over the support-point
    # marginals digitised from Figure 3H (see the vignette, Source trace).
    etalka ~ 0.788
    # Figure 3H Ka marginal, digitised: var(log Ka) = 0.788.
    etalkel ~ 0.351
    # Figure 3H Ke marginal, digitised: var(log Ke) = 0.351.
    etalvc ~ 0.521
    # Figure 3H V marginal, digitised: var(log V) = 0.521.

    # Residual error: Pmetrics lambda model. Supporting Information 2B #Err:
    # 'L=0.01' and '0.0000386, 0.03321, 0, 0!'; Methods: 'S.D. = 3.86 x 10-5 +
    # 3.32 x 10-2 x concentration ... for ATR+MET' and 'lambda (set to 0.01
    # in both models)'. All three are stated constants, hence fixed().
    addSd <- fixed(0.0000386)
    label("Assay-error polynomial intercept C0 (umol/L)")
    # Methods, Laboratory procedures; Supporting Information 2B #Err C0.
    propSd <- fixed(0.03321)
    label("Assay-error polynomial slope C1 (fraction)")
    # Methods, Laboratory procedures; Supporting Information 2B #Err C1.
    lambda_sd <- fixed(0.01)
    label("Pmetrics lambda additive process noise (umol/L)")
    # Methods, Pharmacokinetic modeling, lambda set to 0.01; SI 2B #Err 'L=0.01'.
  })
  model({
    # Individual parameters (Pmetrics #Pri Ka, Ke, V; FA1 fixed).
    ka <- exp(lka + etalka)
    kel <- exp(lkel + etalkel)
    vc <- exp(lvc + etalvc)

    # One-compartment model with first-order absorption (Pmetrics built-in
    # model for primary parameters Ka, Ke, V; doses enter X(1) = depot).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    # Observation: Supporting Information 2B #Out 'Y(1) = X(2)/V', summed
    # ATR+MET serum concentration in umol/L. Pmetrics lambda error:
    # SD = sqrt((C0 + C1 * Y)^2 + lambda^2).
    Cc <- central / vc
    sdCc <- sqrt((addSd + propSd * Cc)^2 + lambda_sd^2)
    Cc ~ add(sdCc)
  })
}
