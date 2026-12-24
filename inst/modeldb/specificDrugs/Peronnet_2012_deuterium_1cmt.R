Peronnet_2012_deuterium_1cmt <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model with first-order absorption and",
    "first-order elimination for ingested water labeled with deuterium oxide",
    "(D2O) in healthy young adult males (Group 2, n = 21 of 36, 58%, whose",
    "plasma D/H peaked later and decayed mono-exponentially; Peronnet 2012).",
    "Subjects were fitted individually in WinNonlin v5.2 and summarized as",
    "mean +/- SD (Table 2); typical values are the Table 2 means with ka",
    "converted from 1/min to 1/day (x 1440). Doses are grams of D2O and Cc",
    "is plasma D/H enrichment above baseline in ppm, incorporating the 1.04",
    "non-aqueous hydrogen exchange factor (Racette 1994) used when correcting",
    "TBW and Clw. No population IIV or residual-error magnitude was estimated",
    "by the two-stage analysis; proportional residual SD is fixed at zero.",
    "Companion two-compartment model for Group 1 (n = 15, 42%):",
    "Peronnet_2012_deuterium_2cmt.",
    sep = " "
  )
  reference <- paste(
    "Peronnet F, Mignault D, du Souich P, Vergne S, Le Bellego L, Jimenez L,",
    "Rabasa-Lhoret R. Pharmacokinetic analysis of absorption, distribution",
    "and disappearance of ingested water labeled with D2O in humans.",
    "Eur J Appl Physiol. 2012;112(6):2213-2222.",
    "doi:10.1007/s00421-011-2194-7.",
    sep = " "
  )
  vignette <- "Peronnet_2012_deuterium"
  units <- list(time = "day", dosing = "g", concentration = "ppm")

  compartmentData <- list(
    depot = list(
      analyte = "deuterium oxide",
      units = "g",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "deuterium oxide",
      units = "g",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    age_mean = "25.4 +/- 4.0 years (full cohort, n = 36)",
    weight_mean = "74.6 +/- 7.6 kg (Group 2, n = 21); 76.9 +/- 8.6 kg (full cohort, n = 36)",
    lean_body_mass_mean = "62.7 +/- 6.2 kg (Group 2, n = 21); 64.0 +/- 7.1 kg (full cohort, n = 36)",
    height_mean = "1.80 +/- 0.07 m (full cohort, n = 36)",
    bmi_mean = "23.3 +/- 2.0 kg/m^2 (full cohort, n = 36)",
    sex_female_pct = 0,
    disease_state = "healthy young lean adult male volunteers with normal renal function (CrCl 110 +/- 3 mL/min)",
    dose_range = "Single oral dose of 300 mL low-mineral water (<20 mOsm/kg) labeled with D2O at 0.10 g/kg LBM (actual mean 6.54 +/- 0.76 g or 0.327 +/- 0.038 mol across n = 36)",
    regions = "Canada (Institut de recherches cliniques de Montreal)",
    notes = paste(
      "Table 1 (full cohort demographics, n = 36) and Table 2 (Group 2 body",
      "mass and LBM, n = 21, 58% of subjects). Six commercial low-mineral",
      "waters (n = 6 each) showed no significant differences (Kruskal-Wallis",
      "P > 0.05) and were pooled. Blood was sampled at 0, 5, 10, 15, 20, 30",
      "and 60 min (plasma and blood cell D/H) and morning urine on days 1, 3,",
      "5, 7 and 9. Baseline D/H was 148.8 +/- 0.9 ppm in plasma and 149.0 +/-",
      "1.0 ppm in urine (range 147-154 ppm).",
      sep = " "
    )
  )

  ini({
    # Table 2, Group 2 (1-CM, n = 21): arithmetic means of individual
    # WinNonlin v5.2 one-compartment oral fits (no population mixed-effects
    # model). Absorption rate ka is converted from 1/min to 1/day (x 1440).
    lka <- log(104.112)
    label("First-order water absorption rate constant ka (1/day)") # Table 2, Group 2 1-CM: ka = 0.0723 +/- 0.0401 1/min x 1440 min/day = 104.112 1/day

    lcl <- log(4.67)
    label("Water clearance Clw from the body water pool (L/day)") # Table 2, Group 2 1-CM: Clw = 4.67 +/- 0.72 L/day (corrected for non-aqueous H exchange)

    lvc <- log(45.7)
    label("Total body water volume of distribution TBW (L)") # Table 2, Group 2 1-CM: TBW = 45.7 +/- 3.1 L (corrected for non-aqueous H exchange)

    # Residual error magnitude was not reported for the individual WinNonlin
    # fits; set to zero per standing policy for unreported residual error.
    propSd <- fixed(0)
    label("Proportional residual error on excess plasma D/H; not reported (fraction)") # Methods 'Kinetics of ingested water': residual error not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    # First-order oral absorption and first-order elimination from the body
    # water pool (Methods, 'Kinetics of ingested water').
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Convert g D2O per L of total body water (TBW) to excess plasma D/H
    # above baseline in ppm:
    #   1 g D2O = (1 / 20.0276) mol D2O; 1 L H2O = (1000 / 18.0153) mol H2O;
    #   Racette et al. (1994) non-aqueous hydrogen exchange factor = 1.04
    #   (deuterium dilution space = 1.04 * TBW; Methods 'Kinetics of ingested water').
    Cc <- (central / vc) * (18.0153 / 20.0276) * 1000 / 1.04
    Cc ~ prop(propSd)
  })
}
