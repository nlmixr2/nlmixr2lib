Peronnet_2012_deuterium_2cmt <- function() {
  description <- paste(
    "Two-compartment pharmacokinetic model with first-order absorption and",
    "first-order elimination from the central compartment for ingested water",
    "labeled with deuterium oxide (D2O) in healthy young adult males (Group 1,",
    "n = 15 of 36, 42%, whose plasma D/H peaked at 15-30 min and decayed",
    "bi-exponentially; Peronnet 2012). Subjects were fitted individually in",
    "WinNonlin v5.2 and summarized as mean +/- SD (Table 2 and Figure 3);",
    "typical values are the published means with ka and Q = k12 * V1",
    "converted from 1/min to 1/day (x 1440). Doses are grams of D2O and Cc",
    "is plasma D/H enrichment above baseline in ppm, incorporating the 1.04",
    "non-aqueous hydrogen exchange factor (Racette 1994) used when correcting",
    "volumes and Clw. No population IIV or residual-error magnitude was",
    "estimated by the two-stage analysis; proportional residual SD is fixed",
    "at zero. Companion one-compartment model for Group 2 (n = 21, 58%):",
    "Peronnet_2012_deuterium_1cmt.",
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
    ),
    peripheral1 = list(
      analyte = "deuterium oxide",
      units = "g",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_mean = "25.4 +/- 4.0 years (full cohort, n = 36)",
    weight_mean = "78.2 +/- 9.9 kg (Group 1, n = 15); 76.9 +/- 8.6 kg (full cohort, n = 36)",
    lean_body_mass_mean = "64.3 +/- 8.4 kg (Group 1, n = 15); 64.0 +/- 7.1 kg (full cohort, n = 36)",
    height_mean = "1.80 +/- 0.07 m (full cohort, n = 36)",
    bmi_mean = "23.3 +/- 2.0 kg/m^2 (full cohort, n = 36)",
    sex_female_pct = 0,
    disease_state = "healthy young lean adult male volunteers with normal renal function (CrCl 110 +/- 3 mL/min)",
    dose_range = "Single oral dose of 300 mL low-mineral water (<20 mOsm/kg) labeled with D2O at 0.10 g/kg LBM (actual mean 6.54 +/- 0.76 g or 0.327 +/- 0.038 mol across n = 36)",
    regions = "Canada (Institut de recherches cliniques de Montreal)",
    notes = paste(
      "Table 1 (full cohort demographics, n = 36) and Table 2 (Group 1 body",
      "mass and LBM, n = 15, 42% of subjects). Six commercial low-mineral",
      "waters (n = 6 each) showed no significant differences (Kruskal-Wallis",
      "P > 0.05) and were pooled. Blood was sampled at 0, 5, 10, 15, 20, 30",
      "and 60 min (plasma and blood cell D/H) and morning urine on days 1, 3,",
      "5, 7 and 9. Baseline D/H was 148.8 +/- 0.9 ppm in plasma and 149.0 +/-",
      "1.0 ppm in urine (range 147-154 ppm).",
      sep = " "
    )
  )

  ini({
    # Table 2 and Figure 3, Group 1 (2-CM, n = 15): arithmetic means of
    # individual WinNonlin v5.2 two-compartment oral fits with central
    # elimination (no population mixed-effects model). Micro-constants ka and
    # k12 are converted from 1/min to 1/day (x 1440); Q = k12 * V1 matches
    # k21 * V2 (1014.74 L/day) within 0.8%.
    lka <- log(102.96)
    label("First-order water absorption rate constant ka (1/day)") # Table 2 Group 1 2-CM and Fig 3: ka = 0.0715 +/- 0.0299 1/min x 1440 min/day = 102.96 1/day

    lcl <- log(4.28)
    label("Water clearance Clw from the central compartment (L/day)") # Table 2 Group 1 2-CM: Clw = 4.28 +/- 0.77 L/day (corrected for non-aqueous H exchange)

    lvc <- log(18.5)
    label("Central body water compartment volume V1 (L)") # Table 2 footnote a and Fig 3: V1 = 18.5 +/- 4.3 L (37 +/- 10% of BWP)

    lvp <- log(31.6)
    label("Peripheral body water compartment volume V2 (L)") # Table 2 footnote a and Fig 3: V2 = 31.6 +/- 6.4 L (63 +/- 10% of BWP; V1 + V2 = 50.1 L = Table 2 TBW)

    lq <- log(1022.976)
    label("Intercompartmental water distribution clearance Q (L/day)") # Derived from Fig 3: k12 = 0.0384 1/min x V1 = 18.5 L x 1440 min/day = 1022.976 L/day (k21 = 0.0223 1/min x V2 = 31.6 L x 1440 = 1014.74 L/day)

    # Residual error magnitude was not reported for the individual WinNonlin
    # fits; set to zero per standing policy for unreported residual error.
    propSd <- fixed(0)
    label("Proportional residual error on excess plasma D/H; not reported (fraction)") # Methods 'Kinetics of ingested water': residual error not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with first-order oral absorption and elimination
    # from the central compartment (Methods 'Kinetics of ingested water';
    # Fig 3 schematic).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Convert g D2O per L of central water volume to excess plasma D/H above
    # baseline in ppm:
    #   1 g D2O = (1 / 20.0276) mol D2O; 1 L H2O = (1000 / 18.0153) mol H2O;
    #   Racette et al. (1994) non-aqueous hydrogen exchange factor = 1.04
    #   (deuterium dilution space = 1.04 * V; Methods 'Kinetics of ingested water').
    Cc <- (central / vc) * (18.0153 / 20.0276) * 1000 / 1.04
    Cc ~ prop(propSd)
  })
}
