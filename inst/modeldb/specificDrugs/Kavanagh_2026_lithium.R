Kavanagh_2026_lithium <- function() {
  description <- paste(
    "First-principles deterministic one-compartment pharmacokinetic model for",
    "lithium dose prediction in euthymic adults with bipolar disorder (type I",
    "or II) on stable once-daily lithium carbonate therapy, from Kavanagh 2026.",
    "Oral lithium enters the central compartment instantaneously with",
    "literature-derived bioavailability F = 0.90 and undergoes first-order",
    "elimination with k = 0.0289 1/h (half-life 24 h). Volume of distribution",
    "equals individual total body water (TBW, L) computed from sex, age,",
    "height, and weight via the Watson 1980 equations (correcting a sign",
    "transposition in the printed female equation). Doses are in mmol of",
    "lithium ion (1 mg lithium carbonate = 2 / 73.89 mmol Li) and",
    "concentrations in mmol/L.",
    sep = " "
  )
  reference <- paste(
    "Kavanagh ON, Asprey E, Edelmann KA, Ritter P, Cousins DA, Wing VC.",
    "A one-compartment model provides benchmark Lithium dose prediction.",
    "J Psychopharmacol. 2026;40(6):964-971. doi:10.1177/02698811251378508.",
    "PMID 41163327; PMC13351109. Structural parameters and equations are in",
    "Methods ('Constructing a one-compartment model', Equations 1-5);",
    "evaluation cohorts are summarised in Table 1 and Table 2.",
    sep = " "
  )
  vignette <- "Kavanagh_2026_lithium"
  units <- list(time = "h", dosing = "mmol", concentration = "mmol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the Watson 1980 total body water (TBW) equations used as",
        "steady-state volume of distribution Vc = TBW (Methods, 'Constructing",
        "a one-compartment model'): +0.3362 * WT in males, +0.2466 * WT in",
        "females. Table 1 mean +/- SD: 85 +/- 16 kg (BLISS), 81 +/- 20 kg",
        "(BIPOLITH).",
        sep = " "
      ),
      source_name = "weight"
    ),
    HT = list(
      description = "Body height.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the Watson 1980 TBW equations for Vc = TBW (Methods): +0.1074",
        "* HT in males, +0.1069 * HT in females (Watson 1980 sign; Kavanagh",
        "2026 prints a transposed minus sign before 0.1069 * height). Table 1",
        "mean +/- SD: 170 +/- 10 cm (BLISS), 175 +/- 11 cm (BIPOLITH).",
        sep = " "
      ),
      source_name = "height"
    ),
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the male Watson 1980 TBW equation for Vc = TBW (Methods):",
        "-0.09516 * AGE in males; age does not appear in the female Watson",
        "equation. Table 1 mean +/- SD: 51 +/- 11 years (BLISS), 40 +/- 10",
        "years (BIPOLITH).",
        sep = " "
      ),
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Selects between the male and female Watson 1980 TBW equations for",
        "Vc = TBW (Methods, unnumbered equations after Equation 2). Table 1",
        "counts: 20 female / 16 male in BLISS, 10 female / 8 male in BIPOLITH.",
        sep = " "
      ),
      source_name = "Sex"
    )
  )

  # Covariates screened graphically against predictive error in BLISS
  # (Figure S1) and evaluated in comparator models, not retained in the
  # one-compartment model. Documentation only -- neither is referenced in
  # model().
  covariatesDataExcluded <- list(
    CREAT = list(
      description = "Serum creatinine concentration.",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Available in BLISS (Figure S1, range ~50-132 umol/L); plotted",
        "against percent predictive error with no clear relationship and not",
        "included in the one-compartment model.",
        sep = " "
      )
    ),
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation.",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Available in BLISS (Table 1 mean +/- SD: 113 +/- 35 mL/min; patients",
        "with eGFR <= 60 mL/min were excluded). Plotted against percent",
        "predictive error in Figure S1 with no clear relationship and used",
        "only to test comparator formulas (Chiu, Abou-Auda).",
        sep = " "
      )
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "lithium",
      units = "mmol",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 54L,
    n_studies = 2L,
    age_mean_sd = "BLISS 51 +/- 11 years; BIPOLITH 40 +/- 10 years",
    weight_mean_sd = "BLISS 85 +/- 16 kg; BIPOLITH 81 +/- 20 kg",
    height_mean_sd = "BLISS 170 +/- 10 cm; BIPOLITH 175 +/- 11 cm",
    bmi_mean_sd = "BLISS 29 +/- 5 kg/m^2; BIPOLITH 26 +/- 6 kg/m^2",
    sex_female_pct = 55.6,
    race_ethnicity = "primarily White European (exact breakdown not reported)",
    disease_state = "euthymic bipolar disorder (type I or II) on stable long-term once-daily lithium carbonate therapy",
    dose_range = "BLISS 794 +/- 220 mg/day; BIPOLITH 846 +/- 230 mg/day lithium carbonate QD (400-1800 mg/day incl. outliers)",
    renal_function = "eGFR > 60 mL/min; BLISS Cockcroft-Gault CrCl 113 +/- 35 mL/min",
    regions = "United Kingdom (Newcastle, BLISS) and Germany (Dresden, BIPOLITH)",
    notes = paste(
      "Demographics from Table 1 after excluding 5 outliers (z-score >= 2.5:",
      "4 of 40 in BLISS, 1 of 19 in BIPOLITH; final evaluated n = 36 BLISS +",
      "18 BIPOLITH = 54). Observed 12 h steady-state serum lithium: BLISS",
      "0.75 +/- 0.14 mmol/L, BIPOLITH 0.69 +/- 0.13 mmol/L. Structural",
      "parameters (F = 0.90, k = 0.0289 1/h, Watson 1980 TBW) were specified",
      "a priori from literature rather than fitted to these cohorts.",
      sep = " "
    )
  )

  ini({
    lfcentral <- fixed(log(0.90)); label("Oral bioavailability of lithium carbonate into central compartment (fraction)") # Methods, 'Constructing a one-compartment model': F = 90% from oral (6.44 mM*h, Guelen 1992) to IV (7.13 mM*h, Waring 2002) AUC ratio of 13.5 mmol Li
    lkel <- fixed(log(0.0289)); label("First-order elimination rate constant (1/h)") # Methods, 'Constructing a one-compartment model' and Equations 2-5: k = 0.0289 1/h (t1/2 = 24 h, midpoint of 16-32 h from Electronic Medicines Compendium, 2025)
  })

  model({
    # 1. Individual volume of distribution = total body water (L), Watson 1980.
    # Kavanagh 2026 prints the female formula with transposed signs
    # ('2.097 - (0.1069 * height) + (0.2466 * weight)'), which yields near-zero
    # or negative volumes; the true Watson 1980 formula (-2.097 + 0.1069 * HT +
    # 0.2466 * WT) is used here and matches the unbiased female residuals in
    # Figure S1 and Table 2 mean prediction error.
    tbw_male <- 2.447 - 0.09516 * AGE + 0.1074 * HT + 0.3362 * WT
    tbw_female <- -2.097 + 0.1069 * HT + 0.2466 * WT
    vc <- (1 - SEXF) * tbw_male + SEXF * tbw_female

    # 2. Structural PK parameters (deterministic; no IIV or RUV)
    fcentral <- exp(lfcentral)
    kel <- exp(lkel)

    # 3. One-compartment ODE with instantaneous oral bioavailability F
    # Single bolus reproduces Eq. 2: Cc(t) = ([Li] * F / TBW) * exp(-kel * t).
    # Repeated dosing every tau h reproduces steady-state Eqs. 3-4:
    # Cc,ss(t) = ([Li] * F / TBW) / (1 - exp(-kel * tau)) * exp(-kel * t).
    d/dt(central) <- -kel * central
    f(central) <- fcentral

    # 4. Observation: serum lithium concentration (mmol/L)
    Cc <- central / vc
  })
}
