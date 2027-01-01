Gayrard_2021_mehp_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment population toxicokinetic model for",
    "mono(2-ethylhexyl)phthalate (MEHP) in 10-week-old female New Zealand",
    "White rabbits (INRA 1777 line) simultaneously fitted to intravenous MEHP",
    "(4.18 umol/kg) and oral di(2-ethylhexyl)phthalate (DEHP, 28.3 umol/kg)",
    "mixture-dosing serum MEHP profiles (Gayrard 2021). Parameterized with",
    "central volume (L/kg), first-order elimination and inter-compartmental",
    "rate constants (1/h), first-order oral absorption/presystemic conversion",
    "rate constant, logit-transformed molar fraction of oral DEHP reaching",
    "systemic circulation as MEHP (F = 0.868), and combined proportional plus",
    "route-specific additive residual error (ROUTE_IV = 1 for IV, 0 for oral).",
    "Between-subject variability on ka and F was poorly estimated with high",
    "shrinkage and not numerically reported by the authors, so random effects",
    "are omitted."
  )
  reference <- paste(
    "Gayrard V, Moreau J, Picard-Hagen N, Helies V, Marchand P, Antignac JP,",
    "Toutain PL, Leandri R. Use of Mixture Dosing and Nonlinear Mixed Effect",
    "Modeling of Eight Environmental Contaminants in Rabbits to Improve",
    "Extrapolation Value of Toxicokinetic Data. Environ Health Perspect.",
    "2021;129(11):117006. doi:10.1289/EHP8957"
  )
  vignette <- "Gayrard_2021_environmental_contaminants_rabbit"
  units <- list(time = "h", dosing = "umol/kg", concentration = "umol/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    ROUTE_IV = list(
      description = "Indicator for intravenous (IV) vs oral administration route",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral)",
      notes = paste(
        "Per-observation dosing-route indicator (1 = IV MEHP bolus, 0 = oral",
        "DEHP administration) used to switch the additive residual error SD",
        "between addSd_Cc_iv (Stdev0) and addSd_Cc_oral (Stdev1) per Gayrard",
        "2021 Supplemental Material Table S9. Distinct from the rxode2 cmt",
        "event column (cmt = central for IV MEHP, cmt = depot for oral DEHP)."
      ),
      source_name = "Route"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "di(2-ethylhexyl)phthalate (DEHP)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "mono(2-ethylhexyl)phthalate (MEHP)",
      units = "umol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mono(2-ethylhexyl)phthalate (MEHP)",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "rabbit (New Zealand White, INRA 1777 line, female)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "10 weeks",
    weight_range = "2.37 +/- 0.14 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = "Healthy female rabbits (mixture toxicokinetic study)",
    dose_range = "IV MEHP 4.18 umol/kg (1.16 mg/kg), n = 12; oral DEHP 28.3 umol/kg (11.1 mg/kg), n = 12",
    regions = "France (INRAE Toxalim, Toulouse)",
    notes = paste(
      "Sparse sampling design (3 samples per rabbit across 15 min, 30 min,",
      "1 h, 2 h, 4 h, 8 h, 12 h, 24 h, and 3 d; n = 3-6 per time point) after",
      "mixture dosing; oral DEHP hydrolyzes 1:1 stoichiometrically to MEHP so",
      "molar dosing (umol/kg) directly maps oral DEHP into serum MEHP with",
      "bioavailability F = 0.868 representing the converted fraction. See",
      "Gayrard 2021 Methods 'TK assay', Table 1, and Supplemental Material",
      "Tables S2, S3, and S9."
    )
  )

  ini({
    # Structural PK parameters (Gayrard 2021 Supplement 2, Table S9)
    lvc <- log(0.329); label("Central volume of distribution (L/kg)")  # Supplement 2 Table S9 'tvVc (L/kg)' = 0.329 (CV 23.16%)
    lkel <- log(1.411); label("Elimination rate constant from central compartment (1/h)")  # Supplement 2 Table S9 'tvK10 (1/h)' = 1.411 (CV 16.97%)
    lk12 <- log(0.285); label("Central to peripheral transfer rate constant (1/h)")  # Supplement 2 Table S9 'tvK12 (1/h)' = 0.285 (CV 33.08%)
    lk21 <- log(0.027); label("Peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S9 'tvK21 (1/h)' = 0.027 (CV 62.89%)
    lka <- log(0.111); label("First-order oral DEHP absorption and MEHP formation rate constant (1/h)")  # Supplement 2 Table S9 'tvKabs (1/h)' = 0.111 (CV 50.69%)
    logitfdepot <- 1.883; label("Logit of oral DEHP-to-MEHP bioavailability fraction (fraction)")  # Supplement 2 Table S9 'tvf' = 1.883 (ilogit = 0.8680, CV 69.48%)

    # Between-subject variability: random effects on Kabs and F were included
    # during Phoenix WinNonlin estimation but were poorly estimated with high
    # shrinkage and are not numerically reported in the paper or supplement
    # (Gayrard 2021 Results 'TK Modeling' and Supplement 2 Table S9).

    # Residual error (combined proportional + route-specific additive; Table S9)
    propSd <- 0.481; label("Proportional residual error SD (fraction)")  # Supplement 2 Table S9 'tvCMultStdev' = 0.481 (CV 12.46%; footnote typo prints 4.18% for 48.1%)
    addSd_Cc_iv <- 0.017; label("Additive residual error SD, IV route (umol/L)")  # Supplement 2 Table S9 'Stdev0' = 0.017 (CV 23.45%)
    addSd_Cc_oral <- 0.015; label("Additive residual error SD, oral route (umol/L)")  # Supplement 2 Table S9 'Stdev1' = 0.015 (CV 49.04%)
  })

  model({
    # 1. Structural parameters
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    ka <- exp(lka)
    fdepot <- expit(logitfdepot)

    # 2. ODE system (amounts in umol/kg; time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 3. Oral DEHP-to-MEHP molar bioavailability applied to depot
    f(depot) <- fdepot

    # 4. Serum MEHP concentration in umol/L (umol/kg divided by L/kg)
    Cc <- central / vc

    # 5. Route-specific additive + shared proportional residual error
    addSd <- addSd_Cc_oral + (addSd_Cc_iv - addSd_Cc_oral) * ROUTE_IV
    Cc ~ add(addSd) + prop(propSd)
  })
}
