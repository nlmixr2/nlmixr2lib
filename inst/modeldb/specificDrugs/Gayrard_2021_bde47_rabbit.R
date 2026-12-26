Gayrard_2021_bde47_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment population toxicokinetic model for",
    "2,2',4,4'-tetrabromodiphenyl ether (BDE-47) in 10-week-old female New",
    "Zealand White rabbits (INRA 1777 line) simultaneously fitted to",
    "intravenous (9.88 umol/kg) and oral (24.0 umol/kg) mixture-dosing serum",
    "profiles (Gayrard 2021). Parameterized with central volume (L/kg),",
    "first-order elimination and inter-compartmental rate constants (1/h),",
    "first-order oral absorption, logit-transformed oral bioavailability",
    "(F = 0.959), and combined proportional plus route-specific additive",
    "residual error (ROUTE_IV = 1 for IV, 0 for oral). Between-subject",
    "variability on ka and F was poorly estimated with high shrinkage and not",
    "numerically reported by the authors, so random effects are omitted."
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
        "Per-observation dosing-route indicator (1 = IV bolus, 0 = oral",
        "administration) used to switch the additive residual error SD between",
        "addSd_Cc_iv (Stdev0) and addSd_Cc_oral (Stdev1) per Gayrard 2021",
        "Supplemental Material Table S4. Distinct from the rxode2 cmt event",
        "column (cmt = central for IV doses, cmt = depot for oral doses)."
      ),
      source_name = "Route"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "2,2',4,4'-tetrabromodiphenyl ether (BDE-47)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "2,2',4,4'-tetrabromodiphenyl ether (BDE-47)",
      units = "umol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "2,2',4,4'-tetrabromodiphenyl ether (BDE-47)",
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
    dose_range = "IV 9.88 umol/kg (4.80 mg/kg), n = 12; oral 24.0 umol/kg (11.7 mg/kg), n = 12",
    regions = "France (INRAE Toxalim, Toulouse)",
    notes = paste(
      "Sparse sampling design (3 samples per rabbit across 30 min, 24 h,",
      "3 d, 7 d, and 28 d; n = 3-6 per time point) after mixture dosing of",
      "8 environmental contaminants; see Gayrard 2021 Methods 'TK assay',",
      "Table 1, and Supplemental Material Tables S2-S4."
    )
  )

  ini({
    # Structural PK parameters (Gayrard 2021 Supplement 2, Table S4)
    lvc <- log(5.187919); label("Central volume of distribution (L/kg)")  # Supplement 2 Table S4 'tvVc (L/kg)' = 5.187919 (CV 75.15%)
    lkel <- log(0.064798); label("Elimination rate constant from central compartment (1/h)")  # Supplement 2 Table S4 'tvK10 (1/h)' = 0.064798 (CV 50.04%)
    lk12 <- log(0.069696); label("Central to peripheral transfer rate constant (1/h)")  # Supplement 2 Table S4 'tvK12 (1/h)' = 0.069696 (CV 13.26%)
    lk21 <- log(0.009154); label("Peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S4 'tvK21 (1/h)' = 0.009154 (CV 29.98%)
    lka <- log(0.022894); label("First-order oral absorption rate constant (1/h)")  # Supplement 2 Table S4 'tvKabs (1/h)' = 0.022894 (CV 47.03%)
    logitfdepot <- 3.16264; label("Logit of oral bioavailability (fraction)")  # Supplement 2 Table S4 'tvf' = 3.16264 (ilogit = 0.9594, CV 240.25%)

    # Between-subject variability: random effects on Kabs and F were included
    # during Phoenix WinNonlin estimation but were poorly estimated with high
    # shrinkage and are not numerically reported in the paper or supplement
    # (Gayrard 2021 Results 'TK Modeling' and Supplement 2 Table S4).

    # Residual error (combined proportional + route-specific additive; Table S4)
    propSd <- 0.125597; label("Proportional residual error SD (fraction)")  # Supplement 2 Table S4 'tvCMultStdev' = 0.125597 (CV 24.75%)
    addSd_Cc_iv <- 0.000953; label("Additive residual error SD, IV route (umol/L)")  # Supplement 2 Table S4 'Stdev0' = 0.000953 (CV 130.02%)
    addSd_Cc_oral <- 0.013024; label("Additive residual error SD, oral route (umol/L)")  # Supplement 2 Table S4 'Stdev1' = 0.013024 (CV 79.27%)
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

    # 3. Oral bioavailability applied to depot (IV doses enter central directly)
    f(depot) <- fdepot

    # 4. Serum concentration in umol/L (umol/kg divided by L/kg)
    Cc <- central / vc

    # 5. Route-specific additive + shared proportional residual error
    addSd <- addSd_Cc_oral + (addSd_Cc_iv - addSd_Cc_oral) * ROUTE_IV
    Cc ~ add(addSd) + prop(propSd)
  })
}
