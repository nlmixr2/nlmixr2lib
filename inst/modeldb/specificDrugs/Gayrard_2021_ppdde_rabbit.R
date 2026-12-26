Gayrard_2021_ppdde_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment population toxicokinetic model for",
    "1,1-dichloro-2,2-bis(p-chlorophenyl)ethylene (pp'DDE) in 10-week-old",
    "female New Zealand White rabbits (INRA 1777 line) simultaneously fitted",
    "to intravenous (2.26 umol/kg) and oral (14.4 umol/kg) mixture-dosing",
    "serum profiles (Gayrard 2021). Parameterized with central volume (L/kg),",
    "first-order elimination and inter-compartmental rate constants (1/h),",
    "first-order oral absorption, logit-transformed oral bioavailability",
    "(F = 0.721), and combined proportional plus route-specific additive",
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
        "Supplemental Material Table S6. Distinct from the rxode2 cmt event",
        "column (cmt = central for IV doses, cmt = depot for oral doses)."
      ),
      source_name = "Route"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "1,1-dichloro-2,2-bis(p-chlorophenyl)ethylene (pp'DDE)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "1,1-dichloro-2,2-bis(p-chlorophenyl)ethylene (pp'DDE)",
      units = "umol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "1,1-dichloro-2,2-bis(p-chlorophenyl)ethylene (pp'DDE)",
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
    dose_range = "IV 2.26 umol/kg (0.72 mg/kg), n = 12; oral 14.4 umol/kg (4.57 mg/kg), n = 12",
    regions = "France (INRAE Toxalim, Toulouse)",
    notes = paste(
      "Sparse sampling design (3 samples per rabbit across 30 min, 24 h,",
      "3 d, 7 d, and 28 d; n = 3-6 per time point) after mixture dosing of",
      "8 environmental contaminants; see Gayrard 2021 Methods 'TK assay',",
      "Table 1, and Supplemental Material Tables S2, S3, and S6."
    )
  )

  ini({
    # Structural PK parameters (Gayrard 2021 Supplement 2, Table S6)
    lvc <- log(2.820971); label("Central volume of distribution (L/kg)")  # Supplement 2 Table S6 'tvVc (L/kg)' = 2.820971 (CV 0.23%)
    lkel <- log(0.047802); label("Elimination rate constant from central compartment (1/h)")  # Supplement 2 Table S6 'tvK10 (1/h)' = 0.047802 (CV 4.12%)
    lk12 <- log(0.083525); label("Central to peripheral transfer rate constant (1/h)")  # Supplement 2 Table S6 'tvK12 (1/h)' = 0.083525 (CV 10.11%)
    lk21 <- log(0.00729); label("Peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S6 'tvK21 (1/h)' = 0.00729 (CV 2.21%)
    lka <- log(0.019943); label("First-order oral absorption rate constant (1/h)")  # Supplement 2 Table S6 'tvKabs (1/h)' = 0.019943 (CV 4.89%)
    logitfdepot <- 0.948991; label("Logit of oral bioavailability (fraction)")  # Supplement 2 Table S6 'tvf' = 0.948991 (ilogit = 0.7209, CV 5.87%)

    # Between-subject variability: random effects on Kabs and F were included
    # during Phoenix WinNonlin estimation but were poorly estimated with high
    # shrinkage and are not numerically reported in the paper or supplement
    # (Gayrard 2021 Results 'TK Modeling' and Supplement 2 Table S6).

    # Residual error (combined proportional + route-specific additive; Table S6)
    propSd <- 0.18956; label("Proportional residual error SD (fraction)")  # Supplement 2 Table S6 'tvCMultStdev' = 0.18956 (CV 0.88%)
    addSd_Cc_iv <- 0.001553; label("Additive residual error SD, IV route (umol/L)")  # Supplement 2 Table S6 'Stdev0' = 0.001553 (CV 82457.81%)
    addSd_Cc_oral <- 0.00392; label("Additive residual error SD, oral route (umol/L)")  # Supplement 2 Table S6 'Stdev1' = 0.00392 (CV 261.58%)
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
