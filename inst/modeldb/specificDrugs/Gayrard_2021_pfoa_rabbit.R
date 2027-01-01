Gayrard_2021_pfoa_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Three-compartment population toxicokinetic model for",
    "perfluorooctanoic acid (PFOA) in 10-week-old female New Zealand White",
    "rabbits (INRA 1777 line) simultaneously fitted to intravenous",
    "(0.198 umol/kg) and oral (0.966 umol/kg) mixture-dosing serum profiles",
    "(Gayrard 2021). Parameterized with central volume (L/kg), first-order",
    "elimination and shallow/deep inter-compartmental rate constants (1/h),",
    "first-order oral absorption, logit-transformed oral bioavailability",
    "(F = 1.000), and combined proportional plus route-specific additive",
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
        "Supplemental Material Table S10. Distinct from the rxode2 cmt event",
        "column (cmt = central for IV doses, cmt = depot for oral doses)."
      ),
      source_name = "Route"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "perfluorooctanoic acid (PFOA)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "perfluorooctanoic acid (PFOA)",
      units = "umol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "perfluorooctanoic acid (PFOA)",
      units = "umol/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "perfluorooctanoic acid (PFOA)",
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
    dose_range = "IV 0.198 umol/kg (0.082 mg/kg), n = 12; oral 0.966 umol/kg (0.400 mg/kg), n = 12",
    regions = "France (INRAE Toxalim, Toulouse)",
    notes = paste(
      "Sparse sampling design (3 samples per rabbit across 15 min, 30 min,",
      "4 h, 12 h, 24 h, 3 d, 7 d, and 28 d; n = 3-6 per time point) after",
      "mixture dosing of 8 environmental contaminants; estimated with QRPEM",
      "in Phoenix WinNonlin 8.3. See Gayrard 2021 Methods 'TK assay',",
      "Table 1, and Supplemental Material Tables S2, S3, and S10."
    )
  )

  ini({
    # Structural PK parameters (Gayrard 2021 Supplement 2, Table S10; 3-compartment model)
    lvc <- log(0.101); label("Central volume of distribution (L/kg)")  # Supplement 2 Table S10 'tvVc (L/kg)' = 0.101 (CV 36.281%)
    lkel <- log(0.075); label("Elimination rate constant from central compartment (1/h)")  # Supplement 2 Table S10 'tvK10 (1/h)' = 0.075 (CV 28.352%)
    lk12 <- log(0.047); label("Central to shallow peripheral transfer rate constant (1/h)")  # Supplement 2 Table S10 'tvK12 (1/h)' = 0.047 (CV 214.758%)
    lk21 <- log(0.127); label("Shallow peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S10 'tvK21 (1/h)' = 0.127 (CV 112.219%)
    lk13 <- log(0.0039); label("Central to deep peripheral transfer rate constant (1/h)")  # Supplement 2 Table S10 'tvK13 (1/h)' = 0.0039 (CV 37.380%)
    lk31 <- log(0.0080); label("Deep peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S10 'tvK31 (1/h)' = 0.0080 (CV 10.272%)
    lka <- log(1.408); label("First-order oral absorption rate constant (1/h)")  # Supplement 2 Table S10 'tvKabs (1/h)' = 1.408 (CV 53.788%)
    logitfdepot <- 7.996; label("Logit of oral bioavailability (fraction)")  # Supplement 2 Table S10 'tvf' = 7.996 (ilogit = 0.9997, CV 4152.989%)

    # Between-subject variability: random effects on Kabs and F were included
    # during Phoenix WinNonlin QRPEM estimation but were poorly estimated with
    # high shrinkage and are not numerically reported in the paper or
    # supplement (Gayrard 2021 Results 'TK Modeling' and Supplement 2 Table S10).

    # Residual error (combined proportional + route-specific additive; Table S10)
    propSd <- 0.281; label("Proportional residual error SD (fraction)")  # Supplement 2 Table S10 'tvCMultStdev' = 0.281 (CV 16.558%)
    addSd_Cc_iv <- 3.56e-06; label("Additive residual error SD, IV route (umol/L)")  # Supplement 2 Table S10 'Stdev0' = 3.56E-6 (CV 9620343.664%)
    addSd_Cc_oral <- 8.51e-05; label("Additive residual error SD, oral route (umol/L)")  # Supplement 2 Table S10 'Stdev1' = 8.51E-05 (CV 383.331%)
  })

  model({
    # 1. Structural parameters
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k13 <- exp(lk13)
    k31 <- exp(lk31)
    ka <- exp(lka)
    fdepot <- expit(logitfdepot)

    # 2. ODE system (amounts in umol/kg; time in h)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 3. Oral bioavailability applied to depot (IV doses enter central directly)
    f(depot) <- fdepot

    # 4. Serum concentration in umol/L (umol/kg divided by L/kg)
    Cc <- central / vc

    # 5. Route-specific additive + shared proportional residual error
    addSd <- addSd_Cc_oral + (addSd_Cc_iv - addSd_Cc_oral) * ROUTE_IV
    Cc ~ add(addSd) + prop(propSd)
  })
}
