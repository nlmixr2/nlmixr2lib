Gayrard_2021_bisphenolS_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment population toxicokinetic model for",
    "unconjugated bisphenol S (BPS) in 10-week-old female New Zealand White",
    "rabbits (INRA 1777 line) simultaneously fitted to intravenous",
    "(10.5 umol/kg) and oral (18.2 umol/kg) mixture-dosing serum profiles",
    "(Gayrard 2021). Parameterized with central volume (L/kg), first-order",
    "elimination and inter-compartmental rate constants (1/h), rapid",
    "first-order oral absorption fixed to 10/h, logit-transformed oral",
    "bioavailability (F = 0.628), and shared combined proportional plus",
    "additive residual error across IV and oral routes. Between-subject",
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

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "bisphenol S (BPS)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "bisphenol S (BPS)",
      units = "umol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bisphenol S (BPS)",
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
    dose_range = "IV 10.5 umol/kg (2.63 mg/kg), n = 12; oral 18.2 umol/kg (4.56 mg/kg), n = 12",
    regions = "France (INRAE Toxalim, Toulouse)",
    notes = paste(
      "Sparse sampling design (3 samples per rabbit across 15 min, 30 min,",
      "1 h, 2 h, 4 h, 8 h, 12 h, 24 h, and 3 d; n = 3-6 per time point) after",
      "mixture dosing of 8 environmental contaminants; unconjugated BPS",
      "assayed without beta-glucuronidase hydrolysis. See Gayrard 2021",
      "Methods 'TK assay', Table 1, and Supplemental Material Tables S2, S3,",
      "and S5."
    )
  )

  ini({
    # Structural PK parameters (Gayrard 2021 Supplement 2, Table S5)
    lvc <- log(1.681); label("Central volume of distribution (L/kg)")  # Supplement 2 Table S5 'tvVc (L/kg)' = 1.681 (CV 42.18%)
    lkel <- log(1.895); label("Elimination rate constant from central compartment (1/h)")  # Supplement 2 Table S5 'tvK10 (1/h)' = 1.895 (CV 29.71%)
    lk12 <- log(1.342); label("Central to peripheral transfer rate constant (1/h)")  # Supplement 2 Table S5 'tvK12 (1/h)' = 1.342 (CV 16.73%)
    lk21 <- log(0.122); label("Peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S5 'tvK21 (1/h)' = 0.122 (CV 31.96%)
    lka <- fixed(log(10)); label("First-order oral absorption rate constant; rapid-absorption upper bound (1/h)")  # Supplement 2 Table S5 'tvKabs (1/h)' = 10 (SE 0, footnote: fixed to 10 due to converging toward infinity)
    logitfdepot <- 0.524; label("Logit of oral bioavailability (fraction)")  # Supplement 2 Table S5 'tvf' = 0.524 (ilogit = 0.6281, CV 114.40%)

    # Between-subject variability: random effects on Kabs and F were included
    # during Phoenix WinNonlin estimation but were poorly estimated with high
    # shrinkage and are not numerically reported in the paper or supplement
    # (Gayrard 2021 Results 'TK Modeling' and Supplement 2 Table S5).

    # Residual error (combined proportional + shared additive across IV and oral; Table S5)
    propSd <- 0.613; label("Proportional residual error SD (fraction)")  # Supplement 2 Table S5 'tvCMultStdev' = 0.613 (CV 36.35%)
    addSd <- 0.005; label("Additive residual error SD (umol/L)")  # Supplement 2 Table S5 'Stdev0' = 0.005 (both IV and oral data, CV 1055.07%)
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

    # 5. Combined additive + proportional residual error
    Cc ~ add(addSd) + prop(propSd)
  })
}
