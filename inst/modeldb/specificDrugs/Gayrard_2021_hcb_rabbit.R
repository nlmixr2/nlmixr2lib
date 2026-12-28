Gayrard_2021_hcb_rabbit <- function() {
  description <- paste(
    "Preclinical (rabbit). Two-compartment population toxicokinetic model for",
    "hexachlorobenzene (HCB) in 10-week-old female New Zealand White rabbits",
    "(INRA 1777 line) simultaneously fitted to intravenous (0.231 umol/kg)",
    "and oral (27.3 umol/kg) mixture-dosing serum profiles (Gayrard 2021).",
    "Parameterized with central volume (L/kg), first-order elimination and",
    "inter-compartmental rate constants (1/h), first-order oral absorption,",
    "logit-transformed oral bioavailability (F = 0.509), and combined",
    "proportional plus route-specific additive residual error (ROUTE_IV = 1",
    "for IV, 0 for oral). Between-subject variability on ka and F was poorly",
    "estimated with high shrinkage and not numerically reported by the",
    "authors, so random effects are omitted."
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
        "Supplemental Material Table S7. Distinct from the rxode2 cmt event",
        "column (cmt = central for IV doses, cmt = depot for oral doses)."
      ),
      source_name = "Route"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "hexachlorobenzene (HCB)",
      units = "umol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "hexachlorobenzene (HCB)",
      units = "umol/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "hexachlorobenzene (HCB)",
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
    dose_range = "IV 0.231 umol/kg (0.066 mg/kg, oily emulsion), n = 12; oral 27.3 umol/kg (7.77 mg/kg), n = 12",
    regions = "France (INRAE Toxalim, Toulouse)",
    notes = paste(
      "Sparse sampling design (3 samples per rabbit across 30 min, 24 h,",
      "3 d, 7 d, and 28 d; n = 3-6 per time point) after mixture dosing of",
      "8 environmental contaminants; HCB IV was administered as a separate",
      "oily emulsion immediately after the DMSO solution of the other",
      "compounds. See Gayrard 2021 Methods 'TK assay', Table 1, and",
      "Supplemental Material Tables S2, S3, and S7."
    )
  )

  ini({
    # Structural PK parameters (Gayrard 2021 Supplement 2, Table S7)
    lvc <- log(14.63147); label("Central volume of distribution (L/kg)")  # Supplement 2 Table S7 'tvVc (L/kg)' = 14.63147 (CV 15.33%)
    lkel <- log(0.003506); label("Elimination rate constant from central compartment (1/h)")  # Supplement 2 Table S7 'tvK10 (1/h)' = 0.003506 (CV 28.24%)
    lk12 <- log(0.052991); label("Central to peripheral transfer rate constant (1/h)")  # Supplement 2 Table S7 'tvK12 (1/h)' = 0.052991 (CV 45.81%)
    lk21 <- log(0.038506); label("Peripheral to central transfer rate constant (1/h)")  # Supplement 2 Table S7 'tvK21 (1/h)' = 0.038506 (CV 50.60%)
    lka <- log(0.348812); label("First-order oral absorption rate constant (1/h)")  # Supplement 2 Table S7 'tvKabs (1/h)' = 0.348812 (CV 110.91%)
    logitfdepot <- 0.036246; label("Logit of oral bioavailability (fraction)")  # Supplement 2 Table S7 'tvf' = 0.036246 (ilogit = 0.5091, CV 855.86%)

    # Between-subject variability: random effects on Kabs and F were included
    # during Phoenix WinNonlin estimation but were poorly estimated with high
    # shrinkage and are not numerically reported in the paper or supplement
    # (Gayrard 2021 Results 'TK Modeling' and Supplement 2 Table S7).

    # Residual error (combined proportional + route-specific additive; Table S7)
    propSd <- 0.169579; label("Proportional residual error SD (fraction)")  # Supplement 2 Table S7 'tvCMultStdev' = 0.169579 (CV 31.58%)
    addSd_Cc_iv <- 6.8e-07; label("Additive residual error SD, IV route (umol/L)")  # Supplement 2 Table S7 'Stdev0' = 6.8E-07 (CV 33832001%)
    addSd_Cc_oral <- 0.017049; label("Additive residual error SD, oral route (umol/L)")  # Supplement 2 Table S7 'Stdev1' = 0.017049 (CV 214.56%)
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
