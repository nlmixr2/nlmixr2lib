Thrasher_2026_fentanyl_oral <- function() {
  description <- paste(
    "Two-compartment oral fentanyl population PK, the oral-overdose",
    "input layer added in Thrasher 2026 to the FDA mechanistic opioid-",
    "overdose rescue model. Parameterised directly in first-order rate",
    "constants (absorption ka, elimination kel, inter-compartmental k12",
    "/ k21) with a central volume V1; the peripheral volume is not",
    "separately identifiable in this rate-constant form and is not",
    "required. Typical-value structural parameters were fit to the mean",
    "oral-solution plasma data of Streisand 1991 (8 subjects given a",
    "15 ug/kg oral transmucosal fentanyl citrate solution) by covariance",
    "matrix adaptation evolution strategy (CMA-ES); no between-subject",
    "variability or residual error is reported for the oral route, so",
    "this is a deterministic typical-value PK model. Output is plasma",
    "fentanyl Cc in ng/mL. Unlike the IV layer",
    "(Mann_2022_fentanyl_iv) the published oral model carries no",
    "effect-site / biophase compartment."
  )
  reference <- paste(
    "Thrasher B, Mann J, et al. Modeling Supports Combinatorial Effects",
    "Between Pharmacological and Non-Pharmacological Interventions to",
    "Prevent Opioid-Induced Cardiac Arrest. Clin Pharmacol Ther.",
    "2026;119(6):1466-1475. doi:10.1002/cpt.70186. PMID 41520183.",
    "Oral fentanyl PK: Supporting Information Supplemental Methods",
    "(equations 1-4) and Table S1; structural parameters fit to the",
    "mean oral-solution data of Streisand JB, Varvel JR, Stanski DR,",
    "et al. Absorption and bioavailability of oral transmucosal",
    "fentanyl citrate. Anesthesiology. 1991;75(2):223-229.",
    "doi:10.1097/00000542-199108000-00009.",
    "Part of the FDA mechanistic PK-PD opioid-overdose rescue model",
    "family (see Mann_2022_fentanyl_iv,",
    "Mann_2022_respiratory_physiology); FDA code repository:",
    "https://github.com/FDA/Mechanistic-PK-PD-Model-to-Rescue-Opioid-Overdose"
  )
  vignette <- "Thrasher_2026_opioid_overdose_pk"
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "ng/mL"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against Thrasher 2026 Supplement equations
  # 1-4 (state variables D, C, P are amounts of fentanyl).
  compartmentData <- list(
    depot = list(analyte = "fentanyl", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fentanyl", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    # Thrasher 2026 oral fentanyl is a single typical-value fit to mean
    # data; no covariates are used.
  )

  population <- list(
    species = "human",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NULL,
    disease_state = "Healthy adult volunteers (Streisand 1991 oral-solution cohort)",
    dose_range = paste(
      "Streisand 1991 calibration: 15 ug/kg oral transmucosal fentanyl",
      "citrate as an oral solution (~1.05 mg for a 70 kg adult, the dose",
      "simulated in Thrasher 2026 Figure S1). Thrasher 2026 simulates an",
      "oral overdose at 68.4 mg (dose chosen to induce ~50% cardiac",
      "arrest without intervention)."
    ),
    regions = NA_character_,
    notes = paste(
      "Structural parameters are the CMA-ES fit to the mean oral-solution",
      "plasma data of Streisand 1991 (Thrasher 2026 Supplemental Methods",
      "and Table S1). Candidate one-, two- and three-compartment models",
      "with and without 2 transit compartments were compared; the",
      "two-compartment model without transit compartments (equations",
      "1-4) gave the lowest RMSE and was selected. Rate constants are",
      "reported in Table S1 in units of s^-1 and are converted to",
      "min^-1 here (x 60) to match the minute time base of the opioid-",
      "overdose model family. No between-subject variability or residual",
      "error is reported for the oral route."
    ),
    upstream_model = "Streisand JB et al. Anesthesiology. 1991;75(2):223-229 (doi:10.1097/00000542-199108000-00009)."
  )

  ini({
    # Structural oral-fentanyl PK parameters (Thrasher 2026 Table S1).
    # Rate constants converted from per-second (as tabulated) to
    # per-minute by multiplying by 60. These are CMA-ES point estimates
    # to mean data with no reported uncertainty or IIV.
    lka <- log(0.004146)
    label("First-order oral absorption rate constant ka (1/min)") # Table S1: k_in,oral = 6.91e-5 1/s x 60 = 4.146e-3 1/min
    lkel <- log(0.01134)
    label("First-order elimination rate constant kel from the central compartment (1/min)") # Table S1: k_out,oral = 1.89e-4 1/s x 60 = 1.134e-2 1/min
    lk12 <- log(0.004608)
    label("Central-to-peripheral rate constant k12 (1/min)") # Table S1: k_12,oral = 7.68e-5 1/s x 60 = 4.608e-3 1/min (peripheral volume not needed in the rate-constant parameterisation)
    lk21 <- log(0.004044)
    label("Peripheral-to-central rate constant k21 (1/min)") # Table S1: k_21,oral = 6.74e-5 1/s x 60 = 4.044e-3 1/min
    lvc <- log(460)
    label("Central volume of distribution V1 (L)") # Table S1: V1,oral = 460 L
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)

    # Two-compartment oral disposition in amounts (Thrasher 2026
    # Supplement equations 1-3). The dose enters the depot (D_oral) and
    # is absorbed into the central compartment at ka; elimination (kel)
    # and inter-compartmental exchange (k12 / k21) act on central and
    # peripheral amounts.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Output plasma fentanyl (equation 4: Cp = C / V1). Amounts in mg,
    # volume in L, so central/vc is mg/L; x 1000 gives ng/mL.
    Cc <- (central / vc) * 1000
  })
}
