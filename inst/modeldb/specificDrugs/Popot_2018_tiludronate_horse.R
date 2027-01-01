Popot_2018_tiludronate_horse <- function() {
  description <- paste(
    "Veterinary (horse). One-compartment monoexponential population",
    "pharmacokinetic model describing the terminal plasma elimination phase",
    "of tiludronate (Tildren) in client-owned race and sport horses with",
    "bone conditions under field conditions (Popot 2018). Following a single",
    "1 mg/kg IV infusion in 1 L saline (~30 min), plasma samples collected",
    "10-50 days post-dose (39 horses, 93 samples) were fitted by nonlinear",
    "mixed-effects modelling (NONMEM FOCE with Beal M3 for 11.7% BLQ data)",
    "as C(t) = Int * exp(-ln(2) / T1/2 * t) with proportional residual error.",
    "The state central holds plasma tiludronate concentration (mg/L) starting",
    "from the zero-time terminal-phase intercept c0 (0.0207 mg/L, IIV 24.5% CV);",
    "no dosing event is passed because the 1 mg/kg IV regimen is embedded in c0.",
    "Physical activity (EXERCISE = 1 for training or competition vs. 0 for rest)",
    "increases the terminal half-life by 28.2% from 289 h (resting) to 370 h",
    "(exercising; P < 0.001). Age, body weight, and sport/racing discipline",
    "were screened and not retained."
  )
  reference <- paste(
    "Popot MA, Jacobs M, Garcia P, Loup B, Guyonnet J, Toutain PL,",
    "Bailly-Chouriberry L, Bonnaire Y. (2018).",
    "Pharmacokinetics of tiludronate in horses: A field population study.",
    "Equine Veterinary Journal 50:488-492.",
    "doi:10.1111/evj.12789."
  )
  vignette <- "Popot_2018_tiludronate_horse"

  # The fixed 1 mg/kg IV regimen is carried by the initial condition
  # central(0) <- c0 (the extrapolated zero-time intercept of the terminal
  # elimination phase); there is no dosing compartment input.
  dosing <- character(0)

  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    central = list(
      analyte = "tiludronate",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    EXERCISE = list(
      description = "Physical exercise / activity status (training or competition vs. rest)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (resting horses: at rest in paddock or pasture for at least 10 days)",
      notes = paste(
        "1 = nonresting / exercising horse (regular training or competition",
        "period; pooled into a single active category in the final model due to",
        "near-zero parameter differences between training and competition);",
        "0 = resting horse (at rest for at least 10 days). Multiplies the",
        "terminal elimination half-life by (1 + cov_exercise_kel * EXERCISE),",
        "increasing T1/2 by 28.2% from 289 h to 370 h (Popot 2018 Eq. 4,",
        "Results, Table 2). Because the ODE uses kel = ln(2) / T1/2, kel is",
        "divided by (1 + cov_exercise_kel * EXERCISE)."
      ),
      source_name = "level of training / activity (resting vs. nonresting; Table 1b, Results, Table 2)"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age of horse",
      units = "year",
      type = "continuous",
      notes = paste(
        "Screened during stepwise covariate model building (forward inclusion",
        "P < 0.05, backward deletion P < 0.001) and not retained (Results,",
        "p. 489). Study cohort median 5 years, range 2-19 years (Table 1a)."
      )
    ),
    WT = list(
      description = "Body weight of horse",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Screened during stepwise covariate model building and not retained",
        "(Results, p. 489); all horses received a weight-normalized 1 mg/kg IV",
        "dose. Study cohort median 500 kg, range 400-708 kg (Table 1a)."
      )
    )
  )

  population <- list(
    species = "horse (Equus caballus; racehorses and sport horses)",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 93L,
    age_range = "2-19 years",
    age_median = "5 years",
    weight_range = "400-708 kg",
    weight_median = "500 kg",
    disease_state = paste(
      "Client-owned horses diagnosed with bone conditions based on gait",
      "alteration, orthopaedic and radiographic examination, and occasionally",
      "ultrasonography (specific diagnosis not recorded)"
    ),
    dose_range = paste(
      "Single 1 mg/kg IV infusion of tiludronate (Tildren) in 1 L saline",
      "administered into the jugular vein at ~33 mL/min (~30 min) in the morning"
    ),
    sampling = paste(
      "1 to 4 jugular blood samples per horse (93 samples total) collected",
      "around nominal days 10, 20, 30, 40, and 50 post-administration (70%",
      "within 1 day, 88% within 3 days, max deviation 6 days; Figure 1 shows",
      "samples up to 960 h / 40 days). Quantified by HPLC/ESI-MSn (linear",
      "range 2.5-500 ng/mL, LLOQ 2.5 ng/mL [0.0025 mg/L], LOD 1.0 ng/mL);",
      "11.7% BLQ data handled with Beal M3 method in NONMEM FOCE."
    ),
    regions = "France (13 participating equine veterinarians across different regions)",
    notes = paste(
      "Table 1a (n = 39 horses): racehorses n = 21 (trotter 8 [20.5%], flat",
      "race 4 [10.3%], gallop 9 [23.1%]), sport horses n = 12 (jumping 10",
      "[25.6%], polo 1 [2.6%], endurance 1 [2.6%]), unknown n = 6 (15.4%).",
      "Table 1b (n = 93 samples by activity level at sampling): training",
      "58 (62.3%), competition 19 (20.4%), resting 11 (11.8%), unknown",
      "5 (5.1%). Sport/racing discipline was also tested as a covariate and",
      "was not significant. Sex distribution was not reported."
    )
  )

  paper_specific_parameters <- c("lconc_intercept_terminal")

  ini({
    # Structural parameters (Popot 2018 Table 2, p. 490; Eq. 1, p. 489)
    lconc_intercept_terminal <- log(0.0207); label("Zero-time intercept of terminal plasma tiludronate phase after 1 mg/kg IV, Int (mg/L)") # Table 2: Intercept = 0.0207 mg/L (RSE 8.7%)
    lkel <- log(log(2) / 289); label("First-order terminal elimination rate constant in resting horses; from T1/2 = 289 h (1/h)") # Table 2: T1/2 = 289 h in resting horses (RSE 12%); kel = ln(2) / T1/2

    # Covariate effect (Popot 2018 Eq. 4, p. 489; Table 2, p. 490)
    cov_exercise_kel <- 0.282; label("Fractional increase in terminal half-life in exercising horses, Beta (fraction)") # Table 2: Beta = 28.2% (RSE 29%, P < 0.001); increases T1/2 from 289 h to 370 h

    # Interindividual variability (Popot 2018 Eq. 2, p. 489; Table 2, p. 490)
    # Exponential model: theta_i = theta_pop * exp(eta_i); omega^2 = log(1 + CV^2)
    # No IIV was reported on T1/2 or Beta (Table 2 shows '-' for both).
    etalconc_intercept_terminal ~ 0.0582925 # Table 2: IIV CV = 24.5% (RSE 14.5%) on Intercept; omega^2 = log(1 + 0.245^2)

    # Residual error (Popot 2018 Eq. 1, p. 489; Table 2, p. 490)
    propSd <- 0.22; label("Proportional residual error on plasma tiludronate concentration (fraction)") # Table 2: Proportional residual error = 22% (RSE 10.7%)
  })

  model({
    # 1. Derived covariate term (Popot 2018 Eq. 4)
    # Exercising horses (training or competition, EXERCISE = 1) have a 28.2%
    # longer terminal half-life: T1/2,i = 289 * (1 + 0.282 * EXERCISE) = 370.5 h.
    thalf_scale <- 1 + cov_exercise_kel * EXERCISE

    # 2. Individual PK parameters (Popot 2018 Eq. 1-2, Table 2)
    conc_intercept_terminal <- exp(lconc_intercept_terminal + etalconc_intercept_terminal)
    kel <- exp(lkel) / thalf_scale

    # 3. ODE system (Popot 2018 Eq. 1)
    # State central holds plasma tiludronate concentration (mg/L) during the
    # terminal monoexponential phase after a single 1 mg/kg IV dose; the dose
    # is encoded via the initial condition central(0) <- c0.
    central(0) <- conc_intercept_terminal
    d/dt(central) <- -kel * central

    # 4. Observation and residual error (Popot 2018 Eq. 1, Table 2)
    Cc <- central
    Cc ~ prop(propSd)
  })
}
