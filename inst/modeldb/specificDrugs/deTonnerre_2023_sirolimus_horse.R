deTonnerre_2023_sirolimus_horse <- function() {
  description <- paste(
    "Preclinical (horse). Two-compartment pharmacokinetic model for",
    "whole-blood sirolimus after a single 0.06 mg/kg intravenous dose",
    "(0.2% suspension in propylene glycol, injected over 5 min) in healthy",
    "adult Standardbred geldings. Each horse was fitted individually by",
    "nonlinear least squares in WinSAAM using the micro-constant",
    "parameterisation (V, k10, k12, k21); the typical values are the",
    "medians of the 8 individual fits, so the model carries no",
    "between-subject variability and no residual error. Every dose, volume",
    "and clearance term in the source is normalised to body weight, so the",
    "model is coded per kilogram: dose in ug/kg and volume in L/kg give",
    "whole-blood concentration in ng/mL. Time is in minutes, the unit of",
    "the source's rate constants. The oral arm (mean bioavailability",
    "9.5%) was not fitted with an absorption model and the insulin and",
    "glucose analysis is a mixed-effects linear regression, so neither is",
    "part of this model.",
    sep = " "
  )
  reference <- paste(
    "de Tonnerre DJ, Medina Torres CE, Stefanovski D, Robinson MA, Kemp KL,",
    "Bertin F-R, van Eps AW.",
    "Effect of sirolimus on insulin dynamics in horses.",
    "J Vet Intern Med. 2023;37(2):703-712. doi:10.1111/jvim.16650",
    sep = " "
  )
  vignette <- "deTonnerre_2023_sirolimus_horse"
  units <- list(
    time = "min",
    dosing = "ug",
    concentration = "ng/mL"
  )

  # Per-kg normalisation: the source reports the dose in mg/kg and Vd in
  # mL/kg, so the state amounts are ug/kg and central/vc is ug/L == ng/mL.
  compartmentData <- list(
    central = list(analyte = "sirolimus", units = "ug", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "sirolimus", units = "ug", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "horse (Standardbred geldings)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "6-11 years (median 9)",
    weight_range = "mean 458.9 +/- 33.3 kg",
    sex_female_pct = 0,
    disease_state = "Healthy adult horses (clinically healthy on examination, biochemistry and haematology)",
    dose_range = paste(
      "Single 0.06 mg/kg intravenous dose (0.2% sirolimus suspended in",
      "propylene glycol) injected over 5 min; after a 1-week washout the",
      "same dose was given via nasogastric tube."
    ),
    regions = "Australia (University of Queensland)",
    notes = paste(
      "Experiment 1 of de Tonnerre 2023. Whole-blood samples before dosing",
      "and at 5, 10, 20, 30, 45, 60, 90 min and 2, 3, 4, 6, 8, 12, 24, 36,",
      "48 and 72 h; sirolimus by LC-MS/MS (LLOQ 0.5 ng/mL, calibration",
      "0.5-500 ng/mL). Oral bioavailability was 0.0954 (range",
      "0.0680-0.1246; Table 1) but no absorption rate was reported, so the",
      "oral route is not represented. Plasma sirolimus was at or below the",
      "LLOQ (Results), consistent with sequestration in erythrocytes.",
      "Experiment 2 (placebo-controlled crossover, oral glucose tests at",
      "-24, 4, 24, 72 and 144 h) and experiment 3 (4 horses with",
      "dexamethasone-induced insulin dysregulation, 0.06 mg/kg oral once",
      "daily for 7 days) were analysed descriptively or by mixed-effects",
      "linear regression and contribute no model parameters."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural parameters -- de Tonnerre 2023 Table 1, median (range) of
    # the 8 individual WinSAAM fits. The source labels the rate constants
    # 'L/min'; they are first-order rate constants in 1/min. The paper's
    # k10 is the canonical kel; its 'Vd' is the central volume V1, because
    # the printed CL (0.36 mL/kg/min) equals k10 * Vd (0.0010 * 371.2 =
    # 0.371) to within the difference between a median of products and a
    # product of medians.
    # ------------------------------------------------------------------
    lvc <- log(0.3712); label("Central volume of distribution V1 (L/kg)") # Table 1, 'Vd (mL/kg)' = 371.2 (306.2-386.3) mL/kg = 0.3712 L/kg
    lkel <- log(0.0010); label("Elimination rate constant from central k10 (1/min)") # Table 1, 'k10 (L/min)' = 0.0010 (0.0009-0.0012)
    lk12 <- log(0.0036); label("Rate constant central -> peripheral1 k12 (1/min)") # Table 1, 'k12 (L/min)' = 0.0036 (0.0026-0.0042)
    lk21 <- log(0.0011); label("Rate constant peripheral1 -> central k21 (1/min)") # Table 1, 'k21 (L/min)' = 0.0011 (0.0008-0.0013)

    # Residual error: the source fits each horse by nonlinear least squares
    # and reports no residual-error model or magnitude.
    propSd <- fixed(0); label("Proportional residual error; not reported in the source (fraction)") # not reported: individual WinSAAM fits, no residual model printed
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Open two-compartment model with elimination from central (PK
    # analysis, Methods). States carry amount per kg (ug/kg).
    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over L/kg is ug/L == ng/mL, the whole-blood assay units.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
