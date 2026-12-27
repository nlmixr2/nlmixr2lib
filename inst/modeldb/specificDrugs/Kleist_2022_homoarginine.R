Kleist_2022_homoarginine <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order oral absorption",
    "and an additive endogenous baseline for orally supplemented",
    "L-homoarginine in healthy adult volunteers (Kleist 2022). Ideal body",
    "weight scales clearance and peripheral volume, and age scales the",
    "central volume. The predicted plasma homoarginine concentration is the",
    "supplement-derived concentration plus the individual endogenous",
    "baseline; baseline (untreated) and dose-related observations carry",
    "separate residual-error models."
  )
  reference <- paste(
    "Kleist CJ, Choe CU, Atzler D, Schonhoff M, Boger R, Schwedhelm E,",
    "Wicha SG (2022). Population kinetics of homoarginine and optimized",
    "supplementation for cardiovascular risk reduction. Amino Acids",
    "54(6):889-896. doi:10.1007/s00726-022-03169-x"
  )
  vignette <- "Kleist_2022_homoarginine"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  covariateData <- list(
    IBW = list(
      description = "Ideal body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect normalised to 75 kg on CL, (IBW/75)^1.4, and on the",
        "peripheral volume V3, (IBW/75)^1.27 (Kleist 2022 Table 2). The paper",
        "computes IBW from body height but does not print the formula; the",
        "cohort median IBW was 63.97 kg (range 47.05-93.23; Table 1).",
        "Time-fixed at baseline."
      ),
      source_name = "IBW"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect normalised to 29 years on the central volume V2,",
        "(AGE/29)^-1.86 (Kleist 2022 Table 2). Cohort median 28 years",
        "(range 21-61; Table 1)."
      ),
      source_name = "AGE"
    ),
    TRT_PHASE = list(
      description = paste(
        "Observation-type indicator selecting the residual-error model:",
        "1 = dose-related record (after an active homoarginine dose),",
        "0 = baseline record (pre-dose or placebo period)"
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline record)",
      notes = paste(
        "Kleist 2022 fitted a combined proportional + additive residual model",
        "to the baseline (endogenous-only) data and a proportional-only model",
        "to the dose-related concentrations (Results, 'A separate residual",
        "variability model was implemented for BSL and the dose-related",
        "homoarginine plasma concentrations'). The indicator only switches",
        "the residual error; it does not change the structural prediction.",
        "Set to 1 when simulating supplementation."
      ),
      source_name = "(not named in the paper)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL, V2, V3 and BSL; not retained in the final model (Kleist 2022 Methods)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; ideal body weight was retained instead (Kleist 2022 Discussion)."
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained (enters only through IBW)."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (Cockcroft-Gault, MDRD, CKD-EPI)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL; renal function was not retained (Kleist 2022 Methods and Discussion)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "homoarginine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "homoarginine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "homoarginine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "21-61 years",
    age_median = "28 years",
    weight_range = "48.75-108.1 kg",
    weight_median = "67.65 kg",
    sex_female_pct = 55,
    disease_state = "Healthy volunteers",
    dose_range = paste(
      "125 mg oral L-homoarginine single dose (run-in), then 125 mg once",
      "daily or placebo for 4 weeks in a double-blind crossover separated by",
      "a 4-week washout"
    ),
    regions = "Germany (Hamburg)",
    notes = paste(
      "Run-in plus placebo-controlled crossover supplementation study",
      "NCT02675660 (Atzler 2016). 22 participants received the run-in dose;",
      "two discontinued and were excluded. Plasma sampled at 0, 0.25, 0.5, 1,",
      "2, 4, 8, 24, 48, 72 and 120 h after the single dose and after the last",
      "dose of each period. Covariate distribution in Kleist 2022 Table 1",
      "(height 153.7-199.5 cm, median 172.3; IBW 47.05-93.23 kg, median",
      "63.97; Cockcroft-Gault eGFR 65.8-168.3 mL/min, median 117.8)."
    )
  )

  ini({
    # Structural parameters -- Kleist 2022 Table 2 (final model). Doses are
    # oral and bioavailability was not estimated, so CL, V2, V3 and Q are
    # apparent (relative to F) values.
    lcl <- log(3.67); label("Apparent clearance at IBW = 75 kg (L/h)") # Table 2, theta1 = 3.67 L/h
    lvc <- log(69.5); label("Apparent central volume at AGE = 29 years (L)") # Table 2, theta2 = 69.5 L
    lvp <- log(235); label("Apparent peripheral volume at IBW = 75 kg (L)") # Table 2, theta3 = 235 L
    lka <- log(0.924); label("First-order absorption rate constant (1/h)") # Table 2, theta4 = 0.924 1/h
    lq <- log(28.2); label("Apparent intercompartmental clearance (L/h)") # Table 2, theta5 = 28.2 L/h
    lc0 <- log(2.77); label("Endogenous homoarginine baseline concentration BSL (umol/L)") # Table 2, theta6 = 2.77 umol/L

    # Covariate effects (power form)
    e_ibw_cl <- 1.4; label("Power exponent of IBW on CL; reference 75 kg (unitless)") # Table 2, theta7 = 1.4
    e_age_vc <- -1.86; label("Power exponent of AGE on V2; reference 29 years (unitless)") # Table 2, theta8 = -1.86
    e_ibw_vp <- 1.27; label("Power exponent of IBW on V3; reference 75 kg (unitless)") # Table 2, theta9 = 1.27

    # Inter-individual variability, reported as variances (omega^2). IIV on
    # V3 was removed from the final model (Results).
    etalcl ~ 0.0225 # Table 2, omega1^2 = 0.0225 (15.1% CV)
    etalvc ~ 0.21 # Table 2, omega2^2 = 0.21 (48.3% CV)
    etalc0 ~ 0.0799 # Table 2, omega3^2 = 0.0799 (28.8% CV)

    # Residual error. The table caption says variances, but the rows are on
    # the SD scale: 15.5% CV with 95% CI 0.124-0.188, 0.267 umol/L, 25.6% CV
    # with 95% CI 0.237-0.274.
    propSd_Cc_baseline <- 0.155; label("Proportional residual SD of baseline records (fraction)") # Table 2, sigma proportional,baseline = 15.5% CV
    addSd_Cc_baseline <- 0.267; label("Additive residual SD of baseline records (umol/L)") # Table 2, sigma additive,baseline = 0.267 umol/L
    propSd_Cc_dosed <- 0.256; label("Proportional residual SD of dose-related records (fraction)") # Table 2, sigma proportional = 25.6% CV
  })

  model({
    # 1. Covariate terms (Table 2 equations)
    ibw_cl <- (IBW / 75)^e_ibw_cl
    age_vc <- (AGE / 29)^e_age_vc
    ibw_vp <- (IBW / 75)^e_ibw_vp

    # 2. Individual parameters (P_i = theta * exp(eta_i), Methods)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * ibw_cl
    vc <- exp(lvc + etalvc) * age_vc
    vp <- exp(lvp) * ibw_vp
    q <- exp(lq)
    c0 <- exp(lc0 + etalc0)

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system (amounts in mg)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation: Y_PRED = F + BSL (Methods). The paper reports
    # concentrations in umol/L and doses in mg without stating the
    # conversion; mg/L is converted with the molecular weight of
    # L-homoarginine free base, C7H16N4O2 = 188.23 g/mol.
    Cc <- central / vc * 1000 / 188.23 + c0

    # 6. Residual error: combined for baseline records (TRT_PHASE = 0),
    # proportional for dose-related records (TRT_PHASE = 1).
    propSd <- propSd_Cc_baseline * (1 - TRT_PHASE) + propSd_Cc_dosed * TRT_PHASE
    addSd <- addSd_Cc_baseline * (1 - TRT_PHASE)
    Cc ~ add(addSd) + prop(propSd)
  })
}
