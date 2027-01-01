Nguyen_2023_milrinone <- function() {
  description <- paste(
    "Two-compartment pharmacokinetic model with zero-order input during mesh",
    "nebulization and linear elimination from the central compartment for",
    "inhaled milrinone in adult cardiac surgical patients with preoperative",
    "pulmonary hypertension (Nguyen 2023, Table 2). Typical values are the",
    "arithmetic means of 28 individual WinNonlin 5.3 (PK Model 10, 1/y_hat",
    "weighting) two-stage fits using back-calculated inhaled doses (mean",
    "1.52 mg, 30.5% of the 5 mg nominal nebulizer charge) delivered over the",
    "nebulization duration (10-30 min, mean 17 min). Apparent central volume",
    "(Vc/F) and clearance (Cl/F) are reported per kilogram body weight",
    "(required covariate WT), and micro-constants (kel, k12, k21) are derived",
    "from Cl/F, Vc/F, and the hybrid disposition rate constants alpha and",
    "beta. No population random-effects covariance matrix or residual-error SD",
    "was reported (two-stage individual fits), so the model is deterministic",
    "with propSd held at zero."
  )
  reference <- paste(
    "Nguyen AQ, Denault AY, Theoret Y, Varin F (2023).",
    "Inhaled milrinone in cardiac surgical patients: pharmacokinetic and",
    "pharmacodynamic exploration. Sci Rep 13:3557.",
    "doi:10.1038/s41598-023-29945-7.",
    "PMID: 36864229. PMCID: PMC9981759.",
    sep = " "
  )
  vignette <- "Nguyen_2023_milrinone"
  units <- list(time = "min", dosing = "mg", concentration = "ng/mL")
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Required scaling covariate. Nguyen 2023 Table 2 reports apparent",
        "central volume Vc/F (L/kg) and total body clearance Cl/F (L/h/kg)",
        "normalised by body weight; absolute per-subject values are recovered",
        "inside model() by multiplying by WT. Study cohort mean +/- SD:",
        "72 +/- 10 kg (Table 1)."
      ),
      source_name = "Weight"
    )
  )

  compartmentData <- list(
    central = list(analyte = "milrinone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "milrinone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "67 +/- 10 years (mean +/- SD)",
    weight_range = "72 +/- 10 kg (mean +/- SD)",
    sex_female_pct = 42.9,
    disease_state = paste(
      "Adults with preoperative pulmonary hypertension (sPAP > 35 mmHg or",
      "mPAP > 25 mmHg; recruitment sPAP 67 +/- 17 mmHg, range 36-90 mmHg)",
      "scheduled for elective cardiac surgery under cardiopulmonary bypass",
      "(CABG 1, single valve 12, complex 13, other 2; EuroSCORE II 8.0 +/- 8.7,",
      "range 1.2-46.4)"
    ),
    renal_function = paste(
      "Creatinine clearance 61 +/- 26 mL/min (normal 4, moderate impairment",
      "12, severe impairment 12)"
    ),
    dose_range = paste(
      "5 mg nominal milrinone lactate (50-80 ug/kg) nebulized via Aeroneb Pro",
      "mesh nebulizer before CPB over 10-30 min (mean 17 +/- 6 min);",
      "back-calculated inhaled dose 1.52 +/- 0.32 mg (30.5% of nominal; mean",
      "nebulization rate 0.086 +/- 0.044 mg/min, range 0.021-0.237 mg/min).",
      "Doses passed to central in this model represent the estimated inhaled",
      "dose (mg) infused zero-order over the nebulization duration."
    ),
    regions = "Canada (Montreal Heart Institute, Universite de Montreal, Montreal, QC)",
    notes = paste(
      "Demographics from Nguyen 2023 Table 1 (n = 28; 12 females, 16 males;",
      "height 165 +/- 7 cm; Parsonnet score 36 +/- 10; CPB duration",
      "116 +/- 72 min; NCT01725776). Serial arterial plasma samples were",
      "collected at 0, 2, 5, 10, 15 min during inhalation and 0, 3, 6, 9, 15,",
      "30, 60, 90, 120, 180, 240, 360, 480, 600 min post-inhalation, plus",
      "2 min after CPB initiation and 2 min after CPB weaning; HPLC-MS/MS",
      "assay with LLOQ 0.3125 ng/mL and intra-/inter-assay CV < 12%. One",
      "patient did not undergo CPB (included in inhalation-period PK only)",
      "and one patient lacked a pulmonary artery catheter (excluded from PD)."
    )
  )

  ini({
    # -------------------------------------------------------------------------
    # Two-compartment PK with zero-order input during nebulization (WinNonlin
    # Version 5.3, PK Model 10, 1/y_hat weighting) fitted to individual plasma
    # profiles (n = 28) using each patient's back-calculated inhaled dose.
    #
    # Nguyen 2023 Table 2 reports seven group means (+/- SD): Vc/F, Vss/F,
    # Cl/F, A, B, alpha, and beta. Because a linear two-compartment system has
    # four structural degrees of freedom, the four dose-independent disposition
    # parameters (Vc/F, Cl/F, alpha, beta) are transcribed verbatim below and
    # model() recovers kel, k21, k12, q, and vp via the standard identities:
    #
    #   kel = (cl / 60) / vc
    #   k21 = alpha * beta / kel
    #   k12 = alpha + beta - kel - k21
    #
    # At these typical values, kel = 0.01528 /min, k21 = 0.02595 /min,
    # k12 = 0.05737 /min, q = 0.006885 L/min/kg (0.413 L/h/kg), and
    # vp = 0.2653 L/kg, giving Vss/F = 0.3853 L/kg vs Table 2 0.39 L/kg (-1.2%).
    # -------------------------------------------------------------------------
    lvc <- log(0.12); label("Apparent central volume of distribution per kg body weight Vc/F (L/kg)") # Table 2 'Vc/F (L kg-1)' = 0.12 +/- 0.06
    lcl <- log(0.11); label("Apparent total body clearance per kg body weight Cl/F (L/h/kg)") # Table 2 'Cl/F (L h-1 kg-1)' = 0.11 +/- 0.05
    lalpha <- log(0.0944); label("Hybrid distribution rate constant alpha (1/min)") # Table 2 'alpha (min-1)' = 0.0944 +/- 0.0984
    lbeta <- log(0.0042); label("Hybrid terminal elimination rate constant beta (1/min)") # Table 2 'beta (min-1)' = 0.0042 +/- 0.0015

    # Individual two-stage fits only: marginal SDs are reported in Table 2
    # without a parameter correlation matrix (and independent sampling from
    # those marginals frequently violates alpha > kel > beta), and no residual
    # error variance was reported.
    propSd <- fixed(0); label("Proportional residual error; not reported by the source (fraction)") # WinNonlin 5.3 individual 1/y_hat fits; no residual SD reported
  })

  model({
    # 1. Per-subject structural parameters scaled by body weight (WT in kg).
    #    Table 2 Cl/F is in L/h/kg; divide by 60 to obtain cl in L/min so that
    #    all rate constants match units$time = "min".
    vc <- exp(lvc) * WT
    cl <- exp(lcl) * WT / 60
    alpha <- exp(lalpha)
    beta <- exp(lbeta)

    # 2. Micro-constants (1/min) from alpha * beta = kel * k21 and
    #    alpha + beta = kel + k12 + k21
    kel <- cl / vc
    k21 <- alpha * beta / kel
    k12 <- alpha + beta - kel - k21

    # 3. Derived clearance-scale equivalents (q in L/min; vp and vss in L)
    q <- k12 * vc
    vp <- q / k21
    vss <- vc + vp

    # 4. Two-compartment ODE system (zero-order nebulization input into central
    #    via event-table dur/rate on central; WinNonlin PK Model 10)
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and error: central in mg, vc in L -> mg/L = ug/mL;
    #    multiply by 1000 to convert to ng/mL (assay and Figures 2-3).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
