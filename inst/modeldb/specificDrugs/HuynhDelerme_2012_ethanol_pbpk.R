HuynhDelerme_2012_ethanol_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited, five tissue compartments; ACSLX",
    "implementation of the Pastino et al. 1997 / Schlouch and Tardif 1999",
    "human inhalation PBPK model). Applied by Huynh-Delerme et al. 2012 to",
    "evaluate systemic blood ethanol exposure after excessive ethanol-based",
    "hand sanitizer (EBHS) disinfection in a poorly ventilated classroom.",
    "Fat, liver, rapidly perfused tissue, slowly perfused tissue and brain",
    "are flow-limited well-mixed compartments; venous blood is the algebraic",
    "flow-weighted mix of tissue effluents and arterial blood is the",
    "algebraic steady-state alveolar gas-exchange equilibrium coupling",
    "cardiac output and alveolar ventilation through the blood:air partition",
    "coefficient and fractional airway uptake (0.62). Saturable",
    "Michaelis-Menten hepatic elimination (Vmax, Km). Inhalation exposure",
    "enters via conc_air_mgm3 (mg/m^3, constant via params or time-varying",
    "in the event table) rather than as dose records. Deterministic",
    "typical-value model (no IIV, no residual error): all physiological,",
    "partition and metabolic parameters are literature constants for a 70 kg",
    "reference adult. Primary output Cc is mixed venous blood ethanol",
    "concentration (mg/L), alongside arterial blood, alveolar exhaled air,",
    "tissue concentrations and cumulative mass-balance accumulators."
  )
  reference <- paste(
    "Huynh-Delerme C, Artigou C, Bodin L, Tardif R, Charest-Tardif G,",
    "Verdier C, Sater N, Ould-Elhkim M, Desmares C. (2012).",
    "Short Communication: Is Ethanol-Based Hand Sanitizer Involved in Acute",
    "Pancreatitis after Excessive Disinfection?--An Evaluation with the Use",
    "of PBPK Model. J Toxicol 2012:959070.",
    "doi:10.1155/2012/959070. PMID 22577377. PMCID PMC3345231.",
    "Structure adapted from Pastino et al. (1997) Toxicol Appl Pharmacol",
    "145(1):147-157 and Schlouch and Tardif (1999) Universite de Montreal;",
    "physiological parameters from US EPA (2006) and partition coefficients",
    "from Pastino et al. (1997), all tabulated in Table 1."
  )
  vignette <- "HuynhDelerme_2012_ethanol"
  paper_specific_parameters <- c("f_abs_airway")
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    amount = "mg",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Table 1 specifies a 70 kg reference adult. Carried as a covariate so",
        "the model can be re-scaled: all five tissue volumes scale linearly",
        "with WT (total perfused fraction 0.91), while cardiac output,",
        "alveolar ventilation and hepatic Vmax scale allometrically as",
        "WT^0.75."
      ),
      source_name = "Body weight"
    )
  )

  compartmentData <- list(
    a_fat = list(analyte = "ethanol", units = "mg", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "ethanol", units = "mg", specimen = "tissue", verified = TRUE),
    a_rapidly_perfused = list(analyte = "ethanol", units = "mg", specimen = "tissue", verified = TRUE),
    a_slowly_perfused = list(analyte = "ethanol", units = "mg", specimen = "tissue", verified = TRUE),
    a_brain = list(analyte = "ethanol", units = "mg", specimen = "tissue", verified = TRUE),
    a_metabolized = list(analyte = "ethanol", units = "mg", specimen = "not applicable", verified = TRUE),
    a_inhaled = list(analyte = "ethanol", units = "mg", specimen = "not applicable", verified = TRUE),
    a_exhaled = list(analyte = "ethanol", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    age_range = "adult (index case: 46-year-old female teaching nurse; PBPK uses a 70 kg reference adult)",
    weight_range = "70 kg (Table 1 reference adult; no individual weights fitted)",
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "healthy reference adult (occupational exposure evaluation for a single case report of acute pancreatitis)",
    dose_range = paste(
      "Inhalation of classroom ethanol vapor from 180 ethanol-based hand",
      "sanitizer frictions (3 mL of 70% ethanol per friction, 30 persons x 3",
      "times/day over 2 days in a 116 m^3 classroom with 0.08 m^3/min",
      "defective ventilation): Day 1 piecewise mean 408 (0-3 h), 768 (3-6 h)",
      "and 1108 mg/m^3 (6-8 h); Day 2 piecewise mean 924 (0-3 h), 1224",
      "(3-6 h) and 1518 mg/m^3 (6-8 h) (Section 3.1, Figure 2, Table 2)."
    ),
    regions = "France (Afssaps / Anses case evaluation; PBPK model from Universite de Montreal)",
    notes = paste(
      "Forward deterministic toxicokinetic PBPK simulation, not a data fit,",
      "so n_subjects = 0 and n_studies = 0. All physiological parameters",
      "(US EPA 2006), rat tissue:air partition coefficients (Pastino et al.",
      "1997) and human hepatic metabolic constants (Schlouch and Tardif 1999)",
      "are reproduced verbatim from Table 1. No between-subject variability",
      "or residual error was modelled."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1 of Huynh-Delerme et al. (2012).
    # Every value is a fixed literature constant; nothing was estimated
    # from data in this paper.
    # =====================================================================
    qc_per_kg <- fixed(18); label("Cardiac output (L/h/kg^0.75)") # Table 1, 'Cardiac output (L/h/kg)^0.75' = 18
    q_alveolar_ventilation_per_kg <- fixed(18); label("Alveolar ventilation (L/h/kg^0.75)") # Table 1, 'Alveolar ventilation (L/h/kg)^0.75' = 18
    cov_wt_flow <- fixed(0.75); label("Allometric exponent on cardiac output, ventilation and Vmax (unitless)") # Table 1, '(L/h/kg)^0.75' and '(mg/h/kg)^0.75'
    f_abs_airway <- fixed(0.62); label("Fractional ethanol uptake in the airways (fraction)") # Table 1, 'Absorbed fraction' = 0.62

    # Fractions of cardiac output to each compartment (sum = 1.00) -- Table 1
    fq_fat <- fixed(0.05); label("Fat blood flow, fraction of cardiac output (fraction)") # Table 1, 'Fat' = 0.05
    fq_liver <- fixed(0.25); label("Liver blood flow, fraction of cardiac output (fraction)") # Table 1, 'Liver' = 0.25
    fq_rapidly_perfused <- fixed(0.39); label("Rapidly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, 'Rapidly perfused' = 0.39
    fq_slowly_perfused <- fixed(0.19); label("Slowly perfused tissue blood flow, fraction of cardiac output (fraction)") # Table 1, 'Slowly perfused' = 0.19
    fq_brain <- fixed(0.12); label("Brain blood flow, fraction of cardiac output (fraction)") # Table 1, 'Brain' = 0.12

    # Fractions of body volume (sum = 0.91) -- Table 1
    fvol_fat <- fixed(0.213); label("Fat volume, fraction of body weight (fraction)") # Table 1, 'Fat' = 0.213
    fvol_liver <- fixed(0.0257); label("Liver volume, fraction of body weight (fraction)") # Table 1, 'Liver' = 0.0257
    fvol_rapidly_perfused <- fixed(0.0443); label("Rapidly perfused tissue volume, fraction of body weight (fraction)") # Table 1, 'Rapidly perfused' = 0.0443
    fvol_slowly_perfused <- fixed(0.607); label("Slowly perfused tissue volume, fraction of body weight (fraction)") # Table 1, 'Slowly perfused' = 0.607
    fvol_brain <- fixed(0.02); label("Brain volume, fraction of body weight (fraction)") # Table 1, 'Brain' = 0.02

    # =====================================================================
    # Physicochemical and metabolic parameters -- Table 1.
    # Tissue:air partition coefficients are stored as tabulated and divided
    # by pc_blood_air inside model() to obtain tissue:blood coefficients.
    # =====================================================================
    pc_blood_air <- fixed(2280); label("Blood:air partition coefficient (unitless)") # Table 1, 'Blood: air' = 2280
    pc_fat_air <- fixed(226); label("Fat:air partition coefficient (unitless)") # Table 1, 'Fat: air' = 226
    pc_liver_air <- fixed(1730); label("Liver:air partition coefficient (unitless)") # Table 1, 'Liver: air' = 1730
    pc_rapidly_perfused_air <- fixed(2030); label("Rapidly perfused tissue:air partition coefficient (unitless)") # Table 1, 'Rapidly perfused: air' = 2030
    pc_slowly_perfused_air <- fixed(1710); label("Slowly perfused tissue:air partition coefficient (unitless)") # Table 1, 'Slowly perfused: air' = 1710
    pc_brain_air <- fixed(1870); label("Brain:air partition coefficient (unitless)") # Table 1, 'Brain: air' = 1870

    vmax_per_kg <- fixed(359.5); label("Maximum rate of hepatic ethanol metabolism (mg/h/kg^0.75)") # Table 1, 'Metabolism rate (mg/h/kg)^0.75' = 359.5
    km <- fixed(82.1); label("Michaelis-Menten affinity constant for hepatic ethanol metabolism (mg/L)") # Table 1, 'Affinity constant (mg/L)' = 82.1

    # =====================================================================
    # Inhalation exposure input (default 0 = clean air). Override via
    # rxSolve(params = c(conc_air_mgm3 = ...)) for constant exposure or
    # supply a time-varying conc_air_mgm3 column in events with
    # covsInterpolation = 'locf' for piecewise/dynamic classroom profiles.
    # =====================================================================
    conc_air_mgm3 <- fixed(0); label("Inhaled ethanol air concentration (mg/m^3)") # Section 3.1 / Table 2 scenario driver, default 0

    # No IIV and no residual error: deterministic literature PBPK model.
  })

  model({
    # -------------------------------------------------------------------
    # 1. Scaled physiological volumes (L), blood flows (L/h) and metabolic
    #    capacity (mg/h) from body weight WT (kg).
    # -------------------------------------------------------------------
    qc <- qc_per_kg * WT^cov_wt_flow
    qp <- q_alveolar_ventilation_per_kg * WT^cov_wt_flow

    q_fat <- fq_fat * qc
    q_liver <- fq_liver * qc
    q_rapidly_perfused <- fq_rapidly_perfused * qc
    q_slowly_perfused <- fq_slowly_perfused * qc
    q_brain <- fq_brain * qc

    v_fat <- fvol_fat * WT
    v_liver <- fvol_liver * WT
    v_rapidly_perfused <- fvol_rapidly_perfused * WT
    v_slowly_perfused <- fvol_slowly_perfused * WT
    v_brain <- fvol_brain * WT

    vmax <- vmax_per_kg * WT^cov_wt_flow

    # Tissue:blood partition coefficients derived from tissue:air / blood:air
    pc_fat <- pc_fat_air / pc_blood_air
    pc_liver <- pc_liver_air / pc_blood_air
    pc_rapidly_perfused <- pc_rapidly_perfused_air / pc_blood_air
    pc_slowly_perfused <- pc_slowly_perfused_air / pc_blood_air
    pc_brain <- pc_brain_air / pc_blood_air

    # -------------------------------------------------------------------
    # 2. Inhaled air concentration (mg/L = mg/m^3 / 1000).
    # -------------------------------------------------------------------
    ci <- conc_air_mgm3 / 1000

    # -------------------------------------------------------------------
    # 3. Tissue concentrations (mg/L), venous-effluent concentrations, and
    #    algebraic mixed-venous and steady-state arterial blood balances
    #    (Figure 1; Pastino et al. 1997 / Ramsey and Andersen 1984).
    # -------------------------------------------------------------------
    c_fat <- a_fat / v_fat
    cv_fat <- c_fat / pc_fat

    c_liver <- a_liver / v_liver
    cv_liver <- c_liver / pc_liver

    c_rapidly_perfused <- a_rapidly_perfused / v_rapidly_perfused
    cv_rapidly_perfused <- c_rapidly_perfused / pc_rapidly_perfused

    c_slowly_perfused <- a_slowly_perfused / v_slowly_perfused
    cv_slowly_perfused <- c_slowly_perfused / pc_slowly_perfused

    c_brain <- a_brain / v_brain
    cv_brain <- c_brain / pc_brain

    c_venous <- (
      q_fat * cv_fat +
      q_liver * cv_liver +
      q_rapidly_perfused * cv_rapidly_perfused +
      q_slowly_perfused * cv_slowly_perfused +
      q_brain * cv_brain
    ) / qc

    # Instantaneous alveolar gas exchange with fractional airway uptake f_abs
    c_arterial <- (qc * c_venous + qp * f_abs_airway * ci) / (qc + qp / pc_blood_air)
    c_alveolar <- c_arterial / pc_blood_air

    # Saturable Michaelis-Menten hepatic elimination (mg/h)
    r_metab <- vmax * cv_liver / (km + cv_liver)

    # -------------------------------------------------------------------
    # 4. Mass-balance ODE system (amounts in mg, time in h).
    # -------------------------------------------------------------------
    d/dt(a_fat) <- q_fat * (c_arterial - cv_fat)
    d/dt(a_rapidly_perfused) <- q_rapidly_perfused * (c_arterial - cv_rapidly_perfused)
    d/dt(a_slowly_perfused) <- q_slowly_perfused * (c_arterial - cv_slowly_perfused)
    d/dt(a_brain) <- q_brain * (c_arterial - cv_brain)
    d/dt(a_liver) <- q_liver * (c_arterial - cv_liver) - r_metab

    # Cumulative mass-balance accumulators (mg)
    d/dt(a_metabolized) <- r_metab
    d/dt(a_inhaled) <- qp * f_abs_airway * ci
    d/dt(a_exhaled) <- qp * c_alveolar

    # -------------------------------------------------------------------
    # 5. Outputs (mg/L for concentrations, mg for mass balance).
    #    Cc is mixed venous blood ethanol concentration, matching the
    #    systemic venous blood convention of Table 2 (BECP).
    # -------------------------------------------------------------------
    Cc <- c_venous
    Carterial <- c_arterial
    Cexhaled <- c_alveolar
    Cliver <- c_liver
    Cfat <- c_fat
    Cbrain <- c_brain
    Crapid <- c_rapidly_perfused
    Cslow <- c_slowly_perfused
    Ainhaled_net <- a_inhaled - a_exhaled
    Amass <- a_fat + a_liver + a_rapidly_perfused + a_slowly_perfused + a_brain + a_metabolized
  })
}
