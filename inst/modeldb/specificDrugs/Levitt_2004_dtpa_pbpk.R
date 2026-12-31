Levitt_2004_dtpa_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, PKQuest). Human 13-compartment perfusion-limited",
    "extracellular whole-body and antecubital-vein ('arm') physiologically",
    "based pharmacokinetic model for intravenous 99mTc-DTPA (Levitt 2004 BMC",
    "Clin Pharmacol), fitted to simultaneous arterial and antecubital vein",
    "plasma measurements from Subject 2 of Cousins et al. 1999 (~15 s IV",
    "bolus). Twelve whole-body states (venous and arterial plasma water plus",
    "10 extracellular-accessible tissues: liver, intestine [paper's",
    "'portal'], muscle, kidney, heart, lung, skin, tendon, other connective",
    "tissue, and adipose; inert bone and impermeable brain [ecf = 0, flow",
    "passes directly to venous return] omitted as ODE states) use the",
    "PKQuest standardhuman2 extracellular physiology (Levitt 2003 BMC Clin",
    "Pharmacol 3:3 Table 6: 70 kg, 20% body lipid = 17.5 kg adipose, total",
    "extracellular water 17.46 L, cardiac output 5.6184 L/min, mecf = 1) and",
    "free-water mass-balance ODEs (Levitt 2002 BMC Clin Pharmacol 2:5",
    "Appendix I). Renal clearance (rclr = 0.096 L/min on free kidney water)",
    "is the sole solute-specific elimination parameter. A 13th",
    "paper-specific 'shunt' compartment models skin arteriovenous",
    "anastomoses (1 L/min/kg = 1 mL/min/g, skin extracellular water fraction",
    "0.60 * 0.70 = 0.42 L/kg); antecubital vein plasma concentration Carm is",
    "the flow-weighted sum of skin (0.25), muscle (0.05), adipose (0.075),",
    "other (0.10), and shunt (0.525) effluents (Eqs 1-4). Dual observations:",
    "arterial (Cc) and antecubital vein (Carm) plasma (cpm/L; model is",
    "linear in dose, so any radiotracer activity unit works identically).",
    "Deterministic single-subject fit with no IIV; placeholder 10%",
    "proportional residual SDs are fixed."
  )
  reference <- paste(
    "Levitt DG (2004). Physiologically based pharmacokinetic modeling of",
    "arterial - antecubital vein concentration difference. BMC Clin",
    "Pharmacol 4:2. doi:10.1186/1472-6904-4-2.",
    "PKQuest whole-body ODEs from Levitt DG (2002) BMC Clin Pharmacol 2:5,",
    "doi:10.1186/1472-6904-2-5 (Appendix I); standardhuman2 extracellular",
    "physiology from Levitt DG (2003) BMC Clin Pharmacol 3:3,",
    "doi:10.1186/1472-6904-3-3 (Table 6). 99mTc-DTPA data from Cousins C,",
    "Skehan SJ, Gupta N, Al-Nahhas A, Tait D, Myers MJ, Peters AM (1999).",
    "Clearance kinetics of solutes used to measure glomerular filtration",
    "rate. Nucl Med Commun 20:1047-1054.",
    sep = " "
  )
  vignette <- "Levitt_2004_arterial_antecubital_pbpk"
  units <- list(time = "min", dosing = "cpm", concentration = "cpm/L")
  dosing <- c("venous")
  paper_specific_compartments <- c("shunt")

  compartmentData <- list(
    muscle = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    tendon = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    other = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    intestine = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "plasma", verified = TRUE),
    venous = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "plasma", verified = TRUE),
    shunt = list(analyte = "99mTc-DTPA", units = "cpm", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body weight (PKQuest Wtot). Levitt 2004 Supplement 1 sets Wtot",
        "= 70 kg (body weight and absolute dose were not reported for Cousins",
        "1999 Subject 2, so dose was adjusted to 1,650,000 cpm = 6,600,000",
        "cpm/min * 0.25 min). Adipose weight is WT * (BODYFAT_PCT / 100) /",
        "0.80 and lean organ weights and flows scale by (WT - v_adipose) /",
        "52.5 kg."
      ),
      source_name = "Wtot"
    ),
    BODYFAT_PCT = list(
      description = "Percent total body lipid (whole-body fat fraction)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body lipid percentage (PKQuest Fat * 100). Levitt 2004",
        "Supplement 1 sets Fat = 0.2 (BODYFAT_PCT = 20%), matching the",
        "standard human reference (17.5 kg adipose at 80% lipid content in a",
        "70 kg human). Units: percent, 0-100."
      ),
      source_name = "Fat"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "adult patient undergoing diagnostic coronary arteriography for chest pain",
    weight_range = "not reported; modeled at standard 70 kg, 20% body lipid",
    sex_female_pct = 0,
    disease_state = paste(
      "Patient undergoing diagnostic coronary arteriography for chest pain",
      "(Cousins et al. 1999, Subject 2). Simultaneous arterial and antecubital",
      "venous plasma sampling (venous samples drawn 30 s after arterial)."
    ),
    dose_range = "IV bolus (~15 s = 0.25 min) of ~200 MBq 99mTc-DTPA; scaled in PKQuest to 1,650,000 cpm",
    regions = "UK (Cousins et al. 1999)",
    notes = paste(
      "Extracellular distribution only (mecf = 1, identical to PKQuest EDTA",
      "parameters in Levitt 2003 Table 6). Note that Levitt 2004 shifted the",
      "reported sampling times by +30 s (+0.5 min) to account for central",
      "venous mixing delay after bolus injection."
    )
  )

  paper_specific_parameters <- c(
    "f_antecubital_muscle",
    "f_antecubital_skin",
    "f_antecubital_adipose",
    "f_antecubital_other"
  )

  ini({
    # ---- DTPA-specific parameter (Levitt 2004 Methods, Supp 1) -------------
    lcl_renal <- log(0.096); label("Renal clearance rclr on free kidney water (L/min)") # Levitt 2004 Methods ('renal clearance was adjusted') and Supp 1 (rclr := 0.096; fitted)

    # ---- Standard-arm antecubital vein parameters (Levitt 2004 Fig 1, Results) --
    f_antecubital_muscle <- fixed(0.05); label("Fraction of antecubital vein blood flow draining skeletal muscle (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frmuscle = 0.05)
    f_antecubital_skin <- fixed(0.25); label("Fraction of antecubital vein blood flow draining skin (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frskin = 0.25)
    f_antecubital_adipose <- fixed(0.075); label("Fraction of antecubital vein blood flow draining adipose tissue (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' fradipose = 0.075)
    f_antecubital_other <- fixed(0.10); label("Fraction of antecubital vein blood flow draining other connective tissue (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frother = 0.1)
    lq_shunt_per_kg <- fixed(log(1.0)); label("Arteriovenous shunt blood flow per unit shunt tissue mass, 1/vshunt (L/min/kg)") # Levitt 2004 Results ('vshunt = 1 ml/min/gm' = 1 L/min/kg)

    # ---- Residual error placeholders (deterministic single-subject fit) ----
    propSd <- fixed(0.10); label("Proportional residual error for arterial plasma; not published, assumed placeholder (fraction)") # Not reported in Levitt 2004; assumed placeholder
    propSd_Carm <- fixed(0.10); label("Proportional residual error for antecubital vein plasma; not published, assumed placeholder (fraction)") # Not reported in Levitt 2004; assumed placeholder
  })

  model({
    # ---- 1. PKQuest standardhuman2 extracellular physiology (Levitt 2003 Table 6) --
    # Extracellular solute (mecf = 1, unbound fw = 1): each organ's water
    # volume is V_i * wfract_i * ecf_i. Blood plasma water fraction =
    # 0.82 * 0.595 = 0.4879 L/kg blood (2.68345 L in 5.5 kg blood).
    # Brain has ecf = 0 (impermeable blood-brain barrier), so brain blood
    # flow passes directly from arterial to venous without tissue uptake.
    rho_b <- 1.05
    watfrpl <- 0.93
    wfract_ecf_b <- 0.82 * 0.595
    bf <- rho_b * wfract_ecf_b

    v_adipose <- WT * BODYFAT_PCT * 0.01 / 0.80
    lean_scale <- (WT - v_adipose) / 52.5

    # Extracellular water volumes (L) from Levitt 2003 Table 6 (mecf = 1)
    vw_arterial <- 1.1 * lean_scale * wfract_ecf_b
    vw_venous <- 4.4 * lean_scale * wfract_ecf_b
    vw_liver <- 1.8 * lean_scale * 0.70 * 0.23
    vw_intestine <- 1.5 * lean_scale * 0.78 * 0.30
    vw_muscle <- 26.0 * lean_scale * 0.78 * 0.15
    vw_kidney <- 0.31 * lean_scale * 0.80 * 0.165
    vw_heart <- 0.33 * lean_scale * 0.80 * 0.25
    vw_lung <- 0.536 * lean_scale * 0.80 * 0.20
    vw_skin <- 2.6 * lean_scale * 0.70 * 0.60
    vw_tendon <- 3.0 * lean_scale * 0.85 * 1.00
    vw_other <- 5.524 * lean_scale * 0.85 * 0.80
    vw_adipose <- v_adipose * 0.20 * 1.00

    # Reference 1 kg shunt tissue with skin extracellular water (0.70 * 0.60 = 0.42 L/kg)
    vw_shunt <- 1.0 * 0.70 * 0.60

    # Unpack drug-specific and shunt parameters
    cl_renal <- exp(lcl_renal)
    q_shunt_per_kg <- exp(lq_shunt_per_kg)

    # Plasma-water convective flows rho_b * F_i * wfract_ecf_b (L plasma water/min)
    qw_liver <- 0.45 * lean_scale * bf
    qw_intestine <- 1.125 * lean_scale * bf
    qw_muscle <- 0.585 * lean_scale * bf
    qw_kidney <- 1.24 * lean_scale * bf
    qw_brain <- 0.784 * lean_scale * bf
    qw_heart <- 0.264 * lean_scale * bf
    qw_skin <- 0.26 * lean_scale * bf
    qw_tendon <- 0.03 * lean_scale * bf
    qw_other <- 0.1104 * lean_scale * bf
    qw_adipose <- 0.044 * v_adipose * bf
    qw_lung <- qw_liver + qw_intestine + qw_muscle + qw_kidney + qw_brain +
      qw_heart + qw_skin + qw_tendon + qw_other + qw_adipose
    qw_shunt <- q_shunt_per_kg * 1.0 * bf

    # ---- 2. Free extracellular water concentrations (cpm/L water) ----------
    c_arterial <- arterial / vw_arterial
    c_venous <- venous / vw_venous
    c_liver <- liver / vw_liver
    c_intestine <- intestine / vw_intestine
    c_muscle <- muscle / vw_muscle
    c_kidney <- kidney / vw_kidney
    c_heart <- heart / vw_heart
    c_lung <- lung / vw_lung
    c_skin <- skin / vw_skin
    c_tendon <- tendon / vw_tendon
    c_other <- other / vw_other
    c_adipose <- adipose / vw_adipose
    c_shunt <- shunt / vw_shunt

    # ---- 3. Flow-limited extracellular ODEs (Levitt 2002 App I, 2004 Eq 2) -
    d/dt(muscle) <- qw_muscle * (c_arterial - c_muscle)
    d/dt(kidney) <- qw_kidney * (c_arterial - c_kidney) - cl_renal * c_kidney
    d/dt(heart) <- qw_heart * (c_arterial - c_heart)
    d/dt(skin) <- qw_skin * (c_arterial - c_skin)
    d/dt(tendon) <- qw_tendon * (c_arterial - c_tendon)
    d/dt(other) <- qw_other * (c_arterial - c_other)
    d/dt(adipose) <- qw_adipose * (c_arterial - c_adipose)
    d/dt(intestine) <- qw_intestine * (c_arterial - c_intestine)
    d/dt(liver) <- qw_liver * c_arterial + qw_intestine * c_intestine -
      (qw_liver + qw_intestine) * c_liver
    d/dt(lung) <- qw_lung * (c_venous - c_lung)
    d/dt(arterial) <- qw_lung * (c_lung - c_arterial)
    d/dt(venous) <- qw_muscle * c_muscle + qw_kidney * c_kidney +
      qw_brain * c_arterial + qw_heart * c_heart + qw_skin * c_skin +
      qw_tendon * c_tendon + qw_other * c_other + qw_adipose * c_adipose +
      (qw_liver + qw_intestine) * c_liver - qw_lung * c_venous
    d/dt(shunt) <- qw_shunt * (c_arterial - c_shunt)

    # ---- 4. Observations: arterial (Cc) & antecubital vein (Carm) plasma ---
    fr_shunt <- 1 - f_antecubital_muscle - f_antecubital_skin - f_antecubital_adipose - f_antecubital_other
    c_arm <- f_antecubital_skin * c_skin + f_antecubital_muscle * c_muscle + f_antecubital_other * c_other +
      f_antecubital_adipose * c_adipose + fr_shunt * c_shunt

    # Convert free plasma-water concentration to plasma concentration (concunit = 4)
    Cc <- watfrpl * c_arterial
    Carm <- watfrpl * c_arm

    Cc ~ prop(propSd)
    Carm ~ prop(propSd_Carm)
  })
}
