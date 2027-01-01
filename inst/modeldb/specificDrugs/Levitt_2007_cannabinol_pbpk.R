Levitt_2007_cannabinol_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, PKQuest, flow-limited). Human physiologically based",
    "pharmacokinetic model for cannabinol with a three-compartment",
    "heterogeneous adipose blood-flow representation (Levitt 2007 BMC Clin",
    "Pharmacol), testing the adipose perfusion heterogeneity determined from",
    "6-day volatile-anesthetic kinetics against the 3-day intravenous",
    "cannabinol plasma data of Johansson et al. (1987). Thirteen perfused",
    "tissue compartments (liver, portal [splanchnic bed], muscle, kidney,",
    "brain, heart, lung, skin, tendon, other connective tissue, and three",
    "equal-mass adipose compartments with perfusion rates 0.095, 0.031, and",
    "0.0059 L/min/kg; inert bone mass is retained in total body mass) are",
    "linked between venous and arterial blood pools using the PKQuest Table 3",
    "standard-human physiology (70 kg, 20% body fat) scaled to individual WT",
    "and BODYFAT_PCT. Tissue/blood partition coefficients follow eqs. (2)-(4)",
    "from tissue lipid fractions (Table 3), organ water fractions (Levitt",
    "2003 Table 6), olive oil/water partition (257,000, Table 4), and fitted",
    "blood lipid fraction fl_blood = 0.0075 (adipose/blood partition 106.6).",
    "Elimination is flow-limited well-stirred hepatic clearance (1.0 L/min at",
    "study-mean total liver blood flow 1.78 L/min). Deterministic typical-value",
    "model (no IIV; propSd fixed at the reported average weighted residual",
    "error of 0.18). All parameters are FIXED at the paper's published values.",
    sep = " "
  )
  reference <- paste(
    "Levitt DG. Heterogeneity of human adipose blood flow. BMC Clin",
    "Pharmacol. 2007;7:1. doi:10.1186/1472-6904-7-1. PMID: 17239252.",
    "PMCID: PMC1797001. Organ water fractions from Levitt DG, The",
    "pharmacokinetics of the interstitial space in humans, BMC Clin",
    "Pharmacol 2003;3:3 (PMC194216, Table 6); PKQuest mass balance from",
    "Levitt DG, BMC Clin Pharmacol 2002;2:5 (PMC126244). Fitted to the",
    "20 mg 2-min IV infusion plasma data of Johansson E, Ohlsson A,",
    "Lindgren JE, Agurell S, Gillespie H, Hollister LE. Biomed Environ",
    "Mass Spectrom. 1987;14(9):495-499. doi:10.1002/bms.1200140904.",
    sep = " "
  )
  vignette <- "Levitt_2007_adipose_blood_flow_pbpk"
  units <- list(time = "min", dosing = "mg", concentration = "ug/L")
  dosing <- "venous"

  paper_specific_compartments <- c("adipose1", "adipose2", "adipose3")
  paper_specific_parameters <- c(
    "koil_water",
    "fperkg_adipose1",
    "fperkg_adipose2",
    "fperkg_adipose3"
  )

  compartmentData <- list(
    venous   = list(analyte = "cannabinol", units = "mg", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "cannabinol", units = "mg", specimen = "whole blood", verified = TRUE),
    liver    = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    portal   = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    muscle   = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    kidney   = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    brain    = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    heart    = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    lung     = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    skin     = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    tendon   = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    other    = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    adipose1 = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    adipose2 = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE),
    adipose3 = list(analyte = "cannabinol", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort mean body weight in Johansson et al. (1987) is 72.17 kg",
        "(Levitt 2007 Methods 'Cannabinoid data and PBPK model').",
        "Together with BODYFAT_PCT, WT scales non-adipose organ weights and",
        "blood flows linearly with non-adipose mass relative to the 70 kg,",
        "20% fat standard human (Table 3) and sets total adipose mass so",
        "total body fat equals WT * BODYFAT_PCT / 100."
      ),
      source_name = "weight"
    ),
    BODYFAT_PCT = list(
      description = "Percent total body fat",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Calculated body-fat percentage from Gallagher et al. (1996)",
        "regression using subjects' age, weight, and height; 15.1% for the",
        "cannabinol study cohort (25 years, 72.17 kg, 178.8 cm; Levitt 2007",
        "Methods 'Cannabinoid data and PBPK model'). Reference standard",
        "human in Table 3 has BODYFAT_PCT = 20%."
      ),
      source_name = "percent fat"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    age_median = "25 years (mean; normal young male volunteers)",
    weight_median = "72.17 kg (mean)",
    height_median = "178.8 cm (mean)",
    body_fat_pct = "15.1% (Gallagher 1996 regression)",
    sex_female_pct = 0,
    disease_state = "Healthy young adult male volunteers",
    dose_range = "20 mg deuterium-labelled cannabinol given as a 2-min IV infusion; plasma sampled by GC/MS for 3 days (Johansson et al. 1987)",
    regions = "USA / Sweden (Johansson et al. 1987)",
    notes = paste(
      "Levitt 2007 Methods ('Cannabinoid data and PBPK model') and Results",
      "('PBPK model for cannabinol and cannabidiol'). N = 3 heterogeneous",
      "adipose perfusion rates were carried unchanged from the 6-day",
      "volatile-anesthetic PBPK fit; only liver clearance (1.0 L/min) and",
      "blood lipid fraction (fLB = 0.0075, shared with cannabidiol) were",
      "adjusted. Deterministic fit to mean data; WRE = 0.18."
    )
  )

  ini({
    # ================= Compound-specific parameters =================
    lcl <- fixed(log(1.0)); label("Hepatic blood clearance at study-mean physiology (L/min)") # Results: '1.0 l/min for cannabinol (total liver blood flow = 1.78 l/min)'
    fl_blood <- fixed(0.0075); label("Blood lipid fraction (fraction)") # Table 3 'Blood' Fat Fraction = 0.0075; Methods/Results: optimal fLB = 0.0075
    koil_water <- fixed(257000); label("Olive oil-to-water partition coefficient (unitless)") # Table 4: Cannabinol Oil/Water = 257,000

    # ================= Heterogeneous adipose perfusion (N = 3) =================
    fperkg_adipose1 <- fixed(0.095);  label("Fast adipose compartment perfusion per kg (L/min/kg)")         # Table 1 & Table 3 'Adipose 1' = 0.095 l/Kg/min
    fperkg_adipose2 <- fixed(0.031);  label("Intermediate adipose compartment perfusion per kg (L/min/kg)") # Table 1 & Table 3 'Adipose 2' = 0.031 l/Kg/min
    fperkg_adipose3 <- fixed(0.0059); label("Slow adipose compartment perfusion per kg (L/min/kg)")         # Table 1 & Table 3 'Adipose 3' = 0.0059 l/Kg/min

    # ================= Residual error placeholder =================
    propSd <- fixed(0.18); label("Proportional residual error placeholder; equals paper WRE (fraction)") # Results: 'The WRE was 0.18 for cannabinol'
  })

  model({
    # ================= 1. Reference physiology (Table 3: 70 kg, 20% fat) =================
    v_ref_blood  <- 5.6
    v_ref_liver  <- 1.83
    v_ref_portal <- 1.525
    v_ref_muscle <- 26.43
    v_ref_kidney <- 0.3152
    v_ref_brain  <- 1.423
    v_ref_heart  <- 0.3355
    v_ref_lung   <- 0.5449
    v_ref_skin   <- 2.643
    v_ref_tendon <- 3.05
    v_ref_other  <- 5.616
    v_ref_bone   <- 4.0617 # inert mass (zero flow, zero fat); retained in body-mass scaling

    fl_liver   <- 0.02
    fl_portal  <- 0.016
    fl_muscle  <- 0.0136
    fl_kidney  <- 0.0136
    fl_brain   <- 0.0176
    fl_heart   <- 0.0136
    fl_lung    <- 0.0136
    fl_skin    <- 0.0136
    fl_tendon  <- 0.0136
    fl_other   <- 0.0136
    fl_adipose <- 0.8

    # Organ water fractions fW_i (Levitt 2003 PMC194216 Table 6, ref [12]).
    fw_blood   <- 0.82
    fw_liver   <- 0.70
    fw_portal  <- 0.78
    fw_muscle  <- 0.78
    fw_kidney  <- 0.80
    fw_brain   <- 0.80
    fw_heart   <- 0.80
    fw_lung    <- 0.80
    fw_skin    <- 0.70
    fw_tendon  <- 0.85
    fw_other   <- 0.85
    fw_adipose <- 0.20

    ref_non_adip_wt <- v_ref_blood + v_ref_liver + v_ref_portal + v_ref_muscle +
      v_ref_kidney + v_ref_brain + v_ref_heart + v_ref_lung + v_ref_skin +
      v_ref_tendon + v_ref_other + v_ref_bone
    ref_non_adip_fat <- v_ref_blood * 0.0075 + v_ref_liver * fl_liver +
      v_ref_portal * fl_portal + v_ref_muscle * fl_muscle +
      v_ref_kidney * fl_kidney + v_ref_brain * fl_brain +
      v_ref_heart * fl_heart + v_ref_lung * fl_lung + v_ref_skin * fl_skin +
      v_ref_tendon * fl_tendon + v_ref_other * fl_other

    fat_fr <- BODYFAT_PCT / 100
    lean_scale <- WT * (fl_adipose - fat_fr) / (fl_adipose * ref_non_adip_wt - ref_non_adip_fat)
    v_adipose_total <- WT - ref_non_adip_wt * lean_scale

    # ================= 2. Individual organ volumes (kg ~ L) =================
    v_blood    <- v_ref_blood  * lean_scale
    v_venous   <- 0.8 * v_blood
    v_arterial <- 0.2 * v_blood
    v_liver    <- v_ref_liver  * lean_scale
    v_portal   <- v_ref_portal * lean_scale
    v_muscle   <- v_ref_muscle * lean_scale
    v_kidney   <- v_ref_kidney * lean_scale
    v_brain    <- v_ref_brain  * lean_scale
    v_heart    <- v_ref_heart  * lean_scale
    v_lung     <- v_ref_lung   * lean_scale
    v_skin     <- v_ref_skin   * lean_scale
    v_tendon   <- v_ref_tendon * lean_scale
    v_other    <- v_ref_other  * lean_scale
    v_adipose1 <- v_adipose_total / 3
    v_adipose2 <- v_adipose_total / 3
    v_adipose3 <- v_adipose_total / 3

    # ================= 3. Individual blood flows (L/min, Table 3) =================
    q_liver    <- v_liver    * 0.25
    q_portal   <- v_portal   * 0.75
    q_hepatic  <- q_liver + q_portal
    q_muscle   <- v_muscle   * 0.0225
    q_kidney   <- v_kidney   * 4.0
    q_brain    <- v_brain    * 0.56
    q_heart    <- v_heart    * 0.8
    q_skin     <- v_skin     * 0.1
    q_tendon   <- v_tendon   * 0.01
    q_other    <- v_other    * 0.02
    q_adipose1 <- v_adipose1 * fperkg_adipose1
    q_adipose2 <- v_adipose2 * fperkg_adipose2
    q_adipose3 <- v_adipose3 * fperkg_adipose3

    co <- q_hepatic + q_muscle + q_kidney + q_brain + q_heart +
      q_skin + q_tendon + q_other + q_adipose1 + q_adipose2 + q_adipose3

    # ================= 4. Tissue/blood partition coefficients (eqs. 2-4) =================
    kbld_wat   <- fw_blood   + fl_blood   * koil_water
    pc_liver   <- (fw_liver   + fl_liver   * koil_water) / kbld_wat
    pc_portal  <- (fw_portal  + fl_portal  * koil_water) / kbld_wat
    pc_muscle  <- (fw_muscle  + fl_muscle  * koil_water) / kbld_wat
    pc_kidney  <- (fw_kidney  + fl_kidney  * koil_water) / kbld_wat
    pc_brain   <- (fw_brain   + fl_brain   * koil_water) / kbld_wat
    pc_heart   <- (fw_heart   + fl_heart   * koil_water) / kbld_wat
    pc_lung    <- (fw_lung    + fl_lung    * koil_water) / kbld_wat
    pc_skin    <- (fw_skin    + fl_skin    * koil_water) / kbld_wat
    pc_tendon  <- (fw_tendon  + fl_tendon  * koil_water) / kbld_wat
    pc_other   <- (fw_other   + fl_other   * koil_water) / kbld_wat
    pc_adipose <- (fw_adipose + fl_adipose * koil_water) / kbld_wat

    # ================= 5. Hepatic well-stirred clearance =================
    cl <- exp(lcl)
    q_hep_study <- (v_ref_liver * 0.25 + v_ref_portal * 0.75) *
      (72.17 * (fl_adipose - 0.151) / (fl_adipose * ref_non_adip_wt - ref_non_adip_fat))
    cl_liver_eff <- cl * (q_hepatic / q_hep_study)
    cl_int_liver <- q_hepatic * cl_liver_eff / (q_hepatic - cl_liver_eff)

    # ================= 6. Concentrations (mg/L, blood-equivalent effluent) =================
    c_venous   <- venous   / v_venous
    c_arterial <- arterial / v_arterial
    ce_liver   <- (liver    / v_liver)    / pc_liver
    ce_portal  <- (portal   / v_portal)   / pc_portal
    ce_muscle  <- (muscle   / v_muscle)   / pc_muscle
    ce_kidney  <- (kidney   / v_kidney)   / pc_kidney
    ce_brain   <- (brain    / v_brain)    / pc_brain
    ce_heart   <- (heart    / v_heart)    / pc_heart
    ce_lung    <- (lung     / v_lung)     / pc_lung
    ce_skin    <- (skin     / v_skin)     / pc_skin
    ce_tendon  <- (tendon   / v_tendon)   / pc_tendon
    ce_other   <- (other    / v_other)    / pc_other
    ce_adip1   <- (adipose1 / v_adipose1) / pc_adipose
    ce_adip2   <- (adipose2 / v_adipose2) / pc_adipose
    ce_adip3   <- (adipose3 / v_adipose3) / pc_adipose

    # ================= 7. Flow-limited mass balance ODEs (mg/min) =================
    d/dt(portal)   <- q_portal   * (c_arterial - ce_portal)
    d/dt(liver)    <- q_liver * c_arterial + q_portal * ce_portal -
      q_hepatic * ce_liver - cl_int_liver * ce_liver
    d/dt(muscle)   <- q_muscle   * (c_arterial - ce_muscle)
    d/dt(kidney)   <- q_kidney   * (c_arterial - ce_kidney)
    d/dt(brain)    <- q_brain    * (c_arterial - ce_brain)
    d/dt(heart)    <- q_heart    * (c_arterial - ce_heart)
    d/dt(skin)     <- q_skin     * (c_arterial - ce_skin)
    d/dt(tendon)   <- q_tendon   * (c_arterial - ce_tendon)
    d/dt(other)    <- q_other    * (c_arterial - ce_other)
    d/dt(adipose1) <- q_adipose1 * (c_arterial - ce_adip1)
    d/dt(adipose2) <- q_adipose2 * (c_arterial - ce_adip2)
    d/dt(adipose3) <- q_adipose3 * (c_arterial - ce_adip3)

    d/dt(lung)     <- co * (c_venous - ce_lung)
    d/dt(arterial) <- co * (ce_lung - c_arterial)
    d/dt(venous)   <- q_hepatic * ce_liver + q_muscle * ce_muscle +
      q_kidney * ce_kidney + q_brain * ce_brain + q_heart * ce_heart +
      q_skin * ce_skin + q_tendon * ce_tendon + q_other * ce_other +
      q_adipose1 * ce_adip1 + q_adipose2 * ce_adip2 + q_adipose3 * ce_adip3 -
      co * c_venous

    # ================= 8. Observation (ug/L; 1 mg/L = 1000 ug/L) =================
    Cc <- c_venous * 1000
    Cc ~ prop(propSd)
  })
}
