Levitt_2007_isoflurane_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, PKQuest, flow-limited inhalation). Human physiologically",
    "based pharmacokinetic model for inhaled isoflurane with a",
    "three-compartment heterogeneous adipose blood-flow representation and",
    "16-compartment pulmonary perfusion-ventilation mismatch (Levitt 2007 BMC",
    "Clin Pharmacol), fitted to the 6-day uptake and washout end-tidal data of",
    "Yasuda et al. (1991). Thirteen systemic tissue compartments (liver, portal",
    "[splanchnic bed], muscle, kidney, brain, heart, skin, tendon, other",
    "connective tissue, three equal-mass adipose compartments with perfusion",
    "rates 0.095, 0.031, and 0.0059 L/min/kg, plus venous and arterial blood)",
    "connect to 16 equal-volume lung compartments (4 x 4 uncorrelated lognormal",
    "ventilation and perfusion quantile bins, Levitt 2002 Appendix V) and a",
    "venous-arterial shunt (8% anesthetized, 2% recovery/ambulatory). Three",
    "time periods (0-180 min anesthetized, 180-430 min recovery, >430 min",
    "ambulatory) govern alveolar ventilation, V/Q mismatch sigma (3, 1.5, 1),",
    "and shunt fraction during and after a 30-min constant inspired exposure.",
    "Default ventilation (3.65 L/min) matches the Yasuda sevoflurane-cohort",
    "isoflurane arm (Isoflurane_S: 72 kg, 13.4% fat); set q_alveolar_p1 = 3.9",
    "with WT = 76 kg, BODYFAT_PCT = 15.4% for the desflurane-cohort arm",
    "(Isoflurane_D). Distinct from the preclinical piglet two-compartment fits",
    "(Hsu_2026_isoflurane_*). Deterministic model; all parameters are FIXED.",
    sep = " "
  )
  reference <- paste(
    "Levitt DG. Heterogeneity of human adipose blood flow. BMC Clin",
    "Pharmacol. 2007;7:1. doi:10.1186/1472-6904-7-1. PMID: 17239252.",
    "PMCID: PMC1797001. 16-compartment lung V/Q mismatch equations from",
    "Levitt DG, BMC Clin Pharmacol 2002;2:5 (PMC126244, Appendix V); organ",
    "water fractions from Levitt DG, BMC Clin Pharmacol 2003;3:3 (PMC194216,",
    "Table 6); standard alveolar volume (3 L) from PKQuest Manual Section 7.2.",
    "Fitted to Yasuda N et al. Anesth Analg 1991;72:316-324 (Isoflurane_S)",
    "and Anesthesiology 1991;74:489-498 (Isoflurane_D).",
    sep = " "
  )
  vignette <- "Levitt_2007_adipose_blood_flow_pbpk"
  units <- list(
    time = "min",
    dosing = "(none; 30-min constant inspired isoflurane concentration P_insp = 1)",
    concentration = "P/P_insp (end-tidal to inspired partial-pressure ratio, unitless)"
  )
  dosing <- character(0)

  paper_specific_compartments <- c("adipose1", "adipose2", "adipose3")
  paper_specific_compartment_pattern <- "^lung_v[1-4]q[1-4]$"
  paper_specific_parameters <- c(
    "pc_blood_air",
    "pc_water_air",
    "pc_oil_air",
    "fperkg_adipose1",
    "fperkg_adipose2",
    "fperkg_adipose3",
    "fperkg_muscle_p3",
    "v_alveolar_ref",
    "q_alveolar_p1",
    "q_alveolar_p3_ratio",
    "sigma_vq_p1",
    "fshunt_p1",
    "fshunt_p23",
    "t_inhale",
    "t_period1",
    "t_period2"
  )

  compartmentData <- list(
    venous    = list(analyte = "isoflurane", units = "L*P_insp", specimen = "whole blood", verified = TRUE),
    arterial  = list(analyte = "isoflurane", units = "L*P_insp", specimen = "whole blood", verified = TRUE),
    liver     = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    portal    = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    muscle    = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    kidney    = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    brain     = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    heart     = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    skin      = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    tendon    = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    other     = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    adipose1  = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    adipose2  = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    adipose3  = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v1q1 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v1q2 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v1q3 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v1q4 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v2q1 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v2q2 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v2q3 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v2q4 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v3q1 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v3q2 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v3q3 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v3q4 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v4q1 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v4q2 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v4q3 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE),
    lung_v4q4 = list(analyte = "isoflurane", units = "L*P_insp", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort mean body weight: 72 kg for Isoflurane_S (sevoflurane study,",
        "Yasuda et al. 1991 Anesth Analg) and 76 kg for Isoflurane_D",
        "(desflurane study, Yasuda et al. 1991 Anesthesiology). Together with",
        "BODYFAT_PCT, scales Table 3 non-adipose organ weights and blood flows",
        "relative to the 70 kg, 20% fat standard human."
      ),
      source_name = "weight"
    ),
    BODYFAT_PCT = list(
      description = "Percent total body fat",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Gallagher et al. (1996) regression body-fat percentage: 13.4% for",
        "Isoflurane_S (23 y, 72 kg, 182 cm) and 15.4% for Isoflurane_D",
        "(25 y, 76 kg, 182 cm). Reference standard human in Table 3 has 20%."
      ),
      source_name = "calculated fat"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 2L,
    age_range = "mean 23 years (Isoflurane_S, n = 7) and 25 years (Isoflurane_D, n = 8)",
    weight_range = "mean 72 kg (Isoflurane_S) and 76 kg (Isoflurane_D)",
    height_median = "182 cm (mean in both studies)",
    body_fat_pct = "13.4% (Isoflurane_S) and 15.4% (Isoflurane_D)",
    sex_female_pct = 0,
    disease_state = "Healthy young adult male volunteers under general anesthesia (no surgical intervention)",
    dose_range = "30-min constant inspired isoflurane concentration with 65% N2O, followed by 6-7 days washout (Yasuda et al. 1991)",
    regions = "USA (UCSF; Yasuda et al. 1991)",
    notes = paste(
      "Levitt 2007 Methods ('Volatile anesthetic data and PBPK model') and",
      "Results. No metabolism or skin loss assumed (100% 6-day ventilatory",
      "recovery). Default q_alveolar_p1 = 3.65 L/min reproduces Isoflurane_S;",
      "set q_alveolar_p1 = 3.9 L/min for Isoflurane_D. Table 5 N = 3 WRE:",
      "Isoflurane_S 0.0575 / 0.169 / 0.125 (Periods 1 / 2 / 3); Isoflurane_D",
      "0.0375 / 0.131 / 0.119."
    )
  )

  ini({
    # ================= Partition coefficients at 37 C (Table 2) =================
    pc_blood_air <- fixed(1.33);  label("Blood-to-air partition coefficient at 37 C (unitless)") # Table 2 Isoflurane Blood/air = 1.33
    pc_water_air <- fixed(0.544); label("Water-to-air partition coefficient at 37 C (unitless)") # Table 2 Isoflurane Water/air = 0.544
    pc_oil_air   <- fixed(88.2);  label("Olive oil-to-air partition coefficient at 37 C (unitless)") # Table 2 Isoflurane Oil/air = 88.2

    # ================= Heterogeneous adipose perfusion (N = 3, Table 1 & 3) =================
    fperkg_adipose1 <- fixed(0.095);  label("Fast adipose compartment perfusion per kg (L/min/kg)")         # Table 1 & Table 3 'Adipose 1' = 0.095 l/Kg/min
    fperkg_adipose2 <- fixed(0.031);  label("Intermediate adipose compartment perfusion per kg (L/min/kg)") # Table 1 & Table 3 'Adipose 2' = 0.031 l/Kg/min
    fperkg_adipose3 <- fixed(0.0059); label("Slow adipose compartment perfusion per kg (L/min/kg)")         # Table 1 & Table 3 'Adipose 3' = 0.0059 l/Kg/min

    # Resting muscle perfusion in Period 3 (Table 3 = 0.0225; set to 0.225
    # to reproduce Figure 10 ambulatory exercise sensitivity check).
    fperkg_muscle_p3 <- fixed(0.0225); label("Muscle perfusion per kg during ambulatory Period 3 (L/min/kg)") # Table 3 'Muscle' = 0.0225; Fig 10 tests 0.225

    # ================= Pulmonary & 3-period ventilation/VQ/shunt parameters =================
    v_alveolar_ref      <- fixed(3.0);  label("Standard-human alveolar gas volume at 70 kg, 20% fat (L)")       # PKQuest Manual Sec 7.2: alveolar volume = 3 liters
    q_alveolar_p1       <- fixed(3.65); label("Anesthetized alveolar ventilation in Periods 1-2 (L/min)")       # Results: 3.65 L/min (Isoflurane_S); 3.9 L/min (Isoflurane_D)
    q_alveolar_p3_ratio <- fixed(1.35); label("Ambulatory-to-anesthetized alveolar ventilation ratio V3/V1 (unitless)") # Results: 'V3 is 1.35 (the optimal value for the N = 3 model) times V1'
    sigma_vq_p1         <- fixed(3.0);  label("Anesthetized lung V/Q mismatch multiplier in Period 1 (unitless)") # Results: optimal sigma = 3 (normal ambulatory = 1; Period 2 = sigma/2)
    fshunt_p1           <- fixed(0.08); label("Venous-arterial shunt fraction during anesthetized Period 1 (fraction)") # Methods: '8% during the first (anesthetized) period'
    fshunt_p23          <- fixed(0.02); label("Venous-arterial shunt fraction during Periods 2-3 (fraction)")   # Methods: 'reduced to the normal value of 2% during the second two periods'

    # ================= Protocol timing breakpoints (Methods) =================
    t_inhale  <- fixed(30);  label("Duration of constant inspired anesthetic uptake (min)") # Methods: 'administered for 30 minutes at a nearly constant inspired concentration'
    t_period1 <- fixed(180); label("End of anesthetized Period 1 (min)")                    # Methods: 'first period is from 0 to 180 minutes'
    t_period2 <- fixed(430); label("End of recovery Period 2 (min)")                        # Methods: 'second period was from 180 to 430 minutes'

    # ================= Residual error placeholder =================
    propSd <- fixed(0.0575); label("Proportional residual error placeholder; equals Period 1 N=3 WRE (fraction)") # Table 5 Isoflurane_S Period 1 N=3 WRE = 0.0575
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
    v_ref_bone   <- 4.0617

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
    v_alveolar <- v_alveolar_ref * lean_scale

    # ================= 3. Partition coefficients (eqs. 2-3, Table 2) =================
    koil_wat   <- pc_oil_air   / pc_water_air
    kbld_wat   <- pc_blood_air / pc_water_air
    pc_liver   <- (fw_liver   + fl_liver   * koil_wat) / kbld_wat
    pc_portal  <- (fw_portal  + fl_portal  * koil_wat) / kbld_wat
    pc_muscle  <- (fw_muscle  + fl_muscle  * koil_wat) / kbld_wat
    pc_kidney  <- (fw_kidney  + fl_kidney  * koil_wat) / kbld_wat
    pc_brain   <- (fw_brain   + fl_brain   * koil_wat) / kbld_wat
    pc_heart   <- (fw_heart   + fl_heart   * koil_wat) / kbld_wat
    pc_lung    <- (fw_lung    + fl_lung    * koil_wat) / kbld_wat
    pc_skin    <- (fw_skin    + fl_skin    * koil_wat) / kbld_wat
    pc_tendon  <- (fw_tendon  + fl_tendon  * koil_wat) / kbld_wat
    pc_other   <- (fw_other   + fl_other   * koil_wat) / kbld_wat
    pc_adipose <- (fw_adipose + fl_adipose * koil_wat) / kbld_wat

    # Effective blood-equivalent volume of each of the 16 equal-volume lung
    # compartments: V_lung_eff_ij = (pc_lung * v_lung + v_alveolar / pc_blood_air) / 16
    # (PKQuest Manual eq. 7.5 / Levitt 2002 Appendix I eqs. 5-7).
    v_lung_eff_16 <- (pc_lung * v_lung + v_alveolar / pc_blood_air) / 16

    # ================= 4. Time-varying protocol & physiological periods =================
    p_insp <- ifelse(t <= t_inhale, 1.0, 0.0)
    is_p1  <- ifelse(t <= t_period1, 1.0, 0.0)
    is_p2  <- ifelse(t > t_period1, ifelse(t <= t_period2, 1.0, 0.0), 0.0)
    is_p3  <- ifelse(t > t_period2, 1.0, 0.0)

    q_alveolar <- q_alveolar_p1 * (is_p1 + is_p2 + q_alveolar_p3_ratio * is_p3)
    fshunt     <- fshunt_p1 * is_p1 + fshunt_p23 * (is_p2 + is_p3)
    sigma_mult <- sigma_vq_p1 * is_p1 + (sigma_vq_p1 / 2) * is_p2 + 1.0 * is_p3

    # ================= 5. Individual blood flows (L/min, Table 3) =================
    q_liver    <- v_liver  * 0.25
    q_portal   <- v_portal * 0.75
    q_hepatic  <- q_liver + q_portal
    fperkg_muscle_t <- 0.0225 * (is_p1 + is_p2) + fperkg_muscle_p3 * is_p3
    q_muscle   <- v_muscle   * fperkg_muscle_t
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

    # ================= 6. 16-compartment lung lognormal V/Q weights =================
    # Levitt 2002 (PMC126244) Appendix V eqs. 24-28: uncorrelated bivariate
    # lognormal V and Q with normal human sigma_V = sigma_Q = 0.4 / sqrt(2),
    # scaled by sigma_mult (3 in Period 1, 1.5 in Period 2, 1 in Period 3).
    # Standard-normal quartile boundaries z1 = qnorm(0.25), z3 = qnorm(0.75).
    sig_sd <- sigma_mult * (0.4 / sqrt(2))
    z1 <- -0.6744897501960817
    z3 <-  0.6744897501960817
    w1 <- pnorm(z1 - sig_sd)
    w2 <- pnorm(-sig_sd) - w1
    w3 <- pnorm(z3 - sig_sd) - pnorm(-sig_sd)
    w4 <- 1 - pnorm(z3 - sig_sd)

    # Each region (v=i, q=j) gets ventilation weight w_i/4 and flow weight w_j/4.
    v1 <- q_alveolar * (w1 / 4)
    v2 <- q_alveolar * (w2 / 4)
    v3 <- q_alveolar * (w3 / 4)
    v4 <- q_alveolar * (w4 / 4)

    q_lung_perf <- (1 - fshunt) * co
    q1 <- q_lung_perf * (w1 / 4)
    q2 <- q_lung_perf * (w2 / 4)
    q3 <- q_lung_perf * (w3 / 4)
    q4 <- q_lung_perf * (w4 / 4)

    # ================= 7. Concentrations (blood-equivalent) =================
    c_venous   <- venous   / v_venous
    c_arterial <- arterial / v_arterial
    ce_liver   <- (liver    / v_liver)    / pc_liver
    ce_portal  <- (portal   / v_portal)   / pc_portal
    ce_muscle  <- (muscle   / v_muscle)   / pc_muscle
    ce_kidney  <- (kidney   / v_kidney)   / pc_kidney
    ce_brain   <- (brain    / v_brain)    / pc_brain
    ce_heart   <- (heart    / v_heart)    / pc_heart
    ce_skin    <- (skin     / v_skin)     / pc_skin
    ce_tendon  <- (tendon   / v_tendon)   / pc_tendon
    ce_other   <- (other    / v_other)    / pc_other
    ce_adip1   <- (adipose1 / v_adipose1) / pc_adipose
    ce_adip2   <- (adipose2 / v_adipose2) / pc_adipose
    ce_adip3   <- (adipose3 / v_adipose3) / pc_adipose

    # Pulmonary capillary blood concentrations leaving each of the 16 regions.
    cb_v1q1 <- lung_v1q1 / v_lung_eff_16
    cb_v1q2 <- lung_v1q2 / v_lung_eff_16
    cb_v1q3 <- lung_v1q3 / v_lung_eff_16
    cb_v1q4 <- lung_v1q4 / v_lung_eff_16
    cb_v2q1 <- lung_v2q1 / v_lung_eff_16
    cb_v2q2 <- lung_v2q2 / v_lung_eff_16
    cb_v2q3 <- lung_v2q3 / v_lung_eff_16
    cb_v2q4 <- lung_v2q4 / v_lung_eff_16
    cb_v3q1 <- lung_v3q1 / v_lung_eff_16
    cb_v3q2 <- lung_v3q2 / v_lung_eff_16
    cb_v3q3 <- lung_v3q3 / v_lung_eff_16
    cb_v3q4 <- lung_v3q4 / v_lung_eff_16
    cb_v4q1 <- lung_v4q1 / v_lung_eff_16
    cb_v4q2 <- lung_v4q2 / v_lung_eff_16
    cb_v4q3 <- lung_v4q3 / v_lung_eff_16
    cb_v4q4 <- lung_v4q4 / v_lung_eff_16

    # ================= 8. Systemic tissue ODEs (flow-limited, no metabolism) =================
    d/dt(portal)   <- q_portal   * (c_arterial - ce_portal)
    d/dt(liver)    <- q_liver * c_arterial + q_portal * ce_portal - q_hepatic * ce_liver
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

    # ================= 9. 16-compartment lung ODEs (eq. 7.6 + Appendix V) =================
    d/dt(lung_v1q1) <- q1 * (c_venous - cb_v1q1) + v1 * (p_insp - cb_v1q1 / pc_blood_air)
    d/dt(lung_v1q2) <- q2 * (c_venous - cb_v1q2) + v1 * (p_insp - cb_v1q2 / pc_blood_air)
    d/dt(lung_v1q3) <- q3 * (c_venous - cb_v1q3) + v1 * (p_insp - cb_v1q3 / pc_blood_air)
    d/dt(lung_v1q4) <- q4 * (c_venous - cb_v1q4) + v1 * (p_insp - cb_v1q4 / pc_blood_air)
    d/dt(lung_v2q1) <- q1 * (c_venous - cb_v2q1) + v2 * (p_insp - cb_v2q1 / pc_blood_air)
    d/dt(lung_v2q2) <- q2 * (c_venous - cb_v2q2) + v2 * (p_insp - cb_v2q2 / pc_blood_air)
    d/dt(lung_v2q3) <- q3 * (c_venous - cb_v2q3) + v2 * (p_insp - cb_v2q3 / pc_blood_air)
    d/dt(lung_v2q4) <- q4 * (c_venous - cb_v2q4) + v2 * (p_insp - cb_v2q4 / pc_blood_air)
    d/dt(lung_v3q1) <- q1 * (c_venous - cb_v3q1) + v3 * (p_insp - cb_v3q1 / pc_blood_air)
    d/dt(lung_v3q2) <- q2 * (c_venous - cb_v3q2) + v3 * (p_insp - cb_v3q2 / pc_blood_air)
    d/dt(lung_v3q3) <- q3 * (c_venous - cb_v3q3) + v3 * (p_insp - cb_v3q3 / pc_blood_air)
    d/dt(lung_v3q4) <- q4 * (c_venous - cb_v3q4) + v3 * (p_insp - cb_v3q4 / pc_blood_air)
    d/dt(lung_v4q1) <- q1 * (c_venous - cb_v4q1) + v4 * (p_insp - cb_v4q1 / pc_blood_air)
    d/dt(lung_v4q2) <- q2 * (c_venous - cb_v4q2) + v4 * (p_insp - cb_v4q2 / pc_blood_air)
    d/dt(lung_v4q3) <- q3 * (c_venous - cb_v4q3) + v4 * (p_insp - cb_v4q3 / pc_blood_air)
    d/dt(lung_v4q4) <- q4 * (c_venous - cb_v4q4) + v4 * (p_insp - cb_v4q4 / pc_blood_air)

    # ================= 10. Arterial (with venous-arterial shunt) & venous pools =================
    lung_blood_out <- q1 * (cb_v1q1 + cb_v2q1 + cb_v3q1 + cb_v4q1) +
      q2 * (cb_v1q2 + cb_v2q2 + cb_v3q2 + cb_v4q2) +
      q3 * (cb_v1q3 + cb_v2q3 + cb_v3q3 + cb_v4q3) +
      q4 * (cb_v1q4 + cb_v2q4 + cb_v3q4 + cb_v4q4)

    d/dt(arterial) <- fshunt * co * c_venous + lung_blood_out - co * c_arterial

    d/dt(venous) <- q_hepatic * ce_liver + q_muscle * ce_muscle +
      q_kidney * ce_kidney + q_brain * ce_brain + q_heart * ce_heart +
      q_skin * ce_skin + q_tendon * ce_tendon + q_other * ce_other +
      q_adipose1 * ce_adip1 + q_adipose2 * ce_adip2 + q_adipose3 * ce_adip3 -
      co * c_venous

    # ================= 11. Observations (P_end_tidal / P_insp and P_art / P_insp) =================
    # Ventilation-weighted end-tidal alveolar partial pressure (P / P_insp).
    Cc <- ((w1 / 4) * (cb_v1q1 + cb_v1q2 + cb_v1q3 + cb_v1q4) +
      (w2 / 4) * (cb_v2q1 + cb_v2q2 + cb_v2q3 + cb_v2q4) +
      (w3 / 4) * (cb_v3q1 + cb_v3q2 + cb_v3q3 + cb_v3q4) +
      (w4 / 4) * (cb_v4q1 + cb_v4q2 + cb_v4q3 + cb_v4q4)) / pc_blood_air
    C_arterial_gas <- c_arterial / pc_blood_air
    Cc ~ prop(propSd)
  })
}
