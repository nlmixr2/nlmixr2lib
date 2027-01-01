Levitt_2004_ketamine_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, PKQuest). Human 14-compartment perfusion-limited",
    "whole-body and antecubital-vein ('arm') physiologically based",
    "pharmacokinetic model for intravenous R-ketamine (Levitt 2004 BMC Clin",
    "Pharmacol), fitted to simultaneous arterial and arm-vein plasma",
    "concentrations from 10 healthy male subjects (Persson et al. 2002; mean",
    "WT 76 kg, 30-min constant IV infusion normalized to 1 mg ketamine HCl =",
    "868.13 ug free base). Thirteen whole-body states (venous and arterial",
    "blood plus 11 well-stirred flow-limited tissues: liver, intestine",
    "[paper's 'portal'], muscle, kidney, brain, heart, lung, skin, tendon,",
    "other connective tissue, and adipose; inert bone with zero flow",
    "omitted) use the PKQuest standardhuman2 physiology (Levitt 2003 BMC",
    "Clin Pharmacol 3:3 Table 6: 70 kg, 20% body lipid = 17.5 kg adipose at",
    "80% lipid, 52.5 kg lean mass, cardiac output 5.6184 L/min) and",
    "blood-side mass-balance ODEs (Levitt 2002 BMC Clin Pharmacol 2:5",
    "Appendix I). Tissue/plasma partition coefficients ktiss are 20",
    "(kidney), 10 (adipose), 2 (muscle), and 4 (all other tissues including",
    "liver), with fraction unbound in plasma freepl = 0.40 (60% protein",
    "bound) and blood-to-plasma ratio rblpl = 0.83. Hepatic elimination",
    "applies the Roberts-Rowland axial dispersion extraction ratio",
    "(dispersion number De = 0.3) to intrinsic clearance Tclr = 3.0 L/min on",
    "free liver water. A 14th paper-specific 'shunt' compartment models skin",
    "arteriovenous anastomoses (1 L/min/kg = 1 mL/min/g, skin partition);",
    "antecubital vein plasma concentration Carm is the flow-weighted sum of",
    "skin (0.25), muscle (0.05), adipose (0.075), other (0.10), and shunt",
    "(0.525) effluents (Eqs 1-4). Dual observations: arterial (Cc) and",
    "antecubital vein (Carm) plasma (ug/L = ng/mL). Deterministic mean-data",
    "fit with no IIV; placeholder 10% proportional residual SDs are fixed."
  )
  reference <- paste(
    "Levitt DG (2004). Physiologically based pharmacokinetic modeling of",
    "arterial - antecubital vein concentration difference. BMC Clin",
    "Pharmacol 4:2. doi:10.1186/1472-6904-4-2.",
    "PKQuest whole-body ODEs from Levitt DG (2002) BMC Clin Pharmacol 2:5,",
    "doi:10.1186/1472-6904-2-5 (Appendix I); standardhuman2 physiology from",
    "Levitt DG (2003) BMC Clin Pharmacol 3:3, doi:10.1186/1472-6904-3-3",
    "(Table 6). R-ketamine data from Persson J, Hasselstrom J, Maurset A,",
    "Oye I, Svensson JO, Almqvist O, Scheinin H, Gustafsson LL (2002).",
    "Pharmacokinetics and non-analgesic effects of S- and R-ketamines in",
    "healthy volunteers with normal and reduced metabolic capacity. Eur J",
    "Clin Pharmacol 57:869-875.",
    sep = " "
  )
  vignette <- "Levitt_2004_arterial_antecubital_pbpk"
  paper_specific_parameters <- c(
    "dn_liver",
    "f_antecubital_muscle",
    "f_antecubital_skin",
    "f_antecubital_adipose",
    "f_antecubital_other"
  )

  units <- list(time = "min", dosing = "ug", concentration = "ug/L")
  dosing <- c("venous")
  paper_specific_compartments <- c("shunt")

  compartmentData <- list(
    muscle = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    tendon = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    other = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    intestine = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "R-ketamine", units = "ug", specimen = "whole blood", verified = TRUE),
    venous = list(analyte = "R-ketamine", units = "ug", specimen = "whole blood", verified = TRUE),
    shunt = list(analyte = "R-ketamine", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Total body weight (PKQuest Wtot). Levitt 2004 Supplement 1 sets Wtot",
        "= 76 kg (mean weight of the 10 male volunteers in Persson et al.",
        "2002). Adipose weight is WT * (BODYFAT_PCT / 100) / 0.80 and lean",
        "organ weights and flows scale by (WT - v_adipose) / 52.5 kg."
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
        "Supplement 1 sets Fat = 0.2 (BODYFAT_PCT = 20%) for male volunteers.",
        "Standard human reference is 20% lipid (= 17.5 kg adipose at 80%",
        "lipid content in a 70 kg human). Units: percent, 0-100."
      ),
      source_name = "Fat"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "young adult men (plus one older subject aged 62 years)",
    weight_range = "mean 76 kg",
    sex_female_pct = 0,
    disease_state = paste(
      "Healthy adult male volunteers (Persson et al. 2002). Simultaneous",
      "arterial and indwelling arm-vein catheter plasma sampling of",
      "R-ketamine (180-min point averaged with S-ketamine due to scatter)."
    ),
    dose_range = "30-min IV infusion; plasma concentrations normalized per 1 mg ketamine HCl (= 868.13 ug free base)",
    regions = "Sweden / Norway (Persson et al. 2002)",
    notes = paste(
      "Mean arterial and antecubital vein dose-normalized plasma profiles",
      "(ug/L per mg ketamine HCl, equivalent to ng/mL per mg). In PKQuest,",
      "the 1 mg ketamine HCl salt dose is converted to free-base mass via",
      "1000 * 237 / (237 + 36) = 868.132 ug."
    )
  )

  ini({
    # ---- Ketamine-specific parameters (Levitt 2004 Methods, Supp 1) --------
    lclint <- log(3.0); label("Hepatic intrinsic clearance Tclr on free liver water (L/min)") # Levitt 2004 Methods ('Liver clearance was adjusted') and Supp 1 (Tclr[liver] := 3; fitted)
    dn_liver <- fixed(0.3); label("Roberts-Rowland hepatic axial dispersion number De (unitless)") # Levitt 2004 Supp 1 (De[liver] := 0.3)
    fu_plasma <- fixed(0.40); label("Fraction unbound in plasma freepl; 60% bound (fraction)") # Levitt 2004 Methods ('plasma protein binding fraction of 0.6 [30]') and Supp 1 (freepl := 0.4)
    bpr <- fixed(0.83); label("Blood-to-plasma concentration ratio rblpl (unitless)") # Levitt 2004 Supp 1 (rblpl := 0.83)

    # Tissue-to-plasma partition coefficients ktiss (Methods, Supp 1)
    lkp_kidney <- fixed(log(20.0)); label("Kidney tissue-to-plasma partition coefficient ktiss (unitless)") # Levitt 2004 Methods ('20 (kidney)') and Supp 1 (ktiss[kidney] := 20)
    lkp_adipose <- fixed(log(10.0)); label("Adipose tissue-to-plasma partition coefficient ktiss (unitless)") # Levitt 2004 Methods ('10 (adipose)') and Supp 1 (ktiss[lipid] := 10)
    lkp_muscle <- fixed(log(2.0)); label("Muscle tissue-to-plasma partition coefficient ktiss (unitless)") # Levitt 2004 Methods ('2 (muscle)') and Supp 1 (ktiss[muscle] := 2)
    lkp_rest <- fixed(log(4.0)); label("Tissue-to-plasma partition coefficient ktiss for all other tissues including liver (unitless)") # Levitt 2004 Methods ('4 (all other tissues)') and Supp 1 (ktiss[i] := 4)

    # ---- Standard-arm antecubital vein parameters (Levitt 2004 Fig 1, Results) --
    f_antecubital_muscle <- fixed(0.05); label("Fraction of antecubital vein blood flow draining skeletal muscle (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frmuscle = 0.05)
    f_antecubital_skin <- fixed(0.25); label("Fraction of antecubital vein blood flow draining skin (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frskin = 0.25)
    f_antecubital_adipose <- fixed(0.075); label("Fraction of antecubital vein blood flow draining adipose tissue (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' fradipose = 0.075)
    f_antecubital_other <- fixed(0.10); label("Fraction of antecubital vein blood flow draining other connective tissue (fraction)") # Levitt 2004 Fig 1 and Results ('standard arm' frother = 0.1)
    lq_shunt_per_kg <- fixed(log(1.0)); label("Arteriovenous shunt blood flow per unit shunt tissue mass, 1/vshunt (L/min/kg)") # Levitt 2004 Results ('vshunt = 1 ml/min/gm' = 1 L/min/kg)

    # ---- Residual error placeholders (deterministic mean-data fit) ---------
    propSd <- fixed(0.10); label("Proportional residual error for arterial plasma; not published, assumed placeholder (fraction)") # Not reported in Levitt 2004; assumed placeholder
    propSd_Carm <- fixed(0.10); label("Proportional residual error for antecubital vein plasma; not published, assumed placeholder (fraction)") # Not reported in Levitt 2004; assumed placeholder
  })

  model({
    # ---- 1. PKQuest standardhuman2 physiology (Levitt 2003 Table 6) --------
    rho_b <- 1.05       # blood density (kg/L)
    watfrpl <- 0.93     # plasma water fraction (L water / L plasma)

    v_adipose <- WT * BODYFAT_PCT * 0.01 / 0.80
    lean_scale <- (WT - v_adipose) / 52.5

    # Blood volumes (L) = blood mass (kg) / rho_b; tissue masses (kg)
    vb_arterial <- 1.1 * lean_scale / rho_b
    vb_venous <- 4.4 * lean_scale / rho_b
    v_liver <- 1.8 * lean_scale
    v_intestine <- 1.5 * lean_scale
    v_muscle <- 26.0 * lean_scale
    v_kidney <- 0.31 * lean_scale
    v_brain <- 1.4 * lean_scale
    v_heart <- 0.33 * lean_scale
    v_lung <- 0.536 * lean_scale
    v_skin <- 2.6 * lean_scale
    v_tendon <- 3.0 * lean_scale
    v_other <- 5.524 * lean_scale

    # Organ blood flows (L/min)
    q_liver <- 0.45 * lean_scale
    q_intestine <- 1.125 * lean_scale
    q_muscle <- 0.585 * lean_scale
    q_kidney <- 1.24 * lean_scale
    q_brain <- 0.784 * lean_scale
    q_heart <- 0.264 * lean_scale
    q_skin <- 0.26 * lean_scale
    q_tendon <- 0.03 * lean_scale
    q_other <- 0.1104 * lean_scale
    q_adipose <- 0.044 * v_adipose
    q_lung <- q_liver + q_intestine + q_muscle + q_kidney + q_brain +
      q_heart + q_skin + q_tendon + q_other + q_adipose
    q_liver_total <- q_liver + q_intestine

    # ---- 2. Drug-specific parameters and tissue/blood partitions -----------
    clint <- exp(lclint)
    q_shunt_per_kg <- exp(lq_shunt_per_kg)

    # Convert tissue/plasma ktiss to tissue/blood Kp = ktiss / bpr
    kp_kidney <- exp(lkp_kidney) / bpr
    kp_adipose <- exp(lkp_adipose) / bpr
    kp_muscle <- exp(lkp_muscle) / bpr
    kp_rest <- exp(lkp_rest) / bpr

    # Roberts-Rowland axial dispersion hepatic clearance (De = 0.3)
    cl_int_b <- clint * (fu_plasma / watfrpl) / bpr
    rn_liver <- cl_int_b / q_liver_total
    a_disp <- sqrt(1 + 4 * rn_liver * dn_liver)
    e_disp <- 1 - 4 * a_disp / (
      (1 + a_disp)^2 * exp((a_disp - 1) / (2 * dn_liver)) -
        (1 - a_disp)^2 * exp(-(a_disp + 1) / (2 * dn_liver))
    )
    cl_app_liver <- q_liver_total * e_disp / (1 - e_disp)

    # ---- 3. Blood-equivalent effluent concentrations (ug/L blood) ----------
    cb_arterial <- arterial / vb_arterial
    cb_venous <- venous / vb_venous
    cb_liver <- (liver / v_liver) / kp_rest
    cb_intestine <- (intestine / v_intestine) / kp_rest
    cb_muscle <- (muscle / v_muscle) / kp_muscle
    cb_kidney <- (kidney / v_kidney) / kp_kidney
    cb_brain <- (brain / v_brain) / kp_rest
    cb_heart <- (heart / v_heart) / kp_rest
    cb_lung <- (lung / v_lung) / kp_rest
    cb_skin <- (skin / v_skin) / kp_rest
    cb_tendon <- (tendon / v_tendon) / kp_rest
    cb_other <- (other / v_other) / kp_rest
    cb_adipose <- (adipose / v_adipose) / kp_adipose

    # Reference 1 kg shunt tissue with skin partition (kp_rest)
    cb_shunt <- (shunt / 1.0) / kp_rest

    # ---- 4. Flow-limited well-stirred ODEs (Levitt 2002 App I, 2004 Eq 2) --
    d/dt(muscle) <- q_muscle * (cb_arterial - cb_muscle)
    d/dt(kidney) <- q_kidney * (cb_arterial - cb_kidney)
    d/dt(brain) <- q_brain * (cb_arterial - cb_brain)
    d/dt(heart) <- q_heart * (cb_arterial - cb_heart)
    d/dt(skin) <- q_skin * (cb_arterial - cb_skin)
    d/dt(tendon) <- q_tendon * (cb_arterial - cb_tendon)
    d/dt(other) <- q_other * (cb_arterial - cb_other)
    d/dt(adipose) <- q_adipose * (cb_arterial - cb_adipose)
    d/dt(intestine) <- q_intestine * (cb_arterial - cb_intestine)
    d/dt(liver) <- q_liver * cb_arterial + q_intestine * cb_intestine -
      q_liver_total * cb_liver - cl_app_liver * cb_liver
    d/dt(lung) <- q_lung * (cb_venous - cb_lung)
    d/dt(arterial) <- q_lung * (cb_lung - cb_arterial)
    d/dt(venous) <- q_muscle * cb_muscle + q_kidney * cb_kidney +
      q_brain * cb_brain + q_heart * cb_heart + q_skin * cb_skin +
      q_tendon * cb_tendon + q_other * cb_other + q_adipose * cb_adipose +
      q_liver_total * cb_liver - q_lung * cb_venous
    d/dt(shunt) <- (q_shunt_per_kg * 1.0) * (cb_arterial - cb_shunt)

    # ---- 5. Observations: arterial (Cc) & antecubital vein (Carm) plasma ---
    fr_shunt <- 1 - f_antecubital_muscle - f_antecubital_skin - f_antecubital_adipose - f_antecubital_other
    cb_arm <- f_antecubital_skin * cb_skin + f_antecubital_muscle * cb_muscle + f_antecubital_other * cb_other +
      f_antecubital_adipose * cb_adipose + fr_shunt * cb_shunt

    # Convert whole-blood to plasma concentration (concunit = 4: Cp = Cb / bpr)
    Cc <- cb_arterial / bpr
    Carm <- cb_arm / bpr

    Cc ~ prop(propSd)
    Carm ~ prop(propSd_Carm)
  })
}
