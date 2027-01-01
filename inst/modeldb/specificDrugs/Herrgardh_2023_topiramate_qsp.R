Herrgardh_2023_topiramate_qsp <- function() {
  description <- paste(
    "QSP. Multi-scale, multi-timescale digital twin for adiposity-driven",
    "insulin resistance in humans (Herrgardh 2023), calibrated to the",
    "Topiramate study (Bray 2003: obese adults on a 600 kcal/day deficit",
    "diet with placebo or topiramate 64, 96 or 192 mg/day for 24 weeks).",
    "Three published models are interconnected: the Hall 2011 whole-body",
    "body-composition model (glycogen, fat, lean, extracellular fluid,",
    "adaptive thermogenesis; time in days), the Dalla Man meal-response",
    "glucose-insulin model with the Herrgardh 2021 parameters (organ/tissue",
    "level) and the Brannmark adipocyte insulin-signalling model (cell",
    "level). A new insulin-resistance layer driven by log(fat mass /",
    "baseline fat mass) acts on endogenous glucose production, portal",
    "insulin secretion, liver and muscle glucose uptake and the adipocyte.",
    "Topiramate follows a two-compartment first-order-absorption PK model",
    "(Girgis 2010) and reduces energy intake by an Imax function of its",
    "plasma concentration. Baseline fat, lean, extracellular-fluid and",
    "glycogen masses and the resting metabolic rate are computed from",
    "baseline weight, height and age with the authors' calcInit.m",
    "equations. The drug-effect parameters were fitted with each week's",
    "daily dose given as ONE bolus at the start of that week (the authors'",
    "event table); daily dosing with these parameters gives a much larger",
    "effect. Deterministic: no IIV or residual error. A meal is a bolus of",
    "glucose (mg) into qsto1.",
    sep = " "
  )
  reference <- paste(
    "Herrgardh T, Simonsson C, Ekstedt M, Lundberg P, Stenkula KG, Nyman E,",
    "Gennemark P, Cedersund G (2023). A multi-scale digital twin for",
    "adiposity-driven insulin resistance in humans: diet and drug effects.",
    "Diabetol Metab Syndr 15:250. doi:10.1186/s13098-023-01223-6.",
    "Equations and parameter values from Additional file 1 (Tables S1-S11)",
    "and from the authors' code deposit",
    "(gitlab.liu.se/ISBgroup/projects/weight-driven_ir, commit 2f29ddb,",
    "scripts/models/multimodel.txt and scripts/results/*.mat), which is the",
    "as-run model and settles the points where the supplement differs.",
    sep = " "
  )
  vignette <- "Herrgardh_2023_insulin_resistance_digital_twin"
  dosing <- c("depot", "qsto1")

  units <- list(
    time = "day",
    dosing = "mg (topiramate into depot; meal glucose into qsto1)",
    concentration = "mg/L (topiramate Cc); glucose mmol/L; insulin pmol/L"
  )

  paper_specific_compartments <- c(
    "gly",
    "ecf",
    "fat",
    "lean",
    "at",
    "gp",
    "gt",
    "il",
    "ip",
    "qsto1",
    "qsto2",
    "qgut",
    "i_1",
    "i_d",
    "ipo",
    "ysec",
    "ins_f",
    "insx",
    "irm",
    "irp",
    "irins",
    "irip",
    "iri",
    "irs1",
    "irs1p",
    "irs1p307",
    "irs1307",
    "xfb",
    "xfbp",
    "pkb",
    "pkb308p",
    "pkb473p",
    "pkb308p473p",
    "mtorc1",
    "mtorc1a",
    "mtorc2",
    "mtorc2a",
    "as160",
    "as160p",
    "glut4m",
    "glut4",
    "s6k",
    "s6kp",
    "s6",
    "s6p",
    "gluin",
    "g6p"
  )
  paper_specific_parameters <- c(
    "at_init",
    "b_clgi",
    "b_diab",
    "b_egp",
    "b_empt",
    "b_glut",
    "b_ins",
    "coef_insulin_resistance_ir_expression",
    "f_adaptive_thermogenesis",
    "bradykinin",
    "f_thermic_effect_feeding",
    "d_empt",
    "dei_ss",
    "dmeal",
    "ei_restr",
    "etaf",
    "etal",
    "f_glucose",
    "f_carbohydrate_intake",
    "k_portal_liver",
    "glut1",
    "ins_offset",
    "insulin_secretion_basal",
    "joules",
    "k_irm_irp",
    "k_irins_irp",
    "k_irp_irip",
    "k_irip_iri",
    "k_irp_irm",
    "k_iri_irm",
    "k_irs1_irs1p",
    "k_irs1p_irs1",
    "k_irs1_irs1307",
    "k_irs1p_irs1p307",
    "k_irs1p307_irs1p",
    "k_irs1p307_irs1307",
    "k_irs1307_irs1",
    "k_xfb_xfbp",
    "k_xfbp_xfb",
    "k_pkb_pkb308p",
    "k_pkb308p_pkb",
    "k_pkb308p_pkb308p473p",
    "k_pkb473p_pkb308p473p",
    "k_pkb308p473p_pkb473p",
    "k_pkb473p_pkb",
    "k_mtorc1_mtorc1a_pkb308p473p",
    "k_mtorc1_mtorc1a_pkb308p",
    "k_mtorc1a_mtorc1",
    "k_mtorc2_mtorc2a",
    "k_mtorc2a_mtorc2",
    "k_as160p_as160",
    "k_as160_as160p_pkb308p473p",
    "k_as160_as160p_pkb473p",
    "k_glut4m_glut4",
    "k_glut4_glut4m",
    "k_transport_glut4",
    "k_s6kp_s6k",
    "k_s6p_s6",
    "k_s6k_s6kp",
    "k_s6_s6p",
    "k_g6p",
    "k_gastric_emptying_max",
    "k_gastric_emptying_min",
    "k_gluin",
    "k_gri",
    "kdelay_insulin_action",
    "k_insulin_binding",
    "k_plasma_slow_tissue",
    "k_renal_extraction",
    "responsivity_glucose_rate",
    "k_slow_tissue_plasma",
    "kglut",
    "kglutdeg",
    "kirdeg",
    "k_liver_plasma_insulin",
    "k_plasma_liver_insulin",
    "maintenance_energy_fat",
    "maintenance_energy_lean",
    "sf_adipocyte_tissue_uptake",
    "scale_uptake_adipocyte",
    "k_metabolism_g6p",
    "k_efflux_gluin",
    "k_influx_gluin",
    "ratio_energy_expenditure_rmr",
    "energy_density_fat",
    "energy_density_glycogen",
    "energy_density_lean",
    "scale_ir",
    "t50_intake_adaptation",
    "threshold_renal_extraction",
    "uptake_glucose_insulin_independent",
    "sf_divisor_glucose_transport_adipose",
    "energy_cost_physical_activity",
    "k_insulin_action_adipose"
  )

  compartmentData <- list(
    depot = list(
      analyte = "topiramate (absorption compartment)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "topiramate (plasma)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "topiramate (tissue)", units = "mg", specimen = "tissue", verified = TRUE),
    gly = list(analyte = "glycogen mass (whole body)", units = "kg", specimen = "not applicable", verified = TRUE),
    ecf = list(
      analyte = "extracellular fluid mass (held constant)",
      units = "kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat = list(analyte = "fat mass", units = "kg", specimen = "not applicable", verified = TRUE),
    lean = list(analyte = "lean tissue mass", units = "kg", specimen = "not applicable", verified = TRUE),
    at = list(analyte = "adaptive thermogenesis", units = "J/day", specimen = "not applicable", verified = TRUE),
    gp = list(
      analyte = "glucose mass in plasma and rapidly equilibrating tissues",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    gt = list(
      analyte = "glucose mass in slowly equilibrating tissues",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    il = list(analyte = "insulin mass in liver", units = "pmol/kg", specimen = "tissue", verified = TRUE),
    ip = list(analyte = "insulin mass in plasma", units = "pmol/kg", specimen = "plasma", verified = TRUE),
    qsto1 = list(analyte = "solid glucose in stomach", units = "mg", specimen = "administration site", verified = TRUE),
    qsto2 = list(
      analyte = "liquid glucose in stomach",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    qgut = list(analyte = "glucose in intestine", units = "mg", specimen = "administration site", verified = TRUE),
    i_1 = list(analyte = "delayed insulin signal, first stage", units = "pmol/L", specimen = "plasma", verified = TRUE),
    i_d = list(
      analyte = "delayed insulin signal acting on the liver",
      units = "pmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    ipo = list(analyte = "insulin in the portal vein", units = "pmol/kg", specimen = "plasma", verified = TRUE),
    ysec = list(
      analyte = "provision of new insulin to the beta-cell (glucose-driven secretion)",
      units = "pmol/kg/min",
      specimen = "tissue",
      verified = TRUE
    ),
    ins_f = list(
      analyte = "insulin acting on adipose tissue (above basal)",
      units = "pmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    insx = list(
      analyte = "remote insulin action on liver and muscle glucose uptake",
      units = "pmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    irm = list(
      analyte = "insulin receptor, membrane (adipocyte)",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    irp = list(
      analyte = "insulin receptor, phosphorylated, membrane",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    irins = list(
      analyte = "insulin receptor, insulin-bound",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    irip = list(
      analyte = "insulin receptor, internalized phosphorylated",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    iri = list(
      analyte = "insulin receptor, internalized dephosphorylated",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    irs1 = list(analyte = "IRS1, unphosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    irs1p = list(analyte = "IRS1, tyrosine-phosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    irs1p307 = list(
      analyte = "IRS1, phosphorylated at tyrosine and Ser307",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    irs1307 = list(
      analyte = "IRS1, phosphorylated at Ser307 only",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    xfb = list(
      analyte = "unidentified feedback intermediate X (Brannmark), inactive",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    xfbp = list(
      analyte = "unidentified feedback intermediate X (Brannmark), active",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    pkb = list(analyte = "PKB, unphosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    pkb308p = list(analyte = "PKB phosphorylated at T308", units = "% of total", specimen = "tissue", verified = TRUE),
    pkb473p = list(analyte = "PKB phosphorylated at S473", units = "% of total", specimen = "tissue", verified = TRUE),
    pkb308p473p = list(
      analyte = "PKB phosphorylated at T308 and S473",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    mtorc1 = list(analyte = "mTORC1, inactive", units = "% of total", specimen = "tissue", verified = TRUE),
    mtorc1a = list(analyte = "mTORC1, active", units = "% of total", specimen = "tissue", verified = TRUE),
    mtorc2 = list(analyte = "mTORC2, inactive", units = "% of total", specimen = "tissue", verified = TRUE),
    mtorc2a = list(analyte = "mTORC2, active", units = "% of total", specimen = "tissue", verified = TRUE),
    as160 = list(analyte = "AS160, unphosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    as160p = list(analyte = "AS160, phosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    glut4m = list(
      analyte = "GLUT4 at the plasma membrane",
      units = "% of baseline total",
      specimen = "tissue",
      verified = TRUE
    ),
    glut4 = list(analyte = "GLUT4 in the cytosol", units = "% of baseline total", specimen = "tissue", verified = TRUE),
    s6k = list(analyte = "S6K, unphosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    s6kp = list(analyte = "S6K, phosphorylated", units = "% of total", specimen = "tissue", verified = TRUE),
    s6 = list(
      analyte = "ribosomal protein S6, unphosphorylated",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    s6p = list(
      analyte = "ribosomal protein S6, phosphorylated",
      units = "% of total",
      specimen = "tissue",
      verified = TRUE
    ),
    gluin = list(
      analyte = "intracellular glucose (adipocyte)",
      units = "model units",
      specimen = "tissue",
      verified = TRUE
    ),
    g6p = list(
      analyte = "intracellular glucose-6-phosphate (adipocyte)",
      units = "model units",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight. Only its value at time 0 is used: it sets the initial fat, lean, extracellular-fluid and glycogen masses and the resting metabolic rate. Body weight then evolves as the model output bw.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Supply a time-constant column. Table S5 arms: 105.4 (placebo), 103.1 (64 mg), 101 (192 mg), 104.6 kg (96 mg).",
      source_name = "BWinit"
    ),
    HT = list(
      description = "Body height, used in the Jackson fat-mass regression and the Mifflin-St Jeor resting metabolic rate.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Table S5 arms: 166.5, 166.2, 166.1, 166.8 cm.",
      source_name = "height"
    ),
    AGE = list(
      description = "Age, used in the Jackson fat-mass regression and the Mifflin-St Jeor resting metabolic rate.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Table S5 arms: 43.6, 45.1, 44.7, 45 years.",
      source_name = "age"
    )
  )

  population <- list(
    species = "human",
    age_range = "18-75 years (arm means 43.6-45.1 years, Table S5)",
    weight_range = "arm mean baseline 101-105.4 kg (Table S5)",
    disease_state = "Obese but otherwise healthy adults in a weight-loss trial.",
    dose_range = "Topiramate 0 (placebo), 64, 96 and 192 mg/day after a weekly titration from 16 mg/day (Table S11), with a 600 kcal/day reduced-energy diet.",
    notes = paste(
      "Whole-body parameters estimated to digitised mean body-weight data of",
      "Bray 2003 (ref 22 of the paper): h1, dEIss and thalf to placebo;",
      "lmax, IC50 and h2 to the 64 and 192 mg/day arms; the 96 mg/day arm",
      "is the validation. Organ/tissue parameters are the Herrgardh 2021",
      "values (Table S3), not refitted. All arms were set up with the",
      "female Jackson fat-mass equation and the female Mifflin-St Jeor",
      "resting metabolic rate. The number of participants is not reported",
      "in Herrgardh 2023.",
      sep = " "
    )
  )

  ini({
    # Whole-body level (Hall 2011 body-composition model). Fixed values from
    # Table S6; the deposit file is
    # scripts/models/multimodel.txt (MODEL PARAMETERS block).
    joules <- fixed(4183); label("Joules per kcal used throughout the energy balance (J/kcal)") # Table S6 joules 4183
    f_carbohydrate_intake <- fixed(0.4); label("Carbohydrate fraction of energy intake (fraction)") # Table S6 fCIn 0.4
    ratio_energy_expenditure_rmr <- fixed(1.5); label("Physical activity factor: baseline energy expenditure / RMR (unitless)") # Table S6 PAE 1.5
    energy_density_lean <- fixed(7.6e6); label("Energy density of lean tissue (J/kg)") # Table S6 rhol 7.6e6
    energy_density_fat <- fixed(39.5e6); label("Energy density of fat (J/kg)") # Table S6 rhof 39.5e6
    energy_density_glycogen <- fixed(17.6e6); label("Energy density of glycogen (J/kg)") # Table S6 rhog 17.6e6
    maintenance_energy_fat <- fixed(13000); label("Fat-mass maintenance energy cost (J/kg/day)") # Table S6 gf 13000
    maintenance_energy_lean <- fixed(92000); label("Lean-mass maintenance energy cost (J/kg/day)") # Table S6 gl 92000
    etal <- fixed(960000); label("Energy cost of lean tissue synthesis (J/kg)") # Table S6 etal 960000
    etaf <- fixed(750000); label("Energy cost of fat synthesis (J/kg)") # Table S6 etaf 750000
    f_thermic_effect_feeding <- fixed(0.1); label("Thermic effect of feeding coefficient (fraction)") # Table S6 bTEF 0.1
    f_adaptive_thermogenesis <- fixed(0.14); label("Adaptive thermogenesis coefficient, as a fraction of the energy-intake change (fraction)") # Table S6 bAT 0.14
    time_constant_adaptive_thermogenesis <- fixed(14); label("Adaptive thermogenesis time constant (day)") # Table S6 tAT 14
    energy_cost_physical_activity <- fixed(30); label("Physical activity energy cost per kg body weight (J/kg/day)") # Table S6 delta 30; multimodel.txt delta = 30

    # Baseline adaptive thermogenesis (Table S5 / S10). The other baseline
    # masses and the resting metabolic rate are computed in model() from
    # WT, HT and AGE (calcInit.m).
    at_init <- fixed(0.1); label("Baseline adaptive thermogenesis (J/day)") # Table S5 ATinit 0.1; Table S10 AT(0)

    # Phenomenological energy intake (Equation 24; Table S5 Topiramate
    # column, estimated to the placebo weight data). Signs follow the
    # multimodel.txt form ei_init + dei_init - (dei_init - dei_ss) * hill;
    # Table S5 prints EIrestriction -600 and dEIss +72.85 under the
    # wholebody_level.txt form ei_init - dei_init + (dei_init - dei_ss) * hill
    # with dei_init = +600, so dEIss is entered here as -72.85.
    ei_restr <- fixed(-600); label("Prescribed signed change in energy intake at diet start (kcal/day)") # Table S5 EIrestriction -600
    dei_ss <- fixed(-72.848728668834810); label("Signed change in energy intake at steady state (kcal/day)") # Table S5 dEIss 72.848728668834810 (sign convention above); results/paramsPlacebo.mat
    t50_intake_adaptation <- fixed(19.999999526293507); label("Time at which half of the intake adaptation is reached (day)") # Table S5 thalf 19.999999526293507
    hill_intake_adaptation <- fixed(0.563148507725789); label("Hill coefficient of the energy-intake adaptation (unitless)") # Table S5 h1 0.563148507725789

    # Topiramate PK (Girgis 2010; Table S7) and its effect on energy intake.
    lka <- fixed(log(0.105)); label("Topiramate absorption rate constant (1/h)") # Table S7 Ka 0.105
    lvc <- fixed(log(4.61)); label("Topiramate central volume (L)") # Table S7 V 4.61
    lkel <- fixed(log(0.2625)); label("Topiramate elimination rate constant (1/h)") # Table S7 k10 0.2625 (= CL/V = 1.21/4.61)
    lk12 <- fixed(log(0.577)); label("Topiramate central-to-tissue rate constant (1/h)") # Table S7 K23 0.577
    lk21 <- fixed(log(0.0586)); label("Topiramate tissue-to-central rate constant (1/h)") # Table S7 K32 0.0586
    imax_topiramate <- fixed(0.161411312363267); label("Maximal fractional reduction of energy intake by topiramate (fraction)") # Table S5 lmax 0.161411312363267
    ic50 <- fixed(0.149118981539457); label("Topiramate concentration at half-maximal intake reduction (mg/L)") # Table S5 IC50 0.149118981539457
    hill_topiramate <- fixed(1); label("Hill coefficient of the topiramate effect (unitless)") # Table S5 h2 1

    # Insulin-resistance layer (Equations 1-5, 10-12; Table S6).
    scale_ir <- fixed(2.35); label("Mouse-to-human scaling of the organ-level insulin-resistance effects (unitless)") # Table S6 scale 2.35
    b_clgi <- fixed(0.605258205407204); label("Insulin-resistance effect on liver and muscle glucose uptake (unitless)") # Table S6 bCLGI 0.605258205407204
    b_egp <- fixed(1.142839561915420); label("Insulin-resistance effect on endogenous glucose production (unitless)") # Table S6 bEGP 1.142839561915420
    b_ins <- fixed(0.749598731223457); label("Insulin-resistance effect on portal insulin secretion (unitless)") # Table S6 bIns 0.749598731223457
    coef_insulin_resistance_ir_expression <- fixed(1.3696); label("Insulin-resistance effect on insulin-receptor expression (unitless)") # Table S6 bIR 1.3696
    b_glut <- fixed(1.5865); label("Insulin-resistance effect on GLUT4 expression (unitless)") # Table S6 bGLUT 1.5865
    b_diab <- fixed(0.8962); label("Insulin-resistance effect on the mTORC1-to-IRS1 feedback (unitless)") # Table S6 bdiabetes 0.8962

    # Organ/tissue level (Dalla Man meal model): Topiramate column of
    # Table S3, i.e. the Herrgardh 2021 values (multimodel.txt defaults).
    vc_glucose <- fixed(1.88); label("Glucose distribution volume (dL/kg)") # Table S3 Topiramate column (Herrgardh 2021) VG 1.88
    k_plasma_slow_tissue <- fixed(0.065); label("Glucose transfer, plasma to slow tissue (1/min)") # Table S3 Topiramate column (Herrgardh 2021) k1 0.065
    k_slow_tissue_plasma <- fixed(0.079); label("Glucose transfer, slow tissue to plasma (1/min)") # Table S3 Topiramate column (Herrgardh 2021) k2 0.079
    rbase_glucose <- fixed(95); label("Basal plasma glucose (mg/dL)") # Table S3 Topiramate column (Herrgardh 2021) Gb 95
    vc_insulin <- fixed(0.05); label("Insulin distribution volume (L/kg)") # Table S3 Topiramate column (Herrgardh 2021) VI 0.05
    k_liver_plasma_insulin <- fixed(0.19); label("Insulin transfer, liver to plasma (1/min)") # Table S3 Topiramate column (Herrgardh 2021) m1 0.19
    k_plasma_liver_insulin <- fixed(0.484); label("Insulin transfer, plasma to liver (1/min)") # Table S3 Topiramate column (Herrgardh 2021) m2 0.484
    kdeg_insulin_peripheral <- fixed(0.194); label("Peripheral insulin degradation (1/min)") # Table S3 Topiramate column (Herrgardh 2021) m4 0.194
    slope_hepatic_extraction_secretion <- fixed(0.0304); label("Slope of hepatic insulin extraction on secretion (min*kg/pmol)") # Table S3 Topiramate column (Herrgardh 2021) m5 0.0304
    rbase_hepatic_extraction <- fixed(0.6471); label("Intercept of hepatic insulin extraction (unitless)") # Table S3 Topiramate column (Herrgardh 2021) m6 0.6471
    rbase_insulin <- fixed(25); label("Basal plasma insulin (pmol/L)") # Table S3 Topiramate column (Herrgardh 2021) Ib 25
    insulin_secretion_basal <- fixed(1.8); label("Basal insulin secretion (pmol/kg/min)") # Table S3 Topiramate column (Herrgardh 2021) Sb 1.8
    k_gastric_emptying_max <- fixed(0.0558); label("Maximal gastric emptying rate (1/min)") # Table S3 Topiramate column (Herrgardh 2021) kmax 0.0558
    k_gastric_emptying_min <- fixed(0.008); label("Minimal gastric emptying rate (1/min)") # Table S3 Topiramate column (Herrgardh 2021) kmin 0.008
    ka_glucose <- fixed(0.057); label("Intestinal glucose absorption rate (1/min)") # Table S3 Topiramate column (Herrgardh 2021) kabs 0.057
    k_gri <- fixed(0.0558); label("Stomach grinding rate (1/min)") # Table S3 Topiramate column (Herrgardh 2021) kgri 0.0558
    f_glucose <- fixed(0.9); label("Fraction of absorbed glucose appearing in plasma (fraction)") # Table S3 Topiramate column (Herrgardh 2021) f 0.9
    b_empt <- fixed(0.82); label("Gastric emptying shape parameter b, as a fraction of the meal (fraction)") # Table S3 Topiramate column (Herrgardh 2021) b 0.82
    d_empt <- fixed(0.01); label("Gastric emptying shape parameter d, as a fraction of the meal (fraction)") # Table S3 Topiramate column (Herrgardh 2021) dd 0.01
    kprod_egp_extrapolated <- fixed(2.7); label("Extrapolated EGP at zero glucose and insulin (mg/kg/min)") # Table S3 Topiramate column (Herrgardh 2021) kp1 2.7
    slope_egp_glucose <- fixed(0.0021); label("Liver glucose effectiveness (1/min)") # Table S3 Topiramate column (Herrgardh 2021) kp2 0.0021
    slope_egp_insulin_delayed <- fixed(0.009); label("Amplitude of delayed insulin action on the liver (mg*L/kg/min/pmol)") # Table S3 Topiramate column (Herrgardh 2021) kp3 0.009
    slope_egp_insulin_portal <- fixed(0.0618); label("Amplitude of portal insulin action on the liver (mg/min/pmol)") # Table S3 Topiramate column (Herrgardh 2021) kp4 0.0618
    kdelay_insulin_action <- fixed(0.0079); label("Delay rate between insulin signal and insulin action (1/min)") # Table S3 Topiramate column (Herrgardh 2021) ki 0.0079
    k_insulin_action_adipose <- fixed(0.0331); label("Rate of insulin action on adipose tissue (1/min)") # Table S3 Topiramate column (Herrgardh 2021) p2U 0.0331
    responsivity_glucose_rate <- fixed(2.3); label("Pancreatic responsivity to the rate of glucose change (pmol*dL/kg/mg)") # Table S3 Topiramate column (Herrgardh 2021) K 2.3
    kout_provision <- fixed(0.05); label("Delay between glucose signal and insulin secretion (1/min)") # Table S3 Topiramate column (Herrgardh 2021) alpha 0.05
    responsivity_static_glucose <- fixed(0.11); label("Pancreatic responsivity to glucose (pmol*dL/kg/min/mg)") # Table S3 Topiramate column (Herrgardh 2021) beta 0.11
    k_portal_liver <- fixed(0.5); label("Transfer rate between portal vein and liver (1/min)") # Table S3 Topiramate column (Herrgardh 2021) gamma 0.5
    k_renal_extraction <- fixed(0.0005); label("Renal glucose extraction rate (1/min)") # Table S3 Topiramate column (Herrgardh 2021) ke10 0.0005
    threshold_renal_extraction <- fixed(339); label("Renal glucose extraction threshold (mg/kg)") # Table S3 Topiramate column (Herrgardh 2021) ke2 339
    dmeal <- fixed(78000); label("Meal size D in the gastric emptying function (mg)") # multimodel_pred.txt D = 78000, never changed by the scripts; Table S3 states D equals the 1 g/kg meal (101000 / 94759)

    # Organ/tissue parameters shared by both studies (Table S4; deposit values).
    uptake_glucose_insulin_independent <- fixed(0.830871862015361); label("Insulin-independent glucose utilisation (mg/kg/min)") # Table S4 Uii 0.831
    kin_insulin_action_remote <- fixed(0.047611502708533); label("Rate of remote insulin action build-up (1/min)") # Table S4 k1 0.0476 (multimodel.txt kI1)
    kout_insulin_action_remote <- fixed(0.042883597145619); label("Rate of remote insulin action decay (1/min)") # Table S4 k2 0.0429 (multimodel.txt kI2)
    vmax_muscle_uptake_basal <- fixed(0.881325333507003); label("Basal maximal muscle glucose uptake (mg/kg/min)") # Table S4 Vm 0.881
    slope_vmax_muscle_uptake_insulin <- fixed(0.040935870268503); label("Insulin-dependent increase in maximal muscle glucose uptake (mg*L/kg/min/pmol)") # Table S4 Vmx 0.0409
    km_muscle_uptake <- fixed(476.3512108268108); label("Michaelis-Menten constant of muscle glucose uptake (mg/kg)") # Table S4 Km 476
    vmax_liver_uptake_basal <- fixed(2.004669019320863); label("Basal maximal liver glucose uptake (mg/kg/min)") # Table S4 Vl 2.00
    slope_vmax_liver_uptake_insulin <- fixed(0.043932686418002); label("Insulin-dependent increase in maximal liver glucose uptake (mg*L/kg/min/pmol)") # Table S4 Vlx 0.0439
    km_liver_uptake <- fixed(354.8519629537153); label("Michaelis-Menten constant of liver glucose uptake (mg/kg)") # Table S4 Kl 355
    rbase_blood_flow_adipose <- fixed(3); label("Basal blood-flow term of adipose insulin delivery (not stated)") # Table S4 be 3
    bradykinin <- fixed(1); label("Bradykinin scaling of adipose blood flow (unitless)") # Table S4 bradykinin 1
    slope_blood_flow_insulin <- fixed(0.01); label("Insulin dependence of adipose blood flow (L/pmol)") # Table S1 kbf 0.01
    ins_offset <- fixed(7); label("Insulin offset in the adipose blood-flow term (pmol/L)") # Table S1 INSoffset 7
    sf_divisor_glucose_transport_adipose <- fixed(34); label("Adipose glucose transport scaling divisor (unitless)") # multimodel.txt pf = 34 (not printed in Additional file 1)
    sf_adipocyte_tissue_uptake <- fixed(2.1e-06); label("Scaling from adipocyte glucose transport to tissue uptake (not stated)") # Table S1 nC 2.1e-06
    k_transport_glut4 <- fixed(724.242); label("GLUT4-mediated glucose transport rate (not stated)") # Table S1 k8 724.242
    glut1 <- fixed(7042.19); label("GLUT1-mediated glucose transport (not stated)") # Table S1 glut1 7042.19
    scale_uptake_adipocyte <- fixed(0.178910658618042); label("Adipocyte glucose uptake scaling (unitless)") # Table S1 p1 0.179
    k_metabolism_g6p <- fixed(4.478155215098602); label("G6P metabolism rate (1/min)") # Table S1 p2 4.48
    k_efflux_gluin <- fixed(0.160881469168138); label("Intracellular glucose efflux rate (1/min)") # Table S1 p3 0.161
    k_influx_gluin <- fixed(2.627135664357424); label("Glucose influx rate into the adipocyte (not stated)") # Table S1 p4 2.63
    k_gluin <- fixed(2.136098648464447); label("Michaelis-Menten constant of hexokinase for intracellular glucose (not stated)") # Table S1 kgluin 2.14
    k_g6p <- fixed(11495.60694632059); label("Product-inhibition constant of hexokinase for G6P (not stated)") # Table S1 kG6P 11495
    v_g6pmax <- fixed(410.2032883752426); label("Maximal hexokinase rate (not stated)") # Table S1 VG6Pmax 410

    # Adipocyte insulin signalling (Brannmark), as-run values from
    # multimodel.txt; Table S1 prints Brannmark 2013 values that differ for
    # k1a, k1basal, k1c, k1d, k1f, k1g, k1r, k7f and k7b (see the vignette).
    k_insulin_binding <- fixed(0.633); label("Insulin binding to IR (L/pmol/min)") # multimodel.txt k1a 0.633; Table S1 0.633141
    k_irm_irp <- fixed(0.0368); label("Basal IR phosphorylation (1/min)") # multimodel.txt k1basal 0.0368; Table S1 0.0331338
    k_irins_irp <- fixed(0.877); label("IR phosphorylation after insulin binding (1/min)") # multimodel.txt k1c 0.877; Table S1 0.876805
    k_irp_irip <- fixed(31.0); label("IR internalization (1/min)") # multimodel.txt k1d 31.0; Table S1 31.012
    k_irip_iri <- fixed(0.368); label("IR dephosphorylation by X (1/min/%)") # multimodel.txt k1f 0.368; Table S1 1839.58 does not balance the Table S8 steady state
    k_irp_irm <- fixed(1940); label("Basal IR dephosphorylation (1/min)") # multimodel.txt k1g 1940; Table S1 1944.11
    k_iri_irm <- fixed(0.547); label("IR recycling to the membrane (1/min)") # multimodel.txt k1r 0.547; Table S1 0.547061
    k_irs1_irs1p <- fixed(3.22728); label("IRS1 tyrosine phosphorylation by IR (1/min/%)") # Table S1 k2a 3.22728
    k_irs1p_irs1 <- fixed(3424.35); label("IRS1 tyrosine dephosphorylation (1/min)") # Table S1 k2b 3424.35
    k_irs1p_irs1p307 <- fixed(5758.78); label("IRS1 Ser307 phosphorylation by mTORC1 (1/min/%)") # Table S1 k2c 5758.78
    k_irs1p307_irs1p <- fixed(280.753); label("IRS1 tyrosine re-phosphorylation of the Ser307 form (1/min)") # Table S1 k2d 280.753
    k_irs1p307_irs1307 <- fixed(2.9131); label("IRS1 tyrosine dephosphorylation of the double form (1/min)") # Table S1 k2f 2.9131
    k_irs1307_irs1 <- fixed(0.267089); label("IRS1 Ser307 dephosphorylation (1/min)") # Table S1 k2g 0.267089
    k_irs1_irs1307 <- fixed(0.0422768); label("Basal IRS1 Ser307 phosphorylation (1/min)") # Table S1 k2basal 0.0422768
    k_xfb_xfbp <- fixed(0.00137731); label("Activation of X by IRS1 (1/min/%)") # Table S1 k3a 0.00137731
    k_xfbp_xfb <- fixed(0.0987558); label("Deactivation of X (1/min)") # Table S1 k3b 0.0987558
    k_pkb_pkb308p <- fixed(5790.17); label("PKB T308 phosphorylation by IRS1 (1/min/%)") # Table S1 k4a 5790.17
    k_pkb308p_pkb <- fixed(34.7965); label("PKB T308 dephosphorylation (1/min)") # Table S1 k4b 34.7965
    k_pkb308p_pkb308p473p <- fixed(4.45581); label("PKB S473 phosphorylation by mTORC2 (1/min/%)") # Table S1 k4c 4.45581
    k_pkb473p_pkb308p473p <- fixed(42.8395); label("PKB T308 phosphorylation of the S473 form (1/min/%)") # Table S1 k4e 42.8395
    k_pkb308p473p_pkb473p <- fixed(143.597); label("PKB T308 dephosphorylation of the double form (1/min)") # Table S1 k4f 143.597
    k_pkb473p_pkb <- fixed(0.536145); label("PKB S473 dephosphorylation (1/min)") # Table S1 k4h 0.536145
    k_mtorc1_mtorc1a_pkb308p473p <- fixed(1.8423); label("mTORC1 activation by doubly phosphorylated PKB (1/min/%)") # Table S1 k5a1 1.8423
    k_mtorc1_mtorc1a_pkb308p <- fixed(0.055064); label("mTORC1 activation by T308-phosphorylated PKB (1/min/%)") # Table S1 k5a2 0.055064
    k_mtorc1a_mtorc1 <- fixed(24.826); label("mTORC1 deactivation (1/min)") # Table S1 k5b 24.826
    k_mtorc2_mtorc2a <- fixed(0.0857515); label("mTORC2 activation by internalized IR (1/min/%)") # Table S1 k5c 0.0857515
    k_mtorc2a_mtorc2 <- fixed(1.06013); label("mTORC2 deactivation (1/min)") # Table S1 k5d 1.06013
    k_as160_as160p_pkb308p473p <- fixed(2.65168); label("AS160 phosphorylation by doubly phosphorylated PKB (1/min/%)") # Table S1 k6f1 2.65168
    k_as160_as160p_pkb473p <- fixed(36.9348); label("Maximal AS160 phosphorylation by S473 PKB (1/min)") # Table S1 k6f2 36.9348
    ec50_pkb473p_as160 <- fixed(30.5424); label("Half-saturation of AS160 phosphorylation by S473 PKB (%)") # Table S1 km6 30.5424
    hill_pkb473p_as160 <- fixed(2.13707); label("Hill coefficient of AS160 phosphorylation by S473 PKB (unitless)") # Table S1 n6 2.13707
    k_as160p_as160 <- fixed(65.1841); label("AS160 dephosphorylation (1/min)") # Table S1 k6b 65.1841
    k_glut4_glut4m <- fixed(51.0); label("GLUT4 translocation to the membrane (1/min/%)") # multimodel.txt k7f 51.0; Table S1 50.9829
    k_glut4m_glut4 <- fixed(2290); label("GLUT4 endocytosis (1/min)") # multimodel.txt k7b 2290; Table S1 2285.97
    k_s6k_s6kp <- fixed(0.12981); label("Maximal S6K phosphorylation by mTORC1 (1/min)") # Table S1 k9f1 0.12981
    ec50_mtorc1a_s6k <- fixed(5872.68); label("Half-saturation of S6K phosphorylation by mTORC1 (%)") # Table S1 km9 5872.68
    hill_mtorc1a_s6k <- fixed(0.985466); label("Hill coefficient of S6K phosphorylation (unitless)") # Table S1 n9 0.985466
    k_s6kp_s6k <- fixed(0.0444092); label("S6K dephosphorylation (1/min)") # Table S1 k9b1 0.0444092
    k_s6_s6p <- fixed(3.3289); label("S6 phosphorylation by S6K (1/min/%)") # Table S1 k9f2 3.3289
    k_s6p_s6 <- fixed(30.9967); label("S6 dephosphorylation (1/min)") # Table S1 k9b2 30.9967

    # IR and GLUT4 turnover added in Herrgardh 2023 (Equations 13-20; Table S2).
    ksyn_insulin_receptor <- fixed(0.0323845); label("IR protein expression rate (%/min)") # Table S2 kIR 0.0323845
    kirdeg <- fixed(1); label("Internalized IR degradation rate (1/min)") # Table S2 kIRdeg 1
    kglut <- fixed(62.81266); label("GLUT4 protein expression rate (%/min)") # Table S2 kGLUT 62.81266
    kglutdeg <- fixed(1); label("Membrane GLUT4 degradation rate (1/min)") # Table S2 kGLUTdeg 1
  })
  model({
    # Time is in days. The organ/tissue and cell levels are written in
    # minutes and multiplied by tconv; the topiramate PK is written in hours
    # and multiplied by tconvd (multimodel.txt 'merging' block).
    tconv <- 24 * 60
    tconvd <- 24

    # ---- Baseline body composition from WT, HT, AGE (calcInit.m) ----
    # Female Jackson fat-mass regression and female Mifflin-St Jeor resting
    # metabolic rate, applied to every Topiramate-study arm by the authors.
    bw_init <- WT
    f_init <- (WT / 100) * (0.14 * AGE + 39.96 * log(WT / ((0.01 * HT)^2)) - 102.01)
    rmr_init <- (9.99 * WT + 6.25 * HT - 4.92 * AGE - 161) * 4.184e3
    ecf_init <- 0.7 * 0.235 * WT
    gly_init <- (1 + 2.7) * 0.5
    l_init <- WT - f_init - ecf_init - (1 + 2.7) * gly_init

    # ---- Insulin resistance (Equations 1-5 and 10-12) ----
    xf <- fat / f_init
    xl <- lean / l_init
    f_ir_clgi <- 1 + b_clgi * log(xf) * scale_ir
    f_ir_egp <- 1 + b_egp * log(xf) * scale_ir
    f_ir_ins <- 1 + b_ins * log(xf) * scale_ir
    f_ir_ir <- 1 - coef_insulin_resistance_ir_expression * log(xf)
    f_ir_glut4 <- 1 - b_glut * log(xf)
    f_ir_diab <- 1 - b_diab * log(xf)

    # ---- Topiramate PK (Equations 26-28, written in amounts) ----
    ka <- exp(lka) * tconvd
    vc <- exp(lvc)
    kel <- exp(lkel) * tconvd
    k12 <- exp(lk12) * tconvd
    k21 <- exp(lk21) * tconvd
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc
    cc_pos <- max(Cc, 0)
    ic_top <- 1 - imax_topiramate * cc_pos^hill_topiramate / (cc_pos^hill_topiramate + ic50^hill_topiramate)

    # ---- Whole-body level (Hall 2011; Additional file 1 Eqs 43-47, 122-144) ----
    cc_hall <- 10.4 * energy_density_lean / energy_density_fat
    pfrac <- cc_hall / (cc_hall + fat)
    ee_init <- ratio_energy_expenditure_rmr * rmr_init
    ei_init <- ee_init
    ci_init <- f_carbohydrate_intake * ei_init
    kg <- ci_init / (gly_init * gly_init)
    dei_init <- ei_restr * joules
    ei_veh <- ei_init + dei_init - (dei_init - dei_ss * joules) * (t^hill_intake_adaptation / (t^hill_intake_adaptation + t50_intake_adaptation^hill_intake_adaptation))
    ei <- ei_veh * ic_top
    ci <- f_carbohydrate_intake * ei_veh
    bw <- fat + lean + (1 + 2.7) * gly + ecf
    tef <- f_thermic_effect_feeding * (ei - ei_init)
    kk <- ee_init - (maintenance_energy_fat * f_init + maintenance_energy_lean * l_init + energy_cost_physical_activity * bw_init)
    ee <- (-bw * energy_cost_physical_activity * energy_density_fat * energy_density_lean - kk * energy_density_fat * energy_density_lean - energy_density_fat * energy_density_lean * tef - energy_density_fat * energy_density_lean * at +
      etal * pfrac * energy_density_fat * ci + etaf * energy_density_lean * ci - etaf * pfrac * energy_density_lean * ci -
      etal * pfrac * energy_density_fat * ei - etaf * energy_density_lean * ei + etaf * pfrac * energy_density_lean * ei -
      maintenance_energy_fat * energy_density_fat * energy_density_lean * fat - etal * kg * pfrac * energy_density_fat * gly * gly -
      etaf * kg * energy_density_lean * gly * gly + etaf * kg * pfrac * energy_density_lean * gly * gly -
      maintenance_energy_lean * energy_density_fat * energy_density_lean * lean) / (-etal * pfrac * energy_density_fat - etaf * energy_density_lean + etaf * pfrac * energy_density_lean - energy_density_fat * energy_density_lean)
    ebal <- ei - ee
    vgly <- ci - kg * gly^2
    vat <- (f_adaptive_thermogenesis * (ei - ei_init) - at) / time_constant_adaptive_thermogenesis
    d/dt(gly) <- vgly / energy_density_glycogen
    d/dt(ecf) <- 0
    d/dt(fat) <- (1 - pfrac) * (ebal - vgly) / energy_density_fat
    d/dt(lean) <- pfrac * (ebal - vgly) / energy_density_lean
    d/dt(at) <- vat

    # ---- Organ/tissue level (Dalla Man meal model; Eqs 6-9, 22-23, 28-42) ----
    insulin <- ip / vc_insulin
    glucose_mgdl <- gp / vc_glucose
    aa <- 5 / 2 / (1 - b_empt) / dmeal
    cc_empt <- 5 / 2 / d_empt / dmeal
    egp <- (kprod_egp_extrapolated - (slope_egp_glucose * gp + slope_egp_insulin_delayed * i_d + slope_egp_insulin_portal * ipo)) * f_ir_egp
    renal <- k_renal_extraction * (gp - threshold_renal_extraction)
    s_ins <- k_portal_liver * ipo
    he <- -slope_hepatic_extraction_secretion * s_ins + rbase_hepatic_extraction
    m_3 <- he * k_liver_plasma_insulin / (1 - he)
    qsto <- qsto1 + qsto2
    ra <- f_glucose * ka_glucose * qgut / bw
    k_empt <- k_gastric_emptying_min + (k_gastric_emptying_max - k_gastric_emptying_min) / 2 *
      (tanh(aa * (qsto - b_empt * dmeal)) - tanh(cc_empt * (qsto - d_empt * dmeal)) + 2)
    bfe_f <- bradykinin * (rbase_blood_flow_adipose + slope_blood_flow_insulin * (ins_f + ins_offset))
    s_po <- ysec + responsivity_glucose_rate * (egp + ra - renal - uptake_glucose_insulin_independent - k_plasma_slow_tissue * gp + k_slow_tissue_plasma * gt) / vc_glucose + insulin_secretion_basal
    v_mmax <- vmax_muscle_uptake_basal + slope_vmax_muscle_uptake_insulin * insx
    v_lmax <- vmax_liver_uptake_basal + slope_vmax_liver_uptake_insulin * insx
    ins_fe <- sf_adipocyte_tissue_uptake * (k_transport_glut4 * glut4m / sf_divisor_glucose_transport_adipose + glut1 / sf_divisor_glucose_transport_adipose + bfe_f)
    v_in <- k_influx_gluin * gt * ins_fe
    v_out <- k_efflux_gluin * gluin
    u_idm <- xl * (v_mmax * gt / (km_muscle_uptake + gt)) / f_ir_clgi
    u_idl <- v_lmax * (gt / (km_liver_uptake + gt)) / f_ir_clgi
    u_idf <- xf * (v_in - v_out)
    u_id <- u_idf + u_idm + u_idl
    d/dt(gp) <- (egp + ra - renal - uptake_glucose_insulin_independent - k_plasma_slow_tissue * gp + k_slow_tissue_plasma * gt) * tconv
    d/dt(gt) <- (-u_id + k_plasma_slow_tissue * gp - k_slow_tissue_plasma * gt) * tconv
    d/dt(il) <- (-k_liver_plasma_insulin * il - m_3 * il + k_plasma_liver_insulin * ip + s_ins) * tconv
    d/dt(ip) <- (-k_plasma_liver_insulin * ip - kdeg_insulin_peripheral * ip + k_liver_plasma_insulin * il) * tconv
    d/dt(qsto1) <- -k_gri * qsto1 * tconv
    d/dt(qsto2) <- (-k_empt * qsto2 + k_gri * qsto1) * tconv
    d/dt(qgut) <- (-ka_glucose * qgut + k_empt * qsto2) * tconv
    d/dt(i_1) <- -kdelay_insulin_action * (i_1 - insulin) * tconv
    d/dt(i_d) <- -kdelay_insulin_action * (i_d - i_1) * tconv
    d/dt(ipo) <- (-k_portal_liver * ipo + s_po) * f_ir_ins * tconv
    d/dt(ysec) <- -kout_provision * (ysec - responsivity_static_glucose * (glucose_mgdl - rbase_glucose)) * tconv
    # Adipose insulin moves only while solid meal glucose is in the stomach
    # (multimodel.txt factor Q_sto1/(Q_sto1 + 0.01)).
    d/dt(ins_f) <- (-k_insulin_action_adipose * ins_f + k_insulin_action_adipose * (insulin - rbase_insulin)) * tconv * (qsto1 / (qsto1 + 0.01))
    d/dt(insx) <- (kin_insulin_action_remote * (insulin - rbase_insulin) - kout_insulin_action_remote * insx) * tconv

    # ---- Cell level (Brannmark adipocyte signalling; Eqs 1-27, 78-113, 145-148) ----
    v1a <- irm * k_insulin_binding * (ins_f + 5) * 1e-3
    v1basal <- k_irm_irp * irm
    v1c <- irins * k_irins_irp
    v1d <- irp * k_irp_irip
    v1e <- irip * k_irip_iri * xfbp
    v1g <- irp * k_irp_irm
    v1r <- iri * k_iri_irm
    v2a <- irs1 * k_irs1_irs1p * irip
    v2b <- irs1p * k_irs1p_irs1
    v2c <- irs1p * k_irs1p_irs1p307 * mtorc1a * f_ir_diab
    v2d <- irs1p307 * k_irs1p307_irs1p
    v2f <- irs1p307 * k_irs1p307_irs1307
    v2basal <- irs1 * k_irs1_irs1307
    v2g <- irs1307 * k_irs1307_irs1
    v3a <- xfb * k_xfb_xfbp * irs1p
    v3b <- xfbp * k_xfbp_xfb
    v4a <- k_pkb_pkb308p * pkb * irs1p
    v4b <- k_pkb308p_pkb * pkb308p
    v4c <- k_pkb308p_pkb308p473p * pkb308p * mtorc2a
    v4e <- k_pkb473p_pkb308p473p * pkb473p * irs1p307
    v4f <- k_pkb308p473p_pkb473p * pkb308p473p
    v4h <- k_pkb473p_pkb * pkb473p
    v5a <- mtorc1 * (k_mtorc1_mtorc1a_pkb308p473p * pkb308p473p + k_mtorc1_mtorc1a_pkb308p * pkb308p)
    v5b <- mtorc1a * k_mtorc1a_mtorc1
    v5c <- mtorc2 * k_mtorc2_mtorc2a * irip
    v5d <- k_mtorc2a_mtorc2 * mtorc2a
    v6f1 <- as160 * (k_as160_as160p_pkb308p473p * pkb308p473p + k_as160_as160p_pkb473p * pkb473p^hill_pkb473p_as160 / (ec50_pkb473p_as160^hill_pkb473p_as160 + pkb473p^hill_pkb473p_as160))
    v6b1 <- as160p * k_as160p_as160
    v7f <- glut4 * k_glut4_glut4m * as160p
    v7b <- glut4m * k_glut4m_glut4
    v9f1 <- s6k * k_s6k_s6kp * mtorc1a^hill_mtorc1a_s6k / (ec50_mtorc1a_s6k^hill_mtorc1a_s6k + mtorc1a^hill_mtorc1a_s6k)
    v9b1 <- s6kp * k_s6kp_s6k
    v9f2 <- s6 * k_s6_s6p * s6kp
    v9b2 <- s6p * k_s6p_s6
    v_g6p <- v_g6pmax * gluin / (k_gluin + gluin) / (k_g6p + g6p)
    v_met <- k_metabolism_g6p * g6p
    vir <- ksyn_insulin_receptor * f_ir_ir
    virdeg <- kirdeg * iri
    vglut <- kglut * f_ir_glut4
    vglutdeg <- kglutdeg * glut4m
    d/dt(irm) <- (-v1a - v1basal + v1g + v1r + vir) * tconv
    d/dt(irp) <- (v1basal - v1d - v1g + v1c) * tconv
    d/dt(irins) <- (v1a - v1c) * tconv
    d/dt(irip) <- (v1d - v1e) * tconv
    d/dt(iri) <- (v1e - v1r - virdeg) * tconv
    d/dt(irs1) <- (v2b + v2g - v2a - v2basal) * tconv
    d/dt(irs1p) <- (v2a + v2d - v2b - v2c) * tconv
    d/dt(irs1p307) <- (v2c - v2d - v2f) * tconv
    d/dt(irs1307) <- (v2basal + v2f - v2g) * tconv
    d/dt(xfb) <- (v3b - v3a) * tconv
    d/dt(xfbp) <- (v3a - v3b) * tconv
    d/dt(pkb) <- (-v4a + v4b + v4h) * tconv
    d/dt(pkb308p) <- (v4a - v4b - v4c) * tconv
    d/dt(pkb473p) <- (-v4e + v4f - v4h) * tconv
    d/dt(pkb308p473p) <- (v4c + v4e - v4f) * tconv
    d/dt(mtorc1) <- (v5b - v5a) * tconv
    d/dt(mtorc1a) <- (v5a - v5b) * tconv
    d/dt(mtorc2) <- (-v5c + v5d) * tconv
    d/dt(mtorc2a) <- (v5c - v5d) * tconv
    d/dt(as160) <- (v6b1 - v6f1) * tconv
    d/dt(as160p) <- (v6f1 - v6b1) * tconv
    d/dt(glut4m) <- (v7f - v7b - vglutdeg) * tconv
    d/dt(glut4) <- (-v7f + v7b + vglut) * tconv
    d/dt(s6k) <- (v9b1 - v9f1) * tconv
    d/dt(s6kp) <- (v9f1 - v9b1) * tconv
    d/dt(s6) <- (v9b2 - v9f2) * tconv
    d/dt(s6p) <- (v9f2 - v9b2) * tconv
    d/dt(gluin) <- (scale_uptake_adipocyte * (v_in - v_out) - v_g6p) * tconv
    d/dt(g6p) <- (v_g6p - v_met) * tconv

    # ---- Initial conditions ----
    # Whole body: computed from WT, HT and AGE above (Table S10).
    gly(0) <- gly_init
    ecf(0) <- ecf_init
    fat(0) <- f_init
    lean(0) <- l_init
    at(0) <- at_init
    # Organ/tissue and cell levels: the authors' 28-day steady state at
    # baseline intake (Tables S8 and S9, Topiramate column). Table S9 prints
    # INS(0) = 0; the steady state that plotTop.m starts from is
    # k_i1 * (I(0) - i_b) / k_i2 = 7.6096, which is used here.
    gp(0) <- 179.7181945729903
    gt(0) <- 134.5262549302064
    il(0) <- 5.683414265848025
    ip(0) <- 1.592697213143252
    i_1(0) <- 31.853944262865035
    i_d(0) <- 31.853944262865035
    ipo(0) <- 3.730852556413765
    ysec(0) <- 0.065426278206883
    insx(0) <- 7.609589856173493
    irm(0) <- 79.702633787375790
    irp(0) <- 0.001616091202093
    irins(0) <- 0.287638353419841
    irip(0) <- 19.975821355446970
    iri(0) <- 0.032384504361388
    irs1(0) <- 0.636270043962264
    irs1p(0) <- 0.004886920066483
    irs1p307(0) <- 8.336225350721554
    irs1307(0) <- 91.022683564690510
    xfb(0) <- 99.993271954939890
    xfbp(0) <- 0.006815145060111
    pkb(0) <- 0.607375249849608
    pkb308p(0) <- 0.055433526447741
    pkb473p(0) <- 28.457706154130346
    pkb308p473p(0) <- 70.879375465504100
    mtorc1(0) <- 15.974509276998015
    mtorc1a(0) <- 84.025510723002180
    mtorc2(0) <- 38.229246047154106
    mtorc2a(0) <- 61.770764952846040
    as160(0) <- 24.123630120570360
    as160p(0) <- 75.876369879429820
    glut4m(0) <- 62.812699999999055
    glut4(0) <- 37.187401271425344
    s6k(0) <- 95.802072569195220
    s6kp(0) <- 4.197900430804610
    s6(0) <- 68.925773402622870
    s6p(0) <- 31.074136597377260
    gluin(0) <- 6.219327923337478
    g6p(0) <- 0.005931193832426

    # ---- Outputs ----
    glucose <- glucose_mgdl * 0.0555
    ei_kcal <- ei / joules
    ir_total <- irm + irins + irp + irip + iri
    glut4tot <- glut4 + glut4m
    pkb308_meas <- pkb308p + pkb308p473p
    irs1_meas <- irs1p + irs1p307
    ffm <- lean + (1 + 2.7) * gly + ecf
  })
}
