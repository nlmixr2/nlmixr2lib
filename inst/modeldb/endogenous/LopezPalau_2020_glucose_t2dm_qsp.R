LopezPalau_2020_glucose_t2dm_qsp <- function() {
  description <- paste(
    "QSP. Physiology-based pharmacokinetic-pharmacodynamic (PB-PKPD)",
    "28-ODE model of blood glucose, insulin, glucagon, and incretin",
    "dynamics in type 2 diabetes mellitus (T2DM) (Lopez-Palau and",
    "Olais-Govea 2020). Extends the Alverhag and Martin (2006) / Sorensen",
    "(1985) multi-compartment whole-body glucose-insulin-glucagon-incretin",
    "model (9 glucose, 8 insulin, 1 glucagon, 2 incretin, 3 delayed",
    "hepatic-effect, 3 pancreatic insulin-secretion, and 2 gastric-emptying",
    "ODEs) by fitting four pathophysiological isolated-effect curves",
    "(M_PGU^I, M_HGP^G, M_HGP^I_inf, M_HGP^Gamma0; static least-squares",
    "against 16 clinical T2DM clamp/infusion studies) and six pancreatic",
    "insulin-release parameters (dynamic least-squares against DeFronzo",
    "1985 70 g OGTT). Reproduces intravenous graded glucose infusion",
    "(PGIGI via IV infusion into g_h with f(g_h) = 1/v_h_g; exogenous IV",
    "insulin via i_h with f(i_h) = 1/v_h_i) and oral glucose tolerance",
    "tests (OGTT via ogc0 in mg). Deterministic model with no IIV or",
    "residual error. Time in min, glucose in mg/dL, insulin in mU/L.",
    sep = " "
  )
  reference <- paste(
    "Lopez-Palau NE, Olais-Govea JM (2020).",
    "Mathematical model of blood glucose dynamics by emulating the",
    "pathophysiology of glucose metabolism in type 2 diabetes mellitus.",
    "Sci Rep 10:12697. doi:10.1038/s41598-020-69629-0.",
    "PMID 32728136; PMCID PMC7391357.",
    "Hemodynamic parameters (46 pi values) and unaltered nominal metabolic",
    "parameters (eta values) are from Supplementary Information Table S IV",
    "(adapted from Alverhag K, Martin C, Proc 45th IEEE CDC 2006:685-690",
    "and Sorensen JT, MIT PhD Thesis 1985); T2DM-specific parameters are",
    "from Main Text Table 3 (static fit) and Table 4 (dynamic fit).",
    sep = " "
  )
  vignette <- "LopezPalau_2020_glucose_t2dm_qsp"

  paper_specific_parameters <- c(
    "f_kic",
    "f_lic",
    "f_pic",
    "g_pv_b",
    "i_pv_b",
    "m_hgp_g_a",
    "m_hgp_g_b",
    "m_hgp_g_c",
    "m_hgp_g_d",
    "m_hgp_gam_a",
    "m_hgp_gam_b",
    "m_hgp_gam_c",
    "m_hgp_gam_d",
    "m_hgp_i_a",
    "m_hgp_i_b",
    "m_hgp_i_c",
    "m_hgp_i_d",
    "m_hgu_g_a",
    "m_hgu_g_b",
    "m_hgu_g_c",
    "m_hgu_g_d",
    "m_hgu_i_b",
    "m_hgu_i_c",
    "m_pgr_g_a",
    "m_pgr_g_b",
    "m_pgr_g_c",
    "m_pgr_g_d",
    "m_pgr_i_a",
    "m_pgr_i_b",
    "m_pgr_i_c",
    "m_pgr_i_d",
    "m_pgu_i_a",
    "m_pgu_i_b",
    "m_pgu_i_c",
    "m_pgu_i_d",
    "dose_oral_glucose",
    "om_gut_gain",
    "om_p_eff",
    "om_s_eff",
    "pir_alpha",
    "pir_beta",
    "pir_beta1",
    "pir_beta2",
    "pir_beta3",
    "pir_c1",
    "pir_c2",
    "pir_gamma",
    "pir_k",
    "pir_m1",
    "pir_m2",
    "pir_q0",
    "r_bgu",
    "r_ggu",
    "r_hgp_b",
    "r_hgu_b",
    "r_mgamc",
    "r_momc",
    "r_pgu_b",
    "r_rbcu",
    "t_b_g",
    "t_ogc_dur",
    "t_ogc_start",
    "t_p_g",
    "t_p_i"
  )
  units <- list(
    time = "min",
    dosing = "mg",
    concentration = "mg/dL (glucose); mU/L (insulin); pmol/L (incretins)"
  )
  dosing <- c("g_h", "i_h")

  paper_specific_compartments <- c(
    "g_bv",
    "g_bi",
    "g_h",
    "g_l",
    "g_k",
    "g_pv",
    "g_pi",
    "g_g",
    "g_pn",
    "i_b",
    "i_h",
    "i_l",
    "i_k",
    "i_pv",
    "i_pi",
    "i_g",
    "i_pn",
    "gamma_n",
    "omega",
    "omega_g",
    "m_hgp_i",
    "m_hgu_i",
    "f2_hgp",
    "p_pir",
    "i_pir",
    "q_pir",
    "g_s",
    "r_oga"
  )

  compartmentData <- list(
    g_bv = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    g_bi = list(analyte = "glucose", units = "mg/dL", specimen = "brain ISF", verified = TRUE),
    g_h = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    g_l = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    g_k = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    g_pv = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    g_pi = list(analyte = "glucose", units = "mg/dL", specimen = "tissue", verified = TRUE),
    g_g = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    g_pn = list(analyte = "glucose", units = "mg/dL", specimen = "whole blood", verified = TRUE),
    i_b = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    i_h = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    i_l = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    i_k = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    i_pv = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    i_pi = list(analyte = "insulin", units = "mU/L", specimen = "tissue", verified = TRUE),
    i_g = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    i_pn = list(analyte = "insulin", units = "mU/L", specimen = "plasma", verified = TRUE),
    gamma_n = list(analyte = "glucagon (normalized)", units = "unitless", specimen = "plasma", verified = TRUE),
    omega = list(analyte = "incretins (above basal)", units = "pmol/L", specimen = "plasma", verified = TRUE),
    omega_g = list(analyte = "incretins in gut (above basal)", units = "pmol", specimen = "tissue", verified = TRUE),
    m_hgp_i = list(
      analyte = "insulin effect on hepatic glucose production",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    m_hgu_i = list(
      analyte = "insulin effect on hepatic glucose uptake",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    f2_hgp = list(
      analyte = "glucagon counter-regulation state on hepatic glucose production",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    p_pir = list(
      analyte = "pancreatic insulin provision factor",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    i_pir = list(
      analyte = "pancreatic insulin secretion inhibitory entity",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    q_pir = list(
      analyte = "pancreatic labile insulin pool",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    g_s = list(analyte = "glucose in stomach", units = "mg", specimen = "administration site", verified = TRUE),
    r_oga = list(
      analyte = "oral glucose intestinal absorption rate",
      units = "mg/min",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 274L,
    n_studies = 19L,
    disease_state = "Type 2 diabetes mellitus (T2DM) adults with no other significant medical history",
    dose_range = paste(
      "Oral glucose tolerance tests (OGTT): 50 g (Firth 1986, n = 13),",
      "70 g / 1 g/kg (DeFronzo 1985, n = 9), and 75 g (Mari 2008, n = 46);",
      "programmed graded intravenous glucose infusion (PGIGI): 1, 2, 3, 4,",
      "6, and 8 mg/(kg*min) in 40-min steps (Carpentier 2000, n = 7).",
      sep = " "
    ),
    notes = paste(
      "Aggregated literature mean data from 16 clinical clamp/infusion",
      "studies in T2DM patients (Main Text Table 2; n_p summed across",
      "table rows = 208, with DeFronzo 1985 n = 9 and Baron 1987 n = 10",
      "appearing in two rows each -> 189 distinct subjects for static",
      "isolated-effect fits plus 9 from DeFronzo 1985 for dynamic r_PIR",
      "identification) and 3 independent T2DM validation cohorts (Carpentier",
      "2000 n = 7, Firth 1986 n = 13, Mari 2008 n = 46). Hemodynamic and",
      "baseline physiological parameters come from a 70 kg reference adult",
      "(Alverhag and Martin 2006 / Sorensen 1985, Supplement Table S IV).",
      sep = " "
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Clinical scenario inputs (override via params or ini() for each test)
    # Default: Mari 2008 75 g-OGTT fasting baseline, fasting (ogc0 = 0).
    # -------------------------------------------------------------------
    g_pv_b <- fixed(176); label("Basal peripheral vascular glucose concentration (mg/dL)") # Main Text Methods: Mari 2008 = 176, Firth 1986 = 185, Carpentier 2000 = 157.5, DeFronzo 1985 ~ 149
    i_pv_b <- fixed(11.2); label("Basal peripheral vascular insulin concentration (mU/L)") # Main Text Methods: Mari 2008 = 11.2, Firth 1986 = 14, Carpentier 2000 = 13.02, DeFronzo 1985 ~ 25
    dose_oral_glucose <- fixed(0); label("Oral glucose intake dose (mg)") # Main Text Methods: 0 (fasting / PGIGI), 50000 (50 g OGTT), 70000 (70 g OGTT), 75000 (75 g OGTT)

    # -------------------------------------------------------------------
    # Hemodynamic parameters (pi, 46 values): Supplement Table S IV (p. 6)
    # All inherited without re-fitting from Alverhag and Martin (2006) /
    # Sorensen (1985).
    # -------------------------------------------------------------------
    # Glucose compartment volumes (dL)
    v_bv_g <- fixed(3.5); label("Brain vascular glucose volume (dL)") # Supplement Table S IV: V_BV^G = 3.5
    v_bi_g <- fixed(4.5); label("Brain interstitial glucose volume (dL)") # Supplement Table S IV: V_BI^G = 4.5
    v_h_g <- fixed(13.8); label("Heart and lungs glucose volume (dL)") # Supplement Table S IV: V_H^G = 13.8
    v_l_g <- fixed(23.5); label("Liver glucose volume (dL)") # Supplement Table S IV: V_L^G = 23.5
    v_k_g <- fixed(6.6); label("Kidneys glucose volume (dL)") # Supplement Table S IV: V_K^G = 6.6
    v_pi_g <- fixed(63); label("Peripheral interstitial glucose volume (dL)") # Supplement Table S IV: V_PI^G = 63
    v_pv_g <- fixed(10.4); label("Peripheral vascular glucose volume (dL)") # Supplement Table S IV: V_PV^G = 10.4
    v_g_g <- fixed(11.2); label("Gut glucose volume (dL)") # Supplement Table S IV: V_G^G = 11.2
    v_pn_g <- fixed(1.6); label("Pancreas glucose volume (dL)") # Supplement Table S IV: V_PN^G = 1.6

    # Insulin compartment volumes (L)
    v_b_i <- fixed(0.265); label("Brain insulin volume (L)") # Supplement Table S IV: V_B^I = 0.265
    v_h_i <- fixed(0.985); label("Heart and lungs insulin volume (L)") # Supplement Table S IV: V_H^I = 0.985
    v_l_i <- fixed(1.07); label("Liver insulin volume (L)") # Supplement Table S IV: V_L^I = 1.07
    v_k_i <- fixed(0.505); label("Kidneys insulin volume (L)") # Supplement Table S IV: V_K^I = 0.505
    v_pv_i <- fixed(0.735); label("Peripheral vascular insulin volume (L)") # Supplement Table S IV: V_PV^I = 0.735
    v_pi_i <- fixed(6.3); label("Peripheral interstitial insulin volume (L)") # Supplement Table S IV: V_PI^I = 6.3
    v_g_i <- fixed(0.945); label("Gut insulin volume (L)") # Supplement Table S IV: V_G^I = 0.945
    v_pn_i <- fixed(0.07); label("Pancreas insulin volume (L)") # Supplement Table S IV: V_PN^I = 0.07

    # Whole-body glucagon and incretins volumes
    v_gam <- fixed(9930); label("Whole-body glucagon distribution volume (mL)") # Supplement Table S IV: V^Gamma = 9930
    v_incretin <- fixed(9.930); label("Whole-body incretins distribution volume (L)") # Supplement Table S IV: V^omega = 9.930

    # Glucose vascular blood flow rates (dL/min)
    q_b_g <- fixed(5.9); label("Brain glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_B^G = 5.9
    q_h_g <- fixed(43.7); label("Heart and lungs glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_H^G = 43.7
    q_l_g <- fixed(12.6); label("Liver glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_L^G = 12.6
    q_k_g <- fixed(10.1); label("Kidneys glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_K^G = 10.1
    q_p_g <- fixed(15.1); label("Periphery glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_P^G = 15.1
    q_g_g <- fixed(9.6); label("Gut glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_G^G = 9.6
    q_pn_g <- fixed(0.5); label("Pancreas glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_PN^G = 0.5
    q_a_g <- fixed(2.5); label("Hepatic artery glucose blood flow rate (dL/min)") # Supplement Table S IV: Q_A^G = 2.5

    # Insulin vascular plasma flow rates (L/min)
    q_b_i <- fixed(0.45); label("Brain insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_B^I = 0.45
    q_h_i <- fixed(3.12); label("Heart and lungs insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_H^I = 3.12
    q_l_i <- fixed(0.9); label("Liver insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_L^I = 0.9
    q_k_i <- fixed(0.72); label("Kidneys insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_K^I = 0.72
    q_p_i <- fixed(1.05); label("Periphery insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_P^I = 1.05
    q_g_i <- fixed(0.684); label("Gut insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_G^I = 0.684
    q_pn_i <- fixed(0.036); label("Pancreas insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_PN^I = 0.036
    q_a_i <- fixed(0.18); label("Hepatic artery insulin plasma flow rate (L/min)") # Supplement Table S IV: Q_A^I = 0.18

    # Organ insulin extraction fractions (fraction)
    f_lic <- fixed(0.40); label("Hepatic insulin clearance fraction (fraction)") # Supplement Table S IV: F_LIC = 0.40
    f_kic <- fixed(0.30); label("Renal insulin clearance fraction (fraction)") # Supplement Table S IV: F_KIC = 0.30
    f_pic <- fixed(0.15); label("Peripheral insulin clearance fraction (fraction)") # Supplement Table S IV: F_PIC = 0.15

    # Transcapillary diffusion and physiological delay time constants (min)
    t_b_g <- fixed(2.1); label("Brain glucose transcapillary diffusion time (min)") # Supplement Table S IV: T_B^G = 2.1
    t_p_g <- fixed(5); label("Periphery glucose transcapillary diffusion time (min)") # Supplement Table S IV: T_P^G = 5
    time_constant_glucose_absorption <- fixed(22); label("Intestinal glucose absorption time constant (min)") # Supplement Table S IV: T_A = 22
    t_p_i <- fixed(20); label("Periphery insulin transcapillary diffusion time (min)") # Supplement Table S IV: T_P^I = 20
    time_constant_incretin_release <- fixed(25); label("Gut incretin release time constant (min)") # Supplement Table S IV: T_omega = 25
    time_constant_gastric_emptying <- fixed(73); label("Gastric emptying time constant (min)") # Supplement Table S IV: T_GE = 73
    time_constant_hepatic_insulin_action <- fixed(25); label("Hepatic insulin action time constant (min)") # Supplement Table S IV: tau_I = 25
    time_constant_hepatic_glucagon_counterregulation <- fixed(65); label("Hepatic glucagon counter-regulation time constant (min)") # Supplement Table S IV: tau_Gamma = 65

    # -------------------------------------------------------------------
    # Unaltered metabolic parameters (eta): Supplement Table S IV (p. 6)
    # -------------------------------------------------------------------
    # Basal glucose production and uptake rates (mg/min)
    r_hgp_b <- fixed(155); label("Basal hepatic glucose production rate (mg/min)") # Supplement Table S IV: eta_1 = 155
    r_hgu_b <- fixed(20); label("Basal hepatic glucose uptake rate (mg/min)") # Supplement Table S IV: eta_11 = 20
    r_pgu_b <- fixed(35); label("Basal peripheral glucose uptake rate (mg/min)") # Supplement Table S IV: eta_15 = 35
    r_bgu <- fixed(70); label("Constant brain glucose uptake rate (mg/min)") # Supplement Table S IV: eta_21 = 70
    r_rbcu <- fixed(10); label("Constant red blood cell glucose uptake rate (mg/min)") # Supplement Table S IV: eta_22 = 10
    r_ggu <- fixed(20); label("Constant gut glucose utilization rate (mg/min)") # Supplement Table S IV: eta_23 = 20

    # Hepatic glucose uptake isolated effects M_HGU^G and M_HGU^I_inf
    m_hgu_g_a <- fixed(5.66); label("M_HGU^G hyperbolic tangent offset (unitless)") # Supplement Table S IV: eta_8 = 5.66
    m_hgu_g_b <- fixed(5.66); label("M_HGU^G hyperbolic tangent amplitude (unitless)") # Supplement Table S IV: eta_60 = 5.66
    m_hgu_g_c <- fixed(2.4); label("M_HGU^G hyperbolic tangent slope (unitless)") # Supplement Table S IV: eta_9 = 2.4
    m_hgu_g_d <- fixed(-1.48); label("M_HGU^G hyperbolic tangent shift (unitless)") # Supplement Table S IV: -eta_10 = -1.48
    m_hgu_i_b <- fixed(2); label("M_HGU^I_inf hyperbolic tangent amplitude (unitless)") # Supplement Table S IV: eta_52 = 2
    m_hgu_i_c <- fixed(0.55); label("M_HGU^I_inf hyperbolic tangent slope (unitless)") # Supplement Table S IV: eta_53 = 0.55

    # Kidney glucose excretion r_KGE (Supplement Eq S8)
    kge_a <- fixed(71); label("Kidney glucose excretion hyperbolic tangent offset (mg/min)") # Supplement Table S IV: eta_12 = 71
    kge_b <- fixed(71); label("Kidney glucose excretion hyperbolic tangent amplitude (mg/min)") # Supplement Table S IV: eta_61 = 71
    kge_c <- fixed(0.011); label("Kidney glucose excretion hyperbolic tangent slope (dL/mg)") # Supplement Table S IV: eta_13 = 0.011
    kge_g_thresh <- fixed(460); label("Kidney glucose excretion threshold concentration (mg/dL)") # Supplement Table S IV: eta_14 = 460
    kge_int <- fixed(330); label("Kidney glucose excretion linear intercept magnitude above threshold (mg/min)") # Supplement Table S IV: eta_58 = 330 (enters as -330 + 0.872*G_K for continuity at 460 mg/dL)
    kge_slope <- fixed(0.872); label("Kidney glucose excretion linear slope above threshold (dL/min)") # Supplement Table S IV: eta_59 = 0.872

    # Pancreatic glucagon release M_PGR^G, M_PGR^I, and clearance
    m_pgr_g_a <- fixed(2.93); label("M_PGR^G hyperbolic tangent offset (unitless)") # Supplement Table S IV: eta_24 = 2.93
    m_pgr_g_b <- fixed(-2.10); label("M_PGR^G hyperbolic tangent amplitude (unitless)") # Supplement Table S IV: -eta_25 = -2.10
    m_pgr_g_c <- fixed(4.18); label("M_PGR^G hyperbolic tangent slope (unitless)") # Supplement Table S IV: eta_26 = 4.18
    m_pgr_g_d <- fixed(-0.61); label("M_PGR^G hyperbolic tangent shift (unitless)") # Supplement Table S IV: -eta_27 = -0.61
    m_pgr_i_a <- fixed(1.31); label("M_PGR^I hyperbolic tangent offset (unitless)") # Supplement Table S IV: eta_28 = 1.31
    m_pgr_i_b <- fixed(-0.61); label("M_PGR^I hyperbolic tangent amplitude (unitless)") # Supplement Table S IV: -eta_29 = -0.61
    m_pgr_i_c <- fixed(1.06); label("M_PGR^I hyperbolic tangent slope (unitless)") # Supplement Table S IV: eta_30 = 1.06
    m_pgr_i_d <- fixed(-0.47); label("M_PGR^I hyperbolic tangent shift (unitless)") # Supplement Table S IV: -eta_31 = -0.47
    r_mgamc <- fixed(910); label("Glucagon metabolic clearance rate (mL/min)") # Supplement Table S IV: eta_33 = 910

    # Unaltered pancreatic insulin release and incretin parameters
    pir_alpha <- fixed(0.0482); label("Pancreatic insulin provision rate constant (1/min)") # Supplement Table S IV: eta_35 = 0.0482
    pir_c1 <- fixed(132); label("Pancreatic glucose exciter half-saturation constant (mg/dL)") # Supplement Table S IV: eta_37 = 132
    pir_c2 <- fixed(5.93); label("Pancreatic glucose exciter denominator coefficient (unitless)") # Supplement Table S IV: eta_38 = 5.93
    pir_beta <- fixed(0.931); label("Pancreatic inhibitory entity rate constant (1/min)") # Supplement Table S IV: eta_41 = 0.931
    pir_q0 <- fixed(6.33); label("Pancreatic basal labile insulin pool reference (unitless)") # Supplement Table S IV: eta_43 = 6.33
    pir_m2 <- fixed(0.136); label("Pancreatic first-phase insulin secretion rate constant (1/min)") # Supplement Table S IV: eta_46 = 0.136
    om_p_eff <- fixed(0.003); label("Incretin effect on pancreatic insulin provision (L/pmol)") # Supplement Table S IV: eta_62 = 0.003
    om_s_eff <- fixed(0.0001); label("Incretin direct effect on insulin secretion rate (L/(pmol*min))") # Supplement Table S IV: eta_63 = 0.0001
    r_momc <- fixed(0.14); label("Plasma incretins metabolic clearance rate (L/min)") # Supplement Table S IV: eta_64 = 0.14
    om_gut_gain <- fixed(0.009); label("Gut incretin release per mg oral glucose (pmol/mg)") # Supplement Table S IV: eta_65 = 0.009
    t_ogc_dur <- fixed(4); label("Oral glucose ingestion duration parameter (min)") # Supplement Table S IV: eta_66 = 4
    t_ogc_start <- fixed(0); label("Oral glucose ingestion start time (min)") # Supplement Table S IV: eta_67 = 0

    # -------------------------------------------------------------------
    # T2DM fitted parameters -- Static LSM approach (Main Text Table 3)
    # -------------------------------------------------------------------
    # M_PGU^I(I_PI^N): peripheral glucose uptake insulin effect
    m_pgu_i_a <- 7.9869; label("T2DM M_PGU^I hyperbolic tangent offset (unitless)") # Main Text Table 3: [7.9869, 7.2537, 0.4852, -5.2518]
    m_pgu_i_b <- 7.2537; label("T2DM M_PGU^I hyperbolic tangent amplitude (unitless)") # Main Text Table 3: M_PGU^I element 2
    m_pgu_i_c <- 0.4852; label("T2DM M_PGU^I hyperbolic tangent slope (unitless)") # Main Text Table 3: M_PGU^I element 3
    m_pgu_i_d <- -5.2518; label("T2DM M_PGU^I hyperbolic tangent shift (unitless)") # Main Text Table 3: M_PGU^I element 4

    # M_HGP^G(G_L^N): hepatic glucose production glucose effect
    m_hgp_g_a <- 1.0720; label("T2DM M_HGP^G hyperbolic tangent offset (unitless)") # Main Text Table 3: [1.0720, -1.0064, 0.8712, -1.4930]
    m_hgp_g_b <- -1.0064; label("T2DM M_HGP^G hyperbolic tangent amplitude (unitless)") # Main Text Table 3: M_HGP^G element 2
    m_hgp_g_c <- 0.8712; label("T2DM M_HGP^G hyperbolic tangent slope (unitless)") # Main Text Table 3: M_HGP^G element 3
    m_hgp_g_d <- -1.4930; label("T2DM M_HGP^G hyperbolic tangent shift (unitless)") # Main Text Table 3: M_HGP^G element 4

    # M_HGP^I_inf(I_L^N): hepatic glucose production steady-state insulin effect
    m_hgp_i_a <- 0.3240; label("T2DM M_HGP^I_inf hyperbolic tangent offset (unitless)") # Main Text Table 3: [0.3240, -0.2020, 0.7625, -3.6977]
    m_hgp_i_b <- -0.2020; label("T2DM M_HGP^I_inf hyperbolic tangent amplitude (unitless)") # Main Text Table 3: M_HGP^I_inf element 2
    m_hgp_i_c <- 0.7625; label("T2DM M_HGP^I_inf hyperbolic tangent slope (unitless)") # Main Text Table 3: M_HGP^I_inf element 3
    m_hgp_i_d <- -3.6977; label("T2DM M_HGP^I_inf hyperbolic tangent shift (unitless)") # Main Text Table 3: M_HGP^I_inf element 4

    # M_HGP^Gamma0(Gamma^N): hepatic glucose production initial glucagon effect
    m_hgp_gam_a <- fixed(0); label("T2DM M_HGP^Gamma0 hyperbolic tangent offset (unitless)") # Main Text Table 3: [0, 1.495, 0.6773, -0.0469] (structural zero)
    m_hgp_gam_b <- 1.495; label("T2DM M_HGP^Gamma0 hyperbolic tangent amplitude (unitless)") # Main Text Table 3: M_HGP^Gamma0 element 2
    m_hgp_gam_c <- 0.6773; label("T2DM M_HGP^Gamma0 hyperbolic tangent slope (unitless)") # Main Text Table 3: M_HGP^Gamma0 element 3
    m_hgp_gam_d <- -0.0469; label("T2DM M_HGP^Gamma0 hyperbolic tangent shift (unitless)") # Main Text Table 3: M_HGP^Gamma0 element 4

    # -------------------------------------------------------------------
    # T2DM fitted parameters -- Dynamic LSM approach (Main Text Table 4)
    # -------------------------------------------------------------------
    pir_beta1 <- 3.2717; label("T2DM pancreatic glucose exciter exponent beta1 (unitless)") # Main Text Table 4: eta_36 = 3.2717
    pir_beta2 <- 2.8504; label("T2DM pancreatic glucose exciter denominator exponent beta2 (unitless)") # Main Text Table 4: eta_39 = 2.8504
    pir_beta3 <- 0.9330; label("T2DM pancreatic insulin provision exponent beta3 (unitless)") # Main Text Table 4: eta_40 = 0.9330
    pir_k <- 0.0867; label("T2DM pancreatic labile insulin transfer rate constant (1/min)") # Main Text Table 4: eta_42 = 0.0867
    pir_gamma <- 7.6707; label("T2DM pancreatic insulin provision gain constant (1/min)") # Main Text Table 4: eta_44 = 7.6707
    pir_m1 <- 0.0565; label("T2DM pancreatic second-phase insulin secretion rate constant (1/min)") # Main Text Table 4: eta_45 = 0.0565
  })

  model({
    # -------------------------------------------------------------------
    # 1. Basal steady-state concentrations derived from g_pv_b and i_pv_b
    #    (Main Text Eq 3; Supplement Tables S I-S II and Eq on p. 5).
    # -------------------------------------------------------------------
    # Insulin subsystem basal concentrations (exact algebraic solution)
    i_h_b <- i_pv_b / (1 - f_pic)
    r_pic_b <- (f_pic / (1 - f_pic)) * q_p_i * i_pv_b
    i_pi_b <- i_pv_b - (t_p_i / v_pi_i) * r_pic_b
    i_b_b <- i_h_b
    i_g_b <- i_h_b
    i_k_b <- (1 - f_kic) * i_h_b
    i_l_b <- (q_h_i * i_h_b - q_b_i * i_b_b - q_k_i * i_k_b - q_p_i * i_pv_b) / q_l_i
    i_pn_b <- (q_l_i * i_l_b / (1 - f_lic) - q_a_i * i_h_b - q_g_i * i_g_b) / q_pn_i
    r_pir_b <- q_pn_i * (i_pn_b - i_h_b)

    # Glucose subsystem basal concentrations
    g_h_b <- g_pv_b + r_pgu_b / q_p_g
    g_pi_b <- g_pv_b - r_pgu_b * t_p_g / v_pi_g
    g_bv_b <- g_h_b - r_bgu / q_b_g
    g_bi_b <- g_bv_b - r_bgu * t_b_g / v_bi_g
    g_g_b <- g_h_b - r_ggu / q_g_g
    g_pn_b <- g_h_b

    # Kidney glucose steady state: Q_K^G*(G_H^B - G_K^B) = r_KGE(G_K^B)
    # Three Newton iterations converge to < 1e-12 mg/dL across [50, 800] mg/dL.
    gk_0 <- g_h_b
    rk_0 <- ifelse(
      gk_0 < kge_g_thresh,
      kge_a + kge_b * tanh(kge_c * (gk_0 - kge_g_thresh)),
      -kge_int + kge_slope * gk_0
    )
    drk_0 <- ifelse(
      gk_0 < kge_g_thresh,
      kge_b * kge_c * (1 - tanh(kge_c * (gk_0 - kge_g_thresh))^2),
      kge_slope
    )
    gk_1 <- gk_0 - (q_k_g * (g_h_b - gk_0) - rk_0) / (-q_k_g - drk_0)

    rk_1 <- ifelse(
      gk_1 < kge_g_thresh,
      kge_a + kge_b * tanh(kge_c * (gk_1 - kge_g_thresh)),
      -kge_int + kge_slope * gk_1
    )
    drk_1 <- ifelse(
      gk_1 < kge_g_thresh,
      kge_b * kge_c * (1 - tanh(kge_c * (gk_1 - kge_g_thresh))^2),
      kge_slope
    )
    gk_2 <- gk_1 - (q_k_g * (g_h_b - gk_1) - rk_1) / (-q_k_g - drk_1)

    rk_2 <- ifelse(
      gk_2 < kge_g_thresh,
      kge_a + kge_b * tanh(kge_c * (gk_2 - kge_g_thresh)),
      -kge_int + kge_slope * gk_2
    )
    drk_2 <- ifelse(
      gk_2 < kge_g_thresh,
      kge_b * kge_c * (1 - tanh(kge_c * (gk_2 - kge_g_thresh))^2),
      kge_slope
    )
    g_k_b <- gk_2 - (q_k_g * (g_h_b - gk_2) - rk_2) / (-q_k_g - drk_2)

    g_l_b <- (q_h_g * g_h_b + r_rbcu - q_b_g * g_bv_b - q_k_g * g_k_b - q_p_g * g_pv_b) / q_l_g

    # Pancreatic insulin secretion basal steady state (Supplement Eqs S12-S16)
    x_pir_b <- (g_h_b^pir_beta1) / (pir_c1^pir_beta1 + pir_c2 * (g_h_b^pir_beta2))
    p_pir_b <- x_pir_b^pir_beta3
    i_pir_b <- x_pir_b
    q_pir_b <- (pir_k * pir_q0 + pir_gamma * p_pir_b) / (pir_k + pir_m1 * p_pir_b)
    s_pir_b <- pir_m1 * p_pir_b * q_pir_b

    # -------------------------------------------------------------------
    # 2. Oral glucose intake pulse OGC_s (Supplement Eq S10; total integral
    #    equals ogc0 mg over [t_ogc_start, t_ogc_start + t_ogc_dur + 1]).
    # -------------------------------------------------------------------
    ts_ogc <- t - t_ogc_start
    ogc_s <- (dose_oral_glucose / t_ogc_dur) * (
      ts_ogc * (ts_ogc > 0) -
        (ts_ogc - 1) * (ts_ogc > 1) -
        (ts_ogc - t_ogc_dur) * (ts_ogc > t_ogc_dur) +
        (ts_ogc - t_ogc_dur - 1) * (ts_ogc > (t_ogc_dur + 1))
    )

    # -------------------------------------------------------------------
    # 3. Normalized state concentrations and isolated metabolic effects
    #    (Main Text Eqs 4-5; Supplement Eqs S3-S8 and S12-S16).
    # -------------------------------------------------------------------
    g_pi_n <- g_pi / g_pi_b
    g_l_n <- g_l / g_l_b
    g_h_n <- g_h / g_h_b
    i_pi_n <- i_pi / i_pi_b
    i_l_n <- i_l / i_l_b
    i_h_n <- i_h / i_h_b

    # Glucose metabolic rates (mg/min)
    m_pgu_i <- m_pgu_i_a + m_pgu_i_b * tanh(m_pgu_i_c * (i_pi_n + m_pgu_i_d))
    r_pgu <- r_pgu_b * g_pi_n * m_pgu_i

    m_hgp_g <- m_hgp_g_a + m_hgp_g_b * tanh(m_hgp_g_c * (g_l_n + m_hgp_g_d))
    m_hgp_i_inf <- m_hgp_i_a + m_hgp_i_b * tanh(m_hgp_i_c * (i_l_n + m_hgp_i_d))
    m_hgp_gam0 <- m_hgp_gam_a + m_hgp_gam_b * tanh(m_hgp_gam_c * (gamma_n + m_hgp_gam_d))
    m_hgp_gam <- m_hgp_gam0 - f2_hgp
    r_hgp <- r_hgp_b * m_hgp_g * m_hgp_i * m_hgp_gam

    m_hgu_g <- m_hgu_g_a + m_hgu_g_b * tanh(m_hgu_g_c * (g_l_n + m_hgu_g_d))
    m_hgu_i_inf <- m_hgu_i_b * tanh(m_hgu_i_c * i_l_n)
    r_hgu <- r_hgu_b * m_hgu_g * m_hgu_i

    r_kge <- ifelse(
      g_k < kge_g_thresh,
      kge_a + kge_b * tanh(kge_c * (g_k - kge_g_thresh)),
      -kge_int + kge_slope * g_k
    )

    # Insulin clearance and pancreatic secretion rates (mU/min)
    r_lic <- f_lic * (q_a_i * i_h + q_g_i * i_g + q_pn_i * i_pn)
    r_kic <- f_kic * q_k_i * i_h
    r_pic <- i_pi / (((1 - f_pic) / (f_pic * q_p_i)) - t_p_i / v_pi_i)

    g_h_pos <- max(g_h, 0)
    x_pir <- (g_h_pos^pir_beta1) / (pir_c1^pir_beta1 + pir_c2 * (g_h_pos^pir_beta2))
    p_pir_inf <- max(x_pir, 0)^pir_beta3 + om_p_eff * omega
    y_pir <- p_pir_inf
    dx_pir <- ifelse(x_pir > i_pir, x_pir - i_pir, 0)
    s_pir <- (pir_m2 * dx_pir + pir_m1 * y_pir + om_s_eff * omega) * q_pir
    r_pir <- (s_pir / s_pir_b) * r_pir_b

    # Glucagon and incretins rates
    m_pgr_g <- m_pgr_g_a + m_pgr_g_b * tanh(m_pgr_g_c * (g_h_n + m_pgr_g_d))
    m_pgr_i <- m_pgr_i_a + m_pgr_i_b * tanh(m_pgr_i_c * (i_h_n + m_pgr_i_d))
    r_pgr_n <- m_pgr_g * m_pgr_i

    r_gwr <- omega_g / time_constant_incretin_release
    r_pwc <- r_momc * omega

    # -------------------------------------------------------------------
    # 4. 28-ODE system (Supplement Tables S I-S III and Eqs S5-S15)
    # -------------------------------------------------------------------
    # Glucose subsystem (9 ODEs, mg/(dL*min))
    d/dt(g_bv) <- (q_b_g * (g_h - g_bv) - v_bi_g * (g_bv - g_bi) / t_b_g) / v_bv_g
    d/dt(g_bi) <- (v_bi_g * (g_bv - g_bi) / t_b_g - r_bgu) / v_bi_g
    d/dt(g_h) <- (q_b_g * g_bv + q_l_g * g_l + q_k_g * g_k + q_p_g * g_pv - q_h_g * g_h - r_rbcu) / v_h_g
    d/dt(g_l) <- (q_a_g * g_h + q_g_g * g_g + q_pn_g * g_pn - q_l_g * g_l + r_hgp - r_hgu) / v_l_g
    d/dt(g_k) <- (q_k_g * (g_h - g_k) - r_kge) / v_k_g
    d/dt(g_pv) <- (q_p_g * (g_h - g_pv) - v_pi_g * (g_pv - g_pi) / t_p_g) / v_pv_g
    d/dt(g_pi) <- (v_pi_g * (g_pv - g_pi) / t_p_g - r_pgu) / v_pi_g
    d/dt(g_g) <- (q_g_g * (g_h - g_g) - r_ggu + r_oga) / v_g_g
    d/dt(g_pn) <- q_pn_g * (g_h - g_pn) / v_pn_g

    # Insulin subsystem (8 ODEs, mU/(L*min))
    d/dt(i_b) <- q_b_i * (i_h - i_b) / v_b_i
    d/dt(i_h) <- (q_b_i * i_b + q_l_i * i_l + q_k_i * i_k + q_p_i * i_pv - q_h_i * i_h) / v_h_i
    d/dt(i_l) <- (q_a_i * i_h + q_g_i * i_g - q_l_i * i_l + q_pn_i * i_pn - r_lic) / v_l_i
    d/dt(i_k) <- (q_k_i * (i_h - i_k) - r_kic) / v_k_i
    d/dt(i_pv) <- (q_p_i * (i_h - i_pv) - v_pi_i * (i_pv - i_pi) / t_p_i) / v_pv_i
    d/dt(i_pi) <- (v_pi_i * (i_pv - i_pi) / t_p_i - r_pic) / v_pi_i
    d/dt(i_g) <- q_g_i * (i_h - i_g) / v_g_i
    d/dt(i_pn) <- (q_pn_i * (i_h - i_pn) + r_pir) / v_pn_i

    # Glucagon and incretins subsystem (3 ODEs)
    d/dt(gamma_n) <- r_mgamc * (r_pgr_n - gamma_n) / v_gam
    d/dt(omega) <- (r_gwr - r_pwc) / v_incretin
    d/dt(omega_g) <- om_gut_gain * ogc_s - r_gwr

    # Delayed hepatic effects (3 ODEs)
    d/dt(m_hgp_i) <- (m_hgp_i_inf - m_hgp_i) / time_constant_hepatic_insulin_action
    d/dt(m_hgu_i) <- (m_hgu_i_inf - m_hgu_i) / time_constant_hepatic_insulin_action
    d/dt(f2_hgp) <- ((m_hgp_gam0 - 1) / 2 - f2_hgp) / time_constant_hepatic_glucagon_counterregulation

    # Pancreatic insulin secretion dynamics (3 ODEs)
    d/dt(p_pir) <- pir_alpha * (p_pir_inf - p_pir)
    d/dt(i_pir) <- pir_beta * (x_pir - i_pir)
    d/dt(q_pir) <- pir_k * (pir_q0 - q_pir) + pir_gamma * p_pir - s_pir

    # Gastric emptying and intestinal glucose absorption (2 ODEs)
    d/dt(g_s) <- ogc_s - g_s / time_constant_gastric_emptying
    d/dt(r_oga) <- g_s / (time_constant_glucose_absorption * time_constant_gastric_emptying) - r_oga / time_constant_glucose_absorption

    # -------------------------------------------------------------------
    # 5. Initial conditions at t = 0 (fasting basal state)
    # -------------------------------------------------------------------
    g_bv(0) <- g_bv_b
    g_bi(0) <- g_bi_b
    g_h(0) <- g_h_b
    g_l(0) <- g_l_b
    g_k(0) <- g_k_b
    g_pv(0) <- g_pv_b
    g_pi(0) <- g_pi_b
    g_g(0) <- g_g_b
    g_pn(0) <- g_pn_b

    i_b(0) <- i_b_b
    i_h(0) <- i_h_b
    i_l(0) <- i_l_b
    i_k(0) <- i_k_b
    i_pv(0) <- i_pv_b
    i_pi(0) <- i_pi_b
    i_g(0) <- i_g_b
    i_pn(0) <- i_pn_b

    gamma_n(0) <- 1
    omega(0) <- 0
    omega_g(0) <- 0

    m_hgp_i(0) <- 1
    m_hgu_i(0) <- 1
    f2_hgp(0) <- 0

    p_pir(0) <- p_pir_b
    i_pir(0) <- i_pir_b
    q_pir(0) <- q_pir_b

    g_s(0) <- 0
    r_oga(0) <- 0

    # -------------------------------------------------------------------
    # 6. Intravenous infusion scaling:
    #    - Dose IV glucose into g_h in mg (rate in mg/min) -> + r_IVG / V_H^G
    #    - Dose IV insulin into i_h in mU (rate in mU/min) -> + r_IVI / V_H^I
    # -------------------------------------------------------------------
    f(g_h) <- 1 / v_h_g
    f(i_h) <- 1 / v_h_i

    # -------------------------------------------------------------------
    # 7. Primary clinical outputs (forearm peripheral vascular glucose & insulin)
    # -------------------------------------------------------------------
    glucose_pv <- g_pv
    insulin_pv <- i_pv
  })
}
