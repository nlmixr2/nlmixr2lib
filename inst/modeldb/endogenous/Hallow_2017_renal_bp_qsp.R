Hallow_2017_renal_bp_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems physiology model of human renal function,",
    "sodium and water homeostasis, and long-term blood pressure regulation",
    "(Hallow and Gebremichael 2017). Twenty-two ODE states coupling systemic",
    "cardiovascular hemodynamics (two-compartment blood and extracellular",
    "fluid sodium and water balance, venous compliance, cardiac output, total",
    "peripheral resistance, and mean arterial pressure), parallel-nephron",
    "renal vasculature (preafferent, afferent, efferent, and peritubular",
    "resistances), Starling glomerular filtration with Landis-Pappenheimer",
    "oncotic pressure and Poiseuille tubular hydrostatic pressure (Bowman's",
    "space pressure), segmental tubular sodium and water reabsorption along",
    "the proximal tubule (PT), descending and ascending loop of Henle (LoH),",
    "distal convoluted tubule (DCT), and connecting tubule / collecting duct",
    "(CNT/CD), serum creatinine kinetics, and six regulatory feedback",
    "mechanisms: renin-angiotensin-aldosterone system (RAAS: PRC, AngI,",
    "AngII, AT1- and AT2-bound AngII, aldosterone), tubuloglomerular",
    "feedback (TGF), myogenic preafferent autoregulation, renal interstitial",
    "hydrostatic pressure (RIHP) tubular pressure-natriuresis, vasopressin",
    "proportional-integral (PI) control of plasma sodium concentration, and",
    "whole-body autoregulation PI control of cardiac output. Deterministic:",
    "all parameters are fixed literature, equilibrium-derived, or calibrated",
    "constants from the authors' published RxODE code (Supplement 2 and",
    "Supplement 3, calcNomParams_human.R); no IIV or residual error is",
    "reported. Therapy-effect multipliers (ACEi, ARB, DRI, HCTZ, CCB, MRA)",
    "default to untreated values (0% inhibition or multiplier = 1). Time is",
    "in minutes; default initial conditions are the converged baseline",
    "physiological steady state.",
    sep = " "
  )
  reference <- paste(
    "Hallow KM, Gebremichael Y (2017).",
    "A quantitative systems physiology model of renal function and blood",
    "pressure regulation: Model description.",
    "CPT Pharmacometrics Syst Pharmacol 6(6):383-392.",
    "doi:10.1002/psp4.12178. PMID: 28548387. PMCID: PMC5488122.",
    "Equations and parameter values are transcribed from the authors'",
    "published RxODE code (Supporting Information files: Supplement 1",
    "text/equations, Supplement 2 modelfile.R, Supplement 3",
    "calcNomParams_human.R, Supplement 4 steady-state driver script;",
    "also deposited at https://github.com/hallowkm/RenalModel).",
    sep = " "
  )
  vignette <- "Hallow_2017_renal_bp_qsp"

  # All 22 ODE states are paper-specific renal, cardiovascular, RAAS, and
  # feedback-controller variables with no canonical popPK compartment role.
  # Lower-cased snake_case transcriptions of Supplement 2 (modelfile.R):
  #   ang1                   <- AngI
  #   ang2                   <- AngII
  #   at1_bound_ang2         <- AT1_bound_AngII
  #   at2_bound_ang2         <- AT2_bound_AngII
  #   prc                    <- plasma_renin_concentration
  #   blood_volume           <- blood_volume_L
  #   ecf_volume             <- extracellular_fluid_volume
  #   sodium_blood           <- sodium_amount
  #   sodium_ecf             <- ECF_sodium_amount
  #   tgf_effect             <- tubulo_glomerular_feedback_effect
  #   aldo_delayed           <- normalized_aldosterone_level_delayed
  #   preaff_autoreg_signal  <- preafferent_pressure_autoreg_signal
  #   gp_autoreg_signal      <- glomerular_pressure_autoreg_signal
  #   co_delayed             <- cardiac_output_delayed
  #   co_error               <- CO_error
  #   na_conc_error          <- Na_concentration_error
  #   vp_delayed             <- normalized_vasopressin_concentration_delayed
  #   f0_tgf                 <- F0_TGF
  #   p_bowmans              <- P_bowmans
  #   oncotic_pressure_diff  <- oncotic_pressure_difference
  #   sn_md_na_flow_delayed  <- SN_macula_densa_Na_flow_delayed
  #   serum_creatinine       <- serum_creatinine
  paper_specific_compartments <- c(
    "ang1",
    "ang2",
    "at1_ang2_bound",
    "at2_ang2_bound",
    "prc",
    "blood_volume",
    "ecf_volume",
    "sodium_blood",
    "sodium_ecf",
    "tgf_effect",
    "aldo_delayed",
    "preaff_autoreg_signal",
    "gp_autoreg_signal",
    "co_delayed",
    "co_error",
    "na_conc_error",
    "vp_delayed",
    "f0_tgf",
    "p_bowmans",
    "oncotic_pressure_diff",
    "sn_md_na_flow_delayed",
    "serum_creatinine"
  )

  paper_specific_parameters <- c(
    "afferent_signal_nonlin_scale",
    "aldo_cd_scale",
    "aldo_cd_slope",
    "aldo_dct_scale",
    "aldo_dct_slope",
    "aldo_renin_slope",
    "ang1_half_life",
    "ang2_half_life",
    "at1_aff_scale",
    "at1_aff_slope",
    "at1_aldo_slope",
    "at1_ang2_bound_half_life",
    "at1_eff_scale",
    "at1_eff_slope",
    "at1_prc_slope",
    "at1_preaff_scale",
    "at1_preaff_slope",
    "at1_pt_scale",
    "at1_pt_slope",
    "at1_svr_slope",
    "at2_ang2_bound_half_life",
    "baseline_nephrons",
    "blood_volume_nom",
    "c_aldo_secretion",
    "c_cardiac_output_delayed",
    "c_co_error",
    "c_md_flow",
    "c_na_error",
    "c_p_bowmans",
    "c_p_oncotic",
    "c_tgf",
    "c_tgf_reset",
    "c_vasopressin_delay",
    "ccb_effect_aff_res",
    "ccb_effect_eff_res",
    "ccb_effect_preaff_res",
    "co_nom",
    "conc_to_pra_conv",
    "creatinine_synthesis_rate",
    "dc_cd",
    "dc_dt",
    "dc_lh",
    "dc_pt_nom",
    "dri_effect_pra",
    "efferent_signal_nonlin_scale",
    "f_md_scale_tgf",
    "gp_autoreg_scale",
    "hctz_effect_dt_na_reabs",
    "hctz_effect_renin_secretion",
    "ki_co",
    "ki_vp",
    "len_cd",
    "len_dct",
    "len_lh_asc",
    "len_lh_des",
    "len_pt",
    "loh_flow_dependence",
    "md_na_concentration_setpoint",
    "md_renin_tau",
    "mra_effect_aldo_mr",
    "myogenic_steepness",
    "na_controller_gain",
    "na_intake_rate",
    "nom_adh_water_permeability",
    "nom_afferent_diameter",
    "nom_efferent_diameter",
    "nom_glomerular_pressure",
    "nom_kf",
    "nom_loh_na_outflow",
    "nom_mean_filling_pressure",
    "nom_na_in_ascloh",
    "nom_peritubular_resistance",
    "nom_preafferent_arteriole_resistance",
    "nom_preafferent_pressure",
    "nom_systemic_arterial_resistance",
    "nom_water_intake",
    "nominal_ace_activity",
    "nominal_aldosterone_concentration",
    "nominal_at1_receptor_binding_rate",
    "nominal_at2_receptor_binding_rate",
    "nominal_cd_na_reabsorption",
    "nominal_chymase_activity",
    "nominal_dt_na_reabsorption",
    "nominal_equilibrium_at1_ang2_bound",
    "nominal_equilibrium_prc",
    "nominal_loh_na_reabsorption",
    "nominal_pt_na_reabsorption",
    "nominal_vasopressin_conc",
    "pct_target_inhibition_acei",
    "pct_target_inhibition_arb",
    "plasma_protein_concentration",
    "pn_cd_scale",
    "pn_cd_slope",
    "pn_dct_scale",
    "pn_dct_slope",
    "pn_loh_scale",
    "pn_loh_slope",
    "pn_pt_scale",
    "pn_pt_slope",
    "preaff_autoreg_scale",
    "preaff_signal_nonlin_scale",
    "r_venous",
    "ref_na_concentration",
    "renin_half_life",
    "rihp0",
    "tissue_autoreg_scale",
    "tubular_compliance",
    "tubular_fluid_viscosity",
    "venous_compliance",
    "viscosity_length_constant",
    "pressure_venous",
    "pressure_interstitial_mmhg"
  )
  units <- list(
    time = "min",
    dosing = "mEq",
    concentration = "mEq/L"
  )

  compartmentData <- list(
    ang1 = list(
      analyte = "angiotensin I",
      units = "fmol/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    ang2 = list(
      analyte = "angiotensin II",
      units = "fmol/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    at1_ang2_bound = list(
      analyte = "AT1-receptor-bound angiotensin II",
      units = "fmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    at2_ang2_bound = list(
      analyte = "AT2-receptor-bound angiotensin II",
      units = "fmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    prc = list(
      analyte = "renin",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    blood_volume = list(
      analyte = "blood water volume",
      units = "L",
      specimen = "whole blood",
      verified = TRUE
    ),
    ecf_volume = list(
      analyte = "extracellular fluid water volume",
      units = "L",
      specimen = "tissue",
      verified = TRUE
    ),
    sodium_blood = list(
      analyte = "sodium",
      units = "mEq",
      specimen = "whole blood",
      verified = TRUE
    ),
    sodium_ecf = list(
      analyte = "sodium",
      units = "mEq",
      specimen = "tissue",
      verified = TRUE
    ),
    tgf_effect = list(
      analyte = "tubuloglomerular feedback resistance multiplier",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    aldo_delayed = list(
      analyte = "delayed normalized aldosterone signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    preaff_autoreg_signal = list(
      analyte = "delayed preafferent myogenic autoregulation multiplier",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    gp_autoreg_signal = list(
      analyte = "delayed glomerular pressure autoregulation multiplier",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    co_delayed = list(
      analyte = "delayed cardiac output",
      units = "L/min",
      specimen = "not applicable",
      verified = TRUE
    ),
    co_error = list(
      analyte = "integrated cardiac output error signal",
      units = "L",
      specimen = "not applicable",
      verified = TRUE
    ),
    na_conc_error = list(
      analyte = "integrated plasma sodium concentration error signal",
      units = "mEq*min/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    vp_delayed = list(
      analyte = "delayed normalized vasopressin signal",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    f0_tgf = list(
      analyte = "macula densa sodium flow TGF resetting setpoint",
      units = "mEq/min",
      specimen = "not applicable",
      verified = TRUE
    ),
    p_bowmans = list(
      analyte = "Bowman space hydrostatic pressure delay state",
      units = "mmHg",
      specimen = "not applicable",
      verified = TRUE
    ),
    oncotic_pressure_diff = list(
      analyte = "average glomerular capillary oncotic pressure delay state",
      units = "mmHg",
      specimen = "not applicable",
      verified = TRUE
    ),
    sn_md_na_flow_delayed = list(
      analyte = "delayed single-nephron macula densa sodium flow",
      units = "mEq/min",
      specimen = "not applicable",
      verified = TRUE
    ),
    serum_creatinine = list(
      analyte = "creatinine",
      units = "mg*L/dL (10 mg; divided by blood_volume in L to obtain mg/dL)",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Healthy normotensive reference human adult (normal renal and",
      "cardiovascular physiology, baseline sodium intake 100 mEq/day,",
      "water intake 2.1 L/day, 2 million nephrons). Provides the core",
      "backbone extended to salt-sensitive hypertension and antihypertensive",
      "pharmacology in the companion article.",
      sep = " "
    ),
    dose_range = paste(
      "No drug PK. Baseline dietary intake is 100 mEq/day sodium and",
      "2.1 L/day water; perturbation experiments step sodium intake",
      "(Figure 2). Antihypertensive drug mechanisms (ACEi, ARB, DRI, HCTZ,",
      "CCB, MRA) are exposed as fixed multiplier/inhibition parameters set",
      "to untreated baseline.",
      sep = " "
    ),
    notes = paste(
      "Deterministic systems physiology model, not fitted to individual",
      "clinical data. Parameter values are from published human physiological",
      "ranges (Table 1), equilibrium mass-balance relations (Supplement 1",
      "Eqs. A20-A27; Supplement 3 calcNomParams_human.R), prior RAAS modeling",
      "(Table 2; Hallow et al. 2014), and perturbation-response calibration",
      "(Table 3). Simulated steady-state outputs are validated against known",
      "human physiological reference ranges in Table 4.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # ALL parameters are FIXED (deterministic QSP model; no estimation, no
    # IIV, no residual error). Values are transcribed verbatim from the
    # authors' published R code (Supplement 3, calcNomParams_human.R),
    # which outranks Tables 1-3 where the printed tables and code differ
    # (every difference is documented in the vignette).
    # =====================================================================

    # --- Systemic cardiovascular parameters (Supplement 3 lines 9-22) ----
    co_nom <- fixed(5); label("Cardiac output setpoint CO_nom (L/min)") # Supplement 3 line 10; Table 1 CO0 = 5 L/min
    blood_volume_nom <- fixed(5); label("Nominal blood volume blood_volume_nom (L)") # Supplement 3 line 12
    na_intake_rate <- fixed(100 / 24 / 60); label("Dietary sodium intake rate Na_intake_rate; 100 mEq/day (mEq/min)") # Supplement 3 line 13; Table 1 Phi_Na,in = 100 mmol/day
    nom_water_intake <- fixed(2.1); label("Nominal daily water intake nom_water_intake (L/day)") # Supplement 3 line 14 (Table 1 prints 2 L/day; Table 4 24 h urine volume = 2.1 L/day)
    ref_na_concentration <- fixed(140); label("Reference plasma sodium concentration ref_Na_concentration (mEq/L)") # Supplement 3 line 15; Table 1 CNa,0 = 140 mEq/L
    plasma_protein_concentration <- fixed(7); label("Plasma protein concentration plasma_protein_concentration (g/dL)") # Supplement 3 line 16; Table 1 Cprot = 7 g/dL
    pressure_venous <- fixed(4); label("Renal and systemic venous pressure P_venous (mmHg)") # Supplement 3 line 18; Table 1 Pvenous = 4 mmHg
    r_venous <- fixed(3.4); label("Venous resistance R_venous (mmHg*min/L)") # Supplement 3 line 19
    nom_mean_filling_pressure <- fixed(7); label("Nominal mean cardiac filling pressure nom_mean_filling_pressure (mmHg)") # Supplement 3 line 21
    venous_compliance <- fixed(0.13); label("Venous compliance venous_compliance (L/mmHg)") # Supplement 3 line 22 (Table 1 prints 135 mmHg/L; Eq. 25 divides delta-Vb by venous_compliance)

    # --- Renal filtration and vasculature (Supplement 3 lines 26-35) -----
    baseline_nephrons <- fixed(2e6); label("Total number of functional nephrons baseline_nephrons (count)") # Supplement 3 line 27; Table 1 Nnephrons = 2.00e6
    nom_kf <- fixed(3.9); label("Glomerular ultrafiltration coefficient nom_Kf (nL/(min*mmHg))") # Supplement 3 line 28; Table 1 Kf = 3.9 nL/min-mmHg
    nom_preafferent_arteriole_resistance <- fixed(19); label("Baseline preafferent arteriole resistance nom_preafferent_arteriole_resistance (mmHg*min/L)") # Supplement 3 line 33 (Table 1 prints Rpreaff,0 = 14 mmHg-min/L)
    nom_afferent_diameter <- fixed(1.5e-5); label("Baseline afferent arteriole diameter nom_afferent_diameter (m)") # Supplement 3 line 34 (15 um; Table 1 prints 1.5 um typo)
    nom_efferent_diameter <- fixed(1.1e-5); label("Baseline efferent arteriole diameter nom_efferent_diameter (m)") # Supplement 3 line 35 (11 um; Table 1 prints 1.1 um typo)

    # --- Renal tubule geometry and reabsorption (Supplement 3 lines 38-61)
    dc_pt_nom <- fixed(27e-6); label("Proximal tubule control diameter Dc_pt_nom (m)") # Supplement 3 line 38; Table 1 Dc_pt = 27 um
    dc_lh <- fixed(17e-6); label("Loop of Henle control diameter Dc_lh (m)") # Supplement 3 line 39; Table 1 Dc_loh = 17 um
    dc_dt <- fixed(17e-6); label("Distal convoluted tubule control diameter Dc_dt (m)") # Supplement 3 line 40; Table 1 Dc_dt = 17 um
    dc_cd <- fixed(22e-6); label("Effective CNT/CD control diameter Dc_cd (m)") # Supplement 3 line 41 (Table 1 prints 17 um)
    len_pt <- fixed(0.014); label("Total proximal tubule length L_pt_s1+s2+s3 (m)") # Supplement 3 lines 43-45 (0.005 + 0.005 + 0.004 m); Table 1 Lpt = 14 mm
    len_lh_des <- fixed(0.01); label("Descending loop of Henle length L_lh_des (m)") # Supplement 3 line 46; Table 1 Lloh_des = 10 mm
    len_lh_asc <- fixed(0.01); label("Ascending loop of Henle length L_lh_asc (m)") # Supplement 3 line 47; Table 1 Lloh_asc = 10 mm
    len_dct <- fixed(0.005); label("Distal convoluted tubule length L_dct (m)") # Supplement 3 line 48; Table 1 Ldt = 5 mm
    len_cd <- fixed(0.01); label("Connecting tubule and collecting duct length L_cd (m)") # Supplement 3 line 49; Table 1 Lcd = 10 mm
    tubular_compliance <- fixed(0.2); label("Tubular compliance exponent tubular_compliance (unitless)") # Supplement 3 line 51; Table 1 beta = 0.2
    pc_pt_mmhg <- fixed(14); label("Proximal tubule control transmural pressure Pc_pt_mmHg (mmHg)") # Supplement 3 line 52 (plus 5 mmHg interstitial = 19 mmHg; Table 1 prints 19.4 mmHg)
    pc_lh_des_mmhg <- fixed(10.5); label("Descending loop of Henle control transmural pressure Pc_lh_des_mmHg (mmHg)") # Supplement 3 line 53 (Table 1 prints 8 mmHg)
    pc_lh_asc_mmhg <- fixed(7); label("Ascending loop of Henle control transmural pressure Pc_lh_asc_mmHg (mmHg)") # Supplement 3 line 54; Table 1 Pc_asc_loh = 7 mmHg
    pc_dt_mmhg <- fixed(3); label("Distal convoluted tubule control transmural pressure Pc_dt_mmHg (mmHg)") # Supplement 3 line 55 (Table 1 prints 6 mmHg)
    pc_cd_mmhg <- fixed(2); label("CNT/CD control transmural pressure Pc_cd_mmHg (mmHg)") # Supplement 3 line 56 (Table 1 prints 5 mmHg)
    pressure_interstitial_mmhg <- fixed(5); label("Renal interstitial pressure offset P_interstitial_mmHg (mmHg)") # Supplement 3 line 57
    nominal_pt_na_reabsorption <- fixed(0.7); label("Nominal PT fractional sodium reabsorption nominal_pt_na_reabsorption (fraction)") # Supplement 3 line 58; Table 1 eta_pt = 0.7
    nominal_loh_na_reabsorption <- fixed(0.8); label("Nominal LoH fractional sodium reabsorption nominal_loh_na_reabsorption (fraction)") # Supplement 3 line 59 (Table 1 prints 0.88)
    nominal_dt_na_reabsorption <- fixed(0.5); label("Nominal DCT fractional sodium reabsorption nominal_dt_na_reabsorption (fraction)") # Supplement 3 line 60; Table 1 eta_dt = 0.5
    loh_flow_dependence <- fixed(1); label("LoH flow-dependent reabsorption factor LoH_flow_dependence (unitless)") # Supplement 3 line 61 (main text Methods states 0.85)

    # --- Equilibrium-derived baseline setpoints (Supplement 3 lines 83-123)
    # Computed once in calcNomParams_human.R at normal human baseline so that
    # structural parameters can be perturbed independently without shifting
    # the physiological setpoints (see Supplement 3 line 135).
    nom_preafferent_pressure <- fixed(74); label("Baseline preafferent pressure setpoint nom_preafferent_pressure (mmHg)") # Supplement 3 line 83: 93 - 1*19 = 74
    nom_glomerular_pressure <- fixed(59.1851851851852); label("Baseline glomerular pressure setpoint nom_glomerular_pressure (mmHg)") # Supplement 3 line 86: 74 - 1*(0.001*1.5e-9/1.5e-5^4/2e6)
    rihp0 <- fixed(7.95917603280279); label("Baseline renal interstitial hydrostatic pressure setpoint RIHP0 (mmHg)") # Supplement 3 lines 89-91: nom_postglomerular_pressure
    nom_na_in_ascloh <- fixed(1.99593333333333e-6); label("Baseline single-nephron sodium delivery to ascending LoH nom_Na_in_AscLoH (mEq/min)") # Supplement 3 line 103: nom_PT_Na_outflow / baseline_nephrons
    nom_loh_na_outflow <- fixed(0.798373333333333); label("Baseline whole-kidney LoH sodium outflow nom_LoH_Na_outflow (mEq/min)") # Supplement 3 line 106: nom_PT_Na_outflow * (1 - 0.8)
    nominal_cd_na_reabsorption <- fixed(0.826035160381943); label("Nominal CNT/CD fractional sodium reabsorption nominal_cd_na_reabsorption (fraction)") # Supplement 3 line 108: 1 - Na_intake_rate / nom_DT_Na_outflow (Supplement 1 text: 0.827)
    nom_peritubular_resistance <- fixed(3.95917603280279); label("Baseline peritubular resistance nom_peritubular_resistance (mmHg*min/L)") # Supplement 3 line 114: nom_RVR - (Rpreaff + (Raa + Rea)/N)
    nom_systemic_arterial_resistance <- fixed(15.2); label("Baseline systemic arterial resistance nom_systemic_arterial_resistance (mmHg*min/L)") # Supplement 3 line 120: 93/5 - 3.4 = 15.2
    creatinine_synthesis_rate <- fixed(0.874408888888889); label("Equilibrium creatinine synthesis rate creatinine_synthesis_rate (mg/min)") # Supplement 3 line 123: 0.92 * 0.01 * nom_GFR

    # --- AT1-bound AngII regulatory effects (Supplement 3 lines 156-165) -
    at1_svr_slope <- fixed(0); label("AT1-bound AngII linear slope on SVR AT1_svr_slope (mL/fmol)") # Supplement 3 line 156 (Table 3 prints SAT1,sys = 0.02)
    at1_preaff_scale <- fixed(0.5); label("AT1-bound AngII maximal effect on preafferent resistance AT1_preaff_scale (unitless)") # Supplement 3 line 157; Table 3 SAT1,preaff = 0.5
    at1_preaff_slope <- fixed(7); label("AT1-bound AngII logistic slope on preafferent resistance AT1_preaff_slope (fmol/mL)") # Supplement 3 line 158; Table 3 mAT1 = 7
    at1_aff_scale <- fixed(0.5); label("AT1-bound AngII maximal effect on afferent resistance AT1_aff_scale (unitless)") # Supplement 3 line 159; Table 3 SAT1,aff = 0.5
    at1_aff_slope <- fixed(7); label("AT1-bound AngII logistic slope on afferent resistance AT1_aff_slope (fmol/mL)") # Supplement 3 line 160; Table 3 mAT1 = 7
    at1_eff_scale <- fixed(0.3); label("AT1-bound AngII maximal effect on efferent resistance AT1_eff_scale (unitless)") # Supplement 3 line 161; Table 3 SAT1,eff = 0.3
    at1_eff_slope <- fixed(7); label("AT1-bound AngII logistic slope on efferent resistance AT1_eff_slope (fmol/mL)") # Supplement 3 line 162; Table 3 mAT1 = 7
    at1_pt_scale <- fixed(0.1); label("AT1-bound AngII maximal effect on PT sodium reabsorption AT1_PT_scale (unitless)") # Supplement 3 line 163; Table 3 SAT1,PT = 0.1
    at1_pt_slope <- fixed(7); label("AT1-bound AngII logistic slope on PT sodium reabsorption AT1_PT_slope (fmol/mL)") # Supplement 3 line 164; Table 3 mAT1 = 7
    at1_aldo_slope <- fixed(0.05); label("AT1-bound AngII linear slope on aldosterone AT1_aldo_slope (mL/fmol)") # Supplement 3 line 165; Table 3 SAT1,aldo = 0.05

    # --- Aldosterone regulatory effects (Supplement 3 lines 169-174) -----
    nominal_aldosterone_concentration <- fixed(85); label("Nominal plasma aldosterone concentration nominal_aldosterone_concentration (pg/mL)") # Supplement 3 line 169; Table 2 Aldo0 = 85 (Table 4 confirms pg/mL)
    aldo_dct_scale <- fixed(0); label("Aldosterone maximal effect on DCT sodium reabsorption aldo_DCT_scale (unitless)") # Supplement 3 line 170 (Table 3 prints Saldo,DCT = 0.1)
    aldo_dct_slope <- fixed(0.5); label("Aldosterone logistic slope on DCT sodium reabsorption aldo_DCT_slope (unitless)") # Supplement 3 line 171; Table 3 maldo = 0.5
    aldo_cd_scale <- fixed(0.3); label("Aldosterone maximal effect on CNT/CD sodium reabsorption aldo_CD_scale (unitless)") # Supplement 3 line 172; Table 3 Saldo,CD = 0.3
    aldo_cd_slope <- fixed(0.5); label("Aldosterone logistic slope on CNT/CD sodium reabsorption aldo_CD_slope (unitless)") # Supplement 3 line 173; Table 3 maldo = 0.5
    aldo_renin_slope <- fixed(-0.05); label("Aldosterone negative feedback slope on renin secretion aldo_renin_slope (unitless)") # Supplement 3 line 174 (Table 2 prints Aaldo-renin = -0.1)

    # --- Blood-ECF exchange and vasopressin controller (Supp. 3 177-191) -
    q_water <- fixed(1); label("Blood-ECF osmotic water exchange constant Q_water (L^2/(mEq*min))") # Supplement 3 line 177; Table 3 Qwater = 1
    q_sodium_blood_ecf <- fixed(1); label("Blood-ECF sodium exchange rate constant Q_Na (L/min)") # Supplement 3 line 178; Table 3 QNa = 1
    na_controller_gain <- fixed(2); label("Overall vasopressin PI controller gain Na_controller_gain (unitless)") # Supplement 3 line 181
    kp_vp <- fixed(0.05); label("Vasopressin proportional controller gain Kp_VP (L/mEq)") # Supplement 3 line 182
    ki_vp <- fixed(2e-5); label("Vasopressin integral controller gain Ki_VP (L/(mEq*min))") # Supplement 3 line 183
    nom_adh_water_permeability <- fixed(0.98); label("Nominal collecting duct aquaporin water permeability nom_ADH_water_permeability (fraction)") # Supplement 3 line 186
    nominal_vasopressin_conc <- fixed(4); label("Nominal plasma vasopressin concentration nominal_vasopressin_conc (pg/mL)") # Supplement 3 line 189
    water_intake_vasopressin_scale <- fixed(0); label("Vasopressin effect scale on water intake water_intake_vasopressin_scale (unitless)") # Supplement 3 line 190
    water_intake_vasopressin_slope <- fixed(-0.5); label("Vasopressin logistic slope on water intake water_intake_vasopressin_slope (unitless)") # Supplement 3 line 191

    # --- TGF, macula densa renin, and vascular saturation (Supp. 3 195-209)
    emax_tubuloglomerular_feedback <- fixed(0.7); label("Tubuloglomerular feedback maximal response S_tubulo_glomerular_feedback (unitless)") # Supplement 3 line 195 (Table 3 prints STGF = 0.6)
    f_md_scale_tgf <- fixed(6); label("Tubuloglomerular feedback logistic slope F_md_scale_tubulo_glomerular_feedback (mEq/L)") # Supplement 3 line 196 (Table 3 prints mTGF = 0.5)
    md_na_concentration_setpoint <- fixed(62.4); label("Macula densa sodium concentration setpoint MD_Na_concentration_setpoint (mEq/L)") # Supplement 3 line 197
    md_renin_tau <- fixed(2); label("Macula densa sodium flow effect on renin secretion md_renin_tau (min/mEq)") # Supplement 3 line 201 (Table 2 prints Amd-ren = 1.25)
    preaff_signal_nonlin_scale <- fixed(3); label("Preafferent arteriole saturation steepness preaff_signal_nonlin_scale (unitless)") # Supplement 3 line 207
    afferent_signal_nonlin_scale <- fixed(3); label("Afferent arteriole saturation steepness afferent_signal_nonlin_scale (unitless)") # Supplement 3 line 208
    efferent_signal_nonlin_scale <- fixed(3); label("Efferent arteriole saturation steepness efferent_signal_nonlin_scale (unitless)") # Supplement 3 line 209

    # --- RAAS kinetics (Supplement 3 lines 212-226; Table 2) -------------
    # Note: in Supplement 2, RAAS degradation and conversion rates are in 1/h
    # while the ODE time axis t is in min (documented in the vignette).
    ang1_half_life <- fixed(0.008333); label("Angiotensin I half-life AngI_half_life (h)") # Supplement 3 line 212; Table 2 Kd,AngI = 83.2 /h
    ang2_half_life <- fixed(0.011); label("Angiotensin II half-life AngII_half_life (h)") # Supplement 3 line 213; Table 2 Kd,AngII = 63 /h
    at1_ang2_bound_half_life <- fixed(0.2); label("AT1-bound AngII half-life AT1_bound_AngII_half_life (h)") # Supplement 3 line 214; Table 2 Kd,AT1 = 3.47 /h
    at1_prc_slope <- fixed(-1.2); label("AT1-bound AngII negative feedback exponent on renin secretion AT1_PRC_slope (unitless)") # Supplement 3 line 215; Table 2 AAT1-renin = -1.2
    at2_ang2_bound_half_life <- fixed(0.2); label("AT2-bound AngII half-life AT2_bound_AngII_half_life (h)") # Supplement 3 line 217
    conc_to_pra_conv <- fixed(61); label("PRC to PRA conversion factor; fmol/(mL*h) per pg/mL (fmol/(pg*h))") # Supplement 3 line 218
    nominal_ace_activity <- fixed(48.9); label("Nominal ACE conversion rate of AngI to AngII nominal_ACE_activity (1/h)") # Supplement 3 line 220; Table 2 ACE = 48.9 /h
    nominal_at1_receptor_binding_rate <- fixed(12.1); label("Nominal AT1 receptor binding rate nominal_AT1_receptor_binding_rate (1/h)") # Supplement 3 line 221; Table 2 CAT1 = 12.1 /h
    nominal_at2_receptor_binding_rate <- fixed(4.0); label("Nominal AT2 receptor binding rate nominal_AT2_receptor_binding_rate (1/h)") # Supplement 3 line 222; Table 2 CAT2 = 4 /h
    nominal_chymase_activity <- fixed(1.25); label("Nominal chymase conversion rate of AngI to AngII nominal_chymase_activity (1/h)") # Supplement 3 line 223; Table 2 Chymase = 1.25 /h
    nominal_equilibrium_at1_ang2_bound <- fixed(16.63); label("Nominal equilibrium AT1-bound AngII nominal_equilibrium_AT1_bound_AngII (fmol/mL)") # Supplement 3 line 224; Table 2 AT1-bound_AngII0 = 16.6 fmol/mL
    nominal_equilibrium_prc <- fixed(16.4); label("Nominal equilibrium plasma renin concentration nominal_equilibrium_PRC (pg/mL)") # Supplement 3 line 225 (Table 4 PRC = 16.8 pg/mL; Table 2 prints 62.9)
    renin_half_life <- fixed(0.1733); label("Plasma renin half-life renin_half_life (h)") # Supplement 3 line 226; Table 2 Kd,renin = 4 /h

    # --- Delay and controller transfer constants (Supplement 3 229-244) --
    c_aldo_secretion <- fixed(1000); label("Aldosterone delay state rate constant C_aldo_secretion (1/min)") # Supplement 3 line 229
    c_p_bowmans <- fixed(1000); label("Bowman pressure delay state rate constant C_P_bowmans (1/min)") # Supplement 3 line 230
    c_p_oncotic <- fixed(1000); label("Oncotic pressure delay state rate constant C_P_oncotic (1/min)") # Supplement 3 line 231
    c_tgf_reset <- fixed(0); label("TGF setpoint resetting rate constant; 0 disables resetting C_tgf_reset (1/min)") # Supplement 3 line 233
    c_cardiac_output_delayed <- fixed(0.001); label("Cardiac output delay state rate constant C_cardiac_output_delayed (1/min)") # Supplement 3 line 234
    c_co_error <- fixed(1e-5); label("Cardiac output PI integral error scaling C_co_error (unitless)") # Supplement 3 line 235
    c_vasopressin_delay <- fixed(1); label("Vasopressin delay state rate constant C_vasopressin_delay (1/min)") # Supplement 3 line 236
    c_md_flow <- fixed(0.001); label("Macula densa sodium flow delay rate constant C_md_flow (1/min)") # Supplement 3 line 238
    c_tgf <- fixed(1); label("Tubuloglomerular feedback delay rate constant C_tgf (1/min)") # Supplement 3 line 239
    c_na_error <- fixed(1 / 6); label("Sodium PI integral error scaling C_Na_error (unitless)") # Supplement 3 line 244

    # --- Antihypertensive therapy-effect levers (Supplement 3 250-258) ---
    hctz_effect_dt_na_reabs <- fixed(1); label("HCTZ multiplier on DCT sodium reabsorption; 1 = untreated (unitless)") # Supplement 3 line 250
    hctz_effect_renin_secretion <- fixed(1); label("HCTZ multiplier on renin secretion; 1 = untreated (unitless)") # Supplement 3 line 251
    dri_effect_pra <- fixed(1); label("Direct renin inhibitor multiplier on PRA; 1 = untreated (unitless)") # Supplement 3 line 252
    ccb_effect_preaff_res <- fixed(1); label("CCB multiplier on preafferent resistance; 1 = untreated (unitless)") # Supplement 3 line 253
    ccb_effect_aff_res <- fixed(1); label("CCB multiplier on afferent resistance; 1 = untreated (unitless)") # Supplement 3 line 254
    ccb_effect_eff_res <- fixed(1); label("CCB multiplier on efferent resistance; 1 = untreated (unitless)") # Supplement 3 line 255
    mra_effect_aldo_mr <- fixed(1); label("MR antagonist multiplier on aldosterone-MR signaling; 1 = untreated (unitless)") # Supplement 3 line 256
    pct_target_inhibition_arb <- fixed(0); label("ARB fractional inhibition of AT1 receptor binding; 0 = untreated (fraction)") # Supplement 3 line 257
    pct_target_inhibition_acei <- fixed(0); label("ACEi fractional inhibition of ACE activity; 0 = untreated (fraction)") # Supplement 3 line 258

    # --- Whole-body CO autoregulation, myogenic, and pressure-natriuresis
    tissue_autoreg_scale <- fixed(1); label("Whole-body cardiac output autoregulation scale tissue_autoreg_scale (unitless)") # Supplement 3 line 262
    kp_co <- fixed(1.5); label("Cardiac output proportional controller gain Kp_CO (min/L)") # Supplement 3 line 263 (Table 3 prints GCO-tpr = 2)
    ki_co <- fixed(30); label("Cardiac output integral controller gain Ki_CO (1/L)") # Supplement 3 line 264 (Table 3 prints Ki-tpr = 100)
    gp_autoreg_scale <- fixed(0); label("Glomerular pressure myogenic autoregulation scale gp_autoreg_scale (unitless)") # Supplement 3 line 271
    preaff_autoreg_scale <- fixed(0.5); label("Preafferent myogenic autoregulation scale preaff_autoreg_scale (unitless)") # Supplement 3 line 272; Table 3 Sautoreg = 0.5
    myogenic_steepness <- fixed(2); label("Myogenic autoregulation logistic slope myogenic_steepness (mmHg)") # Supplement 3 line 273; Table 3 mautoreg = 2
    pn_pt_scale <- fixed(3); label("Pressure-natriuresis maximal effect on PT sodium reabsorption (unitless)") # Supplement 3 line 279; Table 3 SP-N,PT = 3
    pn_pt_slope <- fixed(1); label("Pressure-natriuresis logistic slope on PT sodium reabsorption (mmHg)") # Supplement 3 line 280
    pn_loh_scale <- fixed(3); label("Pressure-natriuresis maximal effect on LoH sodium reabsorption (unitless)") # Supplement 3 line 282; Table 3 SP-N,LoH = 3
    pn_loh_slope <- fixed(1); label("Pressure-natriuresis logistic slope on LoH sodium reabsorption (mmHg)") # Supplement 3 line 283
    pn_dct_scale <- fixed(3); label("Pressure-natriuresis maximal effect on DCT sodium reabsorption (unitless)") # Supplement 3 line 285; Table 3 SP-N,DCT = 3
    pn_dct_slope <- fixed(1); label("Pressure-natriuresis logistic slope on DCT sodium reabsorption (mmHg)") # Supplement 3 line 286
    pn_cd_scale <- fixed(3); label("Pressure-natriuresis maximal effect on CNT/CD sodium reabsorption (unitless)") # Supplement 3 line 289; Table 3 SP-N,CD = 3
    pn_cd_slope <- fixed(1); label("Pressure-natriuresis logistic slope on CNT/CD sodium reabsorption (mmHg)") # Supplement 3 line 290

    # --- Physical viscosity constants (Supplement 3 lines 309-310) -------
    viscosity_length_constant <- fixed(1.5e-9); label("Poiseuille arteriole viscosity-length factor 128*mu*L/pi (mmHg*min*m)") # Supplement 3 line 309
    tubular_fluid_viscosity <- fixed(1.16667e-5); label("Tubular fluid dynamic viscosity gamma (Pa*min)") # Supplement 3 line 310
  })

  model({
    # =====================================================================
    # 1. Systemic Hemodynamics (Supplement 2 lines 17-46; Eqs. 25-28, 34)
    # =====================================================================
    tissue_autoregulation_signal <- max(
      0.1,
      1 + tissue_autoreg_scale * (kp_co * (co_delayed - co_nom) + ki_co * co_error)
    )

    at1_svr_int <- 1 - at1_svr_slope * nominal_equilibrium_at1_ang2_bound
    at1_ang2_bound_effect_on_svr <- at1_svr_int + at1_svr_slope * at1_ang2_bound

    systemic_arterial_resistance <- nom_systemic_arterial_resistance *
      tissue_autoregulation_signal * at1_ang2_bound_effect_on_svr

    resistance_to_venous_return <- (8 * r_venous + systemic_arterial_resistance) / 31
    mean_filling_pressure <- nom_mean_filling_pressure +
      (blood_volume - blood_volume_nom) / venous_compliance
    cardiac_output <- mean_filling_pressure / resistance_to_venous_return

    peripheral_resistance_total <- systemic_arterial_resistance + r_venous
    mean_arterial_pressure_map <- cardiac_output * peripheral_resistance_total

    # =====================================================================
    # 2. Renal Vasculature (Supplement 2 lines 48-109; Eqs. 1-3, 6, A8-A9)
    # =====================================================================
    at1_preaff_int <- 1 - at1_preaff_scale / 2
    at1_effect_on_preaff <- at1_preaff_int +
      at1_preaff_scale * expit((at1_ang2_bound - nominal_equilibrium_at1_ang2_bound) / at1_preaff_slope)

    at1_aff_int <- 1 - at1_aff_scale / 2
    at1_effect_on_aff <- at1_aff_int +
      at1_aff_scale * expit((at1_ang2_bound - nominal_equilibrium_at1_ang2_bound) / at1_aff_slope)

    at1_eff_int <- 1 - at1_eff_scale / 2
    at1_effect_on_eff <- at1_eff_int +
      at1_eff_scale * expit((at1_ang2_bound - nominal_equilibrium_at1_ang2_bound) / at1_eff_slope)

    preaff_arteriole_signal_multiplier <- at1_effect_on_preaff * preaff_autoreg_signal * ccb_effect_preaff_res
    preaff_arteriole_adjusted_signal_multiplier <- expit(
      -preaff_signal_nonlin_scale * (1 - preaff_arteriole_signal_multiplier)
    ) + 0.5
    preafferent_arteriole_resistance <- nom_preafferent_arteriole_resistance *
      preaff_arteriole_adjusted_signal_multiplier

    # 0.001 converts m^3/L so resistance is in mmHg*min/L (Supplement 3 L_m3)
    nom_afferent_arteriole_resistance <- 0.001 * viscosity_length_constant / (nom_afferent_diameter^4)
    afferent_arteriole_signal_multiplier <- tgf_effect * at1_effect_on_aff * gp_autoreg_signal * ccb_effect_aff_res
    afferent_arteriole_adjusted_signal_multiplier <- expit(
      -afferent_signal_nonlin_scale * (1 - afferent_arteriole_signal_multiplier)
    ) + 0.5
    afferent_arteriole_resistance <- nom_afferent_arteriole_resistance *
      afferent_arteriole_adjusted_signal_multiplier

    nom_efferent_arteriole_resistance <- 0.001 * viscosity_length_constant / (nom_efferent_diameter^4)
    efferent_arteriole_signal_multiplier <- at1_effect_on_eff * ccb_effect_eff_res
    efferent_arteriole_adjusted_signal_multiplier <- expit(
      -efferent_signal_nonlin_scale * (1 - efferent_arteriole_signal_multiplier)
    ) + 0.5
    efferent_arteriole_resistance <- nom_efferent_arteriole_resistance *
      efferent_arteriole_adjusted_signal_multiplier

    peritubular_resistance <- nom_peritubular_resistance * baseline_nephrons
    renal_vascular_resistance <- preafferent_arteriole_resistance +
      (afferent_arteriole_resistance + efferent_arteriole_resistance + peritubular_resistance) / baseline_nephrons

    renal_blood_flow_l_min <- (mean_arterial_pressure_map - pressure_venous) / renal_vascular_resistance

    preafferent_pressure <- mean_arterial_pressure_map -
      renal_blood_flow_l_min * preafferent_arteriole_resistance
    glomerular_pressure <- mean_arterial_pressure_map -
      renal_blood_flow_l_min * (preafferent_arteriole_resistance + afferent_arteriole_resistance / baseline_nephrons)
    postglomerular_pressure <- mean_arterial_pressure_map -
      renal_blood_flow_l_min * (preafferent_arteriole_resistance +
        (afferent_arteriole_resistance + efferent_arteriole_resistance) / baseline_nephrons)

    preaff_autoreg_int <- 1 - preaff_autoreg_scale / 2
    preafferent_pressure_autoreg_function <- preaff_autoreg_int +
      preaff_autoreg_scale * expit((preafferent_pressure - nom_preafferent_pressure) / myogenic_steepness)
    gp_autoreg_int <- 1 - gp_autoreg_scale / 2
    glomerular_pressure_autoreg_function <- gp_autoreg_int +
      gp_autoreg_scale * expit((glomerular_pressure - nom_glomerular_pressure) / myogenic_steepness)

    # =====================================================================
    # 3. Glomerular Filtration, Creatinine, Oncotic Pressure (Supp. 2 112-139)
    # =====================================================================
    net_filtration_pressure <- glomerular_pressure - oncotic_pressure_diff - p_bowmans
    sngfr_nl_min <- nom_kf * net_filtration_pressure
    gfr_l_min <- sngfr_nl_min / 1e9 * baseline_nephrons
    gfr_ml_min <- gfr_l_min * 1000

    # 0.01 converts mL to dL (Supplement 3 dl_ml = 0.01)
    serum_creatinine_concentration <- serum_creatinine / blood_volume
    creatinine_clearance_rate <- gfr_ml_min * 0.01 * serum_creatinine_concentration

    # Landis-Pappenheimer oncotic pressure (Eqs. A5-A6)
    oncotic_pressure_in <- 1.629 * plasma_protein_concentration + 0.2935 * (plasma_protein_concentration^2)
    snrbf_nl_min <- 1e9 * renal_blood_flow_l_min / baseline_nephrons
    plasma_protein_concentration_out <- snrbf_nl_min * plasma_protein_concentration /
      (snrbf_nl_min - sngfr_nl_min)
    oncotic_pressure_out <- 1.629 * plasma_protein_concentration_out +
      0.2935 * (plasma_protein_concentration_out^2)
    oncotic_pressure_avg <- (oncotic_pressure_in + oncotic_pressure_out) / 2

    # =====================================================================
    # 4. Plasma Sodium Concentration and Vasopressin (Supp. 2 141-161)
    # =====================================================================
    na_concentration <- sodium_blood / blood_volume
    ecf_na_concentration <- sodium_ecf / ecf_volume

    na_water_controller <- na_controller_gain *
      (kp_vp * (na_concentration - ref_na_concentration) + ki_vp * na_conc_error)
    normalized_vasopressin_concentration <- 1 + na_water_controller
    vasopressin_concentration <- nominal_vasopressin_conc * normalized_vasopressin_concentration

    water_intake_vp_int <- 1 - water_intake_vasopressin_scale / 2
    water_intake <- (nom_water_intake / 1440) *
      (water_intake_vp_int +
        water_intake_vasopressin_scale * expit(-(vp_delayed - 1) / water_intake_vasopressin_slope))
    daily_water_intake <- water_intake * 1440

    # =====================================================================
    # 5. Tubular Flow and Sodium/Water Reabsorption (Supp. 2 163-332)
    # =====================================================================
    sn_filtered_na_load <- (sngfr_nl_min / 1e9) * na_concentration
    filtered_na_load <- sn_filtered_na_load * baseline_nephrons

    # Pressure-natriuresis through RIHP (approximated by postglomerular pressure)
    pn_pt_int <- 1 - pn_pt_scale / 2
    pn_pt_effect <- max(0.001, pn_pt_int + pn_pt_scale * expit(-(postglomerular_pressure - rihp0) / pn_pt_slope))

    pn_loh_int <- 1 - pn_loh_scale / 2
    pn_loh_effect <- max(0.001, pn_loh_int + pn_loh_scale * expit(-(postglomerular_pressure - rihp0) / pn_loh_slope))

    pn_dct_mag <- max(0, pn_dct_scale)
    pn_dct_int <- 1 - pn_dct_mag / 2
    pn_dct_effect <- max(0.001, pn_dct_int + pn_dct_mag * expit(-(postglomerular_pressure - rihp0) / pn_dct_slope))

    pn_cd_mag <- max(0, pn_cd_scale)
    pn_cd_int <- 1 - pn_cd_mag / 2
    pn_cd_effect <- max(0.001, pn_cd_int + pn_cd_mag * expit(-(postglomerular_pressure - rihp0) / pn_cd_slope))

    # AT1-bound AngII effect on PT reabsorption
    at1_pt_int <- 1 - at1_pt_scale / 2
    at1_effect_on_pt <- at1_pt_int +
      at1_pt_scale * expit((at1_ang2_bound - nominal_equilibrium_at1_ang2_bound) / at1_pt_slope)

    # Aldosterone effect on DCT and CNT/CD reabsorption
    aldosterone_concentration <- aldo_delayed * nominal_aldosterone_concentration
    aldo_mr_norm_effect <- aldo_delayed * mra_effect_aldo_mr

    aldo_dct_int <- 1 - aldo_dct_scale / 2
    aldo_effect_on_dct <- aldo_dct_int +
      aldo_dct_scale * expit((aldo_mr_norm_effect - 1) / aldo_dct_slope)

    aldo_cd_int <- 1 - aldo_cd_scale / 2
    aldo_effect_on_cd <- aldo_cd_int +
      aldo_cd_scale * expit((aldo_mr_norm_effect - 1) / aldo_cd_slope)

    # Segmental fractional sodium reabsorption rates
    eta_pt_sodreab <- min(1, nominal_pt_na_reabsorption * at1_effect_on_pt * pn_pt_effect)
    eta_dct_sodreab <- min(1, nominal_dt_na_reabsorption * aldo_effect_on_dct * pn_dct_effect * hctz_effect_dt_na_reabs)
    eta_cd_sodreab <- min(1, nominal_cd_na_reabsorption * aldo_effect_on_cd * pn_cd_effect)

    # Proximal Tubule (Eqs. 7-9)
    na_reabs_per_unit_length <- -log(1 - eta_pt_sodreab) / len_pt
    na_pt_out <- sn_filtered_na_load * exp(-na_reabs_per_unit_length * len_pt)
    water_out_pt <- ((sngfr_nl_min / 1e9) / sn_filtered_na_load) * na_pt_out
    pt_na_reabs_fraction <- 1 - na_pt_out / sn_filtered_na_load
    na_concentration_out_pt <- na_pt_out / water_out_pt

    # Descending and Ascending Loop of Henle (Eqs. 10-16)
    water_in_desc_loh <- water_out_pt
    na_in_desc_loh <- na_pt_out
    na_conc_in_desc_loh <- na_concentration_out_pt
    na_out_desc_loh <- na_in_desc_loh

    delta_loh_na_flow <- loh_flow_dependence * (na_out_desc_loh - nom_na_in_ascloh)
    ascloh_reab_rate <- (nominal_loh_na_reabsorption * (nom_na_in_ascloh + delta_loh_na_flow)) / len_lh_des
    eff_ascloh_reab_rate <- ascloh_reab_rate * pn_loh_effect

    na_reab_cap_loh <- min(eff_ascloh_reab_rate * len_lh_des, na_in_desc_loh)
    na_conc_out_desc_loh <- na_conc_in_desc_loh * exp(na_reab_cap_loh / (water_in_desc_loh * na_conc_in_desc_loh))
    water_out_desc_loh <- water_in_desc_loh * na_conc_in_desc_loh / na_conc_out_desc_loh

    na_in_asc_loh <- na_out_desc_loh
    na_conc_in_asc_loh <- na_conc_out_desc_loh
    water_in_asc_loh <- water_out_desc_loh

    na_conc_out_asc_loh_raw <- na_conc_in_asc_loh -
      na_reab_cap_loh * (exp(na_reab_cap_loh / (water_in_desc_loh * na_conc_in_desc_loh)) / water_in_desc_loh)
    na_reabsorbed_asc_loh <- (na_conc_in_asc_loh - na_conc_out_asc_loh_raw) * water_in_asc_loh
    na_out_asc_loh <- max(0, na_in_asc_loh - na_reabsorbed_asc_loh)
    water_out_asc_loh <- water_in_asc_loh
    na_conc_out_asc_loh <- na_out_asc_loh / water_out_asc_loh
    loh_reabs_fraction <- 1 - na_out_asc_loh / na_in_asc_loh

    # Macula Densa and Tubuloglomerular Feedback (Eq. A7)
    sn_macula_densa_na_flow <- na_out_asc_loh
    md_na_concentration <- na_conc_out_asc_loh
    tgf0 <- 1 - emax_tubuloglomerular_feedback / 2
    tubulo_glomerular_feedback_signal <- tgf0 +
      emax_tubuloglomerular_feedback * expit((md_na_concentration - md_na_concentration_setpoint) / f_md_scale_tgf)

    # Distal Convoluted Tubule (Supplement 2 lines 282-298)
    water_in_dct <- water_out_asc_loh
    na_in_dct <- na_out_asc_loh
    water_out_dct <- water_in_dct
    r_dct <- -log(1 - eta_dct_sodreab) / len_dct
    na_out_dct <- na_in_dct * exp(-r_dct * len_dct)
    na_conc_out_dct <- na_out_dct / water_out_dct
    dct_na_reabs_fraction <- 1 - na_out_dct / na_in_dct

    # Connecting Tubule and Collecting Duct (Supplement 2 lines 299-318)
    water_in_cd <- water_out_dct
    na_in_cd <- na_out_dct
    na_conc_in_cd <- na_conc_out_dct
    r_cd <- -log(1 - eta_cd_sodreab) / len_cd
    na_out_cd <- na_in_cd * exp(-r_cd * len_cd)
    cd_na_reabs_fraction <- 1 - na_out_cd / na_in_cd

    adh_water_permeability <- min(1, max(0, nom_adh_water_permeability * normalized_vasopressin_concentration))
    max_water_reabs_cd <- water_in_cd -
      (na_conc_in_cd * water_in_cd - na_in_cd * (1 - exp(-r_cd * len_cd))) / na_conc_in_asc_loh
    water_out_cd <- max(0, water_in_cd - adh_water_permeability * max_water_reabs_cd)

    # Urine Excretion (Eqs. 13, 18)
    urine_flow_rate <- water_out_cd * baseline_nephrons
    daily_urine_flow <- urine_flow_rate * 1440
    na_excretion_via_urine <- na_out_cd * baseline_nephrons
    daily_na_excretion <- na_excretion_via_urine * 1440
    fena <- na_excretion_via_urine / filtered_na_load

    # =====================================================================
    # 6. Tubular Hydrostatic Pressure (Supplement 2 lines 334-381; Eqs A1-A4)
    # 133.32 converts mmHg to Pa (N/m^2); pi = 3.14 matches Supplement 2 l. 346
    # =====================================================================
    mmhg_to_pa <- 133.32
    pc_pt <- pc_pt_mmhg * mmhg_to_pa
    pc_lh_des <- pc_lh_des_mmhg * mmhg_to_pa
    pc_lh_asc <- pc_lh_asc_mmhg * mmhg_to_pa
    pc_dt <- pc_dt_mmhg * mmhg_to_pa
    pc_cd <- pc_cd_mmhg * mmhg_to_pa
    p_interstitial <- pressure_interstitial_mmhg * mmhg_to_pa

    exp_comp <- 4 * tubular_compliance + 1
    b1 <- exp_comp * 128 * tubular_fluid_viscosity / 3.14

    mean_cd_water_flow <- (water_in_cd - water_out_cd) / 2
    b2_cd <- (pc_cd^(4 * tubular_compliance)) / (dc_cd^4)
    p_in_cd <- (b1 * b2_cd * (mean_cd_water_flow / 1e3) * len_cd)^(1 / exp_comp)

    b2_dt <- (pc_dt^(4 * tubular_compliance)) / (dc_dt^4)
    p_in_dt <- (p_in_cd^exp_comp + b1 * b2_dt * (water_in_dct / 1e3) * len_dct)^(1 / exp_comp)

    b2_lh_asc <- (pc_lh_asc^(4 * tubular_compliance)) / (dc_lh^4)
    p_in_lh_asc <- (p_in_dt^exp_comp + b1 * b2_lh_asc * (water_in_asc_loh / 1e3) * len_lh_asc)^(1 / exp_comp)

    a_lh_des <- eff_ascloh_reab_rate / (water_in_desc_loh * na_conc_in_desc_loh)
    b2_lh_des <- (pc_lh_des^(4 * tubular_compliance)) * (water_in_desc_loh / 1e3) / ((dc_lh^4) * a_lh_des)
    p_in_lh_des <- (p_in_lh_asc^exp_comp + b1 * b2_lh_des * (1 - exp(-a_lh_des * len_lh_des)))^(1 / exp_comp)

    flow_integral_pt <- (sn_filtered_na_load / na_reabs_per_unit_length) * (1 - exp(-na_reabs_per_unit_length * len_pt))
    b2_pt <- (pc_pt^(4 * tubular_compliance)) / (dc_pt_nom^4)
    b3_pt <- (sngfr_nl_min / 1e12) / sn_filtered_na_load
    p_in_pt <- (p_in_lh_des^exp_comp + b1 * b2_pt * b3_pt * flow_integral_pt)^(1 / exp_comp)
    p_in_pt_mmhg <- (p_in_pt + p_interstitial) / mmhg_to_pa

    # =====================================================================
    # 7. Renin-Angiotensin-Aldosterone System (Supp. 2 383-426; Eqs A10-A19)
    # =====================================================================
    at1_aldo_int <- 1 - at1_aldo_slope * nominal_equilibrium_at1_ang2_bound
    ang2_effect_on_aldo <- at1_aldo_int + at1_aldo_slope * at1_ang2_bound
    normalized_aldosterone_level <- ang2_effect_on_aldo

    md_effect_on_renin_secretion <- exp(
      -md_renin_tau * (sn_md_na_flow_delayed * baseline_nephrons - nom_loh_na_outflow)
    )
    at1_ang2_bound_effect_on_pra <- 10^(at1_prc_slope * log10(at1_ang2_bound / nominal_equilibrium_at1_ang2_bound))
    aldo_renin_intercept <- 1 - aldo_renin_slope
    aldo_effect_on_renin_secretion <- aldo_renin_slope * normalized_aldosterone_level + aldo_renin_intercept

    plasma_renin_activity <- conc_to_pra_conv * prc * dri_effect_pra
    renin_degradation_rate <- log(2) / renin_half_life
    renin_secretion_rate <- renin_degradation_rate * nominal_equilibrium_prc *
      at1_ang2_bound_effect_on_pra * md_effect_on_renin_secretion *
      hctz_effect_renin_secretion * aldo_effect_on_renin_secretion

    ang1_degradation_rate <- log(2) / ang1_half_life
    ang2_degradation_rate <- log(2) / ang2_half_life
    at1_ang2_bound_degradation_rate <- log(2) / at1_ang2_bound_half_life
    at2_ang2_bound_degradation_rate <- log(2) / at2_ang2_bound_half_life

    ace_activity <- nominal_ace_activity * (1 - pct_target_inhibition_acei)
    chymase_activity <- nominal_chymase_activity
    at1_receptor_binding_rate <- nominal_at1_receptor_binding_rate * (1 - pct_target_inhibition_arb)
    at2_receptor_binding_rate <- nominal_at2_receptor_binding_rate

    # =====================================================================
    # 8. ODE System (Supplement 2 lines 428-471; exact order preserved)
    # =====================================================================
    # RAAS pathway (rates in 1/h applied on the model's min time axis,
    # reproducing Supplement 2 verbatim; exact equilibrium is invariant)
    d/dt(ang1) <- plasma_renin_activity - ang1 * (chymase_activity + ace_activity) - ang1 * ang1_degradation_rate
    d/dt(ang2) <- ang1 * (chymase_activity + ace_activity) - ang2 * ang2_degradation_rate -
      ang2 * at1_receptor_binding_rate - ang2 * at2_receptor_binding_rate
    d/dt(at1_ang2_bound) <- ang2 * at1_receptor_binding_rate - at1_ang2_bound_degradation_rate * at1_ang2_bound
    d/dt(at2_ang2_bound) <- ang2 * at2_receptor_binding_rate - at2_ang2_bound_degradation_rate * at2_ang2_bound
    d/dt(prc) <- renin_secretion_rate - prc * renin_degradation_rate

    # Systemic water and sodium mass balance (Eqs. 19-22)
    d/dt(blood_volume) <- water_intake - urine_flow_rate + q_water * (na_concentration - ecf_na_concentration)
    d/dt(ecf_volume) <- q_water * (ecf_na_concentration - na_concentration)
    d/dt(sodium_blood) <- na_intake_rate - na_excretion_via_urine + q_sodium_blood_ecf * (ecf_na_concentration - na_concentration)
    d/dt(sodium_ecf) <- q_sodium_blood_ecf * (na_concentration - ecf_na_concentration)

    # First-order delay states breaking algebraic loops (Supplement 2 447-451)
    d/dt(tgf_effect) <- c_tgf * (tubulo_glomerular_feedback_signal - tgf_effect)
    d/dt(aldo_delayed) <- c_aldo_secretion * (normalized_aldosterone_level - aldo_delayed)
    d/dt(preaff_autoreg_signal) <- 500 * (preafferent_pressure_autoreg_function - preaff_autoreg_signal)
    d/dt(gp_autoreg_signal) <- 500 * (glomerular_pressure_autoreg_function - gp_autoreg_signal)
    d/dt(co_delayed) <- c_cardiac_output_delayed * (cardiac_output - co_delayed)

    # PI controller integral error states (Eqs. 31, 34)
    d/dt(co_error) <- c_co_error * (cardiac_output - co_nom)
    d/dt(na_conc_error) <- c_na_error * (na_concentration - ref_na_concentration)

    # Vasopressin delay, TGF resetting, tubular/oncotic pressure and MD flow delays
    d/dt(vp_delayed) <- c_vasopressin_delay * (normalized_vasopressin_concentration - vp_delayed)
    d/dt(f0_tgf) <- c_tgf_reset * (sn_macula_densa_na_flow * baseline_nephrons - f0_tgf)
    d/dt(p_bowmans) <- c_p_bowmans * (p_in_pt_mmhg - p_bowmans)
    d/dt(oncotic_pressure_diff) <- c_p_oncotic * (oncotic_pressure_avg - oncotic_pressure_diff)
    d/dt(sn_md_na_flow_delayed) <- c_md_flow * (sn_macula_densa_na_flow - sn_md_na_flow_delayed)

    # Serum creatinine pool
    d/dt(serum_creatinine) <- creatinine_synthesis_rate - creatinine_clearance_rate

    # =====================================================================
    # 9. Initial Conditions: Converged Baseline Physiological Steady State
    # Obtained by running Supplement 4 (steady-state run-in) to equilibrium
    # at the default parameters above (max drift < 1e-11 over 30 days).
    # =====================================================================
    ang1(0) <- 7.52615203317
    ang2(0) <- 4.77083047419
    at1_ang2_bound(0) <- 16.6565053878
    at2_ang2_bound(0) <- 5.50628277283
    prc(0) <- 16.4503162827
    blood_volume(0) <- 4.97948969593
    ecf_volume(0) <- 15
    sodium_blood(0) <- 697.12855743
    sodium_ecf(0) <- 2100
    tgf_effect(0) <- 1.00167920369
    aldo_delayed(0) <- 1.00132526939
    preaff_autoreg_signal(0) <- 1.00323063406
    gp_autoreg_signal(0) <- 1
    co_delayed(0) <- 5
    co_error(0) <- 4.78426912657e-5
    na_conc_error(0) <- -2006.98194087
    vp_delayed(0) <- 0.919720722365
    f0_tgf(0) <- 0.798373333333
    p_bowmans(0) <- 19.1609303045
    oncotic_pressure_diff(0) <- 27.953858991
    sn_md_na_flow_delayed(0) <- 3.97926489704e-7
    serum_creatinine(0) <- 4.61544505116

    # =====================================================================
    # 10. Key Clinical / Physiological Outputs (Table 4)
    # Deterministic QSP model: no residual error term.
    # =====================================================================
    map <- mean_arterial_pressure_map                 # mmHg
    co <- cardiac_output                              # L/min
    tpr <- peripheral_resistance_total                # mmHg*min/L
    svr <- systemic_arterial_resistance               # mmHg*min/L
    rvr <- renal_vascular_resistance                  # mmHg*min/L
    rbf <- renal_blood_flow_l_min * 1000              # mL/min
    gfr <- gfr_ml_min                                 # mL/min
    sngfr <- sngfr_nl_min                             # nL/min
    p_glom <- glomerular_pressure                     # mmHg
    p_postglom <- postglomerular_pressure             # mmHg
    na_conc <- na_concentration                       # mEq/L
    md_na_conc <- md_na_concentration                 # mEq/L
    fpr <- pt_na_reabs_fraction * 100                 # %
    fena_pct <- fena * 100                            # %
    aldosterone <- aldosterone_concentration          # pg/mL
    pra <- plasma_renin_activity                      # fmol/(mL*h)
    scr <- serum_creatinine_concentration             # mg/dL
  })
}
