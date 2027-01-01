Yu_2024_endothelin1_qsp <- function() {
  description <- paste(
    "QSP. Integrated cardiorenal and endothelin-1 (ET-1) systems model of",
    "Yu 2024 in healthy men: the Hallow cardiorenal model (renal",
    "vasculature and glomerular filtration, tubular Na+/water/glucose",
    "handling, body-fluid and Na+ balance, venous return and cardiac",
    "output, RAAS, renal sympathetic activity, ANP, vasopressin) coupled to",
    "a two-compartment (plasma and tissue) ET-1 kinetics submodel with",
    "Big ET-1 conversion by ECE, quasi-equilibrium binding of ET-1 to ETA",
    "and ETB receptors with competitive antagonists, and clearance by",
    "receptor internalisation. ET-1 bound to ETA constricts the",
    "preafferent, afferent and efferent arterioles and the systemic",
    "arteries and raises proximal tubule Na+ reabsorption; ET-1 bound to",
    "ETB constricts the systemic arteries and dilates the efferent",
    "arteriole (seven linear effects, Table 1 refined calibration). 81 ODE",
    "states, time in minutes; deterministic, no IIV and no residual error.",
    "ET-1 infusions are doses (pmol) into ET1_total_cent_amt; ETA/ETB",
    "antagonists enter as the inhibitor concentration parameters",
    "ETA_inhibition / ETB_inhibition with affinities Kia / Kib. The model",
    "must be run to equilibrium (about 200000 min) before any experiment.",
    sep = " "
  )
  reference <- paste(
    "Yu H, Greasley P, Lambers-Heerspink H, Boulton DW, Hamren B, Hallow KM.",
    "Quantifying the integrated physiological",
    "effects of endothelin-1 on cardiovascular and renal function in healthy",
    "subjects: a mathematical modeling analysis. Front Pharmacol.",
    "2024;15:1332394. doi:10.3389/fphar.2024.1332394.",
    "Model code: Hallow KM, Cardiorenal + Endothelin-1 Model (RxODE),",
    "bitbucket.org/cardiorenalmodel/endothelin-clinical-trial-sim (GPL-3),",
    "archived by Software Heritage",
    "(swh:1:rev:618c328953a8e5eee1a248e3ca9cd345e0a7542e).",
    sep = " "
  )
  vignette <- "Yu_2024_endothelin1_qsp"
  units <- list(
    time = "min",
    dosing = "pmol (ET-1 into ET1_total_cent_amt)",
    concentration = "pmol/L (ET-1, Big ET-1, ET-1-receptor complexes)",
    pressure = "mmHg",
    flow = "L/min (renal blood flow, cardiac output); mL/min (GFR_ml_min)"
  )
  # ET-1 is the dose used by the extracted experiments; the model carries the
  # other dose inputs of the authors' full protocol set: radiolabeled ET-1
  # (Parker 1999 bolus), oral sodium / water loads, and the direct renin
  # inhibitor (aliskiren) depot. They start at 0 and are inert unless dosed.
  dosing <- c(
    "ET1_cent_amt_total",
    "ET1_cent_labeled_amt_total",
    "ET1_peri_labeled_amt_total",
    "Na_oral_depot",
    "water_oral_depot",
    "DRI_depot"
  )

  # The ODE system, the parameter vector and the initial conditions are the
  # authors' deposited RxODE code (modelfile.R, calcNomParams.R, getInits.R),
  # translated mechanically: `=` becomes `<-`, commented-out code and statement
  # semicolons are dropped, and every state is initialised by name. The
  # authors pass the model one flat parameter vector computed once by
  # calcNomParams(); their protocols then edit entries of that vector without
  # recomputing the set points derived from them. Every value the ODEs read is
  # therefore a fixed() entry in ini(), the derived ones at the value
  # calcNomParams() computes, with the formula in the trailing comment. The
  # seven ET-1 effect slopes are the Table 1 refined-calibration values.

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 3L,
    sex_female_pct = 0,
    disease_state = "healthy volunteers",
    notes = paste(
      "The ET-1 effect slopes were fitted to published mean responses (not to",
      "individual data) of three ET-1 infusion studies in healthy men:",
      "Kaasjager 1997 (n = 6, 200 mmol/day Na+ diet, water loaded, ET-1",
      "0.2-0.4-0.8 pmol/kg/min for 60 min each), Bohm 2003 (n = 6, ET-1 4",
      "pmol/kg/min for 20 min after saline, BQ123 or BQ788) and Vuurmans",
      "2004 (n = 9, ET-1 1 pmol/kg/min for 20 min after placebo or three",
      "VML588 doses; first used for validation, then added to the refined",
      "calibration). The cardiorenal model is a normotensive 70 kg adult",
      "(MAP set point 85 mmHg, RBF 1 L/min, GFR about 100 mL/min, plasma ET-1",
      "3.2 pmol/L). All studies were in men; the paper notes the model",
      "represents the male response.",
      sep = " "
    )
  )

  compartmentData <- list(
    DRI_depot = list(
      analyte = "aliskiren (direct renin inhibitor)",
      units = "mg",
      specimen = "administration site",
      verified = FALSE
    ),
    DRI_central = list(
      analyte = "aliskiren (direct renin inhibitor)",
      units = "mg",
      specimen = "plasma",
      verified = FALSE
    ),
    DRI_periph = list(
      analyte = "aliskiren (direct renin inhibitor)",
      units = "mg",
      specimen = "plasma",
      verified = FALSE
    ),
    DRI_eff = list(
      analyte = "aliskiren effect-site signal",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    AngI = list(analyte = "angiotensin I", units = "fmol/mL", specimen = "plasma", verified = FALSE),
    AngII = list(analyte = "angiotensin II", units = "fmol/mL", specimen = "plasma", verified = FALSE),
    AT1_AngII_bound = list(
      analyte = "AT1-receptor-bound angiotensin II",
      units = "fmol/mL",
      specimen = "plasma",
      verified = FALSE
    ),
    AT2_AngII_bound = list(
      analyte = "AT2-receptor-bound angiotensin II",
      units = "fmol/mL",
      specimen = "plasma",
      verified = FALSE
    ),
    plasma_renin_concentration = list(analyte = "renin", units = "fmol/mL", specimen = "plasma", verified = FALSE),
    blood_volume_L = list(analyte = "blood volume", units = "L", specimen = "whole blood", verified = FALSE),
    interstitial_fluid_volume = list(
      analyte = "interstitial fluid volume",
      units = "L",
      specimen = "tissue",
      verified = FALSE
    ),
    intracellular_fluid_volume = list(
      analyte = "intracellular fluid volume",
      units = "L",
      specimen = "tissue",
      verified = FALSE
    ),
    sodium_amount = list(analyte = "sodium", units = "mmol", specimen = "plasma", verified = FALSE),
    IF_sodium_amount = list(analyte = "sodium", units = "mmol", specimen = "tissue", verified = FALSE),
    stored_sodium = list(
      analyte = "non-osmotically stored sodium",
      units = "mmol",
      specimen = "tissue",
      verified = FALSE
    ),
    tubulo_glomerular_feedback_effect = list(
      analyte = "tubuloglomerular feedback effect",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    normalized_aldosterone_level = list(
      analyte = "normalized aldosterone level",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    preafferent_pressure_autoreg_signal = list(
      analyte = "preafferent pressure autoregulation signal",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    glomerular_pressure_autoreg_signal = list(
      analyte = "glomerular pressure autoregulation signal",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    F_out_dt_delay = list(
      analyte = "distal tubule Na+ outflow (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    cardiac_output_delayed = list(
      analyte = "cardiac output (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    MAP_delayed = list(
      analyte = "mean arterial pressure (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    MAP_setpoint = list(
      analyte = "mean arterial pressure set point",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    RAP_setpoint = list(
      analyte = "right atrial pressure set point",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    CO_error = list(
      analyte = "cardiac output integral-controller error",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    Na_concentration_error = list(
      analyte = "plasma Na+ integral-controller error",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    normalized_vasopressin_concentration_delayed = list(
      analyte = "normalized vasopressin concentration (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    F0_TGF = list(
      analyte = "macula densa Na+ flow set point",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    P_bowmans = list(
      analyte = "Bowman's capsule hydrostatic pressure",
      units = "mmHg",
      specimen = "not applicable",
      verified = FALSE
    ),
    oncotic_pressure_difference = list(
      analyte = "glomerular oncotic pressure difference",
      units = "mmHg",
      specimen = "not applicable",
      verified = FALSE
    ),
    renal_blood_flow_L_min_delayed = list(
      analyte = "renal blood flow (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    renal_interstitial_hydrostatic_pressure = list(
      analyte = "renal interstitial hydrostatic pressure",
      units = "mmHg",
      specimen = "tissue",
      verified = FALSE
    ),
    SN_macula_densa_Na_flow_delayed = list(
      analyte = "single-nephron macula densa Na+ flow (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    rsna_delayed = list(
      analyte = "renal sympathetic nerve activity (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    rsna_delayed2 = list(
      analyte = "renal sympathetic nerve activity (delayed, HR branch)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    disease_effects_increasing_Kf = list(
      analyte = "disease effect increasing ultrafiltration coefficient",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    disease_effects_decreasing_CD_PN = list(
      analyte = "disease effect decreasing CD pressure natriuresis",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    tubular_length_increase = list(
      analyte = "proximal tubule length increase",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    tubular_diameter_increase = list(
      analyte = "proximal tubule diameter increase",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    water_out_s1_delayed = list(
      analyte = "proximal tubule S1 water outflow (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    water_out_s2_delayed = list(
      analyte = "proximal tubule S2 water outflow (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    water_out_s3_delayed = list(
      analyte = "proximal tubule S3 water outflow (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    reabsorbed_urea_cd_delayed = list(
      analyte = "collecting-duct urea reabsorption (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    UGE = list(analyte = "urinary glucose", units = "mmol", specimen = "urine", verified = FALSE),
    serum_creatinine = list(analyte = "creatinine", units = "mg", specimen = "serum", verified = FALSE),
    cumNaExcretion = list(analyte = "cumulative urinary sodium", units = "mmol", specimen = "urine", verified = FALSE),
    cumWaterExcretion = list(analyte = "cumulative urine volume", units = "L", specimen = "urine", verified = FALSE),
    cumCreatinineExcretion = list(
      analyte = "cumulative urinary creatinine",
      units = "mg",
      specimen = "urine",
      verified = FALSE
    ),
    RTg_compensation = list(
      analyte = "renal glucose threshold compensation",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    SGLT2_inhibition_delayed = list(
      analyte = "SGLT2 inhibition (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    SGLT2_glucose_reabsorption_delayed = list(
      analyte = "SGLT2 glucose reabsorption (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    SGLT2_inhibition_glucose_effect_delayed = list(
      analyte = "SGLT2-inhibition glucose effect (delayed)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    disease_effect_on_nephrons = list(
      analyte = "disease effect on functional nephron count",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    disease_effects_decreasing_Kf = list(
      analyte = "disease effect decreasing ultrafiltration coefficient",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    disease_effect_on_seiving = list(
      analyte = "disease effect on glomerular sieving",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    peritubular_oxygen = list(
      analyte = "peritubular capillary oxygen",
      units = "mL O2",
      specimen = "tissue",
      verified = FALSE
    ),
    disease_effect_losing_glomeruli = list(
      analyte = "disease effect losing glomeruli",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    RISF = list(analyte = "renal interstitial fluid volume", units = "L", specimen = "tissue", verified = FALSE),
    right_atrial_pressure_delayed = list(
      analyte = "right atrial pressure (delayed)",
      units = "mmHg",
      specimen = "not applicable",
      verified = FALSE
    ),
    ANP_delayed = list(
      analyte = "atrial natriuretic peptide (delayed)",
      units = "pmol/L",
      specimen = "plasma",
      verified = FALSE
    ),
    BigET_amt = list(analyte = "Big ET-1", units = "pmol", specimen = "tissue", verified = FALSE),
    ET1_peri_amt_total = list(
      analyte = "total (bound + unbound) ET-1",
      units = "pmol",
      specimen = "tissue",
      verified = FALSE
    ),
    ET1_cent_amt_total = list(
      analyte = "total (bound + unbound) ET-1",
      units = "pmol",
      specimen = "plasma",
      verified = FALSE
    ),
    ET1_cent_labeled_amt_total = list(
      analyte = "radiolabeled total ET-1",
      units = "pmol",
      specimen = "plasma",
      verified = FALSE
    ),
    ET1_peri_labeled_amt_total = list(
      analyte = "radiolabeled total ET-1",
      units = "pmol",
      specimen = "tissue",
      verified = FALSE
    ),
    I_peri = list(
      analyte = "endothelin-receptor antagonist",
      units = "concentration (Ki units)",
      specimen = "tissue",
      verified = FALSE
    ),
    Na_oral_depot = list(
      analyte = "oral sodium load",
      units = "mmol",
      specimen = "administration site",
      verified = FALSE
    ),
    water_oral_depot = list(
      analyte = "oral water load",
      units = "L",
      specimen = "administration site",
      verified = FALSE
    ),
    R_ET1_ETB_effect_on_aff = list(
      analyte = "ET1-ETB effect on afferent resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETB_effect_on_eff = list(
      analyte = "ET1-ETB effect on efferent resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_effect_on_aff = list(
      analyte = "ET1-ETA effect on afferent resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_effect_on_preaff = list(
      analyte = "ET1-ETA effect on preafferent resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_effect_on_eff = list(
      analyte = "ET1-ETA effect on efferent resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_cent_on_SVR = list(
      analyte = "ET1-ETA effect on systemic vascular resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETB_cent_on_SVR = list(
      analyte = "ET1-ETB effect on systemic vascular resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_cent_on_venous_capacity = list(
      analyte = "ET1-ETA effect on venous capacity (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_cent_on_venous_resistance = list(
      analyte = "ET1-ETA effect on venous resistance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_cent_on_venous_compliance = list(
      analyte = "ET1-ETA effect on venous compliance (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETB_effect_on_CD = list(
      analyte = "ET1-ETB effect on collecting-duct Na+ reabsorption (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETB_effect_on_CD_water = list(
      analyte = "ET1-ETB effect on collecting-duct water reabsorption (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    ),
    R_ET1_ETA_effect_on_PT = list(
      analyte = "ET1-ETA effect on proximal tubule Na+ reabsorption (fold change)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = FALSE
    )
  )

  paper_specific_compartments <- c(
    "DRI_depot",
    "DRI_central",
    "DRI_periph",
    "DRI_eff",
    "AngI",
    "AngII",
    "AT1_AngII_bound",
    "AT2_AngII_bound",
    "plasma_renin_concentration",
    "blood_volume_L",
    "interstitial_fluid_volume",
    "intracellular_fluid_volume",
    "sodium_amount",
    "IF_sodium_amount",
    "stored_sodium",
    "tubulo_glomerular_feedback_effect",
    "normalized_aldosterone_level",
    "preafferent_pressure_autoreg_signal",
    "glomerular_pressure_autoreg_signal",
    "F_out_dt_delay",
    "cardiac_output_delayed",
    "MAP_delayed",
    "MAP_setpoint",
    "RAP_setpoint",
    "CO_error",
    "Na_concentration_error",
    "normalized_vasopressin_concentration_delayed",
    "F0_TGF",
    "P_bowmans",
    "oncotic_pressure_difference",
    "renal_blood_flow_L_min_delayed",
    "renal_interstitial_hydrostatic_pressure",
    "SN_macula_densa_Na_flow_delayed",
    "rsna_delayed",
    "rsna_delayed2",
    "disease_effects_increasing_Kf",
    "disease_effects_decreasing_CD_PN",
    "tubular_length_increase",
    "tubular_diameter_increase",
    "water_out_s1_delayed",
    "water_out_s2_delayed",
    "water_out_s3_delayed",
    "reabsorbed_urea_cd_delayed",
    "UGE",
    "serum_creatinine",
    "cumNaExcretion",
    "cumWaterExcretion",
    "cumCreatinineExcretion",
    "RTg_compensation",
    "SGLT2_inhibition_delayed",
    "SGLT2_glucose_reabsorption_delayed",
    "SGLT2_inhibition_glucose_effect_delayed",
    "disease_effect_on_nephrons",
    "disease_effects_decreasing_Kf",
    "disease_effect_on_seiving",
    "peritubular_oxygen",
    "disease_effect_losing_glomeruli",
    "RISF",
    "right_atrial_pressure_delayed",
    "ANP_delayed",
    "BigET_amt",
    "ET1_peri_amt_total",
    "ET1_cent_amt_total",
    "ET1_cent_labeled_amt_total",
    "ET1_peri_labeled_amt_total",
    "I_peri",
    "Na_oral_depot",
    "water_oral_depot",
    "R_ET1_ETB_effect_on_aff",
    "R_ET1_ETB_effect_on_eff",
    "R_ET1_ETA_effect_on_aff",
    "R_ET1_ETA_effect_on_preaff",
    "R_ET1_ETA_effect_on_eff",
    "R_ET1_ETA_cent_on_SVR",
    "R_ET1_ETB_cent_on_SVR",
    "R_ET1_ETA_cent_on_venous_capacity",
    "R_ET1_ETA_cent_on_venous_resistance",
    "R_ET1_ETA_cent_on_venous_compliance",
    "R_ET1_ETB_effect_on_CD",
    "R_ET1_ETB_effect_on_CD_water",
    "R_ET1_ETA_effect_on_PT"
  )
  paper_specific_parameters <- c(
    "a_interstitium_high",
    "a_interstitium_low",
    "aff_signal_nonlin_scale",
    "aff_signal_nonlin_slope",
    "aldo_cd_scale",
    "aldo_cd_slope",
    "aldo_dct_scale",
    "aldo_dct_slope",
    "angi_half_life",
    "angii_half_life",
    "anhe3",
    "anp_aff_scale",
    "anp_cd_scale",
    "anp_eff_scale",
    "anp_effect_slope",
    "anp_preaff_scale",
    "anp_svr_scale",
    "at1_aff_scale",
    "at1_aldo_slope",
    "at1_angii_bound_half_life",
    "at1_eff_scale",
    "at1_effect_slope",
    "at1_prc_slope",
    "at1_prc_yint",
    "at1_preaff_scale",
    "at1_pt_scale",
    "at1_svr_slope",
    "at2_angii_bound_half_life",
    "basal_creatinine_secretion",
    "baseline_nephrons",
    "bb_effect_on_rsna",
    "biget0",
    "biget_prod_rate",
    "blood_volume_nom",
    "bv_scale_species",
    "c_albumin",
    "c_aldo_secretion",
    "c_anp",
    "c_cardiac_output_delayed",
    "c_co_error",
    "c_ib_peri",
    "c_map_delay",
    "c_md_flow",
    "c_na_error",
    "c_p_bowmans",
    "c_p_oncotic",
    "c_pt_water",
    "c_rap",
    "c_rbf",
    "c_rihp",
    "c_risf",
    "c_rsna",
    "c_rsna2",
    "c_ruge",
    "c_sglt2_delay",
    "c_sglt2i_glucose_delay",
    "c_tgf",
    "c_tgf_reset",
    "c_vasopressin_delay",
    "ccb_effect_on_afferent_resistance",
    "ccb_effect_on_efferent_resistance",
    "ccb_effect_on_preafferent_resistance",
    "cd_na_reabs_threshold",
    "cd_pn_loss_rate",
    "co_nom",
    "co_scale_species",
    "concentration_to_renin_activity_conversion_plasma",
    "creatinine_secretion_scale",
    "creatinine_synthesis_rate",
    "dc_cd",
    "dc_dt",
    "dc_lh",
    "dc_pt_nom",
    "dct_cd_na_oxygen_ratio",
    "diabetic_adaptation",
    "dl_ml",
    "dri_k21",
    "dri_ka",
    "dri_kdel",
    "dri_vc",
    "ece_conc",
    "eff_signal_nonlin_scale",
    "eff_signal_nonlin_slope",
    "equilibrium_serum_creatinine",
    "et1_eta_aff_scale1",
    "et1_eta_cd_scale",
    "et1_eta_cent0",
    "et1_eta_eff_scale1",
    "et1_eta_peri0",
    "et1_eta_preaff_scale1",
    "et1_eta_pt_scale1",
    "et1_eta_svr_scale1",
    "et1_eta_venous_capacity_scale",
    "et1_eta_venous_resistance_scale",
    "et1_etb_aff_scale",
    "et1_etb_cd_scale",
    "et1_etb_cd_water_scale",
    "et1_etb_cent0",
    "et1_etb_eff_scale",
    "et1_etb_peri0",
    "et1_etb_svr_scale1",
    "et1_cent0_total",
    "et1_peri0_total",
    "switch_ramp_inhibition_et_a",
    "etb_halflife",
    "etb_inhib_slope",
    "etb_inhibition",
    "etb_internalization_fraction",
    "etb_internalization_fraction_cent",
    "etb_ramp",
    "etb_cent0_total",
    "etb_peri0_total",
    "excess_flow_pt_scale",
    "f_md_scale_tubulo_glomerular_feedback",
    "fix_ren_venous_pressure",
    "fsgs_on",
    "glomerular_pressure_increment",
    "glucose_concentration",
    "glucose_diuresis_effect_cd",
    "gp_autoreg_scale",
    "hctz_effect_on_dt_na_reabs",
    "hctz_effect_on_renin_secretion",
    "hemoglobin_amount",
    "ic_nom",
    "if_nom",
    "ifv_piecewise_pressure",
    "iga_on",
    "isf_pressure0",
    "isf_protein_amount",
    "k_et1_cp",
    "k_et1_pc",
    "k_interstitium_high",
    "k_interstitium_low",
    "k_na_ratio_effect_on_aldo",
    "coef_filtration_interstitial_intracellular",
    "ki_co",
    "ki_vp",
    "ki_inhibitor_et_a",
    "ki_inhibitor_et_b",
    "tubule_length_collecting_duct",
    "tubule_length_distal_convoluted",
    "dl_per_l",
    "l_lh_asc",
    "l_lh_des",
    "m3_per_l",
    "l_pt_s1_nom",
    "l_pt_s2_nom",
    "l_pt_s3_nom",
    "loh_flow_dependence",
    "loh_na_oxygen_ratio",
    "loop_diuretic_effect",
    "map_reset_rate",
    "map_rsna_scale",
    "map_rsna_slope",
    "max_cd_reabs_rate",
    "max_delta_loh_reabs",
    "max_s1_na_reabs",
    "max_s2_na_reabs",
    "max_s3_na_reabs",
    "max_stored_sodium",
    "maximal_glom_surface_area_increase",
    "maximal_rtg_increase",
    "md_na_concentration_setpoint",
    "md_renin_a",
    "md_renin_tau",
    "mr_antagonist_effect_on_aldo_mr",
    "myogenic_steepness",
    "na_controller_gain",
    "na_intake_rate",
    "nom_afferent_diameter",
    "nom_albumin_excretion_rate",
    "nom_anp",
    "nom_efferent_diameter",
    "nom_glomerular_pressure",
    "nom_glucose_reabs_per_unit_length_s1",
    "nom_glucose_reabs_per_unit_length_s2",
    "nom_glucose_reabs_per_unit_length_s3",
    "nom_gp_seiving_damage",
    "nom_hematocrit",
    "nom_kf",
    "nom_loh_na_outflow",
    "nom_mean_filling_pressure",
    "nom_na_in_ascloh",
    "nom_oncotic_pressure_difference",
    "nom_peritubular_cap_kf",
    "nom_peritubular_resistance",
    "nom_preafferent_arteriole_resistance",
    "nom_preafferent_pressure",
    "nom_renal_blood_flow_l_min",
    "nom_right_atrial_pressure",
    "nom_rsna",
    "nom_sglt2_glucose_reabsorption",
    "nom_sngfr",
    "nom_systemic_arterial_resistance",
    "nom_venous_capacity",
    "nom_water_in_cd",
    "nom_water_intake",
    "nominal_ace_activity",
    "nominal_aldosterone_concentration",
    "nominal_at1_receptor_binding_rate",
    "nominal_at2_receptor_binding_rate",
    "nominal_cd_na_reabsorption",
    "nominal_chymase_activity",
    "nominal_dt_na_reabsorption",
    "nominal_equilibrium_at1_angii_bound",
    "nominal_equilibrium_prc",
    "nominal_loh_na_reabsorption",
    "nominal_map_setpoint",
    "nominal_pt_na_reabsorption",
    "nominal_vasopressin_conc",
    "pao2",
    "pct_target_inhibition_aliskiren_150mg",
    "pct_target_inhibition_aliskiren_300mg",
    "pct_target_inhibition_aliskiren_600mg",
    "pct_target_inhibition_candesartan_arb",
    "pct_target_inhibition_candesartan_arb_4mg",
    "pct_target_inhibition_candesartan_arb_8mg",
    "pct_target_inhibition_enalapril_acei",
    "pct_target_inhibition_irbesartan_arb_150mg",
    "pct_target_inhibition_irbesartan_arb_300mg",
    "pct_target_inhibition_losartan_arb_100mg",
    "pct_target_inhibition_ramipril_acei",
    "pct_target_inhibition_valsatran_arb_160mg",
    "pct_target_inhibition_valsatran_arb_320mg",
    "peritubular_oxygen0",
    "permanent_seiving_damage",
    "plasma_albumin_concentration",
    "plasma_protein_amount",
    "plasma_urea",
    "preaff_autoreg_scale",
    "preaff_signal_nonlin_scale",
    "preaff_signal_nonlin_slope",
    "pressure_natriuresis_cd_scale",
    "pressure_natriuresis_cd_slope",
    "pressure_natriuresis_dct_scale",
    "pressure_natriuresis_dct_slope",
    "pressure_natriuresis_loh_scale",
    "pressure_natriuresis_loh_slope",
    "pressure_natriuresis_pt_scale",
    "pressure_natriuresis_pt_slope",
    "pt_capillary_volume",
    "pt_na_oxygen_ratio",
    "pt_na_reab_per_unit_sa_0",
    "pt_overload_threshold",
    "r_venous",
    "rap_anp_intercept",
    "rap_anp_slope",
    "rap_reset_rate",
    "rap_rsna_scale",
    "rap_rsna_slope",
    "rbf_autoreg_scale",
    "rbf_autoreg_scale_eff",
    "rbf_autoreg_steepness",
    "rbf_cd_scale",
    "rbf_cd_slope",
    "rbf_efferent_autoreg_start",
    "rbf_efferent_autoreg_steepness",
    "rbf_natriuresis_setpoint",
    "rbf_pt_scale",
    "rbf_pt_slope",
    "ref_na_concentration",
    "renin_half_life",
    "renin_hyperactivity",
    "right_atrial_pressure_vasopressin_slope",
    "rihp0",
    "risf_nom",
    "rsna_cd_scale",
    "rsna_cd_slope",
    "rsna_hr_scale",
    "rsna_hr_slope",
    "rsna_preaff_scale",
    "rsna_preaff_slope",
    "rsna_pt_scale",
    "rsna_pt_slope",
    "rsna_renin_slope",
    "rsna_svr_scale",
    "rsna_svr_slope",
    "s_tubulo_glomerular_feedback",
    "sao2",
    "seiving_inf",
    "sglt1_inhibition",
    "sglt2_inhibition",
    "sn_albumin_reabsorptive_capacity",
    "sna_stiffness_slope",
    "sna_venous_stiffness_scale",
    "sodium_protein_filtration_rate_kf",
    "t_age_fibrosis",
    "t_age_sclerosis",
    "t_albumin_fibrosis",
    "t_fsgs_nephronloss",
    "t_fsgs_sclerosis",
    "t_fsgs_seiving",
    "t_glomerular_pressure_increases_kf",
    "t_glucose_rtg",
    "t_iga_sclerosis",
    "t_iga_seiving",
    "t_pressure_glomerulosclerosis",
    "t_pt_overload_fibrosis",
    "tissue_autoreg_scale",
    "tubular_compliance",
    "urea_permeability_pt",
    "vascular_responsiveness_scale",
    "vasopressin_perm_scale",
    "venous_compliance",
    "venous_pressure_stiffness_scale",
    "venous_return_scale",
    "viscosity_length_constant",
    "receptor_cent_total",
    "receptor_peri_total",
    "e_ece_biget",
    "viscosity_tubular_fluid",
    "coef_glomeruli_loss_tubular_fibrosis",
    "coef_glomeruli_loss_glomerulosclerosis",
    "pressure_renal_venous_fixed",
    "sf_cardiac_output_venous_return"
  )

  ini({
    # Constants and unit conversions
    dl_ml <- fixed(0.01); label("dl ml (not stated)") # calcNomParams.R line 24: 0.01
    dl_per_l <- fixed(10); label("L dL (not stated)") # calcNomParams.R line 25: 10
    m3_per_l <- fixed(0.001); label("L m3 (not stated)") # calcNomParams.R line 27: 0.001
    viscosity_length_constant <- fixed(1.5e-09); label("viscosity length constant (not stated)") # calcNomParams.R line 35: 1.5e-09
    viscosity_tubular_fluid <- fixed(1.16667e-05); label("gamma (not stated)") # calcNomParams.R line 36: 1.16667e-05; 'viscosity of tubular fluid'
    bv_scale_species <- fixed(1); label("BV scale species (unitless)") # calcNomParams.R line 44: 1
    water_intake_species_scale <- fixed(1); label("water intake species scale (unitless)") # calcNomParams.R line 45: 1
    co_scale_species <- fixed(1); label("CO scale species (unitless)") # calcNomParams.R line 46: 1

    # Systemic parameters
    nominal_map_setpoint <- fixed(85); label("nominal map setpoint (mmHg)") # calcNomParams.R line 53: 85; 'mmHg'
    co_nom <- fixed(5); label("CO nom (L/min)") # calcNomParams.R line 54: 5; 'L/min'
    if_nom <- fixed(12); label("IF nom (L)") # calcNomParams.R line 55: 12; 'L'
    ic_nom <- fixed(25); label("IC nom (L)") # calcNomParams.R line 56: 25; 'L'
    blood_volume_nom <- fixed(5); label("blood volume nom (L)") # calcNomParams.R line 57: 5; 'L'
    na_intake_rate <- fixed(0.07); label("Na intake rate (mEq/min)") # calcNomParams.R line 58: 0.07; 'mEq/min  - 100mmol/day or 2300 mg/day'
    nom_water_intake <- fixed(2.1); label("nom water intake (L/day)") # calcNomParams.R line 59: 2.1; 'L/day'
    ref_na_concentration <- fixed(139); label("ref Na concentration (mEq/L)") # calcNomParams.R line 60: 139; 'mEq/L'
    plasma_albumin_concentration <- fixed(35); label("plasma albumin concentration (mg/mL)") # calcNomParams.R line 62: 35; 'mg/ml'
    glucose_concentration <- fixed(5.5); label("glucose concentration (mmol/L)") # calcNomParams.R line 63: 5.5; 'mmol/L'
    plasma_urea <- fixed(0); label("plasma urea (mmol/L)") # calcNomParams.R line 64: 0; 'mmol/L'
    equilibrium_serum_creatinine <- fixed(0.92); label("equilibrium serum creatinine (mg/dL)") # calcNomParams.R line 66: 0.92; 'mg/dl'
    creatinine_secretion_scale <- fixed(0.75); label("creatinine secretion scale (unitless)") # calcNomParams.R line 67: 0.75
    pressure_renal_venous_fixed <- fixed(4); label("P venous (mmHg)") # calcNomParams.R line 69: 4; 'mmHg'
    r_venous <- fixed(3.4); label("R venous (mmHg)") # calcNomParams.R line 70: 3.4; 'mmHg'
    nom_right_atrial_pressure <- fixed(3); label("nom right atrial pressure (mmHg)") # calcNomParams.R line 71: 3; 'mmHg'
    nom_mean_filling_pressure <- fixed(7); label("nom mean filling pressure (mmHg)") # calcNomParams.R line 72: 7; 'mmHg'
    nom_venous_capacity <- fixed(5); label("nom venous capacity (not stated)") # calcNomParams.R line 73: derived, blood_volume_nom
    venous_compliance <- fixed(1.534); label("venous compliance (not stated)") # calcNomParams.R line 74: 1.534; 'Fit to Schmidlin and Molstrom RSE 25.1%'
    sf_cardiac_output_venous_return <- fixed(1); label("VR CO scale (unitless)") # calcNomParams.R line 75: 1; 'scale between venous return and cardiac output'
    venous_pressure_stiffness_scale <- fixed(0); label("venous pressure stiffness scale (unitless)") # calcNomParams.R line 76: 0; 'Fit to Schmidlin, unidentifiable so set to zero'
    plasma_protein_amount <- fixed(350); label("plasma protein amount (g)") # calcNomParams.R line 81: derived, plasma_protein_concentration_nom * blood_volume_nom * L_dL; 'g'
    isf_protein_amount <- fixed(412.8); label("ISF protein amount (not stated)") # calcNomParams.R line 83: derived, ISF_protein_concentration_nom * IF_nom * L_dL
    sodium_protein_filtration_rate_kf <- fixed(1000); label("Sodium protein filtration rate Kf (unitless)") # calcNomParams.R line 85: 1000
    coef_filtration_interstitial_intracellular <- fixed(-1); label("Kf IC (not stated)") # calcNomParams.R line 86: -1
    ifv_piecewise_pressure <- fixed(15); label("IFV piecewise pressure (not stated)") # calcNomParams.R line 90: 15; 'L  ISF volume at which ISF pressure starts to rise exponentially'
    isf_pressure0 <- fixed(-8.35); label("ISF pressure0 (mmHg)") # calcNomParams.R line 91: -8.35; 'mmHg    average pressure in ISF stable range'
    a_interstitium_low <- fixed(0.0654); label("A interstitium low (not stated)") # calcNomParams.R line 92: 0.0654
    k_interstitium_low <- fixed(1); label("k interstitium low (not stated)") # calcNomParams.R line 93: 1
    a_interstitium_high <- fixed(1); label("A interstitium high (not stated)") # calcNomParams.R line 95: 1
    k_interstitium_high <- fixed(0.19); label("k interstitium high (not stated)") # calcNomParams.R line 96: 0.19

    # Renal parameters
    nom_renal_blood_flow_l_min <- fixed(1); label("nom renal blood flow L min (L/min)") # calcNomParams.R line 101: 1; 'L/min'
    baseline_nephrons <- fixed(2000000); label("baseline nephrons (not stated)") # calcNomParams.R line 102: 2e+06
    nom_kf <- fixed(3.9); label("nom Kf (nL/min*mmHg)") # calcNomParams.R line 103: 3.9; 'nl/min*mmHg'
    nom_oncotic_pressure_difference <- fixed(27.9); label("nom oncotic pressure difference (mmHg)") # calcNomParams.R line 104: 27.9; 'mmHg'
    risf_nom <- fixed(0.034); label("RISF nom (L)") # calcNomParams.R line 111: 0.034; 'L; ml; normal renal interstitial fluid volume'
    rihp0 <- fixed(5); label("RIHP0 (not stated)") # calcNomParams.R line 113: 5
    c_risf <- fixed(0.0068); label("C RISF (L/mmHg)") # calcNomParams.R line 114: derived, RISF_nom/RIHP0; 'L/mmHg'
    nom_preafferent_arteriole_resistance <- fixed(14); label("nom preafferent arteriole resistance (not stated)") # calcNomParams.R line 118: 14; 'mmHg'
    nom_afferent_diameter <- fixed(1.65e-05); label("nom afferent diameter (not stated)") # calcNomParams.R line 119: 1.65e-05; 'mmHg'
    nom_efferent_diameter <- fixed(1.1e-05); label("nom efferent diameter (mmHg)") # calcNomParams.R line 120: 1.1e-05; 'mmHg'
    dc_pt_nom <- fixed(2.7e-05); label("Dc pt nom (m)") # calcNomParams.R line 123: 2.7e-05; 'm'
    dc_lh <- fixed(1.7e-05); label("Dc lh (m)") # calcNomParams.R line 124: 1.7e-05; 'm'
    dc_dt <- fixed(1.7e-05); label("Dc dt (m)") # calcNomParams.R line 125: 1.7e-05; 'm'
    dc_cd <- fixed(1.7e-05); label("Dc cd (not stated)") # calcNomParams.R line 126: 1.7e-05
    l_pt_s1_nom <- fixed(0.005); label("L pt s1 nom (not stated)") # calcNomParams.R line 128: 0.005
    l_pt_s2_nom <- fixed(0.005); label("L pt s2 nom (m)") # calcNomParams.R line 129: 0.005; 'm'
    l_pt_s3_nom <- fixed(0.004); label("L pt s3 nom (m)") # calcNomParams.R line 130: 0.004; 'm'
    l_lh_des <- fixed(0.01); label("L lh des (not stated)") # calcNomParams.R line 131: 0.01; 'm'
    l_lh_asc <- fixed(0.01); label("L lh asc (not stated)") # calcNomParams.R line 132: 0.01; 'm'
    tubule_length_distal_convoluted <- fixed(0.005); label("L dct (m)") # calcNomParams.R line 133: 0.005; 'm'
    tubule_length_collecting_duct <- fixed(0.01); label("L cd (not stated)") # calcNomParams.R line 134: derived, L_lh_des
    tubular_compliance <- fixed(0.2); label("tubular compliance (not stated)") # calcNomParams.R line 136: 0.2
    pc_pt_s1_mmhg <- fixed(20); label("Pc pt s1 mmHg (not stated)") # calcNomParams.R line 137: 20; 'mmHg'
    pc_pt_s2_mmhg <- fixed(15); label("Pc pt s2 mmHg (not stated)") # calcNomParams.R line 138: 15
    pc_pt_s3_mmhg <- fixed(11); label("Pc pt s3 mmHg (mmHg)") # calcNomParams.R line 139: 11; 'mmHg'
    pc_lh_des_mmhg <- fixed(8); label("Pc lh des mmHg (mmHg)") # calcNomParams.R line 140: 8; 'mmHg'
    pc_lh_asc_mmhg <- fixed(7); label("Pc lh asc mmHg (mmHg)") # calcNomParams.R line 141: 7; 'mmHg'
    pc_dt_mmhg <- fixed(6); label("Pc dt mmHg (mmHg)") # calcNomParams.R line 142: 6; 'mmHg'
    pc_cd_mmhg <- fixed(5); label("Pc cd mmHg (mmHg)") # calcNomParams.R line 143: 5; 'mmHg'
    nominal_pt_na_reabsorption <- fixed(0.7); label("nominal pt na reabsorption (not stated)") # calcNomParams.R line 144: 0.7; 'fraction'
    nominal_loh_na_reabsorption <- fixed(0.8); label("nominal loh na reabsorption (not stated)") # calcNomParams.R line 145: 0.8; 'fraction'
    nominal_dt_na_reabsorption <- fixed(0.5); label("nominal dt na reabsorption (fraction)") # calcNomParams.R line 146: 0.5; 'fraction'
    loh_flow_dependence <- fixed(0.75); label("LoH flow dependence (not stated)") # calcNomParams.R line 147: 0.75
    max_s2_na_reabs <- fixed(1); label("max s2 Na reabs (not stated)") # calcNomParams.R line 149: 1
    max_s3_na_reabs <- fixed(1); label("max s3 Na reabs (not stated)") # calcNomParams.R line 150: 1
    max_delta_loh_reabs <- fixed(7.5e-07); label("max deltaLoH reabs (not stated)") # calcNomParams.R line 151: 7.5e-07

    # Renal Glucose reabsorption
    nom_glucose_reabs_per_unit_length_s1 <- fixed(2.6e-05); label("nom glucose reabs per unit length s1 (not stated)") # calcNomParams.R line 157: (5.2e-05)/2; '95% of filtered glucose 5.4e-5'
    nom_glucose_reabs_per_unit_length_s2 <- fixed(2.6e-05); label("nom glucose reabs per unit length s2 (not stated)") # calcNomParams.R line 158: (5.2e-05)/2
    nom_glucose_reabs_per_unit_length_s3 <- fixed(2.8e-05); label("nom glucose reabs per unit length s3 (not stated)") # calcNomParams.R line 159: 2.8e-05
    diabetic_adaptation <- fixed(1); label("diabetic adaptation (not stated)") # calcNomParams.R line 160: 1
    maximal_rtg_increase <- fixed(0.5); label("maximal RTg increase (not stated)") # calcNomParams.R line 161: 0.5
    t_glucose_rtg <- fixed(5623413.25190349); label("T glucose RTg (not stated)") # calcNomParams.R line 162: 10^6.75; 'Fit to Dapa, exponent RSE = 1.86%'
    glucose_diuresis_effect_cd <- fixed(0.00706); label("glucose diuresis effect cd (not stated)") # calcNomParams.R line 164: 0.00706; 'Fit to Dapa, RSE = 1.53%'

    # Renal urea reabsorption
    urea_permeability_pt <- fixed(0.5); label("urea permeability PT (not stated)") # calcNomParams.R line 167: 0.5

    # Renal and systemic oxygen
    nom_hematocrit <- fixed(0.4); label("nom hematocrit (fraction)") # calcNomParams.R line 172: 0.4; 'fraction'
    sao2 <- fixed(0.95); label("SaO2 (not stated)") # calcNomParams.R line 173: 0.95; '% of hemoglobin saturated with oxygen'
    pao2 <- fixed(90); label("PaO2 (not stated)") # calcNomParams.R line 174: 90; 'Units: mmHg	Arterial oxygen partial pressure'
    pt_na_oxygen_ratio <- fixed(1); label("PT Na oxygen ratio (mL/mol)") # calcNomParams.R line 177: 1; 'ml/mol'
    loh_na_oxygen_ratio <- fixed(0.5); label("LoH Na oxygen ratio (unitless)") # calcNomParams.R line 178: 1/2
    dct_cd_na_oxygen_ratio <- fixed(0.1); label("DCT CD Na oxygen ratio (unitless)") # calcNomParams.R line 179: 1/10
    hemoglobin_amount <- fixed(750); label("hemoglobin amount (not stated)") # calcNomParams.R line 180: derived, nom_hemoglobin_concentration * blood_volume_nom * L_dL
    pt_capillary_volume <- fixed(0.002); label("PT capillary volume (not stated)") # calcNomParams.R line 183: 0.002; 'scaled by 40 from rat value in Lee 2017'
    peritubular_oxygen0 <- fixed(0.039318); label("peritubular oxygen0 (not stated)") # calcNomParams.R line 184: derived, PT_capillary_volume * arterial_oxygen_concentration_ml0

    # Renal albumin seiving
    permanent_seiving_damage <- fixed(0); label("permanent seiving damage (not stated)") # calcNomParams.R line 192: 0

    # RAAS Pathway parameters
    pct_target_inhibition_aliskiren_150mg <- fixed(0); label("pct target inhibition Aliskiren 150mg (unitless)") # calcNomParams.R line 220: 0
    pct_target_inhibition_aliskiren_300mg <- fixed(0); label("pct target inhibition Aliskiren 300mg (unitless)") # calcNomParams.R line 221: 0
    pct_target_inhibition_aliskiren_600mg <- fixed(0); label("pct target inhibition Aliskiren 600mg (unitless)") # calcNomParams.R line 222: 0
    pct_target_inhibition_valsatran_arb_320mg <- fixed(0); label("pct target inhibition Valsatran ARB 320mg (unitless)") # calcNomParams.R line 224: 0; '92% for 160 mg dose; 94.7% for 320 mg Dose'
    pct_target_inhibition_valsatran_arb_160mg <- fixed(0); label("pct target inhibition Valsatran ARB 160mg (unitless)") # calcNomParams.R line 225: 0
    pct_target_inhibition_losartan_arb_100mg <- fixed(0); label("pct target inhibition Losartan ARB 100mg (unitless)") # calcNomParams.R line 226: 0; '93.7% for 100 mg dose'
    pct_target_inhibition_irbesartan_arb_150mg <- fixed(0); label("pct target inhibition Irbesartan ARB 150mg (unitless)") # calcNomParams.R line 227: 0; '89% for 150 mg dose'
    pct_target_inhibition_irbesartan_arb_300mg <- fixed(0); label("pct target inhibition Irbesartan ARB 300mg (unitless)") # calcNomParams.R line 228: 0
    pct_target_inhibition_candesartan_arb <- fixed(0); label("pct target inhibition Candesartan ARB (unitless)") # calcNomParams.R line 229: 0; '88% for 2 mg dose'
    pct_target_inhibition_candesartan_arb_4mg <- fixed(0); label("pct target inhibition Candesartan ARB 4mg (unitless)") # calcNomParams.R line 230: 0
    pct_target_inhibition_candesartan_arb_8mg <- fixed(0); label("pct target inhibition Candesartan ARB 8mg (unitless)") # calcNomParams.R line 231: 0
    pct_target_inhibition_enalapril_acei <- fixed(0); label("pct target inhibition Enalapril ACEi (unitless)") # calcNomParams.R line 233: 0; '97.2% for 20 mg dose'
    pct_target_inhibition_ramipril_acei <- fixed(0); label("pct target inhibition Ramipril ACEi (unitless)") # calcNomParams.R line 234: 0; '94% for 10 mg dose'
    dri_kdel <- fixed(0.00313112666666667); label("DRI KDEL (not stated)") # calcNomParams.R line 237: 0.1878676/60
    dri_ka <- fixed(0.00661086666666667); label("DRI KA (not stated)") # calcNomParams.R line 241: 0.396652/60
    dri_vc <- fixed(9136.96); label("DRI Vc (not stated)") # calcNomParams.R line 242: 9136.96
    dri_k21 <- fixed(0.0020095); label("DRI K21 (not stated)") # calcNomParams.R line 243: 0.12057/60
    vmax_elimination_aliskiren <- fixed(28162); label("Vm1 (not stated)") # calcNomParams.R line 245: 28162
    km_elimination_aliskiren <- fixed(1.01686); label("Km1 (not stated)") # calcNomParams.R line 246: 1.01686
    vmax_distribution_aliskiren <- fixed(466200); label("Vm2 (not stated)") # calcNomParams.R line 247: 466200
    km_distribution_aliskiren <- fixed(30); label("Km2 (not stated)") # calcNomParams.R line 248: 30
    nom_preafferent_pressure <- fixed(71); label("nom preafferent pressure (not stated)") # calcNomParams.R line 257: derived, nominal_map_setpoint - nom_renal_blood_flow_L_min * nom_preafferent_arteriole_resistance
    nom_glomerular_pressure <- fixed(60.8812821427397); label("nom glomerular pressure (not stated)") # calcNomParams.R line 260: derived, nom_preafferent_pressure - nom_renal_blood_flow_L_min * (L_m3 * viscosity_length_constant/(nom_afferent_diameter^4)/baseline_nephrons)
    nom_sngfr <- fixed(50.6270003566848); label("nom SNGFR (nL/min)") # calcNomParams.R line 276: derived, nom_GFR * 1e+09/1000/baseline_nephrons; 'nL/min'
    nom_na_in_ascloh <- fixed(1.9704028538822e-06); label("nom Na in AscLoH (not stated)") # calcNomParams.R line 278: derived, nom_PT_Na_outflow/baseline_nephrons
    nom_loh_na_outflow <- fixed(0.788161141552869); label("nom LoH Na outflow (not stated)") # calcNomParams.R line 281: derived, nom_PT_Na_outflow * (1 - nominal_loh_na_reabsorption)
    nominal_cd_na_reabsorption <- fixed(0.822371349437292); label("nominal cd na reabsorption (not stated)") # calcNomParams.R line 283: derived, 1 - Na_intake_rate/nom_DT_Na_outflow
    nom_peritubular_resistance <- fixed(5.65527299035938); label("nom peritubular resistance (not stated)") # calcNomParams.R line 289: derived, nom_RVR - (nom_preafferent_arteriole_resistance + L_m3 * viscosity_length_constant * (1/nom_afferent_diameter^4 + 1/nom_efferent_diameter^4)/baseline_nephrons)
    pt_na_reab_per_unit_sa_0 <- fixed(4.15024360083698); label("PT Na reab perUnitSA 0 (not stated)") # calcNomParams.R line 292: derived, (nom_filtered_sodium_load/baseline_nephrons) * nominal_pt_na_reabsorption/(3.14 * Dc_pt_nom * (L_pt_s1_nom + L_pt_s2_nom + L_pt_s3_nom))
    nom_systemic_arterial_resistance <- fixed(12.2); label("nom systemic arterial resistance (not stated)") # calcNomParams.R line 304: derived, nom_TPR - R_venous
    venous_return_scale <- fixed(28.1428571428571); label("venous return scale (unitless)") # calcNomParams.R line 308: derived, (8 * R_venous + nom_systemic_arterial_resistance)/nom_resistance_to_venous_return
    nom_peritubular_cap_kf <- fixed(0.00462608871567258); label("nom peritubular cap Kf (not stated)") # calcNomParams.R line 315: derived, -tubular_reabsorption/((nom_postglomerular_pressure + nom_right_atrial_pressure)/2 - RIHP0 - (nom_oncotic_pressure_peritubular - interstitial_oncotic_pressure))
    basal_creatinine_secretion <- fixed(0.0931536806563); label("basal creatinine secretion (not stated)") # calcNomParams.R line 319: derived, 0.1 * basal_creatinine_filtration_rate; 'assume 20% additional creatinine secreted normally'
    creatinine_synthesis_rate <- fixed(1.0246904872193); label("creatinine synthesis rate (not stated)") # calcNomParams.R line 321: derived, basal_creatinine_filtration_rate + basal_creatinine_secretion

    # Uric Acid reabsorption
    nom_sglt2_glucose_reabsorption <- fixed(2.7844850196177e-07); label("nom SGLT2 glucose reabsorption (not stated)") # calcNomParams.R line 328: derived, glucose_concentration * nom_GFR/2e+06/1000

    # Known Parameters
    biget0 <- fixed(0.933924819052066); label("BigET0 (not stated)") # calcNomParams.R line 342: derived, 4 * 1000/mw_BigET; 'pg/ml converted to pmol/l  https://doi.org/10.1016/j.lfs.2012.08.008; value: 0.9339248'
    e_ece_biget <- fixed(0.000264); label("E ECE BigET (L/pmol/min)") # calcNomParams.R line 349: derived, Kcat_ET1/Km_ET1; 'L/pmol/min'
    kd_et1 <- fixed(400); label("Kd ET1 (pmol/L)") # calcNomParams.R line 364: 400; 'pmol/L'

    # Parameters to be estimated
    etb_internalization_fraction <- fixed(0.8); label("ETB internalization fraction (unitless)") # calcNomParams.R line 373: 0.8
    etb_internalization_fraction_cent <- fixed(0.8); label("ETB internalization fraction cent (unitless)") # calcNomParams.R line 374: 0.8
    v_cent <- fixed(82.036); label("V cent (L)") # calcNomParams.R line 376: 82.036; 'L'
    v_peri <- fixed(2.4019); label("V peri (L)") # calcNomParams.R line 377: 2.4019; 'L'
    v_big_et <- fixed(2.4019); label("V bigET (L)") # calcNomParams.R line 378: 2.4019; 'L  needed for BigET dosing in Hunter et al.'
    ece_conc <- fixed(49492.2); label("ECE conc (not stated)") # calcNomParams.R line 383: 49492.2
    k_et1_pc <- fixed(0.9786695); label("K ET1 pc (not stated)") # calcNomParams.R line 386: 97.86695/100
    k_et1_cp <- fixed(1.640916); label("K ET1 cp (not stated)") # calcNomParams.R line 387: 1.640916
    receptor_cent_total <- fixed(463.0951); label("Rtot cent (not stated)") # calcNomParams.R line 393: 46.30951 * 10
    kint <- fixed(0.01039164); label("Kint (not stated)") # calcNomParams.R line 396: 0.01039164; '/min internalization rate'

    # Calculated Parameters
    biget_prod_rate <- fixed(29.3094403058791); label("BigET prod rate (not stated)") # calcNomParams.R line 406: derived, ECE_activity * V_bigET; 'pmol/min , from steady state condition:'
    receptor_peri_total <- fixed(3321.38267750292); label("Rtot peri (not stated)") # calcNomParams.R line 417: derived, Qint_peri/(Kint * V_peri)
    etb_peri0_total <- fixed(2657.10614200234); label("ETB total peri0 (not stated)") # calcNomParams.R line 421: derived, Rtot_peri * ETB_internalization_fraction; 'pmol/L total receptor concenntration'
    etb_cent0_total <- fixed(370.47608); label("ETB total cent0 (not stated)") # calcNomParams.R line 422: derived, Rtot_cent * ETB_internalization_fraction_cent
    rbase_receptor_et_a_peripheral <- fixed(664.276535500585); label("ETA total peri0 (not stated)") # calcNomParams.R line 424: derived, Rtot_peri * (1 - ETB_internalization_fraction); 'pmol/L total receptor concenntration'
    rbase_receptor_et_a_central <- fixed(92.61902); label("ETA total cent0 (not stated)") # calcNomParams.R line 425: derived, Rtot_cent * (1 - ETB_internalization_fraction_cent)
    et1_eta_cent0 <- fixed(0.735071587301587); label("ET1 ETA cent0 (not stated)") # calcNomParams.R line 428: derived, ETA_total_cent0 * ET1_cent0/(Kd_ET1 + ET1_cent0)
    et1_etb_cent0 <- fixed(2.94028634920635); label("ET1 ETB cent0 (pmol/L)") # calcNomParams.R line 429: derived, ETB_total_cent0 * ET1_cent0/(Kd_ET1 + ET1_cent0); 'pmol/L'
    et1_cent0_total <- fixed(6.87535793650794); label("ET1 total cent0 (not stated)") # calcNomParams.R line 431: derived, ET1_cent0 + ET1_ETA_cent0 + ET1_ETB_cent0; 'pmol/L(total = free + bound)'
    et1_eta_peri0 <- fixed(209.748198049559); label("ET1 ETA peri0 (not stated)") # calcNomParams.R line 434: derived, ETA_total_peri0 * ET1_peri0/(Kd_ET1 + ET1_peri0)
    et1_etb_peri0 <- fixed(838.992792198234); label("ET1 ETB peri0 (pmol/L)") # calcNomParams.R line 435: derived, ETB_total_peri0 * ET1_peri0/(Kd_ET1 + ET1_peri0); 'pmol/L'
    et1_peri0_total <- fixed(1233.32635557469); label("ET1 total peri0 (not stated)") # calcNomParams.R line 436: derived, ET1_peri0 + ET1_ETA_peri0 + ET1_ETB_peri0; '(total = free + bound)'
    imax_inhibitor_et_a <- fixed(0); label("ETA inhibition (not stated)") # calcNomParams.R line 441: 0
    etb_inhibition <- fixed(0); label("ETB inhibition (not stated)") # calcNomParams.R line 442: 0
    tdelay_ramp_inhibition_et_a <- fixed(30); label("ETA inhib slope (min)") # calcNomParams.R line 443: 30; 'min'
    etb_inhib_slope <- fixed(15); label("ETB inhib slope (min)") # calcNomParams.R line 444: 15; 'min'
    switch_ramp_inhibition_et_a <- fixed(0); label("ETA ramp (not stated)") # calcNomParams.R line 445: 0
    etb_ramp <- fixed(0); label("ETB ramp (not stated)") # calcNomParams.R line 446: 0
    thalf_inhibition_et_a <- fixed(60); label("ETA halflife (not stated)") # calcNomParams.R line 447: 60; '12 min'
    etb_halflife <- fixed(60); label("ETB halflife (not stated)") # calcNomParams.R line 448: 60; '60 min'
    c_ib_peri <- fixed(0.02); label("C Ib peri (not stated)") # calcNomParams.R line 449: 0.02; 'delay constant'
    ki_inhibitor_et_a <- fixed(0.73); label("Kia (not stated)") # calcNomParams.R line 466: 0.73; 'https://pubmed.ncbi.nlm.nih.gov/7768260/, https://bpspubs.onlinelibrary.wiley.com/doi/pdfdirect/10.1111/j.1476-5381.1996.tb15212.x'
    ki_inhibitor_et_b <- fixed(24300); label("Kib (not stated)") # calcNomParams.R line 467: 24300; 'theta$Kia*4e4'

    # ET-1 effects
    et1_eta_venous_resistance_scale <- fixed(0); label("ET1 ETA venous resistance scale (unitless)") # calcNomParams.R line 476: 0
    et1_eta_venous_capacity_scale <- fixed(0); label("ET1 ETA venous capacity scale (unitless)") # calcNomParams.R line 477: 0
    et1_eta_svr_scale1 <- fixed(0.06); label("Linear slope of the ET1-ETA on systemic arterial resistance effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETA on systemic arterial resistance, refined calibration 0.060 (3.5%)'
    et1_eta_preaff_scale1 <- fixed(0.288); label("Linear slope of the ET1-ETA on preafferent arteriole resistance effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETA on preafferent arteriole resistance, refined calibration 0.288 (8.9%)'
    et1_eta_aff_scale1 <- fixed(1.66); label("Linear slope of the ET1-ETA on afferent arteriole resistance effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETA on afferent arteriole resistance, refined calibration 1.66 (3.5%)'
    et1_eta_eff_scale1 <- fixed(0.0635); label("Linear slope of the ET1-ETA on efferent arteriole resistance effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETA on efferent arteriole resistance, refined calibration 0.0635 (14%)'
    et1_eta_pt_scale1 <- fixed(0.0311); label("Linear slope of the ET1-ETA on proximal tubule Na+ reabsorption effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETA on proximal tubule Na+ reabsorption, refined calibration 0.0311 (5.1%); deposited code 0.03126'
    et1_eta_cd_scale <- fixed(0); label("ET1 ETA CD scale (unitless)") # calcNomParams.R line 485: 0
    et1_etb_svr_scale1 <- fixed(0.0135); label("Linear slope of the ET1-ETB on systemic arterial resistance effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETB on systemic arterial resistance, refined calibration 0.0135 (5.2%)'
    et1_etb_aff_scale <- fixed(0); label("ET1 ETB aff scale (unitless)") # calcNomParams.R line 488: 0
    et1_etb_eff_scale <- fixed(-0.0059); label("Linear slope of the ET1-ETB on efferent arteriole resistance effect (1/(pmol/L))") # Yu 2024 Table 1 'ET1-ETB on efferent arteriole resistance, refined calibration -0.0059 (22%); deposited code -0.00586'
    et1_etb_cd_scale <- fixed(0); label("ET1 ETB CD scale (unitless)") # calcNomParams.R line 492: 0
    et1_etb_cd_water_scale <- fixed(0); label("ET1 ETB CD water scale (unitless)") # calcNomParams.R line 495: 0

    # RAAS Pathway parameters
    at1_svr_slope <- fixed(0); label("AT1 svr slope (unitless)") # calcNomParams.R line 532: 0
    at1_effect_slope <- fixed(7); label("AT1 effect slope (unitless)") # calcNomParams.R line 533: 7
    at1_preaff_scale <- fixed(0.778); label("AT1 preaff scale (unitless)") # calcNomParams.R line 534: 0.778; 'Fit to Schmidlin and Molstrom RSE 39.9%'
    at1_aff_scale <- fixed(0.8126); label("AT1 aff scale (unitless)") # calcNomParams.R line 535: 0.8126; 'Fit to Schmidlin and Molstrom RSE 87.6%'
    at1_eff_scale <- fixed(0.7427); label("AT1 eff scale (unitless)") # calcNomParams.R line 536: 0.7427; 'Fit to Schmidlin and Molstrom RSE 147%'
    at1_pt_scale <- fixed(0.075); label("AT1 PT scale (unitless)") # calcNomParams.R line 537: 0.075
    at1_aldo_slope <- fixed(0.068); label("AT1 aldo slope (unitless)") # calcNomParams.R line 538: 0.068; 'Fit to Schmidlin and Molstrom RSE 23.4%'
    nominal_aldosterone_concentration <- fixed(85); label("nominal aldosterone concentration (unitless)") # calcNomParams.R line 542: 85
    k_na_ratio_effect_on_aldo <- fixed(1); label("K Na ratio effect on aldo (unitless)") # calcNomParams.R line 543: 1
    aldo_dct_scale <- fixed(0.5067); label("aldo DCT scale (unitless)") # calcNomParams.R line 544: 0.5067; 'Fit to Schmidlin and Molstrom RSE 13%'
    aldo_dct_slope <- fixed(0.5); label("aldo DCT slope (unitless)") # calcNomParams.R line 545: 0.5
    aldo_cd_scale <- fixed(0.04); label("aldo CD scale (unitless)") # calcNomParams.R line 546: 0.04
    aldo_cd_slope <- fixed(0.5); label("aldo CD slope (unitless)") # calcNomParams.R line 547: 0.5
    nom_anp <- fixed(24.1); label("nom ANP (pmol/L)") # calcNomParams.R line 552: 24.1; 'pmol/L  Raine et al NEJM 1986 315(9):533-7'
    rap_anp_slope <- fixed(13.6); label("rap anp slope (pmol/L/mmHg)") # calcNomParams.R line 553: 13.6; 'pmol/L/mmHg'
    rap_anp_intercept <- fixed(16.7); label("rap anp intercept (unitless)") # calcNomParams.R line 554: 16.7
    anp_effect_slope <- fixed(11.64); label("ANP effect slope (unitless)") # calcNomParams.R line 558: 11.64; 'Fit to Schmidlin and Molstrom RSE 14.3%'
    anp_preaff_scale <- fixed(0.3974); label("ANP preaff scale (unitless)") # calcNomParams.R line 559: 0.3974; 'Fit to Schmidlin and Molstrom RSE 117%'
    anp_aff_scale <- fixed(0.672); label("ANP aff scale (unitless)") # calcNomParams.R line 560: 0.672; 'Fit to Schmidlin and Molstrom RSE 152%'
    anp_eff_scale <- fixed(0); label("ANP eff scale (unitless)") # calcNomParams.R line 561: 0; 'Fit to Schmidlin and Molstrom RSE - estimated to be very close to zero with huge RSE'
    anp_cd_scale <- fixed(0.0313); label("anp CD scale (unitless)") # calcNomParams.R line 562: 0.0313; 'Fit to Schmidlin and Molstrom RSE 119%'
    anp_svr_scale <- fixed(1.136); label("ANP svr scale (unitless)") # calcNomParams.R line 563: 1.136; 'Fit to Schmidlin and Molstrom RSE 41.3%'
    nom_rsna <- fixed(1); label("nom rsna (not stated)") # calcNomParams.R line 566: 1
    map_rsna_slope <- fixed(5); label("map rsna slope (unitless)") # calcNomParams.R line 567: 5
    rap_rsna_slope <- fixed(1); label("RAP rsna slope (unitless)") # calcNomParams.R line 568: 1
    rap_rsna_scale <- fixed(4.262); label("RAP rsna scale (unitless)") # calcNomParams.R line 571: 4.262; 'Fit to Schmidlin and Molstrom RSE 18.7%%'
    rsna_preaff_scale <- fixed(0.49); label("rsna preaff scale (unitless)") # calcNomParams.R line 575: 0.49; 'Fit to Schmidlin and Molstrom RSE 192% poorly identified'
    rsna_preaff_slope <- fixed(0.25); label("rsna preaff slope (unitless)") # calcNomParams.R line 576: 0.25
    rsna_pt_scale <- fixed(0.2223); label("rsna PT scale (unitless)") # calcNomParams.R line 577: 0.2223; 'Fit to Schmidlin and Molstrom RSE 117.5%'
    rsna_pt_slope <- fixed(0.25); label("rsna PT slope (unitless)") # calcNomParams.R line 578: 0.25
    rsna_cd_scale <- fixed(0); label("rsna CD scale (unitless)") # calcNomParams.R line 579: 0
    rsna_cd_slope <- fixed(0.25); label("rsna CD slope (unitless)") # calcNomParams.R line 580: 0.25
    rsna_renin_slope <- fixed(0.1376); label("rsna renin slope (unitless)") # calcNomParams.R line 581: 0.1376; 'Fit to Schmidlin and Molstrom, RSE = 162% (poorly idenfied)'
    rsna_svr_slope <- fixed(0.25); label("rsna svr slope (unitless)") # calcNomParams.R line 582: 0.25
    rsna_svr_scale <- fixed(0.4); label("rsna svr scale (unitless)") # calcNomParams.R line 584: 0.4; 'Fit to Schmidlin and Molstrom RSE 51.35%'
    rsna_hr_scale <- fixed(0.1725); label("rsna HR scale (unitless)") # calcNomParams.R line 585: 0.1725; 'Fit to Schmidlin and Molstrom RSE 39.8%'
    rsna_hr_slope <- fixed(0.25); label("rsna HR slope (unitless)") # calcNomParams.R line 586: 0.25
    map_reset_rate <- fixed(1); label("map reset rate (not stated)") # calcNomParams.R line 588: 1; 'Exponent fit to Schmidlin, RSE 28.4%)'
    rap_reset_rate <- fixed(1); label("RAP reset rate (not stated)") # calcNomParams.R line 590: 1; 'Exponent fit to Schmidlin RSE 0.18%'
    Kp_baroreceptor <- fixed(0); label("Kp baroreceptor (unitless)") # calcNomParams.R line 591: 0
    sna_stiffness_slope <- fixed(0.1); label("sna stiffness slope (unitless)") # calcNomParams.R line 593: 0.1
    sna_venous_stiffness_scale <- fixed(-0.532); label("sna venous stiffness scale (unitless)") # calcNomParams.R line 594: -0.532; 'Fit to Schmidlin RSE 538% (not identified)'
    map_rsna_scale <- fixed(0.8082); label("MAP rsna scale (unitless)") # calcNomParams.R line 595: 0.8082; 'Fit to Schmidlin and Molstrom RSE 16.2%'
    q_sodium_interstitial <- fixed(1); label("Q Na (not stated)") # calcNomParams.R line 600: 1
    q_na_store <- fixed(0.0243); label("Q Na store (not stated)") # calcNomParams.R line 601: 0.0243; 'fit to Schmidlin, Molstrom, and Dapa'
    max_stored_sodium <- fixed(500); label("max stored sodium (mmol)") # calcNomParams.R line 603: 500; 'mmol'
    na_controller_gain <- fixed(0.05); label("Na controller gain (unitless)") # calcNomParams.R line 606: 0.05
    Kp_VP <- fixed(3.4748); label("Kp VP (unitless)") # calcNomParams.R line 607: 3.4748; 'Fit to Schmidlin and Molstrom RSE 11.9%'
    ki_vp <- fixed(0.0076); label("Ki VP (unitless)") # calcNomParams.R line 608: 0.0076; 'Fit to Schmidlin and Molstrom RSE 85.1%'
    nominal_vasopressin_conc <- fixed(4); label("nominal vasopressin conc (not stated)") # calcNomParams.R line 612: 4
    water_intake_vasopressin_scale <- fixed(0.25); label("water intake vasopressin scale (unitless)") # calcNomParams.R line 613: 0.25
    water_intake_vasopressin_slope <- fixed(-0.5); label("water intake vasopressin slope (unitless)") # calcNomParams.R line 614: -0.5
    vasopressin_perm_scale <- fixed(1.121); label("vasopressin perm scale (unitless)") # calcNomParams.R line 616: 1.121; 'Fit to Schmidlin, Molstrom, and DAPA, RSE = 2.67%  (if estimated greater than 1, need to check equation at extremes)'
    right_atrial_pressure_vasopressin_slope <- fixed(0.633); label("right atrial pressure vasopressin slope (unitless)") # calcNomParams.R line 617: 0.633; 'Fit to Schmidlin and Molstrom RSE 41.8%'
    s_tubulo_glomerular_feedback <- fixed(0.7); label("S tubulo glomerular feedback (unitless)") # calcNomParams.R line 625: 0.7
    f_md_scale_tubulo_glomerular_feedback <- fixed(6); label("F md scale tubulo glomerular feedback (unitless)") # calcNomParams.R line 626: 6
    md_na_concentration_setpoint <- fixed(63.094); label("MD Na concentration setpoint (unitless)") # calcNomParams.R line 627: 63.094; 'should be set after running to equilibrium'
    md_renin_a <- fixed(1); label("md renin A (not stated)") # calcNomParams.R line 632: 1
    md_renin_tau <- fixed(2.79); label("md renin tau (not stated)") # calcNomParams.R line 633: 2.79; 'Fit to Schmidlin and Molstrom RSE 50.6%, this estimated value very consistent with values used for simulated other studies'
    renin_hyperactivity <- fixed(1); label("renin hyperactivity (not stated)") # calcNomParams.R line 634: 1
    preaff_signal_nonlin_slope <- fixed(1.0792); label("preaff signal nonlin slope (unitless)") # calcNomParams.R line 642: 1.0792
    preaff_signal_nonlin_scale <- fixed(3.3588); label("preaff signal nonlin scale (unitless)") # calcNomParams.R line 643: 3.3588
    eff_signal_nonlin_slope <- fixed(0.333333333333333); label("eff signal nonlin slope (unitless)") # calcNomParams.R line 645: 1/3
    eff_signal_nonlin_scale <- fixed(1.1147); label("eff signal nonlin scale (unitless)") # calcNomParams.R line 646: 1.1147
    aff_signal_nonlin_slope <- fixed(1.5); label("aff signal nonlin slope (unitless)") # calcNomParams.R line 648: 1.5
    aff_signal_nonlin_scale <- fixed(2.966); label("aff signal nonlin scale (unitless)") # calcNomParams.R line 649: 2.966
    angi_half_life <- fixed(0.008333); label("AngI half life (not stated)") # calcNomParams.R line 660: 0.008333
    angii_half_life <- fixed(0.011); label("AngII half life (not stated)") # calcNomParams.R line 661: 0.011
    at1_angii_bound_half_life <- fixed(0.2); label("AT1 bound AngII half life (not stated)") # calcNomParams.R line 662: 0.2
    at1_prc_slope <- fixed(-0.9); label("AT1 PRC slope (unitless)") # calcNomParams.R line 663: -0.9
    at1_prc_yint <- fixed(0); label("AT1 PRC yint (not stated)") # calcNomParams.R line 664: 0
    at2_angii_bound_half_life <- fixed(0.2); label("AT2 bound AngII half life (not stated)") # calcNomParams.R line 665: 0.2
    concentration_to_renin_activity_conversion_plasma <- fixed(61); label("concentration to renin activity conversion plasma (unitless)") # calcNomParams.R line 666: 61
    nominal_ace_activity <- fixed(48.9); label("nominal ACE activity (not stated)") # calcNomParams.R line 668: 48.9
    nominal_at1_receptor_binding_rate <- fixed(12.1); label("nominal AT1 receptor binding rate (not stated)") # calcNomParams.R line 669: 12.1
    nominal_at2_receptor_binding_rate <- fixed(4); label("nominal AT2 receptor binding rate (not stated)") # calcNomParams.R line 670: 4
    nominal_chymase_activity <- fixed(1.25); label("nominal chymase activity (not stated)") # calcNomParams.R line 671: 1.25
    nominal_equilibrium_at1_angii_bound <- fixed(16.6315288606173); label("nominal equilibrium AT1 bound AngII (not stated)") # calcNomParams.R line 672: 16.6315288606173
    nominal_equilibrium_prc <- fixed(16.4); label("nominal equilibrium PRC (not stated)") # calcNomParams.R line 673: 16.4
    renin_half_life <- fixed(0.1733); label("renin half life (not stated)") # calcNomParams.R line 674: 0.1733
    c_aldo_secretion <- fixed(1000); label("C aldo secretion (not stated)") # calcNomParams.R line 677: 1000
    c_p_bowmans <- fixed(1000); label("C P bowmans (not stated)") # calcNomParams.R line 679: 1000
    c_p_oncotic <- fixed(1000); label("C P oncotic (not stated)") # calcNomParams.R line 680: 1000
    c_rbf <- fixed(1000); label("C rbf (not stated)") # calcNomParams.R line 681: 1000
    c_pt_water <- fixed(1000); label("C pt water (not stated)") # calcNomParams.R line 682: 1000
    c_rsna <- fixed(0.000954992586021436); label("C rsna (not stated)") # calcNomParams.R line 683: 10^(-3.02); 'Exponent Fit to Schmidlin and Molstrom, RSE = 9.38%'
    c_rsna2 <- fixed(0); label("C rsna2 (not stated)") # calcNomParams.R line 684: 0; 'Exponent; Fit to Schmidlin and Molstrom, RSE = 15.4%'
    c_tgf_reset <- fixed(0); label("C tgf reset (not stated)") # calcNomParams.R line 686: 0
    c_cardiac_output_delayed <- fixed(0.001); label("C cardiac output delayed (not stated)") # calcNomParams.R line 687: 0.001
    c_co_error <- fixed(1e-05); label("C co error (not stated)") # calcNomParams.R line 688: 1e-05
    c_vasopressin_delay <- fixed(0.01); label("C vasopressin delay (not stated)") # calcNomParams.R line 689: 0.01
    c_md_flow <- fixed(0.0423); label("C md flow (not stated)") # calcNomParams.R line 691: 0.0423; 'Time delay between MD sodium flow and renin secretion'
    c_rihp <- fixed(0.00114815362149688); label("C rihp (not stated)") # calcNomParams.R line 692: 10^(-2.94); 'Exponent fit to Schmidlin and Molstrom, RSE = 3.23%; time delay between peritubular pressure and RIHP'
    c_tgf <- fixed(1); label("C tgf (not stated)") # calcNomParams.R line 693: 1
    c_na_error <- fixed(0.1); label("C Na error (not stated)") # calcNomParams.R line 694: 0.1
    c_map_delay <- fixed(100); label("C map delay (not stated)") # calcNomParams.R line 697: 100
    c_rap <- fixed(0.1); label("C rap (not stated)") # calcNomParams.R line 698: 0.1; 'right atrial pressure delay'
    c_anp <- fixed(100); label("C anp (not stated)") # calcNomParams.R line 699: 100
    hctz_effect_on_dt_na_reabs <- fixed(1); label("HCTZ effect on DT Na reabs (not stated)") # calcNomParams.R line 703: 1
    hctz_effect_on_renin_secretion <- fixed(1); label("HCTZ effect on renin secretion (not stated)") # calcNomParams.R line 704: 1
    ccb_effect_on_preafferent_resistance <- fixed(1); label("CCB effect on preafferent resistance (not stated)") # calcNomParams.R line 706: 1
    ccb_effect_on_afferent_resistance <- fixed(1); label("CCB effect on afferent resistance (not stated)") # calcNomParams.R line 707: 1
    ccb_effect_on_efferent_resistance <- fixed(1); label("CCB effect on efferent resistance (not stated)") # calcNomParams.R line 708: 1
    mr_antagonist_effect_on_aldo_mr <- fixed(1); label("MR antagonist effect on aldo MR (not stated)") # calcNomParams.R line 709: 1
    tissue_autoreg_scale <- fixed(0.1); label("tissue autoreg scale (unitless)") # calcNomParams.R line 717: 0.1; 'Fit to Schmidlin RSE 4.9%'
    Kp_CO <- fixed(0.1); label("Kp CO (unitless)") # calcNomParams.R line 718: 0.1
    ki_co <- fixed(1.138); label("Ki CO (unitless)") # calcNomParams.R line 719: 1.138; 'Fit to Schmidlin RSE 24.6%'
    vascular_responsiveness_scale <- fixed(1); label("vascular responsiveness scale (unitless)") # calcNomParams.R line 721: 1
    gp_autoreg_scale <- fixed(0); label("gp autoreg scale (unitless)") # calcNomParams.R line 726: 0
    preaff_autoreg_scale <- fixed(0); label("preaff autoreg scale (unitless)") # calcNomParams.R line 727: 0
    myogenic_steepness <- fixed(2); label("myogenic steepness (unitless)") # calcNomParams.R line 728: 2
    rbf_autoreg_scale <- fixed(0); label("RBF autoreg scale (unitless)") # calcNomParams.R line 730: 0
    rbf_autoreg_steepness <- fixed(0.001); label("RBF autoreg steepness (unitless)") # calcNomParams.R line 731: 0.001
    rbf_efferent_autoreg_start <- fixed(0.5); label("RBF efferent autoreg start (L/min)") # calcNomParams.R line 732: 0.5; 'L/min'
    rbf_autoreg_scale_eff <- fixed(0); label("RBF autoreg scale eff (unitless)") # calcNomParams.R line 733: 0
    rbf_efferent_autoreg_steepness <- fixed(0.001); label("RBF efferent autoreg steepness (unitless)") # calcNomParams.R line 734: 0.001
    pressure_natriuresis_pt_scale <- fixed(0.05924); label("pressure natriuresis PT scale (unitless)") # calcNomParams.R line 746: 0.2962/5; 'Fit to Schmidlin, Molstrom, and DAPA RSE 27.2%'
    pressure_natriuresis_pt_slope <- fixed(1); label("pressure natriuresis PT slope (unitless)") # calcNomParams.R line 747: 1
    pressure_natriuresis_loh_scale <- fixed(0); label("pressure natriuresis LoH scale (unitless)") # calcNomParams.R line 749: 0
    pressure_natriuresis_loh_slope <- fixed(1); label("pressure natriuresis LoH slope (unitless)") # calcNomParams.R line 750: 1
    pressure_natriuresis_dct_scale <- fixed(0); label("pressure natriuresis DCT scale (unitless)") # calcNomParams.R line 752: 0
    pressure_natriuresis_dct_slope <- fixed(1); label("pressure natriuresis DCT slope (unitless)") # calcNomParams.R line 753: 1
    max_cd_reabs_rate <- fixed(0.995); label("max cd reabs rate (not stated)") # calcNomParams.R line 755: 0.995
    pressure_natriuresis_cd_scale <- fixed(0.2962); label("pressure natriuresis CD scale (unitless)") # calcNomParams.R line 756: 0.2962; 'Fit to Schmidlin, Molstrom, and DAPA RSE 4.88%'
    pressure_natriuresis_cd_slope <- fixed(1); label("pressure natriuresis CD slope (unitless)") # calcNomParams.R line 757: 1
    rbf_natriuresis_setpoint <- fixed(0.5); label("rbf natriuresis setpoint (L/min)") # calcNomParams.R line 759: 0.5; 'L/min'
    rbf_pt_scale <- fixed(0); label("RBF PT scale (unitless)") # calcNomParams.R line 760: 0
    rbf_pt_slope <- fixed(1); label("RBF PT slope (unitless)") # calcNomParams.R line 761: 1
    rbf_cd_scale <- fixed(0); label("RBF CD scale (unitless)") # calcNomParams.R line 762: 0
    rbf_cd_slope <- fixed(1); label("RBF CD slope (unitless)") # calcNomParams.R line 763: 1
    maximal_glom_surface_area_increase <- fixed(0.25); label("maximal glom surface area increase (not stated)") # calcNomParams.R line 767: 0.25
    t_glomerular_pressure_increases_kf <- fixed(2000); label("T glomerular pressure increases Kf (not stated)") # calcNomParams.R line 768: 2000
    glomerular_pressure_increment <- fixed(2); label("glomerular pressure increment (not stated)") # calcNomParams.R line 769: 2

    # Proteinuria
    emax_seiving <- fixed(4); label("Emax seiving (unitless)") # calcNomParams.R line 783: 4
    hill_seiving <- fixed(3); label("Gamma seiving (not stated)") # calcNomParams.R line 784: 3
    km_seiving <- fixed(25); label("Km seiving (not stated)") # calcNomParams.R line 785: 25
    nom_albumin_excretion_rate <- fixed(3.5e-09); label("nom albumin excretion rate (not stated)") # calcNomParams.R line 787: 3.5e-09
    sn_albumin_reabsorptive_capacity <- fixed(1.4e-06); label("SN albumin reabsorptive capacity (mg/min)") # calcNomParams.R line 788: 1.4e-06; 'mg/min/tubule'
    c_albumin <- fixed(0.0231); label("c albumin (not stated)") # calcNomParams.R line 789: 0.0231; 'min/nl, from Dean and Lazzara'
    seiving_inf <- fixed(0.000425); label("seiving inf (not stated)") # calcNomParams.R line 790: 0.000425; 'from Dean and Lazarra, calculated for seiving coeff =0.00062 when SNGFR = 50 nl/min'
    nom_gp_seiving_damage <- fixed(62.5); label("nom GP seiving damage (not stated)") # calcNomParams.R line 791: 62.5
    iga_on <- fixed(0); label("IgA on (unitless)") # calcNomParams.R line 800: 0
    fsgs_on <- fixed(0); label("FSGS on (unitless)") # calcNomParams.R line 801: 0
    t_age_fibrosis <- fixed(1e+16); label("T age fibrosis (not stated)") # calcNomParams.R line 804: 1e+16
    t_age_sclerosis <- fixed(1e+16); label("T age sclerosis (not stated)") # calcNomParams.R line 805: 1e+16
    t_albumin_fibrosis <- fixed(1e+15); label("T albumin fibrosis (not stated)") # calcNomParams.R line 806: 1e+15
    t_pressure_glomerulosclerosis <- fixed(1e+15); label("T pressure glomerulosclerosis (not stated)") # calcNomParams.R line 807: 1e+15
    t_iga_sclerosis <- fixed(1e+15); label("T IgA sclerosis (not stated)") # calcNomParams.R line 808: 1e+15
    t_iga_seiving <- fixed(1e+20); label("T IgA seiving (not stated)") # calcNomParams.R line 809: 1e+20
    t_fsgs_sclerosis <- fixed(1e+15); label("T FSGS sclerosis (not stated)") # calcNomParams.R line 810: 1e+15
    t_fsgs_nephronloss <- fixed(1e+15); label("T FSGS nephronloss (not stated)") # calcNomParams.R line 811: 1e+15
    t_fsgs_seiving <- fixed(1e+20); label("T FSGS seiving (not stated)") # calcNomParams.R line 812: 1e+20
    t_pt_overload_fibrosis <- fixed(1e+15); label("T PT overload fibrosis (not stated)") # calcNomParams.R line 813: 1e+15
    pt_overload_threshold <- fixed(1.2); label("PT overload threshold (not stated)") # calcNomParams.R line 816: 1.2
    excess_flow_pt_scale <- fixed(0); label("excess flow pt scale (unitless)") # calcNomParams.R line 817: 0; 'no effect if set to zero'
    max_s1_na_reabs <- fixed(7.5e-06); label("max s1 Na reabs (not stated)") # calcNomParams.R line 819: 7.5e-06
    cd_na_reabs_threshold <- fixed(2.5e-07); label("CD Na reabs threshold (not stated)") # calcNomParams.R line 820: 2.5e-07
    nom_water_in_cd <- fixed(6.38e-09); label("nom water in CD (not stated)") # calcNomParams.R line 821: 6.38e-09
    cd_pn_loss_rate <- fixed(0); label("CD PN loss rate (not stated)") # calcNomParams.R line 825: 0
    fix_ren_venous_pressure <- fixed(0); label("fix ren venous pressure (not stated)") # calcNomParams.R line 828: 0
    coef_glomeruli_loss_tubular_fibrosis <- fixed(0); label("beta tf nl (not stated)") # calcNomParams.R line 831: 0
    coef_glomeruli_loss_glomerulosclerosis <- fixed(1); label("beta gs gl (not stated)") # calcNomParams.R line 832: 1
    bb_effect_on_rsna <- fixed(1); label("BB effect on RSNA (not stated)") # calcNomParams.R line 836: 1
    loop_diuretic_effect <- fixed(1); label("loop diuretic effect (unitless)") # calcNomParams.R line 839: 1
    sglt2_inhibition <- fixed(1); label("SGLT2 inhibition (not stated)") # calcNomParams.R line 841: 1
    sglt1_inhibition <- fixed(1); label("SGLT1 inhibition (not stated)") # calcNomParams.R line 842: 1
    c_sglt2_delay <- fixed(0.01); label("C sglt2 delay (not stated)") # calcNomParams.R line 843: 0.01
    c_sglt2i_glucose_delay <- fixed(0.000234422881531992); label("C sglt2i glucose delay (not stated)") # calcNomParams.R line 844: 10^(-3.63)
    c_ruge <- fixed(0.003); label("C ruge (not stated)") # calcNomParams.R line 845: 0.003
    anhe3 <- fixed(0.1); label("Anhe3 (not stated)") # calcNomParams.R line 846: 0.1
    emax_sglt2i_glucose <- fixed(0.15); label("Emax SGLT2i glucose (unitless)") # calcNomParams.R line 849: 0.15
    ka_na <- fixed(0); label("Ka Na (not stated)") # calcNomParams.R line 853: 0
    ka_water <- fixed(0); label("Ka water (not stated)") # calcNomParams.R line 854: 0

    # Bohm study - ETA and ETB antagonists
    kout_et1_eta <- fixed(1); label("Kout ET1 ETA (not stated)") # calcNomParams.R line 864: 1
    kin_et1_eta <- fixed(1); label("Kin ET1 ETA (not stated)") # calcNomParams.R line 865: derived, Kout_ET1_ETA
    kout_et1_etb <- fixed(0.09); label("Kout ET1 ETB (not stated)") # calcNomParams.R line 867: 0.09
    kin_et1_etb <- fixed(0.09); label("Kin ET1 ETB (not stated)") # calcNomParams.R line 868: derived, Kout_ET1_ETB
    kout_et1_etb_peri <- fixed(1); label("Kout ET1 ETB peri (not stated)") # calcNomParams.R line 870: 1
    kin_et1_etb_peri <- fixed(1); label("Kin ET1 ETB peri (not stated)") # calcNomParams.R line 871: derived, Kout_ET1_ETB_peri
  })
  model({
    # Initial conditions (getInits.R); the system is run to equilibrium before use
    AngI(0) <- 8.164
    AngII(0) <- 5.17
    AT1_AngII_bound(0) <- 16.6
    AT2_AngII_bound(0) <- 5.5
    plasma_renin_concentration(0) <- 17.845
    blood_volume_L(0) <- blood_volume_nom
    interstitial_fluid_volume(0) <- if_nom
    intracellular_fluid_volume(0) <- ic_nom
    sodium_amount(0) <- blood_volume_nom * ref_na_concentration
    IF_sodium_amount(0) <- if_nom * ref_na_concentration
    tubulo_glomerular_feedback_effect(0) <- 1
    normalized_aldosterone_level(0) <- 1
    preafferent_pressure_autoreg_signal(0) <- 1
    glomerular_pressure_autoreg_signal(0) <- 1
    F_out_dt_delay(0) <- 5e-12
    cardiac_output_delayed(0) <- co_nom
    MAP_delayed(0) <- nominal_map_setpoint
    MAP_setpoint(0) <- nominal_map_setpoint
    RAP_setpoint(0) <- nom_right_atrial_pressure
    normalized_vasopressin_concentration_delayed(0) <- 1
    F0_TGF(0) <- nom_loh_na_outflow
    P_bowmans(0) <- pc_pt_s1_mmhg
    oncotic_pressure_difference(0) <- nom_oncotic_pressure_difference
    renal_blood_flow_L_min_delayed(0) <- nom_renal_blood_flow_l_min
    renal_interstitial_hydrostatic_pressure(0) <- rihp0
    SN_macula_densa_Na_flow_delayed(0) <- nom_loh_na_outflow/baseline_nephrons
    rsna_delayed(0) <- 1
    rsna_delayed2(0) <- 1
    water_out_s1_delayed(0) <- 3e-08
    water_out_s2_delayed(0) <- 1.9e-08
    water_out_s3_delayed(0) <- 1.2e-08
    serum_creatinine(0) <- equilibrium_serum_creatinine * blood_volume_nom
    SGLT2_inhibition_delayed(0) <- 1
    SGLT2_glucose_reabsorption_delayed(0) <- nom_sglt2_glucose_reabsorption
    SGLT2_inhibition_glucose_effect_delayed(0) <- 1
    peritubular_oxygen(0) <- peritubular_oxygen0
    RISF(0) <- risf_nom
    right_atrial_pressure_delayed(0) <- nom_right_atrial_pressure
    ANP_delayed(0) <- nom_anp
    BigET_amt(0) <- biget0 * v_big_et
    ET1_peri_amt_total(0) <- et1_peri0_total * v_peri
    ET1_cent_amt_total(0) <- et1_cent0_total * v_cent
    R_ET1_ETB_effect_on_aff(0) <- 1
    R_ET1_ETB_effect_on_eff(0) <- 1
    R_ET1_ETA_effect_on_aff(0) <- 1
    R_ET1_ETA_effect_on_preaff(0) <- 1
    R_ET1_ETA_effect_on_eff(0) <- 1
    R_ET1_ETA_cent_on_SVR(0) <- 1
    R_ET1_ETB_cent_on_SVR(0) <- 1
    R_ET1_ETA_cent_on_venous_capacity(0) <- 1
    R_ET1_ETA_cent_on_venous_resistance(0) <- 1
    R_ET1_ETA_cent_on_venous_compliance(0) <- 1
    R_ET1_ETB_effect_on_CD(0) <- 1
    R_ET1_ETB_effect_on_CD_water(0) <- 1
    R_ET1_ETA_effect_on_PT(0) <- 1

    # Disease effects on nephrons
      number_of_functional_glomeruli <- baseline_nephrons*(1 - disease_effect_losing_glomeruli)

    # Assume that other nephrons are lost due to tubular effects, which do not affect the glomerulus
      number_of_functional_tubules <- baseline_nephrons*(1-disease_effect_on_nephrons)

    # Endothelin Kinetics ################################

      BigET <- BigET_amt/v_big_et
      ET1_peri_total <- ET1_peri_amt_total/v_peri
      ET1_cent_total <- ET1_cent_amt_total/v_cent
      ET1_peri_labeled_total <-ET1_peri_labeled_amt_total/v_peri
      ET1_cent_labeled_total <- ET1_cent_labeled_amt_total/v_cent

    # ETA and ETB Inhibitor Effects
    if (switch_ramp_inhibition_et_a == 1) {
      ETA_inhibitor_effect <- min(imax_inhibitor_et_a, imax_inhibitor_et_a*time/tdelay_ramp_inhibition_et_a)
    } else {
      if (switch_ramp_inhibition_et_a ==-1 ) { # turn off drug
          ETA_inhibitor_effect <- imax_inhibitor_et_a*exp(-time*log(2)/thalf_inhibition_et_a)
      }   else {
          ETA_inhibitor_effect <- imax_inhibitor_et_a
      }
    }

    if (etb_ramp == 1) {
      ETB_inhibitor_effect <- min(etb_inhibition, etb_inhibition*time/etb_inhib_slope)
    } else {
      if ( etb_ramp == -1) { # turn off drug over time
          ETB_inhibitor_effect <- etb_inhibition*exp(-time*log(2)/etb_halflife)
     }   else {
          ETB_inhibitor_effect <- etb_inhibition
     }
    }

    I <- ETB_inhibitor_effect + ETA_inhibitor_effect

    I_Kia <- I/ki_inhibitor_et_a
    I_Kib <- I/ki_inhibitor_et_b
    I_Kib_peri <- I_peri/ki_inhibitor_et_b
    I_Kia_peri <- I_peri/ki_inhibitor_et_a

    # Assume constant receptor concentrations, pmol/L
      ETA_cent_total <- rbase_receptor_et_a_central
      ETA_peri_total <- rbase_receptor_et_a_peripheral
      ETB_cent_total <- etb_cent0_total
      ETB_peri_total <- etb_peri0_total

    # Receptor internalization rates
      Qint_cent<- kint*receptor_cent_total*v_cent # pmol/min
      Qint_peri<- kint*receptor_peri_total*v_peri # pmol/min

      QintB_peri <- Qint_peri*(etb_internalization_fraction)
      QintA_peri <- Qint_peri*(1-etb_internalization_fraction)
      QintB_cent <- Qint_cent*(etb_internalization_fraction_cent)
      QintA_cent <- Qint_cent*(1-etb_internalization_fraction_cent)

    # Track radiolabeled and non-labeled entities, pmol/L
      ET1_cent_combined_total <- ET1_cent_total + ET1_cent_labeled_total
      ET1_peri_combined_total <- ET1_peri_total + ET1_peri_labeled_total
      ET1_cent_fraction_labeled <- ET1_cent_labeled_total/ET1_cent_combined_total
      ET1_peri_fraction_labeled <- ET1_peri_labeled_total/ET1_peri_combined_total

    # Calculate Free ET1 from total ET1 and total receptor concentrations, under quasiequilibrium assumption (Mager 2005)
    # pmol/L
    # sqrt( (ET1_total_peri_combined - (ETA_total_peri + ETB_total_peri) - Kd_ET1*(1+I_Kia + I_Kib_peri)  )^2 + 4*ET1_total_peri_combined*Kd_ET1*(1+I_Kia + I_Kib_peri)))
    # sqrt( (ET1_total_cent_combined - (ETA_total_cent + ETB_total_cent) - Kd_ET1*(1+I_Kia + I_Kib)  )^2 + 4*ET1_total_cent_combined*Kd_ET1*(1+I_Kia + I_Kib)))

    # Solve for free ET-1 in peripheral compartment ################
    # Equations result in a cubic polynomail (see manuscript)
    # Use cubic formula to solve
    # Cubic formula results in complex numbers in some steps, which cancel later
    # However, since RxODE doesn't recognize complex numbers, it is necessary to convert to polar coordinates while solving

    # Cubic polynomial coefficient
    a1 <- -1/kd_et1^2
    b1 <- ET1_peri_total/kd_et1^2 - 2/kd_et1 - I_peri/(kd_et1*ki_inhibitor_et_b) - I_peri/(kd_et1*ki_inhibitor_et_a) - (1/kd_et1^2)*(ETA_peri_total + ETB_peri_total)
    cc1 <- 2*ET1_peri_total/kd_et1 + ET1_peri_total*I_peri/(kd_et1*ki_inhibitor_et_a) + ET1_peri_total*I_peri/(kd_et1*ki_inhibitor_et_b) - (1+I_peri/ki_inhibitor_et_a+I_peri/ki_inhibitor_et_b+I_peri^2/(ki_inhibitor_et_a*ki_inhibitor_et_b)) - (1/kd_et1)*(ETA_peri_total*(1+I_peri/ki_inhibitor_et_b) + ETB_peri_total*(1+I_peri/ki_inhibitor_et_a))
    d1 <- ET1_peri_total*(1+I_peri/ki_inhibitor_et_a + I_peri /ki_inhibitor_et_b + I_peri^2/(ki_inhibitor_et_a*ki_inhibitor_et_b))

    # Make leading coefficient one
    a <- a1/a1
    b <- b1/a1
    cc <- cc1/a1
    d <- d1/a1

    # Terms in cubic formula
    term1 <- (-b^3)/27 + b*cc/6 - d/2
    term2 <- cc/3 - (b^2)/9

    # convert to polar form
    x<- term1
    y <- (sqrt(abs(term1^2 + term2^3)))
    r <- sqrt(x^2 + y^2)

    theta1 <- atan(y/x) + pi

    if (x > 0) {
      theta1 <- atan(y/x)
    }

    # Calculate solution
    ET1_peri_combined <- 2*(r^(1/3))*cos(theta1/3) - b/3

    # Solve for free ET-1 in central compartment ################
    # Equations result in a cubic polynomail (see manuscript)
    # Use cubic formula to solve
    # Cubic formula results in complex numbers in some steps, which cancel later
    # However, since RxODE doesn't recognize complex numbers, it is necessary to convert to polar coordinates while solving

    # Cubic polynomial coefficient
    a2 <- -1/kd_et1^2
    b2 <- ET1_cent_total/kd_et1^2 - 2/kd_et1 - I/(kd_et1*ki_inhibitor_et_b) - I/(kd_et1*ki_inhibitor_et_a) - (1/kd_et1^2)*(ETA_cent_total + ETB_cent_total)
    cc2 <- 2*ET1_cent_total/kd_et1 + ET1_cent_total*I/(kd_et1*ki_inhibitor_et_a) + ET1_cent_total*I/(kd_et1*ki_inhibitor_et_b) - (1+I/ki_inhibitor_et_a+I/ki_inhibitor_et_b+I^2/(ki_inhibitor_et_a*ki_inhibitor_et_b)) - (1/kd_et1)*(ETA_cent_total*(1+I/ki_inhibitor_et_b) + ETB_cent_total*(1+I/ki_inhibitor_et_a))
    d2 <- ET1_cent_total*(1+I/ki_inhibitor_et_a + I /ki_inhibitor_et_b + I^2/(ki_inhibitor_et_a*ki_inhibitor_et_b))

    # Make leading coefficient one
    aa <- a2/a2
    bb <- b2/a2
    ccc <- cc2/a2
    dd <- d2/a2

    # Terms in cubic formula
    term1c <- (-bb^3)/27 + bb*ccc/6 - dd/2
    term2c <- ccc/3 - (bb^2)/9

    # convert to polar form
    xc<- term1c
    yc <- (sqrt(abs(term1c^2 + term2c^3)))
    rc <- sqrt(xc^2 + yc^2)

    # Handle discontinuities in atan when xc = 0 and changes signs
    if (xc == 0) {
      xc <- xc-0.0001
    }

    theta1c <- atan(yc/xc) + pi

    if (xc > 0) {
      theta1c <- atan(yc/xc)
    }

    # if (term1c < 0) {
    # } else {

    # Calculate solution
    ET1_cent_combined <- 2*(rc^(1/3))*cos(theta1c/3) - bb/3

    # Separate unlabeled and radiolabeled portions
      ET1_cent <- ET1_cent_combined*(1-ET1_cent_fraction_labeled)
      ET1_cent_labeled <- ET1_cent_combined*ET1_cent_fraction_labeled
      ET1_peri <- ET1_peri_combined*(1-ET1_peri_fraction_labeled)
      ET1_peri_labeled <- ET1_peri_combined*ET1_peri_fraction_labeled

    # Receptor-Bound Fraction
      fbound_ETA_cent_combined <-   ET1_cent_combined/(kd_et1*(1+I_Kia) + ET1_cent_combined)
      fbound_ETA_peri_combined <-   ET1_peri_combined/(kd_et1*(1+I_Kia_peri) + ET1_peri_combined)
      fbound_ETB_cent_combined <-   ET1_cent_combined/(kd_et1*(1+I_Kib) + ET1_cent_combined)
      fbound_ETB_peri_combined <-   ET1_peri_combined/(kd_et1*(1+I_Kib_peri) + ET1_peri_combined)

    # Ligand-receptor complex, pmol/L
      ET1_ETA_peri_combined <- ETA_peri_total*fbound_ETA_peri_combined
      ET1_ETB_peri_combined <- ETB_peri_total*fbound_ETB_peri_combined
      ET1_ETA_cent_combined <- ETA_cent_total*fbound_ETA_cent_combined
      ET1_ETB_cent_combined <- ETB_cent_total*fbound_ETB_cent_combined

    # Separate unlabeled and radiolabeled portions
      ET1_ETA_cent <- ET1_ETA_cent_combined*(1-ET1_cent_fraction_labeled)
      ET1_ETA_cent_labeled <- ET1_ETA_cent_combined*ET1_cent_fraction_labeled
      ET1_ETB_cent <- ET1_ETB_cent_combined*(1-ET1_cent_fraction_labeled)
      ET1_ETB_cent_labeled <- ET1_ETB_cent_combined*ET1_cent_fraction_labeled

      ET1_ETA_peri <- ET1_ETA_peri_combined*(1-ET1_peri_fraction_labeled)
      ET1_ETA_peri_labeled <- ET1_ETA_peri_combined*ET1_peri_fraction_labeled
      ET1_ETB_peri <- ET1_ETB_peri_combined*(1-ET1_peri_fraction_labeled)
      ET1_ETB_peri_labeled <- ET1_ETB_peri_combined*ET1_peri_fraction_labeled

    # ------------------------- ET1 production from Big-ET
    # pmol/min
      ET1_production_from_BIGET <-  e_ece_biget * BigET * ece_conc * v_big_et

    # ------------------------- ET1 distribution between compartments
    # pmol/min

      Q_ET1_pc <- k_et1_pc*v_peri # L/min
      Q_ET1_cp <- k_et1_cp*v_cent # L/min

      ET1_distribution <- - Q_ET1_pc*ET1_peri + Q_ET1_cp*ET1_cent
      ET1_distribution_labeled <-   - Q_ET1_pc*ET1_peri_labeled + Q_ET1_cp*ET1_cent_labeled

    # ------------------------- ET1 clearance by receptor internalization
    # pmol/min
      ET1_ETB_internalization_peri <- QintB_peri*fbound_ETB_peri_combined*(1-ET1_peri_fraction_labeled)
      ET1_ETB_internalization_peri_labeled <- QintB_peri*fbound_ETB_peri_combined*ET1_peri_fraction_labeled
      ET1_ETA_internalization_peri <- QintA_peri*fbound_ETA_peri_combined*(1-ET1_peri_fraction_labeled)
      ET1_ETA_internalization_peri_labeled <- QintA_peri*fbound_ETA_peri_combined*ET1_peri_fraction_labeled

      ET1_ETB_internalization_cent <- QintB_cent*fbound_ETB_cent_combined*(1-ET1_cent_fraction_labeled)
      ET1_ETB_internalization_cent_labeled <- QintB_cent*fbound_ETB_cent_combined*(ET1_cent_fraction_labeled)
      ET1_ETA_internalization_cent <- QintA_cent*fbound_ETA_cent_combined*(1-ET1_cent_fraction_labeled)
      ET1_ETA_internalization_cent_labeled <- QintA_cent*fbound_ETA_cent_combined*(ET1_cent_fraction_labeled)

    # Systemic Hemodynamics #####################################

    # Hematocrit
    RBC_content <- nom_hematocrit*blood_volume_nom
    hematocrit <- RBC_content /blood_volume_L

    # Calculation of Systemic Vascular Resistance
    # Systemic vascular resistance is a nominal value modulated by AngII and by a regulatory signal for tissue autoregulation necessary to maintain constant organ blood flow

    # Baroreceptor effect
    baroreceptor_TPR_effect <- 1-Kp_baroreceptor*(MAP_delayed - MAP_setpoint)

    # Whole body autoregulation mechanism wherein TPR adjusts to maintain constant organ blood flow (and thus constant cardiac output)
    # Modeled as Proportional-Integral controller of TPR, where the input signal is the cardiac output error signal
    tissue_autoregulation_signal <- max(0.1,1+tissue_autoreg_scale*((Kp_CO/co_scale_species)*(cardiac_output_delayed - co_nom)+(ki_co/co_scale_species)*CO_error))

    # Effect of the RAAS (AT1-bound AngII) on systemic vascular resistance. For now, the slope is set to zero, i.e. AngII does not directly affect SVR
    AT1_svr_int <- 1 - at1_svr_slope*nominal_equilibrium_at1_angii_bound
    AT1_AngII_bound_effect_on_SVR <- AT1_svr_int + at1_svr_slope * AT1_AngII_bound

    # Effect of RSNA on systemic vascular resistance
    rsna_svr_int <- 1 + rsna_svr_scale/2
    rsna_effect_on_svr <- rsna_svr_int - rsna_svr_scale/(1+exp((rsna_delayed - 1) / rsna_svr_slope))

    # Effect of ANP on systemic vascular resistance
    ANP_svr_int <- 1 + anp_svr_scale/2
    ANP_effect_on_svr<- ANP_svr_int - anp_svr_scale/(1+exp(-(ANP_delayed - nom_anp)/anp_effect_slope))

        ET1_ETA_cent_on_SVR <- 1 + et1_eta_svr_scale1*(ET1_ETA_cent - et1_eta_cent0)

      ET1_ETB_cent_on_SVR <- 1 + et1_etb_svr_scale1*(ET1_ETB_cent - et1_etb_cent0)

    ET1_ETAETB_effect_on_SVR <- (R_ET1_ETA_cent_on_SVR-1) + (R_ET1_ETB_cent_on_SVR - 1)

    systemic_arterial_resistance_multiplier <- 1 + vascular_responsiveness_scale*((tissue_autoregulation_signal*AT1_AngII_bound_effect_on_SVR*baroreceptor_TPR_effect*rsna_effect_on_svr*ANP_effect_on_svr*(1+ET1_ETAETB_effect_on_SVR)) - 1)

    systemic_arterial_resistance <- nom_systemic_arterial_resistance*tissue_autoregulation_signal*AT1_AngII_bound_effect_on_SVR*baroreceptor_TPR_effect*rsna_effect_on_svr*ANP_effect_on_svr*(1+ET1_ETAETB_effect_on_SVR) # rsna_effect_on_svr*

    ET1_ETA_cent_on_venous_capacity <- 1 + et1_eta_venous_capacity_scale*(ET1_ETA_cent- et1_eta_cent0)

    ET1_ETA_cent_on_venous_resistance <- 1 + et1_eta_venous_resistance_scale*(ET1_ETA_cent- et1_eta_cent0)

    venous_resistance <- r_venous*R_ET1_ETA_cent_on_venous_resistance

    # Effect of SNA on venous compliance
    sna_venous_stiffness_int <- 1 - sna_venous_stiffness_scale/2
    sna_effect_on_venous_stiffness <- sna_venous_stiffness_int + sna_venous_stiffness_scale/(1+exp((rsna_delayed - 1) / sna_stiffness_slope))

    # account for strain-stiffening behavior
    pressure_effect_on_stiffness <- 1+venous_pressure_stiffness_scale*max(right_atrial_pressure_delayed - nom_right_atrial_pressure, 0)

    sna_effect_on_venous_compliance <- 1/(sna_effect_on_venous_stiffness*pressure_effect_on_stiffness)

    # Determination of Cardiac Output and Mean Arterial Pressure
    # Cardiac output is a function of blood volume and resistance to venous return

    # Empirical relationship between SVR, venous resistance, and resistance to venous return
    resistance_to_venous_return <- ((8 * venous_resistance + systemic_arterial_resistance) / venous_return_scale)

    effective_venous_compliance <- venous_compliance* sna_effect_on_venous_compliance

    venous_capacity <- nom_venous_capacity*R_ET1_ETA_cent_on_venous_capacity

    mean_filling_pressure <- nom_mean_filling_pressure + (blood_volume_L/bv_scale_species-venous_capacity)/(effective_venous_compliance)

      right_atrial_pressure <- nom_right_atrial_pressure + (blood_volume_L/bv_scale_species-venous_capacity)/(effective_venous_compliance)

    venous_return <- ((mean_filling_pressure) / resistance_to_venous_return)

    rsna_HR_int <- 1 -rsna_hr_scale/2
    rsna_effect_on_HR <- rsna_HR_int + rsna_hr_scale/(1+exp((1 - rsna_delayed2)/rsna_hr_slope))
    cardiac_output <- sf_cardiac_output_venous_return*venous_return*rsna_effect_on_HR

    peripheral_resistance_total <- systemic_arterial_resistance + venous_resistance

    mean_arterial_pressure_MAP <- (cardiac_output * peripheral_resistance_total) + mean_filling_pressure

    # Calculation of RSNA, ANP, and MR-bound Aldosterone
    # Renal sympathetic nerve activity is assumed to be driven by changes in MAP and Right atrial pressure. The dominant effect is MAP, and the effect of RAP is much less, at least in the normal physiologic range.
    MAP_rsna_int <- 1-map_rsna_scale/2
    MAP_effect_on_rsna <- MAP_rsna_int + map_rsna_scale / (1 + exp((mean_arterial_pressure_MAP - MAP_setpoint) / map_rsna_slope))

    RAP_rsna_int <- 1-rap_rsna_scale/2
    R_atrial_pressure_effect_on_rsna <- RAP_rsna_int + rap_rsna_scale / (1 + exp((right_atrial_pressure - RAP_setpoint) / rap_rsna_slope))

    renal_sympathetic_nerve_activity <-  nom_rsna*MAP_effect_on_rsna * R_atrial_pressure_effect_on_rsna*bb_effect_on_rsna

    # ANP release is driven by changes in right atrial pressure

    # Raine et al NEJM 1986 315(9):533-7
    # measured ANP and right atrial pressure in CHF patients with normal and elevated rigth atrial pressure  ANP = 13.6 * RAP - 16.7

    normalized_atrial_NP_concentration <- ((right_atrial_pressure)*rap_anp_slope - rap_anp_intercept)/nom_anp

    ANP_concentration <- normalized_atrial_NP_concentration*nom_anp

    # Aldosterone bound to the mineralocorticoid receptor - normalized level. Aldosterone secretion is described later on.
    aldosterone_concentration <- normalized_aldosterone_level* nominal_aldosterone_concentration
    Aldo_MR_normalised_effect <- normalized_aldosterone_level*mr_antagonist_effect_on_aldo_mr

    # Systemic Volume ###########################################

    # Plasma sodium concentration and vasopressin secretion
    # Plasma sodium concentration
    Na_concentration <- sodium_amount / blood_volume_L
    IF_Na_concentration <- IF_sodium_amount/interstitial_fluid_volume

    if ((IF_Na_concentration - ref_na_concentration) > 0) { # sodium storage is increasing
      sodium_storate_rate <- q_na_store*((max_stored_sodium - stored_sodium)/max_stored_sodium)*(IF_Na_concentration - ref_na_concentration)
    } else {
      sodium_storate_rate <- q_na_store*(( stored_sodium - (-max_stored_sodium))/max_stored_sodium)*(IF_Na_concentration - ref_na_concentration)
    }

    # Control of vasopressin secretion
    # A proportional-integral controller is used to ensure there is no steady state error in sodium concentration
    # Relative gains of the P and I controller must be chosen carefully.
    # In order to permit a steady-state error, the integral controller can be removed. But care should be given then in choosing the proportional gain
    Na_water_controller <- na_controller_gain*(Kp_VP*(Na_concentration - ref_na_concentration)+ki_vp*Na_concentration_error)

    right_atrial_pressure_effect_on_vasopressin <- exp(-right_atrial_pressure_vasopressin_slope*(right_atrial_pressure_delayed - nom_right_atrial_pressure))

    # Vasopressin
    # Vasopressin is critical in the model, because it allows water excretion to be decoupled from sodium excretion in the collecting duct
    normalized_vasopressin_concentration <- max(0, 1 + Na_water_controller+ (right_atrial_pressure_effect_on_vasopressin-1))

    vasopressin_concentration <- nominal_vasopressin_conc * normalized_vasopressin_concentration

    # Effect of vasopressin on water intake
    water_oral_intake_rate <- ka_water*water_oral_depot # Added to allow administration of fixed fluid intake when simulating experimental studies. Value is usually zero.
    water_intake_vasopressin_int <- 1-water_intake_vasopressin_scale/2
    water_intake <- water_intake_species_scale*(nom_water_intake/60/24)*(water_intake_vasopressin_int + water_intake_vasopressin_scale/(1+exp((normalized_vasopressin_concentration_delayed-1)/water_intake_vasopressin_slope))) + water_oral_intake_rate
    daily_water_intake <- (water_intake * 24 * 60)

    # Systemic Starling Forces
    IC_sodium_amount <- 10*25 # mmol
    IC_Na_concentration <- IC_sodium_amount/intracellular_fluid_volume

    plasma_protein_concentration <- plasma_protein_amount / (blood_volume_L * dl_per_l)
    ISF_protein_concentration <- isf_protein_amount / (interstitial_fluid_volume * dl_per_l)

    IC_protein_amount <- 127*25
    IC_protein_concentration <- IC_protein_amount/intracellular_fluid_volume

    # Fit to Guyton 1965

    if (interstitial_fluid_volume <= ifv_piecewise_pressure) {
      ISF_pressure <- -a_interstitium_low*exp((ifv_piecewise_pressure-interstitial_fluid_volume)*k_interstitium_low) + isf_pressure0
    } else {
      intercept_high <- a_interstitium_low + a_interstitium_high - isf_pressure0
      ISF_pressure <- a_interstitium_high*exp(k_interstitium_high*(interstitial_fluid_volume - ifv_piecewise_pressure)) -intercept_high
    }

    Blood_volume_protein_osmotic_pressure <- 1.629*plasma_protein_concentration + 0.2935*plasma_protein_concentration^2
    ISF_protein_osmotic_pressure <- 1.629*ISF_protein_concentration + 0.2935*ISF_protein_concentration^2
    IC_protein_osmotic_pressure <- 1.629*IC_protein_concentration+0.2935*(IC_protein_concentration^2)

    Blood_volume_osmotic_pressure <- Blood_volume_protein_osmotic_pressure + Na_concentration*19.3*2
    ISF_osmotic_pressure <- IF_Na_concentration*19.3*2 + ISF_protein_osmotic_pressure
    IC_osmotic_pressure <- IC_Na_concentration*19.3*2 + IC_protein_osmotic_pressure

    Protein_sodium_filtration_pressure_grad <- (mean_filling_pressure  - ISF_pressure - Blood_volume_osmotic_pressure + ISF_osmotic_pressure)
    blood_interstitium_flux <- sodium_protein_filtration_rate_kf*(Protein_sodium_filtration_pressure_grad)*0.001

    interstitial_intracellular_flux <- coef_filtration_interstitial_intracellular*(ISF_osmotic_pressure - IC_osmotic_pressure)

    # Renal Vasculature #####################################

    nominal_renal_oxygen_delivery_rate <- nom_hematocrit
    renal_oxygen_delivery_rate <- renal_blood_flow_L_min_delayed*hematocrit

    # RBF aurtoregulation

    # Autoregulation of peritubular resistance allows RBF to be autoregulated separately from GFR
    # This is exploratory for now. By default, this effect is turned off by setting RBF_autoreg_scale to zero
    RBF_autoreg_int <- 1 - rbf_autoreg_scale/2
    RBF_autoreg_signal <- RBF_autoreg_int + rbf_autoreg_scale/(1+exp((nom_renal_blood_flow_l_min - renal_blood_flow_L_min_delayed)/rbf_autoreg_steepness))

    # Assume efferent arteriole only contributes to RBF autoregulation when RBF is low
    RBF_eff_autoreg_intercept <-1 -  rbf_autoreg_scale_eff/(1+exp((rbf_efferent_autoreg_start - nom_renal_blood_flow_l_min)/rbf_efferent_autoreg_steepness))
    RBF_autoreg_signal_efferent <- RBF_eff_autoreg_intercept + rbf_autoreg_scale_eff/(1+exp((rbf_efferent_autoreg_start - renal_blood_flow_L_min_delayed)/rbf_efferent_autoreg_steepness))

    # AT1-bound AngII constricts the preafferent, afferent, and efferent arterioles
    AT1_preaff_int <- 1 - at1_preaff_scale/2
    AT1_effect_on_preaff <- AT1_preaff_int + at1_preaff_scale/(1+exp(-(AT1_AngII_bound - nominal_equilibrium_at1_angii_bound)/at1_effect_slope))

    AT1_aff_int <- 1 - at1_aff_scale/2
    AT1_effect_on_aff <- AT1_aff_int + at1_aff_scale/(1+exp(-(AT1_AngII_bound - nominal_equilibrium_at1_angii_bound)/at1_effect_slope))

    AT1_eff_int <- 1 - at1_eff_scale/2
    AT1_effect_on_eff <- AT1_eff_int + at1_eff_scale/(1+exp(-(AT1_AngII_bound - nominal_equilibrium_at1_angii_bound)/at1_effect_slope))

    # RSNA constricts the preafferent vasculature
    rsna_preaff_int <- 1 - rsna_preaff_scale/2
    rsna_effect_on_preaff <- rsna_preaff_int + rsna_preaff_scale/(1+exp(-(renal_sympathetic_nerve_activity - 1)/rsna_preaff_slope))

    # ANP may dilate the preafferent, afferent, and/or efferent arterioles
    ANP_preaff_int <- 1 + anp_preaff_scale/2
    ANP_effect_on_preaff <- ANP_preaff_int - anp_preaff_scale/(1+exp(-(ANP_concentration - nom_anp)/anp_effect_slope))

    ANP_aff_int <- 1 + anp_aff_scale/2
    ANP_effect_on_aff <- ANP_aff_int - anp_aff_scale/(1+exp(-(ANP_concentration - nom_anp)/anp_effect_slope))

    ANP_eff_int <- 1 + anp_eff_scale/2
    ANP_effect_on_eff<- ANP_eff_int - anp_eff_scale/(1+exp(-(ANP_concentration - nom_anp)/anp_effect_slope))

    # Endothelin Renal Vascular Effects #################################

    # Endothelin effects on preafferent, afferent, and efferent

      ET1_ETA_effect_on_preaff <- 1 + et1_eta_preaff_scale1*(ET1_ETA_cent - et1_eta_cent0)

      ET1_ETA_effect_on_aff <- 1 + et1_eta_aff_scale1*(ET1_ETA_cent - et1_eta_cent0)

       ET1_ETB_effect_on_aff <- 1 + et1_etb_aff_scale*(ET1_ETB_cent - et1_etb_cent0)

    ET1_ETAETB_effect_on_aff <- (R_ET1_ETA_effect_on_aff-1)+(R_ET1_ETB_effect_on_aff-1)

      ET1_ETA_effect_on_eff <- 1 + et1_eta_eff_scale1*(ET1_ETA_cent - et1_eta_cent0)

      ET1_ETB_effect_on_eff <- 1 + et1_etb_eff_scale*(ET1_ETB_cent - et1_etb_cent0)

    ET1_ETAETB_effect_on_eff <- (R_ET1_ETA_effect_on_eff-1) + (R_ET1_ETB_effect_on_eff - 1)

    # peritubular arterials -----------

    # Preafferent Resistance
    # The resistance of the arcuate, interlobular arterioles, and other vasculature prior the afferent arterioles is represented by a single resistance - the preafferent arteriole resistance
    # The preafferent arterioles respond myogenically to changes in pressure, and also responds to AT1-bound AngII, RSNA, and ANP
    # The dilation/constriction of the arterioles is limited, and thus the total combined effect of all regulators must saturate
    preaff_arteriole_signal_multiplier <- R_ET1_ETA_effect_on_preaff*AT1_effect_on_preaff*rsna_effect_on_preaff*ANP_effect_on_preaff*(preafferent_pressure_autoreg_signal)*RBF_autoreg_signal*ccb_effect_on_preafferent_resistance

    preaff_adjust_int <- 1-preaff_signal_nonlin_scale/2
    preaff_arteriole_adjusted_signal_multiplier <- preaff_adjust_int + preaff_signal_nonlin_scale/(1+exp((1-preaff_arteriole_signal_multiplier)/preaff_signal_nonlin_slope))
    preafferent_arteriole_resistance <- nom_preafferent_arteriole_resistance*preaff_arteriole_adjusted_signal_multiplier

    # Afferent Arteriole Resistance
    # The afferent arteriole responses the tubuloglomerular feedback (calculated later), as well as to AT1-bound AngII and ANP.
    # It may respond myogenically as well. Some studies suggest the upstream portion responds myogenically while the distal portion responds to TGF. Thus, one could consider the
    # myogenically responsive portion as part of the preafferent resistance.
    # The dilation/constriction of the arterioles is limited, and thus the total combined effect of all regulators must saturate
    nom_afferent_arteriole_resistance <- m3_per_l*viscosity_length_constant/(nom_afferent_diameter^4)
    afferent_arteriole_signal_multiplier <- (AT1_effect_on_aff + ET1_ETAETB_effect_on_aff)*tubulo_glomerular_feedback_effect * ANP_effect_on_aff*glomerular_pressure_autoreg_signal*RBF_autoreg_signal*ccb_effect_on_afferent_resistance
    aff_adjust_int <- 1-aff_signal_nonlin_scale/2
    afferent_arteriole_adjusted_signal_multiplier <- aff_adjust_int + aff_signal_nonlin_scale/(1+exp((1-afferent_arteriole_signal_multiplier)/aff_signal_nonlin_slope))
    afferent_arteriole_resistance <- nom_afferent_arteriole_resistance*afferent_arteriole_adjusted_signal_multiplier

    # Efferent Arteriole Resistance
    # The efferent arteriole responses to AT1-bound AngII and ANP.
    # The dilation/constriction of the arterioles is limited, and thus the total combined effect of all regulators must saturate
    nom_efferent_arteriole_resistance <- m3_per_l*viscosity_length_constant/(nom_efferent_diameter^4)

    efferent_arteriole_signal_multiplier <- (AT1_effect_on_eff + ET1_ETAETB_effect_on_eff) * ANP_effect_on_eff *ccb_effect_on_efferent_resistance*RBF_autoreg_signal_efferent
    eff_adjust_int <- 1-eff_signal_nonlin_scale/2
    efferent_arteriole_adjusted_signal_multiplier <- eff_adjust_int + eff_signal_nonlin_scale/(1+exp((1-efferent_arteriole_signal_multiplier)/eff_signal_nonlin_slope))
    efferent_arteriole_resistance <- nom_efferent_arteriole_resistance*efferent_arteriole_adjusted_signal_multiplier

    # Peritubular Resistance
    # Autoregulation of peritubular resistance allows RBF to be autoregulated separately from GFR
    # This is exploratory for now. By default, this effect is turned off by setting RBF_autoreg_scale to zero
    autoregulated_peritubular_resistance <- nom_peritubular_resistance*RBF_autoreg_signal

    # Renal Vascular Resistance
    renal_vascular_resistance <- (preafferent_arteriole_resistance + (afferent_arteriole_resistance + efferent_arteriole_resistance) / number_of_functional_glomeruli + autoregulated_peritubular_resistance*(baseline_nephrons/number_of_functional_glomeruli))

    # Renal blood flow
    if (fix_ren_venous_pressure == 0 ) {
    renal_venous_pressure <- right_atrial_pressure
    } else {
    renal_venous_pressure <- pressure_renal_venous_fixed
    }
    renal_blood_flow_L_min <- ((mean_arterial_pressure_MAP - renal_venous_pressure) / renal_vascular_resistance)
    renal_blood_flow_ml_hr <- renal_blood_flow_L_min * 1000 * 60

    # Renal Vasculature Pressures
    preafferent_pressure <- mean_arterial_pressure_MAP - renal_blood_flow_L_min*preafferent_arteriole_resistance
    glomerular_pressure <- (mean_arterial_pressure_MAP  - renal_blood_flow_L_min * (preafferent_arteriole_resistance + afferent_arteriole_resistance / number_of_functional_glomeruli))

    postglomerular_pressure <- (mean_arterial_pressure_MAP  - renal_blood_flow_L_min * (preafferent_arteriole_resistance + (afferent_arteriole_resistance+efferent_arteriole_resistance) / number_of_functional_glomeruli))

    # Autoregulatory signals for preafferent and afferent resistances
    preaff_autoreg_int <- 1 - preaff_autoreg_scale/2
    preafferent_pressure_autoreg_function <- preaff_autoreg_int+preaff_autoreg_scale/(1+exp((nom_preafferent_pressure - preafferent_pressure)/myogenic_steepness))
    gp_autoreg_int <- 1 - gp_autoreg_scale/2
    glomerular_pressure_autoreg_function <- gp_autoreg_int + gp_autoreg_scale/(1+exp((nom_glomerular_pressure - glomerular_pressure)/myogenic_steepness))

    # Glomerular Filtration ######################

    # Assume glomerulosclerosis causes a decrease in Kf over time, and also a loss of the renal vasculature (afferent and efferent arterioles)
    # as glomeruli become completely sclerotic

    # Glomerular hypertrophy resulting in increased surface area and thus increased Kf is assumed to occur
    # in response to elevated glomerular pressure. A 2 mmHg buffer is built in (i.e. glomerular pressure must be at least 2 mmHg above normal for hypertrophy to begin
    # The increase in Kf saturates and cannot exceed the fractional increase set by maximal_glom_surface_area_increase
      GP_effect_increasing_Kf <- (maximal_glom_surface_area_increase - disease_effects_increasing_Kf) * max(glomerular_pressure/(nom_glomerular_pressure+glomerular_pressure_increment) - 1,0) / t_glomerular_pressure_increases_kf
      temp<-glomerular_pressure/(nom_glomerular_pressure+2)
      glomerular_hydrostatic_conductance_Kf <- nom_kf*(1+disease_effects_increasing_Kf)*(1-disease_effects_decreasing_Kf)

    # Glomerular Fitlration Rate
    # Calculation of P_bowmans are described later
    net_filtration_pressure <- glomerular_pressure - oncotic_pressure_difference - P_bowmans
    SNGFR_nL_min <- glomerular_hydrostatic_conductance_Kf * (glomerular_pressure - oncotic_pressure_difference - P_bowmans)
    GFR <-  (SNGFR_nL_min / 1000 / 1000000 * number_of_functional_tubules)
    GFR_ml_min <- GFR * 1000

    serum_creatinine_concentration <- serum_creatinine/(blood_volume_L*10)
    creatinine_filtration_rate <- GFR_ml_min * dl_ml * serum_creatinine_concentration # Units: mg/min

    filtration_fraction <- GFR_ml_min/1000/renal_blood_flow_L_min
    # Protein filtering ####################
    GPdiff <- max(0, glomerular_pressure - (nom_gp_seiving_damage))
    GP_effect_on_Seiving <- emax_seiving * GPdiff ^ hill_seiving / (GPdiff ^ hill_seiving + km_seiving ^ hill_seiving)

    IgA_effect_on_Seiving <- iga_on/t_iga_seiving
    FSGS_effect_on_Seiving <- fsgs_on/t_fsgs_seiving
    # Dean and Lazzara 2006 - Seiving coefficient decreases as GFR increases

    nom_glomerular_albumin_sieving_coefficient <- seiving_inf/(1-(1-seiving_inf)*exp(-c_albumin*SNGFR_nL_min))
    glomerular_albumin_sieving_coefficient <- nom_glomerular_albumin_sieving_coefficient*(1 + permanent_seiving_damage + GP_effect_on_Seiving + disease_effect_on_seiving)

    albumin_concentration <- plasma_albumin_concentration*blood_volume_nom/blood_volume_L
    SN_albumin_filtration_rate <- albumin_concentration*SNGFR_nL_min*1e-6*glomerular_albumin_sieving_coefficient # mg/min

    SN_albumin_excretion_rate <- max(0, SN_albumin_filtration_rate - sn_albumin_reabsorptive_capacity)+nom_albumin_excretion_rate
    albumin_excretion_rate <- SN_albumin_excretion_rate*number_of_functional_tubules

    # Oncotic pressure difference
    # Landis Pappenheimer equation used to calculate oncotic pressure at entrance and exit to glomerulus
    # Oncotic pressure is approximated as varying linearly along the glomerulus. Oncotic pressure in the Bowman's space is zero
    # Thus the average pressure difference is the average of the entrance and exit oncotic pressure
    # We do not consider filtration equilibrium
    Oncotic_pressure_in <- 1.629*plasma_protein_concentration+0.2935*(plasma_protein_concentration^2)
    SNRBF_nl_min <- 1e6*1000*renal_blood_flow_L_min/number_of_functional_glomeruli
    plasma_protein_concentration_out <- (SNRBF_nl_min*plasma_protein_concentration-SN_albumin_filtration_rate)/(SNRBF_nl_min-SNGFR_nL_min)
    Oncotic_pressure_out <- 1.629*plasma_protein_concentration_out+0.2935*(plasma_protein_concentration_out^2)
    oncotic_pressure_avg <- (Oncotic_pressure_in+Oncotic_pressure_out)/2

    # Oncotic pressure in Bowman's space
    Bowmans_albumin_conc <- SN_albumin_filtration_rate/(SNGFR_nL_min*1e-6)/10
    Bowmans_protein_conc <- Bowmans_albumin_conc*2
    Bowmans_oncotic_pressure <- 1.629*Bowmans_protein_conc+0.2935*(Bowmans_protein_conc^2)

    # Plasma sodium concentration and vasopressin secretion
    # Plasma sodium concentration
    Na_concentration <- sodium_amount / blood_volume_L
    IF_Na_concentration <- IF_sodium_amount/interstitial_fluid_volume

    sodium_storate_rate <- q_na_store*((max_stored_sodium - stored_sodium)/max_stored_sodium)*(IF_Na_concentration - ref_na_concentration)

    # Control of vasopressin secretion
    # A proportional-integral controller is used to ensure there is no steady state error in sodium concentration
    # Relative gains of the P and I controller must be chosen carefully.
    # In order to permit a steady-state error, the integral controller can be removed. But care should be given then in choosing the proportional gain

    # Vasopressin
    # Vasopressin is critical in the model, because it allows water excretion to be decoupled from sodium excretion in the collecting duct

    # Effect of vasopressin on water intake

    # Tubular Flow and Reabsorption######################

    # Length of tubular segments
    L_pt_s1 <- l_pt_s1_nom*(1+tubular_length_increase)
    L_pt_s2 <- l_pt_s2_nom*(1+tubular_length_increase)
    L_pt_s3 <- l_pt_s3_nom*(1+tubular_length_increase)
    Dc_pt <- dc_pt_nom*(1+tubular_diameter_increase)
    L_pt <- L_pt_s1+L_pt_s2 + L_pt_s3

    SN_filtered_Na_load <- (SNGFR_nL_min / 1000 / 1000000)*Na_concentration
    filtered_Na_load <- SN_filtered_Na_load*number_of_functional_tubules

    # Regulatory effects on reabsorption
    # Pressure natriuresis effects
    pressure_natriuresis_PT_int <- 1 - pressure_natriuresis_pt_scale/2
    pressure_natriuresis_PT_effect <- max(0.001,pressure_natriuresis_PT_int + pressure_natriuresis_pt_scale / (1 + exp((renal_interstitial_hydrostatic_pressure- rihp0) / pressure_natriuresis_pt_slope)))

    RBF_PT_intercept <- 1- rbf_pt_scale / (1 + exp((nom_renal_blood_flow_l_min - rbf_natriuresis_setpoint) / rbf_pt_slope))

    RBF_PT_effect <- max(0.001, RBF_PT_intercept + rbf_pt_scale / (1 + exp((renal_blood_flow_L_min - rbf_natriuresis_setpoint) / rbf_pt_slope)))

    pressure_natriuresis_LoH_int <- 1 - pressure_natriuresis_loh_scale/2
    pressure_natriuresis_LoH_effect <- max(0.001,pressure_natriuresis_LoH_int + pressure_natriuresis_loh_scale / (1 + exp((renal_interstitial_hydrostatic_pressure - rihp0) / pressure_natriuresis_loh_slope)))

    pressure_natriuresis_DCT_magnitude <- max(0,pressure_natriuresis_dct_scale )
    pressure_natriuresis_DCT_int <- 1 - pressure_natriuresis_DCT_magnitude/2
    pressure_natriuresis_DCT_effect <- max(0.001,pressure_natriuresis_DCT_int + pressure_natriuresis_DCT_magnitude/ (1 + exp((renal_interstitial_hydrostatic_pressure - rihp0) / pressure_natriuresis_dct_slope)))

    pressure_natriuresis_CD_magnitude <- max(0,pressure_natriuresis_cd_scale *(1+disease_effects_decreasing_CD_PN))
    pressure_natriuresis_CD_int <- 1 - pressure_natriuresis_CD_magnitude/2
    pressure_natriuresis_CD_effect <- max(0.001,pressure_natriuresis_CD_int + pressure_natriuresis_CD_magnitude/ (1 + exp((renal_interstitial_hydrostatic_pressure - rihp0) / pressure_natriuresis_cd_slope)))

    RBF_CD_int <- 1 - rbf_cd_scale/2
    RBF_CD_effect <- max(0.001,RBF_CD_int + rbf_cd_scale / (1 + exp((renal_blood_flow_L_min - nom_renal_blood_flow_l_min) / rbf_cd_slope)))

    # Endothelin effects on tubular reabsorption

      ET1_ETA_effect_on_PT <- 1 + et1_eta_pt_scale1*(ET1_ETA_cent - et1_eta_cent0)

      ET1_ETA_effect_on_CD <- 1 + et1_eta_cd_scale*(ET1_ETA_peri - et1_eta_peri0)

      ET1_ETB_effect_on_CD <- 1 + et1_etb_cd_scale*(ET1_ETB_peri - et1_etb_peri0)

    ET1_ETB_effect_on_CD_water <- 1 + et1_etb_cd_water_scale*(ET1_ETB_peri - et1_etb_peri0)

    # AT1-bound AngII effect on PT reabsorption
    AT1_PT_int <- 1 - at1_pt_scale/2
    AT1_effect_on_PT <- AT1_PT_int + at1_pt_scale/(1+exp(-(AT1_AngII_bound - nominal_equilibrium_at1_angii_bound)/at1_effect_slope))

    # RSNA effect on PT and CD sodium reabsorption
    # RSNA effect on CD is turned off by default
    rsna_PT_int <- 1 - rsna_pt_scale/2

    # NEED To either change rsna_delayed consistently throughout or revert back
    rsna_effect_on_PT <- rsna_PT_int + rsna_pt_scale/(1+exp((1 - rsna_delayed2)/rsna_pt_slope))
    rsna_CD_int <- 1 - rsna_cd_scale/2
    rsna_effect_on_CD<- rsna_CD_int + rsna_cd_scale/(1+exp(( - renal_sympathetic_nerve_activity)/rsna_cd_slope))

    # Aldosterone effect on distal and collecting duct sodium reabsorption
    aldo_DCT_int <- 1 - aldo_dct_scale/2
    aldo_effect_on_DCT <- aldo_DCT_int + aldo_dct_scale/(1+exp((1 - Aldo_MR_normalised_effect)/aldo_dct_slope))

    aldo_CD_int <- 1 - aldo_cd_scale/2
    aldo_effect_on_CD<- aldo_CD_int + aldo_cd_scale/(1+exp((1 - Aldo_MR_normalised_effect)/aldo_cd_slope))

    # ANP effect on collecting duct sodium reabsorption
    anp_CD_int <- 1 + anp_cd_scale/2
    anp_effect_on_CD<- anp_CD_int - anp_cd_scale/(1+exp(-(ANP_concentration - nom_anp)/anp_effect_slope))

    # Assume insulin has effect on NHE3. Use RUGE as surrogate for insulin effect. When RUGE goes up, insulin effect goes down.
    SGLT_NHE3_effect <- anhe3*(( SGLT2_glucose_reabsorption_delayed  - nom_sglt2_glucose_reabsorption)/nom_sglt2_glucose_reabsorption) # RUGE_delayed;
    pt_multiplier <- R_ET1_ETA_effect_on_PT*AT1_effect_on_PT * rsna_effect_on_PT *pressure_natriuresis_PT_effect*(1+SGLT_NHE3_effect)*RBF_PT_effect

    # Calculate the normal flow rate to surface area for the PT

    excess_flow_effec_on_pt <- 1+excess_flow_pt_scale*min(0,nom_sngfr/(SNGFR_nL_min-10) - 1)

    e_pt_sodreab <- min(1,nominal_pt_na_reabsorption * pt_multiplier*excess_flow_effec_on_pt)

    e_dct_sodreab <- min(1,nominal_dt_na_reabsorption * aldo_effect_on_DCT*pressure_natriuresis_DCT_effect *hctz_effect_on_dt_na_reabs)

    cd_multiplier <- max(0, anp_effect_on_CD *aldo_effect_on_CD*rsna_effect_on_CD*pressure_natriuresis_CD_effect*RBF_CD_effect*ET1_ETB_effect_on_CD*ET1_ETA_effect_on_CD)

    # Ensure that CD reabsorption smoothly approaches upper limit set by max_cd_reabs_rate
    cd_scale <- max_cd_reabs_rate/nominal_cd_na_reabsorption-1
    # if (cd_multiplier > 1) {
    e_cd_sodreab <- min(1,nominal_cd_na_reabsorption*cd_multiplier)

    # Proximal Tubule #########################################
    # Glucose Filtration and reabsorption in PT
    # Assume glucose reabsorption depends only on availability of SGLT1/2
    # Assume constant amount of reabsorption per unit length through SGLT2 in convoluted PT
    # Assume constant amount of reabsorption per unit length through SGLT1 in straight/recta PT

    glucose_conc <- glucose_concentration*(1-emax_sglt2i_glucose*(1-SGLT2_inhibition_glucose_effect_delayed))

    # Chosen so that UGE becomes non-zero for plasma_glucose concentration ~8.5 mmol/l
    glucose_reabs_per_unit_length_s1 <- nom_glucose_reabs_per_unit_length_s1*diabetic_adaptation*SGLT2_inhibition_delayed*(1+RTg_compensation)
    glucose_reabs_per_unit_length_s2 <- nom_glucose_reabs_per_unit_length_s2*diabetic_adaptation*SGLT2_inhibition_delayed*(1+RTg_compensation)
    glucose_reabs_per_unit_length_s3 <- nom_glucose_reabs_per_unit_length_s3*diabetic_adaptation*(1+RTg_compensation)*sglt1_inhibition

    SN_filtered_glucose_load <- glucose_conc*SNGFR_nL_min / 1000 / 1000000 # mmol/min
    glucose_pt_out_s1 <- max(0,SN_filtered_glucose_load-glucose_reabs_per_unit_length_s1*L_pt_s1) # mmol/min
    glucose_pt_out_s2 <- max(0,glucose_pt_out_s1-glucose_reabs_per_unit_length_s2*L_pt_s2) # mmol/min
    glucose_pt_out_s3 <- max(0,glucose_pt_out_s2-glucose_reabs_per_unit_length_s3*L_pt_s3) # mmol/min
    RUGE <- glucose_pt_out_s3*number_of_functional_tubules*180 # RUGE in mg/min

    SGLT2_glucose_reabsorption <- SN_filtered_glucose_load - glucose_pt_out_s2
    excess_glucose_increasing_RTg <- (maximal_rtg_increase - RTg_compensation) * max(RUGE,0) / t_glucose_rtg

    # PT Sodium filtration and reabsorption
    # Sodium reabsorbed 1:1 with glucose in S1 and S2
    # Sodium reabsorbed 2:1 with glucose in S3
    # Assume for non-SGLT reabsorption, sodium reabsorbed at a constant RATE along the tubule
    # (represents glomerulotubular balance)
    SN_filtered_Na_load <- (SNGFR_nL_min / 1000 / 1000000)*Na_concentration # mmol/min
    SGTL2_Na_reabs_mmol_s1 <- SN_filtered_glucose_load-glucose_pt_out_s1 # mmol/min
    SGTL2_Na_reabs_mmol_s2 <- glucose_pt_out_s1-glucose_pt_out_s2 # mmol/min
    SGTL1_Na_reabs_mmol <- 2*(glucose_pt_out_s2-glucose_pt_out_s3) # mmol/min
    SGLT2_Na_reabs_total <- SGTL2_Na_reabs_mmol_s1+SGTL2_Na_reabs_mmol_s2 # +SGTL1_Na_reabs_mmol;   #mmol/min

    # Under normal conditions, 3.9% of Na absorbed through SGLT2 (total_SGLT2_Na_reabs/SN_filtered_Na_load)
    # Thus, this amount is subtracted to obtain the adjusted fractional reabsorption rate separate from SGLT2
    e_pt_sodreab_adj <- e_pt_sodreab - 0.039

    Na_reabs_per_unit_length <- -log(1-e_pt_sodreab)/(L_pt_s1+L_pt_s2+L_pt_s3) # non-SGLT2 reabs  #mmol/min
    Na_pt_s1_reabs <- min(max_s1_na_reabs, SN_filtered_Na_load*(1-exp(-Na_reabs_per_unit_length*L_pt_s1)))
    Na_pt_out_s1 <- SN_filtered_Na_load - Na_pt_s1_reabs - SGTL2_Na_reabs_mmol_s1

    Na_pt_s2_reabs <- min(max_s2_na_reabs, Na_pt_out_s1*(1-exp(-Na_reabs_per_unit_length*L_pt_s2)))
    Na_pt_out_s2 <- Na_pt_out_s1 - Na_pt_s2_reabs - SGTL2_Na_reabs_mmol_s2

    Na_pt_s3_reabs <- min(max_s3_na_reabs, Na_pt_out_s2*(1-exp(-Na_reabs_per_unit_length*L_pt_s3)))
    Na_pt_out_s3 <- Na_pt_out_s2 - Na_pt_s3_reabs - SGTL1_Na_reabs_mmol

    PT_Na_reabs_fraction <- 1-Na_pt_out_s3/SN_filtered_Na_load

    # PT Urea filtration and reabsorption
    SN_filtered_urea_load <- (SNGFR_nL_min / 1000 / 1000000)*plasma_urea
    urea_out_s1 <- SN_filtered_urea_load - urea_permeability_pt*(SN_filtered_urea_load/(0.5*((SNGFR_nL_min / 1000 / 1000000)+water_out_s1_delayed))-plasma_urea)*water_out_s1_delayed # For now, assuming only reabsorbed at the end
    urea_out_s2 <- urea_out_s1 - urea_permeability_pt*(urea_out_s1/(0.5*(water_out_s1_delayed+water_out_s2_delayed))-plasma_urea)*water_out_s2_delayed # For now, assuming only reabsorbed at the end
    urea_out_s3 <- urea_out_s2 - urea_permeability_pt*(urea_out_s2/(0.5*(water_out_s2_delayed+water_out_s3_delayed))-plasma_urea)*water_out_s3_delayed # For now, assuming only reabsorbed at the end
    urea_reabsorption_fraction <- 1-urea_out_s3/SN_filtered_urea_load

    # PT Water Reabsorption
    osmoles_out_s1 <- 2*Na_pt_out_s1 + glucose_pt_out_s1 + urea_out_s1
    water_out_s1 <- (((SNGFR_nL_min / 1000 / 1000000)/(2*SN_filtered_Na_load+SN_filtered_glucose_load+ SN_filtered_urea_load)))*osmoles_out_s1

    osmoles_out_s2 <- 2*Na_pt_out_s2 + glucose_pt_out_s2 + urea_out_s2
    water_out_s2 <- (water_out_s1/osmoles_out_s1)*osmoles_out_s2

    osmoles_out_s3 <- 2*Na_pt_out_s3 + glucose_pt_out_s3 + urea_out_s3
    water_out_s3 <- (water_out_s2/osmoles_out_s2)*osmoles_out_s3

    PT_water_reabs_fraction <- 1-water_out_s3/(SNGFR_nL_min / 1000 / 1000000)

    FELi <- 100*(1-PT_Na_reabs_fraction)

    # Concentrations out of PT
    Na_concentration_out_s1 <- Na_pt_out_s1/water_out_s1
    Na_concentration_out_s2 <- Na_pt_out_s2/water_out_s2
    Na_concentration_out_s3 <- Na_pt_out_s3/water_out_s3

    glucose_concentration_out_s1 <- glucose_pt_out_s1/water_out_s1
    glucose_concentration_out_s2 <- glucose_pt_out_s2/water_out_s2
    glucose_concentration_out_s3 <- glucose_pt_out_s3/water_out_s3

    urea_concentration_out_s1 <- urea_out_s1/water_out_s1
    urea_concentration_out_s2 <- urea_out_s2/water_out_s2
    urea_concentration_out_s3 <- urea_out_s3/water_out_s3

    osmolality_out_s1 <- osmoles_out_s1/water_out_s1
    osmolality_out_s2 <- osmoles_out_s2/water_out_s2
    osmolality_out_s3 <- osmoles_out_s3/water_out_s3

    creatinine_concentration_out_s3 <- creatinine_filtration_rate/(water_out_s3*number_of_functional_tubules)
    avg_creatinine_concentration_PT<- (serum_creatinine_concentration + creatinine_concentration_out_s3/10)/2
    # Creatinine secreted actively against a concentration gradient
    creatinine_secretion_rate <- basal_creatinine_secretion*(1-creatinine_secretion_scale*(-0.5-1/avg_creatinine_concentration_PT))
    creatinine_excretion_rate <- creatinine_filtration_rate + creatinine_secretion_rate

    PT_Na_outflow <- Na_pt_out_s3*number_of_functional_tubules

    # Tubular sodium reabsorption per unit SA as the driver of tubular hypertrophy
    PT_Na_reab_perUnitSA <- (SN_filtered_Na_load - Na_pt_out_s3)/(3.14*Dc_pt*(L_pt_s1+L_pt_s2+L_pt_s3))

    normalized_PT_reabsorption_density <- PT_Na_reab_perUnitSA/pt_na_reab_per_unit_sa_0
    PT_Na_reabs_effect_increasing_tubular_length <- 0
    PT_Na_reabs_effect_increasing_tubular_diameter <- 0

    # Loop of Henle #########################################

    # Descending Loop of Henle

    water_in_DescLoH <- water_out_s3 # L/min
    Na_in_DescLoH <- Na_pt_out_s3
    urea_in_DescLoH <- urea_out_s3
    glucose_in_DescLoH <- glucose_pt_out_s3
    osmoles_in_DescLoH <- osmoles_out_s3

    Na_concentration_in_DescLoH <- Na_concentration_out_s3
    Urea_concentration_in_DescLoH <- urea_concentration_out_s3
    glucose_concentration_in_DescLoH <- glucose_concentration_out_s3
    osmolality_in_DescLoH <- osmoles_out_s3/water_out_s3

    # No solute reabsorption in descending limb
    Na_out_DescLoH <- Na_in_DescLoH
    urea_out_DescLoH <- urea_in_DescLoH
    glucose_out_DescLoH <- glucose_in_DescLoH
    osmoles_out_DescLoH <- osmoles_in_DescLoH

    # For LoH, baseline osmoles reabsorbed per unit length is calculated from nominal fractional sodium reabsorption (see baseline parameters file)
    # The rate of reabsorption per unit length may be flow-dependent, and may be modulated by tubular pressure-natriuresis
    # If LoH_flow_dependence = 0, then no flow dependence.

    deltaLoH_NaFlow <- min(max_delta_loh_reabs,loh_flow_dependence*(Na_out_DescLoH-nom_na_in_ascloh))
    AscLoH_Reab_Rate <-(2*nominal_loh_na_reabsorption*(nom_na_in_ascloh+deltaLoH_NaFlow)*loop_diuretic_effect)/l_lh_des # osmoles reabsorbed per unit length per minute. factor of 2 because osmoles = 2

    effective_AscLoH_Reab_Rate <-AscLoH_Reab_Rate*pressure_natriuresis_LoH_effect # osmoles reabsorbed per unit length per minute. factor of 2 because osmoles = 2*Na

    # Min function necesssary to ensure that the LoH does not reabsorb more Na than is delivered to it
    osmolality_out_DescLoH <- osmolality_in_DescLoH*exp(min(effective_AscLoH_Reab_Rate*l_lh_des,2*Na_in_DescLoH)/(water_in_DescLoH*osmolality_in_DescLoH))
    water_out_DescLoH <- water_in_DescLoH*osmolality_in_DescLoH/osmolality_out_DescLoH

    Na_concentration_out_DescLoH <- Na_out_DescLoH/water_out_DescLoH
    glucose_concentration_out_DescLoH <- glucose_out_DescLoH/water_out_DescLoH
    urea_concentration_out_DescLoH <- urea_out_DescLoH/water_out_DescLoH

    # Ascending Loop of Henle

    Na_in_AscLoH <- Na_out_DescLoH
    urea_in_AscLoH_before_secretion <- urea_out_DescLoH
    glucose_in_AscLoH <- glucose_out_DescLoH
    osmoles_in_AscLoH_before_secretion <- osmoles_out_DescLoH
    water_in_AscLoH <- water_out_DescLoH

    # Urea Secretion --> Assume all urea reabsorbed and secreted only at tip of loop
    urea_in_AscLoH <- urea_in_AscLoH_before_secretion + reabsorbed_urea_cd_delayed
    urea_concentration_in_AscLoH <- urea_in_AscLoH/water_out_DescLoH
    osmoles_in_AscLoH <- osmoles_in_AscLoH_before_secretion  + reabsorbed_urea_cd_delayed

    osmolality_in_AscLoH <- osmoles_in_AscLoH/water_in_AscLoH

    # Osmolality descreased due to sodium reabsorption along ascending loop
    # min function necessary so that LoH doesn't reabsorb more sodium than is delivered to it
    osmolality_out_AscLoH <- osmolality_in_AscLoH - min(l_lh_des*effective_AscLoH_Reab_Rate, 2*Na_in_DescLoH)*(exp(min(l_lh_des*effective_AscLoH_Reab_Rate, 2*Na_in_DescLoH)/(water_in_DescLoH*osmolality_in_DescLoH))/water_in_DescLoH)
    osmoles_reabsorbed_AscLoH <- (osmolality_in_AscLoH - osmolality_out_AscLoH)*water_in_AscLoH
    Na_reabsorbed_AscLoH <- osmoles_reabsorbed_AscLoH/2
    Na_out_AscLoH <- max(0,Na_in_AscLoH - Na_reabsorbed_AscLoH)

    # Water, glucose, and urea are not reabsorbed along the ascending limb
    urea_out_AscLoH <- urea_in_AscLoH # urea secretion accounted for above
    glucose_out_AscLoH <- glucose_in_AscLoH
    water_out_AscLoH <- water_in_AscLoH

    osmoles_out_AscLoH <- osmolality_out_AscLoH*water_out_AscLoH

    Na_concentration_out_AscLoH <- Na_out_AscLoH/water_out_AscLoH
    glucose_concentration_out_AscLoH <- glucose_out_AscLoH/water_out_AscLoH
    urea_concentration_out_AscLoH <- urea_out_AscLoH/water_out_AscLoH

    LoH_reabs_fraction <- 1-Na_out_AscLoH/Na_in_AscLoH

    SN_macula_densa_Na_flow <- Na_out_AscLoH
    MD_Na_concentration <- Na_concentration_out_AscLoH
    TGF0_tubulo_glomerular_feedback <- 1 - s_tubulo_glomerular_feedback/2
    tubulo_glomerular_feedback_signal <- (TGF0_tubulo_glomerular_feedback + s_tubulo_glomerular_feedback / (1 + exp((md_na_concentration_setpoint - MD_Na_concentration)/ f_md_scale_tubulo_glomerular_feedback)))

    # Distal Convoluted Tubule #######################

    water_in_DCT <- water_out_AscLoH
    Na_in_DCT <- Na_out_AscLoH
    urea_in_DCT <- urea_out_AscLoH
    glucose_in_DCT <- glucose_out_AscLoH
    osmoles_in_DCT <- osmoles_out_AscLoH

    Na_concentration_in_DCT <- Na_concentration_out_AscLoH
    urea_concentration_in_DCT <- urea_concentration_out_AscLoH
    glucose_concentration_in_DCT <- glucose_concentration_out_AscLoH
    osmolality_in_DCT <- osmolality_out_AscLoH

    # Assume only sodium reabsorbed along DCT, no water, glucose, or urea reabsorption
    urea_out_DCT <- urea_in_DCT
    glucose_out_DCT <- glucose_in_DCT
    water_out_DCT <- water_in_DCT

    urea_concentration_out_DCT <- urea_out_DCT/water_out_DCT
    glucose_concentration_out_DCT <- glucose_out_DCT/water_out_DCT

    # Assume sodium reabsorption at a constant fraction of delivery
    R_dct <- -log(1-e_dct_sodreab)/tubule_length_distal_convoluted

    Na_out_DCT <- Na_in_DCT*exp(-R_dct*tubule_length_distal_convoluted)
    Na_concentration_out_DCT <- Na_out_DCT/water_out_DCT

    osmolality_out_DCT <- 2*Na_concentration_out_DCT + glucose_concentration_out_DescLoH + urea_concentration_in_AscLoH
    osmoles_out_DCT <- osmolality_out_DCT*water_out_DCT

    DCT_Na_reabs_fraction <- 1-Na_out_DCT/Na_in_DCT

    # Collecting Duct###############################

    water_in_CD <- water_out_DCT
    Na_in_CD <- Na_out_DCT
    urea_in_CD <- urea_out_DCT
    glucose_in_CD <- glucose_out_DCT

    osmoles_in_CD <- osmoles_out_DCT

    # Use this to turn off osmotic diuresis effect

    osmolality_in_CD <- osmoles_in_CD/water_in_CD

    Na_concentration_in_CD <- Na_concentration_out_DCT
    urea_concentration_in_CD <- urea_concentration_out_DCT
    glucose_concentration_in_CD <- glucose_concentration_out_DCT

    osmotic_diuresis_effect_cd <- 1-min(0.5,RUGE *glucose_diuresis_effect_cd)

    # Assume sodium reabsorbed, then water follows
    # Then urea reabsorbed at end
    # Then additional water reabsorbed following urea reabsorption

    excess_flow_effec_on_cd <- min(1,nom_water_in_cd/(water_in_CD-1.5e-9))

    # Assume sodium reabsorbed at fractional rate eta
    e_cd_sodreab_adj <- e_cd_sodreab*excess_flow_effec_on_cd
    R_cd <- -log(1-e_cd_sodreab_adj)/tubule_length_collecting_duct
    Na_reabsorbed_CD <- min(Na_in_CD*(1-exp(-R_cd*tubule_length_collecting_duct)),cd_na_reabs_threshold)
    Na_out_CD <- Na_in_CD-Na_reabsorbed_CD

    CD_Na_reabs_fraction <- 1-Na_out_CD/Na_in_CD

    vasopressin_perm_int <- 1+vasopressin_perm_scale/2

    ADH_water_permeability <- max(0,1+vasopressin_perm_scale*(normalized_vasopressin_concentration - 1))

    # Water reabsorption follows gradient but is regulated by ADH

    osmoles_out_CD <- osmoles_in_CD-2*(Na_in_CD - Na_out_CD)

    osmolality_out_CD_before_osmotic_reabsorption <- osmoles_out_CD/water_in_CD
    water_reabsorbed_CD <- min(water_in_CD, R_ET1_ETB_effect_on_CD_water*ADH_water_permeability*osmotic_diuresis_effect_cd*water_in_CD*(1-osmolality_out_CD_before_osmotic_reabsorption/osmolality_out_DescLoH))
    water_out_CD <- water_in_CD-water_reabsorbed_CD

    osmolality_out_CD_after_osmotic_reabsorption <- osmoles_out_CD/water_out_CD
    glucose_concentration_after_urea_reabsorption <- glucose_in_CD/water_out_CD

    urine_flow_rate <- water_out_CD*number_of_functional_tubules

    daily_urine_flow <- (urine_flow_rate * 60 * 24)

    Na_oral_absorption <- ka_na*Na_oral_depot # Allows fixing sodium intake to simulaton specific experimental designs. Normally set to zero.
    Na_intake <- na_intake_rate + Na_oral_absorption

    Na_excretion_via_urine <- Na_out_CD*number_of_functional_tubules
    Na_balance <- Na_intake - Na_excretion_via_urine
    water_balance <- daily_water_intake - daily_urine_flow

    plasma_osmolality <- glucose_concentration + 2*Na_concentration
    free_water_clearance <- urine_flow_rate*(1-osmolality_out_CD_after_osmotic_reabsorption/plasma_osmolality ) # L/min

    FENA <- Na_excretion_via_urine/filtered_Na_load

    PT_fractional_glucose_reabs <- (SN_filtered_glucose_load - glucose_pt_out_s3)/SN_filtered_glucose_load
    PT_fractional_Na_reabs <- (SN_filtered_Na_load - Na_pt_out_s3)/SN_filtered_Na_load
    PT_fractional_urea_reabs <- ( SN_filtered_urea_load - urea_out_s3)/SN_filtered_urea_load
    PT_fractional_water_reabs <- ((SNGFR_nL_min / 1000 / 1000000) - water_out_s3)/(SNGFR_nL_min / 1000 / 1000000)

    LoH_fractional_Na_reabs <- (Na_in_DescLoH - Na_out_AscLoH)/Na_in_DescLoH
    LoH_fractional_urea_reabs <- (urea_in_DescLoH-urea_out_AscLoH)/urea_in_DescLoH
    LoH_fractional_water_reabs <- (water_in_DescLoH - water_out_AscLoH)/water_in_DescLoH

    DCT_fractional_Na_reabs <- (Na_in_DCT - Na_out_DCT)/Na_in_DCT

    CD_fractional_Na_reabs <- (Na_in_CD - Na_out_CD)/Na_in_CD
    CD_OM_fractional_water_reabs <- (water_in_CD - water_out_CD)/water_in_CD

    # Renal Interstitial Hydrostatic pressure

    # RIHP can be approximated from Starling's equation for the peritubular capillaries
    # Flow out of the capillary = Kf_peritubular*(Peritubular pressure - RIHP - oncotic pressure difference)
    # Assume that any fluid reabsorbed reenters the capillary.
    # Therefore, RIHP = Peritubular Pressure - (oncotic pressure in peritubular capillary - interstitial oncotic pressure) + tubular reabsorption/KF
    # Peritubular pressure is assumed to equal postglomerular pressure

    # Oncotic pressure at the entrance to the peritubular circulation equals oncotic pressure at the exit of the glomerular
    Oncotic_pressure_peritubular_in <- Oncotic_pressure_out
    plasma_protein_concentration_peritubular_out <- (SNRBF_nl_min)*plasma_protein_concentration/(SNRBF_nl_min-urine_flow_rate*1e6*1000/number_of_functional_tubules)
    Oncotic_pressure_peritubular_out <- 1.629*plasma_protein_concentration_peritubular_out+0.2935*(plasma_protein_concentration_peritubular_out^2)
    oncotic_pressure_peritubular_avg <- (Oncotic_pressure_peritubular_in+Oncotic_pressure_peritubular_out)/2

    oncotic_pressure_peritubular_cap_Na <- 0
    oncotic_pressure_peritubular <- oncotic_pressure_peritubular_avg+oncotic_pressure_peritubular_cap_Na

    # The amount of fluid reabsorbed is the difference between the amount filtered and the amount excreted
    tubular_reabsorption <- GFR_ml_min/1000 - urine_flow_rate

    # Renal Interstitial Hydrostatic Pressure

    # Renal interstitial-capillary filtration
    Renal_plasma_amount<- 2.5 * risf_nom*0.01 # plasma amount in renal interstitium   # Plasma protein concentration = 7
    RISF_plasma_protein_concentration <- Renal_plasma_amount / (RISF*0.01)
    interstitial_oncotic_pressure <- 1.629*RISF_plasma_protein_concentration+0.2935*(RISF_plasma_protein_concentration^2)
    RIHP <- RISF/c_risf

    # As glomeruli are lost, assume the downstream peritubular surface area is also lost.
    renal_capillary_filtration <- nom_peritubular_cap_kf*(1-disease_effect_losing_glomeruli)*(RIHP - ((postglomerular_pressure + renal_venous_pressure)/2) - (interstitial_oncotic_pressure -oncotic_pressure_peritubular))

    # Tubular Pressure #####################

    # See written documentation for derivation of the equations below
    # flow rates expressed in m3/min, rather than L/min

    mmHg_Nperm2_conv <- 133.32
    Pc_pt_s1 <- pc_pt_s1_mmhg*mmHg_Nperm2_conv
    Pc_pt_s2 <- pc_pt_s2_mmhg*mmHg_Nperm2_conv
    Pc_pt_s3 <- pc_pt_s3_mmhg*mmHg_Nperm2_conv
    Pc_lh_des <- pc_lh_des_mmhg*mmHg_Nperm2_conv
    Pc_lh_asc <- pc_lh_asc_mmhg*mmHg_Nperm2_conv
    Pc_dt <- pc_dt_mmhg*mmHg_Nperm2_conv
    Pc_cd <- pc_cd_mmhg*mmHg_Nperm2_conv
    P_interstitial <- (RIHP + 0.35)*mmHg_Nperm2_conv

    B1 <- (4*tubular_compliance+1)*128*viscosity_tubular_fluid/pi
    mean_cd_water_flow <- (water_in_CD-water_out_CD)/2
    B2_cd <- (Pc_cd^(4*tubular_compliance))/(dc_cd^4)
    P_in_cd <- (0^(4*tubular_compliance+1)+B1*B2_cd*(mean_cd_water_flow/1e3)*tubule_length_collecting_duct)^(1/(4*tubular_compliance+1))
    P_in_cd_mmHg <- (P_in_cd+P_interstitial)/mmHg_Nperm2_conv

    # DCT
    B2_dt <- (Pc_dt^(4*tubular_compliance))/(dc_dt^4)
    P_in_dt <- (P_in_cd^(4*tubular_compliance+1)+B1*B2_dt*(water_in_DCT/1e3)*tubule_length_distal_convoluted)^(1/(4*tubular_compliance+1))
    P_in_dt_mmHg <- (P_in_dt+P_interstitial)/mmHg_Nperm2_conv

    # Asc LoH
    B2_lh_asc <- (Pc_lh_asc^(4*tubular_compliance))/(dc_lh^4)
    P_in_lh_asc <- (P_in_dt^(4*tubular_compliance+1)+B1*B2_lh_asc*(water_in_AscLoH/1e3)*l_lh_asc)^(1/(4*tubular_compliance+1))
    P_in_lh_asc_mmHg <- (P_in_lh_asc+P_interstitial)/mmHg_Nperm2_conv

    # Desc LoH
    A_lh_des <- effective_AscLoH_Reab_Rate/(water_in_DescLoH*osmolality_in_DescLoH)
    B2_lh_des <- (Pc_lh_des^(4*tubular_compliance))*(water_in_DescLoH/1e3)/((dc_lh^4)*A_lh_des)
    P_in_lh_des <- (P_in_lh_asc^(4*tubular_compliance+1)+B1*B2_lh_des*(1-exp(-A_lh_des*l_lh_des)))^(1/(4*tubular_compliance+1))
    P_in_lh_des_mmHg <- (P_in_lh_des+P_interstitial)/mmHg_Nperm2_conv

    # Treat urea as if reabsorbed linearly along whole length of PT
    Rurea <- (SN_filtered_urea_load - urea_out_s3)/(L_pt_s1+L_pt_s2+L_pt_s3)
    urea_in_s2 <- SN_filtered_urea_load - Rurea*L_pt_s1
    urea_in_s3 <- SN_filtered_urea_load - Rurea*(L_pt_s1+L_pt_s2)
    A_na <- Na_reabs_per_unit_length

    flow_integral_s3 <- 2*(Na_pt_out_s2/A_na)*(1-exp(-A_na*L_pt_s3)) - (3/2)*glucose_pt_out_s2*L_pt_s3^2 + urea_in_s3*L_pt_s3 - (1/2)*Rurea*(L_pt_s3^2)
    flow_integral_s2 <- 2*(Na_pt_out_s1/A_na)*(1-exp(-A_na*L_pt_s2)) - (1/2)*glucose_pt_out_s1*L_pt_s2^2 + urea_in_s2*L_pt_s2 - (1/2)*Rurea*(L_pt_s2^2)
    flow_integral_s1 <- 2*(SN_filtered_Na_load/A_na)*(1-exp(-A_na*L_pt_s1)) - (1/2)*SN_filtered_glucose_load*L_pt_s1^2 + SN_filtered_urea_load*L_pt_s1 - (1/2)*Rurea*(L_pt_s1^2)

    # S3 segment
    B2_pt_s3 <- (Pc_pt_s3^(4*tubular_compliance))/(Dc_pt^4)
    B3_pt_s3 <- (water_out_s2/1e3)/osmoles_out_s2
    P_in_pt_s3<- (P_in_lh_des^(4*tubular_compliance+1)+B1*B2_pt_s3*B3_pt_s3*flow_integral_s3)^(1/(4*tubular_compliance+1))
    P_in_pt_s3_mmHg <- (P_in_pt_s3+P_interstitial)/mmHg_Nperm2_conv

    B2_pt_s2 <- (Pc_pt_s3^(4*tubular_compliance))/(Dc_pt^4)
    B3_pt_s2 <- (water_out_s1/1e3)/osmoles_out_s1
    P_in_pt_s2<- (P_in_pt_s3^(4*tubular_compliance+1)+B1*B2_pt_s2*B3_pt_s2*flow_integral_s2)^(1/(4*tubular_compliance+1))
    P_in_pt_s2_mmHg <- (P_in_pt_s2+P_interstitial)/mmHg_Nperm2_conv

    B2_pt_s1 <- (Pc_pt_s1^(4*tubular_compliance))/(Dc_pt^4)
    B3_pt_s1 <- (SNGFR_nL_min / 1e12)/(2*SN_filtered_Na_load+SN_filtered_glucose_load+ SN_filtered_urea_load)
    P_in_pt_s1<- (P_in_pt_s2^(4*tubular_compliance+1)+B1*B2_pt_s1*B3_pt_s1*flow_integral_s1)^(1/(4*tubular_compliance+1))
    P_in_pt_s1_mmHg <- (P_in_pt_s1+P_interstitial)/mmHg_Nperm2_conv

    ISF <- interstitial_fluid_volume

    # Renal Oxygenation ##############################

      hemoglobin_concentration <- hemoglobin_amount / (blood_volume_L * dl_per_l)

    # Oxygen concentration in ml O2 / 100 ml (well-established empirical relationship)
      arterial_oxygen_concentration_ml <- hemoglobin_concentration*1.36 * sao2 + 0.0031*pao2

    # Oxygen concentration converted to mols/L    PV = nRT

      PT_oxygen_delivery <- renal_blood_flow_L_min*(arterial_oxygen_concentration_ml*10) # ml O2/min

      peritubular_oxygen_conc <- peritubular_oxygen/(pt_capillary_volume*number_of_functional_tubules/baseline_nephrons)

      PT_oxygen_out <- renal_blood_flow_L_min*peritubular_oxygen_conc

      oxygen_consumption_rate <- number_of_functional_tubules*((SN_filtered_Na_load - Na_pt_out_s3)/pt_na_oxygen_ratio +
      (Na_pt_out_s3 - Na_out_AscLoH)/loh_na_oxygen_ratio +
      (Na_out_AscLoH - Na_out_CD)/dct_cd_na_oxygen_ratio)

    # Renal Disease Progression #######################################

    age_sclerosis_effect <- 1/t_age_sclerosis
    pressure_glomerulosis_effect <- GPdiff/t_pressure_glomerulosclerosis
    IgA_sclerosis_effect <- iga_on/t_iga_sclerosis
    FSGS_sclerosis_effect <- fsgs_on/t_fsgs_sclerosis
    glomerulosclerosis_factors <- pressure_glomerulosis_effect+age_sclerosis_effect + FSGS_sclerosis_effect + IgA_sclerosis_effect

    FSGS_nephron_loss_effect <- fsgs_on/t_fsgs_nephronloss
    age_fibrosis_effect <- 1/t_age_fibrosis
    albumin_fibrosis_effect <- max(0, SN_albumin_excretion_rate*1.5e6*24*60 - 30)/t_albumin_fibrosis
    PT_overload_fibrosis_effect <- max(0,normalized_PT_reabsorption_density-pt_overload_threshold)/t_pt_overload_fibrosis
    tubulointerstitial_fibrosis_factors <- albumin_fibrosis_effect+age_fibrosis_effect + FSGS_nephron_loss_effect + PT_overload_fibrosis_effect

    # Rate at which Kf (average single nephron permeability and surface area) decreases
    glomerulosclerosis_rate <- (1-disease_effects_decreasing_Kf)*glomerulosclerosis_factors

    # Rate at which glomerulosclerosis results in full glomerulus loss
    glomerulosclerosis_glomeruli_loss_rate <- (1-disease_effect_losing_glomeruli)*coef_glomeruli_loss_glomerulosclerosis*glomerulosclerosis_factors

    tubular_fibrosis_tubule_loss_rate   <- (1-disease_effect_on_nephrons)*(tubulointerstitial_fibrosis_factors)

    # All fully sclerotic glomeruli are assumed to result in full nephron loss (functionally, if not histologically) because
    # there is no filtrate to be reabsorbed
    glomerulosclerosis_tubule_loss_rate <- glomerulosclerosis_glomeruli_loss_rate

    # beta_tf_nl - fraction of glomerili that are lost when tubule is lost. Glomerili may remain open but  atubular
    # In this case, blood flows through them but no filtration occurs.
    tubular_fibrosis_to_glomeruli_loss_rate <- coef_glomeruli_loss_tubular_fibrosis*tubular_fibrosis_tubule_loss_rate

    tubule_loss_rate <- max(tubular_fibrosis_tubule_loss_rate, glomerulosclerosis_tubule_loss_rate) +
                      0.25*min(tubular_fibrosis_tubule_loss_rate, glomerulosclerosis_tubule_loss_rate)

    glomeruli_loss_rate <- max(glomerulosclerosis_glomeruli_loss_rate,tubular_fibrosis_to_glomeruli_loss_rate) +
                          0.25*min(glomerulosclerosis_glomeruli_loss_rate,tubular_fibrosis_to_glomeruli_loss_rate)

    # Aldosterone and Renin Secretion

    # Aldosterone is secreted in response to AT1-bound AngII and changes in potassium or sodium concentration
    # Potassium concentration is treated as a constant for now
    # Empirircal relationship for Karaaslan 2005

    AT1_aldo_int <- 1 - at1_aldo_slope*nominal_equilibrium_at1_angii_bound
    AngII_effect_on_aldo <- AT1_aldo_int + at1_aldo_slope*AT1_AngII_bound
    N_als <- (k_na_ratio_effect_on_aldo * AngII_effect_on_aldo )

    # The equation below contains a number of drugs - this doesn't represent drug interactions. Only one of them is tested at a time, the others are set to zero.
    # This is only for convenience to use in shiny app or run the code without making modification when testing each drug individually from runCVRsim
    # - the drug interactions should be treated more carefully.

    ACEI_effect_on_ACE_activity <- (1 - pct_target_inhibition_enalapril_acei - pct_target_inhibition_ramipril_acei)

    # The same holds for the equation below
    ARB_effect_on_AT1_binding <- (1 - pct_target_inhibition_valsatran_arb_320mg - pct_target_inhibition_valsatran_arb_160mg
    - pct_target_inhibition_losartan_arb_100mg
    - pct_target_inhibition_irbesartan_arb_150mg
    - pct_target_inhibition_irbesartan_arb_300mg
    - pct_target_inhibition_candesartan_arb_4mg
    - pct_target_inhibition_candesartan_arb_8mg
    - pct_target_inhibition_candesartan_arb)

    DRI_effect_on_PRA <- 1 - pct_target_inhibition_aliskiren_150mg - pct_target_inhibition_aliskiren_300mg - pct_target_inhibition_aliskiren_600mg

    # Renin is secreted in response to decreases in AT1-bound AngII, decreases in MD sodium flow, or increases in RSNA
    # RSNA effect on renin secretion
    rsna_renin_intercept <- 1-rsna_renin_slope
    rnsa_effect_on_renin_secretion <-  rsna_renin_slope * renal_sympathetic_nerve_activity + rsna_renin_intercept

    # Macula Densa Sodium flow effect on renin secretion
    # This relationship is known to be non-linear, and md_renin_tau can be calibrated based on data on changes in renin as a functoin of sodium intake
    # e.g. Isaksson 2014
    md_effect_on_renin_secretion <- md_renin_a*exp(-md_renin_tau*(SN_macula_densa_Na_flow_delayed*baseline_nephrons - nom_loh_na_outflow))

    # AT1-bound AngII feedback on renin secretion
    AT1_AngII_bound_effect_on_PRA <- (10 ^ (at1_prc_slope * log10(AT1_AngII_bound / nominal_equilibrium_at1_angii_bound) + at1_prc_yint))

    plasma_renin_activity <- concentration_to_renin_activity_conversion_plasma* plasma_renin_concentration*DRI_effect_on_PRA
    renin_secretion_rate <- (log(2)/renin_half_life)*nominal_equilibrium_prc*AT1_AngII_bound_effect_on_PRA*md_effect_on_renin_secretion*rnsa_effect_on_renin_secretion*hctz_effect_on_renin_secretion*renin_hyperactivity
    renin_degradation_rate <- log(2)/renin_half_life
    AngI_degradation_rate <- log(2)/angi_half_life
    AngII_degradation_rate <- log(2)/angii_half_life
    AT1_AngII_bound_degradation_rate <-  log(2)/at1_angii_bound_half_life
    AT2_AngII_bound_degradation_rate <- log(2)/at2_angii_bound_half_life
    ACE_activity <- nominal_ace_activity*ACEI_effect_on_ACE_activity
    chymase_activity <- nominal_chymase_activity
    AT1_receptor_binding_rate <- nominal_at1_receptor_binding_rate*ARB_effect_on_AT1_binding
    AT2_receptor_binding_rate <- nominal_at2_receptor_binding_rate

    DRI_central_conc <- DRI_central/dri_vc
    d/dt(DRI_depot)   <- -dri_ka*DRI_depot
    d/dt(DRI_central) <- dri_ka*DRI_depot - (vmax_elimination_aliskiren/(km_elimination_aliskiren*dri_vc + DRI_central))*DRI_central + dri_k21*DRI_periph -(vmax_distribution_aliskiren/(km_distribution_aliskiren*dri_vc + DRI_central))*DRI_central
    d/dt(DRI_periph)  <- (vmax_distribution_aliskiren/(km_distribution_aliskiren*dri_vc + DRI_central))*DRI_central - dri_k21*DRI_periph
    d/dt(DRI_eff)  <- dri_kdel*(DRI_central_conc-DRI_eff)

    d/dt(AngI) <- plasma_renin_activity - (AngI) * (chymase_activity + ACE_activity) - (AngI) * AngI_degradation_rate
    d/dt(AngII) <- AngI * (chymase_activity + ACE_activity) - AngII * AngII_degradation_rate - AngII*AT1_receptor_binding_rate - AngII* (AT2_receptor_binding_rate)
    d/dt(AT1_AngII_bound) <- AngII * (AT1_receptor_binding_rate) - AT1_AngII_bound_degradation_rate*AT1_AngII_bound
    d/dt(AT2_AngII_bound) <- AngII * (AT2_receptor_binding_rate) - AT2_AngII_bound_degradation_rate*AT2_AngII_bound
    d/dt(plasma_renin_concentration) <- renin_secretion_rate - plasma_renin_concentration * renin_degradation_rate

    # Change in interstitial fluid volume over time is determined by the different between water intake and urine outflow
    d/dt(blood_volume_L) <- water_intake - urine_flow_rate - blood_interstitium_flux
    d/dt(interstitial_fluid_volume) <- blood_interstitium_flux - interstitial_intracellular_flux
    d/dt(intracellular_fluid_volume) <- interstitial_intracellular_flux

    # Change in total body sodium over time is determined by the different between sodium intake and excretion
    d/dt(sodium_amount) <- Na_intake -  Na_excretion_via_urine  + q_sodium_interstitial*(IF_Na_concentration - Na_concentration)
    d/dt(IF_sodium_amount) <- q_sodium_interstitial*(Na_concentration - IF_Na_concentration) - sodium_storate_rate

    d/dt(stored_sodium) <- sodium_storate_rate

    # These equations serve only to delay the input variable by one timestep. This allows the previous value of the input variable to be used in an equation that appears
    # in the code before the input variable was defined
    d/dt(tubulo_glomerular_feedback_effect) <- c_tgf * (tubulo_glomerular_feedback_signal-tubulo_glomerular_feedback_effect)
    d/dt(normalized_aldosterone_level) <-  c_aldo_secretion * (N_als-normalized_aldosterone_level)
    d/dt(preafferent_pressure_autoreg_signal) <- 500*(preafferent_pressure_autoreg_function - preafferent_pressure_autoreg_signal)
    d/dt(glomerular_pressure_autoreg_signal) <- 500*(glomerular_pressure_autoreg_function - glomerular_pressure_autoreg_signal)
    d/dt(F_out_dt_delay) <- 0
    d/dt(cardiac_output_delayed) <- c_cardiac_output_delayed*(cardiac_output - cardiac_output_delayed)

    d/dt(MAP_delayed) <- c_map_delay*(mean_arterial_pressure_MAP - MAP_delayed)
    d/dt(MAP_setpoint) <- map_reset_rate*(mean_arterial_pressure_MAP - MAP_setpoint)
    d/dt(RAP_setpoint) <- rap_reset_rate*(right_atrial_pressure_delayed - RAP_setpoint)

    # Error signals for PI controllers of cardiac output and sodium concentration
    d/dt(CO_error) <- c_co_error*(cardiac_output-co_nom)
    d/dt(Na_concentration_error) <- c_na_error*(Na_concentration - ref_na_concentration)

    # This equation allows a delay between the secretion of vasopression and its effect on water intake and tubular water reabsorption
    d/dt(normalized_vasopressin_concentration_delayed)<- c_vasopressin_delay*(normalized_vasopressin_concentration - normalized_vasopressin_concentration_delayed)

    # TGF resetting. If C_tgf_reset = 0, no TGF resetting occurs. If it is greater than zero, the setpoint will change over time and will eventually
    # come to equal the ambient MD sodium flow rate.
    d/dt(F0_TGF) <- c_tgf_reset*(SN_macula_densa_Na_flow*baseline_nephrons - F0_TGF)

    # As above, these equations allow a variable to be used in equations that appear in the code before the variable was first defined.
    d/dt(P_bowmans) <- c_p_bowmans*(P_in_pt_s1_mmHg - P_bowmans)
    d/dt(oncotic_pressure_difference) <- c_p_oncotic*(oncotic_pressure_avg - oncotic_pressure_difference)
    d/dt(renal_blood_flow_L_min_delayed)<-c_rbf*(renal_blood_flow_L_min - renal_blood_flow_L_min_delayed)
    d/dt(renal_interstitial_hydrostatic_pressure) <- c_rihp*(RIHP - renal_interstitial_hydrostatic_pressure)
    d/dt(SN_macula_densa_Na_flow_delayed) <- c_md_flow*( SN_macula_densa_Na_flow - SN_macula_densa_Na_flow_delayed)
    d/dt(rsna_delayed) <- c_rsna*(renal_sympathetic_nerve_activity - rsna_delayed)
    d/dt(rsna_delayed2) <- c_rsna2*(renal_sympathetic_nerve_activity - rsna_delayed2)

    # Disease effects (turned off by default)
    # Glomerular hypertrophy
    d/dt(disease_effects_increasing_Kf) <- GP_effect_increasing_Kf
    # Loss of CD pressure natriuresis response over time
    d/dt(disease_effects_decreasing_CD_PN) <- cd_pn_loss_rate
    # Tubular hypertrophy
    d/dt(tubular_length_increase) <- PT_Na_reabs_effect_increasing_tubular_length
    d/dt(tubular_diameter_increase) <- PT_Na_reabs_effect_increasing_tubular_diameter

    d/dt(water_out_s1_delayed) <- c_pt_water*(water_out_s1 - water_out_s1_delayed)
    d/dt(water_out_s2_delayed) <- c_pt_water*(water_out_s2 - water_out_s2_delayed)
    d/dt(water_out_s3_delayed) <- c_pt_water*(water_out_s3 - water_out_s3_delayed)
    d/dt(reabsorbed_urea_cd_delayed) <- 0

    # Urinary glucose excretion
    d/dt(UGE) <- RUGE

    # Serum Creatinine
    d/dt(serum_creatinine) <- creatinine_synthesis_rate - creatinine_excretion_rate
    d/dt(cumNaExcretion) <- Na_excretion_via_urine
    d/dt(cumWaterExcretion) <- urine_flow_rate
    d/dt(cumCreatinineExcretion) <- creatinine_excretion_rate
    d/dt(RTg_compensation) <- excess_glucose_increasing_RTg
    d/dt(SGLT2_inhibition_delayed) <- c_sglt2_delay*(sglt2_inhibition - SGLT2_inhibition_delayed)
    d/dt(SGLT2_glucose_reabsorption_delayed) <- c_ruge*(SGLT2_glucose_reabsorption - SGLT2_glucose_reabsorption_delayed)
    d/dt(SGLT2_inhibition_glucose_effect_delayed) <- c_sglt2i_glucose_delay*(sglt2_inhibition - SGLT2_inhibition_glucose_effect_delayed)

    d/dt(disease_effect_on_nephrons) <- tubule_loss_rate
    d/dt(disease_effects_decreasing_Kf) <- glomerulosclerosis_rate
    d/dt(disease_effect_on_seiving) <- IgA_effect_on_Seiving + FSGS_effect_on_Seiving
    d/dt(peritubular_oxygen) <-  (PT_oxygen_delivery - oxygen_consumption_rate - PT_oxygen_out)
    d/dt(disease_effect_losing_glomeruli) <-  glomeruli_loss_rate

    d/dt(RISF) <- tubular_reabsorption - renal_capillary_filtration
    d/dt(right_atrial_pressure_delayed) <- c_rap*(right_atrial_pressure - right_atrial_pressure_delayed)
    d/dt(ANP_delayed) <- c_anp*(ANP_concentration - ANP_delayed)

    # #Radiolabeled ET-1
    d/dt(BigET_amt) <-

    # Production of bigET
        biget_prod_rate -

    # Conversion to ET1
        ET1_production_from_BIGET

    d/dt(ET1_peri_amt_total)<-

    # production from bigET:
        ET1_production_from_BIGET +

    # ET1 transfer between cent and peri:
         ET1_distribution -

    # Internalization and clearance through receptor binding
        ET1_ETB_internalization_peri - ET1_ETA_internalization_peri

    d/dt(ET1_cent_amt_total)<-

    # ET1_infusion_rate_cent +

    # ET1 transfer between cent and peri:
        - ET1_distribution -

    # Internalization and clearance through receptor binding
        ET1_ETB_internalization_cent - ET1_ETA_internalization_cent

    # Radiolabeled ET-1
    d/dt(ET1_cent_labeled_amt_total) <- 0

    # # ET1 transfer between cent and peri:
    # Q_ET1_pc*ET1_peri_labeled - Q_ET1_cp*ET1_cent_labeled -
    # #Internalization and clearance through receptor binding
    # ET1_ETB_internalization_cent_labeled - ET1_ETA_internalization_cent_labeled
    d/dt(ET1_peri_labeled_amt_total) <-  0
    # # ET1 transfer between cent and peri:
    # #Internalization and clearance through receptor binding
    # ET1_ETB_internalization_peri_labeled - ET1_ETA_internalization_peri_labeled

    d/dt(I_peri) <- c_ib_peri*(I - I_peri)

    d/dt(Na_oral_depot) <- -ka_na*Na_oral_depot
    d/dt(water_oral_depot) <- -ka_water*water_oral_depot
    d/dt(R_ET1_ETB_effect_on_aff) <- kin_et1_etb*(ET1_ETB_effect_on_aff) - kout_et1_etb*R_ET1_ETB_effect_on_aff
    d/dt(R_ET1_ETB_effect_on_eff) <- kin_et1_etb*(ET1_ETB_effect_on_eff) - kout_et1_etb*R_ET1_ETB_effect_on_eff
    d/dt(R_ET1_ETA_effect_on_aff) <- kin_et1_eta*(ET1_ETA_effect_on_aff) - kout_et1_eta*R_ET1_ETA_effect_on_aff
    d/dt(R_ET1_ETA_effect_on_preaff) <- kin_et1_eta*(ET1_ETA_effect_on_preaff) - kout_et1_eta*R_ET1_ETA_effect_on_preaff
    d/dt(R_ET1_ETA_effect_on_eff) <- kin_et1_eta*(ET1_ETA_effect_on_eff) - kout_et1_eta*R_ET1_ETA_effect_on_eff
    d/dt(R_ET1_ETA_cent_on_SVR) <- kin_et1_eta*(ET1_ETA_cent_on_SVR) - kout_et1_eta*R_ET1_ETA_cent_on_SVR
    d/dt(R_ET1_ETB_cent_on_SVR) <- kin_et1_etb*(ET1_ETB_cent_on_SVR) - kout_et1_etb*R_ET1_ETB_cent_on_SVR
    d/dt(R_ET1_ETA_cent_on_venous_capacity)  <- kin_et1_eta*(ET1_ETA_cent_on_venous_capacity) - kout_et1_eta*R_ET1_ETA_cent_on_venous_capacity
    d/dt(R_ET1_ETA_cent_on_venous_resistance)  <- kin_et1_eta*(ET1_ETA_cent_on_venous_resistance) - kout_et1_eta*R_ET1_ETA_cent_on_venous_resistance
    d/dt(R_ET1_ETA_cent_on_venous_compliance)  <- 0
    d/dt(R_ET1_ETB_effect_on_CD) <- kin_et1_etb_peri*(ET1_ETB_effect_on_CD) - kout_et1_etb_peri*R_ET1_ETB_effect_on_CD
    d/dt(R_ET1_ETB_effect_on_CD_water) <- kin_et1_etb_peri*(ET1_ETB_effect_on_CD_water) - kout_et1_etb_peri*R_ET1_ETB_effect_on_CD_water
    d/dt(R_ET1_ETA_effect_on_PT) <- kin_et1_eta*(ET1_ETA_effect_on_PT) - kout_et1_eta*R_ET1_ETA_effect_on_PT
  })
}
