Asaumi_2019_repaglinide_rifampicin_pbpk <- function() {
  description <- paste(
    "PBPK (five-unit tandem liver, extended clearance concept, segregated-flow",
    "intestine for rifampicin; Napp). Rifampicin-repaglinide drug-drug",
    "interaction in healthy adults. The rifampicin perpetrator model (saturable",
    "OATP1B uptake, UGT autoinduction) is coupled to a repaglinide victim model",
    "with enterohepatic circulation; rifampicin competitively inhibits OATP1B",
    "uptake (in vivo Ki,u 0.17 uM) and induces OATP1B (Emax 2.32), CYP2C8",
    "(Emax 2.55) and CYP3A (Emax 4.57) by turnover models (EC50,u 0.0639 uM).",
    "Repaglinide hepatic metabolism is 80.5% CYP2C8 and 19.5% CYP3A. Predicts the",
    "net inhibition (single dose) and induction (repeated dosing) AUC ratios.",
    "Victim beta fixed at 0.2 (0.5 / 0.8 sets in the file comments).",
    "Deterministic: no IIV or residual error published."
  )
  reference <- paste(
    "Asaumi R, Menzel K, Lee W, Nunoya K, Imawaka H, Kusuhara H, Sugiyama Y.",
    "Expanded Physiologically-Based Pharmacokinetic Model of Rifampicin for",
    "Predicting Interactions With Drugs and an Endogenous Biomarker via Complex",
    "Mechanisms Including Organic Anion Transporting Polypeptide 1B Induction.",
    "CPT Pharmacometrics Syst Pharmacol. 2019;8:845.",
    "doi:10.1002/psp4.12457 (PMC6875706).",
    "Model code, ODEs and Tables S1-S4 are the paper's Supporting Information",
    "(PSP4-8-845-s003..s008).",
    ""
  )
  vignette <- "Asaumi_2019_rifampicin_ddi_pbpk"

  # State names follow the sibling Sugiyama-laboratory PBPK models
  # (Toshimoto_2017_irinotecan_pbpk.R, Tsuchitani_2024_telmisartan_pbpk.R):
  # `is_liver<n>` = hepatic extracellular (sinusoidal) unit n,
  # `int_liver<n>` = hepatocyte unit n of the five-unit tandem liver,
  # `serosa` = gut serosa, `intestine_ent` / `intestine_muc` = enterocyte /
  # mucosal blood of the segregated-flow intestine, `ehc<n>` = biliary
  # transit chain. The victim drug carries the bare names and rifampicin
  # the registered `_rif` suffix. The induction states hold relative
  # enzyme / transporter amounts per hepatocyte unit (`<enzyme>_liver<n>`)
  # or in the enterocyte (`<enzyme>_gut`); none is registered, so all are
  # declared paper-specific.
  paper_specific_compartments <- c(
    "is_liver1",
    "is_liver2",
    "is_liver3",
    "is_liver4",
    "is_liver5",
    "int_liver1",
    "int_liver2",
    "int_liver3",
    "int_liver4",
    "int_liver5",
    "ehc1",
    "ehc2",
    "ehc3",
    "is_liver1_rif",
    "is_liver2_rif",
    "is_liver3_rif",
    "is_liver4_rif",
    "is_liver5_rif",
    "int_liver1_rif",
    "int_liver2_rif",
    "int_liver3_rif",
    "int_liver4_rif",
    "int_liver5_rif",
    "serosa_rif",
    "intestine_ent_rif",
    "intestine_muc_rif",
    "enzyme_ugt_liver1",
    "enzyme_ugt_liver2",
    "enzyme_ugt_liver3",
    "enzyme_ugt_liver4",
    "enzyme_ugt_liver5",
    "enzyme_ugt_gut",
    "enzyme_3a4_liver1",
    "enzyme_3a4_liver2",
    "enzyme_3a4_liver3",
    "enzyme_3a4_liver4",
    "enzyme_3a4_liver5",
    "enzyme_3a4_gut",
    "enzyme_2c8_liver1",
    "enzyme_2c8_liver2",
    "enzyme_2c8_liver3",
    "enzyme_2c8_liver4",
    "enzyme_2c8_liver5",
    "oatp1b_liver1",
    "oatp1b_liver2",
    "oatp1b_liver3",
    "oatp1b_liver4",
    "oatp1b_liver5"
  )
  paper_specific_parameters <- c("fg_rif", "f_oatp1b", "ratio_passive_diffusion_influx_efflux")

  # Rifampicin: doses in umol (MW 822.94 g/mol, 600 mg = 729 umol), states
  # in umol/L. Repaglinide: doses in ug, states in ug/L = ng/mL.
  units <- list(
    time = "h",
    dosing = "umol (rifampicin); ug (repaglinide)",
    concentration = "ng/mL (Cc, repaglinide); umol/L (Cc_rif)"
  )
  dosing <- c("central_rif", "gut_lumen_rif", "gut_lumen")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Every blood flow, tissue volume and clearance of Table S1A / Table 1",
        "is per kg and is multiplied by WT, exactly as the Supplementary Model",
        "Code multiplies by BW. Table S1 footnote: body weight 'was in",
        "accordance with the original reported value or assumed to be 70 kg'."
      ),
      source_name = "BW"
    )
  )

  compartmentData <- list(
    central = list(analyte = "repaglinide", units = "ng/mL", specimen = "whole blood", verified = TRUE),
    is_liver1 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    is_liver2 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    is_liver3 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    is_liver4 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    is_liver5 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    int_liver1 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    int_liver2 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    int_liver3 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    int_liver4 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    int_liver5 = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "repaglinide", units = "ng/mL", specimen = "tissue", verified = TRUE),
    ehc1 = list(analyte = "repaglinide", units = "ug", specimen = "bile", verified = TRUE),
    ehc2 = list(analyte = "repaglinide", units = "ug", specimen = "bile", verified = TRUE),
    ehc3 = list(analyte = "repaglinide", units = "ug", specimen = "bile", verified = TRUE),
    gut_lumen = list(analyte = "repaglinide", units = "ug", specimen = "administration site", verified = TRUE),
    central_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "whole blood", verified = TRUE),
    is_liver1_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    is_liver2_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    is_liver3_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    is_liver4_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    is_liver5_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    int_liver1_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    int_liver2_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    int_liver3_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    int_liver4_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    int_liver5_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    serosa_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    muscle_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    skin_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    adipose_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    gut_lumen_rif = list(analyte = "rifampicin", units = "umol", specimen = "administration site", verified = TRUE),
    intestine_ent_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "tissue", verified = TRUE),
    intestine_muc_rif = list(analyte = "rifampicin", units = "umol/L", specimen = "whole blood", verified = TRUE),
    enzyme_ugt_liver1 = list(
      analyte = "UGT relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_ugt_liver2 = list(
      analyte = "UGT relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_ugt_liver3 = list(
      analyte = "UGT relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_ugt_liver4 = list(
      analyte = "UGT relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_ugt_liver5 = list(
      analyte = "UGT relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_ugt_gut = list(
      analyte = "UGT relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_liver1 = list(
      analyte = "CYP3A4 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_liver2 = list(
      analyte = "CYP3A4 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_liver3 = list(
      analyte = "CYP3A4 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_liver4 = list(
      analyte = "CYP3A4 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_liver5 = list(
      analyte = "CYP3A4 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_gut = list(
      analyte = "CYP3A4 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_2c8_liver1 = list(
      analyte = "CYP2C8 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_2c8_liver2 = list(
      analyte = "CYP2C8 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_2c8_liver3 = list(
      analyte = "CYP2C8 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_2c8_liver4 = list(
      analyte = "CYP2C8 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_2c8_liver5 = list(
      analyte = "CYP2C8 relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    oatp1b_liver1 = list(
      analyte = "OATP1B relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    oatp1b_liver2 = list(
      analyte = "OATP1B relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    oatp1b_liver3 = list(
      analyte = "OATP1B relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    oatp1b_liver4 = list(
      analyte = "OATP1B relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    ),
    oatp1b_liver5 = list(
      analyte = "OATP1B relative amount (induced / control)",
      units = "fraction",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy volunteers",
    weight_median = "70 kg (assumed; Table S1 footnote)",
    dose_range = "rifampicin 600 mg PO single or once daily for 5-7 days; repaglinide 50 ug-4 mg single PO",
    notes = paste(
      "Clinical DDI data from the literature (Kim 2016, Yoshikado 2017, Bidstrup",
      "2004, Hatorp 2003, Niemi 2000); mean profiles / AUC ratios of healthy",
      "volunteers. The enterocyte CYP3A state is integrated, as in the",
      "Supplementary Model Code, but does not act on repaglinide (FaFg = 1)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Physiological constants -- Supplementary Table S1A (per kg body
    # weight; multiplied by WT in model()). Identical in all five programs
    # of the Supplementary Model Code.
    # ------------------------------------------------------------------
    q_liver <- fixed(1.24)
    label("Hepatic blood flow (L/h/kg)") # Table S1A Liver 1.24; code Qh = 1.24 * BW
    q_muscle <- fixed(0.642)
    label("Muscle blood flow (L/h/kg)") # Table S1A Muscle 0.642; code Qm
    q_skin <- fixed(0.257)
    label("Skin blood flow (L/h/kg)") # Table S1A Skin 0.257; code Qs
    q_adipose <- fixed(0.223)
    label("Adipose blood flow (L/h/kg)") # Table S1A Adipose 0.223; code Qa
    q_serosa <- fixed(0.274)
    label("Intestinal serosa blood flow (L/h/kg)") # Table S1A Serosa 0.274; code Qser
    q_villi <- fixed(0.257)
    label("Intestinal mucosal (villous) blood flow (L/h/kg)") # Table S1A Mucosal blood 0.257; code Qvilli
    v_blood <- fixed(0.0743)
    label("Blood (central) volume (L/kg)") # Table S1A Blood 0.0743; code Vb = 0.0743 * BW
    v_hepatocyte <- fixed(0.0174)
    label("Hepatocyte volume, all five units (L/kg)") # Table S1A Hepatocytes 0.0174; code Vh
    v_liver_extracellular <- fixed(0.0067)
    label("Hepatic extracellular volume, all five units (L/kg)") # Table S1A Hepatic extracellular space 0.0067; code Vi
    v_muscle <- fixed(0.429)
    label("Muscle volume (L/kg)") # Table S1A Muscle 0.429; code Vm
    v_skin <- fixed(0.111)
    label("Skin volume (L/kg)") # Table S1A Skin 0.111; code Vs
    v_adipose <- fixed(0.143)
    label("Adipose volume (L/kg)") # Table S1A Adipose 0.143; code Va
    v_serosa <- fixed(0.00893)
    label("Intestinal serosa volume (L/kg)") # Table S1A Serosa 0.00893; code Vser
    v_mucb <- fixed(0.00099)
    label("Intestinal mucosal blood volume (L/kg)") # Table S1A Mucosal blood 0.00099; code Vmucb
    v_ent <- fixed(0.00739)
    label("Enterocyte volume (L/kg)") # Table S1A Enterocytes 0.00739 (Simcyp v14.1 default); code Vent

    # ------------------------------------------------------------------
    # Rifampicin (perpetrator) PBPK -- main-text Table 1 'Rifampicin'
    # column and its footnote; all carried from Asaumi 2018 (ref. 5) and
    # held fixed in this paper. Concentrations are in umol/L (the Km,u
    # and EC50,u of Table 1 are in uM), so rifampicin doses are in umol.
    # ------------------------------------------------------------------
    ltlag_rif <- fixed(log(0.255))
    label("Rifampicin lag time in intestinal absorption (h)") # Table 1 Rifampicin Tlag 0.255
    lkin_rif <- fixed(log(4.0))
    label("Rifampicin lumen-to-enterocyte absorption rate constant kin (1/h)") # Table 1 Rifampicin kin 4.0
    fa_rif <- fixed(1)
    label("Rifampicin fraction absorbed from gut lumen Fa (unitless)") # Table 1 footnote: Fa (1); code FaRif = 1
    fg_rif <- fixed(0.943)
    label("Rifampicin intestinal availability Fg (unitless)") # Table 1 footnote: Fg (0.943); Table 1 FaFg 0.943
    fu_blood_rifampicin <- fixed(0.0778)
    label("Rifampicin unbound fraction in blood (unitless)") # Table 1 Rifampicin fB 0.0778
    fu_hepatocyte_rifampicin <- fixed(0.0814)
    label("Rifampicin unbound fraction in hepatocytes (unitless)") # Table 1 Rifampicin fH 0.0814
    fu_enterocyte_rifampicin <- fixed(0.115)
    label("Rifampicin unbound fraction in enterocytes fE (unitless)") # Table 1 footnote: fE (0.115)
    sf_kp_rif <- fixed(6.65)
    label("Rifampicin common scaling factor on in silico Kp values (unitless)") # Table 1 Rifampicin SF Kp 6.65
    lpc_muscle_rif <- fixed(log(0.0947))
    label("Rifampicin muscle-to-blood partition coefficient (unitless)") # Table 1 Rifampicin Kp,muscle 0.0947
    lpc_skin_rif <- fixed(log(0.326))
    label("Rifampicin skin-to-blood partition coefficient (unitless)") # Table 1 Rifampicin Kp,skin 0.326
    lpc_adipose_rif <- fixed(log(0.0629))
    label("Rifampicin adipose-to-blood partition coefficient (unitless)") # Table 1 Rifampicin Kp,adipose 0.0629
    lpc_serosa_rif <- fixed(log(0.200))
    label("Rifampicin serosa-to-blood partition coefficient (unitless)") # Table 1 Rifampicin Kp,serosa 0.200
    fbclint_all_rif <- fixed(0.251)
    label("Rifampicin unbound-blood overall hepatic intrinsic clearance fB*CLint,all (L/h/kg)") # Table 1 Rifampicin fB CLint,all 0.251
    ratio_ps_dif_active_rif <- fixed(0.129)
    label("Rifampicin Rdif = PSdif,inf / PSact,inf (unitless)") # Table 1 Rifampicin Rdif 0.129
    f_elimination_liver_rifampicin <- fixed(0.2)
    label("Rifampicin beta, rate-determining fraction of hepatic clearance (unitless)") # Table 1 Rifampicin beta 0.2
    ps_dif_ratio_liver_rifampicin <- fixed(0.778)
    label("Rifampicin gamma = PSdif,inf / PSdif,eff (unitless)") # Table 1 Rifampicin gamma 0.778
    km_oatp_rif <- fixed(0.177)
    label("Rifampicin unbound Michaelis-Menten constant for hepatic uptake Km,u (umol/L)") # Table 1 footnote: Km,u for hepatic uptake (0.177 uM)
    ps_dif_ent_rif <- fixed(0.14)
    label("Rifampicin passive diffusion clearance on the enterocyte basolateral membrane PSdif,E (L/h/kg)") # Table 1 footnote: PSdif,E (0.14 L/hour/kg)
    fm_ugt <- fixed(0.759)
    label("Rifampicin fraction metabolised by UGT, liver and enterocytes (unitless)") # Table 1 fm in liver 0.759 (UGT); footnote: fm via UGT in enterocytes (0.759)
    lcl_renal_rif <- fixed(log(0.011))
    label("Rifampicin renal clearance (L/h/kg)") # Table 1 Rifampicin CLrenal 0.011
    ec50u_rif <- fixed(0.0639)
    label("Rifampicin unbound EC50 for induction, shared by all enzymes and OATP1B (umol/L)") # Table 1 footnote: EC50,u (0.0639 uM); Methods: OATP1B EC50,u set equal to CYP3A
    emax_ugt <- fixed(1.34)
    label("Rifampicin maximum induction effect on UGT (unitless)") # Table 1 footnote: Emax for UGT autoinduction (1.34)
    emax_3a4 <- fixed(4.57)
    label("Rifampicin maximum induction effect on CYP3A, liver and enterocytes (unitless)") # Table 1 footnote: Emax for CYP3A (4.57)
    emax_2c8 <- 2.55
    label("Rifampicin maximum induction effect on CYP2C8 (unitless)") # Table S2B Emax for CYP2C8 2.55 +/- 0.32 (estimated in this paper, pioglitazone data)
    emax_oatp <- 2.32
    label("Rifampicin maximum induction effect on OATP1B (unitless)") # Table S2B Emax for OATP1B 2.32 +/- 0.18 at pravastatin beta = 0.2 (2.26 / 2.23 at beta = 0.5 / 0.8); main text 2.3
    kdeg_ugt_liver <- fixed(0.0158)
    label("Degradation rate constant of hepatic UGT (1/h)") # Table S1B UGT hepatocytes 0.0158 (assumed equal to CYP3A4)
    kdeg_ugt_gut <- fixed(0.0288)
    label("Degradation rate constant of enterocyte UGT (1/h)") # Table S1B UGT enterocytes 0.0288 (assumed equal to CYP3A4)
    kdeg_3a4_liver <- fixed(0.0158)
    label("Degradation rate constant of hepatic CYP3A4 (1/h)") # Table S1B CYP3A4 hepatocytes 0.0158
    kdeg_3a4_gut <- fixed(0.0288)
    label("Degradation rate constant of enterocyte CYP3A4 (1/h)") # Table S1B CYP3A4 enterocytes 0.0288
    kdeg_2c8_liver <- fixed(0.0301)
    label("Degradation rate constant of hepatic CYP2C8 (1/h)") # Table S1B CYP2C8 hepatocytes 0.0301
    kdeg_oatp_liver <- fixed(0.0158)
    label("Degradation rate constant of hepatic OATP1B (1/h)") # Table S1B OATP1B hepatocytes 0.0158 (assumed equal to CYP3A4)

    # ------------------------------------------------------------------
    # Repaglinide (victim). Estimated in this paper: Table S2A, beta = 0.2
    # column, 'representative values' from the Kim 2016 control profile.
    # beta = 0.5 / 0.8 sets: Tlag 0.19 / 0.20 h, ka 3.5 / 3.5 1/h,
    # SF Kp 1.4 / 1.4, fB CLint,all 0.80 / 0.80 L/h/kg.
    # ------------------------------------------------------------------
    ltlag <- log(0.18)
    label("Repaglinide lag time in intestinal absorption (h)") # Table S2A Repaglinide beta 0.2 Tlag 0.18 +/- 0.01
    lka <- log(3.6)
    label("Repaglinide absorption rate constant (1/h)") # Table S2A Repaglinide beta 0.2 ka 3.6 +/- 0.6
    sf_kp <- 1.4
    label("Repaglinide common scaling factor on in silico Kp values (unitless)") # Table S2A Repaglinide beta 0.2 SF Kp 1.4 +/- 0.3
    fbclint_all <- 0.80
    label("Repaglinide unbound-blood overall hepatic intrinsic clearance fB*CLint,all (L/h/kg)") # Table S2A Repaglinide beta 0.2 fB CLint,all 0.80 +/- 0.02
    # Fixed repaglinide parameters -- Table 1 'Repaglinide' column.
    lkbile <- fixed(log(1.39))
    label("Repaglinide transit rate constant in enterohepatic circulation (1/h)") # Table 1 Repaglinide kbile 1.39
    fafg <- fixed(1)
    label("Repaglinide intestinal availability FaFg (unitless)") # Table 1 Repaglinide FaFg 1
    lpc_muscle <- fixed(log(0.112))
    label("Repaglinide muscle-to-blood partition coefficient (unitless)") # Table 1 Repaglinide Kp,muscle 0.112
    lpc_skin <- fixed(log(0.479))
    label("Repaglinide skin-to-blood partition coefficient (unitless)") # Table 1 Repaglinide Kp,skin 0.479
    lpc_adipose <- fixed(log(0.149))
    label("Repaglinide adipose-to-blood partition coefficient (unitless)") # Table 1 Repaglinide Kp,adipose 0.149
    fu_blood <- fixed(0.0109)
    label("Repaglinide unbound fraction in blood (unitless)") # Table 1 Repaglinide fB 0.0109
    fu_hepatocyte <- fixed(0.0123)
    label("Repaglinide unbound fraction in hepatocytes (unitless)") # Table 1 Repaglinide fH 0.0123
    ratio_ps_dif_active <- fixed(0.392)
    label("Repaglinide Rdif = PSdif,inf / PSact,inf (unitless)") # Table 1 Repaglinide Rdif 0.392
    f_elimination_liver <- fixed(0.2)
    label("Repaglinide beta, rate-determining fraction of hepatic clearance (unitless)") # Table 1 Repaglinide beta 0.2/0.5/0.8 (sensitivity values); 0.2 used here
    ratio_passive_diffusion_influx_efflux <- fixed(0.578)
    label("Repaglinide gamma = PSdif,inf / PSdif,eff (unitless)") # Table 1 Repaglinide gamma 0.578
    f_bile <- fixed(0.21)
    label("Repaglinide fraction of hepatocyte elimination that is biliary excretion (unitless)") # Table 1 Repaglinide fbile 0.21
    f_oatp1b <- fixed(1)
    label("Repaglinide fraction of active hepatic uptake mediated by OATP1B (unitless)") # Methods: 'f OATP1B values were set to be unity'
    fm_cyp2c8 <- fixed(0.805)
    label("Repaglinide fraction of hepatic metabolism by CYP2C8 (unitless)") # Table 1 Repaglinide fm 0.805 (CYP2C8); Supplementary Text Eq. 1 with alpha 2.99
    fm_cyp3a4 <- fixed(0.195)
    label("Repaglinide fraction of hepatic metabolism by CYP3A (unitless)") # Table 1 Repaglinide fm 0.195 (CYP3A) = 1 - fm,CYP2C8
    ki_oatp_rif <- fixed(0.17)
    label("Rifampicin unbound Ki for OATP1B-mediated repaglinide uptake (umol/L)") # Methods: 0.17 uM = 0.60 x 0.19 / 0.65
  })

  model({
    # ------------------------------------------------------------------
    # 1. Physiology scaled to body weight (Supplementary Model Code,
    #    'preliminary calculating formula' column).
    # ------------------------------------------------------------------
    qh <- q_liver * WT
    qm <- q_muscle * WT
    qs <- q_skin * WT
    qa <- q_adipose * WT
    qser <- q_serosa * WT
    qvilli <- q_villi * WT
    qhart <- qh - qser - qvilli
    vb <- v_blood * WT
    vh <- v_hepatocyte * WT
    vi <- v_liver_extracellular * WT
    vm <- v_muscle * WT
    vs <- v_skin * WT
    va <- v_adipose * WT
    vser <- v_serosa * WT
    vmucb <- v_mucb * WT
    vent <- v_ent * WT

    # ------------------------------------------------------------------
    # 2. Rifampicin PBPK (Supplementary Text 'Case 1: rifampicin'; code
    #    states y51-y68). Hepatic clearance decomposed by the extended
    #    clearance concept ('Other equations'), with saturable OATP1B
    #    uptake; UGT autoinduction scales hepatic and enterocyte
    #    metabolism.
    # ------------------------------------------------------------------
    kin_rif <- exp(lkin_rif)
    cl_int_all_rif <- fbclint_all_rif * WT / fu_blood_rifampicin
    vmax_oatp_rif <- 1 / (1 + ratio_ps_dif_active_rif) * cl_int_all_rif / f_elimination_liver_rifampicin * km_oatp_rif
    ps_dif_inf_rif <- ratio_ps_dif_active_rif / (1 + ratio_ps_dif_active_rif) * cl_int_all_rif / f_elimination_liver_rifampicin
    ps_dif_eff_rif <- ratio_ps_dif_active_rif / (1 + ratio_ps_dif_active_rif) * cl_int_all_rif / f_elimination_liver_rifampicin / ps_dif_ratio_liver_rifampicin
    cl_int_met_rif <- ratio_ps_dif_active_rif / (1 + ratio_ps_dif_active_rif) * cl_int_all_rif / (1 - f_elimination_liver_rifampicin) / ps_dif_ratio_liver_rifampicin
    ps_ent_rif <- ps_dif_ent_rif * WT
    q_gut_rif <- fu_enterocyte_rifampicin * ps_ent_rif * qvilli / (qvilli + fu_blood_rifampicin * ps_ent_rif)
    cl_met_ent_rif <- (q_gut_rif * (1 / fg_rif - 1) - (1 - fa_rif) * fu_enterocyte_rifampicin * ps_ent_rif) / fu_enterocyte_rifampicin
    clr_rif <- exp(lcl_renal_rif) * WT
    pc_muscle_rif <- exp(lpc_muscle_rif)
    pc_skin_rif <- exp(lpc_skin_rif)
    pc_adipose_rif <- exp(lpc_adipose_rif)
    pc_serosa_rif <- exp(lpc_serosa_rif)
    upt1_rif <- fu_blood_rifampicin * (vmax_oatp_rif / (km_oatp_rif + fu_blood_rifampicin * is_liver1_rif) + ps_dif_inf_rif) * is_liver1_rif
    eff1_rif <- fu_hepatocyte_rifampicin * ps_dif_eff_rif * int_liver1_rif
    met1_rif <- fu_hepatocyte_rifampicin * cl_int_met_rif * (1 + fm_ugt * (enzyme_ugt_liver1 - 1)) * int_liver1_rif
    upt2_rif <- fu_blood_rifampicin * (vmax_oatp_rif / (km_oatp_rif + fu_blood_rifampicin * is_liver2_rif) + ps_dif_inf_rif) * is_liver2_rif
    eff2_rif <- fu_hepatocyte_rifampicin * ps_dif_eff_rif * int_liver2_rif
    met2_rif <- fu_hepatocyte_rifampicin * cl_int_met_rif * (1 + fm_ugt * (enzyme_ugt_liver2 - 1)) * int_liver2_rif
    upt3_rif <- fu_blood_rifampicin * (vmax_oatp_rif / (km_oatp_rif + fu_blood_rifampicin * is_liver3_rif) + ps_dif_inf_rif) * is_liver3_rif
    eff3_rif <- fu_hepatocyte_rifampicin * ps_dif_eff_rif * int_liver3_rif
    met3_rif <- fu_hepatocyte_rifampicin * cl_int_met_rif * (1 + fm_ugt * (enzyme_ugt_liver3 - 1)) * int_liver3_rif
    upt4_rif <- fu_blood_rifampicin * (vmax_oatp_rif / (km_oatp_rif + fu_blood_rifampicin * is_liver4_rif) + ps_dif_inf_rif) * is_liver4_rif
    eff4_rif <- fu_hepatocyte_rifampicin * ps_dif_eff_rif * int_liver4_rif
    met4_rif <- fu_hepatocyte_rifampicin * cl_int_met_rif * (1 + fm_ugt * (enzyme_ugt_liver4 - 1)) * int_liver4_rif
    upt5_rif <- fu_blood_rifampicin * (vmax_oatp_rif / (km_oatp_rif + fu_blood_rifampicin * is_liver5_rif) + ps_dif_inf_rif) * is_liver5_rif
    eff5_rif <- fu_hepatocyte_rifampicin * ps_dif_eff_rif * int_liver5_rif
    met5_rif <- fu_hepatocyte_rifampicin * cl_int_met_rif * (1 + fm_ugt * (enzyme_ugt_liver5 - 1)) * int_liver5_rif

    d/dt(central_rif) <- (qh * is_liver5_rif +
      qm * (muscle_rif / (sf_kp_rif * pc_muscle_rif) - central_rif) +
      qs * (skin_rif / (sf_kp_rif * pc_skin_rif) - central_rif) +
      qa * (adipose_rif / (sf_kp_rif * pc_adipose_rif) - central_rif) -
      (qhart + qser + qvilli) * central_rif - clr_rif * central_rif) / vb # code y51
    d/dt(is_liver1_rif) <- (qhart * central_rif + qvilli * intestine_muc_rif +
      qser * serosa_rif / (sf_kp_rif * pc_serosa_rif) - qh * is_liver1_rif +
      (eff1_rif - upt1_rif) / 5) / (vi / 5) # code y52
    d/dt(int_liver1_rif) <- (upt1_rif - eff1_rif - met1_rif) / vh # code y53
    d/dt(is_liver2_rif) <- (qh * (is_liver1_rif - is_liver2_rif) + (eff2_rif - upt2_rif) / 5) / (vi / 5) # code y54
    d/dt(int_liver2_rif) <- (upt2_rif - eff2_rif - met2_rif) / vh # code y55
    d/dt(is_liver3_rif) <- (qh * (is_liver2_rif - is_liver3_rif) + (eff3_rif - upt3_rif) / 5) / (vi / 5) # code y56
    d/dt(int_liver3_rif) <- (upt3_rif - eff3_rif - met3_rif) / vh # code y57
    d/dt(is_liver4_rif) <- (qh * (is_liver3_rif - is_liver4_rif) + (eff4_rif - upt4_rif) / 5) / (vi / 5) # code y58
    d/dt(int_liver4_rif) <- (upt4_rif - eff4_rif - met4_rif) / vh # code y59
    d/dt(is_liver5_rif) <- (qh * (is_liver4_rif - is_liver5_rif) + (eff5_rif - upt5_rif) / 5) / (vi / 5) # code y60
    d/dt(int_liver5_rif) <- (upt5_rif - eff5_rif - met5_rif) / vh # code y61
    d/dt(serosa_rif) <- qser * (central_rif - serosa_rif / (sf_kp_rif * pc_serosa_rif)) / vser # code y62
    d/dt(muscle_rif) <- qm * (central_rif - muscle_rif / (sf_kp_rif * pc_muscle_rif)) / vm # code y63
    d/dt(skin_rif) <- qs * (central_rif - skin_rif / (sf_kp_rif * pc_skin_rif)) / vs # code y64
    d/dt(adipose_rif) <- qa * (central_rif - adipose_rif / (sf_kp_rif * pc_adipose_rif)) / va # code y65
    # Segregated-flow intestine: lumen amount (umol), enterocyte and
    # mucosal-blood concentrations (umol/L).
    d/dt(gut_lumen_rif) <- -kin_rif / fa_rif * gut_lumen_rif + fu_enterocyte_rifampicin * ps_ent_rif * intestine_ent_rif # code y66
    d/dt(intestine_ent_rif) <- (kin_rif * gut_lumen_rif + fu_blood_rifampicin * ps_ent_rif * intestine_muc_rif -
      fu_enterocyte_rifampicin * (2 * ps_ent_rif + cl_met_ent_rif * (1 + fm_ugt * (enzyme_ugt_gut - 1))) * intestine_ent_rif) / vent # code y67
    d/dt(intestine_muc_rif) <- (qvilli * (central_rif - intestine_muc_rif) + fu_enterocyte_rifampicin * ps_ent_rif * intestine_ent_rif -
      fu_blood_rifampicin * ps_ent_rif * intestine_muc_rif) / vmucb # code y68

    # ------------------------------------------------------------------
    # 3. Induction turnover (Supplementary Text Eq. 2): each relative
    #    enzyme / transporter amount starts at 1 and is driven by the
    #    unbound rifampicin concentration in its own hepatocyte unit (or in
    #    the enterocyte for the gut isoforms).
    # ------------------------------------------------------------------
    d/dt(enzyme_ugt_liver1) <- kdeg_ugt_liver * (1 + emax_ugt * fu_hepatocyte_rifampicin * int_liver1_rif / (fu_hepatocyte_rifampicin * int_liver1_rif + ec50u_rif) - enzyme_ugt_liver1) # code y81
    d/dt(enzyme_ugt_liver2) <- kdeg_ugt_liver * (1 + emax_ugt * fu_hepatocyte_rifampicin * int_liver2_rif / (fu_hepatocyte_rifampicin * int_liver2_rif + ec50u_rif) - enzyme_ugt_liver2) # code y82
    d/dt(enzyme_ugt_liver3) <- kdeg_ugt_liver * (1 + emax_ugt * fu_hepatocyte_rifampicin * int_liver3_rif / (fu_hepatocyte_rifampicin * int_liver3_rif + ec50u_rif) - enzyme_ugt_liver3) # code y83
    d/dt(enzyme_ugt_liver4) <- kdeg_ugt_liver * (1 + emax_ugt * fu_hepatocyte_rifampicin * int_liver4_rif / (fu_hepatocyte_rifampicin * int_liver4_rif + ec50u_rif) - enzyme_ugt_liver4) # code y84
    d/dt(enzyme_ugt_liver5) <- kdeg_ugt_liver * (1 + emax_ugt * fu_hepatocyte_rifampicin * int_liver5_rif / (fu_hepatocyte_rifampicin * int_liver5_rif + ec50u_rif) - enzyme_ugt_liver5) # code y85
    d/dt(enzyme_ugt_gut) <- kdeg_ugt_gut * (1 + emax_ugt * fu_enterocyte_rifampicin * intestine_ent_rif / (fu_enterocyte_rifampicin * intestine_ent_rif + ec50u_rif) - enzyme_ugt_gut) # code y86
    d/dt(enzyme_3a4_liver1) <- kdeg_3a4_liver * (1 + emax_3a4 * fu_hepatocyte_rifampicin * int_liver1_rif / (fu_hepatocyte_rifampicin * int_liver1_rif + ec50u_rif) - enzyme_3a4_liver1) # code y101
    d/dt(enzyme_3a4_liver2) <- kdeg_3a4_liver * (1 + emax_3a4 * fu_hepatocyte_rifampicin * int_liver2_rif / (fu_hepatocyte_rifampicin * int_liver2_rif + ec50u_rif) - enzyme_3a4_liver2) # code y102
    d/dt(enzyme_3a4_liver3) <- kdeg_3a4_liver * (1 + emax_3a4 * fu_hepatocyte_rifampicin * int_liver3_rif / (fu_hepatocyte_rifampicin * int_liver3_rif + ec50u_rif) - enzyme_3a4_liver3) # code y103
    d/dt(enzyme_3a4_liver4) <- kdeg_3a4_liver * (1 + emax_3a4 * fu_hepatocyte_rifampicin * int_liver4_rif / (fu_hepatocyte_rifampicin * int_liver4_rif + ec50u_rif) - enzyme_3a4_liver4) # code y104
    d/dt(enzyme_3a4_liver5) <- kdeg_3a4_liver * (1 + emax_3a4 * fu_hepatocyte_rifampicin * int_liver5_rif / (fu_hepatocyte_rifampicin * int_liver5_rif + ec50u_rif) - enzyme_3a4_liver5) # code y105
    d/dt(enzyme_3a4_gut) <- kdeg_3a4_gut * (1 + emax_3a4 * fu_enterocyte_rifampicin * intestine_ent_rif / (fu_enterocyte_rifampicin * intestine_ent_rif + ec50u_rif) - enzyme_3a4_gut) # code y106
    d/dt(enzyme_2c8_liver1) <- kdeg_2c8_liver * (1 + emax_2c8 * fu_hepatocyte_rifampicin * int_liver1_rif / (fu_hepatocyte_rifampicin * int_liver1_rif + ec50u_rif) - enzyme_2c8_liver1) # code y121
    d/dt(enzyme_2c8_liver2) <- kdeg_2c8_liver * (1 + emax_2c8 * fu_hepatocyte_rifampicin * int_liver2_rif / (fu_hepatocyte_rifampicin * int_liver2_rif + ec50u_rif) - enzyme_2c8_liver2) # code y122
    d/dt(enzyme_2c8_liver3) <- kdeg_2c8_liver * (1 + emax_2c8 * fu_hepatocyte_rifampicin * int_liver3_rif / (fu_hepatocyte_rifampicin * int_liver3_rif + ec50u_rif) - enzyme_2c8_liver3) # code y123
    d/dt(enzyme_2c8_liver4) <- kdeg_2c8_liver * (1 + emax_2c8 * fu_hepatocyte_rifampicin * int_liver4_rif / (fu_hepatocyte_rifampicin * int_liver4_rif + ec50u_rif) - enzyme_2c8_liver4) # code y124
    d/dt(enzyme_2c8_liver5) <- kdeg_2c8_liver * (1 + emax_2c8 * fu_hepatocyte_rifampicin * int_liver5_rif / (fu_hepatocyte_rifampicin * int_liver5_rif + ec50u_rif) - enzyme_2c8_liver5) # code y125
    d/dt(oatp1b_liver1) <- kdeg_oatp_liver * (1 + emax_oatp * fu_hepatocyte_rifampicin * int_liver1_rif / (fu_hepatocyte_rifampicin * int_liver1_rif + ec50u_rif) - oatp1b_liver1) # code y141
    d/dt(oatp1b_liver2) <- kdeg_oatp_liver * (1 + emax_oatp * fu_hepatocyte_rifampicin * int_liver2_rif / (fu_hepatocyte_rifampicin * int_liver2_rif + ec50u_rif) - oatp1b_liver2) # code y142
    d/dt(oatp1b_liver3) <- kdeg_oatp_liver * (1 + emax_oatp * fu_hepatocyte_rifampicin * int_liver3_rif / (fu_hepatocyte_rifampicin * int_liver3_rif + ec50u_rif) - oatp1b_liver3) # code y143
    d/dt(oatp1b_liver4) <- kdeg_oatp_liver * (1 + emax_oatp * fu_hepatocyte_rifampicin * int_liver4_rif / (fu_hepatocyte_rifampicin * int_liver4_rif + ec50u_rif) - oatp1b_liver4) # code y144
    d/dt(oatp1b_liver5) <- kdeg_oatp_liver * (1 + emax_oatp * fu_hepatocyte_rifampicin * int_liver5_rif / (fu_hepatocyte_rifampicin * int_liver5_rif + ec50u_rif) - oatp1b_liver5) # code y145

    enzyme_ugt_liver1(0) <- 1
    enzyme_ugt_liver2(0) <- 1
    enzyme_ugt_liver3(0) <- 1
    enzyme_ugt_liver4(0) <- 1
    enzyme_ugt_liver5(0) <- 1
    enzyme_ugt_gut(0) <- 1
    enzyme_3a4_liver1(0) <- 1
    enzyme_3a4_liver2(0) <- 1
    enzyme_3a4_liver3(0) <- 1
    enzyme_3a4_liver4(0) <- 1
    enzyme_3a4_liver5(0) <- 1
    enzyme_3a4_gut(0) <- 1
    enzyme_2c8_liver1(0) <- 1
    enzyme_2c8_liver2(0) <- 1
    enzyme_2c8_liver3(0) <- 1
    enzyme_2c8_liver4(0) <- 1
    enzyme_2c8_liver5(0) <- 1
    oatp1b_liver1(0) <- 1
    oatp1b_liver2(0) <- 1
    oatp1b_liver3(0) <- 1
    oatp1b_liver4(0) <- 1
    oatp1b_liver5(0) <- 1

    # ------------------------------------------------------------------
    # 4. Repaglinide PBPK (Supplementary Text 'Case 3'; code states y1-y18).
    #    OATP1B uptake is induced (oatp1b_liver<n>) and competitively
    #    inhibited by unbound extracellular rifampicin (Eq. 3).
    # ------------------------------------------------------------------
    ka <- exp(lka)
    kbile <- exp(lkbile)
    clr <- 0 # Table 1 Repaglinide CLrenal 0
    pc_muscle <- exp(lpc_muscle)
    pc_skin <- exp(lpc_skin)
    pc_adipose <- exp(lpc_adipose)
    cl_int_all <- fbclint_all * WT / fu_blood
    ps_act_inf <- 1 / (1 + ratio_ps_dif_active) * cl_int_all / f_elimination_liver
    ps_dif_inf <- ratio_ps_dif_active / (1 + ratio_ps_dif_active) * cl_int_all / f_elimination_liver
    ps_dif_eff <- ratio_ps_dif_active / (1 + ratio_ps_dif_active) * cl_int_all / f_elimination_liver / ratio_passive_diffusion_influx_efflux
    cl_int_h <- ratio_ps_dif_active / (1 + ratio_ps_dif_active) * cl_int_all / (1 - f_elimination_liver) / ratio_passive_diffusion_influx_efflux
    upt1 <- fu_blood * (ps_act_inf * (1 + f_oatp1b * (oatp1b_liver1 - 1)) / (1 + fu_blood_rifampicin * is_liver1_rif / ki_oatp_rif) + ps_dif_inf) * is_liver1
    eff1 <- fu_hepatocyte * ps_dif_eff * int_liver1
    ind1 <- 1 + fm_cyp3a4 * (enzyme_3a4_liver1 - 1) + fm_cyp2c8 * (enzyme_2c8_liver1 - 1)
    bile1 <- f_bile * fu_hepatocyte * cl_int_h * int_liver1
    elim1 <- (ind1 * (1 - f_bile) + f_bile) * fu_hepatocyte * cl_int_h * int_liver1
    upt2 <- fu_blood * (ps_act_inf * (1 + f_oatp1b * (oatp1b_liver2 - 1)) / (1 + fu_blood_rifampicin * is_liver2_rif / ki_oatp_rif) + ps_dif_inf) * is_liver2
    eff2 <- fu_hepatocyte * ps_dif_eff * int_liver2
    ind2 <- 1 + fm_cyp3a4 * (enzyme_3a4_liver2 - 1) + fm_cyp2c8 * (enzyme_2c8_liver2 - 1)
    bile2 <- f_bile * fu_hepatocyte * cl_int_h * int_liver2
    elim2 <- (ind2 * (1 - f_bile) + f_bile) * fu_hepatocyte * cl_int_h * int_liver2
    upt3 <- fu_blood * (ps_act_inf * (1 + f_oatp1b * (oatp1b_liver3 - 1)) / (1 + fu_blood_rifampicin * is_liver3_rif / ki_oatp_rif) + ps_dif_inf) * is_liver3
    eff3 <- fu_hepatocyte * ps_dif_eff * int_liver3
    ind3 <- 1 + fm_cyp3a4 * (enzyme_3a4_liver3 - 1) + fm_cyp2c8 * (enzyme_2c8_liver3 - 1)
    bile3 <- f_bile * fu_hepatocyte * cl_int_h * int_liver3
    elim3 <- (ind3 * (1 - f_bile) + f_bile) * fu_hepatocyte * cl_int_h * int_liver3
    upt4 <- fu_blood * (ps_act_inf * (1 + f_oatp1b * (oatp1b_liver4 - 1)) / (1 + fu_blood_rifampicin * is_liver4_rif / ki_oatp_rif) + ps_dif_inf) * is_liver4
    eff4 <- fu_hepatocyte * ps_dif_eff * int_liver4
    ind4 <- 1 + fm_cyp3a4 * (enzyme_3a4_liver4 - 1) + fm_cyp2c8 * (enzyme_2c8_liver4 - 1)
    bile4 <- f_bile * fu_hepatocyte * cl_int_h * int_liver4
    elim4 <- (ind4 * (1 - f_bile) + f_bile) * fu_hepatocyte * cl_int_h * int_liver4
    upt5 <- fu_blood * (ps_act_inf * (1 + f_oatp1b * (oatp1b_liver5 - 1)) / (1 + fu_blood_rifampicin * is_liver5_rif / ki_oatp_rif) + ps_dif_inf) * is_liver5
    eff5 <- fu_hepatocyte * ps_dif_eff * int_liver5
    ind5 <- 1 + fm_cyp3a4 * (enzyme_3a4_liver5 - 1) + fm_cyp2c8 * (enzyme_2c8_liver5 - 1)
    bile5 <- f_bile * fu_hepatocyte * cl_int_h * int_liver5
    elim5 <- (ind5 * (1 - f_bile) + f_bile) * fu_hepatocyte * cl_int_h * int_liver5

    d/dt(central) <- (qh * (is_liver5 - central) +
      qm * (muscle / (sf_kp * pc_muscle) - central) +
      qs * (skin / (sf_kp * pc_skin) - central) +
      qa * (adipose / (sf_kp * pc_adipose) - central) - clr * central) / vb # code y1
    d/dt(is_liver1) <- (qh * central - qh * is_liver1 + (eff1 - upt1) / 5 + ka * gut_lumen) / (vi / 5) # code y2
    d/dt(int_liver1) <- (upt1 - eff1 - elim1) / vh # code y3
    d/dt(is_liver2) <- (qh * (is_liver1 - is_liver2) + (eff2 - upt2) / 5) / (vi / 5) # code y4
    d/dt(int_liver2) <- (upt2 - eff2 - elim2) / vh # code y5
    d/dt(is_liver3) <- (qh * (is_liver2 - is_liver3) + (eff3 - upt3) / 5) / (vi / 5) # code y6
    d/dt(int_liver3) <- (upt3 - eff3 - elim3) / vh # code y7
    d/dt(is_liver4) <- (qh * (is_liver3 - is_liver4) + (eff4 - upt4) / 5) / (vi / 5) # code y8
    d/dt(int_liver4) <- (upt4 - eff4 - elim4) / vh # code y9
    d/dt(is_liver5) <- (qh * (is_liver4 - is_liver5) + (eff5 - upt5) / 5) / (vi / 5) # code y10
    d/dt(int_liver5) <- (upt5 - eff5 - elim5) / vh # code y11
    d/dt(muscle) <- qm * (central - muscle / (sf_kp * pc_muscle)) / vm # code y12
    d/dt(skin) <- qs * (central - skin / (sf_kp * pc_skin)) / vs # code y13
    d/dt(adipose) <- qa * (central - adipose / (sf_kp * pc_adipose)) / va # code y14
    # Enterohepatic circulation: three biliary transit compartments and
    # the gut lumen (amounts), reabsorbed into hepatic extracellular unit 1.
    d/dt(ehc1) <- (bile1 + bile2 + bile3 + bile4 + bile5) / 5 - kbile * ehc1 # code y15
    d/dt(ehc2) <- kbile * (ehc1 - ehc2) # code y16
    d/dt(ehc3) <- kbile * (ehc2 - ehc3) # code y17
    d/dt(gut_lumen) <- kbile * ehc3 - ka / fafg * gut_lumen # code y18

    # Oral victim doses go into gut_lumen after the lag time.
    alag(gut_lumen) <- exp(ltlag)

    # Rifampicin oral doses go into gut_lumen_rif (umol) after the Table 1
    # lag time. Intravenous rifampicin (glibenclamide study) is dosed into
    # central_rif, a CONCENTRATION state, so the amount is divided by the
    # blood volume on the way in; give the infusion duration with `dur` in
    # the event table.
    alag(gut_lumen_rif) <- exp(ltlag_rif)
    f(central_rif) <- 1 / vb

    # ------------------------------------------------------------------
    # 5. Observations: every state is already a blood concentration. The
    #    paper fits and reports BLOOD concentrations. No residual-error
    #    model is published (Napp nonlinear least squares, weight = square
    #    root of the value), so the model is deterministic.
    # ------------------------------------------------------------------
    Cc <- central
    Cc_rif <- central_rif
  })
}
