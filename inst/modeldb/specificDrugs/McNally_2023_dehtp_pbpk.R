McNally_2023_dehtp_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited) toxicokinetic model for the plasticiser",
    "di-(2-ethylhexyl) terephthalate (DEHTP) and its mono-ester metabolite",
    "mono-(2-ethylhexyl) terephthalate (MEHTP) in adult humans after a single",
    "oral dose. Adapted from the DPHP PBPK model (McNally 2021) with an",
    "explicit kidney compartment, incomplete first-pass escape of MEHTP from",
    "gut and liver directly into plasma, active gut and lymphatic transit",
    "delays, and three second-order urinary metabolites: 5OH-MEHTP,",
    "2cx-MMHTP, and 5cx-MEPTP. The oral dose is split three ways into",
    "hepatic, lymphatic (bypassing first-pass metabolism), and unabsorbed",
    "faecal routes. Enterohepatic recirculation of DEHTP (liver to bile to",
    "gut with an 8 h delay) makes this a delay differential equation system;",
    "solve with method = 'dop853'. Deterministic typical-value model (no",
    "between-subject variability) with additive residual error on the three",
    "calibrated urinary deposition rates (Equations 6-8). Default parameters",
    "combine Table 4 calibrated global posterior medians with Table 3",
    "physiological/kinetic baselines and deposited MCSim structural constants;",
    "volunteer-specific local posterior medians (Table 5) can be substituted",
    "via rxode2::ini() to reproduce individual fits (Figures 4-7, Table 6).",
    sep = " "
  )
  reference <- paste(
    "McNally K, Sams C, Hogg A, Loizou G. Development, testing,",
    "parameterisation, and calibration of a human PBPK model for the",
    "plasticiser, di-(2-ethylhexyl) terephthalate (DEHTP) using in silico,",
    "in vitro and human biomonitoring data. Front Pharmacol. 2023;14:1140852.",
    "doi:10.3389/fphar.2023.1140852. PMID: 36891271. PMCID: PMC9986446.",
    "Structure and constants: deposited GNU MCSim code (Supplementary",
    "Material). Calibrated global parameters: Table 4; volunteer-specific",
    "local parameters: Table 5; baseline physiological and kinetic defaults:",
    "Table 3; in-silico partition coefficients: Table 1. Adapted from",
    "McNally et al. (2021) Front Pharmacol 12:692442; see",
    "modellib('McNally_2021_dphp_pbpk').",
    sep = " "
  )
  vignette <- "McNally_2023_dehtp_pbpk"
  units <- list(
    time = "h",
    dosing = "mg (oral DEHTP; amt = dose[mg/kg] * WT split over the three absorption routes by bioavailability)",
    concentration = "mg/L"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales every tissue volume and all blood flows (QC = qcc * WT^cae).",
        "Table 3 population default 89 kg; the three study volunteers were",
        "85-95 kg (Table 2: A = 94 kg, B = 85 kg, C = 95 kg)."
      ),
      source_name = "BW"
    )
  )

  # Every ODE state is an amount (mg). Metabolism integrators (AMli, AMgu,
  # AMliM) are cumulative amounts metabolised; urinary states (AMMEHTPU_*)
  # are cumulative amounts excreted in urine.
  compartmentData <- list(
    # ---- DEHTP main model ----
    ABellyH = list(analyte = "DEHTP", units = "mg", specimen = "administration site", verified = TRUE),
    AGiTractH = list(analyte = "DEHTP", units = "mg", specimen = "administration site", verified = TRUE),
    Ast = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Agu1 = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Agu2 = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Ali = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Aki = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    AMli = list(
      analyte = "DEHTP metabolised to MEHTP in liver (cumulative)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    AMgu = list(
      analyte = "DEHTP metabolised to MEHTP in gut (cumulative)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    ABile = list(analyte = "DEHTP", units = "mg", specimen = "bile", verified = TRUE),
    Afa = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Arpd = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Aspd = list(analyte = "DEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Aplasm_DEHTP = list(analyte = "DEHTP", units = "mg", specimen = "plasma", verified = TRUE),
    ARBC_DEHTP = list(analyte = "DEHTP", units = "mg", specimen = "blood cell", verified = TRUE),
    ABellylymph = list(analyte = "DEHTP", units = "mg", specimen = "administration site", verified = TRUE),
    AGiTractlymph = list(analyte = "DEHTP", units = "mg", specimen = "administration site", verified = TRUE),
    Alymph = list(analyte = "DEHTP", units = "mg", specimen = "lymph", verified = TRUE),
    ABowel = list(analyte = "DEHTP", units = "mg", specimen = "faeces", verified = TRUE),
    # ---- MEHTP sub-model ----
    AstM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    AguM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    AliM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    AkiM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    AMliM = list(
      analyte = "MEHTP metabolised in liver (cumulative)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    ABileM = list(analyte = "MEHTP", units = "mg", specimen = "bile", verified = TRUE),
    AfaM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    ArpdM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    AspdM = list(analyte = "MEHTP", units = "mg", specimen = "tissue", verified = TRUE),
    Aplasm_MEHTP = list(analyte = "MEHTP", units = "mg", specimen = "plasma", verified = TRUE),
    ARBC_MEHTP = list(analyte = "MEHTP", units = "mg", specimen = "blood cell", verified = TRUE),
    ABowelM = list(analyte = "MEHTP", units = "mg", specimen = "faeces", verified = TRUE),
    # ---- second-order urinary metabolites ----
    AMMEHTPB_MOH = list(analyte = "5OH-MEHTP", units = "mg", specimen = "whole blood", verified = TRUE),
    AMMEHTPB_2cx = list(analyte = "2cx-MMHTP", units = "mg", specimen = "whole blood", verified = TRUE),
    AMMEHTPB_5cx = list(analyte = "5cx-MEPTP", units = "mg", specimen = "whole blood", verified = TRUE),
    AMMEHTPU_MOH = list(
      analyte = "5OH-MEHTP excreted in urine (cumulative)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    AMMEHTPU_2cx = list(
      analyte = "2cx-MMHTP excreted in urine (cumulative)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    AMMEHTPU_5cx = list(
      analyte = "5cx-MEPTP excreted in urine (cumulative)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBPK compartments following the
  # deposited GNU MCSim code (consistent with McNally_2021_dphp_pbpk).
  paper_specific_compartments <- c(
    "ABellyH",
    "AGiTractH",
    "Ast",
    "Agu1",
    "Agu2",
    "Ali",
    "Aki",
    "AMli",
    "AMgu",
    "ABile",
    "Afa",
    "Arpd",
    "Aspd",
    "Aplasm_DEHTP",
    "ARBC_DEHTP",
    "ABellylymph",
    "AGiTractlymph",
    "Alymph",
    "ABowel",
    "AstM",
    "AguM",
    "AliM",
    "AkiM",
    "AMliM",
    "ABileM",
    "AfaM",
    "ArpdM",
    "AspdM",
    "Aplasm_MEHTP",
    "ARBC_MEHTP",
    "ABowelM",
    "AMMEHTPB_MOH",
    "AMMEHTPB_2cx",
    "AMMEHTPB_5cx",
    "AMMEHTPU_MOH",
    "AMMEHTPU_2cx",
    "AMMEHTPU_5cx"
  )

  paper_specific_parameters <- c(
    "bellyperm",
    "bellypermlymph",
    "pow_cardiac_output",
    "dehtp_gut_half_life",
    "dehtp_half_life",
    "drinktime",
    "escape_frac_gut",
    "escape_frac_liver",
    "f_vascularized",
    "giperm1",
    "giperm2",
    "gipermlymph",
    "gutlag",
    "incub_vol",
    "k_lymph_venous",
    "kemax",
    "kemin",
    "lymphlag",
    "mehtp_half_life",
    "microsome_prot",
    "mpygu",
    "mwdehtp",
    "mwmehtp",
    "mwmehtp2cx",
    "mwmehtp5cx",
    "mwmehtp5oh",
    "t_bile_delay",
    "f_plasma_dehtp_bound",
    "f_plasma_mehtp_bound",
    "k_gut_bowel_dehtp",
    "k_gut_bowel_mehtp"
  )

  # The oral dose is split across three absorption routes via bioavailability.
  dosing <- c("ABellyH", "ABellylymph", "ABowel")

  population <- list(
    species = "human",
    n_subjects = 3L,
    disease_state = "healthy adult males",
    age_range = "32-45 years",
    weight_range = "85-95 kg",
    weight_median = "89 kg (Table 3 population default; PopGen 100% Caucasian male, n = 10,000)",
    sex_female_pct = 0,
    dose_range = "single oral DEHTP ~50 mg (0.549-0.614 mg/kg; Table 2)",
    notes = paste(
      "Human biomonitoring data (20, 22, and 23 individual urine voids over",
      "48 h with total volumes 3620, 4050, and 5590 mL) from three healthy",
      "male volunteers without occupational DEHTP exposure (Lessmann et al.",
      "2016; see Table 2). Urinary deposition rates of 5OH-MEHTP, 2cx-MMHTP,",
      "and 5cx-MEPTP were used for Bayesian calibration via thermodynamic-",
      "integration MCMC in GNU MCSim. Physiological priors were generated",
      "in PopGen for 10,000 Caucasian males (Table 3)."
    )
  )

  ini({
    # =====================================================================
    # Molecular weights (g/mol) -- deposited MCSim code (Supplement)
    # =====================================================================
    mwdehtp <- fixed(390.56)
    label("DEHTP molecular weight (g/mol)") # Supplement MCSim MWDEHTP
    mwmehtp <- fixed(101.97)
    label("MEHTP molecular weight as coded in MCSim (g/mol)") # Supplement MCSim MWMEHTP (see vignette Errata)
    mwmehtp5oh <- fixed(294.34)
    label("5OH-MEHTP molecular weight (g/mol)") # Supplement MCSim MWMEHTP5OH
    mwmehtp2cx <- fixed(308.33)
    label("2cx-MMHTP molecular weight (g/mol)") # Supplement MCSim MWMEHTP2cx
    mwmehtp5cx <- fixed(308.33)
    label("5cx-MEPTP molecular weight (g/mol)") # Supplement MCSim MWMEHTP5cx

    # =====================================================================
    # Cardiac output and fractional tissue volumes / blood flows
    # (Table 3 baseline defaults; MCSim code for CAE and VlymphC)
    # =====================================================================
    pow_cardiac_output <- fixed(0.75)
    label("Cardiac allometric exponent (unitless)") # Supplement MCSim CAE
    lqcc <- fixed(log(14))
    label("Cardiac output allometric constant (L/h/kg^0.75)") # Table 3 default QCC = 14 (MCSim header 11.22)
    f_vascularized <- fixed(0.95)
    label("Proportion of vascularised tissue (unitless)") # Table 3 / MCSim VT

    fvol_fat <- fixed(0.195)
    label("Fat volume as fraction of body weight (unitless)") # Table 3 VFaC 19.5% / MCSim 0.195
    fvol_gut <- fixed(0.015)
    label("Gut volume as fraction of body weight (unitless)") # Table 3 VGuC 1.50% / Table 5 prior 0.015
    fvol_stomach <- fixed(0.0022)
    label("Stomach volume as fraction of body weight (unitless)") # Table 3 VStC 0.22%
    fvol_slowly_perfused <- fixed(0.607)
    label("Slowly-perfused tissue volume as fraction of body weight (unitless)") # Table 3 VSpdC 60.7%
    fvol_rapidly_perfused <- fixed(0.0371)
    label("Rapidly-perfused tissue volume as fraction of body weight (unitless)") # Table 3 VRpdC 3.71%
    fvol_liver <- fixed(0.0309)
    label("Liver volume as fraction of body weight (unitless)") # Table 3 VLiC 3.09% / Table 5 prior 0.03
    fvol_kidney <- fixed(0.0058)
    label("Kidney volume as fraction of body weight (unitless)") # Table 3 VKic 0.58% / Table 5 prior 0.0058
    fvol_lymph <- fixed(0.0036)
    label("Lymph volume as fraction of body weight (unitless)") # Supplement MCSim VlymphC
    fvol_blood <- fixed(0.05)
    label("Blood volume as fraction of body weight (unitless)") # Table 3 VBldC 5.0% / Table 5 prior 0.05

    fq_hepatic_artery <- fixed(0.06)
    label("Hepatic-artery flow as fraction of cardiac output (unitless)") # Table 3 QHepartC 6.0% / MCSim 0.06
    fq_gut <- fixed(0.149)
    label("Gut flow as fraction of cardiac output (unitless)") # Table 3 QGuC 14.9% / Table 5 prior 0.150
    fq_stomach <- fixed(0.011)
    label("Stomach flow as fraction of cardiac output (unitless)") # Table 3 QStC 1.1%
    fq_slowly_perfused <- fixed(0.27)
    label("Slowly-perfused flow as fraction of cardiac output (unitless)") # Table 3 QSpdC 27.0% / MCSim 0.27
    fq_rapidly_perfused <- fixed(0.22)
    label("Rapidly-perfused flow as fraction of cardiac output (unitless)") # Table 3 QRpdC 22.0% / MCSim 0.22
    fq_kidney <- fixed(0.2)
    label("Kidney flow as fraction of cardiac output (unitless)") # Table 3 QKiC 20.0% / MCSim 0.2
    fq_fat <- fixed(0.05)
    label("Fat flow as fraction of cardiac output (unitless)") # Table 3 QFaC 5.0% / MCSim 0.05

    # =====================================================================
    # Tissue:blood partition coefficients
    # DEHTP calibrated (Table 4): Pbab, Pgub, Plib; others in-silico (Tables 1/3)
    # MEHTP calibrated (Table 4): PbaM, PliM, PguM; others in-silico (Tables 1/3)
    # =====================================================================
    kp_rbc_dehtp <- fixed(24.26)
    label("DEHTP blood-cell:plasma partition coefficient (unitless)") # Table 4 calibrated posterior median Pbab
    pc_fat_dehtp <- fixed(47.2)
    label("DEHTP fat:blood partition coefficient (unitless)") # Table 1 / Table 3 Pfab
    pc_gut_dehtp <- fixed(41.50)
    label("DEHTP gut:blood partition coefficient (unitless)") # Table 4 calibrated posterior median Pgub
    pc_stomach_dehtp <- fixed(7.4)
    label("DEHTP stomach:blood partition coefficient (unitless)") # Table 1 (gut surrogate) / MCSim Pstb
    pc_rapidly_perfused_dehtp <- fixed(3.7)
    label("DEHTP rapidly-perfused:blood partition coefficient (unitless)") # Table 1 / Table 3 / MCSim Prpdb
    pc_kidney_dehtp <- fixed(3.7)
    label("DEHTP kidney:blood partition coefficient (unitless)") # Table 1 / Table 3 / MCSim Pkib
    pc_slowly_perfused_dehtp <- fixed(3.3)
    label("DEHTP slowly-perfused:blood partition coefficient (unitless)") # Table 1 / Table 3 Pspdb (MCSim 3.29)
    pc_liver_dehtp <- fixed(14.81)
    label("DEHTP liver:blood partition coefficient (unitless)") # Table 4 calibrated posterior median Plib

    kp_rbc_mehtp <- fixed(37.53)
    label("MEHTP blood-cell:plasma partition coefficient (unitless)") # Table 4 calibrated posterior median PbaM
    pc_fat_mehtp <- fixed(20.3)
    label("MEHTP fat:blood partition coefficient (unitless)") # Table 1 / Table 3 PfaM (MCSim 20.32)
    pc_gut_mehtp <- fixed(12.18)
    label("MEHTP gut:blood partition coefficient (unitless)") # Table 4 calibrated posterior median PguM
    pc_stomach_mehtp <- fixed(7.4)
    label("MEHTP stomach:blood partition coefficient (unitless)") # Table 1 / Table 3 PstM (MCSim 7.39)
    pc_rapidly_perfused_mehtp <- fixed(3.7)
    label("MEHTP rapidly-perfused:blood partition coefficient (unitless)") # Table 1 / Table 3 PrpdM (MCSim 3.69)
    pc_kidney_mehtp <- fixed(12.2)
    label("MEHTP kidney:blood partition coefficient (unitless)") # Table 1 / Table 3 / MCSim PkiM
    pc_slowly_perfused_mehtp <- fixed(3.3)
    label("MEHTP slowly-perfused:blood partition coefficient (unitless)") # Table 1 / Table 3 PspdM (MCSim 3.29)
    pc_liver_mehtp <- fixed(18.64)
    label("MEHTP liver:blood partition coefficient (unitless)") # Table 4 calibrated posterior median PliM

    # =====================================================================
    # Plasma-protein-bound fractions (Table 4 calibrated posterior medians)
    # =====================================================================
    f_plasma_dehtp_bound <- fixed(0.858)
    label("Fraction of DEHTP bound to plasma proteins (unitless)") # Table 4 posterior median FB_DEHTP (Table 3 0.9998)
    f_plasma_mehtp_bound <- fixed(0.858)
    label("Fraction of MEHTP bound to plasma proteins (unitless)") # Table 4 posterior median FB_MEHTP (Table 3 0.992)

    # =====================================================================
    # Microsomal metabolism, escape fractions, and metabolite splits
    # =====================================================================
    mppgl <- fixed(34)
    label("Hepatic microsomal protein yield per g liver (mg/g)") # Table 3 / Table 5 prior / MCSim MPY
    mpygu <- fixed(3.34)
    label("Gut microsomal protein yield per g gut (mg/g)") # Table 3 MPYgut (Table 5 prior 3.92; MCSim 3.9)
    incub_vol <- fixed(1)
    label("In vitro incubation volume (mL)") # Supplement MCSim Incub_vol
    microsome_prot <- fixed(0.5)
    label("In vitro microsomal protein amount (mg)") # Supplement MCSim Microsome_prot
    dehtp_half_life <- fixed(2.71)
    label("DEHTP -> MEHTP hepatic metabolic half-life (min)") # Table 4 posterior median DEHTP_half_life (Table 3 3)
    dehtp_gut_half_life <- fixed(33.60)
    label("DEHTP -> MEHTP gut metabolic half-life (min)") # Table 4 posterior median DEHTP_GUT_half_life (Table 3 60)
    mehtp_half_life <- fixed(30.54)
    label("MEHTP hepatic in vitro metabolic half-life (min)") # Table 3 T1/2 MEHTP (MCSim header 66.316)
    escape_frac_gut <- fixed(0.286)
    label("Fraction of gut-formed MEHTP escaping first-pass to plasma (unitless)") # Table 4 posterior median escapeFracgu
    escape_frac_liver <- fixed(0.022)
    label("Fraction of liver-formed MEHTP escaping first-pass to plasma (unitless)") # Table 4 posterior median escapeFracli
    frac_metab_moh <- fixed(0.065)
    label("Fraction of metabolised MEHTP forming 5OH-MEHTP (unitless)") # Table 3 default 6.5% / Table 5 prior 0.065
    frac_metab_2cx <- fixed(0.010)
    label("Fraction of metabolised MEHTP forming 2cx-MMHTP (unitless)") # Table 3 default 1.0% / Table 5 prior 0.010
    frac_metab_5cx <- fixed(0.425)
    label("Fraction of metabolised MEHTP forming 5cx-MEPTP (unitless)") # Table 3 default 42.5% / Table 5 prior 0.425

    # =====================================================================
    # Oral dose split, gastrointestinal / lymphatic absorption, and delays
    # (Table 3 defaults; see Table 5 for per-volunteer calibrated posteriors)
    # =====================================================================
    frac_dose_hep <- fixed(0.1)
    label("Fraction of oral dose entering the hepatic route (unitless)") # Table 3 / MCSim default FracDOSEHep
    frac_dose_lymph <- fixed(0.05)
    label("Fraction of oral dose entering the lymphatic route (unitless)") # Table 3 / MCSim default FracDOSELymph
    drinktime <- fixed(0.25)
    label("Time taken to consume the oral dose (h)") # Table 3 / MCSim DRINKTIME
    bellyperm <- fixed(0.685)
    label("DEHTP absorption rate from stomach, hepatic route (1/h)") # Table 3 / MCSim default BELLYPERM
    giperm1 <- fixed(0.2)
    label("DEHTP absorption rate from GI tract to gut cmt 1, hepatic route (1/h)") # Table 3 default GIPERM1 (MCSim 5.1)
    giperm2 <- fixed(0.2)
    label("DEHTP transfer rate from gut cmt 1 to gut cmt 2 (1/h)") # Table 3 default GIPERM2 (MCSim 5.1)
    bellypermlymph <- fixed(0.685)
    label("DEHTP absorption rate from stomach, lymphatic route (1/h)") # Table 3 / MCSim BELLYPERMlymph
    gipermlymph <- fixed(5.1)
    label("DEHTP absorption rate from GI tract, lymphatic route (1/h)") # Table 3 / MCSim GIPERMlymph
    k_lymph_venous <- fixed(0.2)
    label("DEHTP transfer rate from lymph into venous blood (1/h)") # Table 3 / MCSim default K1Lymph
    kemax <- fixed(10.2)
    label("Maximum gastric emptying rate (1/h)") # Table 3 / MCSim KEMAX
    kemin <- fixed(0.005)
    label("Gastric emptying inhibition constant (L/mg)") # Table 3 / MCSim KEMIN
    gutlag <- fixed(1)
    label("Delay before gut cmt 1 -> gut cmt 2 transfer (h)") # Table 3 default Gutlag (Table 5: 3.52, 2.05, 1.94)
    lymphlag <- fixed(1)
    label("Delay before lymphatic emptying into venous blood (h)") # Table 3 default LymphLag (Table 5: 2.55, 4.72, 3.65)
    t_bile_delay <- fixed(8)
    label("Enterohepatic bile-transit delay, liver to gut (h)") # Supplement MCSim Dynamics tau = 8

    # =====================================================================
    # First-order bile / gut / renal / urinary elimination rates
    # (urinary rates Table 4 calibrated; bile/gut Table 3/MCSim defaults)
    # =====================================================================
    kbile_dehtp <- fixed(1)
    label("DEHTP elimination rate from liver into bile (1/h)") # Table 3 default k1_DEHTP_liver (Table 5: 0.554, 0.196, 1.80)
    kbile_mehtp <- fixed(0)
    label("MEHTP elimination rate from liver into bile (1/h)") # Supplement MCSim K1_MEHTP_LIVER
    k_gut_bowel_dehtp <- fixed(0)
    label("DEHTP elimination rate from gut into bowel (1/h)") # Supplement MCSim K1_DEHTP_GUT
    k_gut_bowel_mehtp <- fixed(0)
    label("MEHTP elimination rate from gut into bowel (1/h)") # Supplement MCSim K1_MEHTP_GUT
    kel_renal_mehtp <- fixed(0)
    label("MEHTP first-order renal elimination rate from kidney (1/h)") # Supplement MCSim K1_MEHTP
    kurine_moh <- fixed(2.28)
    label("5OH-MEHTP first-order elimination rate from blood to urine (1/h)") # Table 4 posterior median K1_MOH
    kurine_2cx <- fixed(3.58)
    label("2cx-MMHTP first-order elimination rate from blood to urine (1/h)") # Table 4 posterior median K1_2cx
    kurine_5cx <- fixed(3.91)
    label("5cx-MEPTP first-order elimination rate from blood to urine (1/h)") # Table 4 posterior median K1_5cx

    # =====================================================================
    # Additive residual error per calibrated urinary output (Table 4, Eqs 6-8)
    # =====================================================================
    addSd_Rurine_5ohmehtp <- 0.0059
    label("Additive residual SD, 5OH-MEHTP urinary deposition rate (mg/h)") # Table 4 sigma_OH_U
    addSd_Rurine_2cxmmhtp <- 0.00057
    label("Additive residual SD, 2cx-MMHTP urinary deposition rate (mg/h)") # Table 4 sigma_2cx_U
    addSd_Rurine_5cxmeptp <- 0.023
    label("Additive residual SD, 5cx-MEPTP urinary deposition rate (mg/h)") # Table 4 sigma_5cx_U
  })

  model({
    # =====================================================================
    # Body weight (covariate) and Gelman volume/flow reparameterisation
    # (Supplement MCSim Initialize block). Blood is 55% plasma / 45% RBC.
    # =====================================================================
    qcc <- exp(lqcc)
    BW <- WT
    BWc <- BW^pow_cardiac_output
    VplasC <- 0.55 * fvol_blood
    HEME <- 1 - VplasC / fvol_blood
    VRBC <- HEME * fvol_blood

    Qcci <- fq_rapidly_perfused + fq_slowly_perfused + fq_hepatic_artery +
      fq_fat + fq_stomach + fq_gut + fq_kidney
    Qrpdci <- fq_rapidly_perfused / Qcci
    Qspdci <- fq_slowly_perfused / Qcci
    Qhepartci <- fq_hepatic_artery / Qcci
    Qkici <- fq_kidney / Qcci
    Qfaci <- fq_fat / Qcci
    Qstci <- fq_stomach / Qcci
    Qguci <- fq_gut / Qcci

    Vti <- (1 - f_vascularized) + fvol_rapidly_perfused + fvol_slowly_perfused +
      fvol_liver + fvol_fat + fvol_stomach + fvol_gut + VplasC + VRBC +
      fvol_lymph + fvol_kidney
    Vguci <- fvol_gut / Vti
    Vstci <- fvol_stomach / Vti
    Vfaci <- fvol_fat / Vti
    Vlici <- fvol_liver / Vti
    Vkici <- fvol_kidney / Vti
    Vspdci <- fvol_slowly_perfused / Vti
    Vrpdci <- fvol_rapidly_perfused / Vti
    Vbldci <- fvol_blood / Vti
    Vplasci <- VplasC / Vti
    VRBCci <- VRBC / Vti
    Vlymphci <- fvol_lymph / Vti

    # Tissue volumes (L; unit density)
    Vfa <- Vfaci * BW
    Vgu <- Vguci * BW
    Vst <- Vstci * BW
    Vspd <- Vspdci * BW
    Vli <- Vlici * BW
    Vki <- Vkici * BW
    Vrpd <- Vrpdci * BW
    Vlymph <- Vlymphci * BW
    VRB <- VRBCci * BW
    Vplas <- Vplasci * BW
    Vbld <- Vbldci * BW

    # Blood flows (L/h)
    QC <- qcc * BWc
    Qfa <- Qfaci * QC
    Qgu <- Qguci * QC
    Qst <- Qstci * QC
    Qrpd <- Qrpdci * QC
    Qki <- Qkici * QC
    Qspd <- Qspdci * QC
    Qhepart <- Qhepartci * QC
    Qli <- Qhepart + Qst + Qgu
    QCMC <- Qhepart + Qgu + Qst + Qfa + Qrpd + Qspd + Qki

    # =====================================================================
    # In vivo intrinsic clearances (L/h), scaled from in vitro half-lives
    # =====================================================================
    ClintDEHTP <- (0.693 / dehtp_half_life) * (incub_vol / microsome_prot) * mppgl * Vli * 60
    ClintDEHTPgu <- (0.693 / dehtp_gut_half_life) * (incub_vol / microsome_prot) * mpygu * Vgu * 60
    ClintMEHTP <- (0.693 / mehtp_half_life) * (incub_vol / microsome_prot) * mppgl * Vli * 60

    # =====================================================================
    # Enterohepatic bile-transit delays (DDE; solve with method = 'dop853')
    # and gut/lymph transit step switches (MCSim events_Gutswitch / Lymphswitch)
    # =====================================================================
    Ali_lag <- delay(Ali, t_bile_delay)
    AliM_lag <- delay(AliM, t_bile_delay)
    gutswitch <- ifelse(t >= gutlag, 1, 0)
    lymphswitch <- ifelse(t >= lymphlag, 1, 0)

    # =====================================================================
    # DEHTP tissue and venous-equilibrium concentrations (mg/L)
    # =====================================================================
    Cfa <- Afa / Vfa
    Cgu1 <- Agu1 / Vgu
    Cgu2 <- Agu2 / Vgu
    Cst <- Ast / Vst
    Cspd <- Aspd / Vspd
    Crpd <- Arpd / Vrpd
    Cli <- Ali / Vli
    Cki <- Aki / Vki

    CVfa <- Cfa / pc_fat_dehtp
    CVgu1 <- Cgu1 / pc_gut_dehtp
    CVgu2 <- Cgu2 / pc_gut_dehtp
    CVst <- Cst / pc_stomach_dehtp
    CVspd <- Cspd / pc_slowly_perfused_dehtp
    CVli <- Cli / pc_liver_dehtp
    CVki <- Cki / pc_kidney_dehtp
    CVrpd <- Crpd / pc_rapidly_perfused_dehtp

    GPER <- kemax / (1 + kemin * Cst)
    CV <- ((CVfa * Qfa) + (CVrpd * Qrpd) + (CVspd * Qspd) + (CVki * Qki) + (CVli * Qli)) / QCMC
    CA_DEHTP <- (Aplasm_DEHTP * (1 - f_plasma_dehtp_bound)) / Vplas
    CRBCc_DEHTP <- ARBC_DEHTP / VRB
    rRBC_DEHTP <- CA_DEHTP - CRBCc_DEHTP / kp_rbc_dehtp

    # DEHTP metabolism rates (well-stirred hepatic and gut clearance, mg/h)
    rMetHepDEHTP <- ((Qli * ClintDEHTP) / (Qli + ClintDEHTP / kp_rbc_dehtp)) * CVli
    rMetGutDEHTP <- ((Qgu * ClintDEHTPgu) / (Qgu + ClintDEHTPgu / kp_rbc_dehtp)) * CVgu1

    # =====================================================================
    # MEHTP tissue and venous-equilibrium concentrations (mg/L)
    # =====================================================================
    CguM <- AguM / Vgu
    CstM <- AstM / Vst
    CfaM <- AfaM / Vfa
    CliM <- AliM / Vli
    CkiM <- AkiM / Vki
    CspdM <- AspdM / Vspd
    CrpdM <- ArpdM / Vrpd

    CVguM <- CguM / pc_gut_mehtp
    CVstM <- CstM / pc_stomach_mehtp
    CVfaM <- CfaM / pc_fat_mehtp
    CVliM <- CliM / pc_liver_mehtp
    CVkiM <- CkiM / pc_kidney_mehtp
    CVspdM <- CspdM / pc_slowly_perfused_mehtp
    CVrpdM <- CrpdM / pc_rapidly_perfused_mehtp

    CVM <- ((CVliM * Qli) + (CVfaM * Qfa) + (CVspdM * Qspd) + (CVkiM * Qki) + (CVrpdM * Qrpd)) / QCMC
    CA_MEHTP <- (Aplasm_MEHTP * (1 - f_plasma_mehtp_bound)) / Vplas
    CRBCc_MEHTP <- ARBC_MEHTP / VRB
    rRBC_MEHTP <- CA_MEHTP - CRBCc_MEHTP / kp_rbc_mehtp

    # MEHTP hepatic metabolism rate (mg/h DEHTP-equivalents)
    rMetHepMEHTP <- ((Qli * ClintMEHTP) / (Qli + ClintMEHTP / kp_rbc_mehtp)) * CVliM

    # =====================================================================
    # DEHTP differential equations (dose split across ABellyH, ABellylymph,
    # and ABowel via bioavailability and zero-order duration DRINKTIME)
    # =====================================================================
    d/dt(ABellyH) <- -(GPER * ABellyH) - (bellyperm * ABellyH)
    d/dt(AGiTractH) <- (GPER * ABellyH) - (giperm1 * AGiTractH)
    d/dt(Ast) <- Qst * (CA_DEHTP - CVst) + bellyperm * ABellyH
    d/dt(Agu1) <- (giperm1 * AGiTractH) - rMetGutDEHTP - (gutswitch * giperm2 * Agu1)
    d/dt(Agu2) <- Qgu * (CA_DEHTP - CVgu2) + (gutswitch * giperm2 * Agu1) -
      (lymphswitch * k_gut_bowel_dehtp * Agu2) + (kbile_dehtp * Ali_lag)
    d/dt(AMgu) <- rMetGutDEHTP
    d/dt(Ali) <- (Qhepart * CA_DEHTP) + (Qst * CVst) + (Qgu * CVgu2) -
      (Qli * CVli) - rMetHepDEHTP - (kbile_dehtp * Ali)
    d/dt(Aki) <- Qki * (CA_DEHTP - CVki)
    d/dt(AMli) <- rMetHepDEHTP
    d/dt(ABile) <- kbile_dehtp * (Ali - Ali_lag)
    d/dt(Afa) <- Qfa * (CA_DEHTP - CVfa)
    d/dt(Arpd) <- Qrpd * (CA_DEHTP - CVrpd)
    d/dt(Aspd) <- Qspd * (CA_DEHTP - CVspd)
    d/dt(ARBC_DEHTP) <- rRBC_DEHTP
    d/dt(Aplasm_DEHTP) <- QCMC * (CV - CA_DEHTP) - rRBC_DEHTP +
      lymphswitch * Alymph * k_lymph_venous
    d/dt(ABellylymph) <- -(GPER * ABellylymph) - (bellypermlymph * ABellylymph)
    d/dt(AGiTractlymph) <- (GPER * ABellylymph) - (gipermlymph * AGiTractlymph)
    d/dt(Alymph) <- (bellypermlymph * ABellylymph) + (gipermlymph * AGiTractlymph) -
      lymphswitch * Alymph * k_lymph_venous
    d/dt(ABowel) <- lymphswitch * k_gut_bowel_dehtp * Agu2

    # =====================================================================
    # MEHTP differential equations (incomplete first-pass escape into plasma)
    # =====================================================================
    d/dt(AMliM) <- rMetHepMEHTP
    d/dt(AliM) <- (Qhepart * CA_MEHTP) + (Qst * CVstM) + (Qgu * CVguM) -
      (Qli * CVliM) + ((1 - escape_frac_liver) * rMetHepDEHTP) -
      rMetHepMEHTP - (kbile_mehtp * AliM)
    d/dt(ABileM) <- kbile_mehtp * (AliM - AliM_lag)
    d/dt(AstM) <- Qst * (CA_MEHTP - CVstM)
    d/dt(AguM) <- Qgu * (CA_MEHTP - CVguM) + ((1 - escape_frac_gut) * rMetGutDEHTP) -
      (lymphswitch * k_gut_bowel_mehtp * AguM) + (kbile_mehtp * AliM_lag)
    d/dt(ABowelM) <- k_gut_bowel_mehtp * AguM
    d/dt(AfaM) <- Qfa * (CA_MEHTP - CVfaM)
    d/dt(ArpdM) <- Qrpd * (CA_MEHTP - CVrpdM)
    d/dt(AspdM) <- Qspd * (CA_MEHTP - CVspdM)
    d/dt(AkiM) <- Qki * (CA_MEHTP - CVkiM) - kel_renal_mehtp * AkiM
    d/dt(ARBC_MEHTP) <- rRBC_MEHTP
    d/dt(Aplasm_MEHTP) <- QCMC * (CVM - CA_MEHTP) - rRBC_MEHTP +
      (escape_frac_gut * rMetGutDEHTP) + (escape_frac_liver * rMetHepDEHTP)

    # =====================================================================
    # Second-order urinary metabolites (5OH-MEHTP, 2cx-MMHTP, 5cx-MEPTP)
    # =====================================================================
    d/dt(AMMEHTPB_MOH) <- rMetHepMEHTP * frac_metab_moh *
      (mwmehtp / mwdehtp) * (mwmehtp5oh / mwmehtp) - (kurine_moh * AMMEHTPB_MOH)
    d/dt(AMMEHTPB_2cx) <- rMetHepMEHTP * frac_metab_2cx *
      (mwmehtp / mwdehtp) * (mwmehtp2cx / mwmehtp) - (kurine_2cx * AMMEHTPB_2cx)
    d/dt(AMMEHTPB_5cx) <- rMetHepMEHTP * frac_metab_5cx *
      (mwmehtp / mwdehtp) * (mwmehtp5cx / mwmehtp) - (kurine_5cx * AMMEHTPB_5cx)
    d/dt(AMMEHTPU_MOH) <- kurine_moh * AMMEHTPB_MOH
    d/dt(AMMEHTPU_2cx) <- kurine_2cx * AMMEHTPB_2cx
    d/dt(AMMEHTPU_5cx) <- kurine_5cx * AMMEHTPB_5cx

    # =====================================================================
    # Bioavailability: oral dose split across the three absorption routes
    # =====================================================================
    f(ABellyH) <- frac_dose_hep
    dur(ABellyH) <- drinktime
    f(ABellylymph) <- frac_dose_lymph
    dur(ABellylymph) <- drinktime
    f(ABowel) <- 1 - frac_dose_hep - frac_dose_lymph
    dur(ABowel) <- drinktime

    # =====================================================================
    # Derived blood concentrations (MCSim CalcOutputs Blood_DEHTP, Blood_MEHTP)
    # and calibrated urinary deposition rates (Equations 6-8)
    # =====================================================================
    Cc <- Aplasm_DEHTP / Vbld
    Cc_mehtp <- (Aplasm_MEHTP / Vbld) * (mwmehtp / mwdehtp)
    Rurine_5ohmehtp <- AMMEHTPB_MOH * kurine_moh
    Rurine_2cxmmhtp <- AMMEHTPB_2cx * kurine_2cx
    Rurine_5cxmeptp <- AMMEHTPB_5cx * kurine_5cx

    Rurine_5ohmehtp ~ add(addSd_Rurine_5ohmehtp)
    Rurine_2cxmmhtp ~ add(addSd_Rurine_2cxmmhtp)
    Rurine_5cxmeptp ~ add(addSd_Rurine_5cxmeptp)
  })
}
