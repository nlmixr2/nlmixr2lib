McNally_2021_dphp_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited) toxicokinetic model for the plasticiser",
    "di-(2-propylheptyl) phthalate (DPHP) and its mono-ester metabolite",
    "mono-(2-propylheptyl) phthalate (MPHP) in adult humans after a single",
    "oral dose. A DPHP main model (stomach + two-compartment gut lumen,",
    "stomach/gut/liver/fat/rapidly-perfused/slowly-perfused tissues, plasma",
    "and red blood cells, bile and bowel) is coupled through gut and liver to",
    "an MPHP sub-model of the same tissue topology. DPHP is metabolised to",
    "MPHP in liver and gut by well-stirred intrinsic clearances scaled from",
    "in vitro microsomal half-lives; MPHP is metabolised in liver to two",
    "second-order urinary metabolites, mono-(2-propyl-6-hydroxyheptyl)",
    "phthalate (OH-MPHP) and mono-(2-propyl-6-carboxyhexyl) phthalate",
    "(cx-MPHP), whose first-order appearance in and elimination from blood",
    "give their urinary deposition rates. The oral dose is split three ways:",
    "a hepatic-route fraction via the portal vein, a lymphatic-route fraction",
    "that bypasses first-pass metabolism and mixes into venous blood, and an",
    "unabsorbed fraction passing directly to faeces. Enterohepatic",
    "recirculation of DPHP and MPHP (liver to bile to gut, with an 8 h",
    "transit delay) makes this a delay differential equation system: solve",
    "with method = 'dop853'. Deterministic typical-value model (no",
    "between-subject variability); additive residual error per output from",
    "the Bayesian calibration. The default parameter set is the final",
    "calibrated model: in-silico/physiological constants from the deposited",
    "MCSim code, with the sensitive parameters replaced by their calibrated",
    "posterior medians (Table 4). Per-volunteer local uptake parameters are",
    "not individually tabulated, so exact reproduction of the published",
    "per-volunteer fits (Figures 6-8) is not possible; see the vignette.",
    sep = " "
  )
  reference <- paste(
    "McNally K, Sams C, Hogg A, Lumen A, Loizou G. Development, Testing,",
    "Parameterisation and Calibration of a Human PBPK Model for the",
    "Plasticiser, Di-(2-propylheptyl) Phthalate (DPHP) Using in Silico, in",
    "vitro and Human Biomonitoring Data. Front Pharmacol. 2021;12:692442.",
    "doi:10.3389/fphar.2021.692442. PMCID: PMC8443793. Structure and default",
    "parameters: the deposited MCSim model code (Supplementary Material).",
    "Calibrated global parameters: Table 4; physiological defaults and",
    "distributions: Table 3; in-silico partition coefficients: Table 1.",
    sep = " "
  )
  vignette <- "McNally_2021_DPHP"
  units <- list(
    time = "h",
    dosing = "mg (oral DPHP; amt = dose[mg/kg] * WT split over the three absorption routes by bioavailability)",
    concentration = "mg/L"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Scales every tissue volume and all blood flows (QC = QCC * WT^CAE).",
        "Table 3 population default 72.3 kg; the six study volunteers were",
        "74-108 kg (Table 2). Set WT per subject to simulate the volunteers."
      ),
      source_name = "BW"
    )
  )

  # Every ODE state is an amount (mg). The metabolism-integrator states
  # (AMli, AMgu, AMliM) are cumulative amounts metabolised and carry no
  # matrix; the urinary states (AMMPHPU_*) are cumulative amounts excreted.
  compartmentData <- list(
    # ---- DPHP main model ----
    ABellyH = list(analyte = "DPHP", units = "mg", specimen = "administration site", verified = TRUE),
    AGiTractH = list(analyte = "DPHP", units = "mg", specimen = "administration site", verified = TRUE),
    Ast = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Agu1 = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Agu2 = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Ali = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    AMli = list(
      analyte = "DPHP metabolised to MPHP in liver (cumulative)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    AMgu = list(
      analyte = "DPHP metabolised to MPHP in gut (cumulative)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    ABile = list(analyte = "DPHP", units = "mg", specimen = "bile", verified = TRUE),
    Afa = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Arpd = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Aspd = list(analyte = "DPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Aplasm_DPHP = list(analyte = "DPHP", units = "mg", specimen = "plasma", verified = TRUE),
    ARBC_DPHP = list(analyte = "DPHP", units = "mg", specimen = "blood cell", verified = TRUE),
    ABellylymph = list(analyte = "DPHP", units = "mg", specimen = "administration site", verified = TRUE),
    AGiTractlymph = list(analyte = "DPHP", units = "mg", specimen = "administration site", verified = TRUE),
    Alymph = list(analyte = "DPHP", units = "mg", specimen = "lymph", verified = TRUE),
    ABowel = list(analyte = "DPHP", units = "mg", specimen = "faeces", verified = TRUE),
    # ---- MPHP sub-model ----
    AstM = list(analyte = "MPHP", units = "mg", specimen = "tissue", verified = TRUE),
    AguM = list(analyte = "MPHP", units = "mg", specimen = "tissue", verified = TRUE),
    AliM = list(analyte = "MPHP", units = "mg", specimen = "tissue", verified = TRUE),
    AMliM = list(
      analyte = "MPHP metabolised in liver (cumulative)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    ABileM = list(analyte = "MPHP", units = "mg", specimen = "bile", verified = TRUE),
    AfaM = list(analyte = "MPHP", units = "mg", specimen = "tissue", verified = TRUE),
    ArpdM = list(analyte = "MPHP", units = "mg", specimen = "tissue", verified = TRUE),
    AspdM = list(analyte = "MPHP", units = "mg", specimen = "tissue", verified = TRUE),
    Aplasm_MPHP = list(analyte = "MPHP", units = "mg", specimen = "plasma", verified = TRUE),
    ARBC_MPHP = list(analyte = "MPHP", units = "mg", specimen = "blood cell", verified = TRUE),
    ABowelM = list(analyte = "MPHP", units = "mg", specimen = "faeces", verified = TRUE),
    # ---- second-order urinary metabolites ----
    AMMPHPB_MOH = list(analyte = "OH-MPHP", units = "mg", specimen = "whole blood", verified = TRUE),
    AMMPHPB_cx = list(analyte = "cx-MPHP", units = "mg", specimen = "whole blood", verified = TRUE),
    AMMPHPU_MOH = list(
      analyte = "OH-MPHP excreted in urine (cumulative)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    AMMPHPU_cx = list(
      analyte = "cx-MPHP excreted in urine (cumulative)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBPK compartments; none is in the
  # canonical register.
  paper_specific_compartments <- c(
    "ABellyH",
    "AGiTractH",
    "Ast",
    "Agu1",
    "Agu2",
    "Ali",
    "AMli",
    "AMgu",
    "ABile",
    "Afa",
    "Arpd",
    "Aspd",
    "Aplasm_DPHP",
    "ARBC_DPHP",
    "ABellylymph",
    "AGiTractlymph",
    "Alymph",
    "ABowel",
    "AstM",
    "AguM",
    "AliM",
    "AMliM",
    "ABileM",
    "AfaM",
    "ArpdM",
    "AspdM",
    "Aplasm_MPHP",
    "ARBC_MPHP",
    "ABowelM",
    "AMMPHPB_MOH",
    "AMMPHPB_cx",
    "AMMPHPU_MOH",
    "AMMPHPU_cx"
  )
  paper_specific_parameters <- c(
    "bellyperm",
    "bellypermlymph",
    "cae",
    "dphp_gut_half_life",
    "dphp_half_life",
    "drinktime",
    "fb_dphp",
    "fb_mphp",
    "fq_hepatic_artery",
    "frac_dose_hep",
    "frac_dose_lymph",
    "frac_metab_cx",
    "frac_metab_moh",
    "fvol_lymph",
    "giperm1",
    "giperm2",
    "gipermlymph",
    "gutswitch",
    "incub_vol",
    "k1lymph",
    "kemax",
    "kemin",
    "kp_rbc_dphp",
    "kp_rbc_mphp",
    "lymphswitch",
    "microsome_prot",
    "mphp_half_life",
    "mpy",
    "mpygu",
    "mwmphp",
    "mwmphpcx",
    "mwmphpoh",
    "pc_fat_dphp",
    "pc_fat_mphp",
    "pc_gut_dphp",
    "pc_gut_mphp",
    "pc_liver_dphp",
    "pc_liver_mphp",
    "pc_rapidly_perfused_dphp",
    "pc_rapidly_perfused_mphp",
    "pc_slowly_perfused_dphp",
    "pc_slowly_perfused_mphp",
    "pc_stomach_dphp",
    "pc_stomach_mphp"
  )

  # The oral dose is split across three absorption routes via bioavailability.
  dosing <- c("ABellyH", "ABellylymph", "ABowel")

  population <- list(
    species = "human",
    n_subjects = 6L,
    disease_state = "healthy adult males",
    age_range = "30-64 years",
    weight_range = "74-108 kg",
    weight_median = "72.3 kg (Table 3 population default; PopGen 100% Caucasian male)",
    sex_female_pct = 0,
    dose_range = "single oral DPHP 738 +/- 56 ug/kg (0.639-0.783 mg/kg; Table 2)",
    notes = paste(
      "Biomonitoring data (blood DPHP, blood MPHP, urinary OH-MPHP and",
      "cx-MPHP) from six healthy male volunteers (Klein et al. 2018), five of",
      "whom (A, B, C, D, F; E excluded) were used in the final Bayesian",
      "calibration (MCSim thermodynamic-integration MCMC). Physiological",
      "parameter distributions were drawn with PopGen for a 100% Caucasian",
      "male population. See Table 2 (volunteer-specific body weight, dose and",
      "fraction metabolised) and Table 3 (physiological defaults)."
    )
  )

  ini({
    # =====================================================================
    # Molecular weights (g/mol) -- MCSim code
    # =====================================================================
    mwmphp <- fixed(306.41)
    label("MPHP molecular weight (g/mol)") # MCSim MWMPHP
    mwmphpoh <- fixed(322.39)
    label("OH-MPHP molecular weight (g/mol)") # MCSim MWMPHPOH
    mwmphpcx <- fixed(336.37)
    label("cx-MPHP molecular weight (g/mol)") # MCSim MWMPHPcx

    # =====================================================================
    # Cardiac output and fractional tissue volumes / blood flows
    # (MCSim code; see Table 3 for the documented distributions)
    # =====================================================================
    cae <- fixed(0.75)
    label("Cardiac allometric exponent (unitless)") # MCSim CAE
    qcc <- fixed(11.22)
    label("Cardiac allometric constant; L/h/kg^CAE (not stated)") # MCSim QCC
    f_vascularized <- fixed(0.95)
    label("Proportion of vascularised tissue (unitless)") # MCSim VT

    fvol_fat <- fixed(0.195)
    label("Fat volume as fraction of body weight (unitless)") # MCSim VfaC
    fvol_gut <- fixed(0.067)
    label("Gut volume as fraction of body weight (unitless)") # MCSim VguC
    fvol_stomach <- fixed(0.0158)
    label("Stomach volume as fraction of body weight (unitless)") # MCSim VstC
    fvol_slowly_perfused <- fixed(0.4714)
    label("Slowly-perfused tissue volume as fraction of body weight (unitless)") # MCSim VspdC
    fvol_rapidly_perfused <- fixed(0.033)
    label("Rapidly-perfused tissue volume as fraction of body weight (unitless)") # MCSim VrpdC
    fvol_liver <- fixed(0.0203)
    label("Liver volume as fraction of body weight (unitless)") # MCSim VliC
    fvol_lymph <- fixed(0.0036)
    label("Lymph volume as fraction of body weight (unitless)") # MCSim VlymphC
    fvol_blood <- fixed(0.05)
    label("Blood volume as fraction of body weight (unitless)") # MCSim VBldC

    fq_hepatic_artery <- fixed(0.06)
    label("Hepatic-artery flow as fraction of cardiac output (unitless)") # MCSim QhepartC
    fq_gut <- fixed(0.17)
    label("Gut flow as fraction of cardiac output (unitless)") # MCSim QguC
    fq_stomach <- fixed(0.01)
    label("Stomach flow as fraction of cardiac output (unitless)") # MCSim QstC
    fq_slowly_perfused <- fixed(0.27)
    label("Slowly-perfused flow as fraction of cardiac output (unitless)") # MCSim QspdC
    fq_rapidly_perfused <- fixed(0.42)
    label("Rapidly-perfused flow as fraction of cardiac output (unitless)") # MCSim QrpdC
    fq_fat <- fixed(0.05)
    label("Fat flow as fraction of cardiac output (unitless)") # MCSim QfaC

    # =====================================================================
    # Tissue:blood partition coefficients
    # DPHP calibrated (Table 4): Pbab, Pgub, Plib; others in-silico (Table 1)
    # MPHP calibrated (Table 4): PbaM, PliM, PguM; others in-silico (Table 1)
    # =====================================================================
    kp_rbc_dphp <- fixed(22.92)
    label("DPHP blood-cell:plasma partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 3.01)
    pc_fat_dphp <- fixed(63.38)
    label("DPHP fat:blood partition coefficient (unitless)") # Table 1 (Adipose 63.4); MCSim Pfab
    pc_gut_dphp <- fixed(20)
    label("DPHP gut:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 7.4)
    pc_stomach_dphp <- fixed(7.4)
    label("DPHP stomach:blood partition coefficient (unitless)") # Table 1 (Gut surrogate 7.4); MCSim Pstb
    pc_rapidly_perfused_dphp <- fixed(3.7)
    label("DPHP rapidly-perfused:blood partition coefficient (unitless)") # Table 1 (Rapidly perfused 3.7); MCSim Prpdb
    pc_slowly_perfused_dphp <- fixed(3.29)
    label("DPHP slowly-perfused:blood partition coefficient (unitless)") # Table 1 (Muscle 3.29); MCSim Pspdb
    pc_liver_dphp <- fixed(4.22)
    label("DPHP liver:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 5.89)

    kp_rbc_mphp <- fixed(31.84)
    label("MPHP blood-cell:plasma partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 6.67)
    pc_fat_mphp <- fixed(29.10)
    label("MPHP fat:blood partition coefficient (unitless)") # Table 1 (Adipose 29.10); MCSim PfaM
    pc_gut_mphp <- fixed(38.57)
    label("MPHP gut:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 25.2)
    pc_stomach_mphp <- fixed(25.2)
    label("MPHP stomach:blood partition coefficient (unitless)") # Table 1 (Gut surrogate 25.2); MCSim PstM
    pc_rapidly_perfused_mphp <- fixed(12.20)
    label("MPHP rapidly-perfused:blood partition coefficient (unitless)") # Table 1 (Spleen 12.20); MCSim PrpdM
    pc_slowly_perfused_mphp <- fixed(7.51)
    label("MPHP slowly-perfused:blood partition coefficient (unitless)") # Table 1 (Muscle 7.51); MCSim PspdM
    pc_liver_mphp <- fixed(14.92)
    label("MPHP liver:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 54.8)

    # =====================================================================
    # Plasma-protein-bound fractions (Table 4 calibrated)
    # =====================================================================
    fb_dphp <- fixed(0.991)
    label("Fraction of DPHP bound to plasma proteins (unitless)") # Table 4 calibrated posterior median (Table 3 in-silico 0.9975)
    fb_mphp <- fixed(0.975)
    label("Fraction of MPHP bound to plasma proteins (unitless)") # Table 4 calibrated posterior median (Table 3 in-silico 0.9854)

    # =====================================================================
    # Microsomal metabolism inputs (MCSim code; half-lives Table 4 calibrated)
    # =====================================================================
    mpy <- fixed(34)
    label("Hepatic microsomal protein yield; per g liver (mg/g)") # Table 3 / MCSim MPY
    mpygu <- fixed(3.9)
    label("Gut microsomal protein yield, per gram of gut (mg/g)") # Table 3 / MCSim MPYgu
    incub_vol <- fixed(1)
    label("In vitro incubation volume (mL)") # MCSim Incub_vol
    microsome_prot <- fixed(0.5)
    label("In vitro microsomal protein amount (mg)") # MCSim Microsome_prot
    dphp_half_life <- fixed(4.38)
    label("DPHP -> MPHP hepatic metabolic half-life (min)") # Table 4 calibrated posterior median (Table 3 default 3)
    dphp_gut_half_life <- fixed(56.80)
    label("DPHP -> MPHP gut metabolic half-life (min)") # Table 4 calibrated posterior median (Table 3 default 60)
    mphp_half_life <- fixed(8.0486)
    label("MPHP -> OH-/cx-MPHP hepatic metabolic half-life (min)") # Table 3 / MCSim (experimental in vitro)
    frac_metab_moh <- fixed(0.24)
    label("Fraction of metabolised MPHP forming OH-MPHP (unitless)") # Table 4 calibrated posterior median (FracMetab_OH)
    frac_metab_cx <- fixed(0.011)
    label("Fraction of metabolised MPHP forming cx-MPHP (unitless)") # Table 4 calibrated posterior median (FracMetab_cx)

    # =====================================================================
    # Oral dose split and gastrointestinal / lymphatic absorption
    # (MCSim code defaults; per-volunteer local values not tabulated)
    # =====================================================================
    frac_dose_hep <- fixed(0.1)
    label("Fraction of oral dose entering the hepatic route (unitless)") # Table 3 / MCSim default FracDOSEHep
    frac_dose_lymph <- fixed(0.05)
    label("Fraction of oral dose entering the lymphatic route (unitless)") # Table 3 / MCSim default FracDOSELymph
    drinktime <- fixed(0.25)
    label("Time taken to consume the dose (h)") # Table 3 / MCSim DRINKTIME
    bellyperm <- fixed(0.685)
    label("DPHP absorption rate from stomach, hepatic route (1/h)") # Table 3 / MCSim BELLYPERM
    giperm1 <- fixed(5.1)
    label("DPHP absorption rate from GI tract to gut cmt 1, hepatic route (1/h)") # Table 3 / MCSim GIPERM1
    giperm2 <- fixed(5.1)
    label("DPHP transfer rate from gut cmt 1 to gut cmt 2 (1/h)") # MCSim GIPERM2
    bellypermlymph <- fixed(0.685)
    label("DPHP absorption rate from stomach, lymphatic route (1/h)") # Table 3 / MCSim BELLYPERMlymph
    gipermlymph <- fixed(5.1)
    label("DPHP absorption rate from GI tract, lymphatic route (1/h)") # Table 3 / MCSim GIPERMlymph
    k1lymph <- fixed(0.2)
    label("DPHP transfer rate from lymph into venous blood (1/h)") # Table 3 / MCSim K1Lymph
    kemax <- fixed(10.2)
    label("Maximum gastric emptying rate (1/h)") # Table 3 / MCSim KEMAX
    kemin <- fixed(0.005)
    label("Minimum gastric emptying rate constant (unitless)") # Table 3 / MCSim KEMIN

    # =====================================================================
    # First-order bile / gut / urinary elimination rates (Table 4 calibrated)
    # =====================================================================
    k1_dphp_liver <- fixed(3.09)
    label("DPHP elimination rate from liver into bile (1/h)") # Table 4 calibrated posterior median (Table 3 default 10)
    k1_mphp_liver <- fixed(0.9)
    label("MPHP elimination rate from liver into bile (1/h)") # Table 4 calibrated posterior median (Table 3 default 1)
    k1_dphp_gut <- fixed(0.3)
    label("DPHP elimination rate from gut into bowel (1/h)") # Table 4 calibrated posterior median (Table 3 default 0.1)
    k1_mphp_gut <- fixed(0.4)
    label("MPHP elimination rate from gut into bowel (1/h)") # Table 4 calibrated posterior median, second 'K1_DPHP_Gut' row (Table 3 default 0.1)
    k1_moh <- fixed(0.973)
    label("OH-MPHP first-order elimination rate from blood to urine (1/h)") # Table 4 calibrated posterior median (Table 3 default 0.1)
    k1_cx <- fixed(0.778)
    label("cx-MPHP first-order elimination rate from blood to urine (1/h)") # Table 4 calibrated posterior median (Table 3 default 0.1)

    # =====================================================================
    # Structural switches and the enterohepatic bile-transit delay
    # =====================================================================
    gutswitch <- fixed(1)
    label("Gut cmt1 -> cmt2 transfer switch; 1 = on (unitless)") # MCSim Gutswitch (final model = 1)
    lymphswitch <- fixed(1)
    label("Lymph-to-blood and gut-to-bowel switch; 1 = on (unitless)") # MCSim Lymphswitch (final model = 1)
    tau <- fixed(8)
    label("Enterohepatic bile-transit delay, liver to gut (h)") # MCSim Dynamics tau = 8

    # =====================================================================
    # Additive residual error per output (Table 4 calibrated posterior SDs)
    # =====================================================================
    addSd <- 0.018
    label("Additive residual SD, blood DPHP (mg/L)") # Table 4 sigma_DPHP
    addSd_Cc_mphp <- 0.019
    label("Additive residual SD, blood MPHP (mg/L)") # Table 4 sigma_MPHP
    addSd_Rurine_ohmphp <- 0.01
    label("Additive residual SD, OH-MPHP urinary rate (mg/h)") # Table 4 sigma_OH
    addSd_Rurine_cxmphp <- 0.0005
    label("Additive residual SD, cx-MPHP urinary rate (mg/h)") # Table 4 sigma_cx
  })

  model({
    # =====================================================================
    # Body weight (covariate) and the Gelman volume/flow reparameterisation
    # (MCSim Initialize block). Blood is 55% plasma / 45% red blood cells.
    # =====================================================================
    BW <- WT
    BWc <- BW^cae
    VplasC <- 0.55 * fvol_blood
    HEME <- 1 - VplasC / fvol_blood
    VRBC <- HEME * fvol_blood

    Qcci <- fq_rapidly_perfused + fq_slowly_perfused + fq_hepatic_artery + fq_fat + fq_stomach + fq_gut
    Qrpdci <- fq_rapidly_perfused / Qcci
    Qspdci <- fq_slowly_perfused / Qcci
    Qhepartci <- fq_hepatic_artery / Qcci
    Qfaci <- fq_fat / Qcci
    Qstci <- fq_stomach / Qcci
    Qguci <- fq_gut / Qcci

    Vti <- (1 - f_vascularized) + fvol_rapidly_perfused + fvol_slowly_perfused + fvol_liver + fvol_fat + fvol_stomach + fvol_gut +
      VplasC + VRBC + fvol_lymph
    Vguci <- fvol_gut / Vti
    Vstci <- fvol_stomach / Vti
    Vfaci <- fvol_fat / Vti
    Vlici <- fvol_liver / Vti
    Vspdci <- fvol_slowly_perfused / Vti
    Vrpdci <- fvol_rapidly_perfused / Vti
    Vbldci <- fvol_blood / Vti
    Vplasci <- VplasC / Vti
    VRBCci <- VRBC / Vti
    Vlymphci <- fvol_lymph / Vti

    # tissue volumes (L; density 1)
    Vfa <- Vfaci * BW
    Vgu <- Vguci * BW
    Vst <- Vstci * BW
    Vspd <- Vspdci * BW
    Vli <- Vlici * BW
    Vrpd <- Vrpdci * BW
    Vlymph <- Vlymphci * BW
    VRB <- VRBCci * BW
    Vbld <- Vbldci * BW
    Vplas <- Vplasci * BW

    # blood flows (L/h)
    QC <- qcc * BWc
    Qfa <- Qfaci * QC
    Qgu <- Qguci * QC
    Qst <- Qstci * QC
    Qrpd <- Qrpdci * QC
    Qspd <- Qspdci * QC
    Qhepart <- Qhepartci * QC
    Qli <- Qhepart + Qst + Qgu
    QCMC <- Qhepart + Qgu + Qst + Qfa + Qrpd + Qspd

    # =====================================================================
    # In vivo intrinsic clearances (L/h), scaled from in vitro half-lives
    # =====================================================================
    ClintDPHP <- (0.693 / dphp_half_life) * (incub_vol / microsome_prot) * mpy * Vli * 60
    ClintDPHPgu <- (0.693 / dphp_gut_half_life) * (incub_vol / microsome_prot) * mpygu * Vgu * 60
    ClintMPHP <- (0.693 / mphp_half_life) * (incub_vol / microsome_prot) * mpy * Vli * 60

    # =====================================================================
    # Enterohepatic bile-transit delays (DDE; solve with method='dop853')
    # =====================================================================
    Ali_lag <- delay(Ali, tau)
    AliM_lag <- delay(AliM, tau)

    # =====================================================================
    # DPHP tissue and venous-equilibrium concentrations (mg/L)
    # =====================================================================
    Cfa <- Afa / Vfa
    Cgu1 <- Agu1 / Vgu
    Cgu2 <- Agu2 / Vgu
    Cst <- Ast / Vst
    Cspd <- Aspd / Vspd
    Crpd <- Arpd / Vrpd
    Cli <- Ali / Vli
    CVfa <- Cfa / pc_fat_dphp
    CVgu1 <- Cgu1 / pc_gut_dphp
    CVgu2 <- Cgu2 / pc_gut_dphp
    CVst <- Cst / pc_stomach_dphp
    CVspd <- Cspd / pc_slowly_perfused_dphp
    CVli <- Cli / pc_liver_dphp
    CVrpd <- Crpd / pc_rapidly_perfused_dphp
    GPER <- kemax / (1 + kemin * Cst)
    CV <- ((CVfa * Qfa) + (CVrpd * Qrpd) + (CVspd * Qspd) + (CVli * Qli)) / QCMC
    CA_DPHP <- (Aplasm_DPHP * (1 - fb_dphp)) / Vplas
    # Cellular RBC concentration (mg/L). The deposited code reuses the name
    # CRBC_DPHP for a CalcOutputs nmol/L quantity; in the dynamics it is the
    # RBC amount per RBC volume. See the vignette Assumptions section.
    CRBCc_DPHP <- ARBC_DPHP / VRB
    rRBC_DPHP <- CA_DPHP - CRBCc_DPHP / kp_rbc_dphp

    # DPHP metabolism rates (well-stirred hepatic / gut clearance, mg/h)
    rMetHepDPHP <- ((Qli * ClintDPHP) / (Qli + ClintDPHP / kp_rbc_dphp)) * CVli
    rMetGutDPHP <- ((Qgu * ClintDPHPgu) / (Qgu + ClintDPHPgu / kp_rbc_dphp)) * CVgu1

    # =====================================================================
    # MPHP tissue and venous-equilibrium concentrations (mg/L)
    # =====================================================================
    CguM <- AguM / Vgu
    CstM <- AstM / Vst
    CfaM <- AfaM / Vfa
    CliM <- AliM / Vli
    CspdM <- AspdM / Vspd
    CrpdM <- ArpdM / Vrpd
    CVguM <- CguM / pc_gut_mphp
    CVstM <- CstM / pc_stomach_mphp
    CVfaM <- CfaM / pc_fat_mphp
    CVliM <- CliM / pc_liver_mphp
    CVspdM <- CspdM / pc_slowly_perfused_mphp
    CVrpdM <- CrpdM / pc_rapidly_perfused_mphp
    CVM <- ((CVliM * Qli) + (CVfaM * Qfa) + (CVspdM * Qspd) + (CVrpdM * Qrpd)) / QCMC
    CA_MPHP <- (Aplasm_MPHP * (1 - fb_mphp)) / Vplas
    CRBCc_MPHP <- ARBC_MPHP / VRB
    rRBC_MPHP <- CA_MPHP - CRBCc_MPHP / kp_rbc_mphp

    # MPHP metabolism rate (mg/h)
    rMetHepMPHP <- ((Qli * ClintMPHP) / (Qli + ClintMPHP / kp_rbc_mphp)) * CVliM

    # =====================================================================
    # DPHP differential equations (dose into ABellyH/ABellylymph/ABowel via
    # bioavailability; absorbed fractions enter here as zero-order inputs)
    # =====================================================================
    d/dt(ABellyH) <- -(GPER * ABellyH) - (bellyperm * ABellyH)
    d/dt(AGiTractH) <- (GPER * ABellyH) - (giperm1 * AGiTractH)
    d/dt(Ast) <- Qst * (CA_DPHP - CVst) + bellyperm * ABellyH
    d/dt(Agu1) <- (giperm1 * AGiTractH) - rMetGutDPHP - (gutswitch * giperm2 * Agu1)
    d/dt(Agu2) <- Qgu * (CA_DPHP - CVgu2) + (gutswitch * giperm2 * Agu1) -
      (lymphswitch * k1_dphp_gut * Agu2) + (k1_dphp_liver * Ali_lag)
    d/dt(AMgu) <- rMetGutDPHP
    d/dt(Ali) <- (Qhepart * CA_DPHP) + (Qst * CVst) + (Qgu * CVgu2) -
      (Qli * CVli) - rMetHepDPHP - (k1_dphp_liver * Ali)
    d/dt(AMli) <- rMetHepDPHP
    d/dt(ABile) <- k1_dphp_liver * (Ali - Ali_lag)
    d/dt(Afa) <- Qfa * (CA_DPHP - CVfa)
    d/dt(Arpd) <- Qrpd * (CA_DPHP - CVrpd)
    d/dt(Aspd) <- Qspd * (CA_DPHP - CVspd)
    d/dt(ARBC_DPHP) <- rRBC_DPHP
    d/dt(Aplasm_DPHP) <- QCMC * (CV - CA_DPHP) - rRBC_DPHP +
      lymphswitch * Alymph * k1lymph
    d/dt(ABellylymph) <- -(GPER * ABellylymph) - (bellypermlymph * ABellylymph)
    d/dt(AGiTractlymph) <- (GPER * ABellylymph) - (gipermlymph * AGiTractlymph)
    d/dt(Alymph) <- (bellypermlymph * ABellylymph) + (gipermlymph * AGiTractlymph) -
      lymphswitch * Alymph * k1lymph
    d/dt(ABowel) <- lymphswitch * k1_dphp_gut * Agu2

    # =====================================================================
    # MPHP differential equations
    # =====================================================================
    d/dt(AMliM) <- rMetHepMPHP
    d/dt(AliM) <- (Qhepart * CA_MPHP) + (Qst * CVstM) + (Qgu * CVguM) -
      (Qli * CVliM) + rMetHepDPHP - rMetHepMPHP - (k1_mphp_liver * AliM)
    d/dt(ABileM) <- k1_mphp_liver * (AliM - AliM_lag)
    d/dt(AstM) <- Qst * (CA_MPHP - CVstM)
    d/dt(AguM) <- Qgu * (CA_MPHP - CVguM) + rMetGutDPHP -
      (lymphswitch * k1_mphp_gut * AguM) + (k1_mphp_liver * AliM_lag)
    d/dt(ABowelM) <- k1_mphp_gut * AguM
    d/dt(AfaM) <- Qfa * (CA_MPHP - CVfaM)
    d/dt(AspdM) <- Qspd * (CA_MPHP - CVspdM)
    d/dt(ArpdM) <- Qrpd * (CA_MPHP - CVrpdM)
    d/dt(ARBC_MPHP) <- rRBC_MPHP
    d/dt(Aplasm_MPHP) <- QCMC * (CVM - CA_MPHP) - rRBC_MPHP

    # =====================================================================
    # Second-order urinary metabolites (OH-MPHP and cx-MPHP)
    # =====================================================================
    d/dt(AMMPHPB_MOH) <- rMetHepMPHP * frac_metab_moh * (mwmphpoh / mwmphp) -
      (k1_moh * AMMPHPB_MOH)
    d/dt(AMMPHPB_cx) <- rMetHepMPHP * frac_metab_cx * (mwmphpcx / mwmphp) -
      (k1_cx * AMMPHPB_cx)
    d/dt(AMMPHPU_MOH) <- k1_moh * AMMPHPB_MOH
    d/dt(AMMPHPU_cx) <- k1_cx * AMMPHPB_cx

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
    # Observations. Blood (plasma + RBC) concentrations and urinary rates,
    # the four quantities compared in the Bayesian calibration (Eqs 7-10).
    # =====================================================================
    Cc <- (Aplasm_DPHP + ARBC_DPHP) / Vbld
    Cc_mphp <- (Aplasm_MPHP + ARBC_MPHP) / Vbld
    Rurine_ohmphp <- AMMPHPB_MOH * k1_moh
    Rurine_cxmphp <- AMMPHPB_cx * k1_cx

    Cc ~ add(addSd)
    Cc_mphp ~ add(addSd_Cc_mphp)
    Rurine_ohmphp ~ add(addSd_Rurine_ohmphp)
    Rurine_cxmphp ~ add(addSd_Rurine_cxmphp)
  })
}
