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
    "BELLYPERM",
    "BELLYPERMlymph",
    "CAE",
    "DPHP_GUT_half_life",
    "DPHP_half_life",
    "DRINKTIME",
    "FB_DPHP",
    "FB_MPHP",
    "FracDOSEHep",
    "FracDOSELymph",
    "FracMetabMOH",
    "FracMetabcx",
    "GIPERM1",
    "GIPERM2",
    "GIPERMlymph",
    "Gutswitch",
    "Incub_vol",
    "K1Lymph",
    "K1_DPHP_GUT",
    "K1_DPHP_LIVER",
    "K1_MOH",
    "K1_MPHP_GUT",
    "K1_MPHP_LIVER",
    "K1_cx",
    "KEMAX",
    "KEMIN",
    "Lymphswitch",
    "MPHP_half_life",
    "MPY",
    "MPYgu",
    "MWMPHP",
    "MWMPHPOH",
    "MWMPHPcx",
    "Microsome_prot",
    "PbaM",
    "Pbab",
    "PfaM",
    "Pfab",
    "PguM",
    "Pgub",
    "PliM",
    "Plib",
    "PrpdM",
    "Prpdb",
    "PspdM",
    "Pspdb",
    "PstM",
    "Pstb",
    "QfaC",
    "QguC",
    "QhepartC",
    "QrpdC",
    "QspdC",
    "QstC",
    "VBldC",
    "VfaC",
    "VguC",
    "VliC",
    "VlymphC",
    "VrpdC",
    "VspdC",
    "VstC"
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
    MWMPHP <- fixed(306.41)
    label("MPHP molecular weight (g/mol)") # MCSim MWMPHP
    MWMPHPOH <- fixed(322.39)
    label("OH-MPHP molecular weight (g/mol)") # MCSim MWMPHPOH
    MWMPHPcx <- fixed(336.37)
    label("cx-MPHP molecular weight (g/mol)") # MCSim MWMPHPcx

    # =====================================================================
    # Cardiac output and fractional tissue volumes / blood flows
    # (MCSim code; see Table 3 for the documented distributions)
    # =====================================================================
    CAE <- fixed(0.75)
    label("Cardiac allometric exponent (unitless)") # MCSim CAE
    QCC <- fixed(11.22)
    label("Cardiac allometric constant; L/h/kg^CAE (not stated)") # MCSim QCC
    VT <- fixed(0.95)
    label("Proportion of vascularised tissue (unitless)") # MCSim VT

    VfaC <- fixed(0.195)
    label("Fat volume as fraction of body weight (unitless)") # MCSim VfaC
    VguC <- fixed(0.067)
    label("Gut volume as fraction of body weight (unitless)") # MCSim VguC
    VstC <- fixed(0.0158)
    label("Stomach volume as fraction of body weight (unitless)") # MCSim VstC
    VspdC <- fixed(0.4714)
    label("Slowly-perfused tissue volume as fraction of body weight (unitless)") # MCSim VspdC
    VrpdC <- fixed(0.033)
    label("Rapidly-perfused tissue volume as fraction of body weight (unitless)") # MCSim VrpdC
    VliC <- fixed(0.0203)
    label("Liver volume as fraction of body weight (unitless)") # MCSim VliC
    VlymphC <- fixed(0.0036)
    label("Lymph volume as fraction of body weight (unitless)") # MCSim VlymphC
    VBldC <- fixed(0.05)
    label("Blood volume as fraction of body weight (unitless)") # MCSim VBldC

    QhepartC <- fixed(0.06)
    label("Hepatic-artery flow as fraction of cardiac output (unitless)") # MCSim QhepartC
    QguC <- fixed(0.17)
    label("Gut flow as fraction of cardiac output (unitless)") # MCSim QguC
    QstC <- fixed(0.01)
    label("Stomach flow as fraction of cardiac output (unitless)") # MCSim QstC
    QspdC <- fixed(0.27)
    label("Slowly-perfused flow as fraction of cardiac output (unitless)") # MCSim QspdC
    QrpdC <- fixed(0.42)
    label("Rapidly-perfused flow as fraction of cardiac output (unitless)") # MCSim QrpdC
    QfaC <- fixed(0.05)
    label("Fat flow as fraction of cardiac output (unitless)") # MCSim QfaC

    # =====================================================================
    # Tissue:blood partition coefficients
    # DPHP calibrated (Table 4): Pbab, Pgub, Plib; others in-silico (Table 1)
    # MPHP calibrated (Table 4): PbaM, PliM, PguM; others in-silico (Table 1)
    # =====================================================================
    Pbab <- fixed(22.92)
    label("DPHP blood-cell:plasma partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 3.01)
    Pfab <- fixed(63.38)
    label("DPHP fat:blood partition coefficient (unitless)") # Table 1 (Adipose 63.4); MCSim Pfab
    Pgub <- fixed(20)
    label("DPHP gut:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 7.4)
    Pstb <- fixed(7.4)
    label("DPHP stomach:blood partition coefficient (unitless)") # Table 1 (Gut surrogate 7.4); MCSim Pstb
    Prpdb <- fixed(3.7)
    label("DPHP rapidly-perfused:blood partition coefficient (unitless)") # Table 1 (Rapidly perfused 3.7); MCSim Prpdb
    Pspdb <- fixed(3.29)
    label("DPHP slowly-perfused:blood partition coefficient (unitless)") # Table 1 (Muscle 3.29); MCSim Pspdb
    Plib <- fixed(4.22)
    label("DPHP liver:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 5.89)

    PbaM <- fixed(31.84)
    label("MPHP blood-cell:plasma partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 6.67)
    PfaM <- fixed(29.10)
    label("MPHP fat:blood partition coefficient (unitless)") # Table 1 (Adipose 29.10); MCSim PfaM
    PguM <- fixed(38.57)
    label("MPHP gut:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 25.2)
    PstM <- fixed(25.2)
    label("MPHP stomach:blood partition coefficient (unitless)") # Table 1 (Gut surrogate 25.2); MCSim PstM
    PrpdM <- fixed(12.20)
    label("MPHP rapidly-perfused:blood partition coefficient (unitless)") # Table 1 (Spleen 12.20); MCSim PrpdM
    PspdM <- fixed(7.51)
    label("MPHP slowly-perfused:blood partition coefficient (unitless)") # Table 1 (Muscle 7.51); MCSim PspdM
    PliM <- fixed(14.92)
    label("MPHP liver:blood partition coefficient (unitless)") # Table 4 calibrated posterior median (Table 1 in-silico 54.8)

    # =====================================================================
    # Plasma-protein-bound fractions (Table 4 calibrated)
    # =====================================================================
    FB_DPHP <- fixed(0.991)
    label("Fraction of DPHP bound to plasma proteins (unitless)") # Table 4 calibrated posterior median (Table 3 in-silico 0.9975)
    FB_MPHP <- fixed(0.975)
    label("Fraction of MPHP bound to plasma proteins (unitless)") # Table 4 calibrated posterior median (Table 3 in-silico 0.9854)

    # =====================================================================
    # Microsomal metabolism inputs (MCSim code; half-lives Table 4 calibrated)
    # =====================================================================
    MPY <- fixed(34)
    label("Hepatic microsomal protein yield; per g liver (mg/g)") # Table 3 / MCSim MPY
    MPYgu <- fixed(3.9)
    label("Gut microsomal protein yield, per gram of gut (mg/g)") # Table 3 / MCSim MPYgu
    Incub_vol <- fixed(1)
    label("In vitro incubation volume (mL)") # MCSim Incub_vol
    Microsome_prot <- fixed(0.5)
    label("In vitro microsomal protein amount (mg)") # MCSim Microsome_prot
    DPHP_half_life <- fixed(4.38)
    label("DPHP -> MPHP hepatic metabolic half-life (min)") # Table 4 calibrated posterior median (Table 3 default 3)
    DPHP_GUT_half_life <- fixed(56.80)
    label("DPHP -> MPHP gut metabolic half-life (min)") # Table 4 calibrated posterior median (Table 3 default 60)
    MPHP_half_life <- fixed(8.0486)
    label("MPHP -> OH-/cx-MPHP hepatic metabolic half-life (min)") # Table 3 / MCSim (experimental in vitro)
    FracMetabMOH <- fixed(0.24)
    label("Fraction of metabolised MPHP forming OH-MPHP (unitless)") # Table 4 calibrated posterior median (FracMetab_OH)
    FracMetabcx <- fixed(0.011)
    label("Fraction of metabolised MPHP forming cx-MPHP (unitless)") # Table 4 calibrated posterior median (FracMetab_cx)

    # =====================================================================
    # Oral dose split and gastrointestinal / lymphatic absorption
    # (MCSim code defaults; per-volunteer local values not tabulated)
    # =====================================================================
    FracDOSEHep <- fixed(0.1)
    label("Fraction of oral dose entering the hepatic route (unitless)") # Table 3 / MCSim default FracDOSEHep
    FracDOSELymph <- fixed(0.05)
    label("Fraction of oral dose entering the lymphatic route (unitless)") # Table 3 / MCSim default FracDOSELymph
    DRINKTIME <- fixed(0.25)
    label("Time taken to consume the dose (h)") # Table 3 / MCSim DRINKTIME
    BELLYPERM <- fixed(0.685)
    label("DPHP absorption rate from stomach, hepatic route (1/h)") # Table 3 / MCSim BELLYPERM
    GIPERM1 <- fixed(5.1)
    label("DPHP absorption rate from GI tract to gut cmt 1, hepatic route (1/h)") # Table 3 / MCSim GIPERM1
    GIPERM2 <- fixed(5.1)
    label("DPHP transfer rate from gut cmt 1 to gut cmt 2 (1/h)") # MCSim GIPERM2
    BELLYPERMlymph <- fixed(0.685)
    label("DPHP absorption rate from stomach, lymphatic route (1/h)") # Table 3 / MCSim BELLYPERMlymph
    GIPERMlymph <- fixed(5.1)
    label("DPHP absorption rate from GI tract, lymphatic route (1/h)") # Table 3 / MCSim GIPERMlymph
    K1Lymph <- fixed(0.2)
    label("DPHP transfer rate from lymph into venous blood (1/h)") # Table 3 / MCSim K1Lymph
    KEMAX <- fixed(10.2)
    label("Maximum gastric emptying rate (1/h)") # Table 3 / MCSim KEMAX
    KEMIN <- fixed(0.005)
    label("Minimum gastric emptying rate constant (unitless)") # Table 3 / MCSim KEMIN

    # =====================================================================
    # First-order bile / gut / urinary elimination rates (Table 4 calibrated)
    # =====================================================================
    K1_DPHP_LIVER <- fixed(3.09)
    label("DPHP elimination rate from liver into bile (1/h)") # Table 4 calibrated posterior median (Table 3 default 10)
    K1_MPHP_LIVER <- fixed(0.9)
    label("MPHP elimination rate from liver into bile (1/h)") # Table 4 calibrated posterior median (Table 3 default 1)
    K1_DPHP_GUT <- fixed(0.3)
    label("DPHP elimination rate from gut into bowel (1/h)") # Table 4 calibrated posterior median (Table 3 default 0.1)
    K1_MPHP_GUT <- fixed(0.4)
    label("MPHP elimination rate from gut into bowel (1/h)") # Table 4 calibrated posterior median, second 'K1_DPHP_Gut' row (Table 3 default 0.1)
    K1_MOH <- fixed(0.973)
    label("OH-MPHP first-order elimination rate from blood to urine (1/h)") # Table 4 calibrated posterior median (Table 3 default 0.1)
    K1_cx <- fixed(0.778)
    label("cx-MPHP first-order elimination rate from blood to urine (1/h)") # Table 4 calibrated posterior median (Table 3 default 0.1)

    # =====================================================================
    # Structural switches and the enterohepatic bile-transit delay
    # =====================================================================
    Gutswitch <- fixed(1)
    label("Gut cmt1 -> cmt2 transfer switch; 1 = on (unitless)") # MCSim Gutswitch (final model = 1)
    Lymphswitch <- fixed(1)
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
    BWc <- BW^CAE
    VplasC <- 0.55 * VBldC
    HEME <- 1 - VplasC / VBldC
    VRBC <- HEME * VBldC

    Qcci <- QrpdC + QspdC + QhepartC + QfaC + QstC + QguC
    Qrpdci <- QrpdC / Qcci
    Qspdci <- QspdC / Qcci
    Qhepartci <- QhepartC / Qcci
    Qfaci <- QfaC / Qcci
    Qstci <- QstC / Qcci
    Qguci <- QguC / Qcci

    Vti <- (1 - VT) + VrpdC + VspdC + VliC + VfaC + VstC + VguC +
      VplasC + VRBC + VlymphC
    Vguci <- VguC / Vti
    Vstci <- VstC / Vti
    Vfaci <- VfaC / Vti
    Vlici <- VliC / Vti
    Vspdci <- VspdC / Vti
    Vrpdci <- VrpdC / Vti
    Vbldci <- VBldC / Vti
    Vplasci <- VplasC / Vti
    VRBCci <- VRBC / Vti
    Vlymphci <- VlymphC / Vti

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
    QC <- QCC * BWc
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
    ClintDPHP <- (0.693 / DPHP_half_life) * (Incub_vol / Microsome_prot) * MPY * Vli * 60
    ClintDPHPgu <- (0.693 / DPHP_GUT_half_life) * (Incub_vol / Microsome_prot) * MPYgu * Vgu * 60
    ClintMPHP <- (0.693 / MPHP_half_life) * (Incub_vol / Microsome_prot) * MPY * Vli * 60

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
    CVfa <- Cfa / Pfab
    CVgu1 <- Cgu1 / Pgub
    CVgu2 <- Cgu2 / Pgub
    CVst <- Cst / Pstb
    CVspd <- Cspd / Pspdb
    CVli <- Cli / Plib
    CVrpd <- Crpd / Prpdb
    GPER <- KEMAX / (1 + KEMIN * Cst)
    CV <- ((CVfa * Qfa) + (CVrpd * Qrpd) + (CVspd * Qspd) + (CVli * Qli)) / QCMC
    CA_DPHP <- (Aplasm_DPHP * (1 - FB_DPHP)) / Vplas
    # Cellular RBC concentration (mg/L). The deposited code reuses the name
    # CRBC_DPHP for a CalcOutputs nmol/L quantity; in the dynamics it is the
    # RBC amount per RBC volume. See the vignette Assumptions section.
    CRBCc_DPHP <- ARBC_DPHP / VRB
    rRBC_DPHP <- CA_DPHP - CRBCc_DPHP / Pbab

    # DPHP metabolism rates (well-stirred hepatic / gut clearance, mg/h)
    rMetHepDPHP <- ((Qli * ClintDPHP) / (Qli + ClintDPHP / Pbab)) * CVli
    rMetGutDPHP <- ((Qgu * ClintDPHPgu) / (Qgu + ClintDPHPgu / Pbab)) * CVgu1

    # =====================================================================
    # MPHP tissue and venous-equilibrium concentrations (mg/L)
    # =====================================================================
    CguM <- AguM / Vgu
    CstM <- AstM / Vst
    CfaM <- AfaM / Vfa
    CliM <- AliM / Vli
    CspdM <- AspdM / Vspd
    CrpdM <- ArpdM / Vrpd
    CVguM <- CguM / PguM
    CVstM <- CstM / PstM
    CVfaM <- CfaM / PfaM
    CVliM <- CliM / PliM
    CVspdM <- CspdM / PspdM
    CVrpdM <- CrpdM / PrpdM
    CVM <- ((CVliM * Qli) + (CVfaM * Qfa) + (CVspdM * Qspd) + (CVrpdM * Qrpd)) / QCMC
    CA_MPHP <- (Aplasm_MPHP * (1 - FB_MPHP)) / Vplas
    CRBCc_MPHP <- ARBC_MPHP / VRB
    rRBC_MPHP <- CA_MPHP - CRBCc_MPHP / PbaM

    # MPHP metabolism rate (mg/h)
    rMetHepMPHP <- ((Qli * ClintMPHP) / (Qli + ClintMPHP / PbaM)) * CVliM

    # =====================================================================
    # DPHP differential equations (dose into ABellyH/ABellylymph/ABowel via
    # bioavailability; absorbed fractions enter here as zero-order inputs)
    # =====================================================================
    d/dt(ABellyH) <- -(GPER * ABellyH) - (BELLYPERM * ABellyH)
    d/dt(AGiTractH) <- (GPER * ABellyH) - (GIPERM1 * AGiTractH)
    d/dt(Ast) <- Qst * (CA_DPHP - CVst) + BELLYPERM * ABellyH
    d/dt(Agu1) <- (GIPERM1 * AGiTractH) - rMetGutDPHP - (Gutswitch * GIPERM2 * Agu1)
    d/dt(Agu2) <- Qgu * (CA_DPHP - CVgu2) + (Gutswitch * GIPERM2 * Agu1) -
      (Lymphswitch * K1_DPHP_GUT * Agu2) + (K1_DPHP_LIVER * Ali_lag)
    d/dt(AMgu) <- rMetGutDPHP
    d/dt(Ali) <- (Qhepart * CA_DPHP) + (Qst * CVst) + (Qgu * CVgu2) -
      (Qli * CVli) - rMetHepDPHP - (K1_DPHP_LIVER * Ali)
    d/dt(AMli) <- rMetHepDPHP
    d/dt(ABile) <- K1_DPHP_LIVER * (Ali - Ali_lag)
    d/dt(Afa) <- Qfa * (CA_DPHP - CVfa)
    d/dt(Arpd) <- Qrpd * (CA_DPHP - CVrpd)
    d/dt(Aspd) <- Qspd * (CA_DPHP - CVspd)
    d/dt(ARBC_DPHP) <- rRBC_DPHP
    d/dt(Aplasm_DPHP) <- QCMC * (CV - CA_DPHP) - rRBC_DPHP +
      Lymphswitch * Alymph * K1Lymph
    d/dt(ABellylymph) <- -(GPER * ABellylymph) - (BELLYPERMlymph * ABellylymph)
    d/dt(AGiTractlymph) <- (GPER * ABellylymph) - (GIPERMlymph * AGiTractlymph)
    d/dt(Alymph) <- (BELLYPERMlymph * ABellylymph) + (GIPERMlymph * AGiTractlymph) -
      Lymphswitch * Alymph * K1Lymph
    d/dt(ABowel) <- Lymphswitch * K1_DPHP_GUT * Agu2

    # =====================================================================
    # MPHP differential equations
    # =====================================================================
    d/dt(AMliM) <- rMetHepMPHP
    d/dt(AliM) <- (Qhepart * CA_MPHP) + (Qst * CVstM) + (Qgu * CVguM) -
      (Qli * CVliM) + rMetHepDPHP - rMetHepMPHP - (K1_MPHP_LIVER * AliM)
    d/dt(ABileM) <- K1_MPHP_LIVER * (AliM - AliM_lag)
    d/dt(AstM) <- Qst * (CA_MPHP - CVstM)
    d/dt(AguM) <- Qgu * (CA_MPHP - CVguM) + rMetGutDPHP -
      (Lymphswitch * K1_MPHP_GUT * AguM) + (K1_MPHP_LIVER * AliM_lag)
    d/dt(ABowelM) <- K1_MPHP_GUT * AguM
    d/dt(AfaM) <- Qfa * (CA_MPHP - CVfaM)
    d/dt(AspdM) <- Qspd * (CA_MPHP - CVspdM)
    d/dt(ArpdM) <- Qrpd * (CA_MPHP - CVrpdM)
    d/dt(ARBC_MPHP) <- rRBC_MPHP
    d/dt(Aplasm_MPHP) <- QCMC * (CVM - CA_MPHP) - rRBC_MPHP

    # =====================================================================
    # Second-order urinary metabolites (OH-MPHP and cx-MPHP)
    # =====================================================================
    d/dt(AMMPHPB_MOH) <- rMetHepMPHP * FracMetabMOH * (MWMPHPOH / MWMPHP) -
      (K1_MOH * AMMPHPB_MOH)
    d/dt(AMMPHPB_cx) <- rMetHepMPHP * FracMetabcx * (MWMPHPcx / MWMPHP) -
      (K1_cx * AMMPHPB_cx)
    d/dt(AMMPHPU_MOH) <- K1_MOH * AMMPHPB_MOH
    d/dt(AMMPHPU_cx) <- K1_cx * AMMPHPB_cx

    # =====================================================================
    # Bioavailability: oral dose split across the three absorption routes
    # =====================================================================
    f(ABellyH) <- FracDOSEHep
    dur(ABellyH) <- DRINKTIME
    f(ABellylymph) <- FracDOSELymph
    dur(ABellylymph) <- DRINKTIME
    f(ABowel) <- 1 - FracDOSEHep - FracDOSELymph
    dur(ABowel) <- DRINKTIME

    # =====================================================================
    # Observations. Blood (plasma + RBC) concentrations and urinary rates,
    # the four quantities compared in the Bayesian calibration (Eqs 7-10).
    # =====================================================================
    Cc <- (Aplasm_DPHP + ARBC_DPHP) / Vbld
    Cc_mphp <- (Aplasm_MPHP + ARBC_MPHP) / Vbld
    Rurine_ohmphp <- AMMPHPB_MOH * K1_MOH
    Rurine_cxmphp <- AMMPHPB_cx * K1_cx

    Cc ~ add(addSd)
    Cc_mphp ~ add(addSd_Cc_mphp)
    Rurine_ohmphp ~ add(addSd_Rurine_ohmphp)
    Rurine_cxmphp ~ add(addSd_Rurine_cxmphp)
  })
}
