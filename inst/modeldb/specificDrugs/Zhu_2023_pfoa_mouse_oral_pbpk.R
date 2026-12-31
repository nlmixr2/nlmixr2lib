Zhu_2023_pfoa_mouse_oral_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, route-specific; original implementation in mrgsolve).",
    "Preclinical (mouse). Perfluorooctanoic acid (PFOA) after a single ORAL",
    "(gastric gavage) dose in male CD-1 mice, from Zhu et al. 2023. Flow-limited",
    "perfusion model with a two-compartment gastrointestinal input (stomach +",
    "small intestine) feeding the liver through the portal route, plus liver,",
    "kidney, a glomerular-filtrate compartment with saturable renal reabsorption,",
    "lung and skin storage compartments and a lumped rest-of-body. The plasma",
    "state holds the FREE amount; only the free fraction of PFOA exchanges with",
    "tissues. Deterministic typical-value model (no IIV, no residual error):",
    "parameters were fitted by a Levenberg-Marquardt algorithm, not as mixed",
    "effects. Model time is HOURS."
  )
  reference <- paste(
    "Zhu Y, Pan Y, Yang L, Zhang W, Ji C, Zhu L, Dai J, Sheng N. (2023).",
    "Exploring Route-Specific Pharmacokinetics of PFAS in Mice by Coupling",
    "in Vivo Tests and Physiologically Based Toxicokinetic Models.",
    "Environ Health Perspect 131(12):127004. doi:10.1289/EHP11969.",
    "PMCID PMC10718298. Structural equations from the article (Eqs. 1-9);",
    "chemical parameters from the deposited model code (Supplemental 'Model",
    "Codes.txt', PFOA oral parameter set) and Table S7; physiological",
    "parameters from Table S6. Model structure modified by the authors from",
    "Chou & Lin (2019) Environ Int 129:408-422 and Loccisano et al. (2012)",
    "Reprod Toxicol 33(4):452-467."
  )
  vignette <- "Zhu_2023_pfas_route_specific_pbtk"

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL",
    amount = "ng"
  )

  dosing <- "stomach"

  # lung, rest, stomach, intestine and filtrate are not canonical compartment
  # names; plasma, liver, kidney, skin and urine are. All hold an amount (ng).
  paper_specific_compartments <- c(
    "plasma",
    "lung",
    "rest",
    "stomach",
    "intestine",
    "filtrate"
  )
  paper_specific_parameters <- c(
    "k_gastric_emptying_scaled",
    "kabsc",
    "kunabsc",
    "perfused_frac",
    "qfilc",
    "k_stomach_liver"
  )

  compartmentData <- list(
    plasma = list(analyte = "PFOA", units = "ng", specimen = "plasma", verified = TRUE),
    liver = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    filtrate = list(analyte = "PFOA", units = "ng", specimen = "urine", verified = TRUE),
    lung = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    rest = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    stomach = list(analyte = "PFOA", units = "ng", specimen = "administration site", verified = TRUE),
    intestine = list(analyte = "PFOA", units = "ng", specimen = "administration site", verified = TRUE),
    urine = list(analyte = "PFOA", units = "ng", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, male)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_range = "33 +/- 3 g",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = paste(
      "Single oral (gastric gavage) dose. Calibration set 1 mg/kg;",
      "validation set 5 mg/kg (Table S2, Groups 1-8)."
    ),
    regions = "China (laboratory study)",
    notes = paste(
      "Male CD-1 mice, 33 +/- 3 g, dosed with a mixed solution of PFHxS, PFOS",
      "and PFOA at equal concentrations; plasma, liver, kidney, lung and skin",
      "sampled at 4 h, 16 h and days 1, 2, 4, 8, 16, 32 (n = 4 per time).",
      "Parameters here are the single-compound PFOA oral set."
    )
  )

  ini({
    # =====================================================================
    # Deterministic PBTK: every value is a fixed literature/fitted constant,
    # so all are fixed(). Partition coefficients are carried on the log scale
    # (package convention; cf. Verner_2015_pfoa_pbpk.R). Chemical parameters
    # are the PFOA oral set from the deposited 'Model Codes.txt' (full
    # precision) and Table S7; physiology is Table S6.
    # =====================================================================

    # --- Chemical: tissue:plasma partition coefficients (log scale) -----
    lkp_liver    <- fixed(log(1.02858979)) ; label("Liver:plasma partition coefficient (unitless)")   # Model Codes.txt pars.oral PL; Table S7 PFOA oral 1.03
    lkp_kidney    <- fixed(log(0.04087181)) ; label("Kidney:plasma partition coefficient (unitless)")   # Model Codes.txt pars.oral PK; Table S7 PFOA oral 4.09E-2
    lkp_lung <- fixed(log(0.17605242)) ; label("Lung:plasma partition coefficient (unitless)")     # Model Codes.txt pars.oral PLung; Table S7 PFOA oral 0.18
    lkp_skin  <- fixed(log(0.19532406)) ; label("Skin (dermis):plasma partition coefficient (unitless)")  # Model Codes.txt pars.oral PDer; Table S7 PFOA oral 0.20
    lkp_rest <- fixed(log(0.25305482)) ; label("Rest-of-body:plasma partition coefficient (unitless)")   # Model Codes.txt pars.oral PRest; Table S7 PFOA oral 0.25

    # --- Chemical: binding, elimination, renal reabsorption, absorption -
    fu    <- fixed(0.02104425)  ; label("Free fraction of PFOA in plasma (unitless)")               # Model Codes.txt pars.oral Free; Table S7 PFOA 2.10E-2
    kbile  <- fixed(0.03223453)  ; label("Biliary elimination rate constant (1/h/g^-0.25)")     # Model Codes.txt pars.oral KbileC; Table S7 PFOA 3.22E-2
    kurine_scaled <- fixed(5.111845)    ; label("Urinary elimination rate constant (1/h/g^-0.25)")     # Model Codes.txt pars.oral KurineC; Table S7 PFOA 5.11
    vmax_renal_reabsorption_scaled     <- fixed(2.242729e4)  ; label("Maximal renal reabsorption rate (ng/h/g^0.75)")       # Model Codes.txt pars.oral Tmc; Table S7 PFOA 2.24E+04
    km_renal_reabsorption      <- fixed(7.344e4)     ; label("Renal transporter affinity constant (ng/mL)")              # Model Codes.txt pars.oral Kt; Table S7 PFOA 7.34E+04
    k_stomach_liver     <- fixed(0.09193679)  ; label("Gastric uptake rate constant into liver (1/h/g^-0.25)")   # Model Codes.txt pars.oral K0C; Table S7 PFOA 0.09
    kabsc   <- fixed(21.95354)    ; label("Intestinal absorption rate constant into liver (1/h/g^-0.25)")  # Model Codes.txt pars.oral Kabsc; Table S7 PFOA 21.95
    kunabsc <- fixed(1.360926e-11); label("Unabsorbed (fecal) rate constant (1/h/g^-0.25)")      # Model Codes.txt pars.oral KunabsC; Table S7 PFOA 1.36E-11

    # --- Physiology (Table S6, mouse) -----------------------------------
    bw      <- fixed(33)     ; label("Body weight (g)")                              # Table S6 BW = 33 (this study)
    qcc     <- fixed(16.5)   ; label("Cardiac output (mL/h/g^0.75)")            # Table S6 QCC = 16.5 (Brown et al.)
    fq_liver     <- fixed(0.161)  ; label("Fractional blood flow to liver (fraction)")    # Table S6 QLC
    fq_kidney     <- fixed(0.091)  ; label("Fractional blood flow to kidney (fraction)")   # Table S6 QKC
    fq_lung  <- fixed(0.005)  ; label("Fractional blood flow to lung (fraction)")     # Table S6 QLungC
    fq_skin  <- fixed(0.058)  ; label("Fractional blood flow to skin (fraction)")     # Table S6 QSkinC
    qfilc   <- fixed(0.045)  ; label("Fractional plasma flow to filtrate (fraction)")  # Table S6 QFilC = 50% of QKC
    hct     <- fixed(0.48)   ; label("Hematocrit (unitless)")                        # Table S6 Htc
    fvol_plasma  <- fixed(0.049)  ; label("Fractional volume of plasma (mL/g)")           # Table S6 VplasC
    fvol_liver     <- fixed(0.059)  ; label("Fractional volume of liver (fraction)")        # Table S6 VLC = 0.059
    fvol_kidney     <- fixed(0.017)  ; label("Fractional volume of kidney (fraction)")       # Table S6 VKC = 0.017
    fvol_filtrate   <- fixed(0.0017) ; label("Fractional volume of filtrate (mL/g)")         # Table S6 VFilC = 10% of VKC
    fvol_lung  <- fixed(0.0077) ; label("Fractional volume of lung (fraction)")         # Table S6 VLungC
    fvol_skin  <- fixed(0.1653) ; label("Fractional volume of skin (fraction)")         # Table S6 VSkinC
    fvol_stomach    <- fixed(0.0075) ; label("Fractional volume of stomach (fraction)")      # Table S6 VSTC
    fvol_small_intestine    <- fixed(0.038)  ; label("Fractional volume of small intestine (fraction)")  # Table S6 VSIC
    k_gastric_emptying_scaled     <- fixed(0.188)  ; label("Gastric emptying rate constant (1/h/g^-0.25)")  # Model Codes.txt (Table S6 prints 0.54; see vignette Errata)
    perfused_frac <- fixed(0.91) ; label("Perfused-tissue fraction of body weight (fraction)")  # Brown et al. standard; rest-of-body volume = 0.91*BW minus modelled tissues
  })

  model({
    # --- Scaled physiology ----------------------------------------------
    QCP   <- qcc * bw^0.75 * (1 - hct)          # cardiac PLASMA output (mL/h)
    QL    <- fq_liver * QCP
    QK    <- fq_kidney * QCP
    QLung <- fq_lung * QCP
    QSkin <- fq_skin * QCP
    QFil  <- qfilc * QCP
    QRest <- (1 - (fq_liver + fq_kidney + fq_lung + fq_skin)) * QCP
    VPlas <- fvol_plasma * bw
    VL    <- fvol_liver * bw
    VK    <- fvol_kidney * bw
    VFil  <- fvol_filtrate * bw
    VLung <- fvol_lung * bw
    VSkin <- fvol_skin * bw
    # rest-of-body volume is the residual perfused mass
    VRest <- (perfused_frac - (fvol_plasma + fvol_liver + fvol_kidney + fvol_lung + fvol_skin + fvol_stomach + fvol_small_intestine)) * bw
    K0     <- k_stomach_liver * bw^(-0.25)
    Kabs   <- kabsc * bw^(-0.25)
    Kunabs <- kunabsc * bw^(-0.25)
    GE     <- k_gastric_emptying_scaled * bw^(-0.25)
    Kbile  <- kbile * bw^(-0.25)
    Kurine <- kurine_scaled * bw^(-0.25)
    Tm     <- vmax_renal_reabsorption_scaled * bw^0.75
    PL    <- exp(lkp_liver)
    PK    <- exp(lkp_kidney)
    PLung <- exp(lkp_lung)
    PDer  <- exp(lkp_skin)
    PRest <- exp(lkp_rest)

    # --- Concentrations (ng/mL). plasma holds the FREE amount -----------
    CA     <- plasma / (VPlas * fu)     # total plasma concentration
    Cliver <- liver / VL
    Ckidn  <- kidney / VK
    Clung  <- lung / VLung
    Cskin  <- skin / VSkin
    Crest  <- rest / VRest

    # --- Mass-balance ODEs (Eqs. 1-9; plasma by mass conservation). The
    #     saturable reabsorption term reads the filtrate state INLINE: a
    #     named intermediate that reads an ODE state can evaluate to zero
    #     inside d/dt() in the nlmixr2 model-function form. -------------
    d/dt(stomach)   <- -K0 * stomach - GE * stomach
    d/dt(intestine) <- GE * stomach - Kabs * intestine - Kunabs * intestine
    d/dt(liver)     <- QL * (CA * fu - Cliver * fu / PL) - Kbile * liver +
                       Kabs * intestine + K0 * stomach
    d/dt(kidney)    <- QK * (CA * fu - Ckidn * fu / PK) +
                       Tm * (filtrate / VFil) / (km_renal_reabsorption + filtrate / VFil)
    d/dt(filtrate)  <- QFil * CA * fu - filtrate * Kurine -
                       Tm * (filtrate / VFil) / (km_renal_reabsorption + filtrate / VFil)
    d/dt(lung)      <- QLung * (CA * fu - Clung * fu / PLung)
    d/dt(skin)      <- QSkin * (CA * fu - Cskin * fu / PDer)
    d/dt(rest)      <- QRest * (CA * fu - Crest * fu / PRest)
    d/dt(plasma)    <- QL * Cliver * fu / PL + QK * Ckidn * fu / PK +
                       QLung * Clung * fu / PLung + QSkin * Cskin * fu / PDer +
                       QRest * Crest * fu / PRest -
                       (QL + QK + QLung + QSkin + QRest) * CA * fu -
                       QFil * CA * fu
    d/dt(urine)     <- filtrate * Kurine

    # --- Observations (ng/mL) -------------------------------------------
    Cc      <- CA        # plasma (total) concentration
    Cliver_ <- Cliver    # liver tissue concentration
    Ckidney <- Ckidn     # kidney tissue concentration
    Clung_  <- Clung     # lung tissue concentration
    Cskin_  <- Cskin     # skin tissue concentration
  })
}
