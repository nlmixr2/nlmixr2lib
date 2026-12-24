Zhu_2023_pfoa_mouse_nasal_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, route-specific; original implementation in mrgsolve).",
    "Preclinical (mouse). Perfluorooctanoic acid (PFOA) after a single NASAL",
    "dose (nasal drip to the lung) in male CD-1 mice, from Zhu et al. 2023. The",
    "nasal dose enters the lung directly; the lung is an absorbing compartment",
    "that additionally loses PFOA by exhalation (alveolar ventilation Qp and a",
    "lung-to-exhaled-breath partition coefficient PLungA). Flow-limited",
    "perfusion model otherwise: liver, kidney, a glomerular-filtrate compartment",
    "with saturable renal reabsorption, a skin storage compartment and a lumped",
    "rest-of-body. The plasma state holds the FREE amount; only the free",
    "fraction of PFOA exchanges with tissues. Deterministic typical-value model",
    "(no IIV, no residual error): parameters were fitted by a",
    "Levenberg-Marquardt algorithm. Model time is HOURS."
  )
  reference <- paste(
    "Zhu Y, Pan Y, Yang L, Zhang W, Ji C, Zhu L, Dai J, Sheng N. (2023).",
    "Exploring Route-Specific Pharmacokinetics of PFAS in Mice by Coupling",
    "in Vivo Tests and Physiologically Based Toxicokinetic Models.",
    "Environ Health Perspect 131(12):127004. doi:10.1289/EHP11969.",
    "PMCID PMC10718298. Structural equations from the article (Eqs. 3, 6-9);",
    "chemical parameters from the deposited model code (Supplemental 'Model",
    "Codes.txt', PFOA nasal parameter set) and Table S7; physiological",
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

  dosing <- "lung"

  paper_specific_compartments <- c("plasma", "lung", "rest", "filtrate")

  compartmentData <- list(
    plasma = list(analyte = "PFOA", units = "ng", specimen = "plasma", verified = TRUE),
    lung = list(analyte = "PFOA", units = "ng", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    filtrate = list(analyte = "PFOA", units = "ng", specimen = "urine", verified = TRUE),
    skin = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    rest = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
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
      "Single nasal (nasal drip) dose. Calibration set 1 mg/kg;",
      "validation set 5 mg/kg."
    ),
    regions = "China (laboratory study)",
    notes = paste(
      "Male CD-1 mice, 33 +/- 3 g. Nasal drip delivers the compound to the lung;",
      "plasma, liver, kidney and skin sampled over 32 days (lung is the dosing",
      "site). Parameters here are the single-compound PFOA nasal set."
    )
  )

  ini({
    # Deterministic PBTK; all fixed(). Partition coefficients on the log
    # scale. Chemical parameters are the PFOA nasal set from 'Model
    # Codes.txt' (pars.nasal, full precision) and Table S7; physiology Table S6.
    lPL    <- fixed(log(0.8290716))   ; label("Liver:plasma partition coefficient (unitless)")   # Model Codes.txt pars.nasal PL; Table S7 PFOA nasal 0.83
    lPK    <- fixed(log(0.02937613))  ; label("Kidney:plasma partition coefficient (unitless)")   # Model Codes.txt pars.nasal PK; Table S7 PFOA nasal 2.94E-2
    lPLung <- fixed(log(9.832482e-3)) ; label("Lung:plasma partition coefficient (unitless)")     # Model Codes.txt pars.nasal PLung; Table S7 PFOA nasal 0.01
    lPDer  <- fixed(log(0.15810824))  ; label("Skin (dermis):plasma partition coefficient (unitless)")  # Model Codes.txt pars.nasal PDer; Table S7 PFOA nasal 0.16
    lPRest <- fixed(log(0.35949095))  ; label("Rest-of-body:plasma partition coefficient (unitless)")   # Model Codes.txt pars.nasal PRest; Table S7 PFOA nasal 0.36
    lPLungA <- fixed(log(4268.459))   ; label("Lung:exhaled-breath partition coefficient (unitless)")   # Model Codes.txt pars.nasal PLungA; Table S7 PFOA 4268.46

    Free    <- fixed(0.02104425) ; label("Free fraction of PFOA in plasma (unitless)")           # Model Codes.txt pars.nasal Free; Table S7 PFOA 2.10E-2
    KbileC  <- fixed(0.03223453) ; label("Biliary elimination rate constant (1/h/g^-0.25)")      # Model Codes.txt pars.nasal KbileC; Table S7 PFOA 3.22E-2
    KurineC <- fixed(5.111845)   ; label("Urinary elimination rate constant (1/h/g^-0.25)")      # Model Codes.txt pars.nasal KurineC; Table S7 PFOA 5.11
    Tmc     <- fixed(2.242729e4) ; label("Maximal renal reabsorption rate (ng/h/g^0.75)")        # Model Codes.txt pars.nasal Tmc; Table S7 PFOA 2.24E+04
    Kt      <- fixed(7.344e4)    ; label("Renal transporter affinity constant (ng/mL)")          # Model Codes.txt pars.nasal Kt; Table S7 PFOA 7.34E+04

    bw     <- fixed(33)     ; label("Body weight (g)")                              # Table S6 BW = 33 (this study)
    QCC    <- fixed(16.5)   ; label("Cardiac output (mL/h/g^0.75)")                 # Table S6 QCC (Brown et al.)
    fq_liver    <- fixed(0.161)  ; label("Fractional blood flow to liver (fraction)")    # Table S6 QLC
    fq_kidney    <- fixed(0.091)  ; label("Fractional blood flow to kidney (fraction)")   # Table S6 QKC
    QLungC <- fixed(0.005)  ; label("Fractional blood flow to lung (fraction)")     # Table S6 QLungC
    QSkinC <- fixed(0.058)  ; label("Fractional blood flow to skin (fraction)")     # Table S6 QSkinC
    QFilC  <- fixed(0.045)  ; label("Fractional plasma flow to filtrate (fraction)")  # Table S6 QFilC = 50% of QKC
    QpC    <- fixed(69.9)   ; label("Alveolar ventilation rate (mL/h/g)")           # Table S6 QpC = 69.9 (Brown et al.)
    Htc    <- fixed(0.48)   ; label("Hematocrit (unitless)")                        # Table S6 Htc
    VplasC <- fixed(0.049)  ; label("Fractional volume of plasma (mL/g)")           # Table S6 VplasC
    fvol_liver    <- fixed(0.059)  ; label("Fractional volume of liver (fraction)")        # Table S6 VLC
    fvol_kidney    <- fixed(0.017)  ; label("Fractional volume of kidney (fraction)")       # Table S6 VKC
    VFilC  <- fixed(0.0017) ; label("Fractional volume of filtrate (mL/g)")         # Table S6 VFilC = 10% of VKC
    VLungC <- fixed(0.0077) ; label("Fractional volume of lung (fraction)")         # Table S6 VLungC
    VSkinC <- fixed(0.1653) ; label("Fractional volume of skin (fraction)")         # Table S6 VSkinC
    VSTC   <- fixed(0.0075) ; label("Fractional volume of stomach (fraction)")      # Table S6 VSTC (enters rest-of-body residual)
    VSIC   <- fixed(0.038)  ; label("Fractional volume of small intestine (fraction)")  # Table S6 VSIC (enters rest-of-body residual)
    perfused_frac <- fixed(0.91) ; label("Perfused-tissue fraction of body weight (fraction)")  # Brown et al. standard; rest-of-body volume = 0.91*BW minus modelled tissues
  })

  model({
    QCP   <- QCC * bw^0.75 * (1 - Htc)
    QL    <- fq_liver * QCP
    QK    <- fq_kidney * QCP
    QLung <- QLungC * QCP
    QSkin <- QSkinC * QCP
    QFil  <- QFilC * QCP
    QRest <- (1 - (fq_liver + fq_kidney + QLungC + QSkinC)) * QCP
    Qp    <- QpC * bw
    VPlas <- VplasC * bw
    VL    <- fvol_liver * bw
    VK    <- fvol_kidney * bw
    VFil  <- VFilC * bw
    VLung <- VLungC * bw
    VSkin <- VSkinC * bw
    VRest <- (perfused_frac - (VplasC + fvol_liver + fvol_kidney + VLungC + VSkinC + VSTC + VSIC)) * bw
    Kbile  <- KbileC * bw^(-0.25)
    Kurine <- KurineC * bw^(-0.25)
    Tm     <- Tmc * bw^0.75
    PL     <- exp(lPL)
    PK     <- exp(lPK)
    PLung  <- exp(lPLung)
    PDer   <- exp(lPDer)
    PRest  <- exp(lPRest)
    PLungA <- exp(lPLungA)

    CA     <- plasma / (VPlas * Free)
    Cliver <- liver / VL
    Ckidn  <- kidney / VK
    Clung  <- lung / VLung
    Cskin  <- skin / VSkin
    Crest  <- rest / VRest

    # Lung is dosed (nasal) and loses drug by exhalation (Eq. 3).
    d/dt(lung)     <- QLung * (CA * Free - Clung * Free / PLung) -
                      Qp * Clung / PLungA
    d/dt(liver)    <- QL * (CA * Free - Cliver * Free / PL) - Kbile * liver
    d/dt(kidney)   <- QK * (CA * Free - Ckidn * Free / PK) +
                      Tm * (filtrate / VFil) / (Kt + filtrate / VFil)
    d/dt(filtrate) <- QFil * CA * Free - filtrate * Kurine -
                      Tm * (filtrate / VFil) / (Kt + filtrate / VFil)
    d/dt(skin)     <- QSkin * (CA * Free - Cskin * Free / PDer)
    d/dt(rest)     <- QRest * (CA * Free - Crest * Free / PRest)
    d/dt(plasma)   <- QL * Cliver * Free / PL + QK * Ckidn * Free / PK +
                      QLung * Clung * Free / PLung + QSkin * Cskin * Free / PDer +
                      QRest * Crest * Free / PRest -
                      (QL + QK + QLung + QSkin + QRest) * CA * Free -
                      QFil * CA * Free
    d/dt(urine)    <- filtrate * Kurine

    Cc      <- CA
    Cliver_ <- Cliver
    Ckidney <- Ckidn
    Clung_  <- Clung
    Cskin_  <- Cskin
  })
}
