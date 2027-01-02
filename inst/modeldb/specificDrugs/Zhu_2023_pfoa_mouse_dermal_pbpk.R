Zhu_2023_pfoa_mouse_dermal_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, route-specific; original implementation in mrgsolve).",
    "Preclinical (mouse). Perfluorooctanoic acid (PFOA) after a single DERMAL",
    "dose in male CD-1 mice, from Zhu et al. 2023. A chamber on the skin surface",
    "holds the dose and PFOA diffuses across the dermis by Fick's law (skin",
    "permeability Kp, exposed surface area SA, dermis-to-chamber partition",
    "PDerCha), with loss from the chamber via secreted sebum (Kvol). The dermis",
    "is the perfused skin compartment. Flow-limited perfusion model otherwise:",
    "liver, kidney, a glomerular-filtrate compartment with saturable renal",
    "reabsorption, a lung storage compartment and a lumped rest-of-body. The",
    "plasma state holds the FREE amount; only the free fraction of PFOA",
    "exchanges with tissues. Deterministic typical-value model (no IIV, no",
    "residual error): parameters were fitted by a Levenberg-Marquardt",
    "algorithm. Model time is HOURS."
  )
  reference <- paste(
    "Zhu Y, Pan Y, Yang L, Zhang W, Ji C, Zhu L, Dai J, Sheng N. (2023).",
    "Exploring Route-Specific Pharmacokinetics of PFAS in Mice by Coupling",
    "in Vivo Tests and Physiologically Based Toxicokinetic Models.",
    "Environ Health Perspect 131(12):127004. doi:10.1289/EHP11969.",
    "PMCID PMC10718298. Structural equations from the article (Eqs. 4-9);",
    "chemical parameters from the deposited model code (Supplemental 'Model",
    "Codes.txt', PFOA dermal parameter set) and Table S7; physiological",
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

  dosing <- "chamber"

  paper_specific_compartments <- c("plasma", "lung", "rest", "filtrate", "chamber")
  paper_specific_parameters <- c("kloss_chamber", "perfused_frac", "permeability_skin", "qfilc")

  compartmentData <- list(
    plasma = list(analyte = "PFOA", units = "ng", specimen = "plasma", verified = TRUE),
    chamber = list(analyte = "PFOA", units = "ng", specimen = "administration site", verified = TRUE),
    skin = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
    filtrate = list(analyte = "PFOA", units = "ng", specimen = "urine", verified = TRUE),
    lung = list(analyte = "PFOA", units = "ng", specimen = "tissue", verified = TRUE),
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
      "Single dermal (intradermal) dose. Calibration set 1 mg/kg;",
      "validation set 5 mg/kg. The administered dose was multiplied by the",
      "measured dermal absorption fraction (8.30% for PFOA) before entering",
      "the chamber."
    ),
    regions = "China (laboratory study)",
    notes = paste(
      "Male CD-1 mice, 33 +/- 3 g. Intradermal injection creates a chamber on",
      "the dermis; plasma, liver and kidney sampled over 32 days (skin is not",
      "sampled in the dermal group). Parameters here are the single-compound",
      "PFOA dermal set."
    )
  )

  ini({
    # Deterministic PBTK; all fixed(). Partition coefficients on the log
    # scale. Chemical parameters are the PFOA dermal set from 'Model
    # Codes.txt' (pars.dermal, full precision) and Table S7; physiology Table S6.
    lkp_liver     <- fixed(log(1.11999145)) ; label("Liver:plasma partition coefficient (unitless)")   # Model Codes.txt pars.dermal PL; Table S7 PFOA dermal 1.12
    lkp_kidney     <- fixed(log(0.04465616)) ; label("Kidney:plasma partition coefficient (unitless)")   # Model Codes.txt pars.dermal PK; Table S7 PFOA dermal 4.47E-2
    lkp_lung  <- fixed(log(0.17447577)) ; label("Lung:plasma partition coefficient (unitless)")     # Model Codes.txt pars.dermal PLung; Table S7 PFOA dermal 0.17
    lkp_skin   <- fixed(log(0.32097265)) ; label("Skin (dermis):plasma partition coefficient (unitless)")  # Model Codes.txt pars.dermal PDer; Table S7 PFOA dermal 0.32
    lkp_rest  <- fixed(log(0.33042595)) ; label("Rest-of-body:plasma partition coefficient (unitless)")   # Model Codes.txt pars.dermal PRest; Table S7 PFOA dermal 0.33
    lpc_skin_chamber <- fixed(log(5.26928447)); label("Dermis:chamber partition coefficient (unitless)")  # Model Codes.txt pars.dermal PDerCha; Table S7 PFOA 5.27

    fu    <- fixed(0.02104425)   ; label("Free fraction of PFOA in plasma (unitless)")           # Model Codes.txt pars.dermal Free; Table S7 PFOA 2.10E-2
    kbile  <- fixed(0.03223453)   ; label("Biliary elimination rate constant (1/h/g^-0.25)")      # Model Codes.txt pars.dermal KbileC; Table S7 PFOA 3.22E-2
    kurine_scaled <- fixed(5.111845)     ; label("Urinary elimination rate constant (1/h/g^-0.25)")      # Model Codes.txt pars.dermal KurineC; Table S7 PFOA 5.11
    vmax_renal_reabsorption_scaled     <- fixed(2.242729e4)   ; label("Maximal renal reabsorption rate (ng/h/g^0.75)")        # Model Codes.txt pars.dermal Tmc; Table S7 PFOA 2.24E+04
    km_renal_reabsorption      <- fixed(7.344e4)      ; label("Renal transporter affinity constant (ng/mL)")          # Model Codes.txt pars.dermal Kt; Table S7 PFOA 7.34E+04
    permeability_skin      <- fixed(1.471556e-3)  ; label("Dermal permeability coefficient (cm/h)")               # Model Codes.txt pars.dermal Kp; Table S7 PFOA 1.47E-3
    sa_skin      <- fixed(0.164)        ; label("Exposed dermal surface area (cm^2)")                    # Model Codes.txt pars.dermal SA; Table S6 SA = 0.164
    kloss_chamber    <- fixed(6.993407e-7)  ; label("Chamber loss (sebum) rate constant (1/h)")             # Model Codes.txt pars.dermal Kvol; Table S7 PFOA 6.99E-7

    bw     <- fixed(33)     ; label("Body weight (g)")                              # Table S6 BW = 33 (this study)
    qcc    <- fixed(16.5)   ; label("Cardiac output (mL/h/g^0.75)")                 # Table S6 QCC (Brown et al.)
    fq_liver    <- fixed(0.161)  ; label("Fractional blood flow to liver (fraction)")    # Table S6 QLC
    fq_kidney    <- fixed(0.091)  ; label("Fractional blood flow to kidney (fraction)")   # Table S6 QKC
    fq_lung <- fixed(0.005)  ; label("Fractional blood flow to lung (fraction)")     # Table S6 QLungC
    fq_skin <- fixed(0.058)  ; label("Fractional blood flow to skin (fraction)")     # Table S6 QSkinC
    qfilc  <- fixed(0.045)  ; label("Fractional plasma flow to filtrate (fraction)")  # Table S6 QFilC = 50% of QKC
    hct    <- fixed(0.48)   ; label("Hematocrit (unitless)")                        # Table S6 Htc
    fvol_plasma <- fixed(0.049)  ; label("Fractional volume of plasma (mL/g)")           # Table S6 VplasC
    fvol_liver    <- fixed(0.059)  ; label("Fractional volume of liver (fraction)")        # Table S6 VLC
    fvol_kidney    <- fixed(0.017)  ; label("Fractional volume of kidney (fraction)")       # Table S6 VKC
    fvol_filtrate  <- fixed(0.0017) ; label("Fractional volume of filtrate (mL/g)")         # Table S6 VFilC = 10% of VKC
    fvol_lung <- fixed(0.0077) ; label("Fractional volume of lung (fraction)")         # Table S6 VLungC
    fvol_skin <- fixed(0.1653) ; label("Fractional volume of skin (fraction)")         # Table S6 VSkinC
    fvol_stomach   <- fixed(0.0075) ; label("Fractional volume of stomach (fraction)")      # Table S6 VSTC (enters rest-of-body residual)
    fvol_small_intestine   <- fixed(0.038)  ; label("Fractional volume of small intestine (fraction)")  # Table S6 VSIC (enters rest-of-body residual)
    v_chamber  <- fixed(5e-5)   ; label("Dermal chamber volume (mL)")                   # Model Codes.txt VCham = 0.00005
    perfused_frac <- fixed(0.91) ; label("Perfused-tissue fraction of body weight (fraction)")  # Brown et al. standard; rest-of-body volume = 0.91*BW minus modelled tissues
  })

  model({
    QCP   <- qcc * bw^0.75 * (1 - hct)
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
    VRest <- (perfused_frac - (fvol_plasma + fvol_liver + fvol_kidney + fvol_lung + fvol_skin + fvol_stomach + fvol_small_intestine)) * bw
    Kbile  <- kbile * bw^(-0.25)
    Kurine <- kurine_scaled * bw^(-0.25)
    Tm     <- vmax_renal_reabsorption_scaled * bw^0.75
    PL     <- exp(lkp_liver)
    PK     <- exp(lkp_kidney)
    PLung  <- exp(lkp_lung)
    PDer   <- exp(lkp_skin)
    PRest  <- exp(lkp_rest)
    PDerCha <- exp(lpc_skin_chamber)

    CA     <- plasma / (VPlas * fu)
    Cliver <- liver / VL
    Ckidn  <- kidney / VK
    Clung  <- lung / VLung
    Cskin  <- skin / VSkin
    Crest  <- rest / VRest

    # Chamber (dosed) and dermis exchange by Fick's law (Eqs. 4-5). The
    # chamber concentration reads the chamber state INLINE.
    d/dt(chamber)  <- permeability_skin * sa_skin * (Cskin / PDerCha - chamber / v_chamber) -
                      kloss_chamber * chamber
    d/dt(skin)     <- QSkin * (CA * fu - Cskin * fu / PDer) +
                      permeability_skin * sa_skin * (chamber / v_chamber - Cskin / PDerCha)
    d/dt(liver)    <- QL * (CA * fu - Cliver * fu / PL) - Kbile * liver
    d/dt(kidney)   <- QK * (CA * fu - Ckidn * fu / PK) +
                      Tm * (filtrate / VFil) / (km_renal_reabsorption + filtrate / VFil)
    d/dt(filtrate) <- QFil * CA * fu - filtrate * Kurine -
                      Tm * (filtrate / VFil) / (km_renal_reabsorption + filtrate / VFil)
    d/dt(lung)     <- QLung * (CA * fu - Clung * fu / PLung)
    d/dt(rest)     <- QRest * (CA * fu - Crest * fu / PRest)
    d/dt(plasma)   <- QL * Cliver * fu / PL + QK * Ckidn * fu / PK +
                      QLung * Clung * fu / PLung + QSkin * Cskin * fu / PDer +
                      QRest * Crest * fu / PRest -
                      (QL + QK + QLung + QSkin + QRest) * CA * fu -
                      QFil * CA * fu
    d/dt(urine)    <- filtrate * Kurine

    Cc      <- CA
    Cliver_ <- Cliver
    Ckidney <- Ckidn
    Clung_  <- Clung
    Cskin_  <- Cskin
  })
}
