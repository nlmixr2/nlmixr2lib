Zhu_2023_pfos_human_oral_pbpk <- function() {
  description <- paste(
    "PBTK (whole-body, route-specific; original implementation in mrgsolve).",
    "Perfluorooctane sulfonate (PFOS) in humans via ORAL intake, from the Zhu",
    "et al. 2023 mouse-to-human extrapolation of their route-specific PBTK",
    "model. The mouse oral PFOS structure and most chemical parameters are",
    "retained; the free fraction (Free), biliary elimination (KbileC) and",
    "rest-of-body partition (PRest) were recalibrated to serial human serum",
    "PFOS data (Norway 1977-2006) and are much smaller than in mouse, which",
    "reproduces the far longer human half-life. Driven by a continuous daily",
    "oral estimated-daily-intake (EDI) dose into the stomach; blood PFOS is",
    "predicted over years to decades. Flow-limited perfusion model: stomach +",
    "small intestine GI input to liver, liver, kidney, a glomerular-filtrate",
    "compartment with saturable renal reabsorption, lung and skin storage",
    "compartments and a lumped rest-of-body. The plasma state holds the FREE",
    "amount. Deterministic typical-value model (no IIV, no residual error).",
    "Model time is HOURS."
  )
  reference <- paste(
    "Zhu Y, Pan Y, Yang L, Zhang W, Ji C, Zhu L, Dai J, Sheng N. (2023).",
    "Exploring Route-Specific Pharmacokinetics of PFAS in Mice by Coupling",
    "in Vivo Tests and Physiologically Based Toxicokinetic Models.",
    "Environ Health Perspect 131(12):127004. doi:10.1289/EHP11969.",
    "PMCID PMC10718298. Structural equations from the article (Eqs. 1-9);",
    "human-recalibrated chemical parameters (Free, KbileC, PRest) from",
    "Table S10, the remaining PFOS chemical parameters from the mouse oral",
    "set (Table S7), and human physiological parameters from Table S9.",
    "Human calibration data from Haug et al. (2009) Environ Sci Technol",
    "43(6):2131-2136."
  )
  vignette <- "Zhu_2023_pfas_route_specific_pbtk"

  units <- list(
    time = "h",
    dosing = "ng",
    concentration = "ng/mL",
    amount = "ng"
  )

  dosing <- "stomach"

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
    plasma = list(analyte = "PFOS", units = "ng", specimen = "plasma", verified = TRUE),
    liver = list(analyte = "PFOS", units = "ng", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "PFOS", units = "ng", specimen = "tissue", verified = TRUE),
    filtrate = list(analyte = "PFOS", units = "ng", specimen = "urine", verified = TRUE),
    lung = list(analyte = "PFOS", units = "ng", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "PFOS", units = "ng", specimen = "tissue", verified = TRUE),
    rest = list(analyte = "PFOS", units = "ng", specimen = "tissue", verified = TRUE),
    stomach = list(analyte = "PFOS", units = "ng", specimen = "administration site", verified = TRUE),
    intestine = list(analyte = "PFOS", units = "ng", specimen = "administration site", verified = TRUE),
    urine = list(analyte = "PFOS", units = "ng", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 1L,
    weight_range = "82.3 kg (ICRP reference adult)",
    disease_state = "general population (environmental exposure)",
    dose_range = paste(
      "No single dose: chronic oral estimated daily intake (EDI) of PFOS.",
      "Calibrated against serial Norwegian serum PFOS (1977-2006) assuming all",
      "EDI enters the body orally, and validated against United States, Canada",
      "and Australia population levels."
    ),
    regions = "Norway (calibration); USA, Canada, Australia (validation)",
    notes = paste(
      "Mouse-to-human extrapolation. No individuals were fitted (n_subjects 0):",
      "a deterministic model driven by population estimated daily intake. The",
      "human half-life of PFOS is years (3.3-27 y reported), reproduced here by",
      "the much lower human Free, KbileC and PRest (Table S10)."
    )
  )

  ini({
    # Deterministic PBTK; all fixed(). Partition coefficients on the log
    # scale. Free, KbileC and PRest are the human-recalibrated values
    # (Table S10); the remaining PFOS chemical parameters are the mouse oral
    # set (Table S7); physiology is the human set (Table S9).
    lkp_liver    <- fixed(log(5.31))    ; label("Liver:plasma partition coefficient (unitless)")   # Table S7 PFOS mouse oral 5.31 (retained)
    lkp_kidney    <- fixed(log(8.70e-2)) ; label("Kidney:plasma partition coefficient (unitless)")   # Table S7 PFOS mouse oral 8.70E-2 (retained)
    lkp_lung <- fixed(log(0.74))    ; label("Lung:plasma partition coefficient (unitless)")     # Table S7 PFOS mouse oral 0.74 (retained)
    lkp_skin  <- fixed(log(0.27))    ; label("Skin (dermis):plasma partition coefficient (unitless)")  # Table S7 PFOS mouse oral 0.27 (retained)
    lkp_rest <- fixed(log(0.00814)) ; label("Rest-of-body:plasma partition coefficient (unitless)")   # Table S10 human PRest 0.00814

    fu    <- fixed(1.46e-5) ; label("Free fraction of PFOS in plasma (unitless)")           # Table S10 human Free 1.46E-5
    kbile  <- fixed(2.74e-4) ; label("Biliary elimination rate constant (1/h/g^-0.25)")      # Table S10 human KbileC 2.74E-4
    kurine_scaled <- fixed(10.59)   ; label("Urinary elimination rate constant (1/h/g^-0.25)")      # Table S7 PFOS mouse oral 10.59 (retained)
    vmax_renal_reabsorption_scaled     <- fixed(1.20e5)  ; label("Maximal renal reabsorption rate (ng/h/g^0.75)")        # Table S7 PFOS mouse oral 1.20E+05 (retained)
    km_renal_reabsorption      <- fixed(1.67e4)  ; label("Renal transporter affinity constant (ng/mL)")          # Table S7 PFOS mouse oral 1.67E+04 (retained)
    k_stomach_liver     <- fixed(0.10)    ; label("Gastric uptake rate constant into liver (1/h/g^-0.25)")   # Table S7 PFOS mouse oral 0.10 (retained)
    kabsc   <- fixed(5.34)    ; label("Intestinal absorption rate constant into liver (1/h/g^-0.25)")  # Table S7 PFOS mouse oral 5.34 (retained)
    kunabsc <- fixed(7.05e-5) ; label("Unabsorbed (fecal) rate constant (1/h/g^-0.25)")       # Table S7 PFOS mouse oral 7.05E-5 (retained)

    bw     <- fixed(82300)  ; label("Body weight (g)")                              # Table S9 BW = 82300 (ICRP)
    qcc    <- fixed(12.5)   ; label("Cardiac output (mL/h/g^0.75)")                 # Table S9 QCC (ICRP)
    fq_liver    <- fixed(0.25)   ; label("Fractional blood flow to liver (fraction)")    # Table S9 QLC (ICRP)
    fq_kidney    <- fixed(0.175)  ; label("Fractional blood flow to kidney (fraction)")   # Table S9 QKC (ICRP)
    fq_lung <- fixed(0.025)  ; label("Fractional blood flow to lung (fraction)")     # Table S9 QLungC
    fq_skin <- fixed(0.058)  ; label("Fractional blood flow to skin (fraction)")     # Table S9 QSkinC
    qfilc  <- fixed(0.035)  ; label("Fractional plasma flow to filtrate (fraction)")  # Table S9 QFilC = 50% of QKC
    hct    <- fixed(0.44)   ; label("Hematocrit (unitless)")                        # Table S9 Htc (ICRP)
    fvol_plasma <- fixed(0.0428) ; label("Fractional volume of plasma (mL/g)")           # Table S9 VplasC
    fvol_liver    <- fixed(0.026)  ; label("Fractional volume of liver (fraction)")        # Table S9 VLC (ICRP)
    fvol_kidney    <- fixed(0.004)  ; label("Fractional volume of kidney (fraction)")       # Table S9 VKC (ICRP)
    fvol_filtrate  <- fixed(0.0004) ; label("Fractional volume of filtrate (mL/g)")         # Table S9 VFilC = 10% of VKC
    fvol_lung <- fixed(0.0076) ; label("Fractional volume of lung (fraction)")         # Table S9 VLungC
    fvol_skin <- fixed(0.0371) ; label("Fractional volume of skin (fraction)")         # Table S9 VSkinC
    fvol_stomach   <- fixed(0.0021) ; label("Fractional volume of stomach (fraction)")      # Table S9 VSTC
    fvol_small_intestine   <- fixed(0.144)  ; label("Fractional volume of small intestine (fraction)")  # Table S9 VSIC
    k_gastric_emptying_scaled    <- fixed(3.51)   ; label("Gastric emptying rate constant (1/h/g^-0.25)")  # Table S9 GEC = 3.51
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

    CA     <- plasma / (VPlas * fu)
    Cliver <- liver / VL
    Ckidn  <- kidney / VK
    Clung  <- lung / VLung
    Cskin  <- skin / VSkin
    Crest  <- rest / VRest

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

    Cc      <- CA
    Cliver_ <- Cliver
    Ckidney <- Ckidn
    Clung_  <- Clung
    Cskin_  <- Cskin
  })
}
