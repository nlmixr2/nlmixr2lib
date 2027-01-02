Zheng_2024_methylglyoxal_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). PBPK (whole-body, flow-limited) toxicokinetic",
    "model for the dietary and endogenously formed dicarbonyl methylglyoxal",
    "(MGO) following a single oral dose. A stomach compartment empties",
    "(first-order) into a seven-compartment small-intestinal lumen transit",
    "chain; MGO is absorbed from each lumen sub-compartment directly into the",
    "liver (rate constant from a Caco-2 apparent permeability scaled to the",
    "mouse), and lumen contents not absorbed pass to colon and feces. Four",
    "flow-limited tissue groups (liver, fat, rapidly perfused, slowly",
    "perfused) plus blood complete the body. Elimination is by the ubiquitous",
    "glyoxalase system, so each tissue (and blood) clears MGO first-order with",
    "a clearance equal to the whole-body apparent clearance times that",
    "tissue's volume fraction. Blood MGO is the model output (blood-to-plasma",
    "ratio taken as 1). Deterministic: the publication reports no IIV and no",
    "residual error. Fitted to in vivo mouse blood kinetics (Ghosh et al.)",
    "after 50/100/200 mg/kg oral MGO; a lag time of 55 min precedes",
    "absorption.",
    sep = " "
  )
  reference <- paste(
    "Zheng L, Rietjens IMCM, et al. Use of physiologically based kinetic",
    "modeling to predict neurotoxicity and genotoxicity of methylglyoxal in",
    "humans. NPJ Sci Food. 2024;8(1):73. doi:10.1038/s41538-024-00322-6.",
    "PMCID: PMC11455947. Physiological/anatomical parameters and partition",
    "coefficients: Supplementary Table S1; the complete Berkeley Madonna ODE",
    "listing (mouse model code) is in the Supporting Information and on",
    "Figshare (doi:10.6084/m9.figshare.27160080.v1). Caco-2-to-in-vivo",
    "permeability scaling: Eqs. 1-2.",
    sep = " "
  )
  vignette <- "Zheng_2024_methylglyoxal"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (MGO, into the stomach; an oral dose of D mg/kg bw is",
      "amt = D * BW * 1000 / 72.06 umol, e.g. 50 mg/kg at BW = 0.03 kg",
      "is 20.82 umol)"
    ),
    concentration = "umol/L (= uM; blood-to-plasma ratio taken as 1)"
  )

  # MGO enters the stomach as an oral dose (the deposited code sets
  # Init ASt = ODOSEumol). All other states start at zero.
  dosing <- c(
    "stomach" # oral MGO into the stomach lumen
  )

  # Every ODE state is in amount units (umol) unless noted. `a_feces` and
  # `a_metabolized` are cumulative-amount integrators (no volume, no
  # concentration) that exist so the mass balance closes; `auc` integrates
  # the blood CONCENTRATION.
  compartmentData <- list(
    stomach = list(
      analyte = "MGO remaining in the stomach (unabsorbed)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine1 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 1",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine2 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 2",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine3 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 3",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine4 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 4",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine5 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 5",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine6 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 6",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine7 = list(
      analyte = "MGO in small-intestine lumen sub-compartment 7",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    colon = list(
      analyte = "MGO in colon lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_feces = list(
      analyte = "MGO excreted in feces (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver = list(
      analyte = "MGO in liver tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    fat = list(
      analyte = "MGO in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapid = list(
      analyte = "MGO in rapidly perfused tissue (brain, lung, heart, kidney)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow = list(
      analyte = "MGO in slowly perfused tissue (muscle, skin, bone)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood = list(
      analyte = "MGO in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_metabolized = list(
      analyte = "MGO cleared by the glyoxalase system across all tissues and blood (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc = list(
      analyte = "Time integral of blood MGO concentration (umol*h/L)",
      units = "umol*h/L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBPK compartments; `liver` is
  # canonical, the rest are declared here.
  paper_specific_compartments <- c(
    "stomach",
    "intestine1",
    "intestine2",
    "intestine3",
    "intestine4",
    "intestine5",
    "intestine6",
    "intestine7",
    "colon",
    "a_feces",
    "fat",
    "rapid",
    "slow",
    "blood",
    "a_metabolized",
    "auc"
  )
  paper_specific_parameters <- c("clapp", "k_colon_feces", "sa_small_intestine_segment")

  population <- list(
    species = "mouse",
    n_subjects = 12L,
    disease_state = "healthy (in vivo kinetic evaluation data)",
    weight_median = "0.03 kg (reference mouse body weight)",
    dose_range = paste(
      "Single oral MGO 50/100/200 mg/kg bw (model evaluation against Ghosh",
      "et al. mouse blood kinetics)"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK. Physiological",
      "parameters are mouse reference values (Supplementary Table S1; Hall et",
      "al., Brown et al.). Tissue/blood partition coefficients were computed",
      "with the Rodgers and Rowland method via the online QIVIVE tool",
      "(rat values applied to the mouse). The whole-body apparent clearance",
      "CLapp = 7.69 L/h/kg is the value derived by Ghosh et al. from the",
      "lowest (50 mg/kg) dose and is applied to all doses. The fraction",
      "absorbed fa defaults to 1; the paper sets fa = 0.45 to fit the 200",
      "mg/kg dose when the 50 mg/kg CLapp is reused (Table 1, Fig. 3e)."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Supplementary Table S1 / mouse model code
    # (mouse reference values; Hall et al., Brown et al.)
    # =====================================================================
    bw <- fixed(0.03)
    label("Body weight (kg)") # Table S1, mouse BW = 0.03

    # ---- tissue volume fractions (unitless) -----------------------------
    fvol_fat <- fixed(0.070)
    label("Fat tissue volume as fraction of body weight (unitless)") # Table S1, mouse VFc
    fvol_liver <- fixed(0.055)
    label("Liver tissue volume as fraction of body weight (unitless)") # Table S1, mouse VLc
    fvol_blood <- fixed(0.067)
    label("Blood volume as fraction of body weight (unitless)") # Table S1, mouse VBc
    fvol_rapidly_perfused <- fixed(0.154)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # Table S1, mouse VRc
    fvol_slowly_perfused <- fixed(0.654)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # Table S1, mouse VSc

    # ---- cardiac output and blood-flow fractions ------------------------
    qcc <- fixed(15.4)
    label("Cardiac output allometric coefficient; QC = QCc * BW^0.75 (L/h)") # Table S1, mouse QC = 15.4*BW^0.75
    fq_fat <- fixed(0.070)
    label("Fraction of cardiac output to fat (unitless)") # Table S1, mouse QFc
    fq_liver <- fixed(0.158)
    label("Fraction of cardiac output to liver (unitless)") # Table S1, mouse QLc
    fq_rapidly_perfused <- fixed(0.630)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # Table S1, mouse QRc
    fq_slowly_perfused <- fixed(0.142)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # Table S1, mouse QSc

    # =====================================================================
    # Tissue/blood partition coefficients -- Supplementary Table S1
    # (Rodgers and Rowland method via the QIVIVE tool)
    # =====================================================================
    pc_fat <- fixed(0.17)
    label("Fat/blood partition coefficient (unitless)") # Table S1, PF
    pc_liver <- fixed(0.54)
    label("Liver/blood partition coefficient (unitless)") # Table S1, PL
    pc_rapidly_perfused <- fixed(0.53)
    label("Rapidly perfused tissue/blood partition coefficient (unitless)") # Table S1, PR
    pc_slowly_perfused <- fixed(0.48)
    label("Slowly perfused tissue/blood partition coefficient (unitless)") # Table S1, PS

    # =====================================================================
    # Gastrointestinal transport and absorption -- mouse model code
    # =====================================================================
    kst <- fixed(0.36)
    label("Stomach emptying rate (1/h)") # mouse code, ksto = 0.36
    papp_caco2 <- fixed(-5.96)
    label("Log10 apparent permeability from the Caco-2 model (log10 cm/s)") # mouse code, PappCaco2 = -5.96 (Papp,Caco-2 = 1.09e-6 cm/s)
    v_small_intestine_segment <- fixed(0.00012)
    label("Volume of each small-intestine lumen sub-compartment (L)") # mouse code, Vin = 0.00012
    sa_small_intestine_segment <- fixed(0.013)
    label("Surface area of each small-intestine lumen sub-compartment (dm^2)") # mouse code, SAin = 0.013
    ktr_small_intestine <- fixed(4.17)
    label("Transfer rate between small-intestine lumen sub-compartments (1/h)") # mouse code, kin = 4.17
    fa <- fixed(1)
    label("Fraction absorbed (fraction)") # mouse code, fa = 1; set to 0.45 to fit the 200 mg/kg dose
    k_colon_feces <- fixed(0.27)
    label("Transfer rate from colon to feces (1/h)") # mouse code, kfe = 0.27

    # =====================================================================
    # Metabolism / clearance and constants
    # =====================================================================
    clapp <- fixed(7.69)
    label("Whole-body apparent clearance of MGO (L/h/kg)") # mouse code, CLapp = 7.69 (Ghosh et al., 50 mg/kg)

    tlag <- fixed(0.92)
    label("Absorption lag time (h)") # text, 55 min lag (0.92 h) before blood MGO rises
  })

  model({
    # =====================================================================
    # Scaling calculations (mouse model code)
    # =====================================================================
    # ---- tissue volumes (L) ---------------------------------------------
    VF <- fvol_fat * bw
    VL <- fvol_liver * bw
    VB <- fvol_blood * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    # ---- cardiac output and blood flows (L/h) ---------------------------
    QC <- qcc * bw^0.75 # mouse QC = 15.4 * BW^0.75
    QF <- fq_fat * QC
    QL <- fq_liver * QC
    QR <- fq_rapidly_perfused * QC
    QS <- fq_slowly_perfused * QC

    # ---- Caco-2 apparent permeability scaled to in vivo (Eqs. 1-2) ------
    # Eq. 1: Log(Papp,human) = 0.6836*Log(Papp,Caco-2) - 0.5579; the
    # *3600/10 converts cm/s to dm/h. Eq. 2: Papp,mouse = Papp,human/3.6.
    PappHuman <- 10^(0.6836 * papp_caco2 - 0.5579) * 3600 / 10
    PappMouse <- PappHuman / 3.6
    # Absorption-rate constant from each lumen sub-compartment (L/h).
    kabin <- PappMouse * sa_small_intestine_segment * fa

    # ---- tissue clearances (L/h); whole-body CLapp split by volume ------
    CLhep <- clapp * VL
    CLfat <- clapp * VF
    CLrpt <- clapp * VR
    CLspt <- clapp * VS
    CLblood <- clapp * VB

    # =====================================================================
    # Concentrations (umol/L). CV* are venous-equilibrium concentrations
    # leaving each tissue (tissue concentration / partition coefficient).
    # =====================================================================
    Cin1 <- intestine1 / v_small_intestine_segment
    Cin2 <- intestine2 / v_small_intestine_segment
    Cin3 <- intestine3 / v_small_intestine_segment
    Cin4 <- intestine4 / v_small_intestine_segment
    Cin5 <- intestine5 / v_small_intestine_segment
    Cin6 <- intestine6 / v_small_intestine_segment
    Cin7 <- intestine7 / v_small_intestine_segment
    Cliver <- liver / VL
    CVliver <- Cliver / pc_liver
    Cfat <- fat / VF
    CVfat <- Cfat / pc_fat
    Crapid <- rapid / VR
    CVrapid <- Crapid / pc_rapidly_perfused
    Cslow <- slow / VS
    CVslow <- Cslow / pc_slowly_perfused
    Cblood <- blood / VB

    # =====================================================================
    # ODEs (mouse model code)
    # =====================================================================
    # ---- stomach and seven-compartment intestinal lumen transit --------
    d/dt(stomach) <- -kst * stomach
    d/dt(intestine1) <- kst * stomach - ktr_small_intestine * intestine1 - kabin * Cin1
    d/dt(intestine2) <- ktr_small_intestine * intestine1 - ktr_small_intestine * intestine2 - kabin * Cin2
    d/dt(intestine3) <- ktr_small_intestine * intestine2 - ktr_small_intestine * intestine3 - kabin * Cin3
    d/dt(intestine4) <- ktr_small_intestine * intestine3 - ktr_small_intestine * intestine4 - kabin * Cin4
    d/dt(intestine5) <- ktr_small_intestine * intestine4 - ktr_small_intestine * intestine5 - kabin * Cin5
    d/dt(intestine6) <- ktr_small_intestine * intestine5 - ktr_small_intestine * intestine6 - kabin * Cin6
    d/dt(intestine7) <- ktr_small_intestine * intestine6 - ktr_small_intestine * intestine7 - kabin * Cin7
    d/dt(colon) <- ktr_small_intestine * intestine7 - k_colon_feces * colon
    d/dt(a_feces) <- k_colon_feces * colon

    # ---- tissue compartments; absorbed MGO enters the liver directly ----
    d/dt(liver) <-
      kabin * Cin1 + kabin * Cin2 + kabin * Cin3 + kabin * Cin4 +
      kabin * Cin5 + kabin * Cin6 + kabin * Cin7 +
      QL * (Cblood - CVliver) - CLhep * CVliver
    d/dt(fat) <- QF * (Cblood - CVfat) - CLfat * CVfat
    d/dt(rapid) <- QR * (Cblood - CVrapid) - CLrpt * CVrapid
    d/dt(slow) <- QS * (Cblood - CVslow) - CLspt * CVslow
    d/dt(blood) <-
      QF * CVfat + QL * CVliver + QS * CVslow + QR * CVrapid -
      QC * Cblood - CLblood * Cblood

    # ---- cumulative metabolized amount (mass-balance accumulator) -------
    d/dt(a_metabolized) <-
      CLhep * CVliver + CLfat * CVfat + CLrpt * CVrapid +
      CLspt * CVslow + CLblood * Cblood

    # ---- blood-concentration AUC ----------------------------------------
    d/dt(auc) <- Cblood

    # Absorption lag before gastric emptying begins (55 min).
    alag(stomach) <- tlag

    # =====================================================================
    # Observation. Blood-to-plasma ratio taken as 1, so blood == plasma.
    # No residual-error or IIV model: Zheng 2024 is a deterministic PBPK.
    # =====================================================================
    Cc <- Cblood
  })
}
