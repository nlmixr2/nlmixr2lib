Zheng_2024_methylglyoxal_human <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited) toxicokinetic model for the dietary and",
    "endogenously formed dicarbonyl methylglyoxal (MGO) in the adult human,",
    "scaled from a mouse PBPK model. A stomach compartment empties",
    "(first-order) into a seven-compartment small-intestinal lumen transit",
    "chain; MGO is absorbed from each lumen sub-compartment directly into the",
    "liver (rate constant from a Caco-2 apparent permeability scaled to the",
    "human), and lumen contents not absorbed pass to colon and feces. Four",
    "flow-limited tissue groups (liver, fat, rapidly perfused, slowly",
    "perfused) plus blood complete the body. Elimination is by the ubiquitous",
    "glyoxalase system, so each tissue (and blood) clears MGO first-order with",
    "a clearance equal to the whole-body apparent clearance times that",
    "tissue's volume fraction. Blood MGO is the model output (blood-to-plasma",
    "ratio taken as 1). Deterministic: the publication reports no IIV and no",
    "residual error. Used for reverse dosimetry translating in vitro",
    "neurotoxicity/genotoxicity to oral MGO doses; the absorption lag is",
    "omitted (it does not affect the predicted Cmax).",
    sep = " "
  )
  reference <- paste(
    "Zheng L, Rietjens IMCM, et al. Use of physiologically based kinetic",
    "modeling to predict neurotoxicity and genotoxicity of methylglyoxal in",
    "humans. NPJ Sci Food. 2024;8(1):73. doi:10.1038/s41538-024-00322-6.",
    "PMCID: PMC11455947. Physiological/anatomical parameters and partition",
    "coefficients: Supplementary Table S1; the complete Berkeley Madonna ODE",
    "listing (human model code) is in the Supporting Information and on",
    "Figshare (doi:10.6084/m9.figshare.27160080.v1). Caco-2-to-in-vivo",
    "permeability scaling: Eq. 1.",
    sep = " "
  )
  vignette <- "Zheng_2024_methylglyoxal"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (MGO, into the stomach; an oral dose of D mg/kg bw is",
      "amt = D * BW * 1000 / 72.06 umol, e.g. 50 mg/kg at BW = 70 kg",
      "is 48569 umol)"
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
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults (reference individual)",
    weight_median = "70 kg (reference body weight)",
    dose_range = paste(
      "Oral MGO; reverse dosimetry over the dose range needed to reach the",
      "in vitro effective concentrations (doses above 200 mg/kg use fa = 0.45)"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic whole-body PBPK scaled from the",
      "mouse model. Physiological parameters are human reference values",
      "(Supplementary Table S1; Brown et al.). Tissue/blood partition",
      "coefficients were computed with the Rodgers and Rowland method via the",
      "online QIVIVE tool. The whole-body apparent clearance CLapp = 7.69",
      "L/h/kg is assumed identical to the mouse value, since glyoxalase-system",
      "detoxification of dicarbonyls is universal basal mammalian physiology.",
      "The absorption lag is omitted (it does not affect the predicted Cmax",
      "and is irrelevant for QIVIVE). The fraction absorbed fa defaults to 1;",
      "the paper sets fa = 0.45 for oral doses above 200 mg/kg."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Supplementary Table S1 / human model code
    # (human reference values; Brown et al.)
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # Table S1, human BW = 70

    # ---- tissue volume fractions (unitless) -----------------------------
    fvol_fat <- fixed(0.214)
    label("Fat tissue volume as fraction of body weight (unitless)") # Table S1, human VFc
    fvol_liver <- fixed(0.026)
    label("Liver tissue volume as fraction of body weight (unitless)") # Table S1, human VLc
    fvol_blood <- fixed(0.079)
    label("Blood volume as fraction of body weight (unitless)") # Table S1, human VBc
    fvol_rapidly_perfused <- fixed(0.068)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # Table S1, human VRc
    fvol_slowly_perfused <- fixed(0.613)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # Table S1, human VSc

    # ---- cardiac output and blood-flow fractions ------------------------
    qcc <- fixed(15)
    label("Cardiac output allometric coefficient; QC = QCc * BW^0.74 (L/h)") # Table S1, human QC = 15*BW^0.74
    fq_fat <- fixed(0.052)
    label("Fraction of cardiac output to fat (unitless)") # Table S1, human QFc
    fq_liver <- fixed(0.227)
    label("Fraction of cardiac output to liver (unitless)") # Table S1, human QLc
    fq_rapidly_perfused <- fixed(0.370)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # Table S1, human QRc
    fq_slowly_perfused <- fixed(0.351)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # Table S1, human QSc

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
    # Gastrointestinal transport and absorption -- human model code
    # =====================================================================
    kst <- fixed(2.8)
    label("Stomach emptying rate (1/h)") # human code, ksto = 2.8
    papp_caco2 <- fixed(-5.96)
    label("Log10 apparent permeability from the Caco-2 model (log10 cm/s)") # human code, PappCaco2 = -5.96 (Papp,Caco-2 = 1.09e-6 cm/s)
    v_small_intestine_segment <- fixed(1.29)
    label("Volume of each small-intestine lumen sub-compartment (L)") # human code, Vin = 1.29
    sa_small_intestine_segment <- fixed(10.3)
    label("Surface area of each small-intestine lumen sub-compartment (dm^2)") # human code, SAin = 10.3
    ktr_small_intestine <- fixed(2.19)
    label("Transfer rate between small-intestine lumen sub-compartments (1/h)") # human code, kin = 2.19
    fa <- fixed(1)
    label("Fraction absorbed (fraction)") # human code, fa = 1; set to 0.45 for oral doses above 200 mg/kg
    k_colon_feces <- fixed(0.27)
    label("Transfer rate from colon to feces (1/h)") # human code, kfe = 0.27

    # =====================================================================
    # Metabolism / clearance and constants
    # =====================================================================
    clapp <- fixed(7.69)
    label("Whole-body apparent clearance of MGO (L/h/kg)") # human code, CLapp = 7.69 (assumed equal to mouse)
  })

  model({
    # =====================================================================
    # Scaling calculations (human model code)
    # =====================================================================
    # ---- tissue volumes (L) ---------------------------------------------
    VF <- fvol_fat * bw
    VL <- fvol_liver * bw
    VB <- fvol_blood * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    # ---- cardiac output and blood flows (L/h) ---------------------------
    QC <- qcc * bw^0.74 # human QC = 15 * BW^0.74
    QF <- fq_fat * QC
    QL <- fq_liver * QC
    QR <- fq_rapidly_perfused * QC
    QS <- fq_slowly_perfused * QC

    # ---- Caco-2 apparent permeability scaled to in vivo (Eq. 1) ---------
    # Eq. 1: Log(Papp,human) = 0.6836*Log(Papp,Caco-2) - 0.5579; the
    # *3600/10 converts cm/s to dm/h. No mouse interspecies factor here.
    PappHuman <- 10^(0.6836 * papp_caco2 - 0.5579) * 3600 / 10
    # Absorption-rate constant from each lumen sub-compartment (L/h).
    kabin <- PappHuman * sa_small_intestine_segment * fa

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
    # ODEs (human model code)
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

    # =====================================================================
    # Observation. Blood-to-plasma ratio taken as 1, so blood == plasma.
    # No residual-error or IIV model: Zheng 2024 is a deterministic PBPK.
    # =====================================================================
    Cc <- Cblood
  })
}
