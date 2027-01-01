Wang_2024_deoxynivalenol_pbpk <- function() {
  description <- paste(
    "PBK (whole-body, flow-limited) for the Fusarium mycotoxin deoxynivalenol",
    "(DON) in the adult human (Wang 2024). An oral DON bolus enters the stomach",
    "and transits a four-segment gastrointestinal lumen (stomach, jejunum lumen,",
    "ileum lumen, large-intestine lumen); DON is absorbed from each intestinal",
    "lumen segment into intestinal tissue with segment-specific first-order",
    "absorption constants scaled from an in vitro Caco-2 apparent-permeability",
    "value. Six flow-limited tissue groups (intestinal tissue, liver, fat,",
    "rapidly perfused, slowly perfused, blood) describe systemic distribution.",
    "DON is cleared hepatically by capacity-unlimited intrinsic clearance scaled",
    "from human liver microsomes and renally by glomerular filtration of the",
    "unbound fraction. Tissue/blood partition coefficients were predicted in",
    "silico (QIVIVE / Berezhkovskiy). Deterministic: the publication reports no",
    "IIV and no residual error; every parameter comes from in vitro or in silico",
    "sources. This is the standalone DON model used for the urinary free-DON",
    "evaluation (Table 1, Figure 3) and the PBK-facilitated reverse dosimetry of",
    "the in vitro IL-1beta concentration-response curve (Figure 4). Its coupled",
    "DON + bile-acid (GCDCA) companion is Wang_2024_deoxynivalenol_gcdca_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Wang J, de Bruijn V, Rietjens IMCM, Kramer NI, Bouwmeester H. Use of",
    "Physiologically Based Kinetic Modeling to Predict Deoxynivalenol Metabolism",
    "and Its Role in Intestinal Inflammation and Bile Acid Kinetics in Humans.",
    "J Agric Food Chem. 2024;72(1):806-818. doi:10.1021/acs.jafc.3c07137.",
    "PMCID: PMC10786035. The complete Berkeley Madonna ODE listing with all",
    "physiological, partition, scaling and kinetic parameters is Supporting",
    "Information Section S2; tissue/blood partition coefficients are Table S1;",
    "human physiological parameters are Table S2.",
    sep = " "
  )
  vignette <- "Wang_2024_deoxynivalenol"
  units <- list(
    time = "h",
    dosing = paste(
      "umol (DON, into the stomach; an oral dose of D mg/kg is",
      "amt = D * BW * 1000 / 296.3 umol, e.g. 1 ug/kg at 70 kg = 0.236 umol)"
    ),
    concentration = "umol/L (= uM)"
  )

  # DON enters the stomach as an oral dose (the deposited code sets
  # Init Ast = ODOSEumol). All other states start at zero.
  dosing <- c(
    "stomach" # oral DON into the stomach
  )

  # Every ODE state is in amount units (umol). `cleared` and `urine` are
  # cumulative integrators (no volume, no concentration): they exist so the
  # mass balance closes and the urinary free-DON output can be read. `liver`
  # and `urine` are canonical; the remaining states are paper-mechanistic PBK
  # compartments declared in paper_specific_compartments.
  compartmentData <- list(
    stomach = list(
      analyte = "DON remaining in the stomach",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    jejunum_lumen = list(
      analyte = "DON in the jejunum lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    ileum_lumen = list(
      analyte = "DON in the ileum lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    colon_lumen = list(
      analyte = "DON in the large-intestine (colon) lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    intestine = list(
      analyte = "DON in intestinal tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(analyte = "DON in liver", units = "umol", specimen = "tissue", verified = TRUE),
    cleared = list(
      analyte = "DON eliminated by hepatic metabolism (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat = list(analyte = "DON in fat tissue", units = "umol", specimen = "tissue", verified = TRUE),
    rapid = list(
      analyte = "DON in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow = list(
      analyte = "DON in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood = list(analyte = "DON in blood", units = "umol", specimen = "whole blood", verified = TRUE),
    auc = list(
      analyte = "Time integral of DON blood AMOUNT (deposited code AUC' = AB)",
      units = "umol*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    urine = list(
      analyte = "Free DON excreted in urine (cumulative; glomerular filtration of the unbound fraction)",
      units = "umol",
      specimen = "urine",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c(
    "stomach",
    "jejunum_lumen",
    "ileum_lumen",
    "colon_lumen",
    "intestine",
    "cleared",
    "fat",
    "rapid",
    "slow",
    "blood",
    "auc"
  )
  paper_specific_parameters <- c(
    "diameter_intestine",
    "k_ileum_large_intestine",
    "k_jejunum_ileum",
    "length_jejunum",
    "length_ileum",
    "length_colon"
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "healthy adults",
    age_range = "adult",
    weight_median = "70 kg (reference body weight)",
    dose_range = paste(
      "Model evaluated against urinary free-DON data at oral DON intakes of",
      "1-2.90 ug/kg bw (Table 1); reverse dosimetry of the IL-1beta",
      "concentration-response curve spans the predicted dose-response range",
      "(ED5 = 246 ug/kg bw/day)."
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro / in silico PBK model.",
      "Physiological volumes and blood flows are human reference values (Brown",
      "et al. 1997, Table S2). Tissue/blood partition coefficients were predicted",
      "in silico with the QIVIVE tool (Berezhkovskiy method) from logP = -0.71,",
      "fup = 0.862 and blood:plasma ratio 0.6523 (Table S1). The in vitro Caco-2",
      "apparent permeability (3.3e-6 cm/s) was scaled to an in vivo value",
      "(PappDONc = 1.2883, x10^-4 cm/s) and converted to segment-specific",
      "first-order absorption constants from intestinal geometry. Gastrointestinal",
      "transit rates (ksto, kin1, kin2) are from Kimura & Higaki 2002. Hepatic",
      "intrinsic clearance (0.008 mL/min/mg microsomal protein) is from human",
      "liver microsomes (Faeste et al. 2018) scaled with a microsomal protein",
      "yield of 32 mg/g liver (Barter et al. 2007). Renal clearance is glomerular",
      "filtration (1.8 mL/min/kg) of the unbound fraction."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Supporting Information S2 ('Physiological
    # parameters'); Table S2 (Brown et al. 1997). Fractions of body weight
    # and of cardiac output. All fixed.
    # =====================================================================
    bw <- fixed(70)
    label("Body weight (kg)") # S2, BW = 70 {Kg}; Table S2
    fvol_liver <- fixed(0.026)
    label("Liver tissue volume fraction of BW (unitless)") # S2, VLc; Table S2
    fvol_rapidly_perfused <- fixed(0.055)
    label("Rapidly perfused tissue volume fraction of BW (unitless)") # S2, VRc; Table S2
    fvol_slowly_perfused <- fixed(0.603)
    label("Slowly perfused tissue volume fraction of BW (unitless)") # S2, VSc; Table S2
    fvol_fat <- fixed(0.214)
    label("Fat tissue volume fraction of BW (unitless)") # S2, VFc; Table S2
    fvol_blood <- fixed(0.079)
    label("Blood volume fraction of BW (unitless)") # S2, VBc; Table S2
    fvol_intestine <- fixed(0.009)
    label("Intestinal tissue volume fraction of BW (unitless)") # S2, VIc; Table S2
    v_colon_lumen <- fixed(0.561)
    label("Large-intestine (colon) lumen content volume (L)") # S2, VLU = 0.561 {L} (Pritchard 2014)

    fq_liver <- fixed(0.046)
    label("Fraction of cardiac output to liver (unitless)") # S2, QLc; Table S2
    fq_rapidly_perfused <- fixed(0.473)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # S2, QRc; Table S2
    fq_slowly_perfused <- fixed(0.248)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # S2, QSc; Table S2
    fq_fat <- fixed(0.052)
    label("Fraction of cardiac output to fat (unitless)") # S2, QFc; Table S2
    fq_intestine <- fixed(0.181)
    label("Fraction of cardiac output to intestinal tissue (unitless)") # S2, QIc; Table S2

    # =====================================================================
    # Physicochemical parameters -- S2 ('Physicochemical parameters').
    # Partition coefficients are tissue:blood numerators divided by the
    # blood:plasma ratio RDON in model() (e.g. PLDON = 0.76 / RDON); the
    # resulting tissue/blood ratios match Table S1 (liver 1.17, rapid 1.21,
    # slow 0.99, fat 0.28, intestine 1.12).
    # =====================================================================
    bpr_don <- fixed(0.6523)
    label("DON blood:plasma ratio (unitless)") # S2, RDON = 0.6523 (Simcyp in silico)
    fu_plasma_don <- fixed(0.862)
    label("DON fraction unbound in plasma (unitless)") # S2, FuDON = 0.862 (Simcyp in silico)
    pc_liver_numerator <- fixed(0.76)
    label("DON liver:blood partition numerator (unitless)") # S2, PLDON = 0.76 / RDON (Table S1 ratio 1.17)
    pc_rapidly_perfused_numerator <- fixed(0.79)
    label("DON rapidly perfused:blood partition numerator (unitless)") # S2, PRDON = 0.79 / RDON (Table S1 ratio 1.21)
    pc_slowly_perfused_numerator <- fixed(0.64)
    label("DON slowly perfused:blood partition numerator (unitless)") # S2, PSDON = 0.64 / RDON (Table S1 ratio 0.99)
    pc_fat_numerator <- fixed(0.18)
    label("DON fat:blood partition numerator (unitless)") # S2, PFDON = 0.18 / RDON (Table S1 ratio 0.28)
    pc_intestine_numerator <- fixed(0.73)
    label("DON intestine:blood partition numerator (unitless)") # S2, PIDON = 0.73 / RDON (Table S1 ratio 1.12)

    # =====================================================================
    # Absorption / gastrointestinal transit -- S2. Caco-2 apparent
    # permeability scaled to in vivo (PappDONc, x10^-4 cm/s); converted to
    # segment-specific absorption constants from intestinal geometry in
    # model(). Transit rates from Kimura & Higaki 2002.
    # =====================================================================
    papp_donc <- fixed(1.2883)
    label("DON in vivo apparent permeability coefficient (10^-4 cm/s)") # S2, PappDONc = 1.2883 (scaled from Caco-2 3.3e-6 cm/s)
    diameter_intestine <- fixed(0.5)
    label("Average diameter of small / large intestine (dm)") # S2, D = 0.5 {dm} (Kararli 1995)
    length_jejunum <- fixed(30.0)
    label("Length of jejunum (dm)") # S2, L1 = 30 {dm} (Kararli 1995)
    length_ileum <- fixed(30.0)
    label("Length of ileum (dm)") # S2, L2 = 30 {dm} (Kararli 1995)
    length_colon <- fixed(18.7)
    label("Length of large intestine (dm)") # S2, L3 = 18.7 {dm} (Kararli 1995)
    kst <- fixed(1.99)
    label("Stomach emptying rate (1/h)") # S2, ksto = 1.99 (Kimura & Higaki 2002)
    k_jejunum_ileum <- fixed(2.17)
    label("DON transfer rate jejunum to ileum lumen (1/h)") # S2, kin1 = 2.17 (Kimura & Higaki 2002)
    k_ileum_large_intestine <- fixed(0.25)
    label("DON transfer rate ileum to large-intestine lumen (1/h)") # S2, kin2 = 0.25 (Kimura & Higaki 2002)

    # =====================================================================
    # Clearance -- S2. Hepatic intrinsic clearance (human liver microsomes,
    # Faeste 2018) scaled with microsomal protein yield; renal glomerular
    # filtration of the unbound fraction.
    # =====================================================================
    clint_donc <- fixed(0.008)
    label("Unscaled hepatic intrinsic clearance; per mg microsomal protein (mL/min/mg)") # S2, CLintDONc = 0.008 (Faeste 2018)
    mppgl <- fixed(32)
    label("Hepatic microsomal protein yield per gram liver (mg/g)") # S2, VLM = 32 (Barter 2007)
    gfr <- fixed(1.8)
    label("Glomerular filtration rate per kg body weight (mL/min/kg)") # S2, GFR = 1.8 (Walton 2004)
  })

  model({
    # =====================================================================
    # Scaled volumes (L) and blood flows (L/h). QC = 15 * BW^0.74 (Brown
    # et al. 1997).
    # =====================================================================
    VL <- fvol_liver * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    VF <- fvol_fat * bw
    VB <- fvol_blood * bw
    VI <- fvol_intestine * bw

    QC <- 15 * bw^0.74
    QL <- fq_liver * QC
    QR <- fq_rapidly_perfused * QC
    QS <- fq_slowly_perfused * QC
    QF <- fq_fat * QC
    QI <- fq_intestine * QC

    # =====================================================================
    # Partition coefficients (numerator / blood:plasma ratio).
    # =====================================================================
    PLDON <- pc_liver_numerator / bpr_don
    PRDON <- pc_rapidly_perfused_numerator / bpr_don
    PSDON <- pc_slowly_perfused_numerator / bpr_don
    PFDON <- pc_fat_numerator / bpr_don
    PIDON <- pc_intestine_numerator / bpr_don

    # =====================================================================
    # Intestinal absorption constants (S2). Papp (x10^-4 cm/s) -> dm/h;
    # luminal volumes and surface areas from intestinal geometry; kab =
    # Papp * surface area / lumen volume.
    # =====================================================================
    PappDON <- papp_donc / 10000 * 3600 / 10 # dm/h
    Vin1 <- 3.14 * (diameter_intestine / 2) * (diameter_intestine / 2) * length_jejunum # jejunum lumen volume (L)
    SAin1 <- 3.14 * diameter_intestine * length_jejunum # jejunum lumen surface area (dm^2)
    kab1 <- PappDON * SAin1 / Vin1 # jejunum absorption constant (1/h)
    Vin2 <- 3.14 * (diameter_intestine / 2) * (diameter_intestine / 2) * length_ileum # ileum lumen volume (L)
    SAin2 <- 3.14 * diameter_intestine * length_ileum # ileum lumen surface area (dm^2)
    kab2 <- PappDON * SAin2 / Vin2 # ileum absorption constant (1/h)
    SAin3 <- 3.14 * diameter_intestine * length_colon # large-intestine surface area (dm^2)
    kab3 <- PappDON * SAin3 / v_colon_lumen # large-intestine absorption constant (1/h)

    # =====================================================================
    # Clearances. Hepatic: mL/min/mg -> L/h/entire liver with liver grams
    # per kg (VLc * 1000) and whole-body scaling (S2 CLintDON). Renal:
    # mL/min/kg -> L/h (S2 GF).
    # =====================================================================
    CLintDON <- clint_donc * mppgl * (fvol_liver * 1000) * bw * 60 / 1000 # L/h
    GF <- gfr / 1000 * bw * 60 # L/h

    # =====================================================================
    # Concentrations (umol/L). CV* are venous-equilibrium concentrations
    # leaving each tissue (tissue concentration / partition coefficient).
    # =====================================================================
    Cin1 <- jejunum_lumen / Vin1
    Cin2 <- ileum_lumen / Vin2
    CLIDON <- colon_lumen / v_colon_lumen
    CIDON <- intestine / VI
    CVIDON <- CIDON / PIDON
    CLDON <- liver / VL
    CVLDON <- CLDON / PLDON
    CF <- fat / VF
    CVF <- CF / PFDON
    CR <- rapid / VR
    CVR <- CR / PRDON
    CS <- slow / VS
    CVS <- CS / PSDON
    CB <- blood / VB

    # hepatic metabolic elimination rate (umol/h)
    rclear <- CLintDON * CVLDON

    # =====================================================================
    # DON PBK ODEs (S2 'Main model calculations/dynamics'). Amounts (umol).
    # =====================================================================
    d/dt(stomach) <- -kst * stomach
    d/dt(jejunum_lumen) <- kst * stomach - k_jejunum_ileum * jejunum_lumen - kab1 * jejunum_lumen
    d/dt(ileum_lumen) <- k_jejunum_ileum * jejunum_lumen - k_ileum_large_intestine * ileum_lumen - kab2 * ileum_lumen
    d/dt(colon_lumen) <- k_ileum_large_intestine * ileum_lumen - kab3 * colon_lumen
    d/dt(intestine) <- QI * (CB - CVIDON) + kab1 * jejunum_lumen +
      kab2 * ileum_lumen + kab3 * colon_lumen
    d/dt(liver) <- QL * CB + QI * CVIDON - (QL + QI) * CVLDON - rclear
    d/dt(cleared) <- rclear
    d/dt(fat) <- QF * (CB - CVF)
    d/dt(rapid) <- QR * (CB - CVR)
    d/dt(slow) <- QS * (CB - CVS)
    d/dt(blood) <- (QL + QI) * CVLDON + QF * CVF + QS * CVS + QR * CVR -
      (QL + QI + QF + QS + QR) * CB - GF * CB * fu_plasma_don
    d/dt(auc) <- blood
    d/dt(urine) <- GF * CB * fu_plasma_don

    # =====================================================================
    # Observations (umol/L = uM). Whole-blood concentrations converted to
    # plasma via the blood:plasma ratio RDON. Cven_intestine is the unbound-
    # corrected intestinal venous plasma concentration driving the IL-1beta
    # reverse dosimetry (S2 CVIPDON). Deterministic: no residual error / IIV.
    # =====================================================================
    Cc <- CB / bpr_don # systemic plasma DON
    Cven_intestine <- CVIDON / bpr_don # intestinal venous plasma DON (reverse-dosimetry driver)
  })
}
