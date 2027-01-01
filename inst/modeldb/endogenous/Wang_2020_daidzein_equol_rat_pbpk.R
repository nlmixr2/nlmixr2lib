Wang_2020_daidzein_equol_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited) for the dietary",
    "isoflavone daidzein and its gut-microbial metabolite S-equol in the rat.",
    "Seven flow-limited tissue groups (blood, liver, fat, rapidly perfused,",
    "slowly perfused, small-intestine tissue) plus a small-intestine lumen and",
    "a large-intestine lumen; the large-intestine lumen is the microbiota",
    "compartment where capacity-limited (Michaelis-Menten) gut-microbial",
    "metabolism converts daidzein to dihydrodaidzein (DHD), S-equol and",
    "O-desmethylangolensin (O-DMA). Small-intestine and hepatic phase-II",
    "glucuronidation of daidzein, and hepatic glucuronidation of S-equol, are",
    "also capacity-limited (sulfation was taken as negligible for the rat). A",
    "coupled S-equol sub-model (large-intestine lumen, liver, fat,",
    "rapidly/slowly perfused, blood) receives the microbially formed S-equol",
    "via a first-order transfer from lumen to liver. All kinetic constants come",
    "from in vitro anaerobic rat fecal incubations (microbial steps) and pooled",
    "rat liver S9 incubations (S-equol conjugation), scaled to the whole body.",
    "Deterministic: the publication reports no IIV and no residual error.",
    "Daidzein enters as an oral dose into the small-intestine lumen. This is the",
    "rat counterpart of the human model Wang 2022 (PMC8759082).",
    sep = " "
  )
  reference <- paste(
    "Wang Q, Spenkelink B, Boonpawa R, Rietjens IMCM, Beekmann K. Use of",
    "Physiologically Based Kinetic Modeling to Predict Rat Gut Microbial",
    "Metabolism of the Isoflavone Daidzein to S-Equol and Its Consequences for",
    "ERalpha Activation. Mol Nutr Food Res. 2020;64(8):e1900912.",
    "doi:10.1002/mnfr.201900912. PMCID: PMC7154660. Gut-microbial kinetic",
    "constants Table 2; S-equol glucuronidation kinetics Table 3; physiological",
    "and partition parameters Table 1; the complete Berkeley Madonna ODE listing",
    "with all physiological, partition and scaling parameters is Supporting",
    "Information 1 (PBK modelling code).",
    sep = " "
  )
  vignette <- "Wang_2020_daidzein_equol_rat"
  paper_specific_parameters <- c(
    "KmLDAI4iG",
    "KmLDAI7G",
    "KmLEQUG1",
    "KmLEQUG2",
    "KmLIDHD",
    "KmLIEQU",
    "KmLIODMA",
    "KmSIDAI4iG",
    "KmSIDAI7G",
    "k_small_intestine_large_intestine",
    "PFDAI",
    "PFEQU",
    "PIDAI",
    "PLDAI",
    "PLEQU",
    "PRDAI",
    "PREQU",
    "PSDAI",
    "PSEQU",
    "s9_protein_small_intestine",
    "VmaxLDAI4iGc",
    "VmaxLDAI7Gc",
    "VmaxLEQUG1c",
    "VmaxLEQUG2c",
    "VmaxLIDHDc",
    "VmaxLIEQUc",
    "VmaxLIODMAc",
    "VmaxSIDAI4iGc",
    "VmaxSIDAI7Gc"
  )
  units <- list(
    time = "h",
    dosing = paste(
      "umol (daidzein, into the small-intestine lumen; an oral dose of",
      "D mg/kg is amt = D * BW * 1000 / 254.23 umol with BW = 0.25 kg)"
    ),
    concentration = "umol/L (= uM; blood-to-plasma ratio taken as 1)"
  )

  # Daidzein enters the small-intestine lumen as an oral dose (the deposited
  # code sets Init ASILuDAI = ODOSEumol). All other states start at zero.
  dosing <- c(
    "si_lumen" # oral daidzein into the small-intestine lumen
  )

  # Every ODE state, in amount units (umol) unless noted. The metabolite
  # `a_*` states are cumulative amounts formed (integrators); they carry no
  # volume and no concentration and exist so the mass balance closes.
  compartmentData <- list(
    si_lumen = list(
      analyte = "Daidzein remaining in the small-intestine lumen (unabsorbed)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    si_tissue = list(
      analyte = "Daidzein in small-intestine tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_si_dai7g = list(
      analyte = "Daidzein-7-O-glucuronide formed in small-intestine tissue (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_si_dai4ig = list(
      analyte = "Daidzein-4'-O-glucuronide formed in small-intestine tissue (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    li_lumen = list(
      analyte = "Daidzein in the large-intestine lumen (microbiota compartment)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_dhd = list(
      analyte = "Dihydrodaidzein (DHD) formed by gut microbiota (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_equol_formed = list(
      analyte = "S-equol formed by gut microbiota in the large-intestine lumen (cumulative source term for the S-equol sub-model)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_odma = list(
      analyte = "O-desmethylangolensin (O-DMA) formed by gut microbiota (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver = list(
      analyte = "Daidzein in liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_liv_dai7g = list(
      analyte = "Daidzein-7-O-glucuronide formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_liv_dai4ig = list(
      analyte = "Daidzein-4'-O-glucuronide formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat = list(
      analyte = "Daidzein in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapid = list(
      analyte = "Daidzein in rapidly perfused tissue (heart, lung, brain, etc.)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow = list(
      analyte = "Daidzein in slowly perfused tissue (skin, muscle, bone, etc.)",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood = list(
      analyte = "Daidzein in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    auc_dai = list(
      analyte = "Time integral of daidzein blood AMOUNT (SI1 AUC'=AB). The paper's reported daidzein AUC(0-4h) is labelled umol*h/L but is an amount integral in umol*h (see the vignette Errata)",
      units = "umol*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    li_lumen_equol = list(
      analyte = "S-equol in the large-intestine lumen",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver_equol = list(
      analyte = "S-equol in liver",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_liv_equg1 = list(
      analyte = "S-equol glucuronide-1 formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_liv_equg2 = list(
      analyte = "S-equol glucuronide-2 formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat_equol = list(
      analyte = "S-equol in fat tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapid_equol = list(
      analyte = "S-equol in rapidly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slow_equol = list(
      analyte = "S-equol in slowly perfused tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    blood_equol = list(
      analyte = "S-equol in blood",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    auc_equol = list(
      analyte = "Time integral of S-equol blood AMOUNT (SI1 AUCEQU'=ABEQU)",
      units = "umol*h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # All ODE states are paper-mechanistic PBPK compartments not in the
  # canonical register (`liver` is canonical; the rest are declared here).
  paper_specific_compartments <- c(
    "si_lumen",
    "si_tissue",
    "a_si_dai7g",
    "a_si_dai4ig",
    "li_lumen",
    "a_dhd",
    "a_equol_formed",
    "a_odma",
    "a_liv_dai7g",
    "a_liv_dai4ig",
    "fat",
    "rapid",
    "slow",
    "blood",
    "auc_dai",
    "li_lumen_equol",
    "liver_equol",
    "a_liv_equg1",
    "a_liv_equg2",
    "fat_equol",
    "rapid_equol",
    "slow_equol",
    "blood_equol",
    "auc_equol"
  )

  population <- list(
    species = "rat (Wistar; liver S9 from Sprague-Dawley)",
    n_subjects = NA_integer_,
    disease_state = "healthy rats",
    age_range = "adult",
    weight_median = "0.25 kg (reference body weight)",
    dose_range = paste(
      "Model predictions made for oral daidzein 1.14-30 mg/kg bw (literature",
      "Cmax comparison, Figure 7 / Tables S1-S2); Figure 6 profiles simulated",
      "at 20 mg/kg; sensitivity analysis at 2, 38 and 80 mg/kg"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic in vitro-in silico PBK model.",
      "Physiological parameters are rat reference values (Brown et al. 1997,",
      "Table 1); tissue/blood partition coefficients were computed by the QPPR",
      "of DeJongh et al. 1997 from log P values of 2.51 (daidzein) and 3.20",
      "(S-equol). Gut-microbial kinetic constants (Vmax, Km for DHD, S-equol,",
      "O-DMA formation) were derived in vitro from pooled anaerobic fecal",
      "incubations of Wistar rats (20 males + 20 females; Table 2). S-equol",
      "glucuronidation kinetics were derived from pooled male Sprague-Dawley",
      "rat liver S9 fractions (Table 3). Daidzein phase-II (SI and liver)",
      "kinetics and the SI/liver S9 protein yields were taken from the",
      "literature (Islam et al. 2014; Cubitt et al. 2011). Sulfation was taken",
      "as negligible for the rat (catalytic efficiency >=2 orders of magnitude",
      "below glucuronidation), so unlike the human Wang 2022 model this model",
      "carries no sulfate conjugates."
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- SI1 code block 'Physiological parameters'
    # (Brown et al. 1997, reference 1 in SI1; also Table 1)
    # =====================================================================
    bw <- fixed(0.25)
    label("Body weight (kg)") # SI1, BW = 0.250 {Kg}; Table 1 body weight 0.25
    fvol_small_intestine <- fixed(0.014)
    label("Small-intestine tissue volume as fraction of body weight (unitless)") # SI1, VSIc; Table 1 small intestine 1.4%
    fvol_liver <- fixed(0.034)
    label("Liver tissue volume as fraction of body weight (unitless)") # SI1, VLc; Table 1 liver 3.4%
    fvol_rapidly_perfused <- fixed(0.068)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # SI1, VRc; Table 1 rapidly perfused 6.8%
    fvol_slowly_perfused <- fixed(0.667)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # SI1, VSc; Table 1 slowly perfused 66.7%
    fvol_fat <- fixed(0.070)
    label("Fat tissue volume as fraction of body weight (unitless)") # SI1, VFc; Table 1 fat 7.0%
    fvol_blood <- fixed(0.074)
    label("Blood volume as fraction of body weight (unitless)") # SI1, VBc; Table 1 blood 7.4%
    fvol_gut_microbiota <- fixed(0.0164)
    label("Feces (gut-microbiota compartment) mass as fraction of body weight (unitless)") # SI1, VMB (fecal fraction of bw, reference 7)

    # ---- blood flows (SI1 'Blood flow rates', Brown et al. 1997) ---------
    qc <- fixed(5.38)
    label("Cardiac output (L/h)") # SI1, QC = 5.38 {L/h} (= 15 * BW^0.74); Table 1
    fq_small_intestine <- fixed(0.151)
    label("Fraction of cardiac output to small intestine (unitless)") # SI1, QSIc; Table 1 intestine 15.1%
    fq_liver <- fixed(0.099)
    label("Fraction of cardiac output to liver (unitless)") # SI1, QLc; Table 1 liver 9.9%
    fq_rapidly_perfused <- fixed(0.51)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # SI1, QRc; Table 1 rapidly perfused 51.0%
    fq_slowly_perfused <- fixed(0.17)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # SI1, QSc; Table 1 slowly perfused 17.0%
    fq_fat <- fixed(0.07)
    label("Fraction of cardiac output to fat (unitless)") # SI1, QFc; Table 1 fat 7.0%

    # =====================================================================
    # Partition coefficients -- SI1 'Physicochemical parameters'
    # (QPPR of DeJongh et al. 1997, reference 2 in SI1; Table 1)
    # =====================================================================
    PIDAI <- fixed(1.62)
    label("Daidzein intestine/blood partition coefficient (unitless)") # SI1, PIDAI; Table 1 daidzein intestine 1.62
    PLDAI <- fixed(1.62)
    label("Daidzein liver/blood partition coefficient (unitless)") # SI1, PLDAI; Table 1 daidzein liver 1.62
    PRDAI <- fixed(1.62)
    label("Daidzein rapidly perfused tissue/blood partition coefficient (unitless)") # SI1, PRDAI; Table 1 daidzein rapidly perfused 1.62
    PSDAI <- fixed(0.58)
    label("Daidzein slowly perfused tissue/blood partition coefficient (unitless)") # SI1, PSDAI; Table 1 daidzein slowly perfused 0.58
    PFDAI <- fixed(44.75)
    label("Daidzein fat/blood partition coefficient (unitless)") # SI1, PFDAI; Table 1 daidzein fat 44.75
    PLEQU <- fixed(2.44)
    label("S-equol liver/blood partition coefficient (unitless)") # SI1, PLEQU; Table 1 S-equol liver 2.44
    PREQU <- fixed(2.44)
    label("S-equol rapidly perfused tissue/blood partition coefficient (unitless)") # SI1, PREQU; Table 1 S-equol rapidly perfused 2.44
    PSEQU <- fixed(0.72)
    label("S-equol slowly perfused tissue/blood partition coefficient (unitless)") # SI1, PSEQU; Table 1 S-equol slowly perfused 0.72
    PFEQU <- fixed(96.29)
    label("S-equol fat/blood partition coefficient (unitless)") # SI1, PFEQU; Table 1 S-equol fat 96.29

    # =====================================================================
    # Absorption/transfer rate constants -- SI1 'absorption/transfer rates'
    # =====================================================================
    ka <- fixed(3.43)
    label("Absorption rate of daidzein from small-intestine lumen to tissue (1/h)") # SI1, Ka (reference 3: Steensma et al. 2004)
    k_large_intestine_liver <- fixed(3.43)
    label("Transfer rate of daidzein from large-intestine lumen to liver (1/h)") # SI1, Kb (reference 3)
    k_small_intestine_large_intestine <- fixed(0.464)
    label("Transfer rate of daidzein from small- to large-intestine lumen (1/h)") # SI1, Ksl (reference 4: Kimura & Higaki 2002)
    k_large_intestine_liver_equol <- fixed(3.43)
    label("Transfer rate of S-equol from large-intestine lumen to liver (1/h)") # SI1, Kll (reference 3)

    # =====================================================================
    # Scaling factors for in vitro-to-in vivo Vmax scaling -- SI1
    # =====================================================================
    s9_protein_small_intestine <- fixed(38.6)
    label("Small-intestine S9 protein yield; S9 protein per intestine (mg/g)") # SI1, S9SI (reference 5: Cubitt et al. 2011)
    s9pgl <- fixed(143)
    label("Liver S9 protein yield; S9 protein per liver (mg/g)") # SI1, VLS9 (reference 8; 108 cytosolic + 35 microsomal)

    # =====================================================================
    # Small-intestine daidzein phase-II kinetics -- SI1 (Islam et al. 2014)
    # unscaled Vmax {nmol/min/mg S9 protein}; Km {umol/L}
    # =====================================================================
    VmaxSIDAI7Gc <- fixed(1.3)
    label("Unscaled Vmax, daidzein-7-O-glucuronide by small intestine; per mg S9 (nmol/min/mg)") # SI1, VmaxSIDAI7Gc (reference 6)
    VmaxSIDAI4iGc <- fixed(0.15)
    label("Unscaled Vmax, daidzein-4'-O-glucuronide by small intestine; per mg S9 (nmol/min/mg)") # SI1, VmaxSIDAI4iGc (reference 6)
    KmSIDAI7G <- fixed(7.10)
    label("Km, daidzein-7-O-glucuronide by small intestine (umol/L)") # SI1, KmSIDAI7G (reference 6)
    KmSIDAI4iG <- fixed(49.20)
    label("Km, daidzein-4'-O-glucuronide by small intestine (umol/L)") # SI1, KmSIDAI4iG (reference 6)

    # =====================================================================
    # Large-intestine (microbial) daidzein kinetics -- Table 2; unscaled
    # Vmax {umol/h/g feces}; Km {umol/L}
    # =====================================================================
    VmaxLIDHDc <- fixed(0.35)
    label("Unscaled Vmax, DHD formation by gut microbiota; feces (umol/h/g)") # Table 2, DHD Vmax 0.35; SI1 VmaxLIDHDc
    VmaxLIEQUc <- fixed(0.28)
    label("Unscaled Vmax, S-equol formation by gut microbiota; feces (umol/h/g)") # Table 2, S-equol Vmax 0.28; SI1 VmaxLIEQUc
    VmaxLIODMAc <- fixed(0.04)
    label("Unscaled Vmax, O-DMA formation by gut microbiota; feces (umol/h/g)") # Table 2, O-DMA Vmax 0.04; SI1 VmaxLIODMAc
    KmLIDHD <- fixed(1.69)
    label("Km, DHD formation by gut microbiota (umol/L)") # Table 2, DHD Km 1.69; SI1 KmLIDHD
    KmLIEQU <- fixed(1.08)
    label("Km, S-equol formation by gut microbiota (umol/L)") # Table 2, S-equol Km 1.08; SI1 KmLIEQU
    KmLIODMA <- fixed(2.42)
    label("Km, O-DMA formation by gut microbiota (umol/L)") # Table 2, O-DMA Km 2.42; SI1 KmLIODMA

    # =====================================================================
    # Liver daidzein phase-II kinetics -- SI1 (Islam et al. 2014)
    # unscaled Vmax {nmol/min/mg S9 protein}; Km {umol/L}
    # =====================================================================
    VmaxLDAI7Gc <- fixed(1.40)
    label("Unscaled Vmax, daidzein-7-O-glucuronide by liver; per mg S9 (nmol/min/mg)") # SI1, VmaxLDAI7Gc (reference 6)
    VmaxLDAI4iGc <- fixed(0.30)
    label("Unscaled Vmax, daidzein-4'-O-glucuronide by liver; per mg S9 (nmol/min/mg)") # SI1, VmaxLDAI4iGc (reference 6)
    KmLDAI7G <- fixed(5.60)
    label("Km, daidzein-7-O-glucuronide by liver (umol/L)") # SI1, KmLDAI7G (reference 6)
    KmLDAI4iG <- fixed(77.70)
    label("Km, daidzein-4'-O-glucuronide by liver (umol/L)") # SI1, KmLDAI4iG (reference 6)

    # =====================================================================
    # Liver S-equol phase-II kinetics -- Table 3; from pooled SD rat liver
    # S9 incubations. unscaled Vmax {nmol/min/mg S9 protein}; Km {umol/L}
    # =====================================================================
    VmaxLEQUG1c <- fixed(11.02)
    label("Unscaled Vmax, S-equol glucuronide-1 by liver; per mg S9 (nmol/min/mg)") # Table 3, S-equol glucuronide-1 Vmax 11.0; SI1 VmaxLEQUG1c 11.02
    VmaxLEQUG2c <- fixed(10.61)
    label("Unscaled Vmax, S-equol glucuronide-2 by liver; per mg S9 (nmol/min/mg)") # Table 3, S-equol glucuronide-2 Vmax 10.6; SI1 VmaxLEQUG2c 10.61
    KmLEQUG1 <- fixed(22.48)
    label("Km, S-equol glucuronide-1 by liver (umol/L)") # Table 3, S-equol glucuronide-1 Km 22.5; SI1 KmLEQUG1 22.48
    KmLEQUG2 <- fixed(13.72)
    label("Km, S-equol glucuronide-2 by liver (umol/L)") # Table 3, S-equol glucuronide-2 Km 13.7; SI1 KmLEQUG2 13.72
  })

  model({
    # =====================================================================
    # Scaling calculations (SI1)
    # =====================================================================
    # ---- tissue volumes (L) ---------------------------------------------
    VSI <- fvol_small_intestine * bw
    VL <- fvol_liver * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw
    VF <- fvol_fat * bw
    VB <- fvol_blood * bw
    # ---- gram-of-tissue-per-kg factors used in the S9 Vmax scaling ------
    SI <- fvol_small_intestine * 1000
    L <- fvol_liver * 1000
    # ---- blood flows (L/h) ----------------------------------------------
    QSI <- fq_small_intestine * qc
    QL <- fq_liver * qc
    QR <- fq_rapidly_perfused * qc
    QS <- fq_slowly_perfused * qc
    QF <- fq_fat * qc

    # ---- scaled Vmax values (umol/h) ------------------------------------
    # Small-intestine S9: nmol/min/mg -> umol/h over the whole SI S9 pool.
    VmaxSIDAI7G <- VmaxSIDAI7Gc / 1000 * 60 * s9_protein_small_intestine * SI * bw
    VmaxSIDAI4iG <- VmaxSIDAI4iGc / 1000 * 60 * s9_protein_small_intestine * SI * bw
    # Large-intestine microbiota: umol/h/g feces -> umol/h over fecal mass.
    VmaxLIDHD <- VmaxLIDHDc * 1000 * fvol_gut_microbiota * bw
    VmaxLIEQU <- VmaxLIEQUc * 1000 * fvol_gut_microbiota * bw
    VmaxLIODMA <- VmaxLIODMAc * 1000 * fvol_gut_microbiota * bw
    # Liver S9: nmol/min/mg -> umol/h over the whole liver S9 pool.
    VmaxLDAI7G <- VmaxLDAI7Gc / 1000 * 60 * s9pgl * L * bw
    VmaxLDAI4iG <- VmaxLDAI4iGc / 1000 * 60 * s9pgl * L * bw
    VmaxLEQUG1 <- VmaxLEQUG1c / 1000 * 60 * s9pgl * L * bw
    VmaxLEQUG2 <- VmaxLEQUG2c / 1000 * 60 * s9pgl * L * bw

    # =====================================================================
    # Concentrations (umol/L). CV* are venous-equilibrium concentrations
    # leaving each tissue (tissue concentration / partition coefficient).
    # The large-intestine lumen concentration is divided by the daidzein
    # intestine partition coefficient before the microbial MM (SI1:
    # CVLIDAI = CLIDAI/PIDAI), which differs from the human Wang 2022 code.
    # =====================================================================
    CSIDAI <- si_tissue / VSI
    CVSIDAI <- CSIDAI / PIDAI
    CLIDAI <- li_lumen / (fvol_gut_microbiota * bw)
    CVLIDAI <- CLIDAI / PIDAI
    CLDAI <- liver / VL
    CVLDAI <- CLDAI / PLDAI
    CF <- fat / VF
    CVF <- CF / PFDAI
    CR <- rapid / VR
    CVR <- CR / PRDAI
    CS <- slow / VS
    CVS <- CS / PSDAI
    CB <- blood / VB

    CLEQU <- liver_equol / VL
    CVLEQU <- CLEQU / PLEQU
    CFEQU <- fat_equol / VF
    CVFEQU <- CFEQU / PFEQU
    CREQU <- rapid_equol / VR
    CVREQU <- CREQU / PREQU
    CSEQU <- slow_equol / VS
    CVSEQU <- CSEQU / PSEQU
    CBEQU <- blood_equol / VB

    # =====================================================================
    # Capacity-limited (Michaelis-Menten) formation rates (umol/h)
    # =====================================================================
    rSI7G <- VmaxSIDAI7G * CVSIDAI / (KmSIDAI7G + CVSIDAI)
    rSI4iG <- VmaxSIDAI4iG * CVSIDAI / (KmSIDAI4iG + CVSIDAI)
    rLIDHD <- VmaxLIDHD * CVLIDAI / (KmLIDHD + CVLIDAI)
    rLIEQU <- VmaxLIEQU * CVLIDAI / (KmLIEQU + CVLIDAI)
    rLIODMA <- VmaxLIODMA * CVLIDAI / (KmLIODMA + CVLIDAI)
    rLD7G <- VmaxLDAI7G * CVLDAI / (KmLDAI7G + CVLDAI)
    rLD4iG <- VmaxLDAI4iG * CVLDAI / (KmLDAI4iG + CVLDAI)
    rEQUG1 <- VmaxLEQUG1 * CVLEQU / (KmLEQUG1 + CVLEQU)
    rEQUG2 <- VmaxLEQUG2 * CVLEQU / (KmLEQUG2 + CVLEQU)

    # =====================================================================
    # Daidzein main-model ODEs (SI1 'Main model calculations/dynamics')
    # =====================================================================
    d/dt(si_lumen) <- -ka * si_lumen - k_small_intestine_large_intestine * si_lumen
    d/dt(si_tissue) <- ka * si_lumen + QSI * (CB - CVSIDAI) - rSI7G - rSI4iG
    d/dt(a_si_dai7g) <- rSI7G
    d/dt(a_si_dai4ig) <- rSI4iG
    d/dt(li_lumen) <- k_small_intestine_large_intestine * si_lumen - rLIDHD - rLIEQU - rLIODMA - k_large_intestine_liver * li_lumen
    d/dt(a_dhd) <- rLIDHD
    d/dt(a_equol_formed) <- rLIEQU
    d/dt(a_odma) <- rLIODMA
    d/dt(liver) <- QL * CB + QSI * CVSIDAI - (QL + QSI) * CVLDAI -
      rLD7G - rLD4iG + k_large_intestine_liver * li_lumen
    d/dt(a_liv_dai7g) <- rLD7G
    d/dt(a_liv_dai4ig) <- rLD4iG
    d/dt(fat) <- QF * (CB - CVF)
    d/dt(rapid) <- QR * (CB - CVR)
    d/dt(slow) <- QS * (CB - CVS)
    d/dt(blood) <- (QL + QSI) * CVLDAI + QF * CVF + QS * CVS + QR * CVR - qc * CB
    d/dt(auc_dai) <- blood

    # =====================================================================
    # S-equol sub-model ODEs (SI1 'Sub-model calculations/dynamics: S-equol')
    # =====================================================================
    d/dt(li_lumen_equol) <- rLIEQU - k_large_intestine_liver_equol * li_lumen_equol
    d/dt(liver_equol) <- k_large_intestine_liver_equol * li_lumen_equol + (QL + QSI) * CBEQU -
      (QSI + QL) * CVLEQU - rEQUG1 - rEQUG2
    d/dt(a_liv_equg1) <- rEQUG1
    d/dt(a_liv_equg2) <- rEQUG2
    d/dt(fat_equol) <- QF * (CBEQU - CVFEQU)
    d/dt(rapid_equol) <- QR * (CBEQU - CVREQU)
    d/dt(slow_equol) <- QS * (CBEQU - CVSEQU)
    d/dt(blood_equol) <- (QL + QSI) * CVLEQU + QF * CVFEQU +
      QR * CVREQU + QS * CVSEQU - qc * CBEQU
    d/dt(auc_equol) <- blood_equol

    # =====================================================================
    # Observations. Blood-to-plasma ratio taken as 1, so blood == plasma.
    # =====================================================================
    Cc <- CB
    Cc_equol <- CBEQU
    # No residual-error or IIV model: Wang 2020 is a deterministic
    # in vitro-in silico PBK model and reports neither.
  })
}
