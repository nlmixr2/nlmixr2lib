Wang_2021_benzoapyrene_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, flow-limited, coded in Berkeley",
    "Madonna) for benzo[a]pyrene (BaP) and its developmentally toxic active",
    "metabolite 3-hydroxybenzo[a]pyrene (3-OHBaP) in rats after intravenous,",
    "intratracheal, or oral BaP administration (Wang et al. 2021, Arch",
    "Toxicol). Separate arterial and venous blood pools perfuse liver, fat,",
    "lung, rapidly perfused, and slowly perfused tissues; oral absorption",
    "uses a stomach compartment feeding a 7-compartment intestinal transit",
    "chain (Zhang et al. 2018) with Caco-2-scaled apparent permeability and",
    "a colon compartment draining to faeces; intratracheal dosing enters",
    "lung from a trachea compartment. Hepatic BaP oxidation to 3-OHBaP and",
    "to remaining metabolites, and hepatic 3-OHBaP sulfation and",
    "glucuronidation, follow Michaelis-Menten kinetics measured in vitro in",
    "male Sprague-Dawley rat liver microsomes and S9 fractions and scaled",
    "to whole liver; pulmonary metabolism was shown to be negligible and is",
    "omitted. The 3-OHBaP sub-model includes parallel unbound and",
    "protein-bound arterial and venous blood pools (fub = 0.007) to limit",
    "fat partitioning, plus hepatic biliary excretion of both parent and",
    "metabolite to faeces. Deterministic in vitro-in silico model with no",
    "IIV or residual error; Cc and Cc_3oh follow the deposited code's",
    "CBBaPtot and CB3OHBaPtot definitions (venous + arterial sums).",
    sep = " "
  )
  reference <- paste(
    "Wang D, Rietdijk MH, Kamelia L, Boogaard PJ, Rietjens IMCM.",
    "Predicting the in vivo developmental toxicity of benzo[a]pyrene (BaP)",
    "in rats by an in vitro-in silico approach. Arch Toxicol.",
    "2021;95(10):3323-3340. doi:10.1007/s00204-021-03128-7. PMID: 34432120.",
    "PMCID: PMC8448719. Physiological and physicochemical parameters in",
    "Table 1; hepatic metabolic kinetics in Tables 4 and 5; complete",
    "Berkeley Madonna ODE code in Supplementary Material 1.",
    sep = " "
  )
  vignette <- "Wang_2021_benzoapyrene"
  paper_specific_parameters <- c(
    "PappCaco2",
    "sa_intestine_segment",
    "k_trachea_lung",
    "PFBaP",
    "PLBaP",
    "PLuBaP",
    "PRBaP",
    "PSBaP",
    "PF3OHBaP",
    "PL3OHBaP",
    "PLu3OHBaP",
    "PR3OHBaP",
    "PS3OHBaP",
    "VMax1c",
    "VMax2c",
    "VMax3c",
    "Vmax4c"
  )

  units <- list(
    time = "h",
    dosing = "umol (BaP; a dose of D mg/kg bw is amt = D * BW * 1000 / 252.31 umol)",
    concentration = "umol/L (= uM)"
  )

  # Three exposure routes for BaP: intravenous bolus into venous blood
  # (replaces the deposited code's ANe needle wrapper, kd = 1e6 /h),
  # intratracheal bolus into trachea, and oral bolus into stomach.
  dosing <- c("venous", "trachea", "stomach")

  covariateData <- list()

  # Paper-mechanistic PBPK states not in the canonical compartment register
  # (canonical states: trachea, stomach, colon, liver, adipose, lung, venous,
  # arterial, plus the _3oh metabolite-suffixed states liver_3oh, adipose_3oh,
  # lung_3oh, venous_3oh, arterial_3oh).
  paper_specific_compartments <- c(
    "int1",
    "int2",
    "int3",
    "int4",
    "int5",
    "int6",
    "int7",
    "feces",
    "a_met_3oh",
    "a_met_other",
    "rapidly_perfused",
    "slowly_perfused",
    "feces_3oh",
    "a_sulf_3oh",
    "a_gluc_3oh",
    "rapidly_perfused_3oh",
    "slowly_perfused_3oh",
    "venous_3oh_bound",
    "arterial_3oh_bound"
  )

  compartmentData <- list(
    trachea = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    stomach = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int1 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int2 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int3 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int4 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int5 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int6 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int7 = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    colon = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    feces = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "faeces",
      verified = TRUE
    ),
    liver = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_met_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene formed from benzo[a]pyrene in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_met_other = list(
      analyte = "Other benzo[a]pyrene metabolites formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    adipose = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapidly_perfused = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slowly_perfused = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    venous = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial = list(
      analyte = "benzo[a]pyrene",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    feces_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene",
      units = "umol",
      specimen = "faeces",
      verified = TRUE
    ),
    liver_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    a_sulf_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene sulfate formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_gluc_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene glucuronide formed in liver (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    adipose_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapidly_perfused_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slowly_perfused_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    venous_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene (unbound in venous blood)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    venous_3oh_bound = list(
      analyte = "3-hydroxybenzo[a]pyrene (protein-bound in venous blood)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial_3oh = list(
      analyte = "3-hydroxybenzo[a]pyrene (unbound in arterial blood)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial_3oh_bound = list(
      analyte = "3-hydroxybenzo[a]pyrene (protein-bound in arterial blood)",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = NA_integer_,
    weight_range = "200-290 g across evaluation kinetic studies (Table 2); 245 g median used in model (Table 1)",
    weight_median = "0.245 kg (245 g)",
    disease_state = "healthy rats (in vitro-in silico PBK model evaluated against male SD rat kinetic data and female F-344 / SD rat developmental toxicity studies)",
    dose_range = "10 mg/kg bw single IV, intratracheal, and oral BaP (kinetic evaluation and sensitivity analysis); 10 mg/kg/day repeated dosing to steady state (~15 days); reverse dosimetry across 0.01-100 mg/kg bw",
    notes = paste(
      "Deterministic in vitro-in silico rat PBK model (no population fitting,",
      "no IIV, no residual error). Pooled male Sprague-Dawley rat liver and",
      "lung microsomes and S9 fractions were incubated in triplicate to",
      "derive hepatic Michaelis-Menten constants (Tables 4 and 5);",
      "physiological parameters come from Brown et al. (1997) via Crowell",
      "et al. (2011) (Table 1), intestinal transit parameters from Zhang et",
      "al. (2018), and Caco-2 permeability from Goth-Goldstein et al. (1999)",
      "and Sun et al. (2002). Evaluated against in vivo male SD rat kinetic",
      "studies of Marie et al. (2010; 260-290 g) and Moreau and Bouchard",
      "(2015; 200-250 g) (Table 2, Table 6, Figures 5 and 6).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Physiological parameters -- Table 1 and Supplementary Material 1
    # (Crowell et al. 2011, based on Brown et al. 1997)
    # =====================================================================
    bw <- fixed(0.245)
    label("Rat body weight, median across kinetic studies (kg)") # Table 1 and Supp 1, BW = 0.245 kg
    fvol_fat <- fixed(0.065)
    label("Fat tissue volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VFc
    fvol_liver <- fixed(0.037)
    label("Liver tissue volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VLc
    fvol_lung <- fixed(0.005)
    label("Lung tissue volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VLuc
    fvol_arterial_blood <- fixed(0.0257)
    label("Arterial blood volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VABc
    fvol_venous_blood <- fixed(0.0514)
    label("Venous blood volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VVBc
    fvol_rapidly_perfused <- fixed(0.2159)
    label("Rapidly perfused tissue volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VRc
    fvol_slowly_perfused <- fixed(0.6)
    label("Slowly perfused tissue volume as fraction of body weight (unitless)") # Table 1 and Supp 1, VSc

    fq_fat <- fixed(0.07)
    label("Fraction of cardiac output to fat tissue (unitless)") # Table 1 and Supp 1, QFc
    fq_liver <- fixed(0.183)
    label("Fraction of cardiac output to liver tissue (unitless)") # Table 1 and Supp 1, QLc
    fq_lung <- fixed(1)
    label("Fraction of cardiac output to lung tissue (unitless)") # Table 1 and Supp 1, QLuc
    fq_rapidly_perfused <- fixed(0.4)
    label("Fraction of cardiac output to rapidly perfused tissue (unitless)") # Table 1 and Supp 1, QRc
    fq_slowly_perfused <- fixed(0.347)
    label("Fraction of cardiac output to slowly perfused tissue (unitless)") # Table 1 and Supp 1, QSc

    # =====================================================================
    # GI-tract absorption, transit, and excretion -- Supplementary Material 1
    # (Zhang et al. 2018; Goth-Goldstein et al. 1999; Sun et al. 2002;
    # Crowell et al. 2011)
    # =====================================================================
    PappCaco2 <- fixed(-5.42)
    label("Log10 Caco-2 apparent permeability of BaP in cm/s (unitless)") # Supp 1, PappCaco2 = -5.42 (3.8e-6 cm/s)
    v_intestine_segment <- fixed(0.0012)
    label("Volume of each of 7 intestinal sub-compartments (L)") # Supp 1, Vin = 0.0012 L (Zhang et al. 2018)
    sa_intestine_segment <- fixed(0.134)
    label("Surface area of each of 7 intestinal sub-compartments (dm^2)") # Supp 1, SAin = 0.134 dm^2 (Zhang et al. 2018)
    ktr_intestine <- fixed(4.17)
    label("Intestinal sub-compartment transit rate constant (1/h)") # Supp 1, kin = 4.17 /h (Zhang et al. 2018)
    lkst <- fixed(log(1))
    label("Gastric emptying rate constant from stomach to GI tract; assumed maximum (1/h)") # Supp 1, ka = 1 /h
    lkfeces <- fixed(log(0.27))
    label("Faecal excretion rate constant from colon (1/h)") # Supp 1, kfe = 0.27 /h (Crowell et al. 2011)
    lkbile <- fixed(log(1))
    label("Biliary excretion rate constant for BaP from liver to faeces; assumed maximum (1/h)") # Supp 1, Kb = 1 /h
    lkbile_3oh <- fixed(log(1))
    label("Biliary excretion rate constant for 3-OHBaP from liver to faeces; assumed maximum (1/h)") # Supp 1, Kc = 1 /h
    k_trachea_lung <- fixed(1)
    label("Intratracheal absorption rate constant from trachea to lung; assumed maximum (1/h)") # Supp 1, kt = 1 /h

    # =====================================================================
    # Physicochemical parameters: partition coefficients and protein binding
    # Table 1 and Supplementary Material 1 (Crowell et al. 2011)
    # =====================================================================
    PFBaP <- fixed(496.38)
    label("BaP fat/blood partition coefficient (unitless)") # Table 1 and Supp 1, PFBaP
    PLBaP <- fixed(13.31)
    label("BaP liver/blood partition coefficient (unitless)") # Table 1 and Supp 1, PLBaP
    PLuBaP <- fixed(13.31)
    label("BaP lung/blood partition coefficient (unitless)") # Table 1 and Supp 1, PLuBaP
    PRBaP <- fixed(13.31)
    label("BaP rapidly perfused tissue/blood partition coefficient (unitless)") # Table 1 and Supp 1, PRBaP
    PSBaP <- fixed(6.99)
    label("BaP slowly perfused tissue/blood partition coefficient (unitless)") # Table 1 and Supp 1, PSBaP

    PF3OHBaP <- fixed(401)
    label("3-OHBaP fat/blood partition coefficient (unitless)") # Table 1 and Supp 1, PF3OHBaP
    PL3OHBaP <- fixed(12.24)
    label("3-OHBaP liver/blood partition coefficient (unitless)") # Table 1 and Supp 1, PL3OHBaP
    PLu3OHBaP <- fixed(12.24)
    label("3-OHBaP lung/blood partition coefficient (unitless)") # Table 1 and Supp 1, PLu3ohBaP
    PR3OHBaP <- fixed(12.24)
    label("3-OHBaP rapidly perfused tissue/blood partition coefficient (unitless)") # Table 1 and Supp 1, PR3OHBaP
    PS3OHBaP <- fixed(6.43)
    label("3-OHBaP slowly perfused tissue/blood partition coefficient (unitless)") # Table 1 and Supp 1, PS3OHBaP

    fu_blood_3OHBAP <- fixed(0.007)
    label("3-OHBaP fraction unbound in rat blood (fraction)") # Table 1 and Supp 1, fub3OHBAP (Lobell & Sivarajah 2003)

    # =====================================================================
    # Hepatic metabolic kinetic parameters -- Table 5 and Supp 1
    # (in vitro male SD rat liver microsomes and S9; Houston & Galetin 2008)
    # =====================================================================
    mppgl <- fixed(45)
    label("Rat liver microsomal protein scaling factor; microsomal protein per liver (mg/g)") # Methods and Supp 1, MPL = 45 mg/g
    VMax1c <- fixed(0.16)
    label("Unscaled hepatic Vmax for BaP oxidation to 3-OHBaP; per mg microsomal protein (nmol/min/mg)") # Table 5 and Supp 1, VMax1c
    km_bap_3_hydroxylation <- fixed(34)
    label("Hepatic Km for BaP oxidation to 3-OHBaP (umol/L)") # Table 5 and Supp 1, Km1 = 34 uM
    VMax2c <- fixed(0.13)
    label("Unscaled hepatic Vmax for BaP oxidation to other metabolites; per mg microsomal protein (nmol/min/mg)") # Table 5 and Supp 1, VMax2c
    km_bap_oxidation_other <- fixed(17)
    label("Hepatic Km for BaP oxidation to other metabolites (umol/L)") # Table 5 and Supp 1, Km2 = 17 uM

    s9pgl <- fixed(125)
    label("Rat liver S9 protein scaling factor; S9 protein per liver (mg/g)") # Methods and Supp 1, MSL = 125 mg/g
    VMax3c <- fixed(0.48)
    label("Unscaled hepatic Vmax for 3-OHBaP sulfation; per mg S9 protein (nmol/min/mg)") # Table 5 and Supp 1, VMax3c
    km_3ohbap_sulfation <- fixed(17)
    label("Hepatic Km for 3-OHBaP sulfation (umol/L)") # Table 5 and Supp 1, Km3 = 17 uM
    Vmax4c <- fixed(5.7)
    label("Unscaled hepatic Vmax for 3-OHBaP glucuronidation; per mg S9 protein (nmol/min/mg)") # Table 5 and Supp 1, Vmax4c
    km_3ohbap_glucuronidation <- fixed(10)
    label("Hepatic Km for 3-OHBaP glucuronidation (umol/L)") # Table 5 and Supp 1, Km4 = 10 uM
  })

  model({
    # =====================================================================
    # 1. Physiological volumes (L) and blood flows (L/h) -- Supp 1
    # =====================================================================
    VF <- fvol_fat * bw
    VL <- fvol_liver * bw
    VLU <- fvol_lung * bw
    VAB <- fvol_arterial_blood * bw
    VVB <- fvol_venous_blood * bw
    VR <- fvol_rapidly_perfused * bw
    VS <- fvol_slowly_perfused * bw

    QC <- 15 * bw^0.74
    QF <- fq_fat * QC
    QL <- fq_liver * QC
    QLU <- fq_lung * QC
    QR <- fq_rapidly_perfused * QC
    QS <- fq_slowly_perfused * QC

    # =====================================================================
    # 2. Absorption, excretion, and scaled hepatic Vmax parameters -- Supp 1
    # =====================================================================
    # Sun et al. (2002) scaling from Caco-2 Papp (cm/s) to in vivo Papp (dm/h)
    Papp <- 10^(0.6836 * PappCaco2 - 0.5579) * 3600 / 10
    kabin <- Papp * sa_intestine_segment

    kst <- exp(lkst)
    kfeces <- exp(lkfeces)
    kbile <- exp(lkbile)
    kbile_3oh <- exp(lkbile_3oh)

    # Whole-liver Vmax (umol/h): nmol/min/mg * (1/1000 umol/nmol) * (60 min/h)
    # * (mg protein/g liver) * (VL kg liver * 1000 g/kg)
    VMax1 <- VMax1c / 1000 * 60 * mppgl * VL * 1000
    VMax2 <- VMax2c / 1000 * 60 * mppgl * VL * 1000
    VMax3 <- VMax3c / 1000 * 60 * s9pgl * VL * 1000
    Vmax4 <- Vmax4c / 1000 * 60 * s9pgl * VL * 1000

    fbound_blood_3OHBaP <- 1 - fu_blood_3OHBAP

    # =====================================================================
    # 3. Tissue and blood concentrations (umol/L = uM) -- Supp 1
    # =====================================================================
    Cin1 <- int1 / v_intestine_segment
    Cin2 <- int2 / v_intestine_segment
    Cin3 <- int3 / v_intestine_segment
    Cin4 <- int4 / v_intestine_segment
    Cin5 <- int5 / v_intestine_segment
    Cin6 <- int6 / v_intestine_segment
    Cin7 <- int7 / v_intestine_segment

    CLBAP <- liver / VL
    CVLBAP <- CLBAP / PLBaP
    CFBAP <- adipose / VF
    CVFBAP <- CFBAP / PFBaP
    CRBAP <- rapidly_perfused / VR
    CVRBAP <- CRBAP / PRBaP
    CSBAP <- slowly_perfused / VS
    CVSBAP <- CSBAP / PSBaP
    CLUNGBAP <- lung / VLU
    CVLUBAP <- CLUNGBAP / PLuBaP
    Cvb_bap <- venous / VVB
    Cab_bap <- arterial / VAB

    CL3OHBAP <- liver_3oh / VL
    CVL3OHBAP <- CL3OHBAP / PL3OHBaP
    CF3OHBAP <- adipose_3oh / VF
    CVF3OHBAP <- CF3OHBAP / PF3OHBaP
    CR3OHBAP <- rapidly_perfused_3oh / VR
    CVR3OHBAP <- CR3OHBAP / PR3OHBaP
    CS3OHBAP <- slowly_perfused_3oh / VS
    CVS3OHBAP <- CS3OHBAP / PS3OHBaP
    CLUNG3OHBAP <- lung_3oh / VLU
    CVLU3OHBAP <- CLUNG3OHBAP / PLu3OHBaP
    Cvb_3oh <- venous_3oh / VVB
    Cvb_3oh_bound <- venous_3oh_bound / VVB
    Cab_3oh <- arterial_3oh / VAB
    Cab_3oh_bound <- arterial_3oh_bound / VAB

    # =====================================================================
    # 4. Hepatic Michaelis-Menten metabolic rates (umol/h) -- Supp 1
    # =====================================================================
    r_bap_3oh <- VMax1 * CVLBAP / (km_bap_3_hydroxylation + CVLBAP)
    r_bap_other <- VMax2 * CVLBAP / (km_bap_oxidation_other + CVLBAP)
    r_3oh_sulf <- VMax3 * CVL3OHBAP / (km_3ohbap_sulfation + CVL3OHBAP)
    r_3oh_gluc <- Vmax4 * CVL3OHBAP / (km_3ohbap_glucuronidation + CVL3OHBAP)

    # =====================================================================
    # 5. Parent BaP ODE system (umol/h) -- Supp 1
    # =====================================================================
    d/dt(trachea) <- -k_trachea_lung * trachea
    d/dt(stomach) <- -kst * stomach
    d/dt(int1) <- kst * stomach - ktr_intestine * int1 - kabin * Cin1
    d/dt(int2) <- ktr_intestine * int1 - ktr_intestine * int2 - kabin * Cin2
    d/dt(int3) <- ktr_intestine * int2 - ktr_intestine * int3 - kabin * Cin3
    d/dt(int4) <- ktr_intestine * int3 - ktr_intestine * int4 - kabin * Cin4
    d/dt(int5) <- ktr_intestine * int4 - ktr_intestine * int5 - kabin * Cin5
    d/dt(int6) <- ktr_intestine * int5 - ktr_intestine * int6 - kabin * Cin6
    d/dt(int7) <- ktr_intestine * int6 - ktr_intestine * int7 - kabin * Cin7
    d/dt(colon) <- ktr_intestine * int7 - kfeces * colon
    d/dt(feces) <- kfeces * colon + kbile * liver

    d/dt(liver) <- kabin * (Cin1 + Cin2 + Cin3 + Cin4 + Cin5 + Cin6 + Cin7) +
      QL * (Cab_bap - CVLBAP) - r_bap_3oh - r_bap_other - kbile * liver
    d/dt(a_met_3oh) <- r_bap_3oh
    d/dt(a_met_other) <- r_bap_other
    d/dt(adipose) <- QF * (Cab_bap - CVFBAP)
    d/dt(rapidly_perfused) <- QR * (Cab_bap - CVRBAP)
    d/dt(slowly_perfused) <- QS * (Cab_bap - CVSBAP)
    d/dt(lung) <- k_trachea_lung * trachea + QLU * (Cvb_bap - CVLUBAP)
    d/dt(venous) <- (QF * CVFBAP + QL * CVLBAP + QS * CVSBAP + QR * CVRBAP) -
      QLU * Cvb_bap
    d/dt(arterial) <- QLU * (CVLUBAP - Cab_bap)

    # =====================================================================
    # 6. Active metabolite 3-OHBaP sub-model ODE system (umol/h) -- Supp 1
    # =====================================================================
    # Note: Supp 1 line for A3OHFe' carried a copy-pasted '+ kfe*Aco' term
    # from parent AFe'; omitted here to match Fig. 1 and preserve 3-OHBaP
    # mass balance (terminal sink with zero effect on blood/tissue levels).
    d/dt(feces_3oh) <- kbile_3oh * liver_3oh
    d/dt(liver_3oh) <- r_bap_3oh + QL * (Cab_3oh - CVL3OHBAP) -
      r_3oh_sulf - r_3oh_gluc - kbile_3oh * liver_3oh
    d/dt(a_sulf_3oh) <- r_3oh_sulf
    d/dt(a_gluc_3oh) <- r_3oh_gluc
    d/dt(adipose_3oh) <- QF * (Cab_3oh - CVF3OHBAP)
    d/dt(rapidly_perfused_3oh) <- QR * (Cab_3oh - CVR3OHBAP)
    d/dt(slowly_perfused_3oh) <- QS * (Cab_3oh - CVS3OHBAP)
    d/dt(lung_3oh) <- QLU * (Cvb_3oh - CVLU3OHBAP)
    d/dt(venous_3oh) <- ((QF * CVF3OHBAP + QL * CVL3OHBAP + QS * CVS3OHBAP +
      QR * CVR3OHBAP) - QLU * Cvb_3oh) * fu_blood_3OHBAP
    d/dt(venous_3oh_bound) <- ((QF * CVF3OHBAP + QL * CVL3OHBAP +
      QS * CVS3OHBAP + QR * CVR3OHBAP) - QLU * Cvb_3oh) * fbound_blood_3OHBaP
    d/dt(arterial_3oh) <- (QLU * (CVLU3OHBAP - Cab_3oh)) * fu_blood_3OHBAP
    d/dt(arterial_3oh_bound) <- (QLU * (CVLU3OHBAP - Cab_3oh)) * fbound_blood_3OHBaP

    # =====================================================================
    # 7. Observations (umol/L = uM) -- Supp 1 CBBaPtot and CB3OHBaPtot
    # =====================================================================
    # Follows Supp 1 lines CBBaPtot = CVBBAP + CABBAP and CB3OHBaPtot =
    # CVB3OHBAP + CVBP3OHBAP + CAB3OHBAP + CABP3OHBAP, which reproduce
    # Table 6 and Figures 5 and 6 (see vignette Assumptions and deviations).
    Cc <- Cvb_bap + Cab_bap
    Cc_3oh <- Cvb_3oh + Cvb_3oh_bound + Cab_3oh + Cab_3oh_bound
  })
}
