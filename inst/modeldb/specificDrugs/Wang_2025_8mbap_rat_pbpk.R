Wang_2025_8mbap_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, 7-compartment gastrointestinal",
    "absorption model plus liver, fat, lung, rapidly perfused, slowly",
    "perfused, venous blood and arterial blood compartments for parent",
    "8-methyl-benzo[a]pyrene (8-MBaP), coupled to a blood-protein-binding",
    "submodel for the active metabolite 3-hydroxy-8-methyl-benzo[a]pyrene",
    "(3-OH-8-MBaP); original implementation in Berkeley Madonna). Supports",
    "intravenous (via needle), intratracheal (via trachea) and oral (via",
    "stomach) dosing in rats (Wang et al. 2025, Arch Toxicol). Hepatic",
    "cytochrome P450 oxidation of 8-MBaP forms 3-OH-8-MBaP and other",
    "metabolites via saturable Michaelis-Menten kinetics scaled from rat",
    "liver microsomes; hepatic conjugation of 3-OH-8-MBaP proceeds by",
    "saturable glucuronidation and sulfation scaled from rat liver S9,",
    "with first-order biliary excretion of both analytes to faeces.",
    "Transcribed from the authors' published Berkeley Madonna code",
    "(Supplementary file 1). Deterministic: no inter-individual variability",
    "or residual-error magnitude is reported, so the model is intended for",
    "typical-value simulation and reverse dosimetry.",
    sep = " "
  )
  reference <- paste(
    "Wang D, Fang J, Shi M, Kamelia L, Rietjens IMCM, Boogaard PJ.",
    "Predicting the developmental toxicity of 8-methyl-benzo[a]pyrene (BaP)",
    "by physiologically based kinetic (PBK) modeling-facilitated reverse",
    "dosimetry and read-across from BaP. Arch Toxicol.",
    "2025;99(10):4035-4050. doi:10.1007/s00204-025-04115-y.",
    "PMID: 40610614. PMCID: PMC12454603.",
    "ODEs and parameters transcribed from Supplementary file 1 (Berkeley",
    "Madonna code), cross-checked against Tables 1-3 and Figures 2 and 5-7.",
    sep = " "
  )
  vignette <- "Wang_2025_8mbap_rat_pbpk"
  # Three exposure routes are supported: intravenous bolus via the needle
  # compartment (`needle`), intratracheal instillation (`trachea`), and oral
  # gavage (`stomach`), all in umol of 8-MBaP.
  dosing <- c("needle", "trachea", "stomach")
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "uM",
    weight = "kg"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Rat body weight (kg). Table 2 and Supplementary file 1 set the",
        "reference rat body weight to 0.245 kg (median across Marie et al.",
        "2010 and Moreau and Bouchard 2015); rats in the companion 50 mg/kg",
        "intravenous kinetic study weighed 0.286-0.305 kg (mean ~0.295 kg).",
        "All tissue volumes scale linearly with WT and cardiac output scales",
        "as 15 * WT^0.74 (L/h).",
        sep = " "
      ),
      source_name = "BW"
    )
  )

  # Whole-body PBK amount states (umol) for parent 8-MBaP (exposure routes,
  # 7-compartment small intestine, colon, faeces, 5 flow-limited tissues,
  # venous/arterial blood, and metabolic accumulators) and active metabolite
  # 3-OH-8-MBaP (5 tissues, unbound and protein-bound venous/arterial blood,
  # biliary-faecal excretion, and conjugation accumulators). Declared here so
  # checkModelConventions() does not flag these paper-specific PBK states.
  paper_specific_compartments <- c(
    "needle",
    "trachea",
    "int_lumen1",
    "int_lumen2",
    "int_lumen3",
    "int_lumen4",
    "int_lumen5",
    "int_lumen6",
    "int_lumen7",
    "colon",
    "feces",
    "fat",
    "rapidly_perfused",
    "slowly_perfused",
    "venous",
    "arterial",
    "met_3oh8mbap",
    "met_other",
    "liver_3oh8mbap",
    "fat_3oh8mbap",
    "rapidly_perfused_3oh8mbap",
    "slowly_perfused_3oh8mbap",
    "lung_3oh8mbap",
    "venous_3oh8mbap",
    "venous_3oh8mbap_bound",
    "arterial_3oh8mbap",
    "arterial_3oh8mbap_bound",
    "feces_3oh8mbap",
    "sulf_3oh8mbap",
    "gluc_3oh8mbap"
  )
  paper_specific_parameters <- c(
    "f_vol_arterial",
    "f_vol_venous",
    "fu_blood_3oh8mbap",
    "k_bile_3oh8mbap",
    "k_int_transit",
    "k_trachea",
    "mppgl",
    "msl",
    "sa_int_seg"
  )

  compartmentData <- list(
    needle = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    trachea = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    stomach = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen1 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen2 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen3 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen4 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen5 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen6 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    int_lumen7 = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    colon = list(
      analyte = "8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    feces = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "faeces", verified = TRUE),
    liver = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "tissue", verified = TRUE),
    fat = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "tissue", verified = TRUE),
    rapidly_perfused = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "tissue", verified = TRUE),
    slowly_perfused = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "tissue", verified = TRUE),
    lung = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "tissue", verified = TRUE),
    venous = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "8-methyl-benzo[a]pyrene", units = "umol", specimen = "whole blood", verified = TRUE),
    met_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    met_other = list(
      analyte = "other 8-methyl-benzo[a]pyrene oxidative metabolites",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    liver_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    fat_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    rapidly_perfused_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    slowly_perfused_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    venous_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    venous_3oh8mbap_bound = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial_3oh8mbap_bound = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "whole blood",
      verified = TRUE
    ),
    feces_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene",
      units = "umol",
      specimen = "faeces",
      verified = TRUE
    ),
    sulf_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene sulfate",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    gluc_3oh8mbap = list(
      analyte = "3-hydroxy-8-methyl-benzo[a]pyrene glucuronide",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, male; mixed-sex reference physiology)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "8-9 weeks (in vivo kinetic study)",
    weight_range = "0.286-0.305 kg (in vivo kinetic study); 0.245 kg reference PBK rat",
    weight_median = "0.245 kg (reference PBK physiology, Table 2)",
    sex_female_pct = 0,
    disease_state = "Healthy rats.",
    dose_range = paste(
      "Single 50 mg/kg bw IV (n = 3 8-MBaP, n = 3 BaP) in the new in vivo",
      "kinetic study; 10 mg/kg bw IV, intratracheal and oral simulated for",
      "read-across validation against Marie et al. (2010) and Moreau and",
      "Bouchard (2015) and for sensitivity analysis.",
      sep = " "
    ),
    regions = "Wageningen University (The Netherlands) and Beijing (China, animal study)",
    notes = paste(
      "Six male Sprague-Dawley rats (8-9 weeks, 286-305 g, Charles River",
      "Beijing; IACUC-BF202305006) received a single 50 mg/kg bw IV bolus",
      "(n = 3 BaP, n = 3 8-MBaP) with blood sampled from 1 min to 72 h.",
      "Model physiology is the 0.245 kg rat of Table 2 and Supplementary",
      "file 1 (median of Marie et al. 2010 and Moreau and Bouchard 2015);",
      "hepatic phase I kinetics are from rat liver microsomes (Wang et al.",
      "2022) and phase II glucuronidation/sulfation kinetics from pooled",
      "male Sprague-Dawley rat liver S9 (present study, Table 1).",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Physiological parameters: fractional tissue volumes and blood flows
    # Table 2 and Supplementary file 1 (Crowell et al. 2011; Brown et al.
    # 1997; DeJongh et al. 1997). Richly perfused volume fraction is
    # derived as 1 - (VFc + VLc + VLuc + VABc + VVBc + VSc) = 0.2159.
    # ------------------------------------------------------------------
    fvol_fat <- fixed(0.065)
    label("Fractional fat tissue volume VFc (fraction)") # Table 2 & Suppl. 1: VFc = 0.065
    fvol_liver <- fixed(0.037)
    label("Fractional liver tissue volume VLc (fraction)") # Table 2 & Suppl. 1: VLc = 0.037
    fvol_lung <- fixed(0.005)
    label("Fractional lung tissue volume VLuc (fraction)") # Table 2 & Suppl. 1: VLuc = 0.005
    f_vol_arterial <- fixed(0.0257)
    label("Fractional arterial blood volume VABc (fraction)") # Table 2 & Suppl. 1: VABc = 0.0257
    f_vol_venous <- fixed(0.0514)
    label("Fractional venous blood volume VVBc (fraction)") # Table 2 & Suppl. 1: VVBc = 0.0514
    fvol_slow <- fixed(0.6)
    label("Fractional slowly perfused tissue volume VSc (fraction)") # Table 2 & Suppl. 1: VSc = 0.6

    qc_coeff <- fixed(15)
    label("Cardiac output allometric coefficient (L/h)") # Table 2 & Suppl. 1: QC = 15 * BW^0.74 (L/h; Table 2 misprints mL/s)
    qc_exp <- fixed(0.74)
    label("Cardiac output allometric exponent (unitless)") # Table 2 & Suppl. 1: QC = 15 * BW^0.74
    fq_fat <- fixed(0.07)
    label("Fractional blood flow to fat QFc (fraction)") # Table 2 & Suppl. 1: QFc = 0.07
    fq_liver <- fixed(0.183)
    label("Fractional blood flow to liver QLc (fraction)") # Table 2 & Suppl. 1: QLc = 0.183
    fq_lung <- fixed(1)
    label("Fractional blood flow to lung QLuc (fraction)") # Table 2 & Suppl. 1: QLuc = 1
    fq_rapidly_perfused <- fixed(0.4)
    label("Fractional blood flow to rapidly perfused tissue QRc (fraction)") # Table 2 & Suppl. 1: QRc = 0.4
    fq_slowly_perfused <- fixed(0.347)
    label("Fractional blood flow to slowly perfused tissue QSc (fraction)") # Table 2 & Suppl. 1: QSc = 0.347

    # ------------------------------------------------------------------
    # Gastrointestinal tract & exposure-route absorption constants
    # Supplementary file 1 & Methods ('PBK model for 8-MBaP in rats').
    # ------------------------------------------------------------------
    papp_caco2_log10 <- fixed(-5.42)
    label("Log10 Caco-2 apparent permeability PappCaco2 (log10 cm/s)") # Suppl. 1: PappCaco2 = -5.42 (3.8e-6 cm/s)
    v_int_seg <- fixed(0.0012)
    label("Volume of each intestinal lumen sub-compartment Vin (L)") # Suppl. 1: Vin = 0.0012 L (Zhang et al. 2018)
    sa_int_seg <- fixed(0.134)
    label("Surface area of each intestinal sub-compartment SAin (dm^2)") # Suppl. 1 & Methods: SAin = 0.134 dm^2
    k_int_transit <- fixed(4.17)
    label("Inter-compartmental intestinal transit rate constant kin (1/h)") # Suppl. 1: kin = 4.17 /h
    lkfeces <- fixed(log(0.27))
    label("Colonic faecal excretion rate constant kfe (1/h)") # Suppl. 1: kfe = 0.27 /h (Crowell et al. 2011)

    k_iv_needle <- fixed(1000000)
    label("Needle-to-venous-blood IV transfer rate constant kd (1/h)") # Suppl. 1 & Methods: kd = 1000000 /h
    k_trachea <- fixed(1)
    label("Trachea-to-lung absorption rate constant kt; assumed (1/h)") # Suppl. 1 & Methods: kt = 1 /h
    lkst <- fixed(log(1))
    label("Stomach-to-intestine transfer rate constant ka; assumed (1/h)") # Suppl. 1 & Methods: ka = 1 /h
    lkbile <- fixed(log(1))
    label("Biliary excretion rate constant of 8-MBaP Kb; assumed (1/h)") # Suppl. 1 & Methods: Kb = 1 /h
    k_bile_3oh8mbap <- fixed(1)
    label("Biliary excretion rate constant of 3-OH-8-MBaP Kc; assumed (1/h)") # Suppl. 1 & Methods: Kc = 1 /h

    # ------------------------------------------------------------------
    # Tissue:blood partition coefficients (Berezhkovskiy 2004; Table 2 &
    # Supplementary file 1).
    # ------------------------------------------------------------------
    lpc_fat <- fixed(log(434.55))
    label("Fat-to-blood partition coefficient of 8-MBaP PF8MBaP (unitless)") # Table 2 & Suppl. 1: PF8MBaP = 434.55
    lpc_liver <- fixed(log(12.85))
    label("Liver-to-blood partition coefficient of 8-MBaP PL8MBaP (unitless)") # Table 2 & Suppl. 1: PL8MBaP = 12.85
    lpc_lung <- fixed(log(14.65))
    label("Lung-to-blood partition coefficient of 8-MBaP PLu8MBaP (unitless)") # Table 2 & Suppl. 1: PLu8MBaP = 14.65
    lpc_rapidly_perfused <- fixed(log(12.85))
    label("Rapidly perfused tissue-to-blood partition coefficient of 8-MBaP PR8MBaP (unitless)") # Table 2 & Suppl. 1: PR8MBaP = 12.85
    lpc_slowly_perfused <- fixed(log(7.13))
    label("Slowly perfused tissue-to-blood partition coefficient of 8-MBaP PS8MBaP (unitless)") # Table 2 & Suppl. 1: PS8MBaP = 7.13

    lpc_fat_3oh8mbap <- fixed(log(392.83))
    label("Fat-to-blood partition coefficient of 3-OH-8-MBaP PF3OH8MBaP (unitless)") # Table 2 & Suppl. 1: PF3OH8MBaP = 392.83
    lpc_liver_3oh8mbap <- fixed(log(12.55))
    label("Liver-to-blood partition coefficient of 3-OH-8-MBaP PL3OH8MBaP (unitless)") # Table 2 & Suppl. 1: PL3OH8MBaP = 12.55
    lpc_lung_3oh8mbap <- fixed(log(14.31))
    label("Lung-to-blood partition coefficient of 3-OH-8-MBaP PLu3OH8MBaP (unitless)") # Table 2 & Suppl. 1: PLu3OH8MBaP = 14.31
    lpc_rapidly_perfused_3oh8mbap <- fixed(log(12.55))
    label("Rapidly perfused tissue-to-blood partition coefficient of 3-OH-8-MBaP PR3OH8MBaP (unitless)") # Table 2 & Suppl. 1: PR3OH8MBaP = 12.55
    lpc_slowly_perfused_3oh8mbap <- fixed(log(6.98))
    label("Slowly perfused tissue-to-blood partition coefficient of 3-OH-8-MBaP PS3OH8MBaP (unitless)") # Table 2 & Suppl. 1: PS3OH8MBaP = 6.98

    # ------------------------------------------------------------------
    # Hepatic metabolism kinetics (Table 1 & Supplementary file 1).
    # Note: Km1-Km4 follow the published Berkeley Madonna code (rounded
    # integers 12, 8, 26, 16 uM vs Table 1 in vitro fits 11.55, 8.07,
    # 26.07, 15.58 uM; see vignette Assumptions and deviations).
    # ------------------------------------------------------------------
    mppgl <- fixed(45)
    label("Rat liver microsomal protein scaling factor MPL (mg/g)") # Methods & Suppl. 1: MPL = 45 mg/g liver (Houston & Galetin 2008)
    msl <- fixed(125)
    label("Rat liver S9 protein scaling factor MSL (mg/g)") # Methods & Suppl. 1: MSL = 125 mg/g liver (Houston & Galetin 2008)

    vmax_hydroxylation <- fixed(0.07)
    label("In vitro Vmax of 8-MBaP to 3-OH-8-MBaP; per mg microsomal protein (nmol/min/mg)") # Table 1 & Suppl. 1: VMax1c = 0.07
    km_hydroxylation <- fixed(12)
    label("Michaelis constant Km1 for 8-MBaP to 3-OH-8-MBaP (uM)") # Suppl. 1: Km1 = 12 uM (Table 1 reports 11.55 uM)

    vmax_other_metabolites <- fixed(0.43)
    label("In vitro Vmax of 8-MBaP to other metabolites; per mg microsomal protein (nmol/min/mg)") # Table 1 & Suppl. 1: VMax2c = 0.43
    km_other_metabolites <- fixed(8)
    label("Michaelis constant Km2 for 8-MBaP to other metabolites (uM)") # Suppl. 1: Km2 = 8 uM (Table 1 reports 8.07 uM)

    vmax_sulfation <- fixed(0.15)
    label("In vitro Vmax of 3-OH-8-MBaP sulfation; per mg S9 protein (nmol/min/mg)") # Table 1 & Suppl. 1: VMax3c = 0.15
    km_sulfation <- fixed(26)
    label("Michaelis constant Km3 for 3-OH-8-MBaP sulfation (uM)") # Suppl. 1: Km3 = 26 uM (Table 1 reports 26.07 uM)

    vmax_glucuronidation <- fixed(6.92)
    label("In vitro Vmax of 3-OH-8-MBaP glucuronidation; per mg S9 protein (nmol/min/mg)") # Table 1 & Suppl. 1: Vmax4c = 6.92
    km_glucuronidation <- fixed(16)
    label("Michaelis constant Km4 for 3-OH-8-MBaP glucuronidation (uM)") # Suppl. 1: Km4 = 16 uM (Table 1 reports 15.58 uM)

    # ------------------------------------------------------------------
    # Blood protein binding for 3-OH-8-MBaP (Table 2 & Supplementary file 1).
    # ------------------------------------------------------------------
    fu_blood_3oh8mbap <- fixed(0.004)
    label("Fraction unbound of 3-OH-8-MBaP in rat blood fub3OH8MBaP (fraction)") # Table 2 & Suppl. 1: fub = 0.004

    # ------------------------------------------------------------------
    # Residual error: deterministic PBK model; no residual-error magnitude
    # is reported in Wang et al. (2025), so propSd is held at zero.
    # ------------------------------------------------------------------
    propSd <- fixed(0)
    label("Proportional residual error; zero - not reported in source (fraction)") # Deterministic PBK model
  })

  model({
    # ==================================================================
    # 1. Back-transforms and derived physiological volumes & blood flows
    # ==================================================================
    kst <- exp(lkst)
    kfeces <- exp(lkfeces)
    kbile <- exp(lkbile)

    pc_fat <- exp(lpc_fat)
    pc_liver <- exp(lpc_liver)
    pc_lung <- exp(lpc_lung)
    pc_rapidly_perfused <- exp(lpc_rapidly_perfused)
    pc_slowly_perfused <- exp(lpc_slowly_perfused)

    pc_fat_3oh <- exp(lpc_fat_3oh8mbap)
    pc_liver_3oh <- exp(lpc_liver_3oh8mbap)
    pc_lung_3oh <- exp(lpc_lung_3oh8mbap)
    pc_rapid_3oh <- exp(lpc_rapidly_perfused_3oh8mbap)
    pc_slow_3oh <- exp(lpc_slowly_perfused_3oh8mbap)

    # Tissue volumes (L, assuming 1 kg/L density; Suppl. 1 lines 20-48)
    f_vol_rapid <- 1 - (fvol_fat + fvol_liver + fvol_lung +
      f_vol_arterial + f_vol_venous + fvol_slow)
    v_fat <- fvol_fat * WT
    v_liver <- fvol_liver * WT
    v_lung <- fvol_lung * WT
    v_arterial <- f_vol_arterial * WT
    v_venous <- f_vol_venous * WT
    v_rapid <- f_vol_rapid * WT
    v_slow <- fvol_slow * WT

    # Blood flows (L/h; Suppl. 1 lines 54-74)
    qc <- qc_coeff * WT^qc_exp
    q_fat <- fq_fat * qc
    q_liver <- fq_liver * qc
    q_lung <- fq_lung * qc
    q_rapid <- fq_rapidly_perfused * qc
    q_slow <- fq_slowly_perfused * qc

    # Apparent in vivo intestinal permeability (dm/h; Sun et al. 2002)
    # and per-segment absorption clearance (L/h; Suppl. 1 lines 82-152)
    papp_invivo <- 10^(0.6836 * papp_caco2_log10 - 0.5579) * 3600 / 10
    k_abs_int <- papp_invivo * sa_int_seg

    # Scaled whole-liver Vmax (umol/h/liver; Suppl. 1 lines 206-252)
    # (nmol/min/mg) / 1000 [umol/nmol] * 60 [min/h] * (mg/g) * (L * 1000 g/L)
    vmax1 <- vmax_hydroxylation / 1000 * 60 * mppgl * v_liver * 1000
    vmax2 <- vmax_other_metabolites / 1000 * 60 * mppgl * v_liver * 1000
    vmax3 <- vmax_sulfation / 1000 * 60 * msl * v_liver * 1000
    vmax4 <- vmax_glucuronidation / 1000 * 60 * msl * v_liver * 1000

    fbound_blood_3oh8mbap <- 1 - fu_blood_3oh8mbap

    # ==================================================================
    # 2. Concentrations (uM = umol/L)
    # ==================================================================
    c_int1 <- int_lumen1 / v_int_seg
    c_int2 <- int_lumen2 / v_int_seg
    c_int3 <- int_lumen3 / v_int_seg
    c_int4 <- int_lumen4 / v_int_seg
    c_int5 <- int_lumen5 / v_int_seg
    c_int6 <- int_lumen6 / v_int_seg
    c_int7 <- int_lumen7 / v_int_seg

    # Parent 8-MBaP tissue & blood concentrations (uM)
    c_liver <- liver / v_liver
    cv_liver <- c_liver / pc_liver
    c_fat <- fat / v_fat
    cv_fat <- c_fat / pc_fat
    c_rapid <- rapidly_perfused / v_rapid
    cv_rapid <- c_rapid / pc_rapidly_perfused
    c_slow <- slowly_perfused / v_slow
    cv_slow <- c_slow / pc_slowly_perfused
    c_lung <- lung / v_lung
    cv_lung <- c_lung / pc_lung
    Cven_8mbap <- venous / v_venous
    Cart_8mbap <- arterial / v_arterial

    # Active metabolite 3-OH-8-MBaP tissue & blood concentrations (uM)
    c_liver_3oh <- liver_3oh8mbap / v_liver
    cv_liver_3oh <- c_liver_3oh / pc_liver_3oh
    c_fat_3oh <- fat_3oh8mbap / v_fat
    cv_fat_3oh <- c_fat_3oh / pc_fat_3oh
    c_rapid_3oh <- rapidly_perfused_3oh8mbap / v_rapid
    cv_rapid_3oh <- c_rapid_3oh / pc_rapid_3oh
    c_slow_3oh <- slowly_perfused_3oh8mbap / v_slow
    cv_slow_3oh <- c_slow_3oh / pc_slow_3oh
    c_lung_3oh <- lung_3oh8mbap / v_lung
    cv_lung_3oh <- c_lung_3oh / pc_lung_3oh
    Cven_3oh8mbap_unbound <- venous_3oh8mbap / v_venous
    Cven_3oh8mbap_bound <- venous_3oh8mbap_bound / v_venous
    Cart_3oh8mbap_unbound <- arterial_3oh8mbap / v_arterial
    Cart_3oh8mbap_bound <- arterial_3oh8mbap_bound / v_arterial

    # ==================================================================
    # 3. Saturable hepatic metabolic fluxes (umol/h)
    # ==================================================================
    rate_met_3oh <- vmax1 * (liver / v_liver / pc_liver) /
      (km_hydroxylation + liver / v_liver / pc_liver)
    rate_met_other <- vmax2 * (liver / v_liver / pc_liver) /
      (km_other_metabolites + liver / v_liver / pc_liver)
    rate_sulf_3oh <- vmax3 * (liver_3oh8mbap / v_liver / pc_liver_3oh) /
      (km_sulfation + liver_3oh8mbap / v_liver / pc_liver_3oh)
    rate_gluc_3oh <- vmax4 * (liver_3oh8mbap / v_liver / pc_liver_3oh) /
      (km_glucuronidation + liver_3oh8mbap / v_liver / pc_liver_3oh)

    # ==================================================================
    # 4. Differential equations: parent 8-MBaP (umol/h)
    # ==================================================================
    # Exposure depots (IV via needle, intratracheal via trachea, oral via stomach)
    d/dt(needle) <- -k_iv_needle * needle
    d/dt(trachea) <- -k_trachea * trachea
    d/dt(stomach) <- -kst * stomach

    # 7-compartment GI tract + colon + faeces (Suppl. 1 lines 354-428)
    d/dt(int_lumen1) <- kst * stomach - k_int_transit * int_lumen1 - k_abs_int * c_int1
    d/dt(int_lumen2) <- k_int_transit * int_lumen1 - k_int_transit * int_lumen2 - k_abs_int * c_int2
    d/dt(int_lumen3) <- k_int_transit * int_lumen2 - k_int_transit * int_lumen3 - k_abs_int * c_int3
    d/dt(int_lumen4) <- k_int_transit * int_lumen3 - k_int_transit * int_lumen4 - k_abs_int * c_int4
    d/dt(int_lumen5) <- k_int_transit * int_lumen4 - k_int_transit * int_lumen5 - k_abs_int * c_int5
    d/dt(int_lumen6) <- k_int_transit * int_lumen5 - k_int_transit * int_lumen6 - k_abs_int * c_int6
    d/dt(int_lumen7) <- k_int_transit * int_lumen6 - k_int_transit * int_lumen7 - k_abs_int * c_int7
    d/dt(colon) <- k_int_transit * int_lumen7 - kfeces * colon
    d/dt(feces) <- kfeces * colon + kbile * liver

    # Flow-limited tissues and blood pools for 8-MBaP (Suppl. 1 lines 438-540)
    d/dt(liver) <- k_abs_int * (c_int1 + c_int2 + c_int3 + c_int4 +
      c_int5 + c_int6 + c_int7) + q_liver * (Cart_8mbap - cv_liver) -
      rate_met_3oh - rate_met_other - kbile * liver
    d/dt(fat) <- q_fat * (Cart_8mbap - cv_fat)
    d/dt(rapidly_perfused) <- q_rapid * (Cart_8mbap - cv_rapid)
    d/dt(slowly_perfused) <- q_slow * (Cart_8mbap - cv_slow)
    d/dt(lung) <- k_trachea * trachea + q_lung * (Cven_8mbap - cv_lung)
    d/dt(venous) <- k_iv_needle * needle +
      (q_fat * cv_fat + q_liver * cv_liver + q_slow * cv_slow +
        q_rapid * cv_rapid) - q_lung * Cven_8mbap
    d/dt(arterial) <- q_lung * (cv_lung - Cart_8mbap)

    # Cumulative parent metabolism accumulators (AMMO, AMMT1; mass balance)
    d/dt(met_3oh8mbap) <- rate_met_3oh
    d/dt(met_other) <- rate_met_other

    # ==================================================================
    # 5. Differential equations: metabolite 3-OH-8-MBaP (umol/h)
    # ==================================================================
    d/dt(liver_3oh8mbap) <- rate_met_3oh +
      q_liver * (Cart_3oh8mbap_unbound - cv_liver_3oh) -
      rate_sulf_3oh - rate_gluc_3oh - k_bile_3oh8mbap * liver_3oh8mbap
    d/dt(fat_3oh8mbap) <- q_fat * (Cart_3oh8mbap_unbound - cv_fat_3oh)
    d/dt(rapidly_perfused_3oh8mbap) <- q_rapid * (Cart_3oh8mbap_unbound - cv_rapid_3oh)
    d/dt(slowly_perfused_3oh8mbap) <- q_slow * (Cart_3oh8mbap_unbound - cv_slow_3oh)
    d/dt(lung_3oh8mbap) <- q_lung * (Cven_3oh8mbap_unbound - cv_lung_3oh)

    # Venous & arterial blood split into unbound (fub) and protein-bound (1-fub)
    # pools per Suppl. 1 lines 652-708.
    net_ven_3oh <- (q_fat * cv_fat_3oh + q_liver * cv_liver_3oh +
      q_slow * cv_slow_3oh + q_rapid * cv_rapid_3oh) -
      q_lung * Cven_3oh8mbap_unbound
    net_art_3oh <- q_lung * (cv_lung_3oh - Cart_3oh8mbap_unbound)

    d/dt(venous_3oh8mbap) <- net_ven_3oh * fu_blood_3oh8mbap
    d/dt(venous_3oh8mbap_bound) <- net_ven_3oh * fbound_blood_3oh8mbap
    d/dt(arterial_3oh8mbap) <- net_art_3oh * fu_blood_3oh8mbap
    d/dt(arterial_3oh8mbap_bound) <- net_art_3oh * fbound_blood_3oh8mbap

    # Biliary excretion to faeces (Suppl. 1 line 558 omits parent colon term
    # kfe*Aco to match Figure 2 and the 3-OH-8-MBaP mass-balance equation)
    # and cumulative phase II conjugation accumulators (AMMT2, AMMT3).
    d/dt(feces_3oh8mbap) <- k_bile_3oh8mbap * liver_3oh8mbap
    d/dt(sulf_3oh8mbap) <- rate_sulf_3oh
    d/dt(gluc_3oh8mbap) <- rate_gluc_3oh

    # ==================================================================
    # 6. Observations (uM)
    #    Following Supplementary file 1 lines 546 and 710, total blood
    #    concentration is defined as the sum of venous and arterial
    #    blood concentrations (CB8MBaPtot and CB3OH8MBaPtot), which is
    #    the quantity reported in Table 3 and Figures 5-6 of Wang et al.
    #    (2025). Individual venous and arterial outputs are also exposed.
    # ==================================================================
    Cc <- Cven_8mbap + Cart_8mbap
    C3oh8mbap <- Cven_3oh8mbap_unbound + Cven_3oh8mbap_bound +
      Cart_3oh8mbap_unbound + Cart_3oh8mbap_bound
    C3oh8mbap_unbound <- Cven_3oh8mbap_unbound + Cart_3oh8mbap_unbound
    Cc ~ prop(propSd)
  })
}
