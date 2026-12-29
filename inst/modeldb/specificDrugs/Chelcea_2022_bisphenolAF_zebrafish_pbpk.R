Chelcea_2022_bisphenolAF_zebrafish_pbpk <- function() {
  description <- paste(
    "Preclinical (zebrafish, Danio rerio). PBPK (whole-body PBTK, flow-limited",
    "with diffusion-limited ovarian egg subcompartment, R/deSolve) for",
    "bisphenol AF (BPAF) and its coupled glucuronide metabolite (BPAF-GA) in",
    "adult female and male zebrafish. Uses the 13-compartment zebrafish PBTK",
    "structure of Chelcea et al. (2022) adapted from Grech et al. (2019), with",
    "rainbow trout liver S9 in vitro clearance (3040 mL/day/g liver), Arrhenius",
    "temperature scaling, Dynamic Energy Budget (DEB) growth, fitted",
    "liver-to-blood partitioning (Plivb = 70.0), shared brain-to-blood",
    "(Pbb = 0.42) and egg-to-gonad (Pegg = 1.58) partition coefficients, and",
    "coupled BPAF-GA biliary-fecal excretion (fitted Kebile = 61.6 /day,",
    "KBG = 1.49 /day). Remaining tissue:blood partition coefficients follow",
    "Bertelsen et al. (1998) and blood:water partitioning follows Fitzsimmons",
    "et al. (2001) adjusted for unbound fraction. Deterministic (no IIV, no",
    "residual error). Companion models:",
    "Chelcea_2022_bisphenolA_zebrafish_pbpk,",
    "Chelcea_2022_bisphenolZ_zebrafish_pbpk,",
    "Chelcea_2022_tetrabromobisphenolA_zebrafish_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Chelcea I, Orn S, Hamers T, Koekkoek J, Legradi J, Vogs C, Andersson PL.",
    "Physiologically Based Toxicokinetic Modeling of Bisphenols in Zebrafish",
    "(Danio rerio) Accounting for Variations in Metabolic Rates, Brain",
    "Distribution, and Liver Accumulation. Environ Sci Technol.",
    "2022;56(14):10216-10226. doi:10.1021/acs.est.2c01292. PMID: 35797464.",
    "PMCID: PMC9301920. Equations from main text Eqs 1-4 and Supporting",
    "Information (es2c01292_si_001.pdf) Section 5 and Section 12 verbatim R",
    "script (adapted from Grech et al. 2019, Sci Total Environ 651:516-531).",
    "Physiology from Tables S10-S12; BPAF and BPAF-GA parameters from Table 1",
    "and Tables S13-S15.",
    sep = " "
  )
  vignette <- "Chelcea_2022_bisphenols_zebrafish_pbpk"

  paper_specific_parameters <- c(
    "temp_water",
    "temp_arrhenius",
    "temp_ref_deb",
    "temp_ref_cardiac",
    "temp_ref_vo2",
    "vo2_ref",
    "o2_sat",
    "o2_extract_eff",
    "deb_conductance",
    "deb_invest_ratio",
    "deb_maint_rate",
    "deb_shape",
    "deb_food",
    "f_skin_venous",
    "f_slowly_perfused_venous",
    "egg_growth_rate",
    "fwater_liver_female",
    "fwater_liver_male",
    "fwater_brain_female",
    "fwater_brain_male",
    "fwater_gonads_female",
    "fwater_gonads_male",
    "fwater_fat",
    "fwater_skin",
    "fwater_gut",
    "fwater_kidney",
    "fwater_rapidly_perfused",
    "fwater_slowly_perfused",
    "flipid_liver_female",
    "flipid_liver_male",
    "flipid_brain_female",
    "flipid_brain_male",
    "flipid_gonads_female",
    "flipid_gonads_male",
    "flipid_fat",
    "flipid_skin",
    "flipid_gut",
    "flipid_kidney",
    "flipid_rapidly_perfused",
    "flipid_slowly_perfused",
    "log_kow",
    "log_kow_gluc",
    "k_bile_gut_gluc"
  )

  units <- list(
    time = "day",
    dosing = "ug",
    concentration = "ug/mL"
  )

  dosing <- c("a_water", "gut_lumen", "a_venous")

  paper_specific_compartments <- c(
    "a_water",
    "a_egg",
    "a_egg_cum",
    "v_egg",
    "length_deb"
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = male; 1 = female",
      notes = paste(
        "Switches sex-specific zebrafish physiology between Table S10 (male,",
        "SEXF = 0; Shi et al. 2016 male BW = 0.42 g) and Table S11 (female,",
        "SEXF = 1; Shi et al. 2016 female BW = 0.82 g), and activates the",
        "female ovarian egg-clutch subcompartment. In female simulations,",
        "reset a_egg to 0 and v_egg to 2.12e-4 mL every 1.5 days via evid = 5.",
        sep = " "
      ),
      source_name = "gender"
    )
  )

  compartmentData <- list(
    length_deb = list(
      analyte = "DEB structural body length",
      units = "mm",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_egg = list(
      analyte = "Ovarian egg-clutch volume",
      units = "mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    # --- Parent BPAF states (ug) ---
    a_water = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    gut_lumen = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    a_arterial = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_venous = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_liver = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_fat = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_skin = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_gonads = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_egg = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_egg_cum = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_gut = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_brain = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rapidly_perfused = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_slowly_perfused = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_metabolized = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_feces = list(
      analyte = "bisphenol AF",
      units = "ug",
      specimen = "faeces",
      verified = TRUE
    ),
    # --- Coupled BPAF-glucuronide (BPAF-GA) metabolite states (ug) ---
    a_arterial_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_venous_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "whole blood",
      verified = TRUE
    ),
    a_liver_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_bile_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "bile",
      verified = TRUE
    ),
    gut_lumen_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "bile",
      verified = TRUE
    ),
    a_gut_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_fat_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_skin_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_gonads_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_brain_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rapidly_perfused_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_slowly_perfused_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    ),
    a_feces_gluc = list(
      analyte = "bisphenol AF glucuronide",
      units = "ug",
      specimen = "faeces",
      verified = TRUE
    )
  )

  population <- list(
    species = "zebrafish (Danio rerio)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "adult zebrafish",
    weight_range = "0.42 g (male) and 0.82 g (female); Table S9",
    sex_female_pct = 50,
    disease_state = "healthy laboratory zebrafish",
    dose_range = "Waterborne BPAF 20 ug/L (Shi et al. 2016, 7 d exposure + 3 d depuration, males and females)",
    regions = "Sweden / Netherlands (modeling); Shi et al. (2016) in vivo study in China",
    notes = paste(
      "Deterministic PBTK model (not a population fit). Default experimental",
      "conditions match Shi et al. (2016) (Table S9: temp_water = 27 degC,",
      "bw_init_female = 0.82 g, bw_init_male = 0.42 g). Plivb = 70.0 and",
      "BPAF-GA Kebile = 61.6 /day, KBG = 1.49 /day were fitted on Shi et al.",
      "(2016) male zebrafish data and validated on female zebrafish data",
      "(Tables S14, S15, S20).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Experimental conditions (Table S9, Shi et al. 2016)
    # =====================================================================
    bw_init_female <- fixed(0.82)
    label("Initial female zebrafish body weight BW_i (g)") # Table S9 Shi 2016 BW = 0.82 g (females)
    bw_init_male <- fixed(0.42)
    label("Initial male zebrafish body weight BW_i (g)") # Table S9 Shi 2016 BW = 0.42 g (males)
    temp_water <- fixed(27)
    label("Aquarium water temperature TC_c (degC)") # Table S9 Shi 2016 T = 27 degC
    v_water <- fixed(1e13)
    label("Effective aquarium water volume for flow-through exposure V_water (mL)") # Supplement 1 Section 12 R script V_water = 10E12

    # =====================================================================
    # Temperature and DEB growth submodel constants (Supplement 1 Section 12)
    # =====================================================================
    temp_arrhenius <- fixed(3000)
    label("Arrhenius temperature TA (K)") # Supplement 1 Section 12 R script TA = 3000
    temp_ref_deb <- fixed(293.65)
    label("Reference temperature for DEB growth TR_DEB (K)") # Supplement 1 Section 12 R script TR_DEB = 293.65
    temp_ref_cardiac <- fixed(300.15)
    label("Reference temperature for cardiac output TR_Fcard (K)") # Supplement 1 Section 12 R script TR_Fcard = 27 + 273.15
    temp_ref_vo2 <- fixed(299.15)
    label("Reference temperature for oxygen consumption TR_VO2 (K)") # Supplement 1 Section 12 R script TR_VO2 = 26 + 273.15
    bw_ref_cardiac <- fixed(0.5)
    label("Reference body weight for cardiac output BW_Fcard_ref (g)") # Supplement 1 Section 12 R script BW_Fcard_ref = 0.5
    bw_ref_vo2 <- fixed(0.49)
    label("Reference body weight for oxygen consumption BW_VO2_ref (g)") # Supplement 1 Section 12 R script BW_VO2_ref = 0.49
    vo2_ref <- fixed(9.84)
    label("Reference oxygen consumption rate VO2_ref per g body weight (mg/day/g)") # Supplement 1 Section 12 R script VO2_ref = 9.84
    q_cardiac_ref <- fixed(33.264)
    label("Reference cardiac output per g body weight F_card_ref (mL/day/g)") # Supplement 1 Section 12 R script F_card_ref = 33.264
    o2_sat <- fixed(0.9)
    label("Dissolved oxygen saturation fraction Sat (fraction)") # Supplement 1 Section 12 R script Sat = 0.9
    o2_extract_eff <- fixed(0.71)
    label("Gill oxygen extraction efficiency OEE (fraction)") # Tables S10-S11 OEE = 0.71
    deb_conductance <- fixed(0.6)
    label("DEB energy conductance DEB_v (mm/day)") # Supplement 1 Section 12 R script DEB_v = 0.6
    deb_invest_ratio <- fixed(0.427)
    label("DEB energy investment ratio DEB_g (unitless)") # Supplement 1 Section 12 R script DEB_g = 0.427
    deb_maint_rate <- fixed(0.187)
    label("DEB somatic maintenance rate coefficient DEB_KM (1/day)") # Supplement 1 Section 12 R script DEB_KM = 0.187
    deb_shape <- fixed(0.2)
    label("DEB shape coefficient delta (unitless)") # Supplement 1 Section 12 R script DEB_shape = 0.2
    deb_food <- fixed(1.0)
    label("DEB scaled functional food response f_cst (unitless)") # Supplement 1 Section 12 R script f_cst = 1
    bw_length_a <- fixed(0.0089)
    label("Allometric weight-length coefficient a_BW_L (g/cm)") # Supplement 1 Section 12 R script a_BW_L = 0.0089
    bw_length_b <- fixed(3.2355)
    label("Allometric weight-length exponent b_BW_L (unitless)") # Supplement 1 Section 12 R script b_BW_L = 3.2355

    # =====================================================================
    # Sex-specific blood flow fractions (Tables S10 male, S11 female)
    # =====================================================================
    fq_liver_female <- fixed(0.02)
    label("Female liver blood flow fraction of cardiac output (fraction)") # Table S11 liv_frac = 0.02
    fq_liver_male <- fixed(0.01)
    label("Male liver blood flow fraction of cardiac output (fraction)") # Table S10 liv_frac = 0.01
    fq_gonads_female <- fixed(0.01)
    label("Female gonad blood flow fraction of cardiac output (fraction)") # Table S11 gon_frac = 0.01
    fq_gonads_male <- fixed(0.07)
    label("Male gonad blood flow fraction of cardiac output (fraction)") # Table S10 gon_frac = 0.07
    fq_gut <- fixed(0.17)
    label("GI-tract blood flow fraction of cardiac output (fraction)") # Tables S10-S11 git_frac = 0.17
    fq_fat <- fixed(0.01)
    label("Fat blood flow fraction of cardiac output (fraction)") # Tables S10-S11 fat_frac = 0.01
    fq_brain_female <- fixed(0.03)
    label("Female brain blood flow fraction of cardiac output (fraction)") # Table S11 brain_frac = 0.03
    fq_brain_male <- fixed(0.06)
    label("Male brain blood flow fraction of cardiac output (fraction)") # Table S10 brain_frac = 0.06
    fq_kidney <- fixed(0.02)
    label("Kidney blood flow fraction of cardiac output (fraction)") # Tables S10-S11 kidney_frac = 0.02
    fq_skin <- fixed(0.06)
    label("Skin blood flow fraction of cardiac output (fraction)") # Tables S10-S11 skin_frac = 0.06
    fq_rapidly_perfused_female <- fixed(0.13)
    label("Female richly perfused tissue blood flow fraction (fraction)") # Table S11 rp_frac = 0.13
    fq_rapidly_perfused_male <- fixed(0.19)
    label("Male richly perfused tissue blood flow fraction (fraction)") # Table S10 rp_frac = 0.19
    f_arterial_blood <- fixed(0.33)
    label("Arterial fraction of total blood volume art_ven_frac (fraction)") # Tables S10-S11 art_ven_frac = 0.33
    f_skin_venous <- fixed(0.10)
    label("Fraction of skin venous outflow bypassing kidney a_Fs (fraction)") # Tables S10-S11 a_Fs = 0.10
    f_slowly_perfused_venous <- fixed(0.40)
    label("Fraction of poorly perfused tissue outflow bypassing kidney a_Fpp (fraction)") # Tables S10-S11 a_Fpp = 0.40

    # =====================================================================
    # Sex-specific organ volume fractions (Tables S10-S11, R script)
    # =====================================================================
    fvol_blood <- fixed(0.02)
    label("Blood volume fraction of body weight sc_blood (fraction)") # Tables S10-S11 sc_blood = 0.02
    fvol_liver_female <- fixed(0.03)
    label("Female liver volume fraction of body weight sc_liv (fraction)") # Table S11 sc_liv = 0.03
    fvol_liver_male <- fixed(0.01)
    label("Male liver volume fraction of body weight sc_liv (fraction)") # Table S10 sc_liv = 0.01
    fvol_gonads_female <- fixed(0.08)
    label("Female gonad volume fraction of body weight sc_gon (fraction)") # Table S11 sc_gon = 0.08
    fvol_gonads_male <- fixed(0.01)
    label("Male gonad volume fraction of body weight sc_gon (fraction)") # Table S10 sc_gon = 0.01
    fvol_fat <- fixed(0.02)
    label("Fat volume fraction of body weight sc_fat (fraction)") # Tables S10-S11 sc_fat = 0.02
    fvol_gut <- fixed(0.10)
    label("GI-tract volume fraction of body weight sc_git (fraction)") # Tables S10-S11 sc_git = 0.10
    fvol_brain <- fixed(0.008)
    label("Brain volume fraction of body weight sc_brain (fraction)") # Section 12 R script sc_brain = 0.008
    fvol_kidney <- fixed(0.002)
    label("Kidney volume fraction of body weight sc_kidney (fraction)") # Table S10 and Section 12 R script sc_kidney = 0.002
    fvol_skin <- fixed(0.10)
    label("Skin volume fraction of body weight sc_skin (fraction)") # Tables S10-S11 sc_skin = 0.10
    fvol_rapidly_perfused <- fixed(0.03)
    label("Richly perfused tissue volume fraction of body weight sc_rp (fraction)") # Tables S10-S11 sc_rp = 0.03

    # =====================================================================
    # Maternal-transfer egg subcompartment parameters (Table S12)
    # =====================================================================
    egg_growth_rate <- fixed(0.027)
    label("Female ovarian egg-clutch linear growth rate Egggrowth (mL/day)") # Tables S11-S12 Egggrowth = 0.027
    v_one_egg <- fixed(2.12e-4)
    label("Volume of a single zebrafish egg V_egg (mL)") # Tables S11-S12 V_egg = 2.12e-4

    # =====================================================================
    # Tissue water and lipid fractions (Tables S10-S11, R script)
    # =====================================================================
    fwater_liver_female <- fixed(0.69)
    label("Female liver water content fraction (fraction)") # Table S11 water_liver = 0.69
    fwater_liver_male <- fixed(0.65)
    label("Male liver water content fraction (fraction)") # Table S10 water_liver = 0.65
    fwater_brain_female <- fixed(0.76)
    label("Female brain water content fraction (fraction)") # Table S11 water_brain = 0.76
    fwater_brain_male <- fixed(0.75)
    label("Male brain water content fraction (fraction)") # Table S10 water_brain = 0.75
    fwater_gonads_female <- fixed(0.65)
    label("Female gonad water content fraction (fraction)") # Table S11 water_gonads = 0.65
    fwater_gonads_male <- fixed(0.52)
    label("Male gonad water content fraction (fraction)") # Table S10 water_gonads = 0.52
    fwater_fat <- fixed(0.03)
    label("Fat water content fraction (fraction)") # Tables S10-S11 water_fat = 0.03
    fwater_skin <- fixed(0.76)
    label("Skin water content fraction (fraction)") # Tables S10-S11 water_skin = 0.76
    fwater_gut <- fixed(0.62)
    label("GI-tract water content fraction (fraction)") # Tables S10-S11 water_GIT = 0.62
    fwater_kidney <- fixed(0.49)
    label("Kidney water content fraction (fraction)") # Tables S10-S11 water_kidney = 0.49
    fwater_rapidly_perfused <- fixed(0.5293)
    label("Richly perfused tissue water content fraction (fraction)") # Section 12 R script water_rp = 0.5293
    fwater_slowly_perfused <- fixed(0.69)
    label("Poorly perfused tissue water content fraction (fraction)") # Tables S10-S11 water_pp = 0.69

    flipid_liver_female <- fixed(0.07)
    label("Female liver lipid content fraction (fraction)") # Table S11 lipids_liver = 0.07
    flipid_liver_male <- fixed(0.11)
    label("Male liver lipid content fraction (fraction)") # Table S10 lipids_liver = 0.11
    flipid_brain_female <- fixed(0.09)
    label("Female brain lipid content fraction (fraction)") # Table S11 lipids_brain = 0.09
    flipid_brain_male <- fixed(0.07)
    label("Male brain lipid content fraction (fraction)") # Table S10 lipids_brain = 0.07
    flipid_gonads_female <- fixed(0.08)
    label("Female gonad lipid content fraction (fraction)") # Table S11 lipids_gonads = 0.08
    flipid_gonads_male <- fixed(0.22)
    label("Male gonad lipid content fraction (fraction)") # Table S10 lipids_gonads = 0.22
    flipid_fat <- fixed(1.00)
    label("Fat lipid content fraction (fraction)") # Tables S10-S11 lipids_fat = 1.00
    flipid_skin <- fixed(0.05)
    label("Skin lipid content fraction (fraction)") # Tables S10-S11 lipids_skin = 0.05
    flipid_gut <- fixed(0.04)
    label("GI-tract lipid content fraction (fraction)") # Tables S10-S11 lipids_GIT = 0.04
    flipid_kidney <- fixed(0.17)
    label("Kidney lipid content fraction (fraction)") # Tables S10-S11 lipids_kidney = 0.17
    flipid_rapidly_perfused <- fixed(0.07)
    label("Richly perfused tissue lipid content fraction (fraction)") # Tables S10-S11 lipids_rp = 0.07
    flipid_slowly_perfused <- fixed(0.06)
    label("Poorly perfused tissue lipid content fraction (fraction)") # Tables S10-S11 lipids_pp = 0.06

    # =====================================================================
    # Chemical-specific parameters: BPAF (parent) -- Table 1, Tables S13, S15
    # =====================================================================
    log_kow <- fixed(3.74)
    label("BPAF log10 octanol-water partition coefficient log Kow (unitless)") # Table 1 log Kow = 3.74 (CompTox median)
    fu <- fixed(0.010)
    label("BPAF unbound fraction in blood Funbound (fraction)") # Table S13 Funbound = 0.010
    clint_liver <- fixed(3040)
    label("BPAF hepatic intrinsic clearance per g liver Cl_liv (mL/day/g)") # Table 1 and Table S17 CL = 3.04e3 mL/d/g liver
    pc_liver <- 70.0
    label("BPAF liver-to-blood partition coefficient Plivb (unitless)") # Table 1 and Table S15 Plivb = 70.0 (fitted on Shi 2016 male liver)
    pc_brain <- fixed(0.42)
    label("Brain-to-blood partition coefficient Pbb inherited from BPZ fit (unitless)") # Table S15 Pbb = 0.42
    pc_egg_gonad <- fixed(1.58)
    label("Egg-to-gonad partition coefficient Pegg inherited from TBBPA fit (unitless)") # Table S15 Pegg = 1.58
    ku_oral <- fixed(0)
    label("BPAF oral absorption diffusion coefficient Ku from GI lumen to GI tract (1/day)") # Tables S10-S11 Ku = 0
    kfeces <- fixed(0.83)
    label("Parent fecal excretion rate constant Ke_feces (1/day)") # Tables S10-S11 Ke_feces = 0.83

    # =====================================================================
    # Coupled metabolite parameters: BPAF-glucuronide (BPAF-GA) -- Tables S14-S15
    # =====================================================================
    log_kow_gluc <- fixed(2.83)
    label("BPAF-GA log10 octanol-water partition coefficient M_log_Kow (unitless)") # Table S14 M_log_Kow = 2.83 (EpiSuite)
    lkbile_gluc <- log(61.6)
    label("BPAF-GA liver-to-bile excretion rate constant M_Ke_bile (1/day)") # Table S15 Kebile = 61.6 (Table S14 lists 61.7; fitted on Shi 2016 male BPAF-GA)
    k_bile_gut_gluc <- 1.49
    label("BPAF-GA bile-to-gut excretion rate constant M_K_BG (1/day)") # Tables S14-S15 KBG = 1.49 (fitted on Shi 2016 male BPAF-GA)
    kfeces_gluc <- fixed(0.83)
    label("BPAF-GA fecal excretion rate constant M_Ke_feces (1/day)") # Section 12 R script M_Ke_feces = 0.83
  })

  model({
    # =====================================================================
    # 1. Sex-specific physiological parameters (SEXF = 1 female, 0 male)
    # =====================================================================
    bw_init <- bw_init_female * SEXF + bw_init_male * (1 - SEXF)
    fq_liv <- fq_liver_female * SEXF + fq_liver_male * (1 - SEXF)
    fq_gon <- fq_gonads_female * SEXF + fq_gonads_male * (1 - SEXF)
    fq_br <- fq_brain_female * SEXF + fq_brain_male * (1 - SEXF)
    fq_rp <- fq_rapidly_perfused_female * SEXF + fq_rapidly_perfused_male * (1 - SEXF)

    fv_liv <- fvol_liver_female * SEXF + fvol_liver_male * (1 - SEXF)
    fv_gon <- fvol_gonads_female * SEXF + fvol_gonads_male * (1 - SEXF)

    w_liv <- fwater_liver_female * SEXF + fwater_liver_male * (1 - SEXF)
    w_br <- fwater_brain_female * SEXF + fwater_brain_male * (1 - SEXF)
    w_gon <- fwater_gonads_female * SEXF + fwater_gonads_male * (1 - SEXF)

    l_liv <- flipid_liver_female * SEXF + flipid_liver_male * (1 - SEXF)
    l_br <- flipid_brain_female * SEXF + flipid_brain_male * (1 - SEXF)
    l_gon <- flipid_gonads_female * SEXF + flipid_gonads_male * (1 - SEXF)

    # =====================================================================
    # 2. QSPR partition coefficients (Eqs 1-2)
    # =====================================================================
    pbw_raw <- 10^(0.73 * log_kow - 0.88)
    pc_blood_water <- pbw_raw * fu
    pc_gonads <- (w_gon + 10^(0.74 * log_kow + 0.72 + log10(l_gon))) / pbw_raw
    pc_fat <- (fwater_fat + 10^(0.74 * log_kow + 0.72 + log10(flipid_fat))) / pbw_raw
    pc_skin <- (fwater_skin + 10^(0.74 * log_kow + 0.72 + log10(flipid_skin))) / pbw_raw
    pc_gut <- (fwater_gut + 10^(0.74 * log_kow + 0.72 + log10(flipid_gut))) / pbw_raw
    pc_kidney <- (fwater_kidney + 10^(0.74 * log_kow + 0.72 + log10(flipid_kidney))) / pbw_raw
    pc_rp <- (fwater_rapidly_perfused + 10^(0.74 * log_kow + 0.72 + log10(flipid_rapidly_perfused))) / pbw_raw
    pc_pp <- (fwater_slowly_perfused + 10^(0.74 * log_kow + 0.72 + log10(flipid_slowly_perfused))) / pbw_raw

    pbw_raw_gluc <- 10^(0.73 * log_kow_gluc - 0.88)
    pc_liver_gluc <- (w_liv + 10^(0.74 * log_kow_gluc + 0.72 + log10(l_liv))) / pbw_raw_gluc
    pc_gonads_gluc <- (w_gon + 10^(0.74 * log_kow_gluc + 0.72 + log10(l_gon))) / pbw_raw_gluc
    pc_brain_gluc <- (w_br + 10^(0.74 * log_kow_gluc + 0.72 + log10(l_br))) / pbw_raw_gluc
    pc_fat_gluc <- (fwater_fat + 10^(0.74 * log_kow_gluc + 0.72 + log10(flipid_fat))) / pbw_raw_gluc
    pc_skin_gluc <- (fwater_skin + 10^(0.74 * log_kow_gluc + 0.72 + log10(flipid_skin))) / pbw_raw_gluc
    pc_gut_gluc <- (fwater_gut + 10^(0.74 * log_kow_gluc + 0.72 + log10(flipid_gut))) / pbw_raw_gluc
    pc_kidney_gluc <- (fwater_kidney + 10^(0.74 * log_kow_gluc + 0.72 + log10(flipid_kidney))) / pbw_raw_gluc
    pc_rp_gluc <- (fwater_rapidly_perfused + 10^(0.74 * log_kow_gluc + 0.72 + log10(flipid_rapidly_perfused))) / pbw_raw_gluc
    pc_pp_gluc <- (fwater_slowly_perfused + 10^(0.74 * log_kow_gluc + 0.72 + log10(flipid_slowly_perfused))) / pbw_raw_gluc

    # =====================================================================
    # 3. Dynamic DEB growth, temperature scaling, and egg-clutch submodel
    # =====================================================================
    l0 <- ((bw_init / bw_length_a)^(1 / bw_length_b)) * deb_shape * 10
    length_deb(0) <- l0
    v_egg(0) <- v_one_egg

    temp_k <- temp_water + 273.15
    deb_v_t <- deb_conductance * exp(temp_arrhenius / temp_ref_deb - temp_arrhenius / temp_k)
    deb_lm <- deb_conductance / (deb_maint_rate * deb_invest_ratio)
    d/dt(length_deb) <- (deb_v_t / (3 * (deb_food + deb_invest_ratio))) *
      (deb_food - length_deb / deb_lm)
    d/dt(v_egg) <- egg_growth_rate * SEXF

    bw <- bw_length_a * ((length_deb / 10) / deb_shape)^bw_length_b
    ps_egg <- pi^(1 / 3) * (6 * v_one_egg)^(2 / 3) * (v_egg / v_one_egg)

    v_art <- fvol_blood * bw * f_arterial_blood
    v_ven <- fvol_blood * bw - v_art
    v_liv <- fv_liv * bw
    v_gon <- fv_gon * bw
    v_fat <- fvol_fat * bw
    v_git <- fvol_gut * bw
    v_brain <- fvol_brain * bw
    v_kid <- fvol_kidney * bw
    v_skin <- fvol_skin * bw
    v_rp <- fvol_rapidly_perfused * bw
    v_pp <- bw - (v_art + v_ven + v_liv + v_gon + v_fat + v_git + v_brain + v_kid + v_skin + v_rp)
    v_total <- v_art + v_ven + v_liv + v_gon + v_fat + v_git + v_brain + v_kid + v_skin + v_rp + v_pp

    q_card <- (q_cardiac_ref * exp(temp_arrhenius / temp_ref_cardiac - temp_arrhenius / temp_k) *
      (bw / bw_ref_cardiac)^(-0.1)) * bw
    q_liv <- fq_liv * q_card
    q_gon <- fq_gon * q_card
    q_git <- fq_gut * q_card
    q_fat <- fq_fat * q_card
    q_brain <- fq_br * q_card
    q_kid <- fq_kidney * q_card
    q_skin <- fq_skin * q_card
    q_rp <- fq_rp * q_card
    q_pp <- q_card - (q_liv + q_gon + q_git + q_fat + q_brain + q_kid + q_skin + q_rp)

    vo2 <- (vo2_ref * exp(temp_arrhenius / temp_ref_vo2 - temp_arrhenius / temp_k) *
      (bw / bw_ref_vo2)^(-0.1)) * bw
    co2w <- ((-0.24 * temp_water + 14.04) * o2_sat) / 1000
    q_water <- vo2 / (o2_extract_eff * co2w)
    kx <- min(q_water, q_card * pc_blood_water)

    # =====================================================================
    # 4. Parent BPAF fluxes and ODEs (ug/day)
    # =====================================================================
    r_admin_gill <- kx * (a_water / v_water)
    r_excr_gill <- kx * (((a_venous / v_ven) * fu) / pc_blood_water)
    r_met_liv <- (clint_liver * v_liv) * ((a_liver / v_liv) / pc_liver)
    r_feces <- gut_lumen * kfeces
    r_egg <- SEXF * (ps_egg / v_egg) *
      ((a_gonads / v_gon) / pc_gonads - (a_egg / v_egg) / pc_egg_gonad)

    d/dt(a_water) <- r_excr_gill + r_feces - r_admin_gill
    d/dt(gut_lumen) <- -ku_oral * gut_lumen - r_feces
    d/dt(a_arterial) <- q_card * (a_venous / v_ven) - q_card * (a_arterial / v_art)
    d/dt(a_venous) <- r_admin_gill - r_excr_gill - q_card * (a_venous / v_ven) +
      q_fat * ((a_fat / v_fat) / pc_fat) +
      f_skin_venous * q_skin * ((a_skin / v_skin) / pc_skin) +
      q_brain * ((a_brain / v_brain) / pc_brain) +
      (q_liv + q_gon + q_git + q_rp) * ((a_liver / v_liv) / pc_liver) +
      (q_kid + (1 - f_skin_venous) * q_skin + (1 - f_slowly_perfused_venous) * q_pp) *
        ((a_kidney / v_kid) / pc_kidney) +
      f_slowly_perfused_venous * q_pp * ((a_slowly_perfused / v_pp) / pc_pp)

    d/dt(a_fat) <- q_fat * (a_arterial / v_art - (a_fat / v_fat) / pc_fat)
    d/dt(a_skin) <- q_skin * (a_arterial / v_art - (a_skin / v_skin) / pc_skin)
    d/dt(a_gut) <- ku_oral * gut_lumen + q_git * (a_arterial / v_art - (a_gut / v_git) / pc_gut)
    d/dt(a_egg) <- r_egg
    d/dt(a_egg_cum) <- r_egg
    d/dt(a_gonads) <- q_gon * (a_arterial / v_art - (a_gonads / v_gon) / pc_gonads) - r_egg
    d/dt(a_brain) <- q_brain * (a_arterial / v_art - (a_brain / v_brain) / pc_brain)
    d/dt(a_liver) <- q_liv * (a_arterial / v_art) +
      q_gon * ((a_gonads / v_gon) / pc_gonads) +
      q_git * ((a_gut / v_git) / pc_gut) +
      q_rp * ((a_rapidly_perfused / v_rp) / pc_rp) -
      (q_liv + q_gon + q_git + q_rp) * ((a_liver / v_liv) / pc_liver) -
      r_met_liv
    d/dt(a_kidney) <- q_kid * (a_arterial / v_art) +
      (1 - f_skin_venous) * q_skin * ((a_skin / v_skin) / pc_skin) +
      (1 - f_slowly_perfused_venous) * q_pp * ((a_slowly_perfused / v_pp) / pc_pp) -
      (q_kid + (1 - f_skin_venous) * q_skin + (1 - f_slowly_perfused_venous) * q_pp) *
        ((a_kidney / v_kid) / pc_kidney)
    d/dt(a_rapidly_perfused) <- q_rp * (a_arterial / v_art - (a_rapidly_perfused / v_rp) / pc_rp)
    d/dt(a_slowly_perfused) <- q_pp * (a_arterial / v_art - (a_slowly_perfused / v_pp) / pc_pp)
    d/dt(a_metabolized) <- r_met_liv
    d/dt(a_feces) <- r_feces

    # =====================================================================
    # 5. Coupled BPAF-GA metabolite fluxes and ODEs (ug/day)
    # =====================================================================
    kbile_gluc <- exp(lkbile_gluc)
    r_bile_gluc <- kbile_gluc * a_liver_gluc
    r_bg_gluc <- k_bile_gut_gluc * a_bile_gluc
    r_feces_gluc <- kfeces_gluc * gut_lumen_gluc

    d/dt(a_arterial_gluc) <- q_card * (a_venous_gluc / v_ven - a_arterial_gluc / v_art)
    d/dt(a_venous_gluc) <- -q_card * (a_venous_gluc / v_ven) +
      q_fat * ((a_fat_gluc / v_fat) / pc_fat_gluc) +
      f_skin_venous * q_skin * ((a_skin_gluc / v_skin) / pc_skin_gluc) +
      q_brain * ((a_brain_gluc / v_brain) / pc_brain_gluc) +
      (q_liv + q_gon + q_git + q_rp) * ((a_liver_gluc / v_liv) / pc_liver_gluc) +
      (q_kid + (1 - f_skin_venous) * q_skin + (1 - f_slowly_perfused_venous) * q_pp) *
        ((a_kidney_gluc / v_kid) / pc_kidney_gluc) +
      f_slowly_perfused_venous * q_pp * ((a_slowly_perfused_gluc / v_pp) / pc_pp_gluc)

    d/dt(a_fat_gluc) <- q_fat * (a_arterial_gluc / v_art - (a_fat_gluc / v_fat) / pc_fat_gluc)
    d/dt(a_skin_gluc) <- q_skin * (a_arterial_gluc / v_art - (a_skin_gluc / v_skin) / pc_skin_gluc)
    d/dt(a_gut_gluc) <- q_git * (a_arterial_gluc / v_art - (a_gut_gluc / v_git) / pc_gut_gluc)
    d/dt(a_gonads_gluc) <- q_gon * (a_arterial_gluc / v_art - (a_gonads_gluc / v_gon) / pc_gonads_gluc)
    d/dt(a_brain_gluc) <- q_brain * (a_arterial_gluc / v_art - (a_brain_gluc / v_brain) / pc_brain_gluc)
    d/dt(a_liver_gluc) <- q_liv * (a_arterial_gluc / v_art) +
      q_gon * ((a_gonads_gluc / v_gon) / pc_gonads_gluc) +
      q_git * ((a_gut_gluc / v_git) / pc_gut_gluc) +
      q_rp * ((a_rapidly_perfused_gluc / v_rp) / pc_rp_gluc) -
      (q_liv + q_gon + q_git + q_rp) * ((a_liver_gluc / v_liv) / pc_liver_gluc) -
      r_bile_gluc + r_met_liv
    d/dt(a_kidney_gluc) <- q_kid * (a_arterial_gluc / v_art) +
      (1 - f_skin_venous) * q_skin * ((a_skin_gluc / v_skin) / pc_skin_gluc) +
      (1 - f_slowly_perfused_venous) * q_pp * ((a_slowly_perfused_gluc / v_pp) / pc_pp_gluc) -
      (q_kid + (1 - f_skin_venous) * q_skin + (1 - f_slowly_perfused_venous) * q_pp) *
        ((a_kidney_gluc / v_kid) / pc_kidney_gluc)
    d/dt(a_rapidly_perfused_gluc) <- q_rp *
      (a_arterial_gluc / v_art - (a_rapidly_perfused_gluc / v_rp) / pc_rp_gluc)
    d/dt(a_slowly_perfused_gluc) <- q_pp *
      (a_arterial_gluc / v_art - (a_slowly_perfused_gluc / v_pp) / pc_pp_gluc)
    d/dt(a_bile_gluc) <- r_bile_gluc - r_bg_gluc
    d/dt(gut_lumen_gluc) <- r_bg_gluc - r_feces_gluc
    d/dt(a_feces_gluc) <- r_feces_gluc

    # =====================================================================
    # 6. Outputs (ug/mL = ug/g tissue at density 1 g/mL)
    # =====================================================================
    a_body <- a_arterial + a_venous + a_liver + a_fat + a_gonads + a_gut +
      a_brain + a_kidney + a_skin + a_rapidly_perfused + a_slowly_perfused
    a_body_gluc <- a_arterial_gluc + a_venous_gluc + a_bile_gluc + a_liver_gluc +
      a_fat_gluc + a_gonads_gluc + a_gut_gluc + a_brain_gluc + a_kidney_gluc +
      a_skin_gluc + a_rapidly_perfused_gluc + a_slowly_perfused_gluc

    Cc <- a_venous / v_ven
    Cwhole_body <- a_body / bw
    Cliver <- a_liver / v_liv
    Cgonads <- a_gonads / v_gon
    Cgonads_egg <- (a_gonads + a_egg) / (v_gon + v_egg)
    Cegg <- a_egg / v_egg
    Cbrain <- a_brain / v_brain
    Ccarcass <- (a_body - a_gonads - a_liver - a_brain) / (v_total - v_gon - v_liv - v_brain)
    Cc_gluc <- a_venous_gluc / v_ven
    Cwhole_body_gluc <- a_body_gluc / bw
    # Deterministic PBTK: Chelcea et al. (2022) reports no IIV and no residual error.
  })
}
