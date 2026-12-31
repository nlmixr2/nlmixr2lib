Lehmann_2024_retrorsine_rifampicin_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body PBTK, extended clearance liver, rxode2).",
    "Physiologically-based toxicokinetic (PBTK) model of the pyrrolizidine",
    "alkaloid retrorsine coupled with hepatic and intestinal two-compartment",
    "rifampicin submodels and CYP3A4 enzyme turnover (induction and",
    "competitive inhibition) in a standard 73 kg, 35-year-old adult human",
    "male. Retrorsine distributes across 13 perfusion-limited tissues plus a",
    "two-compartment permeability-limited liver (vascular/interstitial and",
    "cellular spaces) with active sinusoidal uptake, passive diffusion,",
    "CYP3A4 and non-CYP3A4 hepatic and intestinal metabolism, and renal",
    "glomerular filtration. Deterministic: no IIV or residual error published."
  )
  reference <- paste(
    "Lehmann A, Geburek I, Hessel-Pras S, Enge AM, Mielke H,",
    "Mueller-Graf C, Kloft C, Hethey C. PBTK model-based analysis of CYP3A4",
    "induction and the toxicokinetics of the pyrrolizidine alkaloid retrorsine",
    "in man. Arch Toxicol. 2024;98(6):1757-1769.",
    "doi:10.1007/s00204-024-03698-2 (PMID 38528153; PMC11636752).",
    "ODEs (Eqs. S1-S15) and parameters (Tables S1-S2) in Supplementary",
    "Document; authors' rxode2 code at",
    "https://github.com/al901010/Supplement_PBTK_Interaction_Retrorsine_Rifampicin."
  )
  vignette <- "Lehmann_2024_retrorsine_rifampicin_pbpk"

  # All amounts (doses, ODE states, CYP3A4 pools, cumulative metabolites) are
  # in umol, volumes in L, time in h, and concentrations in umol/L (uM).
  # Retrorsine MW = 351.4 g/mol (0.019 ug/kg * 73 kg = 0.00394707 umol);
  # rifampicin MW = 822.9 g/mol (600 mg = 729.12869 umol).
  # Dose oral retrorsine into `gut_lumen` and oral rifampicin simultaneously
  # into both `depot_rif_liver` and `depot_rif_gut` (two parallel empirical
  # 2-compartment fits to OSP PBPK liver-cellular and gut-cellular profiles).
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")
  dosing <- c("gut_lumen", "depot_rif_liver", "depot_rif_gut")

  paper_specific_compartments <- c(
    "liver_vi",
    "liver_c",
    "met_liver_cyp3a4",
    "met_liver_noncyp3a4",
    "met_gut_cyp3a4",
    "met_gut_noncyp3a4",
    "enzyme_3a4_liver",
    "enzyme_3a4_gut",
    "depot_rif_liver",
    "central_rif_liver",
    "peripheral1_rif_liver",
    "depot_rif_gut",
    "central_rif_gut",
    "peripheral1_rif_gut"
  )
  paper_specific_parameters <- c(
    "c_cyp3a4_0_gut",
    "c_cyp3a4_0_liver",
    "f_gut_small_intestine_intracellular",
    "fn_liver_c",
    "fn_liver_int",
    "ke_rif_gut",
    "ke_rif_liver",
    "ki_rif"
  )

  covariateData <- list()

  compartmentData <- list(
    gut_lumen = list(analyte = "retrorsine", units = "umol", specimen = "administration site", verified = TRUE),
    venous = list(analyte = "retrorsine", units = "umol", specimen = "whole blood", verified = TRUE),
    arterial = list(analyte = "retrorsine", units = "umol", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    liver_vi = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    liver_c = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "retrorsine", units = "umol", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "retrorsine", units = "umol", specimen = "urine", verified = TRUE),
    met_liver_cyp3a4 = list(
      analyte = "retrorsine CYP3A4 hepatic metabolites (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    met_liver_noncyp3a4 = list(
      analyte = "retrorsine non-CYP3A4 hepatic metabolites (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    met_gut_cyp3a4 = list(
      analyte = "retrorsine CYP3A4 intestinal metabolites (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    met_gut_noncyp3a4 = list(
      analyte = "retrorsine non-CYP3A4 intestinal metabolites (cumulative)",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    enzyme_3a4_liver = list(
      analyte = "CYP3A4 enzyme in liver cellular space",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    enzyme_3a4_gut = list(
      analyte = "CYP3A4 enzyme in gut tissue",
      units = "umol",
      specimen = "tissue",
      verified = TRUE
    ),
    depot_rif_liver = list(analyte = "rifampicin", units = "umol", specimen = "administration site", verified = TRUE),
    central_rif_liver = list(analyte = "rifampicin", units = "umol", specimen = "tissue", verified = TRUE),
    peripheral1_rif_liver = list(analyte = "rifampicin", units = "umol", specimen = "tissue", verified = TRUE),
    depot_rif_gut = list(analyte = "rifampicin", units = "umol", specimen = "administration site", verified = TRUE),
    central_rif_gut = list(analyte = "rifampicin", units = "umol", specimen = "tissue", verified = TRUE),
    peripheral1_rif_gut = list(analyte = "rifampicin", units = "umol", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 1L,
    age_median = "35 years (ICRP 2002 reference male)",
    weight_median = "73 kg (ICRP 2002 reference male)",
    sex_female_pct = 0,
    disease_state = "healthy reference adult male",
    dose_range = paste(
      "retrorsine 0.019 ug/kg/day PO (herbal tea median PA intake, 5 weeks)",
      "and 1 ug/kg single PO (biodistribution); rifampicin 600 mg/day PO",
      "(14 days, starting day 4)"
    ),
    notes = paste(
      "Bottom-up human PBTK model parameterized for the ICRP (2002) standard",
      "73 kg, 35-year-old adult male. Hepatic uptake parameters were derived",
      "from HepaRG medium-loss assays (Enge et al. 2021; n = 4 biological",
      "replicates) and hepatic metabolism from pooled human liver microsomes",
      "(Table S3: 50 donors, 25 males / 25 females, age 21-77 years)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Tissue volumes (L) -- Table S1 (ICRP 2002; Kawai et al. 1994)
    # Full precision from authors' ParameterVector.R (SpeciesDatabase.R)
    # ------------------------------------------------------------------
    v_venous <- fixed(2.4085685); label("Venous blood volume (L)") # Table S1 Vven = 2.41 L; code 2.4085685
    v_arterial <- fixed(1.0078407); label("Arterial blood volume (L)") # Table S1 Vart = 1.01 L; code 1.0078407
    v_adipose <- fixed(15.8296943); label("Adipose tissue volume (L)") # Table S1 Vadi = 15.8 L; code 15.8296943
    v_bone <- fixed(8.0769231); label("Bone volume (L)") # Table S1 Vbon = 8.08 L; code 8.0769231
    v_brain <- fixed(1.45); label("Brain volume (L)") # Table S1 Vbra = 1.45 L
    v_gut <- fixed(1.02); label("Gut tissue volume (L)") # Table S1 Vgut = 1.02 L
    v_heart <- fixed(0.330); label("Heart volume (L)") # Table S1 Vhea = 0.330 L
    v_kidney <- fixed(0.310); label("Kidney volume (L)") # Table S1 Vkid = 0.310 L
    v_liver <- fixed(1.80); label("Total liver volume (L)") # Table S1 Vliv = 1.80 L
    v_liver_intracellular <- fixed(1.2996); label("Liver cellular space volume (L)") # Table S1 Vliv,c = 1.30 L; code 1.2996
    v_liver_vi <- fixed(0.5004); label("Liver vascular and interstitial space volume (L)") # Table S1 Vliv,vi = 0.500 L; code 0.5004
    v_lung <- fixed(0.500); label("Lung volume (L)") # Table S1 Vlun = 0.500 L
    v_muscle <- fixed(29.0); label("Muscle volume (L)") # Table S1 Vmus = 29.0 L
    v_skin <- fixed(3.30); label("Skin volume (L)") # Table S1 Vski = 3.30 L
    v_spleen <- fixed(0.150); label("Spleen volume (L)") # Table S1 Vspl = 0.150 L

    # ------------------------------------------------------------------
    # Tissue blood flows (L/h) and GFR (L/h) -- Table S1 (ICRP 2002;
    # Benjamin et al. 2015)
    # ------------------------------------------------------------------
    q_adipose <- fixed(19.5); label("Adipose blood flow (L/h)") # Table S1 Qadi = 19.5 L/h
    q_bone <- fixed(19.5); label("Bone blood flow (L/h)") # Table S1 Qbon = 19.5 L/h
    q_brain <- fixed(46.8); label("Brain blood flow (L/h)") # Table S1 Qbra = 46.8 L/h
    q_gut <- fixed(54.6); label("Gut tissue blood flow (L/h)") # Table S1 Qgut = 54.6 L/h
    q_heart <- fixed(15.6); label("Heart blood flow (L/h)") # Table S1 Qhea = 15.6 L/h
    q_kidney <- fixed(74.1); label("Kidney blood flow (L/h)") # Table S1 Qkid = 74.1 L/h
    q_liver <- fixed(99.45); label("Total hepatic blood flow (L/h)") # Table S1 Qliv = 99.5 L/h; code 99.45
    q_muscle <- fixed(66.3); label("Muscle blood flow (L/h)") # Table S1 Qmus = 66.3 L/h
    q_skin <- fixed(19.5); label("Skin blood flow (L/h)") # Table S1 Qski = 19.5 L/h
    q_spleen <- fixed(11.7); label("Spleen blood flow (L/h)") # Table S1 Qspl = 11.7 L/h
    gfr <- fixed(6.57); label("Glomerular filtration rate (L/h)") # Table S1 GFR = 6.57 L/h

    # ------------------------------------------------------------------
    # Physicochemical and binding properties of retrorsine -- Table S1
    # ------------------------------------------------------------------
    bpr <- fixed(1.08); label("Blood-to-plasma ratio of retrorsine (unitless)") # Table S1 BP = 1.08 (Haas et al. 2019)
    fu_plasma <- fixed(0.600); label("Fraction unbound of retrorsine in plasma (fraction)") # Table S1 fu,p = 0.600 (Haas et al. 2019)
    fu_liver_c <- fixed(0.600); label("Fraction unbound of retrorsine in liver cellular space (fraction)") # Table S1 fu,liv,c = 0.600 (assumed equal to fu,p)
    fu_gut <- fixed(0.600); label("Fraction unbound of retrorsine in gut tissue (fraction)") # Table S1 fu,gut = 0.600 (assumed equal to fu,p)
    fn_liver_int <- fixed(0.7761546); label("Fraction neutral of retrorsine in liver interstitium (fraction)") # Table S1 fn,liv,int = 0.776; code fnpla = 0.7761546 (pH 7.4)
    fn_liver_c <- fixed(0.5798998); label("Fraction neutral of retrorsine in liver cellular space (fraction)") # Code fnliv = 0.5798998 (Rodgers-Rowland pH 7.0; Table S1 prints 0.701 for pH 7.23)

    # ------------------------------------------------------------------
    # Tissue-to-plasma partition coefficients of retrorsine -- Table S1
    # (Rodgers and Rowland 2006; Schweinoch 2014 Eq. S9)
    # ------------------------------------------------------------------
    lkp_adipose <- fixed(log(0.2215767)); label("Adipose-to-plasma partition coefficient (unitless)") # Table S1 Kadi = 0.222; code 0.2215767
    lkp_bone <- fixed(log(0.6245532)); label("Bone-to-plasma partition coefficient (unitless)") # Table S1 Kbon = 0.625; code 0.6245532
    lkp_brain <- fixed(log(1.0421340)); label("Brain-to-plasma partition coefficient (unitless)") # Table S1 Kbra = 1.04; code 1.0421340
    lkp_gut <- fixed(log(0.9867256)); label("Gut-to-plasma partition coefficient (unitless)") # Table S1 Kgut = 0.987; code 0.9867256
    lkp_heart <- fixed(log(1.0229125)); label("Heart-to-plasma partition coefficient (unitless)") # Table S1 Khea = 1.02; code 1.0229125
    lkp_kidney <- fixed(log(1.0486754)); label("Kidney-to-plasma partition coefficient (unitless)") # Table S1 Kkid = 1.05; code 1.0486754
    lkp_lung <- fixed(log(1.1137061)); label("Lung-to-plasma partition coefficient (unitless)") # Table S1 Klun = 1.11; code 1.1137061
    lkp_muscle <- fixed(log(1.0242268)); label("Muscle-to-plasma partition coefficient (unitless)") # Table S1 Kmus = 1.02; code 1.0242268
    lkp_skin <- fixed(log(1.0147306)); label("Skin-to-plasma partition coefficient (unitless)") # Table S1 Kski = 1.01; code 1.0147306
    lkp_spleen <- fixed(log(1.0483549)); label("Spleen-to-plasma partition coefficient (unitless)") # Table S1 Kspl = 1.05; code 1.0483549
    kp_liver_vas_vi <- fixed(1.0454039); label("Liver vascular-to-lumped vascular/interstitial partition coefficient (unitless)") # Table S1 Kliv,vas:vi = 1.05; code Kvasvi = 1.0454039
    kp_liver_intu_vi <- fixed(0.3484680); label("Liver unbound interstitial-to-lumped vascular/interstitial partition coefficient (unitless)") # Table S1 Kliv,int,u:vi = 0.348; code Kintuvi = 0.3484680

    # ------------------------------------------------------------------
    # Liver transport and metabolism of retrorsine -- Table 1 & Table S1
    # Per-kg-liver values from DrugDatabase.R (converted from Table S1
    # mL/min/g liver and nmol/min/g liver assuming 1 kg/L liver density)
    # ------------------------------------------------------------------
    ps_diff_kg <- 7.46; label("Passive sinusoidal influx diffusion flow rate per kg liver (L/h/kg)") # Table S1 PSdiff = 0.124 mL/min/g liver; code PSdiff_perkgliver = 7.46 L/h/kg (from Table 1 MCMC lambda_4C)
    cl_act_in_kg <- 61.4; label("Active sinusoidal uptake clearance per kg liver (L/h/kg)") # Table S1 CLact,in = 1.02 mL/min/g liver; code CLactin_perkgliver = 61.4 L/h/kg (from Table 1 MCMC lambda_37C)
    cl_act_ef <- fixed(0); label("Active sinusoidal efflux clearance; assumed negligible (L/h)") # Table S1 CLact,ef = 0 (assumed negligible)
    cl_bile <- fixed(0); label("Biliary excretion clearance; assumed negligible (L/h)") # Table S1 CLbile = 0 (assumed negligible)
    km_ret <- 25.5; label("Michaelis-Menten constant for retrorsine liver and gut metabolism (umol/L)") # Table 1 & Table S1 KM,liv = KM,gut = 25.5 uM [95% CI 7.55, 98.6]
    vmax_liv_kg <- 1570; label("Maximum hepatic metabolic reaction velocity per kg liver (umol/h/kg)") # Table 1 & Table S1 Vmax,liv = 26.2 nmol/min/g liver [7.01, 289]; code Vmax_perkgliver = 1.57e-3 mol/h/kg
    kcat_3a4_liver <- fixed(5.59); label("Hepatic CYP3A4 catalytic rate constant (1/min)") # Table S1 kcatCYP3A,liv = 5.59 1/min; converted to 1/h (* 60) in model()
    fm_cyp3a4 <- fixed(0.527); label("Fraction of retrorsine metabolized by CYP3A4 (fraction)") # Table S1 fm,CYP3A4 = 0.527 (derived from Ruan et al. 2014)

    # ------------------------------------------------------------------
    # Intestinal metabolism and oral absorption of retrorsine -- Table S1
    # ------------------------------------------------------------------
    f_gut_small_intestine_intracellular <- fixed(0.5619823); label("Volume fraction of gut tissue that is small intestine intracellular (fraction)") # Table S1 Fsi = 0.562; code 0.882*(0.72/(0.72+0.41)) = 0.5619823
    kcat_3a4_gut <- fixed(13.0); label("Intestinal CYP3A4 catalytic rate constant (1/min)") # Table S1 kcatCYP3A,gut = 13.0 1/min; converted to 1/h (* 60) in model()
    fa_ret <- fixed(0.7829829); label("Intestinal fraction of retrorsine absorbed (fraction)") # Table S1 Fa = 0.783 (Lehmann et al. 2023); code 0.7829829
    lka <- fixed(log(0.9097448)); label("Intestinal absorption rate constant of retrorsine (1/h)") # Table S1 ka = 0.910 1/h (Lehmann et al. 2023); code 0.9097448

    # ------------------------------------------------------------------
    # CYP3A4 turnover and rifampicin interaction -- Table S1 & Fig. S3
    # ------------------------------------------------------------------
    kdeg_3a4_liver <- fixed(0.0192541); label("Hepatic CYP3A4 degradation rate constant (1/h)") # Table S1 kdeg = 0.0193 1/h (t1/2 = 36 h); code log(2)/36 = 0.0192541
    kdeg_3a4_gut <- fixed(0.0301368); label("Intestinal CYP3A4 degradation rate constant (1/h)") # Fig. S3 gut t1/2 = 23 h; code kdeggut = log(2)/23 = 0.0301368
    c_cyp3a4_0_liver <- fixed(6.48); label("Baseline CYP3A4 concentration in liver cellular space (umol/L)") # Table S1 CYP3A4_0,liv = 8.42 umol (= 6.48 * 1.2996 L); code cCYP3A40 = 6.48 uM
    c_cyp3a4_0_gut <- fixed(0.356); label("Baseline CYP3A4 concentration in gut tissue (umol/L)") # Table S1 CYP3A4_0,gut = 0.363 umol (= 0.356 * 1.02 L); code cCYP3A40gut = 0.356 uM
    ec50_rif <- fixed(0.34); label("Rifampicin concentration at half-maximal CYP3A4 induction (umol/L)") # Table S1 EC50 = 0.34 umol/L (Hanke et al. 2018)
    emax_3a4 <- fixed(9.00); label("Maximal CYP3A4 induction effect of rifampicin (unitless)") # Table S1 Emax = 9.00 (Hanke et al. 2018)
    ki_rif <- fixed(18.5); label("Rifampicin competitive inhibition constant Ki on CYP3A4 (umol/L)") # Table S1 Ki = 18.5 umol/L (Hanke et al. 2018; Kajosaari et al. 2005)

    # ------------------------------------------------------------------
    # Rifampicin 2-compartment liver and gut submodels -- Table S2
    # (MCMC posterior modes fitted to OSP PBPK profiles; full precision
    # from ParameterVector.R)
    # ------------------------------------------------------------------
    ka_rif_liver <- 0.3565737; label("Rifampicin absorption rate constant for liver cellular model (1/h)") # Table S2 kdepot,liv,c = 0.357 [0.352, 0.361]; code 0.3565737
    k12_rif_liver <- 0.2785765; label("Rifampicin central-to-peripheral rate constant for liver cellular model (1/h)") # Table S2 k12,liv,c = 0.279 [0.269, 0.288]; code 0.2785765
    k21_rif_liver <- 0.1550562; label("Rifampicin peripheral-to-central rate constant for liver cellular model (1/h)") # Table S2 k21,liv,c = 0.155 [0.146, 0.164]; code 0.1550562
    ke_rif_liver <- 0.5483147; label("Rifampicin elimination rate constant for liver cellular model (1/h)") # Table S2 ke,liv,c = 0.548 [0.545, 0.551]; code 0.5483147
    ka_rif_gut <- 0.1870029; label("Rifampicin absorption rate constant for gut tissue model (1/h)") # Table S2 kdepot,gut = 0.187 [0.182, 0.192]; code 0.1870029
    k12_rif_gut <- 0.7159209; label("Rifampicin central-to-peripheral rate constant for gut tissue model (1/h)") # Table S2 k12,gut = 0.716 [0.620, 0.796]; code 0.7159209
    k21_rif_gut <- 0.02581702; label("Rifampicin peripheral-to-central rate constant for gut tissue model (1/h)") # Table S2 k21,gut = 0.0258 [0.0224, 0.0298]; code 0.02581702
    ke_rif_gut <- 5.765528; label("Rifampicin elimination rate constant for gut tissue model (1/h)") # Table S2 ke,gut = 5.77 [5.68, 5.84]; code 5.765528
  })

  model({
    # ------------------------------------------------------------------
    # 1. Derived physiological, partitioning, and clearance quantities
    # ------------------------------------------------------------------
    v_blood <- v_venous + v_arterial
    q_cardiac <- q_adipose + q_bone + q_brain + q_heart + q_kidney + q_liver + q_muscle + q_skin
    q_liv_art <- q_liver - q_spleen - q_gut

    ka <- exp(lka)
    kp_adipose <- exp(lkp_adipose)
    kp_bone <- exp(lkp_bone)
    kp_brain <- exp(lkp_brain)
    kp_gut <- exp(lkp_gut)
    kp_heart <- exp(lkp_heart)
    kp_kidney <- exp(lkp_kidney)
    kp_lung <- exp(lkp_lung)
    kp_muscle <- exp(lkp_muscle)
    kp_skin <- exp(lkp_skin)
    kp_spleen <- exp(lkp_spleen)

    # Whole-organ liver transport (L/h) and metabolism (umol/h) scaled by
    # total liver volume v_liver (1.80 L, 1 kg/L density; ParameterVector.R)
    ps_diff <- ps_diff_kg * v_liver
    cl_act_in <- cl_act_in_kg * v_liver
    vmax_liv <- vmax_liv_kg * v_liver
    # Gut non-CYP3A4 Vmax = 0.1 * vmax_liv (MAIN_InteractionModel.R)
    vmax_gut <- vmax_liv / 10

    # Baseline CYP3A4 amounts (umol) in liver cellular space and gut tissue
    cyp3a4_0_liver <- c_cyp3a4_0_liver * v_liver_intracellular
    cyp3a4_0_gut <- c_cyp3a4_0_gut * v_gut
    enzyme_3a4_liver(0) <- cyp3a4_0_liver
    enzyme_3a4_gut(0) <- cyp3a4_0_gut

    # ------------------------------------------------------------------
    # 2. Tissue concentrations and metabolic/transport fluxes (umol/h)
    # ------------------------------------------------------------------
    c_art <- arterial / v_arterial
    c_ven <- venous / v_venous
    c_liv_vi <- liver_vi / v_liver_vi
    c_liv_c <- liver_c / v_liver_intracellular
    c_gut_total <- gut / v_gut
    c_rif_liv <- central_rif_liver / v_liver_intracellular
    c_rif_gut <- central_rif_gut / v_gut

    # Liver sinusoidal uptake and passive diffusion fluxes (Eqs. S9-S10)
    flux_liv_in <- (cl_act_in + ps_diff) * kp_liver_intu_vi * c_liv_vi
    flux_liv_out <- (cl_act_ef + ps_diff * (fn_liver_c / fn_liver_int)) * fu_liver_c * c_liv_c
    flux_liv_bile <- cl_bile * fu_liver_c * c_liv_c

    # Convert CYP3A4 kcat from 1/min (Table S1) to 1/h (model time unit)
    kcat_3a4_liver_h <- kcat_3a4_liver * 60
    kcat_3a4_gut_h <- kcat_3a4_gut * 60

    # Hepatic CYP3A4 and non-CYP3A4 metabolic fluxes (Eq. S10)
    flux_met_liv_non3a4 <- (1 - fm_cyp3a4) *
      (vmax_liv / (km_ret + fu_liver_c * c_liv_c)) * fu_liver_c * c_liv_c
    flux_met_liv_3a4 <- fm_cyp3a4 *
      (kcat_3a4_liver_h * enzyme_3a4_liver / (km_ret * (1 + c_rif_liv / ki_rif) + fu_liver_c * c_liv_c)) *
      fu_liver_c * c_liv_c

    # Intestinal CYP3A4 and non-CYP3A4 metabolic fluxes (Eq. S8)
    flux_met_gut_non3a4 <- f_gut_small_intestine_intracellular * (1 - fm_cyp3a4) *
      (vmax_gut / (km_ret + fu_gut * c_gut_total)) * fu_gut * c_gut_total
    flux_met_gut_3a4 <- f_gut_small_intestine_intracellular * fm_cyp3a4 *
      (kcat_3a4_gut_h * enzyme_3a4_gut / (km_ret * (1 + c_rif_gut / ki_rif) + fu_gut * c_gut_total)) *
      fu_gut * c_gut_total

    # Renal filtration flux (Eqs. S6-S7)
    flux_renal <- fu_plasma * gfr * (kidney / v_kidney)

    # ------------------------------------------------------------------
    # 3. Retrorsine whole-body PBTK ODEs (Supplementary Eqs. S1-S10)
    # ------------------------------------------------------------------
    d/dt(gut_lumen) <- -ka * fa_ret * gut_lumen # Eq. S1

    d/dt(venous) <- q_adipose * adipose / (v_adipose * kp_adipose) +
      q_bone * bone / (v_bone * kp_bone) +
      q_brain * brain / (v_brain * kp_brain) +
      q_heart * heart / (v_heart * kp_heart) +
      q_kidney * kidney / (v_kidney * kp_kidney) +
      q_liver * kp_liver_vas_vi * c_liv_vi +
      q_muscle * muscle / (v_muscle * kp_muscle) +
      q_skin * skin / (v_skin * kp_skin) -
      q_cardiac * c_ven # Eq. S2

    d/dt(arterial) <- q_cardiac * (lung / (v_lung * kp_lung) - c_art) # Eq. S3
    d/dt(lung) <- q_cardiac * (c_ven - lung / (v_lung * kp_lung)) # Eq. S4
    d/dt(adipose) <- q_adipose * (c_art - adipose / (v_adipose * kp_adipose)) # Eq. S5
    d/dt(bone) <- q_bone * (c_art - bone / (v_bone * kp_bone)) # Eq. S5
    d/dt(brain) <- q_brain * (c_art - brain / (v_brain * kp_brain)) # Eq. S5
    d/dt(heart) <- q_heart * (c_art - heart / (v_heart * kp_heart)) # Eq. S5
    d/dt(muscle) <- q_muscle * (c_art - muscle / (v_muscle * kp_muscle)) # Eq. S5
    d/dt(skin) <- q_skin * (c_art - skin / (v_skin * kp_skin)) # Eq. S5
    d/dt(spleen) <- q_spleen * (c_art - spleen / (v_spleen * kp_spleen)) # Eq. S5
    d/dt(kidney) <- q_kidney * (c_art - kidney / (v_kidney * kp_kidney)) - flux_renal # Eq. S6
    d/dt(urine) <- flux_renal # Eq. S7

    d/dt(gut) <- ka * fa_ret * gut_lumen +
      q_gut * (c_art - gut / (v_gut * kp_gut)) -
      flux_met_gut_non3a4 - flux_met_gut_3a4 # Eq. S8

    d/dt(liver_vi) <- q_liv_art * c_art +
      q_spleen * spleen / (v_spleen * kp_spleen) +
      q_gut * gut / (v_gut * kp_gut) -
      q_liver * kp_liver_vas_vi * c_liv_vi -
      flux_liv_in + flux_liv_out # Eq. S9

    d/dt(liver_c) <- flux_liv_in - flux_liv_out - flux_liv_bile -
      flux_met_liv_non3a4 - flux_met_liv_3a4 # Eq. S10

    # Cumulative metabolite formation states (MAIN_InteractionModel.R, Fig. 3b-c)
    d/dt(met_liver_cyp3a4) <- flux_met_liv_3a4
    d/dt(met_liver_noncyp3a4) <- flux_met_liv_non3a4
    d/dt(met_gut_cyp3a4) <- flux_met_gut_3a4
    d/dt(met_gut_noncyp3a4) <- flux_met_gut_non3a4

    # ------------------------------------------------------------------
    # 4. CYP3A4 enzyme turnover with rifampicin induction (Eqs. S11-S12)
    # ------------------------------------------------------------------
    d/dt(enzyme_3a4_liver) <- kdeg_3a4_liver * cyp3a4_0_liver *
      (1 + emax_3a4 * c_rif_liv / (ec50_rif + c_rif_liv)) -
      kdeg_3a4_liver * enzyme_3a4_liver # Eq. S11

    d/dt(enzyme_3a4_gut) <- kdeg_3a4_gut * cyp3a4_0_gut *
      (1 + emax_3a4 * c_rif_gut / (ec50_rif + c_rif_gut)) -
      kdeg_3a4_gut * enzyme_3a4_gut # Eq. S12

    # ------------------------------------------------------------------
    # 5. Rifampicin 2-compartment hepatic and intestinal submodels
    #    (Supplementary Eqs. S13-S15)
    # ------------------------------------------------------------------
    d/dt(depot_rif_liver) <- -ka_rif_liver * depot_rif_liver # Eq. S13 (liv,c)
    d/dt(central_rif_liver) <- ka_rif_liver * depot_rif_liver +
      k21_rif_liver * peripheral1_rif_liver -
      (k12_rif_liver + ke_rif_liver) * central_rif_liver # Eq. S14 (liv,c)
    d/dt(peripheral1_rif_liver) <- k12_rif_liver * central_rif_liver -
      k21_rif_liver * peripheral1_rif_liver # Eq. S15 (liv,c)

    d/dt(depot_rif_gut) <- -ka_rif_gut * depot_rif_gut # Eq. S13 (gut)
    d/dt(central_rif_gut) <- ka_rif_gut * depot_rif_gut +
      k21_rif_gut * peripheral1_rif_gut -
      (k12_rif_gut + ke_rif_gut) * central_rif_gut # Eq. S14 (gut)
    d/dt(peripheral1_rif_gut) <- k12_rif_gut * central_rif_gut -
      k21_rif_gut * peripheral1_rif_gut # Eq. S15 (gut)

    # ------------------------------------------------------------------
    # 6. Observations (umol/L): plasma retrorsine (Cc), liver cellular
    #    retrorsine, gut retrorsine, and intracellular rifampicin
    #    concentrations; deterministic model (no residual error published).
    # ------------------------------------------------------------------
    Cc <- (venous + arterial) / (v_blood * bpr)
    C_liver_c <- c_liv_c
    C_gut <- c_gut_total
    C_rif_liver <- c_rif_liv
    C_rif_gut <- c_rif_gut
    cyp3a4_fold_liver <- enzyme_3a4_liver / cyp3a4_0_liver
    cyp3a4_fold_gut <- enzyme_3a4_gut / cyp3a4_0_gut
  })
}
