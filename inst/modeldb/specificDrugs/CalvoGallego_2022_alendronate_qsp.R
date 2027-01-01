CalvoGallego_2022_alendronate_qsp <- function() {
  description <- paste(
    "QSP. Mechanistic PK-PD bone cell population model (BCPM) of alendronate",
    "for postmenopausal osteoporosis (PMO) predicting site-specific bone",
    "density gain (BDG) at the lumbar spine (default, fbm = 15%) and hip",
    "(site_hip = 1, fbm = 25%). Combines a three-compartment parallel",
    "alendronate PK model (oral depot, central plasma, non-calcified tissues",
    "peripheral1, bone compartment split into saturable active and buried",
    "inactive subcompartments, and renal urine excretion) with an 8-state",
    "mechanistic bone remodelling, mineralization, and microdamage model",
    "(osteoblast precursors, active osteoblasts, osteoclast precursors, active",
    "osteoclasts, bone matrix volume fraction, mineral volume fraction,",
    "microstructural damage, and osteocytes) plus closed-form quasi-steady-",
    "state RANK-RANKL-OPG, Wnt-sclerostin-LRP5/6, PTH-NO, TGF-beta, and",
    "uniaxial mechanobiological feedback. Supports both oral (dose to depot)",
    "and IV (dose to central) administration. Deterministic model fitted to",
    "published clinical mean curves (PK-PD1); no IIV or residual error."
  )
  reference <- paste(
    "Calvo-Gallego JL, Pivonka P, Ruiz-Lozano R, Martinez-Reina J.",
    "Mechanistic PK-PD model of alendronate treatment of postmenopausal",
    "osteoporosis predicts bone site-specific response.",
    "Front Bioeng Biotechnol. 2022;10:940620.",
    "doi:10.3389/fbioe.2022.940620. PMID:36061434. PMCID:PMC9428150.",
    "Structure and fixed constants follow the authors' published MATLAB code",
    "(Supplementary Material 2, BCPM_alendronate) and Supplementary Table S1."
  )
  vignette <- "CalvoGallego_2022_alendronate"
  paper_specific_parameters <- c(
    "lf_ale_sat",
    "fbm_avg",
    "site_hip",
    "t_pmo_onset",
    "d_obu",
    "d_obp",
    "d_ocu",
    "d_ocp",
    "a_oca",
    "obu_const",
    "ocu_const",
    "obp_sat",
    "obp_norm",
    "tgfb_norm",
    "k_res_nom",
    "k_form_ratio",
    "ratio_ocy_bone_matrix",
    "oca_ref_tgfb",
    "mcsf_conc",
    "deg_pth",
    "deg_no",
    "no_max",
    "aa_no_eq",
    "coef_additive_no_pth",
    "coef_synergy_no_pth",
    "n_rank_ocp",
    "k_rank_rankl",
    "deg_opg",
    "opg_max",
    "k_opg_rankl",
    "n_rankl_obp_max",
    "deg_rankl",
    "deg_scl_0",
    "scl_max",
    "deg_scl_lrp5",
    "wnt_conc",
    "lrp5_per_cell",
    "t50_pmo",
    "f_mech_homeostatic",
    "poisson_ratio_bone",
    "xkappa_min",
    "c3_dam",
    "pow_strain_dam",
    "n_cycles",
    "dam50",
    "sf_dam_min",
    "c1_fatig",
    "stress_homeostatic_ls",
    "stress_homeostatic_hip",
    "fbm0_ls",
    "fbm0_hip",
    "obp0_ls",
    "obp0_hip",
    "oba0_ls",
    "oba0_hip",
    "ocp0_ls",
    "ocp0_hip",
    "oca0_ls",
    "oca0_hip",
    "vmin0_ls",
    "vmin0_hip",
    "dam0_ls",
    "dam0_hip",
    "ocy0_ls",
    "ocy0_hip",
    "sf_tgfb_release",
    "sed_homeostatic",
    "sf_dam_max"
  )

  dosing <- c("depot", "central")
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "alendronate",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "alendronate",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "alendronate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    bone = list(
      analyte = "alendronate",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    urine = list(
      analyte = "alendronate",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    ob_pre = list(
      analyte = "osteoblast precursor cells (Obp)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    ob_act = list(
      analyte = "active osteoblasts (Oba)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    oc_pre = list(
      analyte = "osteoclast precursor cells (Ocp)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    oc_act = list(
      analyte = "active osteoclasts (Oca)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    fbm = list(
      analyte = "bone matrix volume fraction (f_bm)",
      units = "%",
      specimen = "tissue",
      verified = TRUE
    ),
    v_min = list(
      analyte = "bone matrix mineral volume fraction (v_m)",
      units = "fraction",
      specimen = "tissue",
      verified = TRUE
    ),
    dam = list(
      analyte = "bone microstructural damage (d)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    ocy = list(
      analyte = "osteocytes (Ot / OCY)",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # Bone cell population, mineralization, and microdamage states from the
  # mechanistic BCPM (Martin 2019; Martinez-Reina 2021; Calvo-Gallego 2022).
  paper_specific_compartments <- c(
    "ob_pre",
    "ob_act",
    "oc_pre",
    "oc_act",
    "fbm",
    "v_min",
    "dam",
    "ocy"
  )

  population <- list(
    species = "human",
    n_studies = 4L,
    weight_median = "60 kg (ICRP 89 adult female reference bone volume 2.23e-3 m^3)",
    disease_state = paste(
      "Healthy volunteers (short-term PK) and postmenopausal women with",
      "osteoporosis (long-term urinary excretion and 2-year BMD; average 19",
      "years post-menopause)"
    ),
    dose_range = paste(
      "Oral 70 mg single dose or once weekly, oral 10 mg once daily, and IV",
      "7.5 mg infused over 12 h daily for 4 days (30 mg total)"
    ),
    notes = paste(
      "Deterministic model jointly fitted to published arm-mean clinical curves",
      "from Chae et al. (2014; 70 mg oral plasma), Kang et al. (2006; 70 mg",
      "oral short-term urine), Khan et al. (1997; 30 mg IV long-term urine),",
      "and Rizzoli et al. (2002; 70 mg weekly and 10 mg daily 2-year lumbar",
      "spine and hip BDG). Pooled subject count is not reported in the paper."
    )
  )

  ini({
    # =====================================================================
    # Fitted PK-PD1 parameters (10 estimated via genetic algorithm;
    # Table 2, Supplementary Table S1, and fu_modelparameters.m lines 95-104)
    # =====================================================================
    lka <- log(16.33)
    label("Oral absorption rate constant from gut to central, k_CC (1/day)") # Table 2 PK-PD1 k_CC = 16.33 1/day; fu_modelparameters.m(80)
    lkel <- log(14.80)
    label("Renal elimination rate constant from central to urine, k_el,urine (1/day)") # Table 2 PK-PD1 k_el,urine = 14.80 1/day; fu_modelparameters.m(76)
    lk12 <- log(6.81)
    label("Transfer rate constant from central to non-calcified tissues, k_NCT (1/day)") # Table 2 PK-PD1 k_NCT = 6.81 1/day; fu_modelparameters.m(77)
    lk21 <- log(0.049)
    label("Return rate constant from non-calcified tissues to central, k_el,NCT (1/day)") # Table 2 PK-PD1 k_el,NCT = 4.90e-2 1/day; fu_modelparameters.m(78)
    lk13 <- log(7.39)
    label("Uptake rate constant from central to bone compartment, k_BC (1/day)") # Table 2 PK-PD1 k_BC = 7.39 1/day; fu_modelparameters.m(79)
    lvc <- log(3.84)
    label("Central compartment volume of distribution, V_c (L)") # Table 2 PK-PD1 V_c = 3.84 L; fu_modelparameters.m(82)
    lfdepot <- log(0.00536)
    label("Oral bioavailability of alendronate, F (fraction)") # Table 2 PK-PD1 F = 5.36e-3; fu_modelparameters.m(81)
    lslope_ale_apop <- log(0.039926)
    label("Alendronate osteoclast apoptosis potency, Pi_act^Ale; 12.98 day/mM divided by MW 325.12 (day*m^3/mg)") # fu_modelparameters.m(83) = 0.039926; Table 2 = 12.98 day/mM
    lslope_inhibition_ale_res <- log(0.044023)
    label("Alendronate osteoclast resorption inhibition potency, Pi_rep^Ale; 14.31 day/mM divided by MW 325.12 (day*m^3/mg)") # fu_modelparameters.m(84) = 0.044023; Table 2 = 14.31 day/mM
    lf_ale_sat <- log(0.0772)
    label("Reference saturation capacity of active bone subcompartment at f_bm0 = 5%, f (mg)") # Table 2 PK-PD1 f = 7.72e-2; fu_modelparameters.m(85) = 0.0772

    # =====================================================================
    # Fixed bone-compartment scaling & simulation control constants
    # =====================================================================
    v_bone <- fixed(0.00223)
    label("Total skeletal bone tissue volume for 60 kg adult female, V_Bone (m^3)") # Section 2.2 Eq. 16 = 2.23e-3 m^3; fu_bonecelldynamics_wSclAb.m Vbone
    fbm_avg <- fixed(0.772)
    label("Mean skeletal bone matrix volume fraction, fbmprom (fraction)") # fu_bonecelldynamics_wSclAb.m fbmprom = 0.772 (paper text states 43.7%; see vignette)
    site_hip <- fixed(0)
    label("Anatomical bone site switch: 0 = lumbar spine (15% f_bm), 1 = hip (25% f_bm) (unitless)") # Main_bone_model.m control fbm_t0 = 15 (default) or 25
    t_pmo_onset <- fixed(182.5002)
    label("Time of postmenopausal osteoporosis onset, 0.5*12*30.4167 (day)") # Main_bone_model.m TimeInterval_1 = 0.5*12*30.4167 days

    # =====================================================================
    # Fixed osteoblast & osteoclast cell kinetics (Supp Table S1; fu_modelparameters.m 1-7, 26, 40)
    # =====================================================================
    d_obu <- fixed(0.166)
    label("Uncommitted osteoblast differentiation rate, D_OBu; code uses 0.5*D_OBu = 0.083 (1/day)") # fu_modelparameters.m(1) = 0.166; Supp Table S1 D_Obu = 0.083 1/day
    d_obp <- fixed(0.185)
    label("Osteoblast precursor differentiation rate, D_OBp (1/day)") # fu_modelparameters.m(2) = 0.185; Supp Table S1 D_Obp = 0.185 1/day
    kdeath_oba <- fixed(0.212)
    label("Active osteoblast clearance rate (apoptosis + osteocyte embedding), Delta_Oba (1/day)") # fu_modelparameters.m(3)+(4) = 0.212*0.9 + 0.212*0.1; Supp Table S1 = 0.212 1/day
    d_ocu <- fixed(0.0219)
    label("Uncommitted osteoclast differentiation rate, D_OCu; multiplied by Pi_MCSF = 0.5 (1/day)") # fu_modelparameters.m(5) = 0.0219; Supp Table S1 D_Ocu = 0.011 1/day
    d_ocp <- fixed(0.01958)
    label("Osteoclast precursor differentiation rate, D_OCp (1/day)") # fu_modelparameters.m(6) = 0.01958; Supp Table S1 D_Ocp = 0.0196 1/day
    a_oca <- fixed(10.0)
    label("Nominal active osteoclast apoptosis rate, A_OCa (1/day)") # fu_modelparameters.m(7) = 10.0; Supp Table S1 A_Oca = 10.0 1/day
    obu_const <- fixed(0.01)
    label("Constant uncommitted osteoblast pool, OBu (pM)") # Main_bone_model.m OBu_t0 = 1.0e-2; Supp Table S1 = 0.01 pM
    ocu_const <- fixed(0.01)
    label("Constant uncommitted osteoclast pool, OCu (pM)") # Main_bone_model.m OCu_t0 = 1.0e-2; Supp Table S1 = 0.01 pM
    frac_prolif_obp <- fixed(0.5)
    label("Proliferation-to-differentiation split of osteoblast precursors (fraction)") # fu_bonecelldynamics_wSclAb.m frac_prolifOBp_vs_differOBu = 0.5 (Buenzli 2012)
    obp_sat <- fixed(0.005)
    label("Saturation concentration of osteoblast precursors, Obp_sat (pM)") # fu_bonecelldynamics_wSclAb.m OBp_sat = 0.005; Supp Table S1 = 0.005 pM
    obp_norm <- fixed(0.001)
    label("Reference normal osteoblast precursor concentration (pM)") # fu_bonecelldynamics_wSclAb.m OBpNormal = 0.001 (Buenzli 2012)
    tgfb_norm <- fixed(0.0001)
    label("Reference normal TGF-beta concentration (pM)") # fu_bonecelldynamics_wSclAb.m TGFbNormal = 0.0001 (Buenzli 2012)
    k_res_nom <- fixed(2500.0)
    label("Nominal bone resorption rate per active osteoclast, k_res,nom (%/day/pM)") # fu_modelparameters.m(26) = 2500.0; Supp Table S1 = 2500 %/(pM*day)
    k_form_ratio <- fixed(0.02)
    label("Ratio of bone formation rate k_form to nominal resorption rate k_res,nom (unitless)") # Main_bone_model.m Kresformratio = 0.02 -> K_form = 50 %/(pM*day)
    ratio_ocy_bone_matrix <- fixed(4.14138e-4)
    label("Osteocyte density per percent bone matrix fraction, eta (pM/%)") # fu_modelparameters.m(40) = 4.14138e-4; Supp Table S1

    # =====================================================================
    # Fixed TGF-beta, MCSF, PTH, and NO pathway constants
    # =====================================================================
    sf_tgfb_release <- fixed(1.0)
    label("TGF-beta release-to-degradation scaling factor, alpha_TGFb*k_res/D_TGFb (unitless)") # fu_modelparameters.m(27) = 1.0; Supp Table S1
    kd_tgfb_act <- fixed(5.632788096754291e-4)
    label("TGF-beta activation dissociation constant, K_TGFb,act (pM)") # fu_modelparameters.m(8); Supp Table S1 = 5.633e-4 pM
    kd_tgfb_rep <- fixed(1.754260518210943e-4)
    label("TGF-beta repression dissociation constant, K_TGFb,rep (pM)") # fu_modelparameters.m(9); Supp Table S1 = 1.754e-4 pM
    oca_ref_tgfb <- fixed(1.0e-4)
    label("Reference osteoclast concentration for OBu TGF-beta activation (pM)") # fu_TGFbe.m OCa_t0 = 1.0e-4
    mcsf_conc <- fixed(0.001)
    label("Constant M-CSF concentration (pM)") # fu_bonecelldynamics_wSclAb.m MCSF = 0.001
    kd_mcsf_act <- fixed(0.001)
    label("M-CSF activation dissociation constant (pM)") # fu_modelparameters.m(14) = 1.0e-3
    kprod_pth <- fixed(250.0)
    label("Systemic PTH synthesis rate, beta_PTH (pM/day)") # fu_modelparameters.m(19) = 250; Supp Table S1
    deg_pth <- fixed(86.0)
    label("Systemic PTH degradation rate, D_PTH (1/day)") # fu_modelparameters.m(18) = 86; Supp Table S1
    kd_pth_rep <- fixed(0.2225814277099542)
    label("PTH repression constant on OPG production, K_PTH,rep (pM)") # fu_modelparameters.m(11); Supp Table S1 = 0.223 pM
    kd_pth_act_no <- fixed(0.65)
    label("PTH activation constant in PTH-NO RANKL co-regulation, K_PTH,act (pM)") # fu_bi_NO_PTH.m KD_PTH_act = 0.65; Supp Table S1 = 0.65 pM
    kprod_no <- fixed(3440.0)
    label("Nitric oxide production rate per osteocyte, beta_NO,Ot (1/day)") # fu_modelparameters.m(36) = 3.44e3; Supp Table S1 = 3.44e3 pM NO/(pM cell*day)
    deg_no <- fixed(0.0021)
    label("Nitric oxide degradation rate, D_NO (1/day)") # fu_modelparameters.m(37) = 0.0021; Supp Table S1
    no_max <- fixed(2.0e8)
    label("Maximum saturating nitric oxide concentration, NO_max (pM)") # fu_bi_NO_PTH.m NO_max = 2e8; Supp Table S1
    aa_no_eq <- fixed(2.0)
    label("Ratio of equilibrium NO to K_NO,rep (unitless)") # fu_bi_NO_PTH.m aa = 2
    coef_additive_no_pth <- fixed(0.450454)
    label("Additive weight in PTH-NO RANKL co-regulation, lambda_s (unitless)") # fu_bi_NO_PTH.m coeff1 = 0.450454; Supp Table S1 = 0.45
    coef_synergy_no_pth <- fixed(0.900909)
    label("Synergistic weight in PTH-NO RANKL co-regulation, lambda_c (unitless)") # fu_bi_NO_PTH.m coeff2 = 0.900909; Supp Table S1 = 0.9

    # =====================================================================
    # Fixed RANK-RANKL-OPG competitive binding constants
    # =====================================================================
    kd_rankl_act <- fixed(16.7)
    label("RANKL activation constant for OCu differentiation, K_RANKL,act,Ocu (pM)") # fu_modelparameters.m(12) = 16.7; Ocp uses 0.2*16.7 = 3.34 pM
    n_rank_ocp <- fixed(4160.0)
    label("RANK receptor number per osteoclast precursor, N_RANK,OCp (unitless)") # fu_modelparameters.m(13) = 4.16e3 pM RANK/pM cell
    k_rank_rankl <- fixed(10.0)
    label("RANK-RANKL dissociation constant, K_RANK-RANKL (pM)") # fu_modelparameters.m(32) = 100/10
    kprod_opg <- fixed(1.624900337835679e8)
    label("OPG production rate per active osteoblast, beta_OPG (1/day)") # fu_modelparameters.m(20) pM OPG/(pM cell*day)
    deg_opg <- fixed(532608.6956521739)
    label("OPG degradation rate, D_OPG = 0.35/(2.3e-5/35) (1/day)") # fu_modelparameters.m(21) = 3.5e-1/(2.3e-5/35)
    opg_max <- fixed(131.4285714285714)
    label("Maximum saturating OPG concentration, OPG_max = 2e8*2.3e-5/35 (pM)") # fu_modelparameters.m(22) = 2e8*2.3e-5/35
    k_opg_rankl <- fixed(0.01511428571428571)
    label("OPG-RANKL dissociation constant, K_OPG-RANKL = 23000*2.3e-5/35 (pM)") # fu_modelparameters.m(33) = 23000*2.3e-5/35
    kprod_rankl_obp <- fixed(23600.0)
    label("RANKL production rate per osteoblast precursor, beta_RANKL,Obp (1/day)") # fu_modelparameters.m(23) = 2.36e4 pM RANKL/(pM cell*day)
    kprod_rankl_ocy <- fixed(5660.0)
    label("RANKL production rate per osteocyte, beta_RANKL,Ot (1/day)") # fu_modelparameters.m(44) = 5.66e3 pM RANKL/(pM cell*day)
    n_rankl_obp_max <- fixed(2.703476e6)
    label("Maximum RANKL molecules per reference osteoblast precursor, N_RANKL,max (unitless)") # fu_modelparameters.m(24) = 2.703476e6
    deg_rankl <- fixed(10.132471014805027)
    label("Degradation rate of free and bound RANKL, D_RANKL (1/day)") # fu_modelparameters.m(25),(30),(31) all equal 10.132471014805027

    # =====================================================================
    # Fixed Wnt-Sclerostin-LRP5/6 competitive binding constants
    # =====================================================================
    kprod_scl <- fixed(24000.0)
    label("Sclerostin production rate per osteocyte, beta_Scl,Ot (1/day)") # fu_modelparameters.m(34) = 2.4e4; Supp Table S1
    deg_scl_0 <- fixed(1.0)
    label("Pre-menopausal sclerostin degradation rate, D_Scl^0 (1/day)") # fu_modelparameters.m(41) = 1; Supp Table S1
    scl_max <- fixed(70.0)
    label("Maximum saturating sclerostin concentration, Scl_max (pM)") # fu_modelparameters.m(42) = 70; Supp Table S1
    deg_scl_lrp5 <- fixed(50.0)
    label("Sclerostin-LRP5/6 complex degradation rate, D_Scl-LRP5 (1/day)") # fu_modelparameters.m(43) = 50; Supp Table S1
    wnt_conc <- fixed(170.0)
    label("Constant extracellular Wnt concentration (pM)") # fu_modelparameters.m(39) = 170; Supp Table S1
    lrp5_per_cell <- fixed(5.0)
    label("LRP5/6 receptor number per osteoblast precursor, N_LRP5 (unitless)") # fu_WNT.m LRP5perCell = 5; Supp Table S1
    kd_wnt_lrp5 <- fixed(1000.0)
    label("Wnt-LRP5/6 dissociation constant, K_Wnt-LRP5 (pM)") # fu_WNT.m KD_WntLRP5 = 1000; Supp Table S1
    kd_scl_lrp5 <- fixed(10.0)
    label("Sclerostin-LRP5/6 dissociation constant, K_Scl-LRP5 (pM)") # fu_WNT.m KD_SclLRP5 = 10; Supp Table S1

    # =====================================================================
    # Fixed PMO disease-progression constants (Eq. 29; Supp Table S1; fu_modelparameters.m 57-60)
    # =====================================================================
    kprod_rankl_pmo_max <- fixed(8.0)
    label("Maximum PMO-induced RANKL production rate, P_RANKL^PMO,max (pM/day)") # fu_modelparameters.m(57) = 8; Supp Table S1
    time_constant_decay_pmo <- fixed(20.0)
    label("Characteristic decay time of sclerostin degradation in PMO, tau_PMO (year)") # fu_modelparameters.m(58) = 20 years; Supp Table S1
    hill_pmo <- fixed(0.800802)
    label("Shape factor of sigmoidal PMO RANKL increase, gamma (unitless)") # fu_modelparameters.m(59) = 0.800802; Supp Table S1 = 0.8
    t50_pmo <- fixed(300.0)
    label("Time to 50% of maximum PMO RANKL production, delta_PMO (day)") # fu_modelparameters.m(60) = 300 days; Supp Table S1

    # =====================================================================
    # Fixed mechanobiological, mineralization, and microdamage constants
    # =====================================================================
    f_mech_homeostatic <- fixed(0.95)
    label("Homeostatic level of mechanical regulation functions, omega (unitless)") # fu_modelparameters.m(61) = 0.95
    sed_homeostatic <- fixed(0.006652)
    label("Homeostatic bone matrix strain energy density, tau_eq (MPa)") # fu_modelparameters.m(62) = 6.652e-3 MPa
    hill_rep <- fixed(8.01559)
    label("Sigmoidicity of mechanical repression of sclerostin, gamma_rep (unitless)") # fu_modelparameters.m(63) = 8.01559; Supp Table S1 = 8
    hill_act <- fixed(7.0)
    label("Sigmoidicity of mechanical activation of NO, gamma_act (unitless)") # fu_modelparameters.m(64) = 7; Supp Table S1 = 7
    poisson_ratio_bone <- fixed(0.3)
    label("Poisson ratio of isotropic bone tissue, nu (unitless)") # fu_micromech_V3.m nu = 0.3
    xkappa_min <- fixed(0.007)
    label("Mineralization saturation rate constant, K (1/day)") # fu_modelparameters.m(50) = 0.007; Supp 1 Section 3.9
    v_min_max <- fixed(0.516)
    label("Maximum mineral volume fraction of bone matrix, v_m^max (fraction)") # fu_modelparameters.m(51) = 0.516; Supp 1 Section 3.9
    density_bone_mineral <- fixed(3.2)
    label("Density of bone mineral phase, rho_m (g/cm^3)") # fu_modelparameters.m(52) = 3.2 g/cm^3; Supp 1 Section 3.9
    density_bone_organic <- fixed(1.41)
    label("Density of bone organic phase, rho_o (g/cm^3)") # fu_modelparameters.m(53) = 1.41 g/cm^3; Supp 1 Section 3.9
    v_org <- fixed(0.42857142857142855)
    label("Volume fraction of bone organic phase, v_o = 3/7 (fraction)") # fu_modelparameters.m(54) = 3/7; Supp 1 Section 3.9
    c3_dam <- fixed(-20.0)
    label("Damage evolution exponential constant, C3 (unitless)") # fu_modelparameters.m(45) = -20
    pow_strain_dam <- fixed(14.1)
    label("Fatigue life strain exponent, delta2 (unitless)") # fu_modelparameters.m(46) = 14.1
    n_cycles <- fixed(10000.0)
    label("Daily mechanical loading cycles, N_dot (1/day)") # fu_modelparameters.m(47) = 1e4 cycles/day
    dam50 <- fixed(0.15)
    label("Microdamage level for half-maximal RANKL upregulation, K_dam (unitless)") # fu_modelparameters.m(48) = 0.15
    hill_dam <- fixed(1.0)
    label("Shape factor for damage-induced RANKL upregulation (unitless)") # fu_modelparameters.m(49) = 1
    sf_dam_min <- fixed(0.04)
    label("Minimum damage upregulation factor at d = 0, rho_dam (unitless)") # fu_modelparameters.m(65) = 0.04
    sf_dam_max <- fixed(1.0)
    label("Maximum damage upregulation factor at d = 1, alpha_dam (unitless)") # fu_modelparameters.m(66) = 1
    d1_fatig <- fixed(11.341)
    label("Slope of log10 ultimate strain vs log10 calcium concentration, D1 (unitless)") # fu_modelparameters.m(55) = 11.341
    c1_fatig <- fixed(25.452)
    label("Intercept of log10 ultimate strain vs log10 calcium concentration, C1 (unitless)") # fu_modelparameters.m(56) = 25.452

    # =====================================================================
    # Fixed site-specific homeostatic stress & initial states
    # (Main_bone_model.m lines 42-61; fu_modelparameters.m lines 38-42)
    # =====================================================================
    stress_homeostatic_ls <- fixed(-0.1457)
    label("Homeostatic uniaxial macroscopic stress for lumbar spine, f_bm = 15% (MPa)") # fu_modelparameters.m(28) for fbmI == 15
    stress_homeostatic_hip <- fixed(0.50365)
    label("Homeostatic uniaxial macroscopic stress for hip, f_bm = 25% (MPa)") # fu_modelparameters.m(28) for fbmI == 25
    fbm0_ls <- fixed(15.0)
    label("Initial homeostatic bone matrix fraction for lumbar spine (%)") # Main_bone_model.m fbm_t0 = 15
    fbm0_hip <- fixed(25.0)
    label("Initial homeostatic bone matrix fraction for hip (%)") # Main_bone_model.m fbm_t0 = 25
    obp0_ls <- fixed(1.1631869976e-3)
    label("Initial homeostatic osteoblast precursors for lumbar spine (pM)") # Main_bone_model.m OBp_t0 (fbm_t0 == 15)
    obp0_hip <- fixed(1.0993792851e-3)
    label("Initial homeostatic osteoblast precursors for hip (pM)") # Main_bone_model.m OBp_t0 (fbm_t0 == 25)
    oba0_ls <- fixed(9.1880026722e-4)
    label("Initial homeostatic active osteoblasts for lumbar spine (pM)") # Main_bone_model.m OBa_t0 (fbm_t0 == 15)
    oba0_hip <- fixed(8.7256220470e-4)
    label("Initial homeostatic active osteoblasts for hip (pM)") # Main_bone_model.m OBa_t0 (fbm_t0 == 25)
    ocp0_ls <- fixed(1.3556879825e-3)
    label("Initial homeostatic osteoclast precursors for lumbar spine (pM)") # Main_bone_model.m OCp_t0 (fbm_t0 == 15)
    ocp0_hip <- fixed(1.3327554974e-3)
    label("Initial homeostatic osteoclast precursors for hip (pM)") # Main_bone_model.m OCp_t0 (fbm_t0 == 25)
    oca0_ls <- fixed(1.8376005344e-5)
    label("Initial homeostatic active osteoclasts for lumbar spine (pM)") # Main_bone_model.m OCa_t0 (fbm_t0 == 15)
    oca0_hip <- fixed(1.7451244094e-5)
    label("Initial homeostatic active osteoclasts for hip (pM)") # Main_bone_model.m OCa_t0 (fbm_t0 == 25)
    vmin0_ls <- fixed(3.5893417161e-1)
    label("Initial homeostatic mineral volume fraction for lumbar spine (fraction)") # Main_bone_model.m vm_t0 (fbm_t0 == 15)
    vmin0_hip <- fixed(4.1302790850e-1)
    label("Initial homeostatic mineral volume fraction for hip (fraction)") # Main_bone_model.m vm_t0 (fbm_t0 == 25)
    dam0_ls <- fixed(6.4238569035e-11)
    label("Initial homeostatic microstructural damage for lumbar spine (unitless)") # Main_bone_model.m dam_t0 (fbm_t0 == 15)
    dam0_hip <- fixed(3.2985264703e-3)
    label("Initial homeostatic microstructural damage for hip (unitless)") # Main_bone_model.m dam_t0 (fbm_t0 == 25)
    ocy0_ls <- fixed(1.2734398187e-2)
    label("Initial homeostatic osteocytes for lumbar spine (pM)") # Main_bone_model.m OCY_t0 (fbm_t0 == 15)
    ocy0_hip <- fixed(1.2093400628e-2)
    label("Initial homeostatic osteocytes for hip (pM)") # Main_bone_model.m OCY_t0 (fbm_t0 == 25)
  })

  model({
    # 1. Back-transformed fitted PK-PD parameters
    ka <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    k13 <- exp(lk13)
    vc <- exp(lvc)
    fdepot <- exp(lfdepot)
    slope_ale_apop <- exp(lslope_ale_apop)
    slope_inhibition_ale_res <- exp(lslope_inhibition_ale_res)
    f_ale_sat <- exp(lf_ale_sat)

    k_form <- k_res_nom * k_form_ratio

    # 2. Site-specific baseline parameters (lumbar spine default; hip when site_hip = 1)
    sig_macro <- ifelse(site_hip > 0.5, stress_homeostatic_hip, stress_homeostatic_ls)
    fbm_t0 <- ifelse(site_hip > 0.5, fbm0_hip, fbm0_ls)
    obp_t0 <- ifelse(site_hip > 0.5, obp0_hip, obp0_ls)
    oba_t0 <- ifelse(site_hip > 0.5, oba0_hip, oba0_ls)
    ocp_t0 <- ifelse(site_hip > 0.5, ocp0_hip, ocp0_ls)
    oca_t0 <- ifelse(site_hip > 0.5, oca0_hip, oca0_ls)
    vmin_t0 <- ifelse(site_hip > 0.5, vmin0_hip, vmin0_ls)
    dam_t0 <- ifelse(site_hip > 0.5, dam0_hip, dam0_ls)
    ocy_t0 <- ifelse(site_hip > 0.5, ocy0_hip, ocy0_ls)

    # 3. Postmenopausal osteoporosis (PMO) disease progression (Eq. 29; fu_bonecelldynamics_wSclAb.m)
    if (t > t_pmo_onset) {
      t_pmo <- max(t - t_pmo_onset, 0.0)
      p_rankl_pmo <- kprod_rankl_pmo_max * (t_pmo^hill_pmo) / (t50_pmo^hill_pmo + t_pmo^hill_pmo)
      deg_scl <- deg_scl_0 * exp(-t_pmo / (time_constant_decay_pmo * 365.0))
    } else {
      p_rankl_pmo <- 0.0
      deg_scl <- deg_scl_0
    }

    # 4. PTH, TGF-beta, and M-CSF signalling (fu_PTH.m, fu_TGFbe.m)
    pth_total <- kprod_pth / deg_pth
    pi_pth_rep <- 1.0 / (1.0 + pth_total / kd_pth_rep)

    pi_tgfb_obu_act0 <- (sf_tgfb_release * oca_ref_tgfb) / (kd_tgfb_act + sf_tgfb_release * oca_ref_tgfb)
    pi_tgfb_oca_act <- (sf_tgfb_release * oc_act) / (kd_tgfb_act + sf_tgfb_release * oc_act)
    pi_tgfb_obp_rep <- 1.0 / (1.0 + sf_tgfb_release * oc_act / kd_tgfb_rep)

    pi_mcsf_act <- mcsf_conc / (mcsf_conc + kd_mcsf_act)

    # 5. Uniaxial isotropic micromechanics (closed-form equivalent of fu_micromech_V3.m)
    dam_pos <- max(dam, 0.0)
    one_minus_dam <- max(1.0 - dam_pos, 1e-12)
    fvas_frac <- 1.0 - fbm / 100.0
    dens_tis <- 1.0 + (density_bone_mineral - 1.0) * v_min + (density_bone_organic - 1.0) * v_org
    ash <- v_min * density_bone_mineral / (v_min * density_bone_mineral + density_bone_organic * v_org)
    app_dens <- dens_tis * fbm / 100.0
    app_dens_pos <- max(app_dens, 1e-12)

    if (app_dens_pos < 1.2) {
      e_mod <- 2.014 * (app_dens_pos^2.5) * one_minus_dam
    } else {
      e_mod <- 1.763 * (app_dens_pos^3.2) * one_minus_dam
    }

    sig_zz <- sig_macro * 1e-3
    eps_zz <- sig_zz / e_mod
    eps_xx <- -poisson_ratio_bone * sig_zz / e_mod
    max_strain_raw <- ifelse(eps_zz > eps_xx, eps_zz, eps_xx)
    max_strain <- max(max_strain_raw, 0.0) * 1e6

    sed <- 0.5 * sig_zz * sig_zz / e_mod
    sed_bm <- max(1000.0 * sed / ((1.0 - fvas_frac)^2), 0.0)

    delta_rep <- (f_mech_homeostatic * (sed_homeostatic^hill_rep) / (1.0 - f_mech_homeostatic))^(1.0 / hill_rep)
    delta_act <- ((1.0 - f_mech_homeostatic) * (sed_homeostatic^hill_act) / f_mech_homeostatic)^(1.0 / hill_act)

    pi_eps_act <- (sed_bm^hill_act) / (delta_act^hill_act + sed_bm^hill_act)
    pi_eps_rep <- 1.0 - (sed_bm^hill_rep) / (delta_rep^hill_rep + sed_bm^hill_rep)
    pi_eps_act_stst <- (sed_homeostatic^hill_act) / (delta_act^hill_act + sed_homeostatic^hill_act)
    pi_eps_rep_stst <- 1.0 - (sed_homeostatic^hill_rep) / (delta_rep^hill_rep + sed_homeostatic^hill_rep)

    # 6. Competitive Wnt-Sclerostin-LRP5/6 binding (fu_WNT.m, fu_Scl.m)
    ocy_act_0 <- ratio_ocy_bone_matrix * 20.0
    ocy_act <- ratio_ocy_bone_matrix * fbm
    lrp5_total <- lrp5_per_cell * ob_pre
    lrp5_tot0 <- lrp5_per_cell * obp_t0

    ocy_prod <- kprod_scl * ocy_act * pi_eps_rep
    a_scl <- (1.0 / kd_scl_lrp5) * (deg_scl + ocy_prod / scl_max)
    b_scl <- a_scl * kd_scl_lrp5 * (1.0 + wnt_conc / kd_wnt_lrp5) +
      deg_scl_lrp5 * lrp5_total / kd_scl_lrp5 - ocy_prod / kd_scl_lrp5
    c_scl <- -ocy_prod * (1.0 + wnt_conc / kd_wnt_lrp5)
    scl <- (-b_scl + sqrt(max(b_scl * b_scl - 4.0 * a_scl * c_scl, 0.0))) / (2.0 * a_scl)

    ocy_prod0 <- kprod_scl * ocy_act_0 * pi_eps_rep_stst
    a_scl0 <- (1.0 / kd_scl_lrp5) * (deg_scl + ocy_prod0 / scl_max)
    b_scl0 <- a_scl0 * kd_scl_lrp5 * (1.0 + wnt_conc / kd_wnt_lrp5) +
      deg_scl_lrp5 * lrp5_tot0 / kd_scl_lrp5 - ocy_prod0 / kd_scl_lrp5
    c_scl0 <- -ocy_prod0 * (1.0 + wnt_conc / kd_wnt_lrp5)
    scl0 <- (-b_scl0 + sqrt(max(b_scl0 * b_scl0 - 4.0 * a_scl0 * c_scl0, 0.0))) / (2.0 * a_scl0)

    pi_wnt <- wnt_conc / (kd_wnt_lrp5 * (1.0 + wnt_conc / kd_wnt_lrp5 + scl / kd_scl_lrp5))
    pi_wnt0 <- wnt_conc / (kd_wnt_lrp5 * (1.0 + wnt_conc / kd_wnt_lrp5 + scl0 / kd_scl_lrp5))

    # 7. Antagonistic PTH-NO co-regulation of RANKL (fu_bi_NO_PTH.m)
    no_total <- (kprod_no * pi_eps_act * ocy_act) / (deg_no + kprod_no * pi_eps_act * ocy_act / no_max)
    no_eq <- (kprod_no * pi_eps_act_stst * ocy_act_0) / (deg_no + kprod_no * pi_eps_act_stst * ocy_act_0 / no_max)
    kd_rep_no <- no_eq / aa_no_eq
    pi_pth_act_no <- pth_total / (pth_total + kd_pth_act_no)
    pi_no_rep <- 1.0 / (1.0 + no_total / kd_rep_no)
    pi_no_pth <- coef_additive_no_pth * (pi_pth_act_no + pi_no_rep) + coef_synergy_no_pth * pi_pth_act_no * pi_no_rep

    # 8. Competitive RANK-RANKL-OPG equilibrium (exact closed-form positive cubic root
    #    of the algebraic DAE constraint F1(RANKL) = 0 in fu_bonecelldynamics_wSclAb.m)
    rankl_max <- n_rankl_obp_max * obp_t0
    pi_rankl_dam <- sf_dam_min + (sf_dam_max - sf_dam_min) * (1.0 + dam50^hill_dam) *
      (dam_pos^hill_dam) / (dam_pos^hill_dam + dam50^hill_dam)
    p_rankl_end <- kprod_rankl_obp * pi_no_pth * ob_pre + kprod_rankl_ocy * ocy_act * pi_rankl_dam

    lam_r <- deg_rankl + p_rankl_end / rankl_max
    rhs_r <- (p_rankl_end + p_rankl_pmo) / lam_r
    a_r <- n_rank_ocp * oc_pre
    k_r <- k_rank_rankl
    opg_prod <- kprod_opg * pi_pth_rep * ob_act
    a_o <- opg_prod / k_opg_rankl
    b_o <- opg_prod / opg_max + deg_opg
    c_o <- deg_rankl / k_opg_rankl
    k_o <- b_o / c_o
    aa_o <- a_o / c_o

    p2_c <- k_r + k_o + a_r + aa_o - rhs_r
    p1_c <- k_r * k_o + a_r * k_o + aa_o * k_r - rhs_r * (k_r + k_o)
    p0_c <- -rhs_r * k_r * k_o

    pp_c <- p1_c - p2_c * p2_c / 3.0
    qq_c <- (2.0 * p2_c * p2_c * p2_c) / 27.0 - (p2_c * p1_c) / 3.0 + p0_c
    disc_c <- (qq_c * qq_c) / 4.0 + (pp_c * pp_c * pp_c) / 27.0
    if (disc_c >= 0.0) {
      sd_c <- sqrt(disc_c)
      u1_c <- -qq_c / 2.0 + sd_c
      u2_c <- -qq_c / 2.0 - sd_c
      t_root <- ifelse(u1_c >= 0.0, u1_c^(1.0 / 3.0), -((-u1_c)^(1.0 / 3.0))) +
        ifelse(u2_c >= 0.0, u2_c^(1.0 / 3.0), -((-u2_c)^(1.0 / 3.0)))
    } else {
      r_trig <- 2.0 * sqrt(-pp_c / 3.0)
      cos_arg <- (3.0 * qq_c) / (pp_c * r_trig)
      cos_arg <- ifelse(cos_arg > 1.0, 1.0, ifelse(cos_arg < -1.0, -1.0, cos_arg))
      t_root <- r_trig * cos(acos(cos_arg) / 3.0)
    }
    rankl <- t_root - p2_c / 3.0

    pi_rank_act_ocp <- rankl / (kd_rankl_act * 0.2 + rankl)
    pi_rank_act_ocu <- rankl / (kd_rankl_act + rankl)

    # 9. Osteoblast precursor differentiation & Wnt-mediated proliferation
    differ_obp_norm <- d_obp / (1.0 + tgfb_norm / kd_tgfb_rep)
    prolif_obp_norm <- frac_prolif_obp * differ_obp_norm / (1.0 - obp_norm / obp_sat)
    differ_obu <- (1.0 - frac_prolif_obp) * d_obu * pi_tgfb_obu_act0
    prolif_obp <- prolif_obp_norm * (1.0 - ob_pre / obp_sat)
    obp_in <- differ_obu * obu_const + prolif_obp * ob_pre * pi_wnt / pi_wnt0

    # 10. Alendronate active/inactive bone subcompartment partitioning & PD effects
    #     (Eqs. 15-27; FU_sv.m and fu_bonecelldynamics_wSclAb.m)
    sv_fvas <- 32.2 * fvas_frac - 93.9 * (fvas_frac^2) + 134.0 * (fvas_frac^3) -
      101.0 * (fvas_frac^4) + 28.8 * (fvas_frac^5)
    sv_ref <- 32.2 * 0.95 - 93.9 * (0.95^2) + 134.0 * (0.95^3) -
      101.0 * (0.95^4) + 28.8 * (0.95^5)
    f_sv <- (sv_fvas / fbm) * (5.0 / sv_ref)
    ale_bc_act_max <- f_ale_sat * f_sv
    ale_bc_act_raw <- max(bone, 0.0) * f_sv
    ale_bc_act <- ifelse(ale_bc_act_raw > ale_bc_act_max, ale_bc_act_max, ale_bc_act_raw)

    k_res_ale <- k_res_nom / (1.0 + slope_inhibition_ale_res * k_res_nom * oc_act * ale_bc_act / v_bone)
    k_el_bc <- k_res_ale * oc_act
    a_oca_ale <- a_oca * (1.0 + slope_ale_apop * k_el_bc * ale_bc_act / v_bone)

    # 11. PK ODEs (Eqs. 3-5, 20-21; oral doses into depot, IV doses into central)
    d/dt(depot) <- -ka * depot
    f(depot) <- fdepot
    d/dt(central) <- ka * depot + k21 * peripheral1 + k_el_bc * ale_bc_act / fbm_avg -
      (k12 + k13 + kel) * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(bone) <- k13 * central - k_el_bc * ale_bc_act / fbm_avg
    d/dt(urine) <- kel * central

    # 12. Bone cell population, bone matrix, mineralization, and damage ODEs (Eqs. 8-14)
    obp_out <- d_obp * pi_tgfb_obp_rep * ob_pre
    ocp_out <- d_ocp * pi_rank_act_ocp * oc_pre

    d/dt(ob_pre) <- obp_in - obp_out
    d/dt(ob_act) <- obp_out - kdeath_oba * ob_act
    d/dt(oc_pre) <- d_ocu * ocu_const * pi_mcsf_act * pi_rank_act_ocu - ocp_out
    d/dt(oc_act) <- ocp_out - a_oca_ale * pi_tgfb_oca_act * oc_act
    dfbm_dt <- k_form * ob_act - k_res_ale * oc_act
    d/dt(fbm) <- dfbm_dt
    d/dt(ocy) <- ratio_ocy_bone_matrix * dfbm_dt

    d/dt(v_min) <- xkappa_min * (v_min_max - v_min) - v_min * k_form * ob_act / fbm

    ca_conc <- max(398.8 * ash, 1e-12)
    ult_strain <- max((10.0^(c1_fatig - d1_fatig * log10(ca_conc))) * 1e6, 1e-12)
    n_fatig <- 7.0 + log10((ult_strain / 2.0)^pow_strain_dam)
    e_mod_ref <- 1.763 * ((2.1 * 0.95)^3.2)
    gamma2_dam <- 12.0 - 0.018 * (max_strain * e_mod / e_mod_ref - 4100.0)
    c2_dam <- (exp(c3_dam) - 1.0) / (10.0^n_fatig)
    ddam_in <- (c2_dam / c3_dam / gamma2_dam) * (one_minus_dam^(1.0 - gamma2_dam)) *
      (max_strain^pow_strain_dam) * exp(-c3_dam * (one_minus_dam^gamma2_dam)) * n_cycles
    ddam_out <- dam * k_res_ale * oc_act / fbm
    d/dt(dam) <- ddam_in - ddam_out

    # 13. Initial conditions (homeostatic steady state for chosen site)
    ob_pre(0) <- obp_t0
    ob_act(0) <- oba_t0
    oc_pre(0) <- ocp_t0
    oc_act(0) <- oca_t0
    fbm(0) <- fbm_t0
    v_min(0) <- vmin_t0
    dam(0) <- dam_t0
    ocy(0) <- ocy_t0

    # 14. Derived observables
    # Plasma concentration: central (mg) / vc (L) * 1000 -> ng/mL
    Cc <- central * 1000.0 / vc
    urine_ug <- urine * 1000.0
    # Deterministic QSP model fitted by genetic algorithm to clinical mean curves;
    # no between-subject variability or residual error is reported, so no error
    # model is attached.
  })
}
