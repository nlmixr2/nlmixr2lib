Hu_2026_pfaa_fish_pbtk <- function() {
  description <- paste(
    "Environmental toxicokinetics (in vivo, rainbow trout Oncorhynchus",
    "mykiss, 8 g). PBTK (two-compartment, gill-mediated) model for the",
    "bioconcentration of terminal perfluoroalkyl acids (PFAA) in freshwater",
    "fish exposed through water. Blood and a single lumped tissue compartment",
    "exchange freely dissolved PFAA across the secondary gill lamellae; the",
    "effective gill permeability Pgill combines resistance across the aqueous",
    "boundary layer (ABL) and the gill epithelial membrane, and ABL transport",
    "is co-mediated by dissolved organic carbon (DOC). Reversible sorption to",
    "blood colloids (lipids, phospholipids, functional and structural",
    "proteins, non-lipid organic matter) and to DOC in water is a fast",
    "first-order desorption process; tissue binding is an equilibrium",
    "tissue-water partition built up from the same six phases across gill,",
    "liver, kidney, muscle and adipose. Elimination is renal (ke) plus passive",
    "branchial loss. Fish body weight grows linearly over the exposure and the",
    "concentration states are diluted by growth. The five states are",
    "concentrations (ug/cm3): freely dissolved and DOC-bound PFAA in the tank",
    "water, freely dissolved and colloid-bound PFAA in blood, and total PFAA",
    "in tissue. A single structure serves nine PFAA (PFBS, PFHxS, PFOS, PFHxA,",
    "PFHpA, PFOA, PFNA, PFDA, PFUDA); defaults below are PFOS. Deterministic:",
    "the paper reports no between-subject variability or residual error -- its",
    "uncertainty bands come from a Monte-Carlo draw of the log10 partition",
    "coefficients (Table S3 SDs), reproduced in the vignette. water_clamp = 0",
    "is the standard laboratory test (tank water depletes); water_clamp = 1 is",
    "the modified test setting with constant aqueous influx used for the",
    "steady-state aqueous bioconcentration factor BCFaq.",
    sep = " "
  )
  reference <- paste(
    "Hu Z, Sun JM, Zhu Y, Thackray CP, Sunderland EM, Fischer FC. A",
    "toxicokinetic model for gill processes affecting the uptake of",
    "perfluoroalkyl acids by freshwater fish. Environ Sci Process Impacts.",
    "2026. doi:10.1039/d6em00160b. PMID: 42713826. PMCID: PMC13555787.",
    "Model ordinary differential equations and all parameter definitions:",
    "main text Eqs. 1-5 and Supplementary Information Table S1; PFAA",
    "physicochemical inputs Tables S2-S3; fish physiology Tables S4-S5. The",
    "authors deposited the deSolve implementation at",
    "github.com/SunderlandLab/PFAAatGill (PFAAatGill-mainfunction R script and",
    "PFAA_inputs.xlsx); where the deposited code and the printed Table S1",
    "disagree the code -- the fitted implementation -- governs (see the",
    "vignette Assumptions and deviations section).",
    sep = " "
  )
  vignette <- "Hu_2026_pfaa_fish_pbtk"
  units <- list(
    time = "day",
    dosing = paste(
      "none as events. Aqueous exposure is set through the state initial",
      "conditions: the tank total-water concentration cwater (default 1e-3",
      "ug/cm3) is split at t = 0 into freely dissolved c_free_water =",
      "cwater / (1 + koc * c_doc) and DOC-bound c_doc_water = cwater -",
      "c_free_water, with all fish states starting at 0 for the uptake phase.",
      "A depuration phase is a second solve seeded with the uptake end-state",
      "and the water states reset to 0 (set t0_day = 28 so growth continues)."
    ),
    concentration = paste(
      "all five ODE states are concentrations in ug/cm3 (= ug/mL = mg/L).",
      "Derived outputs c_blood_total, c_tissue and c_fish are also ug/cm3;",
      "the bioconcentration factor c_fish / cwater is unitless."
    )
  )

  # The five ODE states are concentrations (ug/cm3), not amounts; the authors'
  # deposited deSolve code integrates concentrations directly. c_free_water and
  # c_doc_water describe the external aquatic exposure medium (the tank), so
  # their specimen is "not applicable" (not a matrix of the fish).
  compartmentData <- list(
    c_free_water = list(
      analyte = "PFAA, freely dissolved in tank water",
      units = "ug/cm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    c_doc_water = list(
      analyte = "PFAA, dissolved-organic-carbon-bound in tank water",
      units = "ug/cm^3",
      specimen = "not applicable",
      verified = TRUE
    ),
    c_free_blood = list(
      analyte = "PFAA, freely dissolved in fish blood water",
      units = "ug/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    c_bound_blood = list(
      analyte = "PFAA, bound to blood colloids (lipids and proteins)",
      units = "ug/cm^3",
      specimen = "whole blood",
      verified = TRUE
    ),
    c_tissue = list(
      analyte = "PFAA, total in pooled fish tissue (gill, liver, kidney, muscle, adipose, rest)",
      units = "ug/cm^3",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # None of the states or parameters are canonical PK names; declare them so
  # checkModelConventions() treats them as paper-specific mechanistic entries.
  paper_specific_compartments <- c(
    "c_free_water",
    "c_doc_water",
    "c_free_blood",
    "c_bound_blood",
    "c_tissue"
  )
  paper_specific_parameters <- c(
    "log10_kp_octanol_water",
    "log10_kp_phospholipid_water",
    "log10_kp_protein_functional_water",
    "log10_kp_protein_structural_water",
    "lknlomw",
    "log10_kp_organic_carbon_water",
    "pfaa_density",
    "growth",
    "a_gill",
    "a_tissue",
    "x_mem",
    "x_abl",
    "vf_blood",
    "vf_water_blood",
    "vf_gill",
    "vf_liver",
    "vf_kidney",
    "vf_muscle",
    "vf_adipose",
    "vf_lipid_blood",
    "vf_phospholipids_blood",
    "vf_protein_function_blood",
    "vf_protein_structure_blood",
    "vf_nonlipid_blood",
    "vf_ph",
    "vf_fp",
    "vf_nl_gill",
    "vf_pl_gill",
    "vf_fp_gill",
    "vf_sp_gill",
    "vf_nlom_gill",
    "vf_w_gill",
    "vf_nl_liver",
    "vf_pl_liver",
    "vf_fp_liver",
    "vf_sp_liver",
    "vf_nlom_liver",
    "vf_w_liver",
    "vf_nl_kidney",
    "vf_pl_kidney",
    "vf_fp_kidney",
    "vf_sp_kidney",
    "vf_nlom_kidney",
    "vf_w_kidney",
    "vf_nl_blood",
    "vf_pl_blood",
    "vf_fp_blood",
    "vf_sp_blood",
    "vf_nlom_blood",
    "vf_w_blood",
    "coef_sorption_nlom",
    "c_doc",
    "doc_density",
    "k_desorption",
    "d_doc",
    "cwater",
    "water_clamp",
    "time_offset_growth"
  )

  population <- list(
    species = "in vivo (rainbow trout, Oncorhynchus mykiss; ~8 g juvenile)",
    n_subjects = NA_integer_,
    disease_state = "healthy; laboratory aqueous-exposure bioconcentration test",
    weight_range = "8 g initial body weight (reference model fish); linear growth 4.9e-3 g/day",
    dose_range = paste(
      "aqueous exposure, total water concentration cwater (default 1e-3",
      "ug/cm3); 28-day uptake + 28-day depuration in a 45 L flow-through tank"
    ),
    notes = paste(
      "NOT a population fit -- a deterministic mechanistic PBTK calibrated from",
      "in vitro physicochemical data and rainbow-trout physiology, evaluated",
      "against laboratory bioconcentration factors compiled by Burkhard (2021)",
      "and the tissue time-courses of Martin et al. (2003). Fish physiology",
      "(tissue volumes, 6-phase compositions, gill morphology) is from Ng and",
      "Hungerbuehler (2013) with gaps filled from Labeo rohita and other",
      "species (SI Tables S4-S5). PFAA partition coefficients are in vitro",
      "values (SI Tables S2-S3); renal elimination rates ke are extrapolated",
      "from Weaver et al. (2010), Sun et al. (2022) and Lau et al. (2020). The",
      "paper's reported uncertainty is Monte-Carlo propagation of the log10",
      "partition-coefficient SDs (Table S3), not between-subject variability."
    )
  )

  ini({
    # =====================================================================
    # All parameters are fixed() -- the packaged model reproduces the
    # published deterministic PBTK. The chemical-specific block (log10
    # partition coefficients, molecular weight, density, renal elimination
    # rate) defaults to PFOS; override it to simulate another PFAA (the nine
    # chemicals' values are tabulated in the vignette, from SI Table S2 /
    # the deposited PFAA_inputs.xlsx). All rate/permeability/diffusion
    # constants are per SECOND exactly as deposited; the ODE right-hand
    # sides convert them to the model's per-DAY time axis (x 86400).
    # =====================================================================

    # ---- Chemical-specific inputs: defaults are PFOS --------------------
    log10_kp_octanol_water <- fixed(3.33)
    label("log10 neutral-lipid (octanol)-water partition coefficient for ionized PFAA (unitless)") # Table S2 logKOW, PFOS
    log10_kp_phospholipid_water <- fixed(4.88)
    label("log10 phospholipid-water partition coefficient for ionized PFAA (unitless)") # Table S2 logKPL/W, PFOS
    log10_kp_protein_functional_water <- fixed(4.81)
    label("log10 functional-protein-water partition coefficient for ionized PFAA (unitless)") # Table S2 logKFP/W, PFOS
    log10_kp_protein_structural_water <- fixed(2.94)
    label("log10 structural-protein-water partition coefficient for ionized PFAA (unitless)") # Table S2 logKSP/W, PFOS
    lknlomw <- fixed(3.33)
    label("log10 non-lipid-organic-matter-water partition coefficient for ionized PFAA (unitless)") # Table S2 logKNLOM/W, PFOS (= logKOW)
    log10_kp_organic_carbon_water <- fixed(3.20)
    label("log10 organic-carbon (DOC)-water partition coefficient for ionized PFAA (unitless)") # Table S2 logKOC, PFOS; = log10 KDOC/w
    mw <- fixed(500.13)
    label("PFAA molecular weight (g/mol)") # PFAA_inputs.xlsx MW, PFOS
    pfaa_density <- fixed(1.800)
    label("PFAA density (g/cm^3)") # PFAA_inputs.xlsx PFAA_density, PFOS
    kel_renal <- fixed(1.62037e-7)
    label("Renal (kidney) elimination rate constant (1/s)") # Table S2 ke (1.6e-7 1/s), PFOS; Sun 2022 / Ng 2013

    # ---- Fish physiology (8 g rainbow trout) ----------------------------
    rbase_weight_fish <- fixed(8)
    label("Initial fish body weight (g)") # Table S1 FW; SI Table S4
    growth <- fixed(4.9e-3)
    label("Linear fish growth rate (g/day)") # Table S1 g
    a_gill <- fixed(13)
    label("Secondary-lamellae (water-facing gill) surface area (cm^2)") # Table S1 Agill; SI S-3
    a_tissue <- fixed(166)
    label("Total capillary surface area blood-to-tissues (cm^2)") # deposited code A_tissue = 71+16+22+34+23; SI text (Table S1 misprints 95)
    x_mem <- fixed(1e-4)
    label("Gill epithelial membrane thickness (cm)") # Table S1 Xmem (1 um)
    x_abl <- fixed(0.016)
    label("Aqueous boundary layer thickness (cm)") # Table S1 XABL, flowing (static = 0.082)

    # ---- Body-composition volume fractions (SI Table S4) ----------------
    vf_blood <- fixed(0.365)
    label("Blood volume fraction of body (unitless)") # Table S1 Vfblood; SI Table S4
    vf_water_blood <- fixed(0.93697)
    label("Water volume fraction of blood (unitless)") # Table S1 Vfwater,blood
    vf_gill <- fixed(0.02385)
    label("Gill volume fraction of body (unitless)") # Table S1 Vfgill; SI Table S4
    vf_liver <- fixed(0.0114)
    label("Liver volume fraction of body (unitless)") # Table S1 Vfliver; SI Table S4
    vf_kidney <- fixed(0.0084)
    label("Kidney volume fraction of body (unitless)") # Table S1 Vfkidney; SI Table S4
    vf_muscle <- fixed(0.465)
    label("Muscle volume fraction of body (unitless)") # Table S1 Vfmuscle; SI Table S4
    vf_adipose <- fixed(0.0089)
    label("Adipose volume fraction of body (unitless)") # Table S1 Vfadipose; SI Table S4

    # ---- Blood colloid phase volume fractions (SI Table S5, blood) ------
    vf_lipid_blood <- fixed(0.0092)
    label("Neutral-lipid volume fraction of blood (unitless)") # Table S1 VfNL,blood; SI Table S5
    vf_phospholipids_blood <- fixed(0.0092)
    label("Phospholipid volume fraction of blood (unitless)") # Table S1 VfPL,blood; SI Table S5
    vf_protein_function_blood <- fixed(0.0292051)
    label("Functional-protein volume fraction of blood (unitless)") # Table S1 VfFP,blood; SI Table S5
    vf_protein_structure_blood <- fixed(0.0119949)
    label("Structural-protein volume fraction of blood (unitless)") # Table S1 VfSP,blood; SI Table S5
    vf_nonlipid_blood <- fixed(0.00433)
    label("Non-lipid-organic-matter volume fraction of blood (unitless)") # Table S1 VfNLOM,blood; SI Table S5

    # ---- Gill epithelial membrane composition (SI Table S1 Eq. 1.2) -----
    vf_ph <- fixed(0.6)
    label("Phospholipid volume fraction of the gill epithelial membrane (unitless)") # Table S1 VfPL (Eq. 1.2.3)
    vf_fp <- fixed(0.4)
    label("Protein volume fraction of the gill epithelial membrane (unitless)") # Table S1 VfFP (Eq. 1.2.5)

    # ---- Six-phase tissue compositions for K_tissue/w (SI Table S5) -----
    # Values are the deposited code's const$tissue (SI Table S5 at full
    # precision). Muscle (100% structural protein) and adipose (100% neutral
    # lipid) are degenerate and handled directly in model().
    vf_nl_gill <- fixed(0.002949197)
    label("Gill neutral-lipid volume fraction (unitless)") # SI Table S5 gill NL
    vf_pl_gill <- fixed(0.002280803)
    label("Gill phospholipid volume fraction (unitless)") # SI Table S5 gill PL
    vf_fp_gill <- fixed(0.0408)
    label("Gill functional-protein volume fraction (unitless)") # SI Table S5 gill FP
    vf_sp_gill <- fixed(0.1632)
    label("Gill structural-protein volume fraction (unitless)") # SI Table S5 gill SP
    vf_nlom_gill <- fixed(0.00516)
    label("Gill non-lipid-organic-matter volume fraction (unitless)") # SI Table S5 gill NLOM
    vf_w_gill <- fixed(0.78561)
    label("Gill water volume fraction (unitless)") # SI Table S5 gill W
    vf_nl_liver <- fixed(0.00400058)
    label("Liver neutral-lipid volume fraction (unitless)") # SI Table S5 liver NL
    vf_pl_liver <- fixed(0.00352942)
    label("Liver phospholipid volume fraction (unitless)") # SI Table S5 liver PL
    vf_fp_liver <- fixed(0.032985385)
    label("Liver functional-protein volume fraction (unitless)") # SI Table S5 liver FP
    vf_sp_liver <- fixed(0.090314615)
    label("Liver structural-protein volume fraction (unitless)") # SI Table S5 liver SP
    vf_nlom_liver <- fixed(0.035)
    label("Liver non-lipid-organic-matter volume fraction (unitless)") # SI Table S5 liver NLOM
    vf_w_liver <- fixed(0.83417)
    label("Liver water volume fraction (unitless)") # SI Table S5 liver W
    vf_nl_kidney <- fixed(0.004884)
    label("Kidney neutral-lipid volume fraction (unitless)") # SI Table S5 kidney NL
    vf_pl_kidney <- fixed(0.001716)
    label("Kidney phospholipid volume fraction (unitless)") # SI Table S5 kidney PL
    vf_fp_kidney <- fixed(0.049571709)
    label("Kidney functional-protein volume fraction (unitless)") # SI Table S5 kidney FP
    vf_sp_kidney <- fixed(0.135728291)
    label("Kidney structural-protein volume fraction (unitless)") # SI Table S5 kidney SP
    vf_nlom_kidney <- fixed(0.0018)
    label("Kidney non-lipid-organic-matter volume fraction (unitless)") # SI Table S5 kidney NLOM
    vf_w_kidney <- fixed(0.8063)
    label("Kidney water volume fraction (unitless)") # SI Table S5 kidney W
    vf_nl_blood <- fixed(0.0092)
    label("Blood neutral-lipid volume fraction for K_blood/w (unitless)") # deposited code tissue$blood NL; SI Table S5
    vf_pl_blood <- fixed(0.0092)
    label("Blood phospholipid volume fraction for K_blood/w (unitless)") # deposited code tissue$blood PL; SI Table S5
    vf_fp_blood <- fixed(0.029205063)
    label("Blood functional-protein volume fraction for K_blood/w (unitless)") # deposited code tissue$blood FP; SI Table S5
    vf_sp_blood <- fixed(0.011994937)
    label("Blood structural-protein volume fraction for K_blood/w (unitless)") # deposited code tissue$blood SP; SI Table S5
    vf_nlom_blood <- fixed(0.00433)
    label("Blood non-lipid-organic-matter volume fraction for K_blood/w (unitless)") # deposited code tissue$blood NLOM; SI Table S5
    vf_w_blood <- fixed(0.93607)
    label("Blood water volume fraction for K_blood/w (unitless)") # deposited code tissue$blood W; SI Table S5
    coef_sorption_nlom <- fixed(0.035)
    label("NLOM-sorption adjustment coefficient on KNLOM/w (unitless)") # Table S1 Eq. 8.1; Armitage et al. 2013 beta = 0.035

    # ---- Water / environment (SI Table S1, S-2) -------------------------
    v_water <- fixed(45000)
    label("Exposure tank water volume (cm^3)") # Table S1 Vwater (45 L)
    c_doc <- fixed(1e-6)
    label("Dissolved organic carbon concentration in water (kg/L)") # Table S1 CDOC (humic default 1e-6; range to 1e-4)
    doc_density <- fixed(1.8)
    label("Dissolved organic carbon density (kg/L)") # Table S1 rhoDOC
    k_desorption <- fixed(0.1)
    label("First-order desorption rate constant (1/s)") # Table S1/S2 kdes; Krause & Goss 2021
    d_doc <- fixed(4.765e-6)
    label("Aqueous diffusivity of dissolved organic carbon (cm^2/s)") # deposited code D_DOC (Table S1 1.1.2, 4.77e-6)
    cwater <- fixed(1e-3)
    label("Total PFAA concentration in tank water at exposure onset (ug/cm^3)") # deposited code initial_concentration; Table S1 Cwater default 1
    water_clamp <- fixed(0)
    label("Water-dynamics switch: 0 = laboratory depleting water, 1 = constant aqueous influx (unitless)") # modified vs standard laboratory test setting (Methods)
    time_offset_growth <- fixed(0)
    label("Simulation day at t = 0, growth-curve offset (day)") # 0 for an uptake solve; set 28 to continue growth in a depuration solve
  })

  model({
    # Seconds per day: the physicochemical rate constants (Pgill, ke, kdes)
    # are per second, but the model time axis is days (Eq. 5 growth is g/day).
    sec_per_day <- 86400

    # ---- Chemical partition coefficients (linear space) from log10 ------
    kp_octanol_water <- 10^(log10_kp_octanol_water)
    kp_phospholipid_water <- 10^(log10_kp_phospholipid_water)
    kp_protein_functional_water <- 10^(log10_kp_protein_functional_water)
    kp_protein_structural_water <- 10^(log10_kp_protein_structural_water)
    knw <- 10^(lknlomw)
    kp_organic_carbon_water <- 10^(log10_kp_organic_carbon_water)

    # ---- Per-organ tissue-water partition coefficients (Eq. 8.1) --------
    # K_organ = kow*NL + kplw*PL + kfpw*FP + kspw*SP + beta_nlom*knw*NLOM + W
    k_gill <- kp_octanol_water * vf_nl_gill + kp_phospholipid_water * vf_pl_gill + kp_protein_functional_water * vf_fp_gill +
      kp_protein_structural_water * vf_sp_gill + coef_sorption_nlom * knw * vf_nlom_gill + vf_w_gill
    k_liver <- kp_octanol_water * vf_nl_liver + kp_phospholipid_water * vf_pl_liver + kp_protein_functional_water * vf_fp_liver +
      kp_protein_structural_water * vf_sp_liver + coef_sorption_nlom * knw * vf_nlom_liver + vf_w_liver
    k_kidney <- kp_octanol_water * vf_nl_kidney + kp_phospholipid_water * vf_pl_kidney + kp_protein_functional_water * vf_fp_kidney +
      kp_protein_structural_water * vf_sp_kidney + coef_sorption_nlom * knw * vf_nlom_kidney + vf_w_kidney
    k_muscle <- kp_protein_structural_water # muscle = 100% structural protein
    k_adipose <- kp_octanol_water # adipose = 100% neutral lipid
    k_blood_water <- kp_octanol_water * vf_nl_blood + kp_phospholipid_water * vf_pl_blood + kp_protein_functional_water * vf_fp_blood +
      kp_protein_structural_water * vf_sp_blood + coef_sorption_nlom * knw * vf_nlom_blood + vf_w_blood

    # Whole-tissue partition coefficient (Eq. 8), volume-weighted over the
    # tissue organs and normalized to the non-blood body fraction.
    vf_tissue <- 1 - vf_blood
    k_tissue_water <- (k_liver * vf_liver + k_kidney * vf_kidney +
      k_muscle * vf_muscle + k_adipose * vf_adipose + k_gill * vf_gill) / vf_tissue
    k_doc_water <- kp_organic_carbon_water

    # ---- Diffusivities and permeabilities (Eqs. 1-1.2, 5) ---------------
    diffusivity_aqueous_unbound <- 1.52e-4 * (mw / pfaa_density)^(-0.64) # Eq. 1.1.1 (cm^2/s)
    d_mem <- (10^(-4.13 - 0.453 * log10(mw)) * 1.348) / 10 # deposited code (cm^2/s)
    k_mem <- kp_phospholipid_water * vf_ph + kp_protein_functional_water * vf_fp # Eq. 1.2
    p_mem <- (k_mem * d_mem) / x_mem # Eq. 1.2
    p_abl <- (diffusivity_aqueous_unbound + d_doc * k_doc_water * c_doc) / x_abl # Eq. 1.1
    p_gill <- 1 / (1 / p_abl + 1 / p_mem) # Eq. 1 (series resistance)
    p_tissue <- (kp_phospholipid_water * d_mem) / x_mem # Eq. 5

    # DOC colloid volume in the tank (cm^3).
    v_doc <- c_doc * (v_water / 1000) * (1 / doc_density) * 1000

    # ---- Time-varying fish size, volumes and growth dilution (Eq. 5) ----
    t_day <- time_offset_growth + t
    fw_t <- rbase_weight_fish + growth * t_day
    v_blood <- fw_t * vf_blood
    v_tissue_vol <- fw_t * vf_tissue
    growth_dil <- growth / fw_t # 1/day, (dV/dt)/V
    v_colloids <- v_blood * (vf_lipid_blood + vf_phospholipids_blood +
      vf_protein_function_blood + vf_protein_structure_blood + vf_nonlipid_blood)

    # ---- Mass-transfer fluxes (ug/s) ------------------------------------
    m_water_blood <- p_gill * a_gill * (c_free_water - c_free_blood)
    m_blood_tissue <- p_tissue * a_tissue * (c_free_blood - c_tissue / k_tissue_water)
    m_renal_el <- kel_renal * v_blood * vf_water_blood * c_free_blood
    m_desorption_colloids <- k_desorption * v_colloids * (c_bound_blood - c_free_blood * k_blood_water)
    m_doc_water <- k_desorption * v_doc * (c_doc_water - c_free_water * k_doc_water)

    # ---- ODE system (Eqs. 1-4); concentrations in ug/cm3, time in days --
    # The flux/volume terms are per second, so each is scaled to per day by
    # sec_per_day. Renal elimination returns to the tank water. water_clamp
    # = 1 holds the two water states constant (modified / constant-influx
    # test); = 0 lets the water deplete (standard laboratory test).
    d/dt(c_free_water) <- (1 - water_clamp) *
      ((-m_water_blood + m_doc_water + m_renal_el) / v_water) * sec_per_day
    d/dt(c_doc_water) <- (1 - water_clamp) *
      ((-m_doc_water) / v_doc) * sec_per_day
    d/dt(c_free_blood) <- ((m_water_blood + m_desorption_colloids - m_blood_tissue - m_renal_el) /
      (v_blood * vf_water_blood)) * sec_per_day - c_free_blood * growth_dil
    d/dt(c_bound_blood) <- ((-m_desorption_colloids) / v_colloids) * sec_per_day -
      c_bound_blood * growth_dil
    d/dt(c_tissue) <- ((m_blood_tissue) / v_tissue_vol) * sec_per_day -
      c_tissue * growth_dil

    # ---- Initial conditions for an uptake / BCF solve -------------------
    # The total water exposure cwater splits into free and DOC-bound at t = 0
    # (Table S1 Eq. 3): c_free_water(0) = cwater / (1 + KDOC/w * CDOC). The fish
    # states default to 0. For a depuration solve set cwater = 0 (water starts
    # clean) and seed c_free_blood / c_bound_blood / c_tissue through rxSolve's
    # `inits` with the uptake end-state; both IC lines then evaluate to 0.
    c_free_water(0) <- cwater / (1 + 10^(log10_kp_organic_carbon_water) * c_doc)
    c_doc_water(0) <- cwater * 10^(log10_kp_organic_carbon_water) * c_doc / (1 + 10^(log10_kp_organic_carbon_water) * c_doc)

    # ---- Derived total concentrations and whole-body burden -------------
    # c_blood_total folds the colloid-bound mass back into the whole-blood
    # volume; c_fish is the volume-weighted whole-body concentration used for
    # the bioconcentration factor BCF = c_fish / cwater.
    c_blood_total <- (c_free_blood * v_blood * vf_water_blood +
      c_bound_blood * v_colloids) / v_blood
    c_water_total <- c_free_water + c_doc_water * v_doc / v_water
    c_fish <- (c_blood_total * v_blood + c_tissue * v_tissue_vol) /
      (v_blood + v_tissue_vol)
    # Bioconcentration factor against the nominal total water exposure. Under
    # the constant-influx setting (water_clamp = 1) solved to steady state
    # this is the aqueous-exposure BCFaq; under the depleting-water setting it
    # is the instantaneous whole-body-to-water ratio.
    bcf <- c_fish / cwater
  })
}
