VanDeVyver_2022_EGFRvIIITCB_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat, adult male Wistar). Reduced brain physiologically-based",
    "pharmacokinetic (rPBPK) model for the non-targeting 2+1 T-cell bispecific",
    "monoclonal antibody EGFRvIII-TCB (RO7428731, MW 195 kDa) in healthy rats",
    "after intravenous (15 mg/kg) and intracerebroventricular (1 and 3 mg/kg)",
    "administration. Thirteen ODE compartments: plasma (central), lumped",
    "rest-of-body tissue (vascular, endosomal unbound, endosomal FcRn-bound,",
    "endosomal free FcRn, interstitial), lymph, brain vascular, brain",
    "parenchymal ISF, and four CSF sub-compartments (lateral ventricles, third",
    "and fourth ventricles, cisterna magna, subarachnoid space). Brain",
    "endosomal recycling/degradation is omitted; net antibody entry across the",
    "BBB and BCSFB and restricted transfer between CSF and brain ISF are",
    "parameterized via logit-transformed reflection coefficients. Naive-pooled",
    "two-stage fit (no inter-individual variability; residual error magnitudes",
    "not reported). Sibling models from the same paper:",
    "VanDeVyver_2022_DP47IgG_rat_pbpk and VanDeVyver_2022_DP47TCB_rat_pbpk."
  )
  reference <- paste(
    "Van De Vyver AJ, Walz AC, Heins MS, Abdolzade-Bavil A, Kraft TE,",
    "Waldhauer I, Otteneder MB. Investigating brain uptake of a non-targeting",
    "monoclonal antibody after intravenous and intracerebroventricular",
    "administration. Front Pharmacol. 2022;13:958543.",
    "doi:10.3389/fphar.2022.958543. PMID:36105215. PMCID:PMC9465605.",
    "Physiological parameters and reduced ODE structure adapted from",
    "Chang HY et al. J Pharmacokinet Pharmacodyn. 2019;46(4):319-338",
    "(doi:10.1007/s10928-019-09641-8), Bloomingdale P et al.",
    "J Pharmacokinet Pharmacodyn. 2021;48(6):861-871",
    "(doi:10.1007/s10928-021-09776-7), and Mandikian D et al. MAbs.",
    "2018;10(8):1269-1280 (rat plasma volume).",
    sep = " "
  )
  vignette <- "VanDeVyver_2022_mab_brain_uptake_rat_pbpk"
  dosing <- c("central", "brain_csf_lv")
  paper_specific_parameters <- c("qb_csf", "qb_isf", "k_clupt", "f_recycling_vascular")

  units <- list(time = "h", dosing = "nmol", concentration = "nM")

  # All 13 ODE states hold molar amounts (nmol); concentrations (nM = nmol/L)
  # are obtained by dividing by the physiological compartment volume (L).
  compartmentData <- list(
    central = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "serum", verified = TRUE),
    tissue_vasc = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "tissue", verified = TRUE),
    tissue_endosome_unbound = list(
      analyte = "EGFRvIII-TCB (unbound)",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    tissue_endosome_bound = list(
      analyte = "EGFRvIII-TCB-FcRn complex",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    tissue_fcrn = list(analyte = "free FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    tissue_isf = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "tissue", verified = TRUE),
    lymph = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "lymph", verified = TRUE),
    brain_vascular = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "plasma", verified = TRUE),
    brain_isf = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "brain ISF", verified = TRUE),
    brain_csf_lv = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "EGFRvIII-TCB", units = "nmol", specimen = "CSF", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (Wistar, Crl:WI)",
    n_subjects = 15L,
    n_studies = 1L,
    weight_range = "272-336 g (overall 25-rat study; 310 g mean weight assumed for rat plasma volume)",
    sex_female_pct = 0,
    disease_state = "healthy adult male Wistar rats (no target cross-reactivity in rat)",
    dose_range = "15 mg/kg IV (tail vein, 5 mL/kg) or 1 and 3 mg/kg ICV (right lateral ventricle, 3 uL/min at 20 mg/mL)",
    regions = "Groningen, Netherlands (CRL Groningen)",
    notes = paste(
      "Methods 2.3.1, 2.3.3, and 2.5.3: 15 adult male Wistar rats across",
      "three EGFRvIII-TCB dosing arms (15 mg/kg IV, 3 mg/kg ICV, 1 mg/kg ICV;",
      "n = 5 per arm implied from 25 total rats minus 5 DP47-IgG and 5",
      "DP47-TCB). Serial sampling over 48 h in serum (jugular vein), CSF",
      "(cisterna magna), and prefrontal-cortex ISF (large-pore push-pull",
      "microdialysis, 14% in vitro recovery). Naive-pooled fit without",
      "inter-individual variability; MW = 195 kDa (dose in nmol = mg/kg *",
      "BW_kg / 195 * 1000)."
    )
  )

  ini({
    # ============================================================
    # Estimated drug-dependent parameters (Van De Vyver 2022 Table 3).
    # Stage 1: kdeg estimated from IV serum PK (proportional error).
    # Stage 2: kdeg held at Stage 1 estimate; three logit-transformed
    # reflection coefficients estimated simultaneously from IV + ICV
    # CSF and brain ISF PK (constant/additive error).
    # ============================================================
    lkdeg <- log(82.4); label("Endosomal degradation rate constant of unbound antibody kdeg (1/h)") # Table 3, EGFRvIII-TCB: kdeg = 82.4 1/h (CV 57.5%)
    logitreflection_vascular_bbb <- log(0.9853 / (1 - 0.9853)); label("Logit-transformed net reflection coefficient across BBB sigma_uptake,BBB (unitless)") # Table 3, EGFRvIII-TCB: sigma_uptake,BBB = 0.9853 (CV 23.99%; logit-transformed)
    logitreflection_vascular_bcsfb <- log(0.9767 / (1 - 0.9767)); label("Logit-transformed net reflection coefficient across BCSFB sigma_uptake,BCSFB (unitless)") # Table 3, EGFRvIII-TCB: sigma_uptake,BCSFB = 0.9767 (CV 29.11%; logit-transformed)
    logitreflection_csf_isf <- log(0.9994 / (1 - 0.9994)); label("Logit-transformed reflection coefficient across CSF-ISF barrier sigma_CSF_ISF (unitless)") # Table 3, EGFRvIII-TCB: sigma_CSF_ISF = 0.9994 (CV 7.044%; logit-transformed)

    # ============================================================
    # Fixed rat physiological parameters (Van De Vyver 2022 Table 1;
    # taken from Chang 2019 / Bloomingdale 2021 except Plasma from
    # Mandikian 2018 assuming 310 g rat and Hct = 0.45).
    # ============================================================
    # Volumes (L)
    v_plasma <- fixed(0.0067); label("Rat plasma volume (L)") # Table 1: Plasma = 0.0067 L (Mandikian 2018; 310 g rat, Hct 0.45)
    v_tissue_v <- fixed(0.0079); label("Plasma volume in peripheral tissue vasculature (L)") # Table 1: TissueVasc = 0.0079 L (Chang 2019 / Bloomingdale 2021)
    v_tissue_e <- fixed(0.0013); label("Volume of peripheral tissue endosomal space (L)") # Table 1: TissueEndo = 0.0013 L (Chang 2019 / Bloomingdale 2021)
    v_tissue_i <- fixed(0.0483); label("Volume of peripheral tissue interstitial fluid (L)") # Table 1: TissueISF = 0.0483 L (Chang 2019 / Bloomingdale 2021)
    v_lymph <- fixed(0.0011); label("Lymph compartment volume (L)") # Table 1: Lymph = 0.0011 L (Chang 2019 / Bloomingdale 2021)
    v_brain_v <- fixed(5.02e-5); label("Plasma volume in brain vasculature (L)") # Table 1: BrainVasc = 5.02e-5 L (Chang 2019)
    v_brain_i <- fixed(4.1e-4); label("Volume of brain interstitial fluid (L)") # Table 1: BrainISF = 4.1e-4 L (Chang 2019)
    v_lateral_ventricle <- fixed(5e-5); label("Combined volume of both lateral ventricles (L)") # Table 1: LV = 5e-5 L (Chang 2019)
    v_tfv <- fixed(5e-5); label("Volume of third and fourth ventricles (L)") # Table 1: TFV = 5e-5 L (Chang 2019)
    v_cisterna_magna <- fixed(1.7e-5); label("Volume of cisterna magna (L)") # Table 1: CM = 1.7e-5 L (Chang 2019)
    v_subarachnoid_space <- fixed(1.8e-4); label("Volume of subarachnoid space (L)") # Table 1: SAS = 1.8e-4 L (Chang 2019)

    # Physiological flows (L/h)
    q_peripheral_tissue <- fixed(2.88); label("Peripheral tissue plasma flow rate (L/h)") # Table 1: Qt = 2.88 L/h (Chang 2019 / Bloomingdale 2021)
    q_brain <- fixed(0.0653); label("Brain plasma flow rate (L/h)") # Table 1: Qb = 0.0653 L/h (Chang 2019 / Bloomingdale 2021)
    q_peripheral_tissue_lymph <- fixed(0.0058); label("Peripheral tissue lymph flow rate (L/h)") # Table 1: Lt = 0.0058 L/h (Chang 2019 / Bloomingdale 2021)
    q_brain_lymph <- fixed(1.62e-4); label("Brain lymph flow rate (L/h)") # Table 1: Lb = 1.62e-4 L/h (QBCSF + QBISF; Chang 2019)
    qb_csf <- fixed(1.32e-4); label("CSF production and circulation flow rate (L/h)") # Table 1: QBCSF = 1.32e-4 L/h (Chang 2019)
    qb_isf <- fixed(3.0e-5); label("Brain ISF production and circulation flow rate (L/h)") # Table 1: QBISF = 3.0e-5 L/h (Chang 2019)

    # Peripheral tissue endosomal uptake and FcRn kinetics
    k_clupt <- fixed(0.55); label("Uptake rate constant of antibody into peripheral tissue endosomal space (1/h)") # Table 1: kCLupT = 0.55 1/h (Bloomingdale 2021)
    fcrn_ss <- fixed(49800); label("Steady-state FcRn concentration in tissue endosomes (nM)") # Table 1: FcRnSS = 49,800 (printed as nM/L typo; Chang 2019 / Bloomingdale 2021 = 4.98e-5 M = 49,800 nM)
    f_recycling_vascular <- fixed(0.715); label("Fraction of FcRn-bound antibody recycled back to vascular space (fraction)") # Table 1: FR = 0.715 (Chang 2019 / Bloomingdale 2021)
    kon_fcrn <- fixed(0.8); label("FcRn association rate constant (1/nM/h)") # Table 1: kon,FcRn = 0.8 (printed as nM/h typo; Chang 2019 / Bloomingdale 2021 = 8.00e8 1/M/h = 0.8 1/nM/h)
    koff_fcrn <- fixed(144); label("FcRn dissociation rate constant (1/h)") # Table 1: Koff,FcRn = 144 1/h (Chang 2019 / Bloomingdale 2021)

    # Fixed physiological reflection coefficients
    reflection_vascular_peripheral_tissue <- fixed(0.9212); label("Vascular reflection coefficient for peripheral tissue ISF (unitless)") # Table 1: sigma_TV = 0.9212 (Bloomingdale 2021)
    reflection_lymph_peripheral_tissue <- fixed(0.2); label("Lymphatic reflection coefficient from peripheral tissue ISF (unitless)") # Table 1: sigma_TL = 0.2 (Chang 2019 / Bloomingdale 2021)
    reflection_lymph_brain_isf <- fixed(0.2); label("Reflection coefficient on outflow from brain ISF (unitless)") # Table 1: sigma_BISF = 0.2 (Chang 2019 / Bloomingdale 2021)
    reflection_lymph_subarachnoid <- fixed(0.2); label("Reflection coefficient on outflow from subarachnoid space (unitless)") # Table 1: sigma_CSF = 0.2 (Chang 2019 / Bloomingdale 2021)

    # Residual error: Section 2.5.3 specifies proportional error for serum and
    # constant (additive) error for CSF and brain ISF, but does not report
    # numerical error magnitudes.
    propSd <- fixed(0); label("Proportional residual error, serum; not published (fraction)") # Methods 2.5.3: proportional error model for serum; magnitude not reported
    addSd_Ccsf <- fixed(0); label("Additive residual error, cisterna magna CSF; not published (nM)") # Methods 2.5.3: constant error model for CSF; magnitude not reported
    addSd_Cisf <- fixed(0); label("Additive residual error, brain ISF; not published (nM)") # Methods 2.5.3: constant error model for brain ISF; magnitude not reported
  })

  model({
    # 1. Back-transform estimated parameters
    kdeg <- exp(lkdeg)
    reflection_vascular_bbb <- expit(logitreflection_vascular_bbb)
    reflection_vascular_bcsfb <- expit(logitreflection_vascular_bcsfb)
    reflection_csf_isf <- expit(logitreflection_csf_isf)

    # 2. Derived physiological rates and ventricular split fraction
    # CLupT = kCLupT * V_TissueEndo (Bloomingdale 2021 Eq. 6)
    clup_t <- k_clupt * v_tissue_e
    # Fraction of ventricular inflow entering LV vs TFV (Chang 2019 Eq. 9 note:
    # fLV = V_LV / (V_LV + V_TFV) = 0.5 in rat)
    f_lv <- v_lateral_ventricle / (v_lateral_ventricle + v_tfv)

    # 3. Compartment concentrations (nM = nmol / L)
    c_p <- central / v_plasma
    c_tv <- tissue_vasc / v_tissue_v
    c_tissue_endosome_unbound <- tissue_endosome_unbound / v_tissue_e
    c_tissue_endosome_bound <- tissue_endosome_bound / v_tissue_e
    c_fcrn <- tissue_fcrn / v_tissue_e
    c_ti <- tissue_isf / v_tissue_i
    c_l <- lymph / v_lymph
    c_bv <- brain_vascular / v_brain_v
    c_bi <- brain_isf / v_brain_i
    c_lv <- brain_csf_lv / v_lateral_ventricle
    c_tfv <- brain_csf_tfv / v_tfv
    c_cm <- brain_csf_cm / v_cisterna_magna
    c_sas <- brain_csf_sas / v_subarachnoid_space

    # 4. 13-ODE reduced brain PBPK system (Van De Vyver 2022 Figure 3;
    #    systemic/tissue ODEs from Bloomingdale 2021 Fig. 2 Eqs. 1-5, 13-14;
    #    brain/CSF ODEs from Chang 2019 Eqs. 4, 7, 11-14 with brain endosomes
    #    removed and sigma_CSF_ISF applied to CSF-ISF transfer).
    d/dt(central) <- (q_peripheral_tissue - q_peripheral_tissue_lymph) * c_tv + (q_brain - q_brain_lymph) * c_bv + (q_peripheral_tissue_lymph + q_brain_lymph) * c_l -
      q_peripheral_tissue * c_p - q_brain * c_p
    d/dt(tissue_vasc) <- q_peripheral_tissue * c_p - (q_peripheral_tissue - q_peripheral_tissue_lymph) * c_tv - (1 - reflection_vascular_peripheral_tissue) * q_peripheral_tissue_lymph * c_tv -
      clup_t * c_tv + clup_t * f_recycling_vascular * c_tissue_endosome_bound
    d/dt(tissue_endosome_unbound) <- clup_t * (c_tv + c_ti) +
      v_tissue_e * (-kon_fcrn * c_tissue_endosome_unbound * c_fcrn + koff_fcrn * c_tissue_endosome_bound - kdeg * c_tissue_endosome_unbound)
    d/dt(tissue_endosome_bound) <- v_tissue_e * (kon_fcrn * c_tissue_endosome_unbound * c_fcrn - koff_fcrn * c_tissue_endosome_bound) -
      clup_t * c_tissue_endosome_bound
    d/dt(tissue_fcrn) <- -v_tissue_e * (kon_fcrn * c_tissue_endosome_unbound * c_fcrn - koff_fcrn * c_tissue_endosome_bound) +
      clup_t * c_tissue_endosome_bound
    d/dt(tissue_isf) <- (1 - reflection_vascular_peripheral_tissue) * q_peripheral_tissue_lymph * c_tv - (1 - reflection_lymph_peripheral_tissue) * q_peripheral_tissue_lymph * c_ti +
      clup_t * (1 - f_recycling_vascular) * c_tissue_endosome_bound - clup_t * c_ti
    d/dt(lymph) <- (1 - reflection_lymph_peripheral_tissue) * q_peripheral_tissue_lymph * c_ti + (1 - reflection_lymph_subarachnoid) * qb_csf * c_sas +
      (1 - reflection_lymph_brain_isf) * qb_isf * c_bi - (q_peripheral_tissue_lymph + q_brain_lymph) * c_l

    d/dt(brain_vascular) <- q_brain * c_p - (q_brain - q_brain_lymph) * c_bv -
      (1 - reflection_vascular_bbb) * qb_isf * c_bv - (1 - reflection_vascular_bcsfb) * qb_csf * c_bv
    d/dt(brain_isf) <- (1 - reflection_vascular_bbb) * qb_isf * c_bv - (1 - reflection_lymph_brain_isf) * qb_isf * c_bi -
      (1 - reflection_csf_isf) * qb_isf * c_bi + (1 - reflection_csf_isf) * qb_isf * c_sas
    d/dt(brain_csf_lv) <- f_lv * (1 - reflection_vascular_bcsfb) * qb_csf * c_bv +
      f_lv * (1 - reflection_csf_isf) * qb_isf * c_bi - (f_lv * qb_csf + f_lv * qb_isf) * c_lv
    d/dt(brain_csf_tfv) <- (1 - f_lv) * (1 - reflection_vascular_bcsfb) * qb_csf * c_bv +
      (1 - f_lv) * (1 - reflection_csf_isf) * qb_isf * c_bi +
      (f_lv * qb_csf + f_lv * qb_isf) * c_lv - q_brain_lymph * c_tfv
    d/dt(brain_csf_cm) <- q_brain_lymph * (c_tfv - c_cm)
    d/dt(brain_csf_sas) <- q_brain_lymph * c_cm - (1 - reflection_lymph_subarachnoid) * qb_csf * c_sas -
      (1 - reflection_csf_isf) * qb_isf * c_sas

    # 5. Initial condition for free FcRn in peripheral tissue endosomes
    tissue_fcrn(0) <- fcrn_ss * v_tissue_e

    # 6. Observations (yellow-shaded measurement sites in Figure 3)
    Cc <- c_p
    Ccsf <- c_cm
    Cisf <- c_bi

    Cc ~ prop(propSd)
    Ccsf ~ add(addSd_Ccsf)
    Cisf ~ add(addSd_Cisf)
  })
}
