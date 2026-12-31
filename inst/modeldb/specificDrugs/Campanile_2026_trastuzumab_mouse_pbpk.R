Campanile_2026_trastuzumab_mouse_pbpk <- function() {
  description <- paste0(
    "PBPK (whole-body two-pore, 16 tissues including tumour and lymph node, 88 ODE states). ",
    "Preclinical (mouse, 28 g standard physiology). ",
    "Multiscale model for mRNA-LNP-encoded and recombinant trastuzumab (anti-HER2 IgG) ",
    "calibrated to Rybakova et al. (2019). ",
    "Couples the Sepp et al. (2019) two-pore antibody PBPK platform (with endosomal FcRn binding and recycling) ",
    "to a phenomenological LNP-mRNA circulation chain (Nc = 6 compartments), hepatic endosomal escape, ",
    "intracellular mRNA degradation, and translation into the liver interstitium. ",
    "Dose lnp_blood (ug mRNA) for the mRNA-LNP formulation or plasma (ug antibody) for the recombinant ",
    "protein; Cc reports blood antibody concentration (ug/mL), matching the SimBiology active observable Plasma_g_L."
  )
  reference <- paste0(
    "Campanile E, Pettina E, Giampiccolo S, Leonardelli L, Marchetti L. ",
    "Physiologically based pharmacokinetic modeling of mRNA therapeutics: ",
    "A multiscale framework for LNP and antibody trafficking in mice. ",
    "Mol Ther Nucleic Acids. 2026;37(3):103002. doi:10.1016/j.omtn.2026.103002. ",
    "MATLAB SimBiology deposit at https://github.com/cosbi-research/Campanile_et_al_PBPKmRNATherapeutics ",
    "(model PBPK_mRNA_Rybakova2019, variant mouse_Ryba19_chain6)."
  )
  vignette <- "Campanile_2026_mRNA_antibodies_pbpk"
  units <- list(time = "h", dosing = "ug", concentration = "ug/mL")
  dosing <- c("lnp_blood", "plasma")

  # Sepp 2019 resolves the lumped gut vascular space (vp_gut) and full
  # vascular/interstitial/endosomal subcompartments of the lymph node
  # (*_lnode), and Campanile 2026 adds a phenomenological LNP circulation
  # chain (lnp_blood, lnp_other2..Nc) not in the canonical compartment list.
  paper_specific_compartments <- c(
    "vp_gut",
    "vp_lnode",
    "is_lnode",
    "lnode_endosome_unbound",
    "lnode_endosome_bound",
    "lnode_fcrn_unbound",
    "lnp_blood",
    "lnp_other2",
    "lnp_other3",
    "lnp_other4",
    "lnp_other5",
    "lnp_other6"
  )
  paper_specific_parameters <- c(
    "sf_v_interstitial",
    "lkchain",
    "lk_recycling_fcrn",
    "lktransfer",
    "lktranslate",
    "f_endosomal_escape"
  )

  # All antibody and LNP/mRNA ODE states are amounts in ug; free endosomal
  # FcRn states (when present) are amounts in pmol.
  compartmentData <- list(
    plasma = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_heart = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_lung = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_muscle = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_skin = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_adipose = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_bone = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_brain = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_thymus = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_other = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_kidney = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_liver = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_gut = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_pancreas = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_spleen = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_lnode = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    vp_tumor = list(analyte = "trastuzumab", units = "ug", specimen = "plasma", verified = TRUE),
    is_heart = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_adipose = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_brain = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_thymus = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_other = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_gut = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_pancreas = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "trastuzumab", units = "ug", specimen = "tissue", verified = TRUE),
    is_lnode = list(analyte = "trastuzumab", units = "ug", specimen = "lymph", verified = TRUE),
    is_tumor = list(analyte = "trastuzumab", units = "ug", specimen = "tumor", verified = TRUE),
    heart_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    lung_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    muscle_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    skin_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    adipose_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    bone_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    brain_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    thymus_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    other_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    kidney_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    liver_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    gut_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    pancreas_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    spleen_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    lnode_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    tumor_endosome_unbound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    heart_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    lung_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    muscle_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    skin_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    adipose_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    bone_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    brain_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    thymus_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    other_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    kidney_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    liver_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    gut_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    pancreas_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    spleen_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    lnode_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    tumor_endosome_bound = list(analyte = "trastuzumab", units = "ug", specimen = "endosome", verified = TRUE),
    heart_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    lung_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    muscle_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    skin_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    adipose_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    bone_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    brain_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    thymus_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    other_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    kidney_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    liver_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    gut_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    pancreas_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    spleen_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    lnode_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    tumor_fcrn_unbound = list(analyte = "FcRn", units = "pmol", specimen = "endosome", verified = TRUE),
    lnp_blood = list(analyte = "LNP-mRNA", units = "ug", specimen = "whole blood", verified = TRUE),
    lnp_other2 = list(analyte = "LNP-mRNA", units = "ug", specimen = "tissue", verified = TRUE),
    lnp_other3 = list(analyte = "LNP-mRNA", units = "ug", specimen = "tissue", verified = TRUE),
    lnp_other4 = list(analyte = "LNP-mRNA", units = "ug", specimen = "tissue", verified = TRUE),
    lnp_other5 = list(analyte = "LNP-mRNA", units = "ug", specimen = "tissue", verified = TRUE),
    lnp_other6 = list(analyte = "LNP-mRNA", units = "ug", specimen = "tissue", verified = TRUE),
    mrna_liver = list(analyte = "mRNA", units = "ug", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "mouse (28 g standard physiology)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "28 g reference mouse (Sepp et al. 2019 physiological parameter set; doses normalized as d * 28 g / w)",
    disease_state = "Oncology preclinical mouse model (anti-HER2 IgG trastuzumab from Rybakova et al. 2019; 0.225 mL tumour compartment carried in the Sepp 2019 physiology).",
    dose_range = "Single IV bolus (28 g mouse): recombinant trastuzumab 8 mg/kg (224 ug; deposit 1.5135e-9 mol = 227.0 ug); mRNA-LNP training 2 mg/kg (56 ug); validation 0.5, 1, and 2 mg/kg (14, 28, and 56 ug).",
    notes = paste0(
      "Calibrated in two sequential steps to published mouse PK profiles from Rybakova et al. (2019) ",
      "(Table 2 and Figure 4): Step 1 estimates antibody-specific PBPK parameters on recombinant ",
      "antibody data; Step 2 fixes those parameters and estimates the LNP-mRNA layer parameters ",
      "on single-dose mRNA-LNP data with chain length Nc chosen by modified BIC (BICnew). ",
      "Validated against independent dose levels or multi-dose schedules."
    ),
    scope_note = paste0(
      "Deterministic mechanistic PBPK platform: no between-subject random effects and no ",
      "residual-error magnitude are reported. The shaded validation bands in Figure 4 come from ",
      "a 10,000-replicate Monte Carlo parameter perturbation (normal N(mu, (0.2*mu)^2) on kup, ",
      "kd, kdeg, kdegmRNA, kchain, ktransfer, and ktranslate), reproduced in the vignette ",
      "rather than encoded as etas here."
    )
  )

  ini({
    # --- Antibody-specific PBPK parameters (Step 1 calibration, Table 3) ---
    lkup <- log(0.071035); label("Non-specific endosomal pinocytotic uptake rate constant (1/h)")  # Table 3 kup = 0.07104 1/h; deposit mouse_Ryba19_chain6 Kup = 0.071035
    lkd <- log(4.771e-05); label("Antibody-FcRn equilibrium dissociation constant (mol/L)")  # Table 3 kd = 4.771e-5 M; deposit mouse_Ryba19_chain6 Kd_FcRn = 4.771e-05
    sf_v_interstitial <- 0.5; label("Interstitial volume scaling factor (unitless)")  # Table 3 Iadj = 0.5 (fitted on [0.5, 1]); deposit I_adjust = 0.5

    # --- LNP-mRNA layer fitted parameters (Step 2 calibration, Table 3 & Table S1) ---
    lkchain <- log(0.084455); label("LNP circulation transit-chain rate constant (1/h)")  # Table 3 kchain = 0.08446 1/h (95% CI [0.031762, 0.15571]); deposit kchain_LNP = 0.084455
    lktransfer <- log(0.094935); label("LNP transfer rate from blood to liver hepatocytes (1/h)")  # Table 3 ktransfer = 0.09494 1/h (95% CI [0.047967, 0.15395]); deposit ktransfer_LNP = 0.094935
    lktranslate <- log(23.016); label("Hepatic mRNA translation and secretion efficacy rate (1/h)")  # Table 3 ktranslate = 23.02 1/h (95% CI [19.257, 26.774]); deposit keff_mRna = 23.016

    # --- Literature-fixed LNP-mRNA parameters (Table 1) ---
    f_endosomal_escape <- fixed(0.02); label("Endosomal escape fraction of LNP-delivered mRNA in hepatocytes (fraction)")  # Table 1 FRescape = 0.02 (Liu et al.); deposit k_escape_LNP = 0.02
    lkdeg_mrna <- fixed(log(0.0693)); label("Hepatic mRNA degradation rate constant (1/h)")  # Table 1 kdegmRNA = 0.0693 1/h (Yang et al.); deposit kdeg_mRna = 0.0693

    # --- Upstream Sepp et al. (2019) system constants (from authors deposit) ---
    lkdeg <- fixed(log(152.8)); label("Endosomal antibody lysosomal degradation rate constant (1/h)")  # Deposit kdeg = 152.8 1/h (Sepp et al. 2019)
    lk_recycling_fcrn <- fixed(log(11.7)); label("Endosomal FcRn-antibody complex recycling rate constant (1/h)")  # Deposit krec_IgG = 11.7 1/h (Sepp et al. 2019)
    lfcrn <- fixed(log(9e-6)); label("Endosomal FcRn concentration (mol/L)")  # Deposit C_FcRn = 9e-6 M (Sepp et al. 2019)
    lkon <- fixed(log(1e9)); label("FcRn-IgG association rate constant (1/M/h)")  # Deposit kon_FcRn = 1e9 1/(M*h) (Sepp et al. 2019)

    # No residual-error magnitude is reported; deterministic least-squares fit.
    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)")
  })

  model({
    # === 1. Back-transform parameters =========================================
    kup <- exp(lkup)
    kchain <- exp(lkchain)
    ktransfer <- exp(lktransfer)
    ktranslate <- exp(lktranslate)
    kdeg_mrna <- exp(lkdeg_mrna)
    kdeg <- exp(lkdeg)
    fr <- 0.715  # Deposit FR = 0.715 (endosomal uptake/recycling split)
    kd <- exp(lkd)
    k_recycling_fcrn <- exp(lk_recycling_fcrn)
    fcrn_nM <- exp(lfcrn) * 1e9
    kon_nM <- exp(lkon) * 1e-9
    koff <- exp(lkon) * kd / 10.0  # Deposit koff_FcRn = kon_FcRn * Kd_FcRn / avidity_FcRn (avidity = 10)
    krec_ei <- k_recycling_fcrn * fr           # Deposit krecEI_IgG = krec_IgG * FR (into interstitium)
    krec_ev <- k_recycling_fcrn * (1 - fr)     # Deposit krecEV_IgG = krec_IgG * (1 - FR) (into vascular)
    mw_kda <- 150.0    # Table 2 MW = 150 kDa; deposit MWkDa_Drug = 150

    # === 2. Mouse (28 g) physiology & pre-evaluated two-pore constants ========
    # Exact double-precision two-pore transport coefficients for MW = 150.0 kDa
    # (Stokes radius ae_Drug = 5.696172 nm) evaluated from the Sepp (2019) /
    # Campanile (2026) SimBiology rules: v2Pi_org = conv_org * c_va + diff_org * (c_va - c_in),
    # where conv_org = (1 - sL)*JL + (1 - sS)*JS and diff_org = PSL*PeL/(exp(PeL)-1) + PSS*PeS/(exp(PeS)-1).
    # Volumes in mL, flows and clearances in mL/h.
    v_bl <- 0.379493538182      # Table 1 Vbl = 0.379 mL; deposit bl
    v_bl_va <- 0.208721446  # Deposit bl_va = 0.55 * bl
    s_i <- 0.204287232362              # Interstitial reflection coefficient (rI = 25 nm)
    cl_gfr <- 2.64564692369e-07        # Renal glomerular clearance Qgfr * Tgfr (Qgfr = 14.4 mL/h, Tgfr = 1.83725e-08)
    c_bl_va <- plasma / v_bl_va

    # heart (deposit 'he')
    v_va_he <- 0.005698; v_in_he <- sf_v_interstitial * 0.0217; v_en_he <- 0.0007602
    q_he <- 36.498; l_he <- 0.0047321030058
    c_va_he <- vp_heart / v_va_he; c_in_he <- is_heart / v_in_he
    v2pi_he <- 0.00166413215087 * c_va_he + 8.04451334429e-06 * (c_va_he - c_in_he)
    v2e_he <- fr * kup * v_en_he; i2e_he <- (1 - fr) * kup * v_en_he
    bind_pmol_he <- kon_nM * ((heart_endosome_unbound / v_en_he) * 1000 / mw_kda) * (heart_fcrn_unbound / v_en_he) * v_en_he - koff * (heart_endosome_bound * 1000 / mw_kda)
    bind_ug_he <- bind_pmol_he * mw_kda / 1000
    # lung (deposit 'lu')
    v_va_lu <- 0.0295; v_in_lu <- sf_v_interstitial * 0.0384; v_en_lu <- 0.00102
    q_lu <- 372.999; l_lu <- 0.00240284876821
    c_va_lu <- vp_lung / v_va_lu; c_in_lu <- is_lung / v_in_lu
    v2pi_lu <- 0.00119037537935 * c_va_lu + 7.5157271415e-06 * (c_va_lu - c_in_lu)
    v2e_lu <- fr * kup * v_en_lu; i2e_lu <- (1 - fr) * kup * v_en_lu
    bind_pmol_lu <- kon_nM * ((lung_endosome_unbound / v_en_lu) * 1000 / mw_kda) * (lung_fcrn_unbound / v_en_lu) * v_en_lu - koff * (lung_endosome_bound * 1000 / mw_kda)
    bind_ug_lu <- bind_pmol_lu * mw_kda / 1000
    # muscle (deposit 'mu')
    v_va_mu <- 0.243936; v_in_mu <- sf_v_interstitial * 1.47; v_en_mu <- 0.0565936
    q_mu <- 86.13; l_mu <- 0.201777324667
    c_va_mu <- vp_muscle / v_va_mu; c_in_mu <- is_muscle / v_in_mu
    v2pi_mu <- 0.050376090361 * c_va_mu + 0.000225794206813 * (c_va_mu - c_in_mu)
    v2e_mu <- fr * kup * v_en_mu; i2e_mu <- (1 - fr) * kup * v_en_mu
    bind_pmol_mu <- kon_nM * ((muscle_endosome_unbound / v_en_mu) * 1000 / mw_kda) * (muscle_fcrn_unbound / v_en_mu) * v_en_mu - koff * (muscle_endosome_bound * 1000 / mw_kda)
    bind_ug_mu <- bind_pmol_mu * mw_kda / 1000
    # skin (deposit 'sk')
    v_va_sk <- 0.18557; v_in_sk <- sf_v_interstitial * 1.66; v_en_sk <- 0.0250936
    q_sk <- 27.819; l_sk <- 0.047734600725
    c_va_sk <- vp_skin / v_va_sk; c_in_sk <- is_skin / v_in_sk
    v2pi_sk <- 0.0119175064068 * c_va_sk + 5.34162910824e-05 * (c_va_sk - c_in_sk)
    v2e_sk <- fr * kup * v_en_sk; i2e_sk <- (1 - fr) * kup * v_en_sk
    bind_pmol_sk <- kon_nM * ((skin_endosome_unbound / v_en_sk) * 1000 / mw_kda) * (skin_fcrn_unbound / v_en_sk) * v_en_sk - koff * (skin_endosome_bound * 1000 / mw_kda)
    bind_ug_sk <- bind_pmol_sk * mw_kda / 1000
    # adipose (deposit 'ad')
    v_va_ad <- 0.024486; v_in_ad <- sf_v_interstitial * 0.337; v_en_ad <- 0.0099078
    q_ad <- 13.431; l_ad <- 0.0097960102677
    c_va_ad <- vp_adipose / v_va_ad; c_in_ad <- is_adipose / v_in_ad
    v2pi_ad <- 0.00344494944779 * c_va_ad + 1.66530895931e-05 * (c_va_ad - c_in_ad)
    v2e_ad <- fr * kup * v_en_ad; i2e_ad <- (1 - fr) * kup * v_en_ad
    bind_pmol_ad <- kon_nM * ((adipose_endosome_unbound / v_en_ad) * 1000 / mw_kda) * (adipose_fcrn_unbound / v_en_ad) * v_en_ad - koff * (adipose_endosome_bound * 1000 / mw_kda)
    bind_ug_ad <- bind_pmol_ad * mw_kda / 1000
    # bone (deposit 'bo')
    v_va_bo <- 0.044506; v_in_bo <- sf_v_interstitial * 0.525; v_en_bo <- 0.0141204
    q_bo <- 15.18; l_bo <- 0.102579168935
    c_va_bo <- vp_bone / v_va_bo; c_in_bo <- is_bone / v_in_bo
    v2pi_bo <- 0.0714905202051 * c_va_bo + 0.00498793137676 * (c_va_bo - c_in_bo)
    v2e_bo <- fr * kup * v_en_bo; i2e_bo <- (1 - fr) * kup * v_en_bo
    bind_pmol_bo <- kon_nM * ((bone_endosome_unbound / v_en_bo) * 1000 / mw_kda) * (bone_fcrn_unbound / v_en_bo) * v_en_bo - koff * (bone_endosome_bound * 1000 / mw_kda)
    bind_ug_bo <- bind_pmol_bo * mw_kda / 1000
    # brain (deposit 'br')
    v_va_br <- 0.009702; v_in_br <- sf_v_interstitial * 0.0791784; v_en_br <- 0.0021994
    q_br <- 11.781; l_br <- 0.00066910288271
    c_va_br <- vp_brain / v_va_br; c_in_br <- is_brain / v_in_br
    v2pi_br <- 0.000235302489821 * c_va_br + 1.13746616717e-06 * (c_va_br - c_in_br)
    v2e_br <- fr * kup * v_en_br; i2e_br <- (1 - fr) * kup * v_en_br
    bind_pmol_br <- kon_nM * ((brain_endosome_unbound / v_en_br) * 1000 / mw_kda) * (brain_fcrn_unbound / v_en_br) * v_en_br - koff * (brain_endosome_bound * 1000 / mw_kda)
    bind_ug_br <- bind_pmol_br * mw_kda / 1000
    # thymus (deposit 'th')
    v_va_th <- 0.000616; v_in_th <- sf_v_interstitial * 0.00153; v_en_th <- 4.76e-05
    q_th <- 1.188; l_th <- 6.23206992111e-05
    c_va_th <- vp_thymus / v_va_th; c_in_th <- is_thymus / v_in_th
    v2pi_th <- 2.19162345145e-05 * c_va_th + 1.05944375221e-07 * (c_va_th - c_in_th)
    v2e_th <- fr * kup * v_en_th; i2e_th <- (1 - fr) * kup * v_en_th
    bind_pmol_th <- kon_nM * ((thymus_endosome_unbound / v_en_th) * 1000 / mw_kda) * (thymus_fcrn_unbound / v_en_th) * v_en_th - koff * (thymus_endosome_bound * 1000 / mw_kda)
    bind_ug_th <- bind_pmol_th * mw_kda / 1000
    # other (deposit 'ot')
    v_va_ot <- 0.00759375; v_in_ot <- sf_v_interstitial * 0.0161165456322; v_en_ot <- 0.0004123959
    q_ot <- 1.0889999995; l_ot <- 0.000268925083927
    c_va_ot <- vp_other / v_va_ot; c_in_ot <- is_other / v_in_ot
    v2pi_ot <- 9.45725141211e-05 * c_va_ot + 4.57169132543e-07 * (c_va_ot - c_in_ot)
    v2e_ot <- fr * kup * v_en_ot; i2e_ot <- (1 - fr) * kup * v_en_ot
    bind_pmol_ot <- kon_nM * ((other_endosome_unbound / v_en_ot) * 1000 / mw_kda) * (other_fcrn_unbound / v_en_ot) * v_en_ot - koff * (other_endosome_bound * 1000 / mw_kda)
    bind_ug_ot <- bind_pmol_ot * mw_kda / 1000
    # kidney (deposit 'ki')
    v_va_ki <- 0.028952; v_in_ki <- sf_v_interstitial * 0.0788; v_en_ki <- 0.0026278
    q_ki <- 68.508; l_ki <- 0.00114588706704
    c_va_ki <- vp_kidney / v_va_ki; c_in_ki <- is_kidney / v_in_ki
    v2pi_ki <- 0.000174246733626 * c_va_ki + 5.29479522371e-09 * (c_va_ki - c_in_ki)
    v2e_ki <- fr * kup * v_en_ki; i2e_ki <- (1 - fr) * kup * v_en_ki
    bind_pmol_ki <- kon_nM * ((kidney_endosome_unbound / v_en_ki) * 1000 / mw_kda) * (kidney_fcrn_unbound / v_en_ki) * v_en_ki - koff * (kidney_endosome_bound * 1000 / mw_kda)
    bind_ug_ki <- bind_pmol_ki * mw_kda / 1000
    # liver (deposit 'li')
    v_va_li <- 0.109186; v_in_li <- sf_v_interstitial * 0.385; v_en_li <- 0.0096264
    q_li <- 10.263; l_li <- 0.107955121641
    c_va_li <- vp_liver / v_va_li; c_in_li <- is_liver / v_in_li
    v2pi_li <- 0.075237183972 * c_va_li + 0.00524933808786 * (c_va_li - c_in_li)
    v2e_li <- fr * kup * v_en_li; i2e_li <- (1 - fr) * kup * v_en_li
    bind_pmol_li <- kon_nM * ((liver_endosome_unbound / v_en_li) * 1000 / mw_kda) * (liver_fcrn_unbound / v_en_li) * v_en_li - koff * (liver_endosome_bound * 1000 / mw_kda)
    bind_ug_li <- bind_pmol_li * mw_kda / 1000
    # gut (deposit 'gi')
    v_va_gi <- 0.018942; v_in_gi <- sf_v_interstitial * 0.457443101568; v_en_gi <- 0.0121254
    q_gi <- 83.952; l_gi <- 0.035112092629
    c_va_gi <- vp_gut / v_va_gi; c_in_gi <- is_gut / v_in_gi
    v2pi_gi <- 0.0144897875402 * c_va_gi + 0.000385707150984 * (c_va_gi - c_in_gi)
    v2e_gi <- fr * kup * v_en_gi; i2e_gi <- (1 - fr) * kup * v_en_gi
    bind_pmol_gi <- kon_nM * ((gut_endosome_unbound / v_en_gi) * 1000 / mw_kda) * (gut_fcrn_unbound / v_en_gi) * v_en_gi - koff * (gut_endosome_bound * 1000 / mw_kda)
    bind_ug_gi <- bind_pmol_gi * mw_kda / 1000
    # pancreas (deposit 'pa')
    v_va_pa <- 0.00385; v_in_pa <- sf_v_interstitial * 0.0169; v_en_pa <- 0.0004872
    q_pa <- 6.237; l_pa <- 0.00154020729956
    c_va_pa <- vp_pancreas / v_va_pa; c_in_pa <- is_pancreas / v_in_pa
    v2pi_pa <- 0.000594551590761 * c_va_pa + 4.95886874339e-06 * (c_va_pa - c_in_pa)
    v2e_pa <- fr * kup * v_en_pa; i2e_pa <- (1 - fr) * kup * v_en_pa
    bind_pmol_pa <- kon_nM * ((pancreas_endosome_unbound / v_en_pa) * 1000 / mw_kda) * (pancreas_fcrn_unbound / v_en_pa) * v_en_pa - koff * (pancreas_endosome_bound * 1000 / mw_kda)
    bind_ug_pa <- bind_pmol_pa * mw_kda / 1000
    # spleen (deposit 'sp')
    v_va_sp <- 0.015092; v_in_sp <- sf_v_interstitial * 0.0254; v_en_sp <- 0.0006328
    q_sp <- 8.184; l_sp <- 0.000699677624932
    c_va_sp <- vp_spleen / v_va_sp; c_in_sp <- is_spleen / v_in_sp
    v2pi_sp <- 0.000355072710425 * c_va_sp + 2.34117707523e-05 * (c_va_sp - c_in_sp)
    v2e_sp <- fr * kup * v_en_sp; i2e_sp <- (1 - fr) * kup * v_en_sp
    bind_pmol_sp <- kon_nM * ((spleen_endosome_unbound / v_en_sp) * 1000 / mw_kda) * (spleen_fcrn_unbound / v_en_sp) * v_en_sp - koff * (spleen_endosome_bound * 1000 / mw_kda)
    bind_ug_sp <- bind_pmol_sp * mw_kda / 1000
    # lnode (deposit 'ln')
    v_va_ln <- 0.001055054; v_in_ln <- sf_v_interstitial * 0.0440076; v_en_ln <- 0.0005642
    q_ln <- 1.65; l_ln <- 0.000407462248562
    c_va_ln <- vp_lnode / v_va_ln; c_in_ln <- is_lnode / v_in_ln
    v2pi_ln <- 0.000143291688128 * c_va_ln + 6.92680504171e-07 * (c_va_ln - c_in_ln)
    v2e_ln <- fr * kup * v_en_ln; i2e_ln <- (1 - fr) * kup * v_en_ln
    bind_pmol_ln <- kon_nM * ((lnode_endosome_unbound / v_en_ln) * 1000 / mw_kda) * (lnode_fcrn_unbound / v_en_ln) * v_en_ln - koff * (lnode_endosome_bound * 1000 / mw_kda)
    bind_ug_ln <- bind_pmol_ln * mw_kda / 1000
    # tumor (deposit 'ta')
    v_va_ta <- 0.00759375; v_in_ta <- sf_v_interstitial * 0.0161165456322; v_en_ta <- 0.0004123959
    q_ta <- 1.0889999995; l_ta <- 0.0114550450563
    c_va_ta <- vp_tumor / v_va_ta; c_in_ta <- is_tumor / v_in_ta
    v2pi_ta <- 0.00798336678436 * c_va_ta + 0.000557003719678 * (c_va_ta - c_in_ta)
    v2e_ta <- fr * kup * v_en_ta; i2e_ta <- (1 - fr) * kup * v_en_ta
    bind_pmol_ta <- kon_nM * ((tumor_endosome_unbound / v_en_ta) * 1000 / mw_kda) * (tumor_fcrn_unbound / v_en_ta) * v_en_ta - koff * (tumor_endosome_bound * 1000 / mw_kda)
    bind_ug_ta <- bind_pmol_ta * mw_kda / 1000

    l_to <- l_he + l_lu + l_mu + l_sk + l_ad + l_bo + l_br + l_th + l_ot + l_ki + l_li + l_gi + l_pa + l_sp + l_ln + l_ta
    q_li_out <- q_li - l_li + q_sp - l_sp + q_pa - l_pa + q_gi - l_gi

    # === 3. Antibody PBPK ODEs (amounts in ug; fr_* in pmol) ==================
    d/dt(plasma) <- (q_he - l_he) * c_va_he + (q_mu - l_mu) * c_va_mu + (q_sk - l_sk) * c_va_sk + (q_ad - l_ad) * c_va_ad + (q_bo - l_bo) * c_va_bo +
      (q_br - l_br) * c_va_br + (q_th - l_th) * c_va_th + (q_ot - l_ot) * c_va_ot + (q_ki - l_ki) * c_va_ki + (q_ln - l_ln) * c_va_ln + (q_ta - l_ta) * c_va_ta +
      q_li_out * c_va_li + l_to * c_in_ln - q_lu * c_bl_va

    d/dt(vp_heart) <- q_he * c_va_lu - (q_he - l_he) * c_va_he - v2pi_he - v2e_he * c_va_he + krec_ev * heart_endosome_bound
    d/dt(vp_lung) <- q_lu * c_bl_va - (q_he + q_mu + q_sk + q_ad + q_bo + q_br + q_th + q_ot + q_ki + q_li + q_gi + q_pa + q_sp + q_ln + q_ta) * c_va_lu - v2pi_lu - v2e_lu * c_va_lu + krec_ev * lung_endosome_bound
    d/dt(vp_muscle) <- q_mu * c_va_lu - (q_mu - l_mu) * c_va_mu - v2pi_mu - v2e_mu * c_va_mu + krec_ev * muscle_endosome_bound
    d/dt(vp_skin) <- q_sk * c_va_lu - (q_sk - l_sk) * c_va_sk - v2pi_sk - v2e_sk * c_va_sk + krec_ev * skin_endosome_bound
    d/dt(vp_adipose) <- q_ad * c_va_lu - (q_ad - l_ad) * c_va_ad - v2pi_ad - v2e_ad * c_va_ad + krec_ev * adipose_endosome_bound
    d/dt(vp_bone) <- q_bo * c_va_lu - (q_bo - l_bo) * c_va_bo - v2pi_bo - v2e_bo * c_va_bo + krec_ev * bone_endosome_bound
    d/dt(vp_brain) <- q_br * c_va_lu - (q_br - l_br) * c_va_br - v2pi_br - v2e_br * c_va_br + krec_ev * brain_endosome_bound
    d/dt(vp_thymus) <- q_th * c_va_lu - (q_th - l_th) * c_va_th - v2pi_th - v2e_th * c_va_th + krec_ev * thymus_endosome_bound
    d/dt(vp_other) <- q_ot * c_va_lu - (q_ot - l_ot) * c_va_ot - v2pi_ot - v2e_ot * c_va_ot + krec_ev * other_endosome_bound
    d/dt(vp_kidney) <- q_ki * c_va_lu - (q_ki - l_ki) * c_va_ki - v2pi_ki - v2e_ki * c_va_ki - cl_gfr * c_va_ki + krec_ev * kidney_endosome_bound
    d/dt(vp_liver) <- q_li * c_va_lu + (q_gi - l_gi) * c_va_gi + (q_pa - l_pa) * c_va_pa + (q_sp - l_sp) * c_va_sp - q_li_out * c_va_li - v2pi_li - v2e_li * c_va_li + krec_ev * liver_endosome_bound
    d/dt(vp_gut) <- q_gi * c_va_lu - (q_gi - l_gi) * c_va_gi - v2pi_gi - v2e_gi * c_va_gi + krec_ev * gut_endosome_bound
    d/dt(vp_pancreas) <- q_pa * c_va_lu - (q_pa - l_pa) * c_va_pa - v2pi_pa - v2e_pa * c_va_pa + krec_ev * pancreas_endosome_bound
    d/dt(vp_spleen) <- q_sp * c_va_lu - (q_sp - l_sp) * c_va_sp - v2pi_sp - v2e_sp * c_va_sp + krec_ev * spleen_endosome_bound
    d/dt(vp_lnode) <- q_ln * c_va_lu - (q_ln - l_ln) * c_va_ln - v2pi_ln - v2e_ln * c_va_ln + krec_ev * lnode_endosome_bound
    d/dt(vp_tumor) <- q_ta * c_va_lu - (q_ta - l_ta) * c_va_ta - v2pi_ta - v2e_ta * c_va_ta + krec_ev * tumor_endosome_bound

    d/dt(is_heart) <- v2pi_he - i2e_he * c_in_he - l_he * (1 - s_i) * c_in_he + krec_ei * heart_endosome_bound
    d/dt(is_lung) <- v2pi_lu - i2e_lu * c_in_lu - l_lu * (1 - s_i) * c_in_lu + krec_ei * lung_endosome_bound
    d/dt(is_muscle) <- v2pi_mu - i2e_mu * c_in_mu - l_mu * (1 - s_i) * c_in_mu + krec_ei * muscle_endosome_bound
    d/dt(is_skin) <- v2pi_sk - i2e_sk * c_in_sk - l_sk * (1 - s_i) * c_in_sk + krec_ei * skin_endosome_bound
    d/dt(is_adipose) <- v2pi_ad - i2e_ad * c_in_ad - l_ad * (1 - s_i) * c_in_ad + krec_ei * adipose_endosome_bound
    d/dt(is_bone) <- v2pi_bo - i2e_bo * c_in_bo - l_bo * (1 - s_i) * c_in_bo + krec_ei * bone_endosome_bound
    d/dt(is_brain) <- v2pi_br - i2e_br * c_in_br - l_br * (1 - s_i) * c_in_br + krec_ei * brain_endosome_bound
    d/dt(is_thymus) <- v2pi_th - i2e_th * c_in_th - l_th * (1 - s_i) * c_in_th + krec_ei * thymus_endosome_bound
    d/dt(is_other) <- v2pi_ot - i2e_ot * c_in_ot - l_ot * (1 - s_i) * c_in_ot + krec_ei * other_endosome_bound
    d/dt(is_kidney) <- v2pi_ki - i2e_ki * c_in_ki - l_ki * (1 - s_i) * c_in_ki + krec_ei * kidney_endosome_bound
    d/dt(is_liver) <- v2pi_li - i2e_li * c_in_li - l_li * (1 - s_i) * c_in_li + krec_ei * liver_endosome_bound + ktranslate * mrna_liver
    d/dt(is_gut) <- v2pi_gi - i2e_gi * c_in_gi - l_gi * (1 - s_i) * c_in_gi + krec_ei * gut_endosome_bound
    d/dt(is_pancreas) <- v2pi_pa - i2e_pa * c_in_pa - l_pa * (1 - s_i) * c_in_pa + krec_ei * pancreas_endosome_bound
    d/dt(is_spleen) <- v2pi_sp - i2e_sp * c_in_sp - l_sp * (1 - s_i) * c_in_sp + krec_ei * spleen_endosome_bound
    d/dt(is_lnode) <- v2pi_ln - i2e_ln * c_in_ln + l_he * (1 - s_i) * c_in_he + l_lu * (1 - s_i) * c_in_lu + l_mu * (1 - s_i) * c_in_mu + l_sk * (1 - s_i) * c_in_sk + l_ad * (1 - s_i) * c_in_ad + l_bo * (1 - s_i) * c_in_bo + l_br * (1 - s_i) * c_in_br +
      l_th * (1 - s_i) * c_in_th + l_ot * (1 - s_i) * c_in_ot + l_ki * (1 - s_i) * c_in_ki + l_li * (1 - s_i) * c_in_li + l_gi * (1 - s_i) * c_in_gi + l_pa * (1 - s_i) * c_in_pa + l_sp * (1 - s_i) * c_in_sp - l_to * c_in_ln + krec_ei * lnode_endosome_bound
    d/dt(is_tumor) <- v2pi_ta - i2e_ta * c_in_ta + krec_ei * tumor_endosome_bound

    d/dt(heart_endosome_unbound) <- v2e_he * c_va_he + i2e_he * c_in_he - kdeg * heart_endosome_unbound - bind_ug_he
    d/dt(heart_endosome_bound) <- bind_ug_he - k_recycling_fcrn * heart_endosome_bound
    d/dt(heart_fcrn_unbound) <- -bind_pmol_he + k_recycling_fcrn * (heart_endosome_bound * 1000 / mw_kda)
    d/dt(lung_endosome_unbound) <- v2e_lu * c_va_lu + i2e_lu * c_in_lu - kdeg * lung_endosome_unbound - bind_ug_lu
    d/dt(lung_endosome_bound) <- bind_ug_lu - k_recycling_fcrn * lung_endosome_bound
    d/dt(lung_fcrn_unbound) <- -bind_pmol_lu + k_recycling_fcrn * (lung_endosome_bound * 1000 / mw_kda)
    d/dt(muscle_endosome_unbound) <- v2e_mu * c_va_mu + i2e_mu * c_in_mu - kdeg * muscle_endosome_unbound - bind_ug_mu
    d/dt(muscle_endosome_bound) <- bind_ug_mu - k_recycling_fcrn * muscle_endosome_bound
    d/dt(muscle_fcrn_unbound) <- -bind_pmol_mu + k_recycling_fcrn * (muscle_endosome_bound * 1000 / mw_kda)
    d/dt(skin_endosome_unbound) <- v2e_sk * c_va_sk + i2e_sk * c_in_sk - kdeg * skin_endosome_unbound - bind_ug_sk
    d/dt(skin_endosome_bound) <- bind_ug_sk - k_recycling_fcrn * skin_endosome_bound
    d/dt(skin_fcrn_unbound) <- -bind_pmol_sk + k_recycling_fcrn * (skin_endosome_bound * 1000 / mw_kda)
    d/dt(adipose_endosome_unbound) <- v2e_ad * c_va_ad + i2e_ad * c_in_ad - kdeg * adipose_endosome_unbound - bind_ug_ad
    d/dt(adipose_endosome_bound) <- bind_ug_ad - k_recycling_fcrn * adipose_endosome_bound
    d/dt(adipose_fcrn_unbound) <- -bind_pmol_ad + k_recycling_fcrn * (adipose_endosome_bound * 1000 / mw_kda)
    d/dt(bone_endosome_unbound) <- v2e_bo * c_va_bo + i2e_bo * c_in_bo - kdeg * bone_endosome_unbound - bind_ug_bo
    d/dt(bone_endosome_bound) <- bind_ug_bo - k_recycling_fcrn * bone_endosome_bound
    d/dt(bone_fcrn_unbound) <- -bind_pmol_bo + k_recycling_fcrn * (bone_endosome_bound * 1000 / mw_kda)
    d/dt(brain_endosome_unbound) <- v2e_br * c_va_br + i2e_br * c_in_br - kdeg * brain_endosome_unbound - bind_ug_br
    d/dt(brain_endosome_bound) <- bind_ug_br - k_recycling_fcrn * brain_endosome_bound
    d/dt(brain_fcrn_unbound) <- -bind_pmol_br + k_recycling_fcrn * (brain_endosome_bound * 1000 / mw_kda)
    d/dt(thymus_endosome_unbound) <- v2e_th * c_va_th + i2e_th * c_in_th - kdeg * thymus_endosome_unbound - bind_ug_th
    d/dt(thymus_endosome_bound) <- bind_ug_th - k_recycling_fcrn * thymus_endosome_bound
    d/dt(thymus_fcrn_unbound) <- -bind_pmol_th + k_recycling_fcrn * (thymus_endosome_bound * 1000 / mw_kda)
    d/dt(other_endosome_unbound) <- v2e_ot * c_va_ot + i2e_ot * c_in_ot - kdeg * other_endosome_unbound - bind_ug_ot
    d/dt(other_endosome_bound) <- bind_ug_ot - k_recycling_fcrn * other_endosome_bound
    d/dt(other_fcrn_unbound) <- -bind_pmol_ot + k_recycling_fcrn * (other_endosome_bound * 1000 / mw_kda)
    d/dt(kidney_endosome_unbound) <- v2e_ki * c_va_ki + i2e_ki * c_in_ki - kdeg * kidney_endosome_unbound - bind_ug_ki
    d/dt(kidney_endosome_bound) <- bind_ug_ki - k_recycling_fcrn * kidney_endosome_bound
    d/dt(kidney_fcrn_unbound) <- -bind_pmol_ki + k_recycling_fcrn * (kidney_endosome_bound * 1000 / mw_kda)
    d/dt(liver_endosome_unbound) <- v2e_li * c_va_li + i2e_li * c_in_li - kdeg * liver_endosome_unbound - bind_ug_li
    d/dt(liver_endosome_bound) <- bind_ug_li - k_recycling_fcrn * liver_endosome_bound
    d/dt(liver_fcrn_unbound) <- -bind_pmol_li + k_recycling_fcrn * (liver_endosome_bound * 1000 / mw_kda)
    d/dt(gut_endosome_unbound) <- v2e_gi * c_va_gi + i2e_gi * c_in_gi - kdeg * gut_endosome_unbound - bind_ug_gi
    d/dt(gut_endosome_bound) <- bind_ug_gi - k_recycling_fcrn * gut_endosome_bound
    d/dt(gut_fcrn_unbound) <- -bind_pmol_gi + k_recycling_fcrn * (gut_endosome_bound * 1000 / mw_kda)
    d/dt(pancreas_endosome_unbound) <- v2e_pa * c_va_pa + i2e_pa * c_in_pa - kdeg * pancreas_endosome_unbound - bind_ug_pa
    d/dt(pancreas_endosome_bound) <- bind_ug_pa - k_recycling_fcrn * pancreas_endosome_bound
    d/dt(pancreas_fcrn_unbound) <- -bind_pmol_pa + k_recycling_fcrn * (pancreas_endosome_bound * 1000 / mw_kda)
    d/dt(spleen_endosome_unbound) <- v2e_sp * c_va_sp + i2e_sp * c_in_sp - kdeg * spleen_endosome_unbound - bind_ug_sp
    d/dt(spleen_endosome_bound) <- bind_ug_sp - k_recycling_fcrn * spleen_endosome_bound
    d/dt(spleen_fcrn_unbound) <- -bind_pmol_sp + k_recycling_fcrn * (spleen_endosome_bound * 1000 / mw_kda)
    d/dt(lnode_endosome_unbound) <- v2e_ln * c_va_ln + i2e_ln * c_in_ln - kdeg * lnode_endosome_unbound - bind_ug_ln
    d/dt(lnode_endosome_bound) <- bind_ug_ln - k_recycling_fcrn * lnode_endosome_bound
    d/dt(lnode_fcrn_unbound) <- -bind_pmol_ln + k_recycling_fcrn * (lnode_endosome_bound * 1000 / mw_kda)
    d/dt(tumor_endosome_unbound) <- v2e_ta * c_va_ta + i2e_ta * c_in_ta - kdeg * tumor_endosome_unbound - bind_ug_ta
    d/dt(tumor_endosome_bound) <- bind_ug_ta - k_recycling_fcrn * tumor_endosome_bound
    d/dt(tumor_fcrn_unbound) <- -bind_pmol_ta + k_recycling_fcrn * (tumor_endosome_bound * 1000 / mw_kda)

    heart_fcrn_unbound(0) <- fcrn_nM * v_en_he
    lung_fcrn_unbound(0) <- fcrn_nM * v_en_lu
    muscle_fcrn_unbound(0) <- fcrn_nM * v_en_mu
    skin_fcrn_unbound(0) <- fcrn_nM * v_en_sk
    adipose_fcrn_unbound(0) <- fcrn_nM * v_en_ad
    bone_fcrn_unbound(0) <- fcrn_nM * v_en_bo
    brain_fcrn_unbound(0) <- fcrn_nM * v_en_br
    thymus_fcrn_unbound(0) <- fcrn_nM * v_en_th
    other_fcrn_unbound(0) <- fcrn_nM * v_en_ot
    kidney_fcrn_unbound(0) <- fcrn_nM * v_en_ki
    liver_fcrn_unbound(0) <- fcrn_nM * v_en_li
    gut_fcrn_unbound(0) <- fcrn_nM * v_en_gi
    pancreas_fcrn_unbound(0) <- fcrn_nM * v_en_pa
    spleen_fcrn_unbound(0) <- fcrn_nM * v_en_sp
    lnode_fcrn_unbound(0) <- fcrn_nM * v_en_ln
    tumor_fcrn_unbound(0) <- fcrn_nM * v_en_ta

    # === 4. LNP-mRNA trafficking and hepatic translation (Equations 1-6, Nc = 6) ===
    d/dt(lnp_blood) <- -(ktransfer + kchain) * lnp_blood + kchain * lnp_other6
    d/dt(lnp_other2) <- kchain * lnp_blood - kchain * lnp_other2
    d/dt(lnp_other3) <- kchain * lnp_other2 - kchain * lnp_other3
    d/dt(lnp_other4) <- kchain * lnp_other3 - kchain * lnp_other4
    d/dt(lnp_other5) <- kchain * lnp_other4 - kchain * lnp_other5
    d/dt(lnp_other6) <- kchain * lnp_other5 - kchain * lnp_other6
    d/dt(mrna_liver) <- f_endosomal_escape * ktransfer * lnp_blood - kdeg_mrna * mrna_liver

    # === 5. Observation =======================================================
    # Blood antibody concentration in ug/mL, matching SimBiology Plasma_g_L.
    Cc <- plasma / v_bl
    Cc ~ prop(propSd)
  })
}
