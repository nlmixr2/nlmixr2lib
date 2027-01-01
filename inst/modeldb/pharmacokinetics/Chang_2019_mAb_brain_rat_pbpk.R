Chang_2019_mAb_brain_rat_pbpk <- function() {
  description <- "PBPK (whole-body + brain, 15-tissue Shah & Betts 2012 platform augmented with BBB/BCSFB and 4-compartment CSF). Preclinical (rat, 280 g male reference). Platform PBPK model for non-targeting monoclonal antibody disposition in plasma, peripheral tissues, brain interstitial fluid (ISF), whole brain, and CSF (LV, TFV, CM, SAS), totalling 100 ODE states. Three system parameters (kdeg, CLup_brain, sigma_v_bcsfb) were estimated simultaneously against rat IV, ICV, IT, FcRn-nonbinding, and endogenous IgG profiles."
  reference <- "Chang HY, Wu S, Meno-Tetang G, Shah DK. A translational platform PBPK model for antibody disposition in the brain. J Pharmacokinet Pharmacodyn. 2019;46(4):319-338. doi:10.1007/s10928-019-09641-8"
  vignette <- "Chang_2019_mAb_brain_pbpk"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- c("plasma", "brain_csf_lv", "brain_csf_sas")

  paper_specific_parameters <- c(
    "lk_pinocytosis",
    "lclup_brain"
  )

  compartmentData <- list(
    vp_heart = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_lung = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_muscle = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_skin = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_adipose = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_bone = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_kidney = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_liver = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_pancreas = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_thymus = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_spleen = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_other = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_brain = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    bc_heart = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_lung = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_muscle = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_skin = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_adipose = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_bone = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_kidney = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_liver = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_pancreas = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_thymus = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_spleen = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_other = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    bc_brain = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    heart_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    heart_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    heart_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    lung_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    lung_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    lung_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    muscle_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    muscle_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    muscle_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    skin_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    skin_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    skin_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    adipose_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    adipose_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    adipose_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    bone_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bone_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bone_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    kidney_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    kidney_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    kidney_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    liver_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    liver_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    liver_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    small_intestine_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    small_intestine_endosome_bound = list(
      analyte = "FcRn-bound mAb",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    small_intestine_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    large_intestine_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    large_intestine_endosome_bound = list(
      analyte = "FcRn-bound mAb",
      units = "nmol",
      specimen = "endosome",
      verified = TRUE
    ),
    large_intestine_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    pancreas_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    pancreas_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    pancreas_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    thymus_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    thymus_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    thymus_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    spleen_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    spleen_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    spleen_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    other_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    other_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    other_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_fcrn = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    bcsfb_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bcsfb_endosome_bound = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bcsfb_fcrn = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    is_heart = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_adipose = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_pancreas = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_thymus = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_other = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_brain = list(analyte = "mAb", units = "nmol", specimen = "brain ISF", verified = TRUE),
    brain_csf_lv = list(analyte = "mAb", units = "nmol", specimen = "CSF", verified = TRUE),
    brain_csf_tfv = list(analyte = "mAb", units = "nmol", specimen = "CSF", verified = TRUE),
    brain_csf_cm = list(analyte = "mAb", units = "nmol", specimen = "CSF", verified = TRUE),
    brain_csf_sas = list(analyte = "mAb", units = "nmol", specimen = "CSF", verified = TRUE),
    plasma = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    bcc = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = TRUE),
    lnode = list(analyte = "mAb", units = "nmol", specimen = "lymph", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "rat (280 g male reference)",
    n_subjects = NA_integer_,
    n_studies = 6L,
    weight_range = "280 g male reference rat (Shah & Betts 2012 / Chang 2019 Supplementary Table 3)",
    sex_female_pct = 0,
    disease_state = "Healthy wild-type rats; non-targeting exogenous mAbs (trastuzumab, FcRn-nonbinding I253A/H310A/H435A trastuzumab, anti-JC virus 399 H0/L0, tocilizumab, anti-GD2 3F8) and endogenous rat IgG.",
    dose_range = "10 mg/kg IV (trastuzumab, FcRn-nonbinding trastuzumab, 399 H0/L0); 0.5 mg/kg ICV (tocilizumab; 10 mg/kg in Results text); 1 mg/kg IT (3F8; 0.1 mg/kg in Results text); steady-state endogenous IgG (plasma fixed at 1534 ug/mL).",
    notes = "Model development species (Chang 2019 Table 1, Fig. 2, Tables 2-3, Supplementary Tables 3 and 6). Six rat datasets (in-house microdialysis and literature) were fitted simultaneously in ADAPT-5 to estimate kdeg = 26.6 1/h (CV 12.7%), CLup_brain = 0.03 L/h/L (CV 38.2%), and sigma_v_bcsfb = 0.9974 (CV 0.039%). All peripheral physiological parameters are fixed from Supplementary Table 3 [27]; brain physiological parameters are fixed from Table 2 (underlined values; rat Q_ECF/Q_ISF = 0.030 mL/h from the underlined 0.012-0.03 mL/h range, which reproduces the four reported rat endogenous IgG predictions on p. 14).",
    scope_note = "Mechanistic platform PBPK model: no IIV and no residual error (ADAPT-5 variance parameters sigma_Intercept and sigma_Slope were not reported); intended for typical-value simulation of non-targeting mAb plasma, brain, ISF, and CSF PK. IV doses enter plasma; ICV doses enter brain_csf_lv; IT doses enter brain_csf_sas."
  )

  ini({
    # Three parameters estimated against rat brain + systemic mAb datasets (Chang 2019 Table 3)
    lkdeg         <- log(26.6); label("Endosomal degradation rate of FcRn-unbound mAb (1/h)")  # Chang 2019 Table 3: kdeg = 26.6 1/h (CV 12.7%)
    lclup_brain   <- log(0.03); label("Pinocytosis rate per unit brain capillary endosomal volume (L/h/L)")  # Chang 2019 Table 3: CLup_brain = 0.03 L/h/L (CV 38.2%; Discussion p. 16 notes 0.03047)
    reflection_vascular_bcsfb <- 0.9974; label("Vascular reflection coefficient for blood-CSF barrier (unitless)")  # Chang 2019 Table 3: sigma_V_BCSFB = 0.9974 (CV 0.039%)

    # Peripheral platform parameters inherited from Shah & Betts 2012 (Chang 2019 p. 12-13, Supplementary Table 6)
    lk_pinocytosis  <- fixed(log(0.55));     label("Pinocytosis rate per unit endosomal volume for non-brain tissues; literature value (L/h/L)") # Chang 2019 p. 13 and Supplementary Table 6
    lfcrn  <- fixed(log(4.982e-5)); label("Endosomal FcRn concentration; literature value (mol/L)")                                    # Chang 2019 p. 12-13 and Supplementary Table 6
    lf_lymph_node_flow <- fixed(log(9.1));      label("Lymph-node-to-plasma flow proportionality C_LNLF; literature value (unitless)")             # Chang 2019 p. 12-13 and Supplementary Table 6

    # Species-specific IgG-FcRn binding kinetics (Chang 2019 p. 12 and Supplementary Table 6, rat)
    lkon   <- fixed(log(8.00e8)); label("FcRn-IgG association rate constant; rat literature value (1/M/h)")  # Chang 2019 p. 12 and Supplementary Table 6
    lkoff  <- fixed(log(144)); label("FcRn-IgG dissociation rate constant; rat literature value (1/h)")   # Chang 2019 p. 12 and Supplementary Table 6
  })

  model({
    kdeg        <- exp(lkdeg)
    clup_br     <- exp(lclup_brain)
    sig_v_bcsfb <- reflection_vascular_bcsfb
    k_pinocytosis        <- exp(lk_pinocytosis)
    fcrn_M      <- exp(lfcrn)
    c_lnlf      <- exp(lf_lymph_node_flow)
    kon_M       <- exp(lkon)
    koff        <- exp(lkoff)

    # Convert FcRn molar concentration (M -> nM) and kon (1/M/h -> 1/(nM*h))
    fcrn <- fcrn_M * 1e9
    kon  <- kon_M * 1e-9

    # Fixed reflection and recycling constants (Chang 2019 p. 6, 12 and Supplementary Table 6)
    fr        <- 0.715 # Fraction of FcRn-bound mAb recycled to vascular space
    sig_l     <- 0.2   # Lymphatic reflection coefficient for all tissues, brain ISF, and SAS
    sig_v_bbb <- 1.0   # BBB vascular reflection coefficient (no paracellular entry across BBB)

    # === RAT peripheral physiology (Chang 2019 Supplementary Table 3; volumes in L, flows in L/h) ===
    v_plasma <- 9.06e-3
    v_bcc    <- 7.41e-3
    v_lnode  <- 1.15e-3

    # heart (Supplementary Table 3)
    v_ht_vp <- 0.0394e-3; v_ht_bc <- 0.0323e-3; v_ht_e <- 0.00512e-3; v_ht_is <- 0.146e-3
    q_ht <- 151e-3; bcq_ht <- 124e-3; sv_ht <- 0.95; l_ht <- q_ht / 500
    # lung (Supplementary Table 3; flows derived from sum of systemic tissues)
    v_lu_vp <- 0.231e-3; v_lu_bc <- 0.189e-3; v_lu_e <- 0.00700e-3; v_lu_is <- 0.263e-3; sv_lu <- 0.95
    # muscle (Supplementary Table 3)
    v_mu_vp <- 2.68e-3; v_mu_bc <- 2.19e-3; v_mu_e <- 0.608e-3; v_mu_is <- 15.8e-3
    q_mu <- 925e-3; bcq_mu <- 757e-3; sv_mu <- 0.95; l_mu <- q_mu / 500
    # skin (Supplementary Table 3)
    v_sk_vp <- 1.87e-3; v_sk_bc <- 1.53e-3; v_sk_e <- 0.249e-3; v_sk_is <- 16.5e-3
    q_sk <- 200e-3; bcq_sk <- 163e-3; sv_sk <- 0.95; l_sk <- q_sk / 500
    # adipose (Supplementary Table 3)
    v_ad_vp <- 0.364e-3; v_ad_bc <- 0.298e-3; v_ad_e <- 0.166e-3; v_ad_is <- 5.63e-3
    q_ad <- 224e-3; bcq_ad <- 184e-3; sv_ad <- 0.95; l_ad <- q_ad / 500
    # bone (Supplementary Table 3)
    v_bo_vp <- 0.462e-3; v_bo_bc <- 0.378e-3; v_bo_e <- 0.105e-3; v_bo_is <- 3.90e-3
    q_bo <- 61.4e-3; bcq_bo <- 50.2e-3; sv_bo <- 0.85; l_bo <- q_bo / 500
    # kidney (Supplementary Table 3)
    v_ki_vp <- 0.132e-3; v_ki_bc <- 0.108e-3; v_ki_e <- 0.0120e-3; v_ki_is <- 0.361e-3
    q_ki <- 365e-3; bcq_ki <- 298e-3; sv_ki <- 0.90; l_ki <- q_ki / 500
    # liver (Supplementary Table 3; portal inflows from spleen, pancreas, SI, LI)
    v_li_vp <- 1.34e-3; v_li_bc <- 1.10e-3; v_li_e <- 0.0787e-3; v_li_is <- 2.56e-3
    q_li <- 21.1e-3; bcq_li <- 17.3e-3; sv_li <- 0.85
    # small_intestine (Supplementary Table 3)
    v_si_vp <- 0.0795e-3; v_si_bc <- 0.0651e-3; v_si_e <- 0.0249e-3; v_si_is <- 0.867e-3
    q_si <- 398e-3; bcq_si <- 325e-3; sv_si <- 0.90; l_si <- q_si / 500
    # large_intestine (Supplementary Table 3)
    v_lr_vp <- 0.0458e-3; v_lr_bc <- 0.0375e-3; v_lr_e <- 0.0144e-3; v_lr_is <- 0.500e-3
    q_lr <- 158e-3; bcq_lr <- 130e-3; sv_lr <- 0.95; l_lr <- q_lr / 500
    # pancreas (Supplementary Table 3)
    v_pa_vp <- 0.0547e-3; v_pa_bc <- 0.0448e-3; v_pa_e <- 0.00498e-3; v_pa_is <- 0.173e-3
    q_pa <- 63.4e-3; bcq_pa <- 51.8e-3; sv_pa <- 0.90; l_pa <- q_pa / 500
    # thymus (Supplementary Table 3)
    v_th_vp <- 0.00528e-3; v_th_bc <- 0.00432e-3; v_th_e <- 0.000480e-3; v_th_is <- 0.0163e-3
    q_th <- 12.2e-3; bcq_th <- 10.0e-3; sv_th <- 0.90; l_th <- q_th / 500
    # spleen (Supplementary Table 3)
    v_sp_vp <- 0.335e-3; v_sp_bc <- 0.274e-3; v_sp_e <- 0.0138e-3; v_sp_is <- 0.554e-3
    q_sp <- 179e-3; bcq_sp <- 146e-3; sv_sp <- 0.85; l_sp <- q_sp / 500
    # other (Supplementary Table 3)
    v_ot_vp <- 0.256e-3; v_ot_bc <- 0.209e-3; v_ot_e <- 0.0305e-3; v_ot_is <- 1.04e-3
    q_ot <- 105e-3; bcq_ot <- 85.6e-3; sv_ot <- 0.95; l_ot <- q_ot / 500

    # === RAT brain physiology (Chang 2019 Table 2 underlined values; volumes in L, flows in L/h) ===
    v_br_total <- 2.28e-3
    v_br_vp  <- 0.0502e-3; v_br_bc <- 0.0410e-3; v_br_e <- 0.0114e-3; v_br_is <- 0.410e-3
    q_br     <- 65.3e-3; bcq_br  <- 53.5e-3
    q_csf    <- 0.132e-3
    q_isf    <- 0.030e-3 # Table 2 rat Q_ECF underlined range 0.012-0.03 mL/h; 0.030 mL/h matches all four rat endogenous IgG predictions on p. 14
    l_br     <- q_csf + q_isf # Eq 1 note: L_brain = Q_CSF_brain + Q_ISF_brain
    v_lv     <- 0.05e-3; v_tfv <- 0.05e-3; v_cm <- 0.017e-3; v_sas <- 0.18e-3
    sa_ratio <- 6.2 # Table 2 SA_BBB / SA_BCSFB
    f_bbb    <- sa_ratio / (sa_ratio + 1)
    f_bcsfb  <- 1 - f_bbb
    f_lv     <- v_lv / (v_lv + v_tfv) # Eq 9 note: volume fraction of lateral ventricle
    v_bbb    <- f_bbb * v_br_e
    v_bcsfb  <- f_bcsfb * v_br_e

    # Derived pulmonary and hepatic-lymph flows for exact whole-body fluid balance
    q_lu   <- q_ht + q_mu + q_sk + q_ad + q_bo + q_br + q_ki + q_li +
              q_si + q_lr + q_pa + q_th + q_sp + q_ot
    l_lu   <- q_lu / 500
    bcq_lu <- bcq_ht + bcq_mu + bcq_sk + bcq_ad + bcq_bo + bcq_br + bcq_ki +
              bcq_li + bcq_si + bcq_lr + bcq_pa + bcq_th + bcq_sp + bcq_ot
    l_li   <- (q_li + (q_si - l_si) + (q_lr - l_lr) + (q_pa - l_pa) + (q_sp - l_sp)) / 500
    l_lnode <- c_lnlf * q_lu # Eq 1 note: L_LN = Q_p_lung * C_LNLF

    # Pinocytosis clearances: Eq 16 note (CLup_i = CLup * V_ES_i) and brain Eqs 4-12
    cl_uptake_ht <- k_pinocytosis * v_ht_e; cl_uptake_lu <- k_pinocytosis * v_lu_e; cl_uptake_mu <- k_pinocytosis * v_mu_e
    cl_uptake_sk <- k_pinocytosis * v_sk_e; cl_uptake_ad <- k_pinocytosis * v_ad_e; cl_uptake_bo <- k_pinocytosis * v_bo_e
    cl_uptake_ki <- k_pinocytosis * v_ki_e; cl_uptake_li <- k_pinocytosis * v_li_e; cl_uptake_si <- k_pinocytosis * v_si_e
    cl_uptake_lr <- k_pinocytosis * v_lr_e; cl_uptake_pa <- k_pinocytosis * v_pa_e; cl_uptake_th <- k_pinocytosis * v_th_e
    cl_uptake_sp <- k_pinocytosis * v_sp_e; cl_uptake_ot <- k_pinocytosis * v_ot_e
    cl_uptake_bbb   <- clup_br * f_bbb * v_br_e
    cl_uptake_bcsfb <- clup_br * f_bcsfb * v_br_e

    # === Concentration aliases (nmol/L = nM) ===
    cv_p   <- plasma / v_plasma
    cv_bcc <- bcc    / v_bcc
    cv_ln  <- lnode  / v_lnode

    cv_ht <- vp_heart / v_ht_vp; cb_ht <- bc_heart / v_ht_bc; c_ht_endosome_unbound <- heart_endosome_unbound / v_ht_e
    c_ht_endosome_bound <- heart_endosome_bound / v_ht_e; c_ht_fcrn_unbound <- heart_fcrn_unbound / v_ht_e; cis_ht <- is_heart / v_ht_is
    cv_lu <- vp_lung / v_lu_vp; cb_lu <- bc_lung / v_lu_bc; c_lu_endosome_unbound <- lung_endosome_unbound / v_lu_e
    c_lu_endosome_bound <- lung_endosome_bound / v_lu_e; c_lu_fcrn_unbound <- lung_fcrn_unbound / v_lu_e; cis_lu <- is_lung / v_lu_is
    cv_mu <- vp_muscle / v_mu_vp; cb_mu <- bc_muscle / v_mu_bc; c_mu_endosome_unbound <- muscle_endosome_unbound / v_mu_e
    c_mu_endosome_bound <- muscle_endosome_bound / v_mu_e; c_mu_fcrn_unbound <- muscle_fcrn_unbound / v_mu_e; cis_mu <- is_muscle / v_mu_is
    cv_sk <- vp_skin / v_sk_vp; cb_sk <- bc_skin / v_sk_bc; c_sk_endosome_unbound <- skin_endosome_unbound / v_sk_e
    c_sk_endosome_bound <- skin_endosome_bound / v_sk_e; c_sk_fcrn_unbound <- skin_fcrn_unbound / v_sk_e; cis_sk <- is_skin / v_sk_is
    cv_ad <- vp_adipose / v_ad_vp; cb_ad <- bc_adipose / v_ad_bc; c_ad_endosome_unbound <- adipose_endosome_unbound / v_ad_e
    c_ad_endosome_bound <- adipose_endosome_bound / v_ad_e; c_ad_fcrn_unbound <- adipose_fcrn_unbound / v_ad_e; cis_ad <- is_adipose / v_ad_is
    cv_bo <- vp_bone / v_bo_vp; cb_bo <- bc_bone / v_bo_bc; c_bo_endosome_unbound <- bone_endosome_unbound / v_bo_e
    c_bo_endosome_bound <- bone_endosome_bound / v_bo_e; c_bo_fcrn_unbound <- bone_fcrn_unbound / v_bo_e; cis_bo <- is_bone / v_bo_is
    cv_ki <- vp_kidney / v_ki_vp; cb_ki <- bc_kidney / v_ki_bc; c_ki_endosome_unbound <- kidney_endosome_unbound / v_ki_e
    c_ki_endosome_bound <- kidney_endosome_bound / v_ki_e; c_ki_fcrn_unbound <- kidney_fcrn_unbound / v_ki_e; cis_ki <- is_kidney / v_ki_is
    cv_li <- vp_liver / v_li_vp; cb_li <- bc_liver / v_li_bc; c_li_endosome_unbound <- liver_endosome_unbound / v_li_e
    c_li_endosome_bound <- liver_endosome_bound / v_li_e; c_li_fcrn_unbound <- liver_fcrn_unbound / v_li_e; cis_li <- is_liver / v_li_is
    cv_si <- vp_small_intestine / v_si_vp; cb_si <- bc_small_intestine / v_si_bc; c_si_endosome_unbound <- small_intestine_endosome_unbound / v_si_e
    c_si_endosome_bound <- small_intestine_endosome_bound / v_si_e; c_si_fcrn_unbound <- small_intestine_fcrn_unbound / v_si_e; cis_si <- is_small_intestine / v_si_is
    cv_lr <- vp_large_intestine / v_lr_vp; cb_lr <- bc_large_intestine / v_lr_bc; c_lr_endosome_unbound <- large_intestine_endosome_unbound / v_lr_e
    c_lr_endosome_bound <- large_intestine_endosome_bound / v_lr_e; c_lr_fcrn_unbound <- large_intestine_fcrn_unbound / v_lr_e; cis_lr <- is_large_intestine / v_lr_is
    cv_pa <- vp_pancreas / v_pa_vp; cb_pa <- bc_pancreas / v_pa_bc; c_pa_endosome_unbound <- pancreas_endosome_unbound / v_pa_e
    c_pa_endosome_bound <- pancreas_endosome_bound / v_pa_e; c_pa_fcrn_unbound <- pancreas_fcrn_unbound / v_pa_e; cis_pa <- is_pancreas / v_pa_is
    cv_th <- vp_thymus / v_th_vp; cb_th <- bc_thymus / v_th_bc; c_th_endosome_unbound <- thymus_endosome_unbound / v_th_e
    c_th_endosome_bound <- thymus_endosome_bound / v_th_e; c_th_fcrn_unbound <- thymus_fcrn_unbound / v_th_e; cis_th <- is_thymus / v_th_is
    cv_sp <- vp_spleen / v_sp_vp; cb_sp <- bc_spleen / v_sp_bc; c_sp_endosome_unbound <- spleen_endosome_unbound / v_sp_e
    c_sp_endosome_bound <- spleen_endosome_bound / v_sp_e; c_sp_fcrn_unbound <- spleen_fcrn_unbound / v_sp_e; cis_sp <- is_spleen / v_sp_is
    cv_ot <- vp_other / v_ot_vp; cb_ot <- bc_other / v_ot_bc; c_ot_endosome_unbound <- other_endosome_unbound / v_ot_e
    c_ot_endosome_bound <- other_endosome_bound / v_ot_e; c_ot_fcrn_unbound <- other_fcrn_unbound / v_ot_e; cis_ot <- is_other / v_ot_is

    cv_br     <- vp_brain / v_br_vp; cb_br <- bc_brain / v_br_bc; cis_br <- is_brain / v_br_is
    c_bbb_unbound   <- bbb_endosome_unbound / v_bbb;   c_bbb_bound   <- bbb_endosome_bound / v_bbb;   c_bbb_fr   <- bbb_fcrn / v_bbb
    c_bcsfb_unbound <- bcsfb_endosome_unbound / v_bcsfb; c_bcsfb_bound <- bcsfb_endosome_bound / v_bcsfb; c_bcsfb_fr <- bcsfb_fcrn / v_bcsfb
    c_lv  <- brain_csf_lv  / v_lv
    c_tfv <- brain_csf_tfv / v_tfv
    c_cm  <- brain_csf_cm  / v_cm
    c_sas <- brain_csf_sas / v_sas

    # === Vascular plasma ODEs (Eq 16, Eq 21, and brain Eq 4) ===
    d/dt(vp_heart) <- q_ht * cv_lu - (q_ht - l_ht) * cv_ht - (1 - sv_ht) * l_ht * cv_ht - cl_uptake_ht * cv_ht + cl_uptake_ht * fr * c_ht_endosome_bound
    d/dt(vp_lung) <- (q_lu + l_lu) * cv_p - q_lu * cv_lu - (1 - sv_lu) * l_lu * cv_lu - cl_uptake_lu * cv_lu + cl_uptake_lu * fr * c_lu_endosome_bound
    d/dt(vp_muscle) <- q_mu * cv_lu - (q_mu - l_mu) * cv_mu - (1 - sv_mu) * l_mu * cv_mu - cl_uptake_mu * cv_mu + cl_uptake_mu * fr * c_mu_endosome_bound
    d/dt(vp_skin) <- q_sk * cv_lu - (q_sk - l_sk) * cv_sk - (1 - sv_sk) * l_sk * cv_sk - cl_uptake_sk * cv_sk + cl_uptake_sk * fr * c_sk_endosome_bound
    d/dt(vp_adipose) <- q_ad * cv_lu - (q_ad - l_ad) * cv_ad - (1 - sv_ad) * l_ad * cv_ad - cl_uptake_ad * cv_ad + cl_uptake_ad * fr * c_ad_endosome_bound
    d/dt(vp_bone) <- q_bo * cv_lu - (q_bo - l_bo) * cv_bo - (1 - sv_bo) * l_bo * cv_bo - cl_uptake_bo * cv_bo + cl_uptake_bo * fr * c_bo_endosome_bound
    d/dt(vp_kidney) <- q_ki * cv_lu - (q_ki - l_ki) * cv_ki - (1 - sv_ki) * l_ki * cv_ki - cl_uptake_ki * cv_ki + cl_uptake_ki * fr * c_ki_endosome_bound
    d/dt(vp_small_intestine) <- q_si * cv_lu - (q_si - l_si) * cv_si - (1 - sv_si) * l_si * cv_si - cl_uptake_si * cv_si + cl_uptake_si * fr * c_si_endosome_bound
    d/dt(vp_large_intestine) <- q_lr * cv_lu - (q_lr - l_lr) * cv_lr - (1 - sv_lr) * l_lr * cv_lr - cl_uptake_lr * cv_lr + cl_uptake_lr * fr * c_lr_endosome_bound
    d/dt(vp_pancreas) <- q_pa * cv_lu - (q_pa - l_pa) * cv_pa - (1 - sv_pa) * l_pa * cv_pa - cl_uptake_pa * cv_pa + cl_uptake_pa * fr * c_pa_endosome_bound
    d/dt(vp_thymus) <- q_th * cv_lu - (q_th - l_th) * cv_th - (1 - sv_th) * l_th * cv_th - cl_uptake_th * cv_th + cl_uptake_th * fr * c_th_endosome_bound
    d/dt(vp_spleen) <- q_sp * cv_lu - (q_sp - l_sp) * cv_sp - (1 - sv_sp) * l_sp * cv_sp - cl_uptake_sp * cv_sp + cl_uptake_sp * fr * c_sp_endosome_bound
    d/dt(vp_other) <- q_ot * cv_lu - (q_ot - l_ot) * cv_ot - (1 - sv_ot) * l_ot * cv_ot - cl_uptake_ot * cv_ot + cl_uptake_ot * fr * c_ot_endosome_bound
    qsum_li <- (q_li - l_li) + (q_sp - l_sp) + (q_pa - l_pa) + (q_si - l_si) + (q_lr - l_lr)
    d/dt(vp_liver) <- q_li * cv_lu +
                      (q_sp - l_sp) * cv_sp + (q_pa - l_pa) * cv_pa +
                      (q_si - l_si) * cv_si + (q_lr - l_lr) * cv_lr -
                      qsum_li * cv_li - (1 - sv_li) * l_li * cv_li -
                      cl_uptake_li * cv_li + cl_uptake_li * fr * c_li_endosome_bound
    d/dt(vp_brain) <- q_br * cv_lu - (q_br - l_br) * cv_br -
                      (1 - sig_v_bbb) * q_isf * cv_br -
                      (1 - sig_v_bcsfb) * q_csf * cv_br -
                      (cl_uptake_bbb + cl_uptake_bcsfb) * cv_br +
                      cl_uptake_bbb * fr * c_bbb_bound + cl_uptake_bcsfb * fr * c_bcsfb_bound

    # === Vascular blood-cell ODEs (Eq 8, Eq 15, Eq 22) ===
    d/dt(bc_heart) <- bcq_ht * (cb_lu - cb_ht)
    d/dt(bc_lung) <- bcq_lu * (cv_bcc - cb_lu)
    d/dt(bc_muscle) <- bcq_mu * (cb_lu - cb_mu)
    d/dt(bc_skin) <- bcq_sk * (cb_lu - cb_sk)
    d/dt(bc_adipose) <- bcq_ad * (cb_lu - cb_ad)
    d/dt(bc_bone) <- bcq_bo * (cb_lu - cb_bo)
    d/dt(bc_kidney) <- bcq_ki * (cb_lu - cb_ki)
    d/dt(bc_small_intestine) <- bcq_si * (cb_lu - cb_si)
    d/dt(bc_large_intestine) <- bcq_lr * (cb_lu - cb_lr)
    d/dt(bc_pancreas) <- bcq_pa * (cb_lu - cb_pa)
    d/dt(bc_thymus) <- bcq_th * (cb_lu - cb_th)
    d/dt(bc_spleen) <- bcq_sp * (cb_lu - cb_sp)
    d/dt(bc_other) <- bcq_ot * (cb_lu - cb_ot)
    d/dt(bc_brain) <- bcq_br * (cb_lu - cb_br)
    bcqsum_li <- bcq_li + bcq_sp + bcq_pa + bcq_si + bcq_lr
    d/dt(bc_liver) <- bcq_li * cb_lu + bcq_sp * cb_sp + bcq_pa * cb_pa +
                      bcq_si * cb_si + bcq_lr * cb_lr - bcqsum_li * cb_li

    # === Peripheral tissue endosomal ODEs (Eqs 17, 18, 20) ===
    bind_ht <- kon * c_ht_endosome_unbound * c_ht_fcrn_unbound * v_ht_e; unbinding_ht <- koff * heart_endosome_bound
    d/dt(heart_endosome_unbound) <- cl_uptake_ht * (cv_ht + cis_ht) - bind_ht + unbinding_ht - kdeg * heart_endosome_unbound
    d/dt(heart_endosome_bound) <- bind_ht - unbinding_ht - cl_uptake_ht * c_ht_endosome_bound
    d/dt(heart_fcrn_unbound) <- unbinding_ht - bind_ht + cl_uptake_ht * c_ht_endosome_bound
    bind_lu <- kon * c_lu_endosome_unbound * c_lu_fcrn_unbound * v_lu_e; unbinding_lu <- koff * lung_endosome_bound
    d/dt(lung_endosome_unbound) <- cl_uptake_lu * (cv_lu + cis_lu) - bind_lu + unbinding_lu - kdeg * lung_endosome_unbound
    d/dt(lung_endosome_bound) <- bind_lu - unbinding_lu - cl_uptake_lu * c_lu_endosome_bound
    d/dt(lung_fcrn_unbound) <- unbinding_lu - bind_lu + cl_uptake_lu * c_lu_endosome_bound
    bind_mu <- kon * c_mu_endosome_unbound * c_mu_fcrn_unbound * v_mu_e; unbinding_mu <- koff * muscle_endosome_bound
    d/dt(muscle_endosome_unbound) <- cl_uptake_mu * (cv_mu + cis_mu) - bind_mu + unbinding_mu - kdeg * muscle_endosome_unbound
    d/dt(muscle_endosome_bound) <- bind_mu - unbinding_mu - cl_uptake_mu * c_mu_endosome_bound
    d/dt(muscle_fcrn_unbound) <- unbinding_mu - bind_mu + cl_uptake_mu * c_mu_endosome_bound
    bind_sk <- kon * c_sk_endosome_unbound * c_sk_fcrn_unbound * v_sk_e; unbinding_sk <- koff * skin_endosome_bound
    d/dt(skin_endosome_unbound) <- cl_uptake_sk * (cv_sk + cis_sk) - bind_sk + unbinding_sk - kdeg * skin_endosome_unbound
    d/dt(skin_endosome_bound) <- bind_sk - unbinding_sk - cl_uptake_sk * c_sk_endosome_bound
    d/dt(skin_fcrn_unbound) <- unbinding_sk - bind_sk + cl_uptake_sk * c_sk_endosome_bound
    bind_ad <- kon * c_ad_endosome_unbound * c_ad_fcrn_unbound * v_ad_e; unbinding_ad <- koff * adipose_endosome_bound
    d/dt(adipose_endosome_unbound) <- cl_uptake_ad * (cv_ad + cis_ad) - bind_ad + unbinding_ad - kdeg * adipose_endosome_unbound
    d/dt(adipose_endosome_bound) <- bind_ad - unbinding_ad - cl_uptake_ad * c_ad_endosome_bound
    d/dt(adipose_fcrn_unbound) <- unbinding_ad - bind_ad + cl_uptake_ad * c_ad_endosome_bound
    bind_bo <- kon * c_bo_endosome_unbound * c_bo_fcrn_unbound * v_bo_e; unbinding_bo <- koff * bone_endosome_bound
    d/dt(bone_endosome_unbound) <- cl_uptake_bo * (cv_bo + cis_bo) - bind_bo + unbinding_bo - kdeg * bone_endosome_unbound
    d/dt(bone_endosome_bound) <- bind_bo - unbinding_bo - cl_uptake_bo * c_bo_endosome_bound
    d/dt(bone_fcrn_unbound) <- unbinding_bo - bind_bo + cl_uptake_bo * c_bo_endosome_bound
    bind_ki <- kon * c_ki_endosome_unbound * c_ki_fcrn_unbound * v_ki_e; unbinding_ki <- koff * kidney_endosome_bound
    d/dt(kidney_endosome_unbound) <- cl_uptake_ki * (cv_ki + cis_ki) - bind_ki + unbinding_ki - kdeg * kidney_endosome_unbound
    d/dt(kidney_endosome_bound) <- bind_ki - unbinding_ki - cl_uptake_ki * c_ki_endosome_bound
    d/dt(kidney_fcrn_unbound) <- unbinding_ki - bind_ki + cl_uptake_ki * c_ki_endosome_bound
    bind_li <- kon * c_li_endosome_unbound * c_li_fcrn_unbound * v_li_e; unbinding_li <- koff * liver_endosome_bound
    d/dt(liver_endosome_unbound) <- cl_uptake_li * (cv_li + cis_li) - bind_li + unbinding_li - kdeg * liver_endosome_unbound
    d/dt(liver_endosome_bound) <- bind_li - unbinding_li - cl_uptake_li * c_li_endosome_bound
    d/dt(liver_fcrn_unbound) <- unbinding_li - bind_li + cl_uptake_li * c_li_endosome_bound
    bind_si <- kon * c_si_endosome_unbound * c_si_fcrn_unbound * v_si_e; unbinding_si <- koff * small_intestine_endosome_bound
    d/dt(small_intestine_endosome_unbound) <- cl_uptake_si * (cv_si + cis_si) - bind_si + unbinding_si - kdeg * small_intestine_endosome_unbound
    d/dt(small_intestine_endosome_bound) <- bind_si - unbinding_si - cl_uptake_si * c_si_endosome_bound
    d/dt(small_intestine_fcrn_unbound) <- unbinding_si - bind_si + cl_uptake_si * c_si_endosome_bound
    bind_lr <- kon * c_lr_endosome_unbound * c_lr_fcrn_unbound * v_lr_e; unbinding_lr <- koff * large_intestine_endosome_bound
    d/dt(large_intestine_endosome_unbound) <- cl_uptake_lr * (cv_lr + cis_lr) - bind_lr + unbinding_lr - kdeg * large_intestine_endosome_unbound
    d/dt(large_intestine_endosome_bound) <- bind_lr - unbinding_lr - cl_uptake_lr * c_lr_endosome_bound
    d/dt(large_intestine_fcrn_unbound) <- unbinding_lr - bind_lr + cl_uptake_lr * c_lr_endosome_bound
    bind_pa <- kon * c_pa_endosome_unbound * c_pa_fcrn_unbound * v_pa_e; unbinding_pa <- koff * pancreas_endosome_bound
    d/dt(pancreas_endosome_unbound) <- cl_uptake_pa * (cv_pa + cis_pa) - bind_pa + unbinding_pa - kdeg * pancreas_endosome_unbound
    d/dt(pancreas_endosome_bound) <- bind_pa - unbinding_pa - cl_uptake_pa * c_pa_endosome_bound
    d/dt(pancreas_fcrn_unbound) <- unbinding_pa - bind_pa + cl_uptake_pa * c_pa_endosome_bound
    bind_th <- kon * c_th_endosome_unbound * c_th_fcrn_unbound * v_th_e; unbinding_th <- koff * thymus_endosome_bound
    d/dt(thymus_endosome_unbound) <- cl_uptake_th * (cv_th + cis_th) - bind_th + unbinding_th - kdeg * thymus_endosome_unbound
    d/dt(thymus_endosome_bound) <- bind_th - unbinding_th - cl_uptake_th * c_th_endosome_bound
    d/dt(thymus_fcrn_unbound) <- unbinding_th - bind_th + cl_uptake_th * c_th_endosome_bound
    bind_sp <- kon * c_sp_endosome_unbound * c_sp_fcrn_unbound * v_sp_e; unbinding_sp <- koff * spleen_endosome_bound
    d/dt(spleen_endosome_unbound) <- cl_uptake_sp * (cv_sp + cis_sp) - bind_sp + unbinding_sp - kdeg * spleen_endosome_unbound
    d/dt(spleen_endosome_bound) <- bind_sp - unbinding_sp - cl_uptake_sp * c_sp_endosome_bound
    d/dt(spleen_fcrn_unbound) <- unbinding_sp - bind_sp + cl_uptake_sp * c_sp_endosome_bound
    bind_ot <- kon * c_ot_endosome_unbound * c_ot_fcrn_unbound * v_ot_e; unbinding_ot <- koff * other_endosome_bound
    d/dt(other_endosome_unbound) <- cl_uptake_ot * (cv_ot + cis_ot) - bind_ot + unbinding_ot - kdeg * other_endosome_unbound
    d/dt(other_endosome_bound) <- bind_ot - unbinding_ot - cl_uptake_ot * c_ot_endosome_bound
    d/dt(other_fcrn_unbound) <- unbinding_ot - bind_ot + cl_uptake_ot * c_ot_endosome_bound

    # === Brain BBB endosomal ODEs (Eqs 5, 6, 20) ===
    bind_bbb <- kon * c_bbb_unbound * c_bbb_fr * v_bbb; unbinding_bbb <- koff * bbb_endosome_bound
    d/dt(bbb_endosome_unbound) <- cl_uptake_bbb * (cv_br + cis_br) - bind_bbb + unbinding_bbb - kdeg * bbb_endosome_unbound
    d/dt(bbb_endosome_bound) <- bind_bbb - unbinding_bbb - cl_uptake_bbb * c_bbb_bound
    d/dt(bbb_fcrn)   <- unbinding_bbb - bind_bbb + cl_uptake_bbb * c_bbb_bound

    # === Brain BCSFB endosomal ODEs (Eqs 9, 10, 20) ===
    bind_bcsfb <- kon * c_bcsfb_unbound * c_bcsfb_fr * v_bcsfb; unbinding_bcsfb <- koff * bcsfb_endosome_bound
    d/dt(bcsfb_endosome_unbound) <- cl_uptake_bcsfb * cv_br + f_lv * cl_uptake_bcsfb * c_lv +
                          (1 - f_lv) * cl_uptake_bcsfb * c_tfv -
                          bind_bcsfb + unbinding_bcsfb - kdeg * bcsfb_endosome_unbound
    d/dt(bcsfb_endosome_bound) <- bind_bcsfb - unbinding_bcsfb - cl_uptake_bcsfb * c_bcsfb_bound
    d/dt(bcsfb_fcrn)   <- unbinding_bcsfb - bind_bcsfb + cl_uptake_bcsfb * c_bcsfb_bound

    # === Interstitial ODEs (Eq 19 and brain ISF Eq 7) ===
    d/dt(is_heart) <- (1 - sv_ht) * l_ht * cv_ht - (1 - sig_l) * l_ht * cis_ht - cl_uptake_ht * cis_ht + cl_uptake_ht * (1 - fr) * c_ht_endosome_bound
    d/dt(is_lung) <- (1 - sv_lu) * l_lu * cv_lu - (1 - sig_l) * l_lu * cis_lu - cl_uptake_lu * cis_lu + cl_uptake_lu * (1 - fr) * c_lu_endosome_bound
    d/dt(is_muscle) <- (1 - sv_mu) * l_mu * cv_mu - (1 - sig_l) * l_mu * cis_mu - cl_uptake_mu * cis_mu + cl_uptake_mu * (1 - fr) * c_mu_endosome_bound
    d/dt(is_skin) <- (1 - sv_sk) * l_sk * cv_sk - (1 - sig_l) * l_sk * cis_sk - cl_uptake_sk * cis_sk + cl_uptake_sk * (1 - fr) * c_sk_endosome_bound
    d/dt(is_adipose) <- (1 - sv_ad) * l_ad * cv_ad - (1 - sig_l) * l_ad * cis_ad - cl_uptake_ad * cis_ad + cl_uptake_ad * (1 - fr) * c_ad_endosome_bound
    d/dt(is_bone) <- (1 - sv_bo) * l_bo * cv_bo - (1 - sig_l) * l_bo * cis_bo - cl_uptake_bo * cis_bo + cl_uptake_bo * (1 - fr) * c_bo_endosome_bound
    d/dt(is_kidney) <- (1 - sv_ki) * l_ki * cv_ki - (1 - sig_l) * l_ki * cis_ki - cl_uptake_ki * cis_ki + cl_uptake_ki * (1 - fr) * c_ki_endosome_bound
    d/dt(is_liver) <- (1 - sv_li) * l_li * cv_li - (1 - sig_l) * l_li * cis_li - cl_uptake_li * cis_li + cl_uptake_li * (1 - fr) * c_li_endosome_bound
    d/dt(is_small_intestine) <- (1 - sv_si) * l_si * cv_si - (1 - sig_l) * l_si * cis_si - cl_uptake_si * cis_si + cl_uptake_si * (1 - fr) * c_si_endosome_bound
    d/dt(is_large_intestine) <- (1 - sv_lr) * l_lr * cv_lr - (1 - sig_l) * l_lr * cis_lr - cl_uptake_lr * cis_lr + cl_uptake_lr * (1 - fr) * c_lr_endosome_bound
    d/dt(is_pancreas) <- (1 - sv_pa) * l_pa * cv_pa - (1 - sig_l) * l_pa * cis_pa - cl_uptake_pa * cis_pa + cl_uptake_pa * (1 - fr) * c_pa_endosome_bound
    d/dt(is_thymus) <- (1 - sv_th) * l_th * cv_th - (1 - sig_l) * l_th * cis_th - cl_uptake_th * cis_th + cl_uptake_th * (1 - fr) * c_th_endosome_bound
    d/dt(is_spleen) <- (1 - sv_sp) * l_sp * cv_sp - (1 - sig_l) * l_sp * cis_sp - cl_uptake_sp * cis_sp + cl_uptake_sp * (1 - fr) * c_sp_endosome_bound
    d/dt(is_other) <- (1 - sv_ot) * l_ot * cv_ot - (1 - sig_l) * l_ot * cis_ot - cl_uptake_ot * cis_ot + cl_uptake_ot * (1 - fr) * c_ot_endosome_bound
    d/dt(is_brain) <- (1 - sig_v_bbb) * q_isf * cv_br -
                      (1 - sig_l) * q_isf * cis_br -
                      q_isf * cis_br + q_isf * c_sas +
                      cl_uptake_bbb * (1 - fr) * c_bbb_bound - cl_uptake_bbb * cis_br

    # === Cerebrospinal fluid ODEs (Eqs 11-14) ===
    d/dt(brain_csf_lv) <- (1 - sig_v_bcsfb) * f_lv * q_csf * cv_br +
                          f_lv * q_isf * cis_br -
                          (f_lv * q_csf + f_lv * q_isf) * c_lv -
                          f_lv * cl_uptake_bcsfb * c_lv +
                          f_lv * cl_uptake_bcsfb * (1 - fr) * c_bcsfb_bound
    d/dt(brain_csf_tfv) <- (1 - sig_v_bcsfb) * (1 - f_lv) * q_csf * cv_br +
                           (1 - f_lv) * q_isf * cis_br -
                           (q_csf + q_isf) * c_tfv -
                           (1 - f_lv) * cl_uptake_bcsfb * c_tfv +
                           (1 - f_lv) * cl_uptake_bcsfb * (1 - fr) * c_bcsfb_bound +
                           (f_lv * q_csf + f_lv * q_isf) * c_lv
    d/dt(brain_csf_cm)  <- (q_csf + q_isf) * (c_tfv - c_cm)
    d/dt(brain_csf_sas) <- (q_csf + q_isf) * c_cm -
                           (1 - sig_l) * q_csf * c_sas -
                           q_isf * c_sas

    # === Central plasma, blood cells, and lymph node (Eqs 1-3) ===
    d/dt(plasma) <- (q_ht - l_ht) * cv_ht + (q_ki - l_ki) * cv_ki +
                    (q_mu - l_mu) * cv_mu + (q_sk - l_sk) * cv_sk +
                    (q_br - l_br) * cv_br + (q_ad - l_ad) * cv_ad +
                    (q_th - l_th) * cv_th + qsum_li * cv_li +
                    (q_bo - l_bo) * cv_bo + (q_ot - l_ot) * cv_ot +
                    l_lnode * cv_ln - (q_lu + l_lu) * cv_p
    d/dt(bcc) <- bcq_ht * cb_ht + bcq_ki * cb_ki + bcq_mu * cb_mu +
                 bcq_sk * cb_sk + bcq_br * cb_br + bcq_ad * cb_ad +
                 bcq_th * cb_th + bcqsum_li * cb_li + bcq_bo * cb_bo +
                 bcq_ot * cb_ot - bcq_lu * cv_bcc
    d/dt(lnode) <- (1 - sig_l) * (
                     l_ht * cis_ht + l_lu * cis_lu + l_mu * cis_mu +
                     l_sk * cis_sk + l_ad * cis_ad + l_bo * cis_bo +
                     l_ki * cis_ki + l_li * cis_li + l_si * cis_si +
                     l_lr * cis_lr + l_pa * cis_pa + l_th * cis_th +
                     l_sp * cis_sp + l_ot * cis_ot +
                     q_csf * c_sas + q_isf * cis_br
                   ) - l_lnode * cv_ln

    # === Initial conditions ===
    # All mAb states start at zero; endosomal free FcRn starts at 4.982e-5 M (49820 nM).
    heart_fcrn_unbound(0) <- fcrn * v_ht_e
    lung_fcrn_unbound(0) <- fcrn * v_lu_e
    muscle_fcrn_unbound(0) <- fcrn * v_mu_e
    skin_fcrn_unbound(0) <- fcrn * v_sk_e
    adipose_fcrn_unbound(0) <- fcrn * v_ad_e
    bone_fcrn_unbound(0) <- fcrn * v_bo_e
    kidney_fcrn_unbound(0) <- fcrn * v_ki_e
    liver_fcrn_unbound(0) <- fcrn * v_li_e
    small_intestine_fcrn_unbound(0) <- fcrn * v_si_e
    large_intestine_fcrn_unbound(0) <- fcrn * v_lr_e
    pancreas_fcrn_unbound(0) <- fcrn * v_pa_e
    thymus_fcrn_unbound(0) <- fcrn * v_th_e
    spleen_fcrn_unbound(0) <- fcrn * v_sp_e
    other_fcrn_unbound(0) <- fcrn * v_ot_e
    bbb_fcrn(0) <- fcrn * v_bbb
    bcsfb_fcrn(0) <- fcrn * v_bcsfb

    # === Derived concentration observables (nmol/L = nM) ===
    Cc         <- cv_p
    Cbrain_isf <- cis_br
    Ccsf_lv    <- c_lv
    Ccsf_tfv   <- c_tfv
    Ccsf_cm    <- c_cm
    Ccsf_sas   <- c_sas
    Cbrain     <- (is_brain + bbb_endosome_unbound + bbb_endosome_bound + bcsfb_endosome_unbound + bcsfb_endosome_bound) / v_br_total
  })
}
