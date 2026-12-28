Chang_2019_mAb_brain_human_pbpk <- function() {
  description <- "PBPK (whole-body + brain, 15-tissue Shah & Betts 2012 platform augmented with BBB/BCSFB and 4-compartment CSF). Human (71 kg male reference). Platform PBPK model for non-targeting monoclonal antibody disposition in plasma, peripheral tissues, brain ISF, whole brain, and CSF (LV, TFV, CM, SAS), totalling 100 ODE states. A priori interspecies translation of the rat brain PBPK model validated against human GNbAC1 IV plasma/lumbar CSF profiles and endogenous IgG plasma:CSF ratios."
  reference <- "Chang HY, Wu S, Meno-Tetang G, Shah DK. A translational platform PBPK model for antibody disposition in the brain. J Pharmacokinet Pharmacodyn. 2019;46(4):319-338. doi:10.1007/s10928-019-09641-8"
  vignette <- "Chang_2019_mAb_brain_pbpk"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- "plasma"

  paper_specific_parameters <- c(
    "lclup",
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
    eu_heart = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_heart = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_heart = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_lung = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_lung = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_lung = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_muscle = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_muscle = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_muscle = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_skin = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_skin = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_skin = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_adipose = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_adipose = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_adipose = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_bone = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_bone = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_bone = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_kidney = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_kidney = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_kidney = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_liver = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_liver = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_liver = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_small_intestine = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_small_intestine = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_large_intestine = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_large_intestine = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_pancreas = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_pancreas = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_pancreas = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_thymus = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_thymus = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_thymus = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_spleen = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_spleen = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_spleen = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    eu_other = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    eb_other = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    fr_other = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_endo_u = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_endo_b = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bbb_fcrn = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    bcsfb_endo_u = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bcsfb_endo_b = list(analyte = "FcRn-bound mAb", units = "nmol", specimen = "endosome", verified = TRUE),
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
    species = "human (71 kg male reference)",
    n_subjects = NA_integer_,
    n_studies = 2L,
    weight_range = "71 kg male reference human (Shah & Betts 2012 / Chang 2019 Supplementary Table 5)",
    sex_female_pct = 0,
    disease_state = "Healthy adult volunteers (Curtin et al. [44] GNbAC1 Phase 1 study) and reference endogenous IgG1/IgG4 cohorts (Kaschka et al. [43]).",
    dose_range = "6, 18, and 36 mg/kg single IV infusion (GNbAC1); steady-state endogenous IgG1/IgG4.",
    notes = "A priori validation species (Chang 2019 Table 1, Fig. 5, Tables 2-3, Supplementary Tables 5 and 6). Translated from the rat model by substituting human physiological volumes, flows, and FcRn binding kinetics (kon = 5.59e8 1/M/h, koff = 23.9 1/h) while holding kdeg, CLup_brain, and sigma_v_bcsfb fixed at the rat-estimated values.",
    scope_note = "Mechanistic platform PBPK model: no IIV and no residual error (ADAPT-5 variance parameters sigma_Intercept and sigma_Slope were not reported); intended for typical-value simulation of non-targeting mAb plasma, brain, ISF, and CSF PK. IV doses enter plasma; ICV doses enter brain_csf_lv; IT doses enter brain_csf_sas."
  )

  ini({
    # Three parameters estimated against rat brain + systemic mAb datasets (Chang 2019 Table 3)
    lkdeg         <- fixed(log(26.6)); label("Endosomal degradation rate of FcRn-unbound mAb; transferred from rat fit (1/h)")  # Chang 2019 Table 3: rat estimate transferred to this species (26.6 1/h, CV 12.7%)
    lclup_brain   <- fixed(log(0.03)); label("Pinocytosis rate per unit brain capillary endosomal volume; transferred from rat fit (L/h/L)")  # Chang 2019 Table 3: rat estimate transferred to this species (0.03 L/h/L, CV 38.2%)
    sigma_v_bcsfb <- fixed(0.9974); label("Vascular reflection coefficient for blood-CSF barrier; transferred from rat fit (unitless)")  # Chang 2019 Table 3: rat estimate transferred to this species (0.9974, CV 0.039%)

    # Peripheral platform parameters inherited from Shah & Betts 2012 (Chang 2019 p. 12-13, Supplementary Table 6)
    lclup  <- fixed(log(0.55));     label("Pinocytosis rate per unit endosomal volume for non-brain tissues; literature value (L/h/L)") # Chang 2019 p. 13 and Supplementary Table 6
    lfcrn  <- fixed(log(4.982e-5)); label("Endosomal FcRn concentration; literature value (mol/L)")                                    # Chang 2019 p. 12-13 and Supplementary Table 6
    lf_lymph_node_flow <- fixed(log(9.1));      label("Lymph-node-to-plasma flow proportionality C_LNLF; literature value (unitless)")             # Chang 2019 p. 12-13 and Supplementary Table 6

    # Species-specific IgG-FcRn binding kinetics (Chang 2019 p. 12 and Supplementary Table 6, human)
    lkon   <- fixed(log(5.59e8)); label("FcRn-IgG association rate constant; human literature value (1/M/h)")  # Chang 2019 p. 12 and Supplementary Table 6
    lkoff  <- fixed(log(23.9)); label("FcRn-IgG dissociation rate constant; human literature value (1/h)")   # Chang 2019 p. 12 and Supplementary Table 6
  })

  model({
    kdeg        <- exp(lkdeg)
    clup_br     <- exp(lclup_brain)
    sig_v_bcsfb <- sigma_v_bcsfb
    clup        <- exp(lclup)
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

    # === HUMAN peripheral physiology (Chang 2019 Supplementary Table 5; volumes in L, flows in L/h) ===
    v_plasma <- 3.126
    v_bcc    <- 2.558
    v_lnode  <- 0.274

    # heart (Supplementary Table 5)
    v_ht_vp <- 0.0131; v_ht_bc <- 0.0108; v_ht_e <- 0.00171; v_ht_is <- 0.0488
    q_ht <- 7.752; bcq_ht <- 6.342; sv_ht <- 0.95; l_ht <- q_ht / 500
    # lung (Supplementary Table 5; flows derived from sum of systemic tissues)
    v_lu_vp <- 0.0550; v_lu_bc <- 0.0450; v_lu_e <- 0.00500; v_lu_is <- 0.300; sv_lu <- 0.95
    # muscle (Supplementary Table 5)
    v_mu_vp <- 0.662; v_mu_bc <- 0.541; v_mu_e <- 0.150; v_mu_is <- 3.910
    q_mu <- 33.469; bcq_mu <- 27.383; sv_mu <- 0.95; l_mu <- q_mu / 500
    # skin (Supplementary Table 5)
    v_sk_vp <- 0.127; v_sk_bc <- 0.104; v_sk_e <- 0.0170; v_sk_is <- 1.125
    q_sk <- 11.626; bcq_sk <- 9.512; sv_sk <- 0.95; l_sk <- q_sk / 500
    # adipose (Supplementary Table 5)
    v_ad_vp <- 0.148; v_ad_bc <- 0.121; v_ad_e <- 0.0673; v_ad_is <- 2.289
    q_ad <- 11.233; bcq_ad <- 9.191; sv_ad <- 0.95; l_ad <- q_ad / 500
    # bone (Supplementary Table 5)
    v_bo_vp <- 0.224; v_bo_bc <- 0.183; v_bo_e <- 0.0508; v_bo_is <- 1.891
    q_bo <- 2.591; bcq_bo <- 2.120; sv_bo <- 0.85; l_bo <- q_bo / 500
    # kidney (Supplementary Table 5)
    v_ki_vp <- 0.0182; v_ki_bc <- 0.0149; v_ki_e <- 0.00166; v_ki_is <- 0.0498
    q_ki <- 36.402; bcq_ki <- 29.784; sv_ki <- 0.90; l_ki <- q_ki / 500
    # liver (Supplementary Table 5; portal inflows from spleen, pancreas, SI, LI)
    v_li_vp <- 0.183; v_li_bc <- 0.149; v_li_e <- 0.0107; v_li_is <- 0.429
    q_li <- 13.210; bcq_li <- 10.808; sv_li <- 0.85
    # small_intestine (Supplementary Table 5)
    v_si_vp <- 0.00615; v_si_bc <- 0.00503; v_si_e <- 0.00193; v_si_is <- 0.0671
    q_si <- 12.368; bcq_si <- 10.120; sv_si <- 0.90; l_si <- q_si / 500
    # large_intestine (Supplementary Table 5)
    v_lr_vp <- 0.00874; v_lr_bc <- 0.00715; v_lr_e <- 0.00274; v_lr_is <- 0.0953
    q_lr <- 12.867; bcq_lr <- 10.527; sv_lr <- 0.95; l_lr <- q_lr / 500
    # pancreas (Supplementary Table 5)
    v_pa_vp <- 0.00570; v_pa_bc <- 0.00466; v_pa_e <- 0.000518; v_pa_is <- 0.0180
    q_pa <- 3.056; bcq_pa <- 2.500; sv_pa <- 0.90; l_pa <- q_pa / 500
    # thymus (Supplementary Table 5)
    v_th_vp <- 0.000353; v_th_bc <- 0.000288; v_th_e <- 0.0000321; v_th_is <- 0.00109
    q_th <- 0.353; bcq_th <- 0.289; sv_th <- 0.90; l_th <- q_th / 500
    # spleen (Supplementary Table 5)
    v_sp_vp <- 0.0268; v_sp_bc <- 0.0219; v_sp_e <- 0.00111; v_sp_is <- 0.0443
    q_sp <- 6.343; bcq_sp <- 5.189; sv_sp <- 0.85; l_sp <- q_sp / 500
    # other (Supplementary Table 5)
    v_ot_vp <- 0.204; v_ot_bc <- 0.167; v_ot_e <- 0.0243; v_ot_is <- 0.831
    q_ot <- 5.521; bcq_ot <- 4.517; sv_ot <- 0.95; l_ot <- q_ot / 500

    # === HUMAN brain physiology (Chang 2019 Table 2 underlined values; volumes in L, flows in L/h) ===
    v_br_tot <- 1.450
    v_br_vp  <- 0.0319; v_br_bc <- 0.0261; v_br_e <- 0.00725; v_br_is <- 0.261
    q_br     <- 21.453; bcq_br  <- 17.553
    q_csf    <- 0.021
    q_isf    <- 0.0105 # Table 2 human Q_ECF underlined value 10.5 mL/h
    l_br     <- q_csf + q_isf # Eq 1 note: L_brain = Q_CSF_brain + Q_ISF_brain
    v_lv     <- 0.0225; v_tfv <- 0.0225; v_cm <- 0.0075; v_sas <- 0.090
    sa_ratio <- 10 # Table 2 SA_BBB / SA_BCSFB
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
    clu_ht <- clup * v_ht_e; clu_lu <- clup * v_lu_e; clu_mu <- clup * v_mu_e
    clu_sk <- clup * v_sk_e; clu_ad <- clup * v_ad_e; clu_bo <- clup * v_bo_e
    clu_ki <- clup * v_ki_e; clu_li <- clup * v_li_e; clu_si <- clup * v_si_e
    clu_lr <- clup * v_lr_e; clu_pa <- clup * v_pa_e; clu_th <- clup * v_th_e
    clu_sp <- clup * v_sp_e; clu_ot <- clup * v_ot_e
    clu_bbb   <- clup_br * f_bbb * v_br_e
    clu_bcsfb <- clup_br * f_bcsfb * v_br_e

    # === Concentration aliases (nmol/L = nM) ===
    cv_p   <- plasma / v_plasma
    cv_bcc <- bcc    / v_bcc
    cv_ln  <- lnode  / v_lnode

    cv_ht <- vp_heart / v_ht_vp; cb_ht <- bc_heart / v_ht_bc; ceu_ht <- eu_heart / v_ht_e
    ceb_ht <- eb_heart / v_ht_e; cfr_ht <- fr_heart / v_ht_e; cis_ht <- is_heart / v_ht_is
    cv_lu <- vp_lung / v_lu_vp; cb_lu <- bc_lung / v_lu_bc; ceu_lu <- eu_lung / v_lu_e
    ceb_lu <- eb_lung / v_lu_e; cfr_lu <- fr_lung / v_lu_e; cis_lu <- is_lung / v_lu_is
    cv_mu <- vp_muscle / v_mu_vp; cb_mu <- bc_muscle / v_mu_bc; ceu_mu <- eu_muscle / v_mu_e
    ceb_mu <- eb_muscle / v_mu_e; cfr_mu <- fr_muscle / v_mu_e; cis_mu <- is_muscle / v_mu_is
    cv_sk <- vp_skin / v_sk_vp; cb_sk <- bc_skin / v_sk_bc; ceu_sk <- eu_skin / v_sk_e
    ceb_sk <- eb_skin / v_sk_e; cfr_sk <- fr_skin / v_sk_e; cis_sk <- is_skin / v_sk_is
    cv_ad <- vp_adipose / v_ad_vp; cb_ad <- bc_adipose / v_ad_bc; ceu_ad <- eu_adipose / v_ad_e
    ceb_ad <- eb_adipose / v_ad_e; cfr_ad <- fr_adipose / v_ad_e; cis_ad <- is_adipose / v_ad_is
    cv_bo <- vp_bone / v_bo_vp; cb_bo <- bc_bone / v_bo_bc; ceu_bo <- eu_bone / v_bo_e
    ceb_bo <- eb_bone / v_bo_e; cfr_bo <- fr_bone / v_bo_e; cis_bo <- is_bone / v_bo_is
    cv_ki <- vp_kidney / v_ki_vp; cb_ki <- bc_kidney / v_ki_bc; ceu_ki <- eu_kidney / v_ki_e
    ceb_ki <- eb_kidney / v_ki_e; cfr_ki <- fr_kidney / v_ki_e; cis_ki <- is_kidney / v_ki_is
    cv_li <- vp_liver / v_li_vp; cb_li <- bc_liver / v_li_bc; ceu_li <- eu_liver / v_li_e
    ceb_li <- eb_liver / v_li_e; cfr_li <- fr_liver / v_li_e; cis_li <- is_liver / v_li_is
    cv_si <- vp_small_intestine / v_si_vp; cb_si <- bc_small_intestine / v_si_bc; ceu_si <- eu_small_intestine / v_si_e
    ceb_si <- eb_small_intestine / v_si_e; cfr_si <- fr_small_intestine / v_si_e; cis_si <- is_small_intestine / v_si_is
    cv_lr <- vp_large_intestine / v_lr_vp; cb_lr <- bc_large_intestine / v_lr_bc; ceu_lr <- eu_large_intestine / v_lr_e
    ceb_lr <- eb_large_intestine / v_lr_e; cfr_lr <- fr_large_intestine / v_lr_e; cis_lr <- is_large_intestine / v_lr_is
    cv_pa <- vp_pancreas / v_pa_vp; cb_pa <- bc_pancreas / v_pa_bc; ceu_pa <- eu_pancreas / v_pa_e
    ceb_pa <- eb_pancreas / v_pa_e; cfr_pa <- fr_pancreas / v_pa_e; cis_pa <- is_pancreas / v_pa_is
    cv_th <- vp_thymus / v_th_vp; cb_th <- bc_thymus / v_th_bc; ceu_th <- eu_thymus / v_th_e
    ceb_th <- eb_thymus / v_th_e; cfr_th <- fr_thymus / v_th_e; cis_th <- is_thymus / v_th_is
    cv_sp <- vp_spleen / v_sp_vp; cb_sp <- bc_spleen / v_sp_bc; ceu_sp <- eu_spleen / v_sp_e
    ceb_sp <- eb_spleen / v_sp_e; cfr_sp <- fr_spleen / v_sp_e; cis_sp <- is_spleen / v_sp_is
    cv_ot <- vp_other / v_ot_vp; cb_ot <- bc_other / v_ot_bc; ceu_ot <- eu_other / v_ot_e
    ceb_ot <- eb_other / v_ot_e; cfr_ot <- fr_other / v_ot_e; cis_ot <- is_other / v_ot_is

    cv_br     <- vp_brain / v_br_vp; cb_br <- bc_brain / v_br_bc; cis_br <- is_brain / v_br_is
    c_bbb_u   <- bbb_endo_u / v_bbb;   c_bbb_b   <- bbb_endo_b / v_bbb;   c_bbb_fr   <- bbb_fcrn / v_bbb
    c_bcsfb_u <- bcsfb_endo_u / v_bcsfb; c_bcsfb_b <- bcsfb_endo_b / v_bcsfb; c_bcsfb_fr <- bcsfb_fcrn / v_bcsfb
    c_lv  <- brain_csf_lv  / v_lv
    c_tfv <- brain_csf_tfv / v_tfv
    c_cm  <- brain_csf_cm  / v_cm
    c_sas <- brain_csf_sas / v_sas

    # === Vascular plasma ODEs (Eq 16, Eq 21, and brain Eq 4) ===
    d/dt(vp_heart) <- q_ht * cv_lu - (q_ht - l_ht) * cv_ht - (1 - sv_ht) * l_ht * cv_ht - clu_ht * cv_ht + clu_ht * fr * ceb_ht
    d/dt(vp_lung) <- (q_lu + l_lu) * cv_p - q_lu * cv_lu - (1 - sv_lu) * l_lu * cv_lu - clu_lu * cv_lu + clu_lu * fr * ceb_lu
    d/dt(vp_muscle) <- q_mu * cv_lu - (q_mu - l_mu) * cv_mu - (1 - sv_mu) * l_mu * cv_mu - clu_mu * cv_mu + clu_mu * fr * ceb_mu
    d/dt(vp_skin) <- q_sk * cv_lu - (q_sk - l_sk) * cv_sk - (1 - sv_sk) * l_sk * cv_sk - clu_sk * cv_sk + clu_sk * fr * ceb_sk
    d/dt(vp_adipose) <- q_ad * cv_lu - (q_ad - l_ad) * cv_ad - (1 - sv_ad) * l_ad * cv_ad - clu_ad * cv_ad + clu_ad * fr * ceb_ad
    d/dt(vp_bone) <- q_bo * cv_lu - (q_bo - l_bo) * cv_bo - (1 - sv_bo) * l_bo * cv_bo - clu_bo * cv_bo + clu_bo * fr * ceb_bo
    d/dt(vp_kidney) <- q_ki * cv_lu - (q_ki - l_ki) * cv_ki - (1 - sv_ki) * l_ki * cv_ki - clu_ki * cv_ki + clu_ki * fr * ceb_ki
    d/dt(vp_small_intestine) <- q_si * cv_lu - (q_si - l_si) * cv_si - (1 - sv_si) * l_si * cv_si - clu_si * cv_si + clu_si * fr * ceb_si
    d/dt(vp_large_intestine) <- q_lr * cv_lu - (q_lr - l_lr) * cv_lr - (1 - sv_lr) * l_lr * cv_lr - clu_lr * cv_lr + clu_lr * fr * ceb_lr
    d/dt(vp_pancreas) <- q_pa * cv_lu - (q_pa - l_pa) * cv_pa - (1 - sv_pa) * l_pa * cv_pa - clu_pa * cv_pa + clu_pa * fr * ceb_pa
    d/dt(vp_thymus) <- q_th * cv_lu - (q_th - l_th) * cv_th - (1 - sv_th) * l_th * cv_th - clu_th * cv_th + clu_th * fr * ceb_th
    d/dt(vp_spleen) <- q_sp * cv_lu - (q_sp - l_sp) * cv_sp - (1 - sv_sp) * l_sp * cv_sp - clu_sp * cv_sp + clu_sp * fr * ceb_sp
    d/dt(vp_other) <- q_ot * cv_lu - (q_ot - l_ot) * cv_ot - (1 - sv_ot) * l_ot * cv_ot - clu_ot * cv_ot + clu_ot * fr * ceb_ot
    qsum_li <- (q_li - l_li) + (q_sp - l_sp) + (q_pa - l_pa) + (q_si - l_si) + (q_lr - l_lr)
    d/dt(vp_liver) <- q_li * cv_lu +
                      (q_sp - l_sp) * cv_sp + (q_pa - l_pa) * cv_pa +
                      (q_si - l_si) * cv_si + (q_lr - l_lr) * cv_lr -
                      qsum_li * cv_li - (1 - sv_li) * l_li * cv_li -
                      clu_li * cv_li + clu_li * fr * ceb_li
    d/dt(vp_brain) <- q_br * cv_lu - (q_br - l_br) * cv_br -
                      (1 - sig_v_bbb) * q_isf * cv_br -
                      (1 - sig_v_bcsfb) * q_csf * cv_br -
                      (clu_bbb + clu_bcsfb) * cv_br +
                      clu_bbb * fr * c_bbb_b + clu_bcsfb * fr * c_bcsfb_b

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
    bind_ht <- kon * ceu_ht * cfr_ht * v_ht_e; ub_ht <- koff * eb_heart
    d/dt(eu_heart) <- clu_ht * (cv_ht + cis_ht) - bind_ht + ub_ht - kdeg * eu_heart
    d/dt(eb_heart) <- bind_ht - ub_ht - clu_ht * ceb_ht
    d/dt(fr_heart) <- ub_ht - bind_ht + clu_ht * ceb_ht
    bind_lu <- kon * ceu_lu * cfr_lu * v_lu_e; ub_lu <- koff * eb_lung
    d/dt(eu_lung) <- clu_lu * (cv_lu + cis_lu) - bind_lu + ub_lu - kdeg * eu_lung
    d/dt(eb_lung) <- bind_lu - ub_lu - clu_lu * ceb_lu
    d/dt(fr_lung) <- ub_lu - bind_lu + clu_lu * ceb_lu
    bind_mu <- kon * ceu_mu * cfr_mu * v_mu_e; ub_mu <- koff * eb_muscle
    d/dt(eu_muscle) <- clu_mu * (cv_mu + cis_mu) - bind_mu + ub_mu - kdeg * eu_muscle
    d/dt(eb_muscle) <- bind_mu - ub_mu - clu_mu * ceb_mu
    d/dt(fr_muscle) <- ub_mu - bind_mu + clu_mu * ceb_mu
    bind_sk <- kon * ceu_sk * cfr_sk * v_sk_e; ub_sk <- koff * eb_skin
    d/dt(eu_skin) <- clu_sk * (cv_sk + cis_sk) - bind_sk + ub_sk - kdeg * eu_skin
    d/dt(eb_skin) <- bind_sk - ub_sk - clu_sk * ceb_sk
    d/dt(fr_skin) <- ub_sk - bind_sk + clu_sk * ceb_sk
    bind_ad <- kon * ceu_ad * cfr_ad * v_ad_e; ub_ad <- koff * eb_adipose
    d/dt(eu_adipose) <- clu_ad * (cv_ad + cis_ad) - bind_ad + ub_ad - kdeg * eu_adipose
    d/dt(eb_adipose) <- bind_ad - ub_ad - clu_ad * ceb_ad
    d/dt(fr_adipose) <- ub_ad - bind_ad + clu_ad * ceb_ad
    bind_bo <- kon * ceu_bo * cfr_bo * v_bo_e; ub_bo <- koff * eb_bone
    d/dt(eu_bone) <- clu_bo * (cv_bo + cis_bo) - bind_bo + ub_bo - kdeg * eu_bone
    d/dt(eb_bone) <- bind_bo - ub_bo - clu_bo * ceb_bo
    d/dt(fr_bone) <- ub_bo - bind_bo + clu_bo * ceb_bo
    bind_ki <- kon * ceu_ki * cfr_ki * v_ki_e; ub_ki <- koff * eb_kidney
    d/dt(eu_kidney) <- clu_ki * (cv_ki + cis_ki) - bind_ki + ub_ki - kdeg * eu_kidney
    d/dt(eb_kidney) <- bind_ki - ub_ki - clu_ki * ceb_ki
    d/dt(fr_kidney) <- ub_ki - bind_ki + clu_ki * ceb_ki
    bind_li <- kon * ceu_li * cfr_li * v_li_e; ub_li <- koff * eb_liver
    d/dt(eu_liver) <- clu_li * (cv_li + cis_li) - bind_li + ub_li - kdeg * eu_liver
    d/dt(eb_liver) <- bind_li - ub_li - clu_li * ceb_li
    d/dt(fr_liver) <- ub_li - bind_li + clu_li * ceb_li
    bind_si <- kon * ceu_si * cfr_si * v_si_e; ub_si <- koff * eb_small_intestine
    d/dt(eu_small_intestine) <- clu_si * (cv_si + cis_si) - bind_si + ub_si - kdeg * eu_small_intestine
    d/dt(eb_small_intestine) <- bind_si - ub_si - clu_si * ceb_si
    d/dt(fr_small_intestine) <- ub_si - bind_si + clu_si * ceb_si
    bind_lr <- kon * ceu_lr * cfr_lr * v_lr_e; ub_lr <- koff * eb_large_intestine
    d/dt(eu_large_intestine) <- clu_lr * (cv_lr + cis_lr) - bind_lr + ub_lr - kdeg * eu_large_intestine
    d/dt(eb_large_intestine) <- bind_lr - ub_lr - clu_lr * ceb_lr
    d/dt(fr_large_intestine) <- ub_lr - bind_lr + clu_lr * ceb_lr
    bind_pa <- kon * ceu_pa * cfr_pa * v_pa_e; ub_pa <- koff * eb_pancreas
    d/dt(eu_pancreas) <- clu_pa * (cv_pa + cis_pa) - bind_pa + ub_pa - kdeg * eu_pancreas
    d/dt(eb_pancreas) <- bind_pa - ub_pa - clu_pa * ceb_pa
    d/dt(fr_pancreas) <- ub_pa - bind_pa + clu_pa * ceb_pa
    bind_th <- kon * ceu_th * cfr_th * v_th_e; ub_th <- koff * eb_thymus
    d/dt(eu_thymus) <- clu_th * (cv_th + cis_th) - bind_th + ub_th - kdeg * eu_thymus
    d/dt(eb_thymus) <- bind_th - ub_th - clu_th * ceb_th
    d/dt(fr_thymus) <- ub_th - bind_th + clu_th * ceb_th
    bind_sp <- kon * ceu_sp * cfr_sp * v_sp_e; ub_sp <- koff * eb_spleen
    d/dt(eu_spleen) <- clu_sp * (cv_sp + cis_sp) - bind_sp + ub_sp - kdeg * eu_spleen
    d/dt(eb_spleen) <- bind_sp - ub_sp - clu_sp * ceb_sp
    d/dt(fr_spleen) <- ub_sp - bind_sp + clu_sp * ceb_sp
    bind_ot <- kon * ceu_ot * cfr_ot * v_ot_e; ub_ot <- koff * eb_other
    d/dt(eu_other) <- clu_ot * (cv_ot + cis_ot) - bind_ot + ub_ot - kdeg * eu_other
    d/dt(eb_other) <- bind_ot - ub_ot - clu_ot * ceb_ot
    d/dt(fr_other) <- ub_ot - bind_ot + clu_ot * ceb_ot

    # === Brain BBB endosomal ODEs (Eqs 5, 6, 20) ===
    bind_bbb <- kon * c_bbb_u * c_bbb_fr * v_bbb; ub_bbb <- koff * bbb_endo_b
    d/dt(bbb_endo_u) <- clu_bbb * (cv_br + cis_br) - bind_bbb + ub_bbb - kdeg * bbb_endo_u
    d/dt(bbb_endo_b) <- bind_bbb - ub_bbb - clu_bbb * c_bbb_b
    d/dt(bbb_fcrn)   <- ub_bbb - bind_bbb + clu_bbb * c_bbb_b

    # === Brain BCSFB endosomal ODEs (Eqs 9, 10, 20) ===
    bind_bcsfb <- kon * c_bcsfb_u * c_bcsfb_fr * v_bcsfb; ub_bcsfb <- koff * bcsfb_endo_b
    d/dt(bcsfb_endo_u) <- clu_bcsfb * cv_br + f_lv * clu_bcsfb * c_lv +
                          (1 - f_lv) * clu_bcsfb * c_tfv -
                          bind_bcsfb + ub_bcsfb - kdeg * bcsfb_endo_u
    d/dt(bcsfb_endo_b) <- bind_bcsfb - ub_bcsfb - clu_bcsfb * c_bcsfb_b
    d/dt(bcsfb_fcrn)   <- ub_bcsfb - bind_bcsfb + clu_bcsfb * c_bcsfb_b

    # === Interstitial ODEs (Eq 19 and brain ISF Eq 7) ===
    d/dt(is_heart) <- (1 - sv_ht) * l_ht * cv_ht - (1 - sig_l) * l_ht * cis_ht - clu_ht * cis_ht + clu_ht * (1 - fr) * ceb_ht
    d/dt(is_lung) <- (1 - sv_lu) * l_lu * cv_lu - (1 - sig_l) * l_lu * cis_lu - clu_lu * cis_lu + clu_lu * (1 - fr) * ceb_lu
    d/dt(is_muscle) <- (1 - sv_mu) * l_mu * cv_mu - (1 - sig_l) * l_mu * cis_mu - clu_mu * cis_mu + clu_mu * (1 - fr) * ceb_mu
    d/dt(is_skin) <- (1 - sv_sk) * l_sk * cv_sk - (1 - sig_l) * l_sk * cis_sk - clu_sk * cis_sk + clu_sk * (1 - fr) * ceb_sk
    d/dt(is_adipose) <- (1 - sv_ad) * l_ad * cv_ad - (1 - sig_l) * l_ad * cis_ad - clu_ad * cis_ad + clu_ad * (1 - fr) * ceb_ad
    d/dt(is_bone) <- (1 - sv_bo) * l_bo * cv_bo - (1 - sig_l) * l_bo * cis_bo - clu_bo * cis_bo + clu_bo * (1 - fr) * ceb_bo
    d/dt(is_kidney) <- (1 - sv_ki) * l_ki * cv_ki - (1 - sig_l) * l_ki * cis_ki - clu_ki * cis_ki + clu_ki * (1 - fr) * ceb_ki
    d/dt(is_liver) <- (1 - sv_li) * l_li * cv_li - (1 - sig_l) * l_li * cis_li - clu_li * cis_li + clu_li * (1 - fr) * ceb_li
    d/dt(is_small_intestine) <- (1 - sv_si) * l_si * cv_si - (1 - sig_l) * l_si * cis_si - clu_si * cis_si + clu_si * (1 - fr) * ceb_si
    d/dt(is_large_intestine) <- (1 - sv_lr) * l_lr * cv_lr - (1 - sig_l) * l_lr * cis_lr - clu_lr * cis_lr + clu_lr * (1 - fr) * ceb_lr
    d/dt(is_pancreas) <- (1 - sv_pa) * l_pa * cv_pa - (1 - sig_l) * l_pa * cis_pa - clu_pa * cis_pa + clu_pa * (1 - fr) * ceb_pa
    d/dt(is_thymus) <- (1 - sv_th) * l_th * cv_th - (1 - sig_l) * l_th * cis_th - clu_th * cis_th + clu_th * (1 - fr) * ceb_th
    d/dt(is_spleen) <- (1 - sv_sp) * l_sp * cv_sp - (1 - sig_l) * l_sp * cis_sp - clu_sp * cis_sp + clu_sp * (1 - fr) * ceb_sp
    d/dt(is_other) <- (1 - sv_ot) * l_ot * cv_ot - (1 - sig_l) * l_ot * cis_ot - clu_ot * cis_ot + clu_ot * (1 - fr) * ceb_ot
    d/dt(is_brain) <- (1 - sig_v_bbb) * q_isf * cv_br -
                      (1 - sig_l) * q_isf * cis_br -
                      q_isf * cis_br + q_isf * c_sas +
                      clu_bbb * (1 - fr) * c_bbb_b - clu_bbb * cis_br

    # === Cerebrospinal fluid ODEs (Eqs 11-14) ===
    d/dt(brain_csf_lv) <- (1 - sig_v_bcsfb) * f_lv * q_csf * cv_br +
                          f_lv * q_isf * cis_br -
                          (f_lv * q_csf + f_lv * q_isf) * c_lv -
                          f_lv * clu_bcsfb * c_lv +
                          f_lv * clu_bcsfb * (1 - fr) * c_bcsfb_b
    d/dt(brain_csf_tfv) <- (1 - sig_v_bcsfb) * (1 - f_lv) * q_csf * cv_br +
                           (1 - f_lv) * q_isf * cis_br -
                           (q_csf + q_isf) * c_tfv -
                           (1 - f_lv) * clu_bcsfb * c_tfv +
                           (1 - f_lv) * clu_bcsfb * (1 - fr) * c_bcsfb_b +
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
    fr_heart(0) <- fcrn * v_ht_e
    fr_lung(0) <- fcrn * v_lu_e
    fr_muscle(0) <- fcrn * v_mu_e
    fr_skin(0) <- fcrn * v_sk_e
    fr_adipose(0) <- fcrn * v_ad_e
    fr_bone(0) <- fcrn * v_bo_e
    fr_kidney(0) <- fcrn * v_ki_e
    fr_liver(0) <- fcrn * v_li_e
    fr_small_intestine(0) <- fcrn * v_si_e
    fr_large_intestine(0) <- fcrn * v_lr_e
    fr_pancreas(0) <- fcrn * v_pa_e
    fr_thymus(0) <- fcrn * v_th_e
    fr_spleen(0) <- fcrn * v_sp_e
    fr_other(0) <- fcrn * v_ot_e
    bbb_fcrn(0) <- fcrn * v_bbb
    bcsfb_fcrn(0) <- fcrn * v_bcsfb

    # === Derived concentration observables (nmol/L = nM) ===
    Cc         <- cv_p
    Cbrain_isf <- cis_br
    Ccsf_lv    <- c_lv
    Ccsf_tfv   <- c_tfv
    Ccsf_cm    <- c_cm
    Ccsf_sas   <- c_sas
    Cbrain     <- (is_brain + bbb_endo_u + bbb_endo_b + bcsfb_endo_u + bcsfb_endo_b) / v_br_tot
  })
}
