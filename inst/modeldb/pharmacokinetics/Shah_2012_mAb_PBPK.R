Shah_2012_mAb_PBPK <- function() {
  description <- "Shah and Betts 2012 platform PBPK model for monoclonal antibody plasma and tissue disposition - human (71 kg) parameter set, non-target-binding (nonspecific) mAb. 15 tissues x 6 sub-compartments (vascular plasma, vascular blood cells, endosomal unbound mAb, endosomal FcRn-bound mAb, endosomal free FcRn, interstitial) plus central plasma, central blood cells, and lymph node, totalling 93 ODE states. FcRn-mediated recycling is implemented in every tissue endosomal space."
  reference <- "Shah DK, Betts AM. Towards a platform PBPK model to characterize the plasma and tissue disposition of monoclonal antibodies in preclinical species and human. J Pharmacokinet Pharmacodyn. 2012;39(1):67-86. doi:10.1007/s10928-011-9232-2"
  vignette <- "Shah_2012_mAb_PBPK"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- "plasma"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    vp_heart = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_lung = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_muscle = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_skin = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_adipose = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_bone = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_brain = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_kidney = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "administration site", verified = FALSE),
    vp_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "administration site", verified = FALSE),
    vp_pancreas = list(analyte = "mAb", units = "nmol", specimen = "administration site", verified = FALSE),
    vp_thymus = list(analyte = "mAb", units = "nmol", specimen = "administration site", verified = FALSE),
    vp_spleen = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    vp_other = list(analyte = "mAb", units = "nmol", specimen = "administration site", verified = FALSE),
    vp_liver = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_heart = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_lung = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_muscle = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_skin = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_adipose = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_bone = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_brain = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_kidney = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = FALSE),
    bc_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = FALSE),
    bc_pancreas = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = FALSE),
    bc_thymus = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = FALSE),
    bc_spleen = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bc_other = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = FALSE),
    bc_liver = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    heart_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    heart_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    heart_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    lung_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    lung_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    lung_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    muscle_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    muscle_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    muscle_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    skin_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    skin_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    skin_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    adipose_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    adipose_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    adipose_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    bone_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bone_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    bone_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    brain_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    brain_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    brain_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    kidney_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    kidney_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    kidney_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    liver_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    liver_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    liver_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    small_intestine_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    small_intestine_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    small_intestine_fcrn_unbound = list(
      analyte = "FcRn (unbound)",
      units = "nmol",
      specimen = "endosome",
      verified = FALSE
    ),
    large_intestine_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    large_intestine_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    large_intestine_fcrn_unbound = list(
      analyte = "FcRn (unbound)",
      units = "nmol",
      specimen = "endosome",
      verified = FALSE
    ),
    pancreas_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    pancreas_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    pancreas_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "endosome", verified = FALSE),
    thymus_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    thymus_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    thymus_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "endosome", verified = FALSE),
    spleen_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    spleen_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    spleen_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "tissue", verified = FALSE),
    other_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    other_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = FALSE),
    other_fcrn_unbound = list(analyte = "FcRn (unbound)", units = "nmol", specimen = "endosome", verified = FALSE),
    is_heart = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_lung = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_muscle = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_skin = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_adipose = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_bone = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_brain = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_kidney = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_liver = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_pancreas = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_thymus = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_spleen = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    is_other = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = FALSE),
    plasma = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = FALSE),
    bcc = list(analyte = "mAb", units = "nmol", specimen = "blood cell", verified = FALSE),
    lnode = list(analyte = "mAb", units = "nmol", specimen = "lymph", verified = FALSE)
  )

  covariateData <- list()

  population <- list(
    n_subjects = 6,
    n_studies = 1,
    age_range = "adult",
    weight_range = "70 kg reference adult",
    sex_female_pct = NA_real_,
    species = "Human (71 kg male reference); the paper additionally reports parameter sets for mouse (28 g), rat (280 g), and rhesus monkey (6.2 kg).",
    disease_state = "Adults with rheumatoid arthritis (validation cohort, Weisman 2003).",
    dose_range = "Validation: 5 mg/kg IV single dose adalimumab (Weisman 2003 cohort 4).",
    regions = "Multi-source (digitized mean profiles from Weisman 2003 for human; Bazin-Redureau 1997 for rat; Hinton 2004 for rhesus monkey; Garg/Balthasar 2007, Baxter 1994, Ferl 2005, control IgG/IVIG mouse studies for mouse).",
    notes = "Platform PBPK model fit simultaneously to 52 plasma and tissue concentration profiles spanning four species (mouse, rat, monkey, human) and several mAbs (control IgG, 7E3, MOPC21, cT84.66, OST577, adalimumab). Four system parameters (FcRn, CLup, Kdeg, C_LNLF) were estimated from pooled data; physiology and FcRn association/dissociation rates were fixed from literature. This model file packages the human (71 kg) parameterization without antigen binding (non-target-mediated disposition). Where the printed text differs from or leaves open the implementation, the equations follow the authors' ADAPT 5 model code (Electronic Supplementary Material 1), notably pinocytosis clearance scaled by the whole-body endosomal volume. For tumor-targeting or antigen-specific applications, additional terms on cell-membrane binding (Kon_Ag, Koff_Ag, Kint) would be required - see paper Eqs 9-10.",
    scope_note = "Mechanistic platform model: no IIV, no residual error - intended for typical-value simulation. See vignette for steady-state, mass-balance, and adalimumab plasma replication checks."
  )

  ini({
    # Four system parameters estimated by simultaneous fit to pooled multi-species
    # data (Shah & Betts 2012 Table 6). Where the printed text leaves the
    # implementation open or differs from it, the equations follow the authors'
    # ADAPT 5 model code, the paper's Electronic Supplementary Material 1
    # (10928_2011_9232_MOESM1_ESM.txt, written for the mouse): pinocytosis
    # clearance, lymph-node outflow, lung flows and liver lymph flow. See the
    # vignette's Errata.
    lfcrn   <- log(4.98e-5);  label("Endosomal FcRn concentration (mol/L)")        # Table 6 (CV% 11.1)
    lcl_pinocytosis_per_v_endosome   <- log(0.0366);   label("Pinocytosis rate per unit whole-body endosomal volume (L/h/L)") # Table 6 (CV% 3.48)
    lkdeg   <- log(42.9);     label("Endosomal degradation rate of FcRn-unbound mAb (1/h)") # Table 6 (CV% 15.7)
    lf_lymph_node_flow  <- log(9.1);      label("Lymph-node outflow per unit lung plasma flow, C_LNLF (unitless)") # Table 6 (CV% > 50)

    # Species-specific FcRn-IgG binding (text p.73, human values).
    lkon    <- log(5.59e8);   label("FcRn-IgG association rate constant; human (1/M/h)") # text p.73
    lkoff   <- log(23.9);     label("FcRn-IgG dissociation rate constant; human (1/h)")  # text p.73
  })

  model({
    fcrn_M  <- exp(lfcrn)
    clup_pv <- exp(lcl_pinocytosis_per_v_endosome)
    kdeg    <- exp(lkdeg)
    c_lnlf  <- exp(lf_lymph_node_flow)
    kon_M   <- exp(lkon)
    koff    <- exp(lkoff)

    # Convert FcRn molar concentration to nM and Kon from 1/M/h to 1/(nM h)
    fcrn   <- fcrn_M * 1e9     # nM (49800 nM at 4.98e-5 M)
    kon    <- kon_M * 1e-9     # 1/(nM h)

    # Fixed system constants (Shah & Betts 2012 text p.73, p.77)
    fr     <- 0.715            # Fraction of FcRn-bound mAb recycled to vascular space (Garg & Balthasar 2007)
    sigis  <- 0.2              # Lymphatic reflection coefficient, all tissues (text p.73)

    # === Human (71 kg male) physiological parameters - Shah & Betts 2012 Table 4 ===
    # Volumes are converted from mL to L (mL / 1000); flows from mL/h to L/h (mL/h / 1000).

    # Central pools
    v_plasma <- 3.126
    v_bcc    <- 2.558

    # Lymph node - Total V = Cell V = 274 mL; treated as a single mixing
    # compartment. Its outflow l_lnode is set with the lung flow below.
    v_lnode  <- 0.274

    # Heart
    v_ht_vp <- 0.0131; v_ht_bc <- 0.0108; v_ht_e <- 0.00171; v_ht_is <- 0.0488
    q_ht    <- 7.752;  bcq_ht  <- 6.342;  sv_ht  <- 0.95
    l_ht    <- q_ht / 500

    # Lung. Volumes from Table 4; flows are set from the tissue rows below.
    v_lu_vp <- 0.0550; v_lu_bc <- 0.0450; v_lu_e <- 0.00500; v_lu_is <- 0.300
    sv_lu   <- 0.95

    # Muscle
    v_mu_vp <- 0.662;  v_mu_bc <- 0.541;  v_mu_e <- 0.150;   v_mu_is <- 3.910
    q_mu    <- 33.469; bcq_mu  <- 27.383; sv_mu  <- 0.95
    l_mu    <- q_mu / 500

    # Skin
    v_sk_vp <- 0.127;  v_sk_bc <- 0.104;  v_sk_e <- 0.0170;  v_sk_is <- 1.125
    q_sk    <- 11.626; bcq_sk  <- 9.512;  sv_sk  <- 0.95
    l_sk    <- q_sk / 500

    # Adipose
    v_ad_vp <- 0.148;  v_ad_bc <- 0.121;  v_ad_e <- 0.0673;  v_ad_is <- 2.289
    q_ad    <- 11.233; bcq_ad  <- 9.191;  sv_ad  <- 0.95
    l_ad    <- q_ad / 500

    # Bone
    v_bo_vp <- 0.224;  v_bo_bc <- 0.183;  v_bo_e <- 0.0508;  v_bo_is <- 1.891
    q_bo    <- 2.591;  bcq_bo  <- 2.120;  sv_bo  <- 0.85
    l_bo    <- q_bo / 500

    # Brain
    v_br_vp <- 0.0319; v_br_bc <- 0.0261; v_br_e <- 0.00725; v_br_is <- 0.261
    q_br    <- 21.453; bcq_br  <- 17.553; sv_br  <- 0.99
    l_br    <- q_br / 500

    # Kidney
    v_ki_vp <- 0.0182; v_ki_bc <- 0.0149; v_ki_e <- 0.00166; v_ki_is <- 0.0498
    q_ki    <- 36.402; bcq_ki  <- 29.784; sv_ki  <- 0.90
    l_ki    <- q_ki / 500

    # Liver (special - receives portal flow from spleen, pancreas, S.Int, L.Int)
    v_li_vp <- 0.183;  v_li_bc <- 0.149;  v_li_e <- 0.0107;  v_li_is <- 0.429
    q_li    <- 13.210; bcq_li  <- 10.808; sv_li  <- 0.85

    # Small intestine (feeds liver portal)
    v_si_vp <- 0.00615; v_si_bc <- 0.00503; v_si_e <- 0.00193; v_si_is <- 0.0671
    q_si    <- 12.368; bcq_si  <- 10.120; sv_si  <- 0.90
    l_si    <- q_si / 500

    # Large intestine (feeds liver portal)
    v_lr_vp <- 0.00874; v_lr_bc <- 0.00715; v_lr_e <- 0.00274; v_lr_is <- 0.0953
    q_lr    <- 12.867; bcq_lr  <- 10.527; sv_lr  <- 0.95
    l_lr    <- q_lr / 500

    # Pancreas (feeds liver portal)
    v_pa_vp <- 0.00570; v_pa_bc <- 0.00466; v_pa_e <- 0.000518; v_pa_is <- 0.0180
    q_pa    <- 3.056;  bcq_pa  <- 2.500;  sv_pa  <- 0.90
    l_pa    <- q_pa / 500

    # Thymus
    v_th_vp <- 0.000353; v_th_bc <- 0.000288; v_th_e <- 0.0000321; v_th_is <- 0.00109
    q_th    <- 0.353;  bcq_th  <- 0.289;  sv_th  <- 0.90
    l_th    <- q_th / 500

    # Spleen (feeds liver portal)
    v_sp_vp <- 0.0268; v_sp_bc <- 0.0219; v_sp_e <- 0.00111; v_sp_is <- 0.0443
    q_sp    <- 6.343;  bcq_sp  <- 5.189;  sv_sp  <- 0.85
    l_sp    <- q_sp / 500

    # Other (composite carcass: stomach, bladder, gallbladder, thyroid, etc.)
    v_ot_vp <- 0.204;  v_ot_bc <- 0.167;  v_ot_e <- 0.0243;  v_ot_is <- 0.831
    q_ot    <- 5.521;  bcq_ot  <- 4.517;  sv_ot  <- 0.95
    l_ot    <- q_ot / 500

    # Lung plasma and blood-cell flows are the sums of the other tissues' flows,
    # as in the ADAPT code (LU_PLQ_M = 0.373131 L/h = sum of the mouse tissue
    # PLQ values; Table 1 lists 373 mL/h). The lung receives q_lu + l_lu from
    # plasma, sends q_lu to the tissues and l_lu to its interstitium. The
    # Table 4 human lung flows (181.913 and 148.838 L/h) also include the
    # "Ly. Node" row (3.670 and 3.002 L/h), which the equations give no blood
    # flow; used here they would remove mAb at the lung outflow.
    sum_q_X   <- q_ht + q_mu + q_sk + q_ad + q_bo + q_br + q_ki + q_li +
                 q_si + q_lr + q_pa + q_th + q_sp + q_ot
    sum_bcq_X <- bcq_ht + bcq_mu + bcq_sk + bcq_ad + bcq_bo + bcq_br + bcq_ki +
                 bcq_li + bcq_si + bcq_lr + bcq_pa + bcq_th + bcq_sp + bcq_ot
    q_lu      <- sum_q_X
    l_lu      <- q_lu / 500
    bcq_lu    <- sum_bcq_X

    # Liver lymph flow is 1/500 of the liver's total plasma inflow, hepatic
    # artery plus the portal returns (ADAPT code, LIV_LF_M).
    l_li <- (q_li + (q_si - l_si) + (q_lr - l_lr) + (q_pa - l_pa) + (q_sp - l_sp)) / 500

    # Lymph-node outflow to plasma is C_LNLF times the lung plasma flow (ADAPT
    # code, LN_LF_M = C_LNLF * LU_PLQ_M; the text describes C_LNLF as the ratio
    # of this rate to "the plasma flow of the given species"). The Table 4
    # "Ly. Node" flow is not used.
    l_lnode <- c_lnlf * q_lu

    # Pinocytosis clearance. As in the ADAPT code (HE_CL_UP_M = CL_UP * EV_TO_M
    # for every tissue, with EV_TO_M = 1.3088E-04 L the sum of the 15 mouse
    # tissue endosomal volumes), each tissue's clearance is CLup times the
    # whole-body endosomal volume, not the tissue's own volume as the text
    # describes (p.73). The Table 6 CLup was estimated with this form.
    v_e_total <- v_ht_e + v_lu_e + v_mu_e + v_sk_e + v_ad_e + v_bo_e + v_br_e +
                 v_ki_e + v_li_e + v_si_e + v_lr_e + v_pa_e + v_th_e + v_sp_e +
                 v_ot_e
    cl_uptake_ht <- clup_pv * v_e_total
    cl_uptake_lu <- clup_pv * v_e_total
    cl_uptake_mu <- clup_pv * v_e_total
    cl_uptake_sk <- clup_pv * v_e_total
    cl_uptake_ad <- clup_pv * v_e_total
    cl_uptake_bo <- clup_pv * v_e_total
    cl_uptake_br <- clup_pv * v_e_total
    cl_uptake_ki <- clup_pv * v_e_total
    cl_uptake_li <- clup_pv * v_e_total
    cl_uptake_si <- clup_pv * v_e_total
    cl_uptake_lr <- clup_pv * v_e_total
    cl_uptake_pa <- clup_pv * v_e_total
    cl_uptake_th <- clup_pv * v_e_total
    cl_uptake_sp <- clup_pv * v_e_total
    cl_uptake_ot <- clup_pv * v_e_total

    # === Concentration aliases (used in the ODE right-hand sides) ===

    cv_p   <- plasma  / v_plasma
    cv_bcc <- bcc     / v_bcc
    cv_ln  <- lnode   / v_lnode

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

    cv_br <- vp_brain / v_br_vp; cb_br <- bc_brain / v_br_bc; c_br_endosome_unbound <- brain_endosome_unbound / v_br_e
    c_br_endosome_bound <- brain_endosome_bound / v_br_e; c_br_fcrn_unbound <- brain_fcrn_unbound / v_br_e; cis_br <- is_brain / v_br_is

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

    # === Vascular plasma ODEs (Eq 4 / Eq 11) ===
    # Arterial input: lung vascular plasma feeds every tissue except itself; the lung
    # is fed from central plasma at q_lu + l_lu and passes q_lu on to the tissues
    # (ADAPT code). Liver also receives portal venous outflow from spleen,
    # pancreas, small intestine, and large intestine (Eq 11).

    d/dt(vp_heart) <- q_ht * cv_lu - (q_ht - l_ht) * cv_ht - (1 - sv_ht) * l_ht * cv_ht - cl_uptake_ht * cv_ht + cl_uptake_ht * fr * c_ht_endosome_bound
    d/dt(vp_lung) <- (q_lu + l_lu) * cv_p - q_lu * cv_lu - (1 - sv_lu) * l_lu * cv_lu - cl_uptake_lu * cv_lu + cl_uptake_lu * fr * c_lu_endosome_bound
    d/dt(vp_muscle) <- q_mu * cv_lu - (q_mu - l_mu) * cv_mu - (1 - sv_mu) * l_mu * cv_mu - cl_uptake_mu * cv_mu + cl_uptake_mu * fr * c_mu_endosome_bound
    d/dt(vp_skin) <- q_sk * cv_lu - (q_sk - l_sk) * cv_sk - (1 - sv_sk) * l_sk * cv_sk - cl_uptake_sk * cv_sk + cl_uptake_sk * fr * c_sk_endosome_bound
    d/dt(vp_adipose) <- q_ad * cv_lu - (q_ad - l_ad) * cv_ad - (1 - sv_ad) * l_ad * cv_ad - cl_uptake_ad * cv_ad + cl_uptake_ad * fr * c_ad_endosome_bound
    d/dt(vp_bone) <- q_bo * cv_lu - (q_bo - l_bo) * cv_bo - (1 - sv_bo) * l_bo * cv_bo - cl_uptake_bo * cv_bo + cl_uptake_bo * fr * c_bo_endosome_bound
    d/dt(vp_brain) <- q_br * cv_lu - (q_br - l_br) * cv_br - (1 - sv_br) * l_br * cv_br - cl_uptake_br * cv_br + cl_uptake_br * fr * c_br_endosome_bound
    d/dt(vp_kidney) <- q_ki * cv_lu - (q_ki - l_ki) * cv_ki - (1 - sv_ki) * l_ki * cv_ki - cl_uptake_ki * cv_ki + cl_uptake_ki * fr * c_ki_endosome_bound
    d/dt(vp_small_intestine) <- q_si * cv_lu - (q_si - l_si) * cv_si - (1 - sv_si) * l_si * cv_si - cl_uptake_si * cv_si + cl_uptake_si * fr * c_si_endosome_bound
    d/dt(vp_large_intestine) <- q_lr * cv_lu - (q_lr - l_lr) * cv_lr - (1 - sv_lr) * l_lr * cv_lr - cl_uptake_lr * cv_lr + cl_uptake_lr * fr * c_lr_endosome_bound
    d/dt(vp_pancreas) <- q_pa * cv_lu - (q_pa - l_pa) * cv_pa - (1 - sv_pa) * l_pa * cv_pa - cl_uptake_pa * cv_pa + cl_uptake_pa * fr * c_pa_endosome_bound
    d/dt(vp_thymus) <- q_th * cv_lu - (q_th - l_th) * cv_th - (1 - sv_th) * l_th * cv_th - cl_uptake_th * cv_th + cl_uptake_th * fr * c_th_endosome_bound
    d/dt(vp_spleen) <- q_sp * cv_lu - (q_sp - l_sp) * cv_sp - (1 - sv_sp) * l_sp * cv_sp - cl_uptake_sp * cv_sp + cl_uptake_sp * fr * c_sp_endosome_bound
    d/dt(vp_other) <- q_ot * cv_lu - (q_ot - l_ot) * cv_ot - (1 - sv_ot) * l_ot * cv_ot - cl_uptake_ot * cv_ot + cl_uptake_ot * fr * c_ot_endosome_bound

    # Liver - Eq 11 (special): hepatic-artery inflow + splanchnic portal returns,
    # outflow proportional to combined plasma flow leaving liver to central plasma.
    qsum_li <- (q_li - l_li) + (q_sp - l_sp) + (q_pa - l_pa) + (q_si - l_si) + (q_lr - l_lr)
    d/dt(vp_liver) <- q_li * cv_lu +
                   (q_sp - l_sp) * cv_sp +
                   (q_pa - l_pa) * cv_pa +
                   (q_si - l_si) * cv_si +
                   (q_lr - l_lr) * cv_lr -
                   qsum_li * cv_li -
                   (1 - sv_li) * l_li * cv_li -
                   cl_uptake_li * cv_li +
                   cl_uptake_li * fr * c_li_endosome_bound

    # === Vascular blood-cell ODEs (Eq 5 / Eq 12) ===
    d/dt(bc_heart) <- bcq_ht * (cb_lu - cb_ht)
    d/dt(bc_lung) <- bcq_lu * (cv_bcc - cb_lu)
    d/dt(bc_muscle) <- bcq_mu * (cb_lu - cb_mu)
    d/dt(bc_skin) <- bcq_sk * (cb_lu - cb_sk)
    d/dt(bc_adipose) <- bcq_ad * (cb_lu - cb_ad)
    d/dt(bc_bone) <- bcq_bo * (cb_lu - cb_bo)
    d/dt(bc_brain) <- bcq_br * (cb_lu - cb_br)
    d/dt(bc_kidney) <- bcq_ki * (cb_lu - cb_ki)
    d/dt(bc_small_intestine) <- bcq_si * (cb_lu - cb_si)
    d/dt(bc_large_intestine) <- bcq_lr * (cb_lu - cb_lr)
    d/dt(bc_pancreas) <- bcq_pa * (cb_lu - cb_pa)
    d/dt(bc_thymus) <- bcq_th * (cb_lu - cb_th)
    d/dt(bc_spleen) <- bcq_sp * (cb_lu - cb_sp)
    d/dt(bc_other) <- bcq_ot * (cb_lu - cb_ot)

    # Liver blood cells - Eq 12 (portal returns from spleen, pancreas, S.Int, L.Int)
    bcqsum_li <- bcq_li + bcq_sp + bcq_pa + bcq_si + bcq_lr
    d/dt(bc_liver) <- bcq_li * cb_lu +
                   bcq_sp * cb_sp +
                   bcq_pa * cb_pa +
                   bcq_si * cb_si +
                   bcq_lr * cb_lr -
                   bcqsum_li * cb_li

    # === Endosomal compartment ODEs (Eq 6 / Eq 7 / Eq 8) ===
    # bind_X = Kon * C_eu * C_fr * V_e gives the rate (nmol/h) at which mAb binds
    # FcRn within tissue X's endosomal space.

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

    bind_br <- kon * c_br_endosome_unbound * c_br_fcrn_unbound * v_br_e; unbinding_br <- koff * brain_endosome_bound
    d/dt(brain_endosome_unbound) <- cl_uptake_br * (cv_br + cis_br) - bind_br + unbinding_br - kdeg * brain_endosome_unbound
    d/dt(brain_endosome_bound) <- bind_br - unbinding_br - cl_uptake_br * c_br_endosome_bound
    d/dt(brain_fcrn_unbound) <- unbinding_br - bind_br + cl_uptake_br * c_br_endosome_bound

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

    # === Interstitial ODEs (Eq 9, antigen-binding terms zero for nonspecific mAb) ===
    d/dt(is_heart) <- (1 - sv_ht) * l_ht * cv_ht - (1 - sigis) * l_ht * cis_ht - cl_uptake_ht * cis_ht + cl_uptake_ht * (1 - fr) * c_ht_endosome_bound
    d/dt(is_lung) <- (1 - sv_lu) * l_lu * cv_lu - (1 - sigis) * l_lu * cis_lu - cl_uptake_lu * cis_lu + cl_uptake_lu * (1 - fr) * c_lu_endosome_bound
    d/dt(is_muscle) <- (1 - sv_mu) * l_mu * cv_mu - (1 - sigis) * l_mu * cis_mu - cl_uptake_mu * cis_mu + cl_uptake_mu * (1 - fr) * c_mu_endosome_bound
    d/dt(is_skin) <- (1 - sv_sk) * l_sk * cv_sk - (1 - sigis) * l_sk * cis_sk - cl_uptake_sk * cis_sk + cl_uptake_sk * (1 - fr) * c_sk_endosome_bound
    d/dt(is_adipose) <- (1 - sv_ad) * l_ad * cv_ad - (1 - sigis) * l_ad * cis_ad - cl_uptake_ad * cis_ad + cl_uptake_ad * (1 - fr) * c_ad_endosome_bound
    d/dt(is_bone) <- (1 - sv_bo) * l_bo * cv_bo - (1 - sigis) * l_bo * cis_bo - cl_uptake_bo * cis_bo + cl_uptake_bo * (1 - fr) * c_bo_endosome_bound
    d/dt(is_brain) <- (1 - sv_br) * l_br * cv_br - (1 - sigis) * l_br * cis_br - cl_uptake_br * cis_br + cl_uptake_br * (1 - fr) * c_br_endosome_bound
    d/dt(is_kidney) <- (1 - sv_ki) * l_ki * cv_ki - (1 - sigis) * l_ki * cis_ki - cl_uptake_ki * cis_ki + cl_uptake_ki * (1 - fr) * c_ki_endosome_bound
    d/dt(is_liver) <- (1 - sv_li) * l_li * cv_li - (1 - sigis) * l_li * cis_li - cl_uptake_li * cis_li + cl_uptake_li * (1 - fr) * c_li_endosome_bound
    d/dt(is_small_intestine) <- (1 - sv_si) * l_si * cv_si - (1 - sigis) * l_si * cis_si - cl_uptake_si * cis_si + cl_uptake_si * (1 - fr) * c_si_endosome_bound
    d/dt(is_large_intestine) <- (1 - sv_lr) * l_lr * cv_lr - (1 - sigis) * l_lr * cis_lr - cl_uptake_lr * cis_lr + cl_uptake_lr * (1 - fr) * c_lr_endosome_bound
    d/dt(is_pancreas) <- (1 - sv_pa) * l_pa * cv_pa - (1 - sigis) * l_pa * cis_pa - cl_uptake_pa * cis_pa + cl_uptake_pa * (1 - fr) * c_pa_endosome_bound
    d/dt(is_thymus) <- (1 - sv_th) * l_th * cv_th - (1 - sigis) * l_th * cis_th - cl_uptake_th * cis_th + cl_uptake_th * (1 - fr) * c_th_endosome_bound
    d/dt(is_spleen) <- (1 - sv_sp) * l_sp * cv_sp - (1 - sigis) * l_sp * cis_sp - cl_uptake_sp * cis_sp + cl_uptake_sp * (1 - fr) * c_sp_endosome_bound
    d/dt(is_other) <- (1 - sv_ot) * l_ot * cv_ot - (1 - sigis) * l_ot * cis_ot - cl_uptake_ot * cis_ot + cl_uptake_ot * (1 - fr) * c_ot_endosome_bound

    # === Central plasma (Eq 1) ===
    # Sums venous returns from tissues whose blood drains directly to plasma
    # (heart, kidney, muscle, skin, brain, adipose, thymus, bone, other) plus
    # the liver venous outflow that bundles its own plus splanchnic portal
    # tributaries, plus return from the lymph node, minus arterial outflow to
    # the lung.
    d/dt(plasma) <- (q_ht - l_ht) * cv_ht +
                    (q_ki - l_ki) * cv_ki +
                    (q_mu - l_mu) * cv_mu +
                    (q_sk - l_sk) * cv_sk +
                    (q_br - l_br) * cv_br +
                    (q_ad - l_ad) * cv_ad +
                    (q_th - l_th) * cv_th +
                    qsum_li * cv_li +
                    (q_bo - l_bo) * cv_bo +
                    (q_ot - l_ot) * cv_ot +
                    l_lnode * cv_ln -
                    (q_lu + l_lu) * cv_p

    # === Central blood cells (Eq 2) ===
    d/dt(bcc) <- bcq_ht * cb_ht +
                 bcq_ki * cb_ki +
                 bcq_mu * cb_mu +
                 bcq_sk * cb_sk +
                 bcq_br * cb_br +
                 bcq_ad * cb_ad +
                 bcq_th * cb_th +
                 bcqsum_li * cb_li +
                 bcq_bo * cb_bo +
                 bcq_ot * cb_ot -
                 bcq_lu * cv_bcc

    # === Lymph node (Eq 3) ===
    d/dt(lnode) <- (1 - sigis) * l_ht * cis_ht +
                   (1 - sigis) * l_lu * cis_lu +
                   (1 - sigis) * l_mu * cis_mu +
                   (1 - sigis) * l_sk * cis_sk +
                   (1 - sigis) * l_ad * cis_ad +
                   (1 - sigis) * l_bo * cis_bo +
                   (1 - sigis) * l_br * cis_br +
                   (1 - sigis) * l_ki * cis_ki +
                   (1 - sigis) * l_li * cis_li +
                   (1 - sigis) * l_si * cis_si +
                   (1 - sigis) * l_lr * cis_lr +
                   (1 - sigis) * l_pa * cis_pa +
                   (1 - sigis) * l_th * cis_th +
                   (1 - sigis) * l_sp * cis_sp +
                   (1 - sigis) * l_ot * cis_ot -
                   l_lnode * cv_ln

    # === Initial conditions ===
    # All mAb states start at zero (IV bolus dose enters plasma via the data
    # event table). Free FcRn at fcrn = 4.98e-5 M = fcrn nM in every tissue
    # endosomal space; bound FcRn-mAb starts at zero.
    heart_fcrn_unbound(0) <- fcrn * v_ht_e
    lung_fcrn_unbound(0) <- fcrn * v_lu_e
    muscle_fcrn_unbound(0) <- fcrn * v_mu_e
    skin_fcrn_unbound(0) <- fcrn * v_sk_e
    adipose_fcrn_unbound(0) <- fcrn * v_ad_e
    bone_fcrn_unbound(0) <- fcrn * v_bo_e
    brain_fcrn_unbound(0) <- fcrn * v_br_e
    kidney_fcrn_unbound(0) <- fcrn * v_ki_e
    liver_fcrn_unbound(0) <- fcrn * v_li_e
    small_intestine_fcrn_unbound(0) <- fcrn * v_si_e
    large_intestine_fcrn_unbound(0) <- fcrn * v_lr_e
    pancreas_fcrn_unbound(0) <- fcrn * v_pa_e
    thymus_fcrn_unbound(0) <- fcrn * v_th_e
    spleen_fcrn_unbound(0) <- fcrn * v_sp_e
    other_fcrn_unbound(0) <- fcrn * v_ot_e

    # === Observation ===
    # Cc reports the central plasma concentration (nM). The state amounts are in
    # nmol; users dosing in mg should convert via dose_nmol = dose_mg / MW * 1e6
    # where MW is the antibody molar mass in g/mol (e.g., 144,190 g/mol for
    # adalimumab, so 355 mg is 2,462 nmol).
    Cc <- cv_p
  })
}
