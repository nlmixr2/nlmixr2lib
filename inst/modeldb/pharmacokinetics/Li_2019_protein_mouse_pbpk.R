Li_2019_protein_mouse_pbpk <- function() {
  description <- "PBPK (whole-body, 15-tissue two-pore platform). Preclinical (mouse, 28 g). Bottom-up two-pore physiologically based pharmacokinetic model with de novo derived size-dependent transvascular extravasation and glomerular filtration parameters for predicting plasma PK of different-size protein therapeutics (13 kDa nanobody to 150 kDa IgG without FcRn recycling). 15 tissues x 3 sub-compartments (vascular plasma, endosomal, interstitial) plus central plasma and lymph node, totalling 47 ODE states."
  reference <- paste(
    "Li Z, Shah DK. Two-pore physiologically based pharmacokinetic model with de novo derived parameters for predicting plasma PK of different size protein therapeutics.",
    "J Pharmacokinet Pharmacodyn. 2019;46(3):305-318.",
    "doi:10.1007/s10928-019-09639-2.",
    "Whole-body physiological framework adapted from Shah DK, Betts AM (2012) J Pharmacokinet Pharmacodyn 39(1):67-86; see modellib('Shah_2012_mAb_PBPK').",
    sep = " "
  )
  vignette <- "Li_2019_protein_mouse_pbpk"
  paper_specific_parameters <- c(
    "lr_large",
    "lr_small",
    "lcoef_two_pore_conductance",
    "ratio_isogravimetric_lymph_flow"
  )
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )
  dosing <- "plasma"

  compartmentData <- list(
    # Tissue vascular plasma space (15 tissues; Table 1)
    vp_heart = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_lung = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_muscle = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_skin = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_adipose = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_bone = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_brain = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_kidney = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_liver = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_small_intestine = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_large_intestine = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_pancreas = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_thymus = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_spleen = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    vp_other = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    # Tissue vascular-endothelial endosomal space (15 tissues; Eq. 4, no FcRn recycling)
    heart_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    lung_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    muscle_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    skin_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    adipose_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    bone_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    brain_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    kidney_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    liver_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    small_intestine_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    large_intestine_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    pancreas_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    thymus_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    spleen_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    other_endosome_unbound = list(analyte = "protein", units = "ug", specimen = "endosome", verified = TRUE),
    # Tissue interstitial space (15 tissues; Eq. 5)
    is_heart = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_adipose = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_brain = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_small_intestine = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_large_intestine = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_pancreas = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_thymus = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    is_other = list(analyte = "protein", units = "ug", specimen = "tissue", verified = TRUE),
    # Central venous plasma and pooled lymph node (Eqs. 1-2)
    plasma = list(analyte = "protein", units = "ug", specimen = "plasma", verified = TRUE),
    lnode = list(analyte = "protein", units = "ug", specimen = "lymph", verified = TRUE)
  )

  covariateData <- list(
    MW = list(
      description = "Molecular weight of the administered protein therapeutic",
      units = "g/mol",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Molecule-level physicochemical attribute (numerically identical in g/mol and Da).",
        "Drives de novo calculation of Stokes-Einstein radius ae (Eq. 19), large- and small-pore",
        "accessible area fractions A/A0 (Supplement Eqs. 25-26), vascular reflection coefficients",
        "sigma_L and sigma_S (Supplement Eqs. 27-28), Peclet numbers Pe_L and Pe_S (Supplement",
        "Eqs. 29-30), permeability-surface area products PS_L and PS_S (Eqs. 16-17), and the",
        "glomerular sieving coefficient theta (Eq. 8, which uses MW / 1000 in kDa).",
        "Validated across 13,000 g/mol (nanobody) to 150,000 g/mol (IgG in FcRn-KO mice)."
      ),
      source_name = "MW"
    )
  )

  population <- list(
    species = "mouse (28 g)",
    n_subjects = NA_integer_,
    n_studies = 35L,
    weight_range = "28 g reference mouse physiology (Table 1)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy, tumor-xenograft-bearing, and FcRn-knockout mice across published literature biodistribution studies (Supplementary Tables s1 and s2)",
    dose_range = "0.1 to 160 ug/animal IV bolus across 8 non-FcRn-binding protein classes (13-150 kDa; Supplementary Table s1)",
    notes = paste(
      "Bottom-up mechanistic PBPK model with zero fitted parameters; all physiological volumes",
      "and plasma flows (Table 1) and size-independent system parameters (Table 2) are taken a priori",
      "from published mouse literature (primarily Shah & Betts 2012, Rippe & Haraldsson 1987/1994,",
      "and Sepp et al. 2015). Validated against 35 published mouse IV PK studies spanning nanobody",
      "(13 kDa), scFv (27 kDa), diabody (50 kDa), Fab (50 kDa), scFv2 (55 kDa), minibody (80 kDa),",
      "F(ab)2 (100 kDa), scFv-Fc (105 kDa), and IgG in FcRn-knockout mice (150 kDa)."
    ),
    scope_note = paste(
      "Deterministic mechanistic platform model with no between-subject variability and no",
      "residual error, intended for typical-value a priori prediction of plasma and tissue PK",
      "for non-FcRn-binding proteins (or IgG in FcRn-KO mice) given molecular weight MW."
    )
  )

  ini({
    # Size-independent two-pore and physiological system parameters (Table 2)
    lr_large    <- fixed(log(22.85)); label("Large pore radius of microvascular endothelium (nm)")                                # Table 2, rL = 22.85 nm (Rippe & Haraldsson 1987)
    lr_small    <- fixed(log(4.44));  label("Small pore radius of microvascular endothelium (nm)")                                # Table 2, rS = 4.44 nm (Rippe & Haraldsson 1987)
    f_hydraulic_conductance_large_pore <- fixed(0.042);      label("Fractional hydraulic conductance of large pores (fraction)")                         # Table 2, alphaL = 0.042 (alphaS = 1 - alphaL = 0.958)
    lcl_pinocytosis_per_volume       <- fixed(log(0.55));  label("Pinocytosis rate of vascular endothelial cells per unit endosomal volume (L/h/L)")   # Table 2, Clup = 0.55 L/hr/L (Shah & Betts 2012)
    lgfr        <- fixed(log(0.278)); label("Mouse glomerular filtration rate (mL/min)")                                          # Table 2, GFR = 0.278 mL/min
    lkdeg       <- fixed(log(32.2));  label("First-order lysosomal degradation rate constant (1/h)")                              # Table 2, kdeg = 32.2 1/hr (Shah & Betts 2012)
    reflection_lymph       <- fixed(0.2);        label("Lymphatic reflection coefficient across all tissues (unitless)")                     # Table 2, sigma_i = 0.2 (Shah & Betts 2012)

    # De novo two-pore closure constants (Supplementary Material Eqs. 14 and 20)
    ratio_isogravimetric_lymph_flow          <- fixed(0.38);       label("Circular isogravimetric-to-lymph flow ratio (unitless)")                             # Supplement Eq. 14, x_j = 0.38 (verified vs Table 4 Jiso_heart)
    lcoef_two_pore_conductance         <- fixed(log(13197)); label("Two-pore diffusivity-conductance constant Xp (nm^3)")                                # Supplement Eq. 20, Xp = 13197 nm^3 (verified vs Table 4 PS, Pe)
  })

  model({
    # === 1. Back-transformed system parameters ===
    r_large <- exp(lr_large)     # nm
    r_small <- exp(lr_small)     # nm
    alpha_small <- 1 - f_hydraulic_conductance_large_pore
    clup_pv <- exp(lcl_pinocytosis_per_volume)        # L/h/L = mL/h/mL
    gfr_mlh <- exp(lgfr) * 60    # mL/min -> mL/h (16.68 mL/h at 0.278 mL/min)
    kdeg    <- exp(lkdeg)        # 1/h
    coef_two_pore_conductance      <- exp(lcoef_two_pore_conductance)          # nm^3

    # === 2. De novo size-dependent two-pore and renal parameters ===
    # MW is supplied in g/mol (= Da); Eq. 8 uses MW in kDa.
    mw_kda <- MW / 1000

    # Stokes-Einstein hydrodynamic radius (Eq. 19; Venturoli & Rippe 2005)
    ae <- 0.0483 * MW ^ 0.386

    # Fractional accessible cross-sectional pore area (Supplement Eqs. 25-26)
    aa0_s <- 0.2352 * exp(-0.00008295 * MW) + 0.7767 * exp(-0.00053095 * MW)
    aa0_l <- 0.3429 * exp(-0.00012175 * MW) + 0.6571 * exp(-0.00000421 * MW)

    # Vascular reflection coefficients for large and small pores (Supplement Eqs. 27-28)
    sig_l <- 0.000035 * MW ^ 0.717
    sig_s <- 1 - 0.8489 * exp(-0.00004 * MW)

    # Dimensionless PS/J proportionality constants (Supplement Eqs. 23-24)
    x_p_s <- coef_two_pore_conductance * (1 / ae) * aa0_s * alpha_small / (r_small ^ 2)
    x_p_l <- coef_two_pore_conductance * (1 / ae) * aa0_l * f_hydraulic_conductance_large_pore / (r_large ^ 2)

    # Large- and small-pore Peclet numbers (Supplement Eqs. 29-30; tissue-independent)
    pe_l <- (ratio_isogravimetric_lymph_flow + f_hydraulic_conductance_large_pore) * (1 - sig_l) / x_p_l
    pe_s <- (-ratio_isogravimetric_lymph_flow + alpha_small) * (1 - sig_s) / x_p_s

    # Patlak factors Pe / (exp(Pe) - 1) (Main Eqs. 9-10; corrected from MathML exp(Pe - 1))
    pat_l <- pe_l / (exp(pe_l) - 1)
    pat_s <- pe_s / (exp(pe_s) - 1)

    # Combined dimensionless two-pore conductance per unit tissue lymph flow J_i:
    #   CL_tp,i * C_i^V = k_diff * J_i * (C_i^V - C_i^IS) + k_conv * J_i * C_i^V
    k_diff <- x_p_l * pat_l + x_p_s * pat_s
    k_conv <- (ratio_isogravimetric_lymph_flow + f_hydraulic_conductance_large_pore) * (1 - sig_l) + (-ratio_isogravimetric_lymph_flow + alpha_small) * (1 - sig_s)

    # Glomerular sieving coefficient (Eq. 8; sign corrected to -0.028 * (mw_kda - 72.3)
    # to match Table 4 theta across 13-150 kDa) and renal clearance (Eq. 6, mL/h)
    theta <- exp(1 - 8.7 / (1 + exp(-0.028 * (mw_kda - 72.3))))
    clr   <- gfr_mlh * theta

    # === 3. Mouse (28 g) physiological parameters (Table 1; volumes mL, flows mL/h) ===
    v_plasma <- 0.944
    v_lnode  <- 0.113

    # Heart
    v_ht_vp <- 0.00585; v_ht_e <- 0.00076;  v_ht_is <- 0.0217
    q_ht    <- 36.5;    l_ht   <- 0.002 * q_ht; cl_uptake_ht <- clup_pv * v_ht_e

    # Lung (volumes from Table 1; plasma flow q_lu closed below from arterial sum)
    v_lu_vp <- 0.0295;  v_lu_e <- 0.00102;  v_lu_is <- 0.0384
    cl_uptake_lu  <- clup_pv * v_lu_e

    # Muscle
    v_mu_vp <- 0.249;   v_mu_e <- 0.0566;   v_mu_is <- 1.47
    q_mu    <- 86.1;    l_mu   <- 0.002 * q_mu; cl_uptake_mu <- clup_pv * v_mu_e

    # Skin
    v_sk_vp <- 0.188;   v_sk_e <- 0.0251;   v_sk_is <- 1.66
    q_sk    <- 27.8;    l_sk   <- 0.002 * q_sk; cl_uptake_sk <- clup_pv * v_sk_e

    # Adipose
    v_ad_vp <- 0.0218;  v_ad_e <- 0.00991;  v_ad_is <- 0.337
    q_ad    <- 13.4;    l_ad   <- 0.002 * q_ad; cl_uptake_ad <- clup_pv * v_ad_e

    # Bone
    v_bo_vp <- 0.0621;  v_bo_e <- 0.0141;   v_bo_is <- 0.525
    q_bo    <- 15.2;    l_bo   <- 0.002 * q_bo; cl_uptake_bo <- clup_pv * v_bo_e

    # Brain (Table 1; included in 15-tissue arterial circulation)
    v_br_vp <- 0.0107;  v_br_e <- 0.00243;  v_br_is <- 0.0873
    q_br    <- 11.8;    l_br   <- 0.002 * q_br; cl_uptake_br <- clup_pv * v_br_e

    # Kidney
    v_ki_vp <- 0.0289;  v_ki_e <- 0.00263;  v_ki_is <- 0.0788
    q_ki    <- 68.5;    l_ki   <- 0.002 * q_ki; cl_uptake_ki <- clup_pv * v_ki_e

    # Liver (receives hepatic artery + splanchnic portal venous returns)
    v_li_vp <- 0.164;   v_li_e <- 0.00963;  v_li_is <- 0.385
    q_li    <- 10.3;    cl_uptake_li <- clup_pv * v_li_e

    # Small intestine (portal tributary)
    v_si_vp <- 0.0116;  v_si_e <- 0.00364;  v_si_is <- 0.127
    q_si    <- 58.1;    l_si   <- 0.002 * q_si; cl_uptake_si <- clup_pv * v_si_e

    # Large intestine (portal tributary)
    v_lr_vp <- 0.005;   v_lr_e <- 0.00157;  v_lr_is <- 0.0545
    q_lr    <- 17.3;    l_lr   <- 0.002 * q_lr; cl_uptake_lr <- clup_pv * v_lr_e

    # Pancreas (portal tributary)
    v_pa_vp <- 0.00534; v_pa_e <- 0.000485; v_pa_is <- 0.0169
    q_pa    <- 6.24;    l_pa   <- 0.002 * q_pa; cl_uptake_pa <- clup_pv * v_pa_e

    # Thymus
    v_th_vp <- 0.0005;  v_th_e <- 0.00005;  v_th_is <- 0.00153
    q_th    <- 1.19;    l_th   <- 0.002 * q_th; cl_uptake_th <- clup_pv * v_th_e

    # Spleen (portal tributary)
    v_sp_vp <- 0.0154;  v_sp_e <- 0.000635; v_sp_is <- 0.0254
    q_sp    <- 8.18;    l_sp   <- 0.002 * q_sp; cl_uptake_sp <- clup_pv * v_sp_e

    # Other (composite carcass)
    v_ot_vp <- 0.0195;  v_ot_e <- 0.00233;  v_ot_is <- 0.0797
    q_ot    <- 10.9;    l_ot   <- 0.002 * q_ot; cl_uptake_ot <- clup_pv * v_ot_e

    # Portal inflow to liver and liver lymph flow (0.2% of total liver plasma inflow,
    # matching Shah & Betts 2012 ADAPT code and Liu 2023)
    q_li_upstream <- (q_si - l_si) + (q_lr - l_lr) + (q_pa - l_pa) + (q_sp - l_sp)
    l_li          <- 0.002 * (q_li + q_li_upstream)
    qvout_li      <- q_li - l_li + q_li_upstream

    # Lung plasma flow closed as sum of arterial supplies to the 14 non-lung organs
    # (371.51 mL/h vs Table 1 rounded 373 mL/h which includes unmodeled lymph-node flow)
    q_lu <- q_ht + q_mu + q_sk + q_ad + q_bo + q_br + q_ki + q_li +
            q_si + q_lr + q_pa + q_th + q_sp + q_ot
    l_lu <- 0.002 * q_lu

    # Lymph-node outflow closed as sum of all 15 tissue lymph flows (1.669 mL/h vs
    # Table 1 rounded 1.65 mL/h) for exact plasma-lymph fluid conservation
    l_lnode <- l_ht + l_lu + l_mu + l_sk + l_ad + l_bo + l_br + l_ki +
               l_li + l_si + l_lr + l_pa + l_th + l_sp + l_ot

    # === 4. Concentration aliases (ug/mL) ===
    cv_p  <- plasma / v_plasma
    cv_ln <- lnode  / v_lnode

    cv_ht <- vp_heart           / v_ht_vp; cis_ht <- is_heart           / v_ht_is
    cv_lu <- vp_lung            / v_lu_vp; cis_lu <- is_lung            / v_lu_is
    cv_mu <- vp_muscle          / v_mu_vp; cis_mu <- is_muscle          / v_mu_is
    cv_sk <- vp_skin            / v_sk_vp; cis_sk <- is_skin            / v_sk_is
    cv_ad <- vp_adipose         / v_ad_vp; cis_ad <- is_adipose         / v_ad_is
    cv_bo <- vp_bone            / v_bo_vp; cis_bo <- is_bone            / v_bo_is
    cv_br <- vp_brain           / v_br_vp; cis_br <- is_brain           / v_br_is
    cv_ki <- vp_kidney          / v_ki_vp; cis_ki <- is_kidney          / v_ki_is
    cv_li <- vp_liver           / v_li_vp; cis_li <- is_liver           / v_li_is
    cv_si <- vp_small_intestine / v_si_vp; cis_si <- is_small_intestine / v_si_is
    cv_lr <- vp_large_intestine / v_lr_vp; cis_lr <- is_large_intestine / v_lr_is
    cv_pa <- vp_pancreas        / v_pa_vp; cis_pa <- is_pancreas        / v_pa_is
    cv_th <- vp_thymus          / v_th_vp; cis_th <- is_thymus          / v_th_is
    cv_sp <- vp_spleen          / v_sp_vp; cis_sp <- is_spleen          / v_sp_is
    cv_ot <- vp_other           / v_ot_vp; cis_ot <- is_other           / v_ot_is

    # === 5. Transvascular two-pore fluxes (ug/h; Main Eqs. 9-10) ===
    flux_ht <- l_ht * (k_diff * (cv_ht - cis_ht) + k_conv * cv_ht)
    flux_lu <- l_lu * (k_diff * (cv_lu - cis_lu) + k_conv * cv_lu)
    flux_mu <- l_mu * (k_diff * (cv_mu - cis_mu) + k_conv * cv_mu)
    flux_sk <- l_sk * (k_diff * (cv_sk - cis_sk) + k_conv * cv_sk)
    flux_ad <- l_ad * (k_diff * (cv_ad - cis_ad) + k_conv * cv_ad)
    flux_bo <- l_bo * (k_diff * (cv_bo - cis_bo) + k_conv * cv_bo)
    flux_br <- l_br * (k_diff * (cv_br - cis_br) + k_conv * cv_br)
    flux_ki <- l_ki * (k_diff * (cv_ki - cis_ki) + k_conv * cv_ki)
    flux_li <- l_li * (k_diff * (cv_li - cis_li) + k_conv * cv_li)
    flux_si <- l_si * (k_diff * (cv_si - cis_si) + k_conv * cv_si)
    flux_lr <- l_lr * (k_diff * (cv_lr - cis_lr) + k_conv * cv_lr)
    flux_pa <- l_pa * (k_diff * (cv_pa - cis_pa) + k_conv * cv_pa)
    flux_th <- l_th * (k_diff * (cv_th - cis_th) + k_conv * cv_th)
    flux_sp <- l_sp * (k_diff * (cv_sp - cis_sp) + k_conv * cv_sp)
    flux_ot <- l_ot * (k_diff * (cv_ot - cis_ot) + k_conv * cv_ot)

    # === 6. Organ vascular plasma ODEs (Main Eqs. 3 and 7) ===
    d/dt(vp_heart)           <- q_ht * cv_lu - (q_ht - l_ht) * cv_ht - flux_ht - cl_uptake_ht * cv_ht
    d/dt(vp_lung)            <- (q_lu + l_lu) * cv_p - q_lu * cv_lu - flux_lu - cl_uptake_lu * cv_lu
    d/dt(vp_muscle)          <- q_mu * cv_lu - (q_mu - l_mu) * cv_mu - flux_mu - cl_uptake_mu * cv_mu
    d/dt(vp_skin)            <- q_sk * cv_lu - (q_sk - l_sk) * cv_sk - flux_sk - cl_uptake_sk * cv_sk
    d/dt(vp_adipose)         <- q_ad * cv_lu - (q_ad - l_ad) * cv_ad - flux_ad - cl_uptake_ad * cv_ad
    d/dt(vp_bone)            <- q_bo * cv_lu - (q_bo - l_bo) * cv_bo - flux_bo - cl_uptake_bo * cv_bo
    d/dt(vp_brain)           <- q_br * cv_lu - (q_br - l_br) * cv_br - flux_br - cl_uptake_br * cv_br
    d/dt(vp_kidney)          <- q_ki * cv_lu - (q_ki - l_ki) * cv_ki - flux_ki - (cl_uptake_ki + clr) * cv_ki
    d/dt(vp_small_intestine) <- q_si * cv_lu - (q_si - l_si) * cv_si - flux_si - cl_uptake_si * cv_si
    d/dt(vp_large_intestine) <- q_lr * cv_lu - (q_lr - l_lr) * cv_lr - flux_lr - cl_uptake_lr * cv_lr
    d/dt(vp_pancreas)        <- q_pa * cv_lu - (q_pa - l_pa) * cv_pa - flux_pa - cl_uptake_pa * cv_pa
    d/dt(vp_thymus)          <- q_th * cv_lu - (q_th - l_th) * cv_th - flux_th - cl_uptake_th * cv_th
    d/dt(vp_spleen)          <- q_sp * cv_lu - (q_sp - l_sp) * cv_sp - flux_sp - cl_uptake_sp * cv_sp
    d/dt(vp_other)           <- q_ot * cv_lu - (q_ot - l_ot) * cv_ot - flux_ot - cl_uptake_ot * cv_ot
    d/dt(vp_liver)           <- q_li * cv_lu +
      (q_si - l_si) * cv_si + (q_lr - l_lr) * cv_lr +
      (q_pa - l_pa) * cv_pa + (q_sp - l_sp) * cv_sp -
      qvout_li * cv_li - flux_li - cl_uptake_li * cv_li

    # === 7. Endosomal ODEs (Main Eq. 4; fluid-phase pinocytosis and degradation) ===
    d/dt(heart_endosome_unbound)           <- cl_uptake_ht * (cv_ht + cis_ht) - kdeg * heart_endosome_unbound
    d/dt(lung_endosome_unbound)            <- cl_uptake_lu * (cv_lu + cis_lu) - kdeg * lung_endosome_unbound
    d/dt(muscle_endosome_unbound)          <- cl_uptake_mu * (cv_mu + cis_mu) - kdeg * muscle_endosome_unbound
    d/dt(skin_endosome_unbound)            <- cl_uptake_sk * (cv_sk + cis_sk) - kdeg * skin_endosome_unbound
    d/dt(adipose_endosome_unbound)         <- cl_uptake_ad * (cv_ad + cis_ad) - kdeg * adipose_endosome_unbound
    d/dt(bone_endosome_unbound)            <- cl_uptake_bo * (cv_bo + cis_bo) - kdeg * bone_endosome_unbound
    d/dt(brain_endosome_unbound)           <- cl_uptake_br * (cv_br + cis_br) - kdeg * brain_endosome_unbound
    d/dt(kidney_endosome_unbound)          <- cl_uptake_ki * (cv_ki + cis_ki) - kdeg * kidney_endosome_unbound
    d/dt(liver_endosome_unbound)           <- cl_uptake_li * (cv_li + cis_li) - kdeg * liver_endosome_unbound
    d/dt(small_intestine_endosome_unbound) <- cl_uptake_si * (cv_si + cis_si) - kdeg * small_intestine_endosome_unbound
    d/dt(large_intestine_endosome_unbound) <- cl_uptake_lr * (cv_lr + cis_lr) - kdeg * large_intestine_endosome_unbound
    d/dt(pancreas_endosome_unbound)        <- cl_uptake_pa * (cv_pa + cis_pa) - kdeg * pancreas_endosome_unbound
    d/dt(thymus_endosome_unbound)          <- cl_uptake_th * (cv_th + cis_th) - kdeg * thymus_endosome_unbound
    d/dt(spleen_endosome_unbound)          <- cl_uptake_sp * (cv_sp + cis_sp) - kdeg * spleen_endosome_unbound
    d/dt(other_endosome_unbound)           <- cl_uptake_ot * (cv_ot + cis_ot) - kdeg * other_endosome_unbound

    # === 8. Interstitial ODEs (Main Eq. 5; mass-conserving pinocytosis term -clu_i * cis_i) ===
    d/dt(is_heart)           <- flux_ht - (1 - reflection_lymph) * l_ht * cis_ht - cl_uptake_ht * cis_ht
    d/dt(is_lung)            <- flux_lu - (1 - reflection_lymph) * l_lu * cis_lu - cl_uptake_lu * cis_lu
    d/dt(is_muscle)          <- flux_mu - (1 - reflection_lymph) * l_mu * cis_mu - cl_uptake_mu * cis_mu
    d/dt(is_skin)            <- flux_sk - (1 - reflection_lymph) * l_sk * cis_sk - cl_uptake_sk * cis_sk
    d/dt(is_adipose)         <- flux_ad - (1 - reflection_lymph) * l_ad * cis_ad - cl_uptake_ad * cis_ad
    d/dt(is_bone)            <- flux_bo - (1 - reflection_lymph) * l_bo * cis_bo - cl_uptake_bo * cis_bo
    d/dt(is_brain)           <- flux_br - (1 - reflection_lymph) * l_br * cis_br - cl_uptake_br * cis_br
    d/dt(is_kidney)          <- flux_ki - (1 - reflection_lymph) * l_ki * cis_ki - cl_uptake_ki * cis_ki
    d/dt(is_liver)           <- flux_li - (1 - reflection_lymph) * l_li * cis_li - cl_uptake_li * cis_li
    d/dt(is_small_intestine) <- flux_si - (1 - reflection_lymph) * l_si * cis_si - cl_uptake_si * cis_si
    d/dt(is_large_intestine) <- flux_lr - (1 - reflection_lymph) * l_lr * cis_lr - cl_uptake_lr * cis_lr
    d/dt(is_pancreas)        <- flux_pa - (1 - reflection_lymph) * l_pa * cis_pa - cl_uptake_pa * cis_pa
    d/dt(is_thymus)          <- flux_th - (1 - reflection_lymph) * l_th * cis_th - cl_uptake_th * cis_th
    d/dt(is_spleen)          <- flux_sp - (1 - reflection_lymph) * l_sp * cis_sp - cl_uptake_sp * cis_sp
    d/dt(is_other)           <- flux_ot - (1 - reflection_lymph) * l_ot * cis_ot - cl_uptake_ot * cis_ot

    # === 9. Central venous plasma ODE (Main Eq. 1) ===
    d/dt(plasma) <- (q_ht - l_ht) * cv_ht +
      (q_mu - l_mu) * cv_mu +
      (q_sk - l_sk) * cv_sk +
      (q_ad - l_ad) * cv_ad +
      (q_bo - l_bo) * cv_bo +
      (q_br - l_br) * cv_br +
      (q_ki - l_ki) * cv_ki +
      qvout_li * cv_li +
      (q_th - l_th) * cv_th +
      (q_ot - l_ot) * cv_ot +
      l_lnode * cv_ln -
      (q_lu + l_lu) * cv_p

    # === 10. Pooled lymph node ODE (Main Eq. 2) ===
    d/dt(lnode) <- (1 - reflection_lymph) * (
      l_ht * cis_ht + l_lu * cis_lu + l_mu * cis_mu + l_sk * cis_sk + l_ad * cis_ad +
      l_bo * cis_bo + l_br * cis_br + l_ki * cis_ki + l_li * cis_li + l_si * cis_si +
      l_lr * cis_lr + l_pa * cis_pa + l_th * cis_th + l_sp * cis_sp + l_ot * cis_ot
    ) - l_lnode * cv_ln

    # === 11. Observation (ug/mL) ===
    Cc <- cv_p
  })
}
