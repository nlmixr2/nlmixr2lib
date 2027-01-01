Liu_2023_mAb_mouse_pbpk <- function() {
  description <- "PBPK (whole-body, 15-tissue Shah & Betts 2012 platform). Preclinical (mouse, female BALB/c, 28 g). Inter-antibody variability in monoclonal antibody plasma PK, with the antibody-specific pinocytosis-uptake coefficient F1 driven by a sigmoidal function of the antibody's heparin-chromatography retention time (HEPARIN_RT) and the convective-transport coefficient F2 fixed at the panel median. Fitted simultaneously to IV plasma profiles of 53 aglycosylated human IgG1z SEFL2.2 antibodies dosed at 2 mg/kg."
  reference <- "Liu S, Humphreys SC, Cook KD, Conner KP, Correia AR, Jacobitz AW, Yang M, Primack R, Soto M, Padaki R, Lubomirski M, Smith R, Mock M, Thomas VA. Utility of physiologically based pharmacokinetic modeling to predict inter-antibody variability in monoclonal antibody pharmacokinetics in mice. MAbs. 2023;15(1):2263926. doi:10.1080/19420862.2023.2263926"
  vignette <- "Liu_2023_mAb_mouse_pbpk"
  units <- list(
    time = "h",
    dosing = "nmol",
    concentration = "nmol/L"
  )
  dosing <- "plasma"

  paper_specific_parameters <- c("lclup_scale_min", "lclup_scale_max", "lrt50_clup_scale", "llymph_scale")

  compartmentData <- list(
    # Tissue vascular (plasma) space: mAb amount
    vp_heart = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_lung = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_muscle = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_skin = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_adipose = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_bone = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_brain = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_kidney = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_liver = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_pancreas = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_thymus = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_spleen = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    vp_other = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    # Tissue interstitial space: mAb amount
    is_heart = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_adipose = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_brain = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_small_intestine = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_large_intestine = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_pancreas = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_thymus = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    is_other = list(analyte = "mAb", units = "nmol", specimen = "tissue", verified = TRUE),
    # Endosomal space: FcRn-unbound mAb amount
    heart_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    lung_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    muscle_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    skin_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    adipose_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bone_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    brain_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    kidney_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    liver_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    small_intestine_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    large_intestine_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    pancreas_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    thymus_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    spleen_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    other_endosome_unbound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    # Endosomal space: FcRn-bound mAb amount
    heart_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    lung_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    muscle_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    skin_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    adipose_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    bone_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    brain_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    kidney_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    liver_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    small_intestine_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    large_intestine_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    pancreas_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    thymus_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    spleen_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    other_endosome_bound = list(analyte = "mAb", units = "nmol", specimen = "endosome", verified = TRUE),
    # Endosomal space: free (unoccupied) FcRn amount
    heart_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    lung_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    muscle_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    skin_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    adipose_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    bone_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    brain_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    kidney_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    liver_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    small_intestine_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    large_intestine_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    pancreas_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    thymus_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    spleen_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    other_fcrn_unbound = list(analyte = "FcRn", units = "nmol", specimen = "endosome", verified = TRUE),
    # Central plasma and lymph node
    plasma = list(analyte = "mAb", units = "nmol", specimen = "plasma", verified = TRUE),
    lnode = list(analyte = "mAb", units = "nmol", specimen = "lymph", verified = TRUE)
  )

  covariateData <- list(
    HEPARIN_RT = list(
      description = "Heparin-chromatography retention time of the administered monoclonal antibody",
      units = "min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Molecule-level in-vitro physicochemical attribute, not a subject-level covariate:",
        "every record for a given animal carries the retention time of the antibody that animal received.",
        "Measured on a HiTrap Heparin High Performance 1 mL column (50 mM Tris pH 7.6, 5 mM NaCl loading",
        "buffer; linear 5-400 mM NaCl gradient over 20 column volumes), recorded at the centre of the",
        "elution peak (Liu 2023 Supplementary Methods 1, Heparin Chromatography Assay).",
        "Training-set range 2.92-31.5 min, validation-set range 15.1-32.6 min",
        "(Liu 2023 Supplementary Table S1). The covariate enters the model only through the sigmoidal",
        "F1 relationship; the paper's threshold for flagging a fast-clearing antibody is 16.5 min."
      ),
      source_name = "Heparin_RT"
    )
  )

  population <- list(
    species = "mouse (female BALB/c, 28 g)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6-8 weeks at dosing",
    weight_range = "28 g (Shah & Betts 2012 mouse physiological parameter set)",
    sex_female_pct = 100,
    disease_state = "Healthy wild-type mice; no mouse-cross-reactive target, so no target-mediated drug disposition.",
    dose_range = "2 mg/kg IV bolus per antibody (lateral tail vein), administered as cassettes of up to 5 antibodies per animal with a combined antibody load of 10 mg/kg.",
    notes = paste(
      "Panel of 83 aglycosylated human IgG1z stable-effector-functionless (SEFL) 2.2 antibodies",
      "(N297G plus R292C/V302C engineered disulfide). 19 antibodies with mouse cross-reactivity and",
      "8 with observed immunogenicity were excluded, leaving 56 for individual F1/F2 estimation.",
      "Ab76 (atypical profile), Ab37 and Ab30 (nonspecific-binding assay false positives) were further",
      "removed, leaving 53 antibodies in the simultaneous covariate fit reported in Table 2.",
      "An independent 14-antibody validation panel (Ab85-Ab98) was predicted a priori from HEPARIN_RT.",
      "Serum concentrations were quantified by multiplex electrochemiluminescent immunoassay",
      "(n = 3 animals per time point, mean profiles used for fitting)."
    ),
    scope_note = paste(
      "Mechanistic platform model: no between-subject random effects. Inter-antibody variability is",
      "carried entirely by the HEPARIN_RT covariate on F1. Intended for typical-value simulation of a",
      "named antibody's mouse plasma profile given its heparin retention time."
    )
  )

  ini({
    # --- Inter-antibody variability coefficients (Liu 2023) -------------------
    # Named for the quantity each one scales rather than for the paper's symbol.
    # `clup_scale` is the paper's F1: it multiplies pinocytotic uptake (CLup).
    # `lymph_scale` is the paper's F2: it multiplies organ lymphatic flow (L).
    # clup_scale = clup_scale_min +
    #   (clup_scale_max - clup_scale_min) /
    #   (1 + (rt50_clup_scale / HEPARIN_RT) ^ hill_clup_scale)
    # (Liu 2023 Eq 1 / Eq 2; coefficients a, b, c, d of Table 2).
    lclup_scale_min  <- log(0.67);  label("Pinocytotic-uptake scaling, lower plateau; low-heparin-retention antibodies; paper's F1 coefficient a (unitless)")   # Liu 2023 Table 2, coefficient a = 0.67 (CV% 1.28)
    lclup_scale_max  <- log(3.65);  label("Pinocytotic-uptake scaling, upper plateau; high-heparin-retention antibodies; paper's F1 coefficient b (unitless)")  # Liu 2023 Table 2, coefficient b = 3.65 (CV% 3.37)
    lrt50_clup_scale <- log(17.7);  label("HEPARIN_RT giving half-maximal pinocytotic-uptake scaling; paper's F1 coefficient c (min)")                          # Liu 2023 Table 2, coefficient c = 17.7 (CV% 0.543)
    hill_clup_scale <- 22.7;  label("Sigmoidicity of the HEPARIN_RT to pinocytotic-uptake-scaling relationship; paper's F1 coefficient d (unitless)")     # Liu 2023 Table 2, coefficient d = 22.7 (CV% 7.89)
    llymph_scale     <- fixed(log(1.45)); label("Organ-lymphatic-flow scaling coefficient; paper's F2 (unitless)")                                              # Liu 2023 Results: "we fixed F2 to 1.45, the median F2 value in this panel"

    # --- System parameters -----------------------------------------------------
    # CLup is the one platform parameter Liu 2023 changed relative to Shah & Betts
    # 2012 ("The parameter glossary and values are the same as in Shah and Betts
    # except that the CLup value is set to 0.24 L/h/L").
    lcl_pinocytosis_per_volume  <- fixed(log(0.24));    label("Pinocytosis rate per unit endosomal volume (L/h/L)")   # Liu 2023 Materials and methods, base PBPK model

    # Remaining system parameters inherited from the upstream platform paper
    # (Shah DK, Betts AM. J Pharmacokinet Pharmacodyn. 2012;39(1):67-86, Table 6 and text p.73),
    # which Liu 2023 cites as reference 36 and adopts unchanged.
    lfcrn  <- fixed(log(4.98e-5)); label("Endosomal FcRn concentration (mol/L)")                 # inherited from Shah & Betts 2012 Table 6 (CV% 11.1)
    lkdeg  <- fixed(log(42.9));    label("Endosomal degradation rate of FcRn-unbound mAb (1/h)") # inherited from Shah & Betts 2012 Table 6 (CV% 15.7)
    lf_lymph_node_flow <- fixed(log(9.1));     label("Lymph-node-to-plasma transfer scaling C_LNLF (unitless)")         # inherited from Shah & Betts 2012 Table 6 (CV% > 50)
    lkon   <- fixed(log(8.06e7));  label("FcRn-IgG association rate constant; mouse (1/M/h)")    # inherited from Shah & Betts 2012 text p.73, mouse value
    lkoff  <- fixed(log(6.55));    label("FcRn-IgG dissociation rate constant; mouse (1/h)")     # inherited from Shah & Betts 2012 text p.73, mouse value

    # Liu 2023 states only that a proportional error variance model was assumed
    # ("Estimation and simulation"); no residual-error magnitude is reported
    # anywhere in the paper or its supplement, so it is carried as fixed(0).
    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)")
  })

  model({
    clup_scale_min  <- exp(lclup_scale_min)
    clup_scale_max  <- exp(lclup_scale_max)
    rt50_clup_scale <- exp(lrt50_clup_scale)
    lymph_scale     <- exp(llymph_scale)

    clup_pv <- exp(lcl_pinocytosis_per_volume)
    fcrn_M  <- exp(lfcrn)
    kdeg    <- exp(lkdeg)
    c_lnlf  <- exp(lf_lymph_node_flow)
    kon_M   <- exp(lkon)
    koff    <- exp(lkoff)

    # Molar-to-nanomolar conversions: mAb amounts are nmol and concentrations nM,
    # so FcRn is carried in nM and Kon in 1/(nM h).
    fcrn <- fcrn_M * 1e9   # 4.98e-5 M = 49800 nM
    kon  <- kon_M * 1e-9   # 8.06e7 1/M/h = 0.0806 1/(nM h)

    # Antibody-specific pinocytosis coefficient (Liu 2023 Eq 1 / Eq 2). Sigmoidal
    # in the heparin-chromatography retention time of the administered antibody.
    clup_scale <- clup_scale_min + (clup_scale_max - clup_scale_min) / (1.0 + (rt50_clup_scale / HEPARIN_RT) ^ hill_clup_scale)

    # Fixed system constants (Shah & Betts 2012 text p.73)
    fr    <- 0.715   # fraction of FcRn-bound mAb recycled to the vascular space
    sigis <- 0.2     # lymphatic reflection coefficient, all tissues

    # === Mouse (28 g male) physiology - Shah & Betts 2012 Table 1 ==============
    # Table 1 reports volumes in mL and plasma flows in mL/h; both are divided by
    # 1000 here so the model runs in L, L/h, nmol and nM. Blood-cell
    # sub-compartments are omitted: mAb never enters them, so they are inert
    # (they do not appear in the Liu 2023 Supplementary Methods 2 equations).
    # Lymph flow is 0.2% of the tissue's plasma flow (Supplementary Methods 2,
    # "Lymph Flows": L_ORG = 0.002 * PLQ_ORG).

    v_plasma <- 0.944 / 1000        # Table 1 "Plasma" total volume 0.944 mL
    v_lnode  <- 0.113 / 1000        # Table 1 "Ly. Node" total volume 0.113 mL

    # Heart
    v_ht_vp <- 0.00585 / 1000; v_ht_e <- 0.000760 / 1000; v_ht_is <- 0.0217 / 1000
    q_ht    <- 36.5 / 1000;    sv_ht  <- 0.95
    l_ht    <- 0.002 * q_ht;   cl_uptake_ht <- clup_pv * v_ht_e

    # Lung. Volumes and reflection coefficient from Table 1 / text p.73. The lung
    # plasma flow is derived below as the sum of the arterial supplies to the
    # other 14 tissues (see sum_q_X, 371.51 mL/h) rather than taken as Table 1's
    # 373 mL/h. The 1.49 mL/h difference is the lymph node's perfusion (1.65 mL/h
    # in Table 1, within the table's rounding), which is not a mAb-transport path
    # in this model; using 373 mL/h directly opens a 0.4% arterial leak that is an
    # order of magnitude larger than the antibodies' true clearance (2.6-29 uL/h,
    # Supplementary Table S1).
    v_lu_vp <- 0.0295 / 1000; v_lu_e <- 0.00102 / 1000; v_lu_is <- 0.0384 / 1000
    sv_lu   <- 0.95

    # Muscle
    v_mu_vp <- 0.249 / 1000;  v_mu_e <- 0.0566 / 1000;  v_mu_is <- 1.47 / 1000
    q_mu    <- 86.1 / 1000;   sv_mu  <- 0.95
    l_mu    <- 0.002 * q_mu;  cl_uptake_mu <- clup_pv * v_mu_e

    # Skin
    v_sk_vp <- 0.188 / 1000;  v_sk_e <- 0.0251 / 1000;  v_sk_is <- 1.66 / 1000
    q_sk    <- 27.8 / 1000;   sv_sk  <- 0.95
    l_sk    <- 0.002 * q_sk;  cl_uptake_sk <- clup_pv * v_sk_e

    # Adipose
    v_ad_vp <- 0.0218 / 1000; v_ad_e <- 0.00991 / 1000; v_ad_is <- 0.337 / 1000
    q_ad    <- 13.4 / 1000;   sv_ad  <- 0.95
    l_ad    <- 0.002 * q_ad;  cl_uptake_ad <- clup_pv * v_ad_e

    # Bone
    v_bo_vp <- 0.0621 / 1000; v_bo_e <- 0.0141 / 1000;  v_bo_is <- 0.525 / 1000
    q_bo    <- 15.2 / 1000;   sv_bo  <- 0.85
    l_bo    <- 0.002 * q_bo;  cl_uptake_bo <- clup_pv * v_bo_e

    # Brain
    v_br_vp <- 0.0107 / 1000; v_br_e <- 0.00243 / 1000; v_br_is <- 0.0873 / 1000
    q_br    <- 11.8 / 1000;   sv_br  <- 0.99
    l_br    <- 0.002 * q_br;  cl_uptake_br <- clup_pv * v_br_e

    # Kidney
    v_ki_vp <- 0.0289 / 1000; v_ki_e <- 0.00263 / 1000; v_ki_is <- 0.0788 / 1000
    q_ki    <- 68.5 / 1000;   sv_ki  <- 0.90
    l_ki    <- 0.002 * q_ki;  cl_uptake_ki <- clup_pv * v_ki_e

    # Liver (hepatic-artery supply plus portal return from spleen, pancreas,
    # small intestine and large intestine)
    v_li_vp <- 0.164 / 1000;  v_li_e <- 0.00963 / 1000; v_li_is <- 0.385 / 1000
    q_li    <- 10.3 / 1000;   sv_li  <- 0.85
    cl_uptake_li  <- clup_pv * v_li_e

    # Small intestine (drains to liver)
    v_si_vp <- 0.0116 / 1000; v_si_e <- 0.00364 / 1000; v_si_is <- 0.127 / 1000
    q_si    <- 58.1 / 1000;   sv_si  <- 0.90
    l_si    <- 0.002 * q_si;  cl_uptake_si <- clup_pv * v_si_e

    # Large intestine (drains to liver)
    v_lr_vp <- 0.0050 / 1000; v_lr_e <- 0.00157 / 1000; v_lr_is <- 0.0545 / 1000
    q_lr    <- 17.3 / 1000;   sv_lr  <- 0.95
    l_lr    <- 0.002 * q_lr;  cl_uptake_lr <- clup_pv * v_lr_e

    # Pancreas (drains to liver)
    v_pa_vp <- 0.00534 / 1000; v_pa_e <- 0.000485 / 1000; v_pa_is <- 0.0169 / 1000
    q_pa    <- 6.24 / 1000;    sv_pa  <- 0.90
    l_pa    <- 0.002 * q_pa;   cl_uptake_pa <- clup_pv * v_pa_e

    # Thymus
    v_th_vp <- 0.0005 / 1000; v_th_e <- 0.00005 / 1000; v_th_is <- 0.00153 / 1000
    q_th    <- 1.19 / 1000;   sv_th  <- 0.90
    l_th    <- 0.002 * q_th;  cl_uptake_th <- clup_pv * v_th_e

    # Spleen (drains to liver)
    v_sp_vp <- 0.0154 / 1000; v_sp_e <- 0.000635 / 1000; v_sp_is <- 0.0254 / 1000
    q_sp    <- 8.18 / 1000;   sv_sp  <- 0.85
    l_sp    <- 0.002 * q_sp;  cl_uptake_sp <- clup_pv * v_sp_e

    # Other (composite carcass)
    v_ot_vp <- 0.0195 / 1000; v_ot_e <- 0.00233 / 1000; v_ot_is <- 0.0797 / 1000
    q_ot    <- 10.9 / 1000;   sv_ot  <- 0.95
    l_ot    <- 0.002 * q_ot;  cl_uptake_ot <- clup_pv * v_ot_e

    # Liver lymph flow is 0.2% of its TOTAL (arterial + portal) plasma inflow, so
    # that the liver's vascular outflow QVOUT closes at 0.998 of that inflow like
    # every other organ (Supplementary Methods 2, "Lymph Flows").
    q_li_upstream <- (q_si - l_si) + (q_pa - l_pa) + (q_lr - l_lr) + (q_sp - l_sp)
    l_li          <- 0.002 * (q_li + q_li_upstream)

    # Derived lung plasma flow and lymph flow (arterial mass-balance closure).
    sum_q_X <- q_ht + q_mu + q_sk + q_ad + q_bo + q_br + q_ki + q_li +
               q_si + q_lr + q_pa + q_th + q_sp + q_ot
    q_lu    <- sum_q_X
    l_lu    <- 0.002 * q_lu
    cl_uptake_lu  <- clup_pv * v_lu_e

    # Lymph-node-to-plasma flow (Supplementary Methods 2: L_LYMPH = PLQ_LUNG * C_LNLF)
    l_lnode <- c_lnlf * q_lu

    # === Concentration aliases =================================================
    cv_p  <- plasma / v_plasma
    cv_ln <- lnode  / v_lnode

    cv_ht <- vp_heart / v_ht_vp; c_ht_endosome_unbound <- heart_endosome_unbound / v_ht_e
    c_ht_endosome_bound <- heart_endosome_bound / v_ht_e; c_ht_fcrn_unbound <- heart_fcrn_unbound / v_ht_e; cis_ht <- is_heart / v_ht_is

    cv_lu <- vp_lung / v_lu_vp; c_lu_endosome_unbound <- lung_endosome_unbound / v_lu_e
    c_lu_endosome_bound <- lung_endosome_bound / v_lu_e; c_lu_fcrn_unbound <- lung_fcrn_unbound / v_lu_e; cis_lu <- is_lung / v_lu_is

    cv_mu <- vp_muscle / v_mu_vp; c_mu_endosome_unbound <- muscle_endosome_unbound / v_mu_e
    c_mu_endosome_bound <- muscle_endosome_bound / v_mu_e; c_mu_fcrn_unbound <- muscle_fcrn_unbound / v_mu_e; cis_mu <- is_muscle / v_mu_is

    cv_sk <- vp_skin / v_sk_vp; c_sk_endosome_unbound <- skin_endosome_unbound / v_sk_e
    c_sk_endosome_bound <- skin_endosome_bound / v_sk_e; c_sk_fcrn_unbound <- skin_fcrn_unbound / v_sk_e; cis_sk <- is_skin / v_sk_is

    cv_ad <- vp_adipose / v_ad_vp; c_ad_endosome_unbound <- adipose_endosome_unbound / v_ad_e
    c_ad_endosome_bound <- adipose_endosome_bound / v_ad_e; c_ad_fcrn_unbound <- adipose_fcrn_unbound / v_ad_e; cis_ad <- is_adipose / v_ad_is

    cv_bo <- vp_bone / v_bo_vp; c_bo_endosome_unbound <- bone_endosome_unbound / v_bo_e
    c_bo_endosome_bound <- bone_endosome_bound / v_bo_e; c_bo_fcrn_unbound <- bone_fcrn_unbound / v_bo_e; cis_bo <- is_bone / v_bo_is

    cv_br <- vp_brain / v_br_vp; c_br_endosome_unbound <- brain_endosome_unbound / v_br_e
    c_br_endosome_bound <- brain_endosome_bound / v_br_e; c_br_fcrn_unbound <- brain_fcrn_unbound / v_br_e; cis_br <- is_brain / v_br_is

    cv_ki <- vp_kidney / v_ki_vp; c_ki_endosome_unbound <- kidney_endosome_unbound / v_ki_e
    c_ki_endosome_bound <- kidney_endosome_bound / v_ki_e; c_ki_fcrn_unbound <- kidney_fcrn_unbound / v_ki_e; cis_ki <- is_kidney / v_ki_is

    cv_li <- vp_liver / v_li_vp; c_li_endosome_unbound <- liver_endosome_unbound / v_li_e
    c_li_endosome_bound <- liver_endosome_bound / v_li_e; c_li_fcrn_unbound <- liver_fcrn_unbound / v_li_e; cis_li <- is_liver / v_li_is

    cv_si <- vp_small_intestine / v_si_vp; c_si_endosome_unbound <- small_intestine_endosome_unbound / v_si_e
    c_si_endosome_bound <- small_intestine_endosome_bound / v_si_e; c_si_fcrn_unbound <- small_intestine_fcrn_unbound / v_si_e
    cis_si <- is_small_intestine / v_si_is

    cv_lr <- vp_large_intestine / v_lr_vp; c_lr_endosome_unbound <- large_intestine_endosome_unbound / v_lr_e
    c_lr_endosome_bound <- large_intestine_endosome_bound / v_lr_e; c_lr_fcrn_unbound <- large_intestine_fcrn_unbound / v_lr_e
    cis_lr <- is_large_intestine / v_lr_is

    cv_pa <- vp_pancreas / v_pa_vp; c_pa_endosome_unbound <- pancreas_endosome_unbound / v_pa_e
    c_pa_endosome_bound <- pancreas_endosome_bound / v_pa_e; c_pa_fcrn_unbound <- pancreas_fcrn_unbound / v_pa_e; cis_pa <- is_pancreas / v_pa_is

    cv_th <- vp_thymus / v_th_vp; c_th_endosome_unbound <- thymus_endosome_unbound / v_th_e
    c_th_endosome_bound <- thymus_endosome_bound / v_th_e; c_th_fcrn_unbound <- thymus_fcrn_unbound / v_th_e; cis_th <- is_thymus / v_th_is

    cv_sp <- vp_spleen / v_sp_vp; c_sp_endosome_unbound <- spleen_endosome_unbound / v_sp_e
    c_sp_endosome_bound <- spleen_endosome_bound / v_sp_e; c_sp_fcrn_unbound <- spleen_fcrn_unbound / v_sp_e; cis_sp <- is_spleen / v_sp_is

    cv_ot <- vp_other / v_ot_vp; c_ot_endosome_unbound <- other_endosome_unbound / v_ot_e
    c_ot_endosome_bound <- other_endosome_bound / v_ot_e; c_ot_fcrn_unbound <- other_fcrn_unbound / v_ot_e; cis_ot <- is_other / v_ot_is

    # === Organ vascular spaces ================================================
    # dA_V/dt = M_VI - QVOUT * C_V - (1 - sigV) * F2 * L * C_V
    #           - F1 * CLup_ORG * C_V + FR * CLup_ORG * C_E,B
    # (Liu 2023 Supplementary Methods 2, "Organ Vascular space"). The arterial
    # supply of every organ except the lung and the liver is the lung vascular
    # concentration; the lung is supplied from central plasma.

    d/dt(vp_heart) <- q_ht * cv_lu - (q_ht - l_ht) * cv_ht - (1 - sv_ht) * lymph_scale * l_ht * cv_ht -
      clup_scale * cl_uptake_ht * cv_ht + fr * cl_uptake_ht * c_ht_endosome_bound
    d/dt(vp_lung) <- (q_lu + l_lu) * cv_p - q_lu * cv_lu - (1 - sv_lu) * lymph_scale * l_lu * cv_lu -
      clup_scale * cl_uptake_lu * cv_lu + fr * cl_uptake_lu * c_lu_endosome_bound
    d/dt(vp_muscle) <- q_mu * cv_lu - (q_mu - l_mu) * cv_mu - (1 - sv_mu) * lymph_scale * l_mu * cv_mu -
      clup_scale * cl_uptake_mu * cv_mu + fr * cl_uptake_mu * c_mu_endosome_bound
    d/dt(vp_skin) <- q_sk * cv_lu - (q_sk - l_sk) * cv_sk - (1 - sv_sk) * lymph_scale * l_sk * cv_sk -
      clup_scale * cl_uptake_sk * cv_sk + fr * cl_uptake_sk * c_sk_endosome_bound
    d/dt(vp_adipose) <- q_ad * cv_lu - (q_ad - l_ad) * cv_ad - (1 - sv_ad) * lymph_scale * l_ad * cv_ad -
      clup_scale * cl_uptake_ad * cv_ad + fr * cl_uptake_ad * c_ad_endosome_bound
    d/dt(vp_bone) <- q_bo * cv_lu - (q_bo - l_bo) * cv_bo - (1 - sv_bo) * lymph_scale * l_bo * cv_bo -
      clup_scale * cl_uptake_bo * cv_bo + fr * cl_uptake_bo * c_bo_endosome_bound
    d/dt(vp_brain) <- q_br * cv_lu - (q_br - l_br) * cv_br - (1 - sv_br) * lymph_scale * l_br * cv_br -
      clup_scale * cl_uptake_br * cv_br + fr * cl_uptake_br * c_br_endosome_bound
    d/dt(vp_kidney) <- q_ki * cv_lu - (q_ki - l_ki) * cv_ki - (1 - sv_ki) * lymph_scale * l_ki * cv_ki -
      clup_scale * cl_uptake_ki * cv_ki + fr * cl_uptake_ki * c_ki_endosome_bound
    d/dt(vp_small_intestine) <- q_si * cv_lu - (q_si - l_si) * cv_si -
      (1 - sv_si) * lymph_scale * l_si * cv_si - clup_scale * cl_uptake_si * cv_si + fr * cl_uptake_si * c_si_endosome_bound
    d/dt(vp_large_intestine) <- q_lr * cv_lu - (q_lr - l_lr) * cv_lr -
      (1 - sv_lr) * lymph_scale * l_lr * cv_lr - clup_scale * cl_uptake_lr * cv_lr + fr * cl_uptake_lr * c_lr_endosome_bound
    d/dt(vp_pancreas) <- q_pa * cv_lu - (q_pa - l_pa) * cv_pa - (1 - sv_pa) * lymph_scale * l_pa * cv_pa -
      clup_scale * cl_uptake_pa * cv_pa + fr * cl_uptake_pa * c_pa_endosome_bound
    d/dt(vp_thymus) <- q_th * cv_lu - (q_th - l_th) * cv_th - (1 - sv_th) * lymph_scale * l_th * cv_th -
      clup_scale * cl_uptake_th * cv_th + fr * cl_uptake_th * c_th_endosome_bound
    d/dt(vp_spleen) <- q_sp * cv_lu - (q_sp - l_sp) * cv_sp - (1 - sv_sp) * lymph_scale * l_sp * cv_sp -
      clup_scale * cl_uptake_sp * cv_sp + fr * cl_uptake_sp * c_sp_endosome_bound
    d/dt(vp_other) <- q_ot * cv_lu - (q_ot - l_ot) * cv_ot - (1 - sv_ot) * lymph_scale * l_ot * cv_ot -
      clup_scale * cl_uptake_ot * cv_ot + fr * cl_uptake_ot * c_ot_endosome_bound

    # Liver: hepatic-artery inflow plus the four portal tributaries; the total
    # outflow QVOUT_LIVER = q_li - l_li + q_li_upstream returns to central plasma.
    qvout_li <- q_li - l_li + q_li_upstream
    d/dt(vp_liver) <- q_li * cv_lu +
      (q_si - l_si) * cv_si + (q_pa - l_pa) * cv_pa +
      (q_lr - l_lr) * cv_lr + (q_sp - l_sp) * cv_sp -
      qvout_li * cv_li - (1 - sv_li) * lymph_scale * l_li * cv_li -
      clup_scale * cl_uptake_li * cv_li + fr * cl_uptake_li * c_li_endosome_bound

    # === Endosomal spaces ======================================================
    # Uptake into the endosome is scaled by F1; FcRn-complex efflux (recycling to
    # vascular and interstitial space) is not (Liu 2023 Supplementary Methods 2,
    # "Endosomal Space"). Free-plus-bound FcRn is conserved within each organ.

    bind_ht <- kon * c_ht_endosome_unbound * c_ht_fcrn_unbound * v_ht_e; unbinding_ht <- koff * heart_endosome_bound
    d/dt(heart_endosome_unbound) <- clup_scale * cl_uptake_ht * (cv_ht + cis_ht) - bind_ht + unbinding_ht - kdeg * heart_endosome_unbound
    d/dt(heart_endosome_bound) <- bind_ht - unbinding_ht - clup_pv * heart_endosome_bound
    d/dt(heart_fcrn_unbound) <- unbinding_ht - bind_ht + clup_pv * heart_endosome_bound

    bind_lu <- kon * c_lu_endosome_unbound * c_lu_fcrn_unbound * v_lu_e; unbinding_lu <- koff * lung_endosome_bound
    d/dt(lung_endosome_unbound) <- clup_scale * cl_uptake_lu * (cv_lu + cis_lu) - bind_lu + unbinding_lu - kdeg * lung_endosome_unbound
    d/dt(lung_endosome_bound) <- bind_lu - unbinding_lu - clup_pv * lung_endosome_bound
    d/dt(lung_fcrn_unbound) <- unbinding_lu - bind_lu + clup_pv * lung_endosome_bound

    bind_mu <- kon * c_mu_endosome_unbound * c_mu_fcrn_unbound * v_mu_e; unbinding_mu <- koff * muscle_endosome_bound
    d/dt(muscle_endosome_unbound) <- clup_scale * cl_uptake_mu * (cv_mu + cis_mu) - bind_mu + unbinding_mu - kdeg * muscle_endosome_unbound
    d/dt(muscle_endosome_bound) <- bind_mu - unbinding_mu - clup_pv * muscle_endosome_bound
    d/dt(muscle_fcrn_unbound) <- unbinding_mu - bind_mu + clup_pv * muscle_endosome_bound

    bind_sk <- kon * c_sk_endosome_unbound * c_sk_fcrn_unbound * v_sk_e; unbinding_sk <- koff * skin_endosome_bound
    d/dt(skin_endosome_unbound) <- clup_scale * cl_uptake_sk * (cv_sk + cis_sk) - bind_sk + unbinding_sk - kdeg * skin_endosome_unbound
    d/dt(skin_endosome_bound) <- bind_sk - unbinding_sk - clup_pv * skin_endosome_bound
    d/dt(skin_fcrn_unbound) <- unbinding_sk - bind_sk + clup_pv * skin_endosome_bound

    bind_ad <- kon * c_ad_endosome_unbound * c_ad_fcrn_unbound * v_ad_e; unbinding_ad <- koff * adipose_endosome_bound
    d/dt(adipose_endosome_unbound) <- clup_scale * cl_uptake_ad * (cv_ad + cis_ad) - bind_ad + unbinding_ad - kdeg * adipose_endosome_unbound
    d/dt(adipose_endosome_bound) <- bind_ad - unbinding_ad - clup_pv * adipose_endosome_bound
    d/dt(adipose_fcrn_unbound) <- unbinding_ad - bind_ad + clup_pv * adipose_endosome_bound

    bind_bo <- kon * c_bo_endosome_unbound * c_bo_fcrn_unbound * v_bo_e; unbinding_bo <- koff * bone_endosome_bound
    d/dt(bone_endosome_unbound) <- clup_scale * cl_uptake_bo * (cv_bo + cis_bo) - bind_bo + unbinding_bo - kdeg * bone_endosome_unbound
    d/dt(bone_endosome_bound) <- bind_bo - unbinding_bo - clup_pv * bone_endosome_bound
    d/dt(bone_fcrn_unbound) <- unbinding_bo - bind_bo + clup_pv * bone_endosome_bound

    bind_br <- kon * c_br_endosome_unbound * c_br_fcrn_unbound * v_br_e; unbinding_br <- koff * brain_endosome_bound
    d/dt(brain_endosome_unbound) <- clup_scale * cl_uptake_br * (cv_br + cis_br) - bind_br + unbinding_br - kdeg * brain_endosome_unbound
    d/dt(brain_endosome_bound) <- bind_br - unbinding_br - clup_pv * brain_endosome_bound
    d/dt(brain_fcrn_unbound) <- unbinding_br - bind_br + clup_pv * brain_endosome_bound

    bind_ki <- kon * c_ki_endosome_unbound * c_ki_fcrn_unbound * v_ki_e; unbinding_ki <- koff * kidney_endosome_bound
    d/dt(kidney_endosome_unbound) <- clup_scale * cl_uptake_ki * (cv_ki + cis_ki) - bind_ki + unbinding_ki - kdeg * kidney_endosome_unbound
    d/dt(kidney_endosome_bound) <- bind_ki - unbinding_ki - clup_pv * kidney_endosome_bound
    d/dt(kidney_fcrn_unbound) <- unbinding_ki - bind_ki + clup_pv * kidney_endosome_bound

    bind_li <- kon * c_li_endosome_unbound * c_li_fcrn_unbound * v_li_e; unbinding_li <- koff * liver_endosome_bound
    d/dt(liver_endosome_unbound) <- clup_scale * cl_uptake_li * (cv_li + cis_li) - bind_li + unbinding_li - kdeg * liver_endosome_unbound
    d/dt(liver_endosome_bound) <- bind_li - unbinding_li - clup_pv * liver_endosome_bound
    d/dt(liver_fcrn_unbound) <- unbinding_li - bind_li + clup_pv * liver_endosome_bound

    bind_si <- kon * c_si_endosome_unbound * c_si_fcrn_unbound * v_si_e; unbinding_si <- koff * small_intestine_endosome_bound
    d/dt(small_intestine_endosome_unbound) <- clup_scale * cl_uptake_si * (cv_si + cis_si) - bind_si + unbinding_si -
      kdeg * small_intestine_endosome_unbound
    d/dt(small_intestine_endosome_bound) <- bind_si - unbinding_si - clup_pv * small_intestine_endosome_bound
    d/dt(small_intestine_fcrn_unbound) <- unbinding_si - bind_si + clup_pv * small_intestine_endosome_bound

    bind_lr <- kon * c_lr_endosome_unbound * c_lr_fcrn_unbound * v_lr_e; unbinding_lr <- koff * large_intestine_endosome_bound
    d/dt(large_intestine_endosome_unbound) <- clup_scale * cl_uptake_lr * (cv_lr + cis_lr) - bind_lr + unbinding_lr -
      kdeg * large_intestine_endosome_unbound
    d/dt(large_intestine_endosome_bound) <- bind_lr - unbinding_lr - clup_pv * large_intestine_endosome_bound
    d/dt(large_intestine_fcrn_unbound) <- unbinding_lr - bind_lr + clup_pv * large_intestine_endosome_bound

    bind_pa <- kon * c_pa_endosome_unbound * c_pa_fcrn_unbound * v_pa_e; unbinding_pa <- koff * pancreas_endosome_bound
    d/dt(pancreas_endosome_unbound) <- clup_scale * cl_uptake_pa * (cv_pa + cis_pa) - bind_pa + unbinding_pa - kdeg * pancreas_endosome_unbound
    d/dt(pancreas_endosome_bound) <- bind_pa - unbinding_pa - clup_pv * pancreas_endosome_bound
    d/dt(pancreas_fcrn_unbound) <- unbinding_pa - bind_pa + clup_pv * pancreas_endosome_bound

    bind_th <- kon * c_th_endosome_unbound * c_th_fcrn_unbound * v_th_e; unbinding_th <- koff * thymus_endosome_bound
    d/dt(thymus_endosome_unbound) <- clup_scale * cl_uptake_th * (cv_th + cis_th) - bind_th + unbinding_th - kdeg * thymus_endosome_unbound
    d/dt(thymus_endosome_bound) <- bind_th - unbinding_th - clup_pv * thymus_endosome_bound
    d/dt(thymus_fcrn_unbound) <- unbinding_th - bind_th + clup_pv * thymus_endosome_bound

    bind_sp <- kon * c_sp_endosome_unbound * c_sp_fcrn_unbound * v_sp_e; unbinding_sp <- koff * spleen_endosome_bound
    d/dt(spleen_endosome_unbound) <- clup_scale * cl_uptake_sp * (cv_sp + cis_sp) - bind_sp + unbinding_sp - kdeg * spleen_endosome_unbound
    d/dt(spleen_endosome_bound) <- bind_sp - unbinding_sp - clup_pv * spleen_endosome_bound
    d/dt(spleen_fcrn_unbound) <- unbinding_sp - bind_sp + clup_pv * spleen_endosome_bound

    bind_ot <- kon * c_ot_endosome_unbound * c_ot_fcrn_unbound * v_ot_e; unbinding_ot <- koff * other_endosome_bound
    d/dt(other_endosome_unbound) <- clup_scale * cl_uptake_ot * (cv_ot + cis_ot) - bind_ot + unbinding_ot - kdeg * other_endosome_unbound
    d/dt(other_endosome_bound) <- bind_ot - unbinding_ot - clup_pv * other_endosome_bound
    d/dt(other_fcrn_unbound) <- unbinding_ot - bind_ot + clup_pv * other_endosome_bound

    # === Interstitial spaces ===================================================
    # Convective entry and lymphatic exit both scale with F2; endosomal uptake
    # from the interstitium scales with F1, and the (1 - FR) fraction of recycled
    # FcRn-complex is delivered here (Supplementary Methods 2, "Interstitial Space").

    d/dt(is_heart) <- (1 - sv_ht) * lymph_scale * l_ht * cv_ht - (1 - sigis) * lymph_scale * l_ht * cis_ht -
      clup_scale * cl_uptake_ht * cis_ht + cl_uptake_ht * (1 - fr) * c_ht_endosome_bound
    d/dt(is_lung) <- (1 - sv_lu) * lymph_scale * l_lu * cv_lu - (1 - sigis) * lymph_scale * l_lu * cis_lu -
      clup_scale * cl_uptake_lu * cis_lu + cl_uptake_lu * (1 - fr) * c_lu_endosome_bound
    d/dt(is_muscle) <- (1 - sv_mu) * lymph_scale * l_mu * cv_mu - (1 - sigis) * lymph_scale * l_mu * cis_mu -
      clup_scale * cl_uptake_mu * cis_mu + cl_uptake_mu * (1 - fr) * c_mu_endosome_bound
    d/dt(is_skin) <- (1 - sv_sk) * lymph_scale * l_sk * cv_sk - (1 - sigis) * lymph_scale * l_sk * cis_sk -
      clup_scale * cl_uptake_sk * cis_sk + cl_uptake_sk * (1 - fr) * c_sk_endosome_bound
    d/dt(is_adipose) <- (1 - sv_ad) * lymph_scale * l_ad * cv_ad - (1 - sigis) * lymph_scale * l_ad * cis_ad -
      clup_scale * cl_uptake_ad * cis_ad + cl_uptake_ad * (1 - fr) * c_ad_endosome_bound
    d/dt(is_bone) <- (1 - sv_bo) * lymph_scale * l_bo * cv_bo - (1 - sigis) * lymph_scale * l_bo * cis_bo -
      clup_scale * cl_uptake_bo * cis_bo + cl_uptake_bo * (1 - fr) * c_bo_endosome_bound
    d/dt(is_brain) <- (1 - sv_br) * lymph_scale * l_br * cv_br - (1 - sigis) * lymph_scale * l_br * cis_br -
      clup_scale * cl_uptake_br * cis_br + cl_uptake_br * (1 - fr) * c_br_endosome_bound
    d/dt(is_kidney) <- (1 - sv_ki) * lymph_scale * l_ki * cv_ki - (1 - sigis) * lymph_scale * l_ki * cis_ki -
      clup_scale * cl_uptake_ki * cis_ki + cl_uptake_ki * (1 - fr) * c_ki_endosome_bound
    d/dt(is_liver) <- (1 - sv_li) * lymph_scale * l_li * cv_li - (1 - sigis) * lymph_scale * l_li * cis_li -
      clup_scale * cl_uptake_li * cis_li + cl_uptake_li * (1 - fr) * c_li_endosome_bound
    d/dt(is_small_intestine) <- (1 - sv_si) * lymph_scale * l_si * cv_si -
      (1 - sigis) * lymph_scale * l_si * cis_si - clup_scale * cl_uptake_si * cis_si + cl_uptake_si * (1 - fr) * c_si_endosome_bound
    d/dt(is_large_intestine) <- (1 - sv_lr) * lymph_scale * l_lr * cv_lr -
      (1 - sigis) * lymph_scale * l_lr * cis_lr - clup_scale * cl_uptake_lr * cis_lr + cl_uptake_lr * (1 - fr) * c_lr_endosome_bound
    d/dt(is_pancreas) <- (1 - sv_pa) * lymph_scale * l_pa * cv_pa - (1 - sigis) * lymph_scale * l_pa * cis_pa -
      clup_scale * cl_uptake_pa * cis_pa + cl_uptake_pa * (1 - fr) * c_pa_endosome_bound
    d/dt(is_thymus) <- (1 - sv_th) * lymph_scale * l_th * cv_th - (1 - sigis) * lymph_scale * l_th * cis_th -
      clup_scale * cl_uptake_th * cis_th + cl_uptake_th * (1 - fr) * c_th_endosome_bound
    d/dt(is_spleen) <- (1 - sv_sp) * lymph_scale * l_sp * cv_sp - (1 - sigis) * lymph_scale * l_sp * cis_sp -
      clup_scale * cl_uptake_sp * cis_sp + cl_uptake_sp * (1 - fr) * c_sp_endosome_bound
    d/dt(is_other) <- (1 - sv_ot) * lymph_scale * l_ot * cv_ot - (1 - sigis) * lymph_scale * l_ot * cis_ot -
      clup_scale * cl_uptake_ot * cis_ot + cl_uptake_ot * (1 - fr) * c_ot_endosome_bound

    # === Central plasma (Supplementary Methods 2, "Plasma") ====================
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

    # === Lymph node (Supplementary Methods 2, "Lymph Nodes") ==================
    d/dt(lnode) <- (1 - sigis) * lymph_scale * (
      l_ht * cis_ht + l_lu * cis_lu + l_mu * cis_mu + l_sk * cis_sk + l_ad * cis_ad +
      l_bo * cis_bo + l_br * cis_br + l_ki * cis_ki + l_li * cis_li + l_si * cis_si +
      l_lr * cis_lr + l_pa * cis_pa + l_th * cis_th + l_sp * cis_sp + l_ot * cis_ot
    ) - l_lnode * cv_ln

    # === Initial conditions ====================================================
    # All mAb states start empty (the IV bolus enters `plasma` from the event
    # table). Every organ endosome starts with its full FcRn complement free.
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

    # === Observation ===========================================================
    # Cc is the central plasma concentration in nM. Users dosing in mass units
    # convert with dose_nmol = dose_mg / MW * 1e9 (MW = antibody molar mass).
    Cc <- cv_p
    Cc ~ prop(propSd)
  })
}
