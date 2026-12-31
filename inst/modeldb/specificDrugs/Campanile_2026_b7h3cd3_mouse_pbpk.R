Campanile_2026_b7h3cd3_mouse_pbpk <- function() {
  description <- paste0(
    "PBPK (whole-body two-pore, 16 tissues including tumour and lymph node, 56 ODE states). ",
    "Preclinical (mouse, 28 g standard physiology). ",
    "Multiscale model for mRNA-LNP-encoded and recombinant B7H3 x CD3 bispecific T-cell engager (BiTE) ",
    "calibrated to Huang et al. (2023). ",
    "Couples the Sepp et al. (2019) two-pore antibody PBPK platform (without FcRn binding (FcRn-negative construct)) ",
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
    "(model PBPK_mRNA_Huang2023, variant mouse_Huang23_chain6)."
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
    "lnp_blood",
    "lnp_other2",
    "lnp_other3",
    "lnp_other4",
    "lnp_other5",
    "lnp_other6"
  )
  paper_specific_parameters <- c("sf_v_interstitial", "lkchain", "lktransfer", "lktranslate", "f_endosomal_escape")

  # All antibody and LNP/mRNA ODE states are amounts in ug; free endosomal
  # FcRn states (when present) are amounts in pmol.
  compartmentData <- list(
    plasma = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_heart = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_lung = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_muscle = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_skin = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_adipose = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_bone = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_brain = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_thymus = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_other = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_kidney = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_liver = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_gut = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_pancreas = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_spleen = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_lnode = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    vp_tumor = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "plasma", verified = TRUE),
    is_heart = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_lung = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_muscle = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_skin = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_adipose = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_bone = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_brain = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_thymus = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_other = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_kidney = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_liver = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_gut = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_pancreas = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_spleen = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tissue", verified = TRUE),
    is_lnode = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "lymph", verified = TRUE),
    is_tumor = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "tumor", verified = TRUE),
    heart_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    lung_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    muscle_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    skin_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    adipose_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    bone_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    brain_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    thymus_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    other_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    kidney_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    liver_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    gut_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    pancreas_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    spleen_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    lnode_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
    tumor_endosome_unbound = list(analyte = "B7H3 x CD3 BiTE", units = "ug", specimen = "endosome", verified = TRUE),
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
    disease_state = "Oncology preclinical mouse model (B7H3 x CD3 BiTE from Huang et al. 2023; 0.225 mL tumour compartment carried in the Sepp 2019 physiology).",
    dose_range = "Single IV bolus (28 g mouse): recombinant BiTE 6 mg/kg (168 ug); mRNA-LNP training 1.5 mg/kg (42 ug); validation 0.5, 1, and 2 mg/kg (14, 28, and 56 ug).",
    notes = paste0(
      "Calibrated in two sequential steps to published mouse PK profiles from Huang et al. (2023) ",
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
    lkup <- log(11.879440720947338); label("Non-specific endosomal pinocytotic uptake rate constant (1/h)")  # Table 3 kup = 11.88 1/h; deposit mouse_Huang23_chain6 Kup = 11.879440720947338
    sf_v_interstitial <- fixed(1.0); label("Interstitial volume scaling factor (unitless)")  # Table 3 Iadj = '-' (not fitted; footnote sets Iadj = 1); deposit I_adjust = 1

    # --- LNP-mRNA layer fitted parameters (Step 2 calibration, Table 3 & Table S1) ---
    lkchain <- log(0.23047); label("LNP circulation transit-chain rate constant (1/h)")  # Table 3 kchain = 0.2305 1/h (95% CI [0.10636, 0.38537]); deposit kchain_LNP = 0.23047
    lktransfer <- log(0.12569); label("LNP transfer rate from blood to liver hepatocytes (1/h)")  # Table 3 ktransfer = 0.1257 1/h (95% CI [0.04589, 0.22528]); deposit ktransfer_LNP = 0.12569
    lktranslate <- log(106.22); label("Hepatic mRNA translation and secretion efficacy rate (1/h)")  # Table 3 ktranslate = 106.22 1/h (95% CI [59.569, 152.87]); deposit keff_mRna = 106.22

    # --- Literature-fixed LNP-mRNA parameters (Table 1) ---
    f_endosomal_escape <- fixed(0.02); label("Endosomal escape fraction of LNP-delivered mRNA in hepatocytes (fraction)")  # Table 1 FRescape = 0.02 (Liu et al.); deposit k_escape_LNP = 0.02
    lkdeg_mrna <- fixed(log(0.0693)); label("Hepatic mRNA degradation rate constant (1/h)")  # Table 1 kdegmRNA = 0.0693 1/h (Yang et al.); deposit kdeg_mRna = 0.0693

    # --- Upstream Sepp et al. (2019) system constants (from authors deposit) ---
    lkdeg <- fixed(log(152.8)); label("Endosomal antibody lysosomal degradation rate constant (1/h)")  # Deposit kdeg = 152.8 1/h (Sepp et al. 2019)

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

    # === 2. Mouse (28 g) physiology & pre-evaluated two-pore constants ========
    # Exact double-precision two-pore transport coefficients for MW = 55.0 kDa
    # (Stokes radius ae_Drug = 3.524963 nm) evaluated from the Sepp (2019) /
    # Campanile (2026) SimBiology rules: v2Pi_org = conv_org * c_va + diff_org * (c_va - c_in),
    # where conv_org = (1 - sL)*JL + (1 - sS)*JS and diff_org = PSL*PeL/(exp(PeL)-1) + PSS*PeS/(exp(PeS)-1).
    # Volumes in mL, flows and clearances in mL/h.
    v_bl <- 0.379493538182      # Table 1 Vbl = 0.379 mL; deposit bl
    v_bl_va <- 0.208721446  # Deposit bl_va = 0.55 * bl
    s_i <- 0.0882556321856              # Interstitial reflection coefficient (rI = 25 nm)
    cl_gfr <- 0.0456264265438        # Renal glomerular clearance Qgfr * Tgfr (Qgfr = 14.4 mL/h, Tgfr = 0.0031685)
    c_bl_va <- plasma / v_bl_va

    # heart (deposit 'he')
    v_va_he <- 0.005698; v_in_he <- sf_v_interstitial * 0.0217; v_en_he <- 0.0007602
    q_he <- 36.498; l_he <- 0.0047321030058
    c_va_he <- vp_heart / v_va_he; c_in_he <- is_heart / v_in_he
    v2pi_he <- 0.00206531632625 * c_va_he + 0.000896285707761 * (c_va_he - c_in_he)
    v2e_he <- fr * kup * v_en_he; i2e_he <- (1 - fr) * kup * v_en_he
    # lung (deposit 'lu')
    v_va_lu <- 0.0295; v_in_lu <- sf_v_interstitial * 0.0384; v_en_lu <- 0.00102
    q_lu <- 372.999; l_lu <- 0.00240284876821
    c_va_lu <- vp_lung / v_va_lu; c_in_lu <- is_lung / v_in_lu
    v2pi_lu <- 0.00146692464343 * c_va_lu + 0.00126819065396 * (c_va_lu - c_in_lu)
    v2e_lu <- fr * kup * v_en_lu; i2e_lu <- (1 - fr) * kup * v_en_lu
    # muscle (deposit 'mu')
    v_va_mu <- 0.243936; v_in_mu <- sf_v_interstitial * 1.47; v_en_mu <- 0.0565936
    q_mu <- 86.13; l_mu <- 0.201777324667
    c_va_mu <- vp_muscle / v_va_mu; c_in_mu <- is_muscle / v_in_mu
    v2pi_mu <- 0.0650768617216 * c_va_mu + 0.0351246404243 * (c_va_mu - c_in_mu)
    v2e_mu <- fr * kup * v_en_mu; i2e_mu <- (1 - fr) * kup * v_en_mu
    # skin (deposit 'sk')
    v_va_sk <- 0.18557; v_in_sk <- sf_v_interstitial * 1.66; v_en_sk <- 0.0250936
    q_sk <- 27.819; l_sk <- 0.047734600725
    c_va_sk <- vp_skin / v_va_sk; c_in_sk <- is_skin / v_in_sk
    v2pi_sk <- 0.0153952780167 * c_va_sk + 0.00830946038672 * (c_va_sk - c_in_sk)
    v2e_sk <- fr * kup * v_en_sk; i2e_sk <- (1 - fr) * kup * v_en_sk
    # adipose (deposit 'ad')
    v_va_ad <- 0.024486; v_in_ad <- sf_v_interstitial * 0.337; v_en_ad <- 0.0099078
    q_ad <- 13.431; l_ad <- 0.0097960102677
    c_va_ad <- vp_adipose / v_va_ad; c_in_ad <- is_adipose / v_in_ad
    v2pi_ad <- 0.00427544791674 * c_va_ad + 0.00185541692251 * (c_va_ad - c_in_ad)
    v2e_ad <- fr * kup * v_en_ad; i2e_ad <- (1 - fr) * kup * v_en_ad
    # bone (deposit 'bo')
    v_va_bo <- 0.044506; v_in_bo <- sf_v_interstitial * 0.525; v_en_bo <- 0.0141204
    q_bo <- 15.18; l_bo <- 0.102579168935
    c_va_bo <- vp_bone / v_va_bo; c_in_bo <- is_bone / v_in_bo
    v2pi_bo <- 0.0734473118644 * c_va_bo + 0.0340261577393 * (c_va_bo - c_in_bo)
    v2e_bo <- fr * kup * v_en_bo; i2e_bo <- (1 - fr) * kup * v_en_bo
    # brain (deposit 'br')
    v_va_br <- 0.009702; v_in_br <- sf_v_interstitial * 0.0791784; v_en_br <- 0.0021994
    q_br <- 11.781; l_br <- 0.00066910288271
    c_va_br <- vp_brain / v_va_br; c_in_br <- is_brain / v_in_br
    v2pi_br <- 0.000292028534862 * c_va_br + 0.000126731677239 * (c_va_br - c_in_br)
    v2e_br <- fr * kup * v_en_br; i2e_br <- (1 - fr) * kup * v_en_br
    # thymus (deposit 'th')
    v_va_th <- 0.000616; v_in_th <- sf_v_interstitial * 0.00153; v_en_th <- 4.76e-05
    q_th <- 1.188; l_th <- 6.23206992111e-05
    c_va_th <- vp_thymus / v_va_th; c_in_th <- is_thymus / v_in_th
    v2pi_th <- 2.71997370696e-05 * c_va_th + 1.18038749224e-05 * (c_va_th - c_in_th)
    v2e_th <- fr * kup * v_en_th; i2e_th <- (1 - fr) * kup * v_en_th
    # other (deposit 'ot')
    v_va_ot <- 0.00759375; v_in_ot <- sf_v_interstitial * 0.0161165456322; v_en_ot <- 0.0004123959
    q_ot <- 1.0889999995; l_ot <- 0.000268925083927
    c_va_ot <- vp_other / v_va_ot; c_in_ot <- is_other / v_in_ot
    v2pi_ot <- 0.00011737178284 * c_va_ot + 5.09358542887e-05 * (c_va_ot - c_in_ot)
    v2e_ot <- fr * kup * v_en_ot; i2e_ot <- (1 - fr) * kup * v_en_ot
    # kidney (deposit 'ki')
    v_va_ki <- 0.028952; v_in_ki <- sf_v_interstitial * 0.0788; v_en_ki <- 0.0026278
    q_ki <- 68.508; l_ki <- 0.00114588706704
    c_va_ki <- vp_kidney / v_va_ki; c_in_ki <- is_kidney / v_in_ki
    v2pi_ki <- 0.000324898235511 * c_va_ki + 0.000176205194781 * (c_va_ki - c_in_ki)
    v2e_ki <- fr * kup * v_en_ki; i2e_ki <- (1 - fr) * kup * v_en_ki
    # liver (deposit 'li')
    v_va_li <- 0.109186; v_in_li <- sf_v_interstitial * 0.385; v_en_li <- 0.0096264
    q_li <- 10.263; l_li <- 0.107955121641
    c_va_li <- vp_liver / v_va_li; c_in_li <- is_liver / v_in_li
    v2pi_li <- 0.0772965268562 * c_va_li + 0.0358093951806 * (c_va_li - c_in_li)
    v2e_li <- fr * kup * v_en_li; i2e_li <- (1 - fr) * kup * v_en_li
    # gut (deposit 'gi')
    v_va_gi <- 0.018942; v_in_gi <- sf_v_interstitial * 0.457443101568; v_en_gi <- 0.0121254
    q_gi <- 83.952; l_gi <- 0.035112092629
    c_va_gi <- vp_gut / v_va_gi; c_in_gi <- is_gut / v_in_gi
    v2pi_gi <- 0.0176116698368 * c_va_gi + 0.0278303213069 * (c_va_gi - c_in_gi)
    v2e_gi <- fr * kup * v_en_gi; i2e_gi <- (1 - fr) * kup * v_en_gi
    # pancreas (deposit 'pa')
    v_va_pa <- 0.00385; v_in_pa <- sf_v_interstitial * 0.0169; v_en_pa <- 0.0004872
    q_pa <- 6.237; l_pa <- 0.00154020729956
    c_va_pa <- vp_pancreas / v_va_pa; c_in_pa <- is_pancreas / v_in_pa
    v2pi_pa <- 0.000707134510726 * c_va_pa + 0.000307121257365 * (c_va_pa - c_in_pa)
    v2e_pa <- fr * kup * v_en_pa; i2e_pa <- (1 - fr) * kup * v_en_pa
    # spleen (deposit 'sp')
    v_va_sp <- 0.015092; v_in_sp <- sf_v_interstitial * 0.0254; v_en_sp <- 0.0006328
    q_sp <- 8.184; l_sp <- 0.000699677624932
    c_va_sp <- vp_spleen / v_va_sp; c_in_sp <- is_spleen / v_in_sp
    v2pi_sp <- 0.000373101302634 * c_va_sp + 0.000192185065999 * (c_va_sp - c_in_sp)
    v2e_sp <- fr * kup * v_en_sp; i2e_sp <- (1 - fr) * kup * v_en_sp
    # lnode (deposit 'ln')
    v_va_ln <- 0.001055054; v_in_ln <- sf_v_interstitial * 0.0440076; v_en_ln <- 0.0005642
    q_ln <- 1.65; l_ln <- 0.000407462248562
    c_va_ln <- vp_lnode / v_va_ln; c_in_ln <- is_lnode / v_in_ln
    v2pi_ln <- 0.000177836034687 * c_va_ln + 7.71755368364e-05 * (c_va_ln - c_in_ln)
    v2e_ln <- fr * kup * v_en_ln; i2e_ln <- (1 - fr) * kup * v_en_ln
    # tumor (deposit 'ta')
    v_va_ta <- 0.00759375; v_in_ta <- sf_v_interstitial * 0.0161165456322; v_en_ta <- 0.0004123959
    q_ta <- 1.0889999995; l_ta <- 0.0114550450563
    c_va_ta <- vp_tumor / v_va_ta; c_in_ta <- is_tumor / v_in_ta
    v2pi_ta <- 0.00820188226714 * c_va_ta + 0.00379971074089 * (c_va_ta - c_in_ta)
    v2e_ta <- fr * kup * v_en_ta; i2e_ta <- (1 - fr) * kup * v_en_ta

    l_to <- l_he + l_lu + l_mu + l_sk + l_ad + l_bo + l_br + l_th + l_ot + l_ki + l_li + l_gi + l_pa + l_sp + l_ln + l_ta
    q_li_out <- q_li - l_li + q_sp - l_sp + q_pa - l_pa + q_gi - l_gi

    # === 3. Antibody PBPK ODEs (amounts in ug; fr_* in pmol) ==================
    d/dt(plasma) <- (q_he - l_he) * c_va_he + (q_mu - l_mu) * c_va_mu + (q_sk - l_sk) * c_va_sk + (q_ad - l_ad) * c_va_ad + (q_bo - l_bo) * c_va_bo +
      (q_br - l_br) * c_va_br + (q_th - l_th) * c_va_th + (q_ot - l_ot) * c_va_ot + (q_ki - l_ki) * c_va_ki + (q_ln - l_ln) * c_va_ln + (q_ta - l_ta) * c_va_ta +
      q_li_out * c_va_li + l_to * c_in_ln - q_lu * c_bl_va

    d/dt(vp_heart) <- q_he * c_va_lu - (q_he - l_he) * c_va_he - v2pi_he - v2e_he * c_va_he
    d/dt(vp_lung) <- q_lu * c_bl_va - (q_he + q_mu + q_sk + q_ad + q_bo + q_br + q_th + q_ot + q_ki + q_li + q_gi + q_pa + q_sp + q_ln + q_ta) * c_va_lu - v2pi_lu - v2e_lu * c_va_lu
    d/dt(vp_muscle) <- q_mu * c_va_lu - (q_mu - l_mu) * c_va_mu - v2pi_mu - v2e_mu * c_va_mu
    d/dt(vp_skin) <- q_sk * c_va_lu - (q_sk - l_sk) * c_va_sk - v2pi_sk - v2e_sk * c_va_sk
    d/dt(vp_adipose) <- q_ad * c_va_lu - (q_ad - l_ad) * c_va_ad - v2pi_ad - v2e_ad * c_va_ad
    d/dt(vp_bone) <- q_bo * c_va_lu - (q_bo - l_bo) * c_va_bo - v2pi_bo - v2e_bo * c_va_bo
    d/dt(vp_brain) <- q_br * c_va_lu - (q_br - l_br) * c_va_br - v2pi_br - v2e_br * c_va_br
    d/dt(vp_thymus) <- q_th * c_va_lu - (q_th - l_th) * c_va_th - v2pi_th - v2e_th * c_va_th
    d/dt(vp_other) <- q_ot * c_va_lu - (q_ot - l_ot) * c_va_ot - v2pi_ot - v2e_ot * c_va_ot
    d/dt(vp_kidney) <- q_ki * c_va_lu - (q_ki - l_ki) * c_va_ki - v2pi_ki - v2e_ki * c_va_ki - cl_gfr * c_va_ki
    d/dt(vp_liver) <- q_li * c_va_lu + (q_gi - l_gi) * c_va_gi + (q_pa - l_pa) * c_va_pa + (q_sp - l_sp) * c_va_sp - q_li_out * c_va_li - v2pi_li - v2e_li * c_va_li
    d/dt(vp_gut) <- q_gi * c_va_lu - (q_gi - l_gi) * c_va_gi - v2pi_gi - v2e_gi * c_va_gi
    d/dt(vp_pancreas) <- q_pa * c_va_lu - (q_pa - l_pa) * c_va_pa - v2pi_pa - v2e_pa * c_va_pa
    d/dt(vp_spleen) <- q_sp * c_va_lu - (q_sp - l_sp) * c_va_sp - v2pi_sp - v2e_sp * c_va_sp
    d/dt(vp_lnode) <- q_ln * c_va_lu - (q_ln - l_ln) * c_va_ln - v2pi_ln - v2e_ln * c_va_ln
    d/dt(vp_tumor) <- q_ta * c_va_lu - (q_ta - l_ta) * c_va_ta - v2pi_ta - v2e_ta * c_va_ta

    d/dt(is_heart) <- v2pi_he - i2e_he * c_in_he - l_he * (1 - s_i) * c_in_he
    d/dt(is_lung) <- v2pi_lu - i2e_lu * c_in_lu - l_lu * (1 - s_i) * c_in_lu
    d/dt(is_muscle) <- v2pi_mu - i2e_mu * c_in_mu - l_mu * (1 - s_i) * c_in_mu
    d/dt(is_skin) <- v2pi_sk - i2e_sk * c_in_sk - l_sk * (1 - s_i) * c_in_sk
    d/dt(is_adipose) <- v2pi_ad - i2e_ad * c_in_ad - l_ad * (1 - s_i) * c_in_ad
    d/dt(is_bone) <- v2pi_bo - i2e_bo * c_in_bo - l_bo * (1 - s_i) * c_in_bo
    d/dt(is_brain) <- v2pi_br - i2e_br * c_in_br - l_br * (1 - s_i) * c_in_br
    d/dt(is_thymus) <- v2pi_th - i2e_th * c_in_th - l_th * (1 - s_i) * c_in_th
    d/dt(is_other) <- v2pi_ot - i2e_ot * c_in_ot - l_ot * (1 - s_i) * c_in_ot
    d/dt(is_kidney) <- v2pi_ki - i2e_ki * c_in_ki - l_ki * (1 - s_i) * c_in_ki
    d/dt(is_liver) <- v2pi_li - i2e_li * c_in_li - l_li * (1 - s_i) * c_in_li + ktranslate * mrna_liver
    d/dt(is_gut) <- v2pi_gi - i2e_gi * c_in_gi - l_gi * (1 - s_i) * c_in_gi
    d/dt(is_pancreas) <- v2pi_pa - i2e_pa * c_in_pa - l_pa * (1 - s_i) * c_in_pa
    d/dt(is_spleen) <- v2pi_sp - i2e_sp * c_in_sp - l_sp * (1 - s_i) * c_in_sp
    d/dt(is_lnode) <- v2pi_ln - i2e_ln * c_in_ln + l_he * (1 - s_i) * c_in_he + l_lu * (1 - s_i) * c_in_lu + l_mu * (1 - s_i) * c_in_mu + l_sk * (1 - s_i) * c_in_sk + l_ad * (1 - s_i) * c_in_ad + l_bo * (1 - s_i) * c_in_bo + l_br * (1 - s_i) * c_in_br +
      l_th * (1 - s_i) * c_in_th + l_ot * (1 - s_i) * c_in_ot + l_ki * (1 - s_i) * c_in_ki + l_li * (1 - s_i) * c_in_li + l_gi * (1 - s_i) * c_in_gi + l_pa * (1 - s_i) * c_in_pa + l_sp * (1 - s_i) * c_in_sp - l_to * c_in_ln
    d/dt(is_tumor) <- v2pi_ta - i2e_ta * c_in_ta

    d/dt(heart_endosome_unbound) <- v2e_he * c_va_he + i2e_he * c_in_he - kdeg * heart_endosome_unbound
    d/dt(lung_endosome_unbound) <- v2e_lu * c_va_lu + i2e_lu * c_in_lu - kdeg * lung_endosome_unbound
    d/dt(muscle_endosome_unbound) <- v2e_mu * c_va_mu + i2e_mu * c_in_mu - kdeg * muscle_endosome_unbound
    d/dt(skin_endosome_unbound) <- v2e_sk * c_va_sk + i2e_sk * c_in_sk - kdeg * skin_endosome_unbound
    d/dt(adipose_endosome_unbound) <- v2e_ad * c_va_ad + i2e_ad * c_in_ad - kdeg * adipose_endosome_unbound
    d/dt(bone_endosome_unbound) <- v2e_bo * c_va_bo + i2e_bo * c_in_bo - kdeg * bone_endosome_unbound
    d/dt(brain_endosome_unbound) <- v2e_br * c_va_br + i2e_br * c_in_br - kdeg * brain_endosome_unbound
    d/dt(thymus_endosome_unbound) <- v2e_th * c_va_th + i2e_th * c_in_th - kdeg * thymus_endosome_unbound
    d/dt(other_endosome_unbound) <- v2e_ot * c_va_ot + i2e_ot * c_in_ot - kdeg * other_endosome_unbound
    d/dt(kidney_endosome_unbound) <- v2e_ki * c_va_ki + i2e_ki * c_in_ki - kdeg * kidney_endosome_unbound
    d/dt(liver_endosome_unbound) <- v2e_li * c_va_li + i2e_li * c_in_li - kdeg * liver_endosome_unbound
    d/dt(gut_endosome_unbound) <- v2e_gi * c_va_gi + i2e_gi * c_in_gi - kdeg * gut_endosome_unbound
    d/dt(pancreas_endosome_unbound) <- v2e_pa * c_va_pa + i2e_pa * c_in_pa - kdeg * pancreas_endosome_unbound
    d/dt(spleen_endosome_unbound) <- v2e_sp * c_va_sp + i2e_sp * c_in_sp - kdeg * spleen_endosome_unbound
    d/dt(lnode_endosome_unbound) <- v2e_ln * c_va_ln + i2e_ln * c_in_ln - kdeg * lnode_endosome_unbound
    d/dt(tumor_endosome_unbound) <- v2e_ta * c_va_ta + i2e_ta * c_in_ta - kdeg * tumor_endosome_unbound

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
