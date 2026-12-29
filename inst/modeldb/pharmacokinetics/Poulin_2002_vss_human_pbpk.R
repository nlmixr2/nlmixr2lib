Poulin_2002_vss_human_pbpk <- function() {
  description <- paste(
    "Mechanism-based prediction of the steady-state volume of",
    "distribution (Vss, L/kg) of a small molecule in the adult human",
    "(70 kg) from tissue composition (Poulin and Theil 2002, J Pharm Sci",
    "part 1). This is a STATIC tissue-composition calculator, not a",
    "dynamic PK model: it has no dosing, no compartments and no ODEs.",
    "Vss is the conventional sum over tissues of tissue volume times the",
    "tissue:plasma partition coefficient (Pt:p) plus the erythrocyte and",
    "plasma terms (Eq. 1). Each nonadipose Pt:p is predicted from the",
    "n-octanol:buffer partition coefficient (Po:w) and the plasma and",
    "tissue unbound fractions (Eq. 2); the adipose Pt:p uses the",
    "olive-oil:buffer partition coefficient of the nonionized plus",
    "ionized species (Dvo:w*) instead (Eq. 3). The eleven nonadipose /",
    "adipose tissue volumes and their neutral-lipid, phospholipid and",
    "water fractions are the adult human column of Table 1. Following the",
    "Jones_2013_perfusionLimited_pbpk template convention, there is no",
    "drug: the four compound-specific inputs (log Po:w, log Dvo:w*,",
    "plasma unbound fraction fup and blood:plasma ratio) are neutral",
    "placeholders (Po:w = 1, Dvo:w* = 1, fup = 1, B:P = 1) that a user",
    "replaces with a compound's measured physicochemistry to obtain its",
    "predicted human Vss. Only the homogeneous-distribution equations",
    "(Eqs. 1-3) are implemented here, because the paper applies the",
    "extracellular-space equations (Eqs. 4-5) to the rat only (Table 4);",
    "see the sibling Poulin_2002_vss_rat_pbpk for the rat and the",
    "extracellular mode. Deterministic typical-value model: the source",
    "reports no between-subject variability and no residual-error model.",
    sep = " "
  )
  reference <- paste(
    "Poulin P, Theil FP. Prediction of pharmacokinetics prior to in vivo",
    "studies. 1. Mechanism-based prediction of volume of distribution.",
    "J Pharm Sci. 2002;91(1):129-156. doi:10.1002/jps.10005.",
    "PMID 11782904. Model equations: Eqs. 1-3 and Eq. 6; human tissue",
    "composition is the adult-human column of Table 1; the compound",
    "inputs correspond to the log Po:w, log Dvo:w*, fup and B:P columns",
    "of Tables 2-3.",
    sep = " "
  )
  vignette <- "Poulin_2002_vss_pbpk"
  units <- list(
    time = "n/a (static calculator; the rxode2 time variable is not used)",
    dosing = "n/a (no drug administered)",
    concentration = paste(
      "n/a (no drug concentration). Outputs carry their own units:",
      "Vss is the steady-state volume of distribution per body weight,",
      "L/kg; the tissue:plasma partition coefficients ptp_* and the",
      "erythrocyte:plasma ratio ep are unitless; fut is the unbound",
      "fraction in tissue interstitial fluid, a fraction."
    )
  )

  # No covariates: the compound-specific inputs are carried as fixed()
  # parameters the user overrides (the Jones_2013_perfusionLimited_pbpk
  # convention for methodology templates with no real drug), not as
  # per-subject covariate columns.
  covariateData <- list()

  paper_specific_parameters <- c(
    "log_dvow_star",
    "log_pow",
    "vnl_adipose",
    "vnl_bone",
    "vnl_brain",
    "vnl_gut",
    "vnl_heart",
    "vnl_kidney",
    "vnl_liver",
    "vnl_lung",
    "vnl_muscle",
    "vnl_plasma",
    "vnl_skin",
    "vnl_spleen",
    "vph_adipose",
    "vph_bone",
    "vph_brain",
    "vph_gut",
    "vph_heart",
    "vph_kidney",
    "vph_liver",
    "vph_lung",
    "vph_muscle",
    "vph_plasma",
    "vph_skin",
    "vph_spleen",
    "vt_erythrocyte",
    "vw_adipose",
    "vw_bone",
    "vw_brain",
    "vw_gut",
    "vw_heart",
    "vw_kidney",
    "vw_liver",
    "vw_lung",
    "vw_muscle",
    "vw_plasma",
    "vw_skin",
    "vw_spleen"
  )

  population <- list(
    species = "human",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = paste(
      "N/A (deterministic forward calculation of a system property, not a",
      "fit of any subject). The physiology is a single standard adult male",
      "human of 70 kg (Table 1 and Appendix)."
    ),
    dose_range = "n/a (no drug administered)",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ (not specificDrugs/)",
      "because there is no drug, following the Jones_2013_perfusionLimited_pbpk",
      "and Beal_2001_iv1cmt_bql precedent for methodology papers whose",
      "pharmacokinetic content is a calculator carrying a user-supplied",
      "compound. The file stem uses a structural descriptor (vss_human_pbpk)",
      "in the slot where a drug name would sit. The paper validated the",
      "method against 123 structurally unrelated drugs; those per-drug",
      "predictions are reproduced in the shared vignette, which substitutes",
      "each compound's measured inputs into this calculator."
    ),
    notes = paste(
      "The method predicts rat and human Vss prior to in vivo studies.",
      "Overall the predicted-to-experimental ratio over 147 rat and human",
      "predictions was 1.06 (SD 0.82, r 0.78); 80% were within a factor of",
      "two. The human-only homogeneous predictions of Table 2 (n = 68)",
      "had a ratio of 1.03 (SD 0.42, r 0.89; Figure 4B). A change of the",
      "blood:plasma ratio from 0.5 to 2.0 changes Vss by at most about 15%."
    )
  )

  ini({
    # ================ Compound-specific inputs ================
    # Neutral placeholders (Po:w = 1, Dvo:w* = 1, fup = 1, B:P = 1): the
    # four values a user replaces with a compound's measured
    # physicochemistry. Supplied on the log10 scale as the paper reports
    # them (Tables 2-3, columns log Po:w and log Dvo:w*). fixed() because
    # they are inputs, not estimates.
    log_pow <- fixed(0)
    label("log10 n-octanol:buffer partition coefficient of the nonionized species at pH 7.4 (log10 unitless)") # Tables 2-3 'Log Po:w'; Eq. 2
    log_dvow_star <- fixed(0)
    label("log10 olive-oil:buffer partition coefficient of nonionized + ionized species at pH 7.4 (log10 unitless)") # Tables 2-3 'Log Dvo:w*'; Eq. 3
    fu <- fixed(1)
    label("Fraction unbound in plasma (fraction)") # Tables 2-3 'fup'; Eqs. 2-3
    bpr <- fixed(1)
    label("Blood:plasma concentration ratio (unitless)") # Tables 2-3 'B:P'; Eq. 6

    # ================ Physiological constants (human) ================
    hct <- fixed(0.45)
    label("Haematocrit; fraction of blood volume that is erythrocytes (fraction)") # Methods, 'assumed to be 45%'; Eq. 6

    # ---- Tissue volumes (fraction of body weight, L/kg) ----
    # Table 1, adult-human column 'Tissue Volume (Fraction of Body Weight; L/kg)'.
    fvol_adipose <- fixed(0.11957); label("Tissue volume, adipose; fraction of body weight (L/kg)") # Table 1 human
    fvol_bone <- fixed(0.085629);   label("Tissue volume, bone; fraction of body weight (L/kg)")    # Table 1 human
    fvol_brain <- fixed(0.02);      label("Tissue volume, brain; fraction of body weight (L/kg)")   # Table 1 human
    fvol_gut <- fixed(0.0171);      label("Tissue volume, gut; fraction of body weight (L/kg)")     # Table 1 human
    fvol_heart <- fixed(0.0047);    label("Tissue volume, heart; fraction of body weight (L/kg)")   # Table 1 human
    fvol_kidney <- fixed(0.0044);   label("Tissue volume, kidney; fraction of body weight (L/kg)")  # Table 1 human
    fvol_liver <- fixed(0.026);     label("Tissue volume, liver; fraction of body weight (L/kg)")   # Table 1 human
    fvol_lung <- fixed(0.0076);     label("Tissue volume, lung; fraction of body weight (L/kg)")    # Table 1 human
    fvol_muscle <- fixed(0.40);     label("Tissue volume, skeletal muscle; fraction of body weight (L/kg)") # Table 1 human
    fvol_skin <- fixed(0.0371);     label("Tissue volume, skin; fraction of body weight (L/kg)")    # Table 1 human
    fvol_spleen <- fixed(0.0026);   label("Tissue volume, spleen; fraction of body weight (L/kg)")  # Table 1 human
    fvol_plasma <- fixed(0.0424);   label("Plasma volume; fraction of body weight (L/kg)")          # Table 1 human
    vt_erythrocyte <- fixed(0.0347); label("Erythrocyte volume; fraction of body weight (L/kg)")  # Table 1 human

    # ---- Fractional water content (v/v of wet tissue) ----
    # Table 1, adult-human 'Water (Vw)'.
    vw_adipose <- fixed(0.18);  label("Water content, adipose (fraction)")  # Table 1 human
    vw_bone <- fixed(0.439);    label("Water content, bone (fraction)")     # Table 1 human
    vw_brain <- fixed(0.77);    label("Water content, brain (fraction)")    # Table 1 human
    vw_gut <- fixed(0.718);     label("Water content, gut (fraction)")      # Table 1 human
    vw_heart <- fixed(0.758);   label("Water content, heart (fraction)")    # Table 1 human
    vw_kidney <- fixed(0.783);  label("Water content, kidney (fraction)")   # Table 1 human
    vw_liver <- fixed(0.751);   label("Water content, liver (fraction)")    # Table 1 human
    vw_lung <- fixed(0.811);    label("Water content, lung (fraction)")     # Table 1 human
    vw_muscle <- fixed(0.76);   label("Water content, skeletal muscle (fraction)") # Table 1 human
    vw_skin <- fixed(0.718);    label("Water content, skin (fraction)")     # Table 1 human
    vw_spleen <- fixed(0.788);  label("Water content, spleen (fraction)")   # Table 1 human
    vw_plasma <- fixed(0.945);  label("Water content, plasma (fraction)")   # Table 1 human

    # ---- Fractional neutral-lipid content (v/v of wet tissue) ----
    # Table 1, adult-human 'Neutral Lipids (Vnl)'.
    vnl_adipose <- fixed(0.79);   label("Neutral-lipid content, adipose (fraction)")  # Table 1 human
    vnl_bone <- fixed(0.074);     label("Neutral-lipid content, bone (fraction)")     # Table 1 human
    vnl_brain <- fixed(0.051);    label("Neutral-lipid content, brain (fraction)")    # Table 1 human
    vnl_gut <- fixed(0.0487);     label("Neutral-lipid content, gut (fraction)")      # Table 1 human
    vnl_heart <- fixed(0.0115);   label("Neutral-lipid content, heart (fraction)")    # Table 1 human
    vnl_kidney <- fixed(0.0207);  label("Neutral-lipid content, kidney (fraction)")   # Table 1 human
    vnl_liver <- fixed(0.0348);   label("Neutral-lipid content, liver (fraction)")    # Table 1 human
    vnl_lung <- fixed(0.003);     label("Neutral-lipid content, lung (fraction)")     # Table 1 human
    vnl_muscle <- fixed(0.0238);  label("Neutral-lipid content, skeletal muscle (fraction)") # Table 1 human
    vnl_skin <- fixed(0.0284);    label("Neutral-lipid content, skin (fraction)")     # Table 1 human
    vnl_spleen <- fixed(0.0201);  label("Neutral-lipid content, spleen (fraction)")   # Table 1 human
    vnl_plasma <- fixed(0.0035);  label("Neutral-lipid content, plasma (fraction)")   # Table 1 human

    # ---- Fractional phospholipid content (v/v of wet tissue) ----
    # Table 1, adult-human 'Phospholipids (Vph)'.
    vph_adipose <- fixed(0.002);   label("Phospholipid content, adipose (fraction)")  # Table 1 human
    vph_bone <- fixed(0.0011);     label("Phospholipid content, bone (fraction)")     # Table 1 human
    vph_brain <- fixed(0.0565);    label("Phospholipid content, brain (fraction)")    # Table 1 human
    vph_gut <- fixed(0.0163);      label("Phospholipid content, gut (fraction)")      # Table 1 human
    vph_heart <- fixed(0.0166);    label("Phospholipid content, heart (fraction)")    # Table 1 human
    vph_kidney <- fixed(0.0162);   label("Phospholipid content, kidney (fraction)")   # Table 1 human
    vph_liver <- fixed(0.0252);    label("Phospholipid content, liver (fraction)")    # Table 1 human
    vph_lung <- fixed(0.009);      label("Phospholipid content, lung (fraction)")     # Table 1 human
    vph_muscle <- fixed(0.0072);   label("Phospholipid content, skeletal muscle (fraction)") # Table 1 human
    vph_skin <- fixed(0.0111);     label("Phospholipid content, skin (fraction)")     # Table 1 human
    vph_spleen <- fixed(0.0198);   label("Phospholipid content, spleen (fraction)")   # Table 1 human
    vph_plasma <- fixed(0.00225);  label("Phospholipid content, plasma (fraction)")   # Table 1 human
  })

  model({
    # Unbound fraction in tissue interstitial fluid from the plasma
    # unbound fraction (Methods: fut = 1/(1 + [((1-fup)/fup) * 0.5])), the
    # interstitial-to-plasma protein ratio taken as 0.5.
    fu_tissue <- 1 / (1 + ((1 - fu) / fu) * 0.5)

    # Erythrocyte:plasma ratio from the blood:plasma ratio and haematocrit
    # (Eq. 6: E:P = [B:P - (1 - Ht)]/Ht).
    ep <- (bpr - (1 - hct)) / hct

    # Partition coefficients are computed on the linear scale (Methods:
    # log Po:w and log Dvo:w* are back-transformed before use in Eqs. 2-3).
    pow <- 10^log_pow
    dvow <- 10^log_dvow_star

    # Plasma lipid + water denominators shared by every tissue Pt:p
    # (denominator of Eqs. 2 and 3). The adipose denominator uses Dvo:w*
    # in place of Po:w.
    den_nonadipose <- pow * (vnl_plasma + 0.3 * vph_plasma) + (vw_plasma + 0.7 * vph_plasma)
    den_adipose <- dvow * (vnl_plasma + 0.3 * vph_plasma) + (vw_plasma + 0.7 * vph_plasma)

    # Adipose Pt:p (Eq. 3): olive-oil surrogate Dvo:w* and no tissue
    # protein binding term (fup/1).
    ptp_adipose <- (dvow * (vnl_adipose + 0.3 * vph_adipose) + (vw_adipose + 0.7 * vph_adipose)) /
      den_adipose * (fu / 1)

    # Nonadipose Pt:p (Eq. 2): n-octanol surrogate Po:w and the fup/fut
    # protein-binding term.
    ptp_bone <- (pow * (vnl_bone + 0.3 * vph_bone) + (vw_bone + 0.7 * vph_bone)) / den_nonadipose * (fu / fu_tissue)
    ptp_brain <- (pow * (vnl_brain + 0.3 * vph_brain) + (vw_brain + 0.7 * vph_brain)) / den_nonadipose * (fu / fu_tissue)
    ptp_gut <- (pow * (vnl_gut + 0.3 * vph_gut) + (vw_gut + 0.7 * vph_gut)) / den_nonadipose * (fu / fu_tissue)
    ptp_heart <- (pow * (vnl_heart + 0.3 * vph_heart) + (vw_heart + 0.7 * vph_heart)) / den_nonadipose * (fu / fu_tissue)
    ptp_kidney <- (pow * (vnl_kidney + 0.3 * vph_kidney) + (vw_kidney + 0.7 * vph_kidney)) / den_nonadipose * (fu / fu_tissue)
    ptp_liver <- (pow * (vnl_liver + 0.3 * vph_liver) + (vw_liver + 0.7 * vph_liver)) / den_nonadipose * (fu / fu_tissue)
    ptp_lung <- (pow * (vnl_lung + 0.3 * vph_lung) + (vw_lung + 0.7 * vph_lung)) / den_nonadipose * (fu / fu_tissue)
    ptp_muscle <- (pow * (vnl_muscle + 0.3 * vph_muscle) + (vw_muscle + 0.7 * vph_muscle)) / den_nonadipose * (fu / fu_tissue)
    ptp_skin <- (pow * (vnl_skin + 0.3 * vph_skin) + (vw_skin + 0.7 * vph_skin)) / den_nonadipose * (fu / fu_tissue)
    ptp_spleen <- (pow * (vnl_spleen + 0.3 * vph_spleen) + (vw_spleen + 0.7 * vph_spleen)) / den_nonadipose * (fu / fu_tissue)

    # Steady-state volume of distribution (Eq. 1): sum of tissue volume x
    # Pt:p over the eleven tissues, plus the erythrocyte term (Ve x E:P)
    # and the plasma term (Vp, with Pt:p plasma = 1 by definition).
    Vss <- fvol_adipose * ptp_adipose +
      fvol_bone * ptp_bone +
      fvol_brain * ptp_brain +
      fvol_gut * ptp_gut +
      fvol_heart * ptp_heart +
      fvol_kidney * ptp_kidney +
      fvol_liver * ptp_liver +
      fvol_lung * ptp_lung +
      fvol_muscle * ptp_muscle +
      fvol_skin * ptp_skin +
      fvol_spleen * ptp_spleen +
      vt_erythrocyte * ep +
      fvol_plasma
  })
}
