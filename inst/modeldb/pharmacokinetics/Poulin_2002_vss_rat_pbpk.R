Poulin_2002_vss_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). Mechanism-based prediction of the steady-state",
    "volume of distribution (Vss, L/kg) of a small molecule in the adult",
    "male rat (250 g) from tissue composition (Poulin and Theil 2002,",
    "J Pharm Sci part 1). This is a STATIC tissue-composition calculator,",
    "not a dynamic PK model: it has no dosing, no compartments and no",
    "ODEs. Vss is the conventional sum over tissues of tissue volume",
    "times the tissue:plasma partition coefficient (Pt:p) plus the",
    "erythrocyte and plasma terms (Eq. 1). The model carries BOTH",
    "distribution scenarios the paper applies to the rat, selected by the",
    "flag `extracel`. With extracel = 0 (homogeneous distribution by",
    "passive diffusion, Table 2-3 drugs) each nonadipose Pt:p is",
    "predicted from the n-octanol:buffer partition coefficient (Po:w) and",
    "the plasma and tissue unbound fractions (Eq. 2) and the adipose",
    "Pt:p from the olive-oil:buffer coefficient Dvo:w* (Eq. 3). With",
    "extracel = 1 (distribution restricted to the extracellular space,",
    "Table 4 drugs that do not penetrate cells) each Pt:p is the",
    "tissue:plasma ratio of extracellular (interstitial) space scaled by",
    "the unbound fractions (Eqs. 4-5), and Po:w / Dvo:w* are not used.",
    "Tissue volumes, the neutral-lipid, phospholipid and water fractions",
    "and the extracellular-space fractions are the adult male rat column",
    "of Table 1. Following the Jones_2013_perfusionLimited_pbpk template",
    "convention there is no drug: the compound-specific inputs (log Po:w,",
    "log Dvo:w*, plasma unbound fraction fup, blood:plasma ratio and the",
    "mode flag) are neutral placeholders a user replaces with a",
    "compound's measured physicochemistry to obtain its predicted rat",
    "Vss. See the sibling Poulin_2002_vss_human_pbpk for the human.",
    "Deterministic typical-value model: the source reports no",
    "between-subject variability and no residual-error model.",
    sep = " "
  )
  reference <- paste(
    "Poulin P, Theil FP. Prediction of pharmacokinetics prior to in vivo",
    "studies. 1. Mechanism-based prediction of volume of distribution.",
    "J Pharm Sci. 2002;91(1):129-156. doi:10.1002/jps.10005.",
    "PMID 11782904. Model equations: homogeneous mode Eqs. 1-3 and Eq. 6,",
    "extracellular mode Eqs. 1, 4-5 and Eq. 6; rat tissue composition and",
    "extracellular-space fractions are the adult-male-rat column of",
    "Table 1; the compound inputs correspond to the log Po:w, log Dvo:w*,",
    "fup and B:P columns of Tables 2-4.",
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

  # No covariates: the compound-specific inputs (including the mode flag
  # `extracel`) are carried as fixed() parameters the user overrides, the
  # Jones_2013_perfusionLimited_pbpk convention for methodology templates.
  covariateData <- list()

  paper_specific_parameters <- c(
    "extracel",
    "log_dvow_star",
    "log_pow",
    "veis_adipose",
    "veis_bone",
    "veis_brain",
    "veis_gut",
    "veis_heart",
    "veis_kidney",
    "veis_liver",
    "veis_lung",
    "veis_muscle",
    "veis_plasma",
    "veis_skin",
    "veis_spleen",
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
    species = "rat (adult male, 250 g)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = paste(
      "N/A (deterministic forward calculation of a system property, not a",
      "fit of any animal). The physiology is a single standard adult male",
      "rat of 250 g (Table 1 and Appendix)."
    ),
    dose_range = "n/a (no drug administered)",
    regions = "N/A",
    scope_note = paste(
      "Filed under inst/modeldb/pharmacokinetics/ (not specificDrugs/)",
      "because there is no drug, following the Jones_2013_perfusionLimited_pbpk",
      "and Beal_2001_iv1cmt_bql precedent. The file stem uses a structural",
      "descriptor (vss_rat_pbpk) in the drug slot. The extracellular-space",
      "mode (extracel = 1) is implemented for the rat only because the",
      "paper applies the extracellular equations only to the rat (Table 4);",
      "the human sibling carries the homogeneous mode alone. Per-drug",
      "predictions over 123 compounds are reproduced in the shared",
      "vignette, which substitutes each compound's measured inputs here."
    ),
    notes = paste(
      "The method predicts rat and human Vss prior to in vivo studies.",
      "Overall the predicted-to-experimental ratio over 147 rat and human",
      "predictions was 1.06 (SD 0.82, r 0.78); 80% were within a factor of",
      "two. The rat homogeneous predictions of Table 2 (n = 41) had a",
      "ratio of 1.03 (SD 0.37, r 0.93; Figure 4A). The paper reports a",
      "theoretical minimal homogeneous-mode rat Vss near 0.31 L/kg",
      "(equivalently the maximal extracellular-mode value), the rat",
      "extracellular water space (Discussion)."
    )
  )

  ini({
    # ================ Compound-specific inputs ================
    # Neutral placeholders: the values a user replaces with a compound's
    # measured physicochemistry. log Po:w and log Dvo:w* on the log10
    # scale (Tables 2-3). In the extracellular mode (extracel = 1) Po:w
    # and Dvo:w* are not used and the paper's default B:P is 0.55.
    log_pow <- fixed(0)
    label("log10 n-octanol:buffer partition coefficient of the nonionized species at pH 7.4 (log10 unitless)") # Tables 2-3 'Log Po:w'; Eq. 2
    log_dvow_star <- fixed(0)
    label("log10 olive-oil:buffer partition coefficient of nonionized + ionized species at pH 7.4 (log10 unitless)") # Tables 2-3 'Log Dvo:w*'; Eq. 3
    fu <- fixed(1)
    label("Fraction unbound in plasma (fraction)") # Tables 2-4 'fup'; Eqs. 2-5
    bpr <- fixed(1)
    label("Blood:plasma concentration ratio (unitless)") # Tables 2-4 'B:P'; Eq. 6
    extracel <- fixed(0)
    label("Distribution-mode flag: 0 homogeneous (Eqs. 2-3), 1 extracellular-space only (Eqs. 4-5) (unitless)") # Methods; Table 2-3 vs Table 4

    # ================ Physiological constants (rat) ================
    hct <- fixed(0.45)
    label("Haematocrit; fraction of blood volume that is erythrocytes (fraction)") # Methods, 'assumed to be 45%'; Eq. 6

    # ---- Tissue volumes (fraction of body weight, L/kg) ----
    # Table 1, adult-male-rat column 'Tissue Volume (Fraction of Body Weight; L/kg)'.
    fvol_adipose <- fixed(0.0761);   label("Tissue volume, adipose; fraction of body weight (L/kg)") # Table 1 rat
    fvol_bone <- fixed(0.041476);    label("Tissue volume, bone; fraction of body weight (L/kg)")    # Table 1 rat
    fvol_brain <- fixed(0.0057);     label("Tissue volume, brain; fraction of body weight (L/kg)")   # Table 1 rat
    fvol_gut <- fixed(0.027);        label("Tissue volume, gut; fraction of body weight (L/kg)")     # Table 1 rat
    fvol_heart <- fixed(0.0033);     label("Tissue volume, heart; fraction of body weight (L/kg)")   # Table 1 rat
    fvol_kidney <- fixed(0.0073);    label("Tissue volume, kidney; fraction of body weight (L/kg)")  # Table 1 rat
    fvol_liver <- fixed(0.0366);     label("Tissue volume, liver; fraction of body weight (L/kg)")   # Table 1 rat
    fvol_lung <- fixed(0.005);       label("Tissue volume, lung; fraction of body weight (L/kg)")    # Table 1 rat
    fvol_muscle <- fixed(0.404);     label("Tissue volume, skeletal muscle; fraction of body weight (L/kg)") # Table 1 rat
    fvol_skin <- fixed(0.190);       label("Tissue volume, skin; fraction of body weight (L/kg)")    # Table 1 rat
    fvol_spleen <- fixed(0.002);     label("Tissue volume, spleen; fraction of body weight (L/kg)")  # Table 1 rat
    fvol_plasma <- fixed(0.0449);    label("Plasma volume; fraction of body weight (L/kg)")          # Table 1 rat
    vt_erythrocyte <- fixed(0.0367); label("Erythrocyte volume; fraction of body weight (L/kg)")   # Table 1 rat

    # ---- Fractional water content (v/v of wet tissue) ----
    # Table 1, adult-male-rat 'Water (Vw)'.
    vw_adipose <- fixed(0.12);  label("Water content, adipose (fraction)")  # Table 1 rat
    vw_bone <- fixed(0.446);    label("Water content, bone (fraction)")     # Table 1 rat
    vw_brain <- fixed(0.788);   label("Water content, brain (fraction)")    # Table 1 rat
    vw_gut <- fixed(0.749);     label("Water content, gut (fraction)")      # Table 1 rat
    vw_heart <- fixed(0.779);   label("Water content, heart (fraction)")    # Table 1 rat
    vw_kidney <- fixed(0.771);  label("Water content, kidney (fraction)")   # Table 1 rat
    vw_liver <- fixed(0.705);   label("Water content, liver (fraction)")    # Table 1 rat
    vw_lung <- fixed(0.79);     label("Water content, lung (fraction)")     # Table 1 rat
    vw_muscle <- fixed(0.756);  label("Water content, skeletal muscle (fraction)") # Table 1 rat
    vw_skin <- fixed(0.651);    label("Water content, skin (fraction)")     # Table 1 rat
    vw_spleen <- fixed(0.771);  label("Water content, spleen (fraction)")   # Table 1 rat
    vw_plasma <- fixed(0.96);   label("Water content, plasma (fraction)")   # Table 1 rat

    # ---- Fractional neutral-lipid content (v/v of wet tissue) ----
    # Table 1, adult-male-rat 'Neutral Lipids (Vnl)'.
    vnl_adipose <- fixed(0.853);   label("Neutral-lipid content, adipose (fraction)")  # Table 1 rat
    vnl_bone <- fixed(0.0273);     label("Neutral-lipid content, bone (fraction)")     # Table 1 rat
    vnl_brain <- fixed(0.0392);    label("Neutral-lipid content, brain (fraction)")    # Table 1 rat
    vnl_gut <- fixed(0.0292);      label("Neutral-lipid content, gut (fraction)")      # Table 1 rat
    vnl_heart <- fixed(0.014);     label("Neutral-lipid content, heart (fraction)")    # Table 1 rat
    vnl_kidney <- fixed(0.0123);   label("Neutral-lipid content, kidney (fraction)")   # Table 1 rat
    vnl_liver <- fixed(0.0138);    label("Neutral-lipid content, liver (fraction)")    # Table 1 rat
    vnl_lung <- fixed(0.0219);     label("Neutral-lipid content, lung (fraction)")     # Table 1 rat
    vnl_muscle <- fixed(0.01);     label("Neutral-lipid content, skeletal muscle (fraction)") # Table 1 rat
    vnl_skin <- fixed(0.0239);     label("Neutral-lipid content, skin (fraction)")     # Table 1 rat
    vnl_spleen <- fixed(0.0077);   label("Neutral-lipid content, spleen (fraction)")   # Table 1 rat
    vnl_plasma <- fixed(0.00147);  label("Neutral-lipid content, plasma (fraction)")   # Table 1 rat

    # ---- Fractional phospholipid content (v/v of wet tissue) ----
    # Table 1, adult-male-rat 'Phospholipids (Vph)'.
    vph_adipose <- fixed(0.002);   label("Phospholipid content, adipose (fraction)")  # Table 1 rat
    vph_bone <- fixed(0.0027);     label("Phospholipid content, bone (fraction)")     # Table 1 rat
    vph_brain <- fixed(0.0533);    label("Phospholipid content, brain (fraction)")    # Table 1 rat
    vph_gut <- fixed(0.0138);      label("Phospholipid content, gut (fraction)")      # Table 1 rat
    vph_heart <- fixed(0.0118);    label("Phospholipid content, heart (fraction)")    # Table 1 rat
    vph_kidney <- fixed(0.0284);   label("Phospholipid content, kidney (fraction)")   # Table 1 rat
    vph_liver <- fixed(0.0303);    label("Phospholipid content, liver (fraction)")    # Table 1 rat
    vph_lung <- fixed(0.014);      label("Phospholipid content, lung (fraction)")     # Table 1 rat
    vph_muscle <- fixed(0.009);    label("Phospholipid content, skeletal muscle (fraction)") # Table 1 rat
    vph_skin <- fixed(0.018);      label("Phospholipid content, skin (fraction)")     # Table 1 rat
    vph_spleen <- fixed(0.0136);   label("Phospholipid content, spleen (fraction)")   # Table 1 rat
    vph_plasma <- fixed(0.00083);  label("Phospholipid content, plasma (fraction)")   # Table 1 rat

    # ---- Fractional extracellular (interstitial) space (v/v) ----
    # Table 1, adult-male-rat 'Extracellular (Interstitial) Space (Veis)';
    # used by the extracellular mode (Eqs. 4-5). Plasma Veis = 1.00.
    veis_adipose <- fixed(0.175);  label("Extracellular-space fraction, adipose (fraction)")  # Table 1 rat
    veis_bone <- fixed(0.42);      label("Extracellular-space fraction, bone (fraction)")     # Table 1 rat
    veis_brain <- fixed(0.162);    label("Extracellular-space fraction, brain (fraction)")    # Table 1 rat
    veis_gut <- fixed(0.39);       label("Extracellular-space fraction, gut (fraction)")      # Table 1 rat
    veis_heart <- fixed(0.156);    label("Extracellular-space fraction, heart (fraction)")    # Table 1 rat
    veis_kidney <- fixed(0.346);   label("Extracellular-space fraction, kidney (fraction)")   # Table 1 rat
    veis_liver <- fixed(0.159);    label("Extracellular-space fraction, liver (fraction)")    # Table 1 rat
    veis_lung <- fixed(0.484);     label("Extracellular-space fraction, lung (fraction)")     # Table 1 rat
    veis_muscle <- fixed(0.115);   label("Extracellular-space fraction, skeletal muscle (fraction)") # Table 1 rat
    veis_skin <- fixed(0.462);     label("Extracellular-space fraction, skin (fraction)")     # Table 1 rat
    veis_spleen <- fixed(0.264);   label("Extracellular-space fraction, spleen (fraction)")   # Table 1 rat
    veis_plasma <- fixed(1.00);    label("Extracellular-space fraction, plasma (fraction)")   # Table 1 rat
  })

  model({
    # Unbound fraction in tissue interstitial fluid from the plasma
    # unbound fraction (Methods: fut = 1/(1 + [((1-fup)/fup) * 0.5])).
    fu_tissue <- 1 / (1 + ((1 - fu) / fu) * 0.5)

    # Erythrocyte:plasma ratio from the blood:plasma ratio and haematocrit
    # (Eq. 6: E:P = [B:P - (1 - Ht)]/Ht).
    ep <- (bpr - (1 - hct)) / hct

    # Partition coefficients on the linear scale (Methods: log Po:w and
    # log Dvo:w* are back-transformed before use in Eqs. 2-3).
    pow <- 10^log_pow
    dvow <- 10^log_dvow_star

    # Plasma lipid + water denominators shared by every homogeneous-mode
    # Pt:p (denominator of Eqs. 2 and 3).
    den_nonadipose <- pow * (vnl_plasma + 0.3 * vph_plasma) + (vw_plasma + 0.7 * vph_plasma)
    den_adipose <- dvow * (vnl_plasma + 0.3 * vph_plasma) + (vw_plasma + 0.7 * vph_plasma)

    # Homogeneous-mode Pt:p (Eqs. 2-3): adipose uses Dvo:w* and no tissue
    # protein term (fup/1); nonadipose use Po:w and fup/fut.
    hom_adipose <- (dvow * (vnl_adipose + 0.3 * vph_adipose) + (vw_adipose + 0.7 * vph_adipose)) / den_adipose * (fu / 1)
    hom_bone <- (pow * (vnl_bone + 0.3 * vph_bone) + (vw_bone + 0.7 * vph_bone)) / den_nonadipose * (fu / fu_tissue)
    hom_brain <- (pow * (vnl_brain + 0.3 * vph_brain) + (vw_brain + 0.7 * vph_brain)) / den_nonadipose * (fu / fu_tissue)
    hom_gut <- (pow * (vnl_gut + 0.3 * vph_gut) + (vw_gut + 0.7 * vph_gut)) / den_nonadipose * (fu / fu_tissue)
    hom_heart <- (pow * (vnl_heart + 0.3 * vph_heart) + (vw_heart + 0.7 * vph_heart)) / den_nonadipose * (fu / fu_tissue)
    hom_kidney <- (pow * (vnl_kidney + 0.3 * vph_kidney) + (vw_kidney + 0.7 * vph_kidney)) / den_nonadipose * (fu / fu_tissue)
    hom_liver <- (pow * (vnl_liver + 0.3 * vph_liver) + (vw_liver + 0.7 * vph_liver)) / den_nonadipose * (fu / fu_tissue)
    hom_lung <- (pow * (vnl_lung + 0.3 * vph_lung) + (vw_lung + 0.7 * vph_lung)) / den_nonadipose * (fu / fu_tissue)
    hom_muscle <- (pow * (vnl_muscle + 0.3 * vph_muscle) + (vw_muscle + 0.7 * vph_muscle)) / den_nonadipose * (fu / fu_tissue)
    hom_skin <- (pow * (vnl_skin + 0.3 * vph_skin) + (vw_skin + 0.7 * vph_skin)) / den_nonadipose * (fu / fu_tissue)
    hom_spleen <- (pow * (vnl_spleen + 0.3 * vph_spleen) + (vw_spleen + 0.7 * vph_spleen)) / den_nonadipose * (fu / fu_tissue)

    # Extracellular-mode Pt:p (Eqs. 4-5): tissue:plasma ratio of
    # extracellular space, scaled by fup/fut (adipose fup/1); Po:w and
    # Dvo:w* are not used in this mode.
    ext_adipose <- (veis_adipose / veis_plasma) * (fu / 1)
    ext_bone <- (veis_bone / veis_plasma) * (fu / fu_tissue)
    ext_brain <- (veis_brain / veis_plasma) * (fu / fu_tissue)
    ext_gut <- (veis_gut / veis_plasma) * (fu / fu_tissue)
    ext_heart <- (veis_heart / veis_plasma) * (fu / fu_tissue)
    ext_kidney <- (veis_kidney / veis_plasma) * (fu / fu_tissue)
    ext_liver <- (veis_liver / veis_plasma) * (fu / fu_tissue)
    ext_lung <- (veis_lung / veis_plasma) * (fu / fu_tissue)
    ext_muscle <- (veis_muscle / veis_plasma) * (fu / fu_tissue)
    ext_skin <- (veis_skin / veis_plasma) * (fu / fu_tissue)
    ext_spleen <- (veis_spleen / veis_plasma) * (fu / fu_tissue)

    # Select the mode. extracel is 0 (homogeneous) or 1 (extracellular);
    # the blend picks one set without an ifelse.
    ptp_adipose <- hom_adipose + extracel * (ext_adipose - hom_adipose)
    ptp_bone <- hom_bone + extracel * (ext_bone - hom_bone)
    ptp_brain <- hom_brain + extracel * (ext_brain - hom_brain)
    ptp_gut <- hom_gut + extracel * (ext_gut - hom_gut)
    ptp_heart <- hom_heart + extracel * (ext_heart - hom_heart)
    ptp_kidney <- hom_kidney + extracel * (ext_kidney - hom_kidney)
    ptp_liver <- hom_liver + extracel * (ext_liver - hom_liver)
    ptp_lung <- hom_lung + extracel * (ext_lung - hom_lung)
    ptp_muscle <- hom_muscle + extracel * (ext_muscle - hom_muscle)
    ptp_skin <- hom_skin + extracel * (ext_skin - hom_skin)
    ptp_spleen <- hom_spleen + extracel * (ext_spleen - hom_spleen)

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
