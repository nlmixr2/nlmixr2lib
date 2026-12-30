Scholze_2020_linuron_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (gestational, flow-limited) model that",
    "simulates fetal and maternal plasma concentrations of an orally",
    "dosed anti-androgenic pesticide and its metabolites during",
    "pregnancy, the kinetic engine of the Scholze 2020 QIVIVE approach",
    "for predicting reduced anogenital distance. The generic structure",
    "(maternal gut lumen, fat, well-perfused, poorly-perfused, liver and",
    "kidney compartments; a yolk-sac and a chorioallantoic placenta per",
    "conceptus; and a diffusion-limited fetus split into a yolk-fed and a",
    "chorio-fed pool) is parameterised here for LINURON and its two",
    "bioactive metabolites DPMU (M1) and DPU (M2), the one compound for",
    "which the authors deposited runnable Berkeley Madonna code. All",
    "maternal organ weights, tissue volumes and blood flows change with",
    "gestational day (GD = time/24 h); the placental and fetal",
    "compartments activate progressively from GD6. Elimination is by",
    "first-order fecal, urinary and hepatic-metabolic clearance; the",
    "parent is converted to M1 and M2 in the liver. Deterministic: the",
    "paper reports no between-subject variability and no residual error.",
    "The same structure parameterises 13 further pesticides/metabolites",
    "via Table 1 of the paper (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Scholze M, Taxvig C, Kortenkamp A, Boberg J, Christiansen S, Svingen",
    "T, Lauschke K, Frandsen H, Ermler S, Hermann SS, Pedersen M, Lykkeberg",
    "AK, Axelstad M, Vinggaard AM. Quantitative in Vitro to in Vivo",
    "Extrapolation (QIVIVE) for Predicting Reduced Anogenital Distance",
    "Produced by Anti-Androgenic Pesticides in a Rodent Model for Male",
    "Reproductive Disorders. Environ Health Perspect. 2020;128(11):117005.",
    "doi:10.1289/EHP6774. PMCID: PMC7687371. Kinetic equations: main text",
    "Equations 1-35. Compound-specific parameters: Table 1. Physiological",
    "(gestational) parameters: Supplemental Table S2. The deposited",
    "Berkeley Madonna code (Method S2, parameterised for linuron 50",
    "mg/kg/day + DPMU + DPU) is the authoritative implementation and",
    "outranks the printed text where they differ.",
    sep = " "
  )
  vignette <- "Scholze_2020_linuron_pbpk"
  units <- list(
    time = "h (gestational day GD = time / 24; dose GD7-GD21; fetal window GD15-GD18, maternal window GD20-GD21)",
    dosing = paste(
      "mg into the maternal gut lumen (compartment gut). A daily oral",
      "gavage of D mg/kg/day is amt = D * BW_DAM(GD) with BW_DAM the",
      "time-varying pregnant-dam body weight (kg); the linuron reference",
      "dose is 50 mg/kg/day."
    ),
    concentration = paste(
      "The ODE states are amounts in mg; tissue volumes are in L (density",
      "1 kg/L). Output concentrations cc/cc_m1/cc_m2 (maternal plasma) and",
      "cfet/cfet_m1/cfet_m2 (fetus) are in umol/L (= uM), converted as",
      "1000 * C[mg/L] / MW[g/mol]."
    )
  )

  # Linuron enters the maternal gut lumen as a daily oral gavage; all other
  # states start at zero.
  dosing <- c("gut")

  # Every ODE state. Amounts are in mg. Tissue compartments carry a volume
  # and a concentration; the placenta and fetus volumes are per single
  # conceptus. The a_* states are cumulative eliminated/converted amounts
  # (integrators) kept so the parent mass balance closes in the vignette;
  # the auc_* states integrate the output concentration over the paper's
  # averaging windows (fetal GD15-GD18, maternal GD20-GD21).
  compartmentData <- list(
    gut = list(
      analyte = "Linuron in the maternal gut lumen (dosing compartment)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    fat = list(analyte = "Linuron in maternal fat", units = "mg", specimen = "tissue", verified = TRUE),
    poorp = list(
      analyte = "Linuron in maternal poorly-perfused tissue (muscle Kp)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    wellp = list(
      analyte = "Linuron in maternal well-perfused tissue (heart Kp)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    liver = list(analyte = "Linuron in maternal liver", units = "mg", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "Linuron in maternal kidney", units = "mg", specimen = "tissue", verified = TRUE),
    pla_yolk = list(
      analyte = "Linuron in the yolk-sac placenta (per conceptus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    pla_chorio = list(
      analyte = "Linuron in the chorioallantoic placenta (per conceptus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fet_yolk = list(
      analyte = "Linuron in the fetus received via the yolk-sac placenta (per fetus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fet_chorio = list(
      analyte = "Linuron in the fetus received via the chorioallantoic placenta (per fetus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_feces = list(
      analyte = "Linuron cumulatively excreted in feces",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_urine = list(
      analyte = "Linuron cumulatively excreted in urine",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_metab = list(
      analyte = "Linuron cumulatively metabolised to non-tracked metabolites",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_change_m1 = list(
      analyte = "Linuron cumulatively converted to DPMU (M1)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    a_change_m2 = list(
      analyte = "Linuron cumulatively converted to DPU (M2)",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    ),
    fat_m1 = list(analyte = "DPMU (M1) in maternal fat", units = "mg", specimen = "tissue", verified = TRUE),
    poorp_m1 = list(
      analyte = "DPMU (M1) in maternal poorly-perfused tissue",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    wellp_m1 = list(
      analyte = "DPMU (M1) in maternal well-perfused tissue",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_m1 = list(analyte = "DPMU (M1) in maternal liver", units = "mg", specimen = "tissue", verified = TRUE),
    kidney_m1 = list(analyte = "DPMU (M1) in maternal kidney", units = "mg", specimen = "tissue", verified = TRUE),
    pla_yolk_m1 = list(
      analyte = "DPMU (M1) in the yolk-sac placenta (per conceptus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    pla_chorio_m1 = list(
      analyte = "DPMU (M1) in the chorioallantoic placenta (per conceptus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fet_yolk_m1 = list(
      analyte = "DPMU (M1) in the fetus via the yolk-sac placenta (per fetus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fet_chorio_m1 = list(
      analyte = "DPMU (M1) in the fetus via the chorioallantoic placenta (per fetus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fat_m2 = list(analyte = "DPU (M2) in maternal fat", units = "mg", specimen = "tissue", verified = TRUE),
    poorp_m2 = list(
      analyte = "DPU (M2) in maternal poorly-perfused tissue",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    wellp_m2 = list(
      analyte = "DPU (M2) in maternal well-perfused tissue",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_m2 = list(analyte = "DPU (M2) in maternal liver", units = "mg", specimen = "tissue", verified = TRUE),
    kidney_m2 = list(analyte = "DPU (M2) in maternal kidney", units = "mg", specimen = "tissue", verified = TRUE),
    pla_yolk_m2 = list(
      analyte = "DPU (M2) in the yolk-sac placenta (per conceptus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    pla_chorio_m2 = list(
      analyte = "DPU (M2) in the chorioallantoic placenta (per conceptus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fet_yolk_m2 = list(
      analyte = "DPU (M2) in the fetus via the yolk-sac placenta (per fetus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    fet_chorio_m2 = list(
      analyte = "DPU (M2) in the fetus via the chorioallantoic placenta (per fetus)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    auc_fet = list(
      analyte = "Time integral of fetal linuron concentration over GD15-GD18 (divide by 72 h for the average)",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_fet_m1 = list(
      analyte = "Time integral of fetal DPMU (M1) concentration over GD15-GD18 (divide by 72 h)",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_fet_m2 = list(
      analyte = "Time integral of fetal DPU (M2) concentration over GD15-GD18 (divide by 72 h)",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_mat = list(
      analyte = "Time integral of maternal plasma linuron concentration over GD20-GD21 (divide by 24 h)",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_mat_m1 = list(
      analyte = "Time integral of maternal plasma DPMU (M1) over GD20-GD21 (divide by 24 h)",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    ),
    auc_mat_m2 = list(
      analyte = "Time integral of maternal plasma DPU (M2) over GD20-GD21 (divide by 24 h)",
      units = "uM*h",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # None of the ODE states are canonical PK compartments; declare them all
  # so checkModelConventions() treats them as paper-specific mechanistic
  # compartments (same mechanism as Wang_2022_daidzein_equol_pbpk).
  paper_specific_compartments <- c(
    "gut",
    "fat",
    "poorp",
    "wellp",
    "liver",
    "kidney",
    "pla_yolk",
    "pla_chorio",
    "fet_yolk",
    "fet_chorio",
    "a_feces",
    "a_urine",
    "a_metab",
    "a_change_m1",
    "a_change_m2",
    "fat_m1",
    "poorp_m1",
    "wellp_m1",
    "liver_m1",
    "kidney_m1",
    "pla_yolk_m1",
    "pla_chorio_m1",
    "fet_yolk_m1",
    "fet_chorio_m1",
    "fat_m2",
    "poorp_m2",
    "wellp_m2",
    "liver_m2",
    "kidney_m2",
    "pla_yolk_m2",
    "pla_chorio_m2",
    "fet_yolk_m2",
    "fet_chorio_m2",
    "auc_fet",
    "auc_fet_m1",
    "auc_fet_m2",
    "auc_mat",
    "auc_mat_m1",
    "auc_mat_m2"
  )

  population <- list(
    species = "rat (Sprague-Dawley; linuron internal-exposure study)",
    n_subjects = NA_integer_,
    disease_state = "healthy pregnant dams; male reproductive-toxicity model",
    age_range = "young adult time-mated nulliparous dams",
    weight_range = "dam body weight 0.197 kg at GD0 growing to about 0.335 kg at term (Table S2)",
    sex_female_pct = 100,
    dose_range = "linuron 25, 50, 75 mg/kg/day oral gavage GD13-GD21 (internal-exposure arm GD21 cesarean); the deposited code uses 50 mg/kg/day",
    notes = paste(
      "NOT a population fit -- a deterministic generic gestational rat PBPK.",
      "Physiological parameters (organ weights, tissue volumes, blood flows,",
      "conceptus and fetal growth) are rat reference values that change with",
      "gestational day, adopted from O'Flaherty 1992 with modifications from",
      "Emond 2006 and You 1999 (Table S2). Litter size (N_Concepti) fixed at",
      "10. The blood-to-serum partition ratio RPlasma fixed at 0.55. The",
      "bidirectional transplacental transfer rates are formally",
      "unidentifiable; the authors ran a worst-case space of 0.005-2 L/h with",
      "a maximal +/-20% imbalance between the placenta->fetus and",
      "fetus->placenta directions. The packaged default is the deposited",
      "code's uncommented balanced high-transfer case (2 L/h both",
      "directions). Compound-specific kinetics (MW, plasma binding, tissue",
      "partition coefficients, absorption/elimination/metabolism rates) come",
      "from Table 1 and the deposited code; see the vignette for the Table 1",
      "parameters of the other 13 pesticides/metabolites that the same",
      "structure describes."
    )
  )

  paper_specific_parameters <- c(
    "n_concepti",
    "qf_liver",
    "qf_kidney",
    "qf_wellp",
    "qf_fat",
    "qf_poorp",
    "k_as",
    "k_biliary",
    "k_metab",
    "k_trans1_yolk",
    "k_trans1_chorio",
    "k_trans2",
    "k_change_m1",
    "k_metab_m1",
    "k_urine_m1",
    "k_change_m2",
    "k_metab_m2",
    "k_urine_m2"
  )

  ini({
    # =====================================================================
    # Physiological constants (Methods; Table S2). N_Concepti and RPlasma
    # are stated in the text; the cardiac-output constant and the blood-flow
    # and tissue-volume fractions are from Table S2 / the deposited code.
    # All fixed() -- no uncertainty is reported for any of them.
    # =====================================================================
    n_concepti <- fixed(10)
    label("Number of concepti; litter size (unitless)") # Methods 'Physiological Parameters'; code N_Concepti = 10
    bw_gd0 <- fixed(0.197)
    label("Maternal body weight at GD0 (kg)") # Eq. 34 / Table S2 BW_GD0 = 0.197
    q_cardiac_gd0 <- fixed(12.5)
    label("Cardiac-output scaling constant at GD0 (L/h)") # Table S2 Q_Cardiac_GD0 = 12.5
    bpr <- fixed(0.55)
    label("Blood-to-serum partition ratio RPlasma; applied to all species (unitless)") # Methods 'Kinetic Parameters'; code K_PLASMA = K_PLASMA_M1 = K_PLASMA_M2 = 0.55
    qf_liver <- fixed(0.18)
    label("Fraction of cardiac output to liver (unitless)") # Table S2 Q_Liver_F = 0.18
    qf_kidney <- fixed(0.12)
    label("Fraction of cardiac output to kidney (unitless)") # Table S2 Q_Kidney_F = 0.12
    qf_wellp <- fixed(0.45)
    label("Fraction of cardiac output to well-perfused tissue (unitless)") # code Q_WellP_ = 0.57 - Q_Kidney_ = 0.45
    qf_fat <- fixed(0.07)
    label("Fraction of cardiac output to fat (unitless)") # Table S2 Q_Fat_F = 0.07
    qf_poorp <- fixed(0.18)
    label("Fraction of cardiac output to poorly-perfused tissue (unitless)") # code Q_PoorP_ = 0.25 - Q_Fat_ = 0.18
    fvol_kidney <- fixed(0.008)
    label("Kidney volume fraction of non-conceptus dam weight (unitless)") # code V_Kidney_ = 0.008
    fvol_fat <- fixed(0.07)
    label("Fat volume fraction of non-conceptus dam weight (unitless)") # code V_Fat_ = 0.07

    # =====================================================================
    # Linuron (parent) -- Table 1 and deposited code 'Parent compound'.
    # =====================================================================
    mw <- fixed(249.091)
    label("Linuron molecular weight (g/mol)") # code MW = 249.091 (Table 1 MW 249.09)
    kp_fat <- fixed(11.9)
    label("Linuron fat:plasma partition coefficient (unitless)") # Table 1 adipose 11.9; code P_Fat
    kp_slowly_perfused <- fixed(3.1)
    label("Linuron poorly-perfused (muscle):plasma partition coefficient (unitless)") # Table 1 'Slowly (muscle)' 3.10; code P_PoorP
    kp_rapidly_perfused <- fixed(4.3)
    label("Linuron well-perfused (heart):plasma partition coefficient (unitless)") # Table 1 'Rapidly (heart)' 4.30; code P_WellP
    kp_liver <- fixed(5.5)
    label("Linuron liver:plasma partition coefficient (unitless)") # Table 1 liver 5.50; code P_Liver
    kp_kidney <- fixed(5.1)
    label("Linuron kidney:plasma partition coefficient (unitless)") # Table 1 kidney 5.10; code P_Kidney
    kp_placenta <- fixed(4.3)
    label("Linuron placenta:plasma partition coefficient (unitless)") # code P_Placenta = 4.3 (equals well-perfused; see vignette Errata re the text's 'poorly perfused' claim)
    kp_fetus <- fixed(1)
    label("Linuron fetus:plasma partition coefficient; set to 1 (unitless)") # Methods 'for all simulations KpFetus was set to 1'; code P_Fetus = 1
    k_as <- fixed(0.5)
    label("Linuron portal GI absorption rate constant into liver (L/h)") # Table 1 KAS 0.5; code K_AS
    k_biliary <- fixed(0)
    label("Linuron biliary excretion rate constant (L/h)") # Table 1 '--'; code K_Biliary = 0
    k_feces <- fixed(0.08)
    label("Linuron fecal excretion rate constant from gut (L/h)") # Table 1 KFeces 0.08; code K_Feces
    k_urine <- fixed(0.05)
    label("Linuron urine excretion rate constant from kidney (L/h)") # Table 1 KUrine 0.05; code K_Urine
    k_metab <- fixed(1.0)
    label("Linuron hepatic metabolic rate constant to non-tracked metabolites (1/h)") # Table 1 KMetab total 1.0; code K_Metabolism

    # =====================================================================
    # Transplacental bidirectional transfer (Eq. 36; deposited code).
    # Unidentifiable; worst-case space 0.005-2 L/h with <=20% imbalance.
    # Packaged default = deposited code's uncommented balanced 2 L/h case.
    # =====================================================================
    k_trans1_yolk <- fixed(2.0)
    label("Yolk-sac placenta -> fetus transfer rate; active from GD6 (L/h)") # code K_Trans1_Yolk = 2.0 (active case); Eq. 36
    k_trans1_chorio <- fixed(2.0)
    label("Chorioallantoic placenta -> fetus transfer rate; active from GD12 (L/h)") # code K_Trans1_Chorio = 2.0 (active case); Eq. 36
    k_trans2 <- fixed(2.0)
    label("Fetus -> placenta transfer rate; both placentas (L/h)") # code K_Trans2 = 2.0 (balanced case); Eq. 36

    # =====================================================================
    # DPMU = M1 (1-(3,4-dichlorophenyl)-3-methoxyurea) -- Table 1, code 'M1'.
    # =====================================================================
    mw_m1 <- fixed(235.064)
    label("DPMU (M1) molecular weight (g/mol)") # code MW_M1 = 235.064 (Table 1 DPMU 235.1)
    kp_fat_m1 <- fixed(3.8)
    label("DPMU (M1) fat:plasma partition coefficient (unitless)") # Table 1 adipose 3.8; code P_Fat_M1
    kp_slowly_perfused_m1 <- fixed(3.1)
    label("DPMU (M1) poorly-perfused:plasma partition coefficient (unitless)") # Table 1 'Slowly' 3.10; code P_PoorP_M1
    kp_rapidly_perfused_m1 <- fixed(4.2)
    label("DPMU (M1) well-perfused:plasma partition coefficient (unitless)") # Table 1 'Rapidly' 4.20; code P_WellP_M1
    kp_liver_m1 <- fixed(5.3)
    label("DPMU (M1) liver:plasma partition coefficient (unitless)") # Table 1 liver 5.30; code P_Liver_M1
    kp_kidney_m1 <- fixed(4.9)
    label("DPMU (M1) kidney:plasma partition coefficient (unitless)") # Table 1 kidney 4.90; code P_Kidney_M1
    kp_placenta_m1 <- fixed(4.2)
    label("DPMU (M1) placenta:plasma partition coefficient (unitless)") # code P_Placenta_M1 = 4.2 (equals well-perfused)
    kp_fetus_m1 <- fixed(1)
    label("DPMU (M1) fetus:plasma partition coefficient; set to 1 (unitless)") # code P_Fetus_M1 = 1
    k_change_m1 <- fixed(0.22)
    label("Linuron -> DPMU (M1) hepatic conversion rate constant (1/h)") # Table 1 metabolite col 0.22; code K_Change_M1
    k_metab_m1 <- fixed(0.02)
    label("DPMU (M1) hepatic elimination rate constant (1/h)") # Table 1 DPMU KMetab 0.02; code K_Metabolism_M1
    k_urine_m1 <- fixed(0.05)
    label("DPMU (M1) urine excretion rate constant from kidney (L/h)") # Table 1 DPMU KUrine 0.05; code K_Urine_M1

    # =====================================================================
    # DPU = M2 (1-(3,4-dichlorophenyl)urea) -- Table 1, code 'M2'.
    # =====================================================================
    mw_m2 <- fixed(205.038)
    label("DPU (M2) molecular weight (g/mol)") # code MW_M2 = 205.038 (Table 1 DPU 205.04)
    kp_fat_m2 <- fixed(0.7)
    label("DPU (M2) fat:plasma partition coefficient (unitless)") # Table 1 adipose 0.7; code P_Fat_M2
    kp_slowly_perfused_m2 <- fixed(1.4)
    label("DPU (M2) poorly-perfused:plasma partition coefficient (unitless)") # Table 1 'Slowly' 1.40; code P_PoorP_M2
    kp_rapidly_perfused_m2 <- fixed(1.8)
    label("DPU (M2) well-perfused:plasma partition coefficient (unitless)") # Table 1 'Rapidly' 1.80; code P_WellP_M2
    kp_liver_m2 <- fixed(2.1)
    label("DPU (M2) liver:plasma partition coefficient (unitless)") # Table 1 liver 2.10; code P_Liver_M2
    kp_kidney_m2 <- fixed(2.0)
    label("DPU (M2) kidney:plasma partition coefficient (unitless)") # Table 1 kidney 2.00; code P_Kidney_M2
    kp_placenta_m2 <- fixed(1.8)
    label("DPU (M2) placenta:plasma partition coefficient (unitless)") # code P_Placenta_M2 = 1.8 (equals well-perfused)
    kp_fetus_m2 <- fixed(1)
    label("DPU (M2) fetus:plasma partition coefficient; set to 1 (unitless)") # code P_Fetus_M2 = 1
    k_change_m2 <- fixed(0.25)
    label("Linuron -> DPU (M2) hepatic conversion rate constant (1/h)") # Table 1 metabolite col 0.25; code K_Change_M2
    k_metab_m2 <- fixed(0)
    label("DPU (M2) hepatic elimination rate constant (1/h)") # Table 1 '--'; code K_Metabolism_M2 = 0.0
    k_urine_m2 <- fixed(0.05)
    label("DPU (M2) urine excretion rate constant from kidney (L/h)") # Table 1 DPU KUrine 0.05; code K_Urine_M2
  })

  model({
    # The rxode2 time variable is in hours; gestational day GD = time / 24.
    # Placental and fetal compartments activate progressively from GD6.
    gd <- time / 24
    zt <- 1e-30 # ZERO_TOLERANCE floor, mirrors the deposited code; keeps the
    # placental volumes strictly positive before activation.

    # ==================================================================
    # Maternal body weight and organ weights (kg), function of GD.
    # Eq. 34 (non-pregnant growth), Eq. 35 (fetus), Table S2 (organs,
    # conceptus). Products with indicator (gd > x) implement the code's
    # IF/THEN/ELSE; (gd - x) terms with non-integer exponents are first
    # floored at zero so a negative base never reaches the power.
    # ==================================================================
    bw_basic <- bw_gd0 + 0.002429 * gd # Eq. 34: non-pregnant dam body weight

    bw_liver_np <- 0.04 * bw_gd0 * (bw_basic / bw_gd0)^0.48 # Table S2 BW_Liver_NP
    gd_lv <- (gd > 6) * (gd - 6)
    bw_liver_p <- bw_liver_np * (1 + 0.0255 * gd_lv) # Table S2 BW_Liver_P (GD>6)

    bw_uterus_np <- 0.0022 * (bw_basic / bw_gd0)^0.48 # Table S2 BW_Uterus_NP
    gd_ut <- (gd > 3) * (gd - 3)
    bw_uterus_p <- bw_uterus_np * (1 + 0.077 * gd_ut^1.6) # Table S2 BW_Uterus_P (GD>3)

    bw_mam_np <- 0.01 * bw_gd0 * (bw_basic / bw_gd0)^1.2 # Table S2 BW_Mam_NP
    bw_mam_p <- bw_mam_np * (1 + 0.27 * gd) # Table S2 BW_Mam_P

    bw_fat_np <- 0.07 * bw_gd0 * (bw_basic / bw_gd0)^0.48 # Table S2 BW_Fat_NP (code BW_Carcass)
    bw_fat_p <- bw_fat_np * (1 + 0.0165 * gd) # Table S2 BW_Fat_P

    # Conceptus weights per single conceptus (kg); 1000^2 = 1e6 as printed.
    bw_fetus <- 5.092e-9 * exp(0.6413 * gd) # Eq. 35 (g) / 1000 -> kg
    gd_y <- (gd > 10) * (gd - 10)
    bw_yolk <- (gd > 6) * (gd <= 10) * (8 * (gd - 6) / 1e6) +
      (gd > 10) * (32 * exp(-0.23 * gd_y) / 1e6) + zt # Table S2 BW_YPla
    gd_c <- (gd > 10) * (gd - 10)
    bw_chorio <- (gd > 10) * (40 * (exp(0.28 * gd_c) - 1) / 1e6) + zt # Table S2 BW_CPla

    bw_conceptus <- bw_yolk + bw_chorio + bw_fetus
    bw_dam <- n_concepti * bw_conceptus + bw_basic +
      (bw_liver_p - bw_liver_np) + (bw_uterus_p - bw_uterus_np) +
      (bw_mam_p - bw_mam_np) + (bw_fat_p - bw_fat_np) # Table S2 BW_DAM

    # ==================================================================
    # Blood flows (L/h), function of GD. Table S2.
    # ==================================================================
    q_cardiac_np <- q_cardiac_gd0 * bw_gd0^0.74 * (bw_basic / bw_gd0)^0.7 # Table S2 Q_Cardiac_NP
    q_liver <- qf_liver * q_cardiac_np
    q_kidney <- qf_kidney * q_cardiac_np
    q_wellp <- qf_wellp * q_cardiac_np
    q_fat <- qf_fat * q_cardiac_np
    q_poorp <- qf_poorp * q_cardiac_np
    q_pla_yolk <- (gd > 6) * (gd <= 10) * (0.55 * (gd - 6) / 24) +
      (gd > 10) * (2.2 * exp(-0.23 * gd_y) / 24) # Table S2 Q_YPla
    gd_cf <- (gd > 12) * (gd - 12)
    q_pla_chorio <- (gd > 12) * ((0.1207 * gd_cf)^4.36 / 24) # Table S2 Q_CPla (GD>12)
    q_cardiac_preg <- n_concepti * (q_pla_yolk + q_pla_chorio) + q_cardiac_np # Table S2 Q_Cardiac_P

    # ==================================================================
    # Tissue volumes (L; density 1). Liver volume = liver weight; placenta
    # and fetal "volumes" are the per-conceptus weights. Table S2 / code.
    # ==================================================================
    nonconceptus <- bw_dam - n_concepti * bw_conceptus
    v_liver <- bw_liver_p
    vf_liver <- bw_liver_p / nonconceptus
    vf_wellp <- 0.1 - fvol_kidney - vf_liver # code V_WellP_ = 0.1 - V_Kidney_ - V_Liver_
    vf_poorp <- 0.9 - fvol_fat # code V_PoorP_ = 0.9 - V_Fat_
    v_kidney <- fvol_kidney * nonconceptus
    v_wellp <- vf_wellp * nonconceptus
    v_fat <- fvol_fat * nonconceptus
    v_poorp <- vf_poorp * nonconceptus
    v_pla_yolk <- bw_yolk
    v_pla_chorio <- bw_chorio

    # Placental-transfer activation (code TX6b = 6 for yolk, TX6a = 12 for
    # chorio) and the chorio concentration guard (code IF GD < 10 THEN 0).
    ktr_yolk <- (gd > 6) * k_trans1_yolk
    ktr_chorio <- (gd > 12) * k_trans1_chorio

    # ==================================================================
    # Linuron (parent): tissue and effluent-blood concentrations (mg/L).
    # ==================================================================
    c_fat <- fat / v_fat
    cv_fat <- c_fat / kp_fat
    c_poorp <- poorp / v_poorp
    cv_poorp <- c_poorp / kp_slowly_perfused
    c_wellp <- wellp / v_wellp
    cv_wellp <- c_wellp / kp_rapidly_perfused
    c_liver <- liver / v_liver
    cv_liver <- c_liver / kp_liver
    c_kidney <- kidney / v_kidney
    cv_kidney <- c_kidney / kp_kidney
    c_pla_yolk <- pla_yolk / v_pla_yolk
    cv_pla_yolk <- c_pla_yolk / kp_placenta
    c_pla_chorio <- (gd > 10) * pla_chorio / v_pla_chorio
    cv_pla_chorio <- c_pla_chorio / kp_placenta
    c_fet_yolk <- fet_yolk / bw_fetus
    cv_fet_yolk <- c_fet_yolk / kp_fetus
    c_fet_chorio <- fet_chorio / bw_fetus
    cv_fet_chorio <- c_fet_chorio / kp_fetus
    c_plasma <- (q_fat * cv_fat + q_wellp * cv_wellp + q_poorp * cv_poorp +
      q_kidney * cv_kidney + q_liver * cv_liver +
      n_concepti * q_pla_yolk * cv_pla_yolk +
      n_concepti * q_pla_chorio * cv_pla_chorio) / q_cardiac_preg # Eq. 1

    # ==================================================================
    # DPMU (M1): concentrations (mg/L).
    # ==================================================================
    c_fat_m1 <- fat_m1 / v_fat
    cv_fat_m1 <- c_fat_m1 / kp_fat_m1
    c_poorp_m1 <- poorp_m1 / v_poorp
    cv_poorp_m1 <- c_poorp_m1 / kp_slowly_perfused_m1
    c_wellp_m1 <- wellp_m1 / v_wellp
    cv_wellp_m1 <- c_wellp_m1 / kp_rapidly_perfused_m1
    c_liver_m1 <- liver_m1 / v_liver
    cv_liver_m1 <- c_liver_m1 / kp_liver_m1
    c_kidney_m1 <- kidney_m1 / v_kidney
    cv_kidney_m1 <- c_kidney_m1 / kp_kidney_m1
    c_pla_yolk_m1 <- pla_yolk_m1 / v_pla_yolk
    cv_pla_yolk_m1 <- c_pla_yolk_m1 / kp_placenta_m1
    c_pla_chorio_m1 <- (gd > 10) * pla_chorio_m1 / v_pla_chorio
    cv_pla_chorio_m1 <- c_pla_chorio_m1 / kp_placenta_m1
    c_fet_yolk_m1 <- fet_yolk_m1 / bw_fetus
    cv_fet_yolk_m1 <- c_fet_yolk_m1 / kp_fetus_m1
    c_fet_chorio_m1 <- fet_chorio_m1 / bw_fetus
    cv_fet_chorio_m1 <- c_fet_chorio_m1 / kp_fetus_m1
    c_plasma_m1 <- (q_fat * cv_fat_m1 + q_wellp * cv_wellp_m1 + q_poorp * cv_poorp_m1 +
      q_kidney * cv_kidney_m1 + q_liver * cv_liver_m1 +
      n_concepti * q_pla_yolk * cv_pla_yolk_m1 +
      n_concepti * q_pla_chorio * cv_pla_chorio_m1) / q_cardiac_preg

    # ==================================================================
    # DPU (M2): concentrations (mg/L).
    # ==================================================================
    c_fat_m2 <- fat_m2 / v_fat
    cv_fat_m2 <- c_fat_m2 / kp_fat_m2
    c_poorp_m2 <- poorp_m2 / v_poorp
    cv_poorp_m2 <- c_poorp_m2 / kp_slowly_perfused_m2
    c_wellp_m2 <- wellp_m2 / v_wellp
    cv_wellp_m2 <- c_wellp_m2 / kp_rapidly_perfused_m2
    c_liver_m2 <- liver_m2 / v_liver
    cv_liver_m2 <- c_liver_m2 / kp_liver_m2
    c_kidney_m2 <- kidney_m2 / v_kidney
    cv_kidney_m2 <- c_kidney_m2 / kp_kidney_m2
    c_pla_yolk_m2 <- pla_yolk_m2 / v_pla_yolk
    cv_pla_yolk_m2 <- c_pla_yolk_m2 / kp_placenta_m2
    c_pla_chorio_m2 <- (gd > 10) * pla_chorio_m2 / v_pla_chorio
    cv_pla_chorio_m2 <- c_pla_chorio_m2 / kp_placenta_m2
    c_fet_yolk_m2 <- fet_yolk_m2 / bw_fetus
    cv_fet_yolk_m2 <- c_fet_yolk_m2 / kp_fetus_m2
    c_fet_chorio_m2 <- fet_chorio_m2 / bw_fetus
    cv_fet_chorio_m2 <- c_fet_chorio_m2 / kp_fetus_m2
    c_plasma_m2 <- (q_fat * cv_fat_m2 + q_wellp * cv_wellp_m2 + q_poorp * cv_poorp_m2 +
      q_kidney * cv_kidney_m2 + q_liver * cv_liver_m2 +
      n_concepti * q_pla_yolk * cv_pla_yolk_m2 +
      n_concepti * q_pla_chorio * cv_pla_chorio_m2) / q_cardiac_preg

    # ==================================================================
    # Transfer and elimination rates (mg/h).
    # ==================================================================
    rate_portal <- k_as * gut # Eq. 7
    rate_feces <- k_feces * gut # Eq. 6
    rate_biliary <- k_biliary * cv_liver * v_liver # Eq. 8 (0 for linuron)
    rate_metab <- k_metab * cv_liver # Eq. 12
    rate_change_m1 <- k_change_m1 * cv_liver # parent -> M1
    rate_change_m2 <- k_change_m2 * cv_liver # parent -> M2
    rate_urine <- k_urine * cv_kidney # Eq. 16
    rate_yolk_fet <- ktr_yolk * cv_pla_yolk # Eq. 20
    rate_chorio_fet <- ktr_chorio * cv_pla_chorio # Eq. 24
    rate_fet_to_yolk <- k_trans2 * cv_fet_yolk # Eq. 28
    rate_fet_to_chorio <- k_trans2 * cv_fet_chorio # Eq. 32

    rate_metab_m1 <- k_metab_m1 * cv_liver_m1
    rate_urine_m1 <- k_urine_m1 * cv_kidney_m1
    rate_yolk_fet_m1 <- ktr_yolk * cv_pla_yolk_m1
    rate_chorio_fet_m1 <- ktr_chorio * cv_pla_chorio_m1
    rate_fet_to_yolk_m1 <- k_trans2 * cv_fet_yolk_m1
    rate_fet_to_chorio_m1 <- k_trans2 * cv_fet_chorio_m1

    rate_metab_m2 <- k_metab_m2 * cv_liver_m2
    rate_urine_m2 <- k_urine_m2 * cv_kidney_m2
    rate_yolk_fet_m2 <- ktr_yolk * cv_pla_yolk_m2
    rate_chorio_fet_m2 <- ktr_chorio * cv_pla_chorio_m2
    rate_fet_to_yolk_m2 <- k_trans2 * cv_fet_yolk_m2
    rate_fet_to_chorio_m2 <- k_trans2 * cv_fet_chorio_m2

    # ==================================================================
    # Linuron (parent) ODEs (Eq. 2, 5, 9, 13, 17, 21, 25, 29). Oral dose
    # enters gut via the event table.
    # ==================================================================
    d/dt(gut) <- -rate_feces - rate_portal + rate_biliary # Eq. 5
    d/dt(fat) <- bpr * q_fat * (c_plasma - cv_fat) # Eq. 2
    d/dt(poorp) <- bpr * q_poorp * (c_plasma - cv_poorp) # Eq. 2
    d/dt(wellp) <- bpr * q_wellp * (c_plasma - cv_wellp) # Eq. 2
    d/dt(liver) <- bpr * q_liver * (c_plasma - cv_liver) + rate_portal -
      rate_metab - rate_change_m1 - rate_change_m2 - rate_biliary # Eq. 9
    d/dt(kidney) <- bpr * q_kidney * (c_plasma - cv_kidney) - rate_urine # Eq. 13
    d/dt(pla_yolk) <- bpr * q_pla_yolk * (c_plasma - cv_pla_yolk) -
      rate_yolk_fet + rate_fet_to_yolk # Eq. 17
    d/dt(pla_chorio) <- bpr * q_pla_chorio * (c_plasma - cv_pla_chorio) -
      rate_chorio_fet + rate_fet_to_chorio # Eq. 21
    d/dt(fet_yolk) <- rate_yolk_fet - rate_fet_to_yolk # Eq. 25
    d/dt(fet_chorio) <- rate_chorio_fet - rate_fet_to_chorio # Eq. 29

    # ==================================================================
    # DPMU (M1) ODEs. Formed from parent in the liver via rate_change_m1.
    # ==================================================================
    d/dt(fat_m1) <- bpr * q_fat * (c_plasma_m1 - cv_fat_m1)
    d/dt(poorp_m1) <- bpr * q_poorp * (c_plasma_m1 - cv_poorp_m1)
    d/dt(wellp_m1) <- bpr * q_wellp * (c_plasma_m1 - cv_wellp_m1)
    d/dt(liver_m1) <- bpr * q_liver * (c_plasma_m1 - cv_liver_m1) +
      rate_change_m1 - rate_metab_m1
    d/dt(kidney_m1) <- bpr * q_kidney * (c_plasma_m1 - cv_kidney_m1) - rate_urine_m1
    d/dt(pla_yolk_m1) <- bpr * q_pla_yolk * (c_plasma_m1 - cv_pla_yolk_m1) -
      rate_yolk_fet_m1 + rate_fet_to_yolk_m1
    d/dt(pla_chorio_m1) <- bpr * q_pla_chorio * (c_plasma_m1 - cv_pla_chorio_m1) -
      rate_chorio_fet_m1 + rate_fet_to_chorio_m1
    d/dt(fet_yolk_m1) <- rate_yolk_fet_m1 - rate_fet_to_yolk_m1
    d/dt(fet_chorio_m1) <- rate_chorio_fet_m1 - rate_fet_to_chorio_m1

    # ==================================================================
    # DPU (M2) ODEs. Formed from parent in the liver via rate_change_m2.
    # ==================================================================
    d/dt(fat_m2) <- bpr * q_fat * (c_plasma_m2 - cv_fat_m2)
    d/dt(poorp_m2) <- bpr * q_poorp * (c_plasma_m2 - cv_poorp_m2)
    d/dt(wellp_m2) <- bpr * q_wellp * (c_plasma_m2 - cv_wellp_m2)
    d/dt(liver_m2) <- bpr * q_liver * (c_plasma_m2 - cv_liver_m2) +
      rate_change_m2 - rate_metab_m2
    d/dt(kidney_m2) <- bpr * q_kidney * (c_plasma_m2 - cv_kidney_m2) - rate_urine_m2
    d/dt(pla_yolk_m2) <- bpr * q_pla_yolk * (c_plasma_m2 - cv_pla_yolk_m2) -
      rate_yolk_fet_m2 + rate_fet_to_yolk_m2
    d/dt(pla_chorio_m2) <- bpr * q_pla_chorio * (c_plasma_m2 - cv_pla_chorio_m2) -
      rate_chorio_fet_m2 + rate_fet_to_chorio_m2
    d/dt(fet_yolk_m2) <- rate_yolk_fet_m2 - rate_fet_to_yolk_m2
    d/dt(fet_chorio_m2) <- rate_chorio_fet_m2 - rate_fet_to_chorio_m2

    # ==================================================================
    # Parent elimination/conversion integrators (for the mass balance).
    # ==================================================================
    d/dt(a_feces) <- rate_feces
    d/dt(a_urine) <- rate_urine
    d/dt(a_metab) <- rate_metab
    d/dt(a_change_m1) <- rate_change_m1
    d/dt(a_change_m2) <- rate_change_m2

    # ==================================================================
    # Output concentrations (umol/L = uM): maternal plasma and total fetus
    # (yolk-fed + chorio-fed pools). Eq. 33 for the fetal total.
    # ==================================================================
    cc <- 1000 * c_plasma / mw
    cc_m1 <- 1000 * c_plasma_m1 / mw_m1
    cc_m2 <- 1000 * c_plasma_m2 / mw_m2
    cfet <- 1000 * (c_fet_yolk + c_fet_chorio) / mw # Eq. 33
    cfet_m1 <- 1000 * (c_fet_yolk_m1 + c_fet_chorio_m1) / mw_m1
    cfet_m2 <- 1000 * (c_fet_yolk_m2 + c_fet_chorio_m2) / mw_m2

    # ==================================================================
    # Averaging-window integrals (Methods; code AUC blocks). Divide the end
    # value by the window length (72 h fetus GD15-18, 24 h maternal GD20-21)
    # to recover the paper's reported average concentrations.
    # ==================================================================
    win_fet <- (gd >= 15) * (gd <= 18)
    win_mat <- (gd >= 20) * (gd <= 21)
    d/dt(auc_fet) <- win_fet * cfet
    d/dt(auc_fet_m1) <- win_fet * cfet_m1
    d/dt(auc_fet_m2) <- win_fet * cfet_m2
    d/dt(auc_mat) <- win_mat * cc
    d/dt(auc_mat_m1) <- win_mat * cc_m1
    d/dt(auc_mat_m2) <- win_mat * cc_m2
    # No residual-error or IIV model: Scholze 2020 is a deterministic
    # generic gestational PBPK and reports neither.
  })
}
