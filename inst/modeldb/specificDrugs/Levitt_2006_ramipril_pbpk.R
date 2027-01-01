Levitt_2006_ramipril_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, flow-limited) for the ACE inhibitor ramipril",
    "(prodrug) and its active metabolite ramiprilat in human. Two",
    "coupled solutes over 11-13 physiological tissues (blood, liver,",
    "portal, muscle, kidney, brain, heart, lung, skin, tendon, other,",
    "adipose) sharing Levitt standard-human organ weights, water spaces",
    "and blood flows. Ramiprilat is an extracellular solute that",
    "undergoes non-equilibrium, time-dependent binding to two",
    "independent ACE sites (high-affinity C, lower-affinity N; eq.2-3)",
    "in plasma and every tissue, reversible albumin binding (eq.4), and",
    "renal clearance of the non-ACE-bound fraction (eq.8-9). Ramipril",
    "distributes in all body water, is taken up and metabolised",
    "intracellularly by liver (fraction FrL to ramiprilat) and kidney",
    "(100% to ramiprilat; eq.5-6), and is absorbed orally by a",
    "3-component gamma model (major ramipril, direct ramiprilat, slow",
    "component; eq.10-11). Total tissue ACE is ~68x blood ACE, which",
    "drives the long-lasting inhibition. Deterministic typical-value",
    "model (no IIV, no residual error); the default parameters are the",
    "11-subject averages (Tables 2-4), i.e. the paper's own average",
    "subject used for Figures 18-21. The whole-body mass balance was",
    "reconstructed from the PKQuest framework papers (Levitt 2002",
    "PMC126244, Levitt 2003 PMC194216) staged on disk, since the 2006",
    "supplement equations are MathType images; see the vignette.",
    sep = " "
  )
  reference <- paste(
    "Levitt DG, Schoemaker RC. Human physiologically based",
    "pharmacokinetic model for ACE inhibitors: ramipril and ramiprilat.",
    "BMC Clin Pharmacol. 2006;6:1. doi:10.1186/1472-6904-6-1. PMCID:",
    "PMC1373666. PMID: 16398929. Standard-human organ water,",
    "extracellular volumes and interstitial albumin ratios from Levitt",
    "DG, The pharmacokinetics of the interstitial space in humans, BMC",
    "Clin Pharmacol 2003;3:3 (PMC194216, Table 6); whole-body mass",
    "balance from Levitt DG, PKQuest: a general physiologically based",
    "pharmacokinetic model, BMC Clin Pharmacol 2002;2:5 (PMC126244). ACE",
    "binding constants from Deddish et al. 1996 (4 C, 300 mM NaCl).",
    sep = " "
  )
  vignette <- "Levitt_2006_ramipril"
  paper_specific_parameters <- c(
    "ACEplasma",
    "ARabs",
    "amt_absorbed_major_ramipril",
    "Aslow",
    "Clint_K",
    "Clint_L",
    "Cl_unbound",
    "f_ramiprilat_formation_liver",
    "PsRtK",
    "PsRtL",
    "RENAL",
    "shape_gamma_absorption",
    "aceScale",
    "t_gamma_absorption"
  )
  units <- list(
    time = "min",
    dosing = "nmol (IV ramiprilat/ramipril into blood; oral ramipril into the oral timing marker; 2.5 mg ramipril = 6010 nmol)",
    concentration = "nmol/L (= nM)"
  )
  covariateData <- NULL
  population <- list(
    species = "human",
    n_subjects = 11L,
    disease_state = "healthy",
    age_range = "19-28 years",
    weight_median = "76.25 kg (mean); 70 kg standard-human PBPK scaffold",
    sex = "male",
    dose_range = "2.5 mg oral ramipril; ~2.5 mg (2.59-2.97) IV ramipril; ~2.5 mg (2.59-3.19) IV ramiprilat, each a 1-min infusion (van Griensven 3-way crossover)",
    notes = "Deterministic PBPK fitted subject-by-subject by trial-and-error to van Griensven et al. Only 11 of 12 subjects analysed (no oral data for subject 2). Default ini() = 11-subject averages of the adjustable parameters (Tables 2-4)."
  )
  dosing <- c("Af_blood", "Dt_blood", "oral") # IV ramiprilat; IV ramipril; oral timing marker
  compartmentData <- list(
    Af_blood = list(
      analyte = "Free + albumin-bound ramiprilat in blood extracellular water",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    AcC_blood = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in blood",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    AcN_blood = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in blood",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    Af_liver = list(
      analyte = "Free + albumin-bound ramiprilat in liver extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_liver = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in liver",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_liver = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in liver",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_portal = list(
      analyte = "Free + albumin-bound ramiprilat in portal extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_portal = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in portal",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_portal = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in portal",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_muscle = list(
      analyte = "Free + albumin-bound ramiprilat in muscle extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_muscle = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in muscle",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_muscle = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in muscle",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_kidney = list(
      analyte = "Free + albumin-bound ramiprilat in kidney extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_kidney = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in kidney",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_kidney = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in kidney",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_heart = list(
      analyte = "Free + albumin-bound ramiprilat in heart extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_heart = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in heart",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_heart = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in heart",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_lung = list(
      analyte = "Free + albumin-bound ramiprilat in lung extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_lung = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in lung",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_lung = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in lung",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_skin = list(
      analyte = "Free + albumin-bound ramiprilat in skin extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_skin = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in skin",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_skin = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in skin",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_tendon = list(
      analyte = "Free + albumin-bound ramiprilat in tendon extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_tendon = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in tendon",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_tendon = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in tendon",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_other = list(
      analyte = "Free + albumin-bound ramiprilat in other extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_other = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in other",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_other = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in other",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Af_adipose = list(
      analyte = "Free + albumin-bound ramiprilat in adipose extracellular water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcC_adipose = list(
      analyte = "Ramiprilat bound to the C (high-affinity) ACE site in adipose",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    AcN_adipose = list(
      analyte = "Ramiprilat bound to the N (low-affinity) ACE site in adipose",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    RicL = list(
      analyte = "Intracellular ramiprilat in liver (formed from ramipril, eq.6)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    RicK = list(
      analyte = "Intracellular ramiprilat in kidney (formed from ramipril, eq.6)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_blood = list(
      analyte = "Ramipril (prodrug) in blood total body water",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    Dt_liver = list(
      analyte = "Ramipril (prodrug) in liver total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_portal = list(
      analyte = "Ramipril (prodrug) in portal total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_muscle = list(
      analyte = "Ramipril (prodrug) in muscle total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_kidney = list(
      analyte = "Ramipril (prodrug) in kidney total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_brain = list(
      analyte = "Ramipril (prodrug) in brain total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_heart = list(
      analyte = "Ramipril (prodrug) in heart total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_lung = list(
      analyte = "Ramipril (prodrug) in lung total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_skin = list(
      analyte = "Ramipril (prodrug) in skin total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_tendon = list(
      analyte = "Ramipril (prodrug) in tendon total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_other = list(
      analyte = "Ramipril (prodrug) in other total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Dt_adipose = list(
      analyte = "Ramipril (prodrug) in adipose total body water",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    oral = list(
      analyte = "Oral dose timing marker for the gamma absorption (eq.10); carries no mass",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    )
  )
  paper_specific_compartments <- c(
    "Af_blood",
    "AcC_blood",
    "AcN_blood",
    "Af_liver",
    "AcC_liver",
    "AcN_liver",
    "Af_portal",
    "AcC_portal",
    "AcN_portal",
    "Af_muscle",
    "AcC_muscle",
    "AcN_muscle",
    "Af_kidney",
    "AcC_kidney",
    "AcN_kidney",
    "Af_heart",
    "AcC_heart",
    "AcN_heart",
    "Af_lung",
    "AcC_lung",
    "AcN_lung",
    "Af_skin",
    "AcC_skin",
    "AcN_skin",
    "Af_tendon",
    "AcC_tendon",
    "AcN_tendon",
    "Af_other",
    "AcC_other",
    "AcN_other",
    "Af_adipose",
    "AcC_adipose",
    "AcN_adipose",
    "RicL",
    "RicK",
    "Dt_blood",
    "Dt_liver",
    "Dt_portal",
    "Dt_muscle",
    "Dt_kidney",
    "Dt_brain",
    "Dt_heart",
    "Dt_lung",
    "Dt_skin",
    "Dt_tendon",
    "Dt_other",
    "Dt_adipose",
    "oral"
  )
  ini({
    # All parameters are FIXED: Levitt 2006 is a deterministic typical-value
    # PBPK fitted subject-by-subject by trial and error (no popPK estimation,
    # no IIV, no residual error). The default set is the 11-subject average of
    # the adjustable parameters (Tables 2-4), i.e. the paper's own "average
    # subject" used for Figures 18-21.
    Cl_unbound <- fixed(0.46)
    label("Intrinsic unbound renal clearance of ramiprilat (L/min)") # Table 2 Ave; eq.8-9
    ACEplasma <- fixed(1.81)
    label("Plasma ACE concentration, also sets tissue ACE via the tiss/plasma ratio (nM)") # Table 2 Ave
    PsRtL <- fixed(0.011)
    label("Liver ramiprilat cell-membrane permeability coefficient (1/min)") # Table 2 Ave; eq.5
    PsRtK <- fixed(0.00086)
    label("Kidney ramiprilat cell-membrane permeability coefficient (1/min)") # Table 2 Ave; eq.5
    Clint_L <- fixed(3.62)
    label("Intrinsic liver clearance of ramipril (L/min)") # Table 3 Ave; eq.6
    Clint_K <- fixed(1.06)
    label("Intrinsic kidney clearance of ramipril (L/min)") # Table 3 Ave; eq.6
    f_ramiprilat_formation_liver <- fixed(0.25)
    label("Fraction of liver ramipril metabolism converted to systemic ramiprilat (fraction)") # Table 3 Ave
    amt_absorbed_major_ramipril <- fixed(1745)
    label("Oral ramipril major-component absorbed amount for the 2.5 mg dose (nmol)") # Table 4 Ave A; eq.10
    t_gamma_absorption <- fixed(55.1)
    label("Oral absorption gamma time constant T (min)") # Table 4 Ave; eq.10
    shape_gamma_absorption <- fixed(4.4)
    label("Oral absorption gamma shape a (unitless)") # Table 4 Ave; eq.10
    ARabs <- fixed(130)
    label("Direct intestinal ramiprilat absorbed amount for the 2.5 mg dose (nmol)") # Table 4 Ave AR
    Aslow <- fixed(0)
    label("Slow oral ramipril absorbed amount, 0 in the average subject (nmol)") # eq.11; Fig 18-21 assume 0
    fu_plasma_ramiprilat <- fixed(0.44)
    label("Fraction of ramiprilat free, not albumin-bound, in plasma (fraction)") # 56% bound, eq.4 / Eckert 1984
    kd_ramiprilat_ace_n_site <- fixed(0.276)
    label("N-site ramiprilat dissociation equilibrium constant (nM)") # Deddish 1996, 4 C / 300 mM NaCl; eq.2
    kd_ramiprilat_ace_c_site <- fixed(0.039)
    label("C-site ramiprilat dissociation equilibrium constant (nM)") # Deddish 1996; eq.2
    koff_ramiprilat_ace_n_site <- fixed(0.0234)
    label("N-site ramiprilat unbinding rate k-N (1/min)") # Deddish 1996; eq.2
    koff_ramiprilat_ace_c_site <- fixed(0.00168)
    label("C-site ramiprilat unbinding rate k-C (1/min)") # Deddish 1996; eq.2
    RENAL <- fixed(1)
    label("Renal function multiplier on ramiprilat clearance, 1 = normal and 0.5/0.25 reduce it (unitless)") # Fig 21
    aceScale <- fixed(2.42483)
    label("Tissue-ACE sink scale imposing total tissue ACE = 68x blood, essential per Results (unitless)") # see Errata
  })
  model({
    # fraction-free in each compartment's water for ramiprilat (albumin
    # binding, eq.4). B*Pi_plasma = 0.56/0.44 = 1.2727 (56% bound in
    # plasma, supplement I / Eckert 1984); tissue B*Pi = 1.2727 * KA with
    # KA the interstitial/plasma albumin ratio (Levitt 2003 Table 6).
    # fw = 1/(1 + 1.2727*KA).
    kNon <- koff_ramiprilat_ace_n_site / kd_ramiprilat_ace_n_site # eq.2  k_N = k-N / K_N  (1/(nM*min))
    kCon <- koff_ramiprilat_ace_c_site / kd_ramiprilat_ace_c_site # eq.2  k_C = k-C / K_C
    doseRef <- 6010 # nmol in the 2.5 mg oral reference dose; absorption
    #   amounts A/AR (Table 4) scale with podo(oral)/doseRef (dose prop.)

    # ===== Ramiprilat (active): free conc, ACE complexes, binding =====
    fw_blood <- 0.440005 # 1/(1+1.2727*1) albumin free-fraction, KA Levitt2003 T6
    fw_liver <- 0.611116 # 1/(1+1.2727*0.5) albumin free-fraction, KA Levitt2003 T6
    fw_portal <- 0.691828 # 1/(1+1.2727*0.35) albumin free-fraction, KA Levitt2003 T6
    fw_muscle <- 0.611116 # 1/(1+1.2727*0.5) albumin free-fraction, KA Levitt2003 T6
    fw_kidney <- 0.691828 # 1/(1+1.2727*0.35) albumin free-fraction, KA Levitt2003 T6
    fw_heart <- 0.611116 # 1/(1+1.2727*0.5) albumin free-fraction, KA Levitt2003 T6
    fw_lung <- 0.691828 # 1/(1+1.2727*0.35) albumin free-fraction, KA Levitt2003 T6
    fw_skin <- 0.758625 # 1/(1+1.2727*0.25) albumin free-fraction, KA Levitt2003 T6
    fw_tendon <- 0.758625 # 1/(1+1.2727*0.25) albumin free-fraction, KA Levitt2003 T6
    fw_other <- 0.758625 # 1/(1+1.2727*0.25) albumin free-fraction, KA Levitt2003 T6
    fw_adipose <- 0.691828 # 1/(1+1.2727*0.35) albumin free-fraction, KA Levitt2003 T6

    cRt_blood <- Af_blood * fw_blood / 2.68345 # free ramiprilat conc (nM); ECw=2.68345 L (T1)
    sC_blood <- AcC_blood / 2.68345 # C-site complex conc (nM)
    sN_blood <- AcN_blood / 2.68345 # N-site complex conc (nM)
    EtC_blood <- ACEplasma * 1 # plasma ACE conc (nM); binding + inhibition output
    cRt_liver <- Af_liver * fw_liver / 0.2898 # free ramiprilat conc (nM); ECw=0.2898 L (T1)
    sC_liver <- AcC_liver / 0.2898 # C-site complex conc (nM)
    sN_liver <- AcN_liver / 0.2898 # N-site complex conc (nM)
    EtC_liver <- ACEplasma * 1.37 * aceScale # tissue ACE conc (nM); tiss/plasma 1.37 (T1) x sink scale
    cRt_portal <- Af_portal * fw_portal / 0.351 # free ramiprilat conc (nM); ECw=0.351 L (T1)
    sC_portal <- AcC_portal / 0.351 # C-site complex conc (nM)
    sN_portal <- AcN_portal / 0.351 # N-site complex conc (nM)
    EtC_portal <- ACEplasma * 2 * aceScale # tissue ACE conc (nM); tiss/plasma 2 (T1) x sink scale
    cRt_muscle <- Af_muscle * fw_muscle / 3.042 # free ramiprilat conc (nM); ECw=3.042 L (T1)
    sC_muscle <- AcC_muscle / 3.042 # C-site complex conc (nM)
    sN_muscle <- AcN_muscle / 3.042 # N-site complex conc (nM)
    EtC_muscle <- ACEplasma * 1 * aceScale # tissue ACE conc (nM); tiss/plasma 1 (T1) x sink scale
    cRt_kidney <- Af_kidney * fw_kidney / 0.04092 # free ramiprilat conc (nM); ECw=0.04092 L (T1)
    sC_kidney <- AcC_kidney / 0.04092 # C-site complex conc (nM)
    sN_kidney <- AcN_kidney / 0.04092 # N-site complex conc (nM)
    EtC_kidney <- ACEplasma * 5.62 * aceScale # tissue ACE conc (nM); tiss/plasma 5.62 (T1) x sink scale
    cRt_heart <- Af_heart * fw_heart / 0.066 # free ramiprilat conc (nM); ECw=0.066 L (T1)
    sC_heart <- AcC_heart / 0.066 # C-site complex conc (nM)
    sN_heart <- AcN_heart / 0.066 # N-site complex conc (nM)
    EtC_heart <- ACEplasma * 1.7 * aceScale # tissue ACE conc (nM); tiss/plasma 1.7 (T1) x sink scale
    cRt_lung <- Af_lung * fw_lung / 0.08576 # free ramiprilat conc (nM); ECw=0.08576 L (T1)
    sC_lung <- AcC_lung / 0.08576 # C-site complex conc (nM)
    sN_lung <- AcN_lung / 0.08576 # N-site complex conc (nM)
    EtC_lung <- ACEplasma * 34 * aceScale # tissue ACE conc (nM); tiss/plasma 34 (T1) x sink scale
    cRt_skin <- Af_skin * fw_skin / 1.092 # free ramiprilat conc (nM); ECw=1.092 L (T1)
    sC_skin <- AcC_skin / 1.092 # C-site complex conc (nM)
    sN_skin <- AcN_skin / 1.092 # N-site complex conc (nM)
    EtC_skin <- ACEplasma * 3.51 * aceScale # tissue ACE conc (nM); tiss/plasma 3.51 (T1) x sink scale
    cRt_tendon <- Af_tendon * fw_tendon / 2.55 # free ramiprilat conc (nM); ECw=2.55 L (T1)
    sC_tendon <- AcC_tendon / 2.55 # C-site complex conc (nM)
    sN_tendon <- AcN_tendon / 2.55 # N-site complex conc (nM)
    EtC_tendon <- ACEplasma * 7.23 * aceScale # tissue ACE conc (nM); tiss/plasma 7.23 (T1) x sink scale
    cRt_other <- Af_other * fw_other / 3.75632 # free ramiprilat conc (nM); ECw=3.75632 L (T1)
    sC_other <- AcC_other / 3.75632 # C-site complex conc (nM)
    sN_other <- AcN_other / 3.75632 # N-site complex conc (nM)
    EtC_other <- ACEplasma * 5.79 * aceScale # tissue ACE conc (nM); tiss/plasma 5.79 (T1) x sink scale
    cRt_adipose <- Af_adipose * fw_adipose / 3.5 # free ramiprilat conc (nM); ECw=3.5 L (T1)
    sC_adipose <- AcC_adipose / 3.5 # C-site complex conc (nM)
    sN_adipose <- AcN_adipose / 3.5 # N-site complex conc (nM)
    EtC_adipose <- ACEplasma * 6.81 * aceScale # tissue ACE conc (nM); tiss/plasma 6.81 (T1) x sink scale

    rC_blood <- 2.68345 * (kCon*cRt_blood*(EtC_blood - sC_blood) - koff_ramiprilat_ace_c_site*sC_blood) # eq.3 C-site binding (nmol/min)
    rN_blood <- 2.68345 * (kNon*cRt_blood*(EtC_blood - sN_blood) - koff_ramiprilat_ace_n_site*sN_blood) # eq.3 N-site binding
    rC_liver <- 0.2898 * (kCon*cRt_liver*(EtC_liver - sC_liver) - koff_ramiprilat_ace_c_site*sC_liver) # eq.3 C-site binding (nmol/min)
    rN_liver <- 0.2898 * (kNon*cRt_liver*(EtC_liver - sN_liver) - koff_ramiprilat_ace_n_site*sN_liver) # eq.3 N-site binding
    rC_portal <- 0.351 * (kCon*cRt_portal*(EtC_portal - sC_portal) - koff_ramiprilat_ace_c_site*sC_portal) # eq.3 C-site binding (nmol/min)
    rN_portal <- 0.351 * (kNon*cRt_portal*(EtC_portal - sN_portal) - koff_ramiprilat_ace_n_site*sN_portal) # eq.3 N-site binding
    rC_muscle <- 3.042 * (kCon*cRt_muscle*(EtC_muscle - sC_muscle) - koff_ramiprilat_ace_c_site*sC_muscle) # eq.3 C-site binding (nmol/min)
    rN_muscle <- 3.042 * (kNon*cRt_muscle*(EtC_muscle - sN_muscle) - koff_ramiprilat_ace_n_site*sN_muscle) # eq.3 N-site binding
    rC_kidney <- 0.04092 * (kCon*cRt_kidney*(EtC_kidney - sC_kidney) - koff_ramiprilat_ace_c_site*sC_kidney) # eq.3 C-site binding (nmol/min)
    rN_kidney <- 0.04092 * (kNon*cRt_kidney*(EtC_kidney - sN_kidney) - koff_ramiprilat_ace_n_site*sN_kidney) # eq.3 N-site binding
    rC_heart <- 0.066 * (kCon*cRt_heart*(EtC_heart - sC_heart) - koff_ramiprilat_ace_c_site*sC_heart) # eq.3 C-site binding (nmol/min)
    rN_heart <- 0.066 * (kNon*cRt_heart*(EtC_heart - sN_heart) - koff_ramiprilat_ace_n_site*sN_heart) # eq.3 N-site binding
    rC_lung <- 0.08576 * (kCon*cRt_lung*(EtC_lung - sC_lung) - koff_ramiprilat_ace_c_site*sC_lung) # eq.3 C-site binding (nmol/min)
    rN_lung <- 0.08576 * (kNon*cRt_lung*(EtC_lung - sN_lung) - koff_ramiprilat_ace_n_site*sN_lung) # eq.3 N-site binding
    rC_skin <- 1.092 * (kCon*cRt_skin*(EtC_skin - sC_skin) - koff_ramiprilat_ace_c_site*sC_skin) # eq.3 C-site binding (nmol/min)
    rN_skin <- 1.092 * (kNon*cRt_skin*(EtC_skin - sN_skin) - koff_ramiprilat_ace_n_site*sN_skin) # eq.3 N-site binding
    rC_tendon <- 2.55 * (kCon*cRt_tendon*(EtC_tendon - sC_tendon) - koff_ramiprilat_ace_c_site*sC_tendon) # eq.3 C-site binding (nmol/min)
    rN_tendon <- 2.55 * (kNon*cRt_tendon*(EtC_tendon - sN_tendon) - koff_ramiprilat_ace_n_site*sN_tendon) # eq.3 N-site binding
    rC_other <- 3.75632 * (kCon*cRt_other*(EtC_other - sC_other) - koff_ramiprilat_ace_c_site*sC_other) # eq.3 C-site binding (nmol/min)
    rN_other <- 3.75632 * (kNon*cRt_other*(EtC_other - sN_other) - koff_ramiprilat_ace_n_site*sN_other) # eq.3 N-site binding
    rC_adipose <- 3.5 * (kCon*cRt_adipose*(EtC_adipose - sC_adipose) - koff_ramiprilat_ace_c_site*sC_adipose) # eq.3 C-site binding (nmol/min)
    rN_adipose <- 3.5 * (kNon*cRt_adipose*(EtC_adipose - sN_adipose) - koff_ramiprilat_ace_n_site*sN_adipose) # eq.3 N-site binding

    # ===== Ramipril (prodrug): all-body-water distribution =====
    # fast EC<->IC equilibrium limit (eq.5 Ps standard..infinite gives
    # equal fits, Results); tissue free conc = amount / effective water
    # Veff = ECw + ICw/fu_cell, ICw = TOTw - ECw (Levitt 2003 T6).
    Veff_blood <- 4.51 # whole-blood water (Levitt 2003 T6); ramipril fw=1
    Veff_liver <- 9.9918 # ECw 0.2898 + ICw 0.9702 / fu_cell 0.1 (T1/T6)
    Veff_portal <- 1.989 # ECw 0.351 + ICw 0.819 / fu_cell 0.5 (T1/T6)
    Veff_muscle <- 37.518 # ECw 3.042 + ICw 17.238 / fu_cell 0.5 (T1/T6)
    Veff_kidney <- 20.74892 # ECw 0.04092 + ICw 0.20708 / fu_cell 0.01 (T1/T6)
    Veff_brain <- 2.24 # ECw 0 + ICw 1.12 / fu_cell 0.5 (T1/T6)
    Veff_heart <- 0.462 # ECw 0.066 + ICw 0.198 / fu_cell 0.5 (T1/T6)
    Veff_lung <- 0.77024 # ECw 0.08576 + ICw 0.34224 / fu_cell 0.5 (T1/T6)
    Veff_skin <- 2.548 # ECw 1.092 + ICw 0.728 / fu_cell 0.5 (T1/T6)
    Veff_tendon <- 2.55 # ECw 2.55 + ICw 0 / fu_cell 0.5 (T1/T6)
    Veff_other <- 5.63368 # ECw 3.75632 + ICw 0.93868 / fu_cell 0.5 (T1/T6)
    Veff_adipose <- 3.5 # ECw 3.5 + ICw 0 / fu_cell 0.5 (T1/T6)

    cRp_blood <- Dt_blood / Veff_blood # free ramipril conc (nM)
    cRp_liver <- Dt_liver / Veff_liver # free ramipril conc (nM)
    cRp_portal <- Dt_portal / Veff_portal # free ramipril conc (nM)
    cRp_muscle <- Dt_muscle / Veff_muscle # free ramipril conc (nM)
    cRp_kidney <- Dt_kidney / Veff_kidney # free ramipril conc (nM)
    cRp_brain <- Dt_brain / Veff_brain # free ramipril conc (nM)
    cRp_heart <- Dt_heart / Veff_heart # free ramipril conc (nM)
    cRp_lung <- Dt_lung / Veff_lung # free ramipril conc (nM)
    cRp_skin <- Dt_skin / Veff_skin # free ramipril conc (nM)
    cRp_tendon <- Dt_tendon / Veff_tendon # free ramipril conc (nM)
    cRp_other <- Dt_other / Veff_other # free ramipril conc (nM)
    cRp_adipose <- Dt_adipose / Veff_adipose # free ramipril conc (nM)

    # ===== Oral ramipril absorption: 3-parameter gamma (eq.10) =====
    bgam <- shape_gamma_absorption / t_gamma_absorption # b = a/T
    # tad()/podo() are NA until the oral marker is dosed; make IV-only
    # arms (no oral dose) contribute exactly zero rather than NaN.
    tadRaw <- tad(oral)
    tad0 <- ifelse(is.na(tadRaw), 0.0, tadRaw)
    pdoRaw <- podo(oral)
    pdo0 <- ifelse(is.na(pdoRaw), 0.0, pdoRaw)
    gshape <- (tad0 > 0) * exp((shape_gamma_absorption-1)*log(tad0 + (tad0<=0)) - bgam*tad0 + shape_gamma_absorption*log(bgam) - lgamma(shape_gamma_absorption))
    doseScale <- pdo0 / doseRef
    inMajor <- amt_absorbed_major_ramipril  * doseScale * gshape # major ramipril -> portal (eq.10)
    inDirect <- ARabs * doseScale * gshape # direct ramiprilat -> portal (Table 4 AR)
    inSlow <- Aslow * doseScale * (tad0 > 200) * (tad0 < 3000) / (3000 - 200) # eq.11

    # ===== Liver/kidney intracellular ramiprilat (eq.5 transport, eq.6 formation) =====
    icw_liver <- 0.9702 # intracellular water L (TOTw 1.26 - ECw 0.2898)
    Rp_liver_ic_unbound <- RicL * 1 / 0.9702 # IC ramiprilat free conc; fu_cell 1 (T1)
    flux_liver <- PsRtL * (RicL*1 - 0.9702*cRt_liver) # eq.5 IC->EC (nmol/min)
    icw_kidney <- 0.20708 # intracellular water L (TOTw 0.248 - ECw 0.04092)
    Rp_kidney_ic_unbound <- RicK * 10 / 0.20708 # IC ramiprilat free conc; fu_cell 10 (T1)
    flux_kidney <- PsRtK * (RicK*10 - 0.20708*cRt_kidney) # eq.5 IC->EC (nmol/min)

    # ================= RAMIPRILAT ODEs =================
    d/dt(AcC_blood) <- rC_blood
    d/dt(AcN_blood) <- rN_blood
    d/dt(AcC_liver) <- rC_liver
    d/dt(AcN_liver) <- rN_liver
    d/dt(AcC_portal) <- rC_portal
    d/dt(AcN_portal) <- rN_portal
    d/dt(AcC_muscle) <- rC_muscle
    d/dt(AcN_muscle) <- rN_muscle
    d/dt(AcC_kidney) <- rC_kidney
    d/dt(AcN_kidney) <- rN_kidney
    d/dt(AcC_heart) <- rC_heart
    d/dt(AcN_heart) <- rN_heart
    d/dt(AcC_lung) <- rC_lung
    d/dt(AcN_lung) <- rN_lung
    d/dt(AcC_skin) <- rC_skin
    d/dt(AcN_skin) <- rN_skin
    d/dt(AcC_tendon) <- rC_tendon
    d/dt(AcN_tendon) <- rN_tendon
    d/dt(AcC_other) <- rC_other
    d/dt(AcN_other) <- rN_other
    d/dt(AcC_adipose) <- rC_adipose
    d/dt(AcN_adipose) <- rN_adipose

    d/dt(Af_blood) <- (1.575*cRt_liver + 0.585*cRt_muscle + 1.24*cRt_kidney + 0.264*cRt_heart + 5.6184*cRt_lung + 0.26*cRt_skin + 0.03*cRt_tendon + 0.1104*cRt_other + 0.7385*cRt_adipose - 10.4213*cRt_blood)/fu_plasma_ramiprilat - rC_blood - rN_blood - Cl_unbound*RENAL*cRt_blood
    d/dt(Af_liver) <- (0.45*cRt_blood + 1.125*cRt_portal - 1.575*cRt_liver)/fu_plasma_ramiprilat - rC_liver - rN_liver + flux_liver
    d/dt(Af_portal) <- (1.125*cRt_blood - 1.125*cRt_portal)/fu_plasma_ramiprilat - rC_portal - rN_portal + inDirect
    d/dt(Af_kidney) <- (1.24*(cRt_blood - cRt_kidney))/fu_plasma_ramiprilat - rC_kidney - rN_kidney + flux_kidney
    d/dt(Af_muscle) <- (0.585*(cRt_blood - cRt_muscle))/fu_plasma_ramiprilat - rC_muscle - rN_muscle
    d/dt(Af_heart) <- (0.264*(cRt_blood - cRt_heart))/fu_plasma_ramiprilat - rC_heart - rN_heart
    d/dt(Af_lung) <- (5.6184*(cRt_blood - cRt_lung))/fu_plasma_ramiprilat - rC_lung - rN_lung
    d/dt(Af_skin) <- (0.26*(cRt_blood - cRt_skin))/fu_plasma_ramiprilat - rC_skin - rN_skin
    d/dt(Af_tendon) <- (0.03*(cRt_blood - cRt_tendon))/fu_plasma_ramiprilat - rC_tendon - rN_tendon
    d/dt(Af_other) <- (0.1104*(cRt_blood - cRt_other))/fu_plasma_ramiprilat - rC_other - rN_other
    d/dt(Af_adipose) <- (0.7385*(cRt_blood - cRt_adipose))/fu_plasma_ramiprilat - rC_adipose - rN_adipose

    d/dt(RicL) <- Clint_L*f_ramiprilat_formation_liver*cRp_liver - flux_liver # eq.6 liver formation
    d/dt(RicK) <- Clint_K*cRp_kidney - flux_kidney # eq.6 kidney (100% to ramiprilat)

    # ================= RAMIPRIL ODEs =================
    d/dt(Dt_blood) <- 1.575*cRp_liver + 0.585*cRp_muscle + 1.24*cRp_kidney + 0.784*cRp_brain + 0.264*cRp_heart + 5.6184*cRp_lung + 0.26*cRp_skin + 0.03*cRp_tendon + 0.1104*cRp_other + 0.7385*cRp_adipose - 11.2053*cRp_blood
    d/dt(Dt_liver) <- 0.45*cRp_blood + 1.125*cRp_portal - 1.575*cRp_liver - Clint_L*cRp_liver
    d/dt(Dt_portal) <- 1.125*(cRp_blood - cRp_portal) + inMajor + inSlow
    d/dt(Dt_kidney) <- 1.24*(cRp_blood - cRp_kidney) - Clint_K*cRp_kidney
    d/dt(Dt_muscle) <- 0.585*(cRp_blood - cRp_muscle)
    d/dt(Dt_brain) <- 0.784*(cRp_blood - cRp_brain)
    d/dt(Dt_heart) <- 0.264*(cRp_blood - cRp_heart)
    d/dt(Dt_lung) <- 5.6184*(cRp_blood - cRp_lung)
    d/dt(Dt_skin) <- 0.26*(cRp_blood - cRp_skin)
    d/dt(Dt_tendon) <- 0.03*(cRp_blood - cRp_tendon)
    d/dt(Dt_other) <- 0.1104*(cRp_blood - cRp_other)
    d/dt(Dt_adipose) <- 0.7385*(cRp_blood - cRp_adipose)
    d/dt(oral) <- 0 # timing marker for the oral gamma (tad/podo); no mass

    # ================= Observations =================
    ecwBlood <- 2.68345 # plasma (extracellular) water, L (Levitt 2006 Table 1)
    Cc <- (Af_blood + AcC_blood + AcN_blood) / ecwBlood # total plasma ramiprilat (nM)
    ramipril <- Dt_blood / Veff_blood # plasma ramipril (nM); whole-blood water
    fInhC <- AcC_blood / (ecwBlood * ACEplasma) # fraction plasma C sites inhibited
    fInhN <- AcN_blood / (ecwBlood * ACEplasma) # fraction plasma N sites inhibited
  })
}
