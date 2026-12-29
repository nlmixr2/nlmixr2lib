Lehmann_2023_retrorsine_rat_pbtk <- function() {
  description <- paste(
    "Preclinical (rat). PBTK (whole-body, 13 anatomical compartments)",
    "model of the hepatotoxic pyrrolizidine alkaloid RETRORSINE in the",
    "rat. A generic perfusion-limited body (venous and arterial blood,",
    "lung, adipose, bone, brain, gut, heart, kidney, muscle, skin,",
    "spleen) feeds a liver described by the extended clearance model:",
    "the liver is split into a lumped vascular/interstitial space and a",
    "cellular space, with active uptake, passive diffusion, biliary",
    "excretion and saturable (Michaelis-Menten) metabolism. Oxidation to",
    "the reactive dehydroretrorsine (DHR) is captured as first-order",
    "formation of three measurable surrogates (DHR:GSH glutathione",
    "conjugates, DHR:PROT protein adducts, DHR:DNA DNA adducts) that",
    "deplete with time-varying rate laws. Dosing is intraperitoneal,",
    "intravenous or oral. Physiology is mouse-specific (Table S1 'Mouse'",
    "column); the metabolite-formation/depletion and absorption",
    "parameters are shared with the rat model, having been estimated",
    "jointly by maximum likelihood across both species. Deterministic:",
    "the paper reports posterior modes and credible intervals but no",
    "between-subject variability or residual-error model. In the rat,",
    "unlike the mouse, biliary clearance is non-zero (estimated from rat",
    "bile data). See the companion mouse model",
    "Lehmann_2023_retrorsine_mouse_pbtk.",
    sep = " "
  )
  reference <- paste(
    "Lehmann A, Geburek I, These A, Hessel-Pras S, Hengstler JG, Albrecht",
    "W, Mielke H, Mueller-Graf C, Yang X, Kloft C, Hethey C. PBTK modeling",
    "of the pyrrolizidine alkaloid retrorsine to predict liver toxicity in",
    "mouse and rat. Arch Toxicol. 2023;97(6):1319-1337.",
    "doi:10.1007/s00204-023-03453-z. PMID: 36906727. PMCID: PMC10110657.",
    "Model ordinary differential equations: Supplementary Information Eqs.",
    "S1-S15. All parameters: Supplementary Table S1 ('Rat' column, plus",
    "the 'Both species' rows). Liver extended-clearance relation: main",
    "text Eq. 2. The authors solved the system with RxODE; no model code",
    "was deposited.",
    sep = " "
  )
  vignette <- "Lehmann_2023_retrorsine"
  units <- list(
    time = "h (single administration at t = 0; the adduct-depletion rate laws S13-S15 are explicit functions of t, so the model is intended for single-dose simulation)",
    dosing = paste(
      "nmol of retrorsine. Intraperitoneal doses enter compartment",
      "'peritoneum', oral doses enter 'gutlumen', intravenous doses enter",
      "'venous'. A mg/kg dose D converts as amt = D * bw / MRET * 1e6 with",
      "bw = 0.250 kg (rat) and MRET = 351.4 g/mol."
    ),
    concentration = paste(
      "ODE states are amounts of substance in nmol; tissue volumes are in",
      "L. The systemic output 'cp' = venous amount / venous volume is the",
      "retrorsine plasma concentration in nmol/L; 'cliver' is total",
      "hepatic retrorsine per liver volume in nmol/L. The adduct outputs",
      "dhr_gsh/dhr_prot/dhr_dna are liver amounts in nmol (DHR:GSH and",
      "DHR:PROT are relative quantities per Eqs. S20-S21)."
    )
  )

  # Retrorsine enters the body at one of three administration sites; all
  # other states start at zero.
  dosing <- c("peritoneum", "gutlumen", "venous")

  # Every ODE state. Retrorsine (RET) amounts are in nmol. The liver is
  # split into a vascular/interstitial (vi) and a cellular (c) space per the
  # extended clearance model; urine and bile are cumulative-excretion
  # integrators; dhr_* are the hepatic metabolite surrogates.
  compartmentData <- list(
    peritoneum = list(
      analyte = "Retrorsine at the intraperitoneal injection site (i.p. dosing compartment)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    gutlumen = list(
      analyte = "Retrorsine in the gut lumen (oral dosing compartment)",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    venous = list(
      analyte = "Retrorsine in venous blood (i.v. dosing compartment; systemic sampling pool)",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    arterial = list(
      analyte = "Retrorsine in arterial blood",
      units = "nmol",
      specimen = "whole blood",
      verified = TRUE
    ),
    lung = list(analyte = "Retrorsine in lung", units = "nmol", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "Retrorsine in adipose", units = "nmol", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "Retrorsine in bone", units = "nmol", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "Retrorsine in brain", units = "nmol", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "Retrorsine in heart", units = "nmol", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "Retrorsine in muscle", units = "nmol", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "Retrorsine in skin", units = "nmol", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "Retrorsine in spleen", units = "nmol", specimen = "tissue", verified = TRUE),
    kidney = list(analyte = "Retrorsine in kidney", units = "nmol", specimen = "tissue", verified = TRUE),
    urine = list(
      analyte = "Retrorsine cumulatively excreted in urine",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    gut = list(analyte = "Retrorsine in gut tissue", units = "nmol", specimen = "tissue", verified = TRUE),
    liver_vi = list(
      analyte = "Retrorsine in the liver vascular/interstitial (extracellular) space",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    liver_c = list(
      analyte = "Retrorsine in the liver cellular space",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    bile = list(
      analyte = "Retrorsine cumulatively excreted in bile",
      units = "nmol",
      specimen = "not applicable",
      verified = TRUE
    ),
    dhr_gsh = list(
      analyte = "Dehydroretrorsine-glutathione conjugates (DHR:GSH) in the liver cellular space",
      units = "nmol (relative)",
      specimen = "tissue",
      verified = TRUE
    ),
    dhr_prot = list(
      analyte = "Dehydroretrorsine protein adducts (DHR:PROT) in the liver cellular space",
      units = "nmol (relative)",
      specimen = "tissue",
      verified = TRUE
    ),
    dhr_dna = list(
      analyte = "Dehydroretrorsine DNA adducts (DHR:DNA) in the liver cellular space",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    )
  )

  # None of the ODE states are canonical PK compartments; declare them all
  # so checkModelConventions() treats them as paper-specific mechanistic
  # compartments (same mechanism as Scholze_2020_linuron_pbpk).
  paper_specific_compartments <- c(
    "peritoneum",
    "gutlumen",
    "venous",
    "arterial",
    "lung",
    "adipose",
    "bone",
    "brain",
    "heart",
    "muscle",
    "skin",
    "spleen",
    "kidney",
    "urine",
    "gut",
    "liver_vi",
    "liver_c",
    "bile",
    "dhr_gsh",
    "dhr_prot",
    "dhr_dna"
  )
  paper_specific_parameters <- c(
    "clactef",
    "clactin",
    "f_dna",
    "f_gsh",
    "f_prot",
    "fnc_liv",
    "fnint_liv",
    "fu_liver_c",
    "fu_gut",
    "k_dna",
    "kagut",
    "kliv_intuvi",
    "kliv_vasvi",
    "kmliv",
    "k_peritoneum_liver_vi",
    "lambda1_dna",
    "lambda2_dna",
    "lambda_gsh",
    "lambda_prot",
    "psdiff",
    "vmaxliv"
  )

  population <- list(
    species = "rat (Sprague-Dawley; pooled literature kinetic studies)",
    n_subjects = NA_integer_,
    disease_state = "healthy; hepatotoxicity / risk-assessment model",
    age_range = "adult",
    weight_range = "reference body weight 0.250 kg (Brown et al. 1997)",
    sex_female_pct = NA_real_,
    dose_range = "retrorsine 25-40 mg/kg bw (i.v. 40 bile study; i.p. 25 urine study) in the rat training data (Table S2)",
    notes = paste(
      "NOT a population fit -- a whole-body PBTK calibrated by maximum",
      "likelihood (MCMC, R package FME) to pooled mouse and rat in vivo",
      "kinetic data (White 1977; Chu and Segall 1991; Yang 2017/2018; Zhu",
      "2017; Li 2022; Table S2). Rat physiology (organ volumes, blood",
      "flows, cardiac output, GFR) is from Brown et al. 1997 and related",
      "compilations; tissue-to-plasma partition coefficients are predicted",
      "as in Rodgers and Rowland 2006; liver transport and metabolism",
      "parameters are from in vitro medium-loss and microsomal assays.",
      "The metabolite-formation fractions, adduct-depletion rate",
      "constants, intestinal absorption rate and rat biliary clearance",
      "were the only parameters estimated from the in vivo data and are",
      "shared with the rat model."
    )
  )

  ini({
    # =====================================================================
    # All parameters are fixed() -- the packaged model reproduces the
    # published PBTK at its final values. Values shaded blue in Table S1
    # are from in vitro experiments / literature; values shaded grey are
    # posterior modes from the maximum-likelihood fit (credible interval
    # quoted in the comment). Shared ('Both species') rows carry the same
    # value in the rat model. Molar masses and molecular constants are
    # NCBI/IUPAC reference values.
    #
    # Three Table S1 constants do not appear in the implemented ODEs and so
    # are not ini() parameters: the retrorsine molar mass MRET = 351.4 g/mol
    # (NCBI 2021c) is only used to convert a mg/kg dose to nmol (see units);
    # the blood-to-plasma ratio BP = 1.08 and the liver-interstitium
    # fraction unbound fuint_liv = 0.600 enter only the Eq. S10 derivations
    # of the liver partition coefficients kliv_vasvi and kliv_intuvi, whose
    # final predicted values (1.05 and 0.348) are taken directly from
    # Table S1 below.
    # =====================================================================

    # ---- Rat tissue volumes (L); Table S1, 'Rat' column -----------------
    v_venous <- fixed(6.31e-3)
    label("Venous blood volume (L)") # Table S1 Vven rat; assumed 2/3 of Vblo (Diehl 2001)
    v_arterial <- fixed(3.15e-3)
    label("Arterial blood volume (L)") # Table S1 Vart rat; assumed 1/3 of Vblo (Diehl 2001)
    v_adipose <- fixed(0.0289)
    label("Adipose volume (L)") # Table S1 Vadi rat; Brown et al. (1997)
    v_bone <- fixed(0.0140)
    label("Bone volume (L)") # Table S1 Vbon rat; Brown et al. (1997)
    v_brain <- fixed(1.43e-3)
    label("Brain volume (L)") # Table S1 Vbra rat; Brown et al. (1997)
    v_gut <- fixed(6.75e-3)
    label("Gut tissue volume (L)") # Table S1 Vgut rat; Brown et al. (1997)
    v_heart <- fixed(8.25e-4)
    label("Heart volume (L)") # Table S1 Vhea rat; Brown et al. (1997)
    v_kidney <- fixed(1.83e-3)
    label("Kidney volume (L)") # Table S1 Vkid rat; Brown et al. (1997)
    v_liver <- fixed(9.15e-3)
    label("Total liver volume (L)") # Table S1 Vliv rat; Brown et al. (1997)
    v_liver_intracellular <- fixed(6.61e-3)
    label("Liver cellular-space volume (L)") # Table S1 Vliv^c rat; Kawai et al. (1994)
    v_liver_vascular_interstitial <- fixed(2.54e-3)
    label("Liver vascular/interstitial-space volume (L)") # Table S1 Vliv^vi rat; Kawai et al. (1994)
    v_lung <- fixed(1.25e-3)
    label("Lung volume (L)") # Table S1 Vlun rat; Brown et al. (1997)
    v_muscle <- fixed(0.101)
    label("Muscle volume (L)") # Table S1 Vmus rat; Brown et al. (1997)
    v_skin <- fixed(0.0476)
    label("Skin volume (L)") # Table S1 Vski rat; Brown et al. (1997)
    v_spleen <- fixed(5.00e-4)
    label("Spleen volume (L)") # Table S1 Vspl rat; Brown et al. (1997)

    # ---- Rat tissue blood flows (L/h); Table S1, 'Rat' column -----------
    q_adipose <- fixed(0.349)
    label("Adipose blood flow (L/h)") # Table S1 Qadi rat; Brown (1997), El-Masri & Portier (1998)
    q_bone <- fixed(0.608)
    label("Bone blood flow (L/h)") # Table S1 Qbon rat
    q_brain <- fixed(0.0997)
    label("Brain blood flow (L/h)") # Table S1 Qbra rat
    q_gut <- fixed(0.653)
    label("Gut blood flow (L/h)") # Table S1 Qgut rat
    q_heart <- fixed(0.244)
    label("Heart blood flow (L/h)") # Table S1 Qhea rat
    q_kidney <- fixed(0.703)
    label("Kidney blood flow (L/h)") # Table S1 Qkid rat
    q_liver <- fixed(0.867)
    label("Total liver blood flow (L/h)") # Table S1 Qliv rat
    q_muscle <- fixed(1.39)
    label("Muscle blood flow (L/h)") # Table S1 Qmus rat
    q_skin <- fixed(0.289)
    label("Skin blood flow (L/h)") # Table S1 Qski rat
    q_spleen <- fixed(0.0997)
    label("Spleen blood flow (L/h)") # Table S1 Qspl rat
    qc <- fixed(4.55)
    label("Cardiac output (L/h)") # Table S1 Qc rat; Brown et al. (1997)
    gfr <- fixed(0.120)
    label("Glomerular filtration rate (L/h)") # Table S1 GFR rat; Benjamin et al. (2015)

    # ---- Physico-/biochemical properties (Both species) -----------------
    fu <- fixed(0.600)
    label("Fraction unbound in blood plasma (unitless)") # Table S1 fuP; assumed equal to human (Haas 2019)
    fu_liver_c <- fixed(0.600)
    label("Fraction unbound in liver cell (unitless)") # Table S1 fuc_liv; assumed equal to fuP
    fu_gut <- fixed(0.600)
    label("Fraction unbound in gut tissue (unitless)") # Table S1 fugut; assumed equal to fuP
    fnint_liv <- fixed(0.776)
    label("Fraction neutral in liver interstitium (unitless)") # Table S1 fnint_liv; Henderson-Hasselbalch
    fnc_liv <- fixed(0.701)
    label("Fraction neutral in liver cell (unitless)") # Table S1 fnc_liv; Henderson-Hasselbalch

    # ---- Tissue-to-plasma partition coefficients (Both species) ---------
    kp_adipose <- fixed(0.184)
    label("Adipose-to-plasma partition coefficient (unitless)") # Table S1 Kadi; Rodgers & Rowland (2006)
    kp_bone <- fixed(0.602)
    label("Bone-to-plasma partition coefficient (unitless)") # Table S1 Kbon
    kp_brain <- fixed(0.997)
    label("Brain-to-plasma partition coefficient (unitless)") # Table S1 Kbra
    kp_gut <- fixed(1.01)
    label("Gut-to-plasma partition coefficient (unitless)") # Table S1 Kgut
    kp_heart <- fixed(0.833)
    label("Heart-to-plasma partition coefficient (unitless)") # Table S1 Khea
    kp_kidney <- fixed(0.936)
    label("Kidney-to-plasma partition coefficient (unitless)") # Table S1 Kkid
    kp_lung <- fixed(0.874)
    label("Lung-to-plasma partition coefficient (unitless)") # Table S1 Klun
    kp_muscle <- fixed(0.986)
    label("Muscle-to-plasma partition coefficient (unitless)") # Table S1 Kmus
    kp_skin <- fixed(0.946)
    label("Skin-to-plasma partition coefficient (unitless)") # Table S1 Kski
    kp_spleen <- fixed(0.829)
    label("Spleen-to-plasma partition coefficient (unitless)") # Table S1 Kspl
    kliv_vasvi <- fixed(1.05)
    label("Liver vascular-to-lumped partition coefficient (unitless)") # Table S1 Kliv^vas:vi; Schweinoch (2014) Eq. S10
    kliv_intuvi <- fixed(0.348)
    label("Liver unbound interstitial-to-lumped partition coefficient (unitless)") # Table S1 Kliv^int,u:vi; Schweinoch (2014) Eq. S10

    # ---- Liver transport (rat); Table S1, per mL/min/g liver ------------
    psdiff <- fixed(0.394)
    label("Passive influx diffusion flow rate per gram liver (mL/min/g)") # Table S1 PSdiff rat; medium loss assay
    clactin <- fixed(0.887)
    label("Active uptake clearance per gram liver (mL/min/g)") # Table S1 CLact,in rat; medium loss assay
    clactef <- fixed(0)
    label("Active efflux clearance per gram liver (mL/min/g)") # Table S1 CLact,ef; assumed negligible
    cl_bile <- fixed(0.101)
    label("Biliary clearance per gram liver (mL/min/g)") # Table S1 CLbile rat; MLE [0.0878, 0.118]

    # ---- Liver metabolism (rat); Table S1 -------------------------------
    kmliv <- fixed(44.3)
    label("Michaelis-Menten constant for hepatic metabolism (uM)") # Table S1 KM,liv rat; liver microsomal assay
    vmaxliv <- fixed(91.7)
    label("Maximum hepatic reaction velocity per gram liver (nmol/min/g)") # Table S1 Vmax,liv rat; liver microsomal assay

    # ---- Metabolite formation fractions (Both species; estimated) -------
    f_gsh <- fixed(5.11e-3)
    label("Fraction of hepatic metabolism to DHR:GSH (unitless)") # Table S1 fDHR:GSH; MLE [3.73e-3, 7.76e-3]
    f_prot <- fixed(2.61e-3)
    label("Fraction of hepatic metabolism to DHR:PROT (unitless)") # Table S1 fDHR:PROT; MLE [1.86e-3, 3.72e-3]
    f_dna <- fixed(1.48e-6)
    label("Fraction of hepatic metabolism to DHR:DNA (unitless)") # Table S1 fDHR:DNA; MLE [1.25e-6, 2.82e-6]

    # ---- Adduct depletion rate constants (Both species; estimated) ------
    lambda_gsh <- fixed(4.94)
    label("DHR:GSH depletion rate constant (1/h)") # Table S1 lambdaDHR:GSH; MLE [3.38, 7.87]
    lambda_prot <- fixed(0.0847)
    label("DHR:PROT depletion rate constant (1/h)") # Table S1 lambdaDHR:PROT; MLE [0.0481, 0.162]
    lambda1_dna <- fixed(0.0926)
    label("DHR:DNA 1st-phase depletion rate constant (1/h)") # Table S1 lambda1,DHR:DNA; MLE [0.0413, 0.611]
    lambda2_dna <- fixed(2.91e-3)
    label("DHR:DNA 2nd-phase depletion rate constant (1/h)") # Table S1 lambda2,DHR:DNA; MLE [1.81e-3, 4.42e-3]
    k_dna <- fixed(0.106)
    label("DHR:DNA depletion-phase transition rate constant (1/h)") # Table S1 kDHR:DNA; MLE [0.0576, 0.260]

    # ---- Intestinal absorption (Both species) ---------------------------
    fa <- fixed(0.783)
    label("Intestinal fraction absorbed (unitless)") # Table S1 Fa; Caco-2 permeability assay (Eq. S35)
    kagut <- fixed(0.910)
    label("Intestinal absorption rate constant (1/h)") # Table S1 ka; MLE [0.581, 3.51]
    k_peritoneum_liver_vi <- fixed(166)
    label("Peritoneal absorption rate constant (1/h)") # Table S1 kper; fixed, t1/2 = 15 sec
  })

  model({
    # =================================================================
    # In vitro-to-in vivo extrapolation of the per-gram-liver transport
    # and metabolism parameters to whole-organ units. Liver weight (g) =
    # total liver volume (L) * 1000 (tissue density 1 g/mL).
    #   CL [mL/min/g] -> [L/h]  : CL * Wliv[g] * 60 / 1000 = CL * vliv * 60
    #   Vmax [nmol/min/g] -> [nmol/h] : Vmax * Wliv[g] * 60 = Vmax * vliv * 60000
    # KM is converted from uM to nmol/L (the concentration unit of
    # amount[nmol] / volume[L]) by * 1000.
    # =================================================================
    clactin_o <- clactin * v_liver * 60 # active uptake clearance (L/h)
    clactef_o <- clactef * v_liver * 60 # active efflux clearance (L/h)
    psdiff_o <- psdiff * v_liver * 60 # passive diffusion flow (L/h)
    clbile_o <- cl_bile * v_liver * 60 # biliary clearance (L/h)
    vmaxliv_o <- vmaxliv * v_liver * 60000 # hepatic Vmax (nmol/h)
    vmaxgut_o <- vmaxliv_o / 10 # gut Vmax, assumed 1/10 of hepatic (Table S1)
    kmliv_c <- kmliv * 1000 # hepatic KM (nmol/L)
    kmgut_c <- kmliv * 1000 # gut KM, assumed equal to hepatic (Table S1)

    # Concentrations (nmol/L) = amount / compartment volume.
    c_art <- arterial / v_arterial
    c_ven <- venous / v_venous
    c_lun <- lung / v_lung
    c_adi <- adipose / v_adipose
    c_bon <- bone / v_bone
    c_bra <- brain / v_brain
    c_hea <- heart / v_heart
    c_mus <- muscle / v_muscle
    c_ski <- skin / v_skin
    c_spl <- spleen / v_spleen
    c_kid <- kidney / v_kidney
    c_gut <- gut / v_gut
    c_liv_vi <- liver_vi / v_liver_vascular_interstitial
    c_liv_c <- liver_c / v_liver_intracellular

    # Saturable hepatic metabolism (nmol/h); the fractions f_* split this
    # total flux into the three measured adducts and f_other (Eq. S11,
    # metabolic elimination term; reused as the adduct formation term in
    # Eqs. S13-S15).
    met_liv <- vmaxliv_o * fu_liver_c * c_liv_c / (kmliv_c + fu_liver_c * c_liv_c)

    # ---- Retrorsine distribution and elimination (Eqs. S1-S12) ----------
    # Peritoneum (i.p. site, Eq. S1); absorbed amount enters the liver
    # vascular/interstitial space. Table S1 lists no peritoneal volume, so
    # the S10 influx is kper * peritoneum (the amount leaving the
    # peritoneum, by mass balance with S1); the printed 'kper * Vper'
    # factor is an undefined-symbol typo (see vignette Errata).
    d/dt(peritoneum) <- -k_peritoneum_liver_vi * peritoneum
    # Gut lumen (oral site, Eq. S2).
    d/dt(gutlumen) <- -kagut * fa * gutlumen
    # Venous blood (i.v. site, Eq. S3): tissue returns + liver outflow -
    # cardiac output.
    d/dt(venous) <- q_adipose * c_adi / kp_adipose + q_bone * c_bon / kp_bone +
      q_brain * c_bra / kp_brain + q_heart * c_hea / kp_heart + q_kidney * c_kid / kp_kidney +
      q_muscle * c_mus / kp_muscle + q_skin * c_ski / kp_skin +
      q_liver * kliv_vasvi * c_liv_vi - qc * c_ven
    # Arterial blood (Eq. S4).
    d/dt(arterial) <- qc * (c_lun / kp_lung - c_art)
    # Lung (Eq. S5).
    d/dt(lung) <- qc * (c_ven - c_lun / kp_lung)
    # Perfusion-limited tissues (Eq. S6).
    d/dt(adipose) <- q_adipose * (c_art - c_adi / kp_adipose)
    d/dt(bone) <- q_bone * (c_art - c_bon / kp_bone)
    d/dt(brain) <- q_brain * (c_art - c_bra / kp_brain)
    d/dt(heart) <- q_heart * (c_art - c_hea / kp_heart)
    d/dt(muscle) <- q_muscle * (c_art - c_mus / kp_muscle)
    d/dt(skin) <- q_skin * (c_art - c_ski / kp_skin)
    d/dt(spleen) <- q_spleen * (c_art - c_spl / kp_spleen)
    # Kidney (Eq. S7): perfusion + glomerular filtration of unbound drug.
    d/dt(kidney) <- q_kidney * (c_art - c_kid / kp_kidney) - fu * gfr * c_kid
    # Urine (Eq. S8): cumulative renal excretion.
    d/dt(urine) <- fu * gfr * c_kid
    # Gut tissue (Eq. S9): oral absorption + perfusion - intestinal
    # (Michaelis-Menten) metabolism.
    d/dt(gut) <- kagut * fa * gutlumen + q_gut * (c_art - c_gut / kp_gut) -
      vmaxgut_o * fu_gut * c_gut / (kmgut_c + fu_gut * c_gut)
    # Liver vascular/interstitial space (Eq. S10): peritoneal absorption,
    # arterial + splenic + gut (portal) inflow, lumped-space outflow,
    # active+passive uptake into cells, active+passive efflux from cells.
    d/dt(liver_vi) <- k_peritoneum_liver_vi * peritoneum +
      (q_liver - q_spleen - q_gut) * c_art +
      q_spleen * c_spl / kp_spleen + q_gut * c_gut / kp_gut -
      q_liver * kliv_vasvi * c_liv_vi -
      (clactin_o + psdiff_o) * kliv_intuvi * c_liv_vi +
      clactef_o * fu_liver_c * c_liv_c +
      psdiff_o * (fnc_liv / fnint_liv) * fu_liver_c * c_liv_c
    # Liver cellular space (Eq. S11): uptake, efflux, passive efflux,
    # biliary excretion, saturable metabolism.
    d/dt(liver_c) <- (clactin_o + psdiff_o) * kliv_intuvi * c_liv_vi -
      clactef_o * fu_liver_c * c_liv_c -
      psdiff_o * (fnc_liv / fnint_liv) * fu_liver_c * c_liv_c -
      clbile_o * fu_liver_c * c_liv_c -
      met_liv
    # Bile (Eq. S12): cumulative biliary excretion.
    d/dt(bile) <- clbile_o * fu_liver_c * c_liv_c

    # ---- Reactive-metabolite surrogates (Eqs. S13-S15) ------------------
    # First-order formation (fraction of hepatic metabolism) and
    # time-varying depletion. The depletion rate laws are explicit
    # functions of time t exactly as printed (single administration at
    # t = 0; see vignette Errata). For DHR:DNA the rate transitions from
    # the 1st-phase constant lambda1 (t=0) to the 2nd-phase lambda2
    # (t->inf) with transition rate k_dna.
    d/dt(dhr_gsh) <- f_gsh * met_liv - exp(-lambda_gsh * time) * dhr_gsh
    d/dt(dhr_prot) <- f_prot * met_liv - exp(-lambda_prot * time) * dhr_prot
    d/dt(dhr_dna) <- f_dna * met_liv -
      (lambda2_dna + (lambda1_dna - lambda2_dna) * exp(-k_dna * time)) * dhr_dna

    # ---- Outputs --------------------------------------------------------
    # Retrorsine systemic plasma concentration (nmol/L), total hepatic
    # retrorsine amount (nmol) and concentration (nmol/L). The adduct
    # amounts (dhr_gsh/dhr_prot/dhr_dna) are themselves the observed
    # quantities. Deterministic model: no residual-error or IIV model is
    # reported.
    cp <- c_ven
    ret_liver <- liver_vi + liver_c
    cliver <- (liver_vi + liver_c) / v_liver
  })
}
