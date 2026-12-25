Balla_2021_procainamide_rat_pbpk <- function() {
  description <- paste(
    "PBPK (whole-body, semi-mechanistic kidney; ADAPT 5 / Berkeley Madonna).",
    "Preclinical (rat, male Sprague-Dawley). Joint parent-metabolite",
    "physiologically-based model for procainamide (PA) and its major active",
    "N-acetyl metabolite N-acetylprocainamide (NAPA) after a 10 mg/kg",
    "intravenous bolus of PA hydrochloride (Balla 2021). The structure is the",
    "whole-body perfusion-limited model of Yoon 2013 (reference 22 in the",
    "paper): twelve perfusion-limited tissue compartments per compound",
    "(venous blood, lung, arterial blood, liver, brain, heart, spleen, gut,",
    "muscle, adipose, skin, bone) with hepatic intrinsic clearance from the",
    "liver, coupled to a semi-mechanistic kidney in which a glomerulus feeds a",
    "three-segment S1 proximal-tubule chain, an S2+S3 secretory/reabsorptive",
    "segment, a renal-blood compartment exchanging with a proximal-tubule-cell",
    "(PTC) compartment by basolateral uptake (PSin, active rOCT plus passive)",
    "and apical efflux (CLu,int,r, carried by rMATE1), and a loop-of-Henle /",
    "collecting-duct / bladder chain giving cumulative urinary excretion. NAPA",
    "is formed from PA in the liver (fraction FNAPA of the hepatic metabolic",
    "flux, with a molecular-weight correction) and follows the identical",
    "whole-body + kidney structure. All physiological flows, volumes, partition",
    "coefficients and clearances are transcribed from the Supplementary ADAPT",
    "model code and Table 3; the only data-fitted quantity in Balla 2021 is a",
    "single overall active-uptake fold change (Ract) for the",
    "1,25-dihydroxyvitamin D3 scenario. This file encodes the VEHICLE-CONTROL",
    "parameterization (Table 3, Control column: Ract = 1, rMATE1 fold change =",
    "1, hepatic CLu,int = 47.9 mL/min, FNAPA = 0.562). The",
    "1,25(OH)2D3-treated scenario is reproduced from the same model by",
    "overriding ROCT = 0.675, RMATE = 0.312, CLintL = 25, FORM = 0.845 and the",
    "treated-group tissue partition coefficients (Table 3, treatment column);",
    "the accompanying vignette shows the exact override and reproduces Figure 6.",
    "The model is deterministic (naive-pooled ADAPT fit): no between-subject",
    "variability is identifiable, so no eta parameters are encoded. The ADAPT",
    "variance model (additive + proportional) parameters sigma1/sigma2 are not",
    "reported, so each plasma output carries a nominal 10 percent proportional",
    "residual SD, documented in the vignette Errata."
  )
  reference <- paste(
    "Balla A, Jeong YS, Kim HJ, Lee YJ, Chung SJ, Chae YJ, Maeng HJ.",
    "Effects of 1alpha,25-Dihydroxyvitamin D3 on the Pharmacokinetics of",
    "Procainamide and Its Metabolite N-Acetylprocainamide, Organic Cation",
    "Transporter Substrates, in Rats with PBPK Modeling Approach.",
    "Pharmaceutics. 2021;13(8):1133. doi:10.3390/pharmaceutics13081133.",
    "Model structure (Appendix A, Equations A1-A23) and all parameter values",
    "(Table 3 and the Supplementary ADAPT 5 model code) are the sources;",
    "the whole-body structure is inherited from reference 22 (Yoon 2013)."
  )
  vignette <- "Balla_2021_procainamide_rat_pbpk"

  # IV bolus into the venous blood pool.
  dosing <- "venous"
  units <- list(time = "min", dosing = "ug", concentration = "ug/mL")

  # Every ODE state is a model amount (ug). Blood states are reported as
  # "whole blood" (the model fixes B/P = 1, so blood = plasma); perfusion
  # tissues and the proximal-tubule cell are "tissue"; the glomerular /
  # tubular-lumen filtrate chain and the bladder / cumulative-excretion
  # states are "urine".
  compartmentData <- list(
    venous = list(analyte = "procainamide", units = "ug", specimen = "whole blood", verified = TRUE),
    lung = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    arterial = list(analyte = "procainamide", units = "ug", specimen = "whole blood", verified = TRUE),
    liver = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    brain = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    ptc = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    heart = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    spleen = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    gut = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    muscle = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    adipose = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    skin = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    bone = list(analyte = "procainamide", units = "ug", specimen = "tissue", verified = TRUE),
    glom = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    s1a = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    s1b = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    s1c = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    s23 = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    renalblood = list(analyte = "procainamide", units = "ug", specimen = "whole blood", verified = TRUE),
    loh = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    cd = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    urine = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    ae = list(analyte = "procainamide", units = "ug", specimen = "urine", verified = TRUE),
    venous_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "whole blood", verified = TRUE),
    lung_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    arterial_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "whole blood", verified = TRUE),
    liver_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    brain_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    ptc_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    heart_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    spleen_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    gut_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    muscle_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    adipose_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    skin_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    bone_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "tissue", verified = TRUE),
    glom_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    s1a_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    s1b_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    s1c_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    s23_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    renalblood_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "whole blood", verified = TRUE),
    loh_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    cd_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    urine_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE),
    ae_napa = list(analyte = "N-acetylprocainamide", units = "ug", specimen = "urine", verified = TRUE)
  )

  # All 46 states are paper-mechanistic whole-body / semi-mechanistic-kidney
  # compartments (amounts in ug). The parent (PA) uses the bare names; the
  # NAPA metabolite carries the registered `_napa` suffix. Only `liver`,
  # `urine`, `liver_napa` and `urine_napa` are canonical; the rest are
  # whitelisted here.
  paper_specific_compartments <- c(
    "venous",
    "lung",
    "arterial",
    "liver",
    "brain",
    "ptc",
    "heart",
    "spleen",
    "gut",
    "muscle",
    "adipose",
    "skin",
    "bone",
    "glom",
    "s1a",
    "s1b",
    "s1c",
    "s23",
    "renalblood",
    "loh",
    "cd",
    "urine",
    "ae",
    "venous_napa",
    "lung_napa",
    "arterial_napa",
    "liver_napa",
    "brain_napa",
    "ptc_napa",
    "heart_napa",
    "spleen_napa",
    "gut_napa",
    "muscle_napa",
    "adipose_napa",
    "skin_napa",
    "bone_napa",
    "glom_napa",
    "s1a_napa",
    "s1b_napa",
    "s1c_napa",
    "s23_napa",
    "renalblood_napa",
    "loh_napa",
    "cd_napa",
    "urine_napa",
    "ae_napa"
  )
  paper_specific_parameters <- c(
    "clint_hepatic_napa",
    "clint_kbase",
    "clint_renal_base_napa",
    "clintl",
    "form",
    "kp_adipose",
    "kp_adipose_napa",
    "kp_bone",
    "kp_bone_napa",
    "kp_brain",
    "kp_brain_napa",
    "kp_gut",
    "kp_gut_napa",
    "kp_heart_napa",
    "kp_kidney_passive_napa",
    "kp_kidney_passive_pa",
    "kp_liver",
    "kp_liver_napa",
    "kp_lung",
    "kp_lung_napa",
    "kp_muscle",
    "kp_muscle_napa",
    "kp_skin",
    "kp_skin_napa",
    "kp_spleen",
    "kp_spleen_napa",
    "nfup",
    "nmw",
    "pp",
    "psin_napa",
    "psin_pa",
    "rmate",
    "roct",
    "sk"
  )

  population <- list(
    species = "rat (male Sprague-Dawley)",
    n_subjects = 9,
    weight_range = "260-320 g (7-8 weeks old)",
    disease_state = "healthy; vehicle control (0.0452% ethanol in corn oil, 4 days)",
    dose_range = "10 mg/kg procainamide hydrochloride, intravenous bolus (femoral vein)",
    notes = paste(
      "Plasma PK cohort n = 9 per group (control and 1,25(OH)2D3-treated);",
      "urinary-excretion cohort n = 7-9; tissue-distribution (Kp,ss) cohort",
      "n = 5. Blood sampled 0-480 min. This file is the vehicle-control",
      "parameterization; the 1,25-dihydroxyvitamin D3-treated parameters are",
      "given in the vignette. Whole-body structure and physiology inherited",
      "from Yoon 2013 (paper reference 22)."
    )
  )

  ini({
    # ---- 1,25(OH)2D3 scenario knobs (Table 3; CONTROL defaults) ----
    # Overall active-uptake fold change into the proximal-tubule cell
    # (Ract = PSact,vitD / PSact). 1 in control; fitted to 0.675 (CV 61.6%)
    # for the 1,25(OH)2D3-treated group (Table 3 footnote d, Eq A14).
    roct <- fixed(1)
    label("Active renal uptake fold change, Ract (unitless)")
    # rMATE1 protein-expression fold change scaling the apical renal intrinsic
    # clearance CLu,int,r. 1 in control; 0.312 for 1,25(OH)2D3 (Table 3 fn c).
    rmate <- fixed(1)
    label("rMATE1 apical-efflux fold change (unitless)")
    # Hepatic intrinsic clearance of PA (CLu,int). Table 3: 47.9 control,
    # 25 for 1,25(OH)2D3.
    clintl <- fixed(47.9)
    label("PA hepatic intrinsic clearance CLu,int (mL/min)")
    # Fraction of NAPA formation during hepatic elimination of PA (FNAPA).
    # Table 3: 0.562 control, 0.845 for 1,25(OH)2D3.
    form <- fixed(0.562)
    label("Fraction of PA hepatic elimination forming NAPA, FNAPA (unitless)")

    # ---- Tissue-to-plasma partition coefficients, PA (Table 3, Control) ----
    # Liver/kidney are Kp = Kp,ss/(1-ER); others are the measured Kp,ss or the
    # in-silico predictions (adipose/bone/gut/muscle/skin, reference 43).
    kp_liver <- fixed(1.44)
    label("PA liver partition coefficient Kp,LI (unitless)")
    kp_brain <- fixed(0.3904)
    label("PA brain partition coefficient (unitless)")
    kp_heart <- fixed(2.362)
    label("PA heart partition coefficient (unitless)")
    kp_lung <- fixed(0.9077)
    label("PA lung partition coefficient (unitless)")
    kp_spleen <- fixed(2.027)
    label("PA spleen partition coefficient (unitless)")
    kp_gut <- fixed(4.87)
    label("PA gut partition coefficient (unitless)")
    kp_muscle <- fixed(3.93)
    label("PA muscle partition coefficient (unitless)")
    kp_adipose <- fixed(0.721)
    label("PA adipose partition coefficient (unitless)")
    kp_skin <- fixed(2.96)
    label("PA skin partition coefficient (unitless)")
    kp_bone <- fixed(1.96)
    label("PA bone partition coefficient (unitless)")

    # ---- Tissue-to-plasma partition coefficients, NAPA (Table 3, Control) ----
    kp_liver_napa <- fixed(9.62)
    label("NAPA liver partition coefficient Kp,LI (unitless)")
    kp_brain_napa <- fixed(0.1268)
    label("NAPA brain partition coefficient (unitless)")
    kp_heart_napa <- fixed(2.670)
    label("NAPA heart partition coefficient (unitless)")
    kp_lung_napa <- fixed(5.448)
    label("NAPA lung partition coefficient (unitless)")
    kp_spleen_napa <- fixed(6.432)
    label("NAPA spleen partition coefficient (unitless)")
    kp_gut_napa <- fixed(6.23)
    label("NAPA gut partition coefficient (unitless)")
    kp_muscle_napa <- fixed(4.61)
    label("NAPA muscle partition coefficient (unitless)")
    kp_adipose_napa <- fixed(0.967)
    label("NAPA adipose partition coefficient (unitless)")
    kp_skin_napa <- fixed(3.64)
    label("NAPA skin partition coefficient (unitless)")
    kp_bone_napa <- fixed(2.2)
    label("NAPA bone partition coefficient (unitless)")

    # ---- Non-renal (hepatic) and renal intrinsic clearances ----
    clint_hepatic_napa <- fixed(4.04)
    label("NAPA hepatic intrinsic clearance CLu,int (mL/min)")
    # Renal intrinsic clearance from the PTC into S2+S3 (CLu,int,r), scaled by
    # RMATE. Table 3: PA 4.67, NAPA 9.16 mL/min (from reference 22).
    clint_kbase <- fixed(4.67)
    label("PA renal intrinsic clearance CLu,int,r base (mL/min)")
    clint_renal_base_napa <- fixed(9.16)
    label("NAPA renal intrinsic clearance CLu,int,r base (mL/min)")

    # ---- Basolateral permeability (PSin) reconstruction (Suppl. ADAPT code) ----
    # The code builds the renal uptake clearance as fup*PK*60*SK*Vptc = fup*PSin,
    # with PK the permeability per unit surface area. PK = (PSin_pa - PP)*ROCT
    # + PP folds the active fold change ROCT into the active component only;
    # the kidney partition coefficient is then KpK = PK/PP * KpKpass.
    pp <- fixed(0.00000031)
    label("Passive renal permeability per unit area, PSpas term (1/min/cm^2)")
    psin_pa <- fixed(0.0000009)
    label("PA total renal permeability per unit area at Ract=1 (1/min/cm^2)")
    psin_napa <- fixed(0.000000391)
    label("NAPA total renal permeability per unit area at Ract=1 (1/min/cm^2)")
    sk <- fixed(397000)
    label("Proximal-tubule-cell surface-area scaling SK (cm^2)")
    kp_kidney_passive_pa <- fixed(3.91)
    label("PA passive kidney partition coefficient fup/fu,kidney (unitless)")
    kp_kidney_passive_napa <- fixed(11.7)
    label("NAPA passive kidney partition coefficient fup/fu,kidney (unitless)")

    # ---- Plasma free fractions and molecular weights ----
    fup <- fixed(0.87)
    label("PA plasma free fraction (unitless)")
    nfup <- fixed(0.688)
    label("NAPA plasma free fraction (unitless)")
    mw <- fixed(235.325)
    label("PA molecular weight (g/mol)")
    nmw <- fixed(277.362)
    label("NAPA molecular weight (g/mol)")

    # ---- Residual error (not reported in Balla 2021; nominal) ----
    propSd <- 0.1
    label("PA proportional residual SD; nominal; see vignette Errata (fraction)")
    propSd_napa <- 0.1
    label("NAPA proportional residual SD; nominal; see vignette Errata (fraction)")
  })

  model({
    # ================================================================
    # Rat physiology (Supplementary ADAPT code, DIFFEQ block). Flows in
    # mL/min, volumes in mL. Cardiac output Q = 80 mL/min; tissue flows are
    # the tabulated fractions of Q; total blood volume 15.32 mL split 2/3
    # venous, 1/3 arterial.
    # ================================================================
    Q <- 80
    QL <- 80 * 24.2 / 100
    QB <- 80 * 1.4 / 100
    QK <- 80 * 14.5 / 100
    QH <- 80 * 4 / 100
    QS <- 80 * 1.1 / 100
    QI <- 80 * 10.1 / 100
    QM <- 80 * 23.7 / 100
    QA <- 80 * 5.9 / 100
    QSk <- 80 * 5.1 / 100
    QBo <- 80 * 10.1 / 100
    # Residual (carcass) flow: cardiac output minus the explicitly modelled
    # arterial-supplied tissues; returns arterial blood straight to venous.
    QC <- Q - (QK + QL + QB + QH + QM + QA + QSk + QBo)

    VL <- 8.57
    VB <- 1.24
    VH <- 1.05
    VG <- 1.24
    VS <- 0.57
    VI <- 6.19
    VM <- 116.13
    VA <- 16.66
    VSk <- 39.4
    VBo <- 15.7
    VVE <- 15.32 * 2 / 3
    VAR <- 15.32 * 1 / 3

    # Semi-mechanistic kidney physiology (GFR in mL/min; nephron sub-flows are
    # fractions of GFR; sub-volumes scale with the glomerular volume).
    GFR <- 1.31
    QS2 <- GFR * 0.85
    QS3 <- GFR * 0.70
    QS4 <- GFR * 0.55
    Qloh <- GFR * 0.33
    QCD <- GFR * 0.18
    QU <- GFR * 0.02
    FractionGFRVol <- GFR / QK
    Vglm <- 0.08
    Vrbl <- 0.375
    VS1 <- Vglm * FractionGFRVol
    VS2 <- Vglm * FractionGFRVol * 0.85
    VS3 <- Vglm * FractionGFRVol * 0.70
    VS4 <- Vglm * FractionGFRVol * 0.55
    Vloh <- Vglm * FractionGFRVol * 0.33
    Vcd <- Vglm * FractionGFRVol * 0.18
    Vu <- 1.44
    Vptc <- 1.03
    CLrabs <- 0.96 * Qloh
    NCLrabs <- 0.96 * Qloh

    # ---- Transporter-dependent renal terms ----
    # Apical efflux (CLu,int,r) scaled by rMATE1 fold change.
    CLintK <- clint_kbase * rmate
    NCLintK <- clint_renal_base_napa * rmate
    # Basolateral permeability with the active fold change ROCT folded into
    # the active component, and the resulting kidney partition coefficient.
    PK <- (psin_pa - pp) * roct + pp
    NPK <- (psin_napa - pp) * roct + pp
    KpK <- PK / pp * kp_kidney_passive_pa
    NKpK <- NPK / pp * kp_kidney_passive_napa

    # ================================================================
    # Concentrations (amount / volume). Blood/tissue amounts are in ug;
    # dividing by the compartment volume gives ug/mL.
    # ================================================================
    Cven <- venous / VVE
    Clung <- lung / VG
    Cart <- arterial / VAR
    Cliv <- liver / VL
    Cbr <- brain / VB
    Cptc <- ptc / Vptc
    Che <- heart / VH
    Csp <- spleen / VS
    Cgu <- gut / VI
    Cmu <- muscle / VM
    Cad <- adipose / VA
    Csk <- skin / VSk
    Cbo <- bone / VBo
    Cgl <- glom / Vglm
    Cs1a <- s1a / VS1
    Cs1b <- s1b / VS2
    Cs1c <- s1c / VS3
    Cs23 <- s23 / VS4
    Crbl <- renalblood / Vrbl
    Cloh <- loh / Vloh
    Ccd <- cd / Vcd
    Cur <- urine / Vu

    Nven <- venous_napa / VVE
    Nlung <- lung_napa / VG
    Nart <- arterial_napa / VAR
    Nliv <- liver_napa / VL
    Nbr <- brain_napa / VB
    Nptc <- ptc_napa / Vptc
    Nhe <- heart_napa / VH
    Nsp <- spleen_napa / VS
    Ngu <- gut_napa / VI
    Nmu <- muscle_napa / VM
    Nad <- adipose_napa / VA
    Nsk <- skin_napa / VSk
    Nbo <- bone_napa / VBo
    Ngl <- glom_napa / Vglm
    Ns1a <- s1a_napa / VS1
    Ns1b <- s1b_napa / VS2
    Ns1c <- s1c_napa / VS3
    Ns23 <- s23_napa / VS4
    Nrbl <- renalblood_napa / Vrbl
    Nloh <- loh_napa / Vloh
    Ncd <- cd_napa / Vcd
    Nur <- urine_napa / Vu

    # ================================================================
    # Procainamide (PA) whole-body ODEs (ADAPT XP(1)-XP(23)). Each d/dt is the
    # ADAPT per-volume equation multiplied through by the compartment volume so
    # the state is an amount; dosing is an IV bolus into `venous`.
    # ================================================================
    d/dt(venous) <- QC * Cart + QL * Cliv / kp_liver + QB * Cbr / kp_brain +
      (QK - QU) * Crbl + QH * Che / kp_heart + QM * Cmu / kp_muscle +
      QA * Cad / kp_adipose + QSk * Csk / kp_skin + QBo * Cbo / kp_bone - Q * Cven
    d/dt(lung) <- Q * (Cven - Clung / kp_lung)
    d/dt(arterial) <- Q * (Clung / kp_lung - Cart)
    d/dt(liver) <- QL * (Cart -
      (QS * (Cart - Csp / kp_spleen) + QI * (Cart - Cgu / kp_gut)) / QL - Cliv / kp_liver) -
      clintl * fup / kp_liver * Cliv
    d/dt(brain) <- QB * (Cart - Cbr / kp_brain)
    d/dt(ptc) <- fup * PK * 60 * sk * Vptc * (Crbl - Cptc / KpK) +
      CLrabs * Cs23 - CLintK * fup / kp_kidney_passive_pa * Cptc
    d/dt(heart) <- QH * (Cart - Che / kp_heart)
    d/dt(spleen) <- QS * (Cart - Csp / kp_spleen)
    d/dt(gut) <- QI * (Cart - Cgu / kp_gut)
    d/dt(muscle) <- QM * (Cart - Cmu / kp_muscle)
    d/dt(adipose) <- QA * (Cart - Cad / kp_adipose)
    d/dt(skin) <- QSk * (Cart - Csk / kp_skin)
    d/dt(bone) <- QBo * (Cart - Cbo / kp_bone)
    d/dt(glom) <- QK * (Cart - Cgl)
    d/dt(s1a) <- fup * GFR * Cgl - QS2 * Cs1a
    d/dt(s1b) <- QS2 * Cs1a - QS3 * Cs1b
    d/dt(s1c) <- QS3 * Cs1b - QS4 * Cs1c
    d/dt(s23) <- QS4 * Cs1c - Qloh * Cs23 +
      CLintK * fup / kp_kidney_passive_pa * Cptc - CLrabs * Cs23
    d/dt(renalblood) <- (QK - fup * GFR) * Cgl -
      fup * PK * 60 * sk * Vptc * (Crbl - Cptc / KpK) - (QK - QU) * Crbl
    d/dt(loh) <- Qloh * Cs23 - QCD * Cloh
    d/dt(cd) <- QCD * Cloh - QU * Ccd
    d/dt(urine) <- QU * (Ccd - Cur)
    d/dt(ae) <- QU * Cur

    # ================================================================
    # N-acetylprocainamide (NAPA) whole-body ODEs (ADAPT XP(24)-XP(46)).
    # NAPA is formed from PA in the liver: FORM * (PA hepatic metabolic flux),
    # with the ug-to-ug molar correction NMW/MW.
    # ================================================================
    d/dt(venous_napa) <- QC * Nart + QL * Nliv / kp_liver_napa + QB * Nbr / kp_brain_napa +
      (QK - QU) * Nrbl + QH * Nhe / kp_heart_napa + QM * Nmu / kp_muscle_napa +
      QA * Nad / kp_adipose_napa + QSk * Nsk / kp_skin_napa + QBo * Nbo / kp_bone_napa - Q * Nven
    d/dt(lung_napa) <- Q * (Nven - Nlung / kp_lung_napa)
    d/dt(arterial_napa) <- Q * (Nlung / kp_lung_napa - Nart)
    d/dt(liver_napa) <- form * clintl * fup / kp_liver * Cliv * nmw / mw +
      QL * (Nart -
        (QS * (Nart - Nsp / kp_spleen_napa) + QI * (Nart - Ngu / kp_gut_napa)) / QL -
        Nliv / kp_liver_napa) - clint_hepatic_napa * nfup / kp_liver_napa * Nliv
    d/dt(brain_napa) <- QB * (Nart - Nbr / kp_brain_napa)
    d/dt(ptc_napa) <- nfup * NPK * 60 * sk * Vptc * (Nrbl - Nptc / NKpK) +
      NCLrabs * Ns23 - NCLintK * nfup / kp_kidney_passive_napa * Nptc
    d/dt(heart_napa) <- QH * (Nart - Nhe / kp_heart_napa)
    d/dt(spleen_napa) <- QS * (Nart - Nsp / kp_spleen_napa)
    d/dt(gut_napa) <- QI * (Nart - Ngu / kp_gut_napa)
    d/dt(muscle_napa) <- QM * (Nart - Nmu / kp_muscle_napa)
    d/dt(adipose_napa) <- QA * (Nart - Nad / kp_adipose_napa)
    d/dt(skin_napa) <- QSk * (Nart - Nsk / kp_skin_napa)
    d/dt(bone_napa) <- QBo * (Nart - Nbo / kp_bone_napa)
    d/dt(glom_napa) <- QK * (Nart - Ngl)
    d/dt(s1a_napa) <- nfup * GFR * Ngl - QS2 * Ns1a
    d/dt(s1b_napa) <- QS2 * Ns1a - QS3 * Ns1b
    d/dt(s1c_napa) <- QS3 * Ns1b - QS4 * Ns1c
    d/dt(s23_napa) <- QS4 * Ns1c - Qloh * Ns23 +
      NCLintK * nfup / kp_kidney_passive_napa * Nptc - NCLrabs * Ns23
    d/dt(renalblood_napa) <- (QK - nfup * GFR) * Ngl -
      nfup * NPK * 60 * sk * Vptc * (Nrbl - Nptc / NKpK) - (QK - QU) * Nrbl
    d/dt(loh_napa) <- Qloh * Ns23 - QCD * Nloh
    d/dt(cd_napa) <- QCD * Nloh - QU * Ncd
    d/dt(urine_napa) <- QU * (Ncd - Nur)
    d/dt(ae_napa) <- QU * Nur

    # ---- Observations: venous-plasma concentrations (ug/mL) ----
    Cc <- Cven
    Cc_napa <- Nven
    Cc ~ prop(propSd)
    Cc_napa ~ prop(propSd_napa)
  })
}
