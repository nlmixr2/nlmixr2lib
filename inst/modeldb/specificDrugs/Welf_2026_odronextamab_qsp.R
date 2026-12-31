Welf_2026_odronextamab_qsp <- function() {
  description <- "QSP. Mechanistic cytokine-release model for the CD20 x CD3 bispecific antibody odronextamab in relapsed/refractory B-cell non-Hodgkin lymphoma (ELM-1 NCT02290951, ELM-2 NCT03888105), built to inform step-up dosing that limits interleukin-6 (IL-6) release and cytokine release syndrome. Two-compartment odronextamab PK with catabolic and target-mediated elimination feeds mass-action CD3 and CD20 binding and trimolecular CD3-odronextamab-CD20 synapse formation in blood, lymph node and bone marrow (drug in tissues taken as fixed biodistribution fractions of serum). Synapses activate cytotoxic T cells that kill B cells with time-dependent resistance, and drive IL-6 release from a T-cell store (with integrated-IL-6 negative feedback) and a secondary macrophage store (logistic). Serum IL-6 is the modeled read-out. Builds on the Betts 2019 CD3-bispecific framework; see modellib('Betts_2019_pf_06671008_qsp') and the odronextamab popPK model modellib('BravoPadros_2026_odronextamab')."
  reference <- paste(
    "Welf ES, Masterson L, Kayser S, Ambati S, Thomas N, Hooper AT,",
    "Sharma M, Dar M, DiLillo DJ, Topp MS, Kroenke M, Lowenstein C,",
    "Nahvi AV, Sondhi D, Jure-Kunkel M, Gehrmann M, Chaudhry A,",
    "Davis JD, Fiaschi N, Kamphorst AO, Lin JC, Betts A, Ruiz-Martinez A.",
    "A Mechanistic Model to Inform Step-Up Dosing That Helps Limit Cytokine",
    "Release Following Odronextamab Treatment for B-Cell Non-Hodgkin Lymphomas.",
    "CPT Pharmacometrics Syst Pharmacol. 2026. doi:10.1002/psp4.70380.",
    "Structural framework adapted from Betts et al. (2019) AAPS J 21:66",
    "(see modellib('Betts_2019_pf_06671008_qsp')).",
    sep = " "
  )
  vignette <- "Welf_2026_odronextamab"

  # Time is DAYS throughout: every rate constant in Supplementary Tables S1-S2
  # is reported per day. Every drug and complex state holds a CONCENTRATION
  # (pM), every cell state a count concentration (cells/uL) and every IL-6
  # state a concentration (pg/mL = ng/L), exactly as the authors' MATLAB code
  # (Data S1, ODE_DLBCL_simple.m) carries them. Odronextamab is dosed in mg into
  # `central`; the model's f(central) converts mg to the pM increment that the
  # code applies as dose_mg * 6490 / Vc (1 mg = 6490 pmol, i.e. MW ~ 154 kDa).
  units <- list(time = "day", dosing = "mg", concentration = "pM")

  # All states except the two-compartment odronextamab PK (central/peripheral1)
  # are genuinely paper-mechanistic QSP species that do not generalise, so they
  # are declared here and subtracted from the compartment-convention warnings
  # (same mechanism as FehlingKaschek_2019_trastuzumab_skbr3.R and the other
  # *_qsp.R models). The `auc_*` states integrate compartment IL-6 for the
  # negative-feedback and synthesis-inhibition terms.
  paper_specific_compartments <- c(
    "bcell_blood",
    "drug_cd20_blood",
    "drug_cd3_blood",
    "synapse_blood",
    "tactive_blood",
    "il6_blood",
    "auc_blood",
    "bcell_ln",
    "drug_cd20_ln",
    "drug_cd3_ln",
    "synapse_ln",
    "tactive_ln",
    "il6_ln",
    "auc_ln",
    "bcell_bm",
    "drug_cd20_bm",
    "drug_cd3_bm",
    "synapse_bm",
    "tactive_bm",
    "il6_bm",
    "auc_bm",
    "store_tcell",
    "store_mac"
  )
  paper_specific_parameters <- c(
    "biodist_bm",
    "biodist_ln",
    "fcd8_blood",
    "fcd8_bm",
    "fcd8_ln",
    "f_il6_tissue_to_serum",
    "lbcell_blood0",
    "lcs_mac0",
    "lcs_tcell0",
    "lkdact",
    "lmaxil6_mac",
    "lmaxil6_t",
    "lmt_mac",
    "lncd20",
    "lresist",
    "ltcell_blood0",
    "maxtumor",
    "cd3_per_cell",
    "ratio_b_bm",
    "ratio_b_ln",
    "ratio_t_bm",
    "ratio_t_ln"
  )

  compartmentData <- list(
    bcell_blood = list(analyte = "B cells", units = "cells/uL", specimen = "whole blood", verified = TRUE),
    central = list(analyte = "odronextamab", units = "pM", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "odronextamab", units = "pM", specimen = "serum", verified = TRUE),
    drug_cd20_blood = list(
      analyte = "odronextamab-CD20 complex",
      units = "pM",
      specimen = "whole blood",
      verified = TRUE
    ),
    drug_cd3_blood = list(
      analyte = "odronextamab-CD3 complex",
      units = "pM",
      specimen = "whole blood",
      verified = TRUE
    ),
    synapse_blood = list(
      analyte = "CD3-odronextamab-CD20 synapse",
      units = "pM",
      specimen = "whole blood",
      verified = TRUE
    ),
    tactive_blood = list(
      analyte = "activated cytotoxic T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    il6_blood = list(analyte = "interleukin-6", units = "pg/mL", specimen = "whole blood", verified = TRUE),
    auc_blood = list(
      analyte = "cumulative blood IL-6 exposure",
      units = "pg/mL*day",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell_ln = list(analyte = "B cells (incl. tumor)", units = "cells/uL", specimen = "lymph", verified = TRUE),
    drug_cd20_ln = list(analyte = "odronextamab-CD20 complex", units = "pM", specimen = "lymph", verified = TRUE),
    drug_cd3_ln = list(analyte = "odronextamab-CD3 complex", units = "pM", specimen = "lymph", verified = TRUE),
    synapse_ln = list(
      analyte = "CD3-odronextamab-CD20 synapse",
      units = "pM",
      specimen = "lymph",
      verified = TRUE
    ),
    tactive_ln = list(
      analyte = "activated cytotoxic T cells",
      units = "cells/uL",
      specimen = "lymph",
      verified = TRUE
    ),
    il6_ln = list(analyte = "interleukin-6", units = "pg/mL", specimen = "lymph", verified = TRUE),
    auc_ln = list(
      analyte = "cumulative lymph-node IL-6 exposure",
      units = "pg/mL*day",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell_bm = list(analyte = "B cells", units = "cells/uL", specimen = "tissue", verified = TRUE),
    drug_cd20_bm = list(analyte = "odronextamab-CD20 complex", units = "pM", specimen = "tissue", verified = TRUE),
    drug_cd3_bm = list(analyte = "odronextamab-CD3 complex", units = "pM", specimen = "tissue", verified = TRUE),
    synapse_bm = list(
      analyte = "CD3-odronextamab-CD20 synapse",
      units = "pM",
      specimen = "tissue",
      verified = TRUE
    ),
    tactive_bm = list(
      analyte = "activated cytotoxic T cells",
      units = "cells/uL",
      specimen = "tissue",
      verified = TRUE
    ),
    il6_bm = list(analyte = "interleukin-6", units = "pg/mL", specimen = "tissue", verified = TRUE),
    auc_bm = list(
      analyte = "cumulative bone-marrow IL-6 exposure",
      units = "pg/mL*day",
      specimen = "not applicable",
      verified = TRUE
    ),
    store_tcell = list(analyte = "IL-6 store, T cells", units = "pg/mL", specimen = "not applicable", verified = TRUE),
    store_mac = list(analyte = "IL-6 store, macrophages", units = "pg/mL", specimen = "not applicable", verified = TRUE)
  )

  # The model carries NO data covariates. Patient-to-patient heterogeneity is
  # expressed entirely through a virtual population: 24 structural parameters
  # and baseline states are sampled from the distributions in Supplementary
  # Table S2 (ranges below), and virtual twins are selected to match each
  # patient's IL-6 profile. The ini() defaults are the 133-VP cohort means
  # (the primary cohort calibrated to the original 1/20 mg regimen); vary them
  # per Table S2 to rebuild the virtual populations (see the vignette).
  covariatesDataExcluded <- list(
    SPD = list(
      description = "Baseline tumor burden, sum of the products of the longest perpendicular diameters of target lesions.",
      units = "cm^2",
      type = "continuous",
      notes = paste(
        "Not a data covariate: baseline SPD enters as the sampled parameter",
        "`spd0` (Table S2, log-normal, range 0-5e4, 133-VP mean 3663), which",
        "sets the initial lymph-node B-cell (tumor) concentration."
      )
    ),
    BCELL_BLOOD = list(
      description = "Baseline blood B-cell count.",
      units = "cells/uL",
      type = "continuous",
      notes = "Enters as sampled parameter `bcell_blood0` (Table S2, exponential, range 0-4000, 133-VP mean 128)."
    ),
    TCELL_BLOOD = list(
      description = "Baseline blood T-cell count.",
      units = "cells/uL",
      type = "continuous",
      notes = "Enters as sampled parameter `tcell_blood0` (Table S2, log-normal, range 0-8000, 133-VP mean 680)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = "133 virtual twins (1/20 mg step-up cohort) and 91 virtual twins (0.7/4/20 mg step-up cohort) selected from a 1000-member virtual population",
    n_studies = 2,
    disease_state = "Relapsed/refractory B-cell non-Hodgkin lymphoma (B-NHL; incl. follicular lymphoma and DLBCL)",
    dose_range = paste(
      "Intravenous step-up regimens: original 1/20 mg (0.5+0.5 mg week 1 split,",
      "10+10 mg week 2 split, then 160 mg weekly) and model-informed 0.7/4/20 mg",
      "(0.2+0.5 mg week 1, 2+2 mg week 2, 10+10 mg week 3, then 160 mg weekly)."
    ),
    regions = "Multicentre international (ELM-1 NCT02290951; ELM-2 NCT03888105)",
    notes = paste(
      "The paper reports no age, weight, sex or race distribution for the",
      "modeling cohorts. Virtual patients were built by sampling baseline",
      "blood B-cell counts (exponential), blood T-cell counts (log-normal) and",
      "baseline SPD (log-normal) fitted to the study population (Figure S1),",
      "together with 21 further structural parameters (Supplementary Table S2).",
      "Serum IL-6 is the modeled read-out; IL-6 was measured with the MSD",
      "V-PLEX proinflammatory panel (LLOQ 1.27 ng/L)."
    )
  )

  ini({
    # ================================================================
    # Transform policy. Supplementary Table S1 parameters are fixed
    # physiological / in-vitro constants -> fixed(). Supplementary Table S2
    # parameters are SAMPLED across the virtual population; their ini()
    # defaults are the 133-VP cohort means and they are log-transformed
    # (or bare for the (0,1)-bounded CD8 fractions) so a user re-centering
    # the typical value stays in range. None are "estimated" point
    # estimates in the popPK sense; all provenance is in the comments.
    # ================================================================

    # --- Odronextamab PK (Table S2 sampled; serum concentration states) ---
    lcl <- log(0.14)   ; label("Odronextamab catabolic (nonspecific) clearance (L/day)")   # Table S2 CL, 133-VP mean (range 0.04-0.24); kel = CL/Vc
    lvc <- log(4.75)   ; label("Central volume of distribution (L)")                        # Table S2 Vc, 133-VP mean (range 2.7-6.3)
    lvp <- log(2.90)   ; label("Peripheral volume of distribution (L)")                     # Table S2 Vp, 133-VP mean (range 2.35-3.5)
    lq  <- log(0.64)   ; label("Inter-compartmental clearance (L/day)")                     # Table S2 Q, 133-VP mean (range 0.1-1.5)

    # --- Fixed drug-target binding (Table S1, measured in vitro) ----------
    kd_cd20   <- fixed(102000) ; label("Odronextamab-CD20 affinity, 102 nM (pM)")           # Table S1 KDCD20
    kd_cd3    <- fixed(6200)   ; label("Odronextamab-CD3 affinity, 6.2 nM (pM)")            # Table S1 KDCD3
    koff_cd20 <- fixed(110.592); label("Odronextamab-CD20 dissociation rate (1/day)")       # Table S1 koffCD20 ~111/day (code 1.28e-3/s)
    koff_cd3  <- fixed(6.912)  ; label("Odronextamab-CD3 dissociation rate (1/day)")        # Table S1 koffCD3 ~6.9/day (code 8e-5/s)
    kdeg_complex <- fixed(0.025); label("Target-mediated degradation of drug-target complex (1/day)")  # Table S1 kdeg
    kdeg_synapse <- fixed(0.05) ; label("Target-mediated degradation of trimolecular synapse (1/day)") # Table S1 kdeg,S

    # --- Receptor numbers (CD3 fixed Table S1; CD20 sampled Table S2) -----
    cd3_per_cell  <- fixed(100000) ; label("CD3 molecules per T cell (molecules/cell)")             # Table S1 NCD3
    lncd20 <- log(394684)  ; label("CD20 molecules per malignant B cell (molecules/cell)")  # Table S2 NCD20, 133-VP mean (range 3500-679000)

    # --- Fixed biodistribution and tissue cell ratios (Table S1) ----------
    biodist_ln <- fixed(0.0846); label("Fraction of systemic odronextamab in lymph node (fraction)")  # Table S1 fOD_LN
    biodist_bm <- fixed(0.0725); label("Fraction of systemic odronextamab in bone marrow (fraction)") # Table S1 fOD_BM
    ratio_b_ln <- fixed(3200)  ; label("B-cell concentration ratio, lymph node to blood (unitless)")  # Table S1 R_B_LN2B
    ratio_t_ln <- fixed(853)   ; label("T-cell concentration ratio, lymph node to blood (unitless)")  # Table S1 R_T_LN2B
    ratio_b_bm <- fixed(59)    ; label("B-cell concentration ratio, bone marrow to blood (unitless)") # Table S1 R_B_BM2B
    ratio_t_bm <- fixed(14)    ; label("T-cell concentration ratio, bone marrow to blood (unitless)") # Table S1 R_T_BM2B

    # --- T-cell activation / proliferation / resistance (Table S2) --------
    lkact  <- log(0.006)  ; label("T-cell activation rate from synapse (1/day)")            # Table S2 k_act, 133-VP mean (range 1.1e-5-0.011)
    lkgrow_act <- log(0.011) ; label("Activated T-cell proliferation rate (1/day)")            # Table S2 k_g,act, 133-VP mean (range 0.001-0.02)
    lkdact <- log(0.64)   ; label("Activated T-cell death rate (1/day)")                    # Table S2 k_d,act, 133-VP mean (range 0.1-1)
    lresist <- log(0.006) ; label("Rate of time-dependent T-cell cytotoxic resistance (1/day)")  # Table S2 r, 133-VP mean (range 0.001-0.01)
    fcd8_blood <- 0.34    ; label("Fraction of blood T cells that are CD8+ (fraction)")      # Table S2 fCD8_B, 133-VP mean (range 0.1-0.6)
    fcd8_ln    <- 0.36    ; label("Fraction of lymph-node T cells that are CD8+ (fraction)") # Table S2 fCD8_LN, 133-VP mean (range 0.26-0.46)
    fcd8_bm    <- 0.092   ; label("Fraction of bone-marrow T cells that are CD8+ (fraction)")# Table S2 fCD8_BM, 133-VP mean (range 0.05-0.15)

    # --- B-cell growth and T-cell-mediated killing (Table S2) -------------
    lkgrow_b_blood <- log(0.008) ; label("B-cell growth rate, blood (1/day)")                   # Table S2 k_g,B B, 133-VP mean (range 1e-4-0.015)
    lkgrow_b_ln    <- log(0.016) ; label("B-cell (tumor) growth rate, lymph node (1/day)")      # Table S2 k_g,B LN, 133-VP mean (range 1e-4-0.03)
    lkgrow_b_bm    <- log(0.0050); label("B-cell growth rate, bone marrow (1/day)")             # Table S2 k_g,B BM, 133-VP mean (range 1e-4-0.15)
    lkkill_blood <- log(0.40) ; label("B-cell killing rate, blood (1/day)")                  # Table S2 kkill B, 133-VP mean (range 0.01-1)
    lkkill_ln    <- log(0.0010); label("B-cell killing rate, lymph node (1/day)")            # Table S2 kkill LN, 133-VP mean (range 5e-4-1.5e-3)
    lkkill_bm    <- log(0.086); label("B-cell killing rate, bone marrow (1/day)")            # Table S2 kkill BM, 133-VP mean (range 1e-3-0.15)
    maxtumor <- fixed(1e5)    ; label("Lymph-node tumor carrying capacity, Gompertz (cells/uL)")  # Table S1 Maxtumor (arbitrary)

    # --- IL-6 release, feedback and macrophage secondary release (Table S2)-
    lmaxil6_t   <- log(0.91)  ; label("Maximum IL-6 release rate from T-cell store (1/day)")     # Table S2 MaxIL6_T, 133-VP mean (half-normal 0-1.2)
    lmaxil6_mac <- log(4.91)  ; label("Maximum IL-6 release rate from macrophage store (1/day)") # Table S2 MaxIL6_M, 133-VP mean (range 1-10)
    lksyn       <- log(45.83) ; label("Synthesis rate of T-cell IL-6 store (1/day)")             # Table S2 ksyn, 133-VP mean (range 1-100)
    lic50_inh   <- log(51.5)  ; label("Integrated-IL-6 giving 50% inhibition of T-cell release (pg/mL*day)")  # Table S2 IC50_inh, 133-VP mean (range 1-100)
    lic50_syn   <- log(42.9)  ; label("Integrated-IL-6 giving 50% inhibition of store synthesis (pg/mL*day)") # Table S2 IC50_syn, 133-VP mean (range 1-100)
    lmt_mac     <- log(5938)  ; label("IL-6 threshold for macrophage release logistic (pg/mL)")  # Table S2 MT, 133-VP mean (range 1000-10000)
    kdeg_il6    <- fixed(99.8132); label("IL-6 degradation rate, 10-min half-life (1/day)")      # Table S1 kdeg,IL6 (10-min half-life; code 99.8132/day)

    # --- Baseline states sampled per virtual patient (Table S2) -----------
    lcs_tcell0   <- log(2264577); label("Initial IL-6 store in T cells (pg/mL)")              # Table S2 CS_T0, 133-VP mean (range 1e4-1e7)
    lcs_mac0     <- log(4771228); label("Initial IL-6 store in macrophages (pg/mL)")          # Table S2 CS_M0, 133-VP mean (range 1e4-1e7)
    lbcell_blood0 <- log(128)   ; label("Baseline blood B-cell count (cells/uL)")             # Table S2 BB0, 133-VP mean (exponential, range 0-4000)
    ltcell_blood0 <- log(680)   ; label("Baseline blood T-cell count (cells/uL)")             # Table S2 TB0, 133-VP mean (log-normal, range 0-8000)
    lrbase_tumor_burden        <- log(3663)   ; label("Baseline tumor burden SPD (cm^2)")                   # Table S2 SPD0, 133-VP mean (log-normal, range 0-5e4)

    # --- Fixed IL-6 serum read-out geometry (Table S1 / Data S1) ----------
    f_il6_tissue_to_serum   <- fixed(0.3)   ; label("Fraction of tissue IL-6 reaching the central serum read-out (fraction)")  # Table S1 fIL6
    v_lymph_node    <- fixed(0.2702); label("Lymph node volume (L)")                                   # Table S1 VLN
    v_bone_marrow    <- fixed(1.75)  ; label("Bone marrow volume (L)")                                   # Table S1 VBM
    v_blood <- fixed(5)     ; label("Blood volume (L)")                                          # Data S1 VBlood

    # --- Residual error (simulation-only QSP model; none reported) --------
    # Single endpoint on the drug concentration, matching the Betts-family QSP
    # precedent (e.g. Poels_2025_elranatamab_qsp): the scientifically primary
    # serum-IL-6 read-out and the tumor burden are returned as plain computed
    # output columns (il6Serum, tumorLN) rather than as separate endpoints, so
    # observation records need no per-output dvid tagging.
    propSd <- fixed(0); label("Proportional residual error on odronextamab; not reported (fraction)")  # simulation-only QSP
  })

  model({
    # ================================================================
    # 1. Constants and individual parameters
    # ================================================================
    avogadro <- 6.022e23
    # (molecules/cell) x (cells/uL) -> pM: /Avogadro (mol) x 1e6 uL/L x 1e12 pmol/mol
    cell_to_pm <- 1e18 / avogadro

    cl  <- exp(lcl)
    vc  <- exp(lvc)
    vp  <- exp(lvp)
    q   <- exp(lq)
    ncd20 <- exp(lncd20)

    kact   <- exp(lkact)
    kgrow_act <- exp(lkgrow_act)
    kdact  <- exp(lkdact)
    resist <- exp(lresist)

    kgrow_b_blood <- exp(lkgrow_b_blood)
    kgrow_b_ln    <- exp(lkgrow_b_ln)
    kgrow_b_bm    <- exp(lkgrow_b_bm)
    kkill_blood <- exp(lkkill_blood)
    kkill_ln    <- exp(lkkill_ln)
    kkill_bm    <- exp(lkkill_bm)

    maxil6_t   <- exp(lmaxil6_t)
    maxil6_mac <- exp(lmaxil6_mac)
    ksyn       <- exp(lksyn)
    ic50_inh   <- exp(lic50_inh)
    ic50_syn   <- exp(lic50_syn)
    mt_mac     <- exp(lmt_mac)

    cs_tcell0    <- exp(lcs_tcell0)
    cs_mac0      <- exp(lcs_mac0)
    bcell_blood0 <- exp(lbcell_blood0)
    tcell_blood0 <- exp(ltcell_blood0)
    rbase_tumor_burden         <- exp(lrbase_tumor_burden)

    # Micro-constants (concentration-based two-compartment PK)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    # Free-drug association rates from affinity and dissociation (1/pM/day)
    kon_cd20 <- koff_cd20 / kd_cd20
    kon_cd3  <- koff_cd3 / kd_cd3

    # ================================================================
    # 2. Target (receptor) concentrations (pM). Baseline T-cell count is
    #    constant (naive-T pool assumed in steady supply); B-cell counts are
    #    dynamic states. Tissue T-cell counts scale by the fixed ratios.
    # ================================================================
    ag_cd20_blood <- ncd20 * bcell_blood * cell_to_pm
    ag_cd3_blood  <- cd3_per_cell * tcell_blood0 * cell_to_pm
    ag_cd20_ln    <- ncd20 * bcell_ln * cell_to_pm
    ag_cd3_ln     <- cd3_per_cell * tcell_blood0 * ratio_t_ln * cell_to_pm
    ag_cd20_bm    <- ncd20 * bcell_bm * cell_to_pm
    ag_cd3_bm     <- cd3_per_cell * tcell_blood0 * ratio_t_bm * cell_to_pm

    # Time-dependent T-cell resistance factor. The MATLAB solve restarts each
    # dosing interval with a `clock` offset so the argument is the time since
    # the first dose; on rxode2's single continuous axis that is simply `t`
    # (valid when the first dose is at t = 0).
    resist_decay <- exp(-resist * t)

    # Integrated-IL-6 negative feedback on T-cell release, per compartment.
    ih_blood <- auc_blood / (ic50_inh + auc_blood)
    ih_ln    <- auc_ln / (ic50_inh + auc_ln)
    ih_bm    <- auc_bm / (ic50_inh + auc_bm)
    auc_total  <- auc_blood + auc_ln + auc_bm

    # Macrophage logistic release gate (steepness 50 pg/mL, from Data S1)
    mac_gate_blood <- expit((il6_blood - mt_mac) / 50)
    mac_gate_ln <- expit((il6_ln - mt_mac) / 50)
    mac_gate_bm <- expit((il6_bm - mt_mac) / 50)

    # ================================================================
    # 3. Blood compartment ODEs (Data S1 Eqs for x3,x5-x10,x22-x23)
    # ================================================================
    d/dt(bcell_blood) <- kgrow_b_blood * bcell_blood0 - kgrow_b_blood * bcell_blood -
      kkill_blood * tactive_blood * bcell_blood

    d/dt(central) <- -kon_cd20 * ag_cd20_blood * central - kon_cd3 * ag_cd3_blood * central +
      koff_cd20 * drug_cd20_blood + koff_cd3 * drug_cd3_blood -
      kel * central - k12 * central + k21 * vp / vc * peripheral1

    d/dt(peripheral1) <- k12 * vc / vp * central - k21 * peripheral1

    d/dt(drug_cd20_blood) <- kon_cd20 * ag_cd20_blood * central - koff_cd20 * drug_cd20_blood -
      kon_cd3 * ag_cd3_blood * drug_cd20_blood + koff_cd3 * synapse_blood -
      kdeg_complex * drug_cd20_blood

    d/dt(drug_cd3_blood) <- kon_cd3 * ag_cd3_blood * central - koff_cd3 * drug_cd3_blood -
      kon_cd20 * ag_cd20_blood * drug_cd3_blood + koff_cd20 * synapse_blood -
      kdeg_complex * drug_cd3_blood

    d/dt(synapse_blood) <- kon_cd20 * drug_cd3_blood * ag_cd20_blood +
      kon_cd3 * drug_cd20_blood * ag_cd3_blood -
      (koff_cd20 + koff_cd3) * synapse_blood - kdeg_synapse * synapse_blood

    d/dt(tactive_blood) <- fcd8_blood * kact * synapse_blood +
      kgrow_act * tactive_blood * resist_decay - kdact * tactive_blood

    d/dt(il6_blood) <- maxil6_t * synapse_blood * (1 - ih_blood) * store_tcell +
      maxil6_mac * store_mac * mac_gate_blood - kdeg_il6 * il6_blood
    d/dt(auc_blood) <- il6_blood

    # ================================================================
    # 4. Lymph node compartment ODEs (Data S1 Eqs for x12-x16,x24-x25).
    #    Tissue drug concentration is biodist_ln * serum (fixed fraction).
    #    Tumor B cells grow Gompertz toward `maxtumor`; killing carries the
    #    time-dependent resistance decay.
    # ================================================================
    bcell_ln_pos <- max(bcell_ln, 1e-30) # guard the log at the lower bound
    d/dt(bcell_ln) <- kgrow_b_ln * bcell_ln * log(maxtumor / bcell_ln_pos) -
      kkill_ln * tactive_ln * bcell_ln * resist_decay

    d/dt(drug_cd20_ln) <- kon_cd20 * ag_cd20_ln * biodist_ln * central - koff_cd20 * drug_cd20_ln -
      kon_cd3 * ag_cd3_ln * drug_cd20_ln + koff_cd3 * synapse_ln - kdeg_complex * drug_cd20_ln

    d/dt(drug_cd3_ln) <- kon_cd3 * ag_cd3_ln * biodist_ln * central - koff_cd3 * drug_cd3_ln -
      kon_cd20 * ag_cd20_ln * drug_cd3_ln + koff_cd20 * synapse_ln - kdeg_complex * drug_cd3_ln

    d/dt(synapse_ln) <- kon_cd20 * drug_cd3_ln * ag_cd20_ln +
      kon_cd3 * drug_cd20_ln * ag_cd3_ln -
      (koff_cd20 + koff_cd3) * synapse_ln - kdeg_synapse * synapse_ln

    d/dt(tactive_ln) <- fcd8_ln * kact * synapse_ln +
      kgrow_act * tactive_ln * resist_decay - kdact * tactive_ln

    d/dt(il6_ln) <- maxil6_t * synapse_ln * (1 - ih_ln) * store_tcell +
      maxil6_mac * store_mac * mac_gate_ln - kdeg_il6 * il6_ln
    d/dt(auc_ln) <- il6_ln

    # ================================================================
    # 5. Bone marrow compartment ODEs (Data S1 Eqs for x17-x21,x26-x27).
    #    Homeostatic B-cell balance: growth toward baseline, apoptosis of
    #    the current pool, T-cell killing. Drug conc = biodist_bm * serum.
    # ================================================================
    d/dt(bcell_bm) <- kgrow_b_bm * bcell_blood0 * ratio_b_bm - kgrow_b_bm * bcell_bm -
      kkill_bm * tactive_bm * bcell_bm

    d/dt(drug_cd20_bm) <- kon_cd20 * ag_cd20_bm * biodist_bm * central - koff_cd20 * drug_cd20_bm -
      kon_cd3 * ag_cd3_bm * drug_cd20_bm + koff_cd3 * synapse_bm - kdeg_complex * drug_cd20_bm

    d/dt(drug_cd3_bm) <- kon_cd3 * ag_cd3_bm * biodist_bm * central - koff_cd3 * drug_cd3_bm -
      kon_cd20 * ag_cd20_bm * drug_cd3_bm + koff_cd20 * synapse_bm - kdeg_complex * drug_cd3_bm

    d/dt(synapse_bm) <- kon_cd20 * drug_cd3_bm * ag_cd20_bm +
      kon_cd3 * drug_cd20_bm * ag_cd3_bm -
      (koff_cd20 + koff_cd3) * synapse_bm - kdeg_synapse * synapse_bm

    d/dt(tactive_bm) <- fcd8_bm * kact * synapse_bm +
      kgrow_act * tactive_bm * resist_decay - kdact * tactive_bm

    d/dt(il6_bm) <- maxil6_t * synapse_bm * (1 - ih_bm) * store_tcell +
      maxil6_mac * store_mac * mac_gate_bm - kdeg_il6 * il6_bm
    d/dt(auc_bm) <- il6_bm

    # ================================================================
    # 6. Shared cytokine pools (Data S1 Eqs for x29,x30).
    #    T-cell store is synthesized toward its initial capacity, inhibited by
    #    total integrated IL-6, and depleted by release in all three tissues.
    #    Macrophage store is only depleted (secondary release).
    # ================================================================
    d/dt(store_tcell) <- ksyn * (cs_tcell0 - store_tcell) * (1 - auc_total / (ic50_syn + auc_total)) -
      maxil6_t * synapse_ln * (1 - ih_ln) * store_tcell -
      maxil6_t * synapse_blood * (1 - ih_blood) * store_tcell -
      maxil6_t * synapse_bm * (1 - ih_bm) * store_tcell

    d/dt(store_mac) <- -maxil6_mac * store_mac * mac_gate_bm -
      maxil6_mac * store_mac * mac_gate_ln -
      maxil6_mac * store_mac * mac_gate_blood

    # ================================================================
    # 7. Dose-level scaling. Odronextamab is dosed in mg into `central`;
    #    1 mg = 6490 pmol, divided by Vc gives the pM increment (Data S1).
    # ================================================================
    f(central) <- 6490 / vc

    # ================================================================
    # 8. Initial conditions (Data S1 Figure driver). Baseline blood B-cell
    #    count is floored at 1 cell/uL for the tissue initial conditions, as
    #    in the code (B = 0 would empty the lymph-node and marrow pools).
    # ================================================================
    bcell_floor <- max(bcell_blood0, 1)
    bcell_blood(0) <- bcell_blood0
    central(0) <- 0
    peripheral1(0) <- 0
    drug_cd20_blood(0) <- 0
    drug_cd3_blood(0) <- 0
    synapse_blood(0) <- 0
    tactive_blood(0) <- 0
    il6_blood(0) <- 0
    auc_blood(0) <- 0
    # Lymph-node B cells: tumor cells (2e8 cells/mL x SPD x 10 mm thickness)
    # plus circulating B cells scaled by the tissue ratio, per total LN volume
    # (tumor volume + 0.2702 L healthy lymph node, both in uL).
    bcell_ln(0) <- (2e6 * rbase_tumor_burden + bcell_floor * ratio_b_ln) / (10 * rbase_tumor_burden + 270200)
    drug_cd20_ln(0) <- 0
    drug_cd3_ln(0) <- 0
    synapse_ln(0) <- 0
    tactive_ln(0) <- 0
    il6_ln(0) <- 0
    auc_ln(0) <- 0
    bcell_bm(0) <- bcell_floor * ratio_b_bm
    drug_cd20_bm(0) <- 0
    drug_cd3_bm(0) <- 0
    synapse_bm(0) <- 0
    tactive_bm(0) <- 0
    il6_bm(0) <- 0
    auc_bm(0) <- 0
    store_tcell(0) <- cs_tcell0
    store_mac(0) <- cs_mac0

    # ================================================================
    # 9. Observations
    # ================================================================
    Cc <- central # odronextamab serum concentration (pM)
    # Serum IL-6 read-out: blood IL-6 plus a fraction of the tissue IL-6
    # amounts returned to the central blood volume (Data S1).
    il6Serum <- il6_blood + f_il6_tissue_to_serum * (il6_ln * v_lymph_node + il6_bm * v_bone_marrow) / v_blood # pg/mL = ng/L
    tumorLN <- bcell_ln # lymph-node B-cell (tumor) burden (cells/uL)

    Cc ~ prop(propSd)
  })
}
