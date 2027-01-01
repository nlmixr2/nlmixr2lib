Kheifetz_2019_thrombopoiesis <- function() {
  description <- "Human. Quantitative systems pharmacology (QSP) mechanistic model of bone-marrow thrombopoiesis and circulating platelet dynamics during multi-cyclic chemotherapy: coupled osteoblast/osteoclast capacity, quiescent/active stem cells, megakaryocyte-progenitor (CM) maturation, ploidy-resolved megakaryocytes, proplatelets, age-structured spleen and circulating platelets, endogenous and pegylated thrombopoietin (TPO) PK/PD, and cyclophosphamide/doxorubicin/etoposide/procarbazine toxicity"
  reference <- "Kheifetz Y, Scholz M. Modeling individual time courses of thrombopoiesis during multi-cyclic chemotherapy. PLoS Comput Biol. 2019;15(3):e1006775. doi:10.1371/journal.pcbi.1006775"
  vignette <- "Kheifetz_2019_thrombopoiesis"

  # Compartments receiving external doses: pegylated-TPO injection (tpg0) and the
  # four chemotherapy central compartments (concentrations in mg/L).
  dosing <- c("tpg0", "cyclo", "doxo1", "etop1", "procar")

  # Issue #482: what each ODE state holds. Counts are in a single internal scale
  # pinned by the baseline circulating platelet count PLT_BASE (10^9 cells/L):
  # the steady-state recursion (S10 Appendix) scales every marrow compartment to
  # the platelet-production chain, so marrow-cell "counts" are relative to that
  # scale, not absolute cell numbers. TPO states are relative concentrations
  # (1 = endogenous steady state). verified = TRUE (traced to the source).
  compartmentData <- list(
    coc = list(analyte = "osteoclast", units = NA_character_, specimen = "tissue", verified = TRUE),
    cob = list(analyte = "osteoblast", units = NA_character_, specimen = "tissue", verified = TRUE),
    ostloss = list(
      analyte = "osteoblast/osteoclast chemotherapy loss",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    sact = list(
      analyte = "active (proliferating) hematopoietic stem cell",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    sdorm = list(
      analyte = "dormant (quiescent) hematopoietic stem cell",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cm1 = list(
      analyte = "megakaryocyte colony-forming unit, transit 1 (TPO-dependent)",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cm2 = list(
      analyte = "megakaryocyte colony-forming unit, transit 2",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cm3 = list(
      analyte = "megakaryocyte colony-forming unit, transit 3",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cm4 = list(
      analyte = "megakaryocyte colony-forming unit, transit 4",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cm5 = list(
      analyte = "megakaryocyte colony-forming unit, transit 5",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    cm6 = list(
      analyte = "megakaryocyte colony-forming unit, transit 6",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m2 = list(
      analyte = "active megakaryocyte, ploidy 2N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m4 = list(
      analyte = "active megakaryocyte, ploidy 4N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m8 = list(
      analyte = "active megakaryocyte, ploidy 8N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m16 = list(
      analyte = "active megakaryocyte, ploidy 16N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m32 = list(
      analyte = "active megakaryocyte, ploidy 32N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m64 = list(
      analyte = "active megakaryocyte, ploidy 64N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    m128 = list(
      analyte = "active megakaryocyte, ploidy 128N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    d8 = list(
      analyte = "dormant megakaryocyte, ploidy 8N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    d16 = list(
      analyte = "dormant megakaryocyte, ploidy 16N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    d32 = list(
      analyte = "dormant megakaryocyte, ploidy 32N",
      units = NA_character_,
      specimen = "tissue",
      verified = TRUE
    ),
    pplt = list(analyte = "proplatelet", units = NA_character_, specimen = "tissue", verified = TRUE),
    plc1 = list(
      analyte = "circulating platelet, age 1 (youngest)",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    plc2 = list(
      analyte = "circulating platelet, age 2",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    plc3 = list(
      analyte = "circulating platelet, age 3",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    plc4 = list(
      analyte = "circulating platelet, age 4",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    plc5 = list(
      analyte = "circulating platelet, age 5",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    plc6 = list(
      analyte = "circulating platelet, age 6",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    plc7 = list(
      analyte = "circulating platelet, age 7 (oldest)",
      units = "10^9 cells/L",
      specimen = "blood cell",
      verified = TRUE
    ),
    pls1 = list(
      analyte = "spleen platelet, age 1 (youngest)",
      units = "10^9 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    pls2 = list(analyte = "spleen platelet, age 2", units = "10^9 cells/L", specimen = "tissue", verified = TRUE),
    pls3 = list(analyte = "spleen platelet, age 3", units = "10^9 cells/L", specimen = "tissue", verified = TRUE),
    pls4 = list(analyte = "spleen platelet, age 4", units = "10^9 cells/L", specimen = "tissue", verified = TRUE),
    pls5 = list(analyte = "spleen platelet, age 5", units = "10^9 cells/L", specimen = "tissue", verified = TRUE),
    pls6 = list(analyte = "spleen platelet, age 6", units = "10^9 cells/L", specimen = "tissue", verified = TRUE),
    pls7 = list(
      analyte = "spleen platelet, age 7 (oldest)",
      units = "10^9 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    tpoe = list(
      analyte = "endogenous thrombopoietin (relative)",
      units = NA_character_,
      specimen = "plasma",
      verified = TRUE
    ),
    tpg0 = list(
      analyte = "pegylated TPO, subcutaneous injection depot",
      units = NA_character_,
      specimen = "administration site",
      verified = TRUE
    ),
    tpg1 = list(
      analyte = "pegylated TPO, lymphatic absorption transit",
      units = NA_character_,
      specimen = "administration site",
      verified = TRUE
    ),
    tpg2 = list(
      analyte = "pegylated TPO, central (relative)",
      units = NA_character_,
      specimen = "plasma",
      verified = TRUE
    ),
    delt = list(
      analyte = "delayed TPO action on megakaryocytes",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    delt32 = list(
      analyte = "delayed TPO action on ploidy-32 dormant megakaryocytes",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    cyclo = list(analyte = "cyclophosphamide", units = "mg/L", specimen = "plasma", verified = TRUE),
    doxo1 = list(analyte = "doxorubicin, central", units = "mg/L", specimen = "plasma", verified = TRUE),
    doxo2 = list(analyte = "doxorubicin, peripheral", units = "mg/L", specimen = "not applicable", verified = TRUE),
    etop1 = list(analyte = "etoposide, central", units = "mg/L", specimen = "plasma", verified = TRUE),
    etop2 = list(analyte = "etoposide, peripheral", units = "mg/L", specimen = "not applicable", verified = TRUE),
    procar = list(analyte = "procarbazine", units = "mg/L", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    PLT_BASE = list(
      description = "Subject baseline (pre-treatment) circulating platelet count. Sets the overall scale of the whole thrombopoiesis system: the steady-state recursion (Kheifetz 2019 S10 Appendix) scales every marrow and platelet compartment so that the summed circulating platelet count equals PLT_BASE. Reference value 250 (10^9/L), a typical healthy adult count (Harker 2000 cohort).",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Paper symbol PL_0. In Kheifetz 2019 each individual's PL_0 is the median of pre-treatment measurements (S13 Appendix, Eq. S.13.15); the packaged model treats it as a per-subject covariate driving the steady-state initial conditions.",
      source_name = "PL0"
    )
  )

  population <- list(
    n_subjects = 135,
    n_studies = 4,
    age_range = "elderly (NHL-B trial, aggressive non-Hodgkin lymphoma); plus 3 patients from Engel et al and 16 healthy adults from Harker et al",
    disease_state = "Aggressive (high-grade) non-Hodgkin lymphoma treated with CHOP-like multi-cyclic poly-chemotherapy (CHOP/CHOEP-14 and -21); calibration also used healthy adults (peg-TPO, Harker 2000) and thrombocytopenic patients (platelet labeling, Hanson & Slichter 1985)",
    dose_range = "CHOP-like regimens: cyclophosphamide, doxorubicin, etoposide (CHOEP), procarbazine (BEACOPP); 6 cycles of 14- or 21-day duration",
    regions = "Germany (German high-grade non-Hodgkin lymphoma trial group, NHL-B study)",
    notes = "Deterministic bio-mechanistic (QSP) model solved in Matlab (ode15s). 102 parameters total, 31 estimated; 22 population parameters plus a few per-subject parameters fitted by a bespoke likelihood that combines individual time series with population (literature) data (virtual participation). The 135 NHL-B patients had platelets measured over >=4 cycles with >=5 measurements per cycle. Megakaryocyte-progenitor (CM) and megakaryocyte transit times are fixed cell-cycle times; the osteoblast/osteoclast sub-model is adopted from Komarova et al 2003. The packaged model is the deterministic typical-value (population) form; see the vignette for the nine parameters the paper let vary between subjects."
  )

  # Non-canonical QSP parameter names declared for checkModelConventions().
  # Bespoke mechanistic ODE states (not canonical PK compartments) declared for checkModelConventions().
  paper_specific_compartments <- c(
    "coc",
    "cob",
    "ostloss",
    "sact",
    "sdorm",
    "cm1",
    "cm2",
    "cm3",
    "cm4",
    "cm5",
    "cm6",
    "m2",
    "m4",
    "m8",
    "m16",
    "m32",
    "m64",
    "m128",
    "d8",
    "d16",
    "d32",
    "pplt",
    "plc1",
    "plc2",
    "plc3",
    "plc4",
    "plc5",
    "plc6",
    "plc7",
    "pls1",
    "pls2",
    "pls3",
    "pls4",
    "pls5",
    "pls6",
    "pls7",
    "tpoe",
    "tpg0",
    "tpg1",
    "tpg2",
    "delt",
    "delt32",
    "cyclo",
    "doxo1",
    "doxo2",
    "etop1",
    "etop2",
    "procar"
  )

  paper_specific_parameters <- c(
    "oc_prod",
    "ob_prod",
    "oc_rem",
    "ob_rem",
    "cPD_Osteo",
    "dOsteoloss",
    "Tcycle",
    "kdorm_nor",
    "rkdorm_act",
    "bS_act",
    "pdelta",
    "bA_CM",
    "Tcycl_CM",
    "nCM_unreg",
    "prob_proplatelet_formation_normal",
    "bMKCp1",
    "bMKCp64",
    "prob_ploidy_transition",
    "Tdorm_MKC",
    "Tendo",
    "Trev8",
    "Trev16",
    "Trev32",
    "brev16",
    "brev32",
    "nptpcu",
    "kcirc",
    "f_circulating_platelet_youngest",
    "FrTPOdir",
    "wre_hat",
    "ke_cyclo",
    "CL_doxo",
    "V1_doxo",
    "Q_doxo",
    "V2_doxo",
    "ke_etop",
    "ke_proc",
    "pd_cyclo",
    "rpd_doxo",
    "rpd_etop",
    "pdr_MKC",
    "pdr_MKCimm"
  )

  ini({
    # ---- Osteoblast/osteoclast sub-model (Komarova et al 2003; S2 Table 1), rates /day -> /h ----
    oc_prod <- fixed(3 / 24); label("Osteoclast production rate (1/h)") # S2 Table 1: alpha1 = 3 cells/day
    ob_prod <- fixed(4 / 24); label("Osteoblast production rate (1/h)") # S2 Table 1: alpha2 = 4 /day
    oc_rem <- fixed(0.2 / 24); label("Osteoclast removal rate (1/h)") # S2 Table 1: beta1 = 0.2 /day
    ob_rem <- fixed(0.02 / 24); label("Osteoblast removal rate (1/h)") # S2 Table 1: beta2 = 0.02 /day
    kdecay_osteoblast_loss <- fixed(0.0197); label("Delay rate of chemotherapy effect on osteoblasts/osteoclasts (1/h)") # S2 Table 7: D_psi
    cPD_Osteo <- fixed(3.23e-4); label("Ratio of osteoblast/osteoclast to CM chemotherapy toxicity (unitless)") # S2 Table 7: c_PD,Osteo
    dOsteoloss <- fixed(1.42); label("Death rate of dormant cells from osteoblast loss (1/h)") # S2 Table 7: d_Osteoloss (IIV mean)

    # ---- Stem cell compartment (S2 Table 2) ----
    Tcycle <- fixed(24); label("Active stem-cell cycle time (h)") # S2 Table 2: T_cycle = 24 h
    kdorm_nor <- fixed(0.342); label("Steady-state active-to-dormant stem-cell transition rate (1/h)") # S2 Table 2: k_dorm,nor
    rkdorm_act <- fixed(182); label("Ratio kdorm_nor/kact for stem cells (unitless)") # S2 Table 2: fitted ratio = 182 (k_act derived)
    bS_act <- fixed(0.379); label("Steepness of stem-cell self-renewal feedback (unitless)") # S2 Table 2: b_S_act (IIV mean)
    pdelta <- fixed(0.4); label("Half-range of stem-cell self-renewal probability (unitless)") # S2 Table 2: p_delta

    # ---- CM (megakaryocyte-progenitor) compartment (S2 Table 3) ----
    bA_CM <- fixed(0.618); label("Steepness of TPO regulation of CM amplification (unitless)") # S2 Table 3: b_A_CM
    Tcycl_CM <- fixed(15); label("CM progenitor cell-cycle time (h)") # Methods / S7: CM cell-cycle = 15 h
    nCM_unreg <- fixed(7.87); label("Cell divisions in late TPO-independent CM stage (unitless)") # S2 Table 3: n_CM^unreg (IIV mean)

    # ---- MKC (megakaryocyte) compartment (S2 Table 4) ----
    prob_proplatelet_formation_normal <- fixed(0.102); label("Normal-TPO probability ploidy 8/16/32 MKC form proplatelets (unitless)") # S2 Table 4: p_1^nor
    bMKCp1 <- fixed(0.317); label("Steepness of proplatelet-formation probability regulation (unitless)") # S2 Table 4: b_MKC,p1
    bMKCp64 <- fixed(0.350); label("Steepness of ploidy-64 proplatelet-formation regulation (unitless)") # S2 Table 4: b_MKC,p64,1
    prob_ploidy_transition <- fixed(0.695); label("Probability of MKC transition to next ploidy (unitless)") # S2 Table 4: p_2
    Tdorm_MKC <- fixed(12); label("Active-to-dormant MKC transition time (h)") # S2 Table 4: T_dorm,MKC
    Tendo <- fixed(15); label("MKC endomitosis (ploidy-doubling) time (h)") # S2 Table 4 / Methods
    mtt_proplatelet <- fixed(3.70); label("Proplatelet compartment transit time (h)") # S2 Table 4: T_PP
    Trev8 <- fixed(75.0); label("Dormant-to-active transition time, ploidy 8 (h)") # S2 Table 4: T_rev_dorm,8^nor
    Trev16 <- fixed(477); label("Dormant-to-active transition time, ploidy 16 (h)") # S2 Table 4: T_rev_dorm,16^nor
    Trev32 <- fixed(328); label("Dormant-to-active transition time, ploidy 32 (h)") # S2 Table 4: T_rev_dorm,32^nor
    brev16 <- fixed(1.23); label("Steepness of dormant-to-active regulation, ploidy 16 (unitless)") # S2 Table 4: b_rev_dorm,16 (b_rev_dorm,8 = 0)
    brev32 <- fixed(2.34); label("Steepness of dormant-to-active regulation, ploidy 32 (unitless)") # S2 Table 4: b_rev_dorm,32

    # ---- Platelet compartments (S2 Table 5) ----
    nptpcu <- fixed(504); label("Platelets produced per MKC ploidy unit (cells)") # S2 Table 5: npt_pcu
    km_platelet_consumption <- fixed(1.6); label("Half-max platelet count for quasi-constant consumption (10^9/L)") # S2 Table 5: h_s
    vmax_platelet_consumption <- fixed(0.183); label("Maximum quasi-constant platelet consumption ((10^9/L)/h)") # S2 Table 5: k_s
    mtt_platelet <- fixed(261); label("Total platelet transit (lifespan) time (h)") # S2 Table 5: T_PL (IIV mean)
    kcirc <- fixed(0.33); label("Fraction of new platelets entering circulation vs spleen (unitless)") # S2 Table 5: k_circ
    f_circulating_platelet_youngest <- fixed(0.34); label("Youngest-age circulating platelet fraction (unitless)") # S11: g_1 (q = 2/3)

    # ---- TPO PK/PD (S2 Table 6) ----
    ka_pegylated_tpo <- fixed(0.0121); label("Pegylated-TPO absorption flux rate (1/h)") # S2 Table 6: q_TPO
    FrTPOdir <- fixed(0.347); label("Fraction of SC TPO injection reaching circulation directly (unitless)") # S2 Table 6: Fr_TPO,dir
    time_constant_tpo_elimination_nonspecific <- fixed(23.1); label("Unspecific TPO elimination transit time (h)") # S2 Table 6: T_TPO
    km_TPO <- fixed(0.264); label("TPO saturation constant of specific elimination (unitless)") # S2 Table 6: k_m,TPO (IIV mean)
    time_constant_tpo_effect <- fixed(37.1); label("Delayed TPO-effect transit time (h)") # S2 Table 6: T_Del
    time_constant_tpo_effect_ploidy32 <- fixed(107); label("Extra TPO-effect delay for ploidy-32 dormant MKC (h)") # S2 Table 6: T_Del,2^5
    wre_hat <- fixed(1.07); label("Normalized maximum TPO elimination per receptor (unitless)") # S2 Table 6 (IIV mean)

    # ---- Chemotherapy PK (S2 Table 7; S3 Appendix) ----
    ke_cyclo <- fixed(4.23 / 34.6); label("Cyclophosphamide elimination rate (1/h)") # S2 Table 7: CL/V1 = 4.23/34.6
    CL_doxo <- fixed(47.6); label("Doxorubicin clearance (L/h)") # S2 Table 7
    V1_doxo <- fixed(12.3); label("Doxorubicin central volume (L)") # S2 Table 7
    Q_doxo <- fixed(60.3); label("Doxorubicin intercompartmental clearance (L/h)") # S2 Table 7
    V2_doxo <- fixed(421); label("Doxorubicin peripheral volume (L)") # S2 Table 7
    ke_etop <- fixed(7.03); label("Etoposide elimination rate (1/h)") # S2 Table 7: k_e,etop
    k12_etop <- fixed(10.46); label("Etoposide central-to-peripheral rate (1/h)") # S2 Table 7: k_12,etop
    k21_etop <- fixed(9.81); label("Etoposide peripheral-to-central rate (1/h)") # S2 Table 7: k_21,etop
    ke_proc <- fixed(log(2) / 1); label("Procarbazine elimination rate (1/h)") # S2 Table 7: 60 min half-life

    # ---- Chemotherapy PD (S2 Table 7; S4 Appendix Table 1) ----
    pd_cyclo <- fixed(0.0134); label("Cyclophosphamide toxicity on stem/CM cells (L/(h*mg))") # S2 Table 7: pd_cyclo (IIV mean)
    rpd_doxo <- fixed(229.2); label("Doxorubicin-to-cyclophosphamide toxicity ratio (unitless)") # S4 Table 1: pd_doxo/pd_cyclo
    rpd_etop <- fixed(1.597); label("Etoposide-to-cyclophosphamide toxicity ratio (unitless)") # S4 Table 1: pd_etop/pd_cyclo
    pdr_MKC <- fixed(0.371); label("Mature-MKC to CM toxicity ratio (unitless)") # S2 Table 7 / S3 (S.3.5)
    pdr_MKCimm <- fixed(0.689); label("Immature-MKC to CM toxicity ratio (unitless)") # S2 Table 7 / S3 (S.3.5)
  })

  model({
    # Structural integer constants (fixed by the model architecture, not estimated)
    log2e <- log(2)
    recUnit <- 12140 / 8 # S9: TPO receptors per MKC cell unit (modal ploidy 16)
    # CM early-stage amplification bounds: 2^(n divisions), n in {0,1,6} (S2 Table 3)
    ACM_min <- 1
    ACM_nor <- 2
    ACM_max <- 64
    Limsig <- 7 # S2 Table 3 / S6: Z-function steepness limiter (fixed)
    qg <- 2 / 3 # S11: q, upper bound of age-fraction g_i
    nage <- 7 # S2 Table 5: n age sub-compartments of platelets (spleen and circulation)
    nCMe <- 1 # S2 Table 3: number of early (TPO-dependent) CM sub-compartments
    nCMl <- 5 # S2 Table 3: number of late (TPO-independent) CM sub-compartments
    kact <- kdorm_nor / rkdorm_act # S2 Table 2: k_act derived from k_dorm,nor and the fitted ratio
    brev8 <- 0 # S2 Table 4: b_rev_dorm,8 = 0

    # ===== Steady-state construction (S10/S11/S9 Appendices), from parameters + PLT_BASE =====
    # Osteoblast/osteoclast steady state (power-law balance of Komarova model)
    COC_nor <- (oc_prod / oc_rem) * sqrt(ob_rem / ob_prod)
    COB_nor <- (ob_prod / ob_rem) * COC_nor
    # MKC dormant and reverse rates (S10.15, S2 Table 4)
    kdorm8n <- (1 - prob_proplatelet_formation_normal) * (1 - prob_ploidy_transition) / Tdorm_MKC
    kdorm16n <- (1 - prob_proplatelet_formation_normal) * (1 - prob_ploidy_transition) / Tdorm_MKC
    kdorm32n <- (1 - prob_proplatelet_formation_normal) * (1 - prob_ploidy_transition) / Tdorm_MKC
    krev8n <- 1 / Trev8
    krev16n <- 1 / Trev16
    krev32n <- 1 / Trev32
    krev_max <- 1 # S4.6: k_rev_dorm^max = 1 /h
    # MKC steady-state distribution (S10.8-S10.16), seeded with active-P64 = 1
    aP64h <- 1
    aP32h <- Tendo / (prob_ploidy_transition * (1 - prob_proplatelet_formation_normal) * mtt_proplatelet) * aP64h
    dP32h <- kdorm32n / krev32n * aP32h
    aP16h <- Tendo / (prob_ploidy_transition * (1 - prob_proplatelet_formation_normal)) * (prob_ploidy_transition * (1 - prob_proplatelet_formation_normal) / Tendo + prob_proplatelet_formation_normal / mtt_proplatelet) * aP32h
    dP16h <- kdorm16n / krev16n * aP16h
    aP8h <- Tendo / (prob_ploidy_transition * (1 - prob_proplatelet_formation_normal)) * (prob_ploidy_transition * (1 - prob_proplatelet_formation_normal) / Tendo + prob_proplatelet_formation_normal / mtt_proplatelet) * aP16h
    dP8h <- kdorm8n / krev8n * aP8h
    aP2h <- Tendo * (prob_ploidy_transition * (1 - prob_proplatelet_formation_normal) / Tendo + prob_proplatelet_formation_normal / mtt_proplatelet) * aP8h
    aP4h <- aP2h
    PPh <- 4 * aP8h + 8 * aP16h + 16 * aP32h + 32 * aP64h
    # Platelet steady state (S11 spleen->circulation coefficients, S10.2-S10.6)
    TPLsub <- mtt_platelet / nage
    Ess <- vmax_platelet_consumption * PLT_BASE^(2 - 1) / (PLT_BASE^2 + km_platelet_consumption^2) # per-compartment quasi-constant elimination rate (Hill power = 2)
    ktot <- 1 / TPLsub + Ess
    g2 <- 2 * (qg - f_circulating_platelet_youngest) * 1 / (nage - 1) + f_circulating_platelet_youngest
    g3 <- 2 * (qg - f_circulating_platelet_youngest) * 2 / (nage - 1) + f_circulating_platelet_youngest
    g4 <- 2 * (qg - f_circulating_platelet_youngest) * 3 / (nage - 1) + f_circulating_platelet_youngest
    g5 <- 2 * (qg - f_circulating_platelet_youngest) * 4 / (nage - 1) + f_circulating_platelet_youngest
    g6 <- 2 * (qg - f_circulating_platelet_youngest) * 5 / (nage - 1) + f_circulating_platelet_youngest
    g7 <- 2 * (qg - f_circulating_platelet_youngest) * 6 / (nage - 1) + f_circulating_platelet_youngest
    G1 <- f_circulating_platelet_youngest / (1 - f_circulating_platelet_youngest)
    G2 <- g2 / (1 - g2)
    G3 <- g3 / (1 - g3)
    G4 <- g4 / (1 - g4)
    G5 <- g5 / (1 - g5)
    G6 <- g6 / (1 - g6)
    G7 <- g7 / (1 - g7)
    ksc1 <- ktot * (1 - kcirc) * (f_circulating_platelet_youngest / (1 - f_circulating_platelet_youngest)) - kcirc / TPLsub
    ksc2 <- ktot * (G2 - G1 / (ktot * TPLsub)) / (G1 + 1)
    ksc3 <- ktot * (G3 - G2 / (ktot * TPLsub)) / (G2 + 1)
    ksc4 <- ktot * (G4 - G3 / (ktot * TPLsub)) / (G3 + 1)
    ksc5 <- ktot * (G5 - G4 / (ktot * TPLsub)) / (G4 + 1)
    ksc6 <- ktot * (G6 - G5 / (ktot * TPLsub)) / (G5 + 1)
    ksc7 <- ktot * (G7 - G6 / (ktot * TPLsub)) / (G6 + 1)
    PLS1h <- nptpcu * TPLsub * (1 - kcirc) / (1 + TPLsub * ksc1)
    PLC1h <- nptpcu * kcirc / ktot + ksc1 / ktot * PLS1h
    PLS2h <- PLS1h / (1 + TPLsub * ksc2)
    PLC2h <- PLC1h / (ktot * TPLsub) + ksc2 / ktot * PLS2h
    PLS3h <- PLS2h / (1 + TPLsub * ksc3)
    PLC3h <- PLC2h / (ktot * TPLsub) + ksc3 / ktot * PLS3h
    PLS4h <- PLS3h / (1 + TPLsub * ksc4)
    PLC4h <- PLC3h / (ktot * TPLsub) + ksc4 / ktot * PLS4h
    PLS5h <- PLS4h / (1 + TPLsub * ksc5)
    PLC5h <- PLC4h / (ktot * TPLsub) + ksc5 / ktot * PLS5h
    PLS6h <- PLS5h / (1 + TPLsub * ksc6)
    PLC6h <- PLC5h / (ktot * TPLsub) + ksc6 / ktot * PLS6h
    PLS7h <- PLS6h / (1 + TPLsub * ksc7)
    PLC7h <- PLC6h / (ktot * TPLsub) + ksc7 / ktot * PLS7h
    sumPLCh <- PLC1h + PLC2h + PLC3h + PLC4h + PLC5h + PLC6h + PLC7h
    scalePL <- PLT_BASE / sumPLCh
    CPPout_nor <- scalePL * 1
    PP_nor <- CPPout_nor * mtt_proplatelet
    mkc_scale <- PP_nor / PPh
    # steady-state MKC counts (scaled to the platelet-production chain)
    m2_0 <- aP2h * mkc_scale
    m4_0 <- aP4h * mkc_scale
    m8_0 <- aP8h * mkc_scale
    m16_0 <- aP16h * mkc_scale
    m32_0 <- aP32h * mkc_scale
    m64_0 <- aP64h * mkc_scale
    d8_0 <- dP8h * mkc_scale
    d16_0 <- dP16h * mkc_scale
    d32_0 <- dP32h * mkc_scale
    totMKC_nor <- m2_0 + m4_0 + m8_0 + m16_0 + m32_0 + m64_0 + d8_0 + d16_0 + d32_0
    # CM steady state (amplifications at TPO_rel = 1; S10.18-S10.21, S5/S7)
    ACMi_nor <- exp((1 / nCMe) * log(ACM_nor))
    ACMlate <- exp((nCM_unreg / nCMl) * log2e)
    AinE <- (ACMi_nor - 1) / (log(ACMi_nor) / log2e) # S5.1 influx-amplification split
    AoutE <- ACMi_nor / AinE # S5.2 efflux-amplification split
    AinL <- (ACMlate - 1) / (log(ACMlate) / log2e)
    AoutL <- ACMlate / AinL
    TCM_E <- Tcycl_CM * log(ACMi_nor) / log2e
    TCM_E2 <- max(TCM_E, 0.1)
    TCM_L <- Tcycl_CM * log(ACMlate) / log2e
    TCM_L2 <- max(TCM_L, 0.1)
    CM6_0 <- TCM_L2 * m2_0 / (Tendo * AoutL)
    CM5_0 <- TCM_L2 * CM6_0 / (TCM_L2 * AinL * AoutL)
    CM4_0 <- TCM_L2 * CM5_0 / (TCM_L2 * AinL * AoutL)
    CM3_0 <- TCM_L2 * CM4_0 / (TCM_L2 * AinL * AoutL)
    CM2_0 <- TCM_L2 * CM3_0 / (TCM_L2 * AinL * AoutL)
    CM1_0 <- TCM_E2 * CM2_0 / (TCM_L2 * AinL * AoutE)
    Sact_0 <- Tcycle * CM1_0 / (TCM_E2 * AinE)
    Sdorm_0 <- Sact_0 * kdorm_nor / kact
    CS_act_nor <- Sact_0
    # TPO specific-elimination weights and endogenous synthesis alpha (S9, Eq. 29)
    wre <- wre_hat / (30 * PLT_BASE)
    wPLC <- wre * 30
    wm2 <- wre * 2 * recUnit
    wm4 <- wre * 4 * recUnit
    wm8 <- wre * 8 * recUnit
    wm16 <- wre * 16 * recUnit
    wm32 <- wre * 32 * recUnit
    wm64 <- wre * 64 * recUnit
    wm128 <- wre * 128 * recUnit
    wPP <- wre * recUnit
    Spec_ss <- wPLC * PLT_BASE + wm2 * m2_0 + wm4 * m4_0 + wm8 * (m8_0 + d8_0) + wm16 * (m16_0 + d16_0) + wm32 * (m32_0 + d32_0) + wm64 * m64_0 + wPP * PP_nor
    alpha <- 1 / time_constant_tpo_elimination_nonspecific + Spec_ss / (1 + km_TPO)

    # ===== Chemotherapy PK derived rates (S3.1) =====
    ke_doxo <- CL_doxo / V1_doxo
    k12_doxo <- Q_doxo / V1_doxo
    k21_doxo <- Q_doxo / V2_doxo
    pdS_cyclo <- pd_cyclo
    pdS_doxo <- rpd_doxo * pd_cyclo
    pdS_etop <- rpd_etop * pd_cyclo
    pdS_proc <- 0 # S2 Table 7 / Results: procarbazine PD effect unidentifiable, set to 0

    # ===== Time-varying regulation =====
    COBrel <- cob / COB_nor
    Capdor <- COBrel # Eq. 5: relative osteoblast count = bone-marrow capacity for dormant cells
    TPOrel <- tpoe + tpg2 # Eq. 26: total relative TPO
    # chemotherapy toxicity functions (Eq. 1): first-order depletion rates
    psiCM <- pdS_cyclo * cyclo + pdS_doxo * doxo1 + pdS_etop * etop1 + pdS_proc * procar
    psiS <- psiCM # S4.3: pdr_CM = 1 (same effect on active stem cells and CM)
    psiMKC <- pdr_MKC * psiCM
    psiMKCimm <- pdr_MKCimm * psiCM
    psiOsteo <- cPD_Osteo * psiCM

    # TPO-regulated CM amplification (Eq. 2-3, S7); modified Z-function via Trans_tanh
    TTx <- exp(Limsig * tanh(bA_CM * log(TPOrel) / Limsig))
    A_CM <- ACM_max - (ACM_max - ACM_min) * ((ACM_max - ACM_nor) / (ACM_max - ACM_min))^TTx
    Ain1 <- (A_CM - 1) / (log(A_CM) / log2e + 1e-12)
    Aout1 <- A_CM / Ain1
    TCM1a <- Tcycl_CM * log(A_CM) / log2e
    TCM1 <- max(TCM1a, 0.1)

    # TPO-regulated MKC proplatelet/endomitosis probabilities (S8)
    TTp <- exp(Limsig * tanh(bMKCp1 * log(delt) / Limsig))
    p1 <- 0 - (0 - 1) * ((0 - prob_proplatelet_formation_normal) / (0 - 1))^TTp # Z(delt; p1_min=1, p1_nor, p1_max=0)
    TTp64 <- exp(Limsig * tanh(bMKCp64 * log(delt) / Limsig))
    p64a <- 0 + (1 - 0) * exp(1 - TTp64) # Z_simp (S8.2), p64,1_min = 0
    p64 <- min(1, p64a)
    # TPO-regulated dormant->active MKC reactivation (Eq. 21, S6 Z-function; min = 0, max = 1)
    Z8 <- krev_max * (1 - (1 - (krev8n / krev_max))^(exp(Limsig * tanh(brev8 * log(delt) / Limsig))))
    Z16 <- krev_max * (1 - (1 - (krev16n / krev_max))^(exp(Limsig * tanh(brev16 * log(delt) / Limsig))))
    Z32 <- krev_max * (1 - (1 - (krev32n / krev_max))^(exp(Limsig * tanh(brev32 * log(delt32) / Limsig))))
    krev8 <- Z8 / Capdor
    krev16 <- Z16 / Capdor
    krev32 <- Z32 / Capdor
    kdorm8 <- (1 - p1) * (1 - prob_ploidy_transition) / Tdorm_MKC * Capdor # Eq. 20
    kdorm16 <- (1 - p1) * (1 - prob_ploidy_transition) / Tdorm_MKC * Capdor
    kdorm32 <- (1 - p1) * (1 - prob_ploidy_transition) / Tdorm_MKC * Capdor

    # stem-cell self-renewal probability (Eq. 9) and MKC feedback (Eq. 7-8)
    Sactrel <- sact / CS_act_nor
    pp <- pdelta * tanh(1 / (Sactrel^bS_act) - Sactrel^bS_act) + 0.5
    CTTBrel <- (m2 + m4 + m8 + m16 + m32 + m64 + m128 + d8 + d16 + d32) / totMKC_nor
    kdorm <- kdorm_nor * CTTBrel

    # ===== ODE system =====
    # Osteoblasts/osteoclasts and long-term chemotherapy loss (Eq. 4)
    d/dt(coc) <- oc_prod * coc^0.5 * cob^(-0.5) - oc_rem * coc - ostloss * coc
    d/dt(cob) <- ob_prod * coc - ob_rem * cob - ostloss * cob
    d/dt(ostloss) <- psiOsteo - kdecay_osteoblast_loss * ostloss
    # Stem cells (Eq. 6)
    d/dt(sact) <- (2 * pp - 1) * sact / Tcycle + kact * sdorm - Capdor * kdorm * sact - psiS * sact
    d/dt(sdorm) <- Capdor * kdorm * sact - (kact + dOsteoloss * ostloss * COBrel) * sdorm
    # CM maturation with split influx/efflux amplification (Eq. 11-12); cm1 TPO-regulated
    CSout <- 2 * (1 - pp) * sact / Tcycle
    d/dt(cm1) <- Ain1 * CSout - cm1 / TCM1 - psiCM * cm1
    d/dt(cm2) <- AinL * (Aout1 * cm1 / TCM1) - cm2 / TCM_L2 - psiCM * cm2
    d/dt(cm3) <- AinL * (AoutL * cm2 / TCM_L2) - cm3 / TCM_L2 - psiCM * cm3
    d/dt(cm4) <- AinL * (AoutL * cm3 / TCM_L2) - cm4 / TCM_L2 - psiCM * cm4
    d/dt(cm5) <- AinL * (AoutL * cm4 / TCM_L2) - cm5 / TCM_L2 - psiCM * cm5
    d/dt(cm6) <- AinL * (AoutL * cm5 / TCM_L2) - cm6 / TCM_L2 - psiCM * cm6
    CMout <- AoutL * cm6 / TCM_L2
    # Megakaryocytes by ploidy (Eq. 14-19)
    d/dt(m2) <- CMout - m2 / Tendo - psiMKCimm * m2
    d/dt(m4) <- m2 / Tendo - m4 / Tendo - psiMKCimm * m4
    d/dt(m8) <- (1 / Tendo) * m4 + krev8 * d8 - (prob_ploidy_transition * (1 - p1) / Tendo + p1 / mtt_proplatelet + kdorm8 + psiMKC) * m8
    d/dt(m16) <- prob_ploidy_transition * (1 - p1) / Tendo * m8 + krev16 * d16 - (prob_ploidy_transition * (1 - p1) / Tendo + p1 / mtt_proplatelet + kdorm16 + psiMKC) * m16
    d/dt(m32) <- prob_ploidy_transition * (1 - p1) / Tendo * m16 + krev32 * d32 - (prob_ploidy_transition * (1 - p1) / Tendo + p1 / mtt_proplatelet + kdorm32 + psiMKC) * m32
    d/dt(d8) <- kdorm8 * m8 - (krev8 + dOsteoloss * ostloss * COBrel) * d8
    d/dt(d16) <- kdorm16 * m16 - (krev16 + dOsteoloss * ostloss * COBrel) * d16
    d/dt(d32) <- kdorm32 * m32 - (krev32 + dOsteoloss * ostloss * COBrel) * d32
    d/dt(m64) <- prob_ploidy_transition * (1 - p1) / Tendo * m32 - ((1 - p64) / Tendo + p64 / mtt_proplatelet + psiMKC) * m64
    d/dt(m128) <- (1 - p64) / Tendo * m64 - (1 / mtt_proplatelet + psiMKC) * m128
    # Proplatelets (Eq. 23-24)
    d/dt(pplt) <- (1 / mtt_proplatelet) * (4 * m8 + 8 * m16 + 16 * m32 + 32 * m64 + 64 * m128) - pplt / mtt_proplatelet
    CPPout <- nptpcu * pplt / mtt_proplatelet
    # Circulating and spleen platelets with non-exponential consumption (Eq. 30-34)
    Circ <- plc1 + plc2 + plc3 + plc4 + plc5 + plc6 + plc7
    Equc <- vmax_platelet_consumption * Circ^2 / (Circ^2 + km_platelet_consumption^2)
    d/dt(plc1) <- kcirc * CPPout - plc1 / TPLsub + ksc1 * pls1 - (plc1 / Circ) * Equc
    d/dt(pls1) <- (1 - kcirc) * CPPout - pls1 / TPLsub - ksc1 * pls1
    d/dt(plc2) <- (plc1 - plc2) / TPLsub + ksc2 * pls2 - (plc2 / Circ) * Equc
    d/dt(pls2) <- (pls1 - pls2) / TPLsub - ksc2 * pls2
    d/dt(plc3) <- (plc2 - plc3) / TPLsub + ksc3 * pls3 - (plc3 / Circ) * Equc
    d/dt(pls3) <- (pls2 - pls3) / TPLsub - ksc3 * pls3
    d/dt(plc4) <- (plc3 - plc4) / TPLsub + ksc4 * pls4 - (plc4 / Circ) * Equc
    d/dt(pls4) <- (pls3 - pls4) / TPLsub - ksc4 * pls4
    d/dt(plc5) <- (plc4 - plc5) / TPLsub + ksc5 * pls5 - (plc5 / Circ) * Equc
    d/dt(pls5) <- (pls4 - pls5) / TPLsub - ksc5 * pls5
    d/dt(plc6) <- (plc5 - plc6) / TPLsub + ksc6 * pls6 - (plc6 / Circ) * Equc
    d/dt(pls6) <- (pls5 - pls6) / TPLsub - ksc6 * pls6
    d/dt(plc7) <- (plc6 - plc7) / TPLsub + ksc7 * pls7 - (plc7 / Circ) * Equc
    d/dt(pls7) <- (pls6 - pls7) / TPLsub - ksc7 * pls7
    # Endogenous + pegylated TPO (Eq. 25-28); degradation split by compartment fraction
    Inj <- ka_pegylated_tpo * FrTPOdir * tpg0 + ka_pegylated_tpo * tpg1
    Spec <- wPLC * Circ + wm2 * m2 + wm4 * m4 + wm8 * (m8 + d8) + wm16 * (m16 + d16) + wm32 * (m32 + d32) + wm64 * m64 + wm128 * m128 + wPP * pplt
    Degr <- TPOrel / time_constant_tpo_elimination_nonspecific + Spec * TPOrel / (1 + km_TPO * TPOrel)
    d/dt(tpg0) <- -ka_pegylated_tpo * (1 - FrTPOdir) * tpg0
    d/dt(tpg1) <- ka_pegylated_tpo * (1 - FrTPOdir) * tpg0 - ka_pegylated_tpo * tpg1
    d/dt(tpoe) <- alpha - (tpoe / TPOrel) * Degr
    d/dt(tpg2) <- Inj - (tpg2 / TPOrel) * Degr
    d/dt(delt) <- (TPOrel - delt) / time_constant_tpo_effect
    d/dt(delt32) <- (delt - delt32) / time_constant_tpo_effect_ploidy32
    # Chemotherapy PK (S3.2-S3.4): doses enter central compartments in mg/L
    d/dt(cyclo) <- -ke_cyclo * cyclo
    d/dt(doxo1) <- -ke_doxo * doxo1 - k12_doxo * doxo1 + k21_doxo * doxo2
    d/dt(doxo2) <- k12_doxo * doxo1 - k21_doxo * doxo2
    d/dt(etop1) <- -ke_etop * etop1 - k12_etop * etop1 + k21_etop * etop2
    d/dt(etop2) <- k12_etop * etop1 - k21_etop * etop2
    d/dt(procar) <- -ke_proc * procar

    # ===== Initial conditions (steady state from PLT_BASE and the parameters) =====
    coc(0) <- COC_nor
    cob(0) <- COB_nor
    ostloss(0) <- 0
    sact(0) <- Sact_0
    sdorm(0) <- Sdorm_0
    cm1(0) <- CM1_0
    cm2(0) <- CM2_0
    cm3(0) <- CM3_0
    cm4(0) <- CM4_0
    cm5(0) <- CM5_0
    cm6(0) <- CM6_0
    m2(0) <- m2_0
    m4(0) <- m4_0
    m8(0) <- m8_0
    m16(0) <- m16_0
    m32(0) <- m32_0
    m64(0) <- m64_0
    m128(0) <- 0
    d8(0) <- d8_0
    d16(0) <- d16_0
    d32(0) <- d32_0
    pplt(0) <- PP_nor
    plc1(0) <- scalePL * PLC1h
    plc2(0) <- scalePL * PLC2h
    plc3(0) <- scalePL * PLC3h
    plc4(0) <- scalePL * PLC4h
    plc5(0) <- scalePL * PLC5h
    plc6(0) <- scalePL * PLC6h
    plc7(0) <- scalePL * PLC7h
    pls1(0) <- scalePL * PLS1h
    pls2(0) <- scalePL * PLS2h
    pls3(0) <- scalePL * PLS3h
    pls4(0) <- scalePL * PLS4h
    pls5(0) <- scalePL * PLS5h
    pls6(0) <- scalePL * PLS6h
    pls7(0) <- scalePL * PLS7h
    tpoe(0) <- 1
    tpg0(0) <- 0
    tpg1(0) <- 0
    tpg2(0) <- 0
    delt(0) <- 1
    delt32(0) <- 1
    cyclo(0) <- 0
    doxo1(0) <- 0
    doxo2(0) <- 0
    etop1(0) <- 0
    etop2(0) <- 0
    procar(0) <- 0

    # ===== Observations =====
    PL <- Circ # total circulating platelet count (10^9/L)
    MKCtot <- m2 + m4 + m8 + m16 + m32 + m64 + m128 + d8 + d16 + d32 # total megakaryocytes
    TPOtot <- TPOrel # total relative TPO (endogenous + pegylated)
    OBrel <- cob / COB_nor # relative osteoblast count
  })
}
