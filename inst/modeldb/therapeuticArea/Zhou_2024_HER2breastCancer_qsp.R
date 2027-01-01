Zhou_2024_HER2breastCancer_qsp <- function() {
  description <- paste(
    "QSP. Quantitative systems pharmacology model of HER2-positive",
    "metastatic breast cancer coupling the ErbB receptor network to",
    "PI3K/AKT, Ras/MAPK and BTK signal transduction and to tumour",
    "growth, with five clinically approved therapeutics built in:",
    "the antibody-drug conjugates T-DM1 and T-DXd, the tyrosine",
    "kinase inhibitors lapatinib and pyrotinib, and capecitabine",
    "(with its 5'DFCR / 5'DFUR / 5-FU metabolite cascade).",
    "54 ODE states and 79 reactions: 18 PK states (ADC, naked",
    "antibody, released payload, drug-antibody ratio, and the two",
    "TKI and capecitabine disposition chains) plus 36 tumour-cell",
    "states (EGFR / HER2 / HER3 / HER4 monomers, EGF- and",
    "NRG1-driven homo- and heterodimers and their phosphorylated",
    "forms, Raf / ERK / PI3K / AKT / BTK phospho-cycles, an",
    "AKT-driven negative feedback on HER3 synthesis, receptor-",
    "mediated ADC binding, internalisation and payload release, and",
    "a logistic tumour-growth state). Default parameterisation is",
    "the in vivo SKBR3 mouse xenograft with T-DM1; in vitro and",
    "T-DXd, BT-474, NCI-N87 and ZR-75-1 alternates are given in the",
    "per-parameter comments and in population$notes.",
    "All parameters are literature constants or the authors'",
    "pattern-search calibration estimates; the paper reports no",
    "standard errors, no inter-individual variability and no",
    "residual-error model, so the model is deterministic.",
    sep = " "
  )
  reference <- paste(
    "Zhou YT, Chu JH, Zhao SH, Li GL, Fu ZY, Zhang SJ, Gao XH, Ma W,",
    "Shen K, Gao Y, Li W, Yin YM, Zhao C.",
    "Quantitative systems pharmacology modeling of HER2-positive",
    "metastatic breast cancer for translational efficacy evaluation",
    "and combination assessment across therapeutic modalities.",
    "Acta Pharmacol Sin. 2024;45(6):1287-1304.",
    "doi:10.1038/s41401-024-01232-9.",
    "Model compartments, species, initial conditions, parameters,",
    "reactions and the full ODE system are taken from Supplementary",
    "Table S1 (file 41401_2024_1232_MOESM2_ESM.xlsx, sheets",
    "Compartments / Species / Parameters / Reactions / Equations).",
    sep = " "
  )
  vignette <- "Zhou_2024_HER2breastCancer_qsp"

  # Every state below is a paper-mechanistic species from Supplementary
  # Table S1 sheet Species. rxode2 identifiers replace the supplement's
  # compartment-qualified names (e.g. Cell.[NRG1:E2:E3_p] -> NRG1_E2_E3p,
  # Vp_ADC.ADC -> adc_peripheral).
  paper_specific_compartments <- c(
    # --- pharmacokinetics -------------------------------------------
    "adc_central",
    "adc_peripheral",
    "mab_central",
    "mab_peripheral",
    "pl_central",
    "pl_peripheral",
    "dar",
    "cap_depot",
    "cap_central",
    "dfcr",
    "dfur",
    "fu",
    "lap_depot",
    "lap_central",
    "lap_peripheral",
    "pyr_depot",
    "pyr_central",
    "pyr_peripheral",
    # --- ErbB receptor network --------------------------------------
    "EGF",
    "NRG1",
    "E1",
    "E2",
    "E3",
    "E4",
    "EGF_E1",
    "EGF_E1_E2",
    "EGF_E1_E2p",
    "E2_E2",
    "E2_E2p",
    "E2_E3",
    "E2_E3p",
    "NRG1_E3",
    "NRG1_E2_E3",
    "NRG1_E2_E3p",
    "NRG1_E4",
    "NRG1_E2_E4",
    "NRG1_E2_E4p",
    # --- downstream signalling --------------------------------------
    "Raf",
    "Raf_p",
    "ERK",
    "ERK_p",
    "PI3K",
    "PI3K_p",
    "AKT",
    "AKT_p",
    "feedback",
    "BTK",
    "BTK_p",
    # --- tumour ADC handling and growth -----------------------------
    "ADC_ex",
    "ADC_E2",
    "ADC_E2_int",
    "PL_cell",
    "PL_ex",
    "Cells"
  )
  paper_specific_parameters <- c(
    "erk_0",
    "k_adc_central_adc_ex",
    "conc_reference_hill",
    "k_phosphorylation_egf_egfr_her2",
    "k_dephosphorylation_egf_egfr_her2",
    "k_phosphorylation_her2_her2",
    "k_dephosphorylation_her2_her2",
    "k_phosphorylation_her2_her3",
    "k_dephosphorylation_her2_her3",
    "k_phosphorylation_nrg1_her3_her2",
    "k_dephosphorylation_nrg1_her3_her2",
    "k_phosphorylation_nrg1_her4_her2",
    "k_dephosphorylation_nrg1_her4_her2",
    "cld_adc",
    "cld_pl",
    "kcl_adc_2",
    "k23_cap",
    "k34_cap",
    "k40_cap",
    "cld_lap",
    "cld_pyr",
    "kper_pl",
    "coef_activation_pi3k_her2_her3",
    "coef_activation_pi3k_nrg1_her3_her2",
    "coef_activation_pi3k_nrg1_her4_her2",
    "coef_activation_raf_egf_egfr_her2",
    "coef_activation_raf_her2_her2",
    "coef_activation_raf_her2_her3",
    "coef_activation_raf_nrg1_her3_her2",
    "coef_activation_raf_nrg1_her4_her2",
    "coef_growth_erk",
    "coef_growth_akt",
    "coef_growth_btk",
    "coef_activation_btk_nrg1_her3_her2",
    "coef_activation_btk_nrg1_her4_her2",
    "switch_tumor_present",
    "cellsmax",
    "cells0",
    "e2_e2_0",
    "e2_e2p_0",
    "e2_e3_0",
    "e2_e3p_0",
    "rafp_0",
    "erkp_0",
    "pi3kp_0",
    "aktp_0",
    "btk_0",
    "coef_activation_pi3k_egf_egfr_her2",
    "coef_activation_pi3k_her2_her2"
  )

  units <- list(
    time = "day",
    dosing = "nmol/L",
    concentration = "nM"
  )
  # NRG1 takes a zero-order infusion that stands in for NRG1 overexpression
  # (Figure 7h): the published system has no NRG1 synthesis.
  dosing <- c("lap_depot", "pyr_depot", "cap_depot", "adc_central", "NRG1")

  # Every state is a concentration (nmol/L) except dar (molecules of
  # payload per antibody) and Cells (tumour volume in mm3 in vivo, or a
  # relative cell number in vitro).  Source: Supplementary Table S1
  # sheets Species and Compartments.
  compartmentData <- list(
    adc_central = list(
      analyte = "conjugated ADC (T-DM1 or T-DXd)",
      units = "nmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    adc_peripheral = list(
      analyte = "conjugated ADC (T-DM1 or T-DXd)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    mab_central = list(analyte = "naked trastuzumab antibody", units = "nmol/L", specimen = "plasma", verified = TRUE),
    mab_peripheral = list(
      analyte = "naked trastuzumab antibody",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    pl_central = list(
      analyte = "released payload (DM1 or DXd)",
      units = "nmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    pl_peripheral = list(
      analyte = "released payload (DM1 or DXd)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    dar = list(
      analyte = "drug-antibody ratio",
      units = "molecules per antibody",
      specimen = "not applicable",
      verified = TRUE
    ),
    cap_depot = list(analyte = "capecitabine", units = "nmol/L", specimen = "administration site", verified = TRUE),
    cap_central = list(analyte = "capecitabine", units = "nmol/L", specimen = "plasma", verified = TRUE),
    dfcr = list(analyte = "5'-deoxy-5-fluorocytidine (5'DFCR)", units = "nmol/L", specimen = "plasma", verified = TRUE),
    dfur = list(analyte = "5'-deoxy-5-fluorouridine (5'DFUR)", units = "nmol/L", specimen = "plasma", verified = TRUE),
    fu = list(analyte = "5-fluorouracil", units = "nmol/L", specimen = "plasma", verified = TRUE),
    lap_depot = list(analyte = "lapatinib", units = "nmol/L", specimen = "administration site", verified = TRUE),
    lap_central = list(analyte = "lapatinib", units = "nmol/L", specimen = "plasma", verified = TRUE),
    lap_peripheral = list(analyte = "lapatinib", units = "nmol/L", specimen = "tissue", verified = TRUE),
    pyr_depot = list(analyte = "pyrotinib", units = "nmol/L", specimen = "administration site", verified = TRUE),
    pyr_central = list(analyte = "pyrotinib", units = "nmol/L", specimen = "plasma", verified = TRUE),
    pyr_peripheral = list(analyte = "pyrotinib", units = "nmol/L", specimen = "tissue", verified = TRUE),
    EGF = list(analyte = "epidermal growth factor", units = "nmol/L", specimen = "tumor", verified = TRUE),
    NRG1 = list(analyte = "neuregulin-1 (heregulin)", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E1 = list(analyte = "free EGFR (ErbB1)", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E2 = list(analyte = "free HER2 (ErbB2)", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E3 = list(analyte = "free HER3 (ErbB3)", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E4 = list(analyte = "free HER4 (ErbB4)", units = "nmol/L", specimen = "tumor", verified = TRUE),
    EGF_E1 = list(analyte = "EGF-bound EGFR", units = "nmol/L", specimen = "tumor", verified = TRUE),
    EGF_E1_E2 = list(analyte = "EGF:EGFR/HER2 heterodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    EGF_E1_E2p = list(
      analyte = "phospho-EGF:EGFR/HER2 heterodimer",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    E2_E2 = list(analyte = "HER2/HER2 homodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E2_E2p = list(analyte = "phospho-HER2/HER2 homodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E2_E3 = list(analyte = "HER2/HER3 heterodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    E2_E3p = list(analyte = "phospho-HER2/HER3 heterodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    NRG1_E3 = list(analyte = "NRG1-bound HER3", units = "nmol/L", specimen = "tumor", verified = TRUE),
    NRG1_E2_E3 = list(analyte = "NRG1:HER3/HER2 heterodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    NRG1_E2_E3p = list(
      analyte = "phospho-NRG1:HER3/HER2 heterodimer",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    NRG1_E4 = list(analyte = "NRG1-bound HER4", units = "nmol/L", specimen = "tumor", verified = TRUE),
    NRG1_E2_E4 = list(analyte = "NRG1:HER4/HER2 heterodimer", units = "nmol/L", specimen = "tumor", verified = TRUE),
    NRG1_E2_E4p = list(
      analyte = "phospho-NRG1:HER4/HER2 heterodimer",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    Raf = list(analyte = "inactive Raf", units = "nmol/L", specimen = "tumor", verified = TRUE),
    Raf_p = list(analyte = "phospho-Raf", units = "nmol/L", specimen = "tumor", verified = TRUE),
    ERK = list(analyte = "inactive ERK", units = "nmol/L", specimen = "tumor", verified = TRUE),
    ERK_p = list(analyte = "phospho-ERK", units = "nmol/L", specimen = "tumor", verified = TRUE),
    PI3K = list(analyte = "inactive PI3K", units = "nmol/L", specimen = "tumor", verified = TRUE),
    PI3K_p = list(analyte = "phospho-PI3K", units = "nmol/L", specimen = "tumor", verified = TRUE),
    AKT = list(analyte = "inactive AKT", units = "nmol/L", specimen = "tumor", verified = TRUE),
    AKT_p = list(analyte = "phospho-AKT", units = "nmol/L", specimen = "tumor", verified = TRUE),
    feedback = list(
      analyte = "AKT-driven negative-feedback protein acting on HER3 synthesis",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    BTK = list(analyte = "inactive BTK", units = "nmol/L", specimen = "tumor", verified = TRUE),
    BTK_p = list(analyte = "phospho-BTK", units = "nmol/L", specimen = "tumor", verified = TRUE),
    ADC_ex = list(
      analyte = "conjugated ADC in tumour extracellular space",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    ADC_E2 = list(analyte = "HER2-bound ADC", units = "nmol/L", specimen = "tumor", verified = TRUE),
    ADC_E2_int = list(analyte = "internalised ADC:HER2 complex", units = "nmol/L", specimen = "tumor", verified = TRUE),
    PL_cell = list(analyte = "intracellular released payload", units = "nmol/L", specimen = "tumor", verified = TRUE),
    PL_ex = list(
      analyte = "extracellular released payload in the tumour",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    Cells = list(
      analyte = "tumour burden",
      units = "mm3 in vivo or relative cell number in vitro",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list()

  population <- list(
    species = paste(
      "in vitro (SKBR3 primary; BT-474, NCI-N87 and ZR-75-1",
      "alternates) and mouse (BALB/c nude SKBR3 and BT-474 CDX,",
      "KPL4 CDX and a HER2-overexpressing PDX xenograft)"
    ),
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "HER2-positive breast cancer. Cell-level calibration used SKBR3",
      "(HER2 IHC 3+, 1.5e6 HER2 receptors per cell); generality was",
      "shown in BT-474 (IHC 3+), NCI-N87 (IHC 2+, 0.5e6 receptors) and",
      "ZR-75-1 (IHC 1+, 0.1e6 receptors). In vivo translation used",
      "SKBR3, KPL4 and BT-474 mouse xenografts plus a",
      "HER2-overexpressing PDX for T-DXd."
    ),
    dose_range = paste(
      "In vivo mouse regimens reproduced by the paper: lapatinib",
      "100 mg/kg PO daily, pyrotinib 10-30 mg/kg PO daily,",
      "capecitabine 200-400 mg/kg PO daily, T-DM1 0.2-20 mg/kg IV",
      "single dose, T-DXd 10 mg/kg IV single dose. The authors'",
      "in-house SKBR3 experiment treated from a starting tumour",
      "volume of about 80 mm3 for 14 days."
    ),
    regions = "Preclinical (Nanjing Medical University plus digitised literature datasets)",
    notes = paste(
      "Scenario-specific parameter sets from Supplementary Table S1.",
      "T-DXd instead of T-DM1: Vc_PL = 0.0416 L, Vp_ADC = 0.000896 L,",
      "Vp_PL = 0.02 L, CL_ADC = 0.000138 L/day, CL_PL = 1.61088 L/day,",
      "dar(0) = 8, kdec_ADC_1 = kdec_ADC_2 = 0.023 /day,",
      "kcl_ADC_2 = 0.1605 /day/molecule, kout_PL = 0,",
      "kper_PL = 0.0001 /min, p3 = 1e-14 /day, and in vivo",
      "w14 = 35, n14 = 1, km14 = 0.066.",
      "In vitro (SKBR3): umax = 0.1 /h, dmax = 0.01 /h,",
      "Cellsmax = 12 relative cells, Cells(0) = 1, km13 = 1,",
      "n13 = 0.1, km10 = 40000, n10 = 1, w15 = 2.3, and",
      "w14 / n14 / km14 = 3.2 / 2 / 0.07 (T-DM1) or",
      "2.66 / 1 / 0.066 (T-DXd).",
      "BT-474 CDX in vivo: umax = 0.014 /h, dmax = 0.0001 /h,",
      "km13 = 1.3, n13 = 0.3, w14 = 500, n14 = 0.8, km14 = 0.35.",
      "Other cell lines in vitro (E2(0) / E3(0) / E2_E2(0) /",
      "E2_E2p(0) / E2_E3(0) / E2_E3p(0) / ks2 / ks3 / feedback(0)):",
      "BT-474 as SKBR3; NCI-N87 = 264.8 / 52.85 / 107.9 / 168.1 /",
      "10.77 / 2.503 / 3.057 / 20.9 / 2.739;",
      "ZR-75-1 = 92.8 / 60.72 / 13.25 / 20.64 / 4.334 / 1.007 /",
      "0.46 / 19 / 0.08967, with the Raf / ERK / PI3K / AKT",
      "phospho-fractions in Supplementary Table S1 sheet Species.",
      "Per-cell-line in vitro growth and drug-potency parameters",
      "(km13 / n13 / km10 / w15, then T-DM1 w14 / n14 / km14):",
      "SKBR3 = 1 / 0.1 / 40000 / 2.3, then 3.2 / 2 / 0.07",
      "(T-DXd in SKBR3 = 2.66 / 1 / 0.066);",
      "BT-474 = 1.3 / 0.3 / 40000 / 2.3, then 1.2 / 2.7 / 0.04;",
      "NCI-N87 = 0.0741 / 0.1658 / 1000 / 5.7615, then",
      "3.7855 / 1 / 0.6279;",
      "ZR-75-1 = 0.0675 / 0.1025 / 127090 / 9.8864, then",
      "7.5476 / 1 / 5.0835. n10 = 1 in every calibrated scenario."
    )
  )

  ini({
    # =================================================================
    # NOTE ON UNITS.  Supplementary Table S1 reports cell-level rate
    # constants per MINUTE, PK rate constants per DAY, and the tumour
    # proliferation / death rates per HOUR.  The model time unit is DAY,
    # so per-minute values are multiplied by 1440 and per-hour values by
    # 24.  The arithmetic is left visible so each supplement value can
    # be read directly off the expression.
    # =================================================================

    # -----------------------------------------------------------------
    # Compartment volumes (Supplementary Table S1, sheet Compartments)
    # -----------------------------------------------------------------
    vc      <- fixed(0.00086)  ; label("Central volume for ADC, mAb, lapatinib and pyrotinib (L)")   # Compartments: Vc, PMID 27029797 / 23315145
    vc_pl   <- fixed(0.066)    ; label("Central volume for released payload (L)")                    # Compartments: Vc_PL, T-DM1 (PMID 27029797); T-DXd 0.0416
    vp_adc  <- fixed(0.001896) ; label("Peripheral volume for ADC and mAb (L)")                      # Compartments: Vp_ADC, T-DM1 (PMID 27029797); T-DXd 0.000896
    vp_pl   <- fixed(0.0402)   ; label("Peripheral volume for released payload (L)")                 # Compartments: Vp_PL, T-DM1 (PMID 27029797); T-DXd 0.02
    vp_lap  <- fixed(0.0139)   ; label("Peripheral volume for lapatinib (L)")                        # Compartments: Vp_lap, fitted
    vp_pyr  <- fixed(0.06)     ; label("Peripheral volume for pyrotinib (L)")                        # Compartments: Vp_pyr, fitted
    v_cap   <- fixed(0.04)     ; label("Apparent distribution volume for capecitabine (L)")          # Compartments: V_cap, fitted
    v_met   <- fixed(0.03)     ; label("Apparent distribution volume for capecitabine metabolites (L)")  # Compartments: V_met, fitted
    v_tumor_cell    <- fixed(1e-12)    ; label("Volume of a single tumour cell (L)")                         # Compartments: Cell, PMID 28374319

    # -----------------------------------------------------------------
    # ADC and payload disposition (Table S1 sheet Parameters; 1/day)
    # -----------------------------------------------------------------
    cl_adc     <- fixed(0.000186) ; label("Central clearance of ADC (L/day)")                        # Parameters: CL_ADC, T-DM1 (PMID 27029797); T-DXd 0.000138
    cld_adc    <- fixed(0.00236)  ; label("Distributional clearance of ADC (L/day)")                 # Parameters: CLD_ADC, PMID 27029797
    cl_pl      <- fixed(0.2258)   ; label("Central clearance of released payload (L/day)")           # Parameters: CL_PL, T-DM1 (PMID 27029797); T-DXd 1.61088
    cld_pl     <- fixed(3.1)      ; label("Distributional clearance of released payload (L/day)")    # Parameters: CLD_PL, PMID 27029797
    kdec_ADC_1 <- fixed(0.241)    ; label("Systemic ADC deconjugation rate constant (1/day)")        # Parameters: kdec_ADC_1, T-DM1 (PMID 27029797); T-DXd 0.023
    kdec_ADC_2 <- fixed(0.241)    ; label("Systemic ADC deconjugation rate constant releasing payload (1/day/molecule)")  # Parameters: kdec_ADC_2, T-DM1; T-DXd 0.023
    kcl_adc_2  <- fixed(0.2163)   ; label("ADC elimination rate constant releasing payload (1/day/molecule)")             # Parameters: kcl_ADC_2, T-DM1; T-DXd 0.1605

    # -----------------------------------------------------------------
    # Capecitabine and metabolites (Table S1 sheet Parameters; 1/day)
    # The supplement names these ka_cap, CL10, CL12, k10, k12, k23, k34
    # and k40; the k-constants carry a _cap suffix here so they cannot
    # be confused with the canonical two-compartment micro-constants.
    # -----------------------------------------------------------------
    ka_cap  <- fixed(50)   ; label("Absorption rate constant of capecitabine (1/day)")               # Parameters: ka_cap, PMID 16284918
    cl_capecitabine_elimination    <- fixed(1)    ; label("Apparent elimination clearance of capecitabine (L/day)")         # Parameters: CL10, fitted
    cl_capecitabine_dfcr    <- fixed(15)   ; label("Apparent metabolic clearance of capecitabine to 5'DFCR (L/day)") # Parameters: CL12, fitted
    k23_cap <- fixed(70)   ; label("Conversion rate constant of 5'DFCR to 5'DFUR (1/day)")           # Parameters: k23, fitted
    k34_cap <- fixed(200)  ; label("Conversion rate constant of 5'DFUR to 5-FU (1/day)")             # Parameters: k34, fitted
    k40_cap <- fixed(3000) ; label("Elimination rate constant of 5-FU (1/day)")                      # Parameters: k40, fitted

    # -----------------------------------------------------------------
    # Lapatinib and pyrotinib disposition (Table S1 Parameters; 1/day)
    # -----------------------------------------------------------------
    ka_lap  <- fixed(5.688)  ; label("Absorption rate constant of lapatinib (1/day)")                # Parameters: ka_lap, PMID 23315145
    cld_lap <- fixed(50)     ; label("Distributional clearance of lapatinib (L/day)")                # Parameters: CLD_lap, fitted
    cl_lap  <- fixed(1.6)    ; label("Central clearance of lapatinib (L/day)")                       # Parameters: CL_lap, fitted
    ka_pyr  <- fixed(7.9375) ; label("Absorption rate constant of pyrotinib (1/day)")                # Parameters: ka_pyr, fitted
    cld_pyr <- fixed(50)     ; label("Distributional clearance of pyrotinib (L/day)")                # Parameters: CLD_pyr, fitted
    cl_pyr  <- fixed(2.25)   ; label("Central clearance of pyrotinib (L/day)")                       # Parameters: CL_pyr, fitted

    # -----------------------------------------------------------------
    # ErbB receptor synthesis and degradation (per minute -> per day)
    # ks1 and ks4 are initial assignments ks1 = kd1*E1(0), ks4 = kd4*E4(0)
    # -----------------------------------------------------------------
    ksyn_her2 <- fixed(10.29 * 1440) ; label("Synthesis rate of HER2 (nmol/L/day)")                        # Parameters: ks2 = 10.29 nM/min (SKBR3); NCI-N87 3.057, ZR-75-1 0.46
    ksyn_her3_max <- fixed(45 * 1440)    ; label("Maximum synthesis rate of HER3 (nmol/L/day)")                # Parameters: ks3 = 45 nM/min (SKBR3); NCI-N87 20.9, ZR-75-1 19
    kdeg_egfr <- fixed(0.0018 * 1440); label("Degradation rate constant of EGFR (1/day)")                  # Parameters: kd1 = 0.0018 /min, PMID 8617810
    kdeg_her2 <- fixed(0.0013 * 1440); label("Degradation rate constant of HER2 (1/day)")                  # Parameters: kd2 = 0.0013 /min, PMID 34725188
    kdeg_her3 <- fixed(0.31 * 1440)  ; label("Degradation rate constant of HER3 (1/day)")                  # Parameters: kd3 = 0.31 /min, fitted
    kdeg_her4 <- fixed(0.0021 * 1440); label("Degradation rate constant of HER4 (1/day)")                  # Parameters: kd4 = 0.0021 /min, PMID 8617810

    # -----------------------------------------------------------------
    # Ligand binding, dimerisation and phosphorylation (per min -> day)
    # -----------------------------------------------------------------
    kon_egf_egfr  <- fixed(0.0618 * 1440); label("EGF binding to EGFR association rate (L/nmol/day)")        # Parameters: k1on = 0.0618 /nM/min, PMID 30796217
    koff_egf_egfr <- fixed(0.34 * 1440)  ; label("EGF:EGFR dissociation rate constant (1/day)")              # Parameters: k1off = 0.34 /min, PMID 30796217
    kon_egf_egfr_her2  <- fixed(0.6 * 1440)   ; label("EGF:EGFR to HER2 dimerisation rate (L/nmol/day)")          # Parameters: k2on = 0.6 /nM/min, PMID 16533841 and fitting
    koff_egf_egfr_her2 <- fixed(1.2 * 1440)   ; label("EGF:EGFR/HER2 dissociation rate constant (1/day)")         # Parameters: k2off = 1.2 /min
    k_phosphorylation_egf_egfr_her2  <- fixed(0.07 * 1440)  ; label("EGF:EGFR/HER2 phosphorylation rate constant (1/day)")      # Parameters: k3on = 0.07 /min
    k_dephosphorylation_egf_egfr_her2 <- fixed(0.02 * 1440)  ; label("EGF:EGFR/HER2 dephosphorylation rate constant (1/day)")    # Parameters: k3off = 0.02 /min
    kon_her2_her2  <- fixed(0.2 * 1440)   ; label("HER2 homodimerisation rate constant (L/nmol/day)")         # Parameters: k4on = 0.2 /nM/min
    koff_her2_her2 <- fixed(130 * 1440)   ; label("HER2/HER2 dissociation rate constant (1/day)")             # Parameters: k4off = 130 /min
    k_phosphorylation_her2_her2  <- fixed(0.48 * 1440)  ; label("HER2/HER2 phosphorylation rate constant (1/day)")          # Parameters: k5on = 0.48 /min
    k_dephosphorylation_her2_her2 <- fixed(0.3 * 1440)   ; label("HER2/HER2 dephosphorylation rate constant (1/day)")        # Parameters: k5off = 0.3 /min
    kon_her2_her3  <- fixed(0.1 * 1440)   ; label("HER2 to HER3 dimerisation rate constant (L/nmol/day)")     # Parameters: k6on = 0.1 /nM/min
    koff_her2_her3 <- fixed(130 * 1440)   ; label("HER2/HER3 dissociation rate constant (1/day)")             # Parameters: k6off = 130 /min
    k_phosphorylation_her2_her3  <- fixed(0.56 * 1440)  ; label("HER2/HER3 phosphorylation rate constant (1/day)")          # Parameters: k7on = 0.56 /min
    k_dephosphorylation_her2_her3 <- fixed(2.4 * 1440)   ; label("HER2/HER3 dephosphorylation rate constant (1/day)")        # Parameters: k7off = 2.4 /min
    kon_nrg1_her3  <- fixed(0.354 * 1440) ; label("NRG1 binding to HER3 association rate (L/nmol/day)")       # Parameters: k8on = 0.354 /nM/min, PMID 10745024 and fitting
    koff_nrg1_her3 <- fixed(0.54 * 1440)  ; label("NRG1:HER3 dissociation rate constant (1/day)")             # Parameters: k8off = 0.54 /min
    kon_nrg1_her3_her2  <- fixed(0.6 * 1440)   ; label("NRG1:HER3 to HER2 dimerisation rate (L/nmol/day)")         # Parameters: k9on = 0.6 /nM/min
    koff_nrg1_her3_her2 <- fixed(0.2 * 1440)   ; label("NRG1:HER3/HER2 dissociation rate constant (1/day)")        # Parameters: k9off = 0.2 /min
    k_phosphorylation_nrg1_her3_her2 <- fixed(2.3 * 1440)   ; label("NRG1:HER3/HER2 phosphorylation rate constant (1/day)")     # Parameters: k10on = 2.3 /min
    k_dephosphorylation_nrg1_her3_her2<- fixed(0.03 * 1440)  ; label("NRG1:HER3/HER2 dephosphorylation rate constant (1/day)")   # Parameters: k10off = 0.03 /min
    kon_nrg1_her4 <- fixed(0.15 * 1440)  ; label("NRG1 binding to HER4 association rate (L/nmol/day)")       # Parameters: k11on = 0.15 /nM/min, PMID 10745024 and fitting
    koff_nrg1_her4<- fixed(0.024 * 1440) ; label("NRG1:HER4 dissociation rate constant (1/day)")             # Parameters: k11off = 0.024 /min, fitted
    kon_nrg1_her4_her2 <- fixed(0.6 * 1440)   ; label("NRG1:HER4 to HER2 dimerisation rate (L/nmol/day)")         # Parameters: k12on = 0.6 /nM/min, fitted
    koff_nrg1_her4_her2<- fixed(1.2 * 1440)   ; label("NRG1:HER4/HER2 dissociation rate constant (1/day)")        # Parameters: k12off = 1.2 /min, fitted
    k_phosphorylation_nrg1_her4_her2 <- fixed(0.96 * 1440)  ; label("NRG1:HER4/HER2 phosphorylation rate constant (1/day)")     # Parameters: k13on = 0.96 /min, fitted
    k_dephosphorylation_nrg1_her4_her2<- fixed(0.3 * 1440)   ; label("NRG1:HER4/HER2 dephosphorylation rate constant (1/day)")   # Parameters: k13off = 0.3 /min, fitted

    # -----------------------------------------------------------------
    # Dimer degradation (per minute -> per day)
    # -----------------------------------------------------------------
    kdeg_tki_egf_egfr_her2    <- fixed(1 * 1440)      ; label("TKI-induced degradation rate of EGF:EGFR/HER2 (1/day)")      # Parameters: kd12 = 1 /min, fitted
    kdeg_tki_her2_her2    <- fixed(1 * 1440)      ; label("TKI-induced degradation rate of HER2/HER2 (1/day)")          # Parameters: kd22 = 1 /min, fitted
    kdeg_tki_nrg1_her3_her2  <- fixed(1 * 1440)      ; label("TKI-induced degradation rate of NRG1:HER3/HER2 (1/day)")     # Parameters: kd23_1 = 1 /min, fitted
    kdeg_tki_her2_her3  <- fixed(0.125 * 1440)  ; label("TKI-induced degradation rate of HER2/HER3 (1/day)")          # Parameters: kd23_2 = 0.125 /min, fitted
    kdeg_tki_nrg1_her4_her2    <- fixed(1 * 1440)      ; label("TKI-induced degradation rate of NRG1:HER4/HER2 (1/day)")     # Parameters: kd24 = 1 /min, fitted
    kdeg_egf_egfr_her2_phosphorylated   <- fixed(0.01 * 1440)   ; label("Degradation rate of phospho-EGF:EGFR/HER2 (1/day)")          # Parameters: kd12p = 0.01 /min, fitted
    kdeg_her2_her2_phosphorylated   <- fixed(0.008 * 1440)  ; label("Degradation rate of phospho-HER2/HER2 (1/day)")              # Parameters: kd22p = 0.008 /min, fitted
    kdeg_nrg1_her3_her2_phosphorylated <- fixed(0.0003 * 1440) ; label("Degradation rate of phospho-NRG1:HER3/HER2 (1/day)")         # Parameters: kd23p_1 = 0.0003 /min, fitted
    kdeg_her2_her3_phosphorylated <- fixed(0.009 * 1440)  ; label("Degradation rate of phospho-HER2/HER3 (1/day)")              # Parameters: kd23p_2 = 0.009 /min, fitted
    kdeg_nrg1_her4_her2_phosphorylated   <- fixed(0.008 * 1440)  ; label("Degradation rate of phospho-NRG1:HER4/HER2 (1/day)")         # Parameters: kd24p = 0.008 /min, fitted

    # -----------------------------------------------------------------
    # Downstream signalling phospho-cycles (per minute -> per day)
    # -----------------------------------------------------------------
    kon_pi3k  <- fixed(1 * 1440)      ; label("PI3K phosphorylation rate constant (L/nmol/day)")      # Parameters: kon_PI3K = 1 /nM/min, fitted
    koff_pi3k <- fixed(28 * 1440)     ; label("PI3K dephosphorylation rate constant (1/day)")         # Parameters: koff_PI3K = 28 /min, fitted
    kon_akt   <- fixed(10 * 1440)     ; label("AKT phosphorylation rate constant (1/day)")            # Parameters: kon_AKT = 10 /min, fitted
    koff_akt  <- fixed(0.4 * 1440)    ; label("AKT dephosphorylation rate constant (1/day)")          # Parameters: koff_AKT = 0.4 /min, fitted
    kon_raf   <- fixed(1 * 1440)      ; label("Raf phosphorylation rate constant (L/nmol/day)")       # Parameters: kon_Raf = 1 /nM/min, fitted
    koff_raf  <- fixed(100 * 1440)    ; label("Raf dephosphorylation rate constant (1/day)")          # Parameters: koff_Raf = 100 /min, fitted
    kon_erk   <- fixed(50 * 1440)     ; label("ERK phosphorylation rate constant (1/day)")            # Parameters: kon_ERK = 50 /min, fitted
    koff_erk  <- fixed(8 * 1440)      ; label("ERK dephosphorylation rate constant (1/day)")          # Parameters: koff_ERK = 8 /min, fitted
    kon_btk   <- fixed(1 * 1440)      ; label("BTK phosphorylation rate constant (1/day)")            # Parameters: kon_BTK = 1 /min, fitted
    koff_btk  <- fixed(0.0005 * 1440) ; label("BTK dephosphorylation rate constant (1/day)")          # Parameters: koff_BTK = 0.0005 /min, fitted
    kact_feedback_her3      <- fixed(1 * 1440)      ; label("Activation rate of the HER3 negative-feedback protein (1/day)")    # Parameters: kfb1 = 1 /min, fitted
    kdeg_feedback_her3      <- fixed(0.001 * 1440)  ; label("Inactivation rate of the HER3 negative-feedback protein (1/day)")  # Parameters: kfb2 = 0.001 /min, fitted

    # -----------------------------------------------------------------
    # Tumour ADC binding, internalisation and payload handling
    # -----------------------------------------------------------------
    kon_adc     <- fixed(0.00614 * 1440) ; label("ADC association rate to HER2 (L/nmol/day)")            # Parameters: kon_ADC = 0.00614 /nM/min, PMID 26912181
    koff_adc    <- fixed(0.00023 * 1440) ; label("ADC:HER2 dissociation rate constant (1/day)")          # Parameters: koff_ADC = 0.00023 /min, PMID 26912181
    kint_ADC    <- fixed(0.0015 * 1440)  ; label("Internalisation rate constant of the ADC:HER2 complex (1/day)")  # Parameters: kint_ADC = 0.0015 /min, PMID 26912181
    kdeg_ADC_1  <- fixed(0.00063 * 1440) ; label("Proteasomal degradation rate constant of internalised ADC (1/day)")  # Parameters: kdeg_ADC_1 = 0.00063 /min, PMID 26912181
    kdeg_ADC_2  <- fixed(0.00063 * 1440) ; label("Proteasomal degradation rate constant releasing payload (1/day/molecule)")  # Parameters: kdeg_ADC_2 = 0.00063 /min, PMID 26912181
    kout_PL     <- fixed(0.00025 * 1440) ; label("Efflux rate constant of intracellular payload (1/day)")     # Parameters: kout_PL = 0.00025 /min for T-DM1 (PMID 26912181); 0 assumed for T-DXd
    kper_pl     <- fixed(0 * 1440)       ; label("Bidirectional payload permeation rate constant (1/day)")    # Parameters: kper_PL = 0 assumed for T-DM1; 0.0001 /min fitted for T-DXd
    kdec_ADC_3  <- fixed(0.000372 * 1440); label("Extracellular ADC deconjugation rate constant (1/day)")     # Parameters: kdec_ADC_3 = 0.000372 /min, PMID 27029797
    kdec_ADC_4  <- fixed(0.000372 * 1440); label("Extracellular ADC deconjugation rate releasing payload (1/day/molecule)")  # Parameters: kdec_ADC_4 = 0.000372 /min, PMID 27029797

    # -----------------------------------------------------------------
    # Hill functions: HER3 negative feedback and TKI actions
    # -----------------------------------------------------------------
    hill_her3_feedback  <- fixed(1)      ; label("Hill coefficient for the HER3 negative feedback (unitless)")                 # Parameters: kE3, fitted
    ic50_hill_her3_feedback <- fixed(10)     ; label("Hill constant for the HER3 negative feedback (unitless)")                    # Parameters: kmE3, fitted
    ic50_hill_lapatinib_egf_egfr_her2  <- fixed(1000)   ; label("Hill constant, lapatinib inhibition of EGF:EGFR/HER2 phosphorylation (unitless)")   # Parameters: km1, fitted
    ec50_hill_kdeg_lapatinib_egf_egfr_her2  <- fixed(1000)   ; label("Hill constant, lapatinib-induced degradation of EGF:EGFR/HER2 (unitless)")   # Parameters: km2, fitted
    ic50_hill_lapatinib_her2_her2  <- fixed(5000)   ; label("Hill constant, lapatinib inhibition of HER2/HER2 phosphorylation (unitless)")# Parameters: km3, fitted
    ec50_hill_kdeg_lapatinib_her2_her2  <- fixed(500)    ; label("Hill constant, lapatinib-induced degradation of HER2/HER2 (unitless)")       # Parameters: km4, fitted
    ic50_hill_lapatinib_her2_her3  <- fixed(2500)   ; label("Hill constant, lapatinib inhibition of HER2/HER3 phosphorylation (unitless)")# Parameters: km5, fitted
    ec50_hill_kdeg_lapatinib_her2_her3  <- fixed(500)    ; label("Hill constant, lapatinib-induced degradation of HER2/HER3 (unitless)")       # Parameters: km6, fitted
    ic50_hill_lapatinib_nrg1_her3_her2  <- fixed(150000) ; label("Hill constant, lapatinib inhibition of NRG1:HER3/HER2 phosphorylation (unitless)")  # Parameters: km7, fitted
    ec50_hill_kdeg_lapatinib_nrg1_her3_her2  <- fixed(100000) ; label("Hill constant, lapatinib-induced degradation of NRG1:HER3/HER2 (unitless)")  # Parameters: km8, fitted
    ec50_hill_activation_raf_erk  <- fixed(0.5)    ; label("Hill constant, phospho-Raf activation of ERK (unitless)")                    # Parameters: km9, fitted
    ec50_hill_death_fluorouracil <- fixed(40000)  ; label("Hill constant, 5-FU stimulation of tumour cell death (unitless)")            # Parameters: km10 = 40000 (SKBR3 and in vivo); NCI-N87 1000, ZR-75-1 127090
    ec50_hill_activation_pi3k_akt <- fixed(10)     ; label("Hill constant, phospho-PI3K activation of AKT (unitless)")                   # Parameters: km11, fitted
    ic50_hill_inhibition_pten_akt <- fixed(1)      ; label("Hill constant, PTEN inhibition of AKT activation (unitless)")                # Parameters: km12, fitted
    ec50_hill_growth <- fixed(1)      ; label("Hill constant, phospho-ERK / AKT / BTK stimulation of tumour growth (unitless)")  # Parameters: km13 = 1 (SKBR3 in vivo); BT-474 1.3, NCI-N87 0.0741, ZR-75-1 0.0675
    ec50_hill_death_payload <- fixed(0.07)   ; label("Hill constant, payload stimulation of tumour cell death (unitless)")         # Parameters: km14 = 0.07 in vivo/in vitro (T-DM1, SKBR3); T-DXd 0.066; in vivo BT-474 CDX 0.35; in vitro T-DM1 BT-474 0.04, NCI-N87 0.6279, ZR-75-1 5.0835
    ic50_hill_pyrotinib_egf_egfr_her2 <- fixed(11)     ; label("Hill constant, pyrotinib inhibition of EGF:EGFR/HER2 phosphorylation (unitless)")   # Parameters: km15, fitted
    ic50_hill_pyrotinib_her2_her2 <- fixed(217)    ; label("Hill constant, pyrotinib inhibition of HER2/HER2 phosphorylation (unitless)")# Parameters: km16, fitted
    ic50_hill_pyrotinib_her2_her3 <- fixed(1)      ; label("Hill constant, pyrotinib inhibition of HER2/HER3 phosphorylation (unitless)")# Parameters: km17, fitted
    ic50_hill_pyrotinib_nrg1_her3_her2 <- fixed(2)      ; label("Hill constant, pyrotinib inhibition of NRG1:HER3/HER2 phosphorylation (unitless)")  # Parameters: km18, fitted
    ic50_hill_pyrotinib_nrg1_her4_her2 <- fixed(19)     ; label("Hill constant, pyrotinib inhibition of NRG1:HER4/HER2 phosphorylation (unitless)")  # Parameters: km19, fitted
    ec50_hill_kdeg_pyrotinib_nrg1_her4_her2 <- fixed(2272)   ; label("Hill constant, pyrotinib-induced degradation of NRG1:HER4/HER2 (unitless)")  # Parameters: km20, fitted
    ec50_hill_activation_nrg1_btk <- fixed(80)     ; label("Hill constant, phospho-NRG1 dimer activation of BTK (unitless)")             # Parameters: km21, fitted
    ec50_hill_kdeg_pyrotinib_egf_egfr_her2 <- fixed(20000)  ; label("Hill constant, pyrotinib-induced degradation of EGF:EGFR/HER2 (unitless)")   # Parameters: km22, fitted
    ec50_hill_kdeg_pyrotinib_her2_her2 <- fixed(430)    ; label("Hill constant, pyrotinib-induced degradation of HER2/HER2 (unitless)")       # Parameters: km23, fitted
    ec50_hill_kdeg_pyrotinib_her2_her3 <- fixed(24)     ; label("Hill constant, pyrotinib-induced degradation of HER2/HER3 (unitless)")       # Parameters: km24, fitted
    ec50_hill_kdeg_pyrotinib_nrg1_her3_her2 <- fixed(61986)  ; label("Hill constant, pyrotinib-induced degradation of NRG1:HER3/HER2 (unitless)")  # Parameters: km25, fitted

    hill_lapatinib_egf_egfr_her2  <- fixed(1)   ; label("Hill coefficient, lapatinib inhibition of EGF:EGFR/HER2 phosphorylation (unitless)")    # Parameters: n1, fitted
    hill_kdeg_lapatinib_egf_egfr_her2  <- fixed(1)   ; label("Hill coefficient, lapatinib-induced degradation of EGF:EGFR/HER2 (unitless)")     # Parameters: n2, fitted
    hill_lapatinib_her2_her2  <- fixed(2)   ; label("Hill coefficient, lapatinib inhibition of HER2/HER2 phosphorylation (unitless)")  # Parameters: n3, fitted
    hill_kdeg_lapatinib_her2_her2  <- fixed(1)   ; label("Hill coefficient, lapatinib-induced degradation of HER2/HER2 (unitless)")         # Parameters: n4, fitted
    hill_lapatinib_her2_her3  <- fixed(2)   ; label("Hill coefficient, lapatinib inhibition of HER2/HER3 phosphorylation (unitless)")  # Parameters: n5, fitted
    hill_kdeg_lapatinib_her2_her3  <- fixed(1)   ; label("Hill coefficient, lapatinib-induced degradation of HER2/HER3 (unitless)")         # Parameters: n6, fitted
    hill_lapatinib_nrg1_her3_her2  <- fixed(2)   ; label("Hill coefficient, lapatinib inhibition of NRG1:HER3/HER2 phosphorylation (unitless)")   # Parameters: n7, fitted
    hill_kdeg_lapatinib_nrg1_her3_her2  <- fixed(2)   ; label("Hill coefficient, lapatinib-induced degradation of NRG1:HER3/HER2 (unitless)")    # Parameters: n8, fitted
    hill_activation_raf_erk  <- fixed(2)   ; label("Hill coefficient, phospho-Raf activation of ERK (unitless)")                      # Parameters: n9, fitted
    hill_death_fluorouracil <- fixed(1)   ; label("Hill coefficient, 5-FU stimulation of tumour cell death (unitless)")              # Parameters: n10 = 1 in every calibrated scenario
    hill_activation_pi3k_akt <- fixed(3)   ; label("Hill coefficient, phospho-PI3K activation of AKT (unitless)")                     # Parameters: n11, fitted
    hill_pten_akt <- fixed(3)   ; label("Hill coefficient, PTEN inhibition of AKT activation (unitless)")                  # Parameters: n12, fitted
    hill_growth <- fixed(0.1) ; label("Hill coefficient, phospho-ERK / AKT / BTK stimulation of tumour growth (unitless)")     # Parameters: n13 = 0.1 (SKBR3 in vivo); BT-474 0.3, NCI-N87 0.1658, ZR-75-1 0.1025
    hill_death_payload <- fixed(2)   ; label("Hill coefficient, payload stimulation of tumour cell death (unitless)")           # Parameters: n14 = 2 (T-DM1, in vivo and in vitro SKBR3); T-DXd 1; in vivo BT-474 CDX 0.8; in vitro T-DM1 BT-474 2.7, NCI-N87 1, ZR-75-1 1
    hill_pyrotinib_egf_egfr_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib inhibition of EGF:EGFR/HER2 phosphorylation (unitless)")    # Parameters: n15, fitted
    hill_pyrotinib_her2_her2 <- fixed(3)   ; label("Hill coefficient, pyrotinib inhibition of HER2/HER2 phosphorylation (unitless)")  # Parameters: n16, fitted
    hill_pyrotinib_her2_her3 <- fixed(3)   ; label("Hill coefficient, pyrotinib inhibition of HER2/HER3 phosphorylation (unitless)")  # Parameters: n17, fitted
    hill_pyrotinib_nrg1_her3_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib inhibition of NRG1:HER3/HER2 phosphorylation (unitless)")   # Parameters: n18, fitted
    hill_pyrotinib_nrg1_her4_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib inhibition of NRG1:HER4/HER2 phosphorylation (unitless)")   # Parameters: n19, fitted
    hill_kdeg_pyrotinib_nrg1_her4_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib-induced degradation of NRG1:HER4/HER2 (unitless)")    # Parameters: n20, fitted
    hill_activation_nrg1_btk <- fixed(3)   ; label("Hill coefficient, phospho-NRG1 dimer activation of BTK (unitless)")               # Parameters: n21, fitted
    hill_kdeg_pyrotinib_egf_egfr_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib-induced degradation of EGF:EGFR/HER2 (unitless)")     # Parameters: n22, fitted
    hill_kdeg_pyrotinib_her2_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib-induced degradation of HER2/HER2 (unitless)")         # Parameters: n23, fitted
    hill_kdeg_pyrotinib_her2_her3 <- fixed(1)   ; label("Hill coefficient, pyrotinib-induced degradation of HER2/HER3 (unitless)")         # Parameters: n24, fitted
    hill_kdeg_pyrotinib_nrg1_her3_her2 <- fixed(1)   ; label("Hill coefficient, pyrotinib-induced degradation of NRG1:HER3/HER2 (unitless)")    # Parameters: n25, fitted

    # -----------------------------------------------------------------
    # Pathway weights
    # -----------------------------------------------------------------
    coef_activation_pi3k_egf_egfr_her2  <- fixed(30)    ; label("Weight, phospho-EGF:EGFR/HER2 activation of PI3K (unitless)")                   # Parameters: w1, fitted
    coef_activation_pi3k_her2_her2  <- fixed(0.01)  ; label("Weight, phospho-HER2/HER2 activation of PI3K (unitless)")                       # Parameters: w2, fitted
    coef_activation_pi3k_her2_her3  <- fixed(1)     ; label("Weight, phospho-HER2/HER3 activation of PI3K (unitless)")                       # Parameters: w3, fitted
    coef_activation_pi3k_nrg1_her3_her2  <- fixed(8)     ; label("Weight, phospho-NRG1:HER3/HER2 activation of PI3K (unitless)")                  # Parameters: w4, fitted
    coef_activation_pi3k_nrg1_her4_her2  <- fixed(100)   ; label("Weight, phospho-NRG1:HER4/HER2 activation of PI3K (unitless)")                  # Parameters: w5, fitted
    coef_activation_raf_egf_egfr_her2  <- fixed(30)    ; label("Weight, phospho-EGF:EGFR/HER2 activation of Raf (unitless)")                    # Parameters: w6, fitted
    coef_activation_raf_her2_her2  <- fixed(0.01)  ; label("Weight, phospho-HER2/HER2 activation of Raf (unitless)")                        # Parameters: w7, fitted
    coef_activation_raf_her2_her3  <- fixed(0.3)   ; label("Weight, phospho-HER2/HER3 activation of Raf (unitless)")                        # Parameters: w8, fitted
    coef_activation_raf_nrg1_her3_her2  <- fixed(2)     ; label("Weight, phospho-NRG1:HER3/HER2 activation of Raf (unitless)")                   # Parameters: w9, fitted
    coef_activation_raf_nrg1_her4_her2 <- fixed(40)    ; label("Weight, phospho-NRG1:HER4/HER2 activation of Raf (unitless)")                   # Parameters: w10, fitted
    coef_growth_erk <- fixed(0.5)   ; label("Weight, phospho-ERK stimulation of tumour growth (unitless)")                   # Parameters: w11, fitted
    coef_growth_akt <- fixed(8)     ; label("Weight, phospho-AKT stimulation of tumour growth (unitless)")                   # Parameters: w12, fitted
    coef_growth_btk <- fixed(1)     ; label("Weight, phospho-BTK stimulation of tumour growth (unitless)")                   # Parameters: w13, fitted
    emax_death_payload <- fixed(50)    ; label("Maximum payload stimulation of tumour cell death (not stated)")                   # Parameters: w14 = 50 (T-DM1 in vivo); T-DXd 35; in vivo BT-474 CDX 500; in vitro T-DM1 SKBR3 3.2, T-DXd SKBR3 2.66, BT-474 1.2, NCI-N87 3.7855, ZR-75-1 7.5476
    emax_death_fluorouracil <- fixed(120)   ; label("Maximum 5-FU stimulation of tumour cell death (not stated)")                      # Parameters: w15 = 120 in vivo; in vitro 2.3 (SKBR3 and BT-474), NCI-N87 5.7615, ZR-75-1 9.8864
    coef_activation_btk_nrg1_her3_her2 <- fixed(9)     ; label("Weight, phospho-NRG1:HER3/HER2 activation of BTK (unitless)")                   # Parameters: w16, fitted
    coef_activation_btk_nrg1_her4_her2 <- fixed(0.001) ; label("Weight, phospho-NRG1:HER4/HER2 activation of BTK (unitless)")                   # Parameters: w17, fitted

    # -----------------------------------------------------------------
    # Tumour partition coefficients, switches and growth parameters
    # -----------------------------------------------------------------
    kp_tumor_lap <- fixed(0.04)    ; label("Lapatinib tumour partition coefficient (unitless)")                            # Parameters: p1, fitted
    kp_tumor_pyr <- fixed(0.5)     ; label("Pyrotinib tumour partition coefficient (unitless)")                            # Parameters: p2, fitted
    k_adc_central_adc_ex <- fixed(3.5e-13) ; label("Rate of ADC entering the tumour microenvironment (1/day)")          # Parameters: p3 = 3.5e-13 (T-DM1); T-DXd 1e-14
    kp_tumor_fluorouracil <- fixed(35)      ; label("5-FU tumour partition coefficient (unitless)")                                 # Parameters: p4, fitted
    conc_reference_hill <- fixed(1)       ; label("Dimensionalising divisor for Hill-function arguments (nmol/L)")     # Parameters: s0
    switch_tumor_present <- fixed(1)       ; label("Tumour-present switch, 1 when a tumour exists and 0 otherwise (unitless)")     # Parameters: Rx
    pten <- fixed(1)     ; label("PTEN level; constant (nmol/L)")                                     # Species: Cell.PTEN initial amount 1 nM, no ODE

    kgrow_tumor_max     <- fixed(0.015 * 24)  ; label("Maximum tumour proliferation rate (1/day)")               # Parameters: umax = 0.015 /h in vivo; BT-474 CDX 0.014 /h; in vitro 0.1 /h
    kdeath_tumor     <- fixed(0.0005 * 24) ; label("Basal tumour death rate (1/day)")                         # Parameters: dmax = 0.0005 /h in vivo; BT-474 CDX 0.0001 /h; in vitro 0.01 /h
    cellsmax <- fixed(2000)        ; label("Carrying capacity of the tumour (mm^3)")                   # Parameters: Vmax = 2000 mm3 in vivo; 12 relative cells in vitro

    # -----------------------------------------------------------------
    # Initial conditions that a user is expected to vary
    # -----------------------------------------------------------------
    mdar    <- fixed(3.5) ; label("Drug-antibody ratio at dosing; molecules per antibody (unitless)")           # Species: DAR.DAR = 3.5 (T-DM1); 8 (T-DXd)
    cells0  <- fixed(80)  ; label("Tumour volume at the start of treatment (mm^3)")                    # Species: Cells is unfixed in vivo; 80 mm3 in the authors in-house SKBR3 experiment
    rbase_egfr    <- fixed(249)   ; label("Steady-state free EGFR (nmol/L)")                                # Species: Cell.E1 = 249 nM (150000 receptors per SKBR3 cell)
    rbase_her2    <- fixed(500.4) ; label("Steady-state free HER2 (nmol/L)")                                # Species: Cell.E2 = 500.4 nM (SKBR3 and BT-474); NCI-N87 264.8; ZR-75-1 92.8
    rbase_her3    <- fixed(44.83) ; label("Steady-state free HER3 (nmol/L)")                                # Species: Cell.E3 = 44.83 nM (SKBR3 and BT-474); NCI-N87 52.85; ZR-75-1 60.72
    rbase_her4    <- fixed(3)     ; label("Steady-state free HER4 (nmol/L)")                                # Species: Cell.E4 = 3 nM (2000 receptors per SKBR3 cell)
    e2_e2_0 <- fixed(385.1) ; label("Steady-state HER2/HER2 homodimer (nmol/L)")                      # Species: Cell.[E2:E2] = 385.1 nM (SKBR3); NCI-N87 107.9; ZR-75-1 13.25
    e2_e2p_0<- fixed(600.2) ; label("Steady-state phospho-HER2/HER2 homodimer (nmol/L)")              # Species: Cell.[E2:E2_p] = 600.2 nM (SKBR3); NCI-N87 168.1; ZR-75-1 20.64
    e2_e3_0 <- fixed(17.25) ; label("Steady-state HER2/HER3 heterodimer (nmol/L)")                    # Species: Cell.[E2:E3] = 17.25 nM (SKBR3); NCI-N87 10.77; ZR-75-1 4.334
    e2_e3p_0<- fixed(4.011) ; label("Steady-state phospho-HER2/HER3 heterodimer (nmol/L)")            # Species: Cell.[E2:E3_p] = 4.011 nM (SKBR3); NCI-N87 2.503; ZR-75-1 1.007
    raf_0   <- fixed(0.9328); label("Steady-state inactive Raf (nmol/L)")                             # Species: Cell.Raf = 0.9328 (SKBR3); NCI-N87 0.9763; ZR-75-1 0.9949
    rafp_0  <- fixed(0.0672); label("Steady-state phospho-Raf (nmol/L)")                              # Species: Cell.Raf_p = 0.0672 (SKBR3); NCI-N87 0.0237; ZR-75-1 0.0051
    erk_0   <- fixed(0.947) ; label("Steady-state inactive ERK (nmol/L)")                             # Species: Cell.ERK = 0.947 (SKBR3); NCI-N87 0.993; ZR-75-1 0.9997
    erkp_0  <- fixed(0.053) ; label("Steady-state phospho-ERK (nmol/L)")                              # Species: Cell.ERK_p = 0.053 (SKBR3); NCI-N87 0.007; ZR-75-1 0.0003
    pi3k_0  <- fixed(0.7366); label("Steady-state inactive PI3K (nmol/L)")                            # Species: Cell.PI3K = 0.7366 (SKBR3); NCI-N87 0.87; ZR-75-1 0.9584
    pi3kp_0 <- fixed(0.2634); label("Steady-state phospho-PI3K (nmol/L)")                             # Species: Cell.PI3K_p = 0.2634 (SKBR3); NCI-N87 0.13; ZR-75-1 0.0416
    akt_0   <- fixed(0.9777); label("Steady-state inactive AKT (nmol/L)")                             # Species: Cell.AKT = 0.9777 (SKBR3); NCI-N87 0.9973; ZR-75-1 0.9999
    aktp_0  <- fixed(0.0223); label("Steady-state phospho-AKT (nmol/L)")                              # Species: Cell.AKT_p = 0.0223 (SKBR3); NCI-N87 0.0027; ZR-75-1 0.0001
    rbase_feedback_her3    <- fixed(22.3)  ; label("Steady-state HER3 negative-feedback protein (nmol/L)")           # Species: Cell.feedback = 22.3 (SKBR3); NCI-N87 2.739; ZR-75-1 0.08967
    btk_0   <- fixed(1)     ; label("Steady-state inactive BTK (nmol/L)")                             # Species: Cell.BTK = 1 nM
  })

  model({
    # =================================================================
    # Derived rate constants (Table S1 sheet Parameters, the entries
    # flagged as -defined by an initial assignment-)
    # =================================================================
    k12_ADC   <- cld_adc / vc
    k21_ADC   <- cld_adc / vp_adc
    k12_PL    <- cld_pl / vc_pl
    k21_PL    <- cld_pl / vp_pl
    kcl_PL    <- cl_pl / vc_pl
    kcl_ADC_1 <- cl_adc / vc
    k10_cap   <- cl_capecitabine_elimination / v_cap
    k12_cap   <- cl_capecitabine_dfcr / v_cap
    k12_lap   <- cld_lap / vc
    k21_lap   <- cld_lap / vp_lap
    kcl_lap   <- cl_lap / vc
    k12_pyr   <- cld_pyr / vc
    k21_pyr   <- cld_pyr / vp_pyr
    kcl_pyr   <- cl_pyr / vc
    ks1       <- kdeg_egfr * rbase_egfr
    ks4       <- kdeg_her4 * rbase_her4

    # =================================================================
    # Repeated assignments.  Supplementary Table S1 sheet Species notes
    # give TTmAb explicitly.  The three tumour drug concentrations are
    # the partition-coefficient assignments described in Methods
    # (-drug exposures in the tumor are proportional to that in the
    # blood, as described by tumor partition coefficients for TKIs and
    # capecitabine-) using p1, p2 and p4; the assignment itself is not
    # printed as an equation, see the vignette Errata.
    # =================================================================
    TTmAb     <- adc_central + mab_central
    lap_tumor <- kp_tumor_lap * lap_central
    pyr_tumor <- kp_tumor_pyr * pyr_central
    fu_tumor  <- kp_tumor_fluorouracil * fu

    # =================================================================
    # Reaction fluxes v1-v79 (Table S1 sheet Reactions, column Fluxes)
    # Every flux carries its compartment-volume factor exactly as
    # printed, and each ODE divides by its own compartment volume.
    # =================================================================

    # ---- ADC, naked antibody and payload disposition ----------------
    v1  <- (k12_ADC * adc_central) * vc - (k21_ADC * adc_peripheral) * vp_adc
    v2  <- (k12_ADC * mab_central) * vc - (k21_ADC * mab_peripheral) * vp_adc
    v3  <- (k12_PL * pl_central) * vc_pl - (k21_PL * pl_peripheral) * vp_pl
    v4  <- (kcl_PL * pl_central) * vc_pl
    v5  <- (kcl_ADC_1 * adc_central) * vc
    v6  <- (kcl_adc_2 * dar * adc_central) * vc
    v7  <- (kdec_ADC_1 * adc_central) * vc
    v8  <- (kdec_ADC_2 * dar * adc_central) * vc
    v9  <- (kcl_ADC_1 * mab_central) * vc
    v10 <- kdec_ADC_1 * dar

    # ---- capecitabine and its metabolite cascade --------------------
    v11 <- (ka_cap * cap_depot) * v_cap
    v12 <- (k12_cap * cap_central) * v_cap
    v13 <- (k23_cap * dfcr) * v_met
    v14 <- (k34_cap * dfur) * v_met
    v15 <- (k40_cap * fu) * v_met
    v16 <- (k10_cap * cap_central) * v_cap

    # ---- lapatinib and pyrotinib ------------------------------------
    v17 <- (ka_lap * lap_depot) * vc
    v18 <- (k12_lap * lap_central) * vc - (k21_lap * lap_peripheral) * vp_lap
    v19 <- (kcl_lap * lap_central) * vc
    v20 <- (ka_pyr * pyr_depot) * vc
    v21 <- (k12_pyr * pyr_central) * vc - (k21_pyr * pyr_peripheral) * vp_pyr
    v22 <- (kcl_pyr * pyr_central) * vc

    # ---- ErbB receptor turnover -------------------------------------
    v23 <- ks1 * v_tumor_cell
    v24 <- (kdeg_egfr * E1) * v_tumor_cell
    v25 <- ksyn_her2 * v_tumor_cell
    v26 <- (kdeg_her2 * E2) * v_tumor_cell
    v27 <- (ksyn_her3_max * (1 - (feedback / conc_reference_hill)^hill_her3_feedback / (ic50_hill_her3_feedback + (feedback / conc_reference_hill)^hill_her3_feedback))) * v_tumor_cell
    v28 <- (kdeg_her3 * E3) * v_tumor_cell
    v29 <- ks4 * v_tumor_cell
    v30 <- (kdeg_her4 * E4) * v_tumor_cell

    # ---- EGF / EGFR / HER2 arm --------------------------------------
    v31 <- (kon_egf_egfr * EGF * E1) * v_tumor_cell - (koff_egf_egfr * EGF_E1) * v_tumor_cell
    v32 <- (kon_egf_egfr_her2 * EGF_E1 * E2) * v_tumor_cell - (koff_egf_egfr_her2 * EGF_E1_E2) * v_tumor_cell
    v33 <- (k_phosphorylation_egf_egfr_her2 *
              (1 - (lap_tumor / conc_reference_hill)^hill_lapatinib_egf_egfr_her2 / (ic50_hill_lapatinib_egf_egfr_her2 + (lap_tumor / conc_reference_hill)^hill_lapatinib_egf_egfr_her2)) *
              (1 - (pyr_tumor / conc_reference_hill)^hill_pyrotinib_egf_egfr_her2 / (ic50_hill_pyrotinib_egf_egfr_her2 + (pyr_tumor / conc_reference_hill)^hill_pyrotinib_egf_egfr_her2)) *
              EGF_E1_E2 - k_dephosphorylation_egf_egfr_her2 * EGF_E1_E2p) * v_tumor_cell
    v34 <- (kdeg_tki_egf_egfr_her2 * ((lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_egf_egfr_her2 / (ec50_hill_kdeg_lapatinib_egf_egfr_her2 + (lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_egf_egfr_her2) +
                      (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_egf_egfr_her2 / (ec50_hill_kdeg_pyrotinib_egf_egfr_her2 + (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_egf_egfr_her2)) *
              EGF_E1_E2) * v_tumor_cell
    v35 <- (kdeg_egf_egfr_her2_phosphorylated * EGF_E1_E2p) * v_tumor_cell

    # ---- HER2 homodimer arm -----------------------------------------
    v36 <- (kon_her2_her2 * E2 * E2) * v_tumor_cell - (koff_her2_her2 * E2_E2) * v_tumor_cell
    v37 <- (k_phosphorylation_her2_her2 *
              (1 - (lap_tumor / conc_reference_hill)^hill_lapatinib_her2_her2 / (ic50_hill_lapatinib_her2_her2 + (lap_tumor / conc_reference_hill)^hill_lapatinib_her2_her2)) *
              (1 - (pyr_tumor / conc_reference_hill)^hill_pyrotinib_her2_her2 / (ic50_hill_pyrotinib_her2_her2 + (pyr_tumor / conc_reference_hill)^hill_pyrotinib_her2_her2)) *
              E2_E2 - k_dephosphorylation_her2_her2 * E2_E2p) * v_tumor_cell
    v38 <- (kdeg_tki_her2_her2 * ((lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_her2_her2 / (ec50_hill_kdeg_lapatinib_her2_her2 + (lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_her2_her2) +
                      (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_her2_her2 / (ec50_hill_kdeg_pyrotinib_her2_her2 + (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_her2_her2)) *
              E2_E2) * v_tumor_cell
    v39 <- (kdeg_her2_her2_phosphorylated * E2_E2p) * v_tumor_cell

    # ---- ligand-independent HER2/HER3 arm ---------------------------
    v40 <- (kon_her2_her3 * E2 * E3) * v_tumor_cell - (koff_her2_her3 * E2_E3) * v_tumor_cell
    v41 <- (k_phosphorylation_her2_her3 *
              (1 - (lap_tumor / conc_reference_hill)^hill_lapatinib_her2_her3 / (ic50_hill_lapatinib_her2_her3 + (lap_tumor / conc_reference_hill)^hill_lapatinib_her2_her3)) *
              (1 - (pyr_tumor / conc_reference_hill)^hill_pyrotinib_her2_her3 / (ic50_hill_pyrotinib_her2_her3 + (pyr_tumor / conc_reference_hill)^hill_pyrotinib_her2_her3)) *
              E2_E3 - k_dephosphorylation_her2_her3 * E2_E3p) * v_tumor_cell
    v42 <- (kdeg_tki_her2_her3 * ((lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_her2_her3 / (ec50_hill_kdeg_lapatinib_her2_her3 + (lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_her2_her3) +
                        (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_her2_her3 / (ec50_hill_kdeg_pyrotinib_her2_her3 + (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_her2_her3)) *
              E2_E3) * v_tumor_cell
    v43 <- (kdeg_her2_her3_phosphorylated * E2_E3p) * v_tumor_cell

    # ---- NRG1 / HER3 / HER2 arm -------------------------------------
    v44 <- (kon_nrg1_her3 * NRG1 * E3) * v_tumor_cell - (koff_nrg1_her3 * NRG1_E3) * v_tumor_cell
    v45 <- (kon_nrg1_her3_her2 * NRG1_E3 * E2) * v_tumor_cell - (koff_nrg1_her3_her2 * NRG1_E2_E3) * v_tumor_cell
    v46 <- (k_phosphorylation_nrg1_her3_her2 *
              (1 - (lap_tumor / conc_reference_hill)^hill_lapatinib_nrg1_her3_her2 / (ic50_hill_lapatinib_nrg1_her3_her2 + (lap_tumor / conc_reference_hill)^hill_lapatinib_nrg1_her3_her2)) *
              (1 - (pyr_tumor / conc_reference_hill)^hill_pyrotinib_nrg1_her3_her2 / (ic50_hill_pyrotinib_nrg1_her3_her2 + (pyr_tumor / conc_reference_hill)^hill_pyrotinib_nrg1_her3_her2)) *
              NRG1_E2_E3 - k_dephosphorylation_nrg1_her3_her2 * NRG1_E2_E3p) * v_tumor_cell
    v47 <- (kdeg_tki_nrg1_her3_her2 * ((lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_nrg1_her3_her2 / (ec50_hill_kdeg_lapatinib_nrg1_her3_her2 + (lap_tumor / conc_reference_hill)^hill_kdeg_lapatinib_nrg1_her3_her2) +
                        (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_nrg1_her3_her2 / (ec50_hill_kdeg_pyrotinib_nrg1_her3_her2 + (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_nrg1_her3_her2)) *
              NRG1_E2_E3) * v_tumor_cell
    v48 <- (kdeg_nrg1_her3_her2_phosphorylated * NRG1_E2_E3p) * v_tumor_cell

    # ---- NRG1 / HER4 / HER2 arm (lapatinib has no HER4 activity) ----
    v49 <- (kon_nrg1_her4 * NRG1 * E4) * v_tumor_cell - (koff_nrg1_her4 * NRG1_E4) * v_tumor_cell
    v50 <- (kon_nrg1_her4_her2 * NRG1_E4 * E2) * v_tumor_cell - (koff_nrg1_her4_her2 * NRG1_E2_E4) * v_tumor_cell
    v51 <- (k_phosphorylation_nrg1_her4_her2 *
              (1 - (pyr_tumor / conc_reference_hill)^hill_pyrotinib_nrg1_her4_her2 / (ic50_hill_pyrotinib_nrg1_her4_her2 + (pyr_tumor / conc_reference_hill)^hill_pyrotinib_nrg1_her4_her2)) *
              NRG1_E2_E4 - k_dephosphorylation_nrg1_her4_her2 * NRG1_E2_E4p) * v_tumor_cell
    v52 <- (kdeg_tki_nrg1_her4_her2 * ((pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_nrg1_her4_her2 / (ec50_hill_kdeg_pyrotinib_nrg1_her4_her2 + (pyr_tumor / conc_reference_hill)^hill_kdeg_pyrotinib_nrg1_her4_her2)) *
              NRG1_E2_E4) * v_tumor_cell
    v53 <- (kdeg_nrg1_her4_her2_phosphorylated * NRG1_E2_E4p) * v_tumor_cell

    # ---- Ras / MAPK, PI3K / AKT, feedback and BTK --------------------
    v54 <- (kon_raf * Raf * (coef_activation_raf_egf_egfr_her2 * EGF_E1_E2p + coef_activation_raf_her2_her2 * E2_E2p + coef_activation_raf_her2_her3 * E2_E3p +
                               coef_activation_raf_nrg1_her3_her2 * NRG1_E2_E3p + coef_activation_raf_nrg1_her4_her2 * NRG1_E2_E4p)) * v_tumor_cell
    v55 <- (koff_raf * Raf_p) * v_tumor_cell
    v56 <- (kon_erk * ERK * ((Raf_p / conc_reference_hill)^hill_activation_raf_erk / (ec50_hill_activation_raf_erk + (Raf_p / conc_reference_hill)^hill_activation_raf_erk))) * v_tumor_cell
    v57 <- (koff_erk * ERK_p) * v_tumor_cell
    v58 <- (kon_pi3k * PI3K * (coef_activation_pi3k_egf_egfr_her2 * EGF_E1_E2p + coef_activation_pi3k_her2_her2 * E2_E2p + coef_activation_pi3k_her2_her3 * E2_E3p +
                                 coef_activation_pi3k_nrg1_her3_her2 * NRG1_E2_E3p + coef_activation_pi3k_nrg1_her4_her2 * NRG1_E2_E4p)) * v_tumor_cell
    v59 <- (koff_pi3k * PI3K_p) * v_tumor_cell
    v60 <- (kon_akt * AKT * ((PI3K_p / conc_reference_hill)^hill_activation_pi3k_akt / (ec50_hill_activation_pi3k_akt + (PI3K_p / conc_reference_hill)^hill_activation_pi3k_akt)) *
              (1 - ((pten / conc_reference_hill)^hill_pten_akt / (ic50_hill_inhibition_pten_akt + (pten / conc_reference_hill)^hill_pten_akt)))) * v_tumor_cell
    v61 <- (koff_akt * AKT_p) * v_tumor_cell
    v62 <- (kact_feedback_her3 * AKT_p) * v_tumor_cell
    v63 <- (kdeg_feedback_her3 * feedback) * v_tumor_cell
    v64 <- (kon_btk * BTK *
              (coef_activation_btk_nrg1_her3_her2 * NRG1_E2_E3p / conc_reference_hill + coef_activation_btk_nrg1_her4_her2 * NRG1_E2_E4p / conc_reference_hill)^hill_activation_nrg1_btk /
              (ec50_hill_activation_nrg1_btk + (coef_activation_btk_nrg1_her3_her2 * NRG1_E2_E3p / conc_reference_hill + coef_activation_btk_nrg1_her4_her2 * NRG1_E2_E4p / conc_reference_hill)^hill_activation_nrg1_btk)) * v_tumor_cell
    v65 <- (koff_btk * BTK_p) * v_tumor_cell

    # ---- ADC trafficking in the tumour ------------------------------
    v66 <- (switch_tumor_present * k_adc_central_adc_ex * adc_central) * vc
    v67 <- (kon_adc * ADC_ex * E2) * v_tumor_cell - (koff_adc * ADC_E2) * v_tumor_cell
    v68 <- (kint_ADC * ADC_E2) * v_tumor_cell
    v69 <- (kdeg_ADC_1 * ADC_E2_int) * v_tumor_cell
    v70 <- (kdeg_ADC_2 * dar * ADC_E2_int) * v_tumor_cell
    v71 <- (kout_PL * PL_cell) * v_tumor_cell
    v72 <- (kper_pl * PL_cell) * v_tumor_cell - (kper_pl * PL_ex) * v_tumor_cell
    v73 <- (kdec_ADC_3 * ADC_ex) * v_tumor_cell
    v74 <- (kdec_ADC_4 * dar * ADC_ex) * v_tumor_cell
    v75 <- (kdec_ADC_3 * ADC_E2) * v_tumor_cell
    v76 <- (kdec_ADC_4 * dar * ADC_E2) * v_tumor_cell
    v77 <- (kcl_PL * PL_ex) * v_tumor_cell

    # ---- tumour growth and death ------------------------------------
    growthDrive <- coef_growth_erk * ERK_p / conc_reference_hill + coef_growth_akt * AKT_p / conc_reference_hill + coef_growth_btk * BTK_p / conc_reference_hill
    v78 <- kgrow_tumor_max * growthDrive^hill_growth / (ec50_hill_growth + growthDrive^hill_growth) *
      (1 - Cells / cellsmax) * Cells
    v79 <- kdeath_tumor * (1 +
                     emax_death_payload * (PL_cell / conc_reference_hill)^hill_death_payload / (ec50_hill_death_payload + (PL_cell / conc_reference_hill)^hill_death_payload) +
                     emax_death_fluorouracil * (fu_tumor / conc_reference_hill)^hill_death_fluorouracil / (ec50_hill_death_fluorouracil + (fu_tumor / conc_reference_hill)^hill_death_fluorouracil)) * Cells

    # =================================================================
    # ODE system (Table S1 sheet Equations)
    # =================================================================
    d/dt(adc_central)    <- 1 / vc * (-v1 - v5 - v7 - v66)
    d/dt(mab_central)    <- 1 / vc * (-v2 - v9 + v7)
    d/dt(adc_peripheral) <- 1 / vp_adc * (v1)
    d/dt(mab_peripheral) <- 1 / vp_adc * (v2)
    d/dt(pl_central)     <- 1 / vc_pl * (-v3 - v4 + v6 + v8)
    d/dt(pl_peripheral)  <- 1 / vp_pl * (v3)
    d/dt(dar)            <- -v10
    d/dt(cap_depot)      <- 1 / v_cap * (-v11)
    d/dt(cap_central)    <- 1 / v_cap * (v11 - v12 - v16)
    d/dt(dfcr)           <- 1 / v_met * (v12 - v13)
    d/dt(dfur)           <- 1 / v_met * (v13 - v14)
    d/dt(fu)             <- 1 / v_met * (v14 - v15)
    d/dt(lap_depot)      <- 1 / vc * (-v17)
    d/dt(lap_central)    <- 1 / vc * (v17 - v19 - v18)
    d/dt(lap_peripheral) <- 1 / vp_lap * (v18)
    d/dt(pyr_depot)      <- 1 / vc * (-v20)
    d/dt(pyr_central)    <- 1 / vc * (v20 - v21 - v22)
    d/dt(pyr_peripheral) <- 1 / vp_pyr * (v21)

    d/dt(EGF)  <- 1 / v_tumor_cell * (-v31)
    d/dt(NRG1) <- 1 / v_tumor_cell * (-v44 - v49)
    d/dt(E1)   <- 1 / v_tumor_cell * (-v31 + v23 - v24)
    d/dt(E2)   <- 1 / v_tumor_cell * (-v32 - 2 * v36 - v40 - v45 - v50 - v67 + v25 - v26)
    d/dt(E3)   <- 1 / v_tumor_cell * (-v40 - v44 + v27 - v28)
    d/dt(E4)   <- 1 / v_tumor_cell * (-v49 + v29 - v30)

    d/dt(EGF_E1)     <- 1 / v_tumor_cell * (v31 - v32)
    d/dt(EGF_E1_E2)  <- 1 / v_tumor_cell * (v32 - v33 - v34)
    d/dt(EGF_E1_E2p) <- 1 / v_tumor_cell * (v33 - v35)
    d/dt(E2_E2)      <- 1 / v_tumor_cell * (v36 - v37 - v38)
    d/dt(E2_E2p)     <- 1 / v_tumor_cell * (v37 - v39)
    d/dt(E2_E3)      <- 1 / v_tumor_cell * (v40 - v41 - v42)
    d/dt(E2_E3p)     <- 1 / v_tumor_cell * (v41 - v43)
    d/dt(NRG1_E3)     <- 1 / v_tumor_cell * (v44 - v45)
    d/dt(NRG1_E2_E3)  <- 1 / v_tumor_cell * (v45 - v46 - v47)
    d/dt(NRG1_E2_E3p) <- 1 / v_tumor_cell * (v46 - v48)
    d/dt(NRG1_E4)     <- 1 / v_tumor_cell * (v49 - v50)
    d/dt(NRG1_E2_E4)  <- 1 / v_tumor_cell * (v50 - v51 - v52)
    d/dt(NRG1_E2_E4p) <- 1 / v_tumor_cell * (v51 - v53)

    d/dt(Raf)      <- 1 / v_tumor_cell * (-v54 + v55)
    d/dt(Raf_p)    <- 1 / v_tumor_cell * (v54 - v55)
    d/dt(ERK)      <- 1 / v_tumor_cell * (-v56 + v57)
    d/dt(ERK_p)    <- 1 / v_tumor_cell * (v56 - v57)
    d/dt(PI3K)     <- 1 / v_tumor_cell * (-v58 + v59)
    d/dt(PI3K_p)   <- 1 / v_tumor_cell * (v58 - v59)
    d/dt(AKT)      <- 1 / v_tumor_cell * (-v60 + v61)
    d/dt(AKT_p)    <- 1 / v_tumor_cell * (v60 - v61)
    d/dt(feedback) <- 1 / v_tumor_cell * (v62 - v63)
    d/dt(BTK)      <- 1 / v_tumor_cell * (-v64 + v65)
    d/dt(BTK_p)    <- 1 / v_tumor_cell * (v64 - v65)

    d/dt(ADC_ex)     <- 1 / v_tumor_cell * (-v67 - v73 + v66)
    d/dt(ADC_E2)     <- 1 / v_tumor_cell * (v67 - v68 - v75)
    d/dt(ADC_E2_int) <- 1 / v_tumor_cell * (v68 - v69)
    d/dt(PL_cell)    <- 1 / v_tumor_cell * (-v71 + v70 - v72)
    d/dt(PL_ex)      <- 1 / v_tumor_cell * (v71 + v76 + v74 - v77 + v72)
    d/dt(Cells)      <- v78 - v79

    # =================================================================
    # Initial conditions (Table S1 sheet Species, SKBR3 / in vivo)
    # The listed values are the drug-free steady state the authors
    # reached by pre-simulating the ligand-free network.
    # =================================================================
    dar(0)      <- mdar
    E1(0)       <- rbase_egfr
    E2(0)       <- rbase_her2
    E3(0)       <- rbase_her3
    E4(0)       <- rbase_her4
    E2_E2(0)    <- e2_e2_0
    E2_E2p(0)   <- e2_e2p_0
    E2_E3(0)    <- e2_e3_0
    E2_E3p(0)   <- e2_e3p_0
    Raf(0)      <- raf_0
    Raf_p(0)    <- rafp_0
    ERK(0)      <- erk_0
    ERK_p(0)    <- erkp_0
    PI3K(0)     <- pi3k_0
    PI3K_p(0)   <- pi3kp_0
    AKT(0)      <- akt_0
    AKT_p(0)    <- aktp_0
    feedback(0) <- rbase_feedback_her3
    BTK(0)      <- btk_0
    Cells(0)    <- cells0

    # =================================================================
    # Readouts.  The paper reports no residual-error model, no IIV and
    # no parameter standard errors, so the model is deterministic.
    # =================================================================
    Cc        <- adc_central   # conjugated ADC in plasma (nmol/L)
    Cc_tab    <- TTmAb         # total antibody, ADC plus naked mAb (nmol/L)
    tumorSize <- Cells         # tumour volume in vivo (mm3) or relative cell number in vitro
  })
}
