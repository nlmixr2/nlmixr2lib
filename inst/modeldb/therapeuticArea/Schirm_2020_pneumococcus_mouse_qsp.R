Schirm_2020_pneumococcus_mouse_qsp <- function() {
  description <- "QSP. Preclinical (mouse). Biomathematical (quantitative systems pharmacology) model of the innate immune response and epithelial/endothelial barrier function during Streptococcus pneumoniae (serotype 3) lung infection in mice (Schirm 2020). Twenty-three ordinary differential equations track pneumococci in the alveolar space (pneumo) and blood (cfub), unaffected and affected epithelial/endothelial barrier cells (epi_u, epi_a), three lines of innate defense -- alveolar macrophages (held constant at am0), neutrophils (neut) and monocyte-derived inflammatory macrophages (im) recruited through blood monocytes (mono) -- and a cytokine/chemokine network of IL-6 (il6), IL-10 (il10), TNF-alpha (tnfa), CCL2/MCP-1 (ccl2), CXCL1/GROa (cxcl1) and CXCL5/LIX (cxcl5), plus a histologic debris score (debris). Barrier damage opens a two-transit delay (cfub_del1, cfub_del2) through which bacteria seed the bloodstream. Delayed macrophage cytokine production (il6_del, tnfa_del, cxcl1_del) and delayed monocyte-to-macrophage differentiation (mono_del) are first-order transit compartments. Two therapies act on the system: ampicillin (dosed into the two-transit antibiotic-effect delay abx_del1 -> abx_del2 -> abx_eff, imposing a loss rate on pneumo) and the anti-C5a Spiegelmer NOX-D19 (a sigmoidal factor zd19 that reduces immune-cell-driven barrier damage over a dose-dependent window). All parameters are the authors' point estimates (evolutionary-strategies fit of murine time-series data; no reported uncertainty, no IIV, no residual error), so every ini() value is fixed(). Infection enters pneumo as a bolus (f = effinf translates applied CFU to CFU/uL of BAL); ampicillin enters abx_del1 as a bolus (f = kabio). Time is in hours. Deterministic simulation; solve and compare against the paper's figures and Table S5 (see the vignette)."
  reference <- paste(
    "Schirm S, Ahnert P, Berger S, Nouailles G, Wienhold SM, Mueller-Redetzky H,",
    "Suttorp N, Loeffler M, Witzenrath M, Scholz M. (2020). A biomathematical",
    "model of immune response and barrier function in mice with pneumococcal",
    "lung infection. PLoS One 15(12):e0243147.",
    "doi:10.1371/journal.pone.0243147.",
    "Revises and extends the earlier pneumococcal-infection model of",
    "Schirm S, Ahnert P, Wienhold S, Mueller-Redetzky H, Nouailles-Kursar G,",
    "Loeffler M, Witzenrath M, Scholz M. (2016). A biomathematical model of",
    "pneumococcal lung infection and antibiotic treatment in mice.",
    "PLoS One 11(5):e0156047. doi:10.1371/journal.pone.0156047;",
    "itself based on the three-stage innate-immune model of",
    "Smith AM, McCullers JA, Adler FR. (2011). Mathematical model of a",
    "three-stage innate immune response to a pneumococcal lung infection.",
    "J Theor Biol 276(1):106-116. doi:10.1016/j.jtbi.2011.01.052."
  )
  vignette <- "Schirm_2020_pneumococcus"

  # Every state below is a genuinely paper-mechanistic immune / infection /
  # barrier / cytokine species with no canonical analogue in
  # data-raw/registers/compartments/. The _del and abx_* states are the
  # authors' first-order transit chains (Schirm 2020 Eqs 4, 11, 15, 20, 23
  # and the IL-6 delay above Eq 17).
  paper_specific_compartments <- c(
    "pneumo",
    "cfub",
    "cfub_del1",
    "cfub_del2",
    "epi_unaffected",
    "epi_a",
    "neut",
    "im",
    "mono",
    "mono_del",
    "il6",
    "il6_del",
    "il10",
    "ccl2",
    "tnfa",
    "tnfa_del",
    "cxcl1",
    "cxcl1_del",
    "cxcl5",
    "debris",
    "abx_del1",
    "abx_del2",
    "abx_eff"
  )

  # Infection is dosed into pneumo; ampicillin into the first antibiotic
  # delay abx_del1 (each injection a bolus, f = kabio).
  dosing <- c("pneumo", "abx_del1")

  paper_specific_parameters <- c(
    "pneumococci_bal0",
    "cfub0",
    "mono0",
    "il100",
    "ccl20",
    "tnfa0",
    "cxcl10",
    "cxcl50",
    "effinf",
    "kcfub_p",
    "dcfub",
    "keu_p",
    "keu_n",
    "kn_il6",
    "kn_cxcl5",
    "kn_cxcl1",
    "nmax_neutrophil_alveolar",
    "kmono_il6",
    "kmono_im_il6",
    "kmono_im_ccl2",
    "dmono",
    "kmono_delay",
    "kmono_unit",
    "kil6_am",
    "kil6_im",
    "kil6_ea",
    "kpdelay",
    "ktnfa_am",
    "ktnfa_im",
    "ktnfa_ea",
    "dtnfa",
    "kccl2_mono",
    "dccl2",
    "kil10_mono",
    "kil10_n",
    "dil10",
    "zil10max",
    "zil10min",
    "zil10nor",
    "zil10_monob",
    "zil10_ccl2b",
    "kcxcl1_ea",
    "kcxcl1_n",
    "kcxcl1_am",
    "kcxcl1_im",
    "dcxcl1",
    "kcxcl5_ea",
    "dcxcl5",
    "kabio",
    "kabio_delay",
    "dabio",
    "zd19max",
    "zd19min",
    "zd19nor",
    "zd19b",
    "d19dose",
    "d19_tstart",
    "d19_tend"
  )

  units <- list(
    time = "h",
    dosing = "CFU (pneumococci into pneumo, scaled by f = effinf) and mg (ampicillin into abx_del1, scaled by f = kabio)",
    concentration = "pneumo / cfub in CFU/uL; epithelial states in percent of barrier cells; neut / im / mono in 1/mL; cytokines and chemokines in pg/mL; debris as a histologic score"
  )

  # Issue #482: analyte, amount units and biological matrix for every ODE
  # state. Units read off Schirm 2020 Fig 4 axes (P/CFUB 1/uL; N/IM 1/mL;
  # cytokines/chemokines pg/mL; barrier EA %) and Table S1. verified = TRUE
  # against Table 1 (data-to-compartment map) and the figure axes.
  compartmentData <- list(
    pneumo = list(
      analyte = "Streptococcus pneumoniae",
      units = "CFU/uL",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    cfub = list(analyte = "Streptococcus pneumoniae", units = "CFU/uL", specimen = "whole blood", verified = TRUE),
    cfub_del1 = list(
      analyte = "bacterial barrier-passage transit 1",
      units = "CFU/uL per h (transit)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cfub_del2 = list(
      analyte = "bacterial barrier-passage transit 2",
      units = "CFU/uL per h (transit)",
      specimen = "not applicable",
      verified = TRUE
    ),
    epi_unaffected = list(
      analyte = "unaffected epithelial/endothelial barrier cells",
      units = "percent of barrier cells",
      specimen = "tissue",
      verified = TRUE
    ),
    epi_a = list(
      analyte = "affected epithelial/endothelial barrier cells (barrier impairment)",
      units = "percent of barrier cells",
      specimen = "tissue",
      verified = TRUE
    ),
    neut = list(analyte = "neutrophils", units = "1/mL", specimen = "bronchoalveolar lavage", verified = TRUE),
    im = list(
      analyte = "monocyte-derived inflammatory macrophages",
      units = "1/mL",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    mono = list(analyte = "blood monocytes", units = "1/mL", specimen = "whole blood", verified = TRUE),
    mono_del = list(
      analyte = "monocyte-to-macrophage differentiation transit",
      units = "1/mL (transit)",
      specimen = "not applicable",
      verified = TRUE
    ),
    il6 = list(analyte = "interleukin-6", units = "pg/mL", specimen = "bronchoalveolar lavage", verified = TRUE),
    il6_del = list(
      analyte = "delayed macrophage IL-6 production transit",
      units = "pg/mL (transit)",
      specimen = "not applicable",
      verified = TRUE
    ),
    il10 = list(
      analyte = "interleukin-10",
      units = "pg/mL",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    ccl2 = list(analyte = "CCL2 / MCP-1", units = "pg/mL", specimen = "bronchoalveolar lavage", verified = TRUE),
    tnfa = list(
      analyte = "tumour necrosis factor alpha",
      units = "pg/mL",
      specimen = "bronchoalveolar lavage",
      verified = TRUE
    ),
    tnfa_del = list(
      analyte = "delayed macrophage TNF-alpha production transit",
      units = "pg/mL (transit)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cxcl1 = list(analyte = "CXCL1 / GROa", units = "pg/mL", specimen = "bronchoalveolar lavage", verified = TRUE),
    cxcl1_del = list(
      analyte = "delayed macrophage CXCL1 production transit",
      units = "pg/mL (transit)",
      specimen = "not applicable",
      verified = TRUE
    ),
    cxcl5 = list(analyte = "CXCL5 / LIX", units = "pg/mL", specimen = "bronchoalveolar lavage", verified = TRUE),
    debris = list(
      analyte = "debris (apoptotic cells, killed bacteria, affected epithelium)",
      units = "histologic score",
      specimen = "tissue",
      verified = TRUE
    ),
    abx_del1 = list(
      analyte = "ampicillin effect, delay compartment 1",
      units = "arbitrary (effect)",
      specimen = "not applicable",
      verified = TRUE
    ),
    abx_del2 = list(
      analyte = "ampicillin effect, delay compartment 2",
      units = "arbitrary (effect)",
      specimen = "not applicable",
      verified = TRUE
    ),
    abx_eff = list(
      analyte = "ampicillin bactericidal effect A(t) on pneumococci",
      units = "1/h (loss-rate contribution)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # No subject-level covariates. Schirm 2020 is a deterministic typical-value
  # QSP fit of pooled murine time-series data; between-mouse variability was
  # explored only by resampling parameters +/-10% (Figs S3, S4), not by a
  # covariate model.
  covariateData <- list()

  population <- list(
    species = "mouse",
    disease_state = "Streptococcus pneumoniae (serotype 3, strain PN36, NCTC 7978) lung infection; transnasal inoculation with 5e6 CFU",
    dose_range = paste(
      "ampicillin 0.4 mg/mouse (0.02 mg/g) intraperitoneally every 12 h,",
      "starting 24 h or 48 h post infection;",
      "NOX-D19 (anti-C5a L-RNA aptamer) 2 or 20 mg/kg intraperitoneally at",
      "0 h and 24 h post infection"
    ),
    regions = "Germany (Charite - Universitaetsmedizin Berlin; University of Leipzig)",
    notes = paste(
      "Mice euthanized 24 h or 48 h post infection; comprehensive time series",
      "(2, 6, 12, 24, 48 h) of pneumococci (CFU in BAL and blood), neutrophils,",
      "alveolar and inflammatory macrophages, blood monocytes, IL-6, IL-10,",
      "TNF-alpha, CCL2, CXCL1, CXCL5 in bronchoalveolar lavage fluid, barrier",
      "function (serum/BALF murine serum albumin ratio, proxied by affected",
      "epithelial cells epi_a) and a semi-quantitative histologic debris score.",
      "Parameters fitted by (1+3)-evolutionary strategies; 50 of 75 parameters",
      "were estimated, the remainder set to known or steady-state values",
      "(Schirm 2020 Results 'Parameter sensitivity')."
    )
  )

  ini({
    # ================================================================
    # Disease-free baseline / initial conditions -- Schirm 2020 Table S1
    # ('Initial conditions. Values were taken from Data.'). Used both as
    # ODE initial conditions and inside the steady-state production terms
    # P_* computed in model(). All set (not estimated) -> fixed().
    # ================================================================
    pneumococci_bal0 <- fixed(1e-6)
    label("Initial pneumococci in BAL P0 (CFU/uL)")  # Table S1
    cfub0 <- fixed(1e-6)
    label("Initial pneumococci in blood CFUB0 (CFU/uL)")  # Table S1
    rbase_epithelial_unaffected <- fixed(99.8)
    label("Baseline unaffected barrier cells EU0, percent of barrier cells (%)")  # Table S1
    rbase_epithelial_affected <- fixed(0.193)
    label("Baseline affected barrier cells EA0, percent of barrier cells (%)")  # Table S1
    rbase_neutrophil <- fixed(351)
    label("Baseline neutrophils N0 (1/mL)")  # Table S1
    rbase_macrophage_alveolar <- fixed(28700)
    label("Alveolar macrophages AM0, held constant (1/mL)")  # Table S1
    rbase_macrophage_inflammatory <- fixed(188)
    label("Baseline inflammatory macrophages IM0 (1/mL)")  # Table S1
    mono0 <- fixed(0.201)
    label("Baseline blood monocytes MONO0 (1/mL)")  # Table S1
    rbase_il6 <- fixed(1.18)
    label("Baseline IL-6 IL60 (pg/mL)")  # Table S1
    il100 <- fixed(0.210)
    label("Baseline IL-10 IL100 (pg/mL)")  # Table S1
    ccl20 <- fixed(0)
    label("Baseline CCL2 CCL20 (pg/mL)")  # Table S1
    tnfa0 <- fixed(1.64)
    label("Baseline TNF-alpha TNFa0 (pg/mL)")  # Table S1
    cxcl10 <- fixed(7.05)
    label("Baseline CXCL1 CXCL10 (pg/mL)")  # Table S1
    cxcl50 <- fixed(50.2)
    label("Baseline CXCL5 CXCL50 (pg/mL)")  # Table S1
    rbase_debris <- fixed(1)
    label("Baseline semi-quantitative histologic debris score D0 (unitless)")  # Table S1

    # ================================================================
    # Cell-kinetic parameters -- Schirm 2020 Table S2. Second-order and
    # production-rate constants carry composite units the paper does not
    # tabulate; those labels end in '(not stated)'.
    # ================================================================
    effinf <- fixed(1e-3)
    label("Seeding efficacy EffInf, applied CFU to CFU/uL of BAL; dosing f() into pneumo (unitless)")  # Table S2 (set)
    kgrow_pneumococcus <- fixed(2)
    label("Initial bacterial growth rate kP (1/h)")  # Table S2 (fitted)
    popmax_pneumococcus <- fixed(5000)
    label("Maximal bacterial density Pmax (CFU/uL)")  # Table S2 (set)
    kkill_pneumococcus_neutrophil <- fixed(2.45e-5)
    label("Bacterial clearance by neutrophils kP_N (not stated)")  # Table S2 (fitted)
    kp_am <- fixed(3.14e-4)
    label("Bacterial clearance by alveolar macrophages kP_AM (not stated)")  # Table S2 (fitted)
    kp_im <- fixed(4.10e-4)
    label("Bacterial clearance by inflammatory macrophages kP_IM (not stated)")  # Table S2 (fitted)
    km_immune_killing <- fixed(5)
    label("Michaelis-Menten constant n for immune killing (CFU/uL)")  # Table S2 (set, not identifiable)
    kcfub_p <- fixed(2.30)
    label("Bacterial migration rate through barrier kCFUB_P (not stated)")  # Table S2 (fitted)
    kp_cfub_delay <- fixed(0.117)
    label("Delay rate of bacterial migration kDelay_P_CFUB (1/h)")  # Table S2 (fitted)
    dcfub <- fixed(47.2)
    label("Bacterial clearance in blood dCFUB (1/h)")  # Table S2 (fitted)

    keu_p <- fixed(1.38e-7)
    label("Epithelial activation rate by bacteria kEU_P (not stated)")  # Table S2 (fitted)
    keu_n <- fixed(1.32e-8)
    label("Epithelial activation rate by neutrophils kEU_N (not stated)")  # Table S2 (fitted)
    kdeath_epithelial_affected <- fixed(0.419)
    label("Degradation rate of affected epithelial cells dE (1/h)")  # Table S2 (fitted)

    kn_il6 <- fixed(47.5)
    label("Neutrophil recruitment by IL-6 kN_IL6 (not stated)")  # Table S2 (fitted)
    kn_cxcl5 <- fixed(0.0666)
    label("Neutrophil recruitment by CXCL5 kN_CXCL5 (not stated)")  # Table S2 (fitted)
    kn_cxcl1 <- fixed(0.0150)
    label("Neutrophil recruitment by CXCL1 kN_CXCL1 (not stated)")  # Table S2 (fitted)
    nmax_neutrophil_alveolar <- fixed(1.59e6)
    label("Maximum neutrophils in alveolar space Nmax (1/mL)")  # Table S2 (set, from data)
    kdeath_neutrophil_pneumococcus <- fixed(4.75e-6)
    label("Bacterial-induced neutrophil death rate dN_P (not stated)")  # Table S2 (fitted)
    kdeath_neutrophil <- fixed(0.217)
    label("Neutrophil apoptosis rate dN (1/h)")  # Table S2 (fitted)

    kmono_il6 <- fixed(1.25e-4)
    label("Monocyte recruitment rate by IL-6 kMONO_IL6 (not stated)")  # Table S2 (fitted)
    kmono_im_il6 <- fixed(1.02e-6)
    label("Monocyte differentiation rate by IL-6 kMONO_IM_IL6 (not stated)")  # Table S2 (fitted)
    kmono_im_ccl2 <- fixed(3.09e-3)
    label("Monocyte differentiation rate by CCL2 kMONO_IM_CCL2 (not stated)")  # Table S2 (fitted)
    dmono <- fixed(300)
    label("Monocyte degradation rate dMONO (1/h)")  # Table S2 (fitted)
    kmono_delay <- fixed(0.227)
    label("Delay rate of monocyte differentiation kDelay_MONO (1/h)")  # Table S2 (fitted)
    kmono_unit <- fixed(1000)
    label("Monocyte-output to macrophage unit-translation factor kMONO (unitless)")  # Table S2 (set)
    kdeath_macrophage_inflammatory <- fixed(0.0215)
    label("Inflammatory macrophage degradation rate dIM (1/h)")  # Table S2 (fitted)

    kd_n_p <- fixed(3.65e-10)
    label("Debris from bacterial-induced neutrophil death kD_N_P (not stated)")  # Table S2 (fitted)
    kd_ea <- fixed(0.193)
    label("Debris from epithelial cell death kD_EA (not stated)")  # Table S2 (fitted)
    kprod_debris_neutrophil <- fixed(9.11e-6)
    label("Debris from neutrophil death kD_N (not stated)")  # Table S2 (fitted)

    # ================================================================
    # Cytokine / chemokine parameters -- Schirm 2020 Table S3.
    # ================================================================
    kil6_am <- fixed(1.97e-4)
    label("IL-6 production by alveolar macrophages kIL6_AM (not stated)")  # Table S3 (fitted)
    kil6_im <- fixed(2.30e-4)
    label("IL-6 production by inflammatory macrophages kIL6_IM (not stated)")  # Table S3 (fitted)
    kil6_ea <- fixed(16.5)
    label("IL-6 production by affected epithelial cells kIL6_EA (not stated)")  # Table S3 (fitted)
    kdeg_il6 <- fixed(36.1)
    label("IL-6 degradation dIL6 (1/h)")  # Table S3 (fitted)
    kpdelay <- fixed(0.306)
    label("Delay rate of macrophage cytokine production kDelay_P (1/h)")  # Table S3 (fitted)

    ktnfa_am <- fixed(1.97e-4)
    label("TNF-alpha production by alveolar macrophages kTNFa_AM (not stated)")  # Table S3 (set, analogous to IL-6)
    ktnfa_im <- fixed(2.30e-4)
    label("TNF-alpha production by inflammatory macrophages kTNFa_IM (not stated)")  # Table S3 (set, analogous to IL-6)
    ktnfa_ea <- fixed(16.5)
    label("TNF-alpha production by affected epithelial cells kTNFa_EA (not stated)")  # Table S3 (set, analogous to IL-6)
    dtnfa <- fixed(36.1)
    label("TNF-alpha degradation dTNFa (1/h)")  # Table S3 (set, analogous to IL-6)

    kccl2_mono <- fixed(512)
    label("CCL2 production by monocytes kCCL2_MONO (not stated)")  # Table S3 (fitted)
    dccl2 <- fixed(0.0740)
    label("CCL2 degradation dCCL2 (1/h)")  # Table S3 (fitted)

    kil10_mono <- fixed(0.115)
    label("IL-10 production by monocytes kIL10_MONO (not stated)")  # Table S3 (fitted)
    kil10_n <- fixed(4.98e-5)
    label("IL-10 production by neutrophils kIL10_N (not stated)")  # Table S3 (fitted)
    dil10 <- fixed(0.296)
    label("IL-10 degradation dIL10 (1/h)")  # Table S3 (fitted)
    zil10max <- fixed(0.138)
    label("Maximum barrier/immune suppression by IL-10 ZIL10max (unitless)")  # Table S3 (fitted)
    zil10min <- fixed(1.39)
    label("Minimum barrier/immune suppression by IL-10 ZIL10min (unitless)")  # Table S3 (fitted)
    zil10nor <- fixed(1)
    label("Steady-state suppression by IL-10 ZIL10nor (unitless)")  # Table S3 (set, steady state)
    zil10_monob <- fixed(4.14)
    label("Sensitivity of monocyte-recruitment suppression by IL-10 ZIL10_MONOb (unitless)")  # Table S3 (fitted)
    zil10_ccl2b <- fixed(0.0202)
    label("Sensitivity of CCL2-production suppression by IL-10 ZIL10_CCL2b (unitless)")  # Table S3 (fitted)

    kcxcl1_ea <- fixed(16500)
    label("CXCL1 production by affected epithelial cells kCXCL1_EA (not stated)")  # Table S3 (fitted)
    kcxcl1_n <- fixed(0.0457)
    label("CXCL1 production by neutrophils kCXCL1_N (not stated)")  # Table S3 (fitted)
    kcxcl1_am <- fixed(1.68e-3)
    label("CXCL1 production by alveolar macrophages kCXCL1_AM (not stated)")  # Table S3 (fitted)
    kcxcl1_im <- fixed(1.05e-2)
    label("CXCL1 production by inflammatory macrophages kCXCL1_IM (not stated)")  # Table S3 (fitted)
    dcxcl1 <- fixed(490)
    label("CXCL1 degradation dCXCL1 (1/h)")  # Table S3 (fitted)

    kcxcl5_ea <- fixed(33.1)
    label("CXCL5 production by affected epithelial cells kCXCL5_EA (not stated)")  # Table S3 (fitted)
    dcxcl5 <- fixed(0.328)
    label("CXCL5 degradation dCXCL5 (1/h)")  # Table S3 (fitted)

    # ================================================================
    # Intervention parameters -- Schirm 2020 Table S4. Injection-duration
    # constants tPneu (1 min) and tABIO (0.1 h) are not encoded here: the
    # paper's 1/t normalization over a t-wide pulse integrates to a bolus,
    # so infection and ampicillin enter their compartments as bolus doses
    # (see model() and the vignette 'Assumptions and deviations').
    # ================================================================
    kabio <- fixed(6.92)
    label("Antibiotic (ampicillin) effect factor kABIO; dosing f() into abx_del1 (unitless)")  # Table S4 (fitted)
    kabio_delay <- fixed(0.666)
    label("Delay rate of antibiotic effect kDelay_ABIO (1/h)")  # Table S4 (fitted)
    dabio <- fixed(7.74e-3)
    label("Waning rate of antibiotic effect dABIO (1/h)")  # Table S4 (fitted)
    zd19max <- fixed(0)
    label("Maximal barrier-damage suppression by NOX-D19 ZD19max (unitless)")  # Table S4 (set)
    zd19min <- fixed(1)
    label("Minimal barrier-damage suppression by NOX-D19 ZD19min (unitless)")  # Table S4 (set)
    zd19nor <- fixed(0.584)
    label("Barrier-damage suppression at 1 mg/kg NOX-D19 ZD19nor (unitless)")  # Table S4 (fitted)
    zd19b <- fixed(0.327)
    label("NOX-D19 sensitivity exponent ZD19b (unitless)")  # Table S4 (fitted)

    # ----------------------------------------------------------------
    # NOX-D19 administration schedule. NOT a Schirm 2020 parameter: this
    # encodes 'D19(t) is set to the dose of NOX-D19 for 24 hours after
    # application, and to zero otherwise' (text below Eq 8). The paper
    # applies NOX-D19 at 0 h and 24 h post infection, so the two
    # consecutive 24 h windows give a single active window [0, 48] h at
    # the chosen dose. Defaults to no treatment (d19dose = 0 -> zd19 = 1).
    # ----------------------------------------------------------------
    d19dose <- fixed(0)
    label("NOX-D19 dose active over the window, 0 = untreated (mg/kg)")  # Methods (set per scenario)
    d19_tstart <- fixed(0)
    label("NOX-D19 active-window start post infection (h)")  # Methods: applied at 0 h
    d19_tend <- fixed(48)
    label("NOX-D19 active-window end post infection (h)")  # Methods: 0 h and 24 h applications, 24 h each
  })

  model({
    # ================================================================
    # Steady-state production terms P_* -- derived so the disease-free
    # system (pneumo = 0, states at baseline) is at rest. Formulas and
    # numeric values match Schirm 2020 Eqs 6, 7, 13, 16, 17, 18, 21, 24,
    # 25, 26 and the 'set (steady state cond.)' rows of Tables S2/S3.
    # ================================================================
    peu <- keu_n * rbase_epithelial_unaffected * rbase_neutrophil  # Eq 6: PEU = kEU_N*EU0*N0
    pea <- kdeath_epithelial_affected * rbase_epithelial_affected - keu_n * rbase_epithelial_unaffected * rbase_neutrophil  # Eq 7
    pn <- kdeath_neutrophil * rbase_neutrophil - (kn_il6 * rbase_il6 + kn_cxcl5 * cxcl50 + kn_cxcl1 * cxcl10) * (1 - rbase_neutrophil / nmax_neutrophil_alveolar)  # Eq 13
    pmono <- kmono_im_il6 * mono0 * rbase_il6 + dmono * mono0 - kmono_il6 * rbase_il6  # Eq 26 (ZIL100 = 1)
    pim <- kdeath_macrophage_inflammatory * rbase_macrophage_inflammatory - kmono_unit * kmono_im_il6 * rbase_il6 * mono0  # Eq 16
    pil6 <- kdeg_il6 * rbase_il6 - kil6_ea * rbase_epithelial_affected  # Eq 17
    ptnfa <- dtnfa * tnfa0 - ktnfa_ea * rbase_epithelial_affected  # Eq 21
    pil10 <- dil10 * il100 - kil10_n * rbase_neutrophil - kil10_mono * mono0  # Eq 18
    pcxcl1 <- dcxcl1 * cxcl10 - kcxcl1_ea * rbase_epithelial_affected - kcxcl1_n * rbase_neutrophil  # Eq 24
    pcxcl5 <- dcxcl5 * cxcl50 - kcxcl5_ea * rbase_epithelial_affected  # Eq 25
    dd <- (kprod_debris_neutrophil * rbase_neutrophil + kd_ea * rbase_epithelial_affected) / rbase_debris  # Eq 26 / Eq 44 steady state
    # Initial charge of the monocyte-differentiation delay compartment
    # (Table S1 'IMsv', = 1.07e-6 with the baseline values).
    cm0 <- kmono_im_il6 * rbase_il6 * mono0 / kmono_delay

    # IL-10 anti-inflammatory sigmoidal factors (Eq 19); different
    # sensitivities for monocyte recruitment and for CCL2 production.
    zil10_mono <- zil10max - (zil10max - zil10min) *
      exp(-log((zil10max - zil10min) / (zil10max - zil10nor)) *
        (il10 / il100)^zil10_monob)
    zil10_ccl2 <- zil10max - (zil10max - zil10min) *
      exp(-log((zil10max - zil10min) / (zil10max - zil10nor)) *
        (il10 / il100)^zil10_ccl2b)

    # NOX-D19 active dose and barrier-protection factor (Eq 8). zd19 = 1
    # when d19 = 0 (no protection), falling toward zd19max as dose rises.
    d19 <- d19dose * (t >= d19_tstart) * (t < d19_tend)
    zd19 <- zd19max - (zd19max - zd19min) *
      exp(-log((zd19max - zd19min) / (zd19max - zd19nor)) * d19^zd19b)

    # Immune-cell-driven barrier damage flux (EU -> EA), modulated by
    # NOX-D19 (Eqs 9/17 for the EU loss, Eqs 10/18 for the EA gain).
    dmg <- (keu_p * pneumo * epi_unaffected + keu_n * epi_unaffected * neut) * zd19

    # ================================================================
    # Pneumococci in the alveolar space (Eq 2/5). Logistic growth minus
    # saturable (Michaelis-Menten) killing by the three defense lines,
    # minus barrier migration to blood, minus the antibiotic effect.
    # Infection enters here as a bolus dose (f = effinf).
    # ================================================================
    d/dt(pneumo) <- kgrow_pneumococcus * pneumo * (1 - pneumo / popmax_pneumococcus) -
      (kp_am * rbase_macrophage_alveolar + kkill_pneumococcus_neutrophil * neut + kp_im * im) * pneumo / (km_immune_killing + pneumo) -
      kcfub_p * pneumo * epi_a - abx_eff * pneumo

    # Bacterial passage to the bloodstream: two first-order transit delays
    # fed by the barrier-dependent efflux kCFUB_P*P*EA (Eqs 11, 12).
    d/dt(cfub_del1) <- kcfub_p * pneumo * epi_a - kp_cfub_delay * cfub_del1
    d/dt(cfub_del2) <- kp_cfub_delay * cfub_del1 - kp_cfub_delay * cfub_del2
    d/dt(cfub) <- kp_cfub_delay * cfub_del2 - dcfub * cfub

    # Epithelial/endothelial barrier: unaffected cells convert to affected
    # cells through the (NOX-D19-modulated) damage flux (Eqs 17, 18).
    d/dt(epi_unaffected) <- -dmg + peu
    d/dt(epi_a) <- dmg + pea - kdeath_epithelial_affected * epi_a

    # Neutrophils: chemokine/cytokine-driven recruitment saturated by Nmax,
    # minus bacterial-fighting and apoptotic loss (Eq 13/24).
    d/dt(neut) <- (kn_il6 * il6 + kn_cxcl5 * cxcl5 + kn_cxcl1 * cxcl1) *
      (1 - neut / nmax_neutrophil_alveolar) - kdeath_neutrophil_pneumococcus * neut * pneumo - kdeath_neutrophil * neut + pn

    # Blood monocytes, their differentiation delay, and inflammatory
    # macrophages (Eqs 14, 15, 16). kmono_unit translates monocyte output
    # into macrophage units.
    d/dt(mono) <- kmono_il6 * il6 * zil10_mono -
      (kmono_im_il6 * il6 + kmono_im_ccl2 * ccl2) * mono - dmono * mono + pmono
    d/dt(mono_del) <- (kmono_im_il6 * il6 + kmono_im_ccl2 * ccl2) * mono -
      kmono_delay * mono_del
    d/dt(im) <- kmono_unit * kmono_delay * mono_del - kdeath_macrophage_inflammatory * im + pim

    # IL-6: produced by affected epithelial cells (immediate) and by
    # macrophages (delayed via il6_del), first-order elimination (Eq 17).
    d/dt(il6_del) <- (kil6_am * rbase_macrophage_alveolar + kil6_im * im) * pneumo - kpdelay * il6_del
    d/dt(il6) <- kil6_ea * epi_a + kpdelay * il6_del - kdeg_il6 * il6 + pil6

    # IL-10: anti-inflammatory, produced by monocytes and neutrophils (Eq 18).
    d/dt(il10) <- kil10_mono * mono + kil10_n * neut - dil10 * il10 + pil10

    # CCL2 / MCP-1: produced by monocytes, scaled by affected-epithelial
    # excess over baseline, suppressed by IL-10 (Eq 22).
    d/dt(ccl2) <- kccl2_mono * mono * (epi_a / rbase_epithelial_affected - 1) * zil10_ccl2 -
      dccl2 * ccl2

    # TNF-alpha: outcome marker, no feedback; parameters set to IL-6's
    # (Eqs 20, 21).
    d/dt(tnfa_del) <- (ktnfa_am * rbase_macrophage_alveolar + ktnfa_im * im) * pneumo -
      kpdelay * tnfa_del
    d/dt(tnfa) <- ktnfa_ea * epi_a + kpdelay * tnfa_del - dtnfa * tnfa + ptnfa

    # CXCL1 / GROa: produced by epithelial cells, neutrophils and
    # (delayed) macrophages (Eqs 23, 24).
    d/dt(cxcl1_del) <- (kcxcl1_am * rbase_macrophage_alveolar + kcxcl1_im * im) * pneumo -
      kpdelay * cxcl1_del
    d/dt(cxcl1) <- kcxcl1_ea * epi_a + kcxcl1_n * neut + kpdelay * cxcl1_del -
      dcxcl1 * cxcl1 + pcxcl1

    # CXCL5 / LIX: produced exclusively by affected epithelial cells (Eq 25).
    d/dt(cxcl5) <- kcxcl5_ea * epi_a - dcxcl5 * cxcl5 + pcxcl5

    # Debris / histologic score: outcome marker, no feedback (Eq 26).
    d/dt(debris) <- kd_n_p * neut * pneumo + kprod_debris_neutrophil * neut + kd_ea * epi_a -
      dd * debris

    # Antibiotic effect A(t): each ampicillin injection enters abx_del1 as
    # a bolus (f = kabio), passes two first-order delays, and wanes at
    # dabio; abx_eff multiplies pneumo in the dP/dt equation (Eqs 3, 4, 5).
    d/dt(abx_del1) <- -kabio_delay * abx_del1
    d/dt(abx_del2) <- kabio_delay * abx_del1 - kabio_delay * abx_del2
    d/dt(abx_eff) <- kabio_delay * abx_del2 - dabio * abx_eff

    # Dosing bioavailabilities: an infection bolus of applied CFU into
    # pneumo is scaled to CFU/uL of BAL by effinf; an ampicillin dose into
    # abx_del1 is scaled by the antibiotic effect factor kabio (the
    # doseABIO*kABIO per-injection charge of Eq 3 in the bolus limit).
    f(pneumo) <- effinf
    f(abx_del1) <- kabio

    # Initial conditions (Table S1). Delay compartments cfub_del1/2,
    # il6_del, tnfa_del, cxcl1_del and abx_del1/2, abx_eff start at 0
    # (their fluxes vanish when pneumo = 0), so they are left at the
    # rxode2 default of 0. mono_del starts at the calculated 'IMsv'.
    pneumo(0) <- pneumococci_bal0
    cfub(0) <- cfub0
    epi_unaffected(0) <- rbase_epithelial_unaffected
    epi_a(0) <- rbase_epithelial_affected
    neut(0) <- rbase_neutrophil
    im(0) <- rbase_macrophage_inflammatory
    mono(0) <- mono0
    mono_del(0) <- cm0
    il6(0) <- rbase_il6
    il10(0) <- il100
    ccl2(0) <- ccl20
    tnfa(0) <- tnfa0
    cxcl1(0) <- cxcl10
    cxcl5(0) <- cxcl50
    debris(0) <- rbase_debris
  })
}
