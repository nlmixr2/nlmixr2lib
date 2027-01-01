Dai_2021_covid19_qsp <- function() {
  description <- paste(
    "QSP. Prototype quantitative systems pharmacology model of the",
    "immune response to SARS-CoV-2 infection: within-host viral",
    "dynamics coupled to innate and adaptive immunity and to alveolar",
    "tissue damage and regeneration, released by Pfizer for community",
    "development. 51 ODE states (48 biological, 3 bookkeeping) across",
    "an alveolar and a plasma compartment: virus, healthy / infected /",
    "damaged alveolar type I and type II cells, dendritic cells, M1",
    "macrophages, neutrophils, CD4+ Th1 / Th17 / Treg and CD8+",
    "cytotoxic T cells, eleven cytokines (TNFa, IL-6, IL-1b, type I",
    "IFN, IFNg, IL-2, IL-12, IL-17, IL-10, TGFb, GM-CSF) in both",
    "compartments, and the biomarkers surfactant protein D, ferritin",
    "and C-reactive protein. Innate cells are activated by virus,",
    "infected cells and damaged cells through saturable (Michaelis-",
    "Menten) sensing. No drug is included. Parameters are",
    "hand-calibrated literature / assumed constants (qualitative unit",
    "tests), not maximum-likelihood estimates; no IIV or residual",
    "error. Predecessor of Rao_2023_covid19_qsp.",
    sep = " "
  )
  reference <- paste(
    "Dai W, Rao R, Sher A, Tania N, Musante CJ, Allen R.",
    "A Prototype QSP Model of the Immune Response to SARS-CoV-2 for",
    "Community Development.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(1):18-29.",
    "doi:10.1002/psp4.12574.",
    "Equations and parameter values from the authors' MATLAB",
    "implementation released with the paper (Supplementary Material",
    "zip archive covid19_immune_model, files covid19_dxdt.m,",
    "SolveBalances.m, covidEventsFcn.m, get_data_dictionary.m;",
    "also at https://github.com/openPfizer/covid19-immune-model) and",
    "the parameter / initial-condition workbook Initialize.xlsx",
    "(Supplementary Table S6, sheets Parameters and IC).",
    sep = " "
  )
  vignette <- "Dai_2021_covid19_qsp"
  dosing <- "V"

  paper_specific_compartments <- c(
    "V",
    "AT1",
    "AT2",
    "I",
    "dAT1",
    "dAT2",
    "pDC",
    "M1",
    "N",
    "Th1",
    "Th17",
    "CTL",
    "Treg",
    "TNFa",
    "IL6",
    "IL1b",
    "IFNb",
    "IFNg",
    "IL2",
    "IL12",
    "IL17",
    "IL10",
    "TGFb",
    "GMCSF",
    "SPD",
    "FER",
    "TNFa_c",
    "IL6_c",
    "IL1b_c",
    "IFNb_c",
    "IFNg_c",
    "IL2_c",
    "IL12_c",
    "IL17_c",
    "IL10_c",
    "TGFb_c",
    "GMCSF_c",
    "SPD_c",
    "FER_c",
    "pDC_c",
    "M1_c",
    "N_c",
    "Th1_c",
    "Th17_c",
    "CTL_c",
    "Treg_c",
    "CRPExtracellular",
    "Blood_CRP",
    "vpeaked",
    "AT1_postclear",
    "AT2_postclear"
  )
  paper_specific_parameters <- c("f_int", "k_v_innate", "prod_virus")

  units <- list(
    time = "h",
    dosing = paste(
      "viral RNA molecules/mL: the viral inoculum is a bolus into the",
      "virus state V (1e6 in the nominal unit test); no drug"
    ),
    concentration = paste(
      "virus: viral RNA molecules/mL; alveolar cells: cells; alveolar",
      "cytokines and biomarkers: pmol; plasma cytokines and biomarkers:",
      "pmol/mL; plasma immune cells: cells/mL. Derived outputs: plasma",
      "and alveolar cytokines in pg/mL, CRP in mg/L, ferritin and SP-D",
      "in ng/mL."
    )
  )

  compartmentData <- list(
    V = list(analyte = "SARS-CoV-2 viral RNA", units = "viral RNA molecules/mL", specimen = "tissue", verified = TRUE),
    AT1 = list(analyte = "healthy alveolar type I cells", units = "cells", specimen = "tissue", verified = TRUE),
    AT2 = list(
      analyte = "healthy (susceptible) alveolar type II cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    I = list(analyte = "infected alveolar type II cells", units = "cells", specimen = "tissue", verified = TRUE),
    dAT1 = list(analyte = "damaged alveolar type I cells", units = "cells", specimen = "tissue", verified = TRUE),
    dAT2 = list(analyte = "damaged alveolar type II cells", units = "cells", specimen = "tissue", verified = TRUE),
    pDC = list(analyte = "activated (mature) dendritic cells", units = "cells", specimen = "tissue", verified = TRUE),
    M1 = list(analyte = "activated M1 macrophages", units = "cells", specimen = "tissue", verified = TRUE),
    N = list(analyte = "activated neutrophils", units = "cells", specimen = "tissue", verified = TRUE),
    Th1 = list(analyte = "activated CD4+ Th1 cells", units = "cells", specimen = "tissue", verified = TRUE),
    Th17 = list(analyte = "activated CD4+ Th17 cells", units = "cells", specimen = "tissue", verified = TRUE),
    CTL = list(analyte = "activated CD8+ cytotoxic T cells", units = "cells", specimen = "tissue", verified = TRUE),
    Treg = list(analyte = "activated CD4+ regulatory T cells", units = "cells", specimen = "tissue", verified = TRUE),
    TNFa = list(analyte = "tumor necrosis factor alpha", units = "pmol", specimen = "tissue", verified = TRUE),
    IL6 = list(analyte = "interleukin-6", units = "pmol", specimen = "tissue", verified = TRUE),
    IL1b = list(analyte = "interleukin-1 beta", units = "pmol", specimen = "tissue", verified = TRUE),
    IFNb = list(analyte = "type I interferon", units = "pmol", specimen = "tissue", verified = TRUE),
    IFNg = list(analyte = "interferon gamma", units = "pmol", specimen = "tissue", verified = TRUE),
    IL2 = list(analyte = "interleukin-2", units = "pmol", specimen = "tissue", verified = TRUE),
    IL12 = list(analyte = "interleukin-12", units = "pmol", specimen = "tissue", verified = TRUE),
    IL17 = list(analyte = "interleukin-17", units = "pmol", specimen = "tissue", verified = TRUE),
    IL10 = list(analyte = "interleukin-10", units = "pmol", specimen = "tissue", verified = TRUE),
    TGFb = list(analyte = "transforming growth factor beta", units = "pmol", specimen = "tissue", verified = TRUE),
    GMCSF = list(
      analyte = "granulocyte-macrophage colony-stimulating factor",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    ),
    SPD = list(analyte = "surfactant protein D", units = "pmol", specimen = "tissue", verified = TRUE),
    FER = list(analyte = "ferritin", units = "pmol", specimen = "tissue", verified = TRUE),
    TNFa_c = list(analyte = "tumor necrosis factor alpha", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IL6_c = list(analyte = "interleukin-6", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IL1b_c = list(analyte = "interleukin-1 beta", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IFNb_c = list(analyte = "type I interferon", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IFNg_c = list(analyte = "interferon gamma", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IL2_c = list(analyte = "interleukin-2", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IL12_c = list(analyte = "interleukin-12", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IL17_c = list(analyte = "interleukin-17", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    IL10_c = list(analyte = "interleukin-10", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    TGFb_c = list(analyte = "transforming growth factor beta", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    GMCSF_c = list(
      analyte = "granulocyte-macrophage colony-stimulating factor",
      units = "pmol/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    SPD_c = list(analyte = "surfactant protein D", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    FER_c = list(analyte = "ferritin", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    pDC_c = list(
      analyte = "activated (mature) dendritic cells",
      units = "cells/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    M1_c = list(analyte = "activated M1 macrophages", units = "cells/mL", specimen = "plasma", verified = TRUE),
    N_c = list(analyte = "activated neutrophils", units = "cells/mL", specimen = "plasma", verified = TRUE),
    Th1_c = list(analyte = "activated CD4+ Th1 cells", units = "cells/mL", specimen = "plasma", verified = TRUE),
    Th17_c = list(analyte = "activated CD4+ Th17 cells", units = "cells/mL", specimen = "plasma", verified = TRUE),
    CTL_c = list(
      analyte = "activated CD8+ cytotoxic T cells",
      units = "cells/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    Treg_c = list(
      analyte = "activated CD4+ regulatory T cells",
      units = "cells/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    CRPExtracellular = list(
      analyte = "C-reactive protein (hepatic)",
      units = "pmol",
      specimen = "tissue",
      verified = TRUE
    ),
    Blood_CRP = list(analyte = "C-reactive protein", units = "pmol/mL", specimen = "plasma", verified = TRUE),
    vpeaked = list(
      analyte = "bookkeeping: cumulative time with viral load at or above v_abort",
      units = "h",
      specimen = "not applicable",
      verified = TRUE
    ),
    AT1_postclear = list(
      analyte = "bookkeeping: change in healthy AT1 cells since viral clearance",
      units = "fraction of hAT1",
      specimen = "not applicable",
      verified = TRUE
    ),
    AT2_postclear = list(
      analyte = "bookkeeping: change in healthy AT2 cells since viral clearance",
      units = "fraction of hAT2",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    age_range = "not applicable (no clinical data were fitted)",
    disease_state = paste(
      "SARS-CoV-2 infection (COVID-19): a nominal moderate, resolving",
      "immune response (unit test U1) and an ARDS-like sustained",
      "hyperinflammatory response (unit test U4)."
    ),
    dose_range = paste(
      "No drug. Viral inoculum 1e6 viral RNA molecules/mL (nominal);",
      "1e5 to 1e7 in the virtual-population analysis."
    ),
    notes = paste(
      "Prototype model calibrated by hand to four qualitative unit",
      "tests (U1 nominal healthy response, U2 no innate recognition,",
      "U3 sterile inflammation, U4 sustained inflammation), not fitted",
      "to individual data. Simulated outputs were compared",
      "qualitatively with published nasopharyngeal viral loads",
      "(Gastine et al.), plasma cytokines in severe COVID-19 (Lucas et",
      "al.; Vanderbeke et al.) and healthy-volunteer immune-cell",
      "counts. The paper's 1000-member virtual population is generated",
      "by Latin-hypercube resampling of 14 parameters and the inoculum,",
      "not by an omega matrix."
    )
  )

  ini({
    # Every value is a hand-calibrated constant from the authors'
    # parameter workbook (Supplementary Table S6 = Initialize.xlsx, sheet
    # 'Parameters'; the row number is given per line). None is a
    # maximum-likelihood estimate, so none carries uncertainty; they are
    # left unfixed so downstream users can recalibrate, as in
    # Rao_2023_covid19_qsp. Labels describe each parameter's role in
    # covid19_dxdt.m, which in places differs from the workbook's own
    # description column (see the vignette). Model time unit is hours.

    # ---- Viral and alveolar cell dynamics ----
    prod_virus <- 0.8; label("Viral shedding rate per infected cell (virions/mL/cell/h)") # Table S6 Parameters row 1
    kinfect <- 4.725e-12; label("Viral infection (endocytosis) rate constant of AT2 cells (mL/virion/h)") # Table S6 Parameters row 2
    km_int_ifnb <- 36; label("IC50 of type I IFN inhibition of AT2 infection (pmol)") # Table S6 Parameters row 3
    f_int <- 1; label("Fraction of endocytosed virus removed from the free pool (unitless)") # Table S6 Parameters row 6
    kel_virus <- 0.00555; label("Endogenous viral clearance rate (1/h)") # Table S6 Parameters row 4
    k_v_innate <- 1e-11; label("Phagocytic clearance of virus and infected cells by DC and M1 (1/cell/h)") # Table S6 Parameters row 5
    kgrow_at2 <- 0.0002674166666667; label("Basal regeneration rate of AT2 cells (1/h)") # Table S6 Parameters row 7
    k_mu_at2 <- 30; label("Amplification of AT2 regeneration by alveolar-cell deficit (unitless)") # Table S6 Parameters row 31
    km_at1_at2 <- 0.9; label("Half-saturation (fraction of reference) of the deficit-driven regeneration and differentiation (unitless)") # Table S6 Parameters row 11
    k_at1_at2 <- 0.0001069666666667; label("Basal differentiation rate of AT2 to AT1 cells (1/h)") # Table S6 Parameters row 10
    k_diff_at1 <- 30; label("Amplification of AT2-to-AT1 differentiation by AT1 deficit (unitless)") # Table S6 Parameters row 32
    b_at2 <- 0.00016045; label("Death rate of healthy AT2 cells (1/h)") # Table S6 Parameters row 15
    k_ros_at2 <- 3.2e-7; label("Maximal neutrophil (ROS) induced damage rate of alveolar cells (1/h)") # Table S6 Parameters row 8
    km_ros_at2 <- 5e10; label("Neutrophil number at half-maximal ROS-induced damage (cells)") # Table S6 Parameters row 9
    k_damage_cyt <- 0.05; label("Overall scaling of cytokine-induced alveolar damage (1/h)") # Table S6 Parameters row 30
    k_damage_tnfa <- 0.01; label("Weight of TNFa-induced alveolar damage (unitless)") # Table S6 Parameters row 22
    km_damage_tnfa <- 319334.4; label("EC50 of TNFa-induced alveolar damage (pmol)") # Table S6 Parameters row 23
    k_damage_il6 <- 0.01; label("Weight of IL-6-induced alveolar damage (unitless)") # Table S6 Parameters row 24
    km_damage_il6 <- 11592; label("EC50 of IL-6-induced alveolar damage (pmol)") # Table S6 Parameters row 25
    k_damage_il1b <- 0.01; label("Weight of IL-1b-induced alveolar damage (unitless)") # Table S6 Parameters row 26
    km_damage_il1b <- 1727404.56; label("EC50 of IL-1b-induced alveolar damage (pmol)") # Table S6 Parameters row 27
    k_damage_ifng <- 0.01; label("Weight of IFNg-induced alveolar damage (unitless)") # Table S6 Parameters row 28
    km_damage_ifng <- 53222.4; label("EC50 of IFNg-induced alveolar damage (pmol)") # Table S6 Parameters row 29
    kdeath_infected <- 0.015; label("Non-specific death rate of infected cells (1/h)") # Table S6 Parameters row 16
    k_kill <- 1.84166e-9; label("CTL killing rate constant of infected cells (1/cell/h)") # Table S6 Parameters row 13
    k_ifnb_kill <- 1.1; label("Maximal type I IFN potentiation of CTL killing (unitless)") # Table S6 Parameters row 12
    km_kill <- 5e5; label("EC50 of type I IFN potentiation of CTL killing (pmol)") # Table S6 Parameters row 14
    kgrow_at1 <- 0; label("Regeneration rate of AT1 cells toward the reference (0 = AT1 sourced only from AT2) (1/h)") # Table S6 Parameters row 17
    b_at1 <- 0.00016045; label("Death rate of healthy AT1 cells (1/h)") # Table S6 Parameters row 20
    b_dat1 <- 0.05; label("Death rate of damaged AT1 and damaged AT2 cells (1/h)") # Table S6 Parameters row 21

    # ---- Dendritic cells ----
    kprod_dc <- 1.15e8; label("Maximal activation rate of dendritic cells (cells/h)") # Table S6 Parameters row 33
    kbasal_dc <- 0; label("Basal activation of dendritic cells (unitless)") # Table S6 Parameters row 34
    kdeath_dc <- 0.001041666666667; label("Death rate of activated dendritic cells (1/h)") # Table S6 Parameters row 35
    k_dc_tnfa <- 10; label("Maximal TNFa induction of DC activation (unitless)") # Table S6 Parameters row 36
    km_dc_tnfa <- 3193.344; label("EC50 of TNFa induction of DC activation (pmol)") # Table S6 Parameters row 37
    k_dc_ifng <- 10; label("Maximal IFNg induction of DC activation (unitless)") # Table S6 Parameters row 38
    km_dc_ifng <- 1064.448; label("EC50 of IFNg induction of DC activation (pmol)") # Table S6 Parameters row 39
    km_dc_il10 <- 46.2672; label("IC50 of IL-10 inhibition of DC activation (pmol)") # Table S6 Parameters row 42

    # ---- Innate antigen sensing (shared by DC, M1 and N) ----
    emax_activation_virus <- 0.3; label("Maximal innate-cell activation by virus (unitless)") # Table S6 Parameters row 45
    ec50_activation_virus <- 5e11; label("EC50 of innate-cell activation by virus (virions/mL)") # Table S6 Parameters row 48
    emax_activation_infected <- 0.03; label("Maximal innate-cell activation by infected cells (unitless)") # Table S6 Parameters row 46
    ec50_activation_infected <- 5e9; label("EC50 of innate-cell activation by infected cells (cells)") # Table S6 Parameters row 49
    k_dat <- 0.3; label("Maximal innate-cell activation by damaged alveolar cells (unitless)") # Table S6 Parameters row 47
    km_dat <- 5e9; label("EC50 of innate-cell activation by damaged alveolar cells (cells)") # Table S6 Parameters row 50

    # ---- Macrophages ----
    kprod_m1 <- 4e8; label("Maximal activation rate of M1 macrophages (cells/h)") # Table S6 Parameters row 43
    kbasal_m1 <- 0; label("Basal activation of M1 macrophages (unitless)") # Table S6 Parameters row 44
    kdeath_m1 <- 0.002791666666667; label("Death rate of activated M1 macrophages (1/h)") # Table S6 Parameters row 53
    k_m1_tnfa <- 10; label("Maximal TNFa induction of M1 activation (unitless)") # Table S6 Parameters row 54
    km_m1_tnfa <- 3200.6016; label("EC50 of TNFa induction of M1 activation (pmol)") # Table S6 Parameters row 55
    k_m1_gmcsf <- 10; label("Maximal GM-CSF induction of M1 (and DC) activation (unitless)") # Table S6 Parameters row 56
    km_m1_gmcsf <- 567.3024; label("EC50 of GM-CSF induction of M1 (and DC) activation (pmol)") # Table S6 Parameters row 57
    k_m1_ifng <- 10; label("Maximal IFNg induction of M1 activation (unitless)") # Table S6 Parameters row 58
    km_m1_ifng <- 800.1504; label("EC50 of IFNg induction of M1 activation (pmol)") # Table S6 Parameters row 59
    km_m1_il10 <- 167.40864; label("IC50 of IL-10 inhibition of M1 activation (pmol)") # Table S6 Parameters row 60

    # ---- Neutrophils ----
    kprod_neutrophil <- 79354300000; label("Maximal activation rate of neutrophils (cells/h)") # Table S6 Parameters row 62
    kbasal_n <- 0; label("Basal activation of neutrophils (unitless)") # Table S6 Parameters row 61
    kdeath_neutrophil <- 0.61800335297; label("Death rate of activated neutrophils (1/h)") # Table S6 Parameters row 71
    k_n_ifng <- 10; label("Maximal IFNg induction of neutrophil activation (unitless)") # Table S6 Parameters row 63
    km_n_ifng <- 53222.4; label("EC50 of IFNg induction of neutrophil activation (pmol)") # Table S6 Parameters row 64
    k_n_tnfa <- 0.1; label("Maximal TNFa induction of neutrophil activation (unitless)") # Table S6 Parameters row 65
    km_n_tnfa <- 5261.76; label("EC50 of TNFa induction of neutrophil activation (pmol)") # Table S6 Parameters row 66
    k_n_gmcsf <- 1; label("Maximal GM-CSF induction of neutrophil activation (unitless)") # Table S6 Parameters row 67
    km_n_gmcsf <- 725.76; label("EC50 of GM-CSF induction of neutrophil activation (pmol)") # Table S6 Parameters row 68
    k_n_il17c <- 10; label("Maximal plasma IL-17 driven neutrophil recruitment (cells/h)") # Table S6 Parameters row 69
    km_n_il17c <- 2237.76; label("EC50 of plasma IL-17 driven neutrophil recruitment (pmol/mL)") # Table S6 Parameters row 70

    # ---- Th1 cells ----
    a_th1 <- 0.02; label("DC-driven activation rate constant of Th1 cells (1/h)") # Table S6 Parameters row 72
    b_th1 <- 0.01962916666667; label("Death rate of activated Th1 cells (1/h)") # Table S6 Parameters row 73
    k_th1_il2 <- 1.5; label("Maximal IL-12 induction of Th1 activation (unitless)") # Table S6 Parameters row 74
    k_th1_il12 <- 0.501984; label("EC50 of IL-12 induction of Th1 activation (pmol)") # Table S6 Parameters row 75
    k_th1_il12il2 <- 2; label("Maximal IL-2 potentiation of IL-12 driven Th1 activation (unitless)") # Table S6 Parameters row 76
    ec50_th1_il12il2 <- 7.52976; label("EC50 of IL-2 potentiation of IL-12 driven Th1 activation (pmol)") # Table S6 Parameters row 77
    k_th1_ifng <- 1; label("Maximal IFNg induction of Th1 activation (unitless)") # Table S6 Parameters row 80
    k_ifng_th1 <- 931.392; label("EC50 of IFNg induction of Th1 activation (pmol)") # Table S6 Parameters row 81
    k_th1_il6 <- 267610.619469; label("IC50 of IL-6 inhibition of IFNg-driven Th1 activation (pmol)") # Table S6 Parameters row 82
    k_th1_il10 <- 32516.12903226; label("IC50 of IL-10 inhibition of Th1 activation (pmol)") # Table S6 Parameters row 78
    k_th1_tgfb <- 1832727.272727; label("IC50 of TGFb inhibition of Th1 activation and Th17-to-Th1 differentiation (pmol)") # Table S6 Parameters row 79
    k_th1_th17 <- 0.01; label("Rate constant of IL-12 driven Th17-to-Th1 differentiation (1/h)") # Table S6 Parameters row 83
    ec50_th1_th17 <- 0.0328608; label("EC50 of IL-12 driven Th17-to-Th1 differentiation (pmol)") # Table S6 Parameters row 84
    k_th1_treg <- 0.005; label("Rate constant of IL-12 driven Treg-to-Th1 differentiation (1/h)") # Table S6 Parameters row 85
    ec50_th1_treg <- 20.92608; label("EC50 of IL-12 driven Treg-to-Th1 differentiation (pmol)") # Table S6 Parameters row 86

    # ---- Th17 cells ----
    a_th17 <- 0.0346; label("DC-driven activation rate constant of Th17 cells (1/h)") # Table S6 Parameters row 87
    b_th17 <- 0.0216125; label("Death rate of activated Th17 cells (1/h)") # Table S6 Parameters row 88
    k_th17_tgfb <- 4; label("Maximal TGFb induction of Th17 activation (unitless)") # Table S6 Parameters row 89
    ec50_th17_tgfb <- 638.372448; label("EC50 of TGFb induction of Th17 activation (pmol)") # Table S6 Parameters row 90
    k_th17_il2 <- 7032558.139535; label("IC50 of IL-2 inhibition of Th17 activation (pmol)") # Table S6 Parameters row 91
    k_th17_ifng <- 6833898.305085; label("IC50 of IFNg inhibition of Th17 activation (pmol)") # Table S6 Parameters row 92
    k_th17_il10 <- 1359101.123596; label("IC50 of IL-10 inhibition of Th17 activation (pmol)") # Table S6 Parameters row 93
    k_th17_il6 <- 1; label("Maximal IL-6 induction of Th17 activation (unitless)") # Table S6 Parameters row 94
    km_th17_il6 <- 42.336; label("EC50 of IL-6 induction of Th17 activation (pmol)") # Table S6 Parameters row 95
    k_th17_il1b <- 1; label("Maximal IL-1b induction of Th17 activation (unitless)") # Table S6 Parameters row 96
    km_th17_il1b <- 20728.85472; label("EC50 of IL-1b induction of Th17 activation (pmol)") # Table S6 Parameters row 97

    # ---- Cytotoxic T cells ----
    a_ctl <- 0.0007215; label("DC-driven activation rate constant of CTL (1/h)") # Table S6 Parameters row 98
    b_ctl <- 0.00245; label("Death rate of activated CTL (1/h)") # Table S6 Parameters row 99
    kmax_mhc1 <- 1; label("Maximal type I IFN (MHC-I) potentiation of CTL activation (unitless)") # Table S6 Parameters row 109
    km_mhc1_ifnb <- 5; label("EC50 of type I IFN (MHC-I) potentiation of CTL activation (pmol)") # Table S6 Parameters row 110
    k_ctl_il2 <- 3; label("Maximal IL-12 induction of CTL activation (unitless)") # Table S6 Parameters row 100
    k_ctl_il12 <- 7.52976; label("EC50 of IL-12 induction of CTL activation (pmol)") # Table S6 Parameters row 101
    k_ctl_il12il2 <- 4; label("Maximal second IL-12 potentiation term of CTL activation (unitless)") # Table S6 Parameters row 102
    ec50_ctl_il12il2 <- 7.52976; label("EC50 of the second IL-12 potentiation term of CTL activation (pmol)") # Table S6 Parameters row 103
    k_ctl_il10 <- 32516.12903226; label("IC50 of IL-10 inhibition of CTL activation (pmol)") # Table S6 Parameters row 104
    k_ctl_tgfb <- 1832727.272727; label("IC50 of TGFb inhibition of CTL activation (pmol)") # Table S6 Parameters row 105
    k_ctl_ifng <- 1; label("Maximal IFNg induction of CTL activation (unitless)") # Table S6 Parameters row 107
    ec50_ctl_ifng <- 931.392; label("EC50 of IFNg induction of CTL activation (pmol)") # Table S6 Parameters row 108
    k_ctl_il6 <- 535221.2389381; label("IC50 of IL-6 inhibition of IFNg-driven CTL activation (pmol)") # Table S6 Parameters row 106

    # ---- Regulatory T cells ----
    a_treg <- 0.02; label("DC-driven activation rate constant of Treg cells (1/h)") # Table S6 Parameters row 111
    b_treg <- 0.01479166666667; label("Death rate of activated Treg cells (1/h)") # Table S6 Parameters row 112
    k_treg_il2 <- 1; label("Maximal IL-2 induction of Treg activation (unitless)") # Table S6 Parameters row 113
    ec50_treg_il2 <- 1.796256; label("EC50 of IL-2 induction of Treg activation (pmol)") # Table S6 Parameters row 114
    k_treg_il17 <- 491707.3170732; label("IC50 of IL-17 inhibition of Treg activation (pmol)") # Table S6 Parameters row 115
    k_treg_il6 <- 535221.2389381; label("IC50 of IL-6 inhibition of Treg activation (pmol)") # Table S6 Parameters row 116
    k_treg_tgfb <- 1; label("Maximal TGFb induction of Treg activation (unitless)") # Table S6 Parameters row 117
    ec50_treg_tgfb <- 32.256; label("EC50 of TGFb induction of Treg activation (pmol)") # Table S6 Parameters row 118

    # ---- Immune-cell transport between alveolar and plasma compartments ----
    ktr_pDC <- 1; label("Alveolar-plasma exchange rate of activated DC (1/h)") # Table S6 Parameters row 220
    ktr_M1 <- 1; label("Alveolar-plasma exchange rate of activated M1 (1/h)") # Table S6 Parameters row 221
    ktr_N <- 1; label("Alveolar-plasma exchange rate of activated neutrophils (1/h)") # Table S6 Parameters row 222
    ktr_Th1 <- 1; label("Alveolar-plasma exchange rate of activated Th1 (1/h)") # Table S6 Parameters row 223
    ktr_Th17 <- 1; label("Alveolar-plasma exchange rate of activated Th17 (1/h)") # Table S6 Parameters row 224
    ktr_CTL <- 1; label("Alveolar-plasma exchange rate of activated CTL (1/h)") # Table S6 Parameters row 225
    ktr_Treg <- 1; label("Alveolar-plasma exchange rate of activated Treg (1/h)") # Table S6 Parameters row 226

    # ---- Biomarkers: surfactant protein D, ferritin, C-reactive protein ----
    kbasal_spd <- 40; label("Basal alveolar SP-D production rate (pmol/h)") # Table S6 Parameters row 119
    a_spd <- 5e-7; label("SP-D release rate per damaged or CTL-killed alveolar cell (pmol/cell/h)") # Table S6 Parameters row 120
    k_ctl_i_spd <- 0.1; label("Weight of CTL-killed infected cells in SP-D release (unitless)") # Table S6 Parameters row 126
    b_spd <- 0.069315; label("Plasma clearance rate of SP-D (1/h)") # Table S6 Parameters row 121
    ktr_SPD <- 0.1; label("Alveolar-to-plasma transport rate of SP-D (1/h)") # Table S6 Parameters row 217
    kbasal_fer <- 0; label("Basal alveolar ferritin production rate (pmol/h)") # Table S6 Parameters row 122
    a_fer <- 7e-6; label("Ferritin release rate per damaged or CTL-killed alveolar cell (pmol/cell/h)") # Table S6 Parameters row 123
    k_ctl_i_fer <- 0.1; label("Weight of CTL-killed infected cells in ferritin release (unitless)") # Table S6 Parameters row 127
    b_fer <- 0.040773; label("Plasma clearance rate of ferritin (1/h)") # Table S6 Parameters row 124
    a_fer_c <- 0.0203865; label("Basal plasma ferritin production rate (pmol/mL/h)") # Table S6 Parameters row 125
    ktr_FER <- 0.1; label("Alveolar-to-plasma transport rate of ferritin (1/h)") # Table S6 Parameters row 218
    k_livercrp <- 520; label("Scaling of hepatic CRP by plasma IL-6; as coded (not stated)") # Table S6 Parameters row 135
    v_liver <- 1660; label("Liver volume (mL)") # Table S6 Parameters row 230
    kcrpsecretion <- 0.01979166666667; label("Secretion rate constant of hepatic CRP (1/h)") # Table S6 Parameters row 133
    k_crp_liver_to_blood <- 0.03685025; label("Liver-to-blood transit rate of CRP (1/h)") # Table S6 Parameters row 131
    k_crp_blood_to_liver <- 0.037875; label("Blood-to-liver transit rate of CRP (1/h)") # Table S6 Parameters row 132
    kdeg_CRP <- 0.12; label("Degradation rate of CRP (1/h)") # Table S6 Parameters row 134
    kbasal_crp <- 7.816666666667; label("Basal production rate of CRP in blood (pmol/mL/h)") # Table S6 Parameters row 130

    # ---- Cytokines (alveolar production, clearance and alveolar-to-plasma transport) ----
    a_tnf <- 0.012975984; label("Overall production scaling of TNFa (pmol/h)") # Table S6 Parameters row 136
    basal_tnfa <- 24; label("Basal TNFa production term (unitless)") # Table S6 Parameters row 196
    a_tnf_i <- 5.6e-5; label("TNFa production per infected cell (1/cell)") # Table S6 Parameters row 138
    a_tnf_at1 <- 0.00014; label("TNFa production per damaged AT1 cell (1/cell)") # Table S6 Parameters row 137
    a_tnf_at2 <- 0.00014; label("TNFa production per damaged AT2 cell (1/cell)") # Table S6 Parameters row 139
    a_tnf_m1 <- 4.2e-5; label("TNFa production per activated M1 (1/cell)") # Table S6 Parameters row 140
    a_tnf_th1 <- 1.128e-9; label("TNFa production per activated Th1 (1/cell)") # Table S6 Parameters row 141
    a_tnf_th17 <- 1.128e-9; label("TNFa production per activated Th17 (1/cell)") # Table S6 Parameters row 142
    b_tnf <- 3.16; label("Clearance rate of TNFa (1/h)") # Table S6 Parameters row 143
    ktr_TNFa <- 0.1; label("Alveolar-to-plasma transport rate of TNFa (1/h)") # Table S6 Parameters row 206
    a_il6 <- 0.00056448; label("Overall production scaling of IL-6 (pmol/h)") # Table S6 Parameters row 144
    basalil6 <- 40; label("Basal IL-6 production term (unitless)") # Table S6 Parameters row 197
    a_il6_i <- 1.2488e-6; label("IL-6 production per infected cell (1/cell)") # Table S6 Parameters row 147
    a_il6_at1 <- 3.122e-6; label("IL-6 production per damaged AT1 cell (1/cell)") # Table S6 Parameters row 146
    a_il6_at2 <- 3.122e-6; label("IL-6 production per damaged AT2 cell (1/cell)") # Table S6 Parameters row 148
    a_il6_m1 <- 1.4476e-6; label("IL-6 production per activated M1 (1/cell)") # Table S6 Parameters row 149
    a_il6_th17 <- 1.2488e-6; label("IL-6 production per activated Th17 (1/cell)") # Table S6 Parameters row 150
    a_il6_neu <- 1.0836e-7; label("IL-6 production per activated neutrophil (1/cell)") # Table S6 Parameters row 151
    b_il6 <- 0.044; label("Clearance rate of IL-6 (1/h)") # Table S6 Parameters row 145
    ktr_IL6 <- 0.1; label("Alveolar-to-plasma transport rate of IL-6 (1/h)") # Table S6 Parameters row 207
    a_il1b <- 0.084672; label("Overall production scaling of IL-1b (pmol/h)") # Table S6 Parameters row 187
    basalil1 <- 5.714285714286; label("Basal IL-1b production term (unitless)") # Table S6 Parameters row 198
    a_il1b_i <- 2.068e-9; label("IL-1b production per infected cell (1/cell)") # Table S6 Parameters row 190
    a_il1b_at2 <- 5.17e-9; label("IL-1b production per damaged AT2 (and, as coded, damaged AT1) cell (1/cell)") # Table S6 Parameters row 191
    a_il1b_m1 <- 2.068e-8; label("IL-1b production per activated M1 (and, as coded, per activated DC) (1/cell)") # Table S6 Parameters row 192
    b_il1b <- 0.088; label("Clearance rate of IL-1b (1/h)") # Table S6 Parameters row 188
    ktr_IL1b <- 0.1; label("Alveolar-to-plasma transport rate of IL-1b (1/h)") # Table S6 Parameters row 208
    a_ifnb <- 0.03174479525952; label("Overall production scaling of type I IFN (pmol/h)") # Table S6 Parameters row 157
    basalifnb <- 8; label("Basal type I IFN production term (unitless)") # Table S6 Parameters row 200
    a_ifnb_i <- 7e-5; label("Type I IFN production per infected cell (1/cell)") # Table S6 Parameters row 160
    a_ifnb_dc <- 7e-5; label("Type I IFN production per activated DC (1/cell)") # Table S6 Parameters row 162
    b_ifnb <- 3.59; label("Clearance rate of type I IFN (1/h)") # Table S6 Parameters row 158
    ktr_IFNb <- 0.1; label("Alveolar-to-plasma transport rate of type I IFN (1/h)") # Table S6 Parameters row 209
    a_ifng <- 0.1269791810381; label("Overall production scaling of IFNg (pmol/h)") # Table S6 Parameters row 152
    basalifng <- 20; label("Basal IFNg production term (unitless)") # Table S6 Parameters row 199
    a_ifng_dc <- 2.17e-9; label("IFNg production per activated DC (1/cell)") # Table S6 Parameters row 154
    a_ifng_th1 <- 6.15e-7; label("IFNg production per activated Th1 (1/cell)") # Table S6 Parameters row 155
    a_ifng_ctl <- 2.928e-5; label("IFNg production per activated CTL (1/cell)") # Table S6 Parameters row 156
    b_ifng <- 3.59; label("Clearance rate of IFNg (1/h)") # Table S6 Parameters row 153
    ktr_IFNg <- 0.1; label("Alveolar-to-plasma transport rate of IFNg (1/h)") # Table S6 Parameters row 210
    a_il2 <- 25.96608; label("Overall production scaling of IL-2 (pmol/h)") # Table S6 Parameters row 166
    basalil2 <- 4; label("Basal IL-2 production term (unitless)") # Table S6 Parameters row 201
    a_il2_dc <- 5.6e-8; label("IL-2 production per activated DC (1/cell)") # Table S6 Parameters row 163
    a_il2_th1 <- 2e-8; label("IL-2 production per activated Th1 (1/cell)") # Table S6 Parameters row 164
    b_il2 <- 1.913; label("Clearance rate of IL-2 (1/h)") # Table S6 Parameters row 165
    ktr_IL2 <- 0.2; label("Alveolar-to-plasma transport rate of IL-2 (1/h)") # Table S6 Parameters row 211
    a_il12 <- 48.26304; label("Overall production scaling of IL-12 (pmol/h)") # Table S6 Parameters row 170
    basalil12 <- 1.2; label("Basal IL-12 production term (unitless)") # Table S6 Parameters row 202
    a_il12_m1 <- 6.18e-8; label("IL-12 production per activated M1 (1/cell)") # Table S6 Parameters row 167
    a_il12_dc <- 4.98e-8; label("IL-12 production per activated DC (1/cell)") # Table S6 Parameters row 168
    b_il12 <- 2.73; label("Clearance rate of IL-12 (1/h)") # Table S6 Parameters row 169
    ktr_IL12 <- 0.1; label("Alveolar-to-plasma transport rate of IL-12 (1/h)") # Table S6 Parameters row 212
    a_il17 <- 0.12997152; label("Overall production scaling of IL-17 (pmol/h)") # Table S6 Parameters row 174
    a_il17_th17 <- 1.05e-5; label("IL-17 production per activated Th17 (1/cell)") # Table S6 Parameters row 171
    a_il17_ctl <- 3.45e-9; label("IL-17 production per activated CTL (1/cell)") # Table S6 Parameters row 172
    b_il17 <- 0.0825; label("Clearance rate of IL-17 (1/h)") # Table S6 Parameters row 173
    ktr_IL17 <- 0.1; label("Alveolar-to-plasma transport rate of IL-17 (1/h)") # Table S6 Parameters row 213
    a_il10 <- 0.272538; label("Overall production scaling of IL-10 (pmol/h)") # Table S6 Parameters row 177
    basalil10 <- 10; label("Basal IL-10 production term (unitless)") # Table S6 Parameters row 203
    a_il10_treg <- 1.146e-5; label("IL-10 production per activated Treg (1/cell)") # Table S6 Parameters row 175
    b_il10 <- 1.22; label("Clearance rate of IL-10 (1/h)") # Table S6 Parameters row 176
    ktr_IL10 <- 0.1; label("Alveolar-to-plasma transport rate of IL-10 (1/h)") # Table S6 Parameters row 214
    a_tgfb <- 2.1506688; label("Overall production scaling of TGFb (pmol/h)") # Table S6 Parameters row 181
    basaltgfb <- 1; label("Basal TGFb production term (unitless)") # Table S6 Parameters row 204
    a_tgfb_th17 <- 7.42e-6; label("TGFb production per activated Th17 (1/cell)") # Table S6 Parameters row 178
    a_tgfb_treg <- 7.15e-6; label("TGFb production per activated Treg (1/cell)") # Table S6 Parameters row 179
    b_tgfb <- 1.9; label("Clearance rate of TGFb (1/h)") # Table S6 Parameters row 180
    ktr_TGFb <- 0.1; label("Alveolar-to-plasma transport rate of TGFb (1/h)") # Table S6 Parameters row 215
    a_gmcsf <- 15.5232; label("Overall production scaling of GM-CSF (pmol/h)") # Table S6 Parameters row 186
    basalgmcsf <- 4; label("Basal GM-CSF production term (unitless)") # Table S6 Parameters row 205
    a_gmcsf_m1 <- 1.27e-6; label("GM-CSF production per activated M1 (1/cell)") # Table S6 Parameters row 182
    a_gmcsf_th1 <- 4.29e-8; label("GM-CSF production per activated Th1 (1/cell)") # Table S6 Parameters row 183
    a_gmcsf_th17 <- 1.15e-7; label("GM-CSF production per activated Th17 (1/cell)") # Table S6 Parameters row 184
    b_gmcsf <- 1; label("Clearance rate of GM-CSF (1/h)") # Table S6 Parameters row 185
    ktr_GMCSF <- 0.1; label("Alveolar-to-plasma transport rate of GM-CSF (1/h)") # Table S6 Parameters row 216

    # ---- Homeostatic references and viral-clearance event ----
    rbase_at1 <- 2e10; label("Reference healthy AT1 cell number for deficit-driven regeneration (cells)") # Table S6 IC row 2 (AT1 initial condition); IC.AT1 in covid19_dxdt.m
    rbase_at2 <- 3e10; label("Reference healthy AT2 cell number for deficit-driven regeneration (cells)") # Table S6 IC row 3 (AT2 initial condition); IC.AT2 in covid19_dxdt.m
    v_abort <- 100; label("Viral load below which infection and shedding stop after the peak, as viral RNA (molecules/mL)") # covidEventsFcn.m: position = x(1) - 1e2
  })

  model({
    # Solve with method = "dop853": the stiff LSODA integrators give up on
    # a fraction of parameter sets of this model (see the vignette).
    # Structural constants from get_data_dictionary.m:
    # 480e6 alveoli * 4.2e6 um^3 * 1e-15 L/um^3 * 1000 mL/L = 2016 mL
    vol_alv_ml <- 2016
    vol_plasma <- 5000 # mL
    # Molecular weights (g/mol for cytokines; kDa for the biomarkers),
    # used only to convert states to the reported concentration units.
    mw_il6 <- 21000
    mw_il2 <- 15500
    mw_il1b <- 17500
    mw_il10 <- 18000
    mw_il12 <- 70000
    mw_il17 <- 35000
    mw_tnfa <- 25900
    mw_ifnb <- 20000
    mw_ifng <- 23000
    mw_tgfb <- 4760
    mw_gmcsf <- 25000
    mw_fer <- 484
    mw_spd <- 43
    mw_crp <- 20

    # ---- Viral-clearance event (SolveBalances.m / covidEventsFcn.m) ----
    # The MATLAB solver stops when V falls through v_abort (direction -1)
    # and restarts with k_int = 0 and A_V = 0, and with the regeneration
    # references IC.AT1 / IC.AT2 reset to the AT1 / AT2 counts at that
    # moment. vpeaked accumulates the hours V has spent at or above
    # v_abort, so `cleared` is 1 only after V has been above the threshold
    # and has come back below it. The 1e-3 h arming time keeps solver
    # round-off in vpeaked (~1e-39 h when V is identically 0) from tripping
    # the switch in an uninfected run. AT1_postclear / AT2_postclear
    # integrate the change in AT1 / AT2 after clearance as a fraction of
    # hAT1 / hAT2, so AT1 - AT1_postclear * hAT1 is the AT1 count at the
    # clearance time. The fractional scale keeps the jump in their
    # derivatives at clearance small relative to the absolute tolerance
    # (in cells it would demand steps below machine precision).
    cleared <- (vpeaked > 1e-3) * (V < v_abort)
    inf_on <- 1 - cleared
    refAT1 <- cleared * (AT1 - AT1_postclear * rbase_at1) + (1 - cleared) * rbase_at1
    refAT2 <- cleared * (AT2 - AT2_postclear * rbase_at2) + (1 - cleared) * rbase_at2

    # ---- Alveolar to plasma transport ----
    tr_TNFa <- ktr_TNFa * TNFa
    tr_IL6 <- ktr_IL6 * IL6
    tr_IL1b <- ktr_IL1b * IL1b
    tr_IFNb <- ktr_IFNb * IFNb
    tr_IFNg <- ktr_IFNg * IFNg
    tr_IL2 <- ktr_IL2 * IL2
    tr_IL12 <- ktr_IL12 * IL12
    tr_IL17 <- ktr_IL17 * IL17
    tr_IL10 <- ktr_IL10 * IL10
    tr_TGFb <- ktr_TGFb * TGFb
    tr_GMCSF <- ktr_GMCSF * GMCSF
    tr_SPD <- ktr_SPD * SPD
    tr_FER <- ktr_FER * FER
    tr_pDC <- ktr_pDC * (pDC / vol_alv_ml - pDC_c)
    tr_M1 <- ktr_M1 * (M1 / vol_alv_ml - M1_c)
    tr_N <- ktr_N * (N / vol_alv_ml - N_c)
    tr_Th1 <- ktr_Th1 * (Th1 / vol_alv_ml - Th1_c)
    tr_Th17 <- ktr_Th17 * (Th17 / vol_alv_ml - Th17_c)
    tr_CTL <- ktr_CTL * (CTL / vol_alv_ml - CTL_c)
    tr_Treg <- ktr_Treg * (Treg / vol_alv_ml - Treg_c)

    # ---- Virus and alveolar cells (Supplementary Equations 1-6) ----
    virus_endocytosis <- inf_on * kinfect * AT2 * V * (1 - IFNb / (km_int_ifnb + IFNb))
    prod_virus_shedding <- inf_on * prod_virus * I
    damage_cyt_AT <- k_damage_cyt *
      (k_damage_tnfa * (TNFa / (km_damage_tnfa + TNFa)) +
        k_damage_il6 * (IL6 / (km_damage_il6 + IL6)) +
        k_damage_il1b * (IL1b / (km_damage_il1b + IL1b)) +
        k_damage_ifng * (IFNg / (km_damage_ifng + IFNg)))
    damage_ROS_AT2 <- k_ros_at2 * N / (km_ros_at2 + N)
    # Alveolar-cell deficits floored at 0 (MATLAB max(..., 0))
    # After clearance the deficits follow directly from AT*_postclear,
    # avoiding the cancellation of two ~1e10 cell counts at the max(., 0)
    # kink.
    defAT_raw <- cleared * (-(AT1_postclear * rbase_at1 + AT2_postclear * rbase_at2)) +
      (1 - cleared) * ((refAT1 + refAT2) - (AT2 + AT1))
    defAT <- defAT_raw * (defAT_raw > 0)
    defAT1_raw <- cleared * (-AT1_postclear * rbase_at1) + (1 - cleared) * (refAT1 - AT1)
    defAT1 <- defAT1_raw * (defAT1_raw > 0)
    growth_AT2 <- kgrow_at2 * (1 + k_mu_at2 * (defAT / (km_at1_at2 * (refAT1 + refAT2) + defAT))) * AT2
    diff_AT2 <- k_at1_at2 * AT2 * (1 + k_diff_at1 * defAT1 / (km_at1_at2 * refAT1 + defAT1))
    kill_CTL_I <- k_kill * (1 + k_ifnb_kill * IFNb / (km_kill + IFNb)) * I * CTL

    rhs_AT2 <- growth_AT2 - virus_endocytosis - damage_ROS_AT2 * AT2 - b_at2 * AT2 -
      damage_cyt_AT * AT2 - diff_AT2
    rhs_AT1 <- kgrow_at1 * defAT1_raw - damage_ROS_AT2 * AT1 - b_at1 * AT1 -
      damage_cyt_AT * AT1 + diff_AT2

    d/dt(V) <- prod_virus_shedding - f_int * virus_endocytosis - kel_virus * V -
      k_v_innate * V * (M1 + pDC)
    d/dt(AT1) <- rhs_AT1
    d/dt(AT2) <- rhs_AT2
    d/dt(I) <- virus_endocytosis - kdeath_infected * I - kill_CTL_I - k_v_innate * I * (M1 + pDC) -
      damage_ROS_AT2 * I
    # Damaged AT2 cells use the damaged-AT1 death rate b_dAT1, as coded.
    d/dt(dAT1) <- damage_ROS_AT2 * AT1 - b_dat1 * dAT1 + damage_cyt_AT * AT1
    d/dt(dAT2) <- damage_ROS_AT2 * (I + AT2) - b_dat1 * dAT2 + damage_cyt_AT * AT2

    # ---- Innate immune cells (Supplementary Equations 7-9) ----
    sense <- emax_activation_virus * V / (ec50_activation_virus + V) + emax_activation_infected * I / (ec50_activation_infected + I) +
      k_dat * (dAT1 + dAT2) / (km_dat + dAT1 + dAT2)

    act_pDC_TNFa <- k_dc_tnfa * (TNFa / (km_dc_tnfa + TNFa))
    act_pDC_IFNg <- k_dc_ifng * (IFNg / (km_dc_ifng + IFNg))
    # DC activation by GM-CSF uses the macrophage GM-CSF parameters, as coded.
    act_pDC_GMCSF <- k_m1_gmcsf * (GMCSF / (km_m1_gmcsf + GMCSF))
    inh_pDC_IL10 <- km_dc_il10 / (km_dc_il10 + IL10)
    d/dt(pDC) <- kprod_dc * (kbasal_dc + sense) * (1 + act_pDC_TNFa + act_pDC_IFNg + act_pDC_GMCSF) *
      inh_pDC_IL10 - kdeath_dc * pDC - tr_pDC * vol_alv_ml

    act_M1_TNFa <- k_m1_tnfa * (TNFa / (km_m1_tnfa + TNFa))
    act_M1_GMCSF <- k_m1_gmcsf * (GMCSF / (km_m1_gmcsf + GMCSF))
    act_M1_IFNg <- k_m1_ifng * (IFNg / (km_m1_ifng + IFNg))
    inh_M1_IL10 <- km_m1_il10 / (km_m1_il10 + IL10)
    d/dt(M1) <- kprod_m1 * (kbasal_m1 + sense) * (1 + act_M1_TNFa + act_M1_GMCSF + act_M1_IFNg) *
      inh_M1_IL10 - kdeath_m1 * M1 - tr_M1 * vol_alv_ml

    act_N_IFNg <- k_n_ifng * IFNg / (IFNg + km_n_ifng)
    act_N_TNFa <- k_n_tnfa * TNFa / (TNFa + km_n_tnfa)
    act_N_GMCSF <- k_n_gmcsf * GMCSF / (GMCSF + km_n_gmcsf)
    rec_N_IL17c <- k_n_il17c * IL17_c / (IL17_c + km_n_il17c)
    d/dt(N) <- kprod_neutrophil * (kbasal_n + sense) * (1 + act_N_IFNg + act_N_TNFa + act_N_GMCSF) +
      rec_N_IL17c - kdeath_neutrophil * N - tr_N * vol_alv_ml

    # ---- Adaptive immune cells (Supplementary Equations 10-13; main-text Eq. 1) ----
    act_Th1_IL12 <- k_th1_il2 * (IL12 / (k_th1_il12 + IL12)) *
      (1 + k_th1_il12il2 * (IL2 / (ec50_th1_il12il2 + IL2)))
    act_Th1_IFNg <- k_th1_ifng * (IFNg / (k_ifng_th1 + IFNg)) * (k_th1_il6 / (k_th1_il6 + IL6))
    inh_Th1_IL10_TGFb <- (k_th1_il10 / (k_th1_il10 + IL10)) * (k_th1_tgfb / (k_th1_tgfb + TGFb))
    diff_Th1_Th17 <- k_th1_th17 * Th17 * (IL12 / (ec50_th1_th17 + IL12)) * (k_th1_tgfb / (k_th1_tgfb + TGFb))
    diff_Th1_Treg <- k_th1_treg * Treg * (IL12 / (ec50_th1_treg + IL12))
    d/dt(Th1) <- a_th1 * pDC * (act_Th1_IL12 + act_Th1_IFNg) * inh_Th1_IL10_TGFb +
      diff_Th1_Th17 + diff_Th1_Treg - b_th1 * Th1 - tr_Th1 * vol_alv_ml

    inh_Th17 <- (k_th17_il2 / (k_th17_il2 + IL2)) * (k_th17_ifng / (k_th17_ifng + IFNg)) *
      (k_th17_il10 / (k_th17_il10 + IL10))
    act_Th17_TGFb <- k_th17_tgfb * (TGFb / (ec50_th17_tgfb + TGFb)) * inh_Th17
    act_Th17_IL6 <- k_th17_il6 * (IL6 / (km_th17_il6 + IL6)) * inh_Th17
    act_Th17_IL1b <- k_th17_il1b * (IL1b / (km_th17_il1b + IL1b)) * inh_Th17
    d/dt(Th17) <- a_th17 * pDC * (act_Th17_TGFb + act_Th17_IL6 + act_Th17_IL1b) - diff_Th1_Th17 -
      b_th17 * Th17 - tr_Th17 * vol_alv_ml

    act_CTL_IFNb <- kmax_mhc1 * (IFNb / (km_mhc1_ifnb + IFNb))
    # The second potentiation factor reads IL12 (not IL2) in covid19_dxdt.m;
    # kept as coded.
    act_CTL_IL12 <- k_ctl_il2 * (IL12 / (k_ctl_il12 + IL12)) *
      (1 + k_ctl_il12il2 * (IL12 / (ec50_ctl_il12il2 + IL12))) *
      (k_ctl_il10 / (k_ctl_il10 + IL10)) * (k_ctl_tgfb / (k_ctl_tgfb + TGFb))
    act_CTL_IFNg <- k_ctl_ifng * (IFNg / (ec50_ctl_ifng + IFNg)) * (k_ctl_il10 / (k_ctl_il10 + IL10)) *
      (k_ctl_tgfb / (k_ctl_tgfb + TGFb)) * (k_ctl_il6 / (k_ctl_il6 + IL6))
    d/dt(CTL) <- a_ctl * pDC * (1 + act_CTL_IFNb) * (1 + act_CTL_IL12 + act_CTL_IFNg) -
      b_ctl * CTL - tr_CTL * vol_alv_ml

    inh_Treg <- (k_treg_il17 / (k_treg_il17 + IL17)) * (k_treg_il6 / (k_treg_il6 + IL6))
    act_Treg_IL2 <- k_treg_il2 * (IL2 / (ec50_treg_il2 + IL2)) * inh_Treg
    act_Treg_TGFb <- k_treg_tgfb * (TGFb / (ec50_treg_tgfb + TGFb)) * inh_Treg
    d/dt(Treg) <- a_treg * pDC * (act_Treg_IL2 + act_Treg_TGFb) - diff_Th1_Treg -
      b_treg * Treg - tr_Treg * vol_alv_ml

    # ---- Alveolar cytokines (Supplementary Equations 14-24) ----
    d/dt(TNFa) <- a_tnf * (basal_tnfa + a_tnf_i * I + a_tnf_at2 * dAT2 + a_tnf_at1 * dAT1 +
      a_tnf_m1 * M1 + a_tnf_th1 * Th1 + a_tnf_th17 * Th17) - b_tnf * TNFa - tr_TNFa
    d/dt(IL6) <- a_il6 * (basalil6 + a_il6_at1 * dAT1 + a_il6_i * I + a_il6_at2 * dAT2 +
      a_il6_m1 * M1 + a_il6_th17 * Th17 + a_il6_neu * N) - b_il6 * IL6 - tr_IL6
    # IL-1b: damaged AT1 cells use a_il1b_at2 and activated DC use a_il1b_m1
    # (covid19_dxdt.m overwrites a_il1b_dc with a_il1b_m1).
    d/dt(IL1b) <- a_il1b * (basalil1 + a_il1b_at2 * dAT1 + a_il1b_i * I + a_il1b_at2 * dAT2 +
      a_il1b_m1 * M1 + a_il1b_m1 * pDC) - b_il1b * IL1b - tr_IL1b
    d/dt(IFNb) <- a_ifnb * (basalifnb + a_ifnb_i * I + a_ifnb_dc * pDC) - b_ifnb * IFNb - tr_IFNb
    d/dt(IFNg) <- a_ifng * (basalifng + a_ifng_dc * pDC + a_ifng_th1 * Th1 + a_ifng_ctl * CTL) -
      b_ifng * IFNg - tr_IFNg
    d/dt(IL2) <- a_il2 * (basalil2 + a_il2_dc * pDC + a_il2_th1 * Th1) - b_il2 * IL2 - tr_IL2
    d/dt(IL12) <- a_il12 * (basalil12 + a_il12_m1 * M1 + a_il12_dc * pDC) - b_il12 * IL12 - tr_IL12
    d/dt(IL17) <- a_il17 * (a_il17_th17 * Th17 + a_il17_ctl * CTL) - b_il17 * IL17 - tr_IL17
    d/dt(IL10) <- a_il10 * (basalil10 + a_il10_treg * Treg) - b_il10 * IL10 - tr_IL10
    d/dt(TGFb) <- a_tgfb * (basaltgfb + a_tgfb_th17 * Th17 + a_tgfb_treg * Treg) - b_tgfb * TGFb - tr_TGFb
    d/dt(GMCSF) <- a_gmcsf * (basalgmcsf + a_gmcsf_m1 * M1 + a_gmcsf_th1 * Th1 + a_gmcsf_th17 * Th17) -
      b_gmcsf * GMCSF - tr_GMCSF

    # ---- Alveolar biomarkers (Supplementary Equations 26-27) ----
    d/dt(SPD) <- kbasal_spd + a_spd * (dAT1 + dAT2 + k_ctl_i_spd * kill_CTL_I) - tr_SPD
    d/dt(FER) <- kbasal_fer + a_fer * (dAT1 + dAT2 + k_ctl_i_fer * kill_CTL_I) - tr_FER

    # ---- Plasma cytokines and biomarkers (Supplementary Equations 29-30) ----
    d/dt(TNFa_c) <- tr_TNFa / vol_plasma - b_tnf * TNFa_c
    d/dt(IL6_c) <- tr_IL6 / vol_plasma - b_il6 * IL6_c
    d/dt(IL1b_c) <- tr_IL1b / vol_plasma - b_il1b * IL1b_c
    d/dt(IFNb_c) <- tr_IFNb / vol_plasma - b_ifnb * IFNb_c
    d/dt(IFNg_c) <- tr_IFNg / vol_plasma - b_ifng * IFNg_c
    d/dt(IL2_c) <- tr_IL2 / vol_plasma - b_il2 * IL2_c
    d/dt(IL12_c) <- tr_IL12 / vol_plasma - b_il12 * IL12_c
    d/dt(IL17_c) <- tr_IL17 / vol_plasma - b_il17 * IL17_c
    d/dt(IL10_c) <- tr_IL10 / vol_plasma - b_il10 * IL10_c
    d/dt(TGFb_c) <- tr_TGFb / vol_plasma - b_tgfb * TGFb_c
    d/dt(GMCSF_c) <- tr_GMCSF / vol_plasma - b_gmcsf * GMCSF_c
    d/dt(SPD_c) <- tr_SPD / vol_plasma - b_spd * SPD_c
    d/dt(FER_c) <- a_fer_c + tr_FER / vol_plasma - b_fer * FER_c

    # ---- Plasma immune cells (Supplementary Equation 28) ----
    d/dt(pDC_c) <- tr_pDC * vol_alv_ml / vol_plasma - pDC_c * kdeath_dc
    d/dt(M1_c) <- tr_M1 * vol_alv_ml / vol_plasma - M1_c * kdeath_m1
    d/dt(N_c) <- tr_N * vol_alv_ml / vol_plasma - N_c * kdeath_neutrophil
    d/dt(Th1_c) <- tr_Th1 * vol_alv_ml / vol_plasma - Th1_c * b_th1
    d/dt(Th17_c) <- tr_Th17 * vol_alv_ml / vol_plasma - Th17_c * b_th17
    d/dt(CTL_c) <- tr_CTL * vol_alv_ml / vol_plasma - CTL_c * b_ctl
    d/dt(Treg_c) <- tr_Treg * vol_alv_ml / vol_plasma - Treg_c * b_treg

    # ---- C-reactive protein (Supplementary Equation 25, as coded) ----
    Liver_CRP <- k_livercrp * v_liver * (IL6_c * v_liver)
    tr_CRP <- k_crp_blood_to_liver * Blood_CRP - k_crp_liver_to_blood * Liver_CRP / v_liver
    d/dt(CRPExtracellular) <- kcrpsecretion * Liver_CRP + tr_CRP * v_liver - kdeg_CRP * CRPExtracellular
    d/dt(Blood_CRP) <- -tr_CRP + kbasal_crp - kdeg_CRP * Blood_CRP

    # ---- Viral-clearance bookkeeping states ----
    d/dt(vpeaked) <- (V >= v_abort)
    d/dt(AT1_postclear) <- cleared * rhs_AT1 / rbase_at1
    d/dt(AT2_postclear) <- cleared * rhs_AT2 / rbase_at2

    # ---- Reported outputs (unit conversions from function_run_model.m) ----
    viral_load <- V # viral RNA molecules/mL
    IL6p <- IL6_c * mw_il6 # pg/mL
    TNFap <- TNFa_c * mw_tnfa
    IL1bp <- IL1b_c * mw_il1b
    IFNbp <- IFNb_c * mw_ifnb
    IFNgp <- IFNg_c * mw_ifng
    IL2p <- IL2_c * mw_il2
    IL12p <- IL12_c * mw_il12
    IL17p <- IL17_c * mw_il17
    IL10p <- IL10_c * mw_il10
    TGFbp <- TGFb_c * mw_tgfb
    GMCSFp <- GMCSF_c * mw_gmcsf
    IL6_lung <- IL6 / vol_alv_ml * mw_il6 # pg/mL
    IFNb_lung <- IFNb / vol_alv_ml * mw_ifnb
    IFNg_lung <- IFNg / vol_alv_ml * mw_ifng
    IL10_lung <- IL10 / vol_alv_ml * mw_il10
    CRP <- Blood_CRP * mw_crp / 1000 # mg/L
    FERp <- FER_c * mw_fer # ng/mL
    SPDp <- SPD_c * mw_spd # ng/mL

    # ---- Initial conditions (Table S6, sheet 'IC'). These are the authors'
    # starting values, not the model's steady state: the released driver
    # first integrates the uninfected system for 1200 days and uses the
    # converged state (and its AT1 / AT2 as hAT1 / hAT2) as the
    # pre-infection baseline. See the vignette.
    V(0) <- 0
    AT1(0) <- 2e10
    AT2(0) <- 3e10
    I(0) <- 0
    dAT1(0) <- 250.26
    dAT2(0) <- 375.4
    pDC(0) <- 1416.8
    M1(0) <- 1869.4
    N(0) <- 2455.6
    Th1(0) <- 1683.7
    Th17(0) <- 0.37168
    CTL(0) <- 2082.6
    Treg(0) <- 454.95
    TNFa(0) <- 0.00024335
    IL6(0) <- 0.00014131
    IL1b(0) <- 0.028005
    IFNb(0) <- 0.0028677
    IFNg(0) <- 0.0018392
    IL2(0) <- 0.35115
    IL12(0) <- 1.2184
    IL17(0) <- 1.13e-5
    IL10(0) <- 0.059298
    TGFb(0) <- 0.07706
    GMCSF(0) <- 0.20209
    SPD(0) <- 440.11
    FER(0) <- 0.21898
    TNFa_c(0) <- 1.54e-9
    IL6_c(0) <- 6.42e-8
    IL1b_c(0) <- 1.27e-5
    IFNb_c(0) <- 1.6e-8
    IFNg_c(0) <- 1.02e-8
    IL2_c(0) <- 7.34e-6
    IL12_c(0) <- 8.93e-6
    IL17_c(0) <- 0
    IL10_c(0) <- 9.72e-7
    TGFb_c(0) <- 8.11e-7
    GMCSF_c(0) <- 4.04e-6
    SPD_c(0) <- 0.12699
    FER_c(0) <- 0.50011
    pDC_c(0) <- 0.70096
    M1_c(0) <- 0.92091
    N_c(0) <- 0.48093
    Th1_c(0) <- 0.7964
    Th17_c(0) <- 0.00017499
    CTL_c(0) <- 1.0268
    Treg_c(0) <- 0.21768
    CRPExtracellular(0) <- 14998
    Blood_CRP(0) <- 6.1428
  })
}
