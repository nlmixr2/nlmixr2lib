Yang_2007_arachidonicAcid_qsp <- function() {
  description <- paste(
    "In vitro (human polymorphonuclear leukocytes). QSP. Yang 2007",
    "arachidonic acid (AA) metabolic network of stimulated human PMNs:",
    "phospholipase A2 releases AA, which is metabolised through the",
    "5-lipoxygenase (5-HPETE, 5-HETE, LTA4, LTB4, omega-LTB4), 15-lipoxygenase",
    "(15-HPETE, 15-HETE), 12-lipoxygenase (12-HPETE, 12-HETE) and",
    "cyclooxygenase-2 (PGH2, PGE2, TXA2, TXB2) pathways, with 24 feedback",
    "loops (competitive product inhibition, suicide inactivation of 5-LOX,",
    "12-LOX, TXAS and LTA4H, activation of PLA2 and 5-LOX, PGE2 induction of",
    "15-LOX). 24 ODEs with Michaelis-Menten kinetics, time in minutes,",
    "concentrations in uM. Optional exogenous AA (aa_exo) and competitive",
    "reversible COX-2 / 5-LOX inhibition terms ([I]/Ki, ri_cox2 and ri_lox5).",
    "Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Yang K, Ma W, Liang H, Ouyang Q, Tang C, Lai L (2007). Dynamic",
    "simulations on the arachidonic acid metabolic network. PLoS Comput Biol",
    "3(3):e55. doi:10.1371/journal.pcbi.0030055. PMCID: PMC1829479.",
    "Rate laws and initial concentrations from the authors' SBML model",
    "(Dataset S1); parameter values from Tables S1 (feedback constants) and",
    "S2 (Km and Kcat), which agree with the SBML deposit.",
    sep = " "
  )
  vignette <- "Yang_2007_arachidonicAcid_qsp"

  # Every state is a metabolite or enzyme of the published network; none
  # maps onto a canonical PK compartment role. Names are snake_case forms of
  # the SBML species names (x1 AA -> aa, x10 5-HPETE -> hpete5, x21 5-LOX ->
  # lox5, ...).
  paper_specific_compartments <- c(
    "aa",
    "hpete15",
    "hete15",
    "hpete12",
    "hete12",
    "pgh2",
    "pge2",
    "txa2",
    "txb2",
    "hpete5",
    "hete5",
    "lta4",
    "ltb4",
    "ltb4_omega",
    "pla2",
    "lox15",
    "lox12",
    "cox2",
    "pges",
    "txas",
    "lox5",
    "lta4h",
    "cyp4f3",
    "phgpx"
  )
  paper_specific_parameters <- c(
    "a24",
    "aa_exo",
    "k_aa_exo",
    "ki_pges_aa",
    "kinact_lox5_hpete5",
    "ki_lox5_pge2",
    "ki_lox5_hete5",
    "partition_ratio_lta4h",
    "ki_cyp4f3_hete12",
    "ki_cyp4f3_hete5",
    "ki_lox12_hete15",
    "kinact_lox12_hpete15",
    "ki_lox12_hpete12",
    "kact_pla2_hpete12",
    "ki_pges_hete15",
    "kact_pla2_hpete15",
    "kact_pla2_ltb4",
    "kact_pla2_hete5",
    "k_activation_lox5_ltb4",
    "ec50_lox15_pge2",
    "ki_cox2_pge2",
    "kinact_txas_hpete15",
    "kinact_txas_pgh2",
    "kinact_lox5_hpete15",
    "ki_lox5_hete12",
    "ki_lox5_hete15",
    "kinact_lox5_lta4",
    "pl_substrate",
    "ri_cox2",
    "ri_lox5"
  )

  units <- list(
    time = "min",
    dosing = "none (the network starts at the stimulated-cell initial concentrations; exogenous AA is the aa_exo parameter in uM)",
    concentration = "uM"
  )

  covariateData <- list()

  compartmentData <- list(
    aa = list(analyte = "free arachidonic acid (AA)", units = "uM", specimen = "blood cell", verified = TRUE),
    hpete15 = list(analyte = "15-HPETE", units = "uM", specimen = "blood cell", verified = TRUE),
    hete15 = list(analyte = "15-HETE", units = "uM", specimen = "blood cell", verified = TRUE),
    hpete12 = list(analyte = "12-HPETE", units = "uM", specimen = "blood cell", verified = TRUE),
    hete12 = list(analyte = "12-HETE", units = "uM", specimen = "blood cell", verified = TRUE),
    pgh2 = list(analyte = "prostaglandin H2 (PGH2)", units = "uM", specimen = "blood cell", verified = TRUE),
    pge2 = list(analyte = "prostaglandin E2 (PGE2)", units = "uM", specimen = "blood cell", verified = TRUE),
    txa2 = list(analyte = "thromboxane A2 (TXA2)", units = "uM", specimen = "blood cell", verified = TRUE),
    txb2 = list(analyte = "thromboxane B2 (TXB2)", units = "uM", specimen = "blood cell", verified = TRUE),
    hpete5 = list(analyte = "5-HPETE", units = "uM", specimen = "blood cell", verified = TRUE),
    hete5 = list(analyte = "5-HETE", units = "uM", specimen = "blood cell", verified = TRUE),
    lta4 = list(analyte = "leukotriene A4 (LTA4)", units = "uM", specimen = "blood cell", verified = TRUE),
    ltb4 = list(analyte = "leukotriene B4 (LTB4)", units = "uM", specimen = "blood cell", verified = TRUE),
    ltb4_omega = list(
      analyte = "omega-oxidised LTB4 (20-OH-LTB4 + 20-COOH-LTB4)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    pla2 = list(analyte = "active phospholipase A2", units = "uM", specimen = "blood cell", verified = TRUE),
    lox15 = list(analyte = "active 15-lipoxygenase", units = "uM", specimen = "blood cell", verified = TRUE),
    lox12 = list(analyte = "active 12-lipoxygenase", units = "uM", specimen = "blood cell", verified = TRUE),
    cox2 = list(analyte = "active cyclooxygenase-2", units = "uM", specimen = "blood cell", verified = TRUE),
    pges = list(analyte = "active prostaglandin E synthase", units = "uM", specimen = "blood cell", verified = TRUE),
    txas = list(analyte = "active thromboxane A2 synthase", units = "uM", specimen = "blood cell", verified = TRUE),
    lox5 = list(analyte = "active 5-lipoxygenase", units = "uM", specimen = "blood cell", verified = TRUE),
    lta4h = list(analyte = "active LTA4 hydrolase", units = "uM", specimen = "blood cell", verified = TRUE),
    cyp4f3 = list(
      analyte = "active CYP4F3 (LTB4 omega-hydroxylase)",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    ),
    phgpx = list(
      analyte = "active phospholipid hydroperoxide glutathione peroxidase",
      units = "uM",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (human polymorphonuclear leukocytes)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Isolated PMNs from the venous blood of healthy volunteers, stimulated",
      "with the calcium ionophore A23187 (10 uM) at 37 C.",
      sep = " "
    ),
    dose_range = paste(
      "Calibration: 20 x 10^6 cells/mL with A23187 alone or with 30 uM",
      "exogenous AA (Figure 2, data from the paper's reference 22).",
      "Validation: 1.66 x 10^7 cells/mL with 0.1, 0.5 or 1 mM exogenous AA",
      "(Figure 4) or with MK886 (5-LOX inhibitor) and CAY10404 (COX-2",
      "inhibitor) (Figure 5).",
      sep = " "
    ),
    notes = paste(
      "A single-cell mechanistic systems-biology model. 23 of the 45 rate",
      "constants were taken from the literature (BRENDA and the Table S1",
      "references); the remainder were fitted by hand to LTB4 and omega-LTB4",
      "production curves. No estimation uncertainty is reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Every value is a fixed constant of the published network. Time is in
    # MINUTES and concentrations in uM. Table S2 = Km (uM) and Kcat (1/min);
    # Table S1 = feedback constants Ki1-KI24. The SBML deposit (Dataset S1)
    # carries the same values under the ids quoted in each comment.
    # =====================================================================

    # --- Turnover numbers (Kcat, 1/min) and Michaelis constants (Km, uM).
    kcat_pla2 <- fixed(3600) ; label("Kcat of PLA2 (1/min)")  # Table S2 PLA2 Kcat = 3600; SBML K15
    km_pla2 <- fixed(2600) ; label("Km of PLA2 (uM)")  # Table S2 PLA2 Km = 2600; SBML k15
    kcat_lox15 <- fixed(1000) ; label("Kcat of 15-LOX (1/min)")  # Table S2 15-LOX Kcat = 1000; SBML K16
    km_lox15 <- fixed(70) ; label("Km of 15-LOX (uM)")  # Table S2 15-LOX Km = 70; SBML k16
    kcat_lox12 <- fixed(1000) ; label("Kcat of 12-LOX (1/min)")  # Table S2 12-LOX Kcat = 1000; SBML K17
    km_lox12 <- fixed(50) ; label("Km of 12-LOX (uM)")  # Table S2 12-LOX Km = 50; SBML k17
    kcat_cox2 <- fixed(1000) ; label("Kcat of COX-2 (1/min)")  # Table S2 COX-2 Kcat = 1000; SBML K18
    km_cox2 <- fixed(50) ; label("Km of COX-2 (uM)")  # Table S2 COX-2 Km = 50; SBML k18
    kcat_pges <- fixed(3000) ; label("Kcat of PGES (1/min)")  # Table S2 PGES Kcat = 3000; SBML K19
    km_pges <- fixed(160) ; label("Km of PGES (uM)")  # Table S2 PGES Km = 160; SBML k19
    kcat_txas <- fixed(1599) ; label("Kcat of TXAS (1/min)")  # Table S2 TXAS Kcat = 1599; SBML K20
    km_txas <- fixed(4) ; label("Km of TXAS (uM)")  # Table S2 TXAS Km = 4; SBML k20
    kcat_lox5 <- fixed(5000) ; label("Kcat of 5-LOX (1/min)")  # Table S2 5-LOX Kcat = 5000; SBML K21
    km_lox5 <- fixed(5) ; label("Km of 5-LOX (uM)")  # Table S2 5-LOX Km = 5; SBML k21
    kcat_lta4h <- fixed(125) ; label("Kcat of LTA4H (1/min)")  # Table S2 LTA4H Kcat = 125; SBML K22
    km_lta4h <- fixed(20) ; label("Km of LTA4H (uM)")  # Table S2 LTA4H Km = 20; SBML k22
    kcat_cyp4f3 <- fixed(150) ; label("Kcat of CYP4F3 (1/min)")  # Table S2 CYP4F3 Kcat = 150; SBML K23
    km_cyp4f3 <- fixed(3.9) ; label("Km of CYP4F3 (uM)")  # Table S2 CYP4F3 Km = 3.9; SBML k23
    kcat_phgpx <- fixed(500) ; label("Kcat of PHGPx (1/min)")  # Table S2 PHGPx Kcat = 500; SBML K24
    km_phgpx <- fixed(70) ; label("Km of PHGPx (uM)")  # Table S2 PHGPx Km = 70; SBML k24

    # --- PLA2 substrate, AA input and loss, product inhibition.
    pl_substrate <- fixed(12) ; label("Membrane phospholipid substrate of PLA2, held constant (uM)")  # SBML parameter lin = 12 (not in Tables S1-S2)
    k_aa_exo <- fixed(0.5) ; label("Rate constant of exogenous AA entry into the cell (1/min)")  # SBML reaction R1 term 0.5 * x25
    kdeg_aa <- fixed(0.1) ; label("First-order loss of free AA (1/min)")  # SBML reaction R1 term -0.1 * x1
    ks_prod <- fixed(500) ; label("Competitive product-inhibition constant shared by every enzyme (uM)")  # SBML parameter ks = 500 'feedback inhibition by products' (not in Tables S1-S2)

    # --- Non-enzymatic decay of metabolites and 15-LOX (1/min).
    kdeg_hpete15 <- fixed(0.05) ; label("Decay of 15-HPETE (1/min)")  # SBML kd2 = 0.05
    kdeg_hete15 <- fixed(0.01) ; label("Decay of 15-HETE (1/min)")  # SBML kd3 = 0.01
    kdeg_txa2 <- fixed(0.1) ; label("Conversion of TXA2 to TXB2 (1/min)")  # SBML kd8 = 0.1
    kdeg_txb2 <- fixed(0.001) ; label("Decay of TXB2 (1/min)")  # SBML kd9 = 0.001
    kdeg_hete5 <- fixed(0.001) ; label("Decay of 5-HETE (1/min)")  # SBML kd11 = 0.001
    kdeg_lta4 <- fixed(0.07) ; label("Non-enzymatic decay of LTA4 (1/min)")  # SBML kd12 = 0.07
    kdeg_ltb4 <- fixed(0.01) ; label("Decay of LTB4 (1/min)")  # SBML kd13 = 0.01
    kdeg_lox15 <- fixed(0.01) ; label("Degradation of 15-LOX (1/min)")  # SBML kd16 = 0.01

    # --- Feedback constants, Table S1 (numbering as printed).
    ki_pges_aa <- fixed(0.3) ; label("Competitive inhibition of PGES by AA (uM)")  # Table S1 AA->PGES Ki1 = 0.3 uM
    ki_pges_hete15 <- fixed(30) ; label("Competitive inhibition of PGES by 15-HETE (uM)")  # Table S1 15-HETE->PGES Ki2 = 30 uM
    ki_cox2_pge2 <- fixed(30) ; label("Competitive inhibition of COX-2 by PGE2 (uM)")  # Table S1 PGE2->COX Ki3 = 30 uM
    kinact_txas_hpete15 <- fixed(0.6) ; label("Inactivation of TXAS by 15-HPETE (1/(uM*min))")  # Table S1 15-HPETE->TXA2S Ki4 = 0.6 (uM*min)-1
    kinact_txas_pgh2 <- fixed(0.1) ; label("Suicide inactivation of TXAS by PGH2 (1/(uM*min))")  # Table S1 PGH2->TXA2S Ki5 = 0.1 (uM*min)-1
    kinact_lox5_hpete15 <- fixed(0.01) ; label("Inactivation of 5-LOX by 15-HPETE (1/(uM*min))")  # Table S1 15-HPETE->5-LOX Ki6 = 0.01 (uM*min)-1
    ki_lox5_hete12 <- fixed(30) ; label("Competitive inhibition of 5-LOX by 12-HETE (uM)")  # Table S1 12-HETE->5-LOX Ki7 = 30 uM
    ki_lox5_hete15 <- fixed(4) ; label("Competitive inhibition of 5-LOX by 15-HETE (uM)")  # Table S1 15-HETE->5-LOX Ki8 = 4 uM
    kinact_lox5_lta4 <- fixed(0.175) ; label("Inactivation of 5-LOX by LTA4 (1/(uM*min))")  # Table S1 LTA4->5-LOX Ki9 = 0.175 (uM*min)-1
    kinact_lox5_hpete5 <- fixed(0.01) ; label("Inactivation of 5-LOX by 5-HPETE (1/(uM*min))")  # Table S1 5-HPETE->5-LOX Ki10 = 0.01 (uM*min)-1
    ki_lox5_pge2 <- fixed(15) ; label("Competitive inhibition of 5-LOX by PGE2 (uM)")  # Table S1 PGE2->5-LOX Ki11 = 15 uM
    ki_lox5_hete5 <- fixed(6.3) ; label("Competitive inhibition of 5-LOX by 5-HETE (uM)")  # Table S1 5-HETE->5-LOX Ki12 = 6.3 uM
    partition_ratio_lta4h <- fixed(129) ; label("LTA4 turnovers per LTA4H inactivation (unitless)")  # Table S1 LTA4->LTA4H Ki13 = 129 (turnover/inactivation); SBML R22 divisor 129
    ki_cyp4f3_hete12 <- fixed(0.2) ; label("Competitive inhibition of CYP4F3 by 12-HETE (uM)")  # Table S1 12-HETE->CYP4F3 Ki14 = 0.2 uM
    ki_cyp4f3_hete5 <- fixed(0.86) ; label("Competitive inhibition of CYP4F3 by 5-HETE (uM)")  # Table S1 5-HETE->CYP4F3 Ki15 = 0.86 uM
    ki_lox12_hete15 <- fixed(10) ; label("Competitive inhibition of 12-LOX by 15-HETE (uM)")  # Table S1 15-HETE->12-LOX Ki16 = 10 uM
    kinact_lox12_hpete15 <- fixed(10) ; label("Inactivation of 12-LOX by 15-HPETE (1/(uM*min))")  # Table S1 15-HPETE->12-LOX Ki17 = 10 (uM*min)-1
    ki_lox12_hpete12 <- fixed(10) ; label("Competitive inhibition of 12-LOX by 12-HPETE (uM)")  # Table S1 12-HPETE->12-LOX Ki18 = 10 uM
    kact_pla2_hpete12 <- fixed(500) ; label("Activation of PLA2 by 12-HPETE (uM)")  # Table S1 12-HPETE->PLA2 KI19 = 500 uM
    kact_pla2_hpete15 <- fixed(200) ; label("Activation of PLA2 by 15-HPETE (uM)")  # Table S1 15-HPETE->PLA2 KI20 = 200 uM
    kact_pla2_ltb4 <- fixed(500) ; label("Activation of PLA2 by LTB4 (uM)")  # Table S1 LTB4->PLA2 KI21 = 500 uM
    kact_pla2_hete5 <- fixed(500) ; label("Activation of PLA2 by 5-HETE (uM)")  # Table S1 5-HETE->PLA2 KI22 = 500 uM
    k_activation_lox5_ltb4 <- fixed(0.053) ; label("Activation of 5-LOX by LTB4 (1/(uM*min))")  # Table S1 LTB4->5-LOX KI23 = 0.053 (uM*min)-1
    a24 <- fixed(0.15) ; label("Maximal PGE2-induced 15-LOX synthesis rate (uM/min)")  # Table S1 PGE2->15-LOX a24 = 0.15; SBML a24
    ec50_lox15_pge2 <- fixed(2.3e-05) ; label("PGE2 concentration giving half-maximal 15-LOX induction (uM)")  # Table S1 PGE2->15-LOX KI24 = 0.000023 uM

    # --- Scenario inputs, all 0 in the deposited model.
    aa_exo <- fixed(0) ; label("Exogenous AA added to the cells (uM)")  # SBML species x25 exo-AA initial concentration 0
    ri_cox2 <- fixed(0) ; label("COX-2 inhibitor term [I]/Ki in the COX-2 Km factor (unitless)")  # Eq. 2 competitive inhibition; not in the SBML (0 = no inhibitor)
    ri_lox5 <- fixed(0) ; label("5-LOX inhibitor term [I]/Ki in the 5-LOX Km factor (unitless)")  # Eq. 2 competitive inhibition; not in the SBML (0 = no inhibitor)
  })

  model({
    # ===================================================================
    # 1. Enzymatic rates (uM/min), SBML reactions R1-R24. Each is Eq. 1
    #    (Michaelis-Menten), Eq. 2 (competitive inhibition in the Km factor)
    #    or Eq. 5 (activation of PLA2), with every product inhibiting its
    #    own enzyme through ks_prod.
    # ===================================================================
    v_pla2 <- kcat_pla2 * pla2 * pl_substrate *
      (1 + hpete12 / kact_pla2_hpete12 + hpete15 / kact_pla2_hpete15 + ltb4 / kact_pla2_ltb4 + hete5 / kact_pla2_hete5) /
      (pl_substrate + km_pla2 * (1 + aa / ks_prod))
    v_lox15 <- kcat_lox15 * lox15 * aa / (aa + km_lox15 * (1 + hpete15 / ks_prod))
    v_lox12 <- kcat_lox12 * lox12 * aa /
      (aa + km_lox12 * (1 + hpete12 / ki_lox12_hpete12 + hete15 / ki_lox12_hete15 + hpete12 / ks_prod))
    v_cox2 <- kcat_cox2 * cox2 * aa /
      (aa + km_cox2 * (1 + pge2 / ki_cox2_pge2 + pgh2 / ks_prod + ri_cox2))
    # The two 5-LOX steps (AA -> 5-HPETE and 5-HPETE -> LTA4) share the
    # enzyme and its inhibitors; only the product term differs.
    lox5_inh <- 1 + hete12 / ki_lox5_hete12 + hete15 / ki_lox5_hete15 + pge2 / ki_lox5_pge2 + hete5 / ki_lox5_hete5 + ri_lox5
    v_lox5_aa <- kcat_lox5 * lox5 * aa / (aa + km_lox5 * (lox5_inh + hpete5 / ks_prod))
    v_lox5_hpete <- kcat_lox5 * lox5 * hpete5 / (hpete5 + km_lox5 * (lox5_inh + lta4 / ks_prod))
    v_phgpx_15 <- kcat_phgpx * phgpx * hpete15 / (hpete15 + km_phgpx * (1 + hete15 / ks_prod))
    v_phgpx_12 <- kcat_phgpx * phgpx * hpete12 / (hpete12 + km_phgpx * (1 + hete12 / ks_prod))
    v_phgpx_5 <- kcat_phgpx * phgpx * hpete5 / (hpete5 + km_phgpx * (1 + hete5 / ks_prod))
    v_pges <- kcat_pges * pges * pgh2 /
      (pgh2 + km_pges * (1 + aa / ki_pges_aa + hete15 / ki_pges_hete15 + pge2 / ks_prod))
    v_txas <- kcat_txas * txas * pgh2 / (pgh2 + km_txas * (1 + txa2 / ks_prod))
    v_lta4h <- kcat_lta4h * lta4h * lta4 / (lta4 + km_lta4h * (1 + ltb4 / ks_prod))
    v_cyp4f3 <- kcat_cyp4f3 * cyp4f3 * ltb4 /
      (ltb4 + km_cyp4f3 * (1 + hete12 / ki_cyp4f3_hete12 + hete5 / ki_cyp4f3_hete5 + ltb4_omega / ks_prod))

    # ===================================================================
    # 2. Balance equations (SBML reactions R1-R24, one per species).
    # ===================================================================
    d/dt(aa) <- v_pla2 - v_lox15 - v_lox12 - v_cox2 - v_lox5_aa +
      k_aa_exo * aa_exo - kdeg_aa * aa
    d/dt(hpete15) <- v_lox15 - v_phgpx_15 - kdeg_hpete15 * hpete15
    d/dt(hete15) <- v_phgpx_15 - kdeg_hete15 * hete15
    d/dt(hpete12) <- v_lox12 - v_phgpx_12
    d/dt(hete12) <- v_phgpx_12
    d/dt(pgh2) <- v_cox2 - v_pges - v_txas
    d/dt(pge2) <- v_pges
    d/dt(txa2) <- v_txas - kdeg_txa2 * txa2
    d/dt(txb2) <- kdeg_txa2 * txa2 - kdeg_txb2 * txb2
    d/dt(hpete5) <- v_lox5_aa - v_lox5_hpete - v_phgpx_5
    d/dt(hete5) <- v_phgpx_5 - kdeg_hete5 * hete5
    d/dt(lta4) <- v_lox5_hpete - v_lta4h - kdeg_lta4 * lta4
    d/dt(ltb4) <- v_lta4h - v_cyp4f3 - kdeg_ltb4 * ltb4
    d/dt(ltb4_omega) <- v_cyp4f3
    # Enzymes. PLA2, COX-2, PGES, CYP4F3 and PHGPx are constant in the
    # deposit; the others are induced (Eq. 6), activated or inactivated
    # (Eq. 4). LTA4H loses one enzyme per ki13 turnovers; the deposit
    # evaluates that turnover rate without the product-inhibition term.
    d/dt(pla2) <- 0
    d/dt(lox15) <- a24 * pge2^2 / (pge2^2 + ec50_lox15_pge2^2) - kdeg_lox15 * lox15
    d/dt(lox12) <- -kinact_lox12_hpete15 * hpete15 * lox12
    d/dt(cox2) <- 0
    d/dt(pges) <- 0
    d/dt(txas) <- -(kinact_txas_hpete15 * hpete15 + kinact_txas_pgh2 * pgh2) * txas
    d/dt(lox5) <- (k_activation_lox5_ltb4 * ltb4 - kinact_lox5_lta4 * lta4 - kinact_lox5_hpete5 * hpete5 - kinact_lox5_hpete15 * hpete15) * lox5
    d/dt(lta4h) <- -kcat_lta4h * lta4h * lta4 / (lta4 + km_lta4h) / partition_ratio_lta4h
    d/dt(cyp4f3) <- 0
    d/dt(phgpx) <- 0

    # ===================================================================
    # 3. Initial concentrations (uM), SBML species initialConcentration.
    #    Exogenous AA is present at time zero and is also held as a
    #    constant extracellular pool feeding AA at k_aa_exo * aa_exo; this
    #    reproduces Figure 4A and 4B together (see the vignette).
    # ===================================================================
    aa(0) <- 0.001 + aa_exo
    hpete15(0) <- 0.001
    hete15(0) <- 0.001
    hpete12(0) <- 0.001
    hete12(0) <- 0.001
    pgh2(0) <- 0.001
    pge2(0) <- 0.001
    txa2(0) <- 0.001
    txb2(0) <- 0.001
    hpete5(0) <- 0.001
    hete5(0) <- 0.001
    lta4(0) <- 0.001
    ltb4(0) <- 0.001
    ltb4_omega(0) <- 0.001
    pla2(0) <- 1.5
    lox15(0) <- 1.5
    lox12(0) <- 0.5
    cox2(0) <- 0.2
    pges(0) <- 0.5
    txas(0) <- 0.5
    lox5(0) <- 5
    lta4h(0) <- 0.76
    cyp4f3(0) <- 0.07
    phgpx(0) <- 0.8

    # ===================================================================
    # 4. Pathway fluxes plotted in Figure 3 (uM/min): AA consumed by the
    #    first enzyme of each pathway.
    # ===================================================================
    flux_lox5 <- v_lox5_aa
    flux_lox15 <- v_lox15
    flux_cox2 <- v_cox2
  })
}
