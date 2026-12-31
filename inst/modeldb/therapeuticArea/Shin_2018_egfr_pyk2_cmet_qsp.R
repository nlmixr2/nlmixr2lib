Shin_2018_egfr_pyk2_cmet_qsp <- function() {
  description <- paste(
    "QSP. In vitro (MDA-MB-468 human triple-negative breast cancer cell",
    "line). Mechanistic kinetic model of the EGFR-PYK2-c-Met signalling",
    "network that drives TNBC proliferation and survival (Shin 2018). Thirteen",
    "ODE states carry protein and mRNA concentrations in nM; six further",
    "species (EGFR, STAT3, Cbl, PTP, ERK, free Stattic) are recovered by",
    "conservation. EGF and HGF are ligand stimuli and gefitinib (EGFR",
    "inhibitor), PF-431396 (PYK2 inhibitor), tepotinib / EMD1214063 (c-Met",
    "inhibitor) and Stattic (STAT3 inhibitor) enter as per-condition",
    "covariates. The 25 reactions combine Michaelis-Menten catalysis,",
    "Hill-type transcription and mass-action binding with interlocking",
    "positive feedbacks (EGFR-PYK2, PYK2-STAT3, PYK2-STAT3-c-Met) and",
    "EGFR negative feedbacks (Cbl ubiquitination, PTP dephosphorylation).",
    "Phosphorylated ERK (pERK) and phosphorylated STAT3 (pSTAT3) are the",
    "model outputs. The 70 kinetic parameters were calibrated by genetic",
    "algorithm to time-course and PYK2-knockdown data (Fig 1); the model",
    "predicts and ranks synergistic drug pairs for TNBC. Deterministic: no",
    "IIV and no residual error are reported.",
    sep = " "
  )
  reference <- paste(
    "Shin SY, Kim T, Nguyen LK (2018). Systems modelling of the",
    "EGFR-PYK2-c-Met interaction network predicts and prioritizes synergistic",
    "drug combinations for triple-negative breast cancer.",
    "PLoS Comput Biol 14(6):e1006192. doi:10.1371/journal.pcbi.1006192.",
    "PMCID: PMC6007894.",
    "Reactions and rate laws are S1 Table; ODEs and initial conditions are",
    "S2 Table; best-fitted parameter values are S3 Table; the authors'",
    "SBML model deposit (S30 supplementary file) carries the exact simulated",
    "values and is the source of the parameter digits used here.",
    sep = " "
  )
  vignette <- "Shin_2018_egfr_pyk2_cmet_qsp"

  # Every state is a signalling-network protein or mRNA species in nM, not a
  # drug amount, so none map onto a canonical PK compartment role. Symbols are
  # the source network's (S1/S2 Tables); the leading "p" (phospho), "a"
  # (activated) and "ub" (ubiquitinated) prefixes/suffixes and the "m" (mRNA)
  # suffix are load-bearing, so the names are case-exempt.
  paper_specific_compartments <- c(
    "pEGFR",
    "EGFRub",
    "PYK2m",
    "PYK2",
    "pPYK2",
    "pSTAT3",
    "cMETm",
    "cMET",
    "pcMET",
    "pCbl",
    "aPTP",
    "pERK",
    "STAT3uStattic"
  )

  # The 69 fitted kinetic constants of S3 Table belong to this paper's own
  # reaction scheme and to no other model; declared here rather than
  # registered. Reaction-indexed names (kc1, Km1, ...) are the paper's own
  # S1-Table indexing. Three stems whose paper spelling collides with an
  # unrelated registered canonical were suffixed with their reaction index or
  # function so the names stay paper-specific: Vmax<n> -> vmax_v<n> (the
  # registered lvmax2 is a log second-pathway Vmax), Ki<n> -> ki_v<n> (the
  # registered ki_3a is a CYP3A inhibition constant) and the v25 binding pair
  # ka25 / kd25 -> kon_stattic / koff_stattic (ka is the canonical absorption
  # rate). Each parameter's S3-Table spelling is in its trailing comment.
  paper_specific_parameters <- c(
    "kc1",
    "Km1",
    "kc2",
    "Km2",
    "vmax_v2",
    "vmax_v3",
    "kc3",
    "Km3",
    "ki_v3a",
    "vmax_v4",
    "Km4",
    "Vs5",
    "vmax_v5",
    "Km5",
    "kdeg6",
    "vmax_v7",
    "Km7",
    "kdeg8",
    "kc9a",
    "kc9b",
    "Km9",
    "vmax_v10",
    "kc10",
    "Km10",
    "kc11",
    "Km11",
    "kc12",
    "vmax_v12",
    "Km12",
    "Vs13",
    "vmax_v13",
    "Km13",
    "kdeg14",
    "vmax_v15",
    "Km15",
    "kc16",
    "kdeg16",
    "Km16",
    "kc17",
    "Km17",
    "vmax_v18",
    "Km18",
    "kc19",
    "Km19",
    "kc20",
    "vmax_v20",
    "Km20",
    "kc21",
    "Km21",
    "vmax_v22",
    "Km22",
    "kc23a",
    "kc23b",
    "Km23",
    "vmax_v24",
    "Km24",
    "ki_v9",
    "ki_v23",
    "kon_stattic",
    "koff_stattic",
    "caEGF",
    "caHGF",
    "EGFRtot",
    "STAT3tot",
    "Cbltot",
    "PTPtot",
    "ERKtot",
    "ki_v1",
    "ki_v3b"
  )

  units <- list(
    time = "min",
    concentration = "nM"
  )

  covariateData <- list(
    STIM_EGF_NM = list(
      description = "Applied epidermal growth factor (EGF) stimulus concentration in the culture medium",
      units = "nM",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Enters reaction v1 as the",
        "EGFR-phosphorylation driver (S1 Table). Shin 2018 used 10 nM for the",
        "EGF-stimulation time courses (SBML deposit default EGF = 10); 0 for",
        "an unstimulated well, where the constitutive term caEGF still gives",
        "basal EGFR activity. Reference: 0 (no EGF added).",
        sep = " "
      ),
      source_name = "EGF"
    ),
    STIM_HGF_NM = list(
      description = "Applied hepatocyte growth factor (HGF) stimulus concentration in the culture medium",
      units = "nM",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Enters reaction v17 as the",
        "c-Met-phosphorylation driver (S1 Table). Shin 2018 held HGF = 0 for",
        "the EGF-stimulation experiments (SBML deposit default HGF = 0); the",
        "constitutive term caHGF gives basal c-Met activity. Reference: 0.",
        sep = " "
      ),
      source_name = "HGF"
    ),
    CONC_GEFITINIB_UM = list(
      description = "Applied gefitinib (EGFR tyrosine-kinase inhibitor) concentration in the culture medium",
      units = "uM",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Inhibits EGFR",
        "phosphorylation in reaction v1 through the factor 1/(1 + Gefitinib/ki_v1)",
        "with ki_v1 = 1 uM (S1 Table, S3 Table); the ratio is dimensionless so",
        "the covariate and ki_v1 are both in uM. Shin 2018 used 1 uM as the",
        "signalling-suppressing dose (Fig 3) and a dose-response grid for the",
        "switch-like responses (Fig 4). Reference: 0 (drug-free well).",
        sep = " "
      ),
      source_name = "Gefitinib"
    ),
    CONC_PF431396_NM = list(
      description = "Applied PF-431396 (PYK2/FAK inhibitor, 'PF396') concentration in the culture medium",
      units = "nM",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Inhibits PYK2 kinase",
        "activity in reactions v3 and v11 through the factor 1/(1 + PF396/ki_v3b)",
        "with ki_v3b = 1 nM (S1 Table, S3 Table). Shin 2018 used 4 uM (= 4000 nM)",
        "as the signalling-suppressing dose (Fig 3) and a dose-response grid",
        "(Fig 4). Reference: 0 (drug-free well).",
        sep = " "
      ),
      source_name = "PF396"
    ),
    CONC_TEPOTINIB_NM = list(
      description = "Applied tepotinib (EMD1214063, 'EMD', c-Met inhibitor) concentration in the culture medium",
      units = "nM",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time. Inhibits c-Met catalysis",
        "of its substrates in reactions v9 and v23 through the factors",
        "1/(1 + EMD/ki_v9) and 1/(1 + EMD/ki_v23) with ki_v9 = 1.66 nM and",
        "ki_v23 = 13.5 nM (S1 Table, S3 Table). EMD1214063 is the development",
        "code for the INN tepotinib. Reference: 0 (drug-free well).",
        sep = " "
      ),
      source_name = "EMD"
    ),
    CONC_STATTIC_UM = list(
      description = "Applied Stattic (STAT3 inhibitor) total concentration in the culture medium",
      units = "uM",
      type = "continuous",
      notes = paste(
        "Per-condition covariate, constant in time; the total (added) Stattic.",
        "Binds STAT3 reversibly in reaction v25 (STAT3 + Stattic ->",
        "STAT3uStattic), so free Stattic = Stattictot - STAT3uStattic. The",
        "SBML deposit parameter Stattictot carries this value and defaults to",
        "0. The S3-Table binding units (kon_stattic in uM^-1 min^-1) label this",
        "concentration in uM. Reference: 0 (drug-free well).",
        sep = " "
      ),
      source_name = "Stattictot"
    )
  )

  compartmentData <- list(
    pEGFR = list(analyte = "phosphorylated (active) EGFR", units = "nM", specimen = "not applicable", verified = TRUE),
    EGFRub = list(analyte = "ubiquitinated EGFR", units = "nM", specimen = "not applicable", verified = TRUE),
    PYK2m = list(analyte = "PYK2 mRNA", units = "nM", specimen = "not applicable", verified = TRUE),
    PYK2 = list(analyte = "PYK2 protein", units = "nM", specimen = "not applicable", verified = TRUE),
    pPYK2 = list(analyte = "phosphorylated (active) PYK2", units = "nM", specimen = "not applicable", verified = TRUE),
    pSTAT3 = list(
      analyte = "phosphorylated (active) STAT3",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    cMETm = list(analyte = "c-Met mRNA", units = "nM", specimen = "not applicable", verified = TRUE),
    cMET = list(analyte = "c-Met protein", units = "nM", specimen = "not applicable", verified = TRUE),
    pcMET = list(analyte = "phosphorylated (active) c-Met", units = "nM", specimen = "not applicable", verified = TRUE),
    pCbl = list(analyte = "activated (phosphorylated) Cbl", units = "nM", specimen = "not applicable", verified = TRUE),
    aPTP = list(
      analyte = "activated phospho-tyrosine phosphatase",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    ),
    pERK = list(analyte = "phosphorylated (active) ERK", units = "nM", specimen = "not applicable", verified = TRUE),
    STAT3uStattic = list(
      analyte = "Stattic-bound STAT3 complex",
      units = "nM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (MDA-MB-468 human TNBC cell line)",
    disease_state = "Basal-like triple-negative breast cancer (MDA-MB-468, Vanderbilt BL1 subtype)",
    notes = paste(
      "No organism-level population. The model was calibrated to MDA-MB-468",
      "time-course and PYK2-knockdown western-blot and qPCR data by a genetic",
      "algorithm (MATLAB Global Optimization toolbox); it was further used to",
      "generate 108 patient-specific models from TCGA expression data by",
      "scaling the total-protein parameters, which is a per-patient re-scaling",
      "of EGFRtot / STAT3tot / Cbltot / PTPtot / ERKtot and the mRNA",
      "synthesis-degradation constants, not part of this calibrated cell-line",
      "model. Deterministic: no IIV and no residual error are reported.",
      sep = " "
    )
  )

  ini({
    # ===================================================================
    # Best-fitted kinetic parameters (Shin 2018 S3 Table; digits from the
    # authors' SBML deposit, S30 supplementary file, which carries the exact
    # simulated values). All fixed: the model is used for simulation with the
    # single published parameter set, not re-estimated. Units are nM and min.
    # ===================================================================
    # Reaction 1/2: EGFR <-> pEGFR
    kc1 <- fixed(413.048); label("v1 EGF-driven EGFR phosphorylation rate constant (1/min)") # S3 Table kc1
    Km1 <- fixed(248.886); label("v1 Michaelis constant for EGFR (nM)") # S3 Table Km1
    vmax_v2 <- fixed(112.202); label("v2 basal pEGFR dephosphorylation Vmax (nM/min)") # S3 Table Vmax2
    kc2 <- fixed(1406.05); label("v2 aPTP-driven pEGFR dephosphorylation rate constant (1/min)") # S3 Table kc2
    Km2 <- fixed(3.80189); label("v2 Michaelis constant for pEGFR (nM)") # S3 Table Km2
    # Reaction 3/4: EGFR <-> EGFRub (ubiquitination, PYK2-attenuated)
    vmax_v3 <- fixed(0.000103753); label("v3 basal EGFR ubiquitination Vmax (nM/min)") # S3 Table Vmax3
    kc3 <- fixed(10.7895); label("v3 pCbl-driven EGFR ubiquitination rate constant (1/min)") # S3 Table kc3
    Km3 <- fixed(2.2856); label("v3 Michaelis constant for EGFR (nM)") # S3 Table Km3
    ki_v3a <- fixed(0.0835603); label("v3 PYK2 inhibition constant of EGFR ubiquitination (nM)") # S3 Table Ki3a
    vmax_v4 <- fixed(11.1173); label("v4 EGFR deubiquitination Vmax (nM/min)") # S3 Table Vmax4
    Km4 <- fixed(90.7821); label("v4 Michaelis constant for EGFRub (nM)") # S3 Table Km4
    # Reaction 5/6: PYK2 mRNA synthesis (STAT3-driven) and degradation
    Vs5 <- fixed(26.5461); label("v5 basal PYK2 mRNA synthesis rate (nM/min)") # S3 Table Vs5
    vmax_v5 <- fixed(34.0408); label("v5 pSTAT3-driven PYK2 mRNA synthesis Vmax (nM/min)") # S3 Table Vmax5
    Km5 <- fixed(4.74242); label("v5 Michaelis constant for pSTAT3 (nM)") # S3 Table Km5
    kdeg6 <- fixed(53.5797); label("v6 PYK2 mRNA degradation rate constant (1/min)") # S3 Table kdeg6
    # Reaction 7/8: PYK2 translation and degradation
    vmax_v7 <- fixed(3.34965); label("v7 PYK2 translation Vmax (nM/min)") # S3 Table Vmax7
    Km7 <- fixed(3.33426); label("v7 Michaelis constant for PYK2 mRNA (nM)") # S3 Table Km7
    kdeg8 <- fixed(0.0566239); label("v8 PYK2 protein degradation rate constant (1/min)") # S3 Table kdeg8
    # Reaction 9/10: PYK2 <-> pPYK2
    kc9a <- fixed(0.463447); label("v9 pEGFR-driven PYK2 phosphorylation rate constant (1/min)") # S3 Table kc9a
    kc9b <- fixed(0.988553); label("v9 pc-Met-driven PYK2 phosphorylation rate constant (1/min)") # S3 Table kc9b
    Km9 <- fixed(34.914); label("v9 Michaelis constant for PYK2 (nM)") # S3 Table Km9
    vmax_v10 <- fixed(0.530884); label("v10 basal pPYK2 dephosphorylation Vmax (nM/min)") # S3 Table Vmax10
    kc10 <- fixed(0.00610942); label("v10 aPTP-driven pPYK2 dephosphorylation rate constant (1/min)") # S3 Table kc10
    Km10 <- fixed(9.14113); label("v10 Michaelis constant for pPYK2 (nM)") # S3 Table Km10
    # Reaction 11/12: STAT3 <-> pSTAT3
    kc11 <- fixed(0.321366); label("v11 pPYK2-driven STAT3 phosphorylation rate constant (1/min)") # S3 Table kc11
    Km11 <- fixed(20.6063); label("v11 Michaelis constant for STAT3 (nM)") # S3 Table Km11
    vmax_v12 <- fixed(7.63836); label("v12 basal pSTAT3 dephosphorylation Vmax (nM/min)") # S3 Table Vmax12
    kc12 <- fixed(0.000289734); label("v12 aPTP-driven pSTAT3 dephosphorylation rate constant (1/min)") # S3 Table kc12
    Km12 <- fixed(11.5878); label("v12 Michaelis constant for pSTAT3 (nM)") # S3 Table Km12
    # Reaction 13/14: c-Met mRNA synthesis (STAT3-driven) and degradation
    Vs13 <- fixed(0.0937562); label("v13 basal c-Met mRNA synthesis rate (nM/min)") # S3 Table Vs13
    vmax_v13 <- fixed(0.354813); label("v13 pSTAT3-driven c-Met mRNA synthesis Vmax (nM/min)") # S3 Table Vmax13
    Km13 <- fixed(38.7258); label("v13 Michaelis constant for pSTAT3 (nM)") # S3 Table Km13
    kdeg14 <- fixed(4.56037); label("v14 c-Met mRNA degradation rate constant (1/min)") # S3 Table kdeg14
    # Reaction 15/16: c-Met translation and Cbl-mediated degradation
    vmax_v15 <- fixed(91.4113); label("v15 c-Met translation Vmax (nM/min)") # S3 Table Vmax15
    Km15 <- fixed(6.45654); label("v15 Michaelis constant for c-Met mRNA (nM)") # S3 Table Km15
    kdeg16 <- fixed(24.4906); label("v16 basal c-Met degradation rate constant (1/min)") # S3 Table kdeg16
    kc16 <- fixed(1.1749); label("v16 pCbl-driven c-Met degradation rate constant (1/min)") # S3 Table kc16
    Km16 <- fixed(528.445); label("v16 Michaelis constant for c-Met (nM)") # S3 Table Km16
    # Reaction 17/18: c-Met <-> pc-Met
    kc17 <- fixed(0.000810961); label("v17 HGF-driven c-Met phosphorylation rate constant (1/min)") # S3 Table kc17
    Km17 <- fixed(9.81748); label("v17 Michaelis constant for c-Met (nM)") # S3 Table Km17
    vmax_v18 <- fixed(0.0606736); label("v18 pc-Met dephosphorylation Vmax (nM/min)") # S3 Table Vmax18
    Km18 <- fixed(9.95405); label("v18 Michaelis constant for pc-Met (nM)") # S3 Table Km18
    # Reaction 19/20: Cbl <-> pCbl
    kc19 <- fixed(52.723); label("v19 pEGFR-driven Cbl activation rate constant (1/min)") # S3 Table kc19
    Km19 <- fixed(13.3045); label("v19 Michaelis constant for Cbl (nM)") # S3 Table Km19
    vmax_v20 <- fixed(0.0483059); label("v20 basal pCbl deactivation Vmax (nM/min)") # S3 Table Vmax20
    kc20 <- fixed(35.6451); label("v20 aPTP-driven pCbl deactivation rate constant (1/min)") # S3 Table kc20
    Km20 <- fixed(24.322); label("v20 Michaelis constant for pCbl (nM)") # S3 Table Km20
    # Reaction 21/22: PTP <-> aPTP
    kc21 <- fixed(0.00397192); label("v21 pEGFR-driven PTP activation rate constant (1/min)") # S3 Table kc21
    Km21 <- fixed(52.723); label("v21 Michaelis constant for PTP (nM)") # S3 Table Km21
    vmax_v22 <- fixed(0.034914); label("v22 aPTP deactivation Vmax (nM/min)") # S3 Table Vmax22
    Km22 <- fixed(46.4515); label("v22 Michaelis constant for aPTP (nM)") # S3 Table Km22
    # Reaction 23/24: ERK <-> pERK (lumped EGFR/c-Met -> ERK cascade)
    kc23a <- fixed(7030720000); label("v23 pc-Met-driven ERK phosphorylation rate constant (1/min)") # S3 Table kc23a
    kc23b <- fixed(843335000); label("v23 pEGFR-driven ERK phosphorylation rate constant (1/min)") # S3 Table kc23b
    Km23 <- fixed(2.83139); label("v23 Michaelis constant for ERK (nM)") # S3 Table Km23
    vmax_v24 <- fixed(4395420000); label("v24 pERK dephosphorylation Vmax (nM/min)") # S3 Table Vmax24
    Km24 <- fixed(0.156675); label("v24 Michaelis constant for pERK (nM)") # S3 Table Km24
    # Drug inhibition constants
    ki_v1 <- fixed(1); label("Gefitinib inhibition constant on EGFR phosphorylation (uM)") # S3 Table Ki1
    ki_v3b <- fixed(1); label("PF-431396 inhibition constant on PYK2 kinase activity (nM)") # S3 Table Ki3b
    ki_v9 <- fixed(1.65577); label("Tepotinib inhibition constant on c-Met -> PYK2 (nM)") # S3 Table Ki9
    ki_v23 <- fixed(13.4896); label("Tepotinib inhibition constant on c-Met -> ERK (nM)") # S3 Table Ki23
    kon_stattic <- fixed(127.35); label("v25 Stattic-STAT3 association rate constant (1/uM/min)") # S3 Table ka25
    koff_stattic <- fixed(11.749); label("v25 Stattic-STAT3 dissociation rate constant (1/min)") # S3 Table kd25
    # Constitutive (ligand-independent) basal inputs
    caEGF <- fixed(0.0891251); label("v1 constitutive basal EGFR-activation input (nM)") # S3 Table caEGF
    caHGF <- fixed(0.0090365); label("v17 constitutive basal c-Met-activation input (nM)") # S3 Table caHGF
    # Conserved total protein pools
    EGFRtot <- fixed(398.107); label("Total EGFR (nM)") # S3 Table EGFRtot
    STAT3tot <- fixed(144.212); label("Total STAT3 (nM)") # S3 Table STAT3tot
    Cbltot <- fixed(174.985); label("Total Cbl (nM)") # S3 Table Cbltot
    PTPtot <- fixed(296.483); label("Total PTP (nM)") # S3 Table PTPtot
    ERKtot <- fixed(166.725); label("Total ERK (nM)") # S3 Table ERKtot
  })

  model({
    # ===================================================================
    # Ligand and drug inputs (per-condition covariates). EGF and HGF default
    # to 0 (unstimulated); the drug concentrations default to 0 (drug-free).
    # ===================================================================
    EGF <- STIM_EGF_NM
    HGF <- STIM_HGF_NM
    Gefitinib <- CONC_GEFITINIB_UM
    PF396 <- CONC_PF431396_NM
    EMD <- CONC_TEPOTINIB_NM
    Stattictot <- CONC_STATTIC_UM

    # ===================================================================
    # Conservation laws (S2 Table). The species without their own ODE are
    # recovered from the conserved total pools and the dynamic states.
    # PYK2tot is the total PYK2 protein (free + phosphorylated).
    # ===================================================================
    EGFR <- EGFRtot - pEGFR - EGFRub
    STAT3 <- STAT3tot - pSTAT3 - STAT3uStattic
    Cbl <- Cbltot - pCbl
    PTP <- PTPtot - aPTP
    ERK <- ERKtot - pERK
    PYK2tot <- PYK2 + pPYK2
    Stattic <- Stattictot - STAT3uStattic

    # ===================================================================
    # Reaction rates (S1 Table). The drug factors 1/(1 + drug/Ki) model
    # competitive inhibition of the catalysed reactions.
    # ===================================================================
    v1 <- kc1 * (EGF / (1 + Gefitinib / ki_v1) + caEGF) * EGFR / (Km1 + EGFR)
    v2 <- (vmax_v2 + kc2 * aPTP) * pEGFR / (Km2 + pEGFR)
    v3 <- (vmax_v3 + kc3 * pCbl) * EGFR / (Km3 + EGFR) *
      ki_v3a / (ki_v3a + PYK2tot / (1 + PF396 / ki_v3b))
    v4 <- vmax_v4 * EGFRub / (Km4 + EGFRub)
    v5 <- Vs5 + vmax_v5 * pSTAT3 / (Km5 + pSTAT3)
    v6 <- kdeg6 * PYK2m
    v7 <- vmax_v7 * PYK2m / (Km7 + PYK2m)
    v8 <- kdeg8 * PYK2
    v9 <- (kc9a * pEGFR + kc9b * pcMET / (1 + EMD / ki_v9)) * PYK2 / (Km9 + PYK2)
    v10 <- (vmax_v10 + kc10 * aPTP) * pPYK2 / (Km10 + pPYK2)
    v11 <- kc11 * (pPYK2 / (1 + PF396 / ki_v3b)) * STAT3 / (Km11 + STAT3)
    v12 <- (vmax_v12 + kc12 * aPTP) * pSTAT3 / (Km12 + pSTAT3)
    v13 <- Vs13 + vmax_v13 * pSTAT3 / (Km13 + pSTAT3)
    v14 <- kdeg14 * cMETm
    v15 <- vmax_v15 * cMETm / (Km15 + cMETm)
    v16 <- (kdeg16 + kc16 * pCbl) * cMET / (Km16 + cMET)
    v17 <- (kc17 * HGF + caHGF) * cMET / (Km17 + cMET)
    v18 <- vmax_v18 * pcMET / (Km18 + pcMET)
    v19 <- kc19 * pEGFR * Cbl / (Km19 + Cbl)
    v20 <- (vmax_v20 + kc20 * aPTP) * pCbl / (Km20 + pCbl)
    v21 <- kc21 * pEGFR * PTP / (Km21 + PTP)
    v22 <- vmax_v22 * aPTP / (Km22 + aPTP)
    v23 <- (kc23a * pcMET / (1 + EMD / ki_v23) + kc23b * pEGFR) * ERK / (Km23 + ERK)
    v24 <- vmax_v24 * pERK / (Km24 + pERK)
    v25 <- kon_stattic * STAT3 * Stattic - koff_stattic * STAT3uStattic

    # ===================================================================
    # ODEs (S2 Table).
    # ===================================================================
    d/dt(pEGFR) <- v1 - v2
    d/dt(EGFRub) <- v3 - v4
    d/dt(PYK2m) <- v5 - v6
    d/dt(PYK2) <- v7 - v8 - v9 + v10
    d/dt(pPYK2) <- v9 - v10
    d/dt(pSTAT3) <- v11 - v12
    d/dt(cMETm) <- v13 - v14
    d/dt(cMET) <- v15 - v16 - v17 + v18
    d/dt(pcMET) <- v17 - v18
    d/dt(pCbl) <- v19 - v20
    d/dt(aPTP) <- v21 - v22
    d/dt(pERK) <- v23 - v24
    d/dt(STAT3uStattic) <- v25

    # ===================================================================
    # Initial conditions (S2 Table; the serum-starved basal steady state).
    # ===================================================================
    pEGFR(0) <- 0.109014
    EGFRub(0) <- 6.93991
    PYK2m(0) <- 0.6219
    PYK2(0) <- 9.29922
    pPYK2(0) <- 2.51016
    pSTAT3(0) <- 1.17843
    cMETm(0) <- 0.0228566
    cMET(0) <- 4.67164
    pcMET(0) <- 0.502111
    pCbl(0) <- 10.4757
    aPTP(0) <- 0.49418
    pERK(0) <- 0.669043
    STAT3uStattic(0) <- 0

    # ===================================================================
    # Outputs. pERK and pSTAT3 are the model readouts (Shin 2018); figures
    # normalise them by total ERK / STAT3, provided here as pERK_norm /
    # pSTAT3_norm. Deterministic model: no residual error is reported.
    # ===================================================================
    pERK_norm <- pERK / ERKtot
    pSTAT3_norm <- pSTAT3 / STAT3tot
  })
}
