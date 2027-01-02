Smeal_2025_nfkb_d2fc2_qsp <- function() {
  description <- paste(
    "QSP (mechanistic, single-cell, in vitro; U2OS). D2FC-squared model of",
    "IKK-NF-kB signalling (Smeal 2025): the D2FC IkBa / A20 / competitor",
    "negative-feedback model extended with cooperative NF-kB binding to DNA and",
    "an NF-kB-dependent chromatin-opening (pioneering) feedback that sequesters",
    "nuclear NF-kB. 17 ODE states in uM, time in seconds. IKK is activated in",
    "proportion to a measured EGFP-NEMO punctum count, entered as a sum of four",
    "Gaussians (ikk_a1 ... ikk_c4; defaults are the mean 1 x 6 min IL-1 pulse",
    "trajectory) that switches on at t_stim after a 10-day unstimulated",
    "pre-equilibration. Deterministic, no IIV or residual error. Best-fit",
    "(rank 1) particle-swarm parameterisation.",
    sep = " "
  )
  reference <- paste(
    "Smeal SW, Mokashi CS, Kim AH, Chiknas PM, Lee REC.",
    "Time-varying stimuli that prolong IKK activation promote nuclear",
    "remodeling and mechanistic switching of NF-kB dynamics.",
    "Nat Commun. 2025;16:7329. doi:10.1038/s41467-025-62837-0.",
    "Structure and parameter values from the authors' code deposit",
    "(Supplementary Data 2, D2FCSquared repository; Zenodo",
    "doi:10.5281/zenodo.15977569): D2FCSquared.m with ModelParameters.xlsx sheet 'MainTextModels', column 'D2FCSquared' (identical to Supplementary Table 1).",
    sep = " "
  )
  vignette <- "Smeal_2025_nfkb"
  units <- list(
    time = "s",
    dosing = "none (the stimulus is the IKK-spot forcing function set by the ikk_* parameters)",
    concentration = "umol/L (uM) for every state; ikk_spots is a count of EGFP-NEMO puncta per cell"
  )

  # One state per molecular species of the authors' SimBiology model, in
  # their species order. Suffix _cyt / _nuc gives the compartment.
  compartmentData <- local({
    analyte <- c(
      nfkb_cyt = "free cytoplasmic NF-kB (RelA)",
      ikba_cyt = "free cytoplasmic IkBa",
      ikba_nfkb_cyt = "cytoplasmic IkBa:NF-kB complex",
      nfkb_nuc = "free nuclear NF-kB (RelA)",
      nfkb_dna_nuc = "NF-kB bound to DNA (chromatin)",
      ikba_nuc = "free nuclear IkBa",
      ikba_nfkb_nuc = "nuclear IkBa:NF-kB complex",
      pikba_cyt = "phosphorylated free IkBa",
      pikba_nfkb_cyt = "phosphorylated IkBa:NF-kB complex",
      ikk = "active IKK",
      ikk_i = "inactive (post-active) IKK",
      ikk_n = "neutral IKK",
      tikba = "IkBa mRNA transcript",
      tcompetitor = "competitor mRNA transcript",
      competitor = "competitor protein (repressor of A20 and of its own transcription)",
      ta20 = "A20 mRNA transcript",
      a20 = "A20 protein"
    )
    Map(
      list,
      analyte = as.list(analyte),
      units = "umol/L",
      # In vitro single-cell model: intracellular species of cultured U2OS cells.
      specimen = "not applicable",
      verified = TRUE
    )
  })
  paper_specific_compartments <- names(compartmentData)
  paper_specific_parameters <- c(
    "ratio_v_cytoplasm_nucleus",
    "nfkb_total_0",
    "ikk_total_0",
    "t_stim",
    "ikk_a1",
    "ikk_b1",
    "ikk_c1",
    "ikk_a2",
    "ikk_b2",
    "ikk_c2",
    "ikk_a3",
    "ikk_b3",
    "ikk_c3",
    "ikk_a4",
    "ikk_b4",
    "ikk_c4",
    "kex_nfkb",
    "sf_kon_ikba_nfkb_nuc",
    "sf_koff_ikba_nfkb_nuc",
    "kex_ikba_nfkb",
    "k_ikba_cyt_ikba_nuc",
    "k_ikba_nuc_ikba_cyt",
    "ki_ikk",
    "kbA20",
    "ktranslation_ikba",
    "ktranslation_a20",
    "kphos_ikba",
    "kphos_ikba_nfkb"
  )

  population <- list(
    species = "in vitro (U2OS cell line)",
    n_subjects = NA_integer_,
    disease_state = "none (CRISPR-modified U2OS osteosarcoma cells expressing EGFP-NEMO and mCherry-RelA from their endogenous loci)",
    dose_range = "IL-1 10 ng/mL delivered as single pulses (30 s to 30 min) or 2-4 pulse trains with 5-minute gaps in a microfluidic device; the model input is the measured EGFP-NEMO punctum time course, not the IL-1 concentration",
    regions = "University of Pittsburgh (USA)",
    notes = "Fitted by particle swarm optimisation to the mean nuclear RelA fold change of 4 training conditions (unstimulated control, 1 x 6 min, 1 x 30 min and 4 x 1.5 min IL-1 pulses; 20-28 cells per condition) and evaluated on 5 validation conditions (1 x 30 s, 1 x 2 min, 1 x 15 min, 2 x 3 min, 3 x 2 min). Deterministic single-cell ODE model: no between-cell variability and no residual error; cell-to-cell heterogeneity enters only through each cell's own IKK-spot input (194 single-cell predictions in the paper)."
  )

  ini({
    ratio_v_cytoplasm_nucleus <- fixed(3.3); label("Cytoplasm-to-nucleus volume ratio applied to transport between compartments (unitless)") # Supp Table 1 legend 'kv ... value = 3.3'; parameters_d2fc.m kv
    nfkb_total_0 <- fixed(0.3); label("Initial cytoplasmic IkBa:NF-kB before pre-equilibration (uM)") # D2FCSquared.m AddSpecies(Cytoplasm, IkBaNFkB, 0.3)
    ikk_total_0 <- fixed(0.8); label("Initial neutral IKK before pre-equilibration (uM)") # D2FCSquared.m AddSpecies(Cytoplasm, IKKn, 0.8)
    t_stim <- fixed(864000); label("Start of IKK-spot stimulation, after the 10-day unstimulated pre-equilibration (s)") # SimulateModel.m duration = 10 days; Methods Model simulations

    # IKK-spot input (Methods eq 5)
    ikk_a1 <- fixed(100.5142673); label("Amplitude of Gaussian 1 of the IKK-spot input, in EGFP-NEMO puncta per cell (unitless)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_b1 <- fixed(1201.054055); label("Centre of Gaussian 1 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_c1 <- fixed(418.7328506); label("Width of Gaussian 1 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_a2 <- fixed(68.39972042); label("Amplitude of Gaussian 2 of the IKK-spot input, in EGFP-NEMO puncta per cell (unitless)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_b2 <- fixed(852.134248); label("Centre of Gaussian 2 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_c2 <- fixed(279.8563739); label("Width of Gaussian 2 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_a3 <- fixed(68.80183964); label("Amplitude of Gaussian 3 of the IKK-spot input, in EGFP-NEMO puncta per cell (unitless)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_b3 <- fixed(1693.739312); label("Centre of Gaussian 3 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_c3 <- fixed(661.6821169); label("Width of Gaussian 3 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_a4 <- fixed(37.05393237); label("Amplitude of Gaussian 4 of the IKK-spot input, in EGFP-NEMO puncta per cell (unitless)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_b4 <- fixed(2659.718623); label("Centre of Gaussian 4 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5
    ikk_c4 <- fixed(1382.303589); label("Width of Gaussian 4 of the IKK-spot input (s)") # Data/MeanIKKTrajectories.csv row '1X6 min'; Methods eq 5

    # Kinetic parameters, best D2FC-squared model (Supp Table 1)
    kon_ikba_nfkb <- 0.5853703766; label("Cytoplasmic IkBa + NF-kB association (1/(uM*s))") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 16 'ka1a'
    koff_ikba_nfkb <- fixed(0.05); label("Cytoplasmic IkBa:NF-kB dissociation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 17 'kd1a'
    kin_nfkb <- 0.00540346181; label("NF-kB nuclear import (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 18 'ki1'
    kex_nfkb <- 9.656696655e-05; label("NF-kB nuclear export (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 19 'ke1'
    sf_kon_ikba_nfkb_nuc <- 0.0424952636; label("Nuclear multiplier on IkBa + NF-kB association (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 20 'f_ka1a'
    sf_koff_ikba_nfkb_nuc <- 0.02625284028; label("Nuclear multiplier on IkBa:NF-kB dissociation (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 21 'f_kd1a'
    vmax_nfkb_dna_binding <- 7.070186883e-04; label("Maximal NF-kB binding rate to DNA (uM/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 24 'ka1d'
    emax_chromatin_opening <- 7950.546015; label("Pioneering scale: maximal chromatin opening above the basal openness of 1 (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 25 'ps'
    hill_chromatin_opening <- fixed(1); label("Hill coefficient of chromatin opening by DNA-bound NF-kB (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 26 'h3'
    ec50_chromatin_opening <- 3.1623; label("DNA-bound NF-kB at half-maximal chromatin opening (uM)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 27 'kdP'
    hill_nfkb_dna <- 1.500039278; label("Hill coefficient of cooperative NF-kB binding to DNA (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 28 'h2'
    ec50_nfkb_dna <- 1.033929642; label("Nuclear free NF-kB at half-maximal cooperative DNA binding (uM)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 29 'kdNFKB'
    kon_ikba_nfkb_dna <- 0.01319766264; label("Nuclear IkBa stripping of DNA-bound NF-kB (1/(uM*s))") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 30 'ka2a'
    koff_nfkb_dna <- 6.683914742e-05; label("Basal dissociation of NF-kB from DNA (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 31 'kd1d'
    kdeg_ikba <- fixed(5e-04); label("Free IkBa (and competitor protein) degradation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 32 'c4a'
    kex_ikba_nfkb <- 0.08353430698; label("IkBa:NF-kB nuclear export (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 33 'ke2a'
    k_ikba_cyt_ikba_nuc <- 0.006637560284; label("IkBa nuclear import (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 34 'ki3a'
    k_ikba_nuc_ikba_cyt <- 0.002456886532; label("IkBa nuclear export (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 35 'ke3a'
    kdeg_ikba_nfkb <- fixed(2.2e-05); label("Degradation of NF-kB-bound cytoplasmic IkBa, releasing NF-kB (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 36 'c5a'
    kact_ikk <- 2.409456252e-06; label("IKK activation from the neutral state per NEMO spot (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 37 'ka'
    ki_ikk <- 0.01155822654; label("Active IKK inactivation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 38 'ki'
    kp_ikk <- 6.464281069e-05; label("Inactive IKK recycling to neutral IKK in the absence of A20 (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 39 'kp'
    kbA20 <- fixed(0.0018); label("A20 concentration at half-maximal inhibition of IKK recycling (uM)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 40 'kbA20'
    emax_nfkb_transcription <- 15.25378687; label("Fold-induction of IkBa transcription by nuclear NF-kB (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 41 'c1a'
    hill_nfkb_transcription <- fixed(2); label("Hill coefficient of NF-kB-induced transcription (unitless)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 42 'h'
    ec50_nfkb_transcription <- 0.06680901971; label("Nuclear free NF-kB at half-maximal induced transcription (uM)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 43 'k'
    ksyn_ikba_mrna <- 6.852408799e-08; label("Basal IkBa mRNA synthesis (uM/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 44 'rs_a'
    kdeg_ikba_mrna <- fixed(3e-04); label("IkBa mRNA degradation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 45 'c3a'
    ktranslation_ikba <- fixed(0.5); label("IkBa and competitor translation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 46 'c2a'
    ic50_competitor_autorepression <- 0.01017818191; label("Competitor protein repressing its own transcription (uM)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 47 'k4'
    kdeg_competitor_mrna <- fixed(4.29e-05); label("Competitor mRNA degradation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 48 'c6a'
    ksyn_a20_mrna <- fixed(2e-07); label("Maximal NF-kB-induced A20 mRNA synthesis (uM/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 49 'c1'
    ic50_competitor_a20_transcription <- 0.9979210562; label("Competitor protein repressing A20 transcription (uM)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 50 'k2'
    kdeg_a20_mrna <- fixed(4e-04); label("A20 mRNA degradation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 51 'c3'
    ktranslation_a20 <- fixed(0.5); label("A20 translation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 52 'c2'
    kdeg_a20 <- fixed(0.0045); label("A20 protein degradation (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 53 'c4'
    kphos_ikba <- 0.4997863453; label("IKK-catalysed phosphorylation of free cytoplasmic IkBa (1/(uM*s))") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 54 'kc1a'
    kdeg_pikba <- 0.005796243906; label("Degradation of phosphorylated free IkBa (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 55 'kt1a'
    kphos_ikba_nfkb <- 0.4071048903; label("IKK-catalysed phosphorylation of NF-kB-bound IkBa (1/(uM*s))") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 56 'kc2a'
    kdeg_pikba_nfkb <- 1.273807539e-04; label("Degradation of phosphorylated IkBa:NF-kB, releasing NF-kB (1/s)") # ModelParameters.xlsx 'MainTextModels' col 'D2FCSquared' row 57 'kt2a'
  })
  model({
    # IKK-spot input: sum of four Gaussians fitted to an EGFP-NEMO punctum
    # time course (Methods eqs 4-5), switched on at t_stim. Time inside the
    # Gaussians is time since stimulation, as in SimulateModel.m.
    stim <- 0
    if (t >= t_stim) stim <- 1
    tstim <- t - t_stim
    ikk_spots <- ikk_a1 * exp(-((tstim - ikk_b1) / ikk_c1)^2) +
      ikk_a2 * exp(-((tstim - ikk_b2) / ikk_c2)^2) +
      ikk_a3 * exp(-((tstim - ikk_b3) / ikk_c3)^2) +
      ikk_a4 * exp(-((tstim - ikk_b4) / ikk_c4)^2)

    # Rates (Supp Tables 1-2). States are concentrations (uM) in their own
    # compartment; kv scales transport so that amount is conserved.
    kon_ikba_nfkb_nuc <- sf_kon_ikba_nfkb_nuc * kon_ikba_nfkb
    koff_ikba_nfkb_nuc <- sf_koff_ikba_nfkb_nuc * koff_ikba_nfkb
    hill_tx <- (nfkb_nuc / ec50_nfkb_transcription)^hill_nfkb_transcription
    hill_tx1 <- (nfkb_nuc / ec50_nfkb_transcription)^(hill_nfkb_transcription + 1)
    a20_inhibition <- kbA20 / (kbA20 + a20)
    ikk_activation <- stim * ikk_spots * kact_ikk * ikk_n

    # NF-kB binding to DNA with cooperativity and pioneering chromatin
    # opening (Methods eqs 6-13). The rate is ka1d * DCoop * NPio as in
    # Methods eq 7 and D2FCSquared.m; Supp Table 1 also prints a factor
    # [N.NFkB], which the code does not use. Basal openness Ps0 = 1.
    dcoop <- (nfkb_nuc / ec50_nfkb_dna)^hill_nfkb_dna / (1 + (nfkb_nuc / ec50_nfkb_dna)^hill_nfkb_dna)
    npio <- 1 + emax_chromatin_opening * ((nfkb_dna_nuc / ec50_chromatin_opening)^hill_chromatin_opening / ((nfkb_dna_nuc / ec50_chromatin_opening)^hill_chromatin_opening + 1))
    dna_binding <- vmax_nfkb_dna_binding * dcoop * npio

    d/dt(nfkb_cyt) <- -kon_ikba_nfkb * ikba_cyt * nfkb_cyt + koff_ikba_nfkb * ikba_nfkb_cyt -
      kin_nfkb * nfkb_cyt + kex_nfkb * nfkb_nuc + kdeg_ikba_nfkb * ikba_nfkb_cyt + kdeg_pikba_nfkb * pikba_nfkb_cyt
    d/dt(ikba_cyt) <- -kon_ikba_nfkb * ikba_cyt * nfkb_cyt + koff_ikba_nfkb * ikba_nfkb_cyt -
      kdeg_ikba * ikba_cyt - k_ikba_cyt_ikba_nuc * ikba_cyt + k_ikba_nuc_ikba_cyt * ikba_nuc + ktranslation_ikba * tikba -
      kphos_ikba * ikk * ikba_cyt
    d/dt(ikba_nfkb_cyt) <- kon_ikba_nfkb * ikba_cyt * nfkb_cyt - koff_ikba_nfkb * ikba_nfkb_cyt +
      kex_ikba_nfkb * ikba_nfkb_nuc - kdeg_ikba_nfkb * ikba_nfkb_cyt - kphos_ikba_nfkb * ikk * ikba_nfkb_cyt
    d/dt(nfkb_nuc) <- ratio_v_cytoplasm_nucleus * kin_nfkb * nfkb_cyt - ratio_v_cytoplasm_nucleus * kex_nfkb * nfkb_nuc -
      kon_ikba_nfkb_nuc * ikba_nuc * nfkb_nuc + koff_ikba_nfkb_nuc * ikba_nfkb_nuc -
      dna_binding + koff_nfkb_dna * nfkb_dna_nuc
    d/dt(nfkb_dna_nuc) <- dna_binding - kon_ikba_nfkb_dna * ikba_nuc * nfkb_dna_nuc - koff_nfkb_dna * nfkb_dna_nuc
    d/dt(ikba_nuc) <- -kon_ikba_nfkb_nuc * ikba_nuc * nfkb_nuc + koff_ikba_nfkb_nuc * ikba_nfkb_nuc -
      kdeg_ikba * ikba_nuc + ratio_v_cytoplasm_nucleus * k_ikba_cyt_ikba_nuc * ikba_cyt - ratio_v_cytoplasm_nucleus * k_ikba_nuc_ikba_cyt * ikba_nuc -
      kon_ikba_nfkb_dna * ikba_nuc * nfkb_dna_nuc
    d/dt(ikba_nfkb_nuc) <- kon_ikba_nfkb_nuc * ikba_nuc * nfkb_nuc - koff_ikba_nfkb_nuc * ikba_nfkb_nuc -
      ratio_v_cytoplasm_nucleus * kex_ikba_nfkb * ikba_nfkb_nuc +
      kon_ikba_nfkb_dna * ikba_nuc * nfkb_dna_nuc
    d/dt(pikba_cyt) <- kphos_ikba * ikk * ikba_cyt - kdeg_pikba * pikba_cyt
    d/dt(pikba_nfkb_cyt) <- kphos_ikba_nfkb * ikk * ikba_nfkb_cyt - kdeg_pikba_nfkb * pikba_nfkb_cyt
    d/dt(ikk) <- ikk_activation - ki_ikk * ikk
    d/dt(ikk_i) <- ki_ikk * ikk - kp_ikk * ikk_i * a20_inhibition
    d/dt(ikk_n) <- -ikk_activation + kp_ikk * ikk_i * a20_inhibition
    d/dt(tikba) <- ksyn_ikba_mrna * (1 + emax_nfkb_transcription * hill_tx / (hill_tx + 1)) - kdeg_ikba_mrna * tikba
    d/dt(tcompetitor) <- ksyn_ikba_mrna * emax_nfkb_transcription * hill_tx1 /
      (hill_tx1 + (competitor / ic50_competitor_autorepression)^(hill_nfkb_transcription + 1) + 1) - kdeg_competitor_mrna * tcompetitor
    d/dt(competitor) <- ktranslation_ikba * tcompetitor - kdeg_ikba * competitor
    d/dt(ta20) <- ksyn_a20_mrna * hill_tx1 / (hill_tx1 + (competitor / ic50_competitor_a20_transcription)^(hill_nfkb_transcription + 1) + 1) -
      kdeg_a20_mrna * ta20
    d/dt(a20) <- ktranslation_a20 * ta20 - kdeg_a20 * a20

    ikba_nfkb_cyt(0) <- nfkb_total_0
    ikk_n(0) <- ikk_total_0

    # Outputs (Supp Table 2; D2FCSquared.m observables). The nuclear NF-kB
    # fold change of Supp Table 2 is nfkb_nuc_total divided by its value at
    # t_stim; divide in the event-table output (see the vignette).
    nfkb_nuc_total <- nfkb_nuc + ikba_nfkb_nuc + nfkb_dna_nuc
    nfkb_cyt_total <- nfkb_cyt + ikba_nfkb_cyt + pikba_nfkb_cyt
    nfkb_nuc_cyt_ratio <- (nfkb_nuc_total / ratio_v_cytoplasm_nucleus) / nfkb_cyt_total
  })
}
