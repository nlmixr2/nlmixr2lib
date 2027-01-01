Smeal_2025_nfkb_ikbe_qsp <- function() {
  description <- paste(
    "QSP (mechanistic, single-cell, in vitro; U2OS). Supplementary alternative",
    "architecture of Smeal 2025: the D2FC IKK-NF-kB model extended with an",
    "IkBe (NF-kB-inducible, with a 45-minute transcriptional delay) negative-feedback inhibitor,",
    "re-fitted by particle swarm (Supplementary Fig. 7; it does not reproduce the",
    "pulse-train emergent property as well as Smeal_2025_nfkb_d2fc2_qsp).",
    "24 ODE states in uM, time in seconds. IKK is activated in proportion to a",
    "measured EGFP-NEMO punctum count, entered as a sum of four Gaussians",
    "(ikk_a1 ... ikk_c4; defaults are the mean 1 x 6 min IL-1 pulse trajectory)",
    "that switches on at t_stim after a 10-day unstimulated pre-equilibration.",
    "Deterministic, no IIV or residual error.",
    sep = " "
  )
  reference <- paste(
    "Smeal SW, Mokashi CS, Kim AH, Chiknas PM, Lee REC.",
    "Time-varying stimuli that prolong IKK activation promote nuclear",
    "remodeling and mechanistic switching of NF-kB dynamics.",
    "Nat Commun. 2025;16:7329. doi:10.1038/s41467-025-62837-0.",
    "Structure and parameter values from the authors' code deposit",
    "(Supplementary Data 2, D2FCSquared repository; Zenodo",
    "doi:10.5281/zenodo.15977569): D2FC_EpsilonAddition.m with ModelParameters.xlsx sheet 'SupplmentaryModel_IkBe', column 'BestParamSet'.",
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
      a20 = "A20 protein",
      time_delay = "clock state: time elapsed since stimulation (s), drives the IkBe transcriptional delay",
      tikbe = "IkBe mRNA transcript",
      ikbe_cyt = "free cytoplasmic IkBe",
      ikbe_nuc = "free nuclear IkBe",
      ikbe_nfkb_nuc = "nuclear IkBe:NF-kB complex",
      ikbe_nfkb_cyt = "cytoplasmic IkBe:NF-kB complex",
      pikbe_cyt = "phosphorylated free IkBe",
      pikbe_nfkb_cyt = "phosphorylated IkBe:NF-kB complex"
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
    "kphos_ikba_nfkb",
    "k_time",
    "delay_time",
    "n_delay",
    "ktranslation_ikbe",
    "k_ikbe_cyt_ikbe_nuc",
    "k_ikbe_nuc_ikbe_cyt",
    "f_a_n_en",
    "f_d_n_en",
    "k_ikbe_nfkb_nuc_ikbe_nfkb_cyt",
    "kphos_ikbe",
    "kphos_ikbe_nfkb"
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

    # D2FC kinetic parameters, re-fitted with the alternative inhibitor
    kon_ikba_nfkb <- 1.20221; label("Cytoplasmic IkBa + NF-kB association (1/(uM*s))") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 16 'ka1a'
    koff_ikba_nfkb <- fixed(0.05); label("Cytoplasmic IkBa:NF-kB dissociation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 17 'kd1a'
    kin_nfkb <- 0.0155083; label("NF-kB nuclear import (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 18 'ki1'
    kex_nfkb <- 5.1995e-04; label("NF-kB nuclear export (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 19 'ke1'
    sf_kon_ikba_nfkb_nuc <- 0.994777; label("Nuclear multiplier on IkBa + NF-kB association (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 20 'f_ka1a'
    sf_koff_ikba_nfkb_nuc <- 0.0109347; label("Nuclear multiplier on IkBa:NF-kB dissociation (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 21 'f_kd1a'
    kdeg_ikba <- fixed(5e-04); label("Free IkBa (and competitor protein) degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 24 'c4a'
    kex_ikba_nfkb <- 0.00354272; label("IkBa:NF-kB nuclear export (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 25 'ke2a'
    k_ikba_cyt_ikba_nuc <- 0.00285226; label("IkBa nuclear import (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 26 'ki3a'
    k_ikba_nuc_ikba_cyt <- 1.18995e-04; label("IkBa nuclear export (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 27 'ke3a'
    kdeg_ikba_nfkb <- fixed(2.2e-05); label("Degradation of NF-kB-bound cytoplasmic IkBa, releasing NF-kB (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 28 'c5a'
    kact_ikk <- 1.33412e-07; label("IKK activation from the neutral state per NEMO spot (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 29 'ka'
    ki_ikk <- 4.19064e-04; label("Active IKK inactivation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 30 'ki'
    kp_ikk <- 0.00811107; label("Inactive IKK recycling to neutral IKK in the absence of A20 (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 31 'kp'
    kbA20 <- fixed(0.0018); label("A20 concentration at half-maximal inhibition of IKK recycling (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 32 'kbA20'
    emax_nfkb_transcription <- 24.9963; label("Fold-induction of IkBa transcription by nuclear NF-kB (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 33 'c1a'
    hill_nfkb_transcription <- fixed(2); label("Hill coefficient of NF-kB-induced transcription (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 34 'h'
    ec50_nfkb_transcription <- 0.681025; label("Nuclear free NF-kB at half-maximal induced transcription (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 35 'k'
    ksyn_ikba_mrna <- 5.04964e-08; label("Basal IkBa mRNA synthesis (uM/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 36 'rs_a'
    kdeg_ikba_mrna <- fixed(3e-04); label("IkBa mRNA degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 37 'c3a'
    ktranslation_ikba <- fixed(0.5); label("IkBa and competitor translation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 38 'c2a'
    ic50_competitor_autorepression <- 0.0197343; label("Competitor protein repressing its own transcription (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 39 'k4'
    kdeg_competitor_mrna <- fixed(4.29e-05); label("Competitor mRNA degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 40 'c6a'
    ksyn_a20_mrna <- fixed(2e-07); label("Maximal NF-kB-induced A20 mRNA synthesis (uM/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 41 'c1'
    ic50_competitor_a20_transcription <- 0.0347205; label("Competitor protein repressing A20 transcription (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 42 'k2'
    kdeg_a20_mrna <- fixed(4e-04); label("A20 mRNA degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 43 'c3'
    ktranslation_a20 <- fixed(0.5); label("A20 translation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 44 'c2'
    kdeg_a20 <- fixed(0.0045); label("A20 protein degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 45 'c4'
    kphos_ikba <- 0.499511; label("IKK-catalysed phosphorylation of free cytoplasmic IkBa (1/(uM*s))") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 46 'kc1a'
    kdeg_pikba <- 2.64199e-06; label("Degradation of phosphorylated free IkBa (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 47 'kt1a'
    kphos_ikba_nfkb <- 0.0091587; label("IKK-catalysed phosphorylation of NF-kB-bound IkBa (1/(uM*s))") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 48 'kc2a'
    kdeg_pikba_nfkb <- 0.00438437; label("Degradation of phosphorylated IkBa:NF-kB, releasing NF-kB (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBe' col 'BestParamSet' row 49 'kt2a'

    # IkBe module (Supp Table 8 bounds; equal bounds = fixed)
    k_time <- fixed(1); label("Rate of the stimulation clock that drives the IkBe transcriptional delay (unitless)") # ModelParameters.xlsx row 50 'k_time'; D2FC_EpsilonAddition.m 'k_time'
    delay_time <- fixed(2700); label("Time after stimulation at half-maximal IkBe transcription (s)") # ModelParameters.xlsx row 51 'DelayTime'; Supp Table 8 'Kdelay' 2700-2700; Methods 45-minute delay
    n_delay <- 9.9899; label("Hill coefficient of the IkBe transcriptional delay (unitless)") # ModelParameters.xlsx row 52 'SlopeTimeDelay'; Methods eq 17 'ndelay'
    ksyn_ikbe_mrna <- 9.92322e-08; label("Maximal IkBe mRNA synthesis (uM/s)") # ModelParameters.xlsx row 53 'rs_e'; Supp Table 8 'rs_e'
    kdeg_ikbe_mrna <- fixed(3e-04); label("IkBe mRNA degradation (1/s)") # ModelParameters.xlsx row 54 'rd_e'; Supp Table 8 'c3e'
    ktranslation_ikbe <- fixed(0.5); label("IkBe translation (1/s)") # ModelParameters.xlsx row 55 'ps_c_e'; Supp Table 8 'c2e'
    kdeg_ikbe <- fixed(5e-04); label("Free cytoplasmic IkBe degradation (1/s)") # ModelParameters.xlsx row 56 'pd_n_e'; Supp Table 8 'c4e'
    k_ikbe_cyt_ikbe_nuc <- 0.00292948; label("IkBe nuclear import (1/s)") # ModelParameters.xlsx row 57 'in_e'; Supp Table 8 'ki3e'
    k_ikbe_nuc_ikbe_cyt <- 5.23737e-05; label("IkBe nuclear export (1/s)") # ModelParameters.xlsx row 58 'ex_e'; Supp Table 8 'ke3e'
    kon_ikbe_nfkb <- 0.01; label("Cytoplasmic IkBe + NF-kB association (1/(uM*s))") # ModelParameters.xlsx row 59 'a_c_en'; Supp Table 8 'ka1e'
    koff_ikbe_nfkb <- fixed(0.05); label("Cytoplasmic IkBe:NF-kB dissociation (1/s)") # ModelParameters.xlsx row 60 'd_c_en'; Supp Table 8 'kd1e'
    f_a_n_en <- 0.140083; label("Nuclear multiplier on IkBe + NF-kB association (unitless)") # ModelParameters.xlsx row 61 'f_a_n_en'; Supp Table 8 'f_ka1e'
    f_d_n_en <- 0.0141041; label("Nuclear multiplier on IkBe:NF-kB dissociation (unitless)") # ModelParameters.xlsx row 62 'f_d_n_en'; Supp Table 8 'f_kd1e'
    kdeg_ikbe_nfkb <- fixed(2.2e-05); label("Degradation of NF-kB-bound cytoplasmic IkBe, releasing NF-kB (1/s)") # ModelParameters.xlsx row 65 'pd_c_2en'; Supp Table 8 'c5e'
    k_ikbe_nfkb_nuc_ikbe_nfkb_cyt <- 7.10171e-04; label("IkBe:NF-kB nuclear export (1/s)") # ModelParameters.xlsx row 66 'ex_2en'; Supp Table 8 'ke2e'
    kphos_ikbe <- 0.00909161; label("IKK-catalysed phosphorylation of free cytoplasmic IkBe (1/(uM*s))") # ModelParameters.xlsx row 67 'kc1e'; Supp Table 8 'kc1e'
    kdeg_pikbe <- 0.00189795; label("Degradation of phosphorylated free IkBe (1/s)") # ModelParameters.xlsx row 68 'kt1e'; Supp Table 8 'kt1e'
    kphos_ikbe_nfkb <- 0.0179609; label("IKK-catalysed phosphorylation of NF-kB-bound IkBe (1/(uM*s))") # ModelParameters.xlsx row 69 'kc2e'; Supp Table 8 'kc2e'
    kdeg_pikbe_nfkb <- 0.00598014; label("Degradation of phosphorylated IkBe:NF-kB, releasing NF-kB (1/s)") # ModelParameters.xlsx row 70 'kt2e'; Supp Table 8 'kt2e'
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

    # IkBe module (Methods eq 17; Supp Table 6; D2FC_EpsilonAddition.m):
    # NF-kB-inducible transcription gated by a Hill function of the time
    # since stimulation (a clock state that runs only after t_stim).
    a_n_en <- f_a_n_en * kon_ikbe_nfkb
    d_n_en <- f_d_n_en * koff_ikbe_nfkb

    d/dt(nfkb_cyt) <- -kon_ikba_nfkb * ikba_cyt * nfkb_cyt + koff_ikba_nfkb * ikba_nfkb_cyt -
      kin_nfkb * nfkb_cyt + kex_nfkb * nfkb_nuc + kdeg_ikba_nfkb * ikba_nfkb_cyt + kdeg_pikba_nfkb * pikba_nfkb_cyt -
      kon_ikbe_nfkb * ikbe_cyt * nfkb_cyt + koff_ikbe_nfkb * ikbe_nfkb_cyt +
      kdeg_ikbe_nfkb * ikbe_nfkb_cyt + kdeg_pikbe_nfkb * pikbe_nfkb_cyt
    d/dt(ikba_cyt) <- -kon_ikba_nfkb * ikba_cyt * nfkb_cyt + koff_ikba_nfkb * ikba_nfkb_cyt -
      kdeg_ikba * ikba_cyt - k_ikba_cyt_ikba_nuc * ikba_cyt + k_ikba_nuc_ikba_cyt * ikba_nuc + ktranslation_ikba * tikba -
      kphos_ikba * ikk * ikba_cyt
    d/dt(ikba_nfkb_cyt) <- kon_ikba_nfkb * ikba_cyt * nfkb_cyt - koff_ikba_nfkb * ikba_nfkb_cyt +
      kex_ikba_nfkb * ikba_nfkb_nuc - kdeg_ikba_nfkb * ikba_nfkb_cyt - kphos_ikba_nfkb * ikk * ikba_nfkb_cyt
    d/dt(nfkb_nuc) <- ratio_v_cytoplasm_nucleus * kin_nfkb * nfkb_cyt - ratio_v_cytoplasm_nucleus * kex_nfkb * nfkb_nuc -
      kon_ikba_nfkb_nuc * ikba_nuc * nfkb_nuc + koff_ikba_nfkb_nuc * ikba_nfkb_nuc -
      a_n_en * ikbe_nuc * nfkb_nuc + d_n_en * ikbe_nfkb_nuc
    d/dt(ikba_nuc) <- -kon_ikba_nfkb_nuc * ikba_nuc * nfkb_nuc + koff_ikba_nfkb_nuc * ikba_nfkb_nuc -
      kdeg_ikba * ikba_nuc + ratio_v_cytoplasm_nucleus * k_ikba_cyt_ikba_nuc * ikba_cyt - ratio_v_cytoplasm_nucleus * k_ikba_nuc_ikba_cyt * ikba_nuc
    d/dt(ikba_nfkb_nuc) <- kon_ikba_nfkb_nuc * ikba_nuc * nfkb_nuc - koff_ikba_nfkb_nuc * ikba_nfkb_nuc -
      ratio_v_cytoplasm_nucleus * kex_ikba_nfkb * ikba_nfkb_nuc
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

    d/dt(time_delay) <- stim * k_time
    ikbe_delay <- stim * (time_delay / delay_time)^n_delay /
      ((time_delay / delay_time)^n_delay + 1)
    d/dt(tikbe) <- ikbe_delay * ksyn_ikbe_mrna * (1 + emax_nfkb_transcription * hill_tx / (hill_tx + 1)) -
      kdeg_ikbe_mrna * tikbe
    d/dt(ikbe_cyt) <- ktranslation_ikbe * tikbe - kdeg_ikbe * ikbe_cyt - k_ikbe_cyt_ikbe_nuc * ikbe_cyt +
      k_ikbe_nuc_ikbe_cyt * ikbe_nuc - kon_ikbe_nfkb * ikbe_cyt * nfkb_cyt + koff_ikbe_nfkb * ikbe_nfkb_cyt -
      kphos_ikbe * ikk * ikbe_cyt
    d/dt(ikbe_nuc) <- ratio_v_cytoplasm_nucleus * k_ikbe_cyt_ikbe_nuc * ikbe_cyt - ratio_v_cytoplasm_nucleus * k_ikbe_nuc_ikbe_cyt * ikbe_nuc -
      a_n_en * ikbe_nuc * nfkb_nuc + d_n_en * ikbe_nfkb_nuc
    d/dt(ikbe_nfkb_nuc) <- a_n_en * ikbe_nuc * nfkb_nuc - d_n_en * ikbe_nfkb_nuc -
      ratio_v_cytoplasm_nucleus * k_ikbe_nfkb_nuc_ikbe_nfkb_cyt * ikbe_nfkb_nuc
    d/dt(ikbe_nfkb_cyt) <- kon_ikbe_nfkb * ikbe_cyt * nfkb_cyt - koff_ikbe_nfkb * ikbe_nfkb_cyt -
      kdeg_ikbe_nfkb * ikbe_nfkb_cyt + k_ikbe_nfkb_nuc_ikbe_nfkb_cyt * ikbe_nfkb_nuc - kphos_ikbe_nfkb * ikk * ikbe_nfkb_cyt
    d/dt(pikbe_cyt) <- kphos_ikbe * ikk * ikbe_cyt - kdeg_pikbe * pikbe_cyt
    d/dt(pikbe_nfkb_cyt) <- kphos_ikbe_nfkb * ikk * ikbe_nfkb_cyt - kdeg_pikbe_nfkb * pikbe_nfkb_cyt

    # Outputs (Supp Table 2; D2FCSquared.m observables). The nuclear NF-kB
    # fold change of Supp Table 2 is nfkb_nuc_total divided by its value at
    # t_stim; divide in the event-table output (see the vignette).
    nfkb_nuc_total <- nfkb_nuc + ikba_nfkb_nuc + ikbe_nfkb_nuc
    nfkb_cyt_total <- nfkb_cyt + ikba_nfkb_cyt + pikba_nfkb_cyt + ikbe_nfkb_cyt + pikbe_nfkb_cyt
    nfkb_nuc_cyt_ratio <- (nfkb_nuc_total / ratio_v_cytoplasm_nucleus) / nfkb_cyt_total
  })
}
