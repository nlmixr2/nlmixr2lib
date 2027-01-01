Smeal_2025_nfkb_ikbb_qsp <- function() {
  description <- paste(
    "QSP (mechanistic, single-cell, in vitro; U2OS). Supplementary alternative",
    "architecture of Smeal 2025: the D2FC IKK-NF-kB model extended with an",
    "IkBb (constitutively expressed) negative-feedback inhibitor,",
    "re-fitted by particle swarm (Supplementary Fig. 7; it does not reproduce the",
    "pulse-train emergent property as well as Smeal_2025_nfkb_d2fc2_qsp).",
    "23 ODE states in uM, time in seconds. IKK is activated in proportion to a",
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
    "doi:10.5281/zenodo.15977569): D2FC_BetaAddition.m with ModelParameters.xlsx sheet 'SupplmentaryModel_IkBb', column 'BestParamSet'.",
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
      tikbb = "IkBb mRNA transcript",
      ikbb_cyt = "free cytoplasmic IkBb",
      ikbb_nuc = "free nuclear IkBb",
      ikbb_nfkb_nuc = "nuclear IkBb:NF-kB complex",
      ikbb_nfkb_cyt = "cytoplasmic IkBb:NF-kB complex",
      pikbb_cyt = "phosphorylated free IkBb",
      pikbb_nfkb_cyt = "phosphorylated IkBb:NF-kB complex"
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
    "kv",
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
    "ka1a",
    "kd1a",
    "kin_nfkb",
    "kex_nfkb",
    "f_ka1a",
    "f_kd1a",
    "c4a",
    "kex_ikba_nfkb",
    "kin_ikba",
    "kex_ikba",
    "c5a",
    "ka_ikk",
    "ki_ikk",
    "kp_ikk",
    "kbA20",
    "c1a",
    "h_tx",
    "k_tx",
    "rs_a",
    "c3a",
    "c2a",
    "k4",
    "c6a",
    "c1",
    "k2",
    "c3",
    "c2",
    "c4",
    "kc1a",
    "kt1a",
    "kc2a",
    "kt2a",
    "rs_b",
    "rd_b",
    "ps_c_b",
    "pd_n_b",
    "in_b",
    "ex_b",
    "a_c_bn",
    "d_c_bn",
    "f_a_n_bn",
    "f_d_n_bn",
    "pd_c_2bn",
    "ex_2bn",
    "kc1b",
    "kt1b",
    "kc2b",
    "kt2b"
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
    kv <- fixed(3.3); label("Cytoplasm-to-nucleus volume ratio applied to transport between compartments (unitless)") # Supp Table 1 legend 'kv ... value = 3.3'; parameters_d2fc.m kv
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
    ka1a <- 1.83987; label("Cytoplasmic IkBa + NF-kB association (1/(uM*s))") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 16 'ka1a'
    kd1a <- fixed(0.05); label("Cytoplasmic IkBa:NF-kB dissociation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 17 'kd1a'
    kin_nfkb <- 0.00886731; label("NF-kB nuclear import (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 18 'ki1'
    kex_nfkb <- 5.73979e-06; label("NF-kB nuclear export (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 19 'ke1'
    f_ka1a <- 0.010166; label("Nuclear multiplier on IkBa + NF-kB association (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 20 'f_ka1a'
    f_kd1a <- 0.010011; label("Nuclear multiplier on IkBa:NF-kB dissociation (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 21 'f_kd1a'
    c4a <- fixed(5e-04); label("Free IkBa (and competitor protein) degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 24 'c4a'
    kex_ikba_nfkb <- 0.00101396; label("IkBa:NF-kB nuclear export (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 25 'ke2a'
    kin_ikba <- 6.83228e-05; label("IkBa nuclear import (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 26 'ki3a'
    kex_ikba <- 0.00319064; label("IkBa nuclear export (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 27 'ke3a'
    c5a <- fixed(2.2e-05); label("Degradation of NF-kB-bound cytoplasmic IkBa, releasing NF-kB (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 28 'c5a'
    ka_ikk <- 1.4543e-05; label("IKK activation from the neutral state per NEMO spot (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 29 'ka'
    ki_ikk <- 0.00103141; label("Active IKK inactivation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 30 'ki'
    kp_ikk <- 0.0115438; label("Inactive IKK recycling to neutral IKK in the absence of A20 (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 31 'kp'
    kbA20 <- fixed(0.0018); label("A20 concentration at half-maximal inhibition of IKK recycling (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 32 'kbA20'
    c1a <- 24.9994; label("Fold-induction of IkBa transcription by nuclear NF-kB (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 33 'c1a'
    h_tx <- fixed(2); label("Hill coefficient of NF-kB-induced transcription (unitless)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 34 'h'
    k_tx <- 0.0650253; label("Nuclear free NF-kB at half-maximal induced transcription (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 35 'k'
    rs_a <- 7.07492e-08; label("Basal IkBa mRNA synthesis (uM/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 36 'rs_a'
    c3a <- fixed(3e-04); label("IkBa mRNA degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 37 'c3a'
    c2a <- fixed(0.5); label("IkBa and competitor translation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 38 'c2a'
    k4 <- 0.981326; label("Competitor protein repressing its own transcription (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 39 'k4'
    c6a <- fixed(4.29e-05); label("Competitor mRNA degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 40 'c6a'
    c1 <- fixed(2e-07); label("Maximal NF-kB-induced A20 mRNA synthesis (uM/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 41 'c1'
    k2 <- 0.0378362; label("Competitor protein repressing A20 transcription (uM)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 42 'k2'
    c3 <- fixed(4e-04); label("A20 mRNA degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 43 'c3'
    c2 <- fixed(0.5); label("A20 translation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 44 'c2'
    c4 <- fixed(0.0045); label("A20 protein degradation (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 45 'c4'
    kc1a <- 0.499893; label("IKK-catalysed phosphorylation of free cytoplasmic IkBa (1/(uM*s))") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 46 'kc1a'
    kt1a <- 0.00575516; label("Degradation of phosphorylated free IkBa (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 47 'kt1a'
    kc2a <- 0.499921; label("IKK-catalysed phosphorylation of NF-kB-bound IkBa (1/(uM*s))") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 48 'kc2a'
    kt2a <- 3.97053e-04; label("Degradation of phosphorylated IkBa:NF-kB, releasing NF-kB (1/s)") # ModelParameters.xlsx 'SupplmentaryModel_IkBb' col 'BestParamSet' row 49 'kt2a'

    # IkBb module (Supp Table 7 bounds; equal bounds = fixed)
    rs_b <- 5.26233e-08; label("Constitutive IkBb mRNA synthesis (uM/s)") # ModelParameters.xlsx row 50 'rs_b'; Supp Table 7 'rs_b'
    rd_b <- fixed(3e-04); label("IkBb mRNA degradation (1/s)") # ModelParameters.xlsx row 51 'rd_b'; Supp Table 7 'c3b'
    ps_c_b <- fixed(0.5); label("IkBb translation (1/s)") # ModelParameters.xlsx row 52 'ps_c_b'; Supp Table 7 'c2b'
    pd_n_b <- fixed(5e-04); label("Free cytoplasmic IkBb degradation (1/s)") # ModelParameters.xlsx row 53 'pd_n_b'; Supp Table 7 'c4b'
    in_b <- 0.00293307; label("IkBb nuclear import (1/s)") # ModelParameters.xlsx row 54 'in_b'; Supp Table 7 'ki3b'
    ex_b <- 6.36506e-05; label("IkBb nuclear export (1/s)") # ModelParameters.xlsx row 55 'ex_b'; Supp Table 7 'ke3b'
    a_c_bn <- 0.0105872; label("Cytoplasmic IkBb + NF-kB association (1/(uM*s))") # ModelParameters.xlsx row 56 'a_c_bn'; Supp Table 7 'ka1b'
    d_c_bn <- fixed(0.05); label("Cytoplasmic IkBb:NF-kB dissociation (1/s)") # ModelParameters.xlsx row 57 'd_c_bn'; Supp Table 7 'kd1b'
    f_a_n_bn <- 0.047837; label("Nuclear multiplier on IkBb + NF-kB association (unitless)") # ModelParameters.xlsx row 60 'f_a_n_bn'; Supp Table 7 'f_ka1b'
    f_d_n_bn <- 0.0105612; label("Nuclear multiplier on IkBb:NF-kB dissociation (unitless)") # ModelParameters.xlsx row 61 'f_d_n_bn'; Supp Table 7 'f_kd1b'
    pd_c_2bn <- fixed(2.2e-05); label("Degradation of NF-kB-bound cytoplasmic IkBb, releasing NF-kB (1/s)") # ModelParameters.xlsx row 62 'pd_c_2bn'; Supp Table 7 'c5b'
    ex_2bn <- 0.00209015; label("IkBb:NF-kB nuclear export (1/s)") # ModelParameters.xlsx row 63 'ex_2bn'; Supp Table 7 'ke2b'
    kc1b <- 0.369252; label("IKK-catalysed phosphorylation of free cytoplasmic IkBb (1/(uM*s))") # ModelParameters.xlsx row 64 'kc1b'; Supp Table 7 'kc1b'
    kt1b <- 2.40843e-06; label("Degradation of phosphorylated free IkBb (1/s)") # ModelParameters.xlsx row 65 'kt1b'; Supp Table 7 'kt1b'
    kc2b <- 0.0142288; label("IKK-catalysed phosphorylation of NF-kB-bound IkBb (1/(uM*s))") # ModelParameters.xlsx row 66 'kc2b'; Supp Table 7 'kc2b'
    kt2b <- 0.00599525; label("Degradation of phosphorylated IkBb:NF-kB, releasing NF-kB (1/s)") # ModelParameters.xlsx row 67 'kt2b'; Supp Table 7 'kt2b'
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
    ka1a_nuc <- f_ka1a * ka1a
    kd1a_nuc <- f_kd1a * kd1a
    hill_tx <- (nfkb_nuc / k_tx)^h_tx
    hill_tx1 <- (nfkb_nuc / k_tx)^(h_tx + 1)
    a20_inhibition <- kbA20 / (kbA20 + a20)
    ikk_activation <- stim * ikk_spots * ka_ikk * ikk_n

    # IkBb module (Methods, Alternative model architecture; Supp Table 5;
    # D2FC_BetaAddition.m): constitutive transcription, IkBa-like binding,
    # shuttling and IKK-dependent degradation.
    a_n_bn <- f_a_n_bn * a_c_bn
    d_n_bn <- f_d_n_bn * d_c_bn

    d/dt(nfkb_cyt) <- -ka1a * ikba_cyt * nfkb_cyt + kd1a * ikba_nfkb_cyt -
      kin_nfkb * nfkb_cyt + kex_nfkb * nfkb_nuc + c5a * ikba_nfkb_cyt + kt2a * pikba_nfkb_cyt -
      a_c_bn * ikbb_cyt * nfkb_cyt + d_c_bn * ikbb_nfkb_cyt +
      pd_c_2bn * ikbb_nfkb_cyt + kt2b * pikbb_nfkb_cyt
    d/dt(ikba_cyt) <- -ka1a * ikba_cyt * nfkb_cyt + kd1a * ikba_nfkb_cyt -
      c4a * ikba_cyt - kin_ikba * ikba_cyt + kex_ikba * ikba_nuc + c2a * tikba -
      kc1a * ikk * ikba_cyt
    d/dt(ikba_nfkb_cyt) <- ka1a * ikba_cyt * nfkb_cyt - kd1a * ikba_nfkb_cyt +
      kex_ikba_nfkb * ikba_nfkb_nuc - c5a * ikba_nfkb_cyt - kc2a * ikk * ikba_nfkb_cyt
    d/dt(nfkb_nuc) <- kv * kin_nfkb * nfkb_cyt - kv * kex_nfkb * nfkb_nuc -
      ka1a_nuc * ikba_nuc * nfkb_nuc + kd1a_nuc * ikba_nfkb_nuc -
      a_n_bn * ikbb_nuc * nfkb_nuc + d_n_bn * ikbb_nfkb_nuc
    d/dt(ikba_nuc) <- -ka1a_nuc * ikba_nuc * nfkb_nuc + kd1a_nuc * ikba_nfkb_nuc -
      c4a * ikba_nuc + kv * kin_ikba * ikba_cyt - kv * kex_ikba * ikba_nuc
    d/dt(ikba_nfkb_nuc) <- ka1a_nuc * ikba_nuc * nfkb_nuc - kd1a_nuc * ikba_nfkb_nuc -
      kv * kex_ikba_nfkb * ikba_nfkb_nuc
    d/dt(pikba_cyt) <- kc1a * ikk * ikba_cyt - kt1a * pikba_cyt
    d/dt(pikba_nfkb_cyt) <- kc2a * ikk * ikba_nfkb_cyt - kt2a * pikba_nfkb_cyt
    d/dt(ikk) <- ikk_activation - ki_ikk * ikk
    d/dt(ikk_i) <- ki_ikk * ikk - kp_ikk * ikk_i * a20_inhibition
    d/dt(ikk_n) <- -ikk_activation + kp_ikk * ikk_i * a20_inhibition
    d/dt(tikba) <- rs_a * (1 + c1a * hill_tx / (hill_tx + 1)) - c3a * tikba
    d/dt(tcompetitor) <- rs_a * c1a * hill_tx1 /
      (hill_tx1 + (competitor / k4)^(h_tx + 1) + 1) - c6a * tcompetitor
    d/dt(competitor) <- c2a * tcompetitor - c4a * competitor
    d/dt(ta20) <- c1 * hill_tx1 / (hill_tx1 + (competitor / k2)^(h_tx + 1) + 1) -
      c3 * ta20
    d/dt(a20) <- c2 * ta20 - c4 * a20

    ikba_nfkb_cyt(0) <- nfkb_total_0
    ikk_n(0) <- ikk_total_0

    d/dt(tikbb) <- rs_b - rd_b * tikbb
    d/dt(ikbb_cyt) <- ps_c_b * tikbb - pd_n_b * ikbb_cyt - in_b * ikbb_cyt +
      ex_b * ikbb_nuc - a_c_bn * ikbb_cyt * nfkb_cyt + d_c_bn * ikbb_nfkb_cyt -
      kc1b * ikk * ikbb_cyt
    d/dt(ikbb_nuc) <- kv * in_b * ikbb_cyt - kv * ex_b * ikbb_nuc -
      a_n_bn * ikbb_nuc * nfkb_nuc + d_n_bn * ikbb_nfkb_nuc
    d/dt(ikbb_nfkb_nuc) <- a_n_bn * ikbb_nuc * nfkb_nuc - d_n_bn * ikbb_nfkb_nuc -
      kv * ex_2bn * ikbb_nfkb_nuc
    d/dt(ikbb_nfkb_cyt) <- a_c_bn * ikbb_cyt * nfkb_cyt - d_c_bn * ikbb_nfkb_cyt -
      pd_c_2bn * ikbb_nfkb_cyt + ex_2bn * ikbb_nfkb_nuc - kc2b * ikk * ikbb_nfkb_cyt
    d/dt(pikbb_cyt) <- kc1b * ikk * ikbb_cyt - kt1b * pikbb_cyt
    d/dt(pikbb_nfkb_cyt) <- kc2b * ikk * ikbb_nfkb_cyt - kt2b * pikbb_nfkb_cyt

    # Outputs (Supp Table 2; D2FCSquared.m observables). The nuclear NF-kB
    # fold change of Supp Table 2 is nfkb_nuc_total divided by its value at
    # t_stim; divide in the event-table output (see the vignette).
    nfkb_nuc_total <- nfkb_nuc + ikba_nfkb_nuc + ikbb_nfkb_nuc
    nfkb_cyt_total <- nfkb_cyt + ikba_nfkb_cyt + pikba_nfkb_cyt + ikbb_nfkb_cyt + pikbb_nfkb_cyt
    nfkb_nuc_cyt_ratio <- (nfkb_nuc_total / kv) / nfkb_cyt_total
  })
}
