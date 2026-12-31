Przedborski_2022_venetoclax_tedizolid_qsp <- function() {
  description <- paste(
    "QSP. In vitro (MOLM-13 R2 venetoclax-resistant human acute myeloid leukemia cell line).",
    "Multi-scale 28-ODE delay-differential systems biology model of venetoclax (ABT-199) and",
    "tedizolid monotherapy, simultaneous combination, and sequential pre-treatment coupling",
    "cellular drug uptake, delayed regulation of the transcription factors c-Myc and Chop",
    "(integrated stress response, ISR), transcriptional regulation and mass-action interactions",
    "of the Bcl-2 apoptosis family (Mcl-1, Bcl-2, Bim, Bax, Bak), Caspase-3 activation and",
    "cleavage feedback, and metabolic/apoptotic control of live and dead cell counts.",
    "Uses four discrete rxode2 delay() terms on intracellular drug exposure; solve with",
    "method = 'dop853' and maxsteps = 1e6. Deterministic typical-value QSP model with no",
    "between-subject variability and no residual error. Dose extracellular venetoclax into",
    "ven_ext (nM; 400 nM reference) and/or tedizolid into ted_ext (nM; 5000 nM reference);",
    "combination weights w_111 and w_121 activate automatically when both drugs are present.",
    "Time is in hours; protein and drug states are in nM, c-Myc and Chop are relative to",
    "untreated baseline, and live_cells / dead_cells are cell counts. Default initial states",
    "match the authors' pre-equilibrated untreated state (t_equil = 254.7 h, derivative norm",
    "0.005 nM/min). Transcribed from S1 Text and the authors' deposited MATLAB code.",
    sep = " "
  )
  reference <- paste(
    "Przedborski M, Sharon D, Cathelin S, Chan S, Kohandel M. (2022).",
    "An integrative systems biology approach to overcome venetoclax resistance in acute",
    "myeloid leukemia. PLoS Comput Biol 18(9):e1010439.",
    "doi:10.1371/journal.pcbi.1010439. PMID: 36099249. PMCID: PMC9469948.",
    "Equations and parameters from Supplementary Information S1 Text (Appendices A-B,",
    "Tables D-G) and the authors' deposited MATLAB implementation named in the Data",
    "Availability Statement (https://github.com/mprzedborski/venetoclax-tedizolid;",
    "Make_manuscript_plots.m and integratingfunction_*_no_feedback.m).",
    "Drug-uptake and c-Myc/Chop module parameters (Table D) were inherited by the authors",
    "from Przedborski M, Sharon D, Cathelin S, Chan S, Kohandel M. (2021) J R Soc Interface",
    "18(179):20210112 (doi:10.1098/rsif.2021.0112).",
    sep = " "
  )
  vignette <- "Przedborski_2022_venetoclax_tedizolid_qsp"

  # Extracellular drug concentrations in the culture medium are dosed as bolus
  # increments (nM) into ven_ext and/or ted_ext.
  dosing <- c("ven_ext", "ted_ext")

  paper_specific_parameters <- c(
    "ven_ref",
    "ted_ref",
    "d_ven_i",
    "d_ven_e",
    "d_ted_i",
    "d_ted_e",
    "k_cmyc_1",
    "d_cmyc_0",
    "d_cmyc_max",
    "K_111",
    "n_111",
    "K_121",
    "n_121",
    "K_114",
    "n_114",
    "K_124",
    "n_124",
    "w_111",
    "w_121",
    "k_chop_1",
    "d_chop_0",
    "d_chop_max",
    "K_211",
    "n_211",
    "K_214",
    "n_214",
    "K_221",
    "n_221",
    "K_224",
    "n_224",
    "d_mcl1",
    "d_bcl2",
    "d_bim",
    "d_bax",
    "d_bak",
    "d_casp3",
    "d_mcl1_bim",
    "d_bcl2_bim",
    "d_bim_bax",
    "d_bim_bak",
    "d_mcl1_abax",
    "d_mcl1_abak",
    "d_bcl2_abax",
    "d_bcl2_abak",
    "kf_mcl1_bim",
    "kr_mcl1_bim",
    "kf_bcl2_bim",
    "kr_bcl2_bim",
    "kf_bax_bim",
    "kr_bax_bim",
    "kf_bak_bim",
    "kr_bak_bim",
    "kf_mcl1_bax",
    "kr_mcl1_bax",
    "kf_mcl1_bak",
    "kr_mcl1_bak",
    "kf_bcl2_bax",
    "kr_bcl2_bax",
    "kf_bcl2_bak",
    "kr_bcl2_bak",
    "kf_ven_bcl2",
    "kr_ven_bcl2",
    "k_activation_casp3",
    "k_cleavage_bcl2_mcl1",
    "mcl1_0",
    "bcl2_0",
    "bim_0",
    "bax_0",
    "bak_0",
    "casp3_0",
    "khalf_myc_mcl1",
    "khalf_myc_bcl2",
    "khalf_myc_bim_inhibition",
    "khalf_myc_bcl2_inhibition",
    "khalf_myc_bim",
    "khalf_myc_bax",
    "khalf_myc_bak",
    "khalf_chop_mcl1",
    "khalf_chop_bcl2",
    "khalf_chop_bim",
    "khalf_chop_bax",
    "khalf_chop_bak",
    "khalf_ven_bax",
    "khalf_bcl2_proliferation",
    "khalf_cmyc_proliferation",
    "khalf_tedizolid_proliferation",
    "khalf_casp3_death",
    "init_mcl1",
    "init_bcl2",
    "init_bim",
    "init_bax",
    "init_bak",
    "init_abax",
    "init_abak",
    "init_casp3",
    "init_acasp3",
    "init_mcl1_cleaved",
    "init_mcl1_bim",
    "init_bcl2_bim",
    "init_bim_bax",
    "init_bim_bak",
    "init_mcl1_abax",
    "init_mcl1_abak",
    "init_bcl2_abax",
    "init_bcl2_abak",
    "init_bcl2_cleaved",
    "init_cmyc",
    "init_chop",
    "init_ven_int",
    "init_bcl2_ven",
    "init_ted_int",
    "init_live_cells",
    "init_dead_cells"
  )

  units <- list(
    time = "h",
    dosing = "nM",
    concentration = "nM for drug and Bcl-2/Caspase-3 protein states; relative to untreated baseline for cmyc and chop; cells for live_cells and dead_cells"
  )

  # All 28 states are paper-mechanistic QSP species with no canonical popPK
  # compartment analogue in data-raw/registers/compartments/.
  paper_specific_compartments <- c(
    "mcl1",
    "bcl2",
    "bim",
    "bax",
    "bak",
    "abax",
    "abak",
    "casp3",
    "acasp3",
    "mcl1_cleaved",
    "mcl1_bim",
    "bcl2_bim",
    "bim_bax",
    "bim_bak",
    "mcl1_abax",
    "mcl1_abak",
    "bcl2_abax",
    "bcl2_abak",
    "bcl2_cleaved",
    "cmyc",
    "chop",
    "ven_ext",
    "ven_int",
    "bcl2_ven",
    "ted_ext",
    "ted_int",
    "live_cells",
    "dead_cells"
  )

  # verified = TRUE -- every state verified against S1 Text Section A (Eqs. A.1,
  # A.6, A.14-A.37) and Make_manuscript_plots.m / integratingfunction_combination_ABT_Ted_no_feedback.m.
  compartmentData <- list(
    mcl1 = list(analyte = "free Mcl-1 protein", units = "nM", specimen = "tumor", verified = TRUE),
    bcl2 = list(analyte = "free Bcl-2 protein", units = "nM", specimen = "tumor", verified = TRUE),
    bim = list(analyte = "free Bim protein", units = "nM", specimen = "tumor", verified = TRUE),
    bax = list(analyte = "free inactive Bax protein", units = "nM", specimen = "tumor", verified = TRUE),
    bak = list(analyte = "free inactive Bak protein", units = "nM", specimen = "tumor", verified = TRUE),
    abax = list(analyte = "activated Bax (Bax*) protein", units = "nM", specimen = "tumor", verified = TRUE),
    abak = list(analyte = "activated Bak (Bak*) protein", units = "nM", specimen = "tumor", verified = TRUE),
    casp3 = list(analyte = "inactive Caspase-3 protein", units = "nM", specimen = "tumor", verified = TRUE),
    acasp3 = list(analyte = "activated Caspase-3 (Casp-3*) protein", units = "nM", specimen = "tumor", verified = TRUE),
    mcl1_cleaved = list(
      analyte = "cleaved inactive Mcl-1 (Mcl-1-) protein",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    mcl1_bim = list(analyte = "Mcl-1:Bim protein complex", units = "nM", specimen = "tumor", verified = TRUE),
    bcl2_bim = list(analyte = "Bcl-2:Bim protein complex", units = "nM", specimen = "tumor", verified = TRUE),
    bim_bax = list(analyte = "Bim:Bax activation complex", units = "nM", specimen = "tumor", verified = TRUE),
    bim_bak = list(analyte = "Bim:Bak activation complex", units = "nM", specimen = "tumor", verified = TRUE),
    mcl1_abax = list(analyte = "Mcl-1:Bax* protein complex", units = "nM", specimen = "tumor", verified = TRUE),
    mcl1_abak = list(analyte = "Mcl-1:Bak* protein complex", units = "nM", specimen = "tumor", verified = TRUE),
    bcl2_abax = list(analyte = "Bcl-2:Bax* protein complex", units = "nM", specimen = "tumor", verified = TRUE),
    bcl2_abak = list(analyte = "Bcl-2:Bak* protein complex", units = "nM", specimen = "tumor", verified = TRUE),
    bcl2_cleaved = list(
      analyte = "cleaved inactive Bcl-2 (Bcl-2-) protein",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    cmyc = list(
      analyte = "c-Myc transcription factor (normalized to untreated steady state)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    chop = list(
      analyte = "Chop ISR effector protein (normalized to untreated steady state)",
      units = "unitless",
      specimen = "tumor",
      verified = TRUE
    ),
    ven_ext = list(
      analyte = "venetoclax (extracellular medium)",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    ven_int = list(analyte = "venetoclax (free intracellular)", units = "nM", specimen = "tumor", verified = TRUE),
    bcl2_ven = list(
      analyte = "Bcl-2:venetoclax protein-drug complex",
      units = "nM",
      specimen = "tumor",
      verified = TRUE
    ),
    ted_ext = list(
      analyte = "tedizolid (extracellular medium)",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    ted_int = list(analyte = "tedizolid (intracellular)", units = "nM", specimen = "tumor", verified = TRUE),
    live_cells = list(
      analyte = "viable MOLM-13 R2 AML cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    dead_cells = list(
      analyte = "dead (apoptotic) MOLM-13 R2 AML cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  # Deterministic in-vitro cell-line QSP model; no subject-level covariates.
  covariateData <- list()

  population <- list(
    species = "in vitro (MOLM-13 R2 human acute myeloid leukemia cell line)",
    n_subjects = "In vitro triplicate cell-culture experiments (3 biological replicates per condition) in venetoclax-resistant MOLM-13 R2 AML cells",
    n_studies = 1L,
    disease_state = "Venetoclax-resistant acute myeloid leukemia (AML; MOLM-13 R2 acquired-resistance line)",
    dose_range = "Single-dose in vitro exposures without washout over 5 days: venetoclax 400 nM monotherapy, tedizolid 5000 nM monotherapy, and simultaneous 400 nM venetoclax + 5000 nM tedizolid combination; optimal-timing validation experiments used 48 h 5000 nM tedizolid pre-treatment followed by washout and 3-day combination with 10 nM to 10000 nM venetoclax",
    regions = "In vitro (Princess Margaret Cancer Centre, Toronto, ON, Canada; University of Waterloo, Waterloo, ON, Canada)",
    notes = paste(
      "Calibration data (Section 2.2, Sharon et al. 2019 Sci Transl Med) comprise relative",
      "c-Myc expression (flow cytometry at 24, 48, 72 h), relative Chop expression (qRT-PCR /",
      "reporter at 24, 48, 72, 96 h), relative total Mcl-1, Bcl-2, Bim, Bax, Bak and active",
      "Caspase-3 levels (Western blot at 72 h), and Annexin V / counting-bead live cell counts",
      "and percent viability (24, 48, 72, 96, 120 h), each reported as mean +/- SD of n = 3",
      "replicates. Drug-uptake and c-Myc/Chop parameters (Table D) were inherited from",
      "Przedborski et al. (2021) without re-fitting; the 51 apoptosis and cell-growth parameters",
      "(Table G) were estimated by genetic algorithm fitting."
    )
  )

  ini({
    # =========================================================================
    # 1. Reference drug doses and initial cell counts (Methods Section 2.2,
    #    Make_manuscript_plots.m lines 30-31 and 534).
    # =========================================================================
    ven_ref <- fixed(400)
    label("Reference venetoclax concentration normalizing Hill K values (nM)") # Methods 2.2 & Table D/G: [venetoclax]_0 = 400 nM
    ted_ref <- fixed(5000)
    label("Reference tedizolid concentration normalizing Hill K values (nM)") # Methods 2.2 & Table D/G: [tedizolid]_0 = 5000 nM

    # =========================================================================
    # 2. Drug uptake and transcription factor (c-Myc, Chop) module -- S1 Text
    #    Table D & Make_manuscript_plots.m TFPars (lines 75-81, 194-226).
    #    Inherited from Przedborski et al. (2021) without re-fitting in this
    #    study; wrapped in fixed(). Rates converted from 1/(12 h) to 1/h and
    #    delays from 12 h units to h. Full-precision values from the authors'
    #    deposited code match the rounded Table D printouts to all printed
    #    digits (see vignette Source trace).
    # =========================================================================
    d_ven_i <- fixed(1.159914 / 12)
    label("Intracellular venetoclax decay rate, delta_Ti_1; taken from Przedborski 2021 (1/h)") # Table D: 9.7e-2 /h; Make_manuscript_plots.m TFPars(1)/12 = 0.096660 /h
    d_ven_e <- fixed(0.027393 / 12)
    label("Extracellular venetoclax decay rate, delta_TE_1; taken from Przedborski 2021 (1/h)") # Table D: 2.3e-3 /h; Make_manuscript_plots.m TFPars(2)/12 = 0.0022828 /h
    d_ted_i <- fixed(0.972924 / 12)
    label("Intracellular tedizolid decay rate, delta_Ti_2; taken from Przedborski 2021 (1/h)") # Table D: 8.1e-2 /h; Make_manuscript_plots.m TFPars(3)/12 = 0.081077 /h
    d_ted_e <- fixed(0.106661 / 12)
    label("Extracellular tedizolid decay rate, delta_TE_2; taken from Przedborski 2021 (1/h)") # Table D: 8.9e-3 /h; Make_manuscript_plots.m TFPars(4)/12 = 0.0088884 /h

    k_cmyc_1 <- fixed(11.425474)
    label("Maximum fold increase in c-Myc production rate, k_T1_1; taken from Przedborski 2021 (unitless)") # Table D: 11.43; Make_manuscript_plots.m TFPars(5)
    d_cmyc_0 <- fixed(4.620715 / 12)
    label("Untreated c-Myc decay rate, delta_T1_0; taken from Przedborski 2021 (1/h)") # Table D: 3.851e-1 /h; Make_manuscript_plots.m TFPars(14)/12 = 0.38506 /h
    d_cmyc_max <- fixed(log(2) / (15 / 60))
    label("Maximum c-Myc decay rate from 15-min minimum half-life; literature value (1/h)") # Make_manuscript_plots.m line 194: ln(2)/(15 min) = 2.7726 /h
    K_111 <- fixed(2.146729)
    label("Half-saturation constant for venetoclax-induced c-Myc production, K_111; normalized to ven_ref, taken from Przedborski 2021 (unitless)") # Table D: 2.147 [venetoclax]_0; TFPars(6)
    n_111 <- fixed(3.284086)
    label("Hill coefficient for venetoclax-induced c-Myc production, n_111; taken from Przedborski 2021 (unitless)") # Table D: 3.284; TFPars(7)
    K_121 <- fixed(4.849403)
    label("Half-saturation constant for tedizolid-induced c-Myc production, K_121; normalized to ted_ref, taken from Przedborski 2021 (unitless)") # Table D: 4.849 [tedizolid]_0; TFPars(8)
    n_121 <- fixed(2.669784)
    label("Hill coefficient for tedizolid-induced c-Myc production, n_121; taken from Przedborski 2021 (unitless)") # Table D: 2.670; TFPars(9)
    K_114 <- fixed(3.7034320)
    label("Half-saturation constant for venetoclax-accelerated c-Myc decay, K_114; normalized to ven_ref, taken from Przedborski 2021 (unitless)") # Table D: 3.703 [venetoclax]_0; TFPars(10)
    n_114 <- fixed(1.682787)
    label("Hill coefficient for venetoclax-accelerated c-Myc decay, n_114; taken from Przedborski 2021 (unitless)") # Table D: 1.683; TFPars(11)
    K_124 <- fixed(1.568424)
    label("Half-saturation constant for tedizolid-accelerated c-Myc decay, K_124; normalized to ted_ref, taken from Przedborski 2021 (unitless)") # Table D: 1.568 [tedizolid]_0; TFPars(12)
    n_124 <- fixed(6.943936)
    label("Hill coefficient for tedizolid-accelerated c-Myc decay, n_124; taken from Przedborski 2021 (unitless)") # Table D: 6.944; TFPars(13)
    w_111 <- fixed(0.0001039)
    label("Combination weight for venetoclax on c-Myc production, w_111; taken from Przedborski 2021 (unitless)") # Table D: 1.039e-4; TFPars(15)
    w_121 <- fixed(2.423171)
    label("Combination weight for tedizolid on c-Myc production, w_121; taken from Przedborski 2021 (unitless)") # Table D: 2.423; TFPars(16)
    interaction_venetoclax_tedizolid_cmyc_decay <- fixed(208.89961)
    label("Combination cooperativity for c-Myc destabilization, q_14; taken from Przedborski 2021 (unitless)") # Table D: 208.90; TFPars(17)
    tdelay_venetoclax_cmyc <- fixed(0.863131 * 12)
    label("Time delay for venetoclax-induced c-Myc production, tau_111; taken from Przedborski 2021 (h)") # Table D: 10.36 h; TFPars(18)*12 = 10.3576 h
    tdelay_tedizolid_cmyc <- fixed(2.285103 * 12)
    label("Time delay for tedizolid-induced c-Myc production, tau_121; taken from Przedborski 2021 (h)") # Table D: 27.42 h; TFPars(19)*12 = 27.4212 h

    k_chop_1 <- fixed(382.49187)
    label("Maximum fold increase in Chop production rate, k_T2_1; taken from Przedborski 2021 (unitless)") # Table D: 382.49; TFPars(22)
    d_chop_0 <- fixed(2.107549 / 12)
    label("Untreated Chop decay rate, delta_T2_0; taken from Przedborski 2021 (1/h)") # Table D: 1.756e-1 /h; TFPars(31)/12 = 0.17563 /h
    d_chop_max <- fixed(log(2) / (30 / 60))
    label("Maximum Chop decay rate from 30-min minimum half-life; literature value (1/h)") # Make_manuscript_plots.m line 195: ln(2)/(30 min) = 1.3863 /h
    K_211 <- fixed(1.288237)
    label("Half-saturation constant for venetoclax-induced Chop production, K_211; normalized to ven_ref, taken from Przedborski 2021 (unitless)") # Table D: 1.288 [venetoclax]_0; TFPars(23)
    n_211 <- fixed(20.22993)
    label("Hill coefficient for venetoclax-induced Chop production, n_211; taken from Przedborski 2021 (unitless)") # Table D: 20.23; TFPars(24)
    K_214 <- fixed(5.736299)
    label("Half-saturation constant for venetoclax-accelerated Chop decay, K_214; normalized to ven_ref, taken from Przedborski 2021 (unitless)") # Table D: 5.735 [venetoclax]_0 (code 5.736299); TFPars(25)
    n_214 <- fixed(0.920794)
    label("Hill coefficient for venetoclax-accelerated Chop decay, n_214; taken from Przedborski 2021 (unitless)") # Table D: 0.9208; TFPars(26)
    K_221 <- fixed(1.5560653)
    label("Half-saturation constant for tedizolid-induced Chop production, K_221; normalized to ted_ref, taken from Przedborski 2021 (unitless)") # Table D: 1.556 [tedizolid]_0; TFPars(27)
    n_221 <- fixed(10.74388)
    label("Hill coefficient for tedizolid-induced Chop production, n_221; taken from Przedborski 2021 (unitless)") # Table D: 10.74; TFPars(28)
    K_224 <- fixed(8.771861)
    label("Half-saturation constant for tedizolid-accelerated Chop decay, K_224; normalized to ted_ref, taken from Przedborski 2021 (unitless)") # Table D: 8.772 [tedizolid]_0; TFPars(29)
    n_224 <- fixed(0.634600)
    label("Hill coefficient for tedizolid-accelerated Chop decay, n_224; taken from Przedborski 2021 (unitless)") # Table D: 0.6346; TFPars(30)
    interaction_venetoclax_tedizolid_chop_production <- fixed(113.76057)
    label("Combination cooperativity for Chop production, q_21; taken from Przedborski 2021 (unitless)") # Table D: 113.76; TFPars(32)
    tdelay_tedizolid_chop_decay <- fixed(0.499996 * 12)
    label("Time delay for tedizolid-accelerated Chop decay, tau_224; taken from Przedborski 2021 (h)") # Table D: 6.00 h; TFPars(20)*12 = 6.0000 h
    tdelay_tedizolid_chop <- fixed(0.418970 * 12)
    label("Time delay for tedizolid-induced Chop production, tau_221; taken from Przedborski 2021 (h)") # Table D: 5.028 h; TFPars(21)*12 = 5.0276 h

    # =========================================================================
    # 3. Literature decay rates of apoptosis proteins and complexes -- S1 Text
    #    Table E & Make_manuscript_plots.m lines 282-291. All converted to 1/h.
    # =========================================================================
    d_mcl1 <- fixed(log(2) / (45 / 60))
    label("Decay rate of free and cleaved Mcl-1; literature value from Table E (1/h)") # Table E: ln(2)/45 min^-1 = 0.9242 /h
    d_bcl2 <- fixed(log(2) / (300 / 60))
    label("Decay rate of free and cleaved Bcl-2; literature value from Table E (1/h)") # Table E: ln(2)/300 min^-1 = 0.1386 /h
    d_bim <- fixed(log(2) / (240 / 60))
    label("Decay rate of free Bim; literature value from Table E (1/h)") # Table E: ln(2)/240 min^-1 = 0.1733 /h
    d_bax <- fixed(log(2) / 24)
    label("Decay rate of free and activated Bax; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1 = 0.02888 /h
    d_bak <- fixed(log(2) / 24)
    label("Decay rate of free and activated Bak; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1 = 0.02888 /h
    d_casp3 <- fixed(log(2) / 8)
    label("Decay rate of inactive and active Caspase-3; literature value from Table E (1/h)") # Table E: ln(2)/8 h^-1 = 0.08664 /h
    d_mcl1_bim <- fixed(log(2) / (150 / 60))
    label("Decay rate of Mcl-1:Bim complex; literature value from Table E (1/h)") # Table E: ln(2)/150 min^-1 = 0.2773 /h
    d_bcl2_bim <- fixed(log(2) / (75 / 60))
    label("Decay rate of Bcl-2:Bim complex; literature value from Table E (1/h)") # Table E: ln(2)/75 min^-1 = 0.5545 /h
    d_bim_bax <- fixed(log(2) / 24)
    label("Decay rate of Bim:Bax complex; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1
    d_bim_bak <- fixed(log(2) / 24)
    label("Decay rate of Bim:Bak complex; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1
    d_mcl1_abax <- fixed(log(2) / 24)
    label("Decay rate of Mcl-1:Bax* complex; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1
    d_mcl1_abak <- fixed(log(2) / 24)
    label("Decay rate of Mcl-1:Bak* complex; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1
    d_bcl2_abax <- fixed(log(2) / 24)
    label("Decay rate of Bcl-2:Bax* complex; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1
    d_bcl2_abak <- fixed(log(2) / 24)
    label("Decay rate of Bcl-2:Bak* complex; literature value from Table E (1/h)") # Table E: ln(2)/24 h^-1

    # =========================================================================
    # 4. Literature binding, dissociation, and activation rate constants --
    #    S1 Text Table F & Make_manuscript_plots.m lines 296-313. Converted
    #    from s^-1 to h^-1 (* 3600).
    # =========================================================================
    kf_mcl1_bim <- fixed(1.3e-3 * 3600)
    label("Forward binding rate of Mcl-1 and Bim, k1; literature value from Table F (1/(nM*h))") # Table F: k1 = 1.3e-3 nM^-1 s^-1
    kr_mcl1_bim <- fixed(2.6e-4 * 3600)
    label("Reverse dissociation rate of Mcl-1:Bim, k-1; literature value from Table F (1/h)") # Table F: k-1 = 2.6e-4 s^-1
    kf_bcl2_bim <- fixed(3.0e-5 * 3600)
    label("Forward binding rate of Bcl-2 and Bim, k2; literature value from Table F (1/(nM*h))") # Table F: k2 = 3.0e-5 nM^-1 s^-1
    kr_bcl2_bim <- fixed(1.4e-4 * 3600)
    label("Reverse dissociation rate of Bcl-2:Bim, k-2; literature value from Table F (1/h)") # Table F: k-2 = 1.4e-4 s^-1
    kf_bax_bim <- fixed(2.57e-6 * 3600)
    label("Forward binding rate of Bim and Bax, k3; literature value from Table F (1/(nM*h))") # Table F: k3 = 2.57e-6 nM^-1 s^-1
    kr_bax_bim <- fixed(2.57e-4 * 3600)
    label("Reverse dissociation rate of Bim:Bax, k-3; literature value from Table F (1/h)") # Table F: k-3 = 2.57e-4 s^-1
    kcat_bax_bim <- fixed(1.16e-1 * 3600)
    label("Catalytic activation rate of Bax from Bim:Bax, kappa3; literature value from Table F (1/h)") # Table F: kappa3 = 1.16e-1 s^-1
    kf_bak_bim <- fixed(2.57e-6 * 3600)
    label("Forward binding rate of Bim and Bak, k4; literature value from Table F (1/(nM*h))") # Table F: k4 = 2.57e-6 nM^-1 s^-1
    kr_bak_bim <- fixed(2.57e-4 * 3600)
    label("Reverse dissociation rate of Bim:Bak, k-4; literature value from Table F (1/h)") # Table F: k-4 = 2.57e-4 s^-1
    kcat_bak_bim <- fixed(1.16e-1 * 3600)
    label("Catalytic activation rate of Bak from Bim:Bak, kappa4; literature value from Table F (1/h)") # Table F: kappa4 = 1.16e-1 s^-1
    kf_mcl1_bax <- fixed(2.6e-8 * 3600)
    label("Forward binding rate of Mcl-1 and Bax*, k5; literature value from Table F (1/(nM*h))") # Table F: k5 = 2.6e-8 nM^-1 s^-1
    kr_mcl1_bax <- fixed(2.6e-4 * 3600)
    label("Reverse dissociation rate of Mcl-1:Bax*, k-5; literature value from Table F (1/h)") # Table F: k-5 = 2.6e-4 s^-1
    kf_mcl1_bak <- fixed(3.25e-5 * 3600)
    label("Forward binding rate of Mcl-1 and Bak*, k6; literature value from Table F (1/(nM*h))") # Table F: k6 = 3.25e-5 nM^-1 s^-1
    kr_mcl1_bak <- fixed(2.6e-4 * 3600)
    label("Reverse dissociation rate of Mcl-1:Bak*, k-6; literature value from Table F (1/h)") # Table F: k-6 = 2.6e-4 s^-1
    kf_bcl2_bax <- fixed(9.33e-6 * 3600)
    label("Forward binding rate of Bcl-2 and Bax*, k7; literature value from Table F (1/(nM*h))") # Table F: k7 = 9.33e-6 nM^-1 s^-1
    kr_bcl2_bax <- fixed(1.4e-4 * 3600)
    label("Reverse dissociation rate of Bcl-2:Bax*, k-7; literature value from Table F (1/h)") # Table F: k-7 = 1.4e-4 s^-1
    kf_bcl2_bak <- fixed(1.4e-8 * 3600)
    label("Forward binding rate of Bcl-2 and Bak*, k8; literature value from Table F (1/(nM*h))") # Table F: k8 = 1.4e-8 nM^-1 s^-1
    kr_bcl2_bak <- fixed(1.4e-4 * 3600)
    label("Reverse dissociation rate of Bcl-2:Bak*, k-8; literature value from Table F (1/h)") # Table F: k-8 = 1.4e-4 s^-1
    kf_ven_bcl2 <- fixed(3.85e-4 * 3600)
    label("Forward binding rate of Bcl-2 and venetoclax, k13; literature value from Table F (1/(nM*h))") # Table F: k13 = 3.85e-4 nM^-1 s^-1
    kr_ven_bcl2 <- fixed(1.93e-4 * 3600)
    label("Reverse dissociation rate of Bcl-2:venetoclax, k-13; literature value from Table F (1/h)") # Table F: k-13 = 1.93e-4 s^-1

    # =========================================================================
    # 5. Fitted apoptosis, transcriptional-regulation, and cell-growth
    #    parameters (51 parameters estimated by genetic algorithm in MOLM-13
    #    R2 cells) -- S1 Text Table G & Make_manuscript_plots.m myPars (lines
    #    86-102). Full-precision deposited values match Table G printouts;
    #    rates converted from 1/(12 h) to 1/h. Natural-scale GA parameterization.
    # =========================================================================
    k_activation_casp3 <- 13.669755696602916 / 12
    label("Rate of Caspase-3 activation by Bax* or Bak*, k9 = k10 (1/(nM*h))") # Table G: 1.90e-2 nM^-1 min^-1 (= 1.1391 nM^-1 h^-1); myPars(1)/12
    k_cleavage_bcl2_mcl1 <- 485.697261747894288 / 12
    label("Rate of Mcl-1 and Bcl-2 cleavage by Casp-3*, k11 = k12 (1/(nM*h))") # Table G: 0.675 nM^-1 min^-1 (= 40.475 nM^-1 h^-1); myPars(2)/12

    mcl1_0 <- 1044.141691325814236
    label("Reference untreated total Mcl-1 concentration, [Mcl-1]_0 (nM)") # Table G: 1044.1 nM; myPars(3)
    bcl2_0 <- 1153.185096086854855
    label("Reference untreated total Bcl-2 concentration, [Bcl-2]_0 (nM)") # Table G: 1153.2 nM; myPars(4)
    bim_0 <- 7.192553700040385
    label("Reference untreated total Bim concentration, [Bim]_0 (nM)") # Table G: 7.19 nM; myPars(5)
    bax_0 <- 82.687472599671310
    label("Reference untreated total Bax concentration, [Bax]_0 (nM)") # Table G: 82.7 nM; myPars(6)
    bak_0 <- 452.154079358190415
    label("Reference untreated total Bak concentration, [Bak]_0 (nM)") # Table G: 452.2 nM; myPars(7)
    casp3_0 <- 0.161810685573990
    label("Reference untreated total Caspase-3 concentration, [Casp-3]_0 (nM)") # Table G: 0.162 nM; myPars(8)

    k0_mcl1 <- 3808.779122436302714 / 12
    label("Basal Mcl-1 production rate, k_0_Mcl1 (nM/h)") # Table G: 5.29 nM/min (= 317.40 nM/h); myPars(9)/12
    k0_bcl2 <- 129.902673437969696 / 12
    label("Basal Bcl-2 production rate, k_0_Bcl2 (nM/h)") # Table G: 0.180 nM/min (= 10.825 nM/h); myPars(10)/12
    k0_bim <- 2.320021253551643 / 12
    label("Basal Bim production rate, k_0_Bim (nM/h)") # Table G: 3.22e-3 nM/min (= 0.19334 nM/h); myPars(11)/12
    k0_bax <- 11.452565945560234 / 12
    label("Basal Bax production rate, k_0_Bax (nM/h)") # Table G: 1.59e-2 nM/min (= 0.95438 nM/h); myPars(12)/12
    k0_bak <- 84.164288956134570 / 12
    label("Basal Bak production rate, k_0_Bak (nM/h)") # Table G: 1.17e-1 nM/min (= 7.0137 nM/h); myPars(13)/12

    khalf_myc_mcl1 <- 1.729787988695099
    label("Half-saturation constant for c-Myc upregulation of Mcl-1, K1; normalized to untreated c-Myc (unitless)") # Table G: 1.73 [c-Myc]_0; myPars(14)
    hill_cmyc_mcl1 <- 3.438405173378365
    label("Hill coefficient for c-Myc upregulation of Mcl-1, n1 (unitless)") # Table G: 3.44; myPars(29)
    khalf_myc_bcl2 <- 0.014757110602751
    label("Half-saturation constant for c-Myc upregulation of Bcl-2, K2; normalized to untreated c-Myc (unitless)") # Table G: 0.0148 [c-Myc]_0; myPars(51)
    hill_cmyc_bcl2 <- 1.019986323110426
    label("Hill coefficient for c-Myc upregulation of Bcl-2, n2 (unitless)") # Table G: 1.02; myPars(50)
    khalf_myc_bim_inhibition <- 0.140738806893586
    label("Half-saturation constant for c-Myc inhibition of Bim, K3; normalized to untreated c-Myc (unitless)") # Table G: 0.141 [c-Myc]_0; myPars(49)
    hill_cmyc_bim_inhibition <- 1.702891500541281
    label("Hill coefficient for c-Myc inhibition of Bim, n3 (unitless)") # Table G: 1.70; myPars(48)
    khalf_myc_bcl2_inhibition <- 3.151231128658153
    label("Half-saturation constant for c-Myc inhibition of Bcl-2, K4; normalized to untreated c-Myc (unitless)") # Table G: 3.15 [c-Myc]_0; myPars(15)
    hill_cmyc_bcl2_inhibition <- 8.080797703919686
    label("Hill coefficient for c-Myc inhibition of Bcl-2, n4 (unitless)") # Table G: 8.08; myPars(30)
    khalf_myc_bim <- 0.602022914394669
    label("Half-saturation constant for c-Myc upregulation of Bim, K5; normalized to untreated c-Myc (unitless)") # Table G: 0.602 [c-Myc]_0; myPars(16)
    hill_cmyc_bim <- 2.721147803974464
    label("Hill coefficient for c-Myc upregulation of Bim, n5 (unitless)") # Table G: 2.72; myPars(33)
    khalf_myc_bax <- 3.520635994758134
    label("Half-saturation constant for c-Myc upregulation of Bax, K6; normalized to untreated c-Myc (unitless)") # Table G: 3.52 [c-Myc]_0; myPars(17)
    hill_cmyc_bax <- 2.377366569413438
    label("Hill coefficient for c-Myc upregulation of Bax, n6 (unitless)") # Table G: 2.38; myPars(35)
    khalf_myc_bak <- 1.440200545088872
    label("Half-saturation constant for c-Myc upregulation of Bak, K7; normalized to untreated c-Myc (unitless)") # Table G: 1.44 [c-Myc]_0; myPars(18)
    hill_cmyc_bak <- 6.817649060433075
    label("Hill coefficient for c-Myc upregulation of Bak, n7 (unitless)") # Table G: 6.82; myPars(37)
    khalf_chop_mcl1 <- 2.002345966157941
    label("Half-saturation constant for Chop inhibition of Mcl-1, K8; normalized to untreated Chop (unitless)") # Table G: 2.00 [Chop]_0; myPars(41)
    hill_chop_mcl1 <- 2.727210293394596
    label("Hill coefficient for Chop inhibition of Mcl-1, n8 (unitless)") # Table G: 2.73; myPars(42)
    khalf_chop_bcl2 <- 20.192519980890044
    label("Half-saturation constant for Chop inhibition of Bcl-2, K9; normalized to untreated Chop (unitless)") # Table G: 20.2 [Chop]_0; myPars(19)
    hill_chop_bcl2 <- 10.536611750584026
    label("Hill coefficient for Chop inhibition of Bcl-2, n9 (unitless)") # Table G: 10.5; myPars(31)
    khalf_chop_bim <- 14.705005047381947
    label("Half-saturation constant for Chop upregulation of Bim, K10; normalized to untreated Chop (unitless)") # Table G: 14.7 [Chop]_0; myPars(20)
    hill_chop_bim <- 3.706640794850193
    label("Hill coefficient for Chop upregulation of Bim, n10 (unitless)") # Table G: 3.71; myPars(32)
    khalf_chop_bax <- 25.637206631177463
    label("Half-saturation constant for Chop upregulation of Bax, K11; normalized to untreated Chop (unitless)") # Table G: 25.6 [Chop]_0; myPars(21)
    hill_chop_bax <- 3.922800957032131
    label("Hill coefficient for Chop upregulation of Bax, n11 (unitless)") # Table G: 3.92; myPars(34)
    khalf_chop_bak <- 1.950200147859286
    label("Half-saturation constant for Chop upregulation of Bak, K12; normalized to untreated Chop (unitless)") # Table G: 1.95 [Chop]_0; myPars(22)
    hill_chop_bak <- 4.620362679300571
    label("Hill coefficient for Chop upregulation of Bak, n12 (unitless)") # Table G: 4.62; myPars(36)
    khalf_ven_bax <- 0.735094861939094
    label("Half-saturation constant for venetoclax inhibition of Bax, K13; normalized to ven_ref (unitless)") # Table G: 0.735 [ABT-199]_0; myPars(23)
    hill_venetoclax_bax <- 2.060800458146430
    label("Hill coefficient for venetoclax inhibition of Bax, n13 (unitless)") # Table G: 2.06; myPars(38)

    kgrow_basal <- 0.530205713378790 / 12
    label("Background cellular proliferation rate, lambda_0 (1/h)") # Table G: 0.0442 /h; myPars(26)/12
    kgrow_bcl2 <- 0.846708465943897 / 12
    label("Bcl-2-dependent cellular proliferation rate, lambda_Bcl2 (1/h)") # Table G: 0.0706 /h; myPars(24)/12
    khalf_bcl2_proliferation <- 1.858928933236780
    label("Half-saturation constant for Bcl-2 proliferation term, K14; normalized to bcl2_0 (unitless)") # Table G: 1.86 [Bcl-2]_0; myPars(28)
    hill_bcl2_proliferation <- 6.699538751856998
    label("Hill coefficient for Bcl-2 proliferation term, n14 (unitless)") # Table G: 6.70; myPars(44)
    kgrow_cmyc <- 1.726707485864304 / 12
    label("c-Myc-dependent cellular proliferation rate, lambda_cMyc (1/h)") # Table G: 0.144 /h; myPars(25)/12
    khalf_cmyc_proliferation <- 10.993215713647745
    label("Half-saturation constant for c-Myc proliferation term, K15; normalized to untreated c-Myc (unitless)") # Table G: 11.0 [c-Myc]_0; myPars(39)
    hill_cmyc_proliferation <- 3.484730980617899
    label("Hill coefficient for c-Myc proliferation term, n15 (unitless)") # Table G: 3.48; myPars(45)
    khalf_tedizolid_proliferation <- 3.721176559333263
    label("Half-saturation constant for tedizolid inhibition of proliferation, K16; normalized to ted_ref (unitless)") # Table G: 3.72 [Ted]_0; myPars(46)
    hill_tedizolid_proliferation <- 1.025447266055947
    label("Hill coefficient for tedizolid inhibition of proliferation, n16 (unitless)") # Table G: 1.03; myPars(47)
    kdeath_casp3 <- 1.638885619999066 / 12
    label("Maximum Caspase-3-dependent cell death rate, Omega_Casp3 (1/h)") # Table G: 0.137 /h; myPars(27)/12
    khalf_casp3_death <- 0.521150510527861
    label("Half-saturation Casp-3* fraction for cell death, K17 (unitless)") # Table G: 0.521; myPars(40)
    hill_casp3_death <- 2.271195899462174
    label("Hill coefficient for Casp-3*-dependent cell death, n17 (unitless)") # Table G: 2.27; myPars(43)

    # =========================================================================
    # 6. Pre-equilibrated untreated initial state at t_equil = 254.7 h
    #    (Make_manuscript_plots.m lines 412-508 and EquilibriumEventFcn_no_feedback.m,
    #    which terminates untreated equilibration when ||dX/dt||_2 <= 0.005 nM/min).
    #    Exposing these as fixed() parameters lets users run standard dosing
    #    simulations directly from t = 0, or override them for two-stage
    #    sequential pre-treatment / sensitivity re-equilibration.
    # =========================================================================
    init_mcl1 <- fixed(783.2238335)
    label("Pre-equilibrated untreated free Mcl-1 initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bcl2 <- fixed(359.4640587)
    label("Pre-equilibrated untreated free Bcl-2 initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bim <- fixed(0.001452354059)
    label("Pre-equilibrated untreated free Bim initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bax <- fixed(82.64951582)
    label("Pre-equilibrated untreated free Bax initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bak <- fixed(451.946523)
    label("Pre-equilibrated untreated free Bak initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_abax <- fixed(0.001600032574)
    label("Pre-equilibrated untreated activated Bax* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_abak <- fixed(0.002162438432)
    label("Pre-equilibrated untreated activated Bak* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_casp3 <- fixed(0.1542384372)
    label("Pre-equilibrated untreated inactive Caspase-3 initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_acasp3 <- fixed(0.007572248376)
    label("Pre-equilibrated untreated active Casp-3* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_mcl1_cleaved <- fixed(259.5950013)
    label("Pre-equilibrated untreated cleaved Mcl-1- initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_mcl1_bim <- fixed(4.387813226)
    label("Pre-equilibrated untreated Mcl-1:Bim initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bcl2_bim <- fixed(0.0532814171)
    label("Pre-equilibrated untreated Bcl-2:Bim initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bim_bax <- fixed(2.653363072e-6)
    label("Pre-equilibrated untreated Bim:Bax initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bim_bak <- fixed(1.45091983e-5)
    label("Pre-equilibrated untreated Bim:Bak initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_mcl1_abax <- fixed(0.0001214923692)
    label("Pre-equilibrated untreated Mcl-1:Bax* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_mcl1_abak <- fixed(0.2053059158)
    label("Pre-equilibrated untreated Mcl-1:Bak* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bcl2_abax <- fixed(0.03623260101)
    label("Pre-equilibrated untreated Bcl-2:Bax* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bcl2_abak <- fixed(7.351811926e-5)
    label("Pre-equilibrated untreated Bcl-2:Bak* initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_bcl2_cleaved <- fixed(793.4999009)
    label("Pre-equilibrated untreated cleaved Bcl-2- initial concentration (nM)") # Computed from EquilibriumEventFcn_no_feedback.m at t_equil = 254.7 h
    init_cmyc <- fixed(1)
    label("Initial relative c-Myc level (unitless)") # Make_manuscript_plots.m line 694: 1.0
    init_chop <- fixed(1)
    label("Initial relative Chop level (unitless)") # Make_manuscript_plots.m line 694: 1.0
    init_ven_int <- fixed(0)
    label("Initial free intracellular venetoclax concentration (nM)") # Make_manuscript_plots.m line 695: 0.0
    init_bcl2_ven <- fixed(0)
    label("Initial Bcl-2:venetoclax complex concentration (nM)") # Make_manuscript_plots.m line 695: 0.0
    init_ted_int <- fixed(0)
    label("Initial intracellular tedizolid concentration (nM)") # Make_manuscript_plots.m line 720: 0.0
    init_live_cells <- fixed(50000)
    label("Initial live MOLM-13 R2 cell count (cells)") # Make_manuscript_plots.m line 534: 50000 cells
    init_dead_cells <- fixed(813)
    label("Initial dead cell count giving 98.4% baseline viability (cells)") # Make_manuscript_plots.m line 534: 813 cells (50000/50813 = 98.40%)
  })

  model({
    # -------------------------------------------------------------------------
    # 1. Derived drug-uptake and baseline production rates
    # -------------------------------------------------------------------------
    # Uptake rates set so peak intracellular drug concentration equals the
    # initial extracellular dose (Make_manuscript_plots.m lines 200-201).
    k_ven_up <- d_ven_e * (d_ven_e / d_ven_i)^(d_ven_i / (d_ven_e - d_ven_i))
    k_ted_up <- d_ted_e * (d_ted_e / d_ted_i)^(d_ted_i / (d_ted_e - d_ted_i))

    # Untreated steady-state production of c-Myc, Chop (relative = 1) and Casp-3
    k_cmyc_0 <- d_cmyc_0
    k_chop_0 <- d_chop_0
    k0_casp3 <- d_casp3 * casp3_0

    # Transcription-factor-dependent maximal production rates from uncoupled
    # QSS at [c-Myc] = [Chop] = 1 (S1 Text Eq. B.1; Make_manuscript_plots.m
    # lines 363-393).
    k_mcl1 <- (d_mcl1 * mcl1_0 - k0_mcl1) * (1 + khalf_myc_mcl1^hill_cmyc_mcl1) * (1 + 1 / khalf_chop_mcl1^hill_chop_mcl1)
    k_bcl2 <- (d_bcl2 * bcl2_0 - k0_bcl2) * (1 + 1 / khalf_myc_bcl2_inhibition^hill_cmyc_bcl2_inhibition) * (1 + 1 / khalf_chop_bcl2^hill_chop_bcl2) * (1 + khalf_myc_bcl2^hill_cmyc_bcl2)
    k_bim <- (d_bim * bim_0 - k0_bim) / (
      (1 - 1 / (khalf_myc_bim^hill_cmyc_bim + 1)) * (1 / (khalf_chop_bim^hill_chop_bim + 1)) / (1 + (1 / khalf_myc_bim_inhibition)^hill_cmyc_bim_inhibition) + 1 / (khalf_myc_bim^hill_cmyc_bim + 1)
    )
    k_bax <- (d_bax * bax_0 - k0_bax) *
      (1 + 1 / khalf_chop_bax^hill_chop_bax + 1 / khalf_myc_bax^hill_cmyc_bax + 1 / (khalf_chop_bax^hill_chop_bax * khalf_myc_bax^hill_cmyc_bax)) /
      (1 / khalf_chop_bax^hill_chop_bax + 1 / khalf_myc_bax^hill_cmyc_bax + 1 / (khalf_chop_bax^hill_chop_bax * khalf_myc_bax^hill_cmyc_bax))
    k_bak <- (d_bak * bak_0 - k0_bak) *
      (1 + 1 / khalf_chop_bak^hill_chop_bak + 1 / khalf_myc_bak^hill_cmyc_bak + 1 / (khalf_chop_bak^hill_chop_bak * khalf_myc_bak^hill_cmyc_bak)) /
      (1 / khalf_chop_bak^hill_chop_bak + 1 / khalf_myc_bak^hill_cmyc_bak + 1 / (khalf_chop_bak^hill_chop_bak * khalf_myc_bak^hill_cmyc_bak))

    # -------------------------------------------------------------------------
    # 2. Intracellular drug exposures and discrete delays (S1 Text Section A.1)
    # -------------------------------------------------------------------------
    # Total intracellular venetoclax (free + Bcl-2-bound) and intracellular
    # tedizolid normalized to their calibration reference doses.
    ven_norm_total <- max((ven_int + bcl2_ven) / ven_ref, 0)
    ted_norm <- max(ted_int / ted_ref, 0)

    # Four discrete temporal delays in transcription-factor regulation (Table D).
    ven_lag_111_total <- max((delay(ven_int, tdelay_venetoclax_cmyc) + delay(bcl2_ven, tdelay_venetoclax_cmyc)) / ven_ref, 0)
    ted_lag_121 <- max(delay(ted_int, tdelay_tedizolid_cmyc) / ted_ref, 0)
    ted_lag_224 <- max(delay(ted_int, tdelay_tedizolid_chop_decay) / ted_ref, 0)
    ted_lag_221 <- max(delay(ted_int, tdelay_tedizolid_chop) / ted_ref, 0)

    # Combination-therapy indicator: in the authors' MATLAB code, the c-Myc
    # production weights w_111 and w_121 apply only when both drugs are present
    # (integratingfunction_combination_ABT_Ted_no_feedback.m vs the monotherapy
    # files, which use unweighted Hill functions).
    has_ven <- (ven_ext + ven_int + bcl2_ven) > 1e-12
    has_ted <- (ted_ext + ted_int) > 1e-12
    is_combo <- has_ven * has_ted

    # c-Myc extended Hill arguments (S1 Text Eqs. A.6-A.9)
    rf1_myc_ven <- (ven_lag_111_total / K_111)^n_111
    rf1_myc_ted <- (ted_lag_121 / K_121)^n_121
    w_myc_ven <- is_combo * w_111 + (1 - is_combo)
    w_myc_ted <- is_combo * w_121 + (1 - is_combo)
    c_myc_f1 <- w_myc_ven * rf1_myc_ven + w_myc_ted * rf1_myc_ted +
      w_myc_ven * rf1_myc_ven * w_myc_ted * rf1_myc_ted

    rg1_myc_ven <- (ven_norm_total / K_114)^n_114
    rg1_myc_ted <- (ted_norm / K_124)^n_124
    c_myc_g1 <- rg1_myc_ven + rg1_myc_ted + interaction_venetoclax_tedizolid_cmyc_decay * rg1_myc_ven * rg1_myc_ted

    # Chop extended Hill arguments (S1 Text Eqs. A.6-A.9)
    rf1_chop_ven <- (ven_norm_total / K_211)^n_211
    rf1_chop_ted <- (ted_lag_221 / K_221)^n_221
    c_chop_f1 <- rf1_chop_ven + rf1_chop_ted + interaction_venetoclax_tedizolid_chop_production * rf1_chop_ven * rf1_chop_ted

    rg1_chop_ven <- (ven_norm_total / K_214)^n_214
    rg1_chop_ted <- (ted_lag_224 / K_224)^n_224
    c_chop_g1 <- rg1_chop_ven + rg1_chop_ted + rg1_chop_ven * rg1_chop_ted

    # Guard non-negativity for fractional Hill exponents
    cm <- max(cmyc, 0)
    ch <- max(chop, 0)

    # -------------------------------------------------------------------------
    # 3. Coupled 28-ODE system (S1 Text Eqs. A.1, A.6, A.14-A.37 and
    #    integratingfunction_combination_ABT_Ted_no_feedback.m)
    # -------------------------------------------------------------------------
    # (1) Free Mcl-1 (Eq. A.18)
    d/dt(mcl1) <- k_mcl1 * cm^hill_cmyc_mcl1 / (khalf_myc_mcl1^hill_cmyc_mcl1 + cm^hill_cmyc_mcl1) / (1 + (ch / khalf_chop_mcl1)^hill_chop_mcl1) + k0_mcl1 -
      kf_mcl1_bim * mcl1 * bim + kr_mcl1_bim * mcl1_bim -
      kf_mcl1_bax * mcl1 * abax + kr_mcl1_bax * mcl1_abax -
      kf_mcl1_bak * mcl1 * abak + kr_mcl1_bak * mcl1_abak -
      k_cleavage_bcl2_mcl1 * mcl1 * acasp3 - d_mcl1 * mcl1

    # (2) Free Bcl-2 (Eq. A.19)
    d/dt(bcl2) <- k_bcl2 * cm^hill_cmyc_bcl2 / (khalf_myc_bcl2^hill_cmyc_bcl2 + cm^hill_cmyc_bcl2) / (1 + (cm / khalf_myc_bcl2_inhibition)^hill_cmyc_bcl2_inhibition) / (1 + (ch / khalf_chop_bcl2)^hill_chop_bcl2) +
      k0_bcl2 -
      kf_bcl2_bim * bcl2 * bim + kr_bcl2_bim * bcl2_bim -
      kf_bcl2_bax * bcl2 * abax + kr_bcl2_bax * bcl2_abax -
      kf_bcl2_bak * bcl2 * abak + kr_bcl2_bak * bcl2_abak -
      k_cleavage_bcl2_mcl1 * bcl2 * acasp3 - d_bcl2 * bcl2 -
      kf_ven_bcl2 * bcl2 * ven_int + kr_ven_bcl2 * bcl2_ven

    # (3) Free Bim (Eq. A.20)
    h_myc_bim <- cm^hill_cmyc_bim / (khalf_myc_bim^hill_cmyc_bim + cm^hill_cmyc_bim)
    d/dt(bim) <- k_bim * ((1 - h_myc_bim) * ch^hill_chop_bim / (khalf_chop_bim^hill_chop_bim + ch^hill_chop_bim) / (1 + (cm / khalf_myc_bim_inhibition)^hill_cmyc_bim_inhibition) + h_myc_bim) +
      k0_bim - d_bim * bim -
      kf_mcl1_bim * mcl1 * bim + kr_mcl1_bim * mcl1_bim -
      kf_bcl2_bim * bcl2 * bim + kr_bcl2_bim * bcl2_bim -
      kf_bax_bim * bax * bim + (kr_bax_bim + kcat_bax_bim) * bim_bax -
      kf_bak_bim * bak * bim + (kr_bak_bim + kcat_bak_bim) * bim_bak

    # (4) Free inactive Bax (Eq. A.21)
    bax_tf <- (ch / khalf_chop_bax)^hill_chop_bax + (cm / khalf_myc_bax)^hill_cmyc_bax + (ch / khalf_chop_bax)^hill_chop_bax * (cm / khalf_myc_bax)^hill_cmyc_bax
    d/dt(bax) <- k_bax * bax_tf / (1 + bax_tf) / (1 + (ven_norm_total / khalf_ven_bax)^hill_venetoclax_bax) + k0_bax -
      d_bax * bax - kf_bax_bim * bim * bax + kr_bax_bim * bim_bax

    # (5) Free inactive Bak (Eq. A.22)
    bak_tf <- (ch / khalf_chop_bak)^hill_chop_bak + (cm / khalf_myc_bak)^hill_cmyc_bak + (ch / khalf_chop_bak)^hill_chop_bak * (cm / khalf_myc_bak)^hill_cmyc_bak
    d/dt(bak) <- k_bak * bak_tf / (1 + bak_tf) + k0_bak -
      d_bak * bak - kf_bak_bim * bim * bak + kr_bak_bim * bim_bak

    # (6) Activated Bax* (Eq. A.23)
    d/dt(abax) <- kcat_bax_bim * bim_bax -
      kf_bcl2_bax * bcl2 * abax + kr_bcl2_bax * bcl2_abax -
      kf_mcl1_bax * mcl1 * abax + kr_mcl1_bax * mcl1_abax -
      d_bax * abax

    # (7) Activated Bak* (Eq. A.24)
    d/dt(abak) <- kcat_bak_bim * bim_bak -
      kf_bcl2_bak * bcl2 * abak + kr_bcl2_bak * bcl2_abak -
      kf_mcl1_bak * mcl1 * abak + kr_mcl1_bak * mcl1_abak -
      d_bak * abak

    # (8) Inactive Caspase-3 (Eq. A.25)
    d/dt(casp3) <- k0_casp3 - d_casp3 * casp3 - k_activation_casp3 * (abax + abak) * casp3

    # (9) Activated Caspase-3* (Eq. A.26)
    d/dt(acasp3) <- k_activation_casp3 * (abax + abak) * casp3 - d_casp3 * acasp3

    # (10) Cleaved inactive Mcl-1- (Eq. A.27)
    d/dt(mcl1_cleaved) <- k_cleavage_bcl2_mcl1 * mcl1 * acasp3 - d_mcl1 * mcl1_cleaved

    # (11) Mcl-1:Bim complex (Eq. A.29)
    d/dt(mcl1_bim) <- kf_mcl1_bim * mcl1 * bim - kr_mcl1_bim * mcl1_bim - d_mcl1_bim * mcl1_bim

    # (12) Bcl-2:Bim complex (Eq. A.30; authors' treatment code uses
    #      kf_bcl2_bim rather than kr_bcl2_bim in the dissociation term --
    #      retained verbatim to match all published treatment figures; see
    #      vignette Assumptions and deviations for the corrected form and
    #      sensitivity quantification).
    d/dt(bcl2_bim) <- kf_bcl2_bim * bcl2 * bim - kf_bcl2_bim * bcl2_bim - d_bcl2_bim * bcl2_bim

    # (13) Bim:Bax complex (Eq. A.31)
    d/dt(bim_bax) <- kf_bax_bim * bim * bax - (kr_bax_bim + kcat_bax_bim + d_bim_bax) * bim_bax

    # (14) Bim:Bak complex (Eq. A.32; authors' treatment code uses kf_bak_bim
    #      rather than kr_bak_bim in the dissociation term -- retained verbatim
    #      to match the published simulations; see vignette Assumptions and
    #      deviations).
    d/dt(bim_bak) <- kf_bak_bim * bim * bak - (kf_bak_bim + kcat_bak_bim + d_bim_bak) * bim_bak

    # (15) Mcl-1:Bax* complex (Eq. A.33)
    d/dt(mcl1_abax) <- kf_mcl1_bax * mcl1 * abax - (kr_mcl1_bax + d_mcl1_abax) * mcl1_abax

    # (16) Mcl-1:Bak* complex (Eq. A.34)
    d/dt(mcl1_abak) <- kf_mcl1_bak * mcl1 * abak - (kr_mcl1_bak + d_mcl1_abak) * mcl1_abak

    # (17) Bcl-2:Bax* complex (Eq. A.35)
    d/dt(bcl2_abax) <- kf_bcl2_bax * bcl2 * abax - (kr_bcl2_bax + d_bcl2_abax) * bcl2_abax

    # (18) Bcl-2:Bak* complex (Eq. A.36)
    d/dt(bcl2_abak) <- kf_bcl2_bak * bcl2 * abak - (kr_bcl2_bak + d_bcl2_abak) * bcl2_abak

    # (19) Cleaved inactive Bcl-2- (Eq. A.28)
    d/dt(bcl2_cleaved) <- k_cleavage_bcl2_mcl1 * bcl2 * acasp3 - d_bcl2 * bcl2_cleaved

    # (20) c-Myc transcription factor (Eq. A.6)
    d/dt(cmyc) <- k_cmyc_0 * (1 + k_cmyc_1 * c_myc_f1 / (1 + c_myc_f1)) -
      (d_cmyc_0 + (d_cmyc_max - d_cmyc_0) * c_myc_g1 / (1 + c_myc_g1)) * cmyc

    # (21) Chop ISR effector protein (Eq. A.6)
    d/dt(chop) <- k_chop_0 * (1 + k_chop_1 * c_chop_f1 / (1 + c_chop_f1)) -
      (d_chop_0 + (d_chop_max - d_chop_0) * c_chop_g1 / (1 + c_chop_g1)) * chop

    # (22)-(24) Venetoclax extracellular, free intracellular, and Bcl-2-bound (Eqs. A.1, A.37)
    d/dt(ven_ext) <- -d_ven_e * ven_ext
    d/dt(ven_int) <- k_ven_up * ven_ext -
      kf_ven_bcl2 * bcl2 * ven_int + kr_ven_bcl2 * bcl2_ven - d_ven_i * ven_int
    d/dt(bcl2_ven) <- kf_ven_bcl2 * bcl2 * ven_int - kr_ven_bcl2 * bcl2_ven - d_ven_i * bcl2_ven

    # (25)-(26) Tedizolid extracellular and intracellular (Eq. A.1)
    d/dt(ted_ext) <- -d_ted_e * ted_ext
    d/dt(ted_int) <- k_ted_up * ted_ext - d_ted_i * ted_int

    # (27)-(28) Live and dead MOLM-13 R2 cell populations (Eqs. A.14-A.16)
    bcl2_rel <- max(bcl2 / bcl2_0, 0)
    acasp3_frac <- max(acasp3 / (casp3 + acasp3), 0)
    r_prolif <- (
      kgrow_basal +
        kgrow_bcl2 * bcl2_rel^hill_bcl2_proliferation / (khalf_bcl2_proliferation^hill_bcl2_proliferation + bcl2_rel^hill_bcl2_proliferation) +
        kgrow_cmyc * cm^hill_cmyc_proliferation / (khalf_cmyc_proliferation^hill_cmyc_proliferation + cm^hill_cmyc_proliferation)
    ) / (1 + (ted_norm / khalf_tedizolid_proliferation)^hill_tedizolid_proliferation)
    r_death <- kdeath_casp3 * acasp3_frac^hill_casp3_death / (khalf_casp3_death^hill_casp3_death + acasp3_frac^hill_casp3_death)

    d/dt(live_cells) <- (r_prolif - r_death) * live_cells
    d/dt(dead_cells) <- r_death * live_cells

    # -------------------------------------------------------------------------
    # 4. Initial conditions (pre-equilibrated untreated baseline by default)
    # -------------------------------------------------------------------------
    mcl1(0) <- init_mcl1
    bcl2(0) <- init_bcl2
    bim(0) <- init_bim
    bax(0) <- init_bax
    bak(0) <- init_bak
    abax(0) <- init_abax
    abak(0) <- init_abak
    casp3(0) <- init_casp3
    acasp3(0) <- init_acasp3
    mcl1_cleaved(0) <- init_mcl1_cleaved
    mcl1_bim(0) <- init_mcl1_bim
    bcl2_bim(0) <- init_bcl2_bim
    bim_bax(0) <- init_bim_bax
    bim_bak(0) <- init_bim_bak
    mcl1_abax(0) <- init_mcl1_abax
    mcl1_abak(0) <- init_mcl1_abak
    bcl2_abax(0) <- init_bcl2_abax
    bcl2_abak(0) <- init_bcl2_abak
    bcl2_cleaved(0) <- init_bcl2_cleaved
    cmyc(0) <- init_cmyc
    chop(0) <- init_chop
    ven_int(0) <- init_ven_int
    bcl2_ven(0) <- init_bcl2_ven
    ted_int(0) <- init_ted_int
    live_cells(0) <- init_live_cells
    dead_cells(0) <- init_dead_cells

    # -------------------------------------------------------------------------
    # 5. Derived observables (total protein concentrations, viability, relative
    #    live cell count)
    # -------------------------------------------------------------------------
    mcl1_total <- mcl1 + mcl1_cleaved + mcl1_bim + mcl1_abax + mcl1_abak
    bcl2_total <- bcl2 + bcl2_cleaved + bcl2_bim + bcl2_abax + bcl2_abak + bcl2_ven
    bim_total <- bim + mcl1_bim + bcl2_bim + bim_bax + bim_bak
    bax_total <- bax + abax + bim_bax + mcl1_abax + bcl2_abax
    bak_total <- bak + abak + bim_bak + mcl1_abak + bcl2_abak
    ven_int_total <- ven_int + bcl2_ven
    viability <- 100 * live_cells / (live_cells + dead_cells)
    live_cells_rel <- live_cells / init_live_cells
  })
}
