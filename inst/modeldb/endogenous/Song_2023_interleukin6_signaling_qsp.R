Song_2023_interleukin6_signaling_qsp <- function() {
  description <- paste(
    "In vitro (HUVEC, human umbilical vein endothelial cells). QSP.",
    "Intracellular IL-6 classic- and trans-signaling network (Song 2023):",
    "62 mass-action ODEs and 55 reactions. IL-6 binds membrane IL-6R",
    "(classic) or soluble sIL-6R (trans); two ligand-receptor dimers bind two",
    "gp130 to form a shared signaling complex Rcomplex, whose activated form",
    "phosphorylates STAT3 (with SOCS3 negative feedback through a delayed",
    "transcription / translation chain), activates Ras-Raf-MEK-ERK, and",
    "recruits PI3K to drive PIP3-PDK1-Akt phosphorylation. IL-6 and sIL-6R",
    "are constant inputs (zero time derivative); set them with a bolus dose",
    "(nM) into the IL6 and sIL6R states. Deterministic, no IIV or residual",
    "error. Time is in seconds; states are concentrations (nM). Outputs are",
    "total phosphorylated STAT3, Akt (singly + doubly) and ERK (singly +",
    "doubly), free and bound. Defaults are best-fit parameter set 1 of the",
    "12 published best fits.",
    sep = " "
  )
  reference <- paste(
    "Song M, Wang Y, Annex BH, Popel AS.",
    "Experiment-based computational model predicts that IL-6 classic and",
    "trans-signaling exhibit similar potency in inducing downstream",
    "signaling in endothelial cells.",
    "NPJ Syst Biol Appl. 2023;9(1):45.",
    "doi:10.1038/s41540-023-00308-2.",
    sep = " "
  )
  vignette <- "Song_2023_interleukin6_signaling_qsp"
  units <- list(
    time = "s",
    dosing = "nM (IL-6 and sIL-6R medium concentrations, entered as a bolus into a constant state)",
    concentration = "nM"
  )

  # One state per molecular species, named and ordered exactly as the
  # authors' MATLAB file coreFile_IL6 (Supplementary File, y(1) ... y(62)).
  # A colon in the paper's species names (IL-6:IL-6R) is an underscore here.
  compartmentData <- local({
    analyte <- c(
      IL6 = "free IL-6 in the medium (constant input)",
      IL6R = "free membrane IL-6 receptor alpha",
      IL6_IL6R = "IL-6:IL-6R complex",
      gp130 = "free gp130",
      Rcomplex = "signaling complex (IL-6:IL-6R or IL-6:sIL-6R)2:(gp130)2",
      sIL6R = "free soluble IL-6 receptor in the medium (constant input)",
      IL6_sIL6R = "IL-6:sIL-6R complex",
      Rcomplex_a = "activated signaling complex",
      SOCS3 = "SOCS3 protein",
      Rcomplex_a_Ras_GDP = "activated complex:Ras-GDP",
      STAT3 = "unphosphorylated STAT3",
      pSTAT3 = "phosphorylated STAT3 (held with one activated complex)",
      SOCS3mRNA_1 = "SOCS3 mRNA, transcriptional delay stage 1",
      SOCS3mRNA_2 = "SOCS3 mRNA, transcriptional delay stage 2",
      SOCS3mRNA = "mature SOCS3 mRNA",
      SOCS3_1 = "SOCS3 protein, translational delay stage 1",
      SOCS3_2 = "SOCS3 protein, translational delay stage 2",
      Rcomplex_a_pPI3K = "activated complex:phospho-PI3K",
      Ras_GDP = "Ras-GDP",
      Rcomplex_a_pPI3K_PIP2 = "activated complex:phospho-PI3K:PIP2",
      Ras_GTP = "Ras-GTP",
      PI3K = "free PI3K",
      MEK = "unphosphorylated MEK",
      ERK = "unphosphorylated ERK",
      MEKpp = "doubly phosphorylated MEK",
      ERKpp = "doubly phosphorylated ERK",
      MEKpp_ERK = "ppMEK:ERK",
      pERK = "singly phosphorylated ERK",
      pERK_ppMEK = "pERK:ppMEK",
      pMEK = "singly phosphorylated MEK",
      Ptase2 = "MEK phosphatase",
      Ptase3 = "ERK phosphatase",
      ppMEK_Ptase2 = "ppMEK:Ptase2",
      pMEK_Ptase2 = "pMEK:Ptase2",
      ppERK_Ptase3 = "ppERK:Ptase3",
      pERK_Ptase3 = "pERK:Ptase3",
      aRas_GTP = "Ras-GTP released after Raf activation",
      Raf = "inactive Raf",
      Raf_Ras_GTP = "Raf:Ras-GTP",
      aRaf = "active Raf",
      Ptase1 = "Raf phosphatase",
      aRaf_Ptase1 = "active Raf:Ptase1",
      MEK_aRaf = "MEK:active Raf",
      pMEK_aRaf = "pMEK:active Raf",
      PIP3 = "free PIP3",
      PTEN = "free PTEN",
      PIP3_PTEN = "PIP3:PTEN",
      Akt = "unphosphorylated Akt",
      PIP3_Akt = "PIP3:Akt",
      PDK1 = "free PDK1",
      PIP3_Akt_PDK1 = "PIP3:Akt:PDK1",
      pAkt = "singly phosphorylated Akt",
      PIP3_PDK1 = "PIP3:PDK1",
      PIP3_pAkt = "PIP3:pAkt",
      PIP3_pAkt_PDK1 = "PIP3:pAkt:PDK1",
      ppAkt = "doubly phosphorylated Akt",
      PP2A = "active PP2A",
      ppAkt_PP2A = "ppAkt:PP2A",
      pAkt_PP2A = "pAkt:PP2A",
      PP2Aoff = "inactive PP2A",
      ppAkt_PP2Aoff = "ppAkt:inactive PP2A",
      PIP2 = "free PIP2"
    )
    Map(
      list,
      analyte = as.list(analyte),
      units = "nM",
      # In vitro cell culture: IL6 and sIL6R are medium concentrations, the
      # rest are intracellular or membrane species of the cultured HUVEC.
      specimen = "not applicable",
      verified = TRUE
    )
  })
  paper_specific_compartments <- names(compartmentData)
  paper_specific_parameters <- c(
    "erk_0",
    "il6r_0",
    "k_1pi3k",
    "k_a_raf_ras_gtp",
    "k_aakt",
    "k_aerkmek",
    "k_amekraf",
    "k_apdk1",
    "k_apip2",
    "k_app2a",
    "k_app2aoff",
    "k_apten",
    "k_dp_raf",
    "k_dperkp",
    "k_dperkpp",
    "k_dpmek_p",
    "k_dpmek_pp",
    "k_f_akt_p",
    "k_f_akt_p_pp2a",
    "k_fpip2",
    "k_fpip3",
    "k_fpip3pdk1",
    "k_fpp2a",
    "k_dephosphorylation_raf",
    "k_dephosphorylation_mek",
    "k_dephosphorylation_erk",
    "ked_erkmekpp",
    "ked_erkpmekpp",
    "ked_mekraf",
    "ked_mekraf2",
    "k_release_ras_gtp",
    "k_Rcomplex_Rcomplex_a",
    "k_Rcomplex_a_Rcomplex",
    "k_phosphorylation_stat3",
    "k_dephosphorylation_stat3",
    "pakt_basal",
    "pdelay1",
    "pdelay2",
    "pdk1_0",
    "perk_basal",
    "pip2_0",
    "pp2a_0",
    "pp2aoff_0",
    "ptase1_0",
    "ptase2_0",
    "ptase3_0",
    "pten_0",
    "ras_gdp_0",
    "ratio4",
    "stat3_0"
  )

  # IL-6 and sIL-6R are constant inputs: a bolus (nM) sets their level.
  dosing <- c("IL6", "sIL6R")

  covariateData <- list()

  population <- list(
    species = "in vitro (HUVEC)",
    n_subjects = NA_integer_,
    n_studies = 2,
    disease_state = paste(
      "Human umbilical vein endothelial cells stimulated in culture with",
      "IL-6 alone (classic signaling) or IL-6 plus soluble IL-6R",
      "(trans-signaling). No subjects."
    ),
    dose_range = paste(
      "Training: 0-50 ng/mL IL-6 alone or with 100 ng/mL sIL-6R",
      "(Zegeye 2018); validation: 10 ng/mL IL-6 alone or with 10 ng/mL",
      "sIL-6R (Lindkvist 2019); predictions in the paper use 0-5 nM IL-6 and",
      "0-100 nM sIL-6R."
    ),
    notes = paste(
      "Calibrated by particle swarm optimisation to digitised relative",
      "western-blot time courses (pSTAT3, ppAkt, pERK; 0-240 min) and",
      "15-min pSTAT3 dose responses. 28 influential and identifiable",
      "variables (13 initial concentrations, 15 rate constants) were",
      "estimated; the 12 best fits (Supplementary Table 6) are all used for",
      "the paper's predictions. The remaining parameters come from Reeh 2019",
      "(IL-6/STAT3 module, HepG2), Singh 2006 (Ras activation) and",
      "Song and Finley 2020 (VEGF/FGF-driven ERK and Akt modules, endothelial",
      "cells).",
      sep = " "
    )
  )

  ini({
    # Kinetic constants in 1/s, 1/(nM s) or 1/(nM^3 s) as listed in
    # Supplementary Table 3. Values not refitted by Song 2023 are fixed();
    # the 28 PSO-estimated variables are set to best-fit set 1 of
    # Supplementary Table 6 (lowest weighted error, 26.53).

    # --- IL-6 / receptor / gp130 binding (Reeh 2019) ---
    kon_il6_il6r <- fixed(0.125416666666667); label("IL-6 + IL-6R association, R1 (1/(nM*s))") # Supp Table 3 row 1
    koff_il6_il6r <- 57.5841862440543; label("IL-6:IL-6R dissociation, R1 (1/s)") # Supp Table 6 set 1 'p2cl'
    kon_il6_il6r_gp130 <- fixed(0.0841666666666667); label("2 IL-6:IL-6R + 2 gp130 association, R2 (1/(nM^3*s))") # Supp Table 3 row 3
    koff_il6_il6r_gp130 <- fixed(0.004175); label("Rcomplex dissociation to IL-6:IL-6R, R2 (1/s)") # Supp Table 3 row 4
    kon_il6_sil6r <- fixed(0.125416666666667); label("IL-6 + sIL-6R association, R3 (1/(nM*s))") # Supp Table 3 row 5
    koff_il6_sil6r <- fixed(2.25002083333333); label("IL-6:sIL-6R dissociation, R3 (1/s)") # Supp Table 3 row 6
    kon_il6_sil6r_gp130 <- fixed(0.005275); label("2 IL-6:sIL-6R + 2 gp130 association, R4 (1/(nM^3*s))") # Supp Table 3 row 7
    koff_il6_sil6r_gp130 <- fixed(9.15833333333333e-5); label("Rcomplex dissociation to IL-6:sIL-6R, R4 (1/s)") # Supp Table 3 row 8

    # --- Rcomplex activation, STAT3, SOCS3 feedback (Reeh 2019) ---
    k_Rcomplex_Rcomplex_a <- fixed(0.041675); label("Rcomplex activation, R48 (1/s)") # Supp Table 3 row 9
    slope_inhibition_socs3 <- 4051.05998554777; label("SOCS3 inhibition of Rcomplex activation, R48 (1/nM)") # Supp Table 6 set 1 'p13'
    k_Rcomplex_a_Rcomplex <- 0.0159282770878098; label("Rcomplex deactivation, R49 (1/s)") # Supp Table 6 set 1 'p6'
    k_phosphorylation_stat3 <- fixed(0.0445833333333333); label("STAT3 phosphorylation, R50 (1/(nM*s))") # Supp Table 3 row 12
    k_dephosphorylation_stat3 <- 0.000394668883019857; label("pSTAT3 dephosphorylation, R50 (1/s)") # Supp Table 6 set 1 'p8'
    ksyn_socs3_mrna <- 0.731229606852497; label("SOCS3 transcription, R5 (1/(nM^3*s))") # Supp Table 6 set 1 'p9'
    kdeg_socs3_mrna <- fixed(0.126666666666667); label("SOCS3 mRNA degradation, R8 (1/s)") # Supp Table 3 row 15
    ksyn_socs3 <- 0.00206289607661848; label("SOCS3 translation, R9 (1/s)") # Supp Table 6 set 1 'p11'
    pdelay1 <- fixed(0.00283333333333333); label("Transcriptional delay rate, R6-R7 (1/s)") # Supp Table 3 row 17
    pdelay2 <- fixed(0.00316666666666667); label("Translational delay rate, R10-R11 (1/s)") # Supp Table 3 row 18
    kdeg_socs3 <- 0.996212917620227; label("SOCS3 protein degradation, R12 (1/s)") # Supp Table 6 set 1 'p12'

    # --- Ras activation by the activated complex (Singh 2006) ---
    kon_rcomplex_ras_gdp <- 1.28285315303545e-05; label("Activated complex + Ras-GDP association, R51 (1/(nM*s))") # Supp Table 6 set 1 'kf35'
    koff_rcomplex_ras_gdp <- fixed(1.3); label("Activated complex:Ras-GDP dissociation, R51 (1/s)") # Supp Table 3 row 21
    k_release_ras_gtp <- fixed(0.5); label("Ras-GTP formation, R52 (1/s)") # Supp Table 3 row 22
    kon_rcomplex_ras_gtp <- fixed(1e-4); label("Ras-GTP reverse reaction, R52 (1/(nM*s))") # Supp Table 3 row 23

    # --- Raf / MEK / ERK module (Song and Finley 2020) ---
    k_a_raf_ras_gtp <- fixed(0.000999); label("Raf + Ras-GTP association, R13 (1/(nM*s))") # Supp Table 3 row 24
    kd_aRafRasGTP <- fixed(0.0053); label("Raf:Ras-GTP dissociation, R13 (1/s)") # Supp Table 3 row 25
    kd_RafRasGTP <- fixed(1); label("Raf activation, R14 (1/s)") # Supp Table 3 row 26
    kd_rRafRasGTP <- fixed(0.000698); label("Raf reverse activation, R14 (1/(nM*s))") # Supp Table 3 row 27
    k_dp_raf <- 1.93034075857076e-05; label("Active Raf + Ptase1 association, R15; Supp Table 3 prints s-1 for this bimolecular constant (1/(nM*s))") # Supp Table 6 set 1 'k_dpRaf'
    kd_dpRaf <- fixed(0.2); label("Active Raf:Ptase1 dissociation, R15 (1/s)") # Supp Table 3 row 29
    k_dephosphorylation_raf <- fixed(1); label("Active Raf deactivation, R16 (1/s)") # Supp Table 3 row 30
    k_amekraf <- 0.0368859388069379; label("MEK or pMEK + active Raf association, R17/R19 (1/(nM*s))") # Supp Table 6 set 1 'k_aMEKRaf'
    kd_aMEKRaf <- fixed(0.183); label("MEK:active Raf dissociation, R17/R19 (1/s)") # Supp Table 3 row 32
    ked_mekraf <- fixed(35); label("MEK phosphorylation, R18 (1/s)") # Supp Table 3 row 33
    ked_mekraf2 <- fixed(0.29); label("pMEK phosphorylation, R20 (1/s)") # Supp Table 3 row 34
    k_dpmek_pp <- fixed(0.143); label("ppMEK + Ptase2 association, R21 (1/(nM*s))") # Supp Table 3 row 35
    kd_dpMEK_pp <- fixed(0.383); label("ppMEK:Ptase2 dissociation, R21 (1/s)") # Supp Table 3 row 36
    k_dephosphorylation_mek <- fixed(0.0058); label("ppMEK / pMEK dephosphorylation, R22/R24 (1/s)") # Supp Table 3 row 37
    k_dpmek_p <- fixed(0.0025); label("pMEK + Ptase2 association, R23 (1/(nM*s))") # Supp Table 3 row 38
    kd_dpMEK_p <- fixed(0.05); label("pMEK:Ptase2 dissociation, R23 (1/s)") # Supp Table 3 row 39
    k_aerkmek <- 2.70464874062787e-07; label("ERK or pERK + ppMEK association, R25/R27 (1/(nM*s))") # Supp Table 6 set 1 'k_aERKMEK'
    kd_aERKMEK <- fixed(0.00335); label("ERK:ppMEK dissociation, R25/R27 (1/s)") # Supp Table 3 row 41
    ked_erkmekpp <- fixed(160); label("ERK phosphorylation, R26 (1/s)") # Supp Table 3 row 42
    ked_erkpmekpp <- fixed(0.57); label("pERK phosphorylation, R28 (1/s)") # Supp Table 3 row 43
    k_dperkpp <- fixed(0.00825); label("ppERK + Ptase3 association, R29 (1/(nM*s))") # Supp Table 3 row 44
    kd_dpERKpp <- fixed(5.76); label("ppERK:Ptase3 dissociation, R29 (1/s)") # Supp Table 3 row 45
    k_dephosphorylation_erk <- 0.00204137788213056; label("ppERK / pERK dephosphorylation, R30/R32 (1/s)") # Supp Table 6 set 1 'ked3'
    k_dperkp <- 0.00125899471651097; label("pERK + Ptase3 association, R31 (1/(nM*s))") # Supp Table 6 set 1 'k_dpERKp'
    kd_dpERKp <- fixed(5); label("pERK:Ptase3 dissociation, R31 (1/s)") # Supp Table 3 row 48

    # --- PI3K / PIP3 / Akt module (Song and Finley 2020) ---
    k_1pi3k <- fixed(0.0869102316992972); label("Activated complex + PI3K association, R53 (1/(nM*s))") # Supp Table 3 row 49
    kd_1PI3K <- fixed(0.2); label("Activated complex:pPI3K dissociation, R53 (1/s)") # Supp Table 3 row 50
    k_apip2 <- 0.0153105117568594; label("Complex:pPI3K + PIP2 association, R54 (1/(nM*s))") # Supp Table 6 set 1 'k_aPIP2'
    kd_aPIP2 <- fixed(0.1); label("Complex:pPI3K:PIP2 dissociation, R54 (1/s)") # Supp Table 3 row 52
    k_fpip3 <- fixed(0.2); label("PIP3 formation, R55 (1/s)") # Supp Table 3 row 53
    k_apten <- fixed(0.00301); label("PIP3 + PTEN association, R33 (1/(nM*s))") # Supp Table 3 row 54
    kd_aPTEN <- fixed(0.1); label("PIP3:PTEN dissociation, R33 (1/s)") # Supp Table 3 row 55
    k_fpip2 <- fixed(0.1); label("PIP3 dephosphorylation to PIP2, R34 (1/s)") # Supp Table 3 row 56
    k_aakt <- 0.0113405031167602; label("PIP3 + Akt or pAkt association, R35/R39 (1/(nM*s))") # Supp Table 6 set 1 'k_aAkt'
    kd_aAkt <- fixed(0.1); label("PIP3:Akt dissociation, R35/R39 (1/s)") # Supp Table 3 row 58
    k_apdk1 <- fixed(0.0403); label("PIP3:Akt + PDK1 association, R36/R40 (1/(nM*s))") # Supp Table 3 row 59
    kd_aPDK1 <- fixed(0.1); label("PIP3:Akt:PDK1 dissociation, R36/R40 (1/s)") # Supp Table 3 row 60
    k_f_akt_p <- fixed(1); label("Akt / pAkt phosphorylation, R37/R41 (1/s)") # Supp Table 3 row 61
    k_fpip3pdk1 <- fixed(0.2); label("PIP3:PDK1 dissociation, R38 (1/s)") # Supp Table 3 row 62
    k_app2a <- fixed(0.00102); label("ppAkt / pAkt + PP2A association, R42/R44 (1/(nM*s))") # Supp Table 3 row 63
    kd_aPP2A <- fixed(0.1); label("ppAkt / pAkt:PP2A dissociation, R42/R44 (1/s)") # Supp Table 3 row 64
    k_f_akt_p_pp2a <- fixed(1.5); label("ppAkt / pAkt dephosphorylation, R43/R45 (1/s)") # Supp Table 3 row 65
    k_app2aoff <- fixed(5e-6); label("ppAkt + inactive PP2A association, R46 (1/(nM*s))") # Supp Table 3 row 66
    kd_aPP2Aoff <- fixed(0.5); label("ppAkt:inactive PP2A dissociation, R46 (1/s)") # Supp Table 3 row 67
    k_fpp2a <- fixed(0.1); label("PP2A activation, R47 (1/s)") # Supp Table 3 row 68

    # --- Initial concentrations (nM); all other species start at zero ---
    il6r_0 <- 6.26617127778756; label("Initial membrane IL-6R (nM)") # Supp Table 6 set 1 'IL6R'
    ratio4 <- fixed(26.0032777777778); label("gp130 / IL-6R initial ratio (unitless)") # Supp Table 2: gp130 46.8059 nM / IL6R 1.8 nM; Methods text '0.04 nM / 0.0015 nM = 26'
    stat3_0 <- 6.52237653216042; label("Initial STAT3 (nM)") # Supp Table 6 set 1 'STAT3'
    ras_gdp_0 <- 79.5020313396527; label("Initial Ras-GDP (nM)") # Supp Table 6 set 1 'Ras_GDP'
    pi3k_0 <- 0.000356470722231326; label("Initial PI3K (nM)") # Supp Table 6 set 1 'PI3K'
    mek_0 <- 1.11546332021829; label("Initial MEK (nM)") # Supp Table 6 set 1 'MEK'
    erk_0 <- 137536.4969627; label("Initial ERK (nM)") # Supp Table 6 set 1 'ERK'
    ptase2_0 <- fixed(370); label("Initial Ptase2 (nM)") # Supp Table 2 'Ptase2'
    ptase3_0 <- fixed(1660); label("Initial Ptase3 (nM)") # Supp Table 2 'Ptase3'
    raf_0 <- fixed(66.4); label("Initial Raf (nM)") # Supp Table 2 'Raf'
    ptase1_0 <- fixed(66.4); label("Initial Ptase1 (nM)") # Supp Table 2 'Ptase1'
    pten_0 <- 69.7113516361853; label("Initial PTEN (nM)") # Supp Table 6 set 1 'PTEN'
    akt_0 <- 3999.63830108704; label("Initial Akt (nM)") # Supp Table 6 set 1 'Akt'
    pdk1_0 <- fixed(1580); label("Initial PDK1 (nM)") # Supp Table 2 'PDK1'
    pp2a_0 <- 15.3646922117012; label("Initial active PP2A (nM)") # Supp Table 6 set 1 'PP2A'
    pp2aoff_0 <- 0.0185679266229879; label("Initial inactive PP2A (nM)") # Supp Table 6 set 1 'PP2Aoff'
    pip2_0 <- 89.7951994951729; label("Initial PIP2 (nM)") # Supp Table 6 set 1 'PIP2'
    pakt_basal <- 2.25968045047155e-06; label("Basal (initial) singly phosphorylated Akt (nM)") # Supp Table 6 set 1 'pAkt_basal'
    perk_basal <- 0.00095376843303591; label("Basal (initial) singly phosphorylated ERK (nM)") # Supp Table 6 set 1 'pERK_basal'
  })
  model({
    # Initial conditions (Supplementary Table 2). gp130 is tied to the
    # membrane receptor through ratio4 (Methods, 'Model construction').
    IL6R(0) <- il6r_0
    gp130(0) <- ratio4 * il6r_0
    STAT3(0) <- stat3_0
    Ras_GDP(0) <- ras_gdp_0
    PI3K(0) <- pi3k_0
    MEK(0) <- mek_0
    ERK(0) <- erk_0
    Ptase2(0) <- ptase2_0
    Ptase3(0) <- ptase3_0
    Raf(0) <- raf_0
    Ptase1(0) <- ptase1_0
    PTEN(0) <- pten_0
    Akt(0) <- akt_0
    PDK1(0) <- pdk1_0
    PP2A(0) <- pp2a_0
    PP2Aoff(0) <- pp2aoff_0
    PIP2(0) <- pip2_0
    pAkt(0) <- pakt_basal
    pERK(0) <- perk_basal

    # Reaction rates R1-R55 (Supplementary Table 1; coreFile_IL6)
    R1 <- kon_il6_il6r * IL6 * IL6R - koff_il6_il6r * IL6_IL6R
    R2 <- kon_il6_il6r_gp130 * IL6_IL6R^2 * gp130^2 - koff_il6_il6r_gp130 * Rcomplex
    R3 <- kon_il6_sil6r * IL6 * sIL6R - koff_il6_sil6r * IL6_sIL6R
    R4 <- kon_il6_sil6r_gp130 * IL6_sIL6R^2 * gp130^2 - koff_il6_sil6r_gp130 * Rcomplex
    R5 <- ksyn_socs3_mrna * pSTAT3^2 * (1 + pSTAT3)
    R6 <- pdelay1 * SOCS3mRNA_1
    R7 <- pdelay1 * SOCS3mRNA_2
    R8 <- kdeg_socs3_mrna * SOCS3mRNA
    R9 <- ksyn_socs3 * SOCS3mRNA
    R10 <- pdelay2 * SOCS3_1
    R11 <- pdelay2 * SOCS3_2
    R12 <- kdeg_socs3 * SOCS3
    R13 <- k_a_raf_ras_gtp * Raf * Ras_GTP - kd_aRafRasGTP * Raf_Ras_GTP
    R14 <- kd_RafRasGTP * Raf_Ras_GTP - kd_rRafRasGTP * aRaf * aRas_GTP
    R15 <- k_dp_raf * aRaf * Ptase1 - kd_dpRaf * aRaf_Ptase1
    R16 <- k_dephosphorylation_raf * aRaf_Ptase1
    R17 <- k_amekraf * MEK * aRaf - kd_aMEKRaf * MEK_aRaf
    R18 <- ked_mekraf * MEK_aRaf
    R19 <- k_amekraf * pMEK * aRaf - kd_aMEKRaf * pMEK_aRaf
    R20 <- ked_mekraf2 * pMEK_aRaf
    R21 <- k_dpmek_pp * MEKpp * Ptase2 - kd_dpMEK_pp * ppMEK_Ptase2
    R22 <- k_dephosphorylation_mek * ppMEK_Ptase2
    R23 <- k_dpmek_p * pMEK * Ptase2 - kd_dpMEK_p * pMEK_Ptase2
    R24 <- k_dephosphorylation_mek * pMEK_Ptase2
    R25 <- k_aerkmek * MEKpp * ERK - kd_aERKMEK * MEKpp_ERK
    R26 <- ked_erkmekpp * MEKpp_ERK
    R27 <- k_aerkmek * pERK * MEKpp - kd_aERKMEK * pERK_ppMEK
    R28 <- ked_erkpmekpp * pERK_ppMEK
    R29 <- k_dperkpp * ERKpp * Ptase3 - kd_dpERKpp * ppERK_Ptase3
    R30 <- k_dephosphorylation_erk * ppERK_Ptase3
    R31 <- k_dperkp * pERK * Ptase3 - kd_dpERKp * pERK_Ptase3
    R32 <- k_dephosphorylation_erk * pERK_Ptase3
    R33 <- k_apten * PIP3 * PTEN - kd_aPTEN * PIP3_PTEN
    R34 <- k_fpip2 * PIP3_PTEN
    R35 <- k_aakt * PIP3 * Akt - kd_aAkt * PIP3_Akt
    R36 <- k_apdk1 * PIP3_Akt * PDK1 - kd_aPDK1 * PIP3_Akt_PDK1
    R37 <- k_f_akt_p * PIP3_Akt_PDK1
    R38 <- k_fpip3pdk1 * PIP3_PDK1
    R39 <- k_aakt * PIP3 * pAkt - kd_aAkt * PIP3_pAkt
    R40 <- k_apdk1 * PIP3_pAkt * PDK1 - kd_aPDK1 * PIP3_pAkt_PDK1
    R41 <- k_f_akt_p * PIP3_pAkt_PDK1
    R42 <- k_app2a * ppAkt * PP2A - kd_aPP2A * ppAkt_PP2A
    R43 <- k_f_akt_p_pp2a * ppAkt_PP2A
    R44 <- k_app2a * pAkt * PP2A - kd_aPP2A * pAkt_PP2A
    R45 <- k_f_akt_p_pp2a * pAkt_PP2A
    R46 <- k_app2aoff * ppAkt * PP2Aoff - kd_aPP2Aoff * ppAkt_PP2Aoff
    R47 <- k_fpp2a * ppAkt_PP2Aoff
    R48 <- k_Rcomplex_Rcomplex_a * Rcomplex / (1 + slope_inhibition_socs3 * SOCS3)
    R49 <- k_Rcomplex_a_Rcomplex * Rcomplex_a
    R50 <- k_phosphorylation_stat3 * Rcomplex_a * STAT3 - k_dephosphorylation_stat3 * pSTAT3
    R51 <- kon_rcomplex_ras_gdp * Rcomplex_a * Ras_GDP - koff_rcomplex_ras_gdp * Rcomplex_a_Ras_GDP
    R52 <- k_release_ras_gtp * Rcomplex_a_Ras_GDP - kon_rcomplex_ras_gtp * Rcomplex_a * Ras_GTP
    R53 <- k_1pi3k * Rcomplex_a * PI3K - kd_1PI3K * Rcomplex_a_pPI3K
    R54 <- k_apip2 * Rcomplex_a_pPI3K * PIP2 - kd_aPIP2 * Rcomplex_a_pPI3K_PIP2
    R55 <- k_fpip3 * Rcomplex_a_pPI3K_PIP2

    # Species balances, in the order of coreFile_IL6 dsdt(1) ... dsdt(62)
    d/dt(IL6) <- 0
    d/dt(IL6R) <- -R1
    d/dt(IL6_IL6R) <- R1 - 2 * R2
    d/dt(gp130) <- -2 * R2 - 2 * R4
    d/dt(Rcomplex) <- R2 + R4 - R48 + R49
    d/dt(sIL6R) <- 0
    d/dt(IL6_sIL6R) <- R3 - 2 * R4
    d/dt(Rcomplex_a) <- R48 - R49 - R51 + R52 - R50 - R53
    d/dt(SOCS3) <- R11 - R12
    d/dt(Rcomplex_a_Ras_GDP) <- R51 - R52
    d/dt(STAT3) <- -R50
    d/dt(pSTAT3) <- R50
    d/dt(SOCS3mRNA_1) <- R5 - R6
    d/dt(SOCS3mRNA_2) <- R6 - R7
    d/dt(SOCS3mRNA) <- R7 - R8
    d/dt(SOCS3_1) <- R9 - R10
    d/dt(SOCS3_2) <- R10 - R11
    d/dt(Rcomplex_a_pPI3K) <- R53 - R54 + R55
    d/dt(Ras_GDP) <- -R51
    d/dt(Rcomplex_a_pPI3K_PIP2) <- R54 - R55
    d/dt(Ras_GTP) <- R52 - R13
    d/dt(PI3K) <- -R53
    d/dt(MEK) <- -R17 + R24
    d/dt(ERK) <- -R25 + R32
    d/dt(MEKpp) <- R20 - R21 - R25 + R26 - R27 + R28
    d/dt(ERKpp) <- R28 - R29
    d/dt(MEKpp_ERK) <- R25 - R26
    d/dt(pERK) <- R26 - R27 + R30 - R31
    d/dt(pERK_ppMEK) <- R27 - R28
    d/dt(pMEK) <- R18 - R19 + R22 - R23
    d/dt(Ptase2) <- -R21 + R22 - R23 + R24
    d/dt(Ptase3) <- -R29 + R30 - R31 + R32
    d/dt(ppMEK_Ptase2) <- R21 - R22
    d/dt(pMEK_Ptase2) <- R23 - R24
    d/dt(ppERK_Ptase3) <- R29 - R30
    d/dt(pERK_Ptase3) <- R31 - R32
    d/dt(aRas_GTP) <- R14
    d/dt(Raf) <- -R13 + R16
    d/dt(Raf_Ras_GTP) <- R13 - R14
    d/dt(aRaf) <- R14 - R15 - R17 + R18 - R19 + R20
    d/dt(Ptase1) <- -R15 + R16
    d/dt(aRaf_Ptase1) <- R15 - R16
    d/dt(MEK_aRaf) <- R17 - R18
    d/dt(pMEK_aRaf) <- R19 - R20
    d/dt(PIP3) <- R55 - R33 - R35 + R38 - R39
    d/dt(PTEN) <- -R33 + R34
    d/dt(PIP3_PTEN) <- R33 - R34
    d/dt(Akt) <- -R35 + R45
    d/dt(PIP3_Akt) <- R35 - R36
    d/dt(PDK1) <- -R36 + R38 - R40
    d/dt(PIP3_Akt_PDK1) <- R36 - R37
    d/dt(pAkt) <- R37 - R39 + R43 - R44
    d/dt(PIP3_PDK1) <- R37 - R38 + R41
    d/dt(PIP3_pAkt) <- R39 - R40
    d/dt(PIP3_pAkt_PDK1) <- R40 - R41
    d/dt(ppAkt) <- R41 - R42 - R46 + R47
    d/dt(PP2A) <- -R42 + R43 - R44 + R45 + R47
    d/dt(ppAkt_PP2A) <- R42 - R43
    d/dt(pAkt_PP2A) <- R44 - R45
    d/dt(PP2Aoff) <- -R46
    d/dt(ppAkt_PP2Aoff) <- R46 - R47
    d/dt(PIP2) <- -R54 + R34

    # Outputs (Methods, 'Parameterization'): all free and bound forms.
    # pSTAT3 is singly phosphorylated STAT3; ppAkt is doubly phosphorylated
    # Akt (the form compared to the anti-pAkt-Ser473 blots); pAkt_total and
    # pERK_total add the singly and doubly phosphorylated forms.
    pSTAT3_total <- pSTAT3
    ppAkt_total <- ppAkt + ppAkt_PP2A + ppAkt_PP2Aoff
    pAkt_total <- pAkt + PIP3_pAkt + PIP3_pAkt_PDK1 + pAkt_PP2A + ppAkt_total
    pERK_total <- pERK + pERK_ppMEK + pERK_Ptase3 + ERKpp + ppERK_Ptase3
  })
}
