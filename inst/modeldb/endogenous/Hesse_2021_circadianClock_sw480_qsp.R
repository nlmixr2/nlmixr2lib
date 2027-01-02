Hesse_2021_circadianClock_sw480_qsp <- function() {
  description <- paste(
    "QSP. In vitro (SW480 human primary colorectal adenocarcinoma cell",
    "line). Hesse 2021 quantitative mammalian core circadian clock: an",
    "18-ODE transcription-translation network (Relogio 2011 structure with",
    "a lumped PER pool, an explicit Clock gene and cytoplasm/nucleus volume",
    "scaling of nuclear transport) for Per, Cry, Rev-Erb, Ror, Bmal and",
    "Clock mRNA and their cytoplasmic, nuclear and complexed proteins, all",
    "in nmol/L. Fitted to RT-qPCR (PER2, REV-ERBA, BMAL1; control and",
    "shBMAL1), microarray and RNA-seq mRNA time series after medium-change",
    "synchronisation. Autonomous limit cycle of period 22.2 h; no drug",
    "input, no IIV and no residual error. Ror mRNA sits about 27-fold",
    "below the published curve (see the vignette).",
    sep = " "
  )
  reference <- paste(
    "Hesse J, Martinelli J, Aboumanify O, Ballesta A, Relogio A (2021).",
    "A mathematical model of the circadian clock and drug pharmacology to",
    "optimize irinotecan administration timing in colorectal cancer.",
    "Comput Struct Biotechnol J 19:5170-5183.",
    "doi:10.1016/j.csbj.2021.08.051. PMID: 34630937. PMCID: PMC8477139.",
    "Equations: Supplementary Information Eqs. 1.1-1.18 (aggregated",
    "proteins Eqs. 1.19-1.24); parameters: Supplementary Table 2, column",
    "'SW480'.",
    sep = " "
  )
  vignette <- "Hesse_2021_circadianClock_qsp"

  # Every state is a species of the published clock network; none maps
  # onto a canonical PK compartment role. Names spell out Supplementary
  # Table 1 (x = nuclear, y = mRNA, z = cytoplasmic).
  paper_specific_compartments <- c(
    "clock_bmal_cyt",
    "clock_bmal_nuc",
    "clock_cyt",
    "reverb_mrna",
    "ror_mrna",
    "reverb_cyt",
    "ror_cyt",
    "reverb_nuc",
    "ror_nuc",
    "clock_mrna",
    "bmal_mrna",
    "bmal_cyt",
    "per_mrna",
    "cry_mrna",
    "cry_cyt",
    "per_cyt",
    "per_cry_cyt",
    "per_cry_nuc"
  )
  # Rate constants, transcription constants and Hill coefficients of this
  # network's own reactions (Supplementary Table 2 symbols in ini()).
  paper_specific_parameters <- c(
    "fold_bmal",
    "fold_clock",
    "fold_cry",
    "fold_per",
    "fold_reverb",
    "fold_ror",
    "hill_act",
    "hill_act_cry",
    "hill_inh",
    "hill_inh_cry",
    "hill_inh_cry_reverb",
    "kact_bmal",
    "kact_clock",
    "kact_cry",
    "kact_per",
    "kact_reverb",
    "kact_ror",
    "kdeg_bmal_cyt",
    "kdeg_bmal_mrna",
    "kdeg_clock_bmal_nuc",
    "kdeg_clock_cyt",
    "kdeg_clock_mrna",
    "kdeg_cry_cyt",
    "kdeg_cry_mrna",
    "kdeg_per_cry_nuc",
    "kdeg_per_cyt",
    "kdeg_per_mrna",
    "kdeg_reverb_cyt",
    "kdeg_reverb_mrna",
    "kdeg_reverb_nuc",
    "kdeg_ror_cyt",
    "kdeg_ror_mrna",
    "kdeg_ror_nuc",
    "kexp_clock_bmal",
    "kexp_per_cry",
    "kimp_clock_bmal",
    "kimp_per_cry",
    "kimp_reverb",
    "kimp_ror",
    "kinh_bmal",
    "kinh_clock",
    "kinh_cry",
    "kinh_cry_reverb",
    "kinh_per",
    "kinh_reverb",
    "kinh_ror",
    "koff_clock_bmal",
    "koff_per_cry",
    "kon_clock_bmal",
    "kon_per_cry",
    "ktl_bmal",
    "ktl_clock",
    "ktl_cry",
    "ktl_per",
    "ktl_reverb",
    "vfrac_cyt",
    "vfrac_nuc",
    "vmax_bmal",
    "vmax_clock",
    "vmax_cry",
    "vmax_per",
    "vmax_reverb",
    "vmax_ror"
  )

  units <- list(
    time = "h",
    dosing = "not applicable (no doses; autonomous oscillator)",
    concentration = paste(
      "nmol/L for every state, mRNA and protein alike (the paper plots",
      "mRNA in pmol/L and protein in nmol/L)"
    )
  )

  compartmentData <- list(
    clock_bmal_cyt = list(
      analyte = "cytoplasmic CLOCK/BMAL complex (z9)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    clock_bmal_nuc = list(
      analyte = "nuclear CLOCK/BMAL complex (x1)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    clock_cyt = list(
      analyte = "cytoplasmic CLOCK protein (z5)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    reverb_mrna = list(
      analyte = "Rev-Erb mRNA (y3)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    ror_mrna = list(
      analyte = "Ror mRNA (y4)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    reverb_cyt = list(
      analyte = "cytoplasmic REV-ERB protein (z6)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    ror_cyt = list(
      analyte = "cytoplasmic ROR protein (z7)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    reverb_nuc = list(
      analyte = "nuclear REV-ERB protein (x5)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    ror_nuc = list(
      analyte = "nuclear ROR protein (x6)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    clock_mrna = list(
      analyte = "Clock mRNA (y6)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    bmal_mrna = list(
      analyte = "Bmal mRNA (y5)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    bmal_cyt = list(
      analyte = "cytoplasmic BMAL protein (z8)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    per_mrna = list(
      analyte = "Per mRNA (y1)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    cry_mrna = list(
      analyte = "Cry mRNA (y2)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    cry_cyt = list(
      analyte = "cytoplasmic CRY protein (z1)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    per_cyt = list(
      analyte = "cytoplasmic PER protein, phosphorylated and unphosphorylated (z2)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    per_cry_cyt = list(
      analyte = "cytoplasmic PER/CRY complex, phosphorylated and unphosphorylated (z4)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    ),
    per_cry_nuc = list(
      analyte = "nuclear PER/CRY complex, phosphorylated and unphosphorylated (x2)",
      units = "nmol/L",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (SW480 human colorectal adenocarcinoma cell line)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "SW480 cells, derived from the primary colon adenocarcinoma (Dukes' B) of a 51-year-old man, synchronised by medium change.",
    dose_range = "No drug; the core-clock model has no input.",
    notes = "Calibrated to RT-qPCR time courses of PER2, REV-ERBA and BMAL1 (9-54 h after synchronisation, 3-h sampling, n = 3) in control and shBMAL1 cells (the shBMAL1 fit differs only in Bmal basal transcription and is not packaged), microarray Cry, Ror and Clock (El-Athman 2018) and RNA-seq mean levels (El-Athman 2019)."
  )

  ini({
    # Supplementary Table 2, column 'SW480'. Values were estimated by
    # CMA-ES least squares with no uncertainty reported; fold_bmal (i = 12
    # in every dataset, absent from the Supplementary Fig. 1 Sobol list)
    # and the volume fractions are fixed. Table 2 prints the complex
    # formation rates in nmol/L/h; the mass-action terms of Eqs. 1.1,
    # 1.3, 1.12 and 1.15-1.17 require L/(nmol*h).
    kdeg_clock_bmal_nuc <- 0.1017; label("Degradation rate of nuclear CLOCK/BMAL (1/h)") # Supp Table 2 dx1 'CLOCK/BMAL_N^tot' SW480 = 0.1017
    kdeg_per_cry_nuc <- 0.7392; label("Degradation rate of nuclear PER/CRY (1/h)") # Supp Table 2 dx2 'PER/CRY_N^tot' SW480 = 0.7392
    kdeg_reverb_nuc <- 2.4484; label("Degradation rate of nuclear REV-ERB (1/h)") # Supp Table 2 dx5 'REV-ERB_N' SW480 = 2.4484
    kdeg_ror_nuc <- 0.6792; label("Degradation rate of nuclear ROR (1/h)") # Supp Table 2 dx6 'ROR_N' SW480 = 0.6792
    kdeg_per_mrna <- 0.2913; label("Degradation rate of Per mRNA (1/h)") # Supp Table 2 dy1 'Per' SW480 = 0.2913
    kdeg_cry_mrna <- 0.134; label("Degradation rate of Cry mRNA (1/h)") # Supp Table 2 dy2 'Cry' SW480 = 0.134
    kdeg_reverb_mrna <- 2.4956; label("Degradation rate of Rev-Erb mRNA (1/h)") # Supp Table 2 dy3 'Rev-Erb' SW480 = 2.4956
    kdeg_ror_mrna <- 0.035; label("Degradation rate of Ror mRNA (1/h)") # Supp Table 2 dy4 'Ror' SW480 = 0.035
    kdeg_bmal_mrna <- 2.5; label("Degradation rate of Bmal mRNA (1/h)") # Supp Table 2 dy5 'Bmal' SW480 = 2.5
    kdeg_clock_mrna <- 0.3381; label("Degradation rate of Clock mRNA (1/h)") # Supp Table 2 dy6 'Clock' SW480 = 0.3381
    kdeg_cry_cyt <- 2.4994; label("Degradation rate of cytoplasmic CRY (1/h)") # Supp Table 2 dz1 'CRY_C' SW480 = 2.4994
    kdeg_per_cyt <- 0.0409; label("Degradation rate of cytoplasmic PER (1/h)") # Supp Table 2 dz2 'PER_C' SW480 = 0.0409
    kdeg_clock_cyt <- 1.6832; label("Degradation rate of cytoplasmic CLOCK (1/h)") # Supp Table 2 dz5 'CLOCK_C' SW480 = 1.6832
    kdeg_reverb_cyt <- 0.0414; label("Degradation rate of cytoplasmic REV-ERB (1/h)") # Supp Table 2 dz6 'REV-ERB_C' SW480 = 0.0414
    kdeg_ror_cyt <- 0.1356; label("Degradation rate of cytoplasmic ROR (1/h)") # Supp Table 2 dz7 'ROR_C' SW480 = 0.1356
    kdeg_bmal_cyt <- 1.1466; label("Degradation rate of cytoplasmic BMAL (1/h)") # Supp Table 2 dz8 'BMAL_C' SW480 = 1.1466
    kon_clock_bmal <- 0.0169; label("Second-order rate of cytoplasmic CLOCK/BMAL complex formation (L/(nmol*h))") # Supp Table 2 kfz9 'CLOCK/BMAL_C^tot' SW480 = 0.0169
    kon_per_cry <- 0.0257; label("Second-order rate of cytoplasmic PER/CRY complex formation (L/(nmol*h))") # Supp Table 2 kfz4 'PER/CRY_C^tot' SW480 = 0.0257
    koff_clock_bmal <- 0.6536; label("Dissociation rate of cytoplasmic CLOCK/BMAL (1/h)") # Supp Table 2 kdz9 'CLOCK/BMAL_C^tot' SW480 = 0.6536
    koff_per_cry <- 0.3111; label("Dissociation rate of cytoplasmic PER/CRY (1/h)") # Supp Table 2 kdz4 'PER/CRY_C^tot' SW480 = 0.3111
    vmax_per <- 2.5165; label("Maximal Per transcription rate (nmol/L/h)") # Supp Table 2 V1max 'Per' SW480 = 2.5165
    vmax_cry <- 0.0523; label("Maximal Cry transcription rate (nmol/L/h)") # Supp Table 2 V2max 'Cry' SW480 = 0.0523
    vmax_reverb <- 0.0267; label("Maximal Rev-Erb transcription rate (nmol/L/h)") # Supp Table 2 V3max 'Rev-Erb' SW480 = 0.0267
    vmax_ror <- 4e-04; label("Maximal Ror transcription rate (nmol/L/h)") # Supp Table 2 V4max 'Ror' SW480 = 4e-04
    vmax_bmal <- 0.1713; label("Maximal Bmal transcription rate (nmol/L/h)") # Supp Table 2 V5max 'Bmal' SW480 = 0.1713
    vmax_clock <- 0.0073; label("Maximal Clock transcription rate (nmol/L/h)") # Supp Table 2 V6max 'Clock' SW480 = 0.0073
    kact_per <- 0.0065; label("CLOCK/BMAL activation constant of Per transcription (nmol/L)") # Supp Table 2 kt1 'Per-activation rate' SW480 = 0.0065
    kinh_per <- 0.5495; label("PER/CRY inhibition constant of Per transcription (nmol/L)") # Supp Table 2 ki1 'Per-inhibition rate' SW480 = 0.5495
    kact_cry <- 18.7184; label("CLOCK/BMAL activation constant of Cry transcription (nmol/L)") # Supp Table 2 kt2 'Cry-activation rate' SW480 = 18.7184
    kinh_cry <- 0.0021; label("PER/CRY inhibition constant of Cry transcription (nmol/L)") # Supp Table 2 ki2 'Cry-inhibition rate' SW480 = 0.0021
    kinh_cry_reverb <- 15.0881; label("REV-ERB inhibition constant of Cry transcription (nmol/L)") # Supp Table 2 ki21 'Cry-inhibition rate (ki21)' SW480 = 15.0881
    kact_reverb <- 0.0186; label("CLOCK/BMAL activation constant of Rev-Erb transcription (nmol/L)") # Supp Table 2 kt3 'Rev-Erb-activation rate' SW480 = 0.0186
    kinh_reverb <- 15.6085; label("PER/CRY inhibition constant of Rev-Erb transcription (nmol/L)") # Supp Table 2 ki3 'Rev-Erb-inhibition rate' SW480 = 15.6085
    kact_ror <- 10.2838; label("CLOCK/BMAL activation constant of Ror transcription (nmol/L)") # Supp Table 2 kt4 'Ror-activation rate' SW480 = 10.2838
    kinh_ror <- 0.0015; label("PER/CRY inhibition constant of Ror transcription (nmol/L)") # Supp Table 2 ki4 'Ror-inhibition rate' SW480 = 0.0015
    kact_bmal <- 10.1313; label("ROR activation constant of Bmal transcription (nmol/L)") # Supp Table 2 kt5 'Bmal-activation rate' SW480 = 10.1313
    kinh_bmal <- 15.1897; label("REV-ERB inhibition constant of Bmal transcription (nmol/L)") # Supp Table 2 ki5 'Bmal-inhibition rate' SW480 = 15.1897
    kact_clock <- 0.4121; label("ROR activation constant of Clock transcription (nmol/L)") # Supp Table 2 kt6 'Clock-activation rate' SW480 = 0.4121
    kinh_clock <- 31.3405; label("REV-ERB inhibition constant of Clock transcription (nmol/L)") # Supp Table 2 ki6 'Clock-inhibition rate' SW480 = 31.3405
    fold_per <- 1.6157; label("Fold activation of Per transcription (unitless)") # Supp Table 2 a 'Per' SW480 = 1.6157
    fold_cry <- 107.1115; label("Fold activation of Cry transcription (unitless)") # Supp Table 2 d 'Cry' SW480 = 107.1115
    fold_reverb <- 22.2163; label("Fold activation of Rev-Erb transcription (unitless)") # Supp Table 2 g 'Rev-Erb' SW480 = 22.2163
    fold_ror <- 195.1387; label("Fold activation of Ror transcription (unitless)") # Supp Table 2 h 'Ror' SW480 = 195.1387
    fold_bmal <- fixed(12); label("Fold activation of Bmal transcription (unitless)") # Supp Table 2 i 'Bmal' SW480 = 12
    fold_clock <- 17.8863; label("Fold activation of Clock transcription (unitless)") # Supp Table 2 j 'Clock' SW480 = 17.8863
    ktl_per <- 17175.9753; label("Translation rate of Per mRNA into cytoplasmic PER (1/h)") # Supp Table 2 kp1 'PER_C^tot' SW480 = 17175.9753
    ktl_cry <- 13313.783; label("Translation rate of Cry mRNA into cytoplasmic CRY (1/h)") # Supp Table 2 kp2 'CRY_C' SW480 = 13313.783
    ktl_reverb <- 33397.5015; label("Translation rate of Rev-Erb mRNA into cytoplasmic REV-ERB (1/h)") # Supp Table 2 kp3 'REV-ERB_C' SW480 = 33397.5015
    ktranslation_ror <- 18.1801; label("Translation rate of Ror mRNA into cytoplasmic ROR (1/h)") # Supp Table 2 kp4 'ROR_C' SW480 = 18.1801
    ktl_bmal <- 1706.2512; label("Translation rate of Bmal mRNA into cytoplasmic BMAL (1/h)") # Supp Table 2 kp5 'BMAL_C' SW480 = 1706.2512
    ktl_clock <- 2047.4364; label("Translation rate of Clock mRNA into cytoplasmic CLOCK (1/h)") # Supp Table 2 kp6 'CLOCK_C' SW480 = 2047.4364
    kimp_per_cry <- 0.0549; label("Nuclear import rate of PER/CRY (1/h)") # Supp Table 2 kiz4 'PER/CRY_C^tot' SW480 = 0.0549
    kimp_reverb <- 0.0135; label("Nuclear import rate of REV-ERB (1/h)") # Supp Table 2 kiz6 'REV-ERB_C' SW480 = 0.0135
    kimp_ror <- 0.0044; label("Nuclear import rate of ROR (1/h)") # Supp Table 2 kiz7 'ROR_C' SW480 = 0.0044
    kimp_clock_bmal <- 0.0011; label("Nuclear import rate of CLOCK/BMAL (1/h)") # Supp Table 2 kiz9 'CLOCK/BMAL_C' SW480 = 0.0011
    kexp_clock_bmal <- 0.2495; label("Nuclear export rate of CLOCK/BMAL (1/h)") # Supp Table 2 kex1 'CLOCK/BMAL_N' SW480 = 0.2495
    kexp_per_cry <- 0.003; label("Nuclear export rate of PER/CRY (1/h)") # Supp Table 2 kex2 'PER/CRY_N^tot' SW480 = 0.003
    hill_act <- 6.1184; label("Hill coefficient of CLOCK/BMAL and ROR activation (unitless)") # Supp Table 2 b 'activation' SW480 = 6.1184
    hill_inh <- 6.425; label("Hill coefficient of PER/CRY and REV-ERB inhibition (unitless)") # Supp Table 2 c 'inhibition' SW480 = 6.425
    hill_act_cry <- 7.9585; label("Hill coefficient of CLOCK/BMAL activation of Cry (unitless)") # Supp Table 2 e 'Cry-activation' SW480 = 7.9585
    hill_inh_cry <- 7.9968; label("Hill coefficient of PER/CRY inhibition of Cry (unitless)") # Supp Table 2 f 'Cry-inhibition' SW480 = 7.9968
    hill_inh_cry_reverb <- 7.9587; label("Hill coefficient of REV-ERB inhibition of Cry (unitless)") # Supp Table 2 f1 'Cry-inhibition (f1)' SW480 = 7.9587
    vfrac_cyt <- fixed(0.8); label("Cytoplasm volume fraction of the cell (fraction)") # Supp Table 2 vc 'cytoplasm' SW480 = 0.8
    vfrac_nuc <- fixed(0.2); label("Nucleus volume fraction of the cell (fraction)") # Supp Table 2 vn 'nucleus' SW480 = 0.2
  })
  model({
    # Cytoplasm/nucleus volume ratio, applied to the nuclear transport
    # terms of the cytoplasmic equations only (Supplementary Section 1.1.5).
    vratio <- vfrac_cyt / vfrac_nuc

    # Transcription (Eqs. 1.4, 1.5, 1.10, 1.11, 1.13, 1.14).
    act_per <- (clock_bmal_nuc / kact_per)^hill_act
    act_cry <- (clock_bmal_nuc / kact_cry)^hill_act_cry
    act_reverb <- (clock_bmal_nuc / kact_reverb)^hill_act
    act_ror <- (clock_bmal_nuc / kact_ror)^hill_act
    act_bmal <- (ror_nuc / kact_bmal)^hill_act
    act_clock <- (ror_nuc / kact_clock)^hill_act
    tx_per <- vmax_per * (1 + fold_per * act_per) /
      (1 + (per_cry_nuc / kinh_per)^hill_inh * act_per + act_per)
    tx_cry <- vmax_cry * (1 + fold_cry * act_cry) /
      (1 + (per_cry_nuc / kinh_cry)^hill_inh_cry * act_cry + act_cry) /
      (1 + (reverb_nuc / kinh_cry_reverb)^hill_inh_cry_reverb)
    tx_reverb <- vmax_reverb * (1 + fold_reverb * act_reverb) /
      (1 + (per_cry_nuc / kinh_reverb)^hill_inh * act_reverb + act_reverb)
    tx_ror <- vmax_ror * (1 + fold_ror * act_ror) /
      (1 + (per_cry_nuc / kinh_ror)^hill_inh * act_ror + act_ror)
    tx_bmal <- vmax_bmal * (1 + fold_bmal * act_bmal) /
      (1 + (reverb_nuc / kinh_bmal)^hill_inh + act_bmal)
    tx_clock <- vmax_clock * (1 + fold_clock * act_clock) /
      (1 + (reverb_nuc / kinh_clock)^hill_inh + act_clock)

    # CLOCK/BMAL (Eqs. 1.1, 1.2, 1.3, 1.12).
    d/dt(clock_bmal_cyt) <- kon_clock_bmal * bmal_cyt * clock_cyt +
      vratio * kexp_clock_bmal * clock_bmal_nuc -
      vratio * kimp_clock_bmal * clock_bmal_cyt - koff_clock_bmal * clock_bmal_cyt
    d/dt(clock_bmal_nuc) <- kimp_clock_bmal * clock_bmal_cyt -
      kexp_clock_bmal * clock_bmal_nuc - kdeg_clock_bmal_nuc * clock_bmal_nuc
    d/dt(clock_cyt) <- ktl_clock * clock_mrna + koff_clock_bmal * clock_bmal_cyt -
      kon_clock_bmal * bmal_cyt * clock_cyt - kdeg_clock_cyt * clock_cyt

    # REV-ERB and ROR (Eqs. 1.4-1.9).
    d/dt(reverb_mrna) <- tx_reverb - kdeg_reverb_mrna * reverb_mrna
    d/dt(ror_mrna) <- tx_ror - kdeg_ror_mrna * ror_mrna
    d/dt(reverb_cyt) <- ktl_reverb * reverb_mrna - vratio * kimp_reverb * reverb_cyt -
      kdeg_reverb_cyt * reverb_cyt
    d/dt(ror_cyt) <- ktranslation_ror * ror_mrna - vratio * kimp_ror * ror_cyt - kdeg_ror_cyt * ror_cyt
    d/dt(reverb_nuc) <- kimp_reverb * reverb_cyt - kdeg_reverb_nuc * reverb_nuc
    d/dt(ror_nuc) <- kimp_ror * ror_cyt - kdeg_ror_nuc * ror_nuc

    # Clock and Bmal (Eqs. 1.10-1.12).
    d/dt(clock_mrna) <- tx_clock - kdeg_clock_mrna * clock_mrna
    d/dt(bmal_mrna) <- tx_bmal - kdeg_bmal_mrna * bmal_mrna
    d/dt(bmal_cyt) <- ktl_bmal * bmal_mrna + koff_clock_bmal * clock_bmal_cyt -
      kon_clock_bmal * bmal_cyt * clock_cyt - kdeg_bmal_cyt * bmal_cyt

    # PER and CRY (Eqs. 1.13-1.18).
    d/dt(per_mrna) <- tx_per - kdeg_per_mrna * per_mrna
    d/dt(cry_mrna) <- tx_cry - kdeg_cry_mrna * cry_mrna
    d/dt(cry_cyt) <- ktl_cry * cry_mrna + koff_per_cry * per_cry_cyt -
      kon_per_cry * cry_cyt * per_cyt - kdeg_cry_cyt * cry_cyt
    d/dt(per_cyt) <- ktl_per * per_mrna + koff_per_cry * per_cry_cyt -
      kon_per_cry * cry_cyt * per_cyt - kdeg_per_cyt * per_cyt
    d/dt(per_cry_cyt) <- kon_per_cry * cry_cyt * per_cyt +
      vratio * kexp_per_cry * per_cry_nuc -
      vratio * kimp_per_cry * per_cry_cyt - koff_per_cry * per_cry_cyt
    d/dt(per_cry_nuc) <- kimp_per_cry * per_cry_cyt - kexp_per_cry * per_cry_nuc -
      kdeg_per_cry_nuc * per_cry_nuc

    # Whole-cell protein concentrations compared with the proteomics data
    # (Eqs. 1.19-1.24; the total cell volume is vfrac_cyt + vfrac_nuc).
    vfrac_total <- vfrac_cyt + vfrac_nuc
    bmal_total <- (vfrac_cyt * (bmal_cyt + clock_bmal_cyt) + vfrac_nuc * clock_bmal_nuc) / vfrac_total
    clock_total <- (vfrac_cyt * (clock_cyt + clock_bmal_cyt) + vfrac_nuc * clock_bmal_nuc) / vfrac_total
    per_total <- (vfrac_cyt * (per_cyt + per_cry_cyt) + vfrac_nuc * per_cry_nuc) / vfrac_total
    cry_total <- (vfrac_cyt * (cry_cyt + per_cry_cyt) + vfrac_nuc * per_cry_nuc) / vfrac_total
    reverb_total <- (vfrac_cyt * reverb_cyt + vfrac_nuc * reverb_nuc) / vfrac_total
    ror_total <- (vfrac_cyt * ror_cyt + vfrac_nuc * ror_nuc) / vfrac_total

    # No initial conditions are published. Every state starts at 0 (the
    # rxode2 default) and converges to the same limit cycle as from any
    # positive start; discard a burn-in of at least 2000 h before reading
    # the oscillation (see the vignette).
  })
}
