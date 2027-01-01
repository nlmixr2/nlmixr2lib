Hesse_2021_circadianClock_sw620_qsp <- function() {
  description <- paste(
    "QSP. In vitro (SW620 human metastatic colorectal adenocarcinoma cell",
    "line). Hesse 2021 quantitative mammalian core circadian clock: an",
    "18-ODE transcription-translation network (Relogio 2011 structure with",
    "a lumped PER pool, an explicit Clock gene and cytoplasm/nucleus volume",
    "scaling of nuclear transport) for Per, Cry, Rev-Erb, Ror, Bmal and",
    "Clock mRNA and their cytoplasmic, nuclear and complexed proteins, all",
    "in nmol/L. Fitted to RT-qPCR, microarray and RNA-seq mRNA time series",
    "after medium-change synchronisation. Damped-amplitude limit cycle of",
    "period 29.5 h; no drug input, no IIV and no residual error. With the",
    "printed parameters Rev-Erb, Bmal and Clock mRNA reproduce the",
    "published curves but Per mRNA is about 1500-fold too high, Cry mRNA",
    "about 17-fold too low and Ror mRNA about 40-fold too high (see the vignette).",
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
    "'SW620'.",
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
    species = "in vitro (SW620 human colorectal adenocarcinoma cell line)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "SW620 cells, derived from a lymph-node metastasis (Dukes' C) of the same patient as SW480 one year later, synchronised by medium change.",
    dose_range = "No drug; the core-clock model has no input.",
    notes = "Calibrated to RT-qPCR time courses of PER2, REV-ERBA and BMAL1 (9-54 h after synchronisation, 3-h sampling, n = 3), microarray Cry, Ror and Clock (El-Athman 2018) and RNA-seq mean levels (El-Athman 2019). The authors report that this fit lacked a proper fit of the microarray Cry, Ror and Clock data."
  )

  ini({
    # Supplementary Table 2, column 'SW620'. Values were estimated by
    # CMA-ES least squares with no uncertainty reported; fold_bmal (i = 12
    # in every dataset, absent from the Supplementary Fig. 1 Sobol list)
    # and the volume fractions are fixed. Table 2 prints the complex
    # formation rates in nmol/L/h; the mass-action terms of Eqs. 1.1,
    # 1.3, 1.12 and 1.15-1.17 require L/(nmol*h).
    kdeg_clock_bmal_nuc <- 0.1806; label("Degradation rate of nuclear CLOCK/BMAL (1/h)") # Supp Table 2 dx1 'CLOCK/BMAL_N^tot' SW620 = 0.1806
    kdeg_per_cry_nuc <- 0.3232; label("Degradation rate of nuclear PER/CRY (1/h)") # Supp Table 2 dx2 'PER/CRY_N^tot' SW620 = 0.3232
    kdeg_reverb_nuc <- 0.1183; label("Degradation rate of nuclear REV-ERB (1/h)") # Supp Table 2 dx5 'REV-ERB_N' SW620 = 0.1183
    kdeg_ror_nuc <- 1.6102; label("Degradation rate of nuclear ROR (1/h)") # Supp Table 2 dx6 'ROR_N' SW620 = 1.6102
    kdeg_per_mrna <- 1.3323; label("Degradation rate of Per mRNA (1/h)") # Supp Table 2 dy1 'Per' SW620 = 1.3323
    kdeg_cry_mrna <- 0.0347; label("Degradation rate of Cry mRNA (1/h)") # Supp Table 2 dy2 'Cry' SW620 = 0.0347
    kdeg_reverb_mrna <- 2.2398; label("Degradation rate of Rev-Erb mRNA (1/h)") # Supp Table 2 dy3 'Rev-Erb' SW620 = 2.2398
    kdeg_ror_mrna <- 0.0312; label("Degradation rate of Ror mRNA (1/h)") # Supp Table 2 dy4 'Ror' SW620 = 0.0312
    kdeg_bmal_mrna <- 1.9949; label("Degradation rate of Bmal mRNA (1/h)") # Supp Table 2 dy5 'Bmal' SW620 = 1.9949
    kdeg_clock_mrna <- 0.2074; label("Degradation rate of Clock mRNA (1/h)") # Supp Table 2 dy6 'Clock' SW620 = 0.2074
    kdeg_cry_cyt <- 2.9975; label("Degradation rate of cytoplasmic CRY (1/h)") # Supp Table 2 dz1 'CRY_C' SW620 = 2.9975
    kdeg_per_cyt <- 0.0364; label("Degradation rate of cytoplasmic PER (1/h)") # Supp Table 2 dz2 'PER_C' SW620 = 0.0364
    kdeg_clock_cyt <- 2.3992; label("Degradation rate of cytoplasmic CLOCK (1/h)") # Supp Table 2 dz5 'CLOCK_C' SW620 = 2.3992
    kdeg_reverb_cyt <- 0.032; label("Degradation rate of cytoplasmic REV-ERB (1/h)") # Supp Table 2 dz6 'REV-ERB_C' SW620 = 0.032
    kdeg_ror_cyt <- 0.1363; label("Degradation rate of cytoplasmic ROR (1/h)") # Supp Table 2 dz7 'ROR_C' SW620 = 0.1363
    kdeg_bmal_cyt <- 2.6224; label("Degradation rate of cytoplasmic BMAL (1/h)") # Supp Table 2 dz8 'BMAL_C' SW620 = 2.6224
    kon_clock_bmal <- 0.0563; label("Second-order rate of cytoplasmic CLOCK/BMAL complex formation (L/(nmol*h))") # Supp Table 2 kfz9 'CLOCK/BMAL_C^tot' SW620 = 0.0563
    kon_per_cry <- 0.0341; label("Second-order rate of cytoplasmic PER/CRY complex formation (L/(nmol*h))") # Supp Table 2 kfz4 'PER/CRY_C^tot' SW620 = 0.0341
    koff_clock_bmal <- 2.9995; label("Dissociation rate of cytoplasmic CLOCK/BMAL (1/h)") # Supp Table 2 kdz9 'CLOCK/BMAL_C^tot' SW620 = 2.9995
    koff_per_cry <- 0.3573; label("Dissociation rate of cytoplasmic PER/CRY (1/h)") # Supp Table 2 kdz4 'PER/CRY_C^tot' SW620 = 0.3573
    vmax_per <- 5.5144; label("Maximal Per transcription rate (nmol/L/h)") # Supp Table 2 V1max 'Per' SW620 = 5.5144
    vmax_cry <- 0.1499; label("Maximal Cry transcription rate (nmol/L/h)") # Supp Table 2 V2max 'Cry' SW620 = 0.1499
    vmax_reverb <- 0.0057; label("Maximal Rev-Erb transcription rate (nmol/L/h)") # Supp Table 2 V3max 'Rev-Erb' SW620 = 0.0057
    vmax_ror <- 0.0018; label("Maximal Ror transcription rate (nmol/L/h)") # Supp Table 2 V4max 'Ror' SW620 = 0.0018
    vmax_bmal <- 0.0203; label("Maximal Bmal transcription rate (nmol/L/h)") # Supp Table 2 V5max 'Bmal' SW620 = 0.0203
    vmax_clock <- 0.0022; label("Maximal Clock transcription rate (nmol/L/h)") # Supp Table 2 V6max 'Clock' SW620 = 0.0022
    kact_per <- 0.0189; label("CLOCK/BMAL activation constant of Per transcription (nmol/L)") # Supp Table 2 kt1 'Per-activation rate' SW620 = 0.0189
    kinh_per <- 0.5672; label("PER/CRY inhibition constant of Per transcription (nmol/L)") # Supp Table 2 ki1 'Per-inhibition rate' SW620 = 0.5672
    kact_cry <- 22.6995; label("CLOCK/BMAL activation constant of Cry transcription (nmol/L)") # Supp Table 2 kt2 'Cry-activation rate' SW620 = 22.6995
    kinh_cry <- 0.0016; label("PER/CRY inhibition constant of Cry transcription (nmol/L)") # Supp Table 2 ki2 'Cry-inhibition rate' SW620 = 0.0016
    kinh_cry_reverb <- 19.7684; label("REV-ERB inhibition constant of Cry transcription (nmol/L)") # Supp Table 2 ki21 'Cry-inhibition rate (ki21)' SW620 = 19.7684
    kact_reverb <- 0.0054; label("CLOCK/BMAL activation constant of Rev-Erb transcription (nmol/L)") # Supp Table 2 kt3 'Rev-Erb-activation rate' SW620 = 0.0054
    kinh_reverb <- 39.5099; label("PER/CRY inhibition constant of Rev-Erb transcription (nmol/L)") # Supp Table 2 ki3 'Rev-Erb-inhibition rate' SW620 = 39.5099
    kact_ror <- 45.7059; label("CLOCK/BMAL activation constant of Ror transcription (nmol/L)") # Supp Table 2 kt4 'Ror-activation rate' SW620 = 45.7059
    kinh_ror <- 0.0023; label("PER/CRY inhibition constant of Ror transcription (nmol/L)") # Supp Table 2 ki4 'Ror-inhibition rate' SW620 = 0.0023
    kact_bmal <- 3.5061; label("ROR activation constant of Bmal transcription (nmol/L)") # Supp Table 2 kt5 'Bmal-activation rate' SW620 = 3.5061
    kinh_bmal <- 98.7832; label("REV-ERB inhibition constant of Bmal transcription (nmol/L)") # Supp Table 2 ki5 'Bmal-inhibition rate' SW620 = 98.7832
    kact_clock <- 1.1779; label("ROR activation constant of Clock transcription (nmol/L)") # Supp Table 2 kt6 'Clock-activation rate' SW620 = 1.1779
    kinh_clock <- 165.0875; label("REV-ERB inhibition constant of Clock transcription (nmol/L)") # Supp Table 2 ki6 'Clock-inhibition rate' SW620 = 165.0875
    fold_per <- 4.0879; label("Fold activation of Per transcription (unitless)") # Supp Table 2 a 'Per' SW620 = 4.0879
    fold_cry <- 94.8115; label("Fold activation of Cry transcription (unitless)") # Supp Table 2 d 'Cry' SW620 = 94.8115
    fold_reverb <- 32.5303; label("Fold activation of Rev-Erb transcription (unitless)") # Supp Table 2 g 'Rev-Erb' SW620 = 32.5303
    fold_ror <- 120.3863; label("Fold activation of Ror transcription (unitless)") # Supp Table 2 h 'Ror' SW620 = 120.3863
    fold_bmal <- fixed(12); label("Fold activation of Bmal transcription (unitless)") # Supp Table 2 i 'Bmal' SW620 = 12
    fold_clock <- 11.5117; label("Fold activation of Clock transcription (unitless)") # Supp Table 2 j 'Clock' SW620 = 11.5117
    ktl_per <- 4058.6511; label("Translation rate of Per mRNA into cytoplasmic PER (1/h)") # Supp Table 2 kp1 'PER_C^tot' SW620 = 4058.6511
    ktl_cry <- 9622.3143; label("Translation rate of Cry mRNA into cytoplasmic CRY (1/h)") # Supp Table 2 kp2 'CRY_C' SW620 = 9622.3143
    ktl_reverb <- 78769.4987; label("Translation rate of Rev-Erb mRNA into cytoplasmic REV-ERB (1/h)") # Supp Table 2 kp3 'REV-ERB_C' SW620 = 78769.4987
    ktranslation_ror <- 161.066; label("Translation rate of Ror mRNA into cytoplasmic ROR (1/h)") # Supp Table 2 kp4 'ROR_C' SW620 = 161.066
    ktl_bmal <- 16006.2689; label("Translation rate of Bmal mRNA into cytoplasmic BMAL (1/h)") # Supp Table 2 kp5 'BMAL_C' SW620 = 16006.2689
    ktl_clock <- 2858.2369; label("Translation rate of Clock mRNA into cytoplasmic CLOCK (1/h)") # Supp Table 2 kp6 'CLOCK_C' SW620 = 2858.2369
    kimp_per_cry <- 0.0506; label("Nuclear import rate of PER/CRY (1/h)") # Supp Table 2 kiz4 'PER/CRY_C^tot' SW620 = 0.0506
    kimp_reverb <- 0.0018; label("Nuclear import rate of REV-ERB (1/h)") # Supp Table 2 kiz6 'REV-ERB_C' SW620 = 0.0018
    kimp_ror <- 0.0113; label("Nuclear import rate of ROR (1/h)") # Supp Table 2 kiz7 'ROR_C' SW620 = 0.0113
    kimp_clock_bmal <- 0.0012; label("Nuclear import rate of CLOCK/BMAL (1/h)") # Supp Table 2 kiz9 'CLOCK/BMAL_C' SW620 = 0.0012
    kexp_clock_bmal <- 0.9313; label("Nuclear export rate of CLOCK/BMAL (1/h)") # Supp Table 2 kex1 'CLOCK/BMAL_N' SW620 = 0.9313
    kexp_per_cry <- 0.0014; label("Nuclear export rate of PER/CRY (1/h)") # Supp Table 2 kex2 'PER/CRY_N^tot' SW620 = 0.0014
    hill_act <- 7.5482; label("Hill coefficient of CLOCK/BMAL and ROR activation (unitless)") # Supp Table 2 b 'activation' SW620 = 7.5482
    hill_inh <- 5.8353; label("Hill coefficient of PER/CRY and REV-ERB inhibition (unitless)") # Supp Table 2 c 'inhibition' SW620 = 5.8353
    hill_act_cry <- 5.2423; label("Hill coefficient of CLOCK/BMAL activation of Cry (unitless)") # Supp Table 2 e 'Cry-activation' SW620 = 5.2423
    hill_inh_cry <- 6.5434; label("Hill coefficient of PER/CRY inhibition of Cry (unitless)") # Supp Table 2 f 'Cry-inhibition' SW620 = 6.5434
    hill_inh_cry_reverb <- 3.5099; label("Hill coefficient of REV-ERB inhibition of Cry (unitless)") # Supp Table 2 f1 'Cry-inhibition (f1)' SW620 = 3.5099
    vfrac_cyt <- fixed(0.8); label("Cytoplasm volume fraction of the cell (fraction)") # Supp Table 2 vc 'cytoplasm' SW620 = 0.8
    vfrac_nuc <- fixed(0.2); label("Nucleus volume fraction of the cell (fraction)") # Supp Table 2 vn 'nucleus' SW620 = 0.2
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
