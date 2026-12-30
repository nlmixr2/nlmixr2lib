Hesse_2021_circadianClock_liver_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse liver). Hesse 2021 quantitative mammalian",
    "core circadian clock: an 18-ODE transcription-translation network",
    "(Relogio 2011 structure with a lumped phosphorylated/unphosphorylated",
    "PER pool, an explicit Clock gene and cytoplasm/nucleus volume scaling",
    "of nuclear transport) for Per, Cry, Rev-Erb, Ror, Bmal and Clock mRNA",
    "and their cytoplasmic, nuclear and complexed proteins, all in nmol/L.",
    "Fitted to the Narumi 2016 mouse-liver RT-PCR and absolute-proteomics",
    "time series (12 h light / 12 h dark). Autonomous limit cycle of",
    "period 24.0 h; no drug input, no IIV and no residual error.",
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
    "'Liver'.",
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
      specimen = "tissue",
      verified = TRUE
    ),
    clock_bmal_nuc = list(
      analyte = "nuclear CLOCK/BMAL complex (x1)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    clock_cyt = list(
      analyte = "cytoplasmic CLOCK protein (z5)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    reverb_mrna = list(
      analyte = "Rev-Erb mRNA (y3)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ror_mrna = list(
      analyte = "Ror mRNA (y4)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    reverb_cyt = list(
      analyte = "cytoplasmic REV-ERB protein (z6)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ror_cyt = list(
      analyte = "cytoplasmic ROR protein (z7)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    reverb_nuc = list(
      analyte = "nuclear REV-ERB protein (x5)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ror_nuc = list(
      analyte = "nuclear ROR protein (x6)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    clock_mrna = list(
      analyte = "Clock mRNA (y6)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bmal_mrna = list(
      analyte = "Bmal mRNA (y5)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    bmal_cyt = list(
      analyte = "cytoplasmic BMAL protein (z8)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    per_mrna = list(
      analyte = "Per mRNA (y1)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    cry_mrna = list(
      analyte = "Cry mRNA (y2)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    cry_cyt = list(
      analyte = "cytoplasmic CRY protein (z1)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    per_cyt = list(
      analyte = "cytoplasmic PER protein, phosphorylated and unphosphorylated (z2)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    per_cry_cyt = list(
      analyte = "cytoplasmic PER/CRY complex, phosphorylated and unphosphorylated (z4)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    per_cry_nuc = list(
      analyte = "nuclear PER/CRY complex, phosphorylated and unphosphorylated (x2)",
      units = "nmol/L",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (C57BL/6, male; liver)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Healthy mouse liver synchronised by 12 h light / 12 h dark.",
    dose_range = "No drug; the core-clock model has no input.",
    notes = "Calibrated to mean gene (RT-PCR, 4-h sampling to 48 h) and protein (mass spectrometry, 4-h sampling to 24 h) concentrations from Narumi 2016, two mice per time point, converted to mol/L assuming a 1 pL cell volume. V3max, V4max and V6max were tied to Bmal1-/- protein levels through Supplementary Eqs. 1.25-1.27."
  )

  ini({
    # Supplementary Table 2, column 'Liver'. Values were estimated by
    # CMA-ES least squares with no uncertainty reported; fold_bmal (i = 12
    # in every dataset, absent from the Supplementary Fig. 1 Sobol list)
    # and the volume fractions are fixed. Table 2 prints the complex
    # formation rates in nmol/L/h; the mass-action terms of Eqs. 1.1,
    # 1.3, 1.12 and 1.15-1.17 require L/(nmol*h).
    kdeg_clock_bmal_nuc <- 0.2565; label("Degradation rate of nuclear CLOCK/BMAL (1/h)") # Supp Table 2 dx1 'CLOCK/BMAL_N^tot' Liver = 0.2565
    kdeg_per_cry_nuc <- 0.1267; label("Degradation rate of nuclear PER/CRY (1/h)") # Supp Table 2 dx2 'PER/CRY_N^tot' Liver = 0.1267
    kdeg_reverb_nuc <- 1.7383; label("Degradation rate of nuclear REV-ERB (1/h)") # Supp Table 2 dx5 'REV-ERB_N' Liver = 1.7383
    kdeg_ror_nuc <- 1.3175; label("Degradation rate of nuclear ROR (1/h)") # Supp Table 2 dx6 'ROR_N' Liver = 1.3175
    kdeg_per_mrna <- 0.4977; label("Degradation rate of Per mRNA (1/h)") # Supp Table 2 dy1 'Per' Liver = 0.4977
    kdeg_cry_mrna <- 0.4194; label("Degradation rate of Cry mRNA (1/h)") # Supp Table 2 dy2 'Cry' Liver = 0.4194
    kdeg_reverb_mrna <- 0.6743; label("Degradation rate of Rev-Erb mRNA (1/h)") # Supp Table 2 dy3 'Rev-Erb' Liver = 0.6743
    kdeg_ror_mrna <- 0.2352; label("Degradation rate of Ror mRNA (1/h)") # Supp Table 2 dy4 'Ror' Liver = 0.2352
    kdeg_bmal_mrna <- 0.3198; label("Degradation rate of Bmal mRNA (1/h)") # Supp Table 2 dy5 'Bmal' Liver = 0.3198
    kdeg_clock_mrna <- 0.3235; label("Degradation rate of Clock mRNA (1/h)") # Supp Table 2 dy6 'Clock' Liver = 0.3235
    kdeg_cry_cyt <- 0.3125; label("Degradation rate of cytoplasmic CRY (1/h)") # Supp Table 2 dz1 'CRY_C' Liver = 0.3125
    kdeg_per_cyt <- 0.0662; label("Degradation rate of cytoplasmic PER (1/h)") # Supp Table 2 dz2 'PER_C' Liver = 0.0662
    kdeg_clock_cyt <- 0.6229; label("Degradation rate of cytoplasmic CLOCK (1/h)") # Supp Table 2 dz5 'CLOCK_C' Liver = 0.6229
    kdeg_reverb_cyt <- 0.3378; label("Degradation rate of cytoplasmic REV-ERB (1/h)") # Supp Table 2 dz6 'REV-ERB_C' Liver = 0.3378
    kdeg_ror_cyt <- 0.7913; label("Degradation rate of cytoplasmic ROR (1/h)") # Supp Table 2 dz7 'ROR_C' Liver = 0.7913
    kdeg_bmal_cyt <- 0.3014; label("Degradation rate of cytoplasmic BMAL (1/h)") # Supp Table 2 dz8 'BMAL_C' Liver = 0.3014
    kon_clock_bmal <- 0.0657; label("Second-order rate of cytoplasmic CLOCK/BMAL complex formation (L/(nmol*h))") # Supp Table 2 kfz9 'CLOCK/BMAL_C^tot' Liver = 0.0657
    kon_per_cry <- 0.0318; label("Second-order rate of cytoplasmic PER/CRY complex formation (L/(nmol*h))") # Supp Table 2 kfz4 'PER/CRY_C^tot' Liver = 0.0318
    koff_clock_bmal <- 0.279; label("Dissociation rate of cytoplasmic CLOCK/BMAL (1/h)") # Supp Table 2 kdz9 'CLOCK/BMAL_C^tot' Liver = 0.279
    koff_per_cry <- 0.021; label("Dissociation rate of cytoplasmic PER/CRY (1/h)") # Supp Table 2 kdz4 'PER/CRY_C^tot' Liver = 0.021
    vmax_per <- 0.1431; label("Maximal Per transcription rate (nmol/L/h)") # Supp Table 2 V1max 'Per' Liver = 0.1431
    vmax_cry <- 0.0496; label("Maximal Cry transcription rate (nmol/L/h)") # Supp Table 2 V2max 'Cry' Liver = 0.0496
    vmax_reverb <- 0.0079; label("Maximal Rev-Erb transcription rate (nmol/L/h)") # Supp Table 2 V3max 'Rev-Erb' Liver = 0.0079; derived from Bmal1-/- protein data, Supp Eq. 1.25
    vmax_ror <- 0.0393; label("Maximal Ror transcription rate (nmol/L/h)") # Supp Table 2 V4max 'Ror' Liver = 0.0393; derived from Bmal1-/- protein data, Supp Eq. 1.26
    vmax_bmal <- 0.0027; label("Maximal Bmal transcription rate (nmol/L/h)") # Supp Table 2 V5max 'Bmal' Liver = 0.0027
    vmax_clock <- 0.0027; label("Maximal Clock transcription rate (nmol/L/h)") # Supp Table 2 V6max 'Clock' Liver = 0.0027; derived from Bmal1-/- protein data, Supp Eq. 1.27
    kact_per <- 0.066; label("CLOCK/BMAL activation constant of Per transcription (nmol/L)") # Supp Table 2 kt1 'Per-activation rate' Liver = 0.066
    kinh_per <- 1.1912; label("PER/CRY inhibition constant of Per transcription (nmol/L)") # Supp Table 2 ki1 'Per-inhibition rate' Liver = 1.1912
    kact_cry <- 241.2015; label("CLOCK/BMAL activation constant of Cry transcription (nmol/L)") # Supp Table 2 kt2 'Cry-activation rate' Liver = 241.2015
    kinh_cry <- 0.0223; label("PER/CRY inhibition constant of Cry transcription (nmol/L)") # Supp Table 2 ki2 'Cry-inhibition rate' Liver = 0.0223
    kinh_cry_reverb <- 11.5034; label("REV-ERB inhibition constant of Cry transcription (nmol/L)") # Supp Table 2 ki21 'Cry-inhibition rate (ki21)' Liver = 11.5034
    kact_reverb <- 0.0716; label("CLOCK/BMAL activation constant of Rev-Erb transcription (nmol/L)") # Supp Table 2 kt3 'Rev-Erb-activation rate' Liver = 0.0716
    kinh_reverb <- 14.9091; label("PER/CRY inhibition constant of Rev-Erb transcription (nmol/L)") # Supp Table 2 ki3 'Rev-Erb-inhibition rate' Liver = 14.9091
    kact_ror <- 4.6929; label("CLOCK/BMAL activation constant of Ror transcription (nmol/L)") # Supp Table 2 kt4 'Ror-activation rate' Liver = 4.6929
    kinh_ror <- 0.0012; label("PER/CRY inhibition constant of Ror transcription (nmol/L)") # Supp Table 2 ki4 'Ror-inhibition rate' Liver = 0.0012
    kact_bmal <- 18.4408; label("ROR activation constant of Bmal transcription (nmol/L)") # Supp Table 2 kt5 'Bmal-activation rate' Liver = 18.4408
    kinh_bmal <- 10.5553; label("REV-ERB inhibition constant of Bmal transcription (nmol/L)") # Supp Table 2 ki5 'Bmal-inhibition rate' Liver = 10.5553
    kact_clock <- 0.01593; label("ROR activation constant of Clock transcription (nmol/L)") # Supp Table 2 kt6 'Clock-activation rate' Liver = 0.01593
    kinh_clock <- 46.9265; label("REV-ERB inhibition constant of Clock transcription (nmol/L)") # Supp Table 2 ki6 'Clock-inhibition rate' Liver = 46.9265
    fold_per <- 30.0384; label("Fold activation of Per transcription (unitless)") # Supp Table 2 a 'Per' Liver = 30.0384
    fold_cry <- 6.0566; label("Fold activation of Cry transcription (unitless)") # Supp Table 2 d 'Cry' Liver = 6.0566
    fold_reverb <- 198.347; label("Fold activation of Rev-Erb transcription (unitless)") # Supp Table 2 g 'Rev-Erb' Liver = 198.347
    fold_ror <- 9.7537; label("Fold activation of Ror transcription (unitless)") # Supp Table 2 h 'Ror' Liver = 9.7537
    fold_bmal <- fixed(12); label("Fold activation of Bmal transcription (unitless)") # Supp Table 2 i 'Bmal' Liver = 12
    fold_clock <- 3.3507; label("Fold activation of Clock transcription (unitless)") # Supp Table 2 j 'Clock' Liver = 3.3507
    ktl_per <- 384.9242; label("Translation rate of Per mRNA into cytoplasmic PER (1/h)") # Supp Table 2 kp1 'PER_C^tot' Liver = 384.9242
    ktl_cry <- 469.6348; label("Translation rate of Cry mRNA into cytoplasmic CRY (1/h)") # Supp Table 2 kp2 'CRY_C' Liver = 469.6348
    ktl_reverb <- 2695.93; label("Translation rate of Rev-Erb mRNA into cytoplasmic REV-ERB (1/h)") # Supp Table 2 kp3 'REV-ERB_C' Liver = 2695.93
    ktranslation_ror <- 338.6881; label("Translation rate of Ror mRNA into cytoplasmic ROR (1/h)") # Supp Table 2 kp4 'ROR_C' Liver = 338.6881
    ktl_bmal <- 803.5155; label("Translation rate of Bmal mRNA into cytoplasmic BMAL (1/h)") # Supp Table 2 kp5 'BMAL_C' Liver = 803.5155
    ktl_clock <- 288.4416; label("Translation rate of Clock mRNA into cytoplasmic CLOCK (1/h)") # Supp Table 2 kp6 'CLOCK_C' Liver = 288.4416
    kimp_per_cry <- 0.03407; label("Nuclear import rate of PER/CRY (1/h)") # Supp Table 2 kiz4 'PER/CRY_C^tot' Liver = 0.03407
    kimp_reverb <- 0.4057; label("Nuclear import rate of REV-ERB (1/h)") # Supp Table 2 kiz6 'REV-ERB_C' Liver = 0.4057
    kimp_ror <- 0.0011; label("Nuclear import rate of ROR (1/h)") # Supp Table 2 kiz7 'ROR_C' Liver = 0.0011
    kimp_clock_bmal <- 0.001; label("Nuclear import rate of CLOCK/BMAL (1/h)") # Supp Table 2 kiz9 'CLOCK/BMAL_C' Liver = 0.001
    kexp_clock_bmal <- 0.4025; label("Nuclear export rate of CLOCK/BMAL (1/h)") # Supp Table 2 kex1 'CLOCK/BMAL_N' Liver = 0.4025
    kexp_per_cry <- 5e-05; label("Nuclear export rate of PER/CRY (1/h)") # Supp Table 2 kex2 'PER/CRY_N^tot' Liver = 5e-05
    hill_act <- 8; label("Hill coefficient of CLOCK/BMAL and ROR activation (unitless)") # Supp Table 2 b 'activation' Liver = 8
    hill_inh <- 4.5568; label("Hill coefficient of PER/CRY and REV-ERB inhibition (unitless)") # Supp Table 2 c 'inhibition' Liver = 4.5568
    hill_act_cry <- 5.191; label("Hill coefficient of CLOCK/BMAL activation of Cry (unitless)") # Supp Table 2 e 'Cry-activation' Liver = 5.191
    hill_inh_cry <- 7.9525; label("Hill coefficient of PER/CRY inhibition of Cry (unitless)") # Supp Table 2 f 'Cry-inhibition' Liver = 7.9525
    hill_inh_cry_reverb <- 1; label("Hill coefficient of REV-ERB inhibition of Cry (unitless)") # Supp Table 2 f1 'Cry-inhibition (f1)' Liver = 1
    vfrac_cyt <- fixed(0.93); label("Cytoplasm volume fraction of the cell (fraction)") # Supp Table 2 vc 'cytoplasm' Liver = 0.93
    vfrac_nuc <- fixed(0.07); label("Nucleus volume fraction of the cell (fraction)") # Supp Table 2 vn 'nucleus' Liver = 0.07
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
