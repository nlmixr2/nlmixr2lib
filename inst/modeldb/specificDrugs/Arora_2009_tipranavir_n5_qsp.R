Arora_2009_tipranavir_n5_qsp <- function() {
  description <- "QSP. Deterministic HIV-1 viral-dynamics and resistance-evolution model for a protease inhibitor with a genetic barrier of n = 5 resistance mutations (Arora 2009), applied to tipranavir in-vitro serial-passage experiments. All 2^5 = 32 viral genomes (each a binary string over 5 resistance loci), their singly- and doubly-infected host cells and homozygous/heterozygous virions are enumerated explicitly (Eqs 1-9), with mutation and recombination between loci setting the reverse-transcription probabilities. The paper's defining mechanism is the expected waiting time for the first stochastic appearance of each genome: a Heaviside gate turns on production of an infected-cell state only once the running waiting-time estimate (continuous ODE form of Text S1; emergence when exp(-R_i) <= r_i*(tau - I_i)) drops below the within-passage elapsed time, and the estimate is reset for unemerged genomes at each 3.5-day passage. W, the waiting time for the fully-resistant genome, is output as emerged_full. Simulation only (no residual error, no between-subject variability). Solve with rxSolve(..., method = 'dop853') over a dense time grid (dt_check day) so the emergence and passage-reset checkpoints fire; the n = 5 model has 2211 ODE states."
  reference <- paste(
    "Arora P, Dixit NM. (2009). Timing the emergence of resistance to",
    "anti-HIV drugs with large genetic barriers. PLoS Comput Biol",
    "5(3):e1000305. doi:10.1371/journal.pcbi.1000305.",
    sep = " "
  )
  vignette <- "Arora_2009_hiv_resistance"
  # Every host-cell, virion and waiting-time state is a generated, per-genome
  # mechanistic compartment with no canonical analogue; kpass is the passage counter.
  paper_specific_compartment_pattern <- "^(target|ti_[0-9]+|tij_[0-9]+_[0-9]+|v_[0-9]+_[0-9]+|v_noninf|rw_[0-9]+(_[0-9]+)?|iw_[0-9]+(_[0-9]+)?|kpass)$"
  paper_specific_parameters <- c(
    "kprolif_target",
    "f_recombination_site",
    "l_locus",
    "epistasis_e",
    "t_passage",
    "dt_check",
    "ic_emerge"
  )
  units <- list(
    time = "day",
    dosing = "virions",
    concentration = "cells for target/ti_*/tij_* states; virions for v_* states; dimensionless for rw_*/iw_* waiting-time integrals"
  )
  compartmentData <- list(
    target = list(
      analyte = "uninfected CD4+ target cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_0 = list(
      analyte = "cells singly infected by provirus genome 00000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_1 = list(
      analyte = "cells singly infected by provirus genome 00001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_2 = list(
      analyte = "cells singly infected by provirus genome 00010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_3 = list(
      analyte = "cells singly infected by provirus genome 00011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_4 = list(
      analyte = "cells singly infected by provirus genome 00100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_5 = list(
      analyte = "cells singly infected by provirus genome 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_6 = list(
      analyte = "cells singly infected by provirus genome 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_7 = list(
      analyte = "cells singly infected by provirus genome 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_8 = list(
      analyte = "cells singly infected by provirus genome 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_9 = list(
      analyte = "cells singly infected by provirus genome 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_10 = list(
      analyte = "cells singly infected by provirus genome 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_11 = list(
      analyte = "cells singly infected by provirus genome 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_12 = list(
      analyte = "cells singly infected by provirus genome 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_13 = list(
      analyte = "cells singly infected by provirus genome 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_14 = list(
      analyte = "cells singly infected by provirus genome 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_15 = list(
      analyte = "cells singly infected by provirus genome 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_16 = list(
      analyte = "cells singly infected by provirus genome 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_17 = list(
      analyte = "cells singly infected by provirus genome 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_18 = list(
      analyte = "cells singly infected by provirus genome 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_19 = list(
      analyte = "cells singly infected by provirus genome 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_20 = list(
      analyte = "cells singly infected by provirus genome 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_21 = list(
      analyte = "cells singly infected by provirus genome 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_22 = list(
      analyte = "cells singly infected by provirus genome 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_23 = list(
      analyte = "cells singly infected by provirus genome 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_24 = list(
      analyte = "cells singly infected by provirus genome 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_25 = list(
      analyte = "cells singly infected by provirus genome 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_26 = list(
      analyte = "cells singly infected by provirus genome 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_27 = list(
      analyte = "cells singly infected by provirus genome 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_28 = list(
      analyte = "cells singly infected by provirus genome 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_29 = list(
      analyte = "cells singly infected by provirus genome 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_30 = list(
      analyte = "cells singly infected by provirus genome 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_31 = list(
      analyte = "cells singly infected by provirus genome 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_0 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_1 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_2 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_3 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_4 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_5 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_6 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_7 = list(
      analyte = "cells doubly infected by proviruses 00000 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_8 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_9 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_10 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_11 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_12 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_13 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_14 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_15 = list(
      analyte = "cells doubly infected by proviruses 00000 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_16 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_17 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_18 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_19 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_20 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_21 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_22 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_23 = list(
      analyte = "cells doubly infected by proviruses 00000 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_24 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_25 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_26 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_27 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_28 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_29 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_30 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_31 = list(
      analyte = "cells doubly infected by proviruses 00000 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_1 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_2 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_3 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_4 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_5 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_6 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_7 = list(
      analyte = "cells doubly infected by proviruses 00001 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_8 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_9 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_10 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_11 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_12 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_13 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_14 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_15 = list(
      analyte = "cells doubly infected by proviruses 00001 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_16 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_17 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_18 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_19 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_20 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_21 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_22 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_23 = list(
      analyte = "cells doubly infected by proviruses 00001 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_24 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_25 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_26 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_27 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_28 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_29 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_30 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_31 = list(
      analyte = "cells doubly infected by proviruses 00001 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_2 = list(
      analyte = "cells doubly infected by proviruses 00010 and 00010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_3 = list(
      analyte = "cells doubly infected by proviruses 00010 and 00011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_4 = list(
      analyte = "cells doubly infected by proviruses 00010 and 00100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_5 = list(
      analyte = "cells doubly infected by proviruses 00010 and 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_6 = list(
      analyte = "cells doubly infected by proviruses 00010 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_7 = list(
      analyte = "cells doubly infected by proviruses 00010 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_8 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_9 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_10 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_11 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_12 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_13 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_14 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_15 = list(
      analyte = "cells doubly infected by proviruses 00010 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_16 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_17 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_18 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_19 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_20 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_21 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_22 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_23 = list(
      analyte = "cells doubly infected by proviruses 00010 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_24 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_25 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_26 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_27 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_28 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_29 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_30 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_31 = list(
      analyte = "cells doubly infected by proviruses 00010 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_3 = list(
      analyte = "cells doubly infected by proviruses 00011 and 00011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_4 = list(
      analyte = "cells doubly infected by proviruses 00011 and 00100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_5 = list(
      analyte = "cells doubly infected by proviruses 00011 and 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_6 = list(
      analyte = "cells doubly infected by proviruses 00011 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_7 = list(
      analyte = "cells doubly infected by proviruses 00011 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_8 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_9 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_10 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_11 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_12 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_13 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_14 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_15 = list(
      analyte = "cells doubly infected by proviruses 00011 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_16 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_17 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_18 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_19 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_20 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_21 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_22 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_23 = list(
      analyte = "cells doubly infected by proviruses 00011 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_24 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_25 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_26 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_27 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_28 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_29 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_30 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_31 = list(
      analyte = "cells doubly infected by proviruses 00011 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_4 = list(
      analyte = "cells doubly infected by proviruses 00100 and 00100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_5 = list(
      analyte = "cells doubly infected by proviruses 00100 and 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_6 = list(
      analyte = "cells doubly infected by proviruses 00100 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_7 = list(
      analyte = "cells doubly infected by proviruses 00100 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_8 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_9 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_10 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_11 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_12 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_13 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_14 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_15 = list(
      analyte = "cells doubly infected by proviruses 00100 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_16 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_17 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_18 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_19 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_20 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_21 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_22 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_23 = list(
      analyte = "cells doubly infected by proviruses 00100 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_24 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_25 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_26 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_27 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_28 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_29 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_30 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_31 = list(
      analyte = "cells doubly infected by proviruses 00100 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_5 = list(
      analyte = "cells doubly infected by proviruses 00101 and 00101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_6 = list(
      analyte = "cells doubly infected by proviruses 00101 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_7 = list(
      analyte = "cells doubly infected by proviruses 00101 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_8 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_9 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_10 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_11 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_12 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_13 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_14 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_15 = list(
      analyte = "cells doubly infected by proviruses 00101 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_16 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_17 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_18 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_19 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_20 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_21 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_22 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_23 = list(
      analyte = "cells doubly infected by proviruses 00101 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_24 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_25 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_26 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_27 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_28 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_29 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_30 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_31 = list(
      analyte = "cells doubly infected by proviruses 00101 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_6 = list(
      analyte = "cells doubly infected by proviruses 00110 and 00110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_7 = list(
      analyte = "cells doubly infected by proviruses 00110 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_8 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_9 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_10 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_11 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_12 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_13 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_14 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_15 = list(
      analyte = "cells doubly infected by proviruses 00110 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_16 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_17 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_18 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_19 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_20 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_21 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_22 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_23 = list(
      analyte = "cells doubly infected by proviruses 00110 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_24 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_25 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_26 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_27 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_28 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_29 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_30 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_31 = list(
      analyte = "cells doubly infected by proviruses 00110 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_7 = list(
      analyte = "cells doubly infected by proviruses 00111 and 00111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_8 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_9 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_10 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_11 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_12 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_13 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_14 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_15 = list(
      analyte = "cells doubly infected by proviruses 00111 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_16 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_17 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_18 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_19 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_20 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_21 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_22 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_23 = list(
      analyte = "cells doubly infected by proviruses 00111 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_24 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_25 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_26 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_27 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_28 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_29 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_30 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_31 = list(
      analyte = "cells doubly infected by proviruses 00111 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_8 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_9 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_10 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_11 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_12 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_13 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_14 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_15 = list(
      analyte = "cells doubly infected by proviruses 01000 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_16 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_17 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_18 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_19 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_20 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_21 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_22 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_23 = list(
      analyte = "cells doubly infected by proviruses 01000 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_24 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_25 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_26 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_27 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_28 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_29 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_30 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_31 = list(
      analyte = "cells doubly infected by proviruses 01000 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_9 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_10 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_11 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_12 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_13 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_14 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_15 = list(
      analyte = "cells doubly infected by proviruses 01001 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_16 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_17 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_18 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_19 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_20 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_21 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_22 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_23 = list(
      analyte = "cells doubly infected by proviruses 01001 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_24 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_25 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_26 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_27 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_28 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_29 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_30 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_31 = list(
      analyte = "cells doubly infected by proviruses 01001 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_10 = list(
      analyte = "cells doubly infected by proviruses 01010 and 01010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_11 = list(
      analyte = "cells doubly infected by proviruses 01010 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_12 = list(
      analyte = "cells doubly infected by proviruses 01010 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_13 = list(
      analyte = "cells doubly infected by proviruses 01010 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_14 = list(
      analyte = "cells doubly infected by proviruses 01010 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_15 = list(
      analyte = "cells doubly infected by proviruses 01010 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_16 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_17 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_18 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_19 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_20 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_21 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_22 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_23 = list(
      analyte = "cells doubly infected by proviruses 01010 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_24 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_25 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_26 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_27 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_28 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_29 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_30 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_31 = list(
      analyte = "cells doubly infected by proviruses 01010 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_11 = list(
      analyte = "cells doubly infected by proviruses 01011 and 01011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_12 = list(
      analyte = "cells doubly infected by proviruses 01011 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_13 = list(
      analyte = "cells doubly infected by proviruses 01011 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_14 = list(
      analyte = "cells doubly infected by proviruses 01011 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_15 = list(
      analyte = "cells doubly infected by proviruses 01011 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_16 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_17 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_18 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_19 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_20 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_21 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_22 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_23 = list(
      analyte = "cells doubly infected by proviruses 01011 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_24 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_25 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_26 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_27 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_28 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_29 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_30 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_31 = list(
      analyte = "cells doubly infected by proviruses 01011 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_12 = list(
      analyte = "cells doubly infected by proviruses 01100 and 01100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_13 = list(
      analyte = "cells doubly infected by proviruses 01100 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_14 = list(
      analyte = "cells doubly infected by proviruses 01100 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_15 = list(
      analyte = "cells doubly infected by proviruses 01100 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_16 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_17 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_18 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_19 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_20 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_21 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_22 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_23 = list(
      analyte = "cells doubly infected by proviruses 01100 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_24 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_25 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_26 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_27 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_28 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_29 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_30 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_31 = list(
      analyte = "cells doubly infected by proviruses 01100 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_13 = list(
      analyte = "cells doubly infected by proviruses 01101 and 01101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_14 = list(
      analyte = "cells doubly infected by proviruses 01101 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_15 = list(
      analyte = "cells doubly infected by proviruses 01101 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_16 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_17 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_18 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_19 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_20 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_21 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_22 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_23 = list(
      analyte = "cells doubly infected by proviruses 01101 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_24 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_25 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_26 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_27 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_28 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_29 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_30 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_31 = list(
      analyte = "cells doubly infected by proviruses 01101 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_14 = list(
      analyte = "cells doubly infected by proviruses 01110 and 01110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_15 = list(
      analyte = "cells doubly infected by proviruses 01110 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_16 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_17 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_18 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_19 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_20 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_21 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_22 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_23 = list(
      analyte = "cells doubly infected by proviruses 01110 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_24 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_25 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_26 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_27 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_28 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_29 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_30 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_31 = list(
      analyte = "cells doubly infected by proviruses 01110 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_15 = list(
      analyte = "cells doubly infected by proviruses 01111 and 01111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_16 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_17 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_18 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_19 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_20 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_21 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_22 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_23 = list(
      analyte = "cells doubly infected by proviruses 01111 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_24 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_25 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_26 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_27 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_28 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_29 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_30 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_31 = list(
      analyte = "cells doubly infected by proviruses 01111 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_16 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_17 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_18 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_19 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_20 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_21 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_22 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_23 = list(
      analyte = "cells doubly infected by proviruses 10000 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_24 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_25 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_26 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_27 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_28 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_29 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_30 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_16_31 = list(
      analyte = "cells doubly infected by proviruses 10000 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_17 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_18 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_19 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_20 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_21 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_22 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_23 = list(
      analyte = "cells doubly infected by proviruses 10001 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_24 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_25 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_26 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_27 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_28 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_29 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_30 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_17_31 = list(
      analyte = "cells doubly infected by proviruses 10001 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_18 = list(
      analyte = "cells doubly infected by proviruses 10010 and 10010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_19 = list(
      analyte = "cells doubly infected by proviruses 10010 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_20 = list(
      analyte = "cells doubly infected by proviruses 10010 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_21 = list(
      analyte = "cells doubly infected by proviruses 10010 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_22 = list(
      analyte = "cells doubly infected by proviruses 10010 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_23 = list(
      analyte = "cells doubly infected by proviruses 10010 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_24 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_25 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_26 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_27 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_28 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_29 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_30 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_18_31 = list(
      analyte = "cells doubly infected by proviruses 10010 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_19 = list(
      analyte = "cells doubly infected by proviruses 10011 and 10011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_20 = list(
      analyte = "cells doubly infected by proviruses 10011 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_21 = list(
      analyte = "cells doubly infected by proviruses 10011 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_22 = list(
      analyte = "cells doubly infected by proviruses 10011 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_23 = list(
      analyte = "cells doubly infected by proviruses 10011 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_24 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_25 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_26 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_27 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_28 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_29 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_30 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_19_31 = list(
      analyte = "cells doubly infected by proviruses 10011 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_20 = list(
      analyte = "cells doubly infected by proviruses 10100 and 10100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_21 = list(
      analyte = "cells doubly infected by proviruses 10100 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_22 = list(
      analyte = "cells doubly infected by proviruses 10100 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_23 = list(
      analyte = "cells doubly infected by proviruses 10100 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_24 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_25 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_26 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_27 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_28 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_29 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_30 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_20_31 = list(
      analyte = "cells doubly infected by proviruses 10100 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_21 = list(
      analyte = "cells doubly infected by proviruses 10101 and 10101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_22 = list(
      analyte = "cells doubly infected by proviruses 10101 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_23 = list(
      analyte = "cells doubly infected by proviruses 10101 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_24 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_25 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_26 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_27 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_28 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_29 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_30 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_21_31 = list(
      analyte = "cells doubly infected by proviruses 10101 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_22 = list(
      analyte = "cells doubly infected by proviruses 10110 and 10110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_23 = list(
      analyte = "cells doubly infected by proviruses 10110 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_24 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_25 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_26 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_27 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_28 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_29 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_30 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_22_31 = list(
      analyte = "cells doubly infected by proviruses 10110 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_23 = list(
      analyte = "cells doubly infected by proviruses 10111 and 10111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_24 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_25 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_26 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_27 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_28 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_29 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_30 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_23_31 = list(
      analyte = "cells doubly infected by proviruses 10111 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_24 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_25 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_26 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_27 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_28 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_29 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_30 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_24_31 = list(
      analyte = "cells doubly infected by proviruses 11000 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_25 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_26 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_27 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_28 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_29 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_30 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_25_31 = list(
      analyte = "cells doubly infected by proviruses 11001 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_26_26 = list(
      analyte = "cells doubly infected by proviruses 11010 and 11010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_26_27 = list(
      analyte = "cells doubly infected by proviruses 11010 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_26_28 = list(
      analyte = "cells doubly infected by proviruses 11010 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_26_29 = list(
      analyte = "cells doubly infected by proviruses 11010 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_26_30 = list(
      analyte = "cells doubly infected by proviruses 11010 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_26_31 = list(
      analyte = "cells doubly infected by proviruses 11010 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_27_27 = list(
      analyte = "cells doubly infected by proviruses 11011 and 11011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_27_28 = list(
      analyte = "cells doubly infected by proviruses 11011 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_27_29 = list(
      analyte = "cells doubly infected by proviruses 11011 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_27_30 = list(
      analyte = "cells doubly infected by proviruses 11011 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_27_31 = list(
      analyte = "cells doubly infected by proviruses 11011 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_28_28 = list(
      analyte = "cells doubly infected by proviruses 11100 and 11100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_28_29 = list(
      analyte = "cells doubly infected by proviruses 11100 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_28_30 = list(
      analyte = "cells doubly infected by proviruses 11100 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_28_31 = list(
      analyte = "cells doubly infected by proviruses 11100 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_29_29 = list(
      analyte = "cells doubly infected by proviruses 11101 and 11101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_29_30 = list(
      analyte = "cells doubly infected by proviruses 11101 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_29_31 = list(
      analyte = "cells doubly infected by proviruses 11101 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_30_30 = list(
      analyte = "cells doubly infected by proviruses 11110 and 11110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_30_31 = list(
      analyte = "cells doubly infected by proviruses 11110 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_31_31 = list(
      analyte = "cells doubly infected by proviruses 11111 and 11111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_0 = list(
      analyte = "infectious homozygous virions, genome 00000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_1 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_2 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00000 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_1 = list(
      analyte = "infectious homozygous virions, genome 00001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_2 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 00010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 00011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 00100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 00101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00001 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_2 = list(
      analyte = "infectious homozygous virions, genome 00010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 00011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 00100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 00101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00010 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_3 = list(
      analyte = "infectious homozygous virions, genome 00011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 00100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 00101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00011 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_4 = list(
      analyte = "infectious homozygous virions, genome 00100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 00101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00100 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_5 = list(
      analyte = "infectious homozygous virions, genome 00101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00101 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_6 = list(
      analyte = "infectious homozygous virions, genome 00110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00110 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_7 = list(
      analyte = "infectious homozygous virions, genome 00111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 00111 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_8 = list(
      analyte = "infectious homozygous virions, genome 01000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01000 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_9 = list(
      analyte = "infectious homozygous virions, genome 01001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01001 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_10 = list(
      analyte = "infectious homozygous virions, genome 01010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01010 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_11 = list(
      analyte = "infectious homozygous virions, genome 01011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01011 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_12 = list(
      analyte = "infectious homozygous virions, genome 01100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01100 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_13 = list(
      analyte = "infectious homozygous virions, genome 01101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01101 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_14 = list(
      analyte = "infectious homozygous virions, genome 01110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01110 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_15 = list(
      analyte = "infectious homozygous virions, genome 01111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_16 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 01111 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_16 = list(
      analyte = "infectious homozygous virions, genome 10000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_17 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_16_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10000 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_17 = list(
      analyte = "infectious homozygous virions, genome 10001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_18 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_17_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10001 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_18 = list(
      analyte = "infectious homozygous virions, genome 10010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_19 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_18_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10010 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_19 = list(
      analyte = "infectious homozygous virions, genome 10011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_20 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_19_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10011 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_20 = list(
      analyte = "infectious homozygous virions, genome 10100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_21 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_20_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10100 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_21 = list(
      analyte = "infectious homozygous virions, genome 10101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_22 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_21_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10101 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_22 = list(
      analyte = "infectious homozygous virions, genome 10110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_23 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_22_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10110 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_23 = list(
      analyte = "infectious homozygous virions, genome 10111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_24 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_23_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 10111 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_24 = list(
      analyte = "infectious homozygous virions, genome 11000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_25 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_24_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11000 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_25 = list(
      analyte = "infectious homozygous virions, genome 11001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_26 = list(
      analyte = "infectious heterozygous virions carrying genomes 11001 and 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 11001 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 11001 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 11001 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 11001 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_25_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11001 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_26_26 = list(
      analyte = "infectious homozygous virions, genome 11010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_26_27 = list(
      analyte = "infectious heterozygous virions carrying genomes 11010 and 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_26_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 11010 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_26_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 11010 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_26_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 11010 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_26_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11010 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_27_27 = list(
      analyte = "infectious homozygous virions, genome 11011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_27_28 = list(
      analyte = "infectious heterozygous virions carrying genomes 11011 and 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_27_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 11011 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_27_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 11011 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_27_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11011 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_28_28 = list(
      analyte = "infectious homozygous virions, genome 11100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_28_29 = list(
      analyte = "infectious heterozygous virions carrying genomes 11100 and 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_28_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 11100 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_28_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11100 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_29_29 = list(
      analyte = "infectious homozygous virions, genome 11101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_29_30 = list(
      analyte = "infectious heterozygous virions carrying genomes 11101 and 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_29_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11101 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_30_30 = list(
      analyte = "infectious homozygous virions, genome 11110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_30_31 = list(
      analyte = "infectious heterozygous virions carrying genomes 11110 and 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_31_31 = list(
      analyte = "infectious homozygous virions, genome 11111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_noninf = list(
      analyte = "non-infectious virions (all genotypes, lumped)",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0 = list(
      analyte = "cumulative formation-rate integral R for genome 00000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0 = list(
      analyte = "survival-weighted integral I for genome 00000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1 = list(
      analyte = "cumulative formation-rate integral R for genome 00001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1 = list(
      analyte = "survival-weighted integral I for genome 00001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2 = list(
      analyte = "cumulative formation-rate integral R for genome 00010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2 = list(
      analyte = "survival-weighted integral I for genome 00010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3 = list(
      analyte = "cumulative formation-rate integral R for genome 00011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3 = list(
      analyte = "survival-weighted integral I for genome 00011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4 = list(
      analyte = "cumulative formation-rate integral R for genome 00100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4 = list(
      analyte = "survival-weighted integral I for genome 00100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5 = list(
      analyte = "cumulative formation-rate integral R for genome 00101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5 = list(
      analyte = "survival-weighted integral I for genome 00101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6 = list(
      analyte = "cumulative formation-rate integral R for genome 00110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6 = list(
      analyte = "survival-weighted integral I for genome 00110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7 = list(
      analyte = "cumulative formation-rate integral R for genome 00111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7 = list(
      analyte = "survival-weighted integral I for genome 00111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8 = list(
      analyte = "cumulative formation-rate integral R for genome 01000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8 = list(
      analyte = "survival-weighted integral I for genome 01000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9 = list(
      analyte = "cumulative formation-rate integral R for genome 01001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9 = list(
      analyte = "survival-weighted integral I for genome 01001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10 = list(
      analyte = "cumulative formation-rate integral R for genome 01010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10 = list(
      analyte = "survival-weighted integral I for genome 01010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11 = list(
      analyte = "cumulative formation-rate integral R for genome 01011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11 = list(
      analyte = "survival-weighted integral I for genome 01011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12 = list(
      analyte = "cumulative formation-rate integral R for genome 01100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12 = list(
      analyte = "survival-weighted integral I for genome 01100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13 = list(
      analyte = "cumulative formation-rate integral R for genome 01101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13 = list(
      analyte = "survival-weighted integral I for genome 01101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14 = list(
      analyte = "cumulative formation-rate integral R for genome 01110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14 = list(
      analyte = "survival-weighted integral I for genome 01110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15 = list(
      analyte = "cumulative formation-rate integral R for genome 01111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15 = list(
      analyte = "survival-weighted integral I for genome 01111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16 = list(
      analyte = "cumulative formation-rate integral R for genome 10000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16 = list(
      analyte = "survival-weighted integral I for genome 10000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17 = list(
      analyte = "cumulative formation-rate integral R for genome 10001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17 = list(
      analyte = "survival-weighted integral I for genome 10001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18 = list(
      analyte = "cumulative formation-rate integral R for genome 10010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18 = list(
      analyte = "survival-weighted integral I for genome 10010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19 = list(
      analyte = "cumulative formation-rate integral R for genome 10011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19 = list(
      analyte = "survival-weighted integral I for genome 10011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20 = list(
      analyte = "cumulative formation-rate integral R for genome 10100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20 = list(
      analyte = "survival-weighted integral I for genome 10100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21 = list(
      analyte = "cumulative formation-rate integral R for genome 10101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21 = list(
      analyte = "survival-weighted integral I for genome 10101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22 = list(
      analyte = "cumulative formation-rate integral R for genome 10110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22 = list(
      analyte = "survival-weighted integral I for genome 10110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23 = list(
      analyte = "cumulative formation-rate integral R for genome 10111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23 = list(
      analyte = "survival-weighted integral I for genome 10111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24 = list(
      analyte = "cumulative formation-rate integral R for genome 11000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24 = list(
      analyte = "survival-weighted integral I for genome 11000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25 = list(
      analyte = "cumulative formation-rate integral R for genome 11001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25 = list(
      analyte = "survival-weighted integral I for genome 11001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26 = list(
      analyte = "cumulative formation-rate integral R for genome 11010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26 = list(
      analyte = "survival-weighted integral I for genome 11010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_27 = list(
      analyte = "cumulative formation-rate integral R for genome 11011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_27 = list(
      analyte = "survival-weighted integral I for genome 11011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_28 = list(
      analyte = "cumulative formation-rate integral R for genome 11100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_28 = list(
      analyte = "survival-weighted integral I for genome 11100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_29 = list(
      analyte = "cumulative formation-rate integral R for genome 11101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_29 = list(
      analyte = "survival-weighted integral I for genome 11101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_30 = list(
      analyte = "cumulative formation-rate integral R for genome 11110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_30 = list(
      analyte = "survival-weighted integral I for genome 11110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_31 = list(
      analyte = "cumulative formation-rate integral R for genome 11111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_31 = list(
      analyte = "survival-weighted integral I for genome 11111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_0 = list(
      analyte = "waiting-time integral R for the 00000/00000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_0 = list(
      analyte = "waiting-time integral I for the 00000/00000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_1 = list(
      analyte = "waiting-time integral R for the 00000/00001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_1 = list(
      analyte = "waiting-time integral I for the 00000/00001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_2 = list(
      analyte = "waiting-time integral R for the 00000/00010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_2 = list(
      analyte = "waiting-time integral I for the 00000/00010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_3 = list(
      analyte = "waiting-time integral R for the 00000/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_3 = list(
      analyte = "waiting-time integral I for the 00000/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_4 = list(
      analyte = "waiting-time integral R for the 00000/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_4 = list(
      analyte = "waiting-time integral I for the 00000/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_5 = list(
      analyte = "waiting-time integral R for the 00000/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_5 = list(
      analyte = "waiting-time integral I for the 00000/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_6 = list(
      analyte = "waiting-time integral R for the 00000/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_6 = list(
      analyte = "waiting-time integral I for the 00000/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_7 = list(
      analyte = "waiting-time integral R for the 00000/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_7 = list(
      analyte = "waiting-time integral I for the 00000/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_8 = list(
      analyte = "waiting-time integral R for the 00000/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_8 = list(
      analyte = "waiting-time integral I for the 00000/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_9 = list(
      analyte = "waiting-time integral R for the 00000/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_9 = list(
      analyte = "waiting-time integral I for the 00000/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_10 = list(
      analyte = "waiting-time integral R for the 00000/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_10 = list(
      analyte = "waiting-time integral I for the 00000/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_11 = list(
      analyte = "waiting-time integral R for the 00000/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_11 = list(
      analyte = "waiting-time integral I for the 00000/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_12 = list(
      analyte = "waiting-time integral R for the 00000/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_12 = list(
      analyte = "waiting-time integral I for the 00000/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_13 = list(
      analyte = "waiting-time integral R for the 00000/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_13 = list(
      analyte = "waiting-time integral I for the 00000/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_14 = list(
      analyte = "waiting-time integral R for the 00000/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_14 = list(
      analyte = "waiting-time integral I for the 00000/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_15 = list(
      analyte = "waiting-time integral R for the 00000/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_15 = list(
      analyte = "waiting-time integral I for the 00000/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_16 = list(
      analyte = "waiting-time integral R for the 00000/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_16 = list(
      analyte = "waiting-time integral I for the 00000/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_17 = list(
      analyte = "waiting-time integral R for the 00000/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_17 = list(
      analyte = "waiting-time integral I for the 00000/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_18 = list(
      analyte = "waiting-time integral R for the 00000/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_18 = list(
      analyte = "waiting-time integral I for the 00000/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_19 = list(
      analyte = "waiting-time integral R for the 00000/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_19 = list(
      analyte = "waiting-time integral I for the 00000/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_20 = list(
      analyte = "waiting-time integral R for the 00000/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_20 = list(
      analyte = "waiting-time integral I for the 00000/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_21 = list(
      analyte = "waiting-time integral R for the 00000/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_21 = list(
      analyte = "waiting-time integral I for the 00000/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_22 = list(
      analyte = "waiting-time integral R for the 00000/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_22 = list(
      analyte = "waiting-time integral I for the 00000/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_23 = list(
      analyte = "waiting-time integral R for the 00000/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_23 = list(
      analyte = "waiting-time integral I for the 00000/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_24 = list(
      analyte = "waiting-time integral R for the 00000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_24 = list(
      analyte = "waiting-time integral I for the 00000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_25 = list(
      analyte = "waiting-time integral R for the 00000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_25 = list(
      analyte = "waiting-time integral I for the 00000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_26 = list(
      analyte = "waiting-time integral R for the 00000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_26 = list(
      analyte = "waiting-time integral I for the 00000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_27 = list(
      analyte = "waiting-time integral R for the 00000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_27 = list(
      analyte = "waiting-time integral I for the 00000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_28 = list(
      analyte = "waiting-time integral R for the 00000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_28 = list(
      analyte = "waiting-time integral I for the 00000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_29 = list(
      analyte = "waiting-time integral R for the 00000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_29 = list(
      analyte = "waiting-time integral I for the 00000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_30 = list(
      analyte = "waiting-time integral R for the 00000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_30 = list(
      analyte = "waiting-time integral I for the 00000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_31 = list(
      analyte = "waiting-time integral R for the 00000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_31 = list(
      analyte = "waiting-time integral I for the 00000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_1 = list(
      analyte = "waiting-time integral R for the 00001/00001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_1 = list(
      analyte = "waiting-time integral I for the 00001/00001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_2 = list(
      analyte = "waiting-time integral R for the 00001/00010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_2 = list(
      analyte = "waiting-time integral I for the 00001/00010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_3 = list(
      analyte = "waiting-time integral R for the 00001/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_3 = list(
      analyte = "waiting-time integral I for the 00001/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_4 = list(
      analyte = "waiting-time integral R for the 00001/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_4 = list(
      analyte = "waiting-time integral I for the 00001/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_5 = list(
      analyte = "waiting-time integral R for the 00001/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_5 = list(
      analyte = "waiting-time integral I for the 00001/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_6 = list(
      analyte = "waiting-time integral R for the 00001/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_6 = list(
      analyte = "waiting-time integral I for the 00001/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_7 = list(
      analyte = "waiting-time integral R for the 00001/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_7 = list(
      analyte = "waiting-time integral I for the 00001/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_8 = list(
      analyte = "waiting-time integral R for the 00001/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_8 = list(
      analyte = "waiting-time integral I for the 00001/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_9 = list(
      analyte = "waiting-time integral R for the 00001/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_9 = list(
      analyte = "waiting-time integral I for the 00001/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_10 = list(
      analyte = "waiting-time integral R for the 00001/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_10 = list(
      analyte = "waiting-time integral I for the 00001/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_11 = list(
      analyte = "waiting-time integral R for the 00001/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_11 = list(
      analyte = "waiting-time integral I for the 00001/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_12 = list(
      analyte = "waiting-time integral R for the 00001/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_12 = list(
      analyte = "waiting-time integral I for the 00001/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_13 = list(
      analyte = "waiting-time integral R for the 00001/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_13 = list(
      analyte = "waiting-time integral I for the 00001/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_14 = list(
      analyte = "waiting-time integral R for the 00001/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_14 = list(
      analyte = "waiting-time integral I for the 00001/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_15 = list(
      analyte = "waiting-time integral R for the 00001/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_15 = list(
      analyte = "waiting-time integral I for the 00001/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_16 = list(
      analyte = "waiting-time integral R for the 00001/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_16 = list(
      analyte = "waiting-time integral I for the 00001/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_17 = list(
      analyte = "waiting-time integral R for the 00001/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_17 = list(
      analyte = "waiting-time integral I for the 00001/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_18 = list(
      analyte = "waiting-time integral R for the 00001/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_18 = list(
      analyte = "waiting-time integral I for the 00001/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_19 = list(
      analyte = "waiting-time integral R for the 00001/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_19 = list(
      analyte = "waiting-time integral I for the 00001/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_20 = list(
      analyte = "waiting-time integral R for the 00001/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_20 = list(
      analyte = "waiting-time integral I for the 00001/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_21 = list(
      analyte = "waiting-time integral R for the 00001/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_21 = list(
      analyte = "waiting-time integral I for the 00001/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_22 = list(
      analyte = "waiting-time integral R for the 00001/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_22 = list(
      analyte = "waiting-time integral I for the 00001/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_23 = list(
      analyte = "waiting-time integral R for the 00001/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_23 = list(
      analyte = "waiting-time integral I for the 00001/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_24 = list(
      analyte = "waiting-time integral R for the 00001/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_24 = list(
      analyte = "waiting-time integral I for the 00001/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_25 = list(
      analyte = "waiting-time integral R for the 00001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_25 = list(
      analyte = "waiting-time integral I for the 00001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_26 = list(
      analyte = "waiting-time integral R for the 00001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_26 = list(
      analyte = "waiting-time integral I for the 00001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_27 = list(
      analyte = "waiting-time integral R for the 00001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_27 = list(
      analyte = "waiting-time integral I for the 00001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_28 = list(
      analyte = "waiting-time integral R for the 00001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_28 = list(
      analyte = "waiting-time integral I for the 00001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_29 = list(
      analyte = "waiting-time integral R for the 00001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_29 = list(
      analyte = "waiting-time integral I for the 00001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_30 = list(
      analyte = "waiting-time integral R for the 00001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_30 = list(
      analyte = "waiting-time integral I for the 00001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_31 = list(
      analyte = "waiting-time integral R for the 00001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_31 = list(
      analyte = "waiting-time integral I for the 00001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_2 = list(
      analyte = "waiting-time integral R for the 00010/00010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_2 = list(
      analyte = "waiting-time integral I for the 00010/00010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_3 = list(
      analyte = "waiting-time integral R for the 00010/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_3 = list(
      analyte = "waiting-time integral I for the 00010/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_4 = list(
      analyte = "waiting-time integral R for the 00010/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_4 = list(
      analyte = "waiting-time integral I for the 00010/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_5 = list(
      analyte = "waiting-time integral R for the 00010/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_5 = list(
      analyte = "waiting-time integral I for the 00010/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_6 = list(
      analyte = "waiting-time integral R for the 00010/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_6 = list(
      analyte = "waiting-time integral I for the 00010/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_7 = list(
      analyte = "waiting-time integral R for the 00010/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_7 = list(
      analyte = "waiting-time integral I for the 00010/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_8 = list(
      analyte = "waiting-time integral R for the 00010/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_8 = list(
      analyte = "waiting-time integral I for the 00010/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_9 = list(
      analyte = "waiting-time integral R for the 00010/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_9 = list(
      analyte = "waiting-time integral I for the 00010/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_10 = list(
      analyte = "waiting-time integral R for the 00010/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_10 = list(
      analyte = "waiting-time integral I for the 00010/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_11 = list(
      analyte = "waiting-time integral R for the 00010/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_11 = list(
      analyte = "waiting-time integral I for the 00010/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_12 = list(
      analyte = "waiting-time integral R for the 00010/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_12 = list(
      analyte = "waiting-time integral I for the 00010/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_13 = list(
      analyte = "waiting-time integral R for the 00010/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_13 = list(
      analyte = "waiting-time integral I for the 00010/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_14 = list(
      analyte = "waiting-time integral R for the 00010/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_14 = list(
      analyte = "waiting-time integral I for the 00010/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_15 = list(
      analyte = "waiting-time integral R for the 00010/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_15 = list(
      analyte = "waiting-time integral I for the 00010/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_16 = list(
      analyte = "waiting-time integral R for the 00010/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_16 = list(
      analyte = "waiting-time integral I for the 00010/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_17 = list(
      analyte = "waiting-time integral R for the 00010/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_17 = list(
      analyte = "waiting-time integral I for the 00010/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_18 = list(
      analyte = "waiting-time integral R for the 00010/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_18 = list(
      analyte = "waiting-time integral I for the 00010/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_19 = list(
      analyte = "waiting-time integral R for the 00010/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_19 = list(
      analyte = "waiting-time integral I for the 00010/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_20 = list(
      analyte = "waiting-time integral R for the 00010/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_20 = list(
      analyte = "waiting-time integral I for the 00010/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_21 = list(
      analyte = "waiting-time integral R for the 00010/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_21 = list(
      analyte = "waiting-time integral I for the 00010/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_22 = list(
      analyte = "waiting-time integral R for the 00010/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_22 = list(
      analyte = "waiting-time integral I for the 00010/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_23 = list(
      analyte = "waiting-time integral R for the 00010/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_23 = list(
      analyte = "waiting-time integral I for the 00010/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_24 = list(
      analyte = "waiting-time integral R for the 00010/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_24 = list(
      analyte = "waiting-time integral I for the 00010/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_25 = list(
      analyte = "waiting-time integral R for the 00010/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_25 = list(
      analyte = "waiting-time integral I for the 00010/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_26 = list(
      analyte = "waiting-time integral R for the 00010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_26 = list(
      analyte = "waiting-time integral I for the 00010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_27 = list(
      analyte = "waiting-time integral R for the 00010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_27 = list(
      analyte = "waiting-time integral I for the 00010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_28 = list(
      analyte = "waiting-time integral R for the 00010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_28 = list(
      analyte = "waiting-time integral I for the 00010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_29 = list(
      analyte = "waiting-time integral R for the 00010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_29 = list(
      analyte = "waiting-time integral I for the 00010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_30 = list(
      analyte = "waiting-time integral R for the 00010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_30 = list(
      analyte = "waiting-time integral I for the 00010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_31 = list(
      analyte = "waiting-time integral R for the 00010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_31 = list(
      analyte = "waiting-time integral I for the 00010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_3 = list(
      analyte = "waiting-time integral R for the 00011/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_3 = list(
      analyte = "waiting-time integral I for the 00011/00011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_4 = list(
      analyte = "waiting-time integral R for the 00011/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_4 = list(
      analyte = "waiting-time integral I for the 00011/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_5 = list(
      analyte = "waiting-time integral R for the 00011/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_5 = list(
      analyte = "waiting-time integral I for the 00011/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_6 = list(
      analyte = "waiting-time integral R for the 00011/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_6 = list(
      analyte = "waiting-time integral I for the 00011/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_7 = list(
      analyte = "waiting-time integral R for the 00011/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_7 = list(
      analyte = "waiting-time integral I for the 00011/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_8 = list(
      analyte = "waiting-time integral R for the 00011/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_8 = list(
      analyte = "waiting-time integral I for the 00011/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_9 = list(
      analyte = "waiting-time integral R for the 00011/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_9 = list(
      analyte = "waiting-time integral I for the 00011/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_10 = list(
      analyte = "waiting-time integral R for the 00011/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_10 = list(
      analyte = "waiting-time integral I for the 00011/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_11 = list(
      analyte = "waiting-time integral R for the 00011/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_11 = list(
      analyte = "waiting-time integral I for the 00011/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_12 = list(
      analyte = "waiting-time integral R for the 00011/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_12 = list(
      analyte = "waiting-time integral I for the 00011/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_13 = list(
      analyte = "waiting-time integral R for the 00011/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_13 = list(
      analyte = "waiting-time integral I for the 00011/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_14 = list(
      analyte = "waiting-time integral R for the 00011/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_14 = list(
      analyte = "waiting-time integral I for the 00011/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_15 = list(
      analyte = "waiting-time integral R for the 00011/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_15 = list(
      analyte = "waiting-time integral I for the 00011/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_16 = list(
      analyte = "waiting-time integral R for the 00011/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_16 = list(
      analyte = "waiting-time integral I for the 00011/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_17 = list(
      analyte = "waiting-time integral R for the 00011/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_17 = list(
      analyte = "waiting-time integral I for the 00011/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_18 = list(
      analyte = "waiting-time integral R for the 00011/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_18 = list(
      analyte = "waiting-time integral I for the 00011/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_19 = list(
      analyte = "waiting-time integral R for the 00011/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_19 = list(
      analyte = "waiting-time integral I for the 00011/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_20 = list(
      analyte = "waiting-time integral R for the 00011/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_20 = list(
      analyte = "waiting-time integral I for the 00011/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_21 = list(
      analyte = "waiting-time integral R for the 00011/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_21 = list(
      analyte = "waiting-time integral I for the 00011/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_22 = list(
      analyte = "waiting-time integral R for the 00011/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_22 = list(
      analyte = "waiting-time integral I for the 00011/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_23 = list(
      analyte = "waiting-time integral R for the 00011/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_23 = list(
      analyte = "waiting-time integral I for the 00011/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_24 = list(
      analyte = "waiting-time integral R for the 00011/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_24 = list(
      analyte = "waiting-time integral I for the 00011/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_25 = list(
      analyte = "waiting-time integral R for the 00011/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_25 = list(
      analyte = "waiting-time integral I for the 00011/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_26 = list(
      analyte = "waiting-time integral R for the 00011/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_26 = list(
      analyte = "waiting-time integral I for the 00011/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_27 = list(
      analyte = "waiting-time integral R for the 00011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_27 = list(
      analyte = "waiting-time integral I for the 00011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_28 = list(
      analyte = "waiting-time integral R for the 00011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_28 = list(
      analyte = "waiting-time integral I for the 00011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_29 = list(
      analyte = "waiting-time integral R for the 00011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_29 = list(
      analyte = "waiting-time integral I for the 00011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_30 = list(
      analyte = "waiting-time integral R for the 00011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_30 = list(
      analyte = "waiting-time integral I for the 00011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_31 = list(
      analyte = "waiting-time integral R for the 00011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_31 = list(
      analyte = "waiting-time integral I for the 00011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_4 = list(
      analyte = "waiting-time integral R for the 00100/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_4 = list(
      analyte = "waiting-time integral I for the 00100/00100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_5 = list(
      analyte = "waiting-time integral R for the 00100/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_5 = list(
      analyte = "waiting-time integral I for the 00100/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_6 = list(
      analyte = "waiting-time integral R for the 00100/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_6 = list(
      analyte = "waiting-time integral I for the 00100/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_7 = list(
      analyte = "waiting-time integral R for the 00100/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_7 = list(
      analyte = "waiting-time integral I for the 00100/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_8 = list(
      analyte = "waiting-time integral R for the 00100/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_8 = list(
      analyte = "waiting-time integral I for the 00100/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_9 = list(
      analyte = "waiting-time integral R for the 00100/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_9 = list(
      analyte = "waiting-time integral I for the 00100/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_10 = list(
      analyte = "waiting-time integral R for the 00100/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_10 = list(
      analyte = "waiting-time integral I for the 00100/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_11 = list(
      analyte = "waiting-time integral R for the 00100/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_11 = list(
      analyte = "waiting-time integral I for the 00100/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_12 = list(
      analyte = "waiting-time integral R for the 00100/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_12 = list(
      analyte = "waiting-time integral I for the 00100/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_13 = list(
      analyte = "waiting-time integral R for the 00100/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_13 = list(
      analyte = "waiting-time integral I for the 00100/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_14 = list(
      analyte = "waiting-time integral R for the 00100/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_14 = list(
      analyte = "waiting-time integral I for the 00100/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_15 = list(
      analyte = "waiting-time integral R for the 00100/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_15 = list(
      analyte = "waiting-time integral I for the 00100/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_16 = list(
      analyte = "waiting-time integral R for the 00100/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_16 = list(
      analyte = "waiting-time integral I for the 00100/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_17 = list(
      analyte = "waiting-time integral R for the 00100/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_17 = list(
      analyte = "waiting-time integral I for the 00100/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_18 = list(
      analyte = "waiting-time integral R for the 00100/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_18 = list(
      analyte = "waiting-time integral I for the 00100/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_19 = list(
      analyte = "waiting-time integral R for the 00100/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_19 = list(
      analyte = "waiting-time integral I for the 00100/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_20 = list(
      analyte = "waiting-time integral R for the 00100/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_20 = list(
      analyte = "waiting-time integral I for the 00100/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_21 = list(
      analyte = "waiting-time integral R for the 00100/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_21 = list(
      analyte = "waiting-time integral I for the 00100/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_22 = list(
      analyte = "waiting-time integral R for the 00100/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_22 = list(
      analyte = "waiting-time integral I for the 00100/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_23 = list(
      analyte = "waiting-time integral R for the 00100/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_23 = list(
      analyte = "waiting-time integral I for the 00100/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_24 = list(
      analyte = "waiting-time integral R for the 00100/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_24 = list(
      analyte = "waiting-time integral I for the 00100/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_25 = list(
      analyte = "waiting-time integral R for the 00100/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_25 = list(
      analyte = "waiting-time integral I for the 00100/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_26 = list(
      analyte = "waiting-time integral R for the 00100/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_26 = list(
      analyte = "waiting-time integral I for the 00100/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_27 = list(
      analyte = "waiting-time integral R for the 00100/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_27 = list(
      analyte = "waiting-time integral I for the 00100/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_28 = list(
      analyte = "waiting-time integral R for the 00100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_28 = list(
      analyte = "waiting-time integral I for the 00100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_29 = list(
      analyte = "waiting-time integral R for the 00100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_29 = list(
      analyte = "waiting-time integral I for the 00100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_30 = list(
      analyte = "waiting-time integral R for the 00100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_30 = list(
      analyte = "waiting-time integral I for the 00100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_31 = list(
      analyte = "waiting-time integral R for the 00100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_31 = list(
      analyte = "waiting-time integral I for the 00100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_5 = list(
      analyte = "waiting-time integral R for the 00101/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_5 = list(
      analyte = "waiting-time integral I for the 00101/00101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_6 = list(
      analyte = "waiting-time integral R for the 00101/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_6 = list(
      analyte = "waiting-time integral I for the 00101/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_7 = list(
      analyte = "waiting-time integral R for the 00101/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_7 = list(
      analyte = "waiting-time integral I for the 00101/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_8 = list(
      analyte = "waiting-time integral R for the 00101/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_8 = list(
      analyte = "waiting-time integral I for the 00101/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_9 = list(
      analyte = "waiting-time integral R for the 00101/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_9 = list(
      analyte = "waiting-time integral I for the 00101/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_10 = list(
      analyte = "waiting-time integral R for the 00101/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_10 = list(
      analyte = "waiting-time integral I for the 00101/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_11 = list(
      analyte = "waiting-time integral R for the 00101/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_11 = list(
      analyte = "waiting-time integral I for the 00101/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_12 = list(
      analyte = "waiting-time integral R for the 00101/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_12 = list(
      analyte = "waiting-time integral I for the 00101/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_13 = list(
      analyte = "waiting-time integral R for the 00101/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_13 = list(
      analyte = "waiting-time integral I for the 00101/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_14 = list(
      analyte = "waiting-time integral R for the 00101/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_14 = list(
      analyte = "waiting-time integral I for the 00101/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_15 = list(
      analyte = "waiting-time integral R for the 00101/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_15 = list(
      analyte = "waiting-time integral I for the 00101/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_16 = list(
      analyte = "waiting-time integral R for the 00101/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_16 = list(
      analyte = "waiting-time integral I for the 00101/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_17 = list(
      analyte = "waiting-time integral R for the 00101/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_17 = list(
      analyte = "waiting-time integral I for the 00101/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_18 = list(
      analyte = "waiting-time integral R for the 00101/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_18 = list(
      analyte = "waiting-time integral I for the 00101/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_19 = list(
      analyte = "waiting-time integral R for the 00101/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_19 = list(
      analyte = "waiting-time integral I for the 00101/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_20 = list(
      analyte = "waiting-time integral R for the 00101/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_20 = list(
      analyte = "waiting-time integral I for the 00101/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_21 = list(
      analyte = "waiting-time integral R for the 00101/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_21 = list(
      analyte = "waiting-time integral I for the 00101/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_22 = list(
      analyte = "waiting-time integral R for the 00101/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_22 = list(
      analyte = "waiting-time integral I for the 00101/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_23 = list(
      analyte = "waiting-time integral R for the 00101/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_23 = list(
      analyte = "waiting-time integral I for the 00101/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_24 = list(
      analyte = "waiting-time integral R for the 00101/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_24 = list(
      analyte = "waiting-time integral I for the 00101/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_25 = list(
      analyte = "waiting-time integral R for the 00101/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_25 = list(
      analyte = "waiting-time integral I for the 00101/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_26 = list(
      analyte = "waiting-time integral R for the 00101/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_26 = list(
      analyte = "waiting-time integral I for the 00101/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_27 = list(
      analyte = "waiting-time integral R for the 00101/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_27 = list(
      analyte = "waiting-time integral I for the 00101/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_28 = list(
      analyte = "waiting-time integral R for the 00101/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_28 = list(
      analyte = "waiting-time integral I for the 00101/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_29 = list(
      analyte = "waiting-time integral R for the 00101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_29 = list(
      analyte = "waiting-time integral I for the 00101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_30 = list(
      analyte = "waiting-time integral R for the 00101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_30 = list(
      analyte = "waiting-time integral I for the 00101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_31 = list(
      analyte = "waiting-time integral R for the 00101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_31 = list(
      analyte = "waiting-time integral I for the 00101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_6 = list(
      analyte = "waiting-time integral R for the 00110/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_6 = list(
      analyte = "waiting-time integral I for the 00110/00110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_7 = list(
      analyte = "waiting-time integral R for the 00110/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_7 = list(
      analyte = "waiting-time integral I for the 00110/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_8 = list(
      analyte = "waiting-time integral R for the 00110/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_8 = list(
      analyte = "waiting-time integral I for the 00110/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_9 = list(
      analyte = "waiting-time integral R for the 00110/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_9 = list(
      analyte = "waiting-time integral I for the 00110/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_10 = list(
      analyte = "waiting-time integral R for the 00110/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_10 = list(
      analyte = "waiting-time integral I for the 00110/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_11 = list(
      analyte = "waiting-time integral R for the 00110/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_11 = list(
      analyte = "waiting-time integral I for the 00110/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_12 = list(
      analyte = "waiting-time integral R for the 00110/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_12 = list(
      analyte = "waiting-time integral I for the 00110/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_13 = list(
      analyte = "waiting-time integral R for the 00110/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_13 = list(
      analyte = "waiting-time integral I for the 00110/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_14 = list(
      analyte = "waiting-time integral R for the 00110/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_14 = list(
      analyte = "waiting-time integral I for the 00110/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_15 = list(
      analyte = "waiting-time integral R for the 00110/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_15 = list(
      analyte = "waiting-time integral I for the 00110/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_16 = list(
      analyte = "waiting-time integral R for the 00110/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_16 = list(
      analyte = "waiting-time integral I for the 00110/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_17 = list(
      analyte = "waiting-time integral R for the 00110/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_17 = list(
      analyte = "waiting-time integral I for the 00110/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_18 = list(
      analyte = "waiting-time integral R for the 00110/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_18 = list(
      analyte = "waiting-time integral I for the 00110/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_19 = list(
      analyte = "waiting-time integral R for the 00110/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_19 = list(
      analyte = "waiting-time integral I for the 00110/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_20 = list(
      analyte = "waiting-time integral R for the 00110/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_20 = list(
      analyte = "waiting-time integral I for the 00110/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_21 = list(
      analyte = "waiting-time integral R for the 00110/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_21 = list(
      analyte = "waiting-time integral I for the 00110/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_22 = list(
      analyte = "waiting-time integral R for the 00110/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_22 = list(
      analyte = "waiting-time integral I for the 00110/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_23 = list(
      analyte = "waiting-time integral R for the 00110/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_23 = list(
      analyte = "waiting-time integral I for the 00110/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_24 = list(
      analyte = "waiting-time integral R for the 00110/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_24 = list(
      analyte = "waiting-time integral I for the 00110/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_25 = list(
      analyte = "waiting-time integral R for the 00110/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_25 = list(
      analyte = "waiting-time integral I for the 00110/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_26 = list(
      analyte = "waiting-time integral R for the 00110/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_26 = list(
      analyte = "waiting-time integral I for the 00110/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_27 = list(
      analyte = "waiting-time integral R for the 00110/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_27 = list(
      analyte = "waiting-time integral I for the 00110/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_28 = list(
      analyte = "waiting-time integral R for the 00110/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_28 = list(
      analyte = "waiting-time integral I for the 00110/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_29 = list(
      analyte = "waiting-time integral R for the 00110/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_29 = list(
      analyte = "waiting-time integral I for the 00110/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_30 = list(
      analyte = "waiting-time integral R for the 00110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_30 = list(
      analyte = "waiting-time integral I for the 00110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_31 = list(
      analyte = "waiting-time integral R for the 00110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_31 = list(
      analyte = "waiting-time integral I for the 00110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_7 = list(
      analyte = "waiting-time integral R for the 00111/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_7 = list(
      analyte = "waiting-time integral I for the 00111/00111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_8 = list(
      analyte = "waiting-time integral R for the 00111/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_8 = list(
      analyte = "waiting-time integral I for the 00111/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_9 = list(
      analyte = "waiting-time integral R for the 00111/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_9 = list(
      analyte = "waiting-time integral I for the 00111/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_10 = list(
      analyte = "waiting-time integral R for the 00111/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_10 = list(
      analyte = "waiting-time integral I for the 00111/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_11 = list(
      analyte = "waiting-time integral R for the 00111/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_11 = list(
      analyte = "waiting-time integral I for the 00111/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_12 = list(
      analyte = "waiting-time integral R for the 00111/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_12 = list(
      analyte = "waiting-time integral I for the 00111/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_13 = list(
      analyte = "waiting-time integral R for the 00111/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_13 = list(
      analyte = "waiting-time integral I for the 00111/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_14 = list(
      analyte = "waiting-time integral R for the 00111/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_14 = list(
      analyte = "waiting-time integral I for the 00111/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_15 = list(
      analyte = "waiting-time integral R for the 00111/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_15 = list(
      analyte = "waiting-time integral I for the 00111/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_16 = list(
      analyte = "waiting-time integral R for the 00111/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_16 = list(
      analyte = "waiting-time integral I for the 00111/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_17 = list(
      analyte = "waiting-time integral R for the 00111/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_17 = list(
      analyte = "waiting-time integral I for the 00111/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_18 = list(
      analyte = "waiting-time integral R for the 00111/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_18 = list(
      analyte = "waiting-time integral I for the 00111/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_19 = list(
      analyte = "waiting-time integral R for the 00111/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_19 = list(
      analyte = "waiting-time integral I for the 00111/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_20 = list(
      analyte = "waiting-time integral R for the 00111/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_20 = list(
      analyte = "waiting-time integral I for the 00111/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_21 = list(
      analyte = "waiting-time integral R for the 00111/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_21 = list(
      analyte = "waiting-time integral I for the 00111/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_22 = list(
      analyte = "waiting-time integral R for the 00111/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_22 = list(
      analyte = "waiting-time integral I for the 00111/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_23 = list(
      analyte = "waiting-time integral R for the 00111/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_23 = list(
      analyte = "waiting-time integral I for the 00111/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_24 = list(
      analyte = "waiting-time integral R for the 00111/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_24 = list(
      analyte = "waiting-time integral I for the 00111/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_25 = list(
      analyte = "waiting-time integral R for the 00111/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_25 = list(
      analyte = "waiting-time integral I for the 00111/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_26 = list(
      analyte = "waiting-time integral R for the 00111/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_26 = list(
      analyte = "waiting-time integral I for the 00111/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_27 = list(
      analyte = "waiting-time integral R for the 00111/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_27 = list(
      analyte = "waiting-time integral I for the 00111/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_28 = list(
      analyte = "waiting-time integral R for the 00111/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_28 = list(
      analyte = "waiting-time integral I for the 00111/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_29 = list(
      analyte = "waiting-time integral R for the 00111/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_29 = list(
      analyte = "waiting-time integral I for the 00111/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_30 = list(
      analyte = "waiting-time integral R for the 00111/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_30 = list(
      analyte = "waiting-time integral I for the 00111/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_31 = list(
      analyte = "waiting-time integral R for the 00111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_31 = list(
      analyte = "waiting-time integral I for the 00111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_8 = list(
      analyte = "waiting-time integral R for the 01000/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_8 = list(
      analyte = "waiting-time integral I for the 01000/01000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_9 = list(
      analyte = "waiting-time integral R for the 01000/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_9 = list(
      analyte = "waiting-time integral I for the 01000/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_10 = list(
      analyte = "waiting-time integral R for the 01000/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_10 = list(
      analyte = "waiting-time integral I for the 01000/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_11 = list(
      analyte = "waiting-time integral R for the 01000/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_11 = list(
      analyte = "waiting-time integral I for the 01000/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_12 = list(
      analyte = "waiting-time integral R for the 01000/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_12 = list(
      analyte = "waiting-time integral I for the 01000/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_13 = list(
      analyte = "waiting-time integral R for the 01000/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_13 = list(
      analyte = "waiting-time integral I for the 01000/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_14 = list(
      analyte = "waiting-time integral R for the 01000/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_14 = list(
      analyte = "waiting-time integral I for the 01000/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_15 = list(
      analyte = "waiting-time integral R for the 01000/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_15 = list(
      analyte = "waiting-time integral I for the 01000/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_16 = list(
      analyte = "waiting-time integral R for the 01000/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_16 = list(
      analyte = "waiting-time integral I for the 01000/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_17 = list(
      analyte = "waiting-time integral R for the 01000/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_17 = list(
      analyte = "waiting-time integral I for the 01000/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_18 = list(
      analyte = "waiting-time integral R for the 01000/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_18 = list(
      analyte = "waiting-time integral I for the 01000/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_19 = list(
      analyte = "waiting-time integral R for the 01000/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_19 = list(
      analyte = "waiting-time integral I for the 01000/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_20 = list(
      analyte = "waiting-time integral R for the 01000/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_20 = list(
      analyte = "waiting-time integral I for the 01000/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_21 = list(
      analyte = "waiting-time integral R for the 01000/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_21 = list(
      analyte = "waiting-time integral I for the 01000/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_22 = list(
      analyte = "waiting-time integral R for the 01000/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_22 = list(
      analyte = "waiting-time integral I for the 01000/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_23 = list(
      analyte = "waiting-time integral R for the 01000/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_23 = list(
      analyte = "waiting-time integral I for the 01000/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_24 = list(
      analyte = "waiting-time integral R for the 01000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_24 = list(
      analyte = "waiting-time integral I for the 01000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_25 = list(
      analyte = "waiting-time integral R for the 01000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_25 = list(
      analyte = "waiting-time integral I for the 01000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_26 = list(
      analyte = "waiting-time integral R for the 01000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_26 = list(
      analyte = "waiting-time integral I for the 01000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_27 = list(
      analyte = "waiting-time integral R for the 01000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_27 = list(
      analyte = "waiting-time integral I for the 01000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_28 = list(
      analyte = "waiting-time integral R for the 01000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_28 = list(
      analyte = "waiting-time integral I for the 01000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_29 = list(
      analyte = "waiting-time integral R for the 01000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_29 = list(
      analyte = "waiting-time integral I for the 01000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_30 = list(
      analyte = "waiting-time integral R for the 01000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_30 = list(
      analyte = "waiting-time integral I for the 01000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_31 = list(
      analyte = "waiting-time integral R for the 01000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_31 = list(
      analyte = "waiting-time integral I for the 01000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_9 = list(
      analyte = "waiting-time integral R for the 01001/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_9 = list(
      analyte = "waiting-time integral I for the 01001/01001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_10 = list(
      analyte = "waiting-time integral R for the 01001/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_10 = list(
      analyte = "waiting-time integral I for the 01001/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_11 = list(
      analyte = "waiting-time integral R for the 01001/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_11 = list(
      analyte = "waiting-time integral I for the 01001/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_12 = list(
      analyte = "waiting-time integral R for the 01001/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_12 = list(
      analyte = "waiting-time integral I for the 01001/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_13 = list(
      analyte = "waiting-time integral R for the 01001/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_13 = list(
      analyte = "waiting-time integral I for the 01001/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_14 = list(
      analyte = "waiting-time integral R for the 01001/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_14 = list(
      analyte = "waiting-time integral I for the 01001/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_15 = list(
      analyte = "waiting-time integral R for the 01001/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_15 = list(
      analyte = "waiting-time integral I for the 01001/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_16 = list(
      analyte = "waiting-time integral R for the 01001/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_16 = list(
      analyte = "waiting-time integral I for the 01001/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_17 = list(
      analyte = "waiting-time integral R for the 01001/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_17 = list(
      analyte = "waiting-time integral I for the 01001/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_18 = list(
      analyte = "waiting-time integral R for the 01001/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_18 = list(
      analyte = "waiting-time integral I for the 01001/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_19 = list(
      analyte = "waiting-time integral R for the 01001/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_19 = list(
      analyte = "waiting-time integral I for the 01001/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_20 = list(
      analyte = "waiting-time integral R for the 01001/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_20 = list(
      analyte = "waiting-time integral I for the 01001/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_21 = list(
      analyte = "waiting-time integral R for the 01001/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_21 = list(
      analyte = "waiting-time integral I for the 01001/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_22 = list(
      analyte = "waiting-time integral R for the 01001/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_22 = list(
      analyte = "waiting-time integral I for the 01001/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_23 = list(
      analyte = "waiting-time integral R for the 01001/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_23 = list(
      analyte = "waiting-time integral I for the 01001/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_24 = list(
      analyte = "waiting-time integral R for the 01001/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_24 = list(
      analyte = "waiting-time integral I for the 01001/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_25 = list(
      analyte = "waiting-time integral R for the 01001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_25 = list(
      analyte = "waiting-time integral I for the 01001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_26 = list(
      analyte = "waiting-time integral R for the 01001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_26 = list(
      analyte = "waiting-time integral I for the 01001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_27 = list(
      analyte = "waiting-time integral R for the 01001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_27 = list(
      analyte = "waiting-time integral I for the 01001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_28 = list(
      analyte = "waiting-time integral R for the 01001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_28 = list(
      analyte = "waiting-time integral I for the 01001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_29 = list(
      analyte = "waiting-time integral R for the 01001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_29 = list(
      analyte = "waiting-time integral I for the 01001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_30 = list(
      analyte = "waiting-time integral R for the 01001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_30 = list(
      analyte = "waiting-time integral I for the 01001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_31 = list(
      analyte = "waiting-time integral R for the 01001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_31 = list(
      analyte = "waiting-time integral I for the 01001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_10 = list(
      analyte = "waiting-time integral R for the 01010/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_10 = list(
      analyte = "waiting-time integral I for the 01010/01010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_11 = list(
      analyte = "waiting-time integral R for the 01010/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_11 = list(
      analyte = "waiting-time integral I for the 01010/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_12 = list(
      analyte = "waiting-time integral R for the 01010/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_12 = list(
      analyte = "waiting-time integral I for the 01010/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_13 = list(
      analyte = "waiting-time integral R for the 01010/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_13 = list(
      analyte = "waiting-time integral I for the 01010/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_14 = list(
      analyte = "waiting-time integral R for the 01010/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_14 = list(
      analyte = "waiting-time integral I for the 01010/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_15 = list(
      analyte = "waiting-time integral R for the 01010/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_15 = list(
      analyte = "waiting-time integral I for the 01010/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_16 = list(
      analyte = "waiting-time integral R for the 01010/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_16 = list(
      analyte = "waiting-time integral I for the 01010/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_17 = list(
      analyte = "waiting-time integral R for the 01010/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_17 = list(
      analyte = "waiting-time integral I for the 01010/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_18 = list(
      analyte = "waiting-time integral R for the 01010/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_18 = list(
      analyte = "waiting-time integral I for the 01010/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_19 = list(
      analyte = "waiting-time integral R for the 01010/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_19 = list(
      analyte = "waiting-time integral I for the 01010/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_20 = list(
      analyte = "waiting-time integral R for the 01010/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_20 = list(
      analyte = "waiting-time integral I for the 01010/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_21 = list(
      analyte = "waiting-time integral R for the 01010/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_21 = list(
      analyte = "waiting-time integral I for the 01010/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_22 = list(
      analyte = "waiting-time integral R for the 01010/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_22 = list(
      analyte = "waiting-time integral I for the 01010/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_23 = list(
      analyte = "waiting-time integral R for the 01010/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_23 = list(
      analyte = "waiting-time integral I for the 01010/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_24 = list(
      analyte = "waiting-time integral R for the 01010/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_24 = list(
      analyte = "waiting-time integral I for the 01010/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_25 = list(
      analyte = "waiting-time integral R for the 01010/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_25 = list(
      analyte = "waiting-time integral I for the 01010/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_26 = list(
      analyte = "waiting-time integral R for the 01010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_26 = list(
      analyte = "waiting-time integral I for the 01010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_27 = list(
      analyte = "waiting-time integral R for the 01010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_27 = list(
      analyte = "waiting-time integral I for the 01010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_28 = list(
      analyte = "waiting-time integral R for the 01010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_28 = list(
      analyte = "waiting-time integral I for the 01010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_29 = list(
      analyte = "waiting-time integral R for the 01010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_29 = list(
      analyte = "waiting-time integral I for the 01010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_30 = list(
      analyte = "waiting-time integral R for the 01010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_30 = list(
      analyte = "waiting-time integral I for the 01010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_31 = list(
      analyte = "waiting-time integral R for the 01010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_31 = list(
      analyte = "waiting-time integral I for the 01010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_11 = list(
      analyte = "waiting-time integral R for the 01011/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_11 = list(
      analyte = "waiting-time integral I for the 01011/01011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_12 = list(
      analyte = "waiting-time integral R for the 01011/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_12 = list(
      analyte = "waiting-time integral I for the 01011/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_13 = list(
      analyte = "waiting-time integral R for the 01011/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_13 = list(
      analyte = "waiting-time integral I for the 01011/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_14 = list(
      analyte = "waiting-time integral R for the 01011/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_14 = list(
      analyte = "waiting-time integral I for the 01011/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_15 = list(
      analyte = "waiting-time integral R for the 01011/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_15 = list(
      analyte = "waiting-time integral I for the 01011/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_16 = list(
      analyte = "waiting-time integral R for the 01011/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_16 = list(
      analyte = "waiting-time integral I for the 01011/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_17 = list(
      analyte = "waiting-time integral R for the 01011/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_17 = list(
      analyte = "waiting-time integral I for the 01011/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_18 = list(
      analyte = "waiting-time integral R for the 01011/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_18 = list(
      analyte = "waiting-time integral I for the 01011/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_19 = list(
      analyte = "waiting-time integral R for the 01011/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_19 = list(
      analyte = "waiting-time integral I for the 01011/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_20 = list(
      analyte = "waiting-time integral R for the 01011/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_20 = list(
      analyte = "waiting-time integral I for the 01011/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_21 = list(
      analyte = "waiting-time integral R for the 01011/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_21 = list(
      analyte = "waiting-time integral I for the 01011/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_22 = list(
      analyte = "waiting-time integral R for the 01011/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_22 = list(
      analyte = "waiting-time integral I for the 01011/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_23 = list(
      analyte = "waiting-time integral R for the 01011/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_23 = list(
      analyte = "waiting-time integral I for the 01011/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_24 = list(
      analyte = "waiting-time integral R for the 01011/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_24 = list(
      analyte = "waiting-time integral I for the 01011/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_25 = list(
      analyte = "waiting-time integral R for the 01011/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_25 = list(
      analyte = "waiting-time integral I for the 01011/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_26 = list(
      analyte = "waiting-time integral R for the 01011/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_26 = list(
      analyte = "waiting-time integral I for the 01011/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_27 = list(
      analyte = "waiting-time integral R for the 01011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_27 = list(
      analyte = "waiting-time integral I for the 01011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_28 = list(
      analyte = "waiting-time integral R for the 01011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_28 = list(
      analyte = "waiting-time integral I for the 01011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_29 = list(
      analyte = "waiting-time integral R for the 01011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_29 = list(
      analyte = "waiting-time integral I for the 01011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_30 = list(
      analyte = "waiting-time integral R for the 01011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_30 = list(
      analyte = "waiting-time integral I for the 01011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_31 = list(
      analyte = "waiting-time integral R for the 01011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_31 = list(
      analyte = "waiting-time integral I for the 01011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_12 = list(
      analyte = "waiting-time integral R for the 01100/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_12 = list(
      analyte = "waiting-time integral I for the 01100/01100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_13 = list(
      analyte = "waiting-time integral R for the 01100/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_13 = list(
      analyte = "waiting-time integral I for the 01100/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_14 = list(
      analyte = "waiting-time integral R for the 01100/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_14 = list(
      analyte = "waiting-time integral I for the 01100/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_15 = list(
      analyte = "waiting-time integral R for the 01100/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_15 = list(
      analyte = "waiting-time integral I for the 01100/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_16 = list(
      analyte = "waiting-time integral R for the 01100/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_16 = list(
      analyte = "waiting-time integral I for the 01100/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_17 = list(
      analyte = "waiting-time integral R for the 01100/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_17 = list(
      analyte = "waiting-time integral I for the 01100/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_18 = list(
      analyte = "waiting-time integral R for the 01100/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_18 = list(
      analyte = "waiting-time integral I for the 01100/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_19 = list(
      analyte = "waiting-time integral R for the 01100/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_19 = list(
      analyte = "waiting-time integral I for the 01100/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_20 = list(
      analyte = "waiting-time integral R for the 01100/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_20 = list(
      analyte = "waiting-time integral I for the 01100/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_21 = list(
      analyte = "waiting-time integral R for the 01100/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_21 = list(
      analyte = "waiting-time integral I for the 01100/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_22 = list(
      analyte = "waiting-time integral R for the 01100/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_22 = list(
      analyte = "waiting-time integral I for the 01100/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_23 = list(
      analyte = "waiting-time integral R for the 01100/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_23 = list(
      analyte = "waiting-time integral I for the 01100/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_24 = list(
      analyte = "waiting-time integral R for the 01100/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_24 = list(
      analyte = "waiting-time integral I for the 01100/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_25 = list(
      analyte = "waiting-time integral R for the 01100/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_25 = list(
      analyte = "waiting-time integral I for the 01100/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_26 = list(
      analyte = "waiting-time integral R for the 01100/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_26 = list(
      analyte = "waiting-time integral I for the 01100/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_27 = list(
      analyte = "waiting-time integral R for the 01100/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_27 = list(
      analyte = "waiting-time integral I for the 01100/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_28 = list(
      analyte = "waiting-time integral R for the 01100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_28 = list(
      analyte = "waiting-time integral I for the 01100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_29 = list(
      analyte = "waiting-time integral R for the 01100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_29 = list(
      analyte = "waiting-time integral I for the 01100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_30 = list(
      analyte = "waiting-time integral R for the 01100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_30 = list(
      analyte = "waiting-time integral I for the 01100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_31 = list(
      analyte = "waiting-time integral R for the 01100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_31 = list(
      analyte = "waiting-time integral I for the 01100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_13 = list(
      analyte = "waiting-time integral R for the 01101/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_13 = list(
      analyte = "waiting-time integral I for the 01101/01101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_14 = list(
      analyte = "waiting-time integral R for the 01101/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_14 = list(
      analyte = "waiting-time integral I for the 01101/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_15 = list(
      analyte = "waiting-time integral R for the 01101/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_15 = list(
      analyte = "waiting-time integral I for the 01101/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_16 = list(
      analyte = "waiting-time integral R for the 01101/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_16 = list(
      analyte = "waiting-time integral I for the 01101/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_17 = list(
      analyte = "waiting-time integral R for the 01101/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_17 = list(
      analyte = "waiting-time integral I for the 01101/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_18 = list(
      analyte = "waiting-time integral R for the 01101/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_18 = list(
      analyte = "waiting-time integral I for the 01101/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_19 = list(
      analyte = "waiting-time integral R for the 01101/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_19 = list(
      analyte = "waiting-time integral I for the 01101/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_20 = list(
      analyte = "waiting-time integral R for the 01101/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_20 = list(
      analyte = "waiting-time integral I for the 01101/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_21 = list(
      analyte = "waiting-time integral R for the 01101/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_21 = list(
      analyte = "waiting-time integral I for the 01101/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_22 = list(
      analyte = "waiting-time integral R for the 01101/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_22 = list(
      analyte = "waiting-time integral I for the 01101/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_23 = list(
      analyte = "waiting-time integral R for the 01101/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_23 = list(
      analyte = "waiting-time integral I for the 01101/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_24 = list(
      analyte = "waiting-time integral R for the 01101/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_24 = list(
      analyte = "waiting-time integral I for the 01101/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_25 = list(
      analyte = "waiting-time integral R for the 01101/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_25 = list(
      analyte = "waiting-time integral I for the 01101/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_26 = list(
      analyte = "waiting-time integral R for the 01101/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_26 = list(
      analyte = "waiting-time integral I for the 01101/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_27 = list(
      analyte = "waiting-time integral R for the 01101/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_27 = list(
      analyte = "waiting-time integral I for the 01101/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_28 = list(
      analyte = "waiting-time integral R for the 01101/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_28 = list(
      analyte = "waiting-time integral I for the 01101/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_29 = list(
      analyte = "waiting-time integral R for the 01101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_29 = list(
      analyte = "waiting-time integral I for the 01101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_30 = list(
      analyte = "waiting-time integral R for the 01101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_30 = list(
      analyte = "waiting-time integral I for the 01101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_31 = list(
      analyte = "waiting-time integral R for the 01101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_31 = list(
      analyte = "waiting-time integral I for the 01101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_14 = list(
      analyte = "waiting-time integral R for the 01110/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_14 = list(
      analyte = "waiting-time integral I for the 01110/01110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_15 = list(
      analyte = "waiting-time integral R for the 01110/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_15 = list(
      analyte = "waiting-time integral I for the 01110/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_16 = list(
      analyte = "waiting-time integral R for the 01110/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_16 = list(
      analyte = "waiting-time integral I for the 01110/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_17 = list(
      analyte = "waiting-time integral R for the 01110/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_17 = list(
      analyte = "waiting-time integral I for the 01110/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_18 = list(
      analyte = "waiting-time integral R for the 01110/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_18 = list(
      analyte = "waiting-time integral I for the 01110/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_19 = list(
      analyte = "waiting-time integral R for the 01110/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_19 = list(
      analyte = "waiting-time integral I for the 01110/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_20 = list(
      analyte = "waiting-time integral R for the 01110/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_20 = list(
      analyte = "waiting-time integral I for the 01110/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_21 = list(
      analyte = "waiting-time integral R for the 01110/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_21 = list(
      analyte = "waiting-time integral I for the 01110/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_22 = list(
      analyte = "waiting-time integral R for the 01110/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_22 = list(
      analyte = "waiting-time integral I for the 01110/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_23 = list(
      analyte = "waiting-time integral R for the 01110/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_23 = list(
      analyte = "waiting-time integral I for the 01110/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_24 = list(
      analyte = "waiting-time integral R for the 01110/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_24 = list(
      analyte = "waiting-time integral I for the 01110/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_25 = list(
      analyte = "waiting-time integral R for the 01110/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_25 = list(
      analyte = "waiting-time integral I for the 01110/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_26 = list(
      analyte = "waiting-time integral R for the 01110/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_26 = list(
      analyte = "waiting-time integral I for the 01110/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_27 = list(
      analyte = "waiting-time integral R for the 01110/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_27 = list(
      analyte = "waiting-time integral I for the 01110/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_28 = list(
      analyte = "waiting-time integral R for the 01110/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_28 = list(
      analyte = "waiting-time integral I for the 01110/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_29 = list(
      analyte = "waiting-time integral R for the 01110/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_29 = list(
      analyte = "waiting-time integral I for the 01110/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_30 = list(
      analyte = "waiting-time integral R for the 01110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_30 = list(
      analyte = "waiting-time integral I for the 01110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_31 = list(
      analyte = "waiting-time integral R for the 01110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_31 = list(
      analyte = "waiting-time integral I for the 01110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_15 = list(
      analyte = "waiting-time integral R for the 01111/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_15 = list(
      analyte = "waiting-time integral I for the 01111/01111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_16 = list(
      analyte = "waiting-time integral R for the 01111/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_16 = list(
      analyte = "waiting-time integral I for the 01111/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_17 = list(
      analyte = "waiting-time integral R for the 01111/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_17 = list(
      analyte = "waiting-time integral I for the 01111/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_18 = list(
      analyte = "waiting-time integral R for the 01111/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_18 = list(
      analyte = "waiting-time integral I for the 01111/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_19 = list(
      analyte = "waiting-time integral R for the 01111/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_19 = list(
      analyte = "waiting-time integral I for the 01111/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_20 = list(
      analyte = "waiting-time integral R for the 01111/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_20 = list(
      analyte = "waiting-time integral I for the 01111/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_21 = list(
      analyte = "waiting-time integral R for the 01111/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_21 = list(
      analyte = "waiting-time integral I for the 01111/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_22 = list(
      analyte = "waiting-time integral R for the 01111/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_22 = list(
      analyte = "waiting-time integral I for the 01111/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_23 = list(
      analyte = "waiting-time integral R for the 01111/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_23 = list(
      analyte = "waiting-time integral I for the 01111/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_24 = list(
      analyte = "waiting-time integral R for the 01111/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_24 = list(
      analyte = "waiting-time integral I for the 01111/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_25 = list(
      analyte = "waiting-time integral R for the 01111/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_25 = list(
      analyte = "waiting-time integral I for the 01111/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_26 = list(
      analyte = "waiting-time integral R for the 01111/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_26 = list(
      analyte = "waiting-time integral I for the 01111/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_27 = list(
      analyte = "waiting-time integral R for the 01111/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_27 = list(
      analyte = "waiting-time integral I for the 01111/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_28 = list(
      analyte = "waiting-time integral R for the 01111/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_28 = list(
      analyte = "waiting-time integral I for the 01111/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_29 = list(
      analyte = "waiting-time integral R for the 01111/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_29 = list(
      analyte = "waiting-time integral I for the 01111/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_30 = list(
      analyte = "waiting-time integral R for the 01111/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_30 = list(
      analyte = "waiting-time integral I for the 01111/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_31 = list(
      analyte = "waiting-time integral R for the 01111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_31 = list(
      analyte = "waiting-time integral I for the 01111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_16 = list(
      analyte = "waiting-time integral R for the 10000/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_16 = list(
      analyte = "waiting-time integral I for the 10000/10000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_17 = list(
      analyte = "waiting-time integral R for the 10000/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_17 = list(
      analyte = "waiting-time integral I for the 10000/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_18 = list(
      analyte = "waiting-time integral R for the 10000/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_18 = list(
      analyte = "waiting-time integral I for the 10000/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_19 = list(
      analyte = "waiting-time integral R for the 10000/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_19 = list(
      analyte = "waiting-time integral I for the 10000/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_20 = list(
      analyte = "waiting-time integral R for the 10000/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_20 = list(
      analyte = "waiting-time integral I for the 10000/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_21 = list(
      analyte = "waiting-time integral R for the 10000/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_21 = list(
      analyte = "waiting-time integral I for the 10000/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_22 = list(
      analyte = "waiting-time integral R for the 10000/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_22 = list(
      analyte = "waiting-time integral I for the 10000/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_23 = list(
      analyte = "waiting-time integral R for the 10000/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_23 = list(
      analyte = "waiting-time integral I for the 10000/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_24 = list(
      analyte = "waiting-time integral R for the 10000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_24 = list(
      analyte = "waiting-time integral I for the 10000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_25 = list(
      analyte = "waiting-time integral R for the 10000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_25 = list(
      analyte = "waiting-time integral I for the 10000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_26 = list(
      analyte = "waiting-time integral R for the 10000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_26 = list(
      analyte = "waiting-time integral I for the 10000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_27 = list(
      analyte = "waiting-time integral R for the 10000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_27 = list(
      analyte = "waiting-time integral I for the 10000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_28 = list(
      analyte = "waiting-time integral R for the 10000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_28 = list(
      analyte = "waiting-time integral I for the 10000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_29 = list(
      analyte = "waiting-time integral R for the 10000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_29 = list(
      analyte = "waiting-time integral I for the 10000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_30 = list(
      analyte = "waiting-time integral R for the 10000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_30 = list(
      analyte = "waiting-time integral I for the 10000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_16_31 = list(
      analyte = "waiting-time integral R for the 10000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_16_31 = list(
      analyte = "waiting-time integral I for the 10000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_17 = list(
      analyte = "waiting-time integral R for the 10001/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_17 = list(
      analyte = "waiting-time integral I for the 10001/10001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_18 = list(
      analyte = "waiting-time integral R for the 10001/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_18 = list(
      analyte = "waiting-time integral I for the 10001/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_19 = list(
      analyte = "waiting-time integral R for the 10001/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_19 = list(
      analyte = "waiting-time integral I for the 10001/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_20 = list(
      analyte = "waiting-time integral R for the 10001/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_20 = list(
      analyte = "waiting-time integral I for the 10001/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_21 = list(
      analyte = "waiting-time integral R for the 10001/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_21 = list(
      analyte = "waiting-time integral I for the 10001/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_22 = list(
      analyte = "waiting-time integral R for the 10001/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_22 = list(
      analyte = "waiting-time integral I for the 10001/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_23 = list(
      analyte = "waiting-time integral R for the 10001/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_23 = list(
      analyte = "waiting-time integral I for the 10001/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_24 = list(
      analyte = "waiting-time integral R for the 10001/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_24 = list(
      analyte = "waiting-time integral I for the 10001/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_25 = list(
      analyte = "waiting-time integral R for the 10001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_25 = list(
      analyte = "waiting-time integral I for the 10001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_26 = list(
      analyte = "waiting-time integral R for the 10001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_26 = list(
      analyte = "waiting-time integral I for the 10001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_27 = list(
      analyte = "waiting-time integral R for the 10001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_27 = list(
      analyte = "waiting-time integral I for the 10001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_28 = list(
      analyte = "waiting-time integral R for the 10001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_28 = list(
      analyte = "waiting-time integral I for the 10001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_29 = list(
      analyte = "waiting-time integral R for the 10001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_29 = list(
      analyte = "waiting-time integral I for the 10001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_30 = list(
      analyte = "waiting-time integral R for the 10001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_30 = list(
      analyte = "waiting-time integral I for the 10001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_17_31 = list(
      analyte = "waiting-time integral R for the 10001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_17_31 = list(
      analyte = "waiting-time integral I for the 10001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_18 = list(
      analyte = "waiting-time integral R for the 10010/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_18 = list(
      analyte = "waiting-time integral I for the 10010/10010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_19 = list(
      analyte = "waiting-time integral R for the 10010/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_19 = list(
      analyte = "waiting-time integral I for the 10010/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_20 = list(
      analyte = "waiting-time integral R for the 10010/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_20 = list(
      analyte = "waiting-time integral I for the 10010/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_21 = list(
      analyte = "waiting-time integral R for the 10010/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_21 = list(
      analyte = "waiting-time integral I for the 10010/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_22 = list(
      analyte = "waiting-time integral R for the 10010/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_22 = list(
      analyte = "waiting-time integral I for the 10010/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_23 = list(
      analyte = "waiting-time integral R for the 10010/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_23 = list(
      analyte = "waiting-time integral I for the 10010/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_24 = list(
      analyte = "waiting-time integral R for the 10010/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_24 = list(
      analyte = "waiting-time integral I for the 10010/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_25 = list(
      analyte = "waiting-time integral R for the 10010/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_25 = list(
      analyte = "waiting-time integral I for the 10010/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_26 = list(
      analyte = "waiting-time integral R for the 10010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_26 = list(
      analyte = "waiting-time integral I for the 10010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_27 = list(
      analyte = "waiting-time integral R for the 10010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_27 = list(
      analyte = "waiting-time integral I for the 10010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_28 = list(
      analyte = "waiting-time integral R for the 10010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_28 = list(
      analyte = "waiting-time integral I for the 10010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_29 = list(
      analyte = "waiting-time integral R for the 10010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_29 = list(
      analyte = "waiting-time integral I for the 10010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_30 = list(
      analyte = "waiting-time integral R for the 10010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_30 = list(
      analyte = "waiting-time integral I for the 10010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_18_31 = list(
      analyte = "waiting-time integral R for the 10010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_18_31 = list(
      analyte = "waiting-time integral I for the 10010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_19 = list(
      analyte = "waiting-time integral R for the 10011/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_19 = list(
      analyte = "waiting-time integral I for the 10011/10011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_20 = list(
      analyte = "waiting-time integral R for the 10011/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_20 = list(
      analyte = "waiting-time integral I for the 10011/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_21 = list(
      analyte = "waiting-time integral R for the 10011/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_21 = list(
      analyte = "waiting-time integral I for the 10011/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_22 = list(
      analyte = "waiting-time integral R for the 10011/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_22 = list(
      analyte = "waiting-time integral I for the 10011/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_23 = list(
      analyte = "waiting-time integral R for the 10011/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_23 = list(
      analyte = "waiting-time integral I for the 10011/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_24 = list(
      analyte = "waiting-time integral R for the 10011/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_24 = list(
      analyte = "waiting-time integral I for the 10011/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_25 = list(
      analyte = "waiting-time integral R for the 10011/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_25 = list(
      analyte = "waiting-time integral I for the 10011/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_26 = list(
      analyte = "waiting-time integral R for the 10011/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_26 = list(
      analyte = "waiting-time integral I for the 10011/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_27 = list(
      analyte = "waiting-time integral R for the 10011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_27 = list(
      analyte = "waiting-time integral I for the 10011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_28 = list(
      analyte = "waiting-time integral R for the 10011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_28 = list(
      analyte = "waiting-time integral I for the 10011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_29 = list(
      analyte = "waiting-time integral R for the 10011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_29 = list(
      analyte = "waiting-time integral I for the 10011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_30 = list(
      analyte = "waiting-time integral R for the 10011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_30 = list(
      analyte = "waiting-time integral I for the 10011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_19_31 = list(
      analyte = "waiting-time integral R for the 10011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_19_31 = list(
      analyte = "waiting-time integral I for the 10011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_20 = list(
      analyte = "waiting-time integral R for the 10100/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_20 = list(
      analyte = "waiting-time integral I for the 10100/10100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_21 = list(
      analyte = "waiting-time integral R for the 10100/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_21 = list(
      analyte = "waiting-time integral I for the 10100/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_22 = list(
      analyte = "waiting-time integral R for the 10100/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_22 = list(
      analyte = "waiting-time integral I for the 10100/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_23 = list(
      analyte = "waiting-time integral R for the 10100/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_23 = list(
      analyte = "waiting-time integral I for the 10100/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_24 = list(
      analyte = "waiting-time integral R for the 10100/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_24 = list(
      analyte = "waiting-time integral I for the 10100/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_25 = list(
      analyte = "waiting-time integral R for the 10100/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_25 = list(
      analyte = "waiting-time integral I for the 10100/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_26 = list(
      analyte = "waiting-time integral R for the 10100/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_26 = list(
      analyte = "waiting-time integral I for the 10100/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_27 = list(
      analyte = "waiting-time integral R for the 10100/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_27 = list(
      analyte = "waiting-time integral I for the 10100/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_28 = list(
      analyte = "waiting-time integral R for the 10100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_28 = list(
      analyte = "waiting-time integral I for the 10100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_29 = list(
      analyte = "waiting-time integral R for the 10100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_29 = list(
      analyte = "waiting-time integral I for the 10100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_30 = list(
      analyte = "waiting-time integral R for the 10100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_30 = list(
      analyte = "waiting-time integral I for the 10100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_20_31 = list(
      analyte = "waiting-time integral R for the 10100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_20_31 = list(
      analyte = "waiting-time integral I for the 10100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_21 = list(
      analyte = "waiting-time integral R for the 10101/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_21 = list(
      analyte = "waiting-time integral I for the 10101/10101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_22 = list(
      analyte = "waiting-time integral R for the 10101/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_22 = list(
      analyte = "waiting-time integral I for the 10101/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_23 = list(
      analyte = "waiting-time integral R for the 10101/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_23 = list(
      analyte = "waiting-time integral I for the 10101/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_24 = list(
      analyte = "waiting-time integral R for the 10101/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_24 = list(
      analyte = "waiting-time integral I for the 10101/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_25 = list(
      analyte = "waiting-time integral R for the 10101/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_25 = list(
      analyte = "waiting-time integral I for the 10101/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_26 = list(
      analyte = "waiting-time integral R for the 10101/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_26 = list(
      analyte = "waiting-time integral I for the 10101/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_27 = list(
      analyte = "waiting-time integral R for the 10101/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_27 = list(
      analyte = "waiting-time integral I for the 10101/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_28 = list(
      analyte = "waiting-time integral R for the 10101/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_28 = list(
      analyte = "waiting-time integral I for the 10101/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_29 = list(
      analyte = "waiting-time integral R for the 10101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_29 = list(
      analyte = "waiting-time integral I for the 10101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_30 = list(
      analyte = "waiting-time integral R for the 10101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_30 = list(
      analyte = "waiting-time integral I for the 10101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_21_31 = list(
      analyte = "waiting-time integral R for the 10101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_21_31 = list(
      analyte = "waiting-time integral I for the 10101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_22 = list(
      analyte = "waiting-time integral R for the 10110/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_22 = list(
      analyte = "waiting-time integral I for the 10110/10110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_23 = list(
      analyte = "waiting-time integral R for the 10110/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_23 = list(
      analyte = "waiting-time integral I for the 10110/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_24 = list(
      analyte = "waiting-time integral R for the 10110/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_24 = list(
      analyte = "waiting-time integral I for the 10110/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_25 = list(
      analyte = "waiting-time integral R for the 10110/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_25 = list(
      analyte = "waiting-time integral I for the 10110/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_26 = list(
      analyte = "waiting-time integral R for the 10110/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_26 = list(
      analyte = "waiting-time integral I for the 10110/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_27 = list(
      analyte = "waiting-time integral R for the 10110/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_27 = list(
      analyte = "waiting-time integral I for the 10110/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_28 = list(
      analyte = "waiting-time integral R for the 10110/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_28 = list(
      analyte = "waiting-time integral I for the 10110/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_29 = list(
      analyte = "waiting-time integral R for the 10110/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_29 = list(
      analyte = "waiting-time integral I for the 10110/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_30 = list(
      analyte = "waiting-time integral R for the 10110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_30 = list(
      analyte = "waiting-time integral I for the 10110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_22_31 = list(
      analyte = "waiting-time integral R for the 10110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_22_31 = list(
      analyte = "waiting-time integral I for the 10110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_23 = list(
      analyte = "waiting-time integral R for the 10111/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_23 = list(
      analyte = "waiting-time integral I for the 10111/10111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_24 = list(
      analyte = "waiting-time integral R for the 10111/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_24 = list(
      analyte = "waiting-time integral I for the 10111/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_25 = list(
      analyte = "waiting-time integral R for the 10111/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_25 = list(
      analyte = "waiting-time integral I for the 10111/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_26 = list(
      analyte = "waiting-time integral R for the 10111/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_26 = list(
      analyte = "waiting-time integral I for the 10111/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_27 = list(
      analyte = "waiting-time integral R for the 10111/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_27 = list(
      analyte = "waiting-time integral I for the 10111/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_28 = list(
      analyte = "waiting-time integral R for the 10111/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_28 = list(
      analyte = "waiting-time integral I for the 10111/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_29 = list(
      analyte = "waiting-time integral R for the 10111/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_29 = list(
      analyte = "waiting-time integral I for the 10111/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_30 = list(
      analyte = "waiting-time integral R for the 10111/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_30 = list(
      analyte = "waiting-time integral I for the 10111/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_23_31 = list(
      analyte = "waiting-time integral R for the 10111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_23_31 = list(
      analyte = "waiting-time integral I for the 10111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_24 = list(
      analyte = "waiting-time integral R for the 11000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_24 = list(
      analyte = "waiting-time integral I for the 11000/11000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_25 = list(
      analyte = "waiting-time integral R for the 11000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_25 = list(
      analyte = "waiting-time integral I for the 11000/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_26 = list(
      analyte = "waiting-time integral R for the 11000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_26 = list(
      analyte = "waiting-time integral I for the 11000/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_27 = list(
      analyte = "waiting-time integral R for the 11000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_27 = list(
      analyte = "waiting-time integral I for the 11000/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_28 = list(
      analyte = "waiting-time integral R for the 11000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_28 = list(
      analyte = "waiting-time integral I for the 11000/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_29 = list(
      analyte = "waiting-time integral R for the 11000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_29 = list(
      analyte = "waiting-time integral I for the 11000/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_30 = list(
      analyte = "waiting-time integral R for the 11000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_30 = list(
      analyte = "waiting-time integral I for the 11000/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_24_31 = list(
      analyte = "waiting-time integral R for the 11000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_24_31 = list(
      analyte = "waiting-time integral I for the 11000/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_25 = list(
      analyte = "waiting-time integral R for the 11001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_25 = list(
      analyte = "waiting-time integral I for the 11001/11001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_26 = list(
      analyte = "waiting-time integral R for the 11001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_26 = list(
      analyte = "waiting-time integral I for the 11001/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_27 = list(
      analyte = "waiting-time integral R for the 11001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_27 = list(
      analyte = "waiting-time integral I for the 11001/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_28 = list(
      analyte = "waiting-time integral R for the 11001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_28 = list(
      analyte = "waiting-time integral I for the 11001/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_29 = list(
      analyte = "waiting-time integral R for the 11001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_29 = list(
      analyte = "waiting-time integral I for the 11001/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_30 = list(
      analyte = "waiting-time integral R for the 11001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_30 = list(
      analyte = "waiting-time integral I for the 11001/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_25_31 = list(
      analyte = "waiting-time integral R for the 11001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_25_31 = list(
      analyte = "waiting-time integral I for the 11001/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26_26 = list(
      analyte = "waiting-time integral R for the 11010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26_26 = list(
      analyte = "waiting-time integral I for the 11010/11010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26_27 = list(
      analyte = "waiting-time integral R for the 11010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26_27 = list(
      analyte = "waiting-time integral I for the 11010/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26_28 = list(
      analyte = "waiting-time integral R for the 11010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26_28 = list(
      analyte = "waiting-time integral I for the 11010/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26_29 = list(
      analyte = "waiting-time integral R for the 11010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26_29 = list(
      analyte = "waiting-time integral I for the 11010/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26_30 = list(
      analyte = "waiting-time integral R for the 11010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26_30 = list(
      analyte = "waiting-time integral I for the 11010/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_26_31 = list(
      analyte = "waiting-time integral R for the 11010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_26_31 = list(
      analyte = "waiting-time integral I for the 11010/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_27_27 = list(
      analyte = "waiting-time integral R for the 11011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_27_27 = list(
      analyte = "waiting-time integral I for the 11011/11011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_27_28 = list(
      analyte = "waiting-time integral R for the 11011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_27_28 = list(
      analyte = "waiting-time integral I for the 11011/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_27_29 = list(
      analyte = "waiting-time integral R for the 11011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_27_29 = list(
      analyte = "waiting-time integral I for the 11011/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_27_30 = list(
      analyte = "waiting-time integral R for the 11011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_27_30 = list(
      analyte = "waiting-time integral I for the 11011/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_27_31 = list(
      analyte = "waiting-time integral R for the 11011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_27_31 = list(
      analyte = "waiting-time integral I for the 11011/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_28_28 = list(
      analyte = "waiting-time integral R for the 11100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_28_28 = list(
      analyte = "waiting-time integral I for the 11100/11100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_28_29 = list(
      analyte = "waiting-time integral R for the 11100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_28_29 = list(
      analyte = "waiting-time integral I for the 11100/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_28_30 = list(
      analyte = "waiting-time integral R for the 11100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_28_30 = list(
      analyte = "waiting-time integral I for the 11100/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_28_31 = list(
      analyte = "waiting-time integral R for the 11100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_28_31 = list(
      analyte = "waiting-time integral I for the 11100/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_29_29 = list(
      analyte = "waiting-time integral R for the 11101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_29_29 = list(
      analyte = "waiting-time integral I for the 11101/11101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_29_30 = list(
      analyte = "waiting-time integral R for the 11101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_29_30 = list(
      analyte = "waiting-time integral I for the 11101/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_29_31 = list(
      analyte = "waiting-time integral R for the 11101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_29_31 = list(
      analyte = "waiting-time integral I for the 11101/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_30_30 = list(
      analyte = "waiting-time integral R for the 11110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_30_30 = list(
      analyte = "waiting-time integral I for the 11110/11110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_30_31 = list(
      analyte = "waiting-time integral R for the 11110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_30_31 = list(
      analyte = "waiting-time integral I for the 11110/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_31_31 = list(
      analyte = "waiting-time integral R for the 11111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_31_31 = list(
      analyte = "waiting-time integral I for the 11111/11111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    kpass = list(
      analyte = "serial-passage counter (moved only by replace())",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )
  population <- list(
    species = "in vitro (HIV-1 serial passage)",
    disease_state = "In-vitro serial-passage selection of HIV-1 under a protease inhibitor; parameters from the tipranavir experiments of Doyon 2005 and standard HIV viral-dynamics studies.",
    dose_range = "Not applicable (virions carried forward between passages; no exogenous drug dosing event -- efficacy enters through the fixed eps0/epsn/E profile).",
    regions = "Not applicable (in-vitro model; no fitted subject-level data).",
    notes = "Genetic barrier n = 5. No parameters were estimated here: every value is a fixed literature constant (Arora 2009 Methods). The packaged barriers n = 2..5 use the number-of-mutations efficacy profile of Fig 3; the n = 6 tipranavir parameterization (Tables S1-S2, per-genome IC50 and escalating drug concentrations) reproduces Fig 6 but is not packaged for ODE-compile cost."
  )

  ini({
    kprolif_target <- fixed(0.624); label("Uninfected-cell proliferation rate lambda (1/day)")  # Methods 'Model Parameters': lambda = 0.624 day^-1
    kdeath_target <- fixed(0.018); label("Uninfected-cell death rate dT (1/day)")  # Methods: dT = 0.018 day^-1
    kdeath_infected <- fixed(1.44); label("Infected-cell death rate delta (1/day)")  # Methods: delta = 1.44 day^-1
    n_burst <- fixed(1000); label("Viral burst size N (virions/cell)")  # Methods: burst size = 10^3
    kel_virus <- fixed(0.35); label("Free-virion clearance rate c (1/day)")  # Methods: c = 0.35 day^-1
    kinfect <- fixed(1e-8); label("Infection rate constant of uninfected cells k0 (1/day)")  # Methods: k0 = 10^-8 day^-1
    kinfect_super <- fixed(0.7e-8); label("Superinfection rate constant of singly infected cells k1 (1/day)")  # Methods: k1 = 0.7*k0
    f_mutation_site <- fixed(3e-5); label("Point-mutation rate per site per replication mu (fraction)")  # Methods: mu = 3e-5 per site per replication
    f_recombination_site <- fixed(8.3e-4); label("Recombination (crossover) rate per nucleotide per replication rho (fraction)")  # Methods: rho = 8.3e-4 crossovers per site per replication
    l_locus <- fixed(100); label("Separation between adjacent resistance loci l, in nucleotides (unitless)")  # Figs 3-5: l = 100 nucleotides
    efficacy_wildtype <- fixed(0.85); label("Drug efficacy against wild type eps0 (fraction)")  # Fig 3: eps0 = 0.85 (400 nM tipranavir)
    efficacy_resistant <- fixed(0.25); label("Drug efficacy against the n-mutation strain epsn (fraction)")  # Fig 3: epsn = 0.25
    epistasis_e <- fixed(0); label("Epistasis E between resistance loci, in log-fitness units (unitless)")  # Figs 4-5A: E = 0
    t_passage <- fixed(3.5); label("Serial-passage duration tp (day)")  # Model Predictions: tp ~ 3.5 days
    dt_check <- fixed(0.1); label("Emergence-check / passage-boundary grid step (day)")  # Text S1 integration step dt (figures insensitive, <0.2% from 0.0005 to 0.1 day)
    ic_emerge <- fixed(0); label("Seed count for an infected-cell state at its emergence time (cells)")  # Methods p.8 writes Ti(wi)=1; all published figures match 0 (see vignette Errata)
    target0 <- fixed(1e6); label("Uninfected cells seeded at the start of every passage T0 (cells)")  # Fig 4: T0 = 10^6 cells
    virus0 <- fixed(5e5); label("Wild-type virions at the start of passage 1 V00 (virions)")  # Fig 4: V00 = 5e5 virions
  })

  model({
    # Time in days. Genomes indexed 0..31 (binary over n=5 resistance loci; bit=1 is a resistance mutation).

    # ---- recombination / mutation probability building blocks ----
    rl <- f_recombination_site * l_locus              # per-adjacent-locus crossover parameter (rho*l)
    pe_1 <- exp(-1 * rl) * cosh(1 * rl)   # even-crossover prob over 1 loci
    po_1 <- exp(-1 * rl) * sinh(1 * rl)   # odd-crossover prob over 1 loci
    pe_2 <- exp(-2 * rl) * cosh(2 * rl)   # even-crossover prob over 2 loci
    po_2 <- exp(-2 * rl) * sinh(2 * rl)   # odd-crossover prob over 2 loci
    pe_3 <- exp(-3 * rl) * cosh(3 * rl)   # even-crossover prob over 3 loci
    po_3 <- exp(-3 * rl) * sinh(3 * rl)   # odd-crossover prob over 3 loci
    pe_4 <- exp(-4 * rl) * cosh(4 * rl)   # even-crossover prob over 4 loci
    po_4 <- exp(-4 * rl) * sinh(4 * rl)   # odd-crossover prob over 4 loci
    pm_0 <- f_mutation_site^0 * (1 - f_mutation_site)^5        # mutation prob, 0 differing site(s)
    pm_1 <- f_mutation_site^1 * (1 - f_mutation_site)^4        # mutation prob, 1 differing site(s)
    pm_2 <- f_mutation_site^2 * (1 - f_mutation_site)^3        # mutation prob, 2 differing site(s)
    pm_3 <- f_mutation_site^3 * (1 - f_mutation_site)^2        # mutation prob, 3 differing site(s)
    pm_4 <- f_mutation_site^4 * (1 - f_mutation_site)^1        # mutation prob, 4 differing site(s)
    pm_5 <- f_mutation_site^5 * (1 - f_mutation_site)^0        # mutation prob, 5 differing site(s)

    # ---- drug efficacy by mutation count (Fig 3 epistasis form) ----
    lf0 <- log(1 - efficacy_wildtype)
    lfn <- log(1 - efficacy_resistant)
    aepi <- (lfn - lf0 - 10 * epistasis_e) / 5   # per-mutation log-fitness increment
    eps_m0 <- 1 - exp(lf0 + 0 * aepi + 0 * epistasis_e)
    eps_m1 <- 1 - exp(lf0 + 1 * aepi + 0 * epistasis_e)
    eps_m2 <- 1 - exp(lf0 + 2 * aepi + 1 * epistasis_e)
    eps_m3 <- 1 - exp(lf0 + 3 * aepi + 3 * epistasis_e)
    eps_m4 <- 1 - exp(lf0 + 4 * aepi + 6 * epistasis_e)
    eps_m5 <- 1 - exp(lf0 + 5 * aepi + 10 * epistasis_e)

    # ---- total infectious virions ----
    Vtot <- v_0_0 + v_0_1 + v_0_2 + v_0_3 + v_0_4 + v_0_5 + v_0_6 + v_0_7 + v_0_8 + v_0_9 + v_0_10 + v_0_11 + v_0_12 + v_0_13 + v_0_14 + v_0_15 + v_0_16 + v_0_17 + v_0_18 + v_0_19 + v_0_20 + v_0_21 + v_0_22 + v_0_23 + v_0_24 + v_0_25 + v_0_26 + v_0_27 + v_0_28 + v_0_29 + v_0_30 + v_0_31 + v_1_1 + v_1_2 + v_1_3 + v_1_4 + v_1_5 + v_1_6 + v_1_7 + v_1_8 + v_1_9 + v_1_10 + v_1_11 + v_1_12 + v_1_13 + v_1_14 + v_1_15 + v_1_16 + v_1_17 + v_1_18 + v_1_19 + v_1_20 + v_1_21 + v_1_22 + v_1_23 + v_1_24 + v_1_25 + v_1_26 + v_1_27 + v_1_28 + v_1_29 + v_1_30 + v_1_31 + v_2_2 + v_2_3 + v_2_4 + v_2_5 + v_2_6 + v_2_7 + v_2_8 + v_2_9 + v_2_10 + v_2_11 + v_2_12 + v_2_13 + v_2_14 + v_2_15 + v_2_16 + v_2_17 + v_2_18 + v_2_19 + v_2_20 + v_2_21 + v_2_22 + v_2_23 + v_2_24 + v_2_25 + v_2_26 + v_2_27 + v_2_28 + v_2_29 + v_2_30 + v_2_31 + v_3_3 + v_3_4 + v_3_5 + v_3_6 + v_3_7 + v_3_8 + v_3_9 + v_3_10 + v_3_11 + v_3_12 + v_3_13 + v_3_14 + v_3_15 + v_3_16 + v_3_17 + v_3_18 + v_3_19 + v_3_20 + v_3_21 + v_3_22 + v_3_23 + v_3_24 + v_3_25 + v_3_26 + v_3_27 + v_3_28 + v_3_29 + v_3_30 + v_3_31 + v_4_4 + v_4_5 + v_4_6 + v_4_7 + v_4_8 + v_4_9 + v_4_10 + v_4_11 + v_4_12 + v_4_13 + v_4_14 + v_4_15 + v_4_16 + v_4_17 + v_4_18 + v_4_19 + v_4_20 + v_4_21 + v_4_22 + v_4_23 + v_4_24 + v_4_25 + v_4_26 + v_4_27 + v_4_28 + v_4_29 + v_4_30 + v_4_31 + v_5_5 + v_5_6 + v_5_7 + v_5_8 + v_5_9 + v_5_10 + v_5_11 + v_5_12 + v_5_13 + v_5_14 + v_5_15 + v_5_16 + v_5_17 + v_5_18 + v_5_19 + v_5_20 + v_5_21 + v_5_22 + v_5_23 + v_5_24 + v_5_25 + v_5_26 + v_5_27 + v_5_28 + v_5_29 + v_5_30 + v_5_31 + v_6_6 + v_6_7 + v_6_8 + v_6_9 + v_6_10 + v_6_11 + v_6_12 + v_6_13 + v_6_14 + v_6_15 + v_6_16 + v_6_17 + v_6_18 + v_6_19 + v_6_20 + v_6_21 + v_6_22 + v_6_23 + v_6_24 + v_6_25 + v_6_26 + v_6_27 + v_6_28 + v_6_29 + v_6_30 + v_6_31 + v_7_7 + v_7_8 + v_7_9 + v_7_10 + v_7_11 + v_7_12 + v_7_13 + v_7_14 + v_7_15 + v_7_16 + v_7_17 + v_7_18 + v_7_19 + v_7_20 + v_7_21 + v_7_22 + v_7_23 + v_7_24 + v_7_25 + v_7_26 + v_7_27 + v_7_28 + v_7_29 + v_7_30 + v_7_31 + v_8_8 + v_8_9 + v_8_10 + v_8_11 + v_8_12 + v_8_13 + v_8_14 + v_8_15 + v_8_16 + v_8_17 + v_8_18 + v_8_19 + v_8_20 + v_8_21 + v_8_22 + v_8_23 + v_8_24 + v_8_25 + v_8_26 + v_8_27 + v_8_28 + v_8_29 + v_8_30 + v_8_31 + v_9_9 + v_9_10 + v_9_11 + v_9_12 + v_9_13 + v_9_14 + v_9_15 + v_9_16 + v_9_17 + v_9_18 + v_9_19 + v_9_20 + v_9_21 + v_9_22 + v_9_23 + v_9_24 + v_9_25 + v_9_26 + v_9_27 + v_9_28 + v_9_29 + v_9_30 + v_9_31 + v_10_10 + v_10_11 + v_10_12 + v_10_13 + v_10_14 + v_10_15 + v_10_16 + v_10_17 + v_10_18 + v_10_19 + v_10_20 + v_10_21 + v_10_22 + v_10_23 + v_10_24 + v_10_25 + v_10_26 + v_10_27 + v_10_28 + v_10_29 + v_10_30 + v_10_31 + v_11_11 + v_11_12 + v_11_13 + v_11_14 + v_11_15 + v_11_16 + v_11_17 + v_11_18 + v_11_19 + v_11_20 + v_11_21 + v_11_22 + v_11_23 + v_11_24 + v_11_25 + v_11_26 + v_11_27 + v_11_28 + v_11_29 + v_11_30 + v_11_31 + v_12_12 + v_12_13 + v_12_14 + v_12_15 + v_12_16 + v_12_17 + v_12_18 + v_12_19 + v_12_20 + v_12_21 + v_12_22 + v_12_23 + v_12_24 + v_12_25 + v_12_26 + v_12_27 + v_12_28 + v_12_29 + v_12_30 + v_12_31 + v_13_13 + v_13_14 + v_13_15 + v_13_16 + v_13_17 + v_13_18 + v_13_19 + v_13_20 + v_13_21 + v_13_22 + v_13_23 + v_13_24 + v_13_25 + v_13_26 + v_13_27 + v_13_28 + v_13_29 + v_13_30 + v_13_31 + v_14_14 + v_14_15 + v_14_16 + v_14_17 + v_14_18 + v_14_19 + v_14_20 + v_14_21 + v_14_22 + v_14_23 + v_14_24 + v_14_25 + v_14_26 + v_14_27 + v_14_28 + v_14_29 + v_14_30 + v_14_31 + v_15_15 + v_15_16 + v_15_17 + v_15_18 + v_15_19 + v_15_20 + v_15_21 + v_15_22 + v_15_23 + v_15_24 + v_15_25 + v_15_26 + v_15_27 + v_15_28 + v_15_29 + v_15_30 + v_15_31 + v_16_16 + v_16_17 + v_16_18 + v_16_19 + v_16_20 + v_16_21 + v_16_22 + v_16_23 + v_16_24 + v_16_25 + v_16_26 + v_16_27 + v_16_28 + v_16_29 + v_16_30 + v_16_31 + v_17_17 + v_17_18 + v_17_19 + v_17_20 + v_17_21 + v_17_22 + v_17_23 + v_17_24 + v_17_25 + v_17_26 + v_17_27 + v_17_28 + v_17_29 + v_17_30 + v_17_31 + v_18_18 + v_18_19 + v_18_20 + v_18_21 + v_18_22 + v_18_23 + v_18_24 + v_18_25 + v_18_26 + v_18_27 + v_18_28 + v_18_29 + v_18_30 + v_18_31 + v_19_19 + v_19_20 + v_19_21 + v_19_22 + v_19_23 + v_19_24 + v_19_25 + v_19_26 + v_19_27 + v_19_28 + v_19_29 + v_19_30 + v_19_31 + v_20_20 + v_20_21 + v_20_22 + v_20_23 + v_20_24 + v_20_25 + v_20_26 + v_20_27 + v_20_28 + v_20_29 + v_20_30 + v_20_31 + v_21_21 + v_21_22 + v_21_23 + v_21_24 + v_21_25 + v_21_26 + v_21_27 + v_21_28 + v_21_29 + v_21_30 + v_21_31 + v_22_22 + v_22_23 + v_22_24 + v_22_25 + v_22_26 + v_22_27 + v_22_28 + v_22_29 + v_22_30 + v_22_31 + v_23_23 + v_23_24 + v_23_25 + v_23_26 + v_23_27 + v_23_28 + v_23_29 + v_23_30 + v_23_31 + v_24_24 + v_24_25 + v_24_26 + v_24_27 + v_24_28 + v_24_29 + v_24_30 + v_24_31 + v_25_25 + v_25_26 + v_25_27 + v_25_28 + v_25_29 + v_25_30 + v_25_31 + v_26_26 + v_26_27 + v_26_28 + v_26_29 + v_26_30 + v_26_31 + v_27_27 + v_27_28 + v_27_29 + v_27_30 + v_27_31 + v_28_28 + v_28_29 + v_28_30 + v_28_31 + v_29_29 + v_29_30 + v_29_31 + v_30_30 + v_30_31 + v_31_31

    # ---- recombination fluxes into each genome k ----
    recflux_0 <- 1*v_0_0 + 0.5*v_0_1 + 0.5*v_0_2 + 0.5*pe_1*v_0_3 + 0.5*v_0_4 + 0.5*pe_2*v_0_5 + 0.5*pe_1*v_0_6 + 0.5*pe_1*pe_1*v_0_7 + 0.5*v_0_8 + 0.5*pe_3*v_0_9 + 0.5*pe_2*v_0_10 + 0.5*pe_1*pe_2*v_0_11 + 0.5*pe_1*v_0_12 + 0.5*pe_2*pe_1*v_0_13 + 0.5*pe_1*pe_1*v_0_14 + 0.5*pe_1*pe_1*pe_1*v_0_15 + 0.5*v_0_16 + 0.5*pe_4*v_0_17 + 0.5*pe_3*v_0_18 + 0.5*pe_1*pe_3*v_0_19 + 0.5*pe_2*v_0_20 + 0.5*pe_2*pe_2*v_0_21 + 0.5*pe_1*pe_2*v_0_22 + 0.5*pe_1*pe_1*pe_2*v_0_23 + 0.5*pe_1*v_0_24 + 0.5*pe_3*pe_1*v_0_25 + 0.5*pe_2*pe_1*v_0_26 + 0.5*pe_1*pe_2*pe_1*v_0_27 + 0.5*pe_1*pe_1*v_0_28 + 0.5*pe_2*pe_1*pe_1*v_0_29 + 0.5*pe_1*pe_1*pe_1*v_0_30 + 0.5*pe_1*pe_1*pe_1*pe_1*v_0_31 + 0.5*po_1*v_1_2 + 0.5*po_2*v_1_4 + 0.5*po_1*pe_1*v_1_6 + 0.5*po_3*v_1_8 + 0.5*po_1*pe_2*v_1_10 + 0.5*po_2*pe_1*v_1_12 + 0.5*po_1*pe_1*pe_1*v_1_14 + 0.5*po_4*v_1_16 + 0.5*po_1*pe_3*v_1_18 + 0.5*po_2*pe_2*v_1_20 + 0.5*po_1*pe_1*pe_2*v_1_22 + 0.5*po_3*pe_1*v_1_24 + 0.5*po_1*pe_2*pe_1*v_1_26 + 0.5*po_2*pe_1*pe_1*v_1_28 + 0.5*po_1*pe_1*pe_1*pe_1*v_1_30 + 0.5*po_1*v_2_4 + 0.5*po_1*po_1*v_2_5 + 0.5*po_2*v_2_8 + 0.5*po_1*po_2*v_2_9 + 0.5*po_1*pe_1*v_2_12 + 0.5*po_1*po_1*pe_1*v_2_13 + 0.5*po_3*v_2_16 + 0.5*po_1*po_3*v_2_17 + 0.5*po_1*pe_2*v_2_20 + 0.5*po_1*po_1*pe_2*v_2_21 + 0.5*po_2*pe_1*v_2_24 + 0.5*po_1*po_2*pe_1*v_2_25 + 0.5*po_1*pe_1*pe_1*v_2_28 + 0.5*po_1*po_1*pe_1*pe_1*v_2_29 + 0.5*pe_1*po_1*v_3_4 + 0.5*pe_1*po_2*v_3_8 + 0.5*pe_1*po_1*pe_1*v_3_12 + 0.5*pe_1*po_3*v_3_16 + 0.5*pe_1*po_1*pe_2*v_3_20 + 0.5*pe_1*po_2*pe_1*v_3_24 + 0.5*pe_1*po_1*pe_1*pe_1*v_3_28 + 0.5*po_1*v_4_8 + 0.5*po_2*po_1*v_4_9 + 0.5*po_1*po_1*v_4_10 + 0.5*pe_1*po_1*po_1*v_4_11 + 0.5*po_2*v_4_16 + 0.5*po_2*po_2*v_4_17 + 0.5*po_1*po_2*v_4_18 + 0.5*pe_1*po_1*po_2*v_4_19 + 0.5*po_1*pe_1*v_4_24 + 0.5*po_2*po_1*pe_1*v_4_25 + 0.5*po_1*po_1*pe_1*v_4_26 + 0.5*pe_1*po_1*po_1*pe_1*v_4_27 + 0.5*pe_2*po_1*v_5_8 + 0.5*po_1*po_1*po_1*v_5_10 + 0.5*pe_2*po_2*v_5_16 + 0.5*po_1*po_1*po_2*v_5_18 + 0.5*pe_2*po_1*pe_1*v_5_24 + 0.5*po_1*po_1*po_1*pe_1*v_5_26 + 0.5*pe_1*po_1*v_6_8 + 0.5*po_1*pe_1*po_1*v_6_9 + 0.5*pe_1*po_2*v_6_16 + 0.5*po_1*pe_1*po_2*v_6_17 + 0.5*pe_1*po_1*pe_1*v_6_24 + 0.5*po_1*pe_1*po_1*pe_1*v_6_25 + 0.5*pe_1*pe_1*po_1*v_7_8 + 0.5*pe_1*pe_1*po_2*v_7_16 + 0.5*pe_1*pe_1*po_1*pe_1*v_7_24 + 0.5*po_1*v_8_16 + 0.5*po_3*po_1*v_8_17 + 0.5*po_2*po_1*v_8_18 + 0.5*pe_1*po_2*po_1*v_8_19 + 0.5*po_1*po_1*v_8_20 + 0.5*pe_2*po_1*po_1*v_8_21 + 0.5*pe_1*po_1*po_1*v_8_22 + 0.5*pe_1*pe_1*po_1*po_1*v_8_23 + 0.5*pe_3*po_1*v_9_16 + 0.5*po_1*po_2*po_1*v_9_18 + 0.5*po_2*po_1*po_1*v_9_20 + 0.5*po_1*pe_1*po_1*po_1*v_9_22 + 0.5*pe_2*po_1*v_10_16 + 0.5*po_1*pe_2*po_1*v_10_17 + 0.5*po_1*po_1*po_1*v_10_20 + 0.5*po_1*po_1*po_1*po_1*v_10_21 + 0.5*pe_1*pe_2*po_1*v_11_16 + 0.5*pe_1*po_1*po_1*po_1*v_11_20 + 0.5*pe_1*po_1*v_12_16 + 0.5*po_2*pe_1*po_1*v_12_17 + 0.5*po_1*pe_1*po_1*v_12_18 + 0.5*pe_1*po_1*pe_1*po_1*v_12_19 + 0.5*pe_2*pe_1*po_1*v_13_16 + 0.5*po_1*po_1*pe_1*po_1*v_13_18 + 0.5*pe_1*pe_1*po_1*v_14_16 + 0.5*po_1*pe_1*pe_1*po_1*v_14_17 + 0.5*pe_1*pe_1*pe_1*po_1*v_15_16
    recflux_1 <- 0.5*v_0_1 + 0.5*po_1*v_0_3 + 0.5*po_2*v_0_5 + 0.5*po_1*pe_1*v_0_7 + 0.5*po_3*v_0_9 + 0.5*po_1*pe_2*v_0_11 + 0.5*po_2*pe_1*v_0_13 + 0.5*po_1*pe_1*pe_1*v_0_15 + 0.5*po_4*v_0_17 + 0.5*po_1*pe_3*v_0_19 + 0.5*po_2*pe_2*v_0_21 + 0.5*po_1*pe_1*pe_2*v_0_23 + 0.5*po_3*pe_1*v_0_25 + 0.5*po_1*pe_2*pe_1*v_0_27 + 0.5*po_2*pe_1*pe_1*v_0_29 + 0.5*po_1*pe_1*pe_1*pe_1*v_0_31 + 1*v_1_1 + 0.5*pe_1*v_1_2 + 0.5*v_1_3 + 0.5*pe_2*v_1_4 + 0.5*v_1_5 + 0.5*pe_1*pe_1*v_1_6 + 0.5*pe_1*v_1_7 + 0.5*pe_3*v_1_8 + 0.5*v_1_9 + 0.5*pe_1*pe_2*v_1_10 + 0.5*pe_2*v_1_11 + 0.5*pe_2*pe_1*v_1_12 + 0.5*pe_1*v_1_13 + 0.5*pe_1*pe_1*pe_1*v_1_14 + 0.5*pe_1*pe_1*v_1_15 + 0.5*pe_4*v_1_16 + 0.5*v_1_17 + 0.5*pe_1*pe_3*v_1_18 + 0.5*pe_3*v_1_19 + 0.5*pe_2*pe_2*v_1_20 + 0.5*pe_2*v_1_21 + 0.5*pe_1*pe_1*pe_2*v_1_22 + 0.5*pe_1*pe_2*v_1_23 + 0.5*pe_3*pe_1*v_1_24 + 0.5*pe_1*v_1_25 + 0.5*pe_1*pe_2*pe_1*v_1_26 + 0.5*pe_2*pe_1*v_1_27 + 0.5*pe_2*pe_1*pe_1*v_1_28 + 0.5*pe_1*pe_1*v_1_29 + 0.5*pe_1*pe_1*pe_1*pe_1*v_1_30 + 0.5*pe_1*pe_1*pe_1*v_1_31 + 0.5*pe_1*po_1*v_2_5 + 0.5*pe_1*po_2*v_2_9 + 0.5*pe_1*po_1*pe_1*v_2_13 + 0.5*pe_1*po_3*v_2_17 + 0.5*pe_1*po_1*pe_2*v_2_21 + 0.5*pe_1*po_2*pe_1*v_2_25 + 0.5*pe_1*po_1*pe_1*pe_1*v_2_29 + 0.5*po_1*po_1*v_3_4 + 0.5*po_1*v_3_5 + 0.5*po_1*po_2*v_3_8 + 0.5*po_2*v_3_9 + 0.5*po_1*po_1*pe_1*v_3_12 + 0.5*po_1*pe_1*v_3_13 + 0.5*po_1*po_3*v_3_16 + 0.5*po_3*v_3_17 + 0.5*po_1*po_1*pe_2*v_3_20 + 0.5*po_1*pe_2*v_3_21 + 0.5*po_1*po_2*pe_1*v_3_24 + 0.5*po_2*pe_1*v_3_25 + 0.5*po_1*po_1*pe_1*pe_1*v_3_28 + 0.5*po_1*pe_1*pe_1*v_3_29 + 0.5*pe_2*po_1*v_4_9 + 0.5*po_1*po_1*po_1*v_4_11 + 0.5*pe_2*po_2*v_4_17 + 0.5*po_1*po_1*po_2*v_4_19 + 0.5*pe_2*po_1*pe_1*v_4_25 + 0.5*po_1*po_1*po_1*pe_1*v_4_27 + 0.5*po_2*po_1*v_5_8 + 0.5*po_1*v_5_9 + 0.5*pe_1*po_1*po_1*v_5_10 + 0.5*po_1*po_1*v_5_11 + 0.5*po_2*po_2*v_5_16 + 0.5*po_2*v_5_17 + 0.5*pe_1*po_1*po_2*v_5_18 + 0.5*po_1*po_2*v_5_19 + 0.5*po_2*po_1*pe_1*v_5_24 + 0.5*po_1*pe_1*v_5_25 + 0.5*pe_1*po_1*po_1*pe_1*v_5_26 + 0.5*po_1*po_1*pe_1*v_5_27 + 0.5*pe_1*pe_1*po_1*v_6_9 + 0.5*pe_1*pe_1*po_2*v_6_17 + 0.5*pe_1*pe_1*po_1*pe_1*v_6_25 + 0.5*po_1*pe_1*po_1*v_7_8 + 0.5*pe_1*po_1*v_7_9 + 0.5*po_1*pe_1*po_2*v_7_16 + 0.5*pe_1*po_2*v_7_17 + 0.5*po_1*pe_1*po_1*pe_1*v_7_24 + 0.5*pe_1*po_1*pe_1*v_7_25 + 0.5*pe_3*po_1*v_8_17 + 0.5*po_1*po_2*po_1*v_8_19 + 0.5*po_2*po_1*po_1*v_8_21 + 0.5*po_1*pe_1*po_1*po_1*v_8_23 + 0.5*po_3*po_1*v_9_16 + 0.5*po_1*v_9_17 + 0.5*pe_1*po_2*po_1*v_9_18 + 0.5*po_2*po_1*v_9_19 + 0.5*pe_2*po_1*po_1*v_9_20 + 0.5*po_1*po_1*v_9_21 + 0.5*pe_1*pe_1*po_1*po_1*v_9_22 + 0.5*pe_1*po_1*po_1*v_9_23 + 0.5*pe_1*pe_2*po_1*v_10_17 + 0.5*pe_1*po_1*po_1*po_1*v_10_21 + 0.5*po_1*pe_2*po_1*v_11_16 + 0.5*pe_2*po_1*v_11_17 + 0.5*po_1*po_1*po_1*po_1*v_11_20 + 0.5*po_1*po_1*po_1*v_11_21 + 0.5*pe_2*pe_1*po_1*v_12_17 + 0.5*po_1*po_1*pe_1*po_1*v_12_19 + 0.5*po_2*pe_1*po_1*v_13_16 + 0.5*pe_1*po_1*v_13_17 + 0.5*pe_1*po_1*pe_1*po_1*v_13_18 + 0.5*po_1*pe_1*po_1*v_13_19 + 0.5*pe_1*pe_1*pe_1*po_1*v_14_17 + 0.5*po_1*pe_1*pe_1*po_1*v_15_16 + 0.5*pe_1*pe_1*po_1*v_15_17
    recflux_2 <- 0.5*v_0_2 + 0.5*po_1*v_0_3 + 0.5*po_1*v_0_6 + 0.5*po_1*po_1*v_0_7 + 0.5*po_2*v_0_10 + 0.5*po_1*po_2*v_0_11 + 0.5*po_1*pe_1*v_0_14 + 0.5*po_1*po_1*pe_1*v_0_15 + 0.5*po_3*v_0_18 + 0.5*po_1*po_3*v_0_19 + 0.5*po_1*pe_2*v_0_22 + 0.5*po_1*po_1*pe_2*v_0_23 + 0.5*po_2*pe_1*v_0_26 + 0.5*po_1*po_2*pe_1*v_0_27 + 0.5*po_1*pe_1*pe_1*v_0_30 + 0.5*po_1*po_1*pe_1*pe_1*v_0_31 + 0.5*pe_1*v_1_2 + 0.5*pe_1*po_1*v_1_6 + 0.5*pe_1*po_2*v_1_10 + 0.5*pe_1*po_1*pe_1*v_1_14 + 0.5*pe_1*po_3*v_1_18 + 0.5*pe_1*po_1*pe_2*v_1_22 + 0.5*pe_1*po_2*pe_1*v_1_26 + 0.5*pe_1*po_1*pe_1*pe_1*v_1_30 + 1*v_2_2 + 0.5*v_2_3 + 0.5*pe_1*v_2_4 + 0.5*pe_1*pe_1*v_2_5 + 0.5*v_2_6 + 0.5*pe_2*v_2_7 + 0.5*pe_2*v_2_8 + 0.5*pe_1*pe_2*v_2_9 + 0.5*v_2_10 + 0.5*pe_3*v_2_11 + 0.5*pe_1*pe_1*v_2_12 + 0.5*pe_1*pe_1*pe_1*v_2_13 + 0.5*pe_1*v_2_14 + 0.5*pe_2*pe_1*v_2_15 + 0.5*pe_3*v_2_16 + 0.5*pe_1*pe_3*v_2_17 + 0.5*v_2_18 + 0.5*pe_4*v_2_19 + 0.5*pe_1*pe_2*v_2_20 + 0.5*pe_1*pe_1*pe_2*v_2_21 + 0.5*pe_2*v_2_22 + 0.5*pe_2*pe_2*v_2_23 + 0.5*pe_2*pe_1*v_2_24 + 0.5*pe_1*pe_2*pe_1*v_2_25 + 0.5*pe_1*v_2_26 + 0.5*pe_3*pe_1*v_2_27 + 0.5*pe_1*pe_1*pe_1*v_2_28 + 0.5*pe_1*pe_1*pe_1*pe_1*v_2_29 + 0.5*pe_1*pe_1*v_2_30 + 0.5*pe_2*pe_1*pe_1*v_2_31 + 0.5*po_1*pe_1*v_3_4 + 0.5*po_2*v_3_6 + 0.5*po_1*pe_2*v_3_8 + 0.5*po_3*v_3_10 + 0.5*po_1*pe_1*pe_1*v_3_12 + 0.5*po_2*pe_1*v_3_14 + 0.5*po_1*pe_3*v_3_16 + 0.5*po_4*v_3_18 + 0.5*po_1*pe_1*pe_2*v_3_20 + 0.5*po_2*pe_2*v_3_22 + 0.5*po_1*pe_2*pe_1*v_3_24 + 0.5*po_3*pe_1*v_3_26 + 0.5*po_1*pe_1*pe_1*pe_1*v_3_28 + 0.5*po_2*pe_1*pe_1*v_3_30 + 0.5*pe_1*po_1*v_4_10 + 0.5*po_1*pe_1*po_1*v_4_11 + 0.5*pe_1*po_2*v_4_18 + 0.5*po_1*pe_1*po_2*v_4_19 + 0.5*pe_1*po_1*pe_1*v_4_26 + 0.5*po_1*pe_1*po_1*pe_1*v_4_27 + 0.5*pe_1*pe_1*po_1*v_5_10 + 0.5*pe_1*pe_1*po_2*v_5_18 + 0.5*pe_1*pe_1*po_1*pe_1*v_5_26 + 0.5*po_1*po_1*v_6_8 + 0.5*pe_1*po_1*po_1*v_6_9 + 0.5*po_1*v_6_10 + 0.5*po_2*po_1*v_6_11 + 0.5*po_1*po_2*v_6_16 + 0.5*pe_1*po_1*po_2*v_6_17 + 0.5*po_2*v_6_18 + 0.5*po_2*po_2*v_6_19 + 0.5*po_1*po_1*pe_1*v_6_24 + 0.5*pe_1*po_1*po_1*pe_1*v_6_25 + 0.5*po_1*pe_1*v_6_26 + 0.5*po_2*po_1*pe_1*v_6_27 + 0.5*po_1*po_1*po_1*v_7_8 + 0.5*pe_2*po_1*v_7_10 + 0.5*po_1*po_1*po_2*v_7_16 + 0.5*pe_2*po_2*v_7_18 + 0.5*po_1*po_1*po_1*pe_1*v_7_24 + 0.5*pe_2*po_1*pe_1*v_7_26 + 0.5*pe_2*po_1*v_8_18 + 0.5*po_1*pe_2*po_1*v_8_19 + 0.5*po_1*po_1*po_1*v_8_22 + 0.5*po_1*po_1*po_1*po_1*v_8_23 + 0.5*pe_1*pe_2*po_1*v_9_18 + 0.5*pe_1*po_1*po_1*po_1*v_9_22 + 0.5*po_2*po_1*v_10_16 + 0.5*pe_1*po_2*po_1*v_10_17 + 0.5*po_1*v_10_18 + 0.5*po_3*po_1*v_10_19 + 0.5*pe_1*po_1*po_1*v_10_20 + 0.5*pe_1*pe_1*po_1*po_1*v_10_21 + 0.5*po_1*po_1*v_10_22 + 0.5*pe_2*po_1*po_1*v_10_23 + 0.5*po_1*po_2*po_1*v_11_16 + 0.5*pe_3*po_1*v_11_18 + 0.5*po_1*pe_1*po_1*po_1*v_11_20 + 0.5*po_2*po_1*po_1*v_11_22 + 0.5*pe_1*pe_1*po_1*v_12_18 + 0.5*po_1*pe_1*pe_1*po_1*v_12_19 + 0.5*pe_1*pe_1*pe_1*po_1*v_13_18 + 0.5*po_1*pe_1*po_1*v_14_16 + 0.5*pe_1*po_1*pe_1*po_1*v_14_17 + 0.5*pe_1*po_1*v_14_18 + 0.5*po_2*pe_1*po_1*v_14_19 + 0.5*po_1*po_1*pe_1*po_1*v_15_16 + 0.5*pe_2*pe_1*po_1*v_15_18
    recflux_3 <- 0.5*pe_1*v_0_3 + 0.5*pe_1*po_1*v_0_7 + 0.5*pe_1*po_2*v_0_11 + 0.5*pe_1*po_1*pe_1*v_0_15 + 0.5*pe_1*po_3*v_0_19 + 0.5*pe_1*po_1*pe_2*v_0_23 + 0.5*pe_1*po_2*pe_1*v_0_27 + 0.5*pe_1*po_1*pe_1*pe_1*v_0_31 + 0.5*po_1*v_1_2 + 0.5*v_1_3 + 0.5*po_1*po_1*v_1_6 + 0.5*po_1*v_1_7 + 0.5*po_1*po_2*v_1_10 + 0.5*po_2*v_1_11 + 0.5*po_1*po_1*pe_1*v_1_14 + 0.5*po_1*pe_1*v_1_15 + 0.5*po_1*po_3*v_1_18 + 0.5*po_3*v_1_19 + 0.5*po_1*po_1*pe_2*v_1_22 + 0.5*po_1*pe_2*v_1_23 + 0.5*po_1*po_2*pe_1*v_1_26 + 0.5*po_2*pe_1*v_1_27 + 0.5*po_1*po_1*pe_1*pe_1*v_1_30 + 0.5*po_1*pe_1*pe_1*v_1_31 + 0.5*v_2_3 + 0.5*po_1*pe_1*v_2_5 + 0.5*po_2*v_2_7 + 0.5*po_1*pe_2*v_2_9 + 0.5*po_3*v_2_11 + 0.5*po_1*pe_1*pe_1*v_2_13 + 0.5*po_2*pe_1*v_2_15 + 0.5*po_1*pe_3*v_2_17 + 0.5*po_4*v_2_19 + 0.5*po_1*pe_1*pe_2*v_2_21 + 0.5*po_2*pe_2*v_2_23 + 0.5*po_1*pe_2*pe_1*v_2_25 + 0.5*po_3*pe_1*v_2_27 + 0.5*po_1*pe_1*pe_1*pe_1*v_2_29 + 0.5*po_2*pe_1*pe_1*v_2_31 + 1*v_3_3 + 0.5*pe_1*pe_1*v_3_4 + 0.5*pe_1*v_3_5 + 0.5*pe_2*v_3_6 + 0.5*v_3_7 + 0.5*pe_1*pe_2*v_3_8 + 0.5*pe_2*v_3_9 + 0.5*pe_3*v_3_10 + 0.5*v_3_11 + 0.5*pe_1*pe_1*pe_1*v_3_12 + 0.5*pe_1*pe_1*v_3_13 + 0.5*pe_2*pe_1*v_3_14 + 0.5*pe_1*v_3_15 + 0.5*pe_1*pe_3*v_3_16 + 0.5*pe_3*v_3_17 + 0.5*pe_4*v_3_18 + 0.5*v_3_19 + 0.5*pe_1*pe_1*pe_2*v_3_20 + 0.5*pe_1*pe_2*v_3_21 + 0.5*pe_2*pe_2*v_3_22 + 0.5*pe_2*v_3_23 + 0.5*pe_1*pe_2*pe_1*v_3_24 + 0.5*pe_2*pe_1*v_3_25 + 0.5*pe_3*pe_1*v_3_26 + 0.5*pe_1*v_3_27 + 0.5*pe_1*pe_1*pe_1*pe_1*v_3_28 + 0.5*pe_1*pe_1*pe_1*v_3_29 + 0.5*pe_2*pe_1*pe_1*v_3_30 + 0.5*pe_1*pe_1*v_3_31 + 0.5*pe_1*pe_1*po_1*v_4_11 + 0.5*pe_1*pe_1*po_2*v_4_19 + 0.5*pe_1*pe_1*po_1*pe_1*v_4_27 + 0.5*po_1*pe_1*po_1*v_5_10 + 0.5*pe_1*po_1*v_5_11 + 0.5*po_1*pe_1*po_2*v_5_18 + 0.5*pe_1*po_2*v_5_19 + 0.5*po_1*pe_1*po_1*pe_1*v_5_26 + 0.5*pe_1*po_1*pe_1*v_5_27 + 0.5*po_1*po_1*po_1*v_6_9 + 0.5*pe_2*po_1*v_6_11 + 0.5*po_1*po_1*po_2*v_6_17 + 0.5*pe_2*po_2*v_6_19 + 0.5*po_1*po_1*po_1*pe_1*v_6_25 + 0.5*pe_2*po_1*pe_1*v_6_27 + 0.5*pe_1*po_1*po_1*v_7_8 + 0.5*po_1*po_1*v_7_9 + 0.5*po_2*po_1*v_7_10 + 0.5*po_1*v_7_11 + 0.5*pe_1*po_1*po_2*v_7_16 + 0.5*po_1*po_2*v_7_17 + 0.5*po_2*po_2*v_7_18 + 0.5*po_2*v_7_19 + 0.5*pe_1*po_1*po_1*pe_1*v_7_24 + 0.5*po_1*po_1*pe_1*v_7_25 + 0.5*po_2*po_1*pe_1*v_7_26 + 0.5*po_1*pe_1*v_7_27 + 0.5*pe_1*pe_2*po_1*v_8_19 + 0.5*pe_1*po_1*po_1*po_1*v_8_23 + 0.5*po_1*pe_2*po_1*v_9_18 + 0.5*pe_2*po_1*v_9_19 + 0.5*po_1*po_1*po_1*po_1*v_9_22 + 0.5*po_1*po_1*po_1*v_9_23 + 0.5*po_1*po_2*po_1*v_10_17 + 0.5*pe_3*po_1*v_10_19 + 0.5*po_1*pe_1*po_1*po_1*v_10_21 + 0.5*po_2*po_1*po_1*v_10_23 + 0.5*pe_1*po_2*po_1*v_11_16 + 0.5*po_2*po_1*v_11_17 + 0.5*po_3*po_1*v_11_18 + 0.5*po_1*v_11_19 + 0.5*pe_1*pe_1*po_1*po_1*v_11_20 + 0.5*pe_1*po_1*po_1*v_11_21 + 0.5*pe_2*po_1*po_1*v_11_22 + 0.5*po_1*po_1*v_11_23 + 0.5*pe_1*pe_1*pe_1*po_1*v_12_19 + 0.5*po_1*pe_1*pe_1*po_1*v_13_18 + 0.5*pe_1*pe_1*po_1*v_13_19 + 0.5*po_1*po_1*pe_1*po_1*v_14_17 + 0.5*pe_2*pe_1*po_1*v_14_19 + 0.5*pe_1*po_1*pe_1*po_1*v_15_16 + 0.5*po_1*pe_1*po_1*v_15_17 + 0.5*po_2*pe_1*po_1*v_15_18 + 0.5*pe_1*po_1*v_15_19
    recflux_4 <- 0.5*v_0_4 + 0.5*po_2*v_0_5 + 0.5*po_1*v_0_6 + 0.5*pe_1*po_1*v_0_7 + 0.5*po_1*v_0_12 + 0.5*po_2*po_1*v_0_13 + 0.5*po_1*po_1*v_0_14 + 0.5*pe_1*po_1*po_1*v_0_15 + 0.5*po_2*v_0_20 + 0.5*po_2*po_2*v_0_21 + 0.5*po_1*po_2*v_0_22 + 0.5*pe_1*po_1*po_2*v_0_23 + 0.5*po_1*pe_1*v_0_28 + 0.5*po_2*po_1*pe_1*v_0_29 + 0.5*po_1*po_1*pe_1*v_0_30 + 0.5*pe_1*po_1*po_1*pe_1*v_0_31 + 0.5*pe_2*v_1_4 + 0.5*po_1*po_1*v_1_6 + 0.5*pe_2*po_1*v_1_12 + 0.5*po_1*po_1*po_1*v_1_14 + 0.5*pe_2*po_2*v_1_20 + 0.5*po_1*po_1*po_2*v_1_22 + 0.5*pe_2*po_1*pe_1*v_1_28 + 0.5*po_1*po_1*po_1*pe_1*v_1_30 + 0.5*pe_1*v_2_4 + 0.5*po_1*pe_1*v_2_5 + 0.5*pe_1*po_1*v_2_12 + 0.5*po_1*pe_1*po_1*v_2_13 + 0.5*pe_1*po_2*v_2_20 + 0.5*po_1*pe_1*po_2*v_2_21 + 0.5*pe_1*po_1*pe_1*v_2_28 + 0.5*po_1*pe_1*po_1*pe_1*v_2_29 + 0.5*pe_1*pe_1*v_3_4 + 0.5*pe_1*pe_1*po_1*v_3_12 + 0.5*pe_1*pe_1*po_2*v_3_20 + 0.5*pe_1*pe_1*po_1*pe_1*v_3_28 + 1*v_4_4 + 0.5*v_4_5 + 0.5*v_4_6 + 0.5*pe_1*v_4_7 + 0.5*pe_1*v_4_8 + 0.5*pe_2*pe_1*v_4_9 + 0.5*pe_1*pe_1*v_4_10 + 0.5*pe_1*pe_1*pe_1*v_4_11 + 0.5*v_4_12 + 0.5*pe_3*v_4_13 + 0.5*pe_2*v_4_14 + 0.5*pe_1*pe_2*v_4_15 + 0.5*pe_2*v_4_16 + 0.5*pe_2*pe_2*v_4_17 + 0.5*pe_1*pe_2*v_4_18 + 0.5*pe_1*pe_1*pe_2*v_4_19 + 0.5*v_4_20 + 0.5*pe_4*v_4_21 + 0.5*pe_3*v_4_22 + 0.5*pe_1*pe_3*v_4_23 + 0.5*pe_1*pe_1*v_4_24 + 0.5*pe_2*pe_1*pe_1*v_4_25 + 0.5*pe_1*pe_1*pe_1*v_4_26 + 0.5*pe_1*pe_1*pe_1*pe_1*v_4_27 + 0.5*pe_1*v_4_28 + 0.5*pe_3*pe_1*v_4_29 + 0.5*pe_2*pe_1*v_4_30 + 0.5*pe_1*pe_2*pe_1*v_4_31 + 0.5*po_1*v_5_6 + 0.5*po_2*pe_1*v_5_8 + 0.5*po_1*pe_1*pe_1*v_5_10 + 0.5*po_3*v_5_12 + 0.5*po_1*pe_2*v_5_14 + 0.5*po_2*pe_2*v_5_16 + 0.5*po_1*pe_1*pe_2*v_5_18 + 0.5*po_4*v_5_20 + 0.5*po_1*pe_3*v_5_22 + 0.5*po_2*pe_1*pe_1*v_5_24 + 0.5*po_1*pe_1*pe_1*pe_1*v_5_26 + 0.5*po_3*pe_1*v_5_28 + 0.5*po_1*pe_2*pe_1*v_5_30 + 0.5*po_1*pe_1*v_6_8 + 0.5*po_1*po_1*pe_1*v_6_9 + 0.5*po_2*v_6_12 + 0.5*po_1*po_2*v_6_13 + 0.5*po_1*pe_2*v_6_16 + 0.5*po_1*po_1*pe_2*v_6_17 + 0.5*po_3*v_6_20 + 0.5*po_1*po_3*v_6_21 + 0.5*po_1*pe_1*pe_1*v_6_24 + 0.5*po_1*po_1*pe_1*pe_1*v_6_25 + 0.5*po_2*pe_1*v_6_28 + 0.5*po_1*po_2*pe_1*v_6_29 + 0.5*pe_1*po_1*pe_1*v_7_8 + 0.5*pe_1*po_2*v_7_12 + 0.5*pe_1*po_1*pe_2*v_7_16 + 0.5*pe_1*po_3*v_7_20 + 0.5*pe_1*po_1*pe_1*pe_1*v_7_24 + 0.5*pe_1*po_2*pe_1*v_7_28 + 0.5*pe_1*po_1*v_8_20 + 0.5*po_2*pe_1*po_1*v_8_21 + 0.5*po_1*pe_1*po_1*v_8_22 + 0.5*pe_1*po_1*pe_1*po_1*v_8_23 + 0.5*pe_2*pe_1*po_1*v_9_20 + 0.5*po_1*po_1*pe_1*po_1*v_9_22 + 0.5*pe_1*pe_1*po_1*v_10_20 + 0.5*po_1*pe_1*pe_1*po_1*v_10_21 + 0.5*pe_1*pe_1*pe_1*po_1*v_11_20 + 0.5*po_1*po_1*v_12_16 + 0.5*pe_2*po_1*po_1*v_12_17 + 0.5*pe_1*po_1*po_1*v_12_18 + 0.5*pe_1*pe_1*po_1*po_1*v_12_19 + 0.5*po_1*v_12_20 + 0.5*po_3*po_1*v_12_21 + 0.5*po_2*po_1*v_12_22 + 0.5*pe_1*po_2*po_1*v_12_23 + 0.5*po_2*po_1*po_1*v_13_16 + 0.5*po_1*pe_1*po_1*po_1*v_13_18 + 0.5*pe_3*po_1*v_13_20 + 0.5*po_1*po_2*po_1*v_13_22 + 0.5*po_1*po_1*po_1*v_14_16 + 0.5*po_1*po_1*po_1*po_1*v_14_17 + 0.5*pe_2*po_1*v_14_20 + 0.5*po_1*pe_2*po_1*v_14_21 + 0.5*pe_1*po_1*po_1*po_1*v_15_16 + 0.5*pe_1*pe_2*po_1*v_15_20
    recflux_5 <- 0.5*pe_2*v_0_5 + 0.5*po_1*po_1*v_0_7 + 0.5*pe_2*po_1*v_0_13 + 0.5*po_1*po_1*po_1*v_0_15 + 0.5*pe_2*po_2*v_0_21 + 0.5*po_1*po_1*po_2*v_0_23 + 0.5*pe_2*po_1*pe_1*v_0_29 + 0.5*po_1*po_1*po_1*pe_1*v_0_31 + 0.5*po_2*v_1_4 + 0.5*v_1_5 + 0.5*pe_1*po_1*v_1_6 + 0.5*po_1*v_1_7 + 0.5*po_2*po_1*v_1_12 + 0.5*po_1*v_1_13 + 0.5*pe_1*po_1*po_1*v_1_14 + 0.5*po_1*po_1*v_1_15 + 0.5*po_2*po_2*v_1_20 + 0.5*po_2*v_1_21 + 0.5*pe_1*po_1*po_2*v_1_22 + 0.5*po_1*po_2*v_1_23 + 0.5*po_2*po_1*pe_1*v_1_28 + 0.5*po_1*pe_1*v_1_29 + 0.5*pe_1*po_1*po_1*pe_1*v_1_30 + 0.5*po_1*po_1*pe_1*v_1_31 + 0.5*pe_1*pe_1*v_2_5 + 0.5*pe_1*pe_1*po_1*v_2_13 + 0.5*pe_1*pe_1*po_2*v_2_21 + 0.5*pe_1*pe_1*po_1*pe_1*v_2_29 + 0.5*po_1*pe_1*v_3_4 + 0.5*pe_1*v_3_5 + 0.5*po_1*pe_1*po_1*v_3_12 + 0.5*pe_1*po_1*v_3_13 + 0.5*po_1*pe_1*po_2*v_3_20 + 0.5*pe_1*po_2*v_3_21 + 0.5*po_1*pe_1*po_1*pe_1*v_3_28 + 0.5*pe_1*po_1*pe_1*v_3_29 + 0.5*v_4_5 + 0.5*po_1*v_4_7 + 0.5*po_2*pe_1*v_4_9 + 0.5*po_1*pe_1*pe_1*v_4_11 + 0.5*po_3*v_4_13 + 0.5*po_1*pe_2*v_4_15 + 0.5*po_2*pe_2*v_4_17 + 0.5*po_1*pe_1*pe_2*v_4_19 + 0.5*po_4*v_4_21 + 0.5*po_1*pe_3*v_4_23 + 0.5*po_2*pe_1*pe_1*v_4_25 + 0.5*po_1*pe_1*pe_1*pe_1*v_4_27 + 0.5*po_3*pe_1*v_4_29 + 0.5*po_1*pe_2*pe_1*v_4_31 + 1*v_5_5 + 0.5*pe_1*v_5_6 + 0.5*v_5_7 + 0.5*pe_2*pe_1*v_5_8 + 0.5*pe_1*v_5_9 + 0.5*pe_1*pe_1*pe_1*v_5_10 + 0.5*pe_1*pe_1*v_5_11 + 0.5*pe_3*v_5_12 + 0.5*v_5_13 + 0.5*pe_1*pe_2*v_5_14 + 0.5*pe_2*v_5_15 + 0.5*pe_2*pe_2*v_5_16 + 0.5*pe_2*v_5_17 + 0.5*pe_1*pe_1*pe_2*v_5_18 + 0.5*pe_1*pe_2*v_5_19 + 0.5*pe_4*v_5_20 + 0.5*v_5_21 + 0.5*pe_1*pe_3*v_5_22 + 0.5*pe_3*v_5_23 + 0.5*pe_2*pe_1*pe_1*v_5_24 + 0.5*pe_1*pe_1*v_5_25 + 0.5*pe_1*pe_1*pe_1*pe_1*v_5_26 + 0.5*pe_1*pe_1*pe_1*v_5_27 + 0.5*pe_3*pe_1*v_5_28 + 0.5*pe_1*v_5_29 + 0.5*pe_1*pe_2*pe_1*v_5_30 + 0.5*pe_2*pe_1*v_5_31 + 0.5*pe_1*po_1*pe_1*v_6_9 + 0.5*pe_1*po_2*v_6_13 + 0.5*pe_1*po_1*pe_2*v_6_17 + 0.5*pe_1*po_3*v_6_21 + 0.5*pe_1*po_1*pe_1*pe_1*v_6_25 + 0.5*pe_1*po_2*pe_1*v_6_29 + 0.5*po_1*po_1*pe_1*v_7_8 + 0.5*po_1*pe_1*v_7_9 + 0.5*po_1*po_2*v_7_12 + 0.5*po_2*v_7_13 + 0.5*po_1*po_1*pe_2*v_7_16 + 0.5*po_1*pe_2*v_7_17 + 0.5*po_1*po_3*v_7_20 + 0.5*po_3*v_7_21 + 0.5*po_1*po_1*pe_1*pe_1*v_7_24 + 0.5*po_1*pe_1*pe_1*v_7_25 + 0.5*po_1*po_2*pe_1*v_7_28 + 0.5*po_2*pe_1*v_7_29 + 0.5*pe_2*pe_1*po_1*v_8_21 + 0.5*po_1*po_1*pe_1*po_1*v_8_23 + 0.5*po_2*pe_1*po_1*v_9_20 + 0.5*pe_1*po_1*v_9_21 + 0.5*pe_1*po_1*pe_1*po_1*v_9_22 + 0.5*po_1*pe_1*po_1*v_9_23 + 0.5*pe_1*pe_1*pe_1*po_1*v_10_21 + 0.5*po_1*pe_1*pe_1*po_1*v_11_20 + 0.5*pe_1*pe_1*po_1*v_11_21 + 0.5*po_2*po_1*po_1*v_12_17 + 0.5*po_1*pe_1*po_1*po_1*v_12_19 + 0.5*pe_3*po_1*v_12_21 + 0.5*po_1*po_2*po_1*v_12_23 + 0.5*pe_2*po_1*po_1*v_13_16 + 0.5*po_1*po_1*v_13_17 + 0.5*pe_1*pe_1*po_1*po_1*v_13_18 + 0.5*pe_1*po_1*po_1*v_13_19 + 0.5*po_3*po_1*v_13_20 + 0.5*po_1*v_13_21 + 0.5*pe_1*po_2*po_1*v_13_22 + 0.5*po_2*po_1*v_13_23 + 0.5*pe_1*po_1*po_1*po_1*v_14_17 + 0.5*pe_1*pe_2*po_1*v_14_21 + 0.5*po_1*po_1*po_1*po_1*v_15_16 + 0.5*po_1*po_1*po_1*v_15_17 + 0.5*po_1*pe_2*po_1*v_15_20 + 0.5*pe_2*po_1*v_15_21
    recflux_6 <- 0.5*pe_1*v_0_6 + 0.5*po_1*pe_1*v_0_7 + 0.5*pe_1*po_1*v_0_14 + 0.5*po_1*pe_1*po_1*v_0_15 + 0.5*pe_1*po_2*v_0_22 + 0.5*po_1*pe_1*po_2*v_0_23 + 0.5*pe_1*po_1*pe_1*v_0_30 + 0.5*po_1*pe_1*po_1*pe_1*v_0_31 + 0.5*pe_1*pe_1*v_1_6 + 0.5*pe_1*pe_1*po_1*v_1_14 + 0.5*pe_1*pe_1*po_2*v_1_22 + 0.5*pe_1*pe_1*po_1*pe_1*v_1_30 + 0.5*po_1*v_2_4 + 0.5*pe_1*po_1*v_2_5 + 0.5*v_2_6 + 0.5*po_2*v_2_7 + 0.5*po_1*po_1*v_2_12 + 0.5*pe_1*po_1*po_1*v_2_13 + 0.5*po_1*v_2_14 + 0.5*po_2*po_1*v_2_15 + 0.5*po_1*po_2*v_2_20 + 0.5*pe_1*po_1*po_2*v_2_21 + 0.5*po_2*v_2_22 + 0.5*po_2*po_2*v_2_23 + 0.5*po_1*po_1*pe_1*v_2_28 + 0.5*pe_1*po_1*po_1*pe_1*v_2_29 + 0.5*po_1*pe_1*v_2_30 + 0.5*po_2*po_1*pe_1*v_2_31 + 0.5*po_1*po_1*v_3_4 + 0.5*pe_2*v_3_6 + 0.5*po_1*po_1*po_1*v_3_12 + 0.5*pe_2*po_1*v_3_14 + 0.5*po_1*po_1*po_2*v_3_20 + 0.5*pe_2*po_2*v_3_22 + 0.5*po_1*po_1*po_1*pe_1*v_3_28 + 0.5*pe_2*po_1*pe_1*v_3_30 + 0.5*v_4_6 + 0.5*po_1*v_4_7 + 0.5*po_1*pe_1*v_4_10 + 0.5*po_1*po_1*pe_1*v_4_11 + 0.5*po_2*v_4_14 + 0.5*po_1*po_2*v_4_15 + 0.5*po_1*pe_2*v_4_18 + 0.5*po_1*po_1*pe_2*v_4_19 + 0.5*po_3*v_4_22 + 0.5*po_1*po_3*v_4_23 + 0.5*po_1*pe_1*pe_1*v_4_26 + 0.5*po_1*po_1*pe_1*pe_1*v_4_27 + 0.5*po_2*pe_1*v_4_30 + 0.5*po_1*po_2*pe_1*v_4_31 + 0.5*pe_1*v_5_6 + 0.5*pe_1*po_1*pe_1*v_5_10 + 0.5*pe_1*po_2*v_5_14 + 0.5*pe_1*po_1*pe_2*v_5_18 + 0.5*pe_1*po_3*v_5_22 + 0.5*pe_1*po_1*pe_1*pe_1*v_5_26 + 0.5*pe_1*po_2*pe_1*v_5_30 + 1*v_6_6 + 0.5*v_6_7 + 0.5*pe_1*pe_1*v_6_8 + 0.5*pe_1*pe_1*pe_1*v_6_9 + 0.5*pe_1*v_6_10 + 0.5*pe_2*pe_1*v_6_11 + 0.5*pe_2*v_6_12 + 0.5*pe_1*pe_2*v_6_13 + 0.5*v_6_14 + 0.5*pe_3*v_6_15 + 0.5*pe_1*pe_2*v_6_16 + 0.5*pe_1*pe_1*pe_2*v_6_17 + 0.5*pe_2*v_6_18 + 0.5*pe_2*pe_2*v_6_19 + 0.5*pe_3*v_6_20 + 0.5*pe_1*pe_3*v_6_21 + 0.5*v_6_22 + 0.5*pe_4*v_6_23 + 0.5*pe_1*pe_1*pe_1*v_6_24 + 0.5*pe_1*pe_1*pe_1*pe_1*v_6_25 + 0.5*pe_1*pe_1*v_6_26 + 0.5*pe_2*pe_1*pe_1*v_6_27 + 0.5*pe_2*pe_1*v_6_28 + 0.5*pe_1*pe_2*pe_1*v_6_29 + 0.5*pe_1*v_6_30 + 0.5*pe_3*pe_1*v_6_31 + 0.5*po_1*pe_1*pe_1*v_7_8 + 0.5*po_2*pe_1*v_7_10 + 0.5*po_1*pe_2*v_7_12 + 0.5*po_3*v_7_14 + 0.5*po_1*pe_1*pe_2*v_7_16 + 0.5*po_2*pe_2*v_7_18 + 0.5*po_1*pe_3*v_7_20 + 0.5*po_4*v_7_22 + 0.5*po_1*pe_1*pe_1*pe_1*v_7_24 + 0.5*po_2*pe_1*pe_1*v_7_26 + 0.5*po_1*pe_2*pe_1*v_7_28 + 0.5*po_3*pe_1*v_7_30 + 0.5*pe_1*pe_1*po_1*v_8_22 + 0.5*po_1*pe_1*pe_1*po_1*v_8_23 + 0.5*pe_1*pe_1*pe_1*po_1*v_9_22 + 0.5*po_1*pe_1*po_1*v_10_20 + 0.5*pe_1*po_1*pe_1*po_1*v_10_21 + 0.5*pe_1*po_1*v_10_22 + 0.5*po_2*pe_1*po_1*v_10_23 + 0.5*po_1*po_1*pe_1*po_1*v_11_20 + 0.5*pe_2*pe_1*po_1*v_11_22 + 0.5*po_1*po_1*po_1*v_12_18 + 0.5*po_1*po_1*po_1*po_1*v_12_19 + 0.5*pe_2*po_1*v_12_22 + 0.5*po_1*pe_2*po_1*v_12_23 + 0.5*pe_1*po_1*po_1*po_1*v_13_18 + 0.5*pe_1*pe_2*po_1*v_13_22 + 0.5*pe_1*po_1*po_1*v_14_16 + 0.5*pe_1*pe_1*po_1*po_1*v_14_17 + 0.5*po_1*po_1*v_14_18 + 0.5*pe_2*po_1*po_1*v_14_19 + 0.5*po_2*po_1*v_14_20 + 0.5*pe_1*po_2*po_1*v_14_21 + 0.5*po_1*v_14_22 + 0.5*po_3*po_1*v_14_23 + 0.5*po_1*pe_1*po_1*po_1*v_15_16 + 0.5*po_2*po_1*po_1*v_15_18 + 0.5*po_1*po_2*po_1*v_15_20 + 0.5*pe_3*po_1*v_15_22
    recflux_7 <- 0.5*pe_1*pe_1*v_0_7 + 0.5*pe_1*pe_1*po_1*v_0_15 + 0.5*pe_1*pe_1*po_2*v_0_23 + 0.5*pe_1*pe_1*po_1*pe_1*v_0_31 + 0.5*po_1*pe_1*v_1_6 + 0.5*pe_1*v_1_7 + 0.5*po_1*pe_1*po_1*v_1_14 + 0.5*pe_1*po_1*v_1_15 + 0.5*po_1*pe_1*po_2*v_1_22 + 0.5*pe_1*po_2*v_1_23 + 0.5*po_1*pe_1*po_1*pe_1*v_1_30 + 0.5*pe_1*po_1*pe_1*v_1_31 + 0.5*po_1*po_1*v_2_5 + 0.5*pe_2*v_2_7 + 0.5*po_1*po_1*po_1*v_2_13 + 0.5*pe_2*po_1*v_2_15 + 0.5*po_1*po_1*po_2*v_2_21 + 0.5*pe_2*po_2*v_2_23 + 0.5*po_1*po_1*po_1*pe_1*v_2_29 + 0.5*pe_2*po_1*pe_1*v_2_31 + 0.5*pe_1*po_1*v_3_4 + 0.5*po_1*v_3_5 + 0.5*po_2*v_3_6 + 0.5*v_3_7 + 0.5*pe_1*po_1*po_1*v_3_12 + 0.5*po_1*po_1*v_3_13 + 0.5*po_2*po_1*v_3_14 + 0.5*po_1*v_3_15 + 0.5*pe_1*po_1*po_2*v_3_20 + 0.5*po_1*po_2*v_3_21 + 0.5*po_2*po_2*v_3_22 + 0.5*po_2*v_3_23 + 0.5*pe_1*po_1*po_1*pe_1*v_3_28 + 0.5*po_1*po_1*pe_1*v_3_29 + 0.5*po_2*po_1*pe_1*v_3_30 + 0.5*po_1*pe_1*v_3_31 + 0.5*pe_1*v_4_7 + 0.5*pe_1*po_1*pe_1*v_4_11 + 0.5*pe_1*po_2*v_4_15 + 0.5*pe_1*po_1*pe_2*v_4_19 + 0.5*pe_1*po_3*v_4_23 + 0.5*pe_1*po_1*pe_1*pe_1*v_4_27 + 0.5*pe_1*po_2*pe_1*v_4_31 + 0.5*po_1*v_5_6 + 0.5*v_5_7 + 0.5*po_1*po_1*pe_1*v_5_10 + 0.5*po_1*pe_1*v_5_11 + 0.5*po_1*po_2*v_5_14 + 0.5*po_2*v_5_15 + 0.5*po_1*po_1*pe_2*v_5_18 + 0.5*po_1*pe_2*v_5_19 + 0.5*po_1*po_3*v_5_22 + 0.5*po_3*v_5_23 + 0.5*po_1*po_1*pe_1*pe_1*v_5_26 + 0.5*po_1*pe_1*pe_1*v_5_27 + 0.5*po_1*po_2*pe_1*v_5_30 + 0.5*po_2*pe_1*v_5_31 + 0.5*v_6_7 + 0.5*po_1*pe_1*pe_1*v_6_9 + 0.5*po_2*pe_1*v_6_11 + 0.5*po_1*pe_2*v_6_13 + 0.5*po_3*v_6_15 + 0.5*po_1*pe_1*pe_2*v_6_17 + 0.5*po_2*pe_2*v_6_19 + 0.5*po_1*pe_3*v_6_21 + 0.5*po_4*v_6_23 + 0.5*po_1*pe_1*pe_1*pe_1*v_6_25 + 0.5*po_2*pe_1*pe_1*v_6_27 + 0.5*po_1*pe_2*pe_1*v_6_29 + 0.5*po_3*pe_1*v_6_31 + 1*v_7_7 + 0.5*pe_1*pe_1*pe_1*v_7_8 + 0.5*pe_1*pe_1*v_7_9 + 0.5*pe_2*pe_1*v_7_10 + 0.5*pe_1*v_7_11 + 0.5*pe_1*pe_2*v_7_12 + 0.5*pe_2*v_7_13 + 0.5*pe_3*v_7_14 + 0.5*v_7_15 + 0.5*pe_1*pe_1*pe_2*v_7_16 + 0.5*pe_1*pe_2*v_7_17 + 0.5*pe_2*pe_2*v_7_18 + 0.5*pe_2*v_7_19 + 0.5*pe_1*pe_3*v_7_20 + 0.5*pe_3*v_7_21 + 0.5*pe_4*v_7_22 + 0.5*v_7_23 + 0.5*pe_1*pe_1*pe_1*pe_1*v_7_24 + 0.5*pe_1*pe_1*pe_1*v_7_25 + 0.5*pe_2*pe_1*pe_1*v_7_26 + 0.5*pe_1*pe_1*v_7_27 + 0.5*pe_1*pe_2*pe_1*v_7_28 + 0.5*pe_2*pe_1*v_7_29 + 0.5*pe_3*pe_1*v_7_30 + 0.5*pe_1*v_7_31 + 0.5*pe_1*pe_1*pe_1*po_1*v_8_23 + 0.5*po_1*pe_1*pe_1*po_1*v_9_22 + 0.5*pe_1*pe_1*po_1*v_9_23 + 0.5*po_1*po_1*pe_1*po_1*v_10_21 + 0.5*pe_2*pe_1*po_1*v_10_23 + 0.5*pe_1*po_1*pe_1*po_1*v_11_20 + 0.5*po_1*pe_1*po_1*v_11_21 + 0.5*po_2*pe_1*po_1*v_11_22 + 0.5*pe_1*po_1*v_11_23 + 0.5*pe_1*po_1*po_1*po_1*v_12_19 + 0.5*pe_1*pe_2*po_1*v_12_23 + 0.5*po_1*po_1*po_1*po_1*v_13_18 + 0.5*po_1*po_1*po_1*v_13_19 + 0.5*po_1*pe_2*po_1*v_13_22 + 0.5*pe_2*po_1*v_13_23 + 0.5*po_1*pe_1*po_1*po_1*v_14_17 + 0.5*po_2*po_1*po_1*v_14_19 + 0.5*po_1*po_2*po_1*v_14_21 + 0.5*pe_3*po_1*v_14_23 + 0.5*pe_1*pe_1*po_1*po_1*v_15_16 + 0.5*pe_1*po_1*po_1*v_15_17 + 0.5*pe_2*po_1*po_1*v_15_18 + 0.5*po_1*po_1*v_15_19 + 0.5*pe_1*po_2*po_1*v_15_20 + 0.5*po_2*po_1*v_15_21 + 0.5*po_3*po_1*v_15_22 + 0.5*po_1*v_15_23
    recflux_8 <- 0.5*v_0_8 + 0.5*po_3*v_0_9 + 0.5*po_2*v_0_10 + 0.5*pe_1*po_2*v_0_11 + 0.5*po_1*v_0_12 + 0.5*pe_2*po_1*v_0_13 + 0.5*pe_1*po_1*v_0_14 + 0.5*pe_1*pe_1*po_1*v_0_15 + 0.5*po_1*v_0_24 + 0.5*po_3*po_1*v_0_25 + 0.5*po_2*po_1*v_0_26 + 0.5*pe_1*po_2*po_1*v_0_27 + 0.5*po_1*po_1*v_0_28 + 0.5*pe_2*po_1*po_1*v_0_29 + 0.5*pe_1*po_1*po_1*v_0_30 + 0.5*pe_1*pe_1*po_1*po_1*v_0_31 + 0.5*pe_3*v_1_8 + 0.5*po_1*po_2*v_1_10 + 0.5*po_2*po_1*v_1_12 + 0.5*po_1*pe_1*po_1*v_1_14 + 0.5*pe_3*po_1*v_1_24 + 0.5*po_1*po_2*po_1*v_1_26 + 0.5*po_2*po_1*po_1*v_1_28 + 0.5*po_1*pe_1*po_1*po_1*v_1_30 + 0.5*pe_2*v_2_8 + 0.5*po_1*pe_2*v_2_9 + 0.5*po_1*po_1*v_2_12 + 0.5*po_1*po_1*po_1*v_2_13 + 0.5*pe_2*po_1*v_2_24 + 0.5*po_1*pe_2*po_1*v_2_25 + 0.5*po_1*po_1*po_1*v_2_28 + 0.5*po_1*po_1*po_1*po_1*v_2_29 + 0.5*pe_1*pe_2*v_3_8 + 0.5*pe_1*po_1*po_1*v_3_12 + 0.5*pe_1*pe_2*po_1*v_3_24 + 0.5*pe_1*po_1*po_1*po_1*v_3_28 + 0.5*pe_1*v_4_8 + 0.5*po_2*pe_1*v_4_9 + 0.5*po_1*pe_1*v_4_10 + 0.5*pe_1*po_1*pe_1*v_4_11 + 0.5*pe_1*po_1*v_4_24 + 0.5*po_2*pe_1*po_1*v_4_25 + 0.5*po_1*pe_1*po_1*v_4_26 + 0.5*pe_1*po_1*pe_1*po_1*v_4_27 + 0.5*pe_2*pe_1*v_5_8 + 0.5*po_1*po_1*pe_1*v_5_10 + 0.5*pe_2*pe_1*po_1*v_5_24 + 0.5*po_1*po_1*pe_1*po_1*v_5_26 + 0.5*pe_1*pe_1*v_6_8 + 0.5*po_1*pe_1*pe_1*v_6_9 + 0.5*pe_1*pe_1*po_1*v_6_24 + 0.5*po_1*pe_1*pe_1*po_1*v_6_25 + 0.5*pe_1*pe_1*pe_1*v_7_8 + 0.5*pe_1*pe_1*pe_1*po_1*v_7_24 + 1*v_8_8 + 0.5*v_8_9 + 0.5*v_8_10 + 0.5*pe_1*v_8_11 + 0.5*v_8_12 + 0.5*pe_2*v_8_13 + 0.5*pe_1*v_8_14 + 0.5*pe_1*pe_1*v_8_15 + 0.5*pe_1*v_8_16 + 0.5*pe_3*pe_1*v_8_17 + 0.5*pe_2*pe_1*v_8_18 + 0.5*pe_1*pe_2*pe_1*v_8_19 + 0.5*pe_1*pe_1*v_8_20 + 0.5*pe_2*pe_1*pe_1*v_8_21 + 0.5*pe_1*pe_1*pe_1*v_8_22 + 0.5*pe_1*pe_1*pe_1*pe_1*v_8_23 + 0.5*v_8_24 + 0.5*pe_4*v_8_25 + 0.5*pe_3*v_8_26 + 0.5*pe_1*pe_3*v_8_27 + 0.5*pe_2*v_8_28 + 0.5*pe_2*pe_2*v_8_29 + 0.5*pe_1*pe_2*v_8_30 + 0.5*pe_1*pe_1*pe_2*v_8_31 + 0.5*po_1*v_9_10 + 0.5*po_2*v_9_12 + 0.5*po_1*pe_1*v_9_14 + 0.5*po_3*pe_1*v_9_16 + 0.5*po_1*pe_2*pe_1*v_9_18 + 0.5*po_2*pe_1*pe_1*v_9_20 + 0.5*po_1*pe_1*pe_1*pe_1*v_9_22 + 0.5*po_4*v_9_24 + 0.5*po_1*pe_3*v_9_26 + 0.5*po_2*pe_2*v_9_28 + 0.5*po_1*pe_1*pe_2*v_9_30 + 0.5*po_1*v_10_12 + 0.5*po_1*po_1*v_10_13 + 0.5*po_2*pe_1*v_10_16 + 0.5*po_1*po_2*pe_1*v_10_17 + 0.5*po_1*pe_1*pe_1*v_10_20 + 0.5*po_1*po_1*pe_1*pe_1*v_10_21 + 0.5*po_3*v_10_24 + 0.5*po_1*po_3*v_10_25 + 0.5*po_1*pe_2*v_10_28 + 0.5*po_1*po_1*pe_2*v_10_29 + 0.5*pe_1*po_1*v_11_12 + 0.5*pe_1*po_2*pe_1*v_11_16 + 0.5*pe_1*po_1*pe_1*pe_1*v_11_20 + 0.5*pe_1*po_3*v_11_24 + 0.5*pe_1*po_1*pe_2*v_11_28 + 0.5*po_1*pe_1*v_12_16 + 0.5*po_2*po_1*pe_1*v_12_17 + 0.5*po_1*po_1*pe_1*v_12_18 + 0.5*pe_1*po_1*po_1*pe_1*v_12_19 + 0.5*po_2*v_12_24 + 0.5*po_2*po_2*v_12_25 + 0.5*po_1*po_2*v_12_26 + 0.5*pe_1*po_1*po_2*v_12_27 + 0.5*pe_2*po_1*pe_1*v_13_16 + 0.5*po_1*po_1*po_1*pe_1*v_13_18 + 0.5*pe_2*po_2*v_13_24 + 0.5*po_1*po_1*po_2*v_13_26 + 0.5*pe_1*po_1*pe_1*v_14_16 + 0.5*po_1*pe_1*po_1*pe_1*v_14_17 + 0.5*pe_1*po_2*v_14_24 + 0.5*po_1*pe_1*po_2*v_14_25 + 0.5*pe_1*pe_1*po_1*pe_1*v_15_16 + 0.5*pe_1*pe_1*po_2*v_15_24
    recflux_9 <- 0.5*pe_3*v_0_9 + 0.5*po_1*po_2*v_0_11 + 0.5*po_2*po_1*v_0_13 + 0.5*po_1*pe_1*po_1*v_0_15 + 0.5*pe_3*po_1*v_0_25 + 0.5*po_1*po_2*po_1*v_0_27 + 0.5*po_2*po_1*po_1*v_0_29 + 0.5*po_1*pe_1*po_1*po_1*v_0_31 + 0.5*po_3*v_1_8 + 0.5*v_1_9 + 0.5*pe_1*po_2*v_1_10 + 0.5*po_2*v_1_11 + 0.5*pe_2*po_1*v_1_12 + 0.5*po_1*v_1_13 + 0.5*pe_1*pe_1*po_1*v_1_14 + 0.5*pe_1*po_1*v_1_15 + 0.5*po_3*po_1*v_1_24 + 0.5*po_1*v_1_25 + 0.5*pe_1*po_2*po_1*v_1_26 + 0.5*po_2*po_1*v_1_27 + 0.5*pe_2*po_1*po_1*v_1_28 + 0.5*po_1*po_1*v_1_29 + 0.5*pe_1*pe_1*po_1*po_1*v_1_30 + 0.5*pe_1*po_1*po_1*v_1_31 + 0.5*pe_1*pe_2*v_2_9 + 0.5*pe_1*po_1*po_1*v_2_13 + 0.5*pe_1*pe_2*po_1*v_2_25 + 0.5*pe_1*po_1*po_1*po_1*v_2_29 + 0.5*po_1*pe_2*v_3_8 + 0.5*pe_2*v_3_9 + 0.5*po_1*po_1*po_1*v_3_12 + 0.5*po_1*po_1*v_3_13 + 0.5*po_1*pe_2*po_1*v_3_24 + 0.5*pe_2*po_1*v_3_25 + 0.5*po_1*po_1*po_1*po_1*v_3_28 + 0.5*po_1*po_1*po_1*v_3_29 + 0.5*pe_2*pe_1*v_4_9 + 0.5*po_1*po_1*pe_1*v_4_11 + 0.5*pe_2*pe_1*po_1*v_4_25 + 0.5*po_1*po_1*pe_1*po_1*v_4_27 + 0.5*po_2*pe_1*v_5_8 + 0.5*pe_1*v_5_9 + 0.5*pe_1*po_1*pe_1*v_5_10 + 0.5*po_1*pe_1*v_5_11 + 0.5*po_2*pe_1*po_1*v_5_24 + 0.5*pe_1*po_1*v_5_25 + 0.5*pe_1*po_1*pe_1*po_1*v_5_26 + 0.5*po_1*pe_1*po_1*v_5_27 + 0.5*pe_1*pe_1*pe_1*v_6_9 + 0.5*pe_1*pe_1*pe_1*po_1*v_6_25 + 0.5*po_1*pe_1*pe_1*v_7_8 + 0.5*pe_1*pe_1*v_7_9 + 0.5*po_1*pe_1*pe_1*po_1*v_7_24 + 0.5*pe_1*pe_1*po_1*v_7_25 + 0.5*v_8_9 + 0.5*po_1*v_8_11 + 0.5*po_2*v_8_13 + 0.5*po_1*pe_1*v_8_15 + 0.5*po_3*pe_1*v_8_17 + 0.5*po_1*pe_2*pe_1*v_8_19 + 0.5*po_2*pe_1*pe_1*v_8_21 + 0.5*po_1*pe_1*pe_1*pe_1*v_8_23 + 0.5*po_4*v_8_25 + 0.5*po_1*pe_3*v_8_27 + 0.5*po_2*pe_2*v_8_29 + 0.5*po_1*pe_1*pe_2*v_8_31 + 1*v_9_9 + 0.5*pe_1*v_9_10 + 0.5*v_9_11 + 0.5*pe_2*v_9_12 + 0.5*v_9_13 + 0.5*pe_1*pe_1*v_9_14 + 0.5*pe_1*v_9_15 + 0.5*pe_3*pe_1*v_9_16 + 0.5*pe_1*v_9_17 + 0.5*pe_1*pe_2*pe_1*v_9_18 + 0.5*pe_2*pe_1*v_9_19 + 0.5*pe_2*pe_1*pe_1*v_9_20 + 0.5*pe_1*pe_1*v_9_21 + 0.5*pe_1*pe_1*pe_1*pe_1*v_9_22 + 0.5*pe_1*pe_1*pe_1*v_9_23 + 0.5*pe_4*v_9_24 + 0.5*v_9_25 + 0.5*pe_1*pe_3*v_9_26 + 0.5*pe_3*v_9_27 + 0.5*pe_2*pe_2*v_9_28 + 0.5*pe_2*v_9_29 + 0.5*pe_1*pe_1*pe_2*v_9_30 + 0.5*pe_1*pe_2*v_9_31 + 0.5*pe_1*po_1*v_10_13 + 0.5*pe_1*po_2*pe_1*v_10_17 + 0.5*pe_1*po_1*pe_1*pe_1*v_10_21 + 0.5*pe_1*po_3*v_10_25 + 0.5*pe_1*po_1*pe_2*v_10_29 + 0.5*po_1*po_1*v_11_12 + 0.5*po_1*v_11_13 + 0.5*po_1*po_2*pe_1*v_11_16 + 0.5*po_2*pe_1*v_11_17 + 0.5*po_1*po_1*pe_1*pe_1*v_11_20 + 0.5*po_1*pe_1*pe_1*v_11_21 + 0.5*po_1*po_3*v_11_24 + 0.5*po_3*v_11_25 + 0.5*po_1*po_1*pe_2*v_11_28 + 0.5*po_1*pe_2*v_11_29 + 0.5*pe_2*po_1*pe_1*v_12_17 + 0.5*po_1*po_1*po_1*pe_1*v_12_19 + 0.5*pe_2*po_2*v_12_25 + 0.5*po_1*po_1*po_2*v_12_27 + 0.5*po_2*po_1*pe_1*v_13_16 + 0.5*po_1*pe_1*v_13_17 + 0.5*pe_1*po_1*po_1*pe_1*v_13_18 + 0.5*po_1*po_1*pe_1*v_13_19 + 0.5*po_2*po_2*v_13_24 + 0.5*po_2*v_13_25 + 0.5*pe_1*po_1*po_2*v_13_26 + 0.5*po_1*po_2*v_13_27 + 0.5*pe_1*pe_1*po_1*pe_1*v_14_17 + 0.5*pe_1*pe_1*po_2*v_14_25 + 0.5*po_1*pe_1*po_1*pe_1*v_15_16 + 0.5*pe_1*po_1*pe_1*v_15_17 + 0.5*po_1*pe_1*po_2*v_15_24 + 0.5*pe_1*po_2*v_15_25
    recflux_10 <- 0.5*pe_2*v_0_10 + 0.5*po_1*pe_2*v_0_11 + 0.5*po_1*po_1*v_0_14 + 0.5*po_1*po_1*po_1*v_0_15 + 0.5*pe_2*po_1*v_0_26 + 0.5*po_1*pe_2*po_1*v_0_27 + 0.5*po_1*po_1*po_1*v_0_30 + 0.5*po_1*po_1*po_1*po_1*v_0_31 + 0.5*pe_1*pe_2*v_1_10 + 0.5*pe_1*po_1*po_1*v_1_14 + 0.5*pe_1*pe_2*po_1*v_1_26 + 0.5*pe_1*po_1*po_1*po_1*v_1_30 + 0.5*po_2*v_2_8 + 0.5*pe_1*po_2*v_2_9 + 0.5*v_2_10 + 0.5*po_3*v_2_11 + 0.5*pe_1*po_1*v_2_12 + 0.5*pe_1*pe_1*po_1*v_2_13 + 0.5*po_1*v_2_14 + 0.5*pe_2*po_1*v_2_15 + 0.5*po_2*po_1*v_2_24 + 0.5*pe_1*po_2*po_1*v_2_25 + 0.5*po_1*v_2_26 + 0.5*po_3*po_1*v_2_27 + 0.5*pe_1*po_1*po_1*v_2_28 + 0.5*pe_1*pe_1*po_1*po_1*v_2_29 + 0.5*po_1*po_1*v_2_30 + 0.5*pe_2*po_1*po_1*v_2_31 + 0.5*po_1*po_2*v_3_8 + 0.5*pe_3*v_3_10 + 0.5*po_1*pe_1*po_1*v_3_12 + 0.5*po_2*po_1*v_3_14 + 0.5*po_1*po_2*po_1*v_3_24 + 0.5*pe_3*po_1*v_3_26 + 0.5*po_1*pe_1*po_1*po_1*v_3_28 + 0.5*po_2*po_1*po_1*v_3_30 + 0.5*pe_1*pe_1*v_4_10 + 0.5*po_1*pe_1*pe_1*v_4_11 + 0.5*pe_1*pe_1*po_1*v_4_26 + 0.5*po_1*pe_1*pe_1*po_1*v_4_27 + 0.5*pe_1*pe_1*pe_1*v_5_10 + 0.5*pe_1*pe_1*pe_1*po_1*v_5_26 + 0.5*po_1*pe_1*v_6_8 + 0.5*pe_1*po_1*pe_1*v_6_9 + 0.5*pe_1*v_6_10 + 0.5*po_2*pe_1*v_6_11 + 0.5*po_1*pe_1*po_1*v_6_24 + 0.5*pe_1*po_1*pe_1*po_1*v_6_25 + 0.5*pe_1*po_1*v_6_26 + 0.5*po_2*pe_1*po_1*v_6_27 + 0.5*po_1*po_1*pe_1*v_7_8 + 0.5*pe_2*pe_1*v_7_10 + 0.5*po_1*po_1*pe_1*po_1*v_7_24 + 0.5*pe_2*pe_1*po_1*v_7_26 + 0.5*v_8_10 + 0.5*po_1*v_8_11 + 0.5*po_1*v_8_14 + 0.5*po_1*po_1*v_8_15 + 0.5*po_2*pe_1*v_8_18 + 0.5*po_1*po_2*pe_1*v_8_19 + 0.5*po_1*pe_1*pe_1*v_8_22 + 0.5*po_1*po_1*pe_1*pe_1*v_8_23 + 0.5*po_3*v_8_26 + 0.5*po_1*po_3*v_8_27 + 0.5*po_1*pe_2*v_8_30 + 0.5*po_1*po_1*pe_2*v_8_31 + 0.5*pe_1*v_9_10 + 0.5*pe_1*po_1*v_9_14 + 0.5*pe_1*po_2*pe_1*v_9_18 + 0.5*pe_1*po_1*pe_1*pe_1*v_9_22 + 0.5*pe_1*po_3*v_9_26 + 0.5*pe_1*po_1*pe_2*v_9_30 + 1*v_10_10 + 0.5*v_10_11 + 0.5*pe_1*v_10_12 + 0.5*pe_1*pe_1*v_10_13 + 0.5*v_10_14 + 0.5*pe_2*v_10_15 + 0.5*pe_2*pe_1*v_10_16 + 0.5*pe_1*pe_2*pe_1*v_10_17 + 0.5*pe_1*v_10_18 + 0.5*pe_3*pe_1*v_10_19 + 0.5*pe_1*pe_1*pe_1*v_10_20 + 0.5*pe_1*pe_1*pe_1*pe_1*v_10_21 + 0.5*pe_1*pe_1*v_10_22 + 0.5*pe_2*pe_1*pe_1*v_10_23 + 0.5*pe_3*v_10_24 + 0.5*pe_1*pe_3*v_10_25 + 0.5*v_10_26 + 0.5*pe_4*v_10_27 + 0.5*pe_1*pe_2*v_10_28 + 0.5*pe_1*pe_1*pe_2*v_10_29 + 0.5*pe_2*v_10_30 + 0.5*pe_2*pe_2*v_10_31 + 0.5*po_1*pe_1*v_11_12 + 0.5*po_2*v_11_14 + 0.5*po_1*pe_2*pe_1*v_11_16 + 0.5*po_3*pe_1*v_11_18 + 0.5*po_1*pe_1*pe_1*pe_1*v_11_20 + 0.5*po_2*pe_1*pe_1*v_11_22 + 0.5*po_1*pe_3*v_11_24 + 0.5*po_4*v_11_26 + 0.5*po_1*pe_1*pe_2*v_11_28 + 0.5*po_2*pe_2*v_11_30 + 0.5*pe_1*po_1*pe_1*v_12_18 + 0.5*po_1*pe_1*po_1*pe_1*v_12_19 + 0.5*pe_1*po_2*v_12_26 + 0.5*po_1*pe_1*po_2*v_12_27 + 0.5*pe_1*pe_1*po_1*pe_1*v_13_18 + 0.5*pe_1*pe_1*po_2*v_13_26 + 0.5*po_1*po_1*pe_1*v_14_16 + 0.5*pe_1*po_1*po_1*pe_1*v_14_17 + 0.5*po_1*pe_1*v_14_18 + 0.5*po_2*po_1*pe_1*v_14_19 + 0.5*po_1*po_2*v_14_24 + 0.5*pe_1*po_1*po_2*v_14_25 + 0.5*po_2*v_14_26 + 0.5*po_2*po_2*v_14_27 + 0.5*po_1*po_1*po_1*pe_1*v_15_16 + 0.5*pe_2*po_1*pe_1*v_15_18 + 0.5*po_1*po_1*po_2*v_15_24 + 0.5*pe_2*po_2*v_15_26
    recflux_11 <- 0.5*pe_1*pe_2*v_0_11 + 0.5*pe_1*po_1*po_1*v_0_15 + 0.5*pe_1*pe_2*po_1*v_0_27 + 0.5*pe_1*po_1*po_1*po_1*v_0_31 + 0.5*po_1*pe_2*v_1_10 + 0.5*pe_2*v_1_11 + 0.5*po_1*po_1*po_1*v_1_14 + 0.5*po_1*po_1*v_1_15 + 0.5*po_1*pe_2*po_1*v_1_26 + 0.5*pe_2*po_1*v_1_27 + 0.5*po_1*po_1*po_1*po_1*v_1_30 + 0.5*po_1*po_1*po_1*v_1_31 + 0.5*po_1*po_2*v_2_9 + 0.5*pe_3*v_2_11 + 0.5*po_1*pe_1*po_1*v_2_13 + 0.5*po_2*po_1*v_2_15 + 0.5*po_1*po_2*po_1*v_2_25 + 0.5*pe_3*po_1*v_2_27 + 0.5*po_1*pe_1*po_1*po_1*v_2_29 + 0.5*po_2*po_1*po_1*v_2_31 + 0.5*pe_1*po_2*v_3_8 + 0.5*po_2*v_3_9 + 0.5*po_3*v_3_10 + 0.5*v_3_11 + 0.5*pe_1*pe_1*po_1*v_3_12 + 0.5*pe_1*po_1*v_3_13 + 0.5*pe_2*po_1*v_3_14 + 0.5*po_1*v_3_15 + 0.5*pe_1*po_2*po_1*v_3_24 + 0.5*po_2*po_1*v_3_25 + 0.5*po_3*po_1*v_3_26 + 0.5*po_1*v_3_27 + 0.5*pe_1*pe_1*po_1*po_1*v_3_28 + 0.5*pe_1*po_1*po_1*v_3_29 + 0.5*pe_2*po_1*po_1*v_3_30 + 0.5*po_1*po_1*v_3_31 + 0.5*pe_1*pe_1*pe_1*v_4_11 + 0.5*pe_1*pe_1*pe_1*po_1*v_4_27 + 0.5*po_1*pe_1*pe_1*v_5_10 + 0.5*pe_1*pe_1*v_5_11 + 0.5*po_1*pe_1*pe_1*po_1*v_5_26 + 0.5*pe_1*pe_1*po_1*v_5_27 + 0.5*po_1*po_1*pe_1*v_6_9 + 0.5*pe_2*pe_1*v_6_11 + 0.5*po_1*po_1*pe_1*po_1*v_6_25 + 0.5*pe_2*pe_1*po_1*v_6_27 + 0.5*pe_1*po_1*pe_1*v_7_8 + 0.5*po_1*pe_1*v_7_9 + 0.5*po_2*pe_1*v_7_10 + 0.5*pe_1*v_7_11 + 0.5*pe_1*po_1*pe_1*po_1*v_7_24 + 0.5*po_1*pe_1*po_1*v_7_25 + 0.5*po_2*pe_1*po_1*v_7_26 + 0.5*pe_1*po_1*v_7_27 + 0.5*pe_1*v_8_11 + 0.5*pe_1*po_1*v_8_15 + 0.5*pe_1*po_2*pe_1*v_8_19 + 0.5*pe_1*po_1*pe_1*pe_1*v_8_23 + 0.5*pe_1*po_3*v_8_27 + 0.5*pe_1*po_1*pe_2*v_8_31 + 0.5*po_1*v_9_10 + 0.5*v_9_11 + 0.5*po_1*po_1*v_9_14 + 0.5*po_1*v_9_15 + 0.5*po_1*po_2*pe_1*v_9_18 + 0.5*po_2*pe_1*v_9_19 + 0.5*po_1*po_1*pe_1*pe_1*v_9_22 + 0.5*po_1*pe_1*pe_1*v_9_23 + 0.5*po_1*po_3*v_9_26 + 0.5*po_3*v_9_27 + 0.5*po_1*po_1*pe_2*v_9_30 + 0.5*po_1*pe_2*v_9_31 + 0.5*v_10_11 + 0.5*po_1*pe_1*v_10_13 + 0.5*po_2*v_10_15 + 0.5*po_1*pe_2*pe_1*v_10_17 + 0.5*po_3*pe_1*v_10_19 + 0.5*po_1*pe_1*pe_1*pe_1*v_10_21 + 0.5*po_2*pe_1*pe_1*v_10_23 + 0.5*po_1*pe_3*v_10_25 + 0.5*po_4*v_10_27 + 0.5*po_1*pe_1*pe_2*v_10_29 + 0.5*po_2*pe_2*v_10_31 + 1*v_11_11 + 0.5*pe_1*pe_1*v_11_12 + 0.5*pe_1*v_11_13 + 0.5*pe_2*v_11_14 + 0.5*v_11_15 + 0.5*pe_1*pe_2*pe_1*v_11_16 + 0.5*pe_2*pe_1*v_11_17 + 0.5*pe_3*pe_1*v_11_18 + 0.5*pe_1*v_11_19 + 0.5*pe_1*pe_1*pe_1*pe_1*v_11_20 + 0.5*pe_1*pe_1*pe_1*v_11_21 + 0.5*pe_2*pe_1*pe_1*v_11_22 + 0.5*pe_1*pe_1*v_11_23 + 0.5*pe_1*pe_3*v_11_24 + 0.5*pe_3*v_11_25 + 0.5*pe_4*v_11_26 + 0.5*v_11_27 + 0.5*pe_1*pe_1*pe_2*v_11_28 + 0.5*pe_1*pe_2*v_11_29 + 0.5*pe_2*pe_2*v_11_30 + 0.5*pe_2*v_11_31 + 0.5*pe_1*pe_1*po_1*pe_1*v_12_19 + 0.5*pe_1*pe_1*po_2*v_12_27 + 0.5*po_1*pe_1*po_1*pe_1*v_13_18 + 0.5*pe_1*po_1*pe_1*v_13_19 + 0.5*po_1*pe_1*po_2*v_13_26 + 0.5*pe_1*po_2*v_13_27 + 0.5*po_1*po_1*po_1*pe_1*v_14_17 + 0.5*pe_2*po_1*pe_1*v_14_19 + 0.5*po_1*po_1*po_2*v_14_25 + 0.5*pe_2*po_2*v_14_27 + 0.5*pe_1*po_1*po_1*pe_1*v_15_16 + 0.5*po_1*po_1*pe_1*v_15_17 + 0.5*po_2*po_1*pe_1*v_15_18 + 0.5*po_1*pe_1*v_15_19 + 0.5*pe_1*po_1*po_2*v_15_24 + 0.5*po_1*po_2*v_15_25 + 0.5*po_2*po_2*v_15_26 + 0.5*po_2*v_15_27
    recflux_12 <- 0.5*pe_1*v_0_12 + 0.5*po_2*pe_1*v_0_13 + 0.5*po_1*pe_1*v_0_14 + 0.5*pe_1*po_1*pe_1*v_0_15 + 0.5*pe_1*po_1*v_0_28 + 0.5*po_2*pe_1*po_1*v_0_29 + 0.5*po_1*pe_1*po_1*v_0_30 + 0.5*pe_1*po_1*pe_1*po_1*v_0_31 + 0.5*pe_2*pe_1*v_1_12 + 0.5*po_1*po_1*pe_1*v_1_14 + 0.5*pe_2*pe_1*po_1*v_1_28 + 0.5*po_1*po_1*pe_1*po_1*v_1_30 + 0.5*pe_1*pe_1*v_2_12 + 0.5*po_1*pe_1*pe_1*v_2_13 + 0.5*pe_1*pe_1*po_1*v_2_28 + 0.5*po_1*pe_1*pe_1*po_1*v_2_29 + 0.5*pe_1*pe_1*pe_1*v_3_12 + 0.5*pe_1*pe_1*pe_1*po_1*v_3_28 + 0.5*po_1*v_4_8 + 0.5*pe_2*po_1*v_4_9 + 0.5*pe_1*po_1*v_4_10 + 0.5*pe_1*pe_1*po_1*v_4_11 + 0.5*v_4_12 + 0.5*po_3*v_4_13 + 0.5*po_2*v_4_14 + 0.5*pe_1*po_2*v_4_15 + 0.5*po_1*po_1*v_4_24 + 0.5*pe_2*po_1*po_1*v_4_25 + 0.5*pe_1*po_1*po_1*v_4_26 + 0.5*pe_1*pe_1*po_1*po_1*v_4_27 + 0.5*po_1*v_4_28 + 0.5*po_3*po_1*v_4_29 + 0.5*po_2*po_1*v_4_30 + 0.5*pe_1*po_2*po_1*v_4_31 + 0.5*po_2*po_1*v_5_8 + 0.5*po_1*pe_1*po_1*v_5_10 + 0.5*pe_3*v_5_12 + 0.5*po_1*po_2*v_5_14 + 0.5*po_2*po_1*po_1*v_5_24 + 0.5*po_1*pe_1*po_1*po_1*v_5_26 + 0.5*pe_3*po_1*v_5_28 + 0.5*po_1*po_2*po_1*v_5_30 + 0.5*po_1*po_1*v_6_8 + 0.5*po_1*po_1*po_1*v_6_9 + 0.5*pe_2*v_6_12 + 0.5*po_1*pe_2*v_6_13 + 0.5*po_1*po_1*po_1*v_6_24 + 0.5*po_1*po_1*po_1*po_1*v_6_25 + 0.5*pe_2*po_1*v_6_28 + 0.5*po_1*pe_2*po_1*v_6_29 + 0.5*pe_1*po_1*po_1*v_7_8 + 0.5*pe_1*pe_2*v_7_12 + 0.5*pe_1*po_1*po_1*po_1*v_7_24 + 0.5*pe_1*pe_2*po_1*v_7_28 + 0.5*v_8_12 + 0.5*po_2*v_8_13 + 0.5*po_1*v_8_14 + 0.5*pe_1*po_1*v_8_15 + 0.5*po_1*pe_1*v_8_20 + 0.5*po_2*po_1*pe_1*v_8_21 + 0.5*po_1*po_1*pe_1*v_8_22 + 0.5*pe_1*po_1*po_1*pe_1*v_8_23 + 0.5*po_2*v_8_28 + 0.5*po_2*po_2*v_8_29 + 0.5*po_1*po_2*v_8_30 + 0.5*pe_1*po_1*po_2*v_8_31 + 0.5*pe_2*v_9_12 + 0.5*po_1*po_1*v_9_14 + 0.5*pe_2*po_1*pe_1*v_9_20 + 0.5*po_1*po_1*po_1*pe_1*v_9_22 + 0.5*pe_2*po_2*v_9_28 + 0.5*po_1*po_1*po_2*v_9_30 + 0.5*pe_1*v_10_12 + 0.5*po_1*pe_1*v_10_13 + 0.5*pe_1*po_1*pe_1*v_10_20 + 0.5*po_1*pe_1*po_1*pe_1*v_10_21 + 0.5*pe_1*po_2*v_10_28 + 0.5*po_1*pe_1*po_2*v_10_29 + 0.5*pe_1*pe_1*v_11_12 + 0.5*pe_1*pe_1*po_1*pe_1*v_11_20 + 0.5*pe_1*pe_1*po_2*v_11_28 + 1*v_12_12 + 0.5*v_12_13 + 0.5*v_12_14 + 0.5*pe_1*v_12_15 + 0.5*pe_1*pe_1*v_12_16 + 0.5*pe_2*pe_1*pe_1*v_12_17 + 0.5*pe_1*pe_1*pe_1*v_12_18 + 0.5*pe_1*pe_1*pe_1*pe_1*v_12_19 + 0.5*pe_1*v_12_20 + 0.5*pe_3*pe_1*v_12_21 + 0.5*pe_2*pe_1*v_12_22 + 0.5*pe_1*pe_2*pe_1*v_12_23 + 0.5*pe_2*v_12_24 + 0.5*pe_2*pe_2*v_12_25 + 0.5*pe_1*pe_2*v_12_26 + 0.5*pe_1*pe_1*pe_2*v_12_27 + 0.5*v_12_28 + 0.5*pe_4*v_12_29 + 0.5*pe_3*v_12_30 + 0.5*pe_1*pe_3*v_12_31 + 0.5*po_1*v_13_14 + 0.5*po_2*pe_1*pe_1*v_13_16 + 0.5*po_1*pe_1*pe_1*pe_1*v_13_18 + 0.5*po_3*pe_1*v_13_20 + 0.5*po_1*pe_2*pe_1*v_13_22 + 0.5*po_2*pe_2*v_13_24 + 0.5*po_1*pe_1*pe_2*v_13_26 + 0.5*po_4*v_13_28 + 0.5*po_1*pe_3*v_13_30 + 0.5*po_1*pe_1*pe_1*v_14_16 + 0.5*po_1*po_1*pe_1*pe_1*v_14_17 + 0.5*po_2*pe_1*v_14_20 + 0.5*po_1*po_2*pe_1*v_14_21 + 0.5*po_1*pe_2*v_14_24 + 0.5*po_1*po_1*pe_2*v_14_25 + 0.5*po_3*v_14_28 + 0.5*po_1*po_3*v_14_29 + 0.5*pe_1*po_1*pe_1*pe_1*v_15_16 + 0.5*pe_1*po_2*pe_1*v_15_20 + 0.5*pe_1*po_1*pe_2*v_15_24 + 0.5*pe_1*po_3*v_15_28
    recflux_13 <- 0.5*pe_2*pe_1*v_0_13 + 0.5*po_1*po_1*pe_1*v_0_15 + 0.5*pe_2*pe_1*po_1*v_0_29 + 0.5*po_1*po_1*pe_1*po_1*v_0_31 + 0.5*po_2*pe_1*v_1_12 + 0.5*pe_1*v_1_13 + 0.5*pe_1*po_1*pe_1*v_1_14 + 0.5*po_1*pe_1*v_1_15 + 0.5*po_2*pe_1*po_1*v_1_28 + 0.5*pe_1*po_1*v_1_29 + 0.5*pe_1*po_1*pe_1*po_1*v_1_30 + 0.5*po_1*pe_1*po_1*v_1_31 + 0.5*pe_1*pe_1*pe_1*v_2_13 + 0.5*pe_1*pe_1*pe_1*po_1*v_2_29 + 0.5*po_1*pe_1*pe_1*v_3_12 + 0.5*pe_1*pe_1*v_3_13 + 0.5*po_1*pe_1*pe_1*po_1*v_3_28 + 0.5*pe_1*pe_1*po_1*v_3_29 + 0.5*po_2*po_1*v_4_9 + 0.5*po_1*pe_1*po_1*v_4_11 + 0.5*pe_3*v_4_13 + 0.5*po_1*po_2*v_4_15 + 0.5*po_2*po_1*po_1*v_4_25 + 0.5*po_1*pe_1*po_1*po_1*v_4_27 + 0.5*pe_3*po_1*v_4_29 + 0.5*po_1*po_2*po_1*v_4_31 + 0.5*pe_2*po_1*v_5_8 + 0.5*po_1*v_5_9 + 0.5*pe_1*pe_1*po_1*v_5_10 + 0.5*pe_1*po_1*v_5_11 + 0.5*po_3*v_5_12 + 0.5*v_5_13 + 0.5*pe_1*po_2*v_5_14 + 0.5*po_2*v_5_15 + 0.5*pe_2*po_1*po_1*v_5_24 + 0.5*po_1*po_1*v_5_25 + 0.5*pe_1*pe_1*po_1*po_1*v_5_26 + 0.5*pe_1*po_1*po_1*v_5_27 + 0.5*po_3*po_1*v_5_28 + 0.5*po_1*v_5_29 + 0.5*pe_1*po_2*po_1*v_5_30 + 0.5*po_2*po_1*v_5_31 + 0.5*pe_1*po_1*po_1*v_6_9 + 0.5*pe_1*pe_2*v_6_13 + 0.5*pe_1*po_1*po_1*po_1*v_6_25 + 0.5*pe_1*pe_2*po_1*v_6_29 + 0.5*po_1*po_1*po_1*v_7_8 + 0.5*po_1*po_1*v_7_9 + 0.5*po_1*pe_2*v_7_12 + 0.5*pe_2*v_7_13 + 0.5*po_1*po_1*po_1*po_1*v_7_24 + 0.5*po_1*po_1*po_1*v_7_25 + 0.5*po_1*pe_2*po_1*v_7_28 + 0.5*pe_2*po_1*v_7_29 + 0.5*pe_2*v_8_13 + 0.5*po_1*po_1*v_8_15 + 0.5*pe_2*po_1*pe_1*v_8_21 + 0.5*po_1*po_1*po_1*pe_1*v_8_23 + 0.5*pe_2*po_2*v_8_29 + 0.5*po_1*po_1*po_2*v_8_31 + 0.5*po_2*v_9_12 + 0.5*v_9_13 + 0.5*pe_1*po_1*v_9_14 + 0.5*po_1*v_9_15 + 0.5*po_2*po_1*pe_1*v_9_20 + 0.5*po_1*pe_1*v_9_21 + 0.5*pe_1*po_1*po_1*pe_1*v_9_22 + 0.5*po_1*po_1*pe_1*v_9_23 + 0.5*po_2*po_2*v_9_28 + 0.5*po_2*v_9_29 + 0.5*pe_1*po_1*po_2*v_9_30 + 0.5*po_1*po_2*v_9_31 + 0.5*pe_1*pe_1*v_10_13 + 0.5*pe_1*pe_1*po_1*pe_1*v_10_21 + 0.5*pe_1*pe_1*po_2*v_10_29 + 0.5*po_1*pe_1*v_11_12 + 0.5*pe_1*v_11_13 + 0.5*po_1*pe_1*po_1*pe_1*v_11_20 + 0.5*pe_1*po_1*pe_1*v_11_21 + 0.5*po_1*pe_1*po_2*v_11_28 + 0.5*pe_1*po_2*v_11_29 + 0.5*v_12_13 + 0.5*po_1*v_12_15 + 0.5*po_2*pe_1*pe_1*v_12_17 + 0.5*po_1*pe_1*pe_1*pe_1*v_12_19 + 0.5*po_3*pe_1*v_12_21 + 0.5*po_1*pe_2*pe_1*v_12_23 + 0.5*po_2*pe_2*v_12_25 + 0.5*po_1*pe_1*pe_2*v_12_27 + 0.5*po_4*v_12_29 + 0.5*po_1*pe_3*v_12_31 + 1*v_13_13 + 0.5*pe_1*v_13_14 + 0.5*v_13_15 + 0.5*pe_2*pe_1*pe_1*v_13_16 + 0.5*pe_1*pe_1*v_13_17 + 0.5*pe_1*pe_1*pe_1*pe_1*v_13_18 + 0.5*pe_1*pe_1*pe_1*v_13_19 + 0.5*pe_3*pe_1*v_13_20 + 0.5*pe_1*v_13_21 + 0.5*pe_1*pe_2*pe_1*v_13_22 + 0.5*pe_2*pe_1*v_13_23 + 0.5*pe_2*pe_2*v_13_24 + 0.5*pe_2*v_13_25 + 0.5*pe_1*pe_1*pe_2*v_13_26 + 0.5*pe_1*pe_2*v_13_27 + 0.5*pe_4*v_13_28 + 0.5*v_13_29 + 0.5*pe_1*pe_3*v_13_30 + 0.5*pe_3*v_13_31 + 0.5*pe_1*po_1*pe_1*pe_1*v_14_17 + 0.5*pe_1*po_2*pe_1*v_14_21 + 0.5*pe_1*po_1*pe_2*v_14_25 + 0.5*pe_1*po_3*v_14_29 + 0.5*po_1*po_1*pe_1*pe_1*v_15_16 + 0.5*po_1*pe_1*pe_1*v_15_17 + 0.5*po_1*po_2*pe_1*v_15_20 + 0.5*po_2*pe_1*v_15_21 + 0.5*po_1*po_1*pe_2*v_15_24 + 0.5*po_1*pe_2*v_15_25 + 0.5*po_1*po_3*v_15_28 + 0.5*po_3*v_15_29
    recflux_14 <- 0.5*pe_1*pe_1*v_0_14 + 0.5*po_1*pe_1*pe_1*v_0_15 + 0.5*pe_1*pe_1*po_1*v_0_30 + 0.5*po_1*pe_1*pe_1*po_1*v_0_31 + 0.5*pe_1*pe_1*pe_1*v_1_14 + 0.5*pe_1*pe_1*pe_1*po_1*v_1_30 + 0.5*po_1*pe_1*v_2_12 + 0.5*pe_1*po_1*pe_1*v_2_13 + 0.5*pe_1*v_2_14 + 0.5*po_2*pe_1*v_2_15 + 0.5*po_1*pe_1*po_1*v_2_28 + 0.5*pe_1*po_1*pe_1*po_1*v_2_29 + 0.5*pe_1*po_1*v_2_30 + 0.5*po_2*pe_1*po_1*v_2_31 + 0.5*po_1*po_1*pe_1*v_3_12 + 0.5*pe_2*pe_1*v_3_14 + 0.5*po_1*po_1*pe_1*po_1*v_3_28 + 0.5*pe_2*pe_1*po_1*v_3_30 + 0.5*po_1*po_1*v_4_10 + 0.5*po_1*po_1*po_1*v_4_11 + 0.5*pe_2*v_4_14 + 0.5*po_1*pe_2*v_4_15 + 0.5*po_1*po_1*po_1*v_4_26 + 0.5*po_1*po_1*po_1*po_1*v_4_27 + 0.5*pe_2*po_1*v_4_30 + 0.5*po_1*pe_2*po_1*v_4_31 + 0.5*pe_1*po_1*po_1*v_5_10 + 0.5*pe_1*pe_2*v_5_14 + 0.5*pe_1*po_1*po_1*po_1*v_5_26 + 0.5*pe_1*pe_2*po_1*v_5_30 + 0.5*pe_1*po_1*v_6_8 + 0.5*pe_1*pe_1*po_1*v_6_9 + 0.5*po_1*v_6_10 + 0.5*pe_2*po_1*v_6_11 + 0.5*po_2*v_6_12 + 0.5*pe_1*po_2*v_6_13 + 0.5*v_6_14 + 0.5*po_3*v_6_15 + 0.5*pe_1*po_1*po_1*v_6_24 + 0.5*pe_1*pe_1*po_1*po_1*v_6_25 + 0.5*po_1*po_1*v_6_26 + 0.5*pe_2*po_1*po_1*v_6_27 + 0.5*po_2*po_1*v_6_28 + 0.5*pe_1*po_2*po_1*v_6_29 + 0.5*po_1*v_6_30 + 0.5*po_3*po_1*v_6_31 + 0.5*po_1*pe_1*po_1*v_7_8 + 0.5*po_2*po_1*v_7_10 + 0.5*po_1*po_2*v_7_12 + 0.5*pe_3*v_7_14 + 0.5*po_1*pe_1*po_1*po_1*v_7_24 + 0.5*po_2*po_1*po_1*v_7_26 + 0.5*po_1*po_2*po_1*v_7_28 + 0.5*pe_3*po_1*v_7_30 + 0.5*pe_1*v_8_14 + 0.5*po_1*pe_1*v_8_15 + 0.5*pe_1*po_1*pe_1*v_8_22 + 0.5*po_1*pe_1*po_1*pe_1*v_8_23 + 0.5*pe_1*po_2*v_8_30 + 0.5*po_1*pe_1*po_2*v_8_31 + 0.5*pe_1*pe_1*v_9_14 + 0.5*pe_1*pe_1*po_1*pe_1*v_9_22 + 0.5*pe_1*pe_1*po_2*v_9_30 + 0.5*po_1*v_10_12 + 0.5*pe_1*po_1*v_10_13 + 0.5*v_10_14 + 0.5*po_2*v_10_15 + 0.5*po_1*po_1*pe_1*v_10_20 + 0.5*pe_1*po_1*po_1*pe_1*v_10_21 + 0.5*po_1*pe_1*v_10_22 + 0.5*po_2*po_1*pe_1*v_10_23 + 0.5*po_1*po_2*v_10_28 + 0.5*pe_1*po_1*po_2*v_10_29 + 0.5*po_2*v_10_30 + 0.5*po_2*po_2*v_10_31 + 0.5*po_1*po_1*v_11_12 + 0.5*pe_2*v_11_14 + 0.5*po_1*po_1*po_1*pe_1*v_11_20 + 0.5*pe_2*po_1*pe_1*v_11_22 + 0.5*po_1*po_1*po_2*v_11_28 + 0.5*pe_2*po_2*v_11_30 + 0.5*v_12_14 + 0.5*po_1*v_12_15 + 0.5*po_1*pe_1*pe_1*v_12_18 + 0.5*po_1*po_1*pe_1*pe_1*v_12_19 + 0.5*po_2*pe_1*v_12_22 + 0.5*po_1*po_2*pe_1*v_12_23 + 0.5*po_1*pe_2*v_12_26 + 0.5*po_1*po_1*pe_2*v_12_27 + 0.5*po_3*v_12_30 + 0.5*po_1*po_3*v_12_31 + 0.5*pe_1*v_13_14 + 0.5*pe_1*po_1*pe_1*pe_1*v_13_18 + 0.5*pe_1*po_2*pe_1*v_13_22 + 0.5*pe_1*po_1*pe_2*v_13_26 + 0.5*pe_1*po_3*v_13_30 + 1*v_14_14 + 0.5*v_14_15 + 0.5*pe_1*pe_1*pe_1*v_14_16 + 0.5*pe_1*pe_1*pe_1*pe_1*v_14_17 + 0.5*pe_1*pe_1*v_14_18 + 0.5*pe_2*pe_1*pe_1*v_14_19 + 0.5*pe_2*pe_1*v_14_20 + 0.5*pe_1*pe_2*pe_1*v_14_21 + 0.5*pe_1*v_14_22 + 0.5*pe_3*pe_1*v_14_23 + 0.5*pe_1*pe_2*v_14_24 + 0.5*pe_1*pe_1*pe_2*v_14_25 + 0.5*pe_2*v_14_26 + 0.5*pe_2*pe_2*v_14_27 + 0.5*pe_3*v_14_28 + 0.5*pe_1*pe_3*v_14_29 + 0.5*v_14_30 + 0.5*pe_4*v_14_31 + 0.5*po_1*pe_1*pe_1*pe_1*v_15_16 + 0.5*po_2*pe_1*pe_1*v_15_18 + 0.5*po_1*pe_2*pe_1*v_15_20 + 0.5*po_3*pe_1*v_15_22 + 0.5*po_1*pe_1*pe_2*v_15_24 + 0.5*po_2*pe_2*v_15_26 + 0.5*po_1*pe_3*v_15_28 + 0.5*po_4*v_15_30
    recflux_15 <- 0.5*pe_1*pe_1*pe_1*v_0_15 + 0.5*pe_1*pe_1*pe_1*po_1*v_0_31 + 0.5*po_1*pe_1*pe_1*v_1_14 + 0.5*pe_1*pe_1*v_1_15 + 0.5*po_1*pe_1*pe_1*po_1*v_1_30 + 0.5*pe_1*pe_1*po_1*v_1_31 + 0.5*po_1*po_1*pe_1*v_2_13 + 0.5*pe_2*pe_1*v_2_15 + 0.5*po_1*po_1*pe_1*po_1*v_2_29 + 0.5*pe_2*pe_1*po_1*v_2_31 + 0.5*pe_1*po_1*pe_1*v_3_12 + 0.5*po_1*pe_1*v_3_13 + 0.5*po_2*pe_1*v_3_14 + 0.5*pe_1*v_3_15 + 0.5*pe_1*po_1*pe_1*po_1*v_3_28 + 0.5*po_1*pe_1*po_1*v_3_29 + 0.5*po_2*pe_1*po_1*v_3_30 + 0.5*pe_1*po_1*v_3_31 + 0.5*pe_1*po_1*po_1*v_4_11 + 0.5*pe_1*pe_2*v_4_15 + 0.5*pe_1*po_1*po_1*po_1*v_4_27 + 0.5*pe_1*pe_2*po_1*v_4_31 + 0.5*po_1*po_1*po_1*v_5_10 + 0.5*po_1*po_1*v_5_11 + 0.5*po_1*pe_2*v_5_14 + 0.5*pe_2*v_5_15 + 0.5*po_1*po_1*po_1*po_1*v_5_26 + 0.5*po_1*po_1*po_1*v_5_27 + 0.5*po_1*pe_2*po_1*v_5_30 + 0.5*pe_2*po_1*v_5_31 + 0.5*po_1*pe_1*po_1*v_6_9 + 0.5*po_2*po_1*v_6_11 + 0.5*po_1*po_2*v_6_13 + 0.5*pe_3*v_6_15 + 0.5*po_1*pe_1*po_1*po_1*v_6_25 + 0.5*po_2*po_1*po_1*v_6_27 + 0.5*po_1*po_2*po_1*v_6_29 + 0.5*pe_3*po_1*v_6_31 + 0.5*pe_1*pe_1*po_1*v_7_8 + 0.5*pe_1*po_1*v_7_9 + 0.5*pe_2*po_1*v_7_10 + 0.5*po_1*v_7_11 + 0.5*pe_1*po_2*v_7_12 + 0.5*po_2*v_7_13 + 0.5*po_3*v_7_14 + 0.5*v_7_15 + 0.5*pe_1*pe_1*po_1*po_1*v_7_24 + 0.5*pe_1*po_1*po_1*v_7_25 + 0.5*pe_2*po_1*po_1*v_7_26 + 0.5*po_1*po_1*v_7_27 + 0.5*pe_1*po_2*po_1*v_7_28 + 0.5*po_2*po_1*v_7_29 + 0.5*po_3*po_1*v_7_30 + 0.5*po_1*v_7_31 + 0.5*pe_1*pe_1*v_8_15 + 0.5*pe_1*pe_1*po_1*pe_1*v_8_23 + 0.5*pe_1*pe_1*po_2*v_8_31 + 0.5*po_1*pe_1*v_9_14 + 0.5*pe_1*v_9_15 + 0.5*po_1*pe_1*po_1*pe_1*v_9_22 + 0.5*pe_1*po_1*pe_1*v_9_23 + 0.5*po_1*pe_1*po_2*v_9_30 + 0.5*pe_1*po_2*v_9_31 + 0.5*po_1*po_1*v_10_13 + 0.5*pe_2*v_10_15 + 0.5*po_1*po_1*po_1*pe_1*v_10_21 + 0.5*pe_2*po_1*pe_1*v_10_23 + 0.5*po_1*po_1*po_2*v_10_29 + 0.5*pe_2*po_2*v_10_31 + 0.5*pe_1*po_1*v_11_12 + 0.5*po_1*v_11_13 + 0.5*po_2*v_11_14 + 0.5*v_11_15 + 0.5*pe_1*po_1*po_1*pe_1*v_11_20 + 0.5*po_1*po_1*pe_1*v_11_21 + 0.5*po_2*po_1*pe_1*v_11_22 + 0.5*po_1*pe_1*v_11_23 + 0.5*pe_1*po_1*po_2*v_11_28 + 0.5*po_1*po_2*v_11_29 + 0.5*po_2*po_2*v_11_30 + 0.5*po_2*v_11_31 + 0.5*pe_1*v_12_15 + 0.5*pe_1*po_1*pe_1*pe_1*v_12_19 + 0.5*pe_1*po_2*pe_1*v_12_23 + 0.5*pe_1*po_1*pe_2*v_12_27 + 0.5*pe_1*po_3*v_12_31 + 0.5*po_1*v_13_14 + 0.5*v_13_15 + 0.5*po_1*po_1*pe_1*pe_1*v_13_18 + 0.5*po_1*pe_1*pe_1*v_13_19 + 0.5*po_1*po_2*pe_1*v_13_22 + 0.5*po_2*pe_1*v_13_23 + 0.5*po_1*po_1*pe_2*v_13_26 + 0.5*po_1*pe_2*v_13_27 + 0.5*po_1*po_3*v_13_30 + 0.5*po_3*v_13_31 + 0.5*v_14_15 + 0.5*po_1*pe_1*pe_1*pe_1*v_14_17 + 0.5*po_2*pe_1*pe_1*v_14_19 + 0.5*po_1*pe_2*pe_1*v_14_21 + 0.5*po_3*pe_1*v_14_23 + 0.5*po_1*pe_1*pe_2*v_14_25 + 0.5*po_2*pe_2*v_14_27 + 0.5*po_1*pe_3*v_14_29 + 0.5*po_4*v_14_31 + 1*v_15_15 + 0.5*pe_1*pe_1*pe_1*pe_1*v_15_16 + 0.5*pe_1*pe_1*pe_1*v_15_17 + 0.5*pe_2*pe_1*pe_1*v_15_18 + 0.5*pe_1*pe_1*v_15_19 + 0.5*pe_1*pe_2*pe_1*v_15_20 + 0.5*pe_2*pe_1*v_15_21 + 0.5*pe_3*pe_1*v_15_22 + 0.5*pe_1*v_15_23 + 0.5*pe_1*pe_1*pe_2*v_15_24 + 0.5*pe_1*pe_2*v_15_25 + 0.5*pe_2*pe_2*v_15_26 + 0.5*pe_2*v_15_27 + 0.5*pe_1*pe_3*v_15_28 + 0.5*pe_3*v_15_29 + 0.5*pe_4*v_15_30 + 0.5*v_15_31
    recflux_16 <- 0.5*v_0_16 + 0.5*po_4*v_0_17 + 0.5*po_3*v_0_18 + 0.5*pe_1*po_3*v_0_19 + 0.5*po_2*v_0_20 + 0.5*pe_2*po_2*v_0_21 + 0.5*pe_1*po_2*v_0_22 + 0.5*pe_1*pe_1*po_2*v_0_23 + 0.5*po_1*v_0_24 + 0.5*pe_3*po_1*v_0_25 + 0.5*pe_2*po_1*v_0_26 + 0.5*pe_1*pe_2*po_1*v_0_27 + 0.5*pe_1*po_1*v_0_28 + 0.5*pe_2*pe_1*po_1*v_0_29 + 0.5*pe_1*pe_1*po_1*v_0_30 + 0.5*pe_1*pe_1*pe_1*po_1*v_0_31 + 0.5*pe_4*v_1_16 + 0.5*po_1*po_3*v_1_18 + 0.5*po_2*po_2*v_1_20 + 0.5*po_1*pe_1*po_2*v_1_22 + 0.5*po_3*po_1*v_1_24 + 0.5*po_1*pe_2*po_1*v_1_26 + 0.5*po_2*pe_1*po_1*v_1_28 + 0.5*po_1*pe_1*pe_1*po_1*v_1_30 + 0.5*pe_3*v_2_16 + 0.5*po_1*pe_3*v_2_17 + 0.5*po_1*po_2*v_2_20 + 0.5*po_1*po_1*po_2*v_2_21 + 0.5*po_2*po_1*v_2_24 + 0.5*po_1*po_2*po_1*v_2_25 + 0.5*po_1*pe_1*po_1*v_2_28 + 0.5*po_1*po_1*pe_1*po_1*v_2_29 + 0.5*pe_1*pe_3*v_3_16 + 0.5*pe_1*po_1*po_2*v_3_20 + 0.5*pe_1*po_2*po_1*v_3_24 + 0.5*pe_1*po_1*pe_1*po_1*v_3_28 + 0.5*pe_2*v_4_16 + 0.5*po_2*pe_2*v_4_17 + 0.5*po_1*pe_2*v_4_18 + 0.5*pe_1*po_1*pe_2*v_4_19 + 0.5*po_1*po_1*v_4_24 + 0.5*po_2*po_1*po_1*v_4_25 + 0.5*po_1*po_1*po_1*v_4_26 + 0.5*pe_1*po_1*po_1*po_1*v_4_27 + 0.5*pe_2*pe_2*v_5_16 + 0.5*po_1*po_1*pe_2*v_5_18 + 0.5*pe_2*po_1*po_1*v_5_24 + 0.5*po_1*po_1*po_1*po_1*v_5_26 + 0.5*pe_1*pe_2*v_6_16 + 0.5*po_1*pe_1*pe_2*v_6_17 + 0.5*pe_1*po_1*po_1*v_6_24 + 0.5*po_1*pe_1*po_1*po_1*v_6_25 + 0.5*pe_1*pe_1*pe_2*v_7_16 + 0.5*pe_1*pe_1*po_1*po_1*v_7_24 + 0.5*pe_1*v_8_16 + 0.5*po_3*pe_1*v_8_17 + 0.5*po_2*pe_1*v_8_18 + 0.5*pe_1*po_2*pe_1*v_8_19 + 0.5*po_1*pe_1*v_8_20 + 0.5*pe_2*po_1*pe_1*v_8_21 + 0.5*pe_1*po_1*pe_1*v_8_22 + 0.5*pe_1*pe_1*po_1*pe_1*v_8_23 + 0.5*pe_3*pe_1*v_9_16 + 0.5*po_1*po_2*pe_1*v_9_18 + 0.5*po_2*po_1*pe_1*v_9_20 + 0.5*po_1*pe_1*po_1*pe_1*v_9_22 + 0.5*pe_2*pe_1*v_10_16 + 0.5*po_1*pe_2*pe_1*v_10_17 + 0.5*po_1*po_1*pe_1*v_10_20 + 0.5*po_1*po_1*po_1*pe_1*v_10_21 + 0.5*pe_1*pe_2*pe_1*v_11_16 + 0.5*pe_1*po_1*po_1*pe_1*v_11_20 + 0.5*pe_1*pe_1*v_12_16 + 0.5*po_2*pe_1*pe_1*v_12_17 + 0.5*po_1*pe_1*pe_1*v_12_18 + 0.5*pe_1*po_1*pe_1*pe_1*v_12_19 + 0.5*pe_2*pe_1*pe_1*v_13_16 + 0.5*po_1*po_1*pe_1*pe_1*v_13_18 + 0.5*pe_1*pe_1*pe_1*v_14_16 + 0.5*po_1*pe_1*pe_1*pe_1*v_14_17 + 0.5*pe_1*pe_1*pe_1*pe_1*v_15_16 + 1*v_16_16 + 0.5*v_16_17 + 0.5*v_16_18 + 0.5*pe_1*v_16_19 + 0.5*v_16_20 + 0.5*pe_2*v_16_21 + 0.5*pe_1*v_16_22 + 0.5*pe_1*pe_1*v_16_23 + 0.5*v_16_24 + 0.5*pe_3*v_16_25 + 0.5*pe_2*v_16_26 + 0.5*pe_1*pe_2*v_16_27 + 0.5*pe_1*v_16_28 + 0.5*pe_2*pe_1*v_16_29 + 0.5*pe_1*pe_1*v_16_30 + 0.5*pe_1*pe_1*pe_1*v_16_31 + 0.5*po_1*v_17_18 + 0.5*po_2*v_17_20 + 0.5*po_1*pe_1*v_17_22 + 0.5*po_3*v_17_24 + 0.5*po_1*pe_2*v_17_26 + 0.5*po_2*pe_1*v_17_28 + 0.5*po_1*pe_1*pe_1*v_17_30 + 0.5*po_1*v_18_20 + 0.5*po_1*po_1*v_18_21 + 0.5*po_2*v_18_24 + 0.5*po_1*po_2*v_18_25 + 0.5*po_1*pe_1*v_18_28 + 0.5*po_1*po_1*pe_1*v_18_29 + 0.5*pe_1*po_1*v_19_20 + 0.5*pe_1*po_2*v_19_24 + 0.5*pe_1*po_1*pe_1*v_19_28 + 0.5*po_1*v_20_24 + 0.5*po_2*po_1*v_20_25 + 0.5*po_1*po_1*v_20_26 + 0.5*pe_1*po_1*po_1*v_20_27 + 0.5*pe_2*po_1*v_21_24 + 0.5*po_1*po_1*po_1*v_21_26 + 0.5*pe_1*po_1*v_22_24 + 0.5*po_1*pe_1*po_1*v_22_25 + 0.5*pe_1*pe_1*po_1*v_23_24
    recflux_17 <- 0.5*pe_4*v_0_17 + 0.5*po_1*po_3*v_0_19 + 0.5*po_2*po_2*v_0_21 + 0.5*po_1*pe_1*po_2*v_0_23 + 0.5*po_3*po_1*v_0_25 + 0.5*po_1*pe_2*po_1*v_0_27 + 0.5*po_2*pe_1*po_1*v_0_29 + 0.5*po_1*pe_1*pe_1*po_1*v_0_31 + 0.5*po_4*v_1_16 + 0.5*v_1_17 + 0.5*pe_1*po_3*v_1_18 + 0.5*po_3*v_1_19 + 0.5*pe_2*po_2*v_1_20 + 0.5*po_2*v_1_21 + 0.5*pe_1*pe_1*po_2*v_1_22 + 0.5*pe_1*po_2*v_1_23 + 0.5*pe_3*po_1*v_1_24 + 0.5*po_1*v_1_25 + 0.5*pe_1*pe_2*po_1*v_1_26 + 0.5*pe_2*po_1*v_1_27 + 0.5*pe_2*pe_1*po_1*v_1_28 + 0.5*pe_1*po_1*v_1_29 + 0.5*pe_1*pe_1*pe_1*po_1*v_1_30 + 0.5*pe_1*pe_1*po_1*v_1_31 + 0.5*pe_1*pe_3*v_2_17 + 0.5*pe_1*po_1*po_2*v_2_21 + 0.5*pe_1*po_2*po_1*v_2_25 + 0.5*pe_1*po_1*pe_1*po_1*v_2_29 + 0.5*po_1*pe_3*v_3_16 + 0.5*pe_3*v_3_17 + 0.5*po_1*po_1*po_2*v_3_20 + 0.5*po_1*po_2*v_3_21 + 0.5*po_1*po_2*po_1*v_3_24 + 0.5*po_2*po_1*v_3_25 + 0.5*po_1*po_1*pe_1*po_1*v_3_28 + 0.5*po_1*pe_1*po_1*v_3_29 + 0.5*pe_2*pe_2*v_4_17 + 0.5*po_1*po_1*pe_2*v_4_19 + 0.5*pe_2*po_1*po_1*v_4_25 + 0.5*po_1*po_1*po_1*po_1*v_4_27 + 0.5*po_2*pe_2*v_5_16 + 0.5*pe_2*v_5_17 + 0.5*pe_1*po_1*pe_2*v_5_18 + 0.5*po_1*pe_2*v_5_19 + 0.5*po_2*po_1*po_1*v_5_24 + 0.5*po_1*po_1*v_5_25 + 0.5*pe_1*po_1*po_1*po_1*v_5_26 + 0.5*po_1*po_1*po_1*v_5_27 + 0.5*pe_1*pe_1*pe_2*v_6_17 + 0.5*pe_1*pe_1*po_1*po_1*v_6_25 + 0.5*po_1*pe_1*pe_2*v_7_16 + 0.5*pe_1*pe_2*v_7_17 + 0.5*po_1*pe_1*po_1*po_1*v_7_24 + 0.5*pe_1*po_1*po_1*v_7_25 + 0.5*pe_3*pe_1*v_8_17 + 0.5*po_1*po_2*pe_1*v_8_19 + 0.5*po_2*po_1*pe_1*v_8_21 + 0.5*po_1*pe_1*po_1*pe_1*v_8_23 + 0.5*po_3*pe_1*v_9_16 + 0.5*pe_1*v_9_17 + 0.5*pe_1*po_2*pe_1*v_9_18 + 0.5*po_2*pe_1*v_9_19 + 0.5*pe_2*po_1*pe_1*v_9_20 + 0.5*po_1*pe_1*v_9_21 + 0.5*pe_1*pe_1*po_1*pe_1*v_9_22 + 0.5*pe_1*po_1*pe_1*v_9_23 + 0.5*pe_1*pe_2*pe_1*v_10_17 + 0.5*pe_1*po_1*po_1*pe_1*v_10_21 + 0.5*po_1*pe_2*pe_1*v_11_16 + 0.5*pe_2*pe_1*v_11_17 + 0.5*po_1*po_1*po_1*pe_1*v_11_20 + 0.5*po_1*po_1*pe_1*v_11_21 + 0.5*pe_2*pe_1*pe_1*v_12_17 + 0.5*po_1*po_1*pe_1*pe_1*v_12_19 + 0.5*po_2*pe_1*pe_1*v_13_16 + 0.5*pe_1*pe_1*v_13_17 + 0.5*pe_1*po_1*pe_1*pe_1*v_13_18 + 0.5*po_1*pe_1*pe_1*v_13_19 + 0.5*pe_1*pe_1*pe_1*pe_1*v_14_17 + 0.5*po_1*pe_1*pe_1*pe_1*v_15_16 + 0.5*pe_1*pe_1*pe_1*v_15_17 + 0.5*v_16_17 + 0.5*po_1*v_16_19 + 0.5*po_2*v_16_21 + 0.5*po_1*pe_1*v_16_23 + 0.5*po_3*v_16_25 + 0.5*po_1*pe_2*v_16_27 + 0.5*po_2*pe_1*v_16_29 + 0.5*po_1*pe_1*pe_1*v_16_31 + 1*v_17_17 + 0.5*pe_1*v_17_18 + 0.5*v_17_19 + 0.5*pe_2*v_17_20 + 0.5*v_17_21 + 0.5*pe_1*pe_1*v_17_22 + 0.5*pe_1*v_17_23 + 0.5*pe_3*v_17_24 + 0.5*v_17_25 + 0.5*pe_1*pe_2*v_17_26 + 0.5*pe_2*v_17_27 + 0.5*pe_2*pe_1*v_17_28 + 0.5*pe_1*v_17_29 + 0.5*pe_1*pe_1*pe_1*v_17_30 + 0.5*pe_1*pe_1*v_17_31 + 0.5*pe_1*po_1*v_18_21 + 0.5*pe_1*po_2*v_18_25 + 0.5*pe_1*po_1*pe_1*v_18_29 + 0.5*po_1*po_1*v_19_20 + 0.5*po_1*v_19_21 + 0.5*po_1*po_2*v_19_24 + 0.5*po_2*v_19_25 + 0.5*po_1*po_1*pe_1*v_19_28 + 0.5*po_1*pe_1*v_19_29 + 0.5*pe_2*po_1*v_20_25 + 0.5*po_1*po_1*po_1*v_20_27 + 0.5*po_2*po_1*v_21_24 + 0.5*po_1*v_21_25 + 0.5*pe_1*po_1*po_1*v_21_26 + 0.5*po_1*po_1*v_21_27 + 0.5*pe_1*pe_1*po_1*v_22_25 + 0.5*po_1*pe_1*po_1*v_23_24 + 0.5*pe_1*po_1*v_23_25
    recflux_18 <- 0.5*pe_3*v_0_18 + 0.5*po_1*pe_3*v_0_19 + 0.5*po_1*po_2*v_0_22 + 0.5*po_1*po_1*po_2*v_0_23 + 0.5*po_2*po_1*v_0_26 + 0.5*po_1*po_2*po_1*v_0_27 + 0.5*po_1*pe_1*po_1*v_0_30 + 0.5*po_1*po_1*pe_1*po_1*v_0_31 + 0.5*pe_1*pe_3*v_1_18 + 0.5*pe_1*po_1*po_2*v_1_22 + 0.5*pe_1*po_2*po_1*v_1_26 + 0.5*pe_1*po_1*pe_1*po_1*v_1_30 + 0.5*po_3*v_2_16 + 0.5*pe_1*po_3*v_2_17 + 0.5*v_2_18 + 0.5*po_4*v_2_19 + 0.5*pe_1*po_2*v_2_20 + 0.5*pe_1*pe_1*po_2*v_2_21 + 0.5*po_2*v_2_22 + 0.5*pe_2*po_2*v_2_23 + 0.5*pe_2*po_1*v_2_24 + 0.5*pe_1*pe_2*po_1*v_2_25 + 0.5*po_1*v_2_26 + 0.5*pe_3*po_1*v_2_27 + 0.5*pe_1*pe_1*po_1*v_2_28 + 0.5*pe_1*pe_1*pe_1*po_1*v_2_29 + 0.5*pe_1*po_1*v_2_30 + 0.5*pe_2*pe_1*po_1*v_2_31 + 0.5*po_1*po_3*v_3_16 + 0.5*pe_4*v_3_18 + 0.5*po_1*pe_1*po_2*v_3_20 + 0.5*po_2*po_2*v_3_22 + 0.5*po_1*pe_2*po_1*v_3_24 + 0.5*po_3*po_1*v_3_26 + 0.5*po_1*pe_1*pe_1*po_1*v_3_28 + 0.5*po_2*pe_1*po_1*v_3_30 + 0.5*pe_1*pe_2*v_4_18 + 0.5*po_1*pe_1*pe_2*v_4_19 + 0.5*pe_1*po_1*po_1*v_4_26 + 0.5*po_1*pe_1*po_1*po_1*v_4_27 + 0.5*pe_1*pe_1*pe_2*v_5_18 + 0.5*pe_1*pe_1*po_1*po_1*v_5_26 + 0.5*po_1*pe_2*v_6_16 + 0.5*pe_1*po_1*pe_2*v_6_17 + 0.5*pe_2*v_6_18 + 0.5*po_2*pe_2*v_6_19 + 0.5*po_1*po_1*po_1*v_6_24 + 0.5*pe_1*po_1*po_1*po_1*v_6_25 + 0.5*po_1*po_1*v_6_26 + 0.5*po_2*po_1*po_1*v_6_27 + 0.5*po_1*po_1*pe_2*v_7_16 + 0.5*pe_2*pe_2*v_7_18 + 0.5*po_1*po_1*po_1*po_1*v_7_24 + 0.5*pe_2*po_1*po_1*v_7_26 + 0.5*pe_2*pe_1*v_8_18 + 0.5*po_1*pe_2*pe_1*v_8_19 + 0.5*po_1*po_1*pe_1*v_8_22 + 0.5*po_1*po_1*po_1*pe_1*v_8_23 + 0.5*pe_1*pe_2*pe_1*v_9_18 + 0.5*pe_1*po_1*po_1*pe_1*v_9_22 + 0.5*po_2*pe_1*v_10_16 + 0.5*pe_1*po_2*pe_1*v_10_17 + 0.5*pe_1*v_10_18 + 0.5*po_3*pe_1*v_10_19 + 0.5*pe_1*po_1*pe_1*v_10_20 + 0.5*pe_1*pe_1*po_1*pe_1*v_10_21 + 0.5*po_1*pe_1*v_10_22 + 0.5*pe_2*po_1*pe_1*v_10_23 + 0.5*po_1*po_2*pe_1*v_11_16 + 0.5*pe_3*pe_1*v_11_18 + 0.5*po_1*pe_1*po_1*pe_1*v_11_20 + 0.5*po_2*po_1*pe_1*v_11_22 + 0.5*pe_1*pe_1*pe_1*v_12_18 + 0.5*po_1*pe_1*pe_1*pe_1*v_12_19 + 0.5*pe_1*pe_1*pe_1*pe_1*v_13_18 + 0.5*po_1*pe_1*pe_1*v_14_16 + 0.5*pe_1*po_1*pe_1*pe_1*v_14_17 + 0.5*pe_1*pe_1*v_14_18 + 0.5*po_2*pe_1*pe_1*v_14_19 + 0.5*po_1*po_1*pe_1*pe_1*v_15_16 + 0.5*pe_2*pe_1*pe_1*v_15_18 + 0.5*v_16_18 + 0.5*po_1*v_16_19 + 0.5*po_1*v_16_22 + 0.5*po_1*po_1*v_16_23 + 0.5*po_2*v_16_26 + 0.5*po_1*po_2*v_16_27 + 0.5*po_1*pe_1*v_16_30 + 0.5*po_1*po_1*pe_1*v_16_31 + 0.5*pe_1*v_17_18 + 0.5*pe_1*po_1*v_17_22 + 0.5*pe_1*po_2*v_17_26 + 0.5*pe_1*po_1*pe_1*v_17_30 + 1*v_18_18 + 0.5*v_18_19 + 0.5*pe_1*v_18_20 + 0.5*pe_1*pe_1*v_18_21 + 0.5*v_18_22 + 0.5*pe_2*v_18_23 + 0.5*pe_2*v_18_24 + 0.5*pe_1*pe_2*v_18_25 + 0.5*v_18_26 + 0.5*pe_3*v_18_27 + 0.5*pe_1*pe_1*v_18_28 + 0.5*pe_1*pe_1*pe_1*v_18_29 + 0.5*pe_1*v_18_30 + 0.5*pe_2*pe_1*v_18_31 + 0.5*po_1*pe_1*v_19_20 + 0.5*po_2*v_19_22 + 0.5*po_1*pe_2*v_19_24 + 0.5*po_3*v_19_26 + 0.5*po_1*pe_1*pe_1*v_19_28 + 0.5*po_2*pe_1*v_19_30 + 0.5*pe_1*po_1*v_20_26 + 0.5*po_1*pe_1*po_1*v_20_27 + 0.5*pe_1*pe_1*po_1*v_21_26 + 0.5*po_1*po_1*v_22_24 + 0.5*pe_1*po_1*po_1*v_22_25 + 0.5*po_1*v_22_26 + 0.5*po_2*po_1*v_22_27 + 0.5*po_1*po_1*po_1*v_23_24 + 0.5*pe_2*po_1*v_23_26
    recflux_19 <- 0.5*pe_1*pe_3*v_0_19 + 0.5*pe_1*po_1*po_2*v_0_23 + 0.5*pe_1*po_2*po_1*v_0_27 + 0.5*pe_1*po_1*pe_1*po_1*v_0_31 + 0.5*po_1*pe_3*v_1_18 + 0.5*pe_3*v_1_19 + 0.5*po_1*po_1*po_2*v_1_22 + 0.5*po_1*po_2*v_1_23 + 0.5*po_1*po_2*po_1*v_1_26 + 0.5*po_2*po_1*v_1_27 + 0.5*po_1*po_1*pe_1*po_1*v_1_30 + 0.5*po_1*pe_1*po_1*v_1_31 + 0.5*po_1*po_3*v_2_17 + 0.5*pe_4*v_2_19 + 0.5*po_1*pe_1*po_2*v_2_21 + 0.5*po_2*po_2*v_2_23 + 0.5*po_1*pe_2*po_1*v_2_25 + 0.5*po_3*po_1*v_2_27 + 0.5*po_1*pe_1*pe_1*po_1*v_2_29 + 0.5*po_2*pe_1*po_1*v_2_31 + 0.5*pe_1*po_3*v_3_16 + 0.5*po_3*v_3_17 + 0.5*po_4*v_3_18 + 0.5*v_3_19 + 0.5*pe_1*pe_1*po_2*v_3_20 + 0.5*pe_1*po_2*v_3_21 + 0.5*pe_2*po_2*v_3_22 + 0.5*po_2*v_3_23 + 0.5*pe_1*pe_2*po_1*v_3_24 + 0.5*pe_2*po_1*v_3_25 + 0.5*pe_3*po_1*v_3_26 + 0.5*po_1*v_3_27 + 0.5*pe_1*pe_1*pe_1*po_1*v_3_28 + 0.5*pe_1*pe_1*po_1*v_3_29 + 0.5*pe_2*pe_1*po_1*v_3_30 + 0.5*pe_1*po_1*v_3_31 + 0.5*pe_1*pe_1*pe_2*v_4_19 + 0.5*pe_1*pe_1*po_1*po_1*v_4_27 + 0.5*po_1*pe_1*pe_2*v_5_18 + 0.5*pe_1*pe_2*v_5_19 + 0.5*po_1*pe_1*po_1*po_1*v_5_26 + 0.5*pe_1*po_1*po_1*v_5_27 + 0.5*po_1*po_1*pe_2*v_6_17 + 0.5*pe_2*pe_2*v_6_19 + 0.5*po_1*po_1*po_1*po_1*v_6_25 + 0.5*pe_2*po_1*po_1*v_6_27 + 0.5*pe_1*po_1*pe_2*v_7_16 + 0.5*po_1*pe_2*v_7_17 + 0.5*po_2*pe_2*v_7_18 + 0.5*pe_2*v_7_19 + 0.5*pe_1*po_1*po_1*po_1*v_7_24 + 0.5*po_1*po_1*po_1*v_7_25 + 0.5*po_2*po_1*po_1*v_7_26 + 0.5*po_1*po_1*v_7_27 + 0.5*pe_1*pe_2*pe_1*v_8_19 + 0.5*pe_1*po_1*po_1*pe_1*v_8_23 + 0.5*po_1*pe_2*pe_1*v_9_18 + 0.5*pe_2*pe_1*v_9_19 + 0.5*po_1*po_1*po_1*pe_1*v_9_22 + 0.5*po_1*po_1*pe_1*v_9_23 + 0.5*po_1*po_2*pe_1*v_10_17 + 0.5*pe_3*pe_1*v_10_19 + 0.5*po_1*pe_1*po_1*pe_1*v_10_21 + 0.5*po_2*po_1*pe_1*v_10_23 + 0.5*pe_1*po_2*pe_1*v_11_16 + 0.5*po_2*pe_1*v_11_17 + 0.5*po_3*pe_1*v_11_18 + 0.5*pe_1*v_11_19 + 0.5*pe_1*pe_1*po_1*pe_1*v_11_20 + 0.5*pe_1*po_1*pe_1*v_11_21 + 0.5*pe_2*po_1*pe_1*v_11_22 + 0.5*po_1*pe_1*v_11_23 + 0.5*pe_1*pe_1*pe_1*pe_1*v_12_19 + 0.5*po_1*pe_1*pe_1*pe_1*v_13_18 + 0.5*pe_1*pe_1*pe_1*v_13_19 + 0.5*po_1*po_1*pe_1*pe_1*v_14_17 + 0.5*pe_2*pe_1*pe_1*v_14_19 + 0.5*pe_1*po_1*pe_1*pe_1*v_15_16 + 0.5*po_1*pe_1*pe_1*v_15_17 + 0.5*po_2*pe_1*pe_1*v_15_18 + 0.5*pe_1*pe_1*v_15_19 + 0.5*pe_1*v_16_19 + 0.5*pe_1*po_1*v_16_23 + 0.5*pe_1*po_2*v_16_27 + 0.5*pe_1*po_1*pe_1*v_16_31 + 0.5*po_1*v_17_18 + 0.5*v_17_19 + 0.5*po_1*po_1*v_17_22 + 0.5*po_1*v_17_23 + 0.5*po_1*po_2*v_17_26 + 0.5*po_2*v_17_27 + 0.5*po_1*po_1*pe_1*v_17_30 + 0.5*po_1*pe_1*v_17_31 + 0.5*v_18_19 + 0.5*po_1*pe_1*v_18_21 + 0.5*po_2*v_18_23 + 0.5*po_1*pe_2*v_18_25 + 0.5*po_3*v_18_27 + 0.5*po_1*pe_1*pe_1*v_18_29 + 0.5*po_2*pe_1*v_18_31 + 1*v_19_19 + 0.5*pe_1*pe_1*v_19_20 + 0.5*pe_1*v_19_21 + 0.5*pe_2*v_19_22 + 0.5*v_19_23 + 0.5*pe_1*pe_2*v_19_24 + 0.5*pe_2*v_19_25 + 0.5*pe_3*v_19_26 + 0.5*v_19_27 + 0.5*pe_1*pe_1*pe_1*v_19_28 + 0.5*pe_1*pe_1*v_19_29 + 0.5*pe_2*pe_1*v_19_30 + 0.5*pe_1*v_19_31 + 0.5*pe_1*pe_1*po_1*v_20_27 + 0.5*po_1*pe_1*po_1*v_21_26 + 0.5*pe_1*po_1*v_21_27 + 0.5*po_1*po_1*po_1*v_22_25 + 0.5*pe_2*po_1*v_22_27 + 0.5*pe_1*po_1*po_1*v_23_24 + 0.5*po_1*po_1*v_23_25 + 0.5*po_2*po_1*v_23_26 + 0.5*po_1*v_23_27
    recflux_20 <- 0.5*pe_2*v_0_20 + 0.5*po_2*pe_2*v_0_21 + 0.5*po_1*pe_2*v_0_22 + 0.5*pe_1*po_1*pe_2*v_0_23 + 0.5*po_1*po_1*v_0_28 + 0.5*po_2*po_1*po_1*v_0_29 + 0.5*po_1*po_1*po_1*v_0_30 + 0.5*pe_1*po_1*po_1*po_1*v_0_31 + 0.5*pe_2*pe_2*v_1_20 + 0.5*po_1*po_1*pe_2*v_1_22 + 0.5*pe_2*po_1*po_1*v_1_28 + 0.5*po_1*po_1*po_1*po_1*v_1_30 + 0.5*pe_1*pe_2*v_2_20 + 0.5*po_1*pe_1*pe_2*v_2_21 + 0.5*pe_1*po_1*po_1*v_2_28 + 0.5*po_1*pe_1*po_1*po_1*v_2_29 + 0.5*pe_1*pe_1*pe_2*v_3_20 + 0.5*pe_1*pe_1*po_1*po_1*v_3_28 + 0.5*po_2*v_4_16 + 0.5*pe_2*po_2*v_4_17 + 0.5*pe_1*po_2*v_4_18 + 0.5*pe_1*pe_1*po_2*v_4_19 + 0.5*v_4_20 + 0.5*po_4*v_4_21 + 0.5*po_3*v_4_22 + 0.5*pe_1*po_3*v_4_23 + 0.5*pe_1*po_1*v_4_24 + 0.5*pe_2*pe_1*po_1*v_4_25 + 0.5*pe_1*pe_1*po_1*v_4_26 + 0.5*pe_1*pe_1*pe_1*po_1*v_4_27 + 0.5*po_1*v_4_28 + 0.5*pe_3*po_1*v_4_29 + 0.5*pe_2*po_1*v_4_30 + 0.5*pe_1*pe_2*po_1*v_4_31 + 0.5*po_2*po_2*v_5_16 + 0.5*po_1*pe_1*po_2*v_5_18 + 0.5*pe_4*v_5_20 + 0.5*po_1*po_3*v_5_22 + 0.5*po_2*pe_1*po_1*v_5_24 + 0.5*po_1*pe_1*pe_1*po_1*v_5_26 + 0.5*po_3*po_1*v_5_28 + 0.5*po_1*pe_2*po_1*v_5_30 + 0.5*po_1*po_2*v_6_16 + 0.5*po_1*po_1*po_2*v_6_17 + 0.5*pe_3*v_6_20 + 0.5*po_1*pe_3*v_6_21 + 0.5*po_1*pe_1*po_1*v_6_24 + 0.5*po_1*po_1*pe_1*po_1*v_6_25 + 0.5*po_2*po_1*v_6_28 + 0.5*po_1*po_2*po_1*v_6_29 + 0.5*pe_1*po_1*po_2*v_7_16 + 0.5*pe_1*pe_3*v_7_20 + 0.5*pe_1*po_1*pe_1*po_1*v_7_24 + 0.5*pe_1*po_2*po_1*v_7_28 + 0.5*pe_1*pe_1*v_8_20 + 0.5*po_2*pe_1*pe_1*v_8_21 + 0.5*po_1*pe_1*pe_1*v_8_22 + 0.5*pe_1*po_1*pe_1*pe_1*v_8_23 + 0.5*pe_2*pe_1*pe_1*v_9_20 + 0.5*po_1*po_1*pe_1*pe_1*v_9_22 + 0.5*pe_1*pe_1*pe_1*v_10_20 + 0.5*po_1*pe_1*pe_1*pe_1*v_10_21 + 0.5*pe_1*pe_1*pe_1*pe_1*v_11_20 + 0.5*po_1*pe_1*v_12_16 + 0.5*pe_2*po_1*pe_1*v_12_17 + 0.5*pe_1*po_1*pe_1*v_12_18 + 0.5*pe_1*pe_1*po_1*pe_1*v_12_19 + 0.5*pe_1*v_12_20 + 0.5*po_3*pe_1*v_12_21 + 0.5*po_2*pe_1*v_12_22 + 0.5*pe_1*po_2*pe_1*v_12_23 + 0.5*po_2*po_1*pe_1*v_13_16 + 0.5*po_1*pe_1*po_1*pe_1*v_13_18 + 0.5*pe_3*pe_1*v_13_20 + 0.5*po_1*po_2*pe_1*v_13_22 + 0.5*po_1*po_1*pe_1*v_14_16 + 0.5*po_1*po_1*po_1*pe_1*v_14_17 + 0.5*pe_2*pe_1*v_14_20 + 0.5*po_1*pe_2*pe_1*v_14_21 + 0.5*pe_1*po_1*po_1*pe_1*v_15_16 + 0.5*pe_1*pe_2*pe_1*v_15_20 + 0.5*v_16_20 + 0.5*po_2*v_16_21 + 0.5*po_1*v_16_22 + 0.5*pe_1*po_1*v_16_23 + 0.5*po_1*v_16_28 + 0.5*po_2*po_1*v_16_29 + 0.5*po_1*po_1*v_16_30 + 0.5*pe_1*po_1*po_1*v_16_31 + 0.5*pe_2*v_17_20 + 0.5*po_1*po_1*v_17_22 + 0.5*pe_2*po_1*v_17_28 + 0.5*po_1*po_1*po_1*v_17_30 + 0.5*pe_1*v_18_20 + 0.5*po_1*pe_1*v_18_21 + 0.5*pe_1*po_1*v_18_28 + 0.5*po_1*pe_1*po_1*v_18_29 + 0.5*pe_1*pe_1*v_19_20 + 0.5*pe_1*pe_1*po_1*v_19_28 + 1*v_20_20 + 0.5*v_20_21 + 0.5*v_20_22 + 0.5*pe_1*v_20_23 + 0.5*pe_1*v_20_24 + 0.5*pe_2*pe_1*v_20_25 + 0.5*pe_1*pe_1*v_20_26 + 0.5*pe_1*pe_1*pe_1*v_20_27 + 0.5*v_20_28 + 0.5*pe_3*v_20_29 + 0.5*pe_2*v_20_30 + 0.5*pe_1*pe_2*v_20_31 + 0.5*po_1*v_21_22 + 0.5*po_2*pe_1*v_21_24 + 0.5*po_1*pe_1*pe_1*v_21_26 + 0.5*po_3*v_21_28 + 0.5*po_1*pe_2*v_21_30 + 0.5*po_1*pe_1*v_22_24 + 0.5*po_1*po_1*pe_1*v_22_25 + 0.5*po_2*v_22_28 + 0.5*po_1*po_2*v_22_29 + 0.5*pe_1*po_1*pe_1*v_23_24 + 0.5*pe_1*po_2*v_23_28
    recflux_21 <- 0.5*pe_2*pe_2*v_0_21 + 0.5*po_1*po_1*pe_2*v_0_23 + 0.5*pe_2*po_1*po_1*v_0_29 + 0.5*po_1*po_1*po_1*po_1*v_0_31 + 0.5*po_2*pe_2*v_1_20 + 0.5*pe_2*v_1_21 + 0.5*pe_1*po_1*pe_2*v_1_22 + 0.5*po_1*pe_2*v_1_23 + 0.5*po_2*po_1*po_1*v_1_28 + 0.5*po_1*po_1*v_1_29 + 0.5*pe_1*po_1*po_1*po_1*v_1_30 + 0.5*po_1*po_1*po_1*v_1_31 + 0.5*pe_1*pe_1*pe_2*v_2_21 + 0.5*pe_1*pe_1*po_1*po_1*v_2_29 + 0.5*po_1*pe_1*pe_2*v_3_20 + 0.5*pe_1*pe_2*v_3_21 + 0.5*po_1*pe_1*po_1*po_1*v_3_28 + 0.5*pe_1*po_1*po_1*v_3_29 + 0.5*po_2*po_2*v_4_17 + 0.5*po_1*pe_1*po_2*v_4_19 + 0.5*pe_4*v_4_21 + 0.5*po_1*po_3*v_4_23 + 0.5*po_2*pe_1*po_1*v_4_25 + 0.5*po_1*pe_1*pe_1*po_1*v_4_27 + 0.5*po_3*po_1*v_4_29 + 0.5*po_1*pe_2*po_1*v_4_31 + 0.5*pe_2*po_2*v_5_16 + 0.5*po_2*v_5_17 + 0.5*pe_1*pe_1*po_2*v_5_18 + 0.5*pe_1*po_2*v_5_19 + 0.5*po_4*v_5_20 + 0.5*v_5_21 + 0.5*pe_1*po_3*v_5_22 + 0.5*po_3*v_5_23 + 0.5*pe_2*pe_1*po_1*v_5_24 + 0.5*pe_1*po_1*v_5_25 + 0.5*pe_1*pe_1*pe_1*po_1*v_5_26 + 0.5*pe_1*pe_1*po_1*v_5_27 + 0.5*pe_3*po_1*v_5_28 + 0.5*po_1*v_5_29 + 0.5*pe_1*pe_2*po_1*v_5_30 + 0.5*pe_2*po_1*v_5_31 + 0.5*pe_1*po_1*po_2*v_6_17 + 0.5*pe_1*pe_3*v_6_21 + 0.5*pe_1*po_1*pe_1*po_1*v_6_25 + 0.5*pe_1*po_2*po_1*v_6_29 + 0.5*po_1*po_1*po_2*v_7_16 + 0.5*po_1*po_2*v_7_17 + 0.5*po_1*pe_3*v_7_20 + 0.5*pe_3*v_7_21 + 0.5*po_1*po_1*pe_1*po_1*v_7_24 + 0.5*po_1*pe_1*po_1*v_7_25 + 0.5*po_1*po_2*po_1*v_7_28 + 0.5*po_2*po_1*v_7_29 + 0.5*pe_2*pe_1*pe_1*v_8_21 + 0.5*po_1*po_1*pe_1*pe_1*v_8_23 + 0.5*po_2*pe_1*pe_1*v_9_20 + 0.5*pe_1*pe_1*v_9_21 + 0.5*pe_1*po_1*pe_1*pe_1*v_9_22 + 0.5*po_1*pe_1*pe_1*v_9_23 + 0.5*pe_1*pe_1*pe_1*pe_1*v_10_21 + 0.5*po_1*pe_1*pe_1*pe_1*v_11_20 + 0.5*pe_1*pe_1*pe_1*v_11_21 + 0.5*po_2*po_1*pe_1*v_12_17 + 0.5*po_1*pe_1*po_1*pe_1*v_12_19 + 0.5*pe_3*pe_1*v_12_21 + 0.5*po_1*po_2*pe_1*v_12_23 + 0.5*pe_2*po_1*pe_1*v_13_16 + 0.5*po_1*pe_1*v_13_17 + 0.5*pe_1*pe_1*po_1*pe_1*v_13_18 + 0.5*pe_1*po_1*pe_1*v_13_19 + 0.5*po_3*pe_1*v_13_20 + 0.5*pe_1*v_13_21 + 0.5*pe_1*po_2*pe_1*v_13_22 + 0.5*po_2*pe_1*v_13_23 + 0.5*pe_1*po_1*po_1*pe_1*v_14_17 + 0.5*pe_1*pe_2*pe_1*v_14_21 + 0.5*po_1*po_1*po_1*pe_1*v_15_16 + 0.5*po_1*po_1*pe_1*v_15_17 + 0.5*po_1*pe_2*pe_1*v_15_20 + 0.5*pe_2*pe_1*v_15_21 + 0.5*pe_2*v_16_21 + 0.5*po_1*po_1*v_16_23 + 0.5*pe_2*po_1*v_16_29 + 0.5*po_1*po_1*po_1*v_16_31 + 0.5*po_2*v_17_20 + 0.5*v_17_21 + 0.5*pe_1*po_1*v_17_22 + 0.5*po_1*v_17_23 + 0.5*po_2*po_1*v_17_28 + 0.5*po_1*v_17_29 + 0.5*pe_1*po_1*po_1*v_17_30 + 0.5*po_1*po_1*v_17_31 + 0.5*pe_1*pe_1*v_18_21 + 0.5*pe_1*pe_1*po_1*v_18_29 + 0.5*po_1*pe_1*v_19_20 + 0.5*pe_1*v_19_21 + 0.5*po_1*pe_1*po_1*v_19_28 + 0.5*pe_1*po_1*v_19_29 + 0.5*v_20_21 + 0.5*po_1*v_20_23 + 0.5*po_2*pe_1*v_20_25 + 0.5*po_1*pe_1*pe_1*v_20_27 + 0.5*po_3*v_20_29 + 0.5*po_1*pe_2*v_20_31 + 1*v_21_21 + 0.5*pe_1*v_21_22 + 0.5*v_21_23 + 0.5*pe_2*pe_1*v_21_24 + 0.5*pe_1*v_21_25 + 0.5*pe_1*pe_1*pe_1*v_21_26 + 0.5*pe_1*pe_1*v_21_27 + 0.5*pe_3*v_21_28 + 0.5*v_21_29 + 0.5*pe_1*pe_2*v_21_30 + 0.5*pe_2*v_21_31 + 0.5*pe_1*po_1*pe_1*v_22_25 + 0.5*pe_1*po_2*v_22_29 + 0.5*po_1*po_1*pe_1*v_23_24 + 0.5*po_1*pe_1*v_23_25 + 0.5*po_1*po_2*v_23_28 + 0.5*po_2*v_23_29
    recflux_22 <- 0.5*pe_1*pe_2*v_0_22 + 0.5*po_1*pe_1*pe_2*v_0_23 + 0.5*pe_1*po_1*po_1*v_0_30 + 0.5*po_1*pe_1*po_1*po_1*v_0_31 + 0.5*pe_1*pe_1*pe_2*v_1_22 + 0.5*pe_1*pe_1*po_1*po_1*v_1_30 + 0.5*po_1*pe_2*v_2_20 + 0.5*pe_1*po_1*pe_2*v_2_21 + 0.5*pe_2*v_2_22 + 0.5*po_2*pe_2*v_2_23 + 0.5*po_1*po_1*po_1*v_2_28 + 0.5*pe_1*po_1*po_1*po_1*v_2_29 + 0.5*po_1*po_1*v_2_30 + 0.5*po_2*po_1*po_1*v_2_31 + 0.5*po_1*po_1*pe_2*v_3_20 + 0.5*pe_2*pe_2*v_3_22 + 0.5*po_1*po_1*po_1*po_1*v_3_28 + 0.5*pe_2*po_1*po_1*v_3_30 + 0.5*po_1*po_2*v_4_18 + 0.5*po_1*po_1*po_2*v_4_19 + 0.5*pe_3*v_4_22 + 0.5*po_1*pe_3*v_4_23 + 0.5*po_1*pe_1*po_1*v_4_26 + 0.5*po_1*po_1*pe_1*po_1*v_4_27 + 0.5*po_2*po_1*v_4_30 + 0.5*po_1*po_2*po_1*v_4_31 + 0.5*pe_1*po_1*po_2*v_5_18 + 0.5*pe_1*pe_3*v_5_22 + 0.5*pe_1*po_1*pe_1*po_1*v_5_26 + 0.5*pe_1*po_2*po_1*v_5_30 + 0.5*pe_1*po_2*v_6_16 + 0.5*pe_1*pe_1*po_2*v_6_17 + 0.5*po_2*v_6_18 + 0.5*pe_2*po_2*v_6_19 + 0.5*po_3*v_6_20 + 0.5*pe_1*po_3*v_6_21 + 0.5*v_6_22 + 0.5*po_4*v_6_23 + 0.5*pe_1*pe_1*po_1*v_6_24 + 0.5*pe_1*pe_1*pe_1*po_1*v_6_25 + 0.5*pe_1*po_1*v_6_26 + 0.5*pe_2*pe_1*po_1*v_6_27 + 0.5*pe_2*po_1*v_6_28 + 0.5*pe_1*pe_2*po_1*v_6_29 + 0.5*po_1*v_6_30 + 0.5*pe_3*po_1*v_6_31 + 0.5*po_1*pe_1*po_2*v_7_16 + 0.5*po_2*po_2*v_7_18 + 0.5*po_1*po_3*v_7_20 + 0.5*pe_4*v_7_22 + 0.5*po_1*pe_1*pe_1*po_1*v_7_24 + 0.5*po_2*pe_1*po_1*v_7_26 + 0.5*po_1*pe_2*po_1*v_7_28 + 0.5*po_3*po_1*v_7_30 + 0.5*pe_1*pe_1*pe_1*v_8_22 + 0.5*po_1*pe_1*pe_1*pe_1*v_8_23 + 0.5*pe_1*pe_1*pe_1*pe_1*v_9_22 + 0.5*po_1*pe_1*pe_1*v_10_20 + 0.5*pe_1*po_1*pe_1*pe_1*v_10_21 + 0.5*pe_1*pe_1*v_10_22 + 0.5*po_2*pe_1*pe_1*v_10_23 + 0.5*po_1*po_1*pe_1*pe_1*v_11_20 + 0.5*pe_2*pe_1*pe_1*v_11_22 + 0.5*po_1*po_1*pe_1*v_12_18 + 0.5*po_1*po_1*po_1*pe_1*v_12_19 + 0.5*pe_2*pe_1*v_12_22 + 0.5*po_1*pe_2*pe_1*v_12_23 + 0.5*pe_1*po_1*po_1*pe_1*v_13_18 + 0.5*pe_1*pe_2*pe_1*v_13_22 + 0.5*pe_1*po_1*pe_1*v_14_16 + 0.5*pe_1*pe_1*po_1*pe_1*v_14_17 + 0.5*po_1*pe_1*v_14_18 + 0.5*pe_2*po_1*pe_1*v_14_19 + 0.5*po_2*pe_1*v_14_20 + 0.5*pe_1*po_2*pe_1*v_14_21 + 0.5*pe_1*v_14_22 + 0.5*po_3*pe_1*v_14_23 + 0.5*po_1*pe_1*po_1*pe_1*v_15_16 + 0.5*po_2*po_1*pe_1*v_15_18 + 0.5*po_1*po_2*pe_1*v_15_20 + 0.5*pe_3*pe_1*v_15_22 + 0.5*pe_1*v_16_22 + 0.5*po_1*pe_1*v_16_23 + 0.5*pe_1*po_1*v_16_30 + 0.5*po_1*pe_1*po_1*v_16_31 + 0.5*pe_1*pe_1*v_17_22 + 0.5*pe_1*pe_1*po_1*v_17_30 + 0.5*po_1*v_18_20 + 0.5*pe_1*po_1*v_18_21 + 0.5*v_18_22 + 0.5*po_2*v_18_23 + 0.5*po_1*po_1*v_18_28 + 0.5*pe_1*po_1*po_1*v_18_29 + 0.5*po_1*v_18_30 + 0.5*po_2*po_1*v_18_31 + 0.5*po_1*po_1*v_19_20 + 0.5*pe_2*v_19_22 + 0.5*po_1*po_1*po_1*v_19_28 + 0.5*pe_2*po_1*v_19_30 + 0.5*v_20_22 + 0.5*po_1*v_20_23 + 0.5*po_1*pe_1*v_20_26 + 0.5*po_1*po_1*pe_1*v_20_27 + 0.5*po_2*v_20_30 + 0.5*po_1*po_2*v_20_31 + 0.5*pe_1*v_21_22 + 0.5*pe_1*po_1*pe_1*v_21_26 + 0.5*pe_1*po_2*v_21_30 + 1*v_22_22 + 0.5*v_22_23 + 0.5*pe_1*pe_1*v_22_24 + 0.5*pe_1*pe_1*pe_1*v_22_25 + 0.5*pe_1*v_22_26 + 0.5*pe_2*pe_1*v_22_27 + 0.5*pe_2*v_22_28 + 0.5*pe_1*pe_2*v_22_29 + 0.5*v_22_30 + 0.5*pe_3*v_22_31 + 0.5*po_1*pe_1*pe_1*v_23_24 + 0.5*po_2*pe_1*v_23_26 + 0.5*po_1*pe_2*v_23_28 + 0.5*po_3*v_23_30
    recflux_23 <- 0.5*pe_1*pe_1*pe_2*v_0_23 + 0.5*pe_1*pe_1*po_1*po_1*v_0_31 + 0.5*po_1*pe_1*pe_2*v_1_22 + 0.5*pe_1*pe_2*v_1_23 + 0.5*po_1*pe_1*po_1*po_1*v_1_30 + 0.5*pe_1*po_1*po_1*v_1_31 + 0.5*po_1*po_1*pe_2*v_2_21 + 0.5*pe_2*pe_2*v_2_23 + 0.5*po_1*po_1*po_1*po_1*v_2_29 + 0.5*pe_2*po_1*po_1*v_2_31 + 0.5*pe_1*po_1*pe_2*v_3_20 + 0.5*po_1*pe_2*v_3_21 + 0.5*po_2*pe_2*v_3_22 + 0.5*pe_2*v_3_23 + 0.5*pe_1*po_1*po_1*po_1*v_3_28 + 0.5*po_1*po_1*po_1*v_3_29 + 0.5*po_2*po_1*po_1*v_3_30 + 0.5*po_1*po_1*v_3_31 + 0.5*pe_1*po_1*po_2*v_4_19 + 0.5*pe_1*pe_3*v_4_23 + 0.5*pe_1*po_1*pe_1*po_1*v_4_27 + 0.5*pe_1*po_2*po_1*v_4_31 + 0.5*po_1*po_1*po_2*v_5_18 + 0.5*po_1*po_2*v_5_19 + 0.5*po_1*pe_3*v_5_22 + 0.5*pe_3*v_5_23 + 0.5*po_1*po_1*pe_1*po_1*v_5_26 + 0.5*po_1*pe_1*po_1*v_5_27 + 0.5*po_1*po_2*po_1*v_5_30 + 0.5*po_2*po_1*v_5_31 + 0.5*po_1*pe_1*po_2*v_6_17 + 0.5*po_2*po_2*v_6_19 + 0.5*po_1*po_3*v_6_21 + 0.5*pe_4*v_6_23 + 0.5*po_1*pe_1*pe_1*po_1*v_6_25 + 0.5*po_2*pe_1*po_1*v_6_27 + 0.5*po_1*pe_2*po_1*v_6_29 + 0.5*po_3*po_1*v_6_31 + 0.5*pe_1*pe_1*po_2*v_7_16 + 0.5*pe_1*po_2*v_7_17 + 0.5*pe_2*po_2*v_7_18 + 0.5*po_2*v_7_19 + 0.5*pe_1*po_3*v_7_20 + 0.5*po_3*v_7_21 + 0.5*po_4*v_7_22 + 0.5*v_7_23 + 0.5*pe_1*pe_1*pe_1*po_1*v_7_24 + 0.5*pe_1*pe_1*po_1*v_7_25 + 0.5*pe_2*pe_1*po_1*v_7_26 + 0.5*pe_1*po_1*v_7_27 + 0.5*pe_1*pe_2*po_1*v_7_28 + 0.5*pe_2*po_1*v_7_29 + 0.5*pe_3*po_1*v_7_30 + 0.5*po_1*v_7_31 + 0.5*pe_1*pe_1*pe_1*pe_1*v_8_23 + 0.5*po_1*pe_1*pe_1*pe_1*v_9_22 + 0.5*pe_1*pe_1*pe_1*v_9_23 + 0.5*po_1*po_1*pe_1*pe_1*v_10_21 + 0.5*pe_2*pe_1*pe_1*v_10_23 + 0.5*pe_1*po_1*pe_1*pe_1*v_11_20 + 0.5*po_1*pe_1*pe_1*v_11_21 + 0.5*po_2*pe_1*pe_1*v_11_22 + 0.5*pe_1*pe_1*v_11_23 + 0.5*pe_1*po_1*po_1*pe_1*v_12_19 + 0.5*pe_1*pe_2*pe_1*v_12_23 + 0.5*po_1*po_1*po_1*pe_1*v_13_18 + 0.5*po_1*po_1*pe_1*v_13_19 + 0.5*po_1*pe_2*pe_1*v_13_22 + 0.5*pe_2*pe_1*v_13_23 + 0.5*po_1*pe_1*po_1*pe_1*v_14_17 + 0.5*po_2*po_1*pe_1*v_14_19 + 0.5*po_1*po_2*pe_1*v_14_21 + 0.5*pe_3*pe_1*v_14_23 + 0.5*pe_1*pe_1*po_1*pe_1*v_15_16 + 0.5*pe_1*po_1*pe_1*v_15_17 + 0.5*pe_2*po_1*pe_1*v_15_18 + 0.5*po_1*pe_1*v_15_19 + 0.5*pe_1*po_2*pe_1*v_15_20 + 0.5*po_2*pe_1*v_15_21 + 0.5*po_3*pe_1*v_15_22 + 0.5*pe_1*v_15_23 + 0.5*pe_1*pe_1*v_16_23 + 0.5*pe_1*pe_1*po_1*v_16_31 + 0.5*po_1*pe_1*v_17_22 + 0.5*pe_1*v_17_23 + 0.5*po_1*pe_1*po_1*v_17_30 + 0.5*pe_1*po_1*v_17_31 + 0.5*po_1*po_1*v_18_21 + 0.5*pe_2*v_18_23 + 0.5*po_1*po_1*po_1*v_18_29 + 0.5*pe_2*po_1*v_18_31 + 0.5*pe_1*po_1*v_19_20 + 0.5*po_1*v_19_21 + 0.5*po_2*v_19_22 + 0.5*v_19_23 + 0.5*pe_1*po_1*po_1*v_19_28 + 0.5*po_1*po_1*v_19_29 + 0.5*po_2*po_1*v_19_30 + 0.5*po_1*v_19_31 + 0.5*pe_1*v_20_23 + 0.5*pe_1*po_1*pe_1*v_20_27 + 0.5*pe_1*po_2*v_20_31 + 0.5*po_1*v_21_22 + 0.5*v_21_23 + 0.5*po_1*po_1*pe_1*v_21_26 + 0.5*po_1*pe_1*v_21_27 + 0.5*po_1*po_2*v_21_30 + 0.5*po_2*v_21_31 + 0.5*v_22_23 + 0.5*po_1*pe_1*pe_1*v_22_25 + 0.5*po_2*pe_1*v_22_27 + 0.5*po_1*pe_2*v_22_29 + 0.5*po_3*v_22_31 + 1*v_23_23 + 0.5*pe_1*pe_1*pe_1*v_23_24 + 0.5*pe_1*pe_1*v_23_25 + 0.5*pe_2*pe_1*v_23_26 + 0.5*pe_1*v_23_27 + 0.5*pe_1*pe_2*v_23_28 + 0.5*pe_2*v_23_29 + 0.5*pe_3*v_23_30 + 0.5*v_23_31
    recflux_24 <- 0.5*pe_1*v_0_24 + 0.5*po_3*pe_1*v_0_25 + 0.5*po_2*pe_1*v_0_26 + 0.5*pe_1*po_2*pe_1*v_0_27 + 0.5*po_1*pe_1*v_0_28 + 0.5*pe_2*po_1*pe_1*v_0_29 + 0.5*pe_1*po_1*pe_1*v_0_30 + 0.5*pe_1*pe_1*po_1*pe_1*v_0_31 + 0.5*pe_3*pe_1*v_1_24 + 0.5*po_1*po_2*pe_1*v_1_26 + 0.5*po_2*po_1*pe_1*v_1_28 + 0.5*po_1*pe_1*po_1*pe_1*v_1_30 + 0.5*pe_2*pe_1*v_2_24 + 0.5*po_1*pe_2*pe_1*v_2_25 + 0.5*po_1*po_1*pe_1*v_2_28 + 0.5*po_1*po_1*po_1*pe_1*v_2_29 + 0.5*pe_1*pe_2*pe_1*v_3_24 + 0.5*pe_1*po_1*po_1*pe_1*v_3_28 + 0.5*pe_1*pe_1*v_4_24 + 0.5*po_2*pe_1*pe_1*v_4_25 + 0.5*po_1*pe_1*pe_1*v_4_26 + 0.5*pe_1*po_1*pe_1*pe_1*v_4_27 + 0.5*pe_2*pe_1*pe_1*v_5_24 + 0.5*po_1*po_1*pe_1*pe_1*v_5_26 + 0.5*pe_1*pe_1*pe_1*v_6_24 + 0.5*po_1*pe_1*pe_1*pe_1*v_6_25 + 0.5*pe_1*pe_1*pe_1*pe_1*v_7_24 + 0.5*po_1*v_8_16 + 0.5*pe_3*po_1*v_8_17 + 0.5*pe_2*po_1*v_8_18 + 0.5*pe_1*pe_2*po_1*v_8_19 + 0.5*pe_1*po_1*v_8_20 + 0.5*pe_2*pe_1*po_1*v_8_21 + 0.5*pe_1*pe_1*po_1*v_8_22 + 0.5*pe_1*pe_1*pe_1*po_1*v_8_23 + 0.5*v_8_24 + 0.5*po_4*v_8_25 + 0.5*po_3*v_8_26 + 0.5*pe_1*po_3*v_8_27 + 0.5*po_2*v_8_28 + 0.5*pe_2*po_2*v_8_29 + 0.5*pe_1*po_2*v_8_30 + 0.5*pe_1*pe_1*po_2*v_8_31 + 0.5*po_3*po_1*v_9_16 + 0.5*po_1*pe_2*po_1*v_9_18 + 0.5*po_2*pe_1*po_1*v_9_20 + 0.5*po_1*pe_1*pe_1*po_1*v_9_22 + 0.5*pe_4*v_9_24 + 0.5*po_1*po_3*v_9_26 + 0.5*po_2*po_2*v_9_28 + 0.5*po_1*pe_1*po_2*v_9_30 + 0.5*po_2*po_1*v_10_16 + 0.5*po_1*po_2*po_1*v_10_17 + 0.5*po_1*pe_1*po_1*v_10_20 + 0.5*po_1*po_1*pe_1*po_1*v_10_21 + 0.5*pe_3*v_10_24 + 0.5*po_1*pe_3*v_10_25 + 0.5*po_1*po_2*v_10_28 + 0.5*po_1*po_1*po_2*v_10_29 + 0.5*pe_1*po_2*po_1*v_11_16 + 0.5*pe_1*po_1*pe_1*po_1*v_11_20 + 0.5*pe_1*pe_3*v_11_24 + 0.5*pe_1*po_1*po_2*v_11_28 + 0.5*po_1*po_1*v_12_16 + 0.5*po_2*po_1*po_1*v_12_17 + 0.5*po_1*po_1*po_1*v_12_18 + 0.5*pe_1*po_1*po_1*po_1*v_12_19 + 0.5*pe_2*v_12_24 + 0.5*po_2*pe_2*v_12_25 + 0.5*po_1*pe_2*v_12_26 + 0.5*pe_1*po_1*pe_2*v_12_27 + 0.5*pe_2*po_1*po_1*v_13_16 + 0.5*po_1*po_1*po_1*po_1*v_13_18 + 0.5*pe_2*pe_2*v_13_24 + 0.5*po_1*po_1*pe_2*v_13_26 + 0.5*pe_1*po_1*po_1*v_14_16 + 0.5*po_1*pe_1*po_1*po_1*v_14_17 + 0.5*pe_1*pe_2*v_14_24 + 0.5*po_1*pe_1*pe_2*v_14_25 + 0.5*pe_1*pe_1*po_1*po_1*v_15_16 + 0.5*pe_1*pe_1*pe_2*v_15_24 + 0.5*v_16_24 + 0.5*po_3*v_16_25 + 0.5*po_2*v_16_26 + 0.5*pe_1*po_2*v_16_27 + 0.5*po_1*v_16_28 + 0.5*pe_2*po_1*v_16_29 + 0.5*pe_1*po_1*v_16_30 + 0.5*pe_1*pe_1*po_1*v_16_31 + 0.5*pe_3*v_17_24 + 0.5*po_1*po_2*v_17_26 + 0.5*po_2*po_1*v_17_28 + 0.5*po_1*pe_1*po_1*v_17_30 + 0.5*pe_2*v_18_24 + 0.5*po_1*pe_2*v_18_25 + 0.5*po_1*po_1*v_18_28 + 0.5*po_1*po_1*po_1*v_18_29 + 0.5*pe_1*pe_2*v_19_24 + 0.5*pe_1*po_1*po_1*v_19_28 + 0.5*pe_1*v_20_24 + 0.5*po_2*pe_1*v_20_25 + 0.5*po_1*pe_1*v_20_26 + 0.5*pe_1*po_1*pe_1*v_20_27 + 0.5*pe_2*pe_1*v_21_24 + 0.5*po_1*po_1*pe_1*v_21_26 + 0.5*pe_1*pe_1*v_22_24 + 0.5*po_1*pe_1*pe_1*v_22_25 + 0.5*pe_1*pe_1*pe_1*v_23_24 + 1*v_24_24 + 0.5*v_24_25 + 0.5*v_24_26 + 0.5*pe_1*v_24_27 + 0.5*v_24_28 + 0.5*pe_2*v_24_29 + 0.5*pe_1*v_24_30 + 0.5*pe_1*pe_1*v_24_31 + 0.5*po_1*v_25_26 + 0.5*po_2*v_25_28 + 0.5*po_1*pe_1*v_25_30 + 0.5*po_1*v_26_28 + 0.5*po_1*po_1*v_26_29 + 0.5*pe_1*po_1*v_27_28
    recflux_25 <- 0.5*pe_3*pe_1*v_0_25 + 0.5*po_1*po_2*pe_1*v_0_27 + 0.5*po_2*po_1*pe_1*v_0_29 + 0.5*po_1*pe_1*po_1*pe_1*v_0_31 + 0.5*po_3*pe_1*v_1_24 + 0.5*pe_1*v_1_25 + 0.5*pe_1*po_2*pe_1*v_1_26 + 0.5*po_2*pe_1*v_1_27 + 0.5*pe_2*po_1*pe_1*v_1_28 + 0.5*po_1*pe_1*v_1_29 + 0.5*pe_1*pe_1*po_1*pe_1*v_1_30 + 0.5*pe_1*po_1*pe_1*v_1_31 + 0.5*pe_1*pe_2*pe_1*v_2_25 + 0.5*pe_1*po_1*po_1*pe_1*v_2_29 + 0.5*po_1*pe_2*pe_1*v_3_24 + 0.5*pe_2*pe_1*v_3_25 + 0.5*po_1*po_1*po_1*pe_1*v_3_28 + 0.5*po_1*po_1*pe_1*v_3_29 + 0.5*pe_2*pe_1*pe_1*v_4_25 + 0.5*po_1*po_1*pe_1*pe_1*v_4_27 + 0.5*po_2*pe_1*pe_1*v_5_24 + 0.5*pe_1*pe_1*v_5_25 + 0.5*pe_1*po_1*pe_1*pe_1*v_5_26 + 0.5*po_1*pe_1*pe_1*v_5_27 + 0.5*pe_1*pe_1*pe_1*pe_1*v_6_25 + 0.5*po_1*pe_1*pe_1*pe_1*v_7_24 + 0.5*pe_1*pe_1*pe_1*v_7_25 + 0.5*po_3*po_1*v_8_17 + 0.5*po_1*pe_2*po_1*v_8_19 + 0.5*po_2*pe_1*po_1*v_8_21 + 0.5*po_1*pe_1*pe_1*po_1*v_8_23 + 0.5*pe_4*v_8_25 + 0.5*po_1*po_3*v_8_27 + 0.5*po_2*po_2*v_8_29 + 0.5*po_1*pe_1*po_2*v_8_31 + 0.5*pe_3*po_1*v_9_16 + 0.5*po_1*v_9_17 + 0.5*pe_1*pe_2*po_1*v_9_18 + 0.5*pe_2*po_1*v_9_19 + 0.5*pe_2*pe_1*po_1*v_9_20 + 0.5*pe_1*po_1*v_9_21 + 0.5*pe_1*pe_1*pe_1*po_1*v_9_22 + 0.5*pe_1*pe_1*po_1*v_9_23 + 0.5*po_4*v_9_24 + 0.5*v_9_25 + 0.5*pe_1*po_3*v_9_26 + 0.5*po_3*v_9_27 + 0.5*pe_2*po_2*v_9_28 + 0.5*po_2*v_9_29 + 0.5*pe_1*pe_1*po_2*v_9_30 + 0.5*pe_1*po_2*v_9_31 + 0.5*pe_1*po_2*po_1*v_10_17 + 0.5*pe_1*po_1*pe_1*po_1*v_10_21 + 0.5*pe_1*pe_3*v_10_25 + 0.5*pe_1*po_1*po_2*v_10_29 + 0.5*po_1*po_2*po_1*v_11_16 + 0.5*po_2*po_1*v_11_17 + 0.5*po_1*po_1*pe_1*po_1*v_11_20 + 0.5*po_1*pe_1*po_1*v_11_21 + 0.5*po_1*pe_3*v_11_24 + 0.5*pe_3*v_11_25 + 0.5*po_1*po_1*po_2*v_11_28 + 0.5*po_1*po_2*v_11_29 + 0.5*pe_2*po_1*po_1*v_12_17 + 0.5*po_1*po_1*po_1*po_1*v_12_19 + 0.5*pe_2*pe_2*v_12_25 + 0.5*po_1*po_1*pe_2*v_12_27 + 0.5*po_2*po_1*po_1*v_13_16 + 0.5*po_1*po_1*v_13_17 + 0.5*pe_1*po_1*po_1*po_1*v_13_18 + 0.5*po_1*po_1*po_1*v_13_19 + 0.5*po_2*pe_2*v_13_24 + 0.5*pe_2*v_13_25 + 0.5*pe_1*po_1*pe_2*v_13_26 + 0.5*po_1*pe_2*v_13_27 + 0.5*pe_1*pe_1*po_1*po_1*v_14_17 + 0.5*pe_1*pe_1*pe_2*v_14_25 + 0.5*po_1*pe_1*po_1*po_1*v_15_16 + 0.5*pe_1*po_1*po_1*v_15_17 + 0.5*po_1*pe_1*pe_2*v_15_24 + 0.5*pe_1*pe_2*v_15_25 + 0.5*pe_3*v_16_25 + 0.5*po_1*po_2*v_16_27 + 0.5*po_2*po_1*v_16_29 + 0.5*po_1*pe_1*po_1*v_16_31 + 0.5*po_3*v_17_24 + 0.5*v_17_25 + 0.5*pe_1*po_2*v_17_26 + 0.5*po_2*v_17_27 + 0.5*pe_2*po_1*v_17_28 + 0.5*po_1*v_17_29 + 0.5*pe_1*pe_1*po_1*v_17_30 + 0.5*pe_1*po_1*v_17_31 + 0.5*pe_1*pe_2*v_18_25 + 0.5*pe_1*po_1*po_1*v_18_29 + 0.5*po_1*pe_2*v_19_24 + 0.5*pe_2*v_19_25 + 0.5*po_1*po_1*po_1*v_19_28 + 0.5*po_1*po_1*v_19_29 + 0.5*pe_2*pe_1*v_20_25 + 0.5*po_1*po_1*pe_1*v_20_27 + 0.5*po_2*pe_1*v_21_24 + 0.5*pe_1*v_21_25 + 0.5*pe_1*po_1*pe_1*v_21_26 + 0.5*po_1*pe_1*v_21_27 + 0.5*pe_1*pe_1*pe_1*v_22_25 + 0.5*po_1*pe_1*pe_1*v_23_24 + 0.5*pe_1*pe_1*v_23_25 + 0.5*v_24_25 + 0.5*po_1*v_24_27 + 0.5*po_2*v_24_29 + 0.5*po_1*pe_1*v_24_31 + 1*v_25_25 + 0.5*pe_1*v_25_26 + 0.5*v_25_27 + 0.5*pe_2*v_25_28 + 0.5*v_25_29 + 0.5*pe_1*pe_1*v_25_30 + 0.5*pe_1*v_25_31 + 0.5*pe_1*po_1*v_26_29 + 0.5*po_1*po_1*v_27_28 + 0.5*po_1*v_27_29
    recflux_26 <- 0.5*pe_2*pe_1*v_0_26 + 0.5*po_1*pe_2*pe_1*v_0_27 + 0.5*po_1*po_1*pe_1*v_0_30 + 0.5*po_1*po_1*po_1*pe_1*v_0_31 + 0.5*pe_1*pe_2*pe_1*v_1_26 + 0.5*pe_1*po_1*po_1*pe_1*v_1_30 + 0.5*po_2*pe_1*v_2_24 + 0.5*pe_1*po_2*pe_1*v_2_25 + 0.5*pe_1*v_2_26 + 0.5*po_3*pe_1*v_2_27 + 0.5*pe_1*po_1*pe_1*v_2_28 + 0.5*pe_1*pe_1*po_1*pe_1*v_2_29 + 0.5*po_1*pe_1*v_2_30 + 0.5*pe_2*po_1*pe_1*v_2_31 + 0.5*po_1*po_2*pe_1*v_3_24 + 0.5*pe_3*pe_1*v_3_26 + 0.5*po_1*pe_1*po_1*pe_1*v_3_28 + 0.5*po_2*po_1*pe_1*v_3_30 + 0.5*pe_1*pe_1*pe_1*v_4_26 + 0.5*po_1*pe_1*pe_1*pe_1*v_4_27 + 0.5*pe_1*pe_1*pe_1*pe_1*v_5_26 + 0.5*po_1*pe_1*pe_1*v_6_24 + 0.5*pe_1*po_1*pe_1*pe_1*v_6_25 + 0.5*pe_1*pe_1*v_6_26 + 0.5*po_2*pe_1*pe_1*v_6_27 + 0.5*po_1*po_1*pe_1*pe_1*v_7_24 + 0.5*pe_2*pe_1*pe_1*v_7_26 + 0.5*po_2*po_1*v_8_18 + 0.5*po_1*po_2*po_1*v_8_19 + 0.5*po_1*pe_1*po_1*v_8_22 + 0.5*po_1*po_1*pe_1*po_1*v_8_23 + 0.5*pe_3*v_8_26 + 0.5*po_1*pe_3*v_8_27 + 0.5*po_1*po_2*v_8_30 + 0.5*po_1*po_1*po_2*v_8_31 + 0.5*pe_1*po_2*po_1*v_9_18 + 0.5*pe_1*po_1*pe_1*po_1*v_9_22 + 0.5*pe_1*pe_3*v_9_26 + 0.5*pe_1*po_1*po_2*v_9_30 + 0.5*pe_2*po_1*v_10_16 + 0.5*pe_1*pe_2*po_1*v_10_17 + 0.5*po_1*v_10_18 + 0.5*pe_3*po_1*v_10_19 + 0.5*pe_1*pe_1*po_1*v_10_20 + 0.5*pe_1*pe_1*pe_1*po_1*v_10_21 + 0.5*pe_1*po_1*v_10_22 + 0.5*pe_2*pe_1*po_1*v_10_23 + 0.5*po_3*v_10_24 + 0.5*pe_1*po_3*v_10_25 + 0.5*v_10_26 + 0.5*po_4*v_10_27 + 0.5*pe_1*po_2*v_10_28 + 0.5*pe_1*pe_1*po_2*v_10_29 + 0.5*po_2*v_10_30 + 0.5*pe_2*po_2*v_10_31 + 0.5*po_1*pe_2*po_1*v_11_16 + 0.5*po_3*po_1*v_11_18 + 0.5*po_1*pe_1*pe_1*po_1*v_11_20 + 0.5*po_2*pe_1*po_1*v_11_22 + 0.5*po_1*po_3*v_11_24 + 0.5*pe_4*v_11_26 + 0.5*po_1*pe_1*po_2*v_11_28 + 0.5*po_2*po_2*v_11_30 + 0.5*pe_1*po_1*po_1*v_12_18 + 0.5*po_1*pe_1*po_1*po_1*v_12_19 + 0.5*pe_1*pe_2*v_12_26 + 0.5*po_1*pe_1*pe_2*v_12_27 + 0.5*pe_1*pe_1*po_1*po_1*v_13_18 + 0.5*pe_1*pe_1*pe_2*v_13_26 + 0.5*po_1*po_1*po_1*v_14_16 + 0.5*pe_1*po_1*po_1*po_1*v_14_17 + 0.5*po_1*po_1*v_14_18 + 0.5*po_2*po_1*po_1*v_14_19 + 0.5*po_1*pe_2*v_14_24 + 0.5*pe_1*po_1*pe_2*v_14_25 + 0.5*pe_2*v_14_26 + 0.5*po_2*pe_2*v_14_27 + 0.5*po_1*po_1*po_1*po_1*v_15_16 + 0.5*pe_2*po_1*po_1*v_15_18 + 0.5*po_1*po_1*pe_2*v_15_24 + 0.5*pe_2*pe_2*v_15_26 + 0.5*pe_2*v_16_26 + 0.5*po_1*pe_2*v_16_27 + 0.5*po_1*po_1*v_16_30 + 0.5*po_1*po_1*po_1*v_16_31 + 0.5*pe_1*pe_2*v_17_26 + 0.5*pe_1*po_1*po_1*v_17_30 + 0.5*po_2*v_18_24 + 0.5*pe_1*po_2*v_18_25 + 0.5*v_18_26 + 0.5*po_3*v_18_27 + 0.5*pe_1*po_1*v_18_28 + 0.5*pe_1*pe_1*po_1*v_18_29 + 0.5*po_1*v_18_30 + 0.5*pe_2*po_1*v_18_31 + 0.5*po_1*po_2*v_19_24 + 0.5*pe_3*v_19_26 + 0.5*po_1*pe_1*po_1*v_19_28 + 0.5*po_2*po_1*v_19_30 + 0.5*pe_1*pe_1*v_20_26 + 0.5*po_1*pe_1*pe_1*v_20_27 + 0.5*pe_1*pe_1*pe_1*v_21_26 + 0.5*po_1*pe_1*v_22_24 + 0.5*pe_1*po_1*pe_1*v_22_25 + 0.5*pe_1*v_22_26 + 0.5*po_2*pe_1*v_22_27 + 0.5*po_1*po_1*pe_1*v_23_24 + 0.5*pe_2*pe_1*v_23_26 + 0.5*v_24_26 + 0.5*po_1*v_24_27 + 0.5*po_1*v_24_30 + 0.5*po_1*po_1*v_24_31 + 0.5*pe_1*v_25_26 + 0.5*pe_1*po_1*v_25_30 + 1*v_26_26 + 0.5*v_26_27 + 0.5*pe_1*v_26_28 + 0.5*pe_1*pe_1*v_26_29 + 0.5*v_26_30 + 0.5*pe_2*v_26_31 + 0.5*po_1*pe_1*v_27_28 + 0.5*po_2*v_27_30
    recflux_27 <- 0.5*pe_1*pe_2*pe_1*v_0_27 + 0.5*pe_1*po_1*po_1*pe_1*v_0_31 + 0.5*po_1*pe_2*pe_1*v_1_26 + 0.5*pe_2*pe_1*v_1_27 + 0.5*po_1*po_1*po_1*pe_1*v_1_30 + 0.5*po_1*po_1*pe_1*v_1_31 + 0.5*po_1*po_2*pe_1*v_2_25 + 0.5*pe_3*pe_1*v_2_27 + 0.5*po_1*pe_1*po_1*pe_1*v_2_29 + 0.5*po_2*po_1*pe_1*v_2_31 + 0.5*pe_1*po_2*pe_1*v_3_24 + 0.5*po_2*pe_1*v_3_25 + 0.5*po_3*pe_1*v_3_26 + 0.5*pe_1*v_3_27 + 0.5*pe_1*pe_1*po_1*pe_1*v_3_28 + 0.5*pe_1*po_1*pe_1*v_3_29 + 0.5*pe_2*po_1*pe_1*v_3_30 + 0.5*po_1*pe_1*v_3_31 + 0.5*pe_1*pe_1*pe_1*pe_1*v_4_27 + 0.5*po_1*pe_1*pe_1*pe_1*v_5_26 + 0.5*pe_1*pe_1*pe_1*v_5_27 + 0.5*po_1*po_1*pe_1*pe_1*v_6_25 + 0.5*pe_2*pe_1*pe_1*v_6_27 + 0.5*pe_1*po_1*pe_1*pe_1*v_7_24 + 0.5*po_1*pe_1*pe_1*v_7_25 + 0.5*po_2*pe_1*pe_1*v_7_26 + 0.5*pe_1*pe_1*v_7_27 + 0.5*pe_1*po_2*po_1*v_8_19 + 0.5*pe_1*po_1*pe_1*po_1*v_8_23 + 0.5*pe_1*pe_3*v_8_27 + 0.5*pe_1*po_1*po_2*v_8_31 + 0.5*po_1*po_2*po_1*v_9_18 + 0.5*po_2*po_1*v_9_19 + 0.5*po_1*po_1*pe_1*po_1*v_9_22 + 0.5*po_1*pe_1*po_1*v_9_23 + 0.5*po_1*pe_3*v_9_26 + 0.5*pe_3*v_9_27 + 0.5*po_1*po_1*po_2*v_9_30 + 0.5*po_1*po_2*v_9_31 + 0.5*po_1*pe_2*po_1*v_10_17 + 0.5*po_3*po_1*v_10_19 + 0.5*po_1*pe_1*pe_1*po_1*v_10_21 + 0.5*po_2*pe_1*po_1*v_10_23 + 0.5*po_1*po_3*v_10_25 + 0.5*pe_4*v_10_27 + 0.5*po_1*pe_1*po_2*v_10_29 + 0.5*po_2*po_2*v_10_31 + 0.5*pe_1*pe_2*po_1*v_11_16 + 0.5*pe_2*po_1*v_11_17 + 0.5*pe_3*po_1*v_11_18 + 0.5*po_1*v_11_19 + 0.5*pe_1*pe_1*pe_1*po_1*v_11_20 + 0.5*pe_1*pe_1*po_1*v_11_21 + 0.5*pe_2*pe_1*po_1*v_11_22 + 0.5*pe_1*po_1*v_11_23 + 0.5*pe_1*po_3*v_11_24 + 0.5*po_3*v_11_25 + 0.5*po_4*v_11_26 + 0.5*v_11_27 + 0.5*pe_1*pe_1*po_2*v_11_28 + 0.5*pe_1*po_2*v_11_29 + 0.5*pe_2*po_2*v_11_30 + 0.5*po_2*v_11_31 + 0.5*pe_1*pe_1*po_1*po_1*v_12_19 + 0.5*pe_1*pe_1*pe_2*v_12_27 + 0.5*po_1*pe_1*po_1*po_1*v_13_18 + 0.5*pe_1*po_1*po_1*v_13_19 + 0.5*po_1*pe_1*pe_2*v_13_26 + 0.5*pe_1*pe_2*v_13_27 + 0.5*po_1*po_1*po_1*po_1*v_14_17 + 0.5*pe_2*po_1*po_1*v_14_19 + 0.5*po_1*po_1*pe_2*v_14_25 + 0.5*pe_2*pe_2*v_14_27 + 0.5*pe_1*po_1*po_1*po_1*v_15_16 + 0.5*po_1*po_1*po_1*v_15_17 + 0.5*po_2*po_1*po_1*v_15_18 + 0.5*po_1*po_1*v_15_19 + 0.5*pe_1*po_1*pe_2*v_15_24 + 0.5*po_1*pe_2*v_15_25 + 0.5*po_2*pe_2*v_15_26 + 0.5*pe_2*v_15_27 + 0.5*pe_1*pe_2*v_16_27 + 0.5*pe_1*po_1*po_1*v_16_31 + 0.5*po_1*pe_2*v_17_26 + 0.5*pe_2*v_17_27 + 0.5*po_1*po_1*po_1*v_17_30 + 0.5*po_1*po_1*v_17_31 + 0.5*po_1*po_2*v_18_25 + 0.5*pe_3*v_18_27 + 0.5*po_1*pe_1*po_1*v_18_29 + 0.5*po_2*po_1*v_18_31 + 0.5*pe_1*po_2*v_19_24 + 0.5*po_2*v_19_25 + 0.5*po_3*v_19_26 + 0.5*v_19_27 + 0.5*pe_1*pe_1*po_1*v_19_28 + 0.5*pe_1*po_1*v_19_29 + 0.5*pe_2*po_1*v_19_30 + 0.5*po_1*v_19_31 + 0.5*pe_1*pe_1*pe_1*v_20_27 + 0.5*po_1*pe_1*pe_1*v_21_26 + 0.5*pe_1*pe_1*v_21_27 + 0.5*po_1*po_1*pe_1*v_22_25 + 0.5*pe_2*pe_1*v_22_27 + 0.5*pe_1*po_1*pe_1*v_23_24 + 0.5*po_1*pe_1*v_23_25 + 0.5*po_2*pe_1*v_23_26 + 0.5*pe_1*v_23_27 + 0.5*pe_1*v_24_27 + 0.5*pe_1*po_1*v_24_31 + 0.5*po_1*v_25_26 + 0.5*v_25_27 + 0.5*po_1*po_1*v_25_30 + 0.5*po_1*v_25_31 + 0.5*v_26_27 + 0.5*po_1*pe_1*v_26_29 + 0.5*po_2*v_26_31 + 1*v_27_27 + 0.5*pe_1*pe_1*v_27_28 + 0.5*pe_1*v_27_29 + 0.5*pe_2*v_27_30 + 0.5*v_27_31
    recflux_28 <- 0.5*pe_1*pe_1*v_0_28 + 0.5*po_2*pe_1*pe_1*v_0_29 + 0.5*po_1*pe_1*pe_1*v_0_30 + 0.5*pe_1*po_1*pe_1*pe_1*v_0_31 + 0.5*pe_2*pe_1*pe_1*v_1_28 + 0.5*po_1*po_1*pe_1*pe_1*v_1_30 + 0.5*pe_1*pe_1*pe_1*v_2_28 + 0.5*po_1*pe_1*pe_1*pe_1*v_2_29 + 0.5*pe_1*pe_1*pe_1*pe_1*v_3_28 + 0.5*po_1*pe_1*v_4_24 + 0.5*pe_2*po_1*pe_1*v_4_25 + 0.5*pe_1*po_1*pe_1*v_4_26 + 0.5*pe_1*pe_1*po_1*pe_1*v_4_27 + 0.5*pe_1*v_4_28 + 0.5*po_3*pe_1*v_4_29 + 0.5*po_2*pe_1*v_4_30 + 0.5*pe_1*po_2*pe_1*v_4_31 + 0.5*po_2*po_1*pe_1*v_5_24 + 0.5*po_1*pe_1*po_1*pe_1*v_5_26 + 0.5*pe_3*pe_1*v_5_28 + 0.5*po_1*po_2*pe_1*v_5_30 + 0.5*po_1*po_1*pe_1*v_6_24 + 0.5*po_1*po_1*po_1*pe_1*v_6_25 + 0.5*pe_2*pe_1*v_6_28 + 0.5*po_1*pe_2*pe_1*v_6_29 + 0.5*pe_1*po_1*po_1*pe_1*v_7_24 + 0.5*pe_1*pe_2*pe_1*v_7_28 + 0.5*po_1*po_1*v_8_20 + 0.5*po_2*po_1*po_1*v_8_21 + 0.5*po_1*po_1*po_1*v_8_22 + 0.5*pe_1*po_1*po_1*po_1*v_8_23 + 0.5*pe_2*v_8_28 + 0.5*po_2*pe_2*v_8_29 + 0.5*po_1*pe_2*v_8_30 + 0.5*pe_1*po_1*pe_2*v_8_31 + 0.5*pe_2*po_1*po_1*v_9_20 + 0.5*po_1*po_1*po_1*po_1*v_9_22 + 0.5*pe_2*pe_2*v_9_28 + 0.5*po_1*po_1*pe_2*v_9_30 + 0.5*pe_1*po_1*po_1*v_10_20 + 0.5*po_1*pe_1*po_1*po_1*v_10_21 + 0.5*pe_1*pe_2*v_10_28 + 0.5*po_1*pe_1*pe_2*v_10_29 + 0.5*pe_1*pe_1*po_1*po_1*v_11_20 + 0.5*pe_1*pe_1*pe_2*v_11_28 + 0.5*pe_1*po_1*v_12_16 + 0.5*pe_2*pe_1*po_1*v_12_17 + 0.5*pe_1*pe_1*po_1*v_12_18 + 0.5*pe_1*pe_1*pe_1*po_1*v_12_19 + 0.5*po_1*v_12_20 + 0.5*pe_3*po_1*v_12_21 + 0.5*pe_2*po_1*v_12_22 + 0.5*pe_1*pe_2*po_1*v_12_23 + 0.5*po_2*v_12_24 + 0.5*pe_2*po_2*v_12_25 + 0.5*pe_1*po_2*v_12_26 + 0.5*pe_1*pe_1*po_2*v_12_27 + 0.5*v_12_28 + 0.5*po_4*v_12_29 + 0.5*po_3*v_12_30 + 0.5*pe_1*po_3*v_12_31 + 0.5*po_2*pe_1*po_1*v_13_16 + 0.5*po_1*pe_1*pe_1*po_1*v_13_18 + 0.5*po_3*po_1*v_13_20 + 0.5*po_1*pe_2*po_1*v_13_22 + 0.5*po_2*po_2*v_13_24 + 0.5*po_1*pe_1*po_2*v_13_26 + 0.5*pe_4*v_13_28 + 0.5*po_1*po_3*v_13_30 + 0.5*po_1*pe_1*po_1*v_14_16 + 0.5*po_1*po_1*pe_1*po_1*v_14_17 + 0.5*po_2*po_1*v_14_20 + 0.5*po_1*po_2*po_1*v_14_21 + 0.5*po_1*po_2*v_14_24 + 0.5*po_1*po_1*po_2*v_14_25 + 0.5*pe_3*v_14_28 + 0.5*po_1*pe_3*v_14_29 + 0.5*pe_1*po_1*pe_1*po_1*v_15_16 + 0.5*pe_1*po_2*po_1*v_15_20 + 0.5*pe_1*po_1*po_2*v_15_24 + 0.5*pe_1*pe_3*v_15_28 + 0.5*pe_1*v_16_28 + 0.5*po_2*pe_1*v_16_29 + 0.5*po_1*pe_1*v_16_30 + 0.5*pe_1*po_1*pe_1*v_16_31 + 0.5*pe_2*pe_1*v_17_28 + 0.5*po_1*po_1*pe_1*v_17_30 + 0.5*pe_1*pe_1*v_18_28 + 0.5*po_1*pe_1*pe_1*v_18_29 + 0.5*pe_1*pe_1*pe_1*v_19_28 + 0.5*po_1*v_20_24 + 0.5*pe_2*po_1*v_20_25 + 0.5*pe_1*po_1*v_20_26 + 0.5*pe_1*pe_1*po_1*v_20_27 + 0.5*v_20_28 + 0.5*po_3*v_20_29 + 0.5*po_2*v_20_30 + 0.5*pe_1*po_2*v_20_31 + 0.5*po_2*po_1*v_21_24 + 0.5*po_1*pe_1*po_1*v_21_26 + 0.5*pe_3*v_21_28 + 0.5*po_1*po_2*v_21_30 + 0.5*po_1*po_1*v_22_24 + 0.5*po_1*po_1*po_1*v_22_25 + 0.5*pe_2*v_22_28 + 0.5*po_1*pe_2*v_22_29 + 0.5*pe_1*po_1*po_1*v_23_24 + 0.5*pe_1*pe_2*v_23_28 + 0.5*v_24_28 + 0.5*po_2*v_24_29 + 0.5*po_1*v_24_30 + 0.5*pe_1*po_1*v_24_31 + 0.5*pe_2*v_25_28 + 0.5*po_1*po_1*v_25_30 + 0.5*pe_1*v_26_28 + 0.5*po_1*pe_1*v_26_29 + 0.5*pe_1*pe_1*v_27_28 + 1*v_28_28 + 0.5*v_28_29 + 0.5*v_28_30 + 0.5*pe_1*v_28_31 + 0.5*po_1*v_29_30
    recflux_29 <- 0.5*pe_2*pe_1*pe_1*v_0_29 + 0.5*po_1*po_1*pe_1*pe_1*v_0_31 + 0.5*po_2*pe_1*pe_1*v_1_28 + 0.5*pe_1*pe_1*v_1_29 + 0.5*pe_1*po_1*pe_1*pe_1*v_1_30 + 0.5*po_1*pe_1*pe_1*v_1_31 + 0.5*pe_1*pe_1*pe_1*pe_1*v_2_29 + 0.5*po_1*pe_1*pe_1*pe_1*v_3_28 + 0.5*pe_1*pe_1*pe_1*v_3_29 + 0.5*po_2*po_1*pe_1*v_4_25 + 0.5*po_1*pe_1*po_1*pe_1*v_4_27 + 0.5*pe_3*pe_1*v_4_29 + 0.5*po_1*po_2*pe_1*v_4_31 + 0.5*pe_2*po_1*pe_1*v_5_24 + 0.5*po_1*pe_1*v_5_25 + 0.5*pe_1*pe_1*po_1*pe_1*v_5_26 + 0.5*pe_1*po_1*pe_1*v_5_27 + 0.5*po_3*pe_1*v_5_28 + 0.5*pe_1*v_5_29 + 0.5*pe_1*po_2*pe_1*v_5_30 + 0.5*po_2*pe_1*v_5_31 + 0.5*pe_1*po_1*po_1*pe_1*v_6_25 + 0.5*pe_1*pe_2*pe_1*v_6_29 + 0.5*po_1*po_1*po_1*pe_1*v_7_24 + 0.5*po_1*po_1*pe_1*v_7_25 + 0.5*po_1*pe_2*pe_1*v_7_28 + 0.5*pe_2*pe_1*v_7_29 + 0.5*pe_2*po_1*po_1*v_8_21 + 0.5*po_1*po_1*po_1*po_1*v_8_23 + 0.5*pe_2*pe_2*v_8_29 + 0.5*po_1*po_1*pe_2*v_8_31 + 0.5*po_2*po_1*po_1*v_9_20 + 0.5*po_1*po_1*v_9_21 + 0.5*pe_1*po_1*po_1*po_1*v_9_22 + 0.5*po_1*po_1*po_1*v_9_23 + 0.5*po_2*pe_2*v_9_28 + 0.5*pe_2*v_9_29 + 0.5*pe_1*po_1*pe_2*v_9_30 + 0.5*po_1*pe_2*v_9_31 + 0.5*pe_1*pe_1*po_1*po_1*v_10_21 + 0.5*pe_1*pe_1*pe_2*v_10_29 + 0.5*po_1*pe_1*po_1*po_1*v_11_20 + 0.5*pe_1*po_1*po_1*v_11_21 + 0.5*po_1*pe_1*pe_2*v_11_28 + 0.5*pe_1*pe_2*v_11_29 + 0.5*po_2*pe_1*po_1*v_12_17 + 0.5*po_1*pe_1*pe_1*po_1*v_12_19 + 0.5*po_3*po_1*v_12_21 + 0.5*po_1*pe_2*po_1*v_12_23 + 0.5*po_2*po_2*v_12_25 + 0.5*po_1*pe_1*po_2*v_12_27 + 0.5*pe_4*v_12_29 + 0.5*po_1*po_3*v_12_31 + 0.5*pe_2*pe_1*po_1*v_13_16 + 0.5*pe_1*po_1*v_13_17 + 0.5*pe_1*pe_1*pe_1*po_1*v_13_18 + 0.5*pe_1*pe_1*po_1*v_13_19 + 0.5*pe_3*po_1*v_13_20 + 0.5*po_1*v_13_21 + 0.5*pe_1*pe_2*po_1*v_13_22 + 0.5*pe_2*po_1*v_13_23 + 0.5*pe_2*po_2*v_13_24 + 0.5*po_2*v_13_25 + 0.5*pe_1*pe_1*po_2*v_13_26 + 0.5*pe_1*po_2*v_13_27 + 0.5*po_4*v_13_28 + 0.5*v_13_29 + 0.5*pe_1*po_3*v_13_30 + 0.5*po_3*v_13_31 + 0.5*pe_1*po_1*pe_1*po_1*v_14_17 + 0.5*pe_1*po_2*po_1*v_14_21 + 0.5*pe_1*po_1*po_2*v_14_25 + 0.5*pe_1*pe_3*v_14_29 + 0.5*po_1*po_1*pe_1*po_1*v_15_16 + 0.5*po_1*pe_1*po_1*v_15_17 + 0.5*po_1*po_2*po_1*v_15_20 + 0.5*po_2*po_1*v_15_21 + 0.5*po_1*po_1*po_2*v_15_24 + 0.5*po_1*po_2*v_15_25 + 0.5*po_1*pe_3*v_15_28 + 0.5*pe_3*v_15_29 + 0.5*pe_2*pe_1*v_16_29 + 0.5*po_1*po_1*pe_1*v_16_31 + 0.5*po_2*pe_1*v_17_28 + 0.5*pe_1*v_17_29 + 0.5*pe_1*po_1*pe_1*v_17_30 + 0.5*po_1*pe_1*v_17_31 + 0.5*pe_1*pe_1*pe_1*v_18_29 + 0.5*po_1*pe_1*pe_1*v_19_28 + 0.5*pe_1*pe_1*v_19_29 + 0.5*po_2*po_1*v_20_25 + 0.5*po_1*pe_1*po_1*v_20_27 + 0.5*pe_3*v_20_29 + 0.5*po_1*po_2*v_20_31 + 0.5*pe_2*po_1*v_21_24 + 0.5*po_1*v_21_25 + 0.5*pe_1*pe_1*po_1*v_21_26 + 0.5*pe_1*po_1*v_21_27 + 0.5*po_3*v_21_28 + 0.5*v_21_29 + 0.5*pe_1*po_2*v_21_30 + 0.5*po_2*v_21_31 + 0.5*pe_1*po_1*po_1*v_22_25 + 0.5*pe_1*pe_2*v_22_29 + 0.5*po_1*po_1*po_1*v_23_24 + 0.5*po_1*po_1*v_23_25 + 0.5*po_1*pe_2*v_23_28 + 0.5*pe_2*v_23_29 + 0.5*pe_2*v_24_29 + 0.5*po_1*po_1*v_24_31 + 0.5*po_2*v_25_28 + 0.5*v_25_29 + 0.5*pe_1*po_1*v_25_30 + 0.5*po_1*v_25_31 + 0.5*pe_1*pe_1*v_26_29 + 0.5*po_1*pe_1*v_27_28 + 0.5*pe_1*v_27_29 + 0.5*v_28_29 + 0.5*po_1*v_28_31 + 1*v_29_29 + 0.5*pe_1*v_29_30 + 0.5*v_29_31
    recflux_30 <- 0.5*pe_1*pe_1*pe_1*v_0_30 + 0.5*po_1*pe_1*pe_1*pe_1*v_0_31 + 0.5*pe_1*pe_1*pe_1*pe_1*v_1_30 + 0.5*po_1*pe_1*pe_1*v_2_28 + 0.5*pe_1*po_1*pe_1*pe_1*v_2_29 + 0.5*pe_1*pe_1*v_2_30 + 0.5*po_2*pe_1*pe_1*v_2_31 + 0.5*po_1*po_1*pe_1*pe_1*v_3_28 + 0.5*pe_2*pe_1*pe_1*v_3_30 + 0.5*po_1*po_1*pe_1*v_4_26 + 0.5*po_1*po_1*po_1*pe_1*v_4_27 + 0.5*pe_2*pe_1*v_4_30 + 0.5*po_1*pe_2*pe_1*v_4_31 + 0.5*pe_1*po_1*po_1*pe_1*v_5_26 + 0.5*pe_1*pe_2*pe_1*v_5_30 + 0.5*pe_1*po_1*pe_1*v_6_24 + 0.5*pe_1*pe_1*po_1*pe_1*v_6_25 + 0.5*po_1*pe_1*v_6_26 + 0.5*pe_2*po_1*pe_1*v_6_27 + 0.5*po_2*pe_1*v_6_28 + 0.5*pe_1*po_2*pe_1*v_6_29 + 0.5*pe_1*v_6_30 + 0.5*po_3*pe_1*v_6_31 + 0.5*po_1*pe_1*po_1*pe_1*v_7_24 + 0.5*po_2*po_1*pe_1*v_7_26 + 0.5*po_1*po_2*pe_1*v_7_28 + 0.5*pe_3*pe_1*v_7_30 + 0.5*pe_1*po_1*po_1*v_8_22 + 0.5*po_1*pe_1*po_1*po_1*v_8_23 + 0.5*pe_1*pe_2*v_8_30 + 0.5*po_1*pe_1*pe_2*v_8_31 + 0.5*pe_1*pe_1*po_1*po_1*v_9_22 + 0.5*pe_1*pe_1*pe_2*v_9_30 + 0.5*po_1*po_1*po_1*v_10_20 + 0.5*pe_1*po_1*po_1*po_1*v_10_21 + 0.5*po_1*po_1*v_10_22 + 0.5*po_2*po_1*po_1*v_10_23 + 0.5*po_1*pe_2*v_10_28 + 0.5*pe_1*po_1*pe_2*v_10_29 + 0.5*pe_2*v_10_30 + 0.5*po_2*pe_2*v_10_31 + 0.5*po_1*po_1*po_1*po_1*v_11_20 + 0.5*pe_2*po_1*po_1*v_11_22 + 0.5*po_1*po_1*pe_2*v_11_28 + 0.5*pe_2*pe_2*v_11_30 + 0.5*po_1*pe_1*po_1*v_12_18 + 0.5*po_1*po_1*pe_1*po_1*v_12_19 + 0.5*po_2*po_1*v_12_22 + 0.5*po_1*po_2*po_1*v_12_23 + 0.5*po_1*po_2*v_12_26 + 0.5*po_1*po_1*po_2*v_12_27 + 0.5*pe_3*v_12_30 + 0.5*po_1*pe_3*v_12_31 + 0.5*pe_1*po_1*pe_1*po_1*v_13_18 + 0.5*pe_1*po_2*po_1*v_13_22 + 0.5*pe_1*po_1*po_2*v_13_26 + 0.5*pe_1*pe_3*v_13_30 + 0.5*pe_1*pe_1*po_1*v_14_16 + 0.5*pe_1*pe_1*pe_1*po_1*v_14_17 + 0.5*pe_1*po_1*v_14_18 + 0.5*pe_2*pe_1*po_1*v_14_19 + 0.5*pe_2*po_1*v_14_20 + 0.5*pe_1*pe_2*po_1*v_14_21 + 0.5*po_1*v_14_22 + 0.5*pe_3*po_1*v_14_23 + 0.5*pe_1*po_2*v_14_24 + 0.5*pe_1*pe_1*po_2*v_14_25 + 0.5*po_2*v_14_26 + 0.5*pe_2*po_2*v_14_27 + 0.5*po_3*v_14_28 + 0.5*pe_1*po_3*v_14_29 + 0.5*v_14_30 + 0.5*po_4*v_14_31 + 0.5*po_1*pe_1*pe_1*po_1*v_15_16 + 0.5*po_2*pe_1*po_1*v_15_18 + 0.5*po_1*pe_2*po_1*v_15_20 + 0.5*po_3*po_1*v_15_22 + 0.5*po_1*pe_1*po_2*v_15_24 + 0.5*po_2*po_2*v_15_26 + 0.5*po_1*po_3*v_15_28 + 0.5*pe_4*v_15_30 + 0.5*pe_1*pe_1*v_16_30 + 0.5*po_1*pe_1*pe_1*v_16_31 + 0.5*pe_1*pe_1*pe_1*v_17_30 + 0.5*po_1*pe_1*v_18_28 + 0.5*pe_1*po_1*pe_1*v_18_29 + 0.5*pe_1*v_18_30 + 0.5*po_2*pe_1*v_18_31 + 0.5*po_1*po_1*pe_1*v_19_28 + 0.5*pe_2*pe_1*v_19_30 + 0.5*po_1*po_1*v_20_26 + 0.5*po_1*po_1*po_1*v_20_27 + 0.5*pe_2*v_20_30 + 0.5*po_1*pe_2*v_20_31 + 0.5*pe_1*po_1*po_1*v_21_26 + 0.5*pe_1*pe_2*v_21_30 + 0.5*pe_1*po_1*v_22_24 + 0.5*pe_1*pe_1*po_1*v_22_25 + 0.5*po_1*v_22_26 + 0.5*pe_2*po_1*v_22_27 + 0.5*po_2*v_22_28 + 0.5*pe_1*po_2*v_22_29 + 0.5*v_22_30 + 0.5*po_3*v_22_31 + 0.5*po_1*pe_1*po_1*v_23_24 + 0.5*po_2*po_1*v_23_26 + 0.5*po_1*po_2*v_23_28 + 0.5*pe_3*v_23_30 + 0.5*pe_1*v_24_30 + 0.5*po_1*pe_1*v_24_31 + 0.5*pe_1*pe_1*v_25_30 + 0.5*po_1*v_26_28 + 0.5*pe_1*po_1*v_26_29 + 0.5*v_26_30 + 0.5*po_2*v_26_31 + 0.5*po_1*po_1*v_27_28 + 0.5*pe_2*v_27_30 + 0.5*v_28_30 + 0.5*po_1*v_28_31 + 0.5*pe_1*v_29_30 + 1*v_30_30 + 0.5*v_30_31
    recflux_31 <- 0.5*pe_1*pe_1*pe_1*pe_1*v_0_31 + 0.5*po_1*pe_1*pe_1*pe_1*v_1_30 + 0.5*pe_1*pe_1*pe_1*v_1_31 + 0.5*po_1*po_1*pe_1*pe_1*v_2_29 + 0.5*pe_2*pe_1*pe_1*v_2_31 + 0.5*pe_1*po_1*pe_1*pe_1*v_3_28 + 0.5*po_1*pe_1*pe_1*v_3_29 + 0.5*po_2*pe_1*pe_1*v_3_30 + 0.5*pe_1*pe_1*v_3_31 + 0.5*pe_1*po_1*po_1*pe_1*v_4_27 + 0.5*pe_1*pe_2*pe_1*v_4_31 + 0.5*po_1*po_1*po_1*pe_1*v_5_26 + 0.5*po_1*po_1*pe_1*v_5_27 + 0.5*po_1*pe_2*pe_1*v_5_30 + 0.5*pe_2*pe_1*v_5_31 + 0.5*po_1*pe_1*po_1*pe_1*v_6_25 + 0.5*po_2*po_1*pe_1*v_6_27 + 0.5*po_1*po_2*pe_1*v_6_29 + 0.5*pe_3*pe_1*v_6_31 + 0.5*pe_1*pe_1*po_1*pe_1*v_7_24 + 0.5*pe_1*po_1*pe_1*v_7_25 + 0.5*pe_2*po_1*pe_1*v_7_26 + 0.5*po_1*pe_1*v_7_27 + 0.5*pe_1*po_2*pe_1*v_7_28 + 0.5*po_2*pe_1*v_7_29 + 0.5*po_3*pe_1*v_7_30 + 0.5*pe_1*v_7_31 + 0.5*pe_1*pe_1*po_1*po_1*v_8_23 + 0.5*pe_1*pe_1*pe_2*v_8_31 + 0.5*po_1*pe_1*po_1*po_1*v_9_22 + 0.5*pe_1*po_1*po_1*v_9_23 + 0.5*po_1*pe_1*pe_2*v_9_30 + 0.5*pe_1*pe_2*v_9_31 + 0.5*po_1*po_1*po_1*po_1*v_10_21 + 0.5*pe_2*po_1*po_1*v_10_23 + 0.5*po_1*po_1*pe_2*v_10_29 + 0.5*pe_2*pe_2*v_10_31 + 0.5*pe_1*po_1*po_1*po_1*v_11_20 + 0.5*po_1*po_1*po_1*v_11_21 + 0.5*po_2*po_1*po_1*v_11_22 + 0.5*po_1*po_1*v_11_23 + 0.5*pe_1*po_1*pe_2*v_11_28 + 0.5*po_1*pe_2*v_11_29 + 0.5*po_2*pe_2*v_11_30 + 0.5*pe_2*v_11_31 + 0.5*pe_1*po_1*pe_1*po_1*v_12_19 + 0.5*pe_1*po_2*po_1*v_12_23 + 0.5*pe_1*po_1*po_2*v_12_27 + 0.5*pe_1*pe_3*v_12_31 + 0.5*po_1*po_1*pe_1*po_1*v_13_18 + 0.5*po_1*pe_1*po_1*v_13_19 + 0.5*po_1*po_2*po_1*v_13_22 + 0.5*po_2*po_1*v_13_23 + 0.5*po_1*po_1*po_2*v_13_26 + 0.5*po_1*po_2*v_13_27 + 0.5*po_1*pe_3*v_13_30 + 0.5*pe_3*v_13_31 + 0.5*po_1*pe_1*pe_1*po_1*v_14_17 + 0.5*po_2*pe_1*po_1*v_14_19 + 0.5*po_1*pe_2*po_1*v_14_21 + 0.5*po_3*po_1*v_14_23 + 0.5*po_1*pe_1*po_2*v_14_25 + 0.5*po_2*po_2*v_14_27 + 0.5*po_1*po_3*v_14_29 + 0.5*pe_4*v_14_31 + 0.5*pe_1*pe_1*pe_1*po_1*v_15_16 + 0.5*pe_1*pe_1*po_1*v_15_17 + 0.5*pe_2*pe_1*po_1*v_15_18 + 0.5*pe_1*po_1*v_15_19 + 0.5*pe_1*pe_2*po_1*v_15_20 + 0.5*pe_2*po_1*v_15_21 + 0.5*pe_3*po_1*v_15_22 + 0.5*po_1*v_15_23 + 0.5*pe_1*pe_1*po_2*v_15_24 + 0.5*pe_1*po_2*v_15_25 + 0.5*pe_2*po_2*v_15_26 + 0.5*po_2*v_15_27 + 0.5*pe_1*po_3*v_15_28 + 0.5*po_3*v_15_29 + 0.5*po_4*v_15_30 + 0.5*v_15_31 + 0.5*pe_1*pe_1*pe_1*v_16_31 + 0.5*po_1*pe_1*pe_1*v_17_30 + 0.5*pe_1*pe_1*v_17_31 + 0.5*po_1*po_1*pe_1*v_18_29 + 0.5*pe_2*pe_1*v_18_31 + 0.5*pe_1*po_1*pe_1*v_19_28 + 0.5*po_1*pe_1*v_19_29 + 0.5*po_2*pe_1*v_19_30 + 0.5*pe_1*v_19_31 + 0.5*pe_1*po_1*po_1*v_20_27 + 0.5*pe_1*pe_2*v_20_31 + 0.5*po_1*po_1*po_1*v_21_26 + 0.5*po_1*po_1*v_21_27 + 0.5*po_1*pe_2*v_21_30 + 0.5*pe_2*v_21_31 + 0.5*po_1*pe_1*po_1*v_22_25 + 0.5*po_2*po_1*v_22_27 + 0.5*po_1*po_2*v_22_29 + 0.5*pe_3*v_22_31 + 0.5*pe_1*pe_1*po_1*v_23_24 + 0.5*pe_1*po_1*v_23_25 + 0.5*pe_2*po_1*v_23_26 + 0.5*po_1*v_23_27 + 0.5*pe_1*po_2*v_23_28 + 0.5*po_2*v_23_29 + 0.5*po_3*v_23_30 + 0.5*v_23_31 + 0.5*pe_1*pe_1*v_24_31 + 0.5*po_1*pe_1*v_25_30 + 0.5*pe_1*v_25_31 + 0.5*po_1*po_1*v_26_29 + 0.5*pe_2*v_26_31 + 0.5*pe_1*po_1*v_27_28 + 0.5*po_1*v_27_29 + 0.5*po_2*v_27_30 + 0.5*v_27_31 + 0.5*pe_1*v_28_31 + 0.5*po_1*v_29_30 + 0.5*v_29_31 + 0.5*v_30_31 + 1*v_31_31

    # ---- provirus formation weights g_i = sum_k P_ik * recflux_k ----
    g_0 <- pm_0*recflux_0 + pm_1*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_4*recflux_15 + pm_1*recflux_16 + pm_2*recflux_17 + pm_2*recflux_18 + pm_3*recflux_19 + pm_2*recflux_20 + pm_3*recflux_21 + pm_3*recflux_22 + pm_4*recflux_23 + pm_2*recflux_24 + pm_3*recflux_25 + pm_3*recflux_26 + pm_4*recflux_27 + pm_3*recflux_28 + pm_4*recflux_29 + pm_4*recflux_30 + pm_5*recflux_31
    g_1 <- pm_1*recflux_0 + pm_0*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_4*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_1*recflux_17 + pm_3*recflux_18 + pm_2*recflux_19 + pm_3*recflux_20 + pm_2*recflux_21 + pm_4*recflux_22 + pm_3*recflux_23 + pm_3*recflux_24 + pm_2*recflux_25 + pm_4*recflux_26 + pm_3*recflux_27 + pm_4*recflux_28 + pm_3*recflux_29 + pm_5*recflux_30 + pm_4*recflux_31
    g_2 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_0*recflux_2 + pm_1*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_4*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_3*recflux_17 + pm_1*recflux_18 + pm_2*recflux_19 + pm_3*recflux_20 + pm_4*recflux_21 + pm_2*recflux_22 + pm_3*recflux_23 + pm_3*recflux_24 + pm_4*recflux_25 + pm_2*recflux_26 + pm_3*recflux_27 + pm_4*recflux_28 + pm_5*recflux_29 + pm_3*recflux_30 + pm_4*recflux_31
    g_3 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_1*recflux_2 + pm_0*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_4*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_2*recflux_17 + pm_2*recflux_18 + pm_1*recflux_19 + pm_4*recflux_20 + pm_3*recflux_21 + pm_3*recflux_22 + pm_2*recflux_23 + pm_4*recflux_24 + pm_3*recflux_25 + pm_3*recflux_26 + pm_2*recflux_27 + pm_5*recflux_28 + pm_4*recflux_29 + pm_4*recflux_30 + pm_3*recflux_31
    g_4 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_0*recflux_4 + pm_1*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_4*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_3*recflux_17 + pm_3*recflux_18 + pm_4*recflux_19 + pm_1*recflux_20 + pm_2*recflux_21 + pm_2*recflux_22 + pm_3*recflux_23 + pm_3*recflux_24 + pm_4*recflux_25 + pm_4*recflux_26 + pm_5*recflux_27 + pm_2*recflux_28 + pm_3*recflux_29 + pm_3*recflux_30 + pm_4*recflux_31
    g_5 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_1*recflux_4 + pm_0*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_4*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_2*recflux_17 + pm_4*recflux_18 + pm_3*recflux_19 + pm_2*recflux_20 + pm_1*recflux_21 + pm_3*recflux_22 + pm_2*recflux_23 + pm_4*recflux_24 + pm_3*recflux_25 + pm_5*recflux_26 + pm_4*recflux_27 + pm_3*recflux_28 + pm_2*recflux_29 + pm_4*recflux_30 + pm_3*recflux_31
    g_6 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_0*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_4*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_4*recflux_17 + pm_2*recflux_18 + pm_3*recflux_19 + pm_2*recflux_20 + pm_3*recflux_21 + pm_1*recflux_22 + pm_2*recflux_23 + pm_4*recflux_24 + pm_5*recflux_25 + pm_3*recflux_26 + pm_4*recflux_27 + pm_3*recflux_28 + pm_4*recflux_29 + pm_2*recflux_30 + pm_3*recflux_31
    g_7 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_1*recflux_6 + pm_0*recflux_7 + pm_4*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15 + pm_4*recflux_16 + pm_3*recflux_17 + pm_3*recflux_18 + pm_2*recflux_19 + pm_3*recflux_20 + pm_2*recflux_21 + pm_2*recflux_22 + pm_1*recflux_23 + pm_5*recflux_24 + pm_4*recflux_25 + pm_4*recflux_26 + pm_3*recflux_27 + pm_4*recflux_28 + pm_3*recflux_29 + pm_3*recflux_30 + pm_2*recflux_31
    g_8 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_4*recflux_7 + pm_0*recflux_8 + pm_1*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_3*recflux_17 + pm_3*recflux_18 + pm_4*recflux_19 + pm_3*recflux_20 + pm_4*recflux_21 + pm_4*recflux_22 + pm_5*recflux_23 + pm_1*recflux_24 + pm_2*recflux_25 + pm_2*recflux_26 + pm_3*recflux_27 + pm_2*recflux_28 + pm_3*recflux_29 + pm_3*recflux_30 + pm_4*recflux_31
    g_9 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_4*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_0*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_2*recflux_17 + pm_4*recflux_18 + pm_3*recflux_19 + pm_4*recflux_20 + pm_3*recflux_21 + pm_5*recflux_22 + pm_4*recflux_23 + pm_2*recflux_24 + pm_1*recflux_25 + pm_3*recflux_26 + pm_2*recflux_27 + pm_3*recflux_28 + pm_2*recflux_29 + pm_4*recflux_30 + pm_3*recflux_31
    g_10 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_4*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_0*recflux_10 + pm_1*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_4*recflux_17 + pm_2*recflux_18 + pm_3*recflux_19 + pm_4*recflux_20 + pm_5*recflux_21 + pm_3*recflux_22 + pm_4*recflux_23 + pm_2*recflux_24 + pm_3*recflux_25 + pm_1*recflux_26 + pm_2*recflux_27 + pm_3*recflux_28 + pm_4*recflux_29 + pm_2*recflux_30 + pm_3*recflux_31
    g_11 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_4*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_1*recflux_10 + pm_0*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15 + pm_4*recflux_16 + pm_3*recflux_17 + pm_3*recflux_18 + pm_2*recflux_19 + pm_5*recflux_20 + pm_4*recflux_21 + pm_4*recflux_22 + pm_3*recflux_23 + pm_3*recflux_24 + pm_2*recflux_25 + pm_2*recflux_26 + pm_1*recflux_27 + pm_4*recflux_28 + pm_3*recflux_29 + pm_3*recflux_30 + pm_2*recflux_31
    g_12 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_4*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_0*recflux_12 + pm_1*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_4*recflux_17 + pm_4*recflux_18 + pm_5*recflux_19 + pm_2*recflux_20 + pm_3*recflux_21 + pm_3*recflux_22 + pm_4*recflux_23 + pm_2*recflux_24 + pm_3*recflux_25 + pm_3*recflux_26 + pm_4*recflux_27 + pm_1*recflux_28 + pm_2*recflux_29 + pm_2*recflux_30 + pm_3*recflux_31
    g_13 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_4*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_1*recflux_12 + pm_0*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15 + pm_4*recflux_16 + pm_3*recflux_17 + pm_5*recflux_18 + pm_4*recflux_19 + pm_3*recflux_20 + pm_2*recflux_21 + pm_4*recflux_22 + pm_3*recflux_23 + pm_3*recflux_24 + pm_2*recflux_25 + pm_4*recflux_26 + pm_3*recflux_27 + pm_2*recflux_28 + pm_1*recflux_29 + pm_3*recflux_30 + pm_2*recflux_31
    g_14 <- pm_3*recflux_0 + pm_4*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_0*recflux_14 + pm_1*recflux_15 + pm_4*recflux_16 + pm_5*recflux_17 + pm_3*recflux_18 + pm_4*recflux_19 + pm_3*recflux_20 + pm_4*recflux_21 + pm_2*recflux_22 + pm_3*recflux_23 + pm_3*recflux_24 + pm_4*recflux_25 + pm_2*recflux_26 + pm_3*recflux_27 + pm_2*recflux_28 + pm_3*recflux_29 + pm_1*recflux_30 + pm_2*recflux_31
    g_15 <- pm_4*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_1*recflux_14 + pm_0*recflux_15 + pm_5*recflux_16 + pm_4*recflux_17 + pm_4*recflux_18 + pm_3*recflux_19 + pm_4*recflux_20 + pm_3*recflux_21 + pm_3*recflux_22 + pm_2*recflux_23 + pm_4*recflux_24 + pm_3*recflux_25 + pm_3*recflux_26 + pm_2*recflux_27 + pm_3*recflux_28 + pm_2*recflux_29 + pm_2*recflux_30 + pm_1*recflux_31
    g_16 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_4*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_4*recflux_11 + pm_3*recflux_12 + pm_4*recflux_13 + pm_4*recflux_14 + pm_5*recflux_15 + pm_0*recflux_16 + pm_1*recflux_17 + pm_1*recflux_18 + pm_2*recflux_19 + pm_1*recflux_20 + pm_2*recflux_21 + pm_2*recflux_22 + pm_3*recflux_23 + pm_1*recflux_24 + pm_2*recflux_25 + pm_2*recflux_26 + pm_3*recflux_27 + pm_2*recflux_28 + pm_3*recflux_29 + pm_3*recflux_30 + pm_4*recflux_31
    g_17 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_4*recflux_6 + pm_3*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_4*recflux_10 + pm_3*recflux_11 + pm_4*recflux_12 + pm_3*recflux_13 + pm_5*recflux_14 + pm_4*recflux_15 + pm_1*recflux_16 + pm_0*recflux_17 + pm_2*recflux_18 + pm_1*recflux_19 + pm_2*recflux_20 + pm_1*recflux_21 + pm_3*recflux_22 + pm_2*recflux_23 + pm_2*recflux_24 + pm_1*recflux_25 + pm_3*recflux_26 + pm_2*recflux_27 + pm_3*recflux_28 + pm_2*recflux_29 + pm_4*recflux_30 + pm_3*recflux_31
    g_18 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_4*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_3*recflux_8 + pm_4*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_4*recflux_12 + pm_5*recflux_13 + pm_3*recflux_14 + pm_4*recflux_15 + pm_1*recflux_16 + pm_2*recflux_17 + pm_0*recflux_18 + pm_1*recflux_19 + pm_2*recflux_20 + pm_3*recflux_21 + pm_1*recflux_22 + pm_2*recflux_23 + pm_2*recflux_24 + pm_3*recflux_25 + pm_1*recflux_26 + pm_2*recflux_27 + pm_3*recflux_28 + pm_4*recflux_29 + pm_2*recflux_30 + pm_3*recflux_31
    g_19 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_4*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_4*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_5*recflux_12 + pm_4*recflux_13 + pm_4*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_1*recflux_17 + pm_1*recflux_18 + pm_0*recflux_19 + pm_3*recflux_20 + pm_2*recflux_21 + pm_2*recflux_22 + pm_1*recflux_23 + pm_3*recflux_24 + pm_2*recflux_25 + pm_2*recflux_26 + pm_1*recflux_27 + pm_4*recflux_28 + pm_3*recflux_29 + pm_3*recflux_30 + pm_2*recflux_31
    g_20 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_4*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_3*recflux_8 + pm_4*recflux_9 + pm_4*recflux_10 + pm_5*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_4*recflux_15 + pm_1*recflux_16 + pm_2*recflux_17 + pm_2*recflux_18 + pm_3*recflux_19 + pm_0*recflux_20 + pm_1*recflux_21 + pm_1*recflux_22 + pm_2*recflux_23 + pm_2*recflux_24 + pm_3*recflux_25 + pm_3*recflux_26 + pm_4*recflux_27 + pm_1*recflux_28 + pm_2*recflux_29 + pm_2*recflux_30 + pm_3*recflux_31
    g_21 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_4*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_4*recflux_8 + pm_3*recflux_9 + pm_5*recflux_10 + pm_4*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_4*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_1*recflux_17 + pm_3*recflux_18 + pm_2*recflux_19 + pm_1*recflux_20 + pm_0*recflux_21 + pm_2*recflux_22 + pm_1*recflux_23 + pm_3*recflux_24 + pm_2*recflux_25 + pm_4*recflux_26 + pm_3*recflux_27 + pm_2*recflux_28 + pm_1*recflux_29 + pm_3*recflux_30 + pm_2*recflux_31
    g_22 <- pm_3*recflux_0 + pm_4*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_4*recflux_8 + pm_5*recflux_9 + pm_3*recflux_10 + pm_4*recflux_11 + pm_3*recflux_12 + pm_4*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_3*recflux_17 + pm_1*recflux_18 + pm_2*recflux_19 + pm_1*recflux_20 + pm_2*recflux_21 + pm_0*recflux_22 + pm_1*recflux_23 + pm_3*recflux_24 + pm_4*recflux_25 + pm_2*recflux_26 + pm_3*recflux_27 + pm_2*recflux_28 + pm_3*recflux_29 + pm_1*recflux_30 + pm_2*recflux_31
    g_23 <- pm_4*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_5*recflux_8 + pm_4*recflux_9 + pm_4*recflux_10 + pm_3*recflux_11 + pm_4*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_2*recflux_17 + pm_2*recflux_18 + pm_1*recflux_19 + pm_2*recflux_20 + pm_1*recflux_21 + pm_1*recflux_22 + pm_0*recflux_23 + pm_4*recflux_24 + pm_3*recflux_25 + pm_3*recflux_26 + pm_2*recflux_27 + pm_3*recflux_28 + pm_2*recflux_29 + pm_2*recflux_30 + pm_1*recflux_31
    g_24 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_4*recflux_3 + pm_3*recflux_4 + pm_4*recflux_5 + pm_4*recflux_6 + pm_5*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_4*recflux_15 + pm_1*recflux_16 + pm_2*recflux_17 + pm_2*recflux_18 + pm_3*recflux_19 + pm_2*recflux_20 + pm_3*recflux_21 + pm_3*recflux_22 + pm_4*recflux_23 + pm_0*recflux_24 + pm_1*recflux_25 + pm_1*recflux_26 + pm_2*recflux_27 + pm_1*recflux_28 + pm_2*recflux_29 + pm_2*recflux_30 + pm_3*recflux_31
    g_25 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_4*recflux_2 + pm_3*recflux_3 + pm_4*recflux_4 + pm_3*recflux_5 + pm_5*recflux_6 + pm_4*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_4*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_1*recflux_17 + pm_3*recflux_18 + pm_2*recflux_19 + pm_3*recflux_20 + pm_2*recflux_21 + pm_4*recflux_22 + pm_3*recflux_23 + pm_1*recflux_24 + pm_0*recflux_25 + pm_2*recflux_26 + pm_1*recflux_27 + pm_2*recflux_28 + pm_1*recflux_29 + pm_3*recflux_30 + pm_2*recflux_31
    g_26 <- pm_3*recflux_0 + pm_4*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_4*recflux_4 + pm_5*recflux_5 + pm_3*recflux_6 + pm_4*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_4*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_3*recflux_17 + pm_1*recflux_18 + pm_2*recflux_19 + pm_3*recflux_20 + pm_4*recflux_21 + pm_2*recflux_22 + pm_3*recflux_23 + pm_1*recflux_24 + pm_2*recflux_25 + pm_0*recflux_26 + pm_1*recflux_27 + pm_2*recflux_28 + pm_3*recflux_29 + pm_1*recflux_30 + pm_2*recflux_31
    g_27 <- pm_4*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_5*recflux_4 + pm_4*recflux_5 + pm_4*recflux_6 + pm_3*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_4*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_2*recflux_17 + pm_2*recflux_18 + pm_1*recflux_19 + pm_4*recflux_20 + pm_3*recflux_21 + pm_3*recflux_22 + pm_2*recflux_23 + pm_2*recflux_24 + pm_1*recflux_25 + pm_1*recflux_26 + pm_0*recflux_27 + pm_3*recflux_28 + pm_2*recflux_29 + pm_2*recflux_30 + pm_1*recflux_31
    g_28 <- pm_3*recflux_0 + pm_4*recflux_1 + pm_4*recflux_2 + pm_5*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_4*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_4*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15 + pm_2*recflux_16 + pm_3*recflux_17 + pm_3*recflux_18 + pm_4*recflux_19 + pm_1*recflux_20 + pm_2*recflux_21 + pm_2*recflux_22 + pm_3*recflux_23 + pm_1*recflux_24 + pm_2*recflux_25 + pm_2*recflux_26 + pm_3*recflux_27 + pm_0*recflux_28 + pm_1*recflux_29 + pm_1*recflux_30 + pm_2*recflux_31
    g_29 <- pm_4*recflux_0 + pm_3*recflux_1 + pm_5*recflux_2 + pm_4*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_4*recflux_6 + pm_3*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_4*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_2*recflux_17 + pm_4*recflux_18 + pm_3*recflux_19 + pm_2*recflux_20 + pm_1*recflux_21 + pm_3*recflux_22 + pm_2*recflux_23 + pm_2*recflux_24 + pm_1*recflux_25 + pm_3*recflux_26 + pm_2*recflux_27 + pm_1*recflux_28 + pm_0*recflux_29 + pm_2*recflux_30 + pm_1*recflux_31
    g_30 <- pm_4*recflux_0 + pm_5*recflux_1 + pm_3*recflux_2 + pm_4*recflux_3 + pm_3*recflux_4 + pm_4*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_3*recflux_8 + pm_4*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15 + pm_3*recflux_16 + pm_4*recflux_17 + pm_2*recflux_18 + pm_3*recflux_19 + pm_2*recflux_20 + pm_3*recflux_21 + pm_1*recflux_22 + pm_2*recflux_23 + pm_2*recflux_24 + pm_3*recflux_25 + pm_1*recflux_26 + pm_2*recflux_27 + pm_1*recflux_28 + pm_2*recflux_29 + pm_0*recflux_30 + pm_1*recflux_31
    g_31 <- pm_5*recflux_0 + pm_4*recflux_1 + pm_4*recflux_2 + pm_3*recflux_3 + pm_4*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_4*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15 + pm_4*recflux_16 + pm_3*recflux_17 + pm_3*recflux_18 + pm_2*recflux_19 + pm_3*recflux_20 + pm_2*recflux_21 + pm_2*recflux_22 + pm_1*recflux_23 + pm_3*recflux_24 + pm_2*recflux_25 + pm_2*recflux_26 + pm_1*recflux_27 + pm_2*recflux_28 + pm_1*recflux_29 + pm_1*recflux_30 + pm_0*recflux_31

    # ---- within-passage clock (kpass = passage counter, moved only by replace()) ----
    tau <- t - (kpass - 1) * t_passage

    # ---- uninfected target cells (proliferate; infected by all virions) ----
    d/dt(target) <- (kprolif_target - kdeath_target) * target - kinfect * target * Vtot

    # ---- singly infected cells T_i (production gated by emergence latch rw_i<-0.5) ----
    d/dt(ti_0) <- (rw_0 < -0.5) * kinfect * target * g_0 - kdeath_infected * ti_0 - kinfect_super * ti_0 * Vtot
    d/dt(ti_1) <- (rw_1 < -0.5) * kinfect * target * g_1 - kdeath_infected * ti_1 - kinfect_super * ti_1 * Vtot
    d/dt(ti_2) <- (rw_2 < -0.5) * kinfect * target * g_2 - kdeath_infected * ti_2 - kinfect_super * ti_2 * Vtot
    d/dt(ti_3) <- (rw_3 < -0.5) * kinfect * target * g_3 - kdeath_infected * ti_3 - kinfect_super * ti_3 * Vtot
    d/dt(ti_4) <- (rw_4 < -0.5) * kinfect * target * g_4 - kdeath_infected * ti_4 - kinfect_super * ti_4 * Vtot
    d/dt(ti_5) <- (rw_5 < -0.5) * kinfect * target * g_5 - kdeath_infected * ti_5 - kinfect_super * ti_5 * Vtot
    d/dt(ti_6) <- (rw_6 < -0.5) * kinfect * target * g_6 - kdeath_infected * ti_6 - kinfect_super * ti_6 * Vtot
    d/dt(ti_7) <- (rw_7 < -0.5) * kinfect * target * g_7 - kdeath_infected * ti_7 - kinfect_super * ti_7 * Vtot
    d/dt(ti_8) <- (rw_8 < -0.5) * kinfect * target * g_8 - kdeath_infected * ti_8 - kinfect_super * ti_8 * Vtot
    d/dt(ti_9) <- (rw_9 < -0.5) * kinfect * target * g_9 - kdeath_infected * ti_9 - kinfect_super * ti_9 * Vtot
    d/dt(ti_10) <- (rw_10 < -0.5) * kinfect * target * g_10 - kdeath_infected * ti_10 - kinfect_super * ti_10 * Vtot
    d/dt(ti_11) <- (rw_11 < -0.5) * kinfect * target * g_11 - kdeath_infected * ti_11 - kinfect_super * ti_11 * Vtot
    d/dt(ti_12) <- (rw_12 < -0.5) * kinfect * target * g_12 - kdeath_infected * ti_12 - kinfect_super * ti_12 * Vtot
    d/dt(ti_13) <- (rw_13 < -0.5) * kinfect * target * g_13 - kdeath_infected * ti_13 - kinfect_super * ti_13 * Vtot
    d/dt(ti_14) <- (rw_14 < -0.5) * kinfect * target * g_14 - kdeath_infected * ti_14 - kinfect_super * ti_14 * Vtot
    d/dt(ti_15) <- (rw_15 < -0.5) * kinfect * target * g_15 - kdeath_infected * ti_15 - kinfect_super * ti_15 * Vtot
    d/dt(ti_16) <- (rw_16 < -0.5) * kinfect * target * g_16 - kdeath_infected * ti_16 - kinfect_super * ti_16 * Vtot
    d/dt(ti_17) <- (rw_17 < -0.5) * kinfect * target * g_17 - kdeath_infected * ti_17 - kinfect_super * ti_17 * Vtot
    d/dt(ti_18) <- (rw_18 < -0.5) * kinfect * target * g_18 - kdeath_infected * ti_18 - kinfect_super * ti_18 * Vtot
    d/dt(ti_19) <- (rw_19 < -0.5) * kinfect * target * g_19 - kdeath_infected * ti_19 - kinfect_super * ti_19 * Vtot
    d/dt(ti_20) <- (rw_20 < -0.5) * kinfect * target * g_20 - kdeath_infected * ti_20 - kinfect_super * ti_20 * Vtot
    d/dt(ti_21) <- (rw_21 < -0.5) * kinfect * target * g_21 - kdeath_infected * ti_21 - kinfect_super * ti_21 * Vtot
    d/dt(ti_22) <- (rw_22 < -0.5) * kinfect * target * g_22 - kdeath_infected * ti_22 - kinfect_super * ti_22 * Vtot
    d/dt(ti_23) <- (rw_23 < -0.5) * kinfect * target * g_23 - kdeath_infected * ti_23 - kinfect_super * ti_23 * Vtot
    d/dt(ti_24) <- (rw_24 < -0.5) * kinfect * target * g_24 - kdeath_infected * ti_24 - kinfect_super * ti_24 * Vtot
    d/dt(ti_25) <- (rw_25 < -0.5) * kinfect * target * g_25 - kdeath_infected * ti_25 - kinfect_super * ti_25 * Vtot
    d/dt(ti_26) <- (rw_26 < -0.5) * kinfect * target * g_26 - kdeath_infected * ti_26 - kinfect_super * ti_26 * Vtot
    d/dt(ti_27) <- (rw_27 < -0.5) * kinfect * target * g_27 - kdeath_infected * ti_27 - kinfect_super * ti_27 * Vtot
    d/dt(ti_28) <- (rw_28 < -0.5) * kinfect * target * g_28 - kdeath_infected * ti_28 - kinfect_super * ti_28 * Vtot
    d/dt(ti_29) <- (rw_29 < -0.5) * kinfect * target * g_29 - kdeath_infected * ti_29 - kinfect_super * ti_29 * Vtot
    d/dt(ti_30) <- (rw_30 < -0.5) * kinfect * target * g_30 - kdeath_infected * ti_30 - kinfect_super * ti_30 * Vtot
    d/dt(ti_31) <- (rw_31 < -0.5) * kinfect * target * g_31 - kdeath_infected * ti_31 - kinfect_super * ti_31 * Vtot

    # ---- doubly infected cells T_ij (i<=j; homozygous when i==j) ----
    d/dt(tij_0_0) <- (rw_0_0 < -0.5) * (kinfect_super * ti_0 * g_0) - kdeath_infected * tij_0_0
    d/dt(tij_0_1) <- (rw_0_1 < -0.5) * (kinfect_super * (ti_0 * g_1 + ti_1 * g_0)) - kdeath_infected * tij_0_1
    d/dt(tij_0_2) <- (rw_0_2 < -0.5) * (kinfect_super * (ti_0 * g_2 + ti_2 * g_0)) - kdeath_infected * tij_0_2
    d/dt(tij_0_3) <- (rw_0_3 < -0.5) * (kinfect_super * (ti_0 * g_3 + ti_3 * g_0)) - kdeath_infected * tij_0_3
    d/dt(tij_0_4) <- (rw_0_4 < -0.5) * (kinfect_super * (ti_0 * g_4 + ti_4 * g_0)) - kdeath_infected * tij_0_4
    d/dt(tij_0_5) <- (rw_0_5 < -0.5) * (kinfect_super * (ti_0 * g_5 + ti_5 * g_0)) - kdeath_infected * tij_0_5
    d/dt(tij_0_6) <- (rw_0_6 < -0.5) * (kinfect_super * (ti_0 * g_6 + ti_6 * g_0)) - kdeath_infected * tij_0_6
    d/dt(tij_0_7) <- (rw_0_7 < -0.5) * (kinfect_super * (ti_0 * g_7 + ti_7 * g_0)) - kdeath_infected * tij_0_7
    d/dt(tij_0_8) <- (rw_0_8 < -0.5) * (kinfect_super * (ti_0 * g_8 + ti_8 * g_0)) - kdeath_infected * tij_0_8
    d/dt(tij_0_9) <- (rw_0_9 < -0.5) * (kinfect_super * (ti_0 * g_9 + ti_9 * g_0)) - kdeath_infected * tij_0_9
    d/dt(tij_0_10) <- (rw_0_10 < -0.5) * (kinfect_super * (ti_0 * g_10 + ti_10 * g_0)) - kdeath_infected * tij_0_10
    d/dt(tij_0_11) <- (rw_0_11 < -0.5) * (kinfect_super * (ti_0 * g_11 + ti_11 * g_0)) - kdeath_infected * tij_0_11
    d/dt(tij_0_12) <- (rw_0_12 < -0.5) * (kinfect_super * (ti_0 * g_12 + ti_12 * g_0)) - kdeath_infected * tij_0_12
    d/dt(tij_0_13) <- (rw_0_13 < -0.5) * (kinfect_super * (ti_0 * g_13 + ti_13 * g_0)) - kdeath_infected * tij_0_13
    d/dt(tij_0_14) <- (rw_0_14 < -0.5) * (kinfect_super * (ti_0 * g_14 + ti_14 * g_0)) - kdeath_infected * tij_0_14
    d/dt(tij_0_15) <- (rw_0_15 < -0.5) * (kinfect_super * (ti_0 * g_15 + ti_15 * g_0)) - kdeath_infected * tij_0_15
    d/dt(tij_0_16) <- (rw_0_16 < -0.5) * (kinfect_super * (ti_0 * g_16 + ti_16 * g_0)) - kdeath_infected * tij_0_16
    d/dt(tij_0_17) <- (rw_0_17 < -0.5) * (kinfect_super * (ti_0 * g_17 + ti_17 * g_0)) - kdeath_infected * tij_0_17
    d/dt(tij_0_18) <- (rw_0_18 < -0.5) * (kinfect_super * (ti_0 * g_18 + ti_18 * g_0)) - kdeath_infected * tij_0_18
    d/dt(tij_0_19) <- (rw_0_19 < -0.5) * (kinfect_super * (ti_0 * g_19 + ti_19 * g_0)) - kdeath_infected * tij_0_19
    d/dt(tij_0_20) <- (rw_0_20 < -0.5) * (kinfect_super * (ti_0 * g_20 + ti_20 * g_0)) - kdeath_infected * tij_0_20
    d/dt(tij_0_21) <- (rw_0_21 < -0.5) * (kinfect_super * (ti_0 * g_21 + ti_21 * g_0)) - kdeath_infected * tij_0_21
    d/dt(tij_0_22) <- (rw_0_22 < -0.5) * (kinfect_super * (ti_0 * g_22 + ti_22 * g_0)) - kdeath_infected * tij_0_22
    d/dt(tij_0_23) <- (rw_0_23 < -0.5) * (kinfect_super * (ti_0 * g_23 + ti_23 * g_0)) - kdeath_infected * tij_0_23
    d/dt(tij_0_24) <- (rw_0_24 < -0.5) * (kinfect_super * (ti_0 * g_24 + ti_24 * g_0)) - kdeath_infected * tij_0_24
    d/dt(tij_0_25) <- (rw_0_25 < -0.5) * (kinfect_super * (ti_0 * g_25 + ti_25 * g_0)) - kdeath_infected * tij_0_25
    d/dt(tij_0_26) <- (rw_0_26 < -0.5) * (kinfect_super * (ti_0 * g_26 + ti_26 * g_0)) - kdeath_infected * tij_0_26
    d/dt(tij_0_27) <- (rw_0_27 < -0.5) * (kinfect_super * (ti_0 * g_27 + ti_27 * g_0)) - kdeath_infected * tij_0_27
    d/dt(tij_0_28) <- (rw_0_28 < -0.5) * (kinfect_super * (ti_0 * g_28 + ti_28 * g_0)) - kdeath_infected * tij_0_28
    d/dt(tij_0_29) <- (rw_0_29 < -0.5) * (kinfect_super * (ti_0 * g_29 + ti_29 * g_0)) - kdeath_infected * tij_0_29
    d/dt(tij_0_30) <- (rw_0_30 < -0.5) * (kinfect_super * (ti_0 * g_30 + ti_30 * g_0)) - kdeath_infected * tij_0_30
    d/dt(tij_0_31) <- (rw_0_31 < -0.5) * (kinfect_super * (ti_0 * g_31 + ti_31 * g_0)) - kdeath_infected * tij_0_31
    d/dt(tij_1_1) <- (rw_1_1 < -0.5) * (kinfect_super * ti_1 * g_1) - kdeath_infected * tij_1_1
    d/dt(tij_1_2) <- (rw_1_2 < -0.5) * (kinfect_super * (ti_1 * g_2 + ti_2 * g_1)) - kdeath_infected * tij_1_2
    d/dt(tij_1_3) <- (rw_1_3 < -0.5) * (kinfect_super * (ti_1 * g_3 + ti_3 * g_1)) - kdeath_infected * tij_1_3
    d/dt(tij_1_4) <- (rw_1_4 < -0.5) * (kinfect_super * (ti_1 * g_4 + ti_4 * g_1)) - kdeath_infected * tij_1_4
    d/dt(tij_1_5) <- (rw_1_5 < -0.5) * (kinfect_super * (ti_1 * g_5 + ti_5 * g_1)) - kdeath_infected * tij_1_5
    d/dt(tij_1_6) <- (rw_1_6 < -0.5) * (kinfect_super * (ti_1 * g_6 + ti_6 * g_1)) - kdeath_infected * tij_1_6
    d/dt(tij_1_7) <- (rw_1_7 < -0.5) * (kinfect_super * (ti_1 * g_7 + ti_7 * g_1)) - kdeath_infected * tij_1_7
    d/dt(tij_1_8) <- (rw_1_8 < -0.5) * (kinfect_super * (ti_1 * g_8 + ti_8 * g_1)) - kdeath_infected * tij_1_8
    d/dt(tij_1_9) <- (rw_1_9 < -0.5) * (kinfect_super * (ti_1 * g_9 + ti_9 * g_1)) - kdeath_infected * tij_1_9
    d/dt(tij_1_10) <- (rw_1_10 < -0.5) * (kinfect_super * (ti_1 * g_10 + ti_10 * g_1)) - kdeath_infected * tij_1_10
    d/dt(tij_1_11) <- (rw_1_11 < -0.5) * (kinfect_super * (ti_1 * g_11 + ti_11 * g_1)) - kdeath_infected * tij_1_11
    d/dt(tij_1_12) <- (rw_1_12 < -0.5) * (kinfect_super * (ti_1 * g_12 + ti_12 * g_1)) - kdeath_infected * tij_1_12
    d/dt(tij_1_13) <- (rw_1_13 < -0.5) * (kinfect_super * (ti_1 * g_13 + ti_13 * g_1)) - kdeath_infected * tij_1_13
    d/dt(tij_1_14) <- (rw_1_14 < -0.5) * (kinfect_super * (ti_1 * g_14 + ti_14 * g_1)) - kdeath_infected * tij_1_14
    d/dt(tij_1_15) <- (rw_1_15 < -0.5) * (kinfect_super * (ti_1 * g_15 + ti_15 * g_1)) - kdeath_infected * tij_1_15
    d/dt(tij_1_16) <- (rw_1_16 < -0.5) * (kinfect_super * (ti_1 * g_16 + ti_16 * g_1)) - kdeath_infected * tij_1_16
    d/dt(tij_1_17) <- (rw_1_17 < -0.5) * (kinfect_super * (ti_1 * g_17 + ti_17 * g_1)) - kdeath_infected * tij_1_17
    d/dt(tij_1_18) <- (rw_1_18 < -0.5) * (kinfect_super * (ti_1 * g_18 + ti_18 * g_1)) - kdeath_infected * tij_1_18
    d/dt(tij_1_19) <- (rw_1_19 < -0.5) * (kinfect_super * (ti_1 * g_19 + ti_19 * g_1)) - kdeath_infected * tij_1_19
    d/dt(tij_1_20) <- (rw_1_20 < -0.5) * (kinfect_super * (ti_1 * g_20 + ti_20 * g_1)) - kdeath_infected * tij_1_20
    d/dt(tij_1_21) <- (rw_1_21 < -0.5) * (kinfect_super * (ti_1 * g_21 + ti_21 * g_1)) - kdeath_infected * tij_1_21
    d/dt(tij_1_22) <- (rw_1_22 < -0.5) * (kinfect_super * (ti_1 * g_22 + ti_22 * g_1)) - kdeath_infected * tij_1_22
    d/dt(tij_1_23) <- (rw_1_23 < -0.5) * (kinfect_super * (ti_1 * g_23 + ti_23 * g_1)) - kdeath_infected * tij_1_23
    d/dt(tij_1_24) <- (rw_1_24 < -0.5) * (kinfect_super * (ti_1 * g_24 + ti_24 * g_1)) - kdeath_infected * tij_1_24
    d/dt(tij_1_25) <- (rw_1_25 < -0.5) * (kinfect_super * (ti_1 * g_25 + ti_25 * g_1)) - kdeath_infected * tij_1_25
    d/dt(tij_1_26) <- (rw_1_26 < -0.5) * (kinfect_super * (ti_1 * g_26 + ti_26 * g_1)) - kdeath_infected * tij_1_26
    d/dt(tij_1_27) <- (rw_1_27 < -0.5) * (kinfect_super * (ti_1 * g_27 + ti_27 * g_1)) - kdeath_infected * tij_1_27
    d/dt(tij_1_28) <- (rw_1_28 < -0.5) * (kinfect_super * (ti_1 * g_28 + ti_28 * g_1)) - kdeath_infected * tij_1_28
    d/dt(tij_1_29) <- (rw_1_29 < -0.5) * (kinfect_super * (ti_1 * g_29 + ti_29 * g_1)) - kdeath_infected * tij_1_29
    d/dt(tij_1_30) <- (rw_1_30 < -0.5) * (kinfect_super * (ti_1 * g_30 + ti_30 * g_1)) - kdeath_infected * tij_1_30
    d/dt(tij_1_31) <- (rw_1_31 < -0.5) * (kinfect_super * (ti_1 * g_31 + ti_31 * g_1)) - kdeath_infected * tij_1_31
    d/dt(tij_2_2) <- (rw_2_2 < -0.5) * (kinfect_super * ti_2 * g_2) - kdeath_infected * tij_2_2
    d/dt(tij_2_3) <- (rw_2_3 < -0.5) * (kinfect_super * (ti_2 * g_3 + ti_3 * g_2)) - kdeath_infected * tij_2_3
    d/dt(tij_2_4) <- (rw_2_4 < -0.5) * (kinfect_super * (ti_2 * g_4 + ti_4 * g_2)) - kdeath_infected * tij_2_4
    d/dt(tij_2_5) <- (rw_2_5 < -0.5) * (kinfect_super * (ti_2 * g_5 + ti_5 * g_2)) - kdeath_infected * tij_2_5
    d/dt(tij_2_6) <- (rw_2_6 < -0.5) * (kinfect_super * (ti_2 * g_6 + ti_6 * g_2)) - kdeath_infected * tij_2_6
    d/dt(tij_2_7) <- (rw_2_7 < -0.5) * (kinfect_super * (ti_2 * g_7 + ti_7 * g_2)) - kdeath_infected * tij_2_7
    d/dt(tij_2_8) <- (rw_2_8 < -0.5) * (kinfect_super * (ti_2 * g_8 + ti_8 * g_2)) - kdeath_infected * tij_2_8
    d/dt(tij_2_9) <- (rw_2_9 < -0.5) * (kinfect_super * (ti_2 * g_9 + ti_9 * g_2)) - kdeath_infected * tij_2_9
    d/dt(tij_2_10) <- (rw_2_10 < -0.5) * (kinfect_super * (ti_2 * g_10 + ti_10 * g_2)) - kdeath_infected * tij_2_10
    d/dt(tij_2_11) <- (rw_2_11 < -0.5) * (kinfect_super * (ti_2 * g_11 + ti_11 * g_2)) - kdeath_infected * tij_2_11
    d/dt(tij_2_12) <- (rw_2_12 < -0.5) * (kinfect_super * (ti_2 * g_12 + ti_12 * g_2)) - kdeath_infected * tij_2_12
    d/dt(tij_2_13) <- (rw_2_13 < -0.5) * (kinfect_super * (ti_2 * g_13 + ti_13 * g_2)) - kdeath_infected * tij_2_13
    d/dt(tij_2_14) <- (rw_2_14 < -0.5) * (kinfect_super * (ti_2 * g_14 + ti_14 * g_2)) - kdeath_infected * tij_2_14
    d/dt(tij_2_15) <- (rw_2_15 < -0.5) * (kinfect_super * (ti_2 * g_15 + ti_15 * g_2)) - kdeath_infected * tij_2_15
    d/dt(tij_2_16) <- (rw_2_16 < -0.5) * (kinfect_super * (ti_2 * g_16 + ti_16 * g_2)) - kdeath_infected * tij_2_16
    d/dt(tij_2_17) <- (rw_2_17 < -0.5) * (kinfect_super * (ti_2 * g_17 + ti_17 * g_2)) - kdeath_infected * tij_2_17
    d/dt(tij_2_18) <- (rw_2_18 < -0.5) * (kinfect_super * (ti_2 * g_18 + ti_18 * g_2)) - kdeath_infected * tij_2_18
    d/dt(tij_2_19) <- (rw_2_19 < -0.5) * (kinfect_super * (ti_2 * g_19 + ti_19 * g_2)) - kdeath_infected * tij_2_19
    d/dt(tij_2_20) <- (rw_2_20 < -0.5) * (kinfect_super * (ti_2 * g_20 + ti_20 * g_2)) - kdeath_infected * tij_2_20
    d/dt(tij_2_21) <- (rw_2_21 < -0.5) * (kinfect_super * (ti_2 * g_21 + ti_21 * g_2)) - kdeath_infected * tij_2_21
    d/dt(tij_2_22) <- (rw_2_22 < -0.5) * (kinfect_super * (ti_2 * g_22 + ti_22 * g_2)) - kdeath_infected * tij_2_22
    d/dt(tij_2_23) <- (rw_2_23 < -0.5) * (kinfect_super * (ti_2 * g_23 + ti_23 * g_2)) - kdeath_infected * tij_2_23
    d/dt(tij_2_24) <- (rw_2_24 < -0.5) * (kinfect_super * (ti_2 * g_24 + ti_24 * g_2)) - kdeath_infected * tij_2_24
    d/dt(tij_2_25) <- (rw_2_25 < -0.5) * (kinfect_super * (ti_2 * g_25 + ti_25 * g_2)) - kdeath_infected * tij_2_25
    d/dt(tij_2_26) <- (rw_2_26 < -0.5) * (kinfect_super * (ti_2 * g_26 + ti_26 * g_2)) - kdeath_infected * tij_2_26
    d/dt(tij_2_27) <- (rw_2_27 < -0.5) * (kinfect_super * (ti_2 * g_27 + ti_27 * g_2)) - kdeath_infected * tij_2_27
    d/dt(tij_2_28) <- (rw_2_28 < -0.5) * (kinfect_super * (ti_2 * g_28 + ti_28 * g_2)) - kdeath_infected * tij_2_28
    d/dt(tij_2_29) <- (rw_2_29 < -0.5) * (kinfect_super * (ti_2 * g_29 + ti_29 * g_2)) - kdeath_infected * tij_2_29
    d/dt(tij_2_30) <- (rw_2_30 < -0.5) * (kinfect_super * (ti_2 * g_30 + ti_30 * g_2)) - kdeath_infected * tij_2_30
    d/dt(tij_2_31) <- (rw_2_31 < -0.5) * (kinfect_super * (ti_2 * g_31 + ti_31 * g_2)) - kdeath_infected * tij_2_31
    d/dt(tij_3_3) <- (rw_3_3 < -0.5) * (kinfect_super * ti_3 * g_3) - kdeath_infected * tij_3_3
    d/dt(tij_3_4) <- (rw_3_4 < -0.5) * (kinfect_super * (ti_3 * g_4 + ti_4 * g_3)) - kdeath_infected * tij_3_4
    d/dt(tij_3_5) <- (rw_3_5 < -0.5) * (kinfect_super * (ti_3 * g_5 + ti_5 * g_3)) - kdeath_infected * tij_3_5
    d/dt(tij_3_6) <- (rw_3_6 < -0.5) * (kinfect_super * (ti_3 * g_6 + ti_6 * g_3)) - kdeath_infected * tij_3_6
    d/dt(tij_3_7) <- (rw_3_7 < -0.5) * (kinfect_super * (ti_3 * g_7 + ti_7 * g_3)) - kdeath_infected * tij_3_7
    d/dt(tij_3_8) <- (rw_3_8 < -0.5) * (kinfect_super * (ti_3 * g_8 + ti_8 * g_3)) - kdeath_infected * tij_3_8
    d/dt(tij_3_9) <- (rw_3_9 < -0.5) * (kinfect_super * (ti_3 * g_9 + ti_9 * g_3)) - kdeath_infected * tij_3_9
    d/dt(tij_3_10) <- (rw_3_10 < -0.5) * (kinfect_super * (ti_3 * g_10 + ti_10 * g_3)) - kdeath_infected * tij_3_10
    d/dt(tij_3_11) <- (rw_3_11 < -0.5) * (kinfect_super * (ti_3 * g_11 + ti_11 * g_3)) - kdeath_infected * tij_3_11
    d/dt(tij_3_12) <- (rw_3_12 < -0.5) * (kinfect_super * (ti_3 * g_12 + ti_12 * g_3)) - kdeath_infected * tij_3_12
    d/dt(tij_3_13) <- (rw_3_13 < -0.5) * (kinfect_super * (ti_3 * g_13 + ti_13 * g_3)) - kdeath_infected * tij_3_13
    d/dt(tij_3_14) <- (rw_3_14 < -0.5) * (kinfect_super * (ti_3 * g_14 + ti_14 * g_3)) - kdeath_infected * tij_3_14
    d/dt(tij_3_15) <- (rw_3_15 < -0.5) * (kinfect_super * (ti_3 * g_15 + ti_15 * g_3)) - kdeath_infected * tij_3_15
    d/dt(tij_3_16) <- (rw_3_16 < -0.5) * (kinfect_super * (ti_3 * g_16 + ti_16 * g_3)) - kdeath_infected * tij_3_16
    d/dt(tij_3_17) <- (rw_3_17 < -0.5) * (kinfect_super * (ti_3 * g_17 + ti_17 * g_3)) - kdeath_infected * tij_3_17
    d/dt(tij_3_18) <- (rw_3_18 < -0.5) * (kinfect_super * (ti_3 * g_18 + ti_18 * g_3)) - kdeath_infected * tij_3_18
    d/dt(tij_3_19) <- (rw_3_19 < -0.5) * (kinfect_super * (ti_3 * g_19 + ti_19 * g_3)) - kdeath_infected * tij_3_19
    d/dt(tij_3_20) <- (rw_3_20 < -0.5) * (kinfect_super * (ti_3 * g_20 + ti_20 * g_3)) - kdeath_infected * tij_3_20
    d/dt(tij_3_21) <- (rw_3_21 < -0.5) * (kinfect_super * (ti_3 * g_21 + ti_21 * g_3)) - kdeath_infected * tij_3_21
    d/dt(tij_3_22) <- (rw_3_22 < -0.5) * (kinfect_super * (ti_3 * g_22 + ti_22 * g_3)) - kdeath_infected * tij_3_22
    d/dt(tij_3_23) <- (rw_3_23 < -0.5) * (kinfect_super * (ti_3 * g_23 + ti_23 * g_3)) - kdeath_infected * tij_3_23
    d/dt(tij_3_24) <- (rw_3_24 < -0.5) * (kinfect_super * (ti_3 * g_24 + ti_24 * g_3)) - kdeath_infected * tij_3_24
    d/dt(tij_3_25) <- (rw_3_25 < -0.5) * (kinfect_super * (ti_3 * g_25 + ti_25 * g_3)) - kdeath_infected * tij_3_25
    d/dt(tij_3_26) <- (rw_3_26 < -0.5) * (kinfect_super * (ti_3 * g_26 + ti_26 * g_3)) - kdeath_infected * tij_3_26
    d/dt(tij_3_27) <- (rw_3_27 < -0.5) * (kinfect_super * (ti_3 * g_27 + ti_27 * g_3)) - kdeath_infected * tij_3_27
    d/dt(tij_3_28) <- (rw_3_28 < -0.5) * (kinfect_super * (ti_3 * g_28 + ti_28 * g_3)) - kdeath_infected * tij_3_28
    d/dt(tij_3_29) <- (rw_3_29 < -0.5) * (kinfect_super * (ti_3 * g_29 + ti_29 * g_3)) - kdeath_infected * tij_3_29
    d/dt(tij_3_30) <- (rw_3_30 < -0.5) * (kinfect_super * (ti_3 * g_30 + ti_30 * g_3)) - kdeath_infected * tij_3_30
    d/dt(tij_3_31) <- (rw_3_31 < -0.5) * (kinfect_super * (ti_3 * g_31 + ti_31 * g_3)) - kdeath_infected * tij_3_31
    d/dt(tij_4_4) <- (rw_4_4 < -0.5) * (kinfect_super * ti_4 * g_4) - kdeath_infected * tij_4_4
    d/dt(tij_4_5) <- (rw_4_5 < -0.5) * (kinfect_super * (ti_4 * g_5 + ti_5 * g_4)) - kdeath_infected * tij_4_5
    d/dt(tij_4_6) <- (rw_4_6 < -0.5) * (kinfect_super * (ti_4 * g_6 + ti_6 * g_4)) - kdeath_infected * tij_4_6
    d/dt(tij_4_7) <- (rw_4_7 < -0.5) * (kinfect_super * (ti_4 * g_7 + ti_7 * g_4)) - kdeath_infected * tij_4_7
    d/dt(tij_4_8) <- (rw_4_8 < -0.5) * (kinfect_super * (ti_4 * g_8 + ti_8 * g_4)) - kdeath_infected * tij_4_8
    d/dt(tij_4_9) <- (rw_4_9 < -0.5) * (kinfect_super * (ti_4 * g_9 + ti_9 * g_4)) - kdeath_infected * tij_4_9
    d/dt(tij_4_10) <- (rw_4_10 < -0.5) * (kinfect_super * (ti_4 * g_10 + ti_10 * g_4)) - kdeath_infected * tij_4_10
    d/dt(tij_4_11) <- (rw_4_11 < -0.5) * (kinfect_super * (ti_4 * g_11 + ti_11 * g_4)) - kdeath_infected * tij_4_11
    d/dt(tij_4_12) <- (rw_4_12 < -0.5) * (kinfect_super * (ti_4 * g_12 + ti_12 * g_4)) - kdeath_infected * tij_4_12
    d/dt(tij_4_13) <- (rw_4_13 < -0.5) * (kinfect_super * (ti_4 * g_13 + ti_13 * g_4)) - kdeath_infected * tij_4_13
    d/dt(tij_4_14) <- (rw_4_14 < -0.5) * (kinfect_super * (ti_4 * g_14 + ti_14 * g_4)) - kdeath_infected * tij_4_14
    d/dt(tij_4_15) <- (rw_4_15 < -0.5) * (kinfect_super * (ti_4 * g_15 + ti_15 * g_4)) - kdeath_infected * tij_4_15
    d/dt(tij_4_16) <- (rw_4_16 < -0.5) * (kinfect_super * (ti_4 * g_16 + ti_16 * g_4)) - kdeath_infected * tij_4_16
    d/dt(tij_4_17) <- (rw_4_17 < -0.5) * (kinfect_super * (ti_4 * g_17 + ti_17 * g_4)) - kdeath_infected * tij_4_17
    d/dt(tij_4_18) <- (rw_4_18 < -0.5) * (kinfect_super * (ti_4 * g_18 + ti_18 * g_4)) - kdeath_infected * tij_4_18
    d/dt(tij_4_19) <- (rw_4_19 < -0.5) * (kinfect_super * (ti_4 * g_19 + ti_19 * g_4)) - kdeath_infected * tij_4_19
    d/dt(tij_4_20) <- (rw_4_20 < -0.5) * (kinfect_super * (ti_4 * g_20 + ti_20 * g_4)) - kdeath_infected * tij_4_20
    d/dt(tij_4_21) <- (rw_4_21 < -0.5) * (kinfect_super * (ti_4 * g_21 + ti_21 * g_4)) - kdeath_infected * tij_4_21
    d/dt(tij_4_22) <- (rw_4_22 < -0.5) * (kinfect_super * (ti_4 * g_22 + ti_22 * g_4)) - kdeath_infected * tij_4_22
    d/dt(tij_4_23) <- (rw_4_23 < -0.5) * (kinfect_super * (ti_4 * g_23 + ti_23 * g_4)) - kdeath_infected * tij_4_23
    d/dt(tij_4_24) <- (rw_4_24 < -0.5) * (kinfect_super * (ti_4 * g_24 + ti_24 * g_4)) - kdeath_infected * tij_4_24
    d/dt(tij_4_25) <- (rw_4_25 < -0.5) * (kinfect_super * (ti_4 * g_25 + ti_25 * g_4)) - kdeath_infected * tij_4_25
    d/dt(tij_4_26) <- (rw_4_26 < -0.5) * (kinfect_super * (ti_4 * g_26 + ti_26 * g_4)) - kdeath_infected * tij_4_26
    d/dt(tij_4_27) <- (rw_4_27 < -0.5) * (kinfect_super * (ti_4 * g_27 + ti_27 * g_4)) - kdeath_infected * tij_4_27
    d/dt(tij_4_28) <- (rw_4_28 < -0.5) * (kinfect_super * (ti_4 * g_28 + ti_28 * g_4)) - kdeath_infected * tij_4_28
    d/dt(tij_4_29) <- (rw_4_29 < -0.5) * (kinfect_super * (ti_4 * g_29 + ti_29 * g_4)) - kdeath_infected * tij_4_29
    d/dt(tij_4_30) <- (rw_4_30 < -0.5) * (kinfect_super * (ti_4 * g_30 + ti_30 * g_4)) - kdeath_infected * tij_4_30
    d/dt(tij_4_31) <- (rw_4_31 < -0.5) * (kinfect_super * (ti_4 * g_31 + ti_31 * g_4)) - kdeath_infected * tij_4_31
    d/dt(tij_5_5) <- (rw_5_5 < -0.5) * (kinfect_super * ti_5 * g_5) - kdeath_infected * tij_5_5
    d/dt(tij_5_6) <- (rw_5_6 < -0.5) * (kinfect_super * (ti_5 * g_6 + ti_6 * g_5)) - kdeath_infected * tij_5_6
    d/dt(tij_5_7) <- (rw_5_7 < -0.5) * (kinfect_super * (ti_5 * g_7 + ti_7 * g_5)) - kdeath_infected * tij_5_7
    d/dt(tij_5_8) <- (rw_5_8 < -0.5) * (kinfect_super * (ti_5 * g_8 + ti_8 * g_5)) - kdeath_infected * tij_5_8
    d/dt(tij_5_9) <- (rw_5_9 < -0.5) * (kinfect_super * (ti_5 * g_9 + ti_9 * g_5)) - kdeath_infected * tij_5_9
    d/dt(tij_5_10) <- (rw_5_10 < -0.5) * (kinfect_super * (ti_5 * g_10 + ti_10 * g_5)) - kdeath_infected * tij_5_10
    d/dt(tij_5_11) <- (rw_5_11 < -0.5) * (kinfect_super * (ti_5 * g_11 + ti_11 * g_5)) - kdeath_infected * tij_5_11
    d/dt(tij_5_12) <- (rw_5_12 < -0.5) * (kinfect_super * (ti_5 * g_12 + ti_12 * g_5)) - kdeath_infected * tij_5_12
    d/dt(tij_5_13) <- (rw_5_13 < -0.5) * (kinfect_super * (ti_5 * g_13 + ti_13 * g_5)) - kdeath_infected * tij_5_13
    d/dt(tij_5_14) <- (rw_5_14 < -0.5) * (kinfect_super * (ti_5 * g_14 + ti_14 * g_5)) - kdeath_infected * tij_5_14
    d/dt(tij_5_15) <- (rw_5_15 < -0.5) * (kinfect_super * (ti_5 * g_15 + ti_15 * g_5)) - kdeath_infected * tij_5_15
    d/dt(tij_5_16) <- (rw_5_16 < -0.5) * (kinfect_super * (ti_5 * g_16 + ti_16 * g_5)) - kdeath_infected * tij_5_16
    d/dt(tij_5_17) <- (rw_5_17 < -0.5) * (kinfect_super * (ti_5 * g_17 + ti_17 * g_5)) - kdeath_infected * tij_5_17
    d/dt(tij_5_18) <- (rw_5_18 < -0.5) * (kinfect_super * (ti_5 * g_18 + ti_18 * g_5)) - kdeath_infected * tij_5_18
    d/dt(tij_5_19) <- (rw_5_19 < -0.5) * (kinfect_super * (ti_5 * g_19 + ti_19 * g_5)) - kdeath_infected * tij_5_19
    d/dt(tij_5_20) <- (rw_5_20 < -0.5) * (kinfect_super * (ti_5 * g_20 + ti_20 * g_5)) - kdeath_infected * tij_5_20
    d/dt(tij_5_21) <- (rw_5_21 < -0.5) * (kinfect_super * (ti_5 * g_21 + ti_21 * g_5)) - kdeath_infected * tij_5_21
    d/dt(tij_5_22) <- (rw_5_22 < -0.5) * (kinfect_super * (ti_5 * g_22 + ti_22 * g_5)) - kdeath_infected * tij_5_22
    d/dt(tij_5_23) <- (rw_5_23 < -0.5) * (kinfect_super * (ti_5 * g_23 + ti_23 * g_5)) - kdeath_infected * tij_5_23
    d/dt(tij_5_24) <- (rw_5_24 < -0.5) * (kinfect_super * (ti_5 * g_24 + ti_24 * g_5)) - kdeath_infected * tij_5_24
    d/dt(tij_5_25) <- (rw_5_25 < -0.5) * (kinfect_super * (ti_5 * g_25 + ti_25 * g_5)) - kdeath_infected * tij_5_25
    d/dt(tij_5_26) <- (rw_5_26 < -0.5) * (kinfect_super * (ti_5 * g_26 + ti_26 * g_5)) - kdeath_infected * tij_5_26
    d/dt(tij_5_27) <- (rw_5_27 < -0.5) * (kinfect_super * (ti_5 * g_27 + ti_27 * g_5)) - kdeath_infected * tij_5_27
    d/dt(tij_5_28) <- (rw_5_28 < -0.5) * (kinfect_super * (ti_5 * g_28 + ti_28 * g_5)) - kdeath_infected * tij_5_28
    d/dt(tij_5_29) <- (rw_5_29 < -0.5) * (kinfect_super * (ti_5 * g_29 + ti_29 * g_5)) - kdeath_infected * tij_5_29
    d/dt(tij_5_30) <- (rw_5_30 < -0.5) * (kinfect_super * (ti_5 * g_30 + ti_30 * g_5)) - kdeath_infected * tij_5_30
    d/dt(tij_5_31) <- (rw_5_31 < -0.5) * (kinfect_super * (ti_5 * g_31 + ti_31 * g_5)) - kdeath_infected * tij_5_31
    d/dt(tij_6_6) <- (rw_6_6 < -0.5) * (kinfect_super * ti_6 * g_6) - kdeath_infected * tij_6_6
    d/dt(tij_6_7) <- (rw_6_7 < -0.5) * (kinfect_super * (ti_6 * g_7 + ti_7 * g_6)) - kdeath_infected * tij_6_7
    d/dt(tij_6_8) <- (rw_6_8 < -0.5) * (kinfect_super * (ti_6 * g_8 + ti_8 * g_6)) - kdeath_infected * tij_6_8
    d/dt(tij_6_9) <- (rw_6_9 < -0.5) * (kinfect_super * (ti_6 * g_9 + ti_9 * g_6)) - kdeath_infected * tij_6_9
    d/dt(tij_6_10) <- (rw_6_10 < -0.5) * (kinfect_super * (ti_6 * g_10 + ti_10 * g_6)) - kdeath_infected * tij_6_10
    d/dt(tij_6_11) <- (rw_6_11 < -0.5) * (kinfect_super * (ti_6 * g_11 + ti_11 * g_6)) - kdeath_infected * tij_6_11
    d/dt(tij_6_12) <- (rw_6_12 < -0.5) * (kinfect_super * (ti_6 * g_12 + ti_12 * g_6)) - kdeath_infected * tij_6_12
    d/dt(tij_6_13) <- (rw_6_13 < -0.5) * (kinfect_super * (ti_6 * g_13 + ti_13 * g_6)) - kdeath_infected * tij_6_13
    d/dt(tij_6_14) <- (rw_6_14 < -0.5) * (kinfect_super * (ti_6 * g_14 + ti_14 * g_6)) - kdeath_infected * tij_6_14
    d/dt(tij_6_15) <- (rw_6_15 < -0.5) * (kinfect_super * (ti_6 * g_15 + ti_15 * g_6)) - kdeath_infected * tij_6_15
    d/dt(tij_6_16) <- (rw_6_16 < -0.5) * (kinfect_super * (ti_6 * g_16 + ti_16 * g_6)) - kdeath_infected * tij_6_16
    d/dt(tij_6_17) <- (rw_6_17 < -0.5) * (kinfect_super * (ti_6 * g_17 + ti_17 * g_6)) - kdeath_infected * tij_6_17
    d/dt(tij_6_18) <- (rw_6_18 < -0.5) * (kinfect_super * (ti_6 * g_18 + ti_18 * g_6)) - kdeath_infected * tij_6_18
    d/dt(tij_6_19) <- (rw_6_19 < -0.5) * (kinfect_super * (ti_6 * g_19 + ti_19 * g_6)) - kdeath_infected * tij_6_19
    d/dt(tij_6_20) <- (rw_6_20 < -0.5) * (kinfect_super * (ti_6 * g_20 + ti_20 * g_6)) - kdeath_infected * tij_6_20
    d/dt(tij_6_21) <- (rw_6_21 < -0.5) * (kinfect_super * (ti_6 * g_21 + ti_21 * g_6)) - kdeath_infected * tij_6_21
    d/dt(tij_6_22) <- (rw_6_22 < -0.5) * (kinfect_super * (ti_6 * g_22 + ti_22 * g_6)) - kdeath_infected * tij_6_22
    d/dt(tij_6_23) <- (rw_6_23 < -0.5) * (kinfect_super * (ti_6 * g_23 + ti_23 * g_6)) - kdeath_infected * tij_6_23
    d/dt(tij_6_24) <- (rw_6_24 < -0.5) * (kinfect_super * (ti_6 * g_24 + ti_24 * g_6)) - kdeath_infected * tij_6_24
    d/dt(tij_6_25) <- (rw_6_25 < -0.5) * (kinfect_super * (ti_6 * g_25 + ti_25 * g_6)) - kdeath_infected * tij_6_25
    d/dt(tij_6_26) <- (rw_6_26 < -0.5) * (kinfect_super * (ti_6 * g_26 + ti_26 * g_6)) - kdeath_infected * tij_6_26
    d/dt(tij_6_27) <- (rw_6_27 < -0.5) * (kinfect_super * (ti_6 * g_27 + ti_27 * g_6)) - kdeath_infected * tij_6_27
    d/dt(tij_6_28) <- (rw_6_28 < -0.5) * (kinfect_super * (ti_6 * g_28 + ti_28 * g_6)) - kdeath_infected * tij_6_28
    d/dt(tij_6_29) <- (rw_6_29 < -0.5) * (kinfect_super * (ti_6 * g_29 + ti_29 * g_6)) - kdeath_infected * tij_6_29
    d/dt(tij_6_30) <- (rw_6_30 < -0.5) * (kinfect_super * (ti_6 * g_30 + ti_30 * g_6)) - kdeath_infected * tij_6_30
    d/dt(tij_6_31) <- (rw_6_31 < -0.5) * (kinfect_super * (ti_6 * g_31 + ti_31 * g_6)) - kdeath_infected * tij_6_31
    d/dt(tij_7_7) <- (rw_7_7 < -0.5) * (kinfect_super * ti_7 * g_7) - kdeath_infected * tij_7_7
    d/dt(tij_7_8) <- (rw_7_8 < -0.5) * (kinfect_super * (ti_7 * g_8 + ti_8 * g_7)) - kdeath_infected * tij_7_8
    d/dt(tij_7_9) <- (rw_7_9 < -0.5) * (kinfect_super * (ti_7 * g_9 + ti_9 * g_7)) - kdeath_infected * tij_7_9
    d/dt(tij_7_10) <- (rw_7_10 < -0.5) * (kinfect_super * (ti_7 * g_10 + ti_10 * g_7)) - kdeath_infected * tij_7_10
    d/dt(tij_7_11) <- (rw_7_11 < -0.5) * (kinfect_super * (ti_7 * g_11 + ti_11 * g_7)) - kdeath_infected * tij_7_11
    d/dt(tij_7_12) <- (rw_7_12 < -0.5) * (kinfect_super * (ti_7 * g_12 + ti_12 * g_7)) - kdeath_infected * tij_7_12
    d/dt(tij_7_13) <- (rw_7_13 < -0.5) * (kinfect_super * (ti_7 * g_13 + ti_13 * g_7)) - kdeath_infected * tij_7_13
    d/dt(tij_7_14) <- (rw_7_14 < -0.5) * (kinfect_super * (ti_7 * g_14 + ti_14 * g_7)) - kdeath_infected * tij_7_14
    d/dt(tij_7_15) <- (rw_7_15 < -0.5) * (kinfect_super * (ti_7 * g_15 + ti_15 * g_7)) - kdeath_infected * tij_7_15
    d/dt(tij_7_16) <- (rw_7_16 < -0.5) * (kinfect_super * (ti_7 * g_16 + ti_16 * g_7)) - kdeath_infected * tij_7_16
    d/dt(tij_7_17) <- (rw_7_17 < -0.5) * (kinfect_super * (ti_7 * g_17 + ti_17 * g_7)) - kdeath_infected * tij_7_17
    d/dt(tij_7_18) <- (rw_7_18 < -0.5) * (kinfect_super * (ti_7 * g_18 + ti_18 * g_7)) - kdeath_infected * tij_7_18
    d/dt(tij_7_19) <- (rw_7_19 < -0.5) * (kinfect_super * (ti_7 * g_19 + ti_19 * g_7)) - kdeath_infected * tij_7_19
    d/dt(tij_7_20) <- (rw_7_20 < -0.5) * (kinfect_super * (ti_7 * g_20 + ti_20 * g_7)) - kdeath_infected * tij_7_20
    d/dt(tij_7_21) <- (rw_7_21 < -0.5) * (kinfect_super * (ti_7 * g_21 + ti_21 * g_7)) - kdeath_infected * tij_7_21
    d/dt(tij_7_22) <- (rw_7_22 < -0.5) * (kinfect_super * (ti_7 * g_22 + ti_22 * g_7)) - kdeath_infected * tij_7_22
    d/dt(tij_7_23) <- (rw_7_23 < -0.5) * (kinfect_super * (ti_7 * g_23 + ti_23 * g_7)) - kdeath_infected * tij_7_23
    d/dt(tij_7_24) <- (rw_7_24 < -0.5) * (kinfect_super * (ti_7 * g_24 + ti_24 * g_7)) - kdeath_infected * tij_7_24
    d/dt(tij_7_25) <- (rw_7_25 < -0.5) * (kinfect_super * (ti_7 * g_25 + ti_25 * g_7)) - kdeath_infected * tij_7_25
    d/dt(tij_7_26) <- (rw_7_26 < -0.5) * (kinfect_super * (ti_7 * g_26 + ti_26 * g_7)) - kdeath_infected * tij_7_26
    d/dt(tij_7_27) <- (rw_7_27 < -0.5) * (kinfect_super * (ti_7 * g_27 + ti_27 * g_7)) - kdeath_infected * tij_7_27
    d/dt(tij_7_28) <- (rw_7_28 < -0.5) * (kinfect_super * (ti_7 * g_28 + ti_28 * g_7)) - kdeath_infected * tij_7_28
    d/dt(tij_7_29) <- (rw_7_29 < -0.5) * (kinfect_super * (ti_7 * g_29 + ti_29 * g_7)) - kdeath_infected * tij_7_29
    d/dt(tij_7_30) <- (rw_7_30 < -0.5) * (kinfect_super * (ti_7 * g_30 + ti_30 * g_7)) - kdeath_infected * tij_7_30
    d/dt(tij_7_31) <- (rw_7_31 < -0.5) * (kinfect_super * (ti_7 * g_31 + ti_31 * g_7)) - kdeath_infected * tij_7_31
    d/dt(tij_8_8) <- (rw_8_8 < -0.5) * (kinfect_super * ti_8 * g_8) - kdeath_infected * tij_8_8
    d/dt(tij_8_9) <- (rw_8_9 < -0.5) * (kinfect_super * (ti_8 * g_9 + ti_9 * g_8)) - kdeath_infected * tij_8_9
    d/dt(tij_8_10) <- (rw_8_10 < -0.5) * (kinfect_super * (ti_8 * g_10 + ti_10 * g_8)) - kdeath_infected * tij_8_10
    d/dt(tij_8_11) <- (rw_8_11 < -0.5) * (kinfect_super * (ti_8 * g_11 + ti_11 * g_8)) - kdeath_infected * tij_8_11
    d/dt(tij_8_12) <- (rw_8_12 < -0.5) * (kinfect_super * (ti_8 * g_12 + ti_12 * g_8)) - kdeath_infected * tij_8_12
    d/dt(tij_8_13) <- (rw_8_13 < -0.5) * (kinfect_super * (ti_8 * g_13 + ti_13 * g_8)) - kdeath_infected * tij_8_13
    d/dt(tij_8_14) <- (rw_8_14 < -0.5) * (kinfect_super * (ti_8 * g_14 + ti_14 * g_8)) - kdeath_infected * tij_8_14
    d/dt(tij_8_15) <- (rw_8_15 < -0.5) * (kinfect_super * (ti_8 * g_15 + ti_15 * g_8)) - kdeath_infected * tij_8_15
    d/dt(tij_8_16) <- (rw_8_16 < -0.5) * (kinfect_super * (ti_8 * g_16 + ti_16 * g_8)) - kdeath_infected * tij_8_16
    d/dt(tij_8_17) <- (rw_8_17 < -0.5) * (kinfect_super * (ti_8 * g_17 + ti_17 * g_8)) - kdeath_infected * tij_8_17
    d/dt(tij_8_18) <- (rw_8_18 < -0.5) * (kinfect_super * (ti_8 * g_18 + ti_18 * g_8)) - kdeath_infected * tij_8_18
    d/dt(tij_8_19) <- (rw_8_19 < -0.5) * (kinfect_super * (ti_8 * g_19 + ti_19 * g_8)) - kdeath_infected * tij_8_19
    d/dt(tij_8_20) <- (rw_8_20 < -0.5) * (kinfect_super * (ti_8 * g_20 + ti_20 * g_8)) - kdeath_infected * tij_8_20
    d/dt(tij_8_21) <- (rw_8_21 < -0.5) * (kinfect_super * (ti_8 * g_21 + ti_21 * g_8)) - kdeath_infected * tij_8_21
    d/dt(tij_8_22) <- (rw_8_22 < -0.5) * (kinfect_super * (ti_8 * g_22 + ti_22 * g_8)) - kdeath_infected * tij_8_22
    d/dt(tij_8_23) <- (rw_8_23 < -0.5) * (kinfect_super * (ti_8 * g_23 + ti_23 * g_8)) - kdeath_infected * tij_8_23
    d/dt(tij_8_24) <- (rw_8_24 < -0.5) * (kinfect_super * (ti_8 * g_24 + ti_24 * g_8)) - kdeath_infected * tij_8_24
    d/dt(tij_8_25) <- (rw_8_25 < -0.5) * (kinfect_super * (ti_8 * g_25 + ti_25 * g_8)) - kdeath_infected * tij_8_25
    d/dt(tij_8_26) <- (rw_8_26 < -0.5) * (kinfect_super * (ti_8 * g_26 + ti_26 * g_8)) - kdeath_infected * tij_8_26
    d/dt(tij_8_27) <- (rw_8_27 < -0.5) * (kinfect_super * (ti_8 * g_27 + ti_27 * g_8)) - kdeath_infected * tij_8_27
    d/dt(tij_8_28) <- (rw_8_28 < -0.5) * (kinfect_super * (ti_8 * g_28 + ti_28 * g_8)) - kdeath_infected * tij_8_28
    d/dt(tij_8_29) <- (rw_8_29 < -0.5) * (kinfect_super * (ti_8 * g_29 + ti_29 * g_8)) - kdeath_infected * tij_8_29
    d/dt(tij_8_30) <- (rw_8_30 < -0.5) * (kinfect_super * (ti_8 * g_30 + ti_30 * g_8)) - kdeath_infected * tij_8_30
    d/dt(tij_8_31) <- (rw_8_31 < -0.5) * (kinfect_super * (ti_8 * g_31 + ti_31 * g_8)) - kdeath_infected * tij_8_31
    d/dt(tij_9_9) <- (rw_9_9 < -0.5) * (kinfect_super * ti_9 * g_9) - kdeath_infected * tij_9_9
    d/dt(tij_9_10) <- (rw_9_10 < -0.5) * (kinfect_super * (ti_9 * g_10 + ti_10 * g_9)) - kdeath_infected * tij_9_10
    d/dt(tij_9_11) <- (rw_9_11 < -0.5) * (kinfect_super * (ti_9 * g_11 + ti_11 * g_9)) - kdeath_infected * tij_9_11
    d/dt(tij_9_12) <- (rw_9_12 < -0.5) * (kinfect_super * (ti_9 * g_12 + ti_12 * g_9)) - kdeath_infected * tij_9_12
    d/dt(tij_9_13) <- (rw_9_13 < -0.5) * (kinfect_super * (ti_9 * g_13 + ti_13 * g_9)) - kdeath_infected * tij_9_13
    d/dt(tij_9_14) <- (rw_9_14 < -0.5) * (kinfect_super * (ti_9 * g_14 + ti_14 * g_9)) - kdeath_infected * tij_9_14
    d/dt(tij_9_15) <- (rw_9_15 < -0.5) * (kinfect_super * (ti_9 * g_15 + ti_15 * g_9)) - kdeath_infected * tij_9_15
    d/dt(tij_9_16) <- (rw_9_16 < -0.5) * (kinfect_super * (ti_9 * g_16 + ti_16 * g_9)) - kdeath_infected * tij_9_16
    d/dt(tij_9_17) <- (rw_9_17 < -0.5) * (kinfect_super * (ti_9 * g_17 + ti_17 * g_9)) - kdeath_infected * tij_9_17
    d/dt(tij_9_18) <- (rw_9_18 < -0.5) * (kinfect_super * (ti_9 * g_18 + ti_18 * g_9)) - kdeath_infected * tij_9_18
    d/dt(tij_9_19) <- (rw_9_19 < -0.5) * (kinfect_super * (ti_9 * g_19 + ti_19 * g_9)) - kdeath_infected * tij_9_19
    d/dt(tij_9_20) <- (rw_9_20 < -0.5) * (kinfect_super * (ti_9 * g_20 + ti_20 * g_9)) - kdeath_infected * tij_9_20
    d/dt(tij_9_21) <- (rw_9_21 < -0.5) * (kinfect_super * (ti_9 * g_21 + ti_21 * g_9)) - kdeath_infected * tij_9_21
    d/dt(tij_9_22) <- (rw_9_22 < -0.5) * (kinfect_super * (ti_9 * g_22 + ti_22 * g_9)) - kdeath_infected * tij_9_22
    d/dt(tij_9_23) <- (rw_9_23 < -0.5) * (kinfect_super * (ti_9 * g_23 + ti_23 * g_9)) - kdeath_infected * tij_9_23
    d/dt(tij_9_24) <- (rw_9_24 < -0.5) * (kinfect_super * (ti_9 * g_24 + ti_24 * g_9)) - kdeath_infected * tij_9_24
    d/dt(tij_9_25) <- (rw_9_25 < -0.5) * (kinfect_super * (ti_9 * g_25 + ti_25 * g_9)) - kdeath_infected * tij_9_25
    d/dt(tij_9_26) <- (rw_9_26 < -0.5) * (kinfect_super * (ti_9 * g_26 + ti_26 * g_9)) - kdeath_infected * tij_9_26
    d/dt(tij_9_27) <- (rw_9_27 < -0.5) * (kinfect_super * (ti_9 * g_27 + ti_27 * g_9)) - kdeath_infected * tij_9_27
    d/dt(tij_9_28) <- (rw_9_28 < -0.5) * (kinfect_super * (ti_9 * g_28 + ti_28 * g_9)) - kdeath_infected * tij_9_28
    d/dt(tij_9_29) <- (rw_9_29 < -0.5) * (kinfect_super * (ti_9 * g_29 + ti_29 * g_9)) - kdeath_infected * tij_9_29
    d/dt(tij_9_30) <- (rw_9_30 < -0.5) * (kinfect_super * (ti_9 * g_30 + ti_30 * g_9)) - kdeath_infected * tij_9_30
    d/dt(tij_9_31) <- (rw_9_31 < -0.5) * (kinfect_super * (ti_9 * g_31 + ti_31 * g_9)) - kdeath_infected * tij_9_31
    d/dt(tij_10_10) <- (rw_10_10 < -0.5) * (kinfect_super * ti_10 * g_10) - kdeath_infected * tij_10_10
    d/dt(tij_10_11) <- (rw_10_11 < -0.5) * (kinfect_super * (ti_10 * g_11 + ti_11 * g_10)) - kdeath_infected * tij_10_11
    d/dt(tij_10_12) <- (rw_10_12 < -0.5) * (kinfect_super * (ti_10 * g_12 + ti_12 * g_10)) - kdeath_infected * tij_10_12
    d/dt(tij_10_13) <- (rw_10_13 < -0.5) * (kinfect_super * (ti_10 * g_13 + ti_13 * g_10)) - kdeath_infected * tij_10_13
    d/dt(tij_10_14) <- (rw_10_14 < -0.5) * (kinfect_super * (ti_10 * g_14 + ti_14 * g_10)) - kdeath_infected * tij_10_14
    d/dt(tij_10_15) <- (rw_10_15 < -0.5) * (kinfect_super * (ti_10 * g_15 + ti_15 * g_10)) - kdeath_infected * tij_10_15
    d/dt(tij_10_16) <- (rw_10_16 < -0.5) * (kinfect_super * (ti_10 * g_16 + ti_16 * g_10)) - kdeath_infected * tij_10_16
    d/dt(tij_10_17) <- (rw_10_17 < -0.5) * (kinfect_super * (ti_10 * g_17 + ti_17 * g_10)) - kdeath_infected * tij_10_17
    d/dt(tij_10_18) <- (rw_10_18 < -0.5) * (kinfect_super * (ti_10 * g_18 + ti_18 * g_10)) - kdeath_infected * tij_10_18
    d/dt(tij_10_19) <- (rw_10_19 < -0.5) * (kinfect_super * (ti_10 * g_19 + ti_19 * g_10)) - kdeath_infected * tij_10_19
    d/dt(tij_10_20) <- (rw_10_20 < -0.5) * (kinfect_super * (ti_10 * g_20 + ti_20 * g_10)) - kdeath_infected * tij_10_20
    d/dt(tij_10_21) <- (rw_10_21 < -0.5) * (kinfect_super * (ti_10 * g_21 + ti_21 * g_10)) - kdeath_infected * tij_10_21
    d/dt(tij_10_22) <- (rw_10_22 < -0.5) * (kinfect_super * (ti_10 * g_22 + ti_22 * g_10)) - kdeath_infected * tij_10_22
    d/dt(tij_10_23) <- (rw_10_23 < -0.5) * (kinfect_super * (ti_10 * g_23 + ti_23 * g_10)) - kdeath_infected * tij_10_23
    d/dt(tij_10_24) <- (rw_10_24 < -0.5) * (kinfect_super * (ti_10 * g_24 + ti_24 * g_10)) - kdeath_infected * tij_10_24
    d/dt(tij_10_25) <- (rw_10_25 < -0.5) * (kinfect_super * (ti_10 * g_25 + ti_25 * g_10)) - kdeath_infected * tij_10_25
    d/dt(tij_10_26) <- (rw_10_26 < -0.5) * (kinfect_super * (ti_10 * g_26 + ti_26 * g_10)) - kdeath_infected * tij_10_26
    d/dt(tij_10_27) <- (rw_10_27 < -0.5) * (kinfect_super * (ti_10 * g_27 + ti_27 * g_10)) - kdeath_infected * tij_10_27
    d/dt(tij_10_28) <- (rw_10_28 < -0.5) * (kinfect_super * (ti_10 * g_28 + ti_28 * g_10)) - kdeath_infected * tij_10_28
    d/dt(tij_10_29) <- (rw_10_29 < -0.5) * (kinfect_super * (ti_10 * g_29 + ti_29 * g_10)) - kdeath_infected * tij_10_29
    d/dt(tij_10_30) <- (rw_10_30 < -0.5) * (kinfect_super * (ti_10 * g_30 + ti_30 * g_10)) - kdeath_infected * tij_10_30
    d/dt(tij_10_31) <- (rw_10_31 < -0.5) * (kinfect_super * (ti_10 * g_31 + ti_31 * g_10)) - kdeath_infected * tij_10_31
    d/dt(tij_11_11) <- (rw_11_11 < -0.5) * (kinfect_super * ti_11 * g_11) - kdeath_infected * tij_11_11
    d/dt(tij_11_12) <- (rw_11_12 < -0.5) * (kinfect_super * (ti_11 * g_12 + ti_12 * g_11)) - kdeath_infected * tij_11_12
    d/dt(tij_11_13) <- (rw_11_13 < -0.5) * (kinfect_super * (ti_11 * g_13 + ti_13 * g_11)) - kdeath_infected * tij_11_13
    d/dt(tij_11_14) <- (rw_11_14 < -0.5) * (kinfect_super * (ti_11 * g_14 + ti_14 * g_11)) - kdeath_infected * tij_11_14
    d/dt(tij_11_15) <- (rw_11_15 < -0.5) * (kinfect_super * (ti_11 * g_15 + ti_15 * g_11)) - kdeath_infected * tij_11_15
    d/dt(tij_11_16) <- (rw_11_16 < -0.5) * (kinfect_super * (ti_11 * g_16 + ti_16 * g_11)) - kdeath_infected * tij_11_16
    d/dt(tij_11_17) <- (rw_11_17 < -0.5) * (kinfect_super * (ti_11 * g_17 + ti_17 * g_11)) - kdeath_infected * tij_11_17
    d/dt(tij_11_18) <- (rw_11_18 < -0.5) * (kinfect_super * (ti_11 * g_18 + ti_18 * g_11)) - kdeath_infected * tij_11_18
    d/dt(tij_11_19) <- (rw_11_19 < -0.5) * (kinfect_super * (ti_11 * g_19 + ti_19 * g_11)) - kdeath_infected * tij_11_19
    d/dt(tij_11_20) <- (rw_11_20 < -0.5) * (kinfect_super * (ti_11 * g_20 + ti_20 * g_11)) - kdeath_infected * tij_11_20
    d/dt(tij_11_21) <- (rw_11_21 < -0.5) * (kinfect_super * (ti_11 * g_21 + ti_21 * g_11)) - kdeath_infected * tij_11_21
    d/dt(tij_11_22) <- (rw_11_22 < -0.5) * (kinfect_super * (ti_11 * g_22 + ti_22 * g_11)) - kdeath_infected * tij_11_22
    d/dt(tij_11_23) <- (rw_11_23 < -0.5) * (kinfect_super * (ti_11 * g_23 + ti_23 * g_11)) - kdeath_infected * tij_11_23
    d/dt(tij_11_24) <- (rw_11_24 < -0.5) * (kinfect_super * (ti_11 * g_24 + ti_24 * g_11)) - kdeath_infected * tij_11_24
    d/dt(tij_11_25) <- (rw_11_25 < -0.5) * (kinfect_super * (ti_11 * g_25 + ti_25 * g_11)) - kdeath_infected * tij_11_25
    d/dt(tij_11_26) <- (rw_11_26 < -0.5) * (kinfect_super * (ti_11 * g_26 + ti_26 * g_11)) - kdeath_infected * tij_11_26
    d/dt(tij_11_27) <- (rw_11_27 < -0.5) * (kinfect_super * (ti_11 * g_27 + ti_27 * g_11)) - kdeath_infected * tij_11_27
    d/dt(tij_11_28) <- (rw_11_28 < -0.5) * (kinfect_super * (ti_11 * g_28 + ti_28 * g_11)) - kdeath_infected * tij_11_28
    d/dt(tij_11_29) <- (rw_11_29 < -0.5) * (kinfect_super * (ti_11 * g_29 + ti_29 * g_11)) - kdeath_infected * tij_11_29
    d/dt(tij_11_30) <- (rw_11_30 < -0.5) * (kinfect_super * (ti_11 * g_30 + ti_30 * g_11)) - kdeath_infected * tij_11_30
    d/dt(tij_11_31) <- (rw_11_31 < -0.5) * (kinfect_super * (ti_11 * g_31 + ti_31 * g_11)) - kdeath_infected * tij_11_31
    d/dt(tij_12_12) <- (rw_12_12 < -0.5) * (kinfect_super * ti_12 * g_12) - kdeath_infected * tij_12_12
    d/dt(tij_12_13) <- (rw_12_13 < -0.5) * (kinfect_super * (ti_12 * g_13 + ti_13 * g_12)) - kdeath_infected * tij_12_13
    d/dt(tij_12_14) <- (rw_12_14 < -0.5) * (kinfect_super * (ti_12 * g_14 + ti_14 * g_12)) - kdeath_infected * tij_12_14
    d/dt(tij_12_15) <- (rw_12_15 < -0.5) * (kinfect_super * (ti_12 * g_15 + ti_15 * g_12)) - kdeath_infected * tij_12_15
    d/dt(tij_12_16) <- (rw_12_16 < -0.5) * (kinfect_super * (ti_12 * g_16 + ti_16 * g_12)) - kdeath_infected * tij_12_16
    d/dt(tij_12_17) <- (rw_12_17 < -0.5) * (kinfect_super * (ti_12 * g_17 + ti_17 * g_12)) - kdeath_infected * tij_12_17
    d/dt(tij_12_18) <- (rw_12_18 < -0.5) * (kinfect_super * (ti_12 * g_18 + ti_18 * g_12)) - kdeath_infected * tij_12_18
    d/dt(tij_12_19) <- (rw_12_19 < -0.5) * (kinfect_super * (ti_12 * g_19 + ti_19 * g_12)) - kdeath_infected * tij_12_19
    d/dt(tij_12_20) <- (rw_12_20 < -0.5) * (kinfect_super * (ti_12 * g_20 + ti_20 * g_12)) - kdeath_infected * tij_12_20
    d/dt(tij_12_21) <- (rw_12_21 < -0.5) * (kinfect_super * (ti_12 * g_21 + ti_21 * g_12)) - kdeath_infected * tij_12_21
    d/dt(tij_12_22) <- (rw_12_22 < -0.5) * (kinfect_super * (ti_12 * g_22 + ti_22 * g_12)) - kdeath_infected * tij_12_22
    d/dt(tij_12_23) <- (rw_12_23 < -0.5) * (kinfect_super * (ti_12 * g_23 + ti_23 * g_12)) - kdeath_infected * tij_12_23
    d/dt(tij_12_24) <- (rw_12_24 < -0.5) * (kinfect_super * (ti_12 * g_24 + ti_24 * g_12)) - kdeath_infected * tij_12_24
    d/dt(tij_12_25) <- (rw_12_25 < -0.5) * (kinfect_super * (ti_12 * g_25 + ti_25 * g_12)) - kdeath_infected * tij_12_25
    d/dt(tij_12_26) <- (rw_12_26 < -0.5) * (kinfect_super * (ti_12 * g_26 + ti_26 * g_12)) - kdeath_infected * tij_12_26
    d/dt(tij_12_27) <- (rw_12_27 < -0.5) * (kinfect_super * (ti_12 * g_27 + ti_27 * g_12)) - kdeath_infected * tij_12_27
    d/dt(tij_12_28) <- (rw_12_28 < -0.5) * (kinfect_super * (ti_12 * g_28 + ti_28 * g_12)) - kdeath_infected * tij_12_28
    d/dt(tij_12_29) <- (rw_12_29 < -0.5) * (kinfect_super * (ti_12 * g_29 + ti_29 * g_12)) - kdeath_infected * tij_12_29
    d/dt(tij_12_30) <- (rw_12_30 < -0.5) * (kinfect_super * (ti_12 * g_30 + ti_30 * g_12)) - kdeath_infected * tij_12_30
    d/dt(tij_12_31) <- (rw_12_31 < -0.5) * (kinfect_super * (ti_12 * g_31 + ti_31 * g_12)) - kdeath_infected * tij_12_31
    d/dt(tij_13_13) <- (rw_13_13 < -0.5) * (kinfect_super * ti_13 * g_13) - kdeath_infected * tij_13_13
    d/dt(tij_13_14) <- (rw_13_14 < -0.5) * (kinfect_super * (ti_13 * g_14 + ti_14 * g_13)) - kdeath_infected * tij_13_14
    d/dt(tij_13_15) <- (rw_13_15 < -0.5) * (kinfect_super * (ti_13 * g_15 + ti_15 * g_13)) - kdeath_infected * tij_13_15
    d/dt(tij_13_16) <- (rw_13_16 < -0.5) * (kinfect_super * (ti_13 * g_16 + ti_16 * g_13)) - kdeath_infected * tij_13_16
    d/dt(tij_13_17) <- (rw_13_17 < -0.5) * (kinfect_super * (ti_13 * g_17 + ti_17 * g_13)) - kdeath_infected * tij_13_17
    d/dt(tij_13_18) <- (rw_13_18 < -0.5) * (kinfect_super * (ti_13 * g_18 + ti_18 * g_13)) - kdeath_infected * tij_13_18
    d/dt(tij_13_19) <- (rw_13_19 < -0.5) * (kinfect_super * (ti_13 * g_19 + ti_19 * g_13)) - kdeath_infected * tij_13_19
    d/dt(tij_13_20) <- (rw_13_20 < -0.5) * (kinfect_super * (ti_13 * g_20 + ti_20 * g_13)) - kdeath_infected * tij_13_20
    d/dt(tij_13_21) <- (rw_13_21 < -0.5) * (kinfect_super * (ti_13 * g_21 + ti_21 * g_13)) - kdeath_infected * tij_13_21
    d/dt(tij_13_22) <- (rw_13_22 < -0.5) * (kinfect_super * (ti_13 * g_22 + ti_22 * g_13)) - kdeath_infected * tij_13_22
    d/dt(tij_13_23) <- (rw_13_23 < -0.5) * (kinfect_super * (ti_13 * g_23 + ti_23 * g_13)) - kdeath_infected * tij_13_23
    d/dt(tij_13_24) <- (rw_13_24 < -0.5) * (kinfect_super * (ti_13 * g_24 + ti_24 * g_13)) - kdeath_infected * tij_13_24
    d/dt(tij_13_25) <- (rw_13_25 < -0.5) * (kinfect_super * (ti_13 * g_25 + ti_25 * g_13)) - kdeath_infected * tij_13_25
    d/dt(tij_13_26) <- (rw_13_26 < -0.5) * (kinfect_super * (ti_13 * g_26 + ti_26 * g_13)) - kdeath_infected * tij_13_26
    d/dt(tij_13_27) <- (rw_13_27 < -0.5) * (kinfect_super * (ti_13 * g_27 + ti_27 * g_13)) - kdeath_infected * tij_13_27
    d/dt(tij_13_28) <- (rw_13_28 < -0.5) * (kinfect_super * (ti_13 * g_28 + ti_28 * g_13)) - kdeath_infected * tij_13_28
    d/dt(tij_13_29) <- (rw_13_29 < -0.5) * (kinfect_super * (ti_13 * g_29 + ti_29 * g_13)) - kdeath_infected * tij_13_29
    d/dt(tij_13_30) <- (rw_13_30 < -0.5) * (kinfect_super * (ti_13 * g_30 + ti_30 * g_13)) - kdeath_infected * tij_13_30
    d/dt(tij_13_31) <- (rw_13_31 < -0.5) * (kinfect_super * (ti_13 * g_31 + ti_31 * g_13)) - kdeath_infected * tij_13_31
    d/dt(tij_14_14) <- (rw_14_14 < -0.5) * (kinfect_super * ti_14 * g_14) - kdeath_infected * tij_14_14
    d/dt(tij_14_15) <- (rw_14_15 < -0.5) * (kinfect_super * (ti_14 * g_15 + ti_15 * g_14)) - kdeath_infected * tij_14_15
    d/dt(tij_14_16) <- (rw_14_16 < -0.5) * (kinfect_super * (ti_14 * g_16 + ti_16 * g_14)) - kdeath_infected * tij_14_16
    d/dt(tij_14_17) <- (rw_14_17 < -0.5) * (kinfect_super * (ti_14 * g_17 + ti_17 * g_14)) - kdeath_infected * tij_14_17
    d/dt(tij_14_18) <- (rw_14_18 < -0.5) * (kinfect_super * (ti_14 * g_18 + ti_18 * g_14)) - kdeath_infected * tij_14_18
    d/dt(tij_14_19) <- (rw_14_19 < -0.5) * (kinfect_super * (ti_14 * g_19 + ti_19 * g_14)) - kdeath_infected * tij_14_19
    d/dt(tij_14_20) <- (rw_14_20 < -0.5) * (kinfect_super * (ti_14 * g_20 + ti_20 * g_14)) - kdeath_infected * tij_14_20
    d/dt(tij_14_21) <- (rw_14_21 < -0.5) * (kinfect_super * (ti_14 * g_21 + ti_21 * g_14)) - kdeath_infected * tij_14_21
    d/dt(tij_14_22) <- (rw_14_22 < -0.5) * (kinfect_super * (ti_14 * g_22 + ti_22 * g_14)) - kdeath_infected * tij_14_22
    d/dt(tij_14_23) <- (rw_14_23 < -0.5) * (kinfect_super * (ti_14 * g_23 + ti_23 * g_14)) - kdeath_infected * tij_14_23
    d/dt(tij_14_24) <- (rw_14_24 < -0.5) * (kinfect_super * (ti_14 * g_24 + ti_24 * g_14)) - kdeath_infected * tij_14_24
    d/dt(tij_14_25) <- (rw_14_25 < -0.5) * (kinfect_super * (ti_14 * g_25 + ti_25 * g_14)) - kdeath_infected * tij_14_25
    d/dt(tij_14_26) <- (rw_14_26 < -0.5) * (kinfect_super * (ti_14 * g_26 + ti_26 * g_14)) - kdeath_infected * tij_14_26
    d/dt(tij_14_27) <- (rw_14_27 < -0.5) * (kinfect_super * (ti_14 * g_27 + ti_27 * g_14)) - kdeath_infected * tij_14_27
    d/dt(tij_14_28) <- (rw_14_28 < -0.5) * (kinfect_super * (ti_14 * g_28 + ti_28 * g_14)) - kdeath_infected * tij_14_28
    d/dt(tij_14_29) <- (rw_14_29 < -0.5) * (kinfect_super * (ti_14 * g_29 + ti_29 * g_14)) - kdeath_infected * tij_14_29
    d/dt(tij_14_30) <- (rw_14_30 < -0.5) * (kinfect_super * (ti_14 * g_30 + ti_30 * g_14)) - kdeath_infected * tij_14_30
    d/dt(tij_14_31) <- (rw_14_31 < -0.5) * (kinfect_super * (ti_14 * g_31 + ti_31 * g_14)) - kdeath_infected * tij_14_31
    d/dt(tij_15_15) <- (rw_15_15 < -0.5) * (kinfect_super * ti_15 * g_15) - kdeath_infected * tij_15_15
    d/dt(tij_15_16) <- (rw_15_16 < -0.5) * (kinfect_super * (ti_15 * g_16 + ti_16 * g_15)) - kdeath_infected * tij_15_16
    d/dt(tij_15_17) <- (rw_15_17 < -0.5) * (kinfect_super * (ti_15 * g_17 + ti_17 * g_15)) - kdeath_infected * tij_15_17
    d/dt(tij_15_18) <- (rw_15_18 < -0.5) * (kinfect_super * (ti_15 * g_18 + ti_18 * g_15)) - kdeath_infected * tij_15_18
    d/dt(tij_15_19) <- (rw_15_19 < -0.5) * (kinfect_super * (ti_15 * g_19 + ti_19 * g_15)) - kdeath_infected * tij_15_19
    d/dt(tij_15_20) <- (rw_15_20 < -0.5) * (kinfect_super * (ti_15 * g_20 + ti_20 * g_15)) - kdeath_infected * tij_15_20
    d/dt(tij_15_21) <- (rw_15_21 < -0.5) * (kinfect_super * (ti_15 * g_21 + ti_21 * g_15)) - kdeath_infected * tij_15_21
    d/dt(tij_15_22) <- (rw_15_22 < -0.5) * (kinfect_super * (ti_15 * g_22 + ti_22 * g_15)) - kdeath_infected * tij_15_22
    d/dt(tij_15_23) <- (rw_15_23 < -0.5) * (kinfect_super * (ti_15 * g_23 + ti_23 * g_15)) - kdeath_infected * tij_15_23
    d/dt(tij_15_24) <- (rw_15_24 < -0.5) * (kinfect_super * (ti_15 * g_24 + ti_24 * g_15)) - kdeath_infected * tij_15_24
    d/dt(tij_15_25) <- (rw_15_25 < -0.5) * (kinfect_super * (ti_15 * g_25 + ti_25 * g_15)) - kdeath_infected * tij_15_25
    d/dt(tij_15_26) <- (rw_15_26 < -0.5) * (kinfect_super * (ti_15 * g_26 + ti_26 * g_15)) - kdeath_infected * tij_15_26
    d/dt(tij_15_27) <- (rw_15_27 < -0.5) * (kinfect_super * (ti_15 * g_27 + ti_27 * g_15)) - kdeath_infected * tij_15_27
    d/dt(tij_15_28) <- (rw_15_28 < -0.5) * (kinfect_super * (ti_15 * g_28 + ti_28 * g_15)) - kdeath_infected * tij_15_28
    d/dt(tij_15_29) <- (rw_15_29 < -0.5) * (kinfect_super * (ti_15 * g_29 + ti_29 * g_15)) - kdeath_infected * tij_15_29
    d/dt(tij_15_30) <- (rw_15_30 < -0.5) * (kinfect_super * (ti_15 * g_30 + ti_30 * g_15)) - kdeath_infected * tij_15_30
    d/dt(tij_15_31) <- (rw_15_31 < -0.5) * (kinfect_super * (ti_15 * g_31 + ti_31 * g_15)) - kdeath_infected * tij_15_31
    d/dt(tij_16_16) <- (rw_16_16 < -0.5) * (kinfect_super * ti_16 * g_16) - kdeath_infected * tij_16_16
    d/dt(tij_16_17) <- (rw_16_17 < -0.5) * (kinfect_super * (ti_16 * g_17 + ti_17 * g_16)) - kdeath_infected * tij_16_17
    d/dt(tij_16_18) <- (rw_16_18 < -0.5) * (kinfect_super * (ti_16 * g_18 + ti_18 * g_16)) - kdeath_infected * tij_16_18
    d/dt(tij_16_19) <- (rw_16_19 < -0.5) * (kinfect_super * (ti_16 * g_19 + ti_19 * g_16)) - kdeath_infected * tij_16_19
    d/dt(tij_16_20) <- (rw_16_20 < -0.5) * (kinfect_super * (ti_16 * g_20 + ti_20 * g_16)) - kdeath_infected * tij_16_20
    d/dt(tij_16_21) <- (rw_16_21 < -0.5) * (kinfect_super * (ti_16 * g_21 + ti_21 * g_16)) - kdeath_infected * tij_16_21
    d/dt(tij_16_22) <- (rw_16_22 < -0.5) * (kinfect_super * (ti_16 * g_22 + ti_22 * g_16)) - kdeath_infected * tij_16_22
    d/dt(tij_16_23) <- (rw_16_23 < -0.5) * (kinfect_super * (ti_16 * g_23 + ti_23 * g_16)) - kdeath_infected * tij_16_23
    d/dt(tij_16_24) <- (rw_16_24 < -0.5) * (kinfect_super * (ti_16 * g_24 + ti_24 * g_16)) - kdeath_infected * tij_16_24
    d/dt(tij_16_25) <- (rw_16_25 < -0.5) * (kinfect_super * (ti_16 * g_25 + ti_25 * g_16)) - kdeath_infected * tij_16_25
    d/dt(tij_16_26) <- (rw_16_26 < -0.5) * (kinfect_super * (ti_16 * g_26 + ti_26 * g_16)) - kdeath_infected * tij_16_26
    d/dt(tij_16_27) <- (rw_16_27 < -0.5) * (kinfect_super * (ti_16 * g_27 + ti_27 * g_16)) - kdeath_infected * tij_16_27
    d/dt(tij_16_28) <- (rw_16_28 < -0.5) * (kinfect_super * (ti_16 * g_28 + ti_28 * g_16)) - kdeath_infected * tij_16_28
    d/dt(tij_16_29) <- (rw_16_29 < -0.5) * (kinfect_super * (ti_16 * g_29 + ti_29 * g_16)) - kdeath_infected * tij_16_29
    d/dt(tij_16_30) <- (rw_16_30 < -0.5) * (kinfect_super * (ti_16 * g_30 + ti_30 * g_16)) - kdeath_infected * tij_16_30
    d/dt(tij_16_31) <- (rw_16_31 < -0.5) * (kinfect_super * (ti_16 * g_31 + ti_31 * g_16)) - kdeath_infected * tij_16_31
    d/dt(tij_17_17) <- (rw_17_17 < -0.5) * (kinfect_super * ti_17 * g_17) - kdeath_infected * tij_17_17
    d/dt(tij_17_18) <- (rw_17_18 < -0.5) * (kinfect_super * (ti_17 * g_18 + ti_18 * g_17)) - kdeath_infected * tij_17_18
    d/dt(tij_17_19) <- (rw_17_19 < -0.5) * (kinfect_super * (ti_17 * g_19 + ti_19 * g_17)) - kdeath_infected * tij_17_19
    d/dt(tij_17_20) <- (rw_17_20 < -0.5) * (kinfect_super * (ti_17 * g_20 + ti_20 * g_17)) - kdeath_infected * tij_17_20
    d/dt(tij_17_21) <- (rw_17_21 < -0.5) * (kinfect_super * (ti_17 * g_21 + ti_21 * g_17)) - kdeath_infected * tij_17_21
    d/dt(tij_17_22) <- (rw_17_22 < -0.5) * (kinfect_super * (ti_17 * g_22 + ti_22 * g_17)) - kdeath_infected * tij_17_22
    d/dt(tij_17_23) <- (rw_17_23 < -0.5) * (kinfect_super * (ti_17 * g_23 + ti_23 * g_17)) - kdeath_infected * tij_17_23
    d/dt(tij_17_24) <- (rw_17_24 < -0.5) * (kinfect_super * (ti_17 * g_24 + ti_24 * g_17)) - kdeath_infected * tij_17_24
    d/dt(tij_17_25) <- (rw_17_25 < -0.5) * (kinfect_super * (ti_17 * g_25 + ti_25 * g_17)) - kdeath_infected * tij_17_25
    d/dt(tij_17_26) <- (rw_17_26 < -0.5) * (kinfect_super * (ti_17 * g_26 + ti_26 * g_17)) - kdeath_infected * tij_17_26
    d/dt(tij_17_27) <- (rw_17_27 < -0.5) * (kinfect_super * (ti_17 * g_27 + ti_27 * g_17)) - kdeath_infected * tij_17_27
    d/dt(tij_17_28) <- (rw_17_28 < -0.5) * (kinfect_super * (ti_17 * g_28 + ti_28 * g_17)) - kdeath_infected * tij_17_28
    d/dt(tij_17_29) <- (rw_17_29 < -0.5) * (kinfect_super * (ti_17 * g_29 + ti_29 * g_17)) - kdeath_infected * tij_17_29
    d/dt(tij_17_30) <- (rw_17_30 < -0.5) * (kinfect_super * (ti_17 * g_30 + ti_30 * g_17)) - kdeath_infected * tij_17_30
    d/dt(tij_17_31) <- (rw_17_31 < -0.5) * (kinfect_super * (ti_17 * g_31 + ti_31 * g_17)) - kdeath_infected * tij_17_31
    d/dt(tij_18_18) <- (rw_18_18 < -0.5) * (kinfect_super * ti_18 * g_18) - kdeath_infected * tij_18_18
    d/dt(tij_18_19) <- (rw_18_19 < -0.5) * (kinfect_super * (ti_18 * g_19 + ti_19 * g_18)) - kdeath_infected * tij_18_19
    d/dt(tij_18_20) <- (rw_18_20 < -0.5) * (kinfect_super * (ti_18 * g_20 + ti_20 * g_18)) - kdeath_infected * tij_18_20
    d/dt(tij_18_21) <- (rw_18_21 < -0.5) * (kinfect_super * (ti_18 * g_21 + ti_21 * g_18)) - kdeath_infected * tij_18_21
    d/dt(tij_18_22) <- (rw_18_22 < -0.5) * (kinfect_super * (ti_18 * g_22 + ti_22 * g_18)) - kdeath_infected * tij_18_22
    d/dt(tij_18_23) <- (rw_18_23 < -0.5) * (kinfect_super * (ti_18 * g_23 + ti_23 * g_18)) - kdeath_infected * tij_18_23
    d/dt(tij_18_24) <- (rw_18_24 < -0.5) * (kinfect_super * (ti_18 * g_24 + ti_24 * g_18)) - kdeath_infected * tij_18_24
    d/dt(tij_18_25) <- (rw_18_25 < -0.5) * (kinfect_super * (ti_18 * g_25 + ti_25 * g_18)) - kdeath_infected * tij_18_25
    d/dt(tij_18_26) <- (rw_18_26 < -0.5) * (kinfect_super * (ti_18 * g_26 + ti_26 * g_18)) - kdeath_infected * tij_18_26
    d/dt(tij_18_27) <- (rw_18_27 < -0.5) * (kinfect_super * (ti_18 * g_27 + ti_27 * g_18)) - kdeath_infected * tij_18_27
    d/dt(tij_18_28) <- (rw_18_28 < -0.5) * (kinfect_super * (ti_18 * g_28 + ti_28 * g_18)) - kdeath_infected * tij_18_28
    d/dt(tij_18_29) <- (rw_18_29 < -0.5) * (kinfect_super * (ti_18 * g_29 + ti_29 * g_18)) - kdeath_infected * tij_18_29
    d/dt(tij_18_30) <- (rw_18_30 < -0.5) * (kinfect_super * (ti_18 * g_30 + ti_30 * g_18)) - kdeath_infected * tij_18_30
    d/dt(tij_18_31) <- (rw_18_31 < -0.5) * (kinfect_super * (ti_18 * g_31 + ti_31 * g_18)) - kdeath_infected * tij_18_31
    d/dt(tij_19_19) <- (rw_19_19 < -0.5) * (kinfect_super * ti_19 * g_19) - kdeath_infected * tij_19_19
    d/dt(tij_19_20) <- (rw_19_20 < -0.5) * (kinfect_super * (ti_19 * g_20 + ti_20 * g_19)) - kdeath_infected * tij_19_20
    d/dt(tij_19_21) <- (rw_19_21 < -0.5) * (kinfect_super * (ti_19 * g_21 + ti_21 * g_19)) - kdeath_infected * tij_19_21
    d/dt(tij_19_22) <- (rw_19_22 < -0.5) * (kinfect_super * (ti_19 * g_22 + ti_22 * g_19)) - kdeath_infected * tij_19_22
    d/dt(tij_19_23) <- (rw_19_23 < -0.5) * (kinfect_super * (ti_19 * g_23 + ti_23 * g_19)) - kdeath_infected * tij_19_23
    d/dt(tij_19_24) <- (rw_19_24 < -0.5) * (kinfect_super * (ti_19 * g_24 + ti_24 * g_19)) - kdeath_infected * tij_19_24
    d/dt(tij_19_25) <- (rw_19_25 < -0.5) * (kinfect_super * (ti_19 * g_25 + ti_25 * g_19)) - kdeath_infected * tij_19_25
    d/dt(tij_19_26) <- (rw_19_26 < -0.5) * (kinfect_super * (ti_19 * g_26 + ti_26 * g_19)) - kdeath_infected * tij_19_26
    d/dt(tij_19_27) <- (rw_19_27 < -0.5) * (kinfect_super * (ti_19 * g_27 + ti_27 * g_19)) - kdeath_infected * tij_19_27
    d/dt(tij_19_28) <- (rw_19_28 < -0.5) * (kinfect_super * (ti_19 * g_28 + ti_28 * g_19)) - kdeath_infected * tij_19_28
    d/dt(tij_19_29) <- (rw_19_29 < -0.5) * (kinfect_super * (ti_19 * g_29 + ti_29 * g_19)) - kdeath_infected * tij_19_29
    d/dt(tij_19_30) <- (rw_19_30 < -0.5) * (kinfect_super * (ti_19 * g_30 + ti_30 * g_19)) - kdeath_infected * tij_19_30
    d/dt(tij_19_31) <- (rw_19_31 < -0.5) * (kinfect_super * (ti_19 * g_31 + ti_31 * g_19)) - kdeath_infected * tij_19_31
    d/dt(tij_20_20) <- (rw_20_20 < -0.5) * (kinfect_super * ti_20 * g_20) - kdeath_infected * tij_20_20
    d/dt(tij_20_21) <- (rw_20_21 < -0.5) * (kinfect_super * (ti_20 * g_21 + ti_21 * g_20)) - kdeath_infected * tij_20_21
    d/dt(tij_20_22) <- (rw_20_22 < -0.5) * (kinfect_super * (ti_20 * g_22 + ti_22 * g_20)) - kdeath_infected * tij_20_22
    d/dt(tij_20_23) <- (rw_20_23 < -0.5) * (kinfect_super * (ti_20 * g_23 + ti_23 * g_20)) - kdeath_infected * tij_20_23
    d/dt(tij_20_24) <- (rw_20_24 < -0.5) * (kinfect_super * (ti_20 * g_24 + ti_24 * g_20)) - kdeath_infected * tij_20_24
    d/dt(tij_20_25) <- (rw_20_25 < -0.5) * (kinfect_super * (ti_20 * g_25 + ti_25 * g_20)) - kdeath_infected * tij_20_25
    d/dt(tij_20_26) <- (rw_20_26 < -0.5) * (kinfect_super * (ti_20 * g_26 + ti_26 * g_20)) - kdeath_infected * tij_20_26
    d/dt(tij_20_27) <- (rw_20_27 < -0.5) * (kinfect_super * (ti_20 * g_27 + ti_27 * g_20)) - kdeath_infected * tij_20_27
    d/dt(tij_20_28) <- (rw_20_28 < -0.5) * (kinfect_super * (ti_20 * g_28 + ti_28 * g_20)) - kdeath_infected * tij_20_28
    d/dt(tij_20_29) <- (rw_20_29 < -0.5) * (kinfect_super * (ti_20 * g_29 + ti_29 * g_20)) - kdeath_infected * tij_20_29
    d/dt(tij_20_30) <- (rw_20_30 < -0.5) * (kinfect_super * (ti_20 * g_30 + ti_30 * g_20)) - kdeath_infected * tij_20_30
    d/dt(tij_20_31) <- (rw_20_31 < -0.5) * (kinfect_super * (ti_20 * g_31 + ti_31 * g_20)) - kdeath_infected * tij_20_31
    d/dt(tij_21_21) <- (rw_21_21 < -0.5) * (kinfect_super * ti_21 * g_21) - kdeath_infected * tij_21_21
    d/dt(tij_21_22) <- (rw_21_22 < -0.5) * (kinfect_super * (ti_21 * g_22 + ti_22 * g_21)) - kdeath_infected * tij_21_22
    d/dt(tij_21_23) <- (rw_21_23 < -0.5) * (kinfect_super * (ti_21 * g_23 + ti_23 * g_21)) - kdeath_infected * tij_21_23
    d/dt(tij_21_24) <- (rw_21_24 < -0.5) * (kinfect_super * (ti_21 * g_24 + ti_24 * g_21)) - kdeath_infected * tij_21_24
    d/dt(tij_21_25) <- (rw_21_25 < -0.5) * (kinfect_super * (ti_21 * g_25 + ti_25 * g_21)) - kdeath_infected * tij_21_25
    d/dt(tij_21_26) <- (rw_21_26 < -0.5) * (kinfect_super * (ti_21 * g_26 + ti_26 * g_21)) - kdeath_infected * tij_21_26
    d/dt(tij_21_27) <- (rw_21_27 < -0.5) * (kinfect_super * (ti_21 * g_27 + ti_27 * g_21)) - kdeath_infected * tij_21_27
    d/dt(tij_21_28) <- (rw_21_28 < -0.5) * (kinfect_super * (ti_21 * g_28 + ti_28 * g_21)) - kdeath_infected * tij_21_28
    d/dt(tij_21_29) <- (rw_21_29 < -0.5) * (kinfect_super * (ti_21 * g_29 + ti_29 * g_21)) - kdeath_infected * tij_21_29
    d/dt(tij_21_30) <- (rw_21_30 < -0.5) * (kinfect_super * (ti_21 * g_30 + ti_30 * g_21)) - kdeath_infected * tij_21_30
    d/dt(tij_21_31) <- (rw_21_31 < -0.5) * (kinfect_super * (ti_21 * g_31 + ti_31 * g_21)) - kdeath_infected * tij_21_31
    d/dt(tij_22_22) <- (rw_22_22 < -0.5) * (kinfect_super * ti_22 * g_22) - kdeath_infected * tij_22_22
    d/dt(tij_22_23) <- (rw_22_23 < -0.5) * (kinfect_super * (ti_22 * g_23 + ti_23 * g_22)) - kdeath_infected * tij_22_23
    d/dt(tij_22_24) <- (rw_22_24 < -0.5) * (kinfect_super * (ti_22 * g_24 + ti_24 * g_22)) - kdeath_infected * tij_22_24
    d/dt(tij_22_25) <- (rw_22_25 < -0.5) * (kinfect_super * (ti_22 * g_25 + ti_25 * g_22)) - kdeath_infected * tij_22_25
    d/dt(tij_22_26) <- (rw_22_26 < -0.5) * (kinfect_super * (ti_22 * g_26 + ti_26 * g_22)) - kdeath_infected * tij_22_26
    d/dt(tij_22_27) <- (rw_22_27 < -0.5) * (kinfect_super * (ti_22 * g_27 + ti_27 * g_22)) - kdeath_infected * tij_22_27
    d/dt(tij_22_28) <- (rw_22_28 < -0.5) * (kinfect_super * (ti_22 * g_28 + ti_28 * g_22)) - kdeath_infected * tij_22_28
    d/dt(tij_22_29) <- (rw_22_29 < -0.5) * (kinfect_super * (ti_22 * g_29 + ti_29 * g_22)) - kdeath_infected * tij_22_29
    d/dt(tij_22_30) <- (rw_22_30 < -0.5) * (kinfect_super * (ti_22 * g_30 + ti_30 * g_22)) - kdeath_infected * tij_22_30
    d/dt(tij_22_31) <- (rw_22_31 < -0.5) * (kinfect_super * (ti_22 * g_31 + ti_31 * g_22)) - kdeath_infected * tij_22_31
    d/dt(tij_23_23) <- (rw_23_23 < -0.5) * (kinfect_super * ti_23 * g_23) - kdeath_infected * tij_23_23
    d/dt(tij_23_24) <- (rw_23_24 < -0.5) * (kinfect_super * (ti_23 * g_24 + ti_24 * g_23)) - kdeath_infected * tij_23_24
    d/dt(tij_23_25) <- (rw_23_25 < -0.5) * (kinfect_super * (ti_23 * g_25 + ti_25 * g_23)) - kdeath_infected * tij_23_25
    d/dt(tij_23_26) <- (rw_23_26 < -0.5) * (kinfect_super * (ti_23 * g_26 + ti_26 * g_23)) - kdeath_infected * tij_23_26
    d/dt(tij_23_27) <- (rw_23_27 < -0.5) * (kinfect_super * (ti_23 * g_27 + ti_27 * g_23)) - kdeath_infected * tij_23_27
    d/dt(tij_23_28) <- (rw_23_28 < -0.5) * (kinfect_super * (ti_23 * g_28 + ti_28 * g_23)) - kdeath_infected * tij_23_28
    d/dt(tij_23_29) <- (rw_23_29 < -0.5) * (kinfect_super * (ti_23 * g_29 + ti_29 * g_23)) - kdeath_infected * tij_23_29
    d/dt(tij_23_30) <- (rw_23_30 < -0.5) * (kinfect_super * (ti_23 * g_30 + ti_30 * g_23)) - kdeath_infected * tij_23_30
    d/dt(tij_23_31) <- (rw_23_31 < -0.5) * (kinfect_super * (ti_23 * g_31 + ti_31 * g_23)) - kdeath_infected * tij_23_31
    d/dt(tij_24_24) <- (rw_24_24 < -0.5) * (kinfect_super * ti_24 * g_24) - kdeath_infected * tij_24_24
    d/dt(tij_24_25) <- (rw_24_25 < -0.5) * (kinfect_super * (ti_24 * g_25 + ti_25 * g_24)) - kdeath_infected * tij_24_25
    d/dt(tij_24_26) <- (rw_24_26 < -0.5) * (kinfect_super * (ti_24 * g_26 + ti_26 * g_24)) - kdeath_infected * tij_24_26
    d/dt(tij_24_27) <- (rw_24_27 < -0.5) * (kinfect_super * (ti_24 * g_27 + ti_27 * g_24)) - kdeath_infected * tij_24_27
    d/dt(tij_24_28) <- (rw_24_28 < -0.5) * (kinfect_super * (ti_24 * g_28 + ti_28 * g_24)) - kdeath_infected * tij_24_28
    d/dt(tij_24_29) <- (rw_24_29 < -0.5) * (kinfect_super * (ti_24 * g_29 + ti_29 * g_24)) - kdeath_infected * tij_24_29
    d/dt(tij_24_30) <- (rw_24_30 < -0.5) * (kinfect_super * (ti_24 * g_30 + ti_30 * g_24)) - kdeath_infected * tij_24_30
    d/dt(tij_24_31) <- (rw_24_31 < -0.5) * (kinfect_super * (ti_24 * g_31 + ti_31 * g_24)) - kdeath_infected * tij_24_31
    d/dt(tij_25_25) <- (rw_25_25 < -0.5) * (kinfect_super * ti_25 * g_25) - kdeath_infected * tij_25_25
    d/dt(tij_25_26) <- (rw_25_26 < -0.5) * (kinfect_super * (ti_25 * g_26 + ti_26 * g_25)) - kdeath_infected * tij_25_26
    d/dt(tij_25_27) <- (rw_25_27 < -0.5) * (kinfect_super * (ti_25 * g_27 + ti_27 * g_25)) - kdeath_infected * tij_25_27
    d/dt(tij_25_28) <- (rw_25_28 < -0.5) * (kinfect_super * (ti_25 * g_28 + ti_28 * g_25)) - kdeath_infected * tij_25_28
    d/dt(tij_25_29) <- (rw_25_29 < -0.5) * (kinfect_super * (ti_25 * g_29 + ti_29 * g_25)) - kdeath_infected * tij_25_29
    d/dt(tij_25_30) <- (rw_25_30 < -0.5) * (kinfect_super * (ti_25 * g_30 + ti_30 * g_25)) - kdeath_infected * tij_25_30
    d/dt(tij_25_31) <- (rw_25_31 < -0.5) * (kinfect_super * (ti_25 * g_31 + ti_31 * g_25)) - kdeath_infected * tij_25_31
    d/dt(tij_26_26) <- (rw_26_26 < -0.5) * (kinfect_super * ti_26 * g_26) - kdeath_infected * tij_26_26
    d/dt(tij_26_27) <- (rw_26_27 < -0.5) * (kinfect_super * (ti_26 * g_27 + ti_27 * g_26)) - kdeath_infected * tij_26_27
    d/dt(tij_26_28) <- (rw_26_28 < -0.5) * (kinfect_super * (ti_26 * g_28 + ti_28 * g_26)) - kdeath_infected * tij_26_28
    d/dt(tij_26_29) <- (rw_26_29 < -0.5) * (kinfect_super * (ti_26 * g_29 + ti_29 * g_26)) - kdeath_infected * tij_26_29
    d/dt(tij_26_30) <- (rw_26_30 < -0.5) * (kinfect_super * (ti_26 * g_30 + ti_30 * g_26)) - kdeath_infected * tij_26_30
    d/dt(tij_26_31) <- (rw_26_31 < -0.5) * (kinfect_super * (ti_26 * g_31 + ti_31 * g_26)) - kdeath_infected * tij_26_31
    d/dt(tij_27_27) <- (rw_27_27 < -0.5) * (kinfect_super * ti_27 * g_27) - kdeath_infected * tij_27_27
    d/dt(tij_27_28) <- (rw_27_28 < -0.5) * (kinfect_super * (ti_27 * g_28 + ti_28 * g_27)) - kdeath_infected * tij_27_28
    d/dt(tij_27_29) <- (rw_27_29 < -0.5) * (kinfect_super * (ti_27 * g_29 + ti_29 * g_27)) - kdeath_infected * tij_27_29
    d/dt(tij_27_30) <- (rw_27_30 < -0.5) * (kinfect_super * (ti_27 * g_30 + ti_30 * g_27)) - kdeath_infected * tij_27_30
    d/dt(tij_27_31) <- (rw_27_31 < -0.5) * (kinfect_super * (ti_27 * g_31 + ti_31 * g_27)) - kdeath_infected * tij_27_31
    d/dt(tij_28_28) <- (rw_28_28 < -0.5) * (kinfect_super * ti_28 * g_28) - kdeath_infected * tij_28_28
    d/dt(tij_28_29) <- (rw_28_29 < -0.5) * (kinfect_super * (ti_28 * g_29 + ti_29 * g_28)) - kdeath_infected * tij_28_29
    d/dt(tij_28_30) <- (rw_28_30 < -0.5) * (kinfect_super * (ti_28 * g_30 + ti_30 * g_28)) - kdeath_infected * tij_28_30
    d/dt(tij_28_31) <- (rw_28_31 < -0.5) * (kinfect_super * (ti_28 * g_31 + ti_31 * g_28)) - kdeath_infected * tij_28_31
    d/dt(tij_29_29) <- (rw_29_29 < -0.5) * (kinfect_super * ti_29 * g_29) - kdeath_infected * tij_29_29
    d/dt(tij_29_30) <- (rw_29_30 < -0.5) * (kinfect_super * (ti_29 * g_30 + ti_30 * g_29)) - kdeath_infected * tij_29_30
    d/dt(tij_29_31) <- (rw_29_31 < -0.5) * (kinfect_super * (ti_29 * g_31 + ti_31 * g_29)) - kdeath_infected * tij_29_31
    d/dt(tij_30_30) <- (rw_30_30 < -0.5) * (kinfect_super * ti_30 * g_30) - kdeath_infected * tij_30_30
    d/dt(tij_30_31) <- (rw_30_31 < -0.5) * (kinfect_super * (ti_30 * g_31 + ti_31 * g_30)) - kdeath_infected * tij_30_31
    d/dt(tij_31_31) <- (rw_31_31 < -0.5) * (kinfect_super * ti_31 * g_31) - kdeath_infected * tij_31_31

    # ---- infectious virions (homozygous v_ii and heterozygous v_ij) ----
    d/dt(v_0_0) <- (1 - eps_m0) * n_burst * kdeath_infected * (ti_0 + tij_0_0 + 0.25*(tij_0_1 + tij_0_2 + tij_0_3 + tij_0_4 + tij_0_5 + tij_0_6 + tij_0_7 + tij_0_8 + tij_0_9 + tij_0_10 + tij_0_11 + tij_0_12 + tij_0_13 + tij_0_14 + tij_0_15 + tij_0_16 + tij_0_17 + tij_0_18 + tij_0_19 + tij_0_20 + tij_0_21 + tij_0_22 + tij_0_23 + tij_0_24 + tij_0_25 + tij_0_26 + tij_0_27 + tij_0_28 + tij_0_29 + tij_0_30 + tij_0_31)) - kel_virus * v_0_0
    d/dt(v_0_1) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_1 - kel_virus * v_0_1
    d/dt(v_0_2) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_2 - kel_virus * v_0_2
    d/dt(v_0_3) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_3 - kel_virus * v_0_3
    d/dt(v_0_4) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_4 - kel_virus * v_0_4
    d/dt(v_0_5) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_5 - kel_virus * v_0_5
    d/dt(v_0_6) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_6 - kel_virus * v_0_6
    d/dt(v_0_7) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_7 - kel_virus * v_0_7
    d/dt(v_0_8) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_8 - kel_virus * v_0_8
    d/dt(v_0_9) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_9 - kel_virus * v_0_9
    d/dt(v_0_10) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_10 - kel_virus * v_0_10
    d/dt(v_0_11) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_11 - kel_virus * v_0_11
    d/dt(v_0_12) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_12 - kel_virus * v_0_12
    d/dt(v_0_13) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_13 - kel_virus * v_0_13
    d/dt(v_0_14) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_14 - kel_virus * v_0_14
    d/dt(v_0_15) <- (1 - 0.5*(eps_m0 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_0_15 - kel_virus * v_0_15
    d/dt(v_0_16) <- (1 - 0.5*(eps_m0 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_0_16 - kel_virus * v_0_16
    d/dt(v_0_17) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_17 - kel_virus * v_0_17
    d/dt(v_0_18) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_18 - kel_virus * v_0_18
    d/dt(v_0_19) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_19 - kel_virus * v_0_19
    d/dt(v_0_20) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_20 - kel_virus * v_0_20
    d/dt(v_0_21) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_21 - kel_virus * v_0_21
    d/dt(v_0_22) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_22 - kel_virus * v_0_22
    d/dt(v_0_23) <- (1 - 0.5*(eps_m0 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_0_23 - kel_virus * v_0_23
    d/dt(v_0_24) <- (1 - 0.5*(eps_m0 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_0_24 - kel_virus * v_0_24
    d/dt(v_0_25) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_25 - kel_virus * v_0_25
    d/dt(v_0_26) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_26 - kel_virus * v_0_26
    d/dt(v_0_27) <- (1 - 0.5*(eps_m0 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_0_27 - kel_virus * v_0_27
    d/dt(v_0_28) <- (1 - 0.5*(eps_m0 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_0_28 - kel_virus * v_0_28
    d/dt(v_0_29) <- (1 - 0.5*(eps_m0 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_0_29 - kel_virus * v_0_29
    d/dt(v_0_30) <- (1 - 0.5*(eps_m0 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_0_30 - kel_virus * v_0_30
    d/dt(v_0_31) <- (1 - 0.5*(eps_m0 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_0_31 - kel_virus * v_0_31
    d/dt(v_1_1) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_1 + tij_1_1 + 0.25*(tij_0_1 + tij_1_2 + tij_1_3 + tij_1_4 + tij_1_5 + tij_1_6 + tij_1_7 + tij_1_8 + tij_1_9 + tij_1_10 + tij_1_11 + tij_1_12 + tij_1_13 + tij_1_14 + tij_1_15 + tij_1_16 + tij_1_17 + tij_1_18 + tij_1_19 + tij_1_20 + tij_1_21 + tij_1_22 + tij_1_23 + tij_1_24 + tij_1_25 + tij_1_26 + tij_1_27 + tij_1_28 + tij_1_29 + tij_1_30 + tij_1_31)) - kel_virus * v_1_1
    d/dt(v_1_2) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_1_2 - kel_virus * v_1_2
    d/dt(v_1_3) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_3 - kel_virus * v_1_3
    d/dt(v_1_4) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_1_4 - kel_virus * v_1_4
    d/dt(v_1_5) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_5 - kel_virus * v_1_5
    d/dt(v_1_6) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_6 - kel_virus * v_1_6
    d/dt(v_1_7) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_7 - kel_virus * v_1_7
    d/dt(v_1_8) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_1_8 - kel_virus * v_1_8
    d/dt(v_1_9) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_9 - kel_virus * v_1_9
    d/dt(v_1_10) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_10 - kel_virus * v_1_10
    d/dt(v_1_11) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_11 - kel_virus * v_1_11
    d/dt(v_1_12) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_12 - kel_virus * v_1_12
    d/dt(v_1_13) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_13 - kel_virus * v_1_13
    d/dt(v_1_14) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_14 - kel_virus * v_1_14
    d/dt(v_1_15) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_1_15 - kel_virus * v_1_15
    d/dt(v_1_16) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_1_16 - kel_virus * v_1_16
    d/dt(v_1_17) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_17 - kel_virus * v_1_17
    d/dt(v_1_18) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_18 - kel_virus * v_1_18
    d/dt(v_1_19) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_19 - kel_virus * v_1_19
    d/dt(v_1_20) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_20 - kel_virus * v_1_20
    d/dt(v_1_21) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_21 - kel_virus * v_1_21
    d/dt(v_1_22) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_22 - kel_virus * v_1_22
    d/dt(v_1_23) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_1_23 - kel_virus * v_1_23
    d/dt(v_1_24) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_1_24 - kel_virus * v_1_24
    d/dt(v_1_25) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_25 - kel_virus * v_1_25
    d/dt(v_1_26) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_26 - kel_virus * v_1_26
    d/dt(v_1_27) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_1_27 - kel_virus * v_1_27
    d/dt(v_1_28) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_1_28 - kel_virus * v_1_28
    d/dt(v_1_29) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_1_29 - kel_virus * v_1_29
    d/dt(v_1_30) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_1_30 - kel_virus * v_1_30
    d/dt(v_1_31) <- (1 - 0.5*(eps_m1 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_1_31 - kel_virus * v_1_31
    d/dt(v_2_2) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_2 + tij_2_2 + 0.25*(tij_0_2 + tij_1_2 + tij_2_3 + tij_2_4 + tij_2_5 + tij_2_6 + tij_2_7 + tij_2_8 + tij_2_9 + tij_2_10 + tij_2_11 + tij_2_12 + tij_2_13 + tij_2_14 + tij_2_15 + tij_2_16 + tij_2_17 + tij_2_18 + tij_2_19 + tij_2_20 + tij_2_21 + tij_2_22 + tij_2_23 + tij_2_24 + tij_2_25 + tij_2_26 + tij_2_27 + tij_2_28 + tij_2_29 + tij_2_30 + tij_2_31)) - kel_virus * v_2_2
    d/dt(v_2_3) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_3 - kel_virus * v_2_3
    d/dt(v_2_4) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_2_4 - kel_virus * v_2_4
    d/dt(v_2_5) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_5 - kel_virus * v_2_5
    d/dt(v_2_6) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_6 - kel_virus * v_2_6
    d/dt(v_2_7) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_7 - kel_virus * v_2_7
    d/dt(v_2_8) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_2_8 - kel_virus * v_2_8
    d/dt(v_2_9) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_9 - kel_virus * v_2_9
    d/dt(v_2_10) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_10 - kel_virus * v_2_10
    d/dt(v_2_11) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_11 - kel_virus * v_2_11
    d/dt(v_2_12) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_12 - kel_virus * v_2_12
    d/dt(v_2_13) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_13 - kel_virus * v_2_13
    d/dt(v_2_14) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_14 - kel_virus * v_2_14
    d/dt(v_2_15) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_2_15 - kel_virus * v_2_15
    d/dt(v_2_16) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_2_16 - kel_virus * v_2_16
    d/dt(v_2_17) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_17 - kel_virus * v_2_17
    d/dt(v_2_18) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_18 - kel_virus * v_2_18
    d/dt(v_2_19) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_19 - kel_virus * v_2_19
    d/dt(v_2_20) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_20 - kel_virus * v_2_20
    d/dt(v_2_21) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_21 - kel_virus * v_2_21
    d/dt(v_2_22) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_22 - kel_virus * v_2_22
    d/dt(v_2_23) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_2_23 - kel_virus * v_2_23
    d/dt(v_2_24) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_2_24 - kel_virus * v_2_24
    d/dt(v_2_25) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_25 - kel_virus * v_2_25
    d/dt(v_2_26) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_26 - kel_virus * v_2_26
    d/dt(v_2_27) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_2_27 - kel_virus * v_2_27
    d/dt(v_2_28) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_2_28 - kel_virus * v_2_28
    d/dt(v_2_29) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_2_29 - kel_virus * v_2_29
    d/dt(v_2_30) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_2_30 - kel_virus * v_2_30
    d/dt(v_2_31) <- (1 - 0.5*(eps_m1 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_2_31 - kel_virus * v_2_31
    d/dt(v_3_3) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_3 + tij_3_3 + 0.25*(tij_0_3 + tij_1_3 + tij_2_3 + tij_3_4 + tij_3_5 + tij_3_6 + tij_3_7 + tij_3_8 + tij_3_9 + tij_3_10 + tij_3_11 + tij_3_12 + tij_3_13 + tij_3_14 + tij_3_15 + tij_3_16 + tij_3_17 + tij_3_18 + tij_3_19 + tij_3_20 + tij_3_21 + tij_3_22 + tij_3_23 + tij_3_24 + tij_3_25 + tij_3_26 + tij_3_27 + tij_3_28 + tij_3_29 + tij_3_30 + tij_3_31)) - kel_virus * v_3_3
    d/dt(v_3_4) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_3_4 - kel_virus * v_3_4
    d/dt(v_3_5) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_5 - kel_virus * v_3_5
    d/dt(v_3_6) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_6 - kel_virus * v_3_6
    d/dt(v_3_7) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_7 - kel_virus * v_3_7
    d/dt(v_3_8) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_3_8 - kel_virus * v_3_8
    d/dt(v_3_9) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_9 - kel_virus * v_3_9
    d/dt(v_3_10) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_10 - kel_virus * v_3_10
    d/dt(v_3_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_11 - kel_virus * v_3_11
    d/dt(v_3_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_12 - kel_virus * v_3_12
    d/dt(v_3_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_13 - kel_virus * v_3_13
    d/dt(v_3_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_14 - kel_virus * v_3_14
    d/dt(v_3_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_3_15 - kel_virus * v_3_15
    d/dt(v_3_16) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_3_16 - kel_virus * v_3_16
    d/dt(v_3_17) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_17 - kel_virus * v_3_17
    d/dt(v_3_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_18 - kel_virus * v_3_18
    d/dt(v_3_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_19 - kel_virus * v_3_19
    d/dt(v_3_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_20 - kel_virus * v_3_20
    d/dt(v_3_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_21 - kel_virus * v_3_21
    d/dt(v_3_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_22 - kel_virus * v_3_22
    d/dt(v_3_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_3_23 - kel_virus * v_3_23
    d/dt(v_3_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_3_24 - kel_virus * v_3_24
    d/dt(v_3_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_25 - kel_virus * v_3_25
    d/dt(v_3_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_26 - kel_virus * v_3_26
    d/dt(v_3_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_3_27 - kel_virus * v_3_27
    d/dt(v_3_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_3_28 - kel_virus * v_3_28
    d/dt(v_3_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_3_29 - kel_virus * v_3_29
    d/dt(v_3_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_3_30 - kel_virus * v_3_30
    d/dt(v_3_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_3_31 - kel_virus * v_3_31
    d/dt(v_4_4) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_4 + tij_4_4 + 0.25*(tij_0_4 + tij_1_4 + tij_2_4 + tij_3_4 + tij_4_5 + tij_4_6 + tij_4_7 + tij_4_8 + tij_4_9 + tij_4_10 + tij_4_11 + tij_4_12 + tij_4_13 + tij_4_14 + tij_4_15 + tij_4_16 + tij_4_17 + tij_4_18 + tij_4_19 + tij_4_20 + tij_4_21 + tij_4_22 + tij_4_23 + tij_4_24 + tij_4_25 + tij_4_26 + tij_4_27 + tij_4_28 + tij_4_29 + tij_4_30 + tij_4_31)) - kel_virus * v_4_4
    d/dt(v_4_5) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_5 - kel_virus * v_4_5
    d/dt(v_4_6) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_6 - kel_virus * v_4_6
    d/dt(v_4_7) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_7 - kel_virus * v_4_7
    d/dt(v_4_8) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_4_8 - kel_virus * v_4_8
    d/dt(v_4_9) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_9 - kel_virus * v_4_9
    d/dt(v_4_10) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_10 - kel_virus * v_4_10
    d/dt(v_4_11) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_11 - kel_virus * v_4_11
    d/dt(v_4_12) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_12 - kel_virus * v_4_12
    d/dt(v_4_13) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_13 - kel_virus * v_4_13
    d/dt(v_4_14) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_14 - kel_virus * v_4_14
    d/dt(v_4_15) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_4_15 - kel_virus * v_4_15
    d/dt(v_4_16) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_4_16 - kel_virus * v_4_16
    d/dt(v_4_17) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_17 - kel_virus * v_4_17
    d/dt(v_4_18) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_18 - kel_virus * v_4_18
    d/dt(v_4_19) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_19 - kel_virus * v_4_19
    d/dt(v_4_20) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_20 - kel_virus * v_4_20
    d/dt(v_4_21) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_21 - kel_virus * v_4_21
    d/dt(v_4_22) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_22 - kel_virus * v_4_22
    d/dt(v_4_23) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_4_23 - kel_virus * v_4_23
    d/dt(v_4_24) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_4_24 - kel_virus * v_4_24
    d/dt(v_4_25) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_25 - kel_virus * v_4_25
    d/dt(v_4_26) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_26 - kel_virus * v_4_26
    d/dt(v_4_27) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_4_27 - kel_virus * v_4_27
    d/dt(v_4_28) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_4_28 - kel_virus * v_4_28
    d/dt(v_4_29) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_4_29 - kel_virus * v_4_29
    d/dt(v_4_30) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_4_30 - kel_virus * v_4_30
    d/dt(v_4_31) <- (1 - 0.5*(eps_m1 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_4_31 - kel_virus * v_4_31
    d/dt(v_5_5) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_5 + tij_5_5 + 0.25*(tij_0_5 + tij_1_5 + tij_2_5 + tij_3_5 + tij_4_5 + tij_5_6 + tij_5_7 + tij_5_8 + tij_5_9 + tij_5_10 + tij_5_11 + tij_5_12 + tij_5_13 + tij_5_14 + tij_5_15 + tij_5_16 + tij_5_17 + tij_5_18 + tij_5_19 + tij_5_20 + tij_5_21 + tij_5_22 + tij_5_23 + tij_5_24 + tij_5_25 + tij_5_26 + tij_5_27 + tij_5_28 + tij_5_29 + tij_5_30 + tij_5_31)) - kel_virus * v_5_5
    d/dt(v_5_6) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_6 - kel_virus * v_5_6
    d/dt(v_5_7) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_7 - kel_virus * v_5_7
    d/dt(v_5_8) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_5_8 - kel_virus * v_5_8
    d/dt(v_5_9) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_9 - kel_virus * v_5_9
    d/dt(v_5_10) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_10 - kel_virus * v_5_10
    d/dt(v_5_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_11 - kel_virus * v_5_11
    d/dt(v_5_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_12 - kel_virus * v_5_12
    d/dt(v_5_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_13 - kel_virus * v_5_13
    d/dt(v_5_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_14 - kel_virus * v_5_14
    d/dt(v_5_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_5_15 - kel_virus * v_5_15
    d/dt(v_5_16) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_5_16 - kel_virus * v_5_16
    d/dt(v_5_17) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_17 - kel_virus * v_5_17
    d/dt(v_5_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_18 - kel_virus * v_5_18
    d/dt(v_5_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_19 - kel_virus * v_5_19
    d/dt(v_5_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_20 - kel_virus * v_5_20
    d/dt(v_5_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_21 - kel_virus * v_5_21
    d/dt(v_5_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_22 - kel_virus * v_5_22
    d/dt(v_5_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_5_23 - kel_virus * v_5_23
    d/dt(v_5_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_5_24 - kel_virus * v_5_24
    d/dt(v_5_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_25 - kel_virus * v_5_25
    d/dt(v_5_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_26 - kel_virus * v_5_26
    d/dt(v_5_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_5_27 - kel_virus * v_5_27
    d/dt(v_5_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_5_28 - kel_virus * v_5_28
    d/dt(v_5_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_5_29 - kel_virus * v_5_29
    d/dt(v_5_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_5_30 - kel_virus * v_5_30
    d/dt(v_5_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_5_31 - kel_virus * v_5_31
    d/dt(v_6_6) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_6 + tij_6_6 + 0.25*(tij_0_6 + tij_1_6 + tij_2_6 + tij_3_6 + tij_4_6 + tij_5_6 + tij_6_7 + tij_6_8 + tij_6_9 + tij_6_10 + tij_6_11 + tij_6_12 + tij_6_13 + tij_6_14 + tij_6_15 + tij_6_16 + tij_6_17 + tij_6_18 + tij_6_19 + tij_6_20 + tij_6_21 + tij_6_22 + tij_6_23 + tij_6_24 + tij_6_25 + tij_6_26 + tij_6_27 + tij_6_28 + tij_6_29 + tij_6_30 + tij_6_31)) - kel_virus * v_6_6
    d/dt(v_6_7) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_7 - kel_virus * v_6_7
    d/dt(v_6_8) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_6_8 - kel_virus * v_6_8
    d/dt(v_6_9) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_9 - kel_virus * v_6_9
    d/dt(v_6_10) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_10 - kel_virus * v_6_10
    d/dt(v_6_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_11 - kel_virus * v_6_11
    d/dt(v_6_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_12 - kel_virus * v_6_12
    d/dt(v_6_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_13 - kel_virus * v_6_13
    d/dt(v_6_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_14 - kel_virus * v_6_14
    d/dt(v_6_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_6_15 - kel_virus * v_6_15
    d/dt(v_6_16) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_6_16 - kel_virus * v_6_16
    d/dt(v_6_17) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_17 - kel_virus * v_6_17
    d/dt(v_6_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_18 - kel_virus * v_6_18
    d/dt(v_6_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_19 - kel_virus * v_6_19
    d/dt(v_6_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_20 - kel_virus * v_6_20
    d/dt(v_6_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_21 - kel_virus * v_6_21
    d/dt(v_6_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_22 - kel_virus * v_6_22
    d/dt(v_6_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_6_23 - kel_virus * v_6_23
    d/dt(v_6_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_24 - kel_virus * v_6_24
    d/dt(v_6_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_25 - kel_virus * v_6_25
    d/dt(v_6_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_26 - kel_virus * v_6_26
    d/dt(v_6_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_6_27 - kel_virus * v_6_27
    d/dt(v_6_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_28 - kel_virus * v_6_28
    d/dt(v_6_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_6_29 - kel_virus * v_6_29
    d/dt(v_6_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_6_30 - kel_virus * v_6_30
    d/dt(v_6_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_6_31 - kel_virus * v_6_31
    d/dt(v_7_7) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_7 + tij_7_7 + 0.25*(tij_0_7 + tij_1_7 + tij_2_7 + tij_3_7 + tij_4_7 + tij_5_7 + tij_6_7 + tij_7_8 + tij_7_9 + tij_7_10 + tij_7_11 + tij_7_12 + tij_7_13 + tij_7_14 + tij_7_15 + tij_7_16 + tij_7_17 + tij_7_18 + tij_7_19 + tij_7_20 + tij_7_21 + tij_7_22 + tij_7_23 + tij_7_24 + tij_7_25 + tij_7_26 + tij_7_27 + tij_7_28 + tij_7_29 + tij_7_30 + tij_7_31)) - kel_virus * v_7_7
    d/dt(v_7_8) <- (1 - 0.5*(eps_m3 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_7_8 - kel_virus * v_7_8
    d/dt(v_7_9) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_9 - kel_virus * v_7_9
    d/dt(v_7_10) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_10 - kel_virus * v_7_10
    d/dt(v_7_11) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_11 - kel_virus * v_7_11
    d/dt(v_7_12) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_12 - kel_virus * v_7_12
    d/dt(v_7_13) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_13 - kel_virus * v_7_13
    d/dt(v_7_14) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_14 - kel_virus * v_7_14
    d/dt(v_7_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_7_15 - kel_virus * v_7_15
    d/dt(v_7_16) <- (1 - 0.5*(eps_m3 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_7_16 - kel_virus * v_7_16
    d/dt(v_7_17) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_17 - kel_virus * v_7_17
    d/dt(v_7_18) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_18 - kel_virus * v_7_18
    d/dt(v_7_19) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_19 - kel_virus * v_7_19
    d/dt(v_7_20) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_20 - kel_virus * v_7_20
    d/dt(v_7_21) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_21 - kel_virus * v_7_21
    d/dt(v_7_22) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_22 - kel_virus * v_7_22
    d/dt(v_7_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_7_23 - kel_virus * v_7_23
    d/dt(v_7_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_24 - kel_virus * v_7_24
    d/dt(v_7_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_25 - kel_virus * v_7_25
    d/dt(v_7_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_26 - kel_virus * v_7_26
    d/dt(v_7_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_7_27 - kel_virus * v_7_27
    d/dt(v_7_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_28 - kel_virus * v_7_28
    d/dt(v_7_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_7_29 - kel_virus * v_7_29
    d/dt(v_7_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_7_30 - kel_virus * v_7_30
    d/dt(v_7_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_7_31 - kel_virus * v_7_31
    d/dt(v_8_8) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_8 + tij_8_8 + 0.25*(tij_0_8 + tij_1_8 + tij_2_8 + tij_3_8 + tij_4_8 + tij_5_8 + tij_6_8 + tij_7_8 + tij_8_9 + tij_8_10 + tij_8_11 + tij_8_12 + tij_8_13 + tij_8_14 + tij_8_15 + tij_8_16 + tij_8_17 + tij_8_18 + tij_8_19 + tij_8_20 + tij_8_21 + tij_8_22 + tij_8_23 + tij_8_24 + tij_8_25 + tij_8_26 + tij_8_27 + tij_8_28 + tij_8_29 + tij_8_30 + tij_8_31)) - kel_virus * v_8_8
    d/dt(v_8_9) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_9 - kel_virus * v_8_9
    d/dt(v_8_10) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_10 - kel_virus * v_8_10
    d/dt(v_8_11) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_11 - kel_virus * v_8_11
    d/dt(v_8_12) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_12 - kel_virus * v_8_12
    d/dt(v_8_13) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_13 - kel_virus * v_8_13
    d/dt(v_8_14) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_14 - kel_virus * v_8_14
    d/dt(v_8_15) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_8_15 - kel_virus * v_8_15
    d/dt(v_8_16) <- (1 - 0.5*(eps_m1 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_8_16 - kel_virus * v_8_16
    d/dt(v_8_17) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_17 - kel_virus * v_8_17
    d/dt(v_8_18) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_18 - kel_virus * v_8_18
    d/dt(v_8_19) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_19 - kel_virus * v_8_19
    d/dt(v_8_20) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_20 - kel_virus * v_8_20
    d/dt(v_8_21) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_21 - kel_virus * v_8_21
    d/dt(v_8_22) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_22 - kel_virus * v_8_22
    d/dt(v_8_23) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_8_23 - kel_virus * v_8_23
    d/dt(v_8_24) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_24 - kel_virus * v_8_24
    d/dt(v_8_25) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_25 - kel_virus * v_8_25
    d/dt(v_8_26) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_26 - kel_virus * v_8_26
    d/dt(v_8_27) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_8_27 - kel_virus * v_8_27
    d/dt(v_8_28) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_28 - kel_virus * v_8_28
    d/dt(v_8_29) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_8_29 - kel_virus * v_8_29
    d/dt(v_8_30) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_8_30 - kel_virus * v_8_30
    d/dt(v_8_31) <- (1 - 0.5*(eps_m1 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_8_31 - kel_virus * v_8_31
    d/dt(v_9_9) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_9 + tij_9_9 + 0.25*(tij_0_9 + tij_1_9 + tij_2_9 + tij_3_9 + tij_4_9 + tij_5_9 + tij_6_9 + tij_7_9 + tij_8_9 + tij_9_10 + tij_9_11 + tij_9_12 + tij_9_13 + tij_9_14 + tij_9_15 + tij_9_16 + tij_9_17 + tij_9_18 + tij_9_19 + tij_9_20 + tij_9_21 + tij_9_22 + tij_9_23 + tij_9_24 + tij_9_25 + tij_9_26 + tij_9_27 + tij_9_28 + tij_9_29 + tij_9_30 + tij_9_31)) - kel_virus * v_9_9
    d/dt(v_9_10) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_10 - kel_virus * v_9_10
    d/dt(v_9_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_11 - kel_virus * v_9_11
    d/dt(v_9_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_12 - kel_virus * v_9_12
    d/dt(v_9_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_13 - kel_virus * v_9_13
    d/dt(v_9_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_14 - kel_virus * v_9_14
    d/dt(v_9_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_9_15 - kel_virus * v_9_15
    d/dt(v_9_16) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_9_16 - kel_virus * v_9_16
    d/dt(v_9_17) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_17 - kel_virus * v_9_17
    d/dt(v_9_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_18 - kel_virus * v_9_18
    d/dt(v_9_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_19 - kel_virus * v_9_19
    d/dt(v_9_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_20 - kel_virus * v_9_20
    d/dt(v_9_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_21 - kel_virus * v_9_21
    d/dt(v_9_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_22 - kel_virus * v_9_22
    d/dt(v_9_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_9_23 - kel_virus * v_9_23
    d/dt(v_9_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_24 - kel_virus * v_9_24
    d/dt(v_9_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_25 - kel_virus * v_9_25
    d/dt(v_9_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_26 - kel_virus * v_9_26
    d/dt(v_9_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_9_27 - kel_virus * v_9_27
    d/dt(v_9_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_28 - kel_virus * v_9_28
    d/dt(v_9_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_9_29 - kel_virus * v_9_29
    d/dt(v_9_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_9_30 - kel_virus * v_9_30
    d/dt(v_9_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_9_31 - kel_virus * v_9_31
    d/dt(v_10_10) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_10 + tij_10_10 + 0.25*(tij_0_10 + tij_1_10 + tij_2_10 + tij_3_10 + tij_4_10 + tij_5_10 + tij_6_10 + tij_7_10 + tij_8_10 + tij_9_10 + tij_10_11 + tij_10_12 + tij_10_13 + tij_10_14 + tij_10_15 + tij_10_16 + tij_10_17 + tij_10_18 + tij_10_19 + tij_10_20 + tij_10_21 + tij_10_22 + tij_10_23 + tij_10_24 + tij_10_25 + tij_10_26 + tij_10_27 + tij_10_28 + tij_10_29 + tij_10_30 + tij_10_31)) - kel_virus * v_10_10
    d/dt(v_10_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_11 - kel_virus * v_10_11
    d/dt(v_10_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_10_12 - kel_virus * v_10_12
    d/dt(v_10_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_13 - kel_virus * v_10_13
    d/dt(v_10_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_14 - kel_virus * v_10_14
    d/dt(v_10_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_10_15 - kel_virus * v_10_15
    d/dt(v_10_16) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_10_16 - kel_virus * v_10_16
    d/dt(v_10_17) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_10_17 - kel_virus * v_10_17
    d/dt(v_10_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_10_18 - kel_virus * v_10_18
    d/dt(v_10_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_19 - kel_virus * v_10_19
    d/dt(v_10_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_10_20 - kel_virus * v_10_20
    d/dt(v_10_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_21 - kel_virus * v_10_21
    d/dt(v_10_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_22 - kel_virus * v_10_22
    d/dt(v_10_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_10_23 - kel_virus * v_10_23
    d/dt(v_10_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_10_24 - kel_virus * v_10_24
    d/dt(v_10_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_25 - kel_virus * v_10_25
    d/dt(v_10_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_26 - kel_virus * v_10_26
    d/dt(v_10_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_10_27 - kel_virus * v_10_27
    d/dt(v_10_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_28 - kel_virus * v_10_28
    d/dt(v_10_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_10_29 - kel_virus * v_10_29
    d/dt(v_10_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_10_30 - kel_virus * v_10_30
    d/dt(v_10_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_10_31 - kel_virus * v_10_31
    d/dt(v_11_11) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_11 + tij_11_11 + 0.25*(tij_0_11 + tij_1_11 + tij_2_11 + tij_3_11 + tij_4_11 + tij_5_11 + tij_6_11 + tij_7_11 + tij_8_11 + tij_9_11 + tij_10_11 + tij_11_12 + tij_11_13 + tij_11_14 + tij_11_15 + tij_11_16 + tij_11_17 + tij_11_18 + tij_11_19 + tij_11_20 + tij_11_21 + tij_11_22 + tij_11_23 + tij_11_24 + tij_11_25 + tij_11_26 + tij_11_27 + tij_11_28 + tij_11_29 + tij_11_30 + tij_11_31)) - kel_virus * v_11_11
    d/dt(v_11_12) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_11_12 - kel_virus * v_11_12
    d/dt(v_11_13) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_13 - kel_virus * v_11_13
    d/dt(v_11_14) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_14 - kel_virus * v_11_14
    d/dt(v_11_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_11_15 - kel_virus * v_11_15
    d/dt(v_11_16) <- (1 - 0.5*(eps_m3 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_11_16 - kel_virus * v_11_16
    d/dt(v_11_17) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_11_17 - kel_virus * v_11_17
    d/dt(v_11_18) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_11_18 - kel_virus * v_11_18
    d/dt(v_11_19) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_19 - kel_virus * v_11_19
    d/dt(v_11_20) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_11_20 - kel_virus * v_11_20
    d/dt(v_11_21) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_21 - kel_virus * v_11_21
    d/dt(v_11_22) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_22 - kel_virus * v_11_22
    d/dt(v_11_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_11_23 - kel_virus * v_11_23
    d/dt(v_11_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_11_24 - kel_virus * v_11_24
    d/dt(v_11_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_25 - kel_virus * v_11_25
    d/dt(v_11_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_26 - kel_virus * v_11_26
    d/dt(v_11_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_11_27 - kel_virus * v_11_27
    d/dt(v_11_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_28 - kel_virus * v_11_28
    d/dt(v_11_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_11_29 - kel_virus * v_11_29
    d/dt(v_11_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_11_30 - kel_virus * v_11_30
    d/dt(v_11_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_11_31 - kel_virus * v_11_31
    d/dt(v_12_12) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_12 + tij_12_12 + 0.25*(tij_0_12 + tij_1_12 + tij_2_12 + tij_3_12 + tij_4_12 + tij_5_12 + tij_6_12 + tij_7_12 + tij_8_12 + tij_9_12 + tij_10_12 + tij_11_12 + tij_12_13 + tij_12_14 + tij_12_15 + tij_12_16 + tij_12_17 + tij_12_18 + tij_12_19 + tij_12_20 + tij_12_21 + tij_12_22 + tij_12_23 + tij_12_24 + tij_12_25 + tij_12_26 + tij_12_27 + tij_12_28 + tij_12_29 + tij_12_30 + tij_12_31)) - kel_virus * v_12_12
    d/dt(v_12_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_13 - kel_virus * v_12_13
    d/dt(v_12_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_14 - kel_virus * v_12_14
    d/dt(v_12_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_12_15 - kel_virus * v_12_15
    d/dt(v_12_16) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_12_16 - kel_virus * v_12_16
    d/dt(v_12_17) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_12_17 - kel_virus * v_12_17
    d/dt(v_12_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_12_18 - kel_virus * v_12_18
    d/dt(v_12_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_19 - kel_virus * v_12_19
    d/dt(v_12_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_12_20 - kel_virus * v_12_20
    d/dt(v_12_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_21 - kel_virus * v_12_21
    d/dt(v_12_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_22 - kel_virus * v_12_22
    d/dt(v_12_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_12_23 - kel_virus * v_12_23
    d/dt(v_12_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_12_24 - kel_virus * v_12_24
    d/dt(v_12_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_25 - kel_virus * v_12_25
    d/dt(v_12_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_26 - kel_virus * v_12_26
    d/dt(v_12_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_12_27 - kel_virus * v_12_27
    d/dt(v_12_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_28 - kel_virus * v_12_28
    d/dt(v_12_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_12_29 - kel_virus * v_12_29
    d/dt(v_12_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_12_30 - kel_virus * v_12_30
    d/dt(v_12_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_12_31 - kel_virus * v_12_31
    d/dt(v_13_13) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_13 + tij_13_13 + 0.25*(tij_0_13 + tij_1_13 + tij_2_13 + tij_3_13 + tij_4_13 + tij_5_13 + tij_6_13 + tij_7_13 + tij_8_13 + tij_9_13 + tij_10_13 + tij_11_13 + tij_12_13 + tij_13_14 + tij_13_15 + tij_13_16 + tij_13_17 + tij_13_18 + tij_13_19 + tij_13_20 + tij_13_21 + tij_13_22 + tij_13_23 + tij_13_24 + tij_13_25 + tij_13_26 + tij_13_27 + tij_13_28 + tij_13_29 + tij_13_30 + tij_13_31)) - kel_virus * v_13_13
    d/dt(v_13_14) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_14 - kel_virus * v_13_14
    d/dt(v_13_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_13_15 - kel_virus * v_13_15
    d/dt(v_13_16) <- (1 - 0.5*(eps_m3 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_13_16 - kel_virus * v_13_16
    d/dt(v_13_17) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_13_17 - kel_virus * v_13_17
    d/dt(v_13_18) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_13_18 - kel_virus * v_13_18
    d/dt(v_13_19) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_19 - kel_virus * v_13_19
    d/dt(v_13_20) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_13_20 - kel_virus * v_13_20
    d/dt(v_13_21) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_21 - kel_virus * v_13_21
    d/dt(v_13_22) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_22 - kel_virus * v_13_22
    d/dt(v_13_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_13_23 - kel_virus * v_13_23
    d/dt(v_13_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_13_24 - kel_virus * v_13_24
    d/dt(v_13_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_25 - kel_virus * v_13_25
    d/dt(v_13_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_26 - kel_virus * v_13_26
    d/dt(v_13_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_13_27 - kel_virus * v_13_27
    d/dt(v_13_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_28 - kel_virus * v_13_28
    d/dt(v_13_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_13_29 - kel_virus * v_13_29
    d/dt(v_13_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_13_30 - kel_virus * v_13_30
    d/dt(v_13_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_13_31 - kel_virus * v_13_31
    d/dt(v_14_14) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_14 + tij_14_14 + 0.25*(tij_0_14 + tij_1_14 + tij_2_14 + tij_3_14 + tij_4_14 + tij_5_14 + tij_6_14 + tij_7_14 + tij_8_14 + tij_9_14 + tij_10_14 + tij_11_14 + tij_12_14 + tij_13_14 + tij_14_15 + tij_14_16 + tij_14_17 + tij_14_18 + tij_14_19 + tij_14_20 + tij_14_21 + tij_14_22 + tij_14_23 + tij_14_24 + tij_14_25 + tij_14_26 + tij_14_27 + tij_14_28 + tij_14_29 + tij_14_30 + tij_14_31)) - kel_virus * v_14_14
    d/dt(v_14_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_14_15 - kel_virus * v_14_15
    d/dt(v_14_16) <- (1 - 0.5*(eps_m3 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_14_16 - kel_virus * v_14_16
    d/dt(v_14_17) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_14_17 - kel_virus * v_14_17
    d/dt(v_14_18) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_14_18 - kel_virus * v_14_18
    d/dt(v_14_19) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_14_19 - kel_virus * v_14_19
    d/dt(v_14_20) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_14_20 - kel_virus * v_14_20
    d/dt(v_14_21) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_14_21 - kel_virus * v_14_21
    d/dt(v_14_22) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_14_22 - kel_virus * v_14_22
    d/dt(v_14_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_14_23 - kel_virus * v_14_23
    d/dt(v_14_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_14_24 - kel_virus * v_14_24
    d/dt(v_14_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_14_25 - kel_virus * v_14_25
    d/dt(v_14_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_14_26 - kel_virus * v_14_26
    d/dt(v_14_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_14_27 - kel_virus * v_14_27
    d/dt(v_14_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_14_28 - kel_virus * v_14_28
    d/dt(v_14_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_14_29 - kel_virus * v_14_29
    d/dt(v_14_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_14_30 - kel_virus * v_14_30
    d/dt(v_14_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_14_31 - kel_virus * v_14_31
    d/dt(v_15_15) <- (1 - eps_m4) * n_burst * kdeath_infected * (ti_15 + tij_15_15 + 0.25*(tij_0_15 + tij_1_15 + tij_2_15 + tij_3_15 + tij_4_15 + tij_5_15 + tij_6_15 + tij_7_15 + tij_8_15 + tij_9_15 + tij_10_15 + tij_11_15 + tij_12_15 + tij_13_15 + tij_14_15 + tij_15_16 + tij_15_17 + tij_15_18 + tij_15_19 + tij_15_20 + tij_15_21 + tij_15_22 + tij_15_23 + tij_15_24 + tij_15_25 + tij_15_26 + tij_15_27 + tij_15_28 + tij_15_29 + tij_15_30 + tij_15_31)) - kel_virus * v_15_15
    d/dt(v_15_16) <- (1 - 0.5*(eps_m4 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_15_16 - kel_virus * v_15_16
    d/dt(v_15_17) <- (1 - 0.5*(eps_m4 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_15_17 - kel_virus * v_15_17
    d/dt(v_15_18) <- (1 - 0.5*(eps_m4 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_15_18 - kel_virus * v_15_18
    d/dt(v_15_19) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_15_19 - kel_virus * v_15_19
    d/dt(v_15_20) <- (1 - 0.5*(eps_m4 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_15_20 - kel_virus * v_15_20
    d/dt(v_15_21) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_15_21 - kel_virus * v_15_21
    d/dt(v_15_22) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_15_22 - kel_virus * v_15_22
    d/dt(v_15_23) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_15_23 - kel_virus * v_15_23
    d/dt(v_15_24) <- (1 - 0.5*(eps_m4 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_15_24 - kel_virus * v_15_24
    d/dt(v_15_25) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_15_25 - kel_virus * v_15_25
    d/dt(v_15_26) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_15_26 - kel_virus * v_15_26
    d/dt(v_15_27) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_15_27 - kel_virus * v_15_27
    d/dt(v_15_28) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_15_28 - kel_virus * v_15_28
    d/dt(v_15_29) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_15_29 - kel_virus * v_15_29
    d/dt(v_15_30) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_15_30 - kel_virus * v_15_30
    d/dt(v_15_31) <- (1 - 0.5*(eps_m4 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_15_31 - kel_virus * v_15_31
    d/dt(v_16_16) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_16 + tij_16_16 + 0.25*(tij_0_16 + tij_1_16 + tij_2_16 + tij_3_16 + tij_4_16 + tij_5_16 + tij_6_16 + tij_7_16 + tij_8_16 + tij_9_16 + tij_10_16 + tij_11_16 + tij_12_16 + tij_13_16 + tij_14_16 + tij_15_16 + tij_16_17 + tij_16_18 + tij_16_19 + tij_16_20 + tij_16_21 + tij_16_22 + tij_16_23 + tij_16_24 + tij_16_25 + tij_16_26 + tij_16_27 + tij_16_28 + tij_16_29 + tij_16_30 + tij_16_31)) - kel_virus * v_16_16
    d/dt(v_16_17) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_16_17 - kel_virus * v_16_17
    d/dt(v_16_18) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_16_18 - kel_virus * v_16_18
    d/dt(v_16_19) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_16_19 - kel_virus * v_16_19
    d/dt(v_16_20) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_16_20 - kel_virus * v_16_20
    d/dt(v_16_21) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_16_21 - kel_virus * v_16_21
    d/dt(v_16_22) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_16_22 - kel_virus * v_16_22
    d/dt(v_16_23) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_16_23 - kel_virus * v_16_23
    d/dt(v_16_24) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_16_24 - kel_virus * v_16_24
    d/dt(v_16_25) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_16_25 - kel_virus * v_16_25
    d/dt(v_16_26) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_16_26 - kel_virus * v_16_26
    d/dt(v_16_27) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_16_27 - kel_virus * v_16_27
    d/dt(v_16_28) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_16_28 - kel_virus * v_16_28
    d/dt(v_16_29) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_16_29 - kel_virus * v_16_29
    d/dt(v_16_30) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_16_30 - kel_virus * v_16_30
    d/dt(v_16_31) <- (1 - 0.5*(eps_m1 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_16_31 - kel_virus * v_16_31
    d/dt(v_17_17) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_17 + tij_17_17 + 0.25*(tij_0_17 + tij_1_17 + tij_2_17 + tij_3_17 + tij_4_17 + tij_5_17 + tij_6_17 + tij_7_17 + tij_8_17 + tij_9_17 + tij_10_17 + tij_11_17 + tij_12_17 + tij_13_17 + tij_14_17 + tij_15_17 + tij_16_17 + tij_17_18 + tij_17_19 + tij_17_20 + tij_17_21 + tij_17_22 + tij_17_23 + tij_17_24 + tij_17_25 + tij_17_26 + tij_17_27 + tij_17_28 + tij_17_29 + tij_17_30 + tij_17_31)) - kel_virus * v_17_17
    d/dt(v_17_18) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_17_18 - kel_virus * v_17_18
    d/dt(v_17_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_17_19 - kel_virus * v_17_19
    d/dt(v_17_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_17_20 - kel_virus * v_17_20
    d/dt(v_17_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_17_21 - kel_virus * v_17_21
    d/dt(v_17_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_17_22 - kel_virus * v_17_22
    d/dt(v_17_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_17_23 - kel_virus * v_17_23
    d/dt(v_17_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_17_24 - kel_virus * v_17_24
    d/dt(v_17_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_17_25 - kel_virus * v_17_25
    d/dt(v_17_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_17_26 - kel_virus * v_17_26
    d/dt(v_17_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_17_27 - kel_virus * v_17_27
    d/dt(v_17_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_17_28 - kel_virus * v_17_28
    d/dt(v_17_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_17_29 - kel_virus * v_17_29
    d/dt(v_17_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_17_30 - kel_virus * v_17_30
    d/dt(v_17_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_17_31 - kel_virus * v_17_31
    d/dt(v_18_18) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_18 + tij_18_18 + 0.25*(tij_0_18 + tij_1_18 + tij_2_18 + tij_3_18 + tij_4_18 + tij_5_18 + tij_6_18 + tij_7_18 + tij_8_18 + tij_9_18 + tij_10_18 + tij_11_18 + tij_12_18 + tij_13_18 + tij_14_18 + tij_15_18 + tij_16_18 + tij_17_18 + tij_18_19 + tij_18_20 + tij_18_21 + tij_18_22 + tij_18_23 + tij_18_24 + tij_18_25 + tij_18_26 + tij_18_27 + tij_18_28 + tij_18_29 + tij_18_30 + tij_18_31)) - kel_virus * v_18_18
    d/dt(v_18_19) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_18_19 - kel_virus * v_18_19
    d/dt(v_18_20) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_18_20 - kel_virus * v_18_20
    d/dt(v_18_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_18_21 - kel_virus * v_18_21
    d/dt(v_18_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_18_22 - kel_virus * v_18_22
    d/dt(v_18_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_18_23 - kel_virus * v_18_23
    d/dt(v_18_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_18_24 - kel_virus * v_18_24
    d/dt(v_18_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_18_25 - kel_virus * v_18_25
    d/dt(v_18_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_18_26 - kel_virus * v_18_26
    d/dt(v_18_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_18_27 - kel_virus * v_18_27
    d/dt(v_18_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_18_28 - kel_virus * v_18_28
    d/dt(v_18_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_18_29 - kel_virus * v_18_29
    d/dt(v_18_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_18_30 - kel_virus * v_18_30
    d/dt(v_18_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_18_31 - kel_virus * v_18_31
    d/dt(v_19_19) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_19 + tij_19_19 + 0.25*(tij_0_19 + tij_1_19 + tij_2_19 + tij_3_19 + tij_4_19 + tij_5_19 + tij_6_19 + tij_7_19 + tij_8_19 + tij_9_19 + tij_10_19 + tij_11_19 + tij_12_19 + tij_13_19 + tij_14_19 + tij_15_19 + tij_16_19 + tij_17_19 + tij_18_19 + tij_19_20 + tij_19_21 + tij_19_22 + tij_19_23 + tij_19_24 + tij_19_25 + tij_19_26 + tij_19_27 + tij_19_28 + tij_19_29 + tij_19_30 + tij_19_31)) - kel_virus * v_19_19
    d/dt(v_19_20) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_19_20 - kel_virus * v_19_20
    d/dt(v_19_21) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_19_21 - kel_virus * v_19_21
    d/dt(v_19_22) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_19_22 - kel_virus * v_19_22
    d/dt(v_19_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_19_23 - kel_virus * v_19_23
    d/dt(v_19_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_19_24 - kel_virus * v_19_24
    d/dt(v_19_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_19_25 - kel_virus * v_19_25
    d/dt(v_19_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_19_26 - kel_virus * v_19_26
    d/dt(v_19_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_19_27 - kel_virus * v_19_27
    d/dt(v_19_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_19_28 - kel_virus * v_19_28
    d/dt(v_19_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_19_29 - kel_virus * v_19_29
    d/dt(v_19_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_19_30 - kel_virus * v_19_30
    d/dt(v_19_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_19_31 - kel_virus * v_19_31
    d/dt(v_20_20) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_20 + tij_20_20 + 0.25*(tij_0_20 + tij_1_20 + tij_2_20 + tij_3_20 + tij_4_20 + tij_5_20 + tij_6_20 + tij_7_20 + tij_8_20 + tij_9_20 + tij_10_20 + tij_11_20 + tij_12_20 + tij_13_20 + tij_14_20 + tij_15_20 + tij_16_20 + tij_17_20 + tij_18_20 + tij_19_20 + tij_20_21 + tij_20_22 + tij_20_23 + tij_20_24 + tij_20_25 + tij_20_26 + tij_20_27 + tij_20_28 + tij_20_29 + tij_20_30 + tij_20_31)) - kel_virus * v_20_20
    d/dt(v_20_21) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_20_21 - kel_virus * v_20_21
    d/dt(v_20_22) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_20_22 - kel_virus * v_20_22
    d/dt(v_20_23) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_20_23 - kel_virus * v_20_23
    d/dt(v_20_24) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_20_24 - kel_virus * v_20_24
    d/dt(v_20_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_20_25 - kel_virus * v_20_25
    d/dt(v_20_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_20_26 - kel_virus * v_20_26
    d/dt(v_20_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_20_27 - kel_virus * v_20_27
    d/dt(v_20_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_20_28 - kel_virus * v_20_28
    d/dt(v_20_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_20_29 - kel_virus * v_20_29
    d/dt(v_20_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_20_30 - kel_virus * v_20_30
    d/dt(v_20_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_20_31 - kel_virus * v_20_31
    d/dt(v_21_21) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_21 + tij_21_21 + 0.25*(tij_0_21 + tij_1_21 + tij_2_21 + tij_3_21 + tij_4_21 + tij_5_21 + tij_6_21 + tij_7_21 + tij_8_21 + tij_9_21 + tij_10_21 + tij_11_21 + tij_12_21 + tij_13_21 + tij_14_21 + tij_15_21 + tij_16_21 + tij_17_21 + tij_18_21 + tij_19_21 + tij_20_21 + tij_21_22 + tij_21_23 + tij_21_24 + tij_21_25 + tij_21_26 + tij_21_27 + tij_21_28 + tij_21_29 + tij_21_30 + tij_21_31)) - kel_virus * v_21_21
    d/dt(v_21_22) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_21_22 - kel_virus * v_21_22
    d/dt(v_21_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_21_23 - kel_virus * v_21_23
    d/dt(v_21_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_21_24 - kel_virus * v_21_24
    d/dt(v_21_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_21_25 - kel_virus * v_21_25
    d/dt(v_21_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_21_26 - kel_virus * v_21_26
    d/dt(v_21_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_21_27 - kel_virus * v_21_27
    d/dt(v_21_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_21_28 - kel_virus * v_21_28
    d/dt(v_21_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_21_29 - kel_virus * v_21_29
    d/dt(v_21_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_21_30 - kel_virus * v_21_30
    d/dt(v_21_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_21_31 - kel_virus * v_21_31
    d/dt(v_22_22) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_22 + tij_22_22 + 0.25*(tij_0_22 + tij_1_22 + tij_2_22 + tij_3_22 + tij_4_22 + tij_5_22 + tij_6_22 + tij_7_22 + tij_8_22 + tij_9_22 + tij_10_22 + tij_11_22 + tij_12_22 + tij_13_22 + tij_14_22 + tij_15_22 + tij_16_22 + tij_17_22 + tij_18_22 + tij_19_22 + tij_20_22 + tij_21_22 + tij_22_23 + tij_22_24 + tij_22_25 + tij_22_26 + tij_22_27 + tij_22_28 + tij_22_29 + tij_22_30 + tij_22_31)) - kel_virus * v_22_22
    d/dt(v_22_23) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_22_23 - kel_virus * v_22_23
    d/dt(v_22_24) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_22_24 - kel_virus * v_22_24
    d/dt(v_22_25) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_22_25 - kel_virus * v_22_25
    d/dt(v_22_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_22_26 - kel_virus * v_22_26
    d/dt(v_22_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_22_27 - kel_virus * v_22_27
    d/dt(v_22_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_22_28 - kel_virus * v_22_28
    d/dt(v_22_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_22_29 - kel_virus * v_22_29
    d/dt(v_22_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_22_30 - kel_virus * v_22_30
    d/dt(v_22_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_22_31 - kel_virus * v_22_31
    d/dt(v_23_23) <- (1 - eps_m4) * n_burst * kdeath_infected * (ti_23 + tij_23_23 + 0.25*(tij_0_23 + tij_1_23 + tij_2_23 + tij_3_23 + tij_4_23 + tij_5_23 + tij_6_23 + tij_7_23 + tij_8_23 + tij_9_23 + tij_10_23 + tij_11_23 + tij_12_23 + tij_13_23 + tij_14_23 + tij_15_23 + tij_16_23 + tij_17_23 + tij_18_23 + tij_19_23 + tij_20_23 + tij_21_23 + tij_22_23 + tij_23_24 + tij_23_25 + tij_23_26 + tij_23_27 + tij_23_28 + tij_23_29 + tij_23_30 + tij_23_31)) - kel_virus * v_23_23
    d/dt(v_23_24) <- (1 - 0.5*(eps_m4 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_23_24 - kel_virus * v_23_24
    d/dt(v_23_25) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_23_25 - kel_virus * v_23_25
    d/dt(v_23_26) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_23_26 - kel_virus * v_23_26
    d/dt(v_23_27) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_23_27 - kel_virus * v_23_27
    d/dt(v_23_28) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_23_28 - kel_virus * v_23_28
    d/dt(v_23_29) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_23_29 - kel_virus * v_23_29
    d/dt(v_23_30) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_23_30 - kel_virus * v_23_30
    d/dt(v_23_31) <- (1 - 0.5*(eps_m4 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_23_31 - kel_virus * v_23_31
    d/dt(v_24_24) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_24 + tij_24_24 + 0.25*(tij_0_24 + tij_1_24 + tij_2_24 + tij_3_24 + tij_4_24 + tij_5_24 + tij_6_24 + tij_7_24 + tij_8_24 + tij_9_24 + tij_10_24 + tij_11_24 + tij_12_24 + tij_13_24 + tij_14_24 + tij_15_24 + tij_16_24 + tij_17_24 + tij_18_24 + tij_19_24 + tij_20_24 + tij_21_24 + tij_22_24 + tij_23_24 + tij_24_25 + tij_24_26 + tij_24_27 + tij_24_28 + tij_24_29 + tij_24_30 + tij_24_31)) - kel_virus * v_24_24
    d/dt(v_24_25) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_24_25 - kel_virus * v_24_25
    d/dt(v_24_26) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_24_26 - kel_virus * v_24_26
    d/dt(v_24_27) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_24_27 - kel_virus * v_24_27
    d/dt(v_24_28) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_24_28 - kel_virus * v_24_28
    d/dt(v_24_29) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_24_29 - kel_virus * v_24_29
    d/dt(v_24_30) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_24_30 - kel_virus * v_24_30
    d/dt(v_24_31) <- (1 - 0.5*(eps_m2 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_24_31 - kel_virus * v_24_31
    d/dt(v_25_25) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_25 + tij_25_25 + 0.25*(tij_0_25 + tij_1_25 + tij_2_25 + tij_3_25 + tij_4_25 + tij_5_25 + tij_6_25 + tij_7_25 + tij_8_25 + tij_9_25 + tij_10_25 + tij_11_25 + tij_12_25 + tij_13_25 + tij_14_25 + tij_15_25 + tij_16_25 + tij_17_25 + tij_18_25 + tij_19_25 + tij_20_25 + tij_21_25 + tij_22_25 + tij_23_25 + tij_24_25 + tij_25_26 + tij_25_27 + tij_25_28 + tij_25_29 + tij_25_30 + tij_25_31)) - kel_virus * v_25_25
    d/dt(v_25_26) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_25_26 - kel_virus * v_25_26
    d/dt(v_25_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_25_27 - kel_virus * v_25_27
    d/dt(v_25_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_25_28 - kel_virus * v_25_28
    d/dt(v_25_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_25_29 - kel_virus * v_25_29
    d/dt(v_25_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_25_30 - kel_virus * v_25_30
    d/dt(v_25_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_25_31 - kel_virus * v_25_31
    d/dt(v_26_26) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_26 + tij_26_26 + 0.25*(tij_0_26 + tij_1_26 + tij_2_26 + tij_3_26 + tij_4_26 + tij_5_26 + tij_6_26 + tij_7_26 + tij_8_26 + tij_9_26 + tij_10_26 + tij_11_26 + tij_12_26 + tij_13_26 + tij_14_26 + tij_15_26 + tij_16_26 + tij_17_26 + tij_18_26 + tij_19_26 + tij_20_26 + tij_21_26 + tij_22_26 + tij_23_26 + tij_24_26 + tij_25_26 + tij_26_27 + tij_26_28 + tij_26_29 + tij_26_30 + tij_26_31)) - kel_virus * v_26_26
    d/dt(v_26_27) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_26_27 - kel_virus * v_26_27
    d/dt(v_26_28) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_26_28 - kel_virus * v_26_28
    d/dt(v_26_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_26_29 - kel_virus * v_26_29
    d/dt(v_26_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_26_30 - kel_virus * v_26_30
    d/dt(v_26_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_26_31 - kel_virus * v_26_31
    d/dt(v_27_27) <- (1 - eps_m4) * n_burst * kdeath_infected * (ti_27 + tij_27_27 + 0.25*(tij_0_27 + tij_1_27 + tij_2_27 + tij_3_27 + tij_4_27 + tij_5_27 + tij_6_27 + tij_7_27 + tij_8_27 + tij_9_27 + tij_10_27 + tij_11_27 + tij_12_27 + tij_13_27 + tij_14_27 + tij_15_27 + tij_16_27 + tij_17_27 + tij_18_27 + tij_19_27 + tij_20_27 + tij_21_27 + tij_22_27 + tij_23_27 + tij_24_27 + tij_25_27 + tij_26_27 + tij_27_28 + tij_27_29 + tij_27_30 + tij_27_31)) - kel_virus * v_27_27
    d/dt(v_27_28) <- (1 - 0.5*(eps_m4 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_27_28 - kel_virus * v_27_28
    d/dt(v_27_29) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_27_29 - kel_virus * v_27_29
    d/dt(v_27_30) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_27_30 - kel_virus * v_27_30
    d/dt(v_27_31) <- (1 - 0.5*(eps_m4 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_27_31 - kel_virus * v_27_31
    d/dt(v_28_28) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_28 + tij_28_28 + 0.25*(tij_0_28 + tij_1_28 + tij_2_28 + tij_3_28 + tij_4_28 + tij_5_28 + tij_6_28 + tij_7_28 + tij_8_28 + tij_9_28 + tij_10_28 + tij_11_28 + tij_12_28 + tij_13_28 + tij_14_28 + tij_15_28 + tij_16_28 + tij_17_28 + tij_18_28 + tij_19_28 + tij_20_28 + tij_21_28 + tij_22_28 + tij_23_28 + tij_24_28 + tij_25_28 + tij_26_28 + tij_27_28 + tij_28_29 + tij_28_30 + tij_28_31)) - kel_virus * v_28_28
    d/dt(v_28_29) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_28_29 - kel_virus * v_28_29
    d/dt(v_28_30) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_28_30 - kel_virus * v_28_30
    d/dt(v_28_31) <- (1 - 0.5*(eps_m3 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_28_31 - kel_virus * v_28_31
    d/dt(v_29_29) <- (1 - eps_m4) * n_burst * kdeath_infected * (ti_29 + tij_29_29 + 0.25*(tij_0_29 + tij_1_29 + tij_2_29 + tij_3_29 + tij_4_29 + tij_5_29 + tij_6_29 + tij_7_29 + tij_8_29 + tij_9_29 + tij_10_29 + tij_11_29 + tij_12_29 + tij_13_29 + tij_14_29 + tij_15_29 + tij_16_29 + tij_17_29 + tij_18_29 + tij_19_29 + tij_20_29 + tij_21_29 + tij_22_29 + tij_23_29 + tij_24_29 + tij_25_29 + tij_26_29 + tij_27_29 + tij_28_29 + tij_29_30 + tij_29_31)) - kel_virus * v_29_29
    d/dt(v_29_30) <- (1 - 0.5*(eps_m4 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_29_30 - kel_virus * v_29_30
    d/dt(v_29_31) <- (1 - 0.5*(eps_m4 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_29_31 - kel_virus * v_29_31
    d/dt(v_30_30) <- (1 - eps_m4) * n_burst * kdeath_infected * (ti_30 + tij_30_30 + 0.25*(tij_0_30 + tij_1_30 + tij_2_30 + tij_3_30 + tij_4_30 + tij_5_30 + tij_6_30 + tij_7_30 + tij_8_30 + tij_9_30 + tij_10_30 + tij_11_30 + tij_12_30 + tij_13_30 + tij_14_30 + tij_15_30 + tij_16_30 + tij_17_30 + tij_18_30 + tij_19_30 + tij_20_30 + tij_21_30 + tij_22_30 + tij_23_30 + tij_24_30 + tij_25_30 + tij_26_30 + tij_27_30 + tij_28_30 + tij_29_30 + tij_30_31)) - kel_virus * v_30_30
    d/dt(v_30_31) <- (1 - 0.5*(eps_m4 + eps_m5)) * 0.5 * n_burst * kdeath_infected * tij_30_31 - kel_virus * v_30_31
    d/dt(v_31_31) <- (1 - eps_m5) * n_burst * kdeath_infected * (ti_31 + tij_31_31 + 0.25*(tij_0_31 + tij_1_31 + tij_2_31 + tij_3_31 + tij_4_31 + tij_5_31 + tij_6_31 + tij_7_31 + tij_8_31 + tij_9_31 + tij_10_31 + tij_11_31 + tij_12_31 + tij_13_31 + tij_14_31 + tij_15_31 + tij_16_31 + tij_17_31 + tij_18_31 + tij_19_31 + tij_20_31 + tij_21_31 + tij_22_31 + tij_23_31 + tij_24_31 + tij_25_31 + tij_26_31 + tij_27_31 + tij_28_31 + tij_29_31 + tij_30_31)) - kel_virus * v_31_31

    # ---- lumped non-infectious virions ----
    d/dt(v_noninf) <- n_burst * kdeath_infected * (eps_m0*(ti_0 + tij_0_0 + 0.25*(tij_0_1 + tij_0_2 + tij_0_3 + tij_0_4 + tij_0_5 + tij_0_6 + tij_0_7 + tij_0_8 + tij_0_9 + tij_0_10 + tij_0_11 + tij_0_12 + tij_0_13 + tij_0_14 + tij_0_15 + tij_0_16 + tij_0_17 + tij_0_18 + tij_0_19 + tij_0_20 + tij_0_21 + tij_0_22 + tij_0_23 + tij_0_24 + tij_0_25 + tij_0_26 + tij_0_27 + tij_0_28 + tij_0_29 + tij_0_30 + tij_0_31)) + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_1 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_2 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_3 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_4 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_5 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_6 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_7 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_8 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_9 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_10 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_11 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_12 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_13 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_14 + 0.5*(eps_m0 + eps_m4)*0.5*tij_0_15 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_16 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_17 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_18 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_19 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_20 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_21 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_22 + 0.5*(eps_m0 + eps_m4)*0.5*tij_0_23 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_24 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_25 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_26 + 0.5*(eps_m0 + eps_m4)*0.5*tij_0_27 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_28 + 0.5*(eps_m0 + eps_m4)*0.5*tij_0_29 + 0.5*(eps_m0 + eps_m4)*0.5*tij_0_30 + 0.5*(eps_m0 + eps_m5)*0.5*tij_0_31 + eps_m1*(ti_1 + tij_1_1 + 0.25*(tij_0_1 + tij_1_2 + tij_1_3 + tij_1_4 + tij_1_5 + tij_1_6 + tij_1_7 + tij_1_8 + tij_1_9 + tij_1_10 + tij_1_11 + tij_1_12 + tij_1_13 + tij_1_14 + tij_1_15 + tij_1_16 + tij_1_17 + tij_1_18 + tij_1_19 + tij_1_20 + tij_1_21 + tij_1_22 + tij_1_23 + tij_1_24 + tij_1_25 + tij_1_26 + tij_1_27 + tij_1_28 + tij_1_29 + tij_1_30 + tij_1_31)) + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_2 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_3 + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_4 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_5 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_6 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_7 + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_8 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_1_15 + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_16 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_17 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_18 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_19 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_20 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_21 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_22 + 0.5*(eps_m1 + eps_m4)*0.5*tij_1_23 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_24 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_25 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_26 + 0.5*(eps_m1 + eps_m4)*0.5*tij_1_27 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_28 + 0.5*(eps_m1 + eps_m4)*0.5*tij_1_29 + 0.5*(eps_m1 + eps_m4)*0.5*tij_1_30 + 0.5*(eps_m1 + eps_m5)*0.5*tij_1_31 + eps_m1*(ti_2 + tij_2_2 + 0.25*(tij_0_2 + tij_1_2 + tij_2_3 + tij_2_4 + tij_2_5 + tij_2_6 + tij_2_7 + tij_2_8 + tij_2_9 + tij_2_10 + tij_2_11 + tij_2_12 + tij_2_13 + tij_2_14 + tij_2_15 + tij_2_16 + tij_2_17 + tij_2_18 + tij_2_19 + tij_2_20 + tij_2_21 + tij_2_22 + tij_2_23 + tij_2_24 + tij_2_25 + tij_2_26 + tij_2_27 + tij_2_28 + tij_2_29 + tij_2_30 + tij_2_31)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_3 + 0.5*(eps_m1 + eps_m1)*0.5*tij_2_4 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_5 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_6 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_7 + 0.5*(eps_m1 + eps_m1)*0.5*tij_2_8 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_2_15 + 0.5*(eps_m1 + eps_m1)*0.5*tij_2_16 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_17 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_18 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_19 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_20 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_21 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_22 + 0.5*(eps_m1 + eps_m4)*0.5*tij_2_23 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_24 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_25 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_26 + 0.5*(eps_m1 + eps_m4)*0.5*tij_2_27 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_28 + 0.5*(eps_m1 + eps_m4)*0.5*tij_2_29 + 0.5*(eps_m1 + eps_m4)*0.5*tij_2_30 + 0.5*(eps_m1 + eps_m5)*0.5*tij_2_31 + eps_m2*(ti_3 + tij_3_3 + 0.25*(tij_0_3 + tij_1_3 + tij_2_3 + tij_3_4 + tij_3_5 + tij_3_6 + tij_3_7 + tij_3_8 + tij_3_9 + tij_3_10 + tij_3_11 + tij_3_12 + tij_3_13 + tij_3_14 + tij_3_15 + tij_3_16 + tij_3_17 + tij_3_18 + tij_3_19 + tij_3_20 + tij_3_21 + tij_3_22 + tij_3_23 + tij_3_24 + tij_3_25 + tij_3_26 + tij_3_27 + tij_3_28 + tij_3_29 + tij_3_30 + tij_3_31)) + 0.5*(eps_m2 + eps_m1)*0.5*tij_3_4 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_5 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_6 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_7 + 0.5*(eps_m2 + eps_m1)*0.5*tij_3_8 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_9 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_3_15 + 0.5*(eps_m2 + eps_m1)*0.5*tij_3_16 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_17 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_3_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_3_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_3_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_3_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_3_31 + eps_m1*(ti_4 + tij_4_4 + 0.25*(tij_0_4 + tij_1_4 + tij_2_4 + tij_3_4 + tij_4_5 + tij_4_6 + tij_4_7 + tij_4_8 + tij_4_9 + tij_4_10 + tij_4_11 + tij_4_12 + tij_4_13 + tij_4_14 + tij_4_15 + tij_4_16 + tij_4_17 + tij_4_18 + tij_4_19 + tij_4_20 + tij_4_21 + tij_4_22 + tij_4_23 + tij_4_24 + tij_4_25 + tij_4_26 + tij_4_27 + tij_4_28 + tij_4_29 + tij_4_30 + tij_4_31)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_5 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_6 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_7 + 0.5*(eps_m1 + eps_m1)*0.5*tij_4_8 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_4_15 + 0.5*(eps_m1 + eps_m1)*0.5*tij_4_16 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_17 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_18 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_19 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_20 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_21 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_22 + 0.5*(eps_m1 + eps_m4)*0.5*tij_4_23 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_24 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_25 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_26 + 0.5*(eps_m1 + eps_m4)*0.5*tij_4_27 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_28 + 0.5*(eps_m1 + eps_m4)*0.5*tij_4_29 + 0.5*(eps_m1 + eps_m4)*0.5*tij_4_30 + 0.5*(eps_m1 + eps_m5)*0.5*tij_4_31 + eps_m2*(ti_5 + tij_5_5 + 0.25*(tij_0_5 + tij_1_5 + tij_2_5 + tij_3_5 + tij_4_5 + tij_5_6 + tij_5_7 + tij_5_8 + tij_5_9 + tij_5_10 + tij_5_11 + tij_5_12 + tij_5_13 + tij_5_14 + tij_5_15 + tij_5_16 + tij_5_17 + tij_5_18 + tij_5_19 + tij_5_20 + tij_5_21 + tij_5_22 + tij_5_23 + tij_5_24 + tij_5_25 + tij_5_26 + tij_5_27 + tij_5_28 + tij_5_29 + tij_5_30 + tij_5_31)) + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_6 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_7 + 0.5*(eps_m2 + eps_m1)*0.5*tij_5_8 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_9 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_5_15 + 0.5*(eps_m2 + eps_m1)*0.5*tij_5_16 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_17 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_5_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_5_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_5_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_5_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_5_31 + eps_m2*(ti_6 + tij_6_6 + 0.25*(tij_0_6 + tij_1_6 + tij_2_6 + tij_3_6 + tij_4_6 + tij_5_6 + tij_6_7 + tij_6_8 + tij_6_9 + tij_6_10 + tij_6_11 + tij_6_12 + tij_6_13 + tij_6_14 + tij_6_15 + tij_6_16 + tij_6_17 + tij_6_18 + tij_6_19 + tij_6_20 + tij_6_21 + tij_6_22 + tij_6_23 + tij_6_24 + tij_6_25 + tij_6_26 + tij_6_27 + tij_6_28 + tij_6_29 + tij_6_30 + tij_6_31)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_7 + 0.5*(eps_m2 + eps_m1)*0.5*tij_6_8 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_9 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_6_15 + 0.5*(eps_m2 + eps_m1)*0.5*tij_6_16 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_17 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_6_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_6_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_6_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_6_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_6_31 + eps_m3*(ti_7 + tij_7_7 + 0.25*(tij_0_7 + tij_1_7 + tij_2_7 + tij_3_7 + tij_4_7 + tij_5_7 + tij_6_7 + tij_7_8 + tij_7_9 + tij_7_10 + tij_7_11 + tij_7_12 + tij_7_13 + tij_7_14 + tij_7_15 + tij_7_16 + tij_7_17 + tij_7_18 + tij_7_19 + tij_7_20 + tij_7_21 + tij_7_22 + tij_7_23 + tij_7_24 + tij_7_25 + tij_7_26 + tij_7_27 + tij_7_28 + tij_7_29 + tij_7_30 + tij_7_31)) + 0.5*(eps_m3 + eps_m1)*0.5*tij_7_8 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_9 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_10 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_11 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_12 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_13 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_14 + 0.5*(eps_m3 + eps_m4)*0.5*tij_7_15 + 0.5*(eps_m3 + eps_m1)*0.5*tij_7_16 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_17 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_18 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_19 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_20 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_21 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_22 + 0.5*(eps_m3 + eps_m4)*0.5*tij_7_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_7_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_7_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_7_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_7_31 + eps_m1*(ti_8 + tij_8_8 + 0.25*(tij_0_8 + tij_1_8 + tij_2_8 + tij_3_8 + tij_4_8 + tij_5_8 + tij_6_8 + tij_7_8 + tij_8_9 + tij_8_10 + tij_8_11 + tij_8_12 + tij_8_13 + tij_8_14 + tij_8_15 + tij_8_16 + tij_8_17 + tij_8_18 + tij_8_19 + tij_8_20 + tij_8_21 + tij_8_22 + tij_8_23 + tij_8_24 + tij_8_25 + tij_8_26 + tij_8_27 + tij_8_28 + tij_8_29 + tij_8_30 + tij_8_31)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_8_15 + 0.5*(eps_m1 + eps_m1)*0.5*tij_8_16 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_17 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_18 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_19 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_20 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_21 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_22 + 0.5*(eps_m1 + eps_m4)*0.5*tij_8_23 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_24 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_25 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_26 + 0.5*(eps_m1 + eps_m4)*0.5*tij_8_27 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_28 + 0.5*(eps_m1 + eps_m4)*0.5*tij_8_29 + 0.5*(eps_m1 + eps_m4)*0.5*tij_8_30 + 0.5*(eps_m1 + eps_m5)*0.5*tij_8_31 + eps_m2*(ti_9 + tij_9_9 + 0.25*(tij_0_9 + tij_1_9 + tij_2_9 + tij_3_9 + tij_4_9 + tij_5_9 + tij_6_9 + tij_7_9 + tij_8_9 + tij_9_10 + tij_9_11 + tij_9_12 + tij_9_13 + tij_9_14 + tij_9_15 + tij_9_16 + tij_9_17 + tij_9_18 + tij_9_19 + tij_9_20 + tij_9_21 + tij_9_22 + tij_9_23 + tij_9_24 + tij_9_25 + tij_9_26 + tij_9_27 + tij_9_28 + tij_9_29 + tij_9_30 + tij_9_31)) + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_9_15 + 0.5*(eps_m2 + eps_m1)*0.5*tij_9_16 + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_17 + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_9_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_9_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_9_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_9_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_9_31 + eps_m2*(ti_10 + tij_10_10 + 0.25*(tij_0_10 + tij_1_10 + tij_2_10 + tij_3_10 + tij_4_10 + tij_5_10 + tij_6_10 + tij_7_10 + tij_8_10 + tij_9_10 + tij_10_11 + tij_10_12 + tij_10_13 + tij_10_14 + tij_10_15 + tij_10_16 + tij_10_17 + tij_10_18 + tij_10_19 + tij_10_20 + tij_10_21 + tij_10_22 + tij_10_23 + tij_10_24 + tij_10_25 + tij_10_26 + tij_10_27 + tij_10_28 + tij_10_29 + tij_10_30 + tij_10_31)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_10_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_10_15 + 0.5*(eps_m2 + eps_m1)*0.5*tij_10_16 + 0.5*(eps_m2 + eps_m2)*0.5*tij_10_17 + 0.5*(eps_m2 + eps_m2)*0.5*tij_10_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_10_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_10_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_10_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_10_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_10_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_10_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_10_31 + eps_m3*(ti_11 + tij_11_11 + 0.25*(tij_0_11 + tij_1_11 + tij_2_11 + tij_3_11 + tij_4_11 + tij_5_11 + tij_6_11 + tij_7_11 + tij_8_11 + tij_9_11 + tij_10_11 + tij_11_12 + tij_11_13 + tij_11_14 + tij_11_15 + tij_11_16 + tij_11_17 + tij_11_18 + tij_11_19 + tij_11_20 + tij_11_21 + tij_11_22 + tij_11_23 + tij_11_24 + tij_11_25 + tij_11_26 + tij_11_27 + tij_11_28 + tij_11_29 + tij_11_30 + tij_11_31)) + 0.5*(eps_m3 + eps_m2)*0.5*tij_11_12 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_13 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_14 + 0.5*(eps_m3 + eps_m4)*0.5*tij_11_15 + 0.5*(eps_m3 + eps_m1)*0.5*tij_11_16 + 0.5*(eps_m3 + eps_m2)*0.5*tij_11_17 + 0.5*(eps_m3 + eps_m2)*0.5*tij_11_18 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_19 + 0.5*(eps_m3 + eps_m2)*0.5*tij_11_20 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_21 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_22 + 0.5*(eps_m3 + eps_m4)*0.5*tij_11_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_11_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_11_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_11_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_11_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_11_31 + eps_m2*(ti_12 + tij_12_12 + 0.25*(tij_0_12 + tij_1_12 + tij_2_12 + tij_3_12 + tij_4_12 + tij_5_12 + tij_6_12 + tij_7_12 + tij_8_12 + tij_9_12 + tij_10_12 + tij_11_12 + tij_12_13 + tij_12_14 + tij_12_15 + tij_12_16 + tij_12_17 + tij_12_18 + tij_12_19 + tij_12_20 + tij_12_21 + tij_12_22 + tij_12_23 + tij_12_24 + tij_12_25 + tij_12_26 + tij_12_27 + tij_12_28 + tij_12_29 + tij_12_30 + tij_12_31)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_12_15 + 0.5*(eps_m2 + eps_m1)*0.5*tij_12_16 + 0.5*(eps_m2 + eps_m2)*0.5*tij_12_17 + 0.5*(eps_m2 + eps_m2)*0.5*tij_12_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_12_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_12_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_12_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_12_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_12_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_12_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_12_31 + eps_m3*(ti_13 + tij_13_13 + 0.25*(tij_0_13 + tij_1_13 + tij_2_13 + tij_3_13 + tij_4_13 + tij_5_13 + tij_6_13 + tij_7_13 + tij_8_13 + tij_9_13 + tij_10_13 + tij_11_13 + tij_12_13 + tij_13_14 + tij_13_15 + tij_13_16 + tij_13_17 + tij_13_18 + tij_13_19 + tij_13_20 + tij_13_21 + tij_13_22 + tij_13_23 + tij_13_24 + tij_13_25 + tij_13_26 + tij_13_27 + tij_13_28 + tij_13_29 + tij_13_30 + tij_13_31)) + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_14 + 0.5*(eps_m3 + eps_m4)*0.5*tij_13_15 + 0.5*(eps_m3 + eps_m1)*0.5*tij_13_16 + 0.5*(eps_m3 + eps_m2)*0.5*tij_13_17 + 0.5*(eps_m3 + eps_m2)*0.5*tij_13_18 + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_19 + 0.5*(eps_m3 + eps_m2)*0.5*tij_13_20 + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_21 + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_22 + 0.5*(eps_m3 + eps_m4)*0.5*tij_13_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_13_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_13_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_13_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_13_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_13_31 + eps_m3*(ti_14 + tij_14_14 + 0.25*(tij_0_14 + tij_1_14 + tij_2_14 + tij_3_14 + tij_4_14 + tij_5_14 + tij_6_14 + tij_7_14 + tij_8_14 + tij_9_14 + tij_10_14 + tij_11_14 + tij_12_14 + tij_13_14 + tij_14_15 + tij_14_16 + tij_14_17 + tij_14_18 + tij_14_19 + tij_14_20 + tij_14_21 + tij_14_22 + tij_14_23 + tij_14_24 + tij_14_25 + tij_14_26 + tij_14_27 + tij_14_28 + tij_14_29 + tij_14_30 + tij_14_31)) + 0.5*(eps_m3 + eps_m4)*0.5*tij_14_15 + 0.5*(eps_m3 + eps_m1)*0.5*tij_14_16 + 0.5*(eps_m3 + eps_m2)*0.5*tij_14_17 + 0.5*(eps_m3 + eps_m2)*0.5*tij_14_18 + 0.5*(eps_m3 + eps_m3)*0.5*tij_14_19 + 0.5*(eps_m3 + eps_m2)*0.5*tij_14_20 + 0.5*(eps_m3 + eps_m3)*0.5*tij_14_21 + 0.5*(eps_m3 + eps_m3)*0.5*tij_14_22 + 0.5*(eps_m3 + eps_m4)*0.5*tij_14_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_14_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_14_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_14_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_14_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_14_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_14_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_14_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_14_31 + eps_m4*(ti_15 + tij_15_15 + 0.25*(tij_0_15 + tij_1_15 + tij_2_15 + tij_3_15 + tij_4_15 + tij_5_15 + tij_6_15 + tij_7_15 + tij_8_15 + tij_9_15 + tij_10_15 + tij_11_15 + tij_12_15 + tij_13_15 + tij_14_15 + tij_15_16 + tij_15_17 + tij_15_18 + tij_15_19 + tij_15_20 + tij_15_21 + tij_15_22 + tij_15_23 + tij_15_24 + tij_15_25 + tij_15_26 + tij_15_27 + tij_15_28 + tij_15_29 + tij_15_30 + tij_15_31)) + 0.5*(eps_m4 + eps_m1)*0.5*tij_15_16 + 0.5*(eps_m4 + eps_m2)*0.5*tij_15_17 + 0.5*(eps_m4 + eps_m2)*0.5*tij_15_18 + 0.5*(eps_m4 + eps_m3)*0.5*tij_15_19 + 0.5*(eps_m4 + eps_m2)*0.5*tij_15_20 + 0.5*(eps_m4 + eps_m3)*0.5*tij_15_21 + 0.5*(eps_m4 + eps_m3)*0.5*tij_15_22 + 0.5*(eps_m4 + eps_m4)*0.5*tij_15_23 + 0.5*(eps_m4 + eps_m2)*0.5*tij_15_24 + 0.5*(eps_m4 + eps_m3)*0.5*tij_15_25 + 0.5*(eps_m4 + eps_m3)*0.5*tij_15_26 + 0.5*(eps_m4 + eps_m4)*0.5*tij_15_27 + 0.5*(eps_m4 + eps_m3)*0.5*tij_15_28 + 0.5*(eps_m4 + eps_m4)*0.5*tij_15_29 + 0.5*(eps_m4 + eps_m4)*0.5*tij_15_30 + 0.5*(eps_m4 + eps_m5)*0.5*tij_15_31 + eps_m1*(ti_16 + tij_16_16 + 0.25*(tij_0_16 + tij_1_16 + tij_2_16 + tij_3_16 + tij_4_16 + tij_5_16 + tij_6_16 + tij_7_16 + tij_8_16 + tij_9_16 + tij_10_16 + tij_11_16 + tij_12_16 + tij_13_16 + tij_14_16 + tij_15_16 + tij_16_17 + tij_16_18 + tij_16_19 + tij_16_20 + tij_16_21 + tij_16_22 + tij_16_23 + tij_16_24 + tij_16_25 + tij_16_26 + tij_16_27 + tij_16_28 + tij_16_29 + tij_16_30 + tij_16_31)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_16_17 + 0.5*(eps_m1 + eps_m2)*0.5*tij_16_18 + 0.5*(eps_m1 + eps_m3)*0.5*tij_16_19 + 0.5*(eps_m1 + eps_m2)*0.5*tij_16_20 + 0.5*(eps_m1 + eps_m3)*0.5*tij_16_21 + 0.5*(eps_m1 + eps_m3)*0.5*tij_16_22 + 0.5*(eps_m1 + eps_m4)*0.5*tij_16_23 + 0.5*(eps_m1 + eps_m2)*0.5*tij_16_24 + 0.5*(eps_m1 + eps_m3)*0.5*tij_16_25 + 0.5*(eps_m1 + eps_m3)*0.5*tij_16_26 + 0.5*(eps_m1 + eps_m4)*0.5*tij_16_27 + 0.5*(eps_m1 + eps_m3)*0.5*tij_16_28 + 0.5*(eps_m1 + eps_m4)*0.5*tij_16_29 + 0.5*(eps_m1 + eps_m4)*0.5*tij_16_30 + 0.5*(eps_m1 + eps_m5)*0.5*tij_16_31 + eps_m2*(ti_17 + tij_17_17 + 0.25*(tij_0_17 + tij_1_17 + tij_2_17 + tij_3_17 + tij_4_17 + tij_5_17 + tij_6_17 + tij_7_17 + tij_8_17 + tij_9_17 + tij_10_17 + tij_11_17 + tij_12_17 + tij_13_17 + tij_14_17 + tij_15_17 + tij_16_17 + tij_17_18 + tij_17_19 + tij_17_20 + tij_17_21 + tij_17_22 + tij_17_23 + tij_17_24 + tij_17_25 + tij_17_26 + tij_17_27 + tij_17_28 + tij_17_29 + tij_17_30 + tij_17_31)) + 0.5*(eps_m2 + eps_m2)*0.5*tij_17_18 + 0.5*(eps_m2 + eps_m3)*0.5*tij_17_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_17_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_17_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_17_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_17_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_17_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_17_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_17_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_17_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_17_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_17_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_17_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_17_31 + eps_m2*(ti_18 + tij_18_18 + 0.25*(tij_0_18 + tij_1_18 + tij_2_18 + tij_3_18 + tij_4_18 + tij_5_18 + tij_6_18 + tij_7_18 + tij_8_18 + tij_9_18 + tij_10_18 + tij_11_18 + tij_12_18 + tij_13_18 + tij_14_18 + tij_15_18 + tij_16_18 + tij_17_18 + tij_18_19 + tij_18_20 + tij_18_21 + tij_18_22 + tij_18_23 + tij_18_24 + tij_18_25 + tij_18_26 + tij_18_27 + tij_18_28 + tij_18_29 + tij_18_30 + tij_18_31)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_18_19 + 0.5*(eps_m2 + eps_m2)*0.5*tij_18_20 + 0.5*(eps_m2 + eps_m3)*0.5*tij_18_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_18_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_18_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_18_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_18_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_18_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_18_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_18_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_18_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_18_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_18_31 + eps_m3*(ti_19 + tij_19_19 + 0.25*(tij_0_19 + tij_1_19 + tij_2_19 + tij_3_19 + tij_4_19 + tij_5_19 + tij_6_19 + tij_7_19 + tij_8_19 + tij_9_19 + tij_10_19 + tij_11_19 + tij_12_19 + tij_13_19 + tij_14_19 + tij_15_19 + tij_16_19 + tij_17_19 + tij_18_19 + tij_19_20 + tij_19_21 + tij_19_22 + tij_19_23 + tij_19_24 + tij_19_25 + tij_19_26 + tij_19_27 + tij_19_28 + tij_19_29 + tij_19_30 + tij_19_31)) + 0.5*(eps_m3 + eps_m2)*0.5*tij_19_20 + 0.5*(eps_m3 + eps_m3)*0.5*tij_19_21 + 0.5*(eps_m3 + eps_m3)*0.5*tij_19_22 + 0.5*(eps_m3 + eps_m4)*0.5*tij_19_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_19_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_19_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_19_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_19_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_19_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_19_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_19_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_19_31 + eps_m2*(ti_20 + tij_20_20 + 0.25*(tij_0_20 + tij_1_20 + tij_2_20 + tij_3_20 + tij_4_20 + tij_5_20 + tij_6_20 + tij_7_20 + tij_8_20 + tij_9_20 + tij_10_20 + tij_11_20 + tij_12_20 + tij_13_20 + tij_14_20 + tij_15_20 + tij_16_20 + tij_17_20 + tij_18_20 + tij_19_20 + tij_20_21 + tij_20_22 + tij_20_23 + tij_20_24 + tij_20_25 + tij_20_26 + tij_20_27 + tij_20_28 + tij_20_29 + tij_20_30 + tij_20_31)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_20_21 + 0.5*(eps_m2 + eps_m3)*0.5*tij_20_22 + 0.5*(eps_m2 + eps_m4)*0.5*tij_20_23 + 0.5*(eps_m2 + eps_m2)*0.5*tij_20_24 + 0.5*(eps_m2 + eps_m3)*0.5*tij_20_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_20_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_20_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_20_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_20_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_20_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_20_31 + eps_m3*(ti_21 + tij_21_21 + 0.25*(tij_0_21 + tij_1_21 + tij_2_21 + tij_3_21 + tij_4_21 + tij_5_21 + tij_6_21 + tij_7_21 + tij_8_21 + tij_9_21 + tij_10_21 + tij_11_21 + tij_12_21 + tij_13_21 + tij_14_21 + tij_15_21 + tij_16_21 + tij_17_21 + tij_18_21 + tij_19_21 + tij_20_21 + tij_21_22 + tij_21_23 + tij_21_24 + tij_21_25 + tij_21_26 + tij_21_27 + tij_21_28 + tij_21_29 + tij_21_30 + tij_21_31)) + 0.5*(eps_m3 + eps_m3)*0.5*tij_21_22 + 0.5*(eps_m3 + eps_m4)*0.5*tij_21_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_21_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_21_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_21_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_21_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_21_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_21_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_21_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_21_31 + eps_m3*(ti_22 + tij_22_22 + 0.25*(tij_0_22 + tij_1_22 + tij_2_22 + tij_3_22 + tij_4_22 + tij_5_22 + tij_6_22 + tij_7_22 + tij_8_22 + tij_9_22 + tij_10_22 + tij_11_22 + tij_12_22 + tij_13_22 + tij_14_22 + tij_15_22 + tij_16_22 + tij_17_22 + tij_18_22 + tij_19_22 + tij_20_22 + tij_21_22 + tij_22_23 + tij_22_24 + tij_22_25 + tij_22_26 + tij_22_27 + tij_22_28 + tij_22_29 + tij_22_30 + tij_22_31)) + 0.5*(eps_m3 + eps_m4)*0.5*tij_22_23 + 0.5*(eps_m3 + eps_m2)*0.5*tij_22_24 + 0.5*(eps_m3 + eps_m3)*0.5*tij_22_25 + 0.5*(eps_m3 + eps_m3)*0.5*tij_22_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_22_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_22_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_22_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_22_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_22_31 + eps_m4*(ti_23 + tij_23_23 + 0.25*(tij_0_23 + tij_1_23 + tij_2_23 + tij_3_23 + tij_4_23 + tij_5_23 + tij_6_23 + tij_7_23 + tij_8_23 + tij_9_23 + tij_10_23 + tij_11_23 + tij_12_23 + tij_13_23 + tij_14_23 + tij_15_23 + tij_16_23 + tij_17_23 + tij_18_23 + tij_19_23 + tij_20_23 + tij_21_23 + tij_22_23 + tij_23_24 + tij_23_25 + tij_23_26 + tij_23_27 + tij_23_28 + tij_23_29 + tij_23_30 + tij_23_31)) + 0.5*(eps_m4 + eps_m2)*0.5*tij_23_24 + 0.5*(eps_m4 + eps_m3)*0.5*tij_23_25 + 0.5*(eps_m4 + eps_m3)*0.5*tij_23_26 + 0.5*(eps_m4 + eps_m4)*0.5*tij_23_27 + 0.5*(eps_m4 + eps_m3)*0.5*tij_23_28 + 0.5*(eps_m4 + eps_m4)*0.5*tij_23_29 + 0.5*(eps_m4 + eps_m4)*0.5*tij_23_30 + 0.5*(eps_m4 + eps_m5)*0.5*tij_23_31 + eps_m2*(ti_24 + tij_24_24 + 0.25*(tij_0_24 + tij_1_24 + tij_2_24 + tij_3_24 + tij_4_24 + tij_5_24 + tij_6_24 + tij_7_24 + tij_8_24 + tij_9_24 + tij_10_24 + tij_11_24 + tij_12_24 + tij_13_24 + tij_14_24 + tij_15_24 + tij_16_24 + tij_17_24 + tij_18_24 + tij_19_24 + tij_20_24 + tij_21_24 + tij_22_24 + tij_23_24 + tij_24_25 + tij_24_26 + tij_24_27 + tij_24_28 + tij_24_29 + tij_24_30 + tij_24_31)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_24_25 + 0.5*(eps_m2 + eps_m3)*0.5*tij_24_26 + 0.5*(eps_m2 + eps_m4)*0.5*tij_24_27 + 0.5*(eps_m2 + eps_m3)*0.5*tij_24_28 + 0.5*(eps_m2 + eps_m4)*0.5*tij_24_29 + 0.5*(eps_m2 + eps_m4)*0.5*tij_24_30 + 0.5*(eps_m2 + eps_m5)*0.5*tij_24_31 + eps_m3*(ti_25 + tij_25_25 + 0.25*(tij_0_25 + tij_1_25 + tij_2_25 + tij_3_25 + tij_4_25 + tij_5_25 + tij_6_25 + tij_7_25 + tij_8_25 + tij_9_25 + tij_10_25 + tij_11_25 + tij_12_25 + tij_13_25 + tij_14_25 + tij_15_25 + tij_16_25 + tij_17_25 + tij_18_25 + tij_19_25 + tij_20_25 + tij_21_25 + tij_22_25 + tij_23_25 + tij_24_25 + tij_25_26 + tij_25_27 + tij_25_28 + tij_25_29 + tij_25_30 + tij_25_31)) + 0.5*(eps_m3 + eps_m3)*0.5*tij_25_26 + 0.5*(eps_m3 + eps_m4)*0.5*tij_25_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_25_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_25_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_25_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_25_31 + eps_m3*(ti_26 + tij_26_26 + 0.25*(tij_0_26 + tij_1_26 + tij_2_26 + tij_3_26 + tij_4_26 + tij_5_26 + tij_6_26 + tij_7_26 + tij_8_26 + tij_9_26 + tij_10_26 + tij_11_26 + tij_12_26 + tij_13_26 + tij_14_26 + tij_15_26 + tij_16_26 + tij_17_26 + tij_18_26 + tij_19_26 + tij_20_26 + tij_21_26 + tij_22_26 + tij_23_26 + tij_24_26 + tij_25_26 + tij_26_27 + tij_26_28 + tij_26_29 + tij_26_30 + tij_26_31)) + 0.5*(eps_m3 + eps_m4)*0.5*tij_26_27 + 0.5*(eps_m3 + eps_m3)*0.5*tij_26_28 + 0.5*(eps_m3 + eps_m4)*0.5*tij_26_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_26_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_26_31 + eps_m4*(ti_27 + tij_27_27 + 0.25*(tij_0_27 + tij_1_27 + tij_2_27 + tij_3_27 + tij_4_27 + tij_5_27 + tij_6_27 + tij_7_27 + tij_8_27 + tij_9_27 + tij_10_27 + tij_11_27 + tij_12_27 + tij_13_27 + tij_14_27 + tij_15_27 + tij_16_27 + tij_17_27 + tij_18_27 + tij_19_27 + tij_20_27 + tij_21_27 + tij_22_27 + tij_23_27 + tij_24_27 + tij_25_27 + tij_26_27 + tij_27_28 + tij_27_29 + tij_27_30 + tij_27_31)) + 0.5*(eps_m4 + eps_m3)*0.5*tij_27_28 + 0.5*(eps_m4 + eps_m4)*0.5*tij_27_29 + 0.5*(eps_m4 + eps_m4)*0.5*tij_27_30 + 0.5*(eps_m4 + eps_m5)*0.5*tij_27_31 + eps_m3*(ti_28 + tij_28_28 + 0.25*(tij_0_28 + tij_1_28 + tij_2_28 + tij_3_28 + tij_4_28 + tij_5_28 + tij_6_28 + tij_7_28 + tij_8_28 + tij_9_28 + tij_10_28 + tij_11_28 + tij_12_28 + tij_13_28 + tij_14_28 + tij_15_28 + tij_16_28 + tij_17_28 + tij_18_28 + tij_19_28 + tij_20_28 + tij_21_28 + tij_22_28 + tij_23_28 + tij_24_28 + tij_25_28 + tij_26_28 + tij_27_28 + tij_28_29 + tij_28_30 + tij_28_31)) + 0.5*(eps_m3 + eps_m4)*0.5*tij_28_29 + 0.5*(eps_m3 + eps_m4)*0.5*tij_28_30 + 0.5*(eps_m3 + eps_m5)*0.5*tij_28_31 + eps_m4*(ti_29 + tij_29_29 + 0.25*(tij_0_29 + tij_1_29 + tij_2_29 + tij_3_29 + tij_4_29 + tij_5_29 + tij_6_29 + tij_7_29 + tij_8_29 + tij_9_29 + tij_10_29 + tij_11_29 + tij_12_29 + tij_13_29 + tij_14_29 + tij_15_29 + tij_16_29 + tij_17_29 + tij_18_29 + tij_19_29 + tij_20_29 + tij_21_29 + tij_22_29 + tij_23_29 + tij_24_29 + tij_25_29 + tij_26_29 + tij_27_29 + tij_28_29 + tij_29_30 + tij_29_31)) + 0.5*(eps_m4 + eps_m4)*0.5*tij_29_30 + 0.5*(eps_m4 + eps_m5)*0.5*tij_29_31 + eps_m4*(ti_30 + tij_30_30 + 0.25*(tij_0_30 + tij_1_30 + tij_2_30 + tij_3_30 + tij_4_30 + tij_5_30 + tij_6_30 + tij_7_30 + tij_8_30 + tij_9_30 + tij_10_30 + tij_11_30 + tij_12_30 + tij_13_30 + tij_14_30 + tij_15_30 + tij_16_30 + tij_17_30 + tij_18_30 + tij_19_30 + tij_20_30 + tij_21_30 + tij_22_30 + tij_23_30 + tij_24_30 + tij_25_30 + tij_26_30 + tij_27_30 + tij_28_30 + tij_29_30 + tij_30_31)) + 0.5*(eps_m4 + eps_m5)*0.5*tij_30_31 + eps_m5*(ti_31 + tij_31_31 + 0.25*(tij_0_31 + tij_1_31 + tij_2_31 + tij_3_31 + tij_4_31 + tij_5_31 + tij_6_31 + tij_7_31 + tij_8_31 + tij_9_31 + tij_10_31 + tij_11_31 + tij_12_31 + tij_13_31 + tij_14_31 + tij_15_31 + tij_16_31 + tij_17_31 + tij_18_31 + tij_19_31 + tij_20_31 + tij_21_31 + tij_22_31 + tij_23_31 + tij_24_31 + tij_25_31 + tij_26_31 + tij_27_31 + tij_28_31 + tij_29_31 + tij_30_31))) - kel_virus * v_noninf

    # ---- waiting-time integrals: singly infected (R_i, I_i), gated off once emerged ----
    d/dt(rw_0) <- (rw_0 > -0.5) * kinfect * target * g_0
    d/dt(iw_0) <- (rw_0 > -0.5) * exp(-rw_0)
    d/dt(rw_1) <- (rw_1 > -0.5) * kinfect * target * g_1
    d/dt(iw_1) <- (rw_1 > -0.5) * exp(-rw_1)
    d/dt(rw_2) <- (rw_2 > -0.5) * kinfect * target * g_2
    d/dt(iw_2) <- (rw_2 > -0.5) * exp(-rw_2)
    d/dt(rw_3) <- (rw_3 > -0.5) * kinfect * target * g_3
    d/dt(iw_3) <- (rw_3 > -0.5) * exp(-rw_3)
    d/dt(rw_4) <- (rw_4 > -0.5) * kinfect * target * g_4
    d/dt(iw_4) <- (rw_4 > -0.5) * exp(-rw_4)
    d/dt(rw_5) <- (rw_5 > -0.5) * kinfect * target * g_5
    d/dt(iw_5) <- (rw_5 > -0.5) * exp(-rw_5)
    d/dt(rw_6) <- (rw_6 > -0.5) * kinfect * target * g_6
    d/dt(iw_6) <- (rw_6 > -0.5) * exp(-rw_6)
    d/dt(rw_7) <- (rw_7 > -0.5) * kinfect * target * g_7
    d/dt(iw_7) <- (rw_7 > -0.5) * exp(-rw_7)
    d/dt(rw_8) <- (rw_8 > -0.5) * kinfect * target * g_8
    d/dt(iw_8) <- (rw_8 > -0.5) * exp(-rw_8)
    d/dt(rw_9) <- (rw_9 > -0.5) * kinfect * target * g_9
    d/dt(iw_9) <- (rw_9 > -0.5) * exp(-rw_9)
    d/dt(rw_10) <- (rw_10 > -0.5) * kinfect * target * g_10
    d/dt(iw_10) <- (rw_10 > -0.5) * exp(-rw_10)
    d/dt(rw_11) <- (rw_11 > -0.5) * kinfect * target * g_11
    d/dt(iw_11) <- (rw_11 > -0.5) * exp(-rw_11)
    d/dt(rw_12) <- (rw_12 > -0.5) * kinfect * target * g_12
    d/dt(iw_12) <- (rw_12 > -0.5) * exp(-rw_12)
    d/dt(rw_13) <- (rw_13 > -0.5) * kinfect * target * g_13
    d/dt(iw_13) <- (rw_13 > -0.5) * exp(-rw_13)
    d/dt(rw_14) <- (rw_14 > -0.5) * kinfect * target * g_14
    d/dt(iw_14) <- (rw_14 > -0.5) * exp(-rw_14)
    d/dt(rw_15) <- (rw_15 > -0.5) * kinfect * target * g_15
    d/dt(iw_15) <- (rw_15 > -0.5) * exp(-rw_15)
    d/dt(rw_16) <- (rw_16 > -0.5) * kinfect * target * g_16
    d/dt(iw_16) <- (rw_16 > -0.5) * exp(-rw_16)
    d/dt(rw_17) <- (rw_17 > -0.5) * kinfect * target * g_17
    d/dt(iw_17) <- (rw_17 > -0.5) * exp(-rw_17)
    d/dt(rw_18) <- (rw_18 > -0.5) * kinfect * target * g_18
    d/dt(iw_18) <- (rw_18 > -0.5) * exp(-rw_18)
    d/dt(rw_19) <- (rw_19 > -0.5) * kinfect * target * g_19
    d/dt(iw_19) <- (rw_19 > -0.5) * exp(-rw_19)
    d/dt(rw_20) <- (rw_20 > -0.5) * kinfect * target * g_20
    d/dt(iw_20) <- (rw_20 > -0.5) * exp(-rw_20)
    d/dt(rw_21) <- (rw_21 > -0.5) * kinfect * target * g_21
    d/dt(iw_21) <- (rw_21 > -0.5) * exp(-rw_21)
    d/dt(rw_22) <- (rw_22 > -0.5) * kinfect * target * g_22
    d/dt(iw_22) <- (rw_22 > -0.5) * exp(-rw_22)
    d/dt(rw_23) <- (rw_23 > -0.5) * kinfect * target * g_23
    d/dt(iw_23) <- (rw_23 > -0.5) * exp(-rw_23)
    d/dt(rw_24) <- (rw_24 > -0.5) * kinfect * target * g_24
    d/dt(iw_24) <- (rw_24 > -0.5) * exp(-rw_24)
    d/dt(rw_25) <- (rw_25 > -0.5) * kinfect * target * g_25
    d/dt(iw_25) <- (rw_25 > -0.5) * exp(-rw_25)
    d/dt(rw_26) <- (rw_26 > -0.5) * kinfect * target * g_26
    d/dt(iw_26) <- (rw_26 > -0.5) * exp(-rw_26)
    d/dt(rw_27) <- (rw_27 > -0.5) * kinfect * target * g_27
    d/dt(iw_27) <- (rw_27 > -0.5) * exp(-rw_27)
    d/dt(rw_28) <- (rw_28 > -0.5) * kinfect * target * g_28
    d/dt(iw_28) <- (rw_28 > -0.5) * exp(-rw_28)
    d/dt(rw_29) <- (rw_29 > -0.5) * kinfect * target * g_29
    d/dt(iw_29) <- (rw_29 > -0.5) * exp(-rw_29)
    d/dt(rw_30) <- (rw_30 > -0.5) * kinfect * target * g_30
    d/dt(iw_30) <- (rw_30 > -0.5) * exp(-rw_30)
    d/dt(rw_31) <- (rw_31 > -0.5) * kinfect * target * g_31
    d/dt(iw_31) <- (rw_31 > -0.5) * exp(-rw_31)

    # ---- waiting-time integrals: doubly infected ----
    d/dt(rw_0_0) <- (rw_0_0 > -0.5) * (kinfect_super * ti_0 * g_0)
    d/dt(iw_0_0) <- (rw_0_0 > -0.5) * exp(-rw_0_0)
    d/dt(rw_0_1) <- (rw_0_1 > -0.5) * (kinfect_super * (ti_0 * g_1 + ti_1 * g_0))
    d/dt(iw_0_1) <- (rw_0_1 > -0.5) * exp(-rw_0_1)
    d/dt(rw_0_2) <- (rw_0_2 > -0.5) * (kinfect_super * (ti_0 * g_2 + ti_2 * g_0))
    d/dt(iw_0_2) <- (rw_0_2 > -0.5) * exp(-rw_0_2)
    d/dt(rw_0_3) <- (rw_0_3 > -0.5) * (kinfect_super * (ti_0 * g_3 + ti_3 * g_0))
    d/dt(iw_0_3) <- (rw_0_3 > -0.5) * exp(-rw_0_3)
    d/dt(rw_0_4) <- (rw_0_4 > -0.5) * (kinfect_super * (ti_0 * g_4 + ti_4 * g_0))
    d/dt(iw_0_4) <- (rw_0_4 > -0.5) * exp(-rw_0_4)
    d/dt(rw_0_5) <- (rw_0_5 > -0.5) * (kinfect_super * (ti_0 * g_5 + ti_5 * g_0))
    d/dt(iw_0_5) <- (rw_0_5 > -0.5) * exp(-rw_0_5)
    d/dt(rw_0_6) <- (rw_0_6 > -0.5) * (kinfect_super * (ti_0 * g_6 + ti_6 * g_0))
    d/dt(iw_0_6) <- (rw_0_6 > -0.5) * exp(-rw_0_6)
    d/dt(rw_0_7) <- (rw_0_7 > -0.5) * (kinfect_super * (ti_0 * g_7 + ti_7 * g_0))
    d/dt(iw_0_7) <- (rw_0_7 > -0.5) * exp(-rw_0_7)
    d/dt(rw_0_8) <- (rw_0_8 > -0.5) * (kinfect_super * (ti_0 * g_8 + ti_8 * g_0))
    d/dt(iw_0_8) <- (rw_0_8 > -0.5) * exp(-rw_0_8)
    d/dt(rw_0_9) <- (rw_0_9 > -0.5) * (kinfect_super * (ti_0 * g_9 + ti_9 * g_0))
    d/dt(iw_0_9) <- (rw_0_9 > -0.5) * exp(-rw_0_9)
    d/dt(rw_0_10) <- (rw_0_10 > -0.5) * (kinfect_super * (ti_0 * g_10 + ti_10 * g_0))
    d/dt(iw_0_10) <- (rw_0_10 > -0.5) * exp(-rw_0_10)
    d/dt(rw_0_11) <- (rw_0_11 > -0.5) * (kinfect_super * (ti_0 * g_11 + ti_11 * g_0))
    d/dt(iw_0_11) <- (rw_0_11 > -0.5) * exp(-rw_0_11)
    d/dt(rw_0_12) <- (rw_0_12 > -0.5) * (kinfect_super * (ti_0 * g_12 + ti_12 * g_0))
    d/dt(iw_0_12) <- (rw_0_12 > -0.5) * exp(-rw_0_12)
    d/dt(rw_0_13) <- (rw_0_13 > -0.5) * (kinfect_super * (ti_0 * g_13 + ti_13 * g_0))
    d/dt(iw_0_13) <- (rw_0_13 > -0.5) * exp(-rw_0_13)
    d/dt(rw_0_14) <- (rw_0_14 > -0.5) * (kinfect_super * (ti_0 * g_14 + ti_14 * g_0))
    d/dt(iw_0_14) <- (rw_0_14 > -0.5) * exp(-rw_0_14)
    d/dt(rw_0_15) <- (rw_0_15 > -0.5) * (kinfect_super * (ti_0 * g_15 + ti_15 * g_0))
    d/dt(iw_0_15) <- (rw_0_15 > -0.5) * exp(-rw_0_15)
    d/dt(rw_0_16) <- (rw_0_16 > -0.5) * (kinfect_super * (ti_0 * g_16 + ti_16 * g_0))
    d/dt(iw_0_16) <- (rw_0_16 > -0.5) * exp(-rw_0_16)
    d/dt(rw_0_17) <- (rw_0_17 > -0.5) * (kinfect_super * (ti_0 * g_17 + ti_17 * g_0))
    d/dt(iw_0_17) <- (rw_0_17 > -0.5) * exp(-rw_0_17)
    d/dt(rw_0_18) <- (rw_0_18 > -0.5) * (kinfect_super * (ti_0 * g_18 + ti_18 * g_0))
    d/dt(iw_0_18) <- (rw_0_18 > -0.5) * exp(-rw_0_18)
    d/dt(rw_0_19) <- (rw_0_19 > -0.5) * (kinfect_super * (ti_0 * g_19 + ti_19 * g_0))
    d/dt(iw_0_19) <- (rw_0_19 > -0.5) * exp(-rw_0_19)
    d/dt(rw_0_20) <- (rw_0_20 > -0.5) * (kinfect_super * (ti_0 * g_20 + ti_20 * g_0))
    d/dt(iw_0_20) <- (rw_0_20 > -0.5) * exp(-rw_0_20)
    d/dt(rw_0_21) <- (rw_0_21 > -0.5) * (kinfect_super * (ti_0 * g_21 + ti_21 * g_0))
    d/dt(iw_0_21) <- (rw_0_21 > -0.5) * exp(-rw_0_21)
    d/dt(rw_0_22) <- (rw_0_22 > -0.5) * (kinfect_super * (ti_0 * g_22 + ti_22 * g_0))
    d/dt(iw_0_22) <- (rw_0_22 > -0.5) * exp(-rw_0_22)
    d/dt(rw_0_23) <- (rw_0_23 > -0.5) * (kinfect_super * (ti_0 * g_23 + ti_23 * g_0))
    d/dt(iw_0_23) <- (rw_0_23 > -0.5) * exp(-rw_0_23)
    d/dt(rw_0_24) <- (rw_0_24 > -0.5) * (kinfect_super * (ti_0 * g_24 + ti_24 * g_0))
    d/dt(iw_0_24) <- (rw_0_24 > -0.5) * exp(-rw_0_24)
    d/dt(rw_0_25) <- (rw_0_25 > -0.5) * (kinfect_super * (ti_0 * g_25 + ti_25 * g_0))
    d/dt(iw_0_25) <- (rw_0_25 > -0.5) * exp(-rw_0_25)
    d/dt(rw_0_26) <- (rw_0_26 > -0.5) * (kinfect_super * (ti_0 * g_26 + ti_26 * g_0))
    d/dt(iw_0_26) <- (rw_0_26 > -0.5) * exp(-rw_0_26)
    d/dt(rw_0_27) <- (rw_0_27 > -0.5) * (kinfect_super * (ti_0 * g_27 + ti_27 * g_0))
    d/dt(iw_0_27) <- (rw_0_27 > -0.5) * exp(-rw_0_27)
    d/dt(rw_0_28) <- (rw_0_28 > -0.5) * (kinfect_super * (ti_0 * g_28 + ti_28 * g_0))
    d/dt(iw_0_28) <- (rw_0_28 > -0.5) * exp(-rw_0_28)
    d/dt(rw_0_29) <- (rw_0_29 > -0.5) * (kinfect_super * (ti_0 * g_29 + ti_29 * g_0))
    d/dt(iw_0_29) <- (rw_0_29 > -0.5) * exp(-rw_0_29)
    d/dt(rw_0_30) <- (rw_0_30 > -0.5) * (kinfect_super * (ti_0 * g_30 + ti_30 * g_0))
    d/dt(iw_0_30) <- (rw_0_30 > -0.5) * exp(-rw_0_30)
    d/dt(rw_0_31) <- (rw_0_31 > -0.5) * (kinfect_super * (ti_0 * g_31 + ti_31 * g_0))
    d/dt(iw_0_31) <- (rw_0_31 > -0.5) * exp(-rw_0_31)
    d/dt(rw_1_1) <- (rw_1_1 > -0.5) * (kinfect_super * ti_1 * g_1)
    d/dt(iw_1_1) <- (rw_1_1 > -0.5) * exp(-rw_1_1)
    d/dt(rw_1_2) <- (rw_1_2 > -0.5) * (kinfect_super * (ti_1 * g_2 + ti_2 * g_1))
    d/dt(iw_1_2) <- (rw_1_2 > -0.5) * exp(-rw_1_2)
    d/dt(rw_1_3) <- (rw_1_3 > -0.5) * (kinfect_super * (ti_1 * g_3 + ti_3 * g_1))
    d/dt(iw_1_3) <- (rw_1_3 > -0.5) * exp(-rw_1_3)
    d/dt(rw_1_4) <- (rw_1_4 > -0.5) * (kinfect_super * (ti_1 * g_4 + ti_4 * g_1))
    d/dt(iw_1_4) <- (rw_1_4 > -0.5) * exp(-rw_1_4)
    d/dt(rw_1_5) <- (rw_1_5 > -0.5) * (kinfect_super * (ti_1 * g_5 + ti_5 * g_1))
    d/dt(iw_1_5) <- (rw_1_5 > -0.5) * exp(-rw_1_5)
    d/dt(rw_1_6) <- (rw_1_6 > -0.5) * (kinfect_super * (ti_1 * g_6 + ti_6 * g_1))
    d/dt(iw_1_6) <- (rw_1_6 > -0.5) * exp(-rw_1_6)
    d/dt(rw_1_7) <- (rw_1_7 > -0.5) * (kinfect_super * (ti_1 * g_7 + ti_7 * g_1))
    d/dt(iw_1_7) <- (rw_1_7 > -0.5) * exp(-rw_1_7)
    d/dt(rw_1_8) <- (rw_1_8 > -0.5) * (kinfect_super * (ti_1 * g_8 + ti_8 * g_1))
    d/dt(iw_1_8) <- (rw_1_8 > -0.5) * exp(-rw_1_8)
    d/dt(rw_1_9) <- (rw_1_9 > -0.5) * (kinfect_super * (ti_1 * g_9 + ti_9 * g_1))
    d/dt(iw_1_9) <- (rw_1_9 > -0.5) * exp(-rw_1_9)
    d/dt(rw_1_10) <- (rw_1_10 > -0.5) * (kinfect_super * (ti_1 * g_10 + ti_10 * g_1))
    d/dt(iw_1_10) <- (rw_1_10 > -0.5) * exp(-rw_1_10)
    d/dt(rw_1_11) <- (rw_1_11 > -0.5) * (kinfect_super * (ti_1 * g_11 + ti_11 * g_1))
    d/dt(iw_1_11) <- (rw_1_11 > -0.5) * exp(-rw_1_11)
    d/dt(rw_1_12) <- (rw_1_12 > -0.5) * (kinfect_super * (ti_1 * g_12 + ti_12 * g_1))
    d/dt(iw_1_12) <- (rw_1_12 > -0.5) * exp(-rw_1_12)
    d/dt(rw_1_13) <- (rw_1_13 > -0.5) * (kinfect_super * (ti_1 * g_13 + ti_13 * g_1))
    d/dt(iw_1_13) <- (rw_1_13 > -0.5) * exp(-rw_1_13)
    d/dt(rw_1_14) <- (rw_1_14 > -0.5) * (kinfect_super * (ti_1 * g_14 + ti_14 * g_1))
    d/dt(iw_1_14) <- (rw_1_14 > -0.5) * exp(-rw_1_14)
    d/dt(rw_1_15) <- (rw_1_15 > -0.5) * (kinfect_super * (ti_1 * g_15 + ti_15 * g_1))
    d/dt(iw_1_15) <- (rw_1_15 > -0.5) * exp(-rw_1_15)
    d/dt(rw_1_16) <- (rw_1_16 > -0.5) * (kinfect_super * (ti_1 * g_16 + ti_16 * g_1))
    d/dt(iw_1_16) <- (rw_1_16 > -0.5) * exp(-rw_1_16)
    d/dt(rw_1_17) <- (rw_1_17 > -0.5) * (kinfect_super * (ti_1 * g_17 + ti_17 * g_1))
    d/dt(iw_1_17) <- (rw_1_17 > -0.5) * exp(-rw_1_17)
    d/dt(rw_1_18) <- (rw_1_18 > -0.5) * (kinfect_super * (ti_1 * g_18 + ti_18 * g_1))
    d/dt(iw_1_18) <- (rw_1_18 > -0.5) * exp(-rw_1_18)
    d/dt(rw_1_19) <- (rw_1_19 > -0.5) * (kinfect_super * (ti_1 * g_19 + ti_19 * g_1))
    d/dt(iw_1_19) <- (rw_1_19 > -0.5) * exp(-rw_1_19)
    d/dt(rw_1_20) <- (rw_1_20 > -0.5) * (kinfect_super * (ti_1 * g_20 + ti_20 * g_1))
    d/dt(iw_1_20) <- (rw_1_20 > -0.5) * exp(-rw_1_20)
    d/dt(rw_1_21) <- (rw_1_21 > -0.5) * (kinfect_super * (ti_1 * g_21 + ti_21 * g_1))
    d/dt(iw_1_21) <- (rw_1_21 > -0.5) * exp(-rw_1_21)
    d/dt(rw_1_22) <- (rw_1_22 > -0.5) * (kinfect_super * (ti_1 * g_22 + ti_22 * g_1))
    d/dt(iw_1_22) <- (rw_1_22 > -0.5) * exp(-rw_1_22)
    d/dt(rw_1_23) <- (rw_1_23 > -0.5) * (kinfect_super * (ti_1 * g_23 + ti_23 * g_1))
    d/dt(iw_1_23) <- (rw_1_23 > -0.5) * exp(-rw_1_23)
    d/dt(rw_1_24) <- (rw_1_24 > -0.5) * (kinfect_super * (ti_1 * g_24 + ti_24 * g_1))
    d/dt(iw_1_24) <- (rw_1_24 > -0.5) * exp(-rw_1_24)
    d/dt(rw_1_25) <- (rw_1_25 > -0.5) * (kinfect_super * (ti_1 * g_25 + ti_25 * g_1))
    d/dt(iw_1_25) <- (rw_1_25 > -0.5) * exp(-rw_1_25)
    d/dt(rw_1_26) <- (rw_1_26 > -0.5) * (kinfect_super * (ti_1 * g_26 + ti_26 * g_1))
    d/dt(iw_1_26) <- (rw_1_26 > -0.5) * exp(-rw_1_26)
    d/dt(rw_1_27) <- (rw_1_27 > -0.5) * (kinfect_super * (ti_1 * g_27 + ti_27 * g_1))
    d/dt(iw_1_27) <- (rw_1_27 > -0.5) * exp(-rw_1_27)
    d/dt(rw_1_28) <- (rw_1_28 > -0.5) * (kinfect_super * (ti_1 * g_28 + ti_28 * g_1))
    d/dt(iw_1_28) <- (rw_1_28 > -0.5) * exp(-rw_1_28)
    d/dt(rw_1_29) <- (rw_1_29 > -0.5) * (kinfect_super * (ti_1 * g_29 + ti_29 * g_1))
    d/dt(iw_1_29) <- (rw_1_29 > -0.5) * exp(-rw_1_29)
    d/dt(rw_1_30) <- (rw_1_30 > -0.5) * (kinfect_super * (ti_1 * g_30 + ti_30 * g_1))
    d/dt(iw_1_30) <- (rw_1_30 > -0.5) * exp(-rw_1_30)
    d/dt(rw_1_31) <- (rw_1_31 > -0.5) * (kinfect_super * (ti_1 * g_31 + ti_31 * g_1))
    d/dt(iw_1_31) <- (rw_1_31 > -0.5) * exp(-rw_1_31)
    d/dt(rw_2_2) <- (rw_2_2 > -0.5) * (kinfect_super * ti_2 * g_2)
    d/dt(iw_2_2) <- (rw_2_2 > -0.5) * exp(-rw_2_2)
    d/dt(rw_2_3) <- (rw_2_3 > -0.5) * (kinfect_super * (ti_2 * g_3 + ti_3 * g_2))
    d/dt(iw_2_3) <- (rw_2_3 > -0.5) * exp(-rw_2_3)
    d/dt(rw_2_4) <- (rw_2_4 > -0.5) * (kinfect_super * (ti_2 * g_4 + ti_4 * g_2))
    d/dt(iw_2_4) <- (rw_2_4 > -0.5) * exp(-rw_2_4)
    d/dt(rw_2_5) <- (rw_2_5 > -0.5) * (kinfect_super * (ti_2 * g_5 + ti_5 * g_2))
    d/dt(iw_2_5) <- (rw_2_5 > -0.5) * exp(-rw_2_5)
    d/dt(rw_2_6) <- (rw_2_6 > -0.5) * (kinfect_super * (ti_2 * g_6 + ti_6 * g_2))
    d/dt(iw_2_6) <- (rw_2_6 > -0.5) * exp(-rw_2_6)
    d/dt(rw_2_7) <- (rw_2_7 > -0.5) * (kinfect_super * (ti_2 * g_7 + ti_7 * g_2))
    d/dt(iw_2_7) <- (rw_2_7 > -0.5) * exp(-rw_2_7)
    d/dt(rw_2_8) <- (rw_2_8 > -0.5) * (kinfect_super * (ti_2 * g_8 + ti_8 * g_2))
    d/dt(iw_2_8) <- (rw_2_8 > -0.5) * exp(-rw_2_8)
    d/dt(rw_2_9) <- (rw_2_9 > -0.5) * (kinfect_super * (ti_2 * g_9 + ti_9 * g_2))
    d/dt(iw_2_9) <- (rw_2_9 > -0.5) * exp(-rw_2_9)
    d/dt(rw_2_10) <- (rw_2_10 > -0.5) * (kinfect_super * (ti_2 * g_10 + ti_10 * g_2))
    d/dt(iw_2_10) <- (rw_2_10 > -0.5) * exp(-rw_2_10)
    d/dt(rw_2_11) <- (rw_2_11 > -0.5) * (kinfect_super * (ti_2 * g_11 + ti_11 * g_2))
    d/dt(iw_2_11) <- (rw_2_11 > -0.5) * exp(-rw_2_11)
    d/dt(rw_2_12) <- (rw_2_12 > -0.5) * (kinfect_super * (ti_2 * g_12 + ti_12 * g_2))
    d/dt(iw_2_12) <- (rw_2_12 > -0.5) * exp(-rw_2_12)
    d/dt(rw_2_13) <- (rw_2_13 > -0.5) * (kinfect_super * (ti_2 * g_13 + ti_13 * g_2))
    d/dt(iw_2_13) <- (rw_2_13 > -0.5) * exp(-rw_2_13)
    d/dt(rw_2_14) <- (rw_2_14 > -0.5) * (kinfect_super * (ti_2 * g_14 + ti_14 * g_2))
    d/dt(iw_2_14) <- (rw_2_14 > -0.5) * exp(-rw_2_14)
    d/dt(rw_2_15) <- (rw_2_15 > -0.5) * (kinfect_super * (ti_2 * g_15 + ti_15 * g_2))
    d/dt(iw_2_15) <- (rw_2_15 > -0.5) * exp(-rw_2_15)
    d/dt(rw_2_16) <- (rw_2_16 > -0.5) * (kinfect_super * (ti_2 * g_16 + ti_16 * g_2))
    d/dt(iw_2_16) <- (rw_2_16 > -0.5) * exp(-rw_2_16)
    d/dt(rw_2_17) <- (rw_2_17 > -0.5) * (kinfect_super * (ti_2 * g_17 + ti_17 * g_2))
    d/dt(iw_2_17) <- (rw_2_17 > -0.5) * exp(-rw_2_17)
    d/dt(rw_2_18) <- (rw_2_18 > -0.5) * (kinfect_super * (ti_2 * g_18 + ti_18 * g_2))
    d/dt(iw_2_18) <- (rw_2_18 > -0.5) * exp(-rw_2_18)
    d/dt(rw_2_19) <- (rw_2_19 > -0.5) * (kinfect_super * (ti_2 * g_19 + ti_19 * g_2))
    d/dt(iw_2_19) <- (rw_2_19 > -0.5) * exp(-rw_2_19)
    d/dt(rw_2_20) <- (rw_2_20 > -0.5) * (kinfect_super * (ti_2 * g_20 + ti_20 * g_2))
    d/dt(iw_2_20) <- (rw_2_20 > -0.5) * exp(-rw_2_20)
    d/dt(rw_2_21) <- (rw_2_21 > -0.5) * (kinfect_super * (ti_2 * g_21 + ti_21 * g_2))
    d/dt(iw_2_21) <- (rw_2_21 > -0.5) * exp(-rw_2_21)
    d/dt(rw_2_22) <- (rw_2_22 > -0.5) * (kinfect_super * (ti_2 * g_22 + ti_22 * g_2))
    d/dt(iw_2_22) <- (rw_2_22 > -0.5) * exp(-rw_2_22)
    d/dt(rw_2_23) <- (rw_2_23 > -0.5) * (kinfect_super * (ti_2 * g_23 + ti_23 * g_2))
    d/dt(iw_2_23) <- (rw_2_23 > -0.5) * exp(-rw_2_23)
    d/dt(rw_2_24) <- (rw_2_24 > -0.5) * (kinfect_super * (ti_2 * g_24 + ti_24 * g_2))
    d/dt(iw_2_24) <- (rw_2_24 > -0.5) * exp(-rw_2_24)
    d/dt(rw_2_25) <- (rw_2_25 > -0.5) * (kinfect_super * (ti_2 * g_25 + ti_25 * g_2))
    d/dt(iw_2_25) <- (rw_2_25 > -0.5) * exp(-rw_2_25)
    d/dt(rw_2_26) <- (rw_2_26 > -0.5) * (kinfect_super * (ti_2 * g_26 + ti_26 * g_2))
    d/dt(iw_2_26) <- (rw_2_26 > -0.5) * exp(-rw_2_26)
    d/dt(rw_2_27) <- (rw_2_27 > -0.5) * (kinfect_super * (ti_2 * g_27 + ti_27 * g_2))
    d/dt(iw_2_27) <- (rw_2_27 > -0.5) * exp(-rw_2_27)
    d/dt(rw_2_28) <- (rw_2_28 > -0.5) * (kinfect_super * (ti_2 * g_28 + ti_28 * g_2))
    d/dt(iw_2_28) <- (rw_2_28 > -0.5) * exp(-rw_2_28)
    d/dt(rw_2_29) <- (rw_2_29 > -0.5) * (kinfect_super * (ti_2 * g_29 + ti_29 * g_2))
    d/dt(iw_2_29) <- (rw_2_29 > -0.5) * exp(-rw_2_29)
    d/dt(rw_2_30) <- (rw_2_30 > -0.5) * (kinfect_super * (ti_2 * g_30 + ti_30 * g_2))
    d/dt(iw_2_30) <- (rw_2_30 > -0.5) * exp(-rw_2_30)
    d/dt(rw_2_31) <- (rw_2_31 > -0.5) * (kinfect_super * (ti_2 * g_31 + ti_31 * g_2))
    d/dt(iw_2_31) <- (rw_2_31 > -0.5) * exp(-rw_2_31)
    d/dt(rw_3_3) <- (rw_3_3 > -0.5) * (kinfect_super * ti_3 * g_3)
    d/dt(iw_3_3) <- (rw_3_3 > -0.5) * exp(-rw_3_3)
    d/dt(rw_3_4) <- (rw_3_4 > -0.5) * (kinfect_super * (ti_3 * g_4 + ti_4 * g_3))
    d/dt(iw_3_4) <- (rw_3_4 > -0.5) * exp(-rw_3_4)
    d/dt(rw_3_5) <- (rw_3_5 > -0.5) * (kinfect_super * (ti_3 * g_5 + ti_5 * g_3))
    d/dt(iw_3_5) <- (rw_3_5 > -0.5) * exp(-rw_3_5)
    d/dt(rw_3_6) <- (rw_3_6 > -0.5) * (kinfect_super * (ti_3 * g_6 + ti_6 * g_3))
    d/dt(iw_3_6) <- (rw_3_6 > -0.5) * exp(-rw_3_6)
    d/dt(rw_3_7) <- (rw_3_7 > -0.5) * (kinfect_super * (ti_3 * g_7 + ti_7 * g_3))
    d/dt(iw_3_7) <- (rw_3_7 > -0.5) * exp(-rw_3_7)
    d/dt(rw_3_8) <- (rw_3_8 > -0.5) * (kinfect_super * (ti_3 * g_8 + ti_8 * g_3))
    d/dt(iw_3_8) <- (rw_3_8 > -0.5) * exp(-rw_3_8)
    d/dt(rw_3_9) <- (rw_3_9 > -0.5) * (kinfect_super * (ti_3 * g_9 + ti_9 * g_3))
    d/dt(iw_3_9) <- (rw_3_9 > -0.5) * exp(-rw_3_9)
    d/dt(rw_3_10) <- (rw_3_10 > -0.5) * (kinfect_super * (ti_3 * g_10 + ti_10 * g_3))
    d/dt(iw_3_10) <- (rw_3_10 > -0.5) * exp(-rw_3_10)
    d/dt(rw_3_11) <- (rw_3_11 > -0.5) * (kinfect_super * (ti_3 * g_11 + ti_11 * g_3))
    d/dt(iw_3_11) <- (rw_3_11 > -0.5) * exp(-rw_3_11)
    d/dt(rw_3_12) <- (rw_3_12 > -0.5) * (kinfect_super * (ti_3 * g_12 + ti_12 * g_3))
    d/dt(iw_3_12) <- (rw_3_12 > -0.5) * exp(-rw_3_12)
    d/dt(rw_3_13) <- (rw_3_13 > -0.5) * (kinfect_super * (ti_3 * g_13 + ti_13 * g_3))
    d/dt(iw_3_13) <- (rw_3_13 > -0.5) * exp(-rw_3_13)
    d/dt(rw_3_14) <- (rw_3_14 > -0.5) * (kinfect_super * (ti_3 * g_14 + ti_14 * g_3))
    d/dt(iw_3_14) <- (rw_3_14 > -0.5) * exp(-rw_3_14)
    d/dt(rw_3_15) <- (rw_3_15 > -0.5) * (kinfect_super * (ti_3 * g_15 + ti_15 * g_3))
    d/dt(iw_3_15) <- (rw_3_15 > -0.5) * exp(-rw_3_15)
    d/dt(rw_3_16) <- (rw_3_16 > -0.5) * (kinfect_super * (ti_3 * g_16 + ti_16 * g_3))
    d/dt(iw_3_16) <- (rw_3_16 > -0.5) * exp(-rw_3_16)
    d/dt(rw_3_17) <- (rw_3_17 > -0.5) * (kinfect_super * (ti_3 * g_17 + ti_17 * g_3))
    d/dt(iw_3_17) <- (rw_3_17 > -0.5) * exp(-rw_3_17)
    d/dt(rw_3_18) <- (rw_3_18 > -0.5) * (kinfect_super * (ti_3 * g_18 + ti_18 * g_3))
    d/dt(iw_3_18) <- (rw_3_18 > -0.5) * exp(-rw_3_18)
    d/dt(rw_3_19) <- (rw_3_19 > -0.5) * (kinfect_super * (ti_3 * g_19 + ti_19 * g_3))
    d/dt(iw_3_19) <- (rw_3_19 > -0.5) * exp(-rw_3_19)
    d/dt(rw_3_20) <- (rw_3_20 > -0.5) * (kinfect_super * (ti_3 * g_20 + ti_20 * g_3))
    d/dt(iw_3_20) <- (rw_3_20 > -0.5) * exp(-rw_3_20)
    d/dt(rw_3_21) <- (rw_3_21 > -0.5) * (kinfect_super * (ti_3 * g_21 + ti_21 * g_3))
    d/dt(iw_3_21) <- (rw_3_21 > -0.5) * exp(-rw_3_21)
    d/dt(rw_3_22) <- (rw_3_22 > -0.5) * (kinfect_super * (ti_3 * g_22 + ti_22 * g_3))
    d/dt(iw_3_22) <- (rw_3_22 > -0.5) * exp(-rw_3_22)
    d/dt(rw_3_23) <- (rw_3_23 > -0.5) * (kinfect_super * (ti_3 * g_23 + ti_23 * g_3))
    d/dt(iw_3_23) <- (rw_3_23 > -0.5) * exp(-rw_3_23)
    d/dt(rw_3_24) <- (rw_3_24 > -0.5) * (kinfect_super * (ti_3 * g_24 + ti_24 * g_3))
    d/dt(iw_3_24) <- (rw_3_24 > -0.5) * exp(-rw_3_24)
    d/dt(rw_3_25) <- (rw_3_25 > -0.5) * (kinfect_super * (ti_3 * g_25 + ti_25 * g_3))
    d/dt(iw_3_25) <- (rw_3_25 > -0.5) * exp(-rw_3_25)
    d/dt(rw_3_26) <- (rw_3_26 > -0.5) * (kinfect_super * (ti_3 * g_26 + ti_26 * g_3))
    d/dt(iw_3_26) <- (rw_3_26 > -0.5) * exp(-rw_3_26)
    d/dt(rw_3_27) <- (rw_3_27 > -0.5) * (kinfect_super * (ti_3 * g_27 + ti_27 * g_3))
    d/dt(iw_3_27) <- (rw_3_27 > -0.5) * exp(-rw_3_27)
    d/dt(rw_3_28) <- (rw_3_28 > -0.5) * (kinfect_super * (ti_3 * g_28 + ti_28 * g_3))
    d/dt(iw_3_28) <- (rw_3_28 > -0.5) * exp(-rw_3_28)
    d/dt(rw_3_29) <- (rw_3_29 > -0.5) * (kinfect_super * (ti_3 * g_29 + ti_29 * g_3))
    d/dt(iw_3_29) <- (rw_3_29 > -0.5) * exp(-rw_3_29)
    d/dt(rw_3_30) <- (rw_3_30 > -0.5) * (kinfect_super * (ti_3 * g_30 + ti_30 * g_3))
    d/dt(iw_3_30) <- (rw_3_30 > -0.5) * exp(-rw_3_30)
    d/dt(rw_3_31) <- (rw_3_31 > -0.5) * (kinfect_super * (ti_3 * g_31 + ti_31 * g_3))
    d/dt(iw_3_31) <- (rw_3_31 > -0.5) * exp(-rw_3_31)
    d/dt(rw_4_4) <- (rw_4_4 > -0.5) * (kinfect_super * ti_4 * g_4)
    d/dt(iw_4_4) <- (rw_4_4 > -0.5) * exp(-rw_4_4)
    d/dt(rw_4_5) <- (rw_4_5 > -0.5) * (kinfect_super * (ti_4 * g_5 + ti_5 * g_4))
    d/dt(iw_4_5) <- (rw_4_5 > -0.5) * exp(-rw_4_5)
    d/dt(rw_4_6) <- (rw_4_6 > -0.5) * (kinfect_super * (ti_4 * g_6 + ti_6 * g_4))
    d/dt(iw_4_6) <- (rw_4_6 > -0.5) * exp(-rw_4_6)
    d/dt(rw_4_7) <- (rw_4_7 > -0.5) * (kinfect_super * (ti_4 * g_7 + ti_7 * g_4))
    d/dt(iw_4_7) <- (rw_4_7 > -0.5) * exp(-rw_4_7)
    d/dt(rw_4_8) <- (rw_4_8 > -0.5) * (kinfect_super * (ti_4 * g_8 + ti_8 * g_4))
    d/dt(iw_4_8) <- (rw_4_8 > -0.5) * exp(-rw_4_8)
    d/dt(rw_4_9) <- (rw_4_9 > -0.5) * (kinfect_super * (ti_4 * g_9 + ti_9 * g_4))
    d/dt(iw_4_9) <- (rw_4_9 > -0.5) * exp(-rw_4_9)
    d/dt(rw_4_10) <- (rw_4_10 > -0.5) * (kinfect_super * (ti_4 * g_10 + ti_10 * g_4))
    d/dt(iw_4_10) <- (rw_4_10 > -0.5) * exp(-rw_4_10)
    d/dt(rw_4_11) <- (rw_4_11 > -0.5) * (kinfect_super * (ti_4 * g_11 + ti_11 * g_4))
    d/dt(iw_4_11) <- (rw_4_11 > -0.5) * exp(-rw_4_11)
    d/dt(rw_4_12) <- (rw_4_12 > -0.5) * (kinfect_super * (ti_4 * g_12 + ti_12 * g_4))
    d/dt(iw_4_12) <- (rw_4_12 > -0.5) * exp(-rw_4_12)
    d/dt(rw_4_13) <- (rw_4_13 > -0.5) * (kinfect_super * (ti_4 * g_13 + ti_13 * g_4))
    d/dt(iw_4_13) <- (rw_4_13 > -0.5) * exp(-rw_4_13)
    d/dt(rw_4_14) <- (rw_4_14 > -0.5) * (kinfect_super * (ti_4 * g_14 + ti_14 * g_4))
    d/dt(iw_4_14) <- (rw_4_14 > -0.5) * exp(-rw_4_14)
    d/dt(rw_4_15) <- (rw_4_15 > -0.5) * (kinfect_super * (ti_4 * g_15 + ti_15 * g_4))
    d/dt(iw_4_15) <- (rw_4_15 > -0.5) * exp(-rw_4_15)
    d/dt(rw_4_16) <- (rw_4_16 > -0.5) * (kinfect_super * (ti_4 * g_16 + ti_16 * g_4))
    d/dt(iw_4_16) <- (rw_4_16 > -0.5) * exp(-rw_4_16)
    d/dt(rw_4_17) <- (rw_4_17 > -0.5) * (kinfect_super * (ti_4 * g_17 + ti_17 * g_4))
    d/dt(iw_4_17) <- (rw_4_17 > -0.5) * exp(-rw_4_17)
    d/dt(rw_4_18) <- (rw_4_18 > -0.5) * (kinfect_super * (ti_4 * g_18 + ti_18 * g_4))
    d/dt(iw_4_18) <- (rw_4_18 > -0.5) * exp(-rw_4_18)
    d/dt(rw_4_19) <- (rw_4_19 > -0.5) * (kinfect_super * (ti_4 * g_19 + ti_19 * g_4))
    d/dt(iw_4_19) <- (rw_4_19 > -0.5) * exp(-rw_4_19)
    d/dt(rw_4_20) <- (rw_4_20 > -0.5) * (kinfect_super * (ti_4 * g_20 + ti_20 * g_4))
    d/dt(iw_4_20) <- (rw_4_20 > -0.5) * exp(-rw_4_20)
    d/dt(rw_4_21) <- (rw_4_21 > -0.5) * (kinfect_super * (ti_4 * g_21 + ti_21 * g_4))
    d/dt(iw_4_21) <- (rw_4_21 > -0.5) * exp(-rw_4_21)
    d/dt(rw_4_22) <- (rw_4_22 > -0.5) * (kinfect_super * (ti_4 * g_22 + ti_22 * g_4))
    d/dt(iw_4_22) <- (rw_4_22 > -0.5) * exp(-rw_4_22)
    d/dt(rw_4_23) <- (rw_4_23 > -0.5) * (kinfect_super * (ti_4 * g_23 + ti_23 * g_4))
    d/dt(iw_4_23) <- (rw_4_23 > -0.5) * exp(-rw_4_23)
    d/dt(rw_4_24) <- (rw_4_24 > -0.5) * (kinfect_super * (ti_4 * g_24 + ti_24 * g_4))
    d/dt(iw_4_24) <- (rw_4_24 > -0.5) * exp(-rw_4_24)
    d/dt(rw_4_25) <- (rw_4_25 > -0.5) * (kinfect_super * (ti_4 * g_25 + ti_25 * g_4))
    d/dt(iw_4_25) <- (rw_4_25 > -0.5) * exp(-rw_4_25)
    d/dt(rw_4_26) <- (rw_4_26 > -0.5) * (kinfect_super * (ti_4 * g_26 + ti_26 * g_4))
    d/dt(iw_4_26) <- (rw_4_26 > -0.5) * exp(-rw_4_26)
    d/dt(rw_4_27) <- (rw_4_27 > -0.5) * (kinfect_super * (ti_4 * g_27 + ti_27 * g_4))
    d/dt(iw_4_27) <- (rw_4_27 > -0.5) * exp(-rw_4_27)
    d/dt(rw_4_28) <- (rw_4_28 > -0.5) * (kinfect_super * (ti_4 * g_28 + ti_28 * g_4))
    d/dt(iw_4_28) <- (rw_4_28 > -0.5) * exp(-rw_4_28)
    d/dt(rw_4_29) <- (rw_4_29 > -0.5) * (kinfect_super * (ti_4 * g_29 + ti_29 * g_4))
    d/dt(iw_4_29) <- (rw_4_29 > -0.5) * exp(-rw_4_29)
    d/dt(rw_4_30) <- (rw_4_30 > -0.5) * (kinfect_super * (ti_4 * g_30 + ti_30 * g_4))
    d/dt(iw_4_30) <- (rw_4_30 > -0.5) * exp(-rw_4_30)
    d/dt(rw_4_31) <- (rw_4_31 > -0.5) * (kinfect_super * (ti_4 * g_31 + ti_31 * g_4))
    d/dt(iw_4_31) <- (rw_4_31 > -0.5) * exp(-rw_4_31)
    d/dt(rw_5_5) <- (rw_5_5 > -0.5) * (kinfect_super * ti_5 * g_5)
    d/dt(iw_5_5) <- (rw_5_5 > -0.5) * exp(-rw_5_5)
    d/dt(rw_5_6) <- (rw_5_6 > -0.5) * (kinfect_super * (ti_5 * g_6 + ti_6 * g_5))
    d/dt(iw_5_6) <- (rw_5_6 > -0.5) * exp(-rw_5_6)
    d/dt(rw_5_7) <- (rw_5_7 > -0.5) * (kinfect_super * (ti_5 * g_7 + ti_7 * g_5))
    d/dt(iw_5_7) <- (rw_5_7 > -0.5) * exp(-rw_5_7)
    d/dt(rw_5_8) <- (rw_5_8 > -0.5) * (kinfect_super * (ti_5 * g_8 + ti_8 * g_5))
    d/dt(iw_5_8) <- (rw_5_8 > -0.5) * exp(-rw_5_8)
    d/dt(rw_5_9) <- (rw_5_9 > -0.5) * (kinfect_super * (ti_5 * g_9 + ti_9 * g_5))
    d/dt(iw_5_9) <- (rw_5_9 > -0.5) * exp(-rw_5_9)
    d/dt(rw_5_10) <- (rw_5_10 > -0.5) * (kinfect_super * (ti_5 * g_10 + ti_10 * g_5))
    d/dt(iw_5_10) <- (rw_5_10 > -0.5) * exp(-rw_5_10)
    d/dt(rw_5_11) <- (rw_5_11 > -0.5) * (kinfect_super * (ti_5 * g_11 + ti_11 * g_5))
    d/dt(iw_5_11) <- (rw_5_11 > -0.5) * exp(-rw_5_11)
    d/dt(rw_5_12) <- (rw_5_12 > -0.5) * (kinfect_super * (ti_5 * g_12 + ti_12 * g_5))
    d/dt(iw_5_12) <- (rw_5_12 > -0.5) * exp(-rw_5_12)
    d/dt(rw_5_13) <- (rw_5_13 > -0.5) * (kinfect_super * (ti_5 * g_13 + ti_13 * g_5))
    d/dt(iw_5_13) <- (rw_5_13 > -0.5) * exp(-rw_5_13)
    d/dt(rw_5_14) <- (rw_5_14 > -0.5) * (kinfect_super * (ti_5 * g_14 + ti_14 * g_5))
    d/dt(iw_5_14) <- (rw_5_14 > -0.5) * exp(-rw_5_14)
    d/dt(rw_5_15) <- (rw_5_15 > -0.5) * (kinfect_super * (ti_5 * g_15 + ti_15 * g_5))
    d/dt(iw_5_15) <- (rw_5_15 > -0.5) * exp(-rw_5_15)
    d/dt(rw_5_16) <- (rw_5_16 > -0.5) * (kinfect_super * (ti_5 * g_16 + ti_16 * g_5))
    d/dt(iw_5_16) <- (rw_5_16 > -0.5) * exp(-rw_5_16)
    d/dt(rw_5_17) <- (rw_5_17 > -0.5) * (kinfect_super * (ti_5 * g_17 + ti_17 * g_5))
    d/dt(iw_5_17) <- (rw_5_17 > -0.5) * exp(-rw_5_17)
    d/dt(rw_5_18) <- (rw_5_18 > -0.5) * (kinfect_super * (ti_5 * g_18 + ti_18 * g_5))
    d/dt(iw_5_18) <- (rw_5_18 > -0.5) * exp(-rw_5_18)
    d/dt(rw_5_19) <- (rw_5_19 > -0.5) * (kinfect_super * (ti_5 * g_19 + ti_19 * g_5))
    d/dt(iw_5_19) <- (rw_5_19 > -0.5) * exp(-rw_5_19)
    d/dt(rw_5_20) <- (rw_5_20 > -0.5) * (kinfect_super * (ti_5 * g_20 + ti_20 * g_5))
    d/dt(iw_5_20) <- (rw_5_20 > -0.5) * exp(-rw_5_20)
    d/dt(rw_5_21) <- (rw_5_21 > -0.5) * (kinfect_super * (ti_5 * g_21 + ti_21 * g_5))
    d/dt(iw_5_21) <- (rw_5_21 > -0.5) * exp(-rw_5_21)
    d/dt(rw_5_22) <- (rw_5_22 > -0.5) * (kinfect_super * (ti_5 * g_22 + ti_22 * g_5))
    d/dt(iw_5_22) <- (rw_5_22 > -0.5) * exp(-rw_5_22)
    d/dt(rw_5_23) <- (rw_5_23 > -0.5) * (kinfect_super * (ti_5 * g_23 + ti_23 * g_5))
    d/dt(iw_5_23) <- (rw_5_23 > -0.5) * exp(-rw_5_23)
    d/dt(rw_5_24) <- (rw_5_24 > -0.5) * (kinfect_super * (ti_5 * g_24 + ti_24 * g_5))
    d/dt(iw_5_24) <- (rw_5_24 > -0.5) * exp(-rw_5_24)
    d/dt(rw_5_25) <- (rw_5_25 > -0.5) * (kinfect_super * (ti_5 * g_25 + ti_25 * g_5))
    d/dt(iw_5_25) <- (rw_5_25 > -0.5) * exp(-rw_5_25)
    d/dt(rw_5_26) <- (rw_5_26 > -0.5) * (kinfect_super * (ti_5 * g_26 + ti_26 * g_5))
    d/dt(iw_5_26) <- (rw_5_26 > -0.5) * exp(-rw_5_26)
    d/dt(rw_5_27) <- (rw_5_27 > -0.5) * (kinfect_super * (ti_5 * g_27 + ti_27 * g_5))
    d/dt(iw_5_27) <- (rw_5_27 > -0.5) * exp(-rw_5_27)
    d/dt(rw_5_28) <- (rw_5_28 > -0.5) * (kinfect_super * (ti_5 * g_28 + ti_28 * g_5))
    d/dt(iw_5_28) <- (rw_5_28 > -0.5) * exp(-rw_5_28)
    d/dt(rw_5_29) <- (rw_5_29 > -0.5) * (kinfect_super * (ti_5 * g_29 + ti_29 * g_5))
    d/dt(iw_5_29) <- (rw_5_29 > -0.5) * exp(-rw_5_29)
    d/dt(rw_5_30) <- (rw_5_30 > -0.5) * (kinfect_super * (ti_5 * g_30 + ti_30 * g_5))
    d/dt(iw_5_30) <- (rw_5_30 > -0.5) * exp(-rw_5_30)
    d/dt(rw_5_31) <- (rw_5_31 > -0.5) * (kinfect_super * (ti_5 * g_31 + ti_31 * g_5))
    d/dt(iw_5_31) <- (rw_5_31 > -0.5) * exp(-rw_5_31)
    d/dt(rw_6_6) <- (rw_6_6 > -0.5) * (kinfect_super * ti_6 * g_6)
    d/dt(iw_6_6) <- (rw_6_6 > -0.5) * exp(-rw_6_6)
    d/dt(rw_6_7) <- (rw_6_7 > -0.5) * (kinfect_super * (ti_6 * g_7 + ti_7 * g_6))
    d/dt(iw_6_7) <- (rw_6_7 > -0.5) * exp(-rw_6_7)
    d/dt(rw_6_8) <- (rw_6_8 > -0.5) * (kinfect_super * (ti_6 * g_8 + ti_8 * g_6))
    d/dt(iw_6_8) <- (rw_6_8 > -0.5) * exp(-rw_6_8)
    d/dt(rw_6_9) <- (rw_6_9 > -0.5) * (kinfect_super * (ti_6 * g_9 + ti_9 * g_6))
    d/dt(iw_6_9) <- (rw_6_9 > -0.5) * exp(-rw_6_9)
    d/dt(rw_6_10) <- (rw_6_10 > -0.5) * (kinfect_super * (ti_6 * g_10 + ti_10 * g_6))
    d/dt(iw_6_10) <- (rw_6_10 > -0.5) * exp(-rw_6_10)
    d/dt(rw_6_11) <- (rw_6_11 > -0.5) * (kinfect_super * (ti_6 * g_11 + ti_11 * g_6))
    d/dt(iw_6_11) <- (rw_6_11 > -0.5) * exp(-rw_6_11)
    d/dt(rw_6_12) <- (rw_6_12 > -0.5) * (kinfect_super * (ti_6 * g_12 + ti_12 * g_6))
    d/dt(iw_6_12) <- (rw_6_12 > -0.5) * exp(-rw_6_12)
    d/dt(rw_6_13) <- (rw_6_13 > -0.5) * (kinfect_super * (ti_6 * g_13 + ti_13 * g_6))
    d/dt(iw_6_13) <- (rw_6_13 > -0.5) * exp(-rw_6_13)
    d/dt(rw_6_14) <- (rw_6_14 > -0.5) * (kinfect_super * (ti_6 * g_14 + ti_14 * g_6))
    d/dt(iw_6_14) <- (rw_6_14 > -0.5) * exp(-rw_6_14)
    d/dt(rw_6_15) <- (rw_6_15 > -0.5) * (kinfect_super * (ti_6 * g_15 + ti_15 * g_6))
    d/dt(iw_6_15) <- (rw_6_15 > -0.5) * exp(-rw_6_15)
    d/dt(rw_6_16) <- (rw_6_16 > -0.5) * (kinfect_super * (ti_6 * g_16 + ti_16 * g_6))
    d/dt(iw_6_16) <- (rw_6_16 > -0.5) * exp(-rw_6_16)
    d/dt(rw_6_17) <- (rw_6_17 > -0.5) * (kinfect_super * (ti_6 * g_17 + ti_17 * g_6))
    d/dt(iw_6_17) <- (rw_6_17 > -0.5) * exp(-rw_6_17)
    d/dt(rw_6_18) <- (rw_6_18 > -0.5) * (kinfect_super * (ti_6 * g_18 + ti_18 * g_6))
    d/dt(iw_6_18) <- (rw_6_18 > -0.5) * exp(-rw_6_18)
    d/dt(rw_6_19) <- (rw_6_19 > -0.5) * (kinfect_super * (ti_6 * g_19 + ti_19 * g_6))
    d/dt(iw_6_19) <- (rw_6_19 > -0.5) * exp(-rw_6_19)
    d/dt(rw_6_20) <- (rw_6_20 > -0.5) * (kinfect_super * (ti_6 * g_20 + ti_20 * g_6))
    d/dt(iw_6_20) <- (rw_6_20 > -0.5) * exp(-rw_6_20)
    d/dt(rw_6_21) <- (rw_6_21 > -0.5) * (kinfect_super * (ti_6 * g_21 + ti_21 * g_6))
    d/dt(iw_6_21) <- (rw_6_21 > -0.5) * exp(-rw_6_21)
    d/dt(rw_6_22) <- (rw_6_22 > -0.5) * (kinfect_super * (ti_6 * g_22 + ti_22 * g_6))
    d/dt(iw_6_22) <- (rw_6_22 > -0.5) * exp(-rw_6_22)
    d/dt(rw_6_23) <- (rw_6_23 > -0.5) * (kinfect_super * (ti_6 * g_23 + ti_23 * g_6))
    d/dt(iw_6_23) <- (rw_6_23 > -0.5) * exp(-rw_6_23)
    d/dt(rw_6_24) <- (rw_6_24 > -0.5) * (kinfect_super * (ti_6 * g_24 + ti_24 * g_6))
    d/dt(iw_6_24) <- (rw_6_24 > -0.5) * exp(-rw_6_24)
    d/dt(rw_6_25) <- (rw_6_25 > -0.5) * (kinfect_super * (ti_6 * g_25 + ti_25 * g_6))
    d/dt(iw_6_25) <- (rw_6_25 > -0.5) * exp(-rw_6_25)
    d/dt(rw_6_26) <- (rw_6_26 > -0.5) * (kinfect_super * (ti_6 * g_26 + ti_26 * g_6))
    d/dt(iw_6_26) <- (rw_6_26 > -0.5) * exp(-rw_6_26)
    d/dt(rw_6_27) <- (rw_6_27 > -0.5) * (kinfect_super * (ti_6 * g_27 + ti_27 * g_6))
    d/dt(iw_6_27) <- (rw_6_27 > -0.5) * exp(-rw_6_27)
    d/dt(rw_6_28) <- (rw_6_28 > -0.5) * (kinfect_super * (ti_6 * g_28 + ti_28 * g_6))
    d/dt(iw_6_28) <- (rw_6_28 > -0.5) * exp(-rw_6_28)
    d/dt(rw_6_29) <- (rw_6_29 > -0.5) * (kinfect_super * (ti_6 * g_29 + ti_29 * g_6))
    d/dt(iw_6_29) <- (rw_6_29 > -0.5) * exp(-rw_6_29)
    d/dt(rw_6_30) <- (rw_6_30 > -0.5) * (kinfect_super * (ti_6 * g_30 + ti_30 * g_6))
    d/dt(iw_6_30) <- (rw_6_30 > -0.5) * exp(-rw_6_30)
    d/dt(rw_6_31) <- (rw_6_31 > -0.5) * (kinfect_super * (ti_6 * g_31 + ti_31 * g_6))
    d/dt(iw_6_31) <- (rw_6_31 > -0.5) * exp(-rw_6_31)
    d/dt(rw_7_7) <- (rw_7_7 > -0.5) * (kinfect_super * ti_7 * g_7)
    d/dt(iw_7_7) <- (rw_7_7 > -0.5) * exp(-rw_7_7)
    d/dt(rw_7_8) <- (rw_7_8 > -0.5) * (kinfect_super * (ti_7 * g_8 + ti_8 * g_7))
    d/dt(iw_7_8) <- (rw_7_8 > -0.5) * exp(-rw_7_8)
    d/dt(rw_7_9) <- (rw_7_9 > -0.5) * (kinfect_super * (ti_7 * g_9 + ti_9 * g_7))
    d/dt(iw_7_9) <- (rw_7_9 > -0.5) * exp(-rw_7_9)
    d/dt(rw_7_10) <- (rw_7_10 > -0.5) * (kinfect_super * (ti_7 * g_10 + ti_10 * g_7))
    d/dt(iw_7_10) <- (rw_7_10 > -0.5) * exp(-rw_7_10)
    d/dt(rw_7_11) <- (rw_7_11 > -0.5) * (kinfect_super * (ti_7 * g_11 + ti_11 * g_7))
    d/dt(iw_7_11) <- (rw_7_11 > -0.5) * exp(-rw_7_11)
    d/dt(rw_7_12) <- (rw_7_12 > -0.5) * (kinfect_super * (ti_7 * g_12 + ti_12 * g_7))
    d/dt(iw_7_12) <- (rw_7_12 > -0.5) * exp(-rw_7_12)
    d/dt(rw_7_13) <- (rw_7_13 > -0.5) * (kinfect_super * (ti_7 * g_13 + ti_13 * g_7))
    d/dt(iw_7_13) <- (rw_7_13 > -0.5) * exp(-rw_7_13)
    d/dt(rw_7_14) <- (rw_7_14 > -0.5) * (kinfect_super * (ti_7 * g_14 + ti_14 * g_7))
    d/dt(iw_7_14) <- (rw_7_14 > -0.5) * exp(-rw_7_14)
    d/dt(rw_7_15) <- (rw_7_15 > -0.5) * (kinfect_super * (ti_7 * g_15 + ti_15 * g_7))
    d/dt(iw_7_15) <- (rw_7_15 > -0.5) * exp(-rw_7_15)
    d/dt(rw_7_16) <- (rw_7_16 > -0.5) * (kinfect_super * (ti_7 * g_16 + ti_16 * g_7))
    d/dt(iw_7_16) <- (rw_7_16 > -0.5) * exp(-rw_7_16)
    d/dt(rw_7_17) <- (rw_7_17 > -0.5) * (kinfect_super * (ti_7 * g_17 + ti_17 * g_7))
    d/dt(iw_7_17) <- (rw_7_17 > -0.5) * exp(-rw_7_17)
    d/dt(rw_7_18) <- (rw_7_18 > -0.5) * (kinfect_super * (ti_7 * g_18 + ti_18 * g_7))
    d/dt(iw_7_18) <- (rw_7_18 > -0.5) * exp(-rw_7_18)
    d/dt(rw_7_19) <- (rw_7_19 > -0.5) * (kinfect_super * (ti_7 * g_19 + ti_19 * g_7))
    d/dt(iw_7_19) <- (rw_7_19 > -0.5) * exp(-rw_7_19)
    d/dt(rw_7_20) <- (rw_7_20 > -0.5) * (kinfect_super * (ti_7 * g_20 + ti_20 * g_7))
    d/dt(iw_7_20) <- (rw_7_20 > -0.5) * exp(-rw_7_20)
    d/dt(rw_7_21) <- (rw_7_21 > -0.5) * (kinfect_super * (ti_7 * g_21 + ti_21 * g_7))
    d/dt(iw_7_21) <- (rw_7_21 > -0.5) * exp(-rw_7_21)
    d/dt(rw_7_22) <- (rw_7_22 > -0.5) * (kinfect_super * (ti_7 * g_22 + ti_22 * g_7))
    d/dt(iw_7_22) <- (rw_7_22 > -0.5) * exp(-rw_7_22)
    d/dt(rw_7_23) <- (rw_7_23 > -0.5) * (kinfect_super * (ti_7 * g_23 + ti_23 * g_7))
    d/dt(iw_7_23) <- (rw_7_23 > -0.5) * exp(-rw_7_23)
    d/dt(rw_7_24) <- (rw_7_24 > -0.5) * (kinfect_super * (ti_7 * g_24 + ti_24 * g_7))
    d/dt(iw_7_24) <- (rw_7_24 > -0.5) * exp(-rw_7_24)
    d/dt(rw_7_25) <- (rw_7_25 > -0.5) * (kinfect_super * (ti_7 * g_25 + ti_25 * g_7))
    d/dt(iw_7_25) <- (rw_7_25 > -0.5) * exp(-rw_7_25)
    d/dt(rw_7_26) <- (rw_7_26 > -0.5) * (kinfect_super * (ti_7 * g_26 + ti_26 * g_7))
    d/dt(iw_7_26) <- (rw_7_26 > -0.5) * exp(-rw_7_26)
    d/dt(rw_7_27) <- (rw_7_27 > -0.5) * (kinfect_super * (ti_7 * g_27 + ti_27 * g_7))
    d/dt(iw_7_27) <- (rw_7_27 > -0.5) * exp(-rw_7_27)
    d/dt(rw_7_28) <- (rw_7_28 > -0.5) * (kinfect_super * (ti_7 * g_28 + ti_28 * g_7))
    d/dt(iw_7_28) <- (rw_7_28 > -0.5) * exp(-rw_7_28)
    d/dt(rw_7_29) <- (rw_7_29 > -0.5) * (kinfect_super * (ti_7 * g_29 + ti_29 * g_7))
    d/dt(iw_7_29) <- (rw_7_29 > -0.5) * exp(-rw_7_29)
    d/dt(rw_7_30) <- (rw_7_30 > -0.5) * (kinfect_super * (ti_7 * g_30 + ti_30 * g_7))
    d/dt(iw_7_30) <- (rw_7_30 > -0.5) * exp(-rw_7_30)
    d/dt(rw_7_31) <- (rw_7_31 > -0.5) * (kinfect_super * (ti_7 * g_31 + ti_31 * g_7))
    d/dt(iw_7_31) <- (rw_7_31 > -0.5) * exp(-rw_7_31)
    d/dt(rw_8_8) <- (rw_8_8 > -0.5) * (kinfect_super * ti_8 * g_8)
    d/dt(iw_8_8) <- (rw_8_8 > -0.5) * exp(-rw_8_8)
    d/dt(rw_8_9) <- (rw_8_9 > -0.5) * (kinfect_super * (ti_8 * g_9 + ti_9 * g_8))
    d/dt(iw_8_9) <- (rw_8_9 > -0.5) * exp(-rw_8_9)
    d/dt(rw_8_10) <- (rw_8_10 > -0.5) * (kinfect_super * (ti_8 * g_10 + ti_10 * g_8))
    d/dt(iw_8_10) <- (rw_8_10 > -0.5) * exp(-rw_8_10)
    d/dt(rw_8_11) <- (rw_8_11 > -0.5) * (kinfect_super * (ti_8 * g_11 + ti_11 * g_8))
    d/dt(iw_8_11) <- (rw_8_11 > -0.5) * exp(-rw_8_11)
    d/dt(rw_8_12) <- (rw_8_12 > -0.5) * (kinfect_super * (ti_8 * g_12 + ti_12 * g_8))
    d/dt(iw_8_12) <- (rw_8_12 > -0.5) * exp(-rw_8_12)
    d/dt(rw_8_13) <- (rw_8_13 > -0.5) * (kinfect_super * (ti_8 * g_13 + ti_13 * g_8))
    d/dt(iw_8_13) <- (rw_8_13 > -0.5) * exp(-rw_8_13)
    d/dt(rw_8_14) <- (rw_8_14 > -0.5) * (kinfect_super * (ti_8 * g_14 + ti_14 * g_8))
    d/dt(iw_8_14) <- (rw_8_14 > -0.5) * exp(-rw_8_14)
    d/dt(rw_8_15) <- (rw_8_15 > -0.5) * (kinfect_super * (ti_8 * g_15 + ti_15 * g_8))
    d/dt(iw_8_15) <- (rw_8_15 > -0.5) * exp(-rw_8_15)
    d/dt(rw_8_16) <- (rw_8_16 > -0.5) * (kinfect_super * (ti_8 * g_16 + ti_16 * g_8))
    d/dt(iw_8_16) <- (rw_8_16 > -0.5) * exp(-rw_8_16)
    d/dt(rw_8_17) <- (rw_8_17 > -0.5) * (kinfect_super * (ti_8 * g_17 + ti_17 * g_8))
    d/dt(iw_8_17) <- (rw_8_17 > -0.5) * exp(-rw_8_17)
    d/dt(rw_8_18) <- (rw_8_18 > -0.5) * (kinfect_super * (ti_8 * g_18 + ti_18 * g_8))
    d/dt(iw_8_18) <- (rw_8_18 > -0.5) * exp(-rw_8_18)
    d/dt(rw_8_19) <- (rw_8_19 > -0.5) * (kinfect_super * (ti_8 * g_19 + ti_19 * g_8))
    d/dt(iw_8_19) <- (rw_8_19 > -0.5) * exp(-rw_8_19)
    d/dt(rw_8_20) <- (rw_8_20 > -0.5) * (kinfect_super * (ti_8 * g_20 + ti_20 * g_8))
    d/dt(iw_8_20) <- (rw_8_20 > -0.5) * exp(-rw_8_20)
    d/dt(rw_8_21) <- (rw_8_21 > -0.5) * (kinfect_super * (ti_8 * g_21 + ti_21 * g_8))
    d/dt(iw_8_21) <- (rw_8_21 > -0.5) * exp(-rw_8_21)
    d/dt(rw_8_22) <- (rw_8_22 > -0.5) * (kinfect_super * (ti_8 * g_22 + ti_22 * g_8))
    d/dt(iw_8_22) <- (rw_8_22 > -0.5) * exp(-rw_8_22)
    d/dt(rw_8_23) <- (rw_8_23 > -0.5) * (kinfect_super * (ti_8 * g_23 + ti_23 * g_8))
    d/dt(iw_8_23) <- (rw_8_23 > -0.5) * exp(-rw_8_23)
    d/dt(rw_8_24) <- (rw_8_24 > -0.5) * (kinfect_super * (ti_8 * g_24 + ti_24 * g_8))
    d/dt(iw_8_24) <- (rw_8_24 > -0.5) * exp(-rw_8_24)
    d/dt(rw_8_25) <- (rw_8_25 > -0.5) * (kinfect_super * (ti_8 * g_25 + ti_25 * g_8))
    d/dt(iw_8_25) <- (rw_8_25 > -0.5) * exp(-rw_8_25)
    d/dt(rw_8_26) <- (rw_8_26 > -0.5) * (kinfect_super * (ti_8 * g_26 + ti_26 * g_8))
    d/dt(iw_8_26) <- (rw_8_26 > -0.5) * exp(-rw_8_26)
    d/dt(rw_8_27) <- (rw_8_27 > -0.5) * (kinfect_super * (ti_8 * g_27 + ti_27 * g_8))
    d/dt(iw_8_27) <- (rw_8_27 > -0.5) * exp(-rw_8_27)
    d/dt(rw_8_28) <- (rw_8_28 > -0.5) * (kinfect_super * (ti_8 * g_28 + ti_28 * g_8))
    d/dt(iw_8_28) <- (rw_8_28 > -0.5) * exp(-rw_8_28)
    d/dt(rw_8_29) <- (rw_8_29 > -0.5) * (kinfect_super * (ti_8 * g_29 + ti_29 * g_8))
    d/dt(iw_8_29) <- (rw_8_29 > -0.5) * exp(-rw_8_29)
    d/dt(rw_8_30) <- (rw_8_30 > -0.5) * (kinfect_super * (ti_8 * g_30 + ti_30 * g_8))
    d/dt(iw_8_30) <- (rw_8_30 > -0.5) * exp(-rw_8_30)
    d/dt(rw_8_31) <- (rw_8_31 > -0.5) * (kinfect_super * (ti_8 * g_31 + ti_31 * g_8))
    d/dt(iw_8_31) <- (rw_8_31 > -0.5) * exp(-rw_8_31)
    d/dt(rw_9_9) <- (rw_9_9 > -0.5) * (kinfect_super * ti_9 * g_9)
    d/dt(iw_9_9) <- (rw_9_9 > -0.5) * exp(-rw_9_9)
    d/dt(rw_9_10) <- (rw_9_10 > -0.5) * (kinfect_super * (ti_9 * g_10 + ti_10 * g_9))
    d/dt(iw_9_10) <- (rw_9_10 > -0.5) * exp(-rw_9_10)
    d/dt(rw_9_11) <- (rw_9_11 > -0.5) * (kinfect_super * (ti_9 * g_11 + ti_11 * g_9))
    d/dt(iw_9_11) <- (rw_9_11 > -0.5) * exp(-rw_9_11)
    d/dt(rw_9_12) <- (rw_9_12 > -0.5) * (kinfect_super * (ti_9 * g_12 + ti_12 * g_9))
    d/dt(iw_9_12) <- (rw_9_12 > -0.5) * exp(-rw_9_12)
    d/dt(rw_9_13) <- (rw_9_13 > -0.5) * (kinfect_super * (ti_9 * g_13 + ti_13 * g_9))
    d/dt(iw_9_13) <- (rw_9_13 > -0.5) * exp(-rw_9_13)
    d/dt(rw_9_14) <- (rw_9_14 > -0.5) * (kinfect_super * (ti_9 * g_14 + ti_14 * g_9))
    d/dt(iw_9_14) <- (rw_9_14 > -0.5) * exp(-rw_9_14)
    d/dt(rw_9_15) <- (rw_9_15 > -0.5) * (kinfect_super * (ti_9 * g_15 + ti_15 * g_9))
    d/dt(iw_9_15) <- (rw_9_15 > -0.5) * exp(-rw_9_15)
    d/dt(rw_9_16) <- (rw_9_16 > -0.5) * (kinfect_super * (ti_9 * g_16 + ti_16 * g_9))
    d/dt(iw_9_16) <- (rw_9_16 > -0.5) * exp(-rw_9_16)
    d/dt(rw_9_17) <- (rw_9_17 > -0.5) * (kinfect_super * (ti_9 * g_17 + ti_17 * g_9))
    d/dt(iw_9_17) <- (rw_9_17 > -0.5) * exp(-rw_9_17)
    d/dt(rw_9_18) <- (rw_9_18 > -0.5) * (kinfect_super * (ti_9 * g_18 + ti_18 * g_9))
    d/dt(iw_9_18) <- (rw_9_18 > -0.5) * exp(-rw_9_18)
    d/dt(rw_9_19) <- (rw_9_19 > -0.5) * (kinfect_super * (ti_9 * g_19 + ti_19 * g_9))
    d/dt(iw_9_19) <- (rw_9_19 > -0.5) * exp(-rw_9_19)
    d/dt(rw_9_20) <- (rw_9_20 > -0.5) * (kinfect_super * (ti_9 * g_20 + ti_20 * g_9))
    d/dt(iw_9_20) <- (rw_9_20 > -0.5) * exp(-rw_9_20)
    d/dt(rw_9_21) <- (rw_9_21 > -0.5) * (kinfect_super * (ti_9 * g_21 + ti_21 * g_9))
    d/dt(iw_9_21) <- (rw_9_21 > -0.5) * exp(-rw_9_21)
    d/dt(rw_9_22) <- (rw_9_22 > -0.5) * (kinfect_super * (ti_9 * g_22 + ti_22 * g_9))
    d/dt(iw_9_22) <- (rw_9_22 > -0.5) * exp(-rw_9_22)
    d/dt(rw_9_23) <- (rw_9_23 > -0.5) * (kinfect_super * (ti_9 * g_23 + ti_23 * g_9))
    d/dt(iw_9_23) <- (rw_9_23 > -0.5) * exp(-rw_9_23)
    d/dt(rw_9_24) <- (rw_9_24 > -0.5) * (kinfect_super * (ti_9 * g_24 + ti_24 * g_9))
    d/dt(iw_9_24) <- (rw_9_24 > -0.5) * exp(-rw_9_24)
    d/dt(rw_9_25) <- (rw_9_25 > -0.5) * (kinfect_super * (ti_9 * g_25 + ti_25 * g_9))
    d/dt(iw_9_25) <- (rw_9_25 > -0.5) * exp(-rw_9_25)
    d/dt(rw_9_26) <- (rw_9_26 > -0.5) * (kinfect_super * (ti_9 * g_26 + ti_26 * g_9))
    d/dt(iw_9_26) <- (rw_9_26 > -0.5) * exp(-rw_9_26)
    d/dt(rw_9_27) <- (rw_9_27 > -0.5) * (kinfect_super * (ti_9 * g_27 + ti_27 * g_9))
    d/dt(iw_9_27) <- (rw_9_27 > -0.5) * exp(-rw_9_27)
    d/dt(rw_9_28) <- (rw_9_28 > -0.5) * (kinfect_super * (ti_9 * g_28 + ti_28 * g_9))
    d/dt(iw_9_28) <- (rw_9_28 > -0.5) * exp(-rw_9_28)
    d/dt(rw_9_29) <- (rw_9_29 > -0.5) * (kinfect_super * (ti_9 * g_29 + ti_29 * g_9))
    d/dt(iw_9_29) <- (rw_9_29 > -0.5) * exp(-rw_9_29)
    d/dt(rw_9_30) <- (rw_9_30 > -0.5) * (kinfect_super * (ti_9 * g_30 + ti_30 * g_9))
    d/dt(iw_9_30) <- (rw_9_30 > -0.5) * exp(-rw_9_30)
    d/dt(rw_9_31) <- (rw_9_31 > -0.5) * (kinfect_super * (ti_9 * g_31 + ti_31 * g_9))
    d/dt(iw_9_31) <- (rw_9_31 > -0.5) * exp(-rw_9_31)
    d/dt(rw_10_10) <- (rw_10_10 > -0.5) * (kinfect_super * ti_10 * g_10)
    d/dt(iw_10_10) <- (rw_10_10 > -0.5) * exp(-rw_10_10)
    d/dt(rw_10_11) <- (rw_10_11 > -0.5) * (kinfect_super * (ti_10 * g_11 + ti_11 * g_10))
    d/dt(iw_10_11) <- (rw_10_11 > -0.5) * exp(-rw_10_11)
    d/dt(rw_10_12) <- (rw_10_12 > -0.5) * (kinfect_super * (ti_10 * g_12 + ti_12 * g_10))
    d/dt(iw_10_12) <- (rw_10_12 > -0.5) * exp(-rw_10_12)
    d/dt(rw_10_13) <- (rw_10_13 > -0.5) * (kinfect_super * (ti_10 * g_13 + ti_13 * g_10))
    d/dt(iw_10_13) <- (rw_10_13 > -0.5) * exp(-rw_10_13)
    d/dt(rw_10_14) <- (rw_10_14 > -0.5) * (kinfect_super * (ti_10 * g_14 + ti_14 * g_10))
    d/dt(iw_10_14) <- (rw_10_14 > -0.5) * exp(-rw_10_14)
    d/dt(rw_10_15) <- (rw_10_15 > -0.5) * (kinfect_super * (ti_10 * g_15 + ti_15 * g_10))
    d/dt(iw_10_15) <- (rw_10_15 > -0.5) * exp(-rw_10_15)
    d/dt(rw_10_16) <- (rw_10_16 > -0.5) * (kinfect_super * (ti_10 * g_16 + ti_16 * g_10))
    d/dt(iw_10_16) <- (rw_10_16 > -0.5) * exp(-rw_10_16)
    d/dt(rw_10_17) <- (rw_10_17 > -0.5) * (kinfect_super * (ti_10 * g_17 + ti_17 * g_10))
    d/dt(iw_10_17) <- (rw_10_17 > -0.5) * exp(-rw_10_17)
    d/dt(rw_10_18) <- (rw_10_18 > -0.5) * (kinfect_super * (ti_10 * g_18 + ti_18 * g_10))
    d/dt(iw_10_18) <- (rw_10_18 > -0.5) * exp(-rw_10_18)
    d/dt(rw_10_19) <- (rw_10_19 > -0.5) * (kinfect_super * (ti_10 * g_19 + ti_19 * g_10))
    d/dt(iw_10_19) <- (rw_10_19 > -0.5) * exp(-rw_10_19)
    d/dt(rw_10_20) <- (rw_10_20 > -0.5) * (kinfect_super * (ti_10 * g_20 + ti_20 * g_10))
    d/dt(iw_10_20) <- (rw_10_20 > -0.5) * exp(-rw_10_20)
    d/dt(rw_10_21) <- (rw_10_21 > -0.5) * (kinfect_super * (ti_10 * g_21 + ti_21 * g_10))
    d/dt(iw_10_21) <- (rw_10_21 > -0.5) * exp(-rw_10_21)
    d/dt(rw_10_22) <- (rw_10_22 > -0.5) * (kinfect_super * (ti_10 * g_22 + ti_22 * g_10))
    d/dt(iw_10_22) <- (rw_10_22 > -0.5) * exp(-rw_10_22)
    d/dt(rw_10_23) <- (rw_10_23 > -0.5) * (kinfect_super * (ti_10 * g_23 + ti_23 * g_10))
    d/dt(iw_10_23) <- (rw_10_23 > -0.5) * exp(-rw_10_23)
    d/dt(rw_10_24) <- (rw_10_24 > -0.5) * (kinfect_super * (ti_10 * g_24 + ti_24 * g_10))
    d/dt(iw_10_24) <- (rw_10_24 > -0.5) * exp(-rw_10_24)
    d/dt(rw_10_25) <- (rw_10_25 > -0.5) * (kinfect_super * (ti_10 * g_25 + ti_25 * g_10))
    d/dt(iw_10_25) <- (rw_10_25 > -0.5) * exp(-rw_10_25)
    d/dt(rw_10_26) <- (rw_10_26 > -0.5) * (kinfect_super * (ti_10 * g_26 + ti_26 * g_10))
    d/dt(iw_10_26) <- (rw_10_26 > -0.5) * exp(-rw_10_26)
    d/dt(rw_10_27) <- (rw_10_27 > -0.5) * (kinfect_super * (ti_10 * g_27 + ti_27 * g_10))
    d/dt(iw_10_27) <- (rw_10_27 > -0.5) * exp(-rw_10_27)
    d/dt(rw_10_28) <- (rw_10_28 > -0.5) * (kinfect_super * (ti_10 * g_28 + ti_28 * g_10))
    d/dt(iw_10_28) <- (rw_10_28 > -0.5) * exp(-rw_10_28)
    d/dt(rw_10_29) <- (rw_10_29 > -0.5) * (kinfect_super * (ti_10 * g_29 + ti_29 * g_10))
    d/dt(iw_10_29) <- (rw_10_29 > -0.5) * exp(-rw_10_29)
    d/dt(rw_10_30) <- (rw_10_30 > -0.5) * (kinfect_super * (ti_10 * g_30 + ti_30 * g_10))
    d/dt(iw_10_30) <- (rw_10_30 > -0.5) * exp(-rw_10_30)
    d/dt(rw_10_31) <- (rw_10_31 > -0.5) * (kinfect_super * (ti_10 * g_31 + ti_31 * g_10))
    d/dt(iw_10_31) <- (rw_10_31 > -0.5) * exp(-rw_10_31)
    d/dt(rw_11_11) <- (rw_11_11 > -0.5) * (kinfect_super * ti_11 * g_11)
    d/dt(iw_11_11) <- (rw_11_11 > -0.5) * exp(-rw_11_11)
    d/dt(rw_11_12) <- (rw_11_12 > -0.5) * (kinfect_super * (ti_11 * g_12 + ti_12 * g_11))
    d/dt(iw_11_12) <- (rw_11_12 > -0.5) * exp(-rw_11_12)
    d/dt(rw_11_13) <- (rw_11_13 > -0.5) * (kinfect_super * (ti_11 * g_13 + ti_13 * g_11))
    d/dt(iw_11_13) <- (rw_11_13 > -0.5) * exp(-rw_11_13)
    d/dt(rw_11_14) <- (rw_11_14 > -0.5) * (kinfect_super * (ti_11 * g_14 + ti_14 * g_11))
    d/dt(iw_11_14) <- (rw_11_14 > -0.5) * exp(-rw_11_14)
    d/dt(rw_11_15) <- (rw_11_15 > -0.5) * (kinfect_super * (ti_11 * g_15 + ti_15 * g_11))
    d/dt(iw_11_15) <- (rw_11_15 > -0.5) * exp(-rw_11_15)
    d/dt(rw_11_16) <- (rw_11_16 > -0.5) * (kinfect_super * (ti_11 * g_16 + ti_16 * g_11))
    d/dt(iw_11_16) <- (rw_11_16 > -0.5) * exp(-rw_11_16)
    d/dt(rw_11_17) <- (rw_11_17 > -0.5) * (kinfect_super * (ti_11 * g_17 + ti_17 * g_11))
    d/dt(iw_11_17) <- (rw_11_17 > -0.5) * exp(-rw_11_17)
    d/dt(rw_11_18) <- (rw_11_18 > -0.5) * (kinfect_super * (ti_11 * g_18 + ti_18 * g_11))
    d/dt(iw_11_18) <- (rw_11_18 > -0.5) * exp(-rw_11_18)
    d/dt(rw_11_19) <- (rw_11_19 > -0.5) * (kinfect_super * (ti_11 * g_19 + ti_19 * g_11))
    d/dt(iw_11_19) <- (rw_11_19 > -0.5) * exp(-rw_11_19)
    d/dt(rw_11_20) <- (rw_11_20 > -0.5) * (kinfect_super * (ti_11 * g_20 + ti_20 * g_11))
    d/dt(iw_11_20) <- (rw_11_20 > -0.5) * exp(-rw_11_20)
    d/dt(rw_11_21) <- (rw_11_21 > -0.5) * (kinfect_super * (ti_11 * g_21 + ti_21 * g_11))
    d/dt(iw_11_21) <- (rw_11_21 > -0.5) * exp(-rw_11_21)
    d/dt(rw_11_22) <- (rw_11_22 > -0.5) * (kinfect_super * (ti_11 * g_22 + ti_22 * g_11))
    d/dt(iw_11_22) <- (rw_11_22 > -0.5) * exp(-rw_11_22)
    d/dt(rw_11_23) <- (rw_11_23 > -0.5) * (kinfect_super * (ti_11 * g_23 + ti_23 * g_11))
    d/dt(iw_11_23) <- (rw_11_23 > -0.5) * exp(-rw_11_23)
    d/dt(rw_11_24) <- (rw_11_24 > -0.5) * (kinfect_super * (ti_11 * g_24 + ti_24 * g_11))
    d/dt(iw_11_24) <- (rw_11_24 > -0.5) * exp(-rw_11_24)
    d/dt(rw_11_25) <- (rw_11_25 > -0.5) * (kinfect_super * (ti_11 * g_25 + ti_25 * g_11))
    d/dt(iw_11_25) <- (rw_11_25 > -0.5) * exp(-rw_11_25)
    d/dt(rw_11_26) <- (rw_11_26 > -0.5) * (kinfect_super * (ti_11 * g_26 + ti_26 * g_11))
    d/dt(iw_11_26) <- (rw_11_26 > -0.5) * exp(-rw_11_26)
    d/dt(rw_11_27) <- (rw_11_27 > -0.5) * (kinfect_super * (ti_11 * g_27 + ti_27 * g_11))
    d/dt(iw_11_27) <- (rw_11_27 > -0.5) * exp(-rw_11_27)
    d/dt(rw_11_28) <- (rw_11_28 > -0.5) * (kinfect_super * (ti_11 * g_28 + ti_28 * g_11))
    d/dt(iw_11_28) <- (rw_11_28 > -0.5) * exp(-rw_11_28)
    d/dt(rw_11_29) <- (rw_11_29 > -0.5) * (kinfect_super * (ti_11 * g_29 + ti_29 * g_11))
    d/dt(iw_11_29) <- (rw_11_29 > -0.5) * exp(-rw_11_29)
    d/dt(rw_11_30) <- (rw_11_30 > -0.5) * (kinfect_super * (ti_11 * g_30 + ti_30 * g_11))
    d/dt(iw_11_30) <- (rw_11_30 > -0.5) * exp(-rw_11_30)
    d/dt(rw_11_31) <- (rw_11_31 > -0.5) * (kinfect_super * (ti_11 * g_31 + ti_31 * g_11))
    d/dt(iw_11_31) <- (rw_11_31 > -0.5) * exp(-rw_11_31)
    d/dt(rw_12_12) <- (rw_12_12 > -0.5) * (kinfect_super * ti_12 * g_12)
    d/dt(iw_12_12) <- (rw_12_12 > -0.5) * exp(-rw_12_12)
    d/dt(rw_12_13) <- (rw_12_13 > -0.5) * (kinfect_super * (ti_12 * g_13 + ti_13 * g_12))
    d/dt(iw_12_13) <- (rw_12_13 > -0.5) * exp(-rw_12_13)
    d/dt(rw_12_14) <- (rw_12_14 > -0.5) * (kinfect_super * (ti_12 * g_14 + ti_14 * g_12))
    d/dt(iw_12_14) <- (rw_12_14 > -0.5) * exp(-rw_12_14)
    d/dt(rw_12_15) <- (rw_12_15 > -0.5) * (kinfect_super * (ti_12 * g_15 + ti_15 * g_12))
    d/dt(iw_12_15) <- (rw_12_15 > -0.5) * exp(-rw_12_15)
    d/dt(rw_12_16) <- (rw_12_16 > -0.5) * (kinfect_super * (ti_12 * g_16 + ti_16 * g_12))
    d/dt(iw_12_16) <- (rw_12_16 > -0.5) * exp(-rw_12_16)
    d/dt(rw_12_17) <- (rw_12_17 > -0.5) * (kinfect_super * (ti_12 * g_17 + ti_17 * g_12))
    d/dt(iw_12_17) <- (rw_12_17 > -0.5) * exp(-rw_12_17)
    d/dt(rw_12_18) <- (rw_12_18 > -0.5) * (kinfect_super * (ti_12 * g_18 + ti_18 * g_12))
    d/dt(iw_12_18) <- (rw_12_18 > -0.5) * exp(-rw_12_18)
    d/dt(rw_12_19) <- (rw_12_19 > -0.5) * (kinfect_super * (ti_12 * g_19 + ti_19 * g_12))
    d/dt(iw_12_19) <- (rw_12_19 > -0.5) * exp(-rw_12_19)
    d/dt(rw_12_20) <- (rw_12_20 > -0.5) * (kinfect_super * (ti_12 * g_20 + ti_20 * g_12))
    d/dt(iw_12_20) <- (rw_12_20 > -0.5) * exp(-rw_12_20)
    d/dt(rw_12_21) <- (rw_12_21 > -0.5) * (kinfect_super * (ti_12 * g_21 + ti_21 * g_12))
    d/dt(iw_12_21) <- (rw_12_21 > -0.5) * exp(-rw_12_21)
    d/dt(rw_12_22) <- (rw_12_22 > -0.5) * (kinfect_super * (ti_12 * g_22 + ti_22 * g_12))
    d/dt(iw_12_22) <- (rw_12_22 > -0.5) * exp(-rw_12_22)
    d/dt(rw_12_23) <- (rw_12_23 > -0.5) * (kinfect_super * (ti_12 * g_23 + ti_23 * g_12))
    d/dt(iw_12_23) <- (rw_12_23 > -0.5) * exp(-rw_12_23)
    d/dt(rw_12_24) <- (rw_12_24 > -0.5) * (kinfect_super * (ti_12 * g_24 + ti_24 * g_12))
    d/dt(iw_12_24) <- (rw_12_24 > -0.5) * exp(-rw_12_24)
    d/dt(rw_12_25) <- (rw_12_25 > -0.5) * (kinfect_super * (ti_12 * g_25 + ti_25 * g_12))
    d/dt(iw_12_25) <- (rw_12_25 > -0.5) * exp(-rw_12_25)
    d/dt(rw_12_26) <- (rw_12_26 > -0.5) * (kinfect_super * (ti_12 * g_26 + ti_26 * g_12))
    d/dt(iw_12_26) <- (rw_12_26 > -0.5) * exp(-rw_12_26)
    d/dt(rw_12_27) <- (rw_12_27 > -0.5) * (kinfect_super * (ti_12 * g_27 + ti_27 * g_12))
    d/dt(iw_12_27) <- (rw_12_27 > -0.5) * exp(-rw_12_27)
    d/dt(rw_12_28) <- (rw_12_28 > -0.5) * (kinfect_super * (ti_12 * g_28 + ti_28 * g_12))
    d/dt(iw_12_28) <- (rw_12_28 > -0.5) * exp(-rw_12_28)
    d/dt(rw_12_29) <- (rw_12_29 > -0.5) * (kinfect_super * (ti_12 * g_29 + ti_29 * g_12))
    d/dt(iw_12_29) <- (rw_12_29 > -0.5) * exp(-rw_12_29)
    d/dt(rw_12_30) <- (rw_12_30 > -0.5) * (kinfect_super * (ti_12 * g_30 + ti_30 * g_12))
    d/dt(iw_12_30) <- (rw_12_30 > -0.5) * exp(-rw_12_30)
    d/dt(rw_12_31) <- (rw_12_31 > -0.5) * (kinfect_super * (ti_12 * g_31 + ti_31 * g_12))
    d/dt(iw_12_31) <- (rw_12_31 > -0.5) * exp(-rw_12_31)
    d/dt(rw_13_13) <- (rw_13_13 > -0.5) * (kinfect_super * ti_13 * g_13)
    d/dt(iw_13_13) <- (rw_13_13 > -0.5) * exp(-rw_13_13)
    d/dt(rw_13_14) <- (rw_13_14 > -0.5) * (kinfect_super * (ti_13 * g_14 + ti_14 * g_13))
    d/dt(iw_13_14) <- (rw_13_14 > -0.5) * exp(-rw_13_14)
    d/dt(rw_13_15) <- (rw_13_15 > -0.5) * (kinfect_super * (ti_13 * g_15 + ti_15 * g_13))
    d/dt(iw_13_15) <- (rw_13_15 > -0.5) * exp(-rw_13_15)
    d/dt(rw_13_16) <- (rw_13_16 > -0.5) * (kinfect_super * (ti_13 * g_16 + ti_16 * g_13))
    d/dt(iw_13_16) <- (rw_13_16 > -0.5) * exp(-rw_13_16)
    d/dt(rw_13_17) <- (rw_13_17 > -0.5) * (kinfect_super * (ti_13 * g_17 + ti_17 * g_13))
    d/dt(iw_13_17) <- (rw_13_17 > -0.5) * exp(-rw_13_17)
    d/dt(rw_13_18) <- (rw_13_18 > -0.5) * (kinfect_super * (ti_13 * g_18 + ti_18 * g_13))
    d/dt(iw_13_18) <- (rw_13_18 > -0.5) * exp(-rw_13_18)
    d/dt(rw_13_19) <- (rw_13_19 > -0.5) * (kinfect_super * (ti_13 * g_19 + ti_19 * g_13))
    d/dt(iw_13_19) <- (rw_13_19 > -0.5) * exp(-rw_13_19)
    d/dt(rw_13_20) <- (rw_13_20 > -0.5) * (kinfect_super * (ti_13 * g_20 + ti_20 * g_13))
    d/dt(iw_13_20) <- (rw_13_20 > -0.5) * exp(-rw_13_20)
    d/dt(rw_13_21) <- (rw_13_21 > -0.5) * (kinfect_super * (ti_13 * g_21 + ti_21 * g_13))
    d/dt(iw_13_21) <- (rw_13_21 > -0.5) * exp(-rw_13_21)
    d/dt(rw_13_22) <- (rw_13_22 > -0.5) * (kinfect_super * (ti_13 * g_22 + ti_22 * g_13))
    d/dt(iw_13_22) <- (rw_13_22 > -0.5) * exp(-rw_13_22)
    d/dt(rw_13_23) <- (rw_13_23 > -0.5) * (kinfect_super * (ti_13 * g_23 + ti_23 * g_13))
    d/dt(iw_13_23) <- (rw_13_23 > -0.5) * exp(-rw_13_23)
    d/dt(rw_13_24) <- (rw_13_24 > -0.5) * (kinfect_super * (ti_13 * g_24 + ti_24 * g_13))
    d/dt(iw_13_24) <- (rw_13_24 > -0.5) * exp(-rw_13_24)
    d/dt(rw_13_25) <- (rw_13_25 > -0.5) * (kinfect_super * (ti_13 * g_25 + ti_25 * g_13))
    d/dt(iw_13_25) <- (rw_13_25 > -0.5) * exp(-rw_13_25)
    d/dt(rw_13_26) <- (rw_13_26 > -0.5) * (kinfect_super * (ti_13 * g_26 + ti_26 * g_13))
    d/dt(iw_13_26) <- (rw_13_26 > -0.5) * exp(-rw_13_26)
    d/dt(rw_13_27) <- (rw_13_27 > -0.5) * (kinfect_super * (ti_13 * g_27 + ti_27 * g_13))
    d/dt(iw_13_27) <- (rw_13_27 > -0.5) * exp(-rw_13_27)
    d/dt(rw_13_28) <- (rw_13_28 > -0.5) * (kinfect_super * (ti_13 * g_28 + ti_28 * g_13))
    d/dt(iw_13_28) <- (rw_13_28 > -0.5) * exp(-rw_13_28)
    d/dt(rw_13_29) <- (rw_13_29 > -0.5) * (kinfect_super * (ti_13 * g_29 + ti_29 * g_13))
    d/dt(iw_13_29) <- (rw_13_29 > -0.5) * exp(-rw_13_29)
    d/dt(rw_13_30) <- (rw_13_30 > -0.5) * (kinfect_super * (ti_13 * g_30 + ti_30 * g_13))
    d/dt(iw_13_30) <- (rw_13_30 > -0.5) * exp(-rw_13_30)
    d/dt(rw_13_31) <- (rw_13_31 > -0.5) * (kinfect_super * (ti_13 * g_31 + ti_31 * g_13))
    d/dt(iw_13_31) <- (rw_13_31 > -0.5) * exp(-rw_13_31)
    d/dt(rw_14_14) <- (rw_14_14 > -0.5) * (kinfect_super * ti_14 * g_14)
    d/dt(iw_14_14) <- (rw_14_14 > -0.5) * exp(-rw_14_14)
    d/dt(rw_14_15) <- (rw_14_15 > -0.5) * (kinfect_super * (ti_14 * g_15 + ti_15 * g_14))
    d/dt(iw_14_15) <- (rw_14_15 > -0.5) * exp(-rw_14_15)
    d/dt(rw_14_16) <- (rw_14_16 > -0.5) * (kinfect_super * (ti_14 * g_16 + ti_16 * g_14))
    d/dt(iw_14_16) <- (rw_14_16 > -0.5) * exp(-rw_14_16)
    d/dt(rw_14_17) <- (rw_14_17 > -0.5) * (kinfect_super * (ti_14 * g_17 + ti_17 * g_14))
    d/dt(iw_14_17) <- (rw_14_17 > -0.5) * exp(-rw_14_17)
    d/dt(rw_14_18) <- (rw_14_18 > -0.5) * (kinfect_super * (ti_14 * g_18 + ti_18 * g_14))
    d/dt(iw_14_18) <- (rw_14_18 > -0.5) * exp(-rw_14_18)
    d/dt(rw_14_19) <- (rw_14_19 > -0.5) * (kinfect_super * (ti_14 * g_19 + ti_19 * g_14))
    d/dt(iw_14_19) <- (rw_14_19 > -0.5) * exp(-rw_14_19)
    d/dt(rw_14_20) <- (rw_14_20 > -0.5) * (kinfect_super * (ti_14 * g_20 + ti_20 * g_14))
    d/dt(iw_14_20) <- (rw_14_20 > -0.5) * exp(-rw_14_20)
    d/dt(rw_14_21) <- (rw_14_21 > -0.5) * (kinfect_super * (ti_14 * g_21 + ti_21 * g_14))
    d/dt(iw_14_21) <- (rw_14_21 > -0.5) * exp(-rw_14_21)
    d/dt(rw_14_22) <- (rw_14_22 > -0.5) * (kinfect_super * (ti_14 * g_22 + ti_22 * g_14))
    d/dt(iw_14_22) <- (rw_14_22 > -0.5) * exp(-rw_14_22)
    d/dt(rw_14_23) <- (rw_14_23 > -0.5) * (kinfect_super * (ti_14 * g_23 + ti_23 * g_14))
    d/dt(iw_14_23) <- (rw_14_23 > -0.5) * exp(-rw_14_23)
    d/dt(rw_14_24) <- (rw_14_24 > -0.5) * (kinfect_super * (ti_14 * g_24 + ti_24 * g_14))
    d/dt(iw_14_24) <- (rw_14_24 > -0.5) * exp(-rw_14_24)
    d/dt(rw_14_25) <- (rw_14_25 > -0.5) * (kinfect_super * (ti_14 * g_25 + ti_25 * g_14))
    d/dt(iw_14_25) <- (rw_14_25 > -0.5) * exp(-rw_14_25)
    d/dt(rw_14_26) <- (rw_14_26 > -0.5) * (kinfect_super * (ti_14 * g_26 + ti_26 * g_14))
    d/dt(iw_14_26) <- (rw_14_26 > -0.5) * exp(-rw_14_26)
    d/dt(rw_14_27) <- (rw_14_27 > -0.5) * (kinfect_super * (ti_14 * g_27 + ti_27 * g_14))
    d/dt(iw_14_27) <- (rw_14_27 > -0.5) * exp(-rw_14_27)
    d/dt(rw_14_28) <- (rw_14_28 > -0.5) * (kinfect_super * (ti_14 * g_28 + ti_28 * g_14))
    d/dt(iw_14_28) <- (rw_14_28 > -0.5) * exp(-rw_14_28)
    d/dt(rw_14_29) <- (rw_14_29 > -0.5) * (kinfect_super * (ti_14 * g_29 + ti_29 * g_14))
    d/dt(iw_14_29) <- (rw_14_29 > -0.5) * exp(-rw_14_29)
    d/dt(rw_14_30) <- (rw_14_30 > -0.5) * (kinfect_super * (ti_14 * g_30 + ti_30 * g_14))
    d/dt(iw_14_30) <- (rw_14_30 > -0.5) * exp(-rw_14_30)
    d/dt(rw_14_31) <- (rw_14_31 > -0.5) * (kinfect_super * (ti_14 * g_31 + ti_31 * g_14))
    d/dt(iw_14_31) <- (rw_14_31 > -0.5) * exp(-rw_14_31)
    d/dt(rw_15_15) <- (rw_15_15 > -0.5) * (kinfect_super * ti_15 * g_15)
    d/dt(iw_15_15) <- (rw_15_15 > -0.5) * exp(-rw_15_15)
    d/dt(rw_15_16) <- (rw_15_16 > -0.5) * (kinfect_super * (ti_15 * g_16 + ti_16 * g_15))
    d/dt(iw_15_16) <- (rw_15_16 > -0.5) * exp(-rw_15_16)
    d/dt(rw_15_17) <- (rw_15_17 > -0.5) * (kinfect_super * (ti_15 * g_17 + ti_17 * g_15))
    d/dt(iw_15_17) <- (rw_15_17 > -0.5) * exp(-rw_15_17)
    d/dt(rw_15_18) <- (rw_15_18 > -0.5) * (kinfect_super * (ti_15 * g_18 + ti_18 * g_15))
    d/dt(iw_15_18) <- (rw_15_18 > -0.5) * exp(-rw_15_18)
    d/dt(rw_15_19) <- (rw_15_19 > -0.5) * (kinfect_super * (ti_15 * g_19 + ti_19 * g_15))
    d/dt(iw_15_19) <- (rw_15_19 > -0.5) * exp(-rw_15_19)
    d/dt(rw_15_20) <- (rw_15_20 > -0.5) * (kinfect_super * (ti_15 * g_20 + ti_20 * g_15))
    d/dt(iw_15_20) <- (rw_15_20 > -0.5) * exp(-rw_15_20)
    d/dt(rw_15_21) <- (rw_15_21 > -0.5) * (kinfect_super * (ti_15 * g_21 + ti_21 * g_15))
    d/dt(iw_15_21) <- (rw_15_21 > -0.5) * exp(-rw_15_21)
    d/dt(rw_15_22) <- (rw_15_22 > -0.5) * (kinfect_super * (ti_15 * g_22 + ti_22 * g_15))
    d/dt(iw_15_22) <- (rw_15_22 > -0.5) * exp(-rw_15_22)
    d/dt(rw_15_23) <- (rw_15_23 > -0.5) * (kinfect_super * (ti_15 * g_23 + ti_23 * g_15))
    d/dt(iw_15_23) <- (rw_15_23 > -0.5) * exp(-rw_15_23)
    d/dt(rw_15_24) <- (rw_15_24 > -0.5) * (kinfect_super * (ti_15 * g_24 + ti_24 * g_15))
    d/dt(iw_15_24) <- (rw_15_24 > -0.5) * exp(-rw_15_24)
    d/dt(rw_15_25) <- (rw_15_25 > -0.5) * (kinfect_super * (ti_15 * g_25 + ti_25 * g_15))
    d/dt(iw_15_25) <- (rw_15_25 > -0.5) * exp(-rw_15_25)
    d/dt(rw_15_26) <- (rw_15_26 > -0.5) * (kinfect_super * (ti_15 * g_26 + ti_26 * g_15))
    d/dt(iw_15_26) <- (rw_15_26 > -0.5) * exp(-rw_15_26)
    d/dt(rw_15_27) <- (rw_15_27 > -0.5) * (kinfect_super * (ti_15 * g_27 + ti_27 * g_15))
    d/dt(iw_15_27) <- (rw_15_27 > -0.5) * exp(-rw_15_27)
    d/dt(rw_15_28) <- (rw_15_28 > -0.5) * (kinfect_super * (ti_15 * g_28 + ti_28 * g_15))
    d/dt(iw_15_28) <- (rw_15_28 > -0.5) * exp(-rw_15_28)
    d/dt(rw_15_29) <- (rw_15_29 > -0.5) * (kinfect_super * (ti_15 * g_29 + ti_29 * g_15))
    d/dt(iw_15_29) <- (rw_15_29 > -0.5) * exp(-rw_15_29)
    d/dt(rw_15_30) <- (rw_15_30 > -0.5) * (kinfect_super * (ti_15 * g_30 + ti_30 * g_15))
    d/dt(iw_15_30) <- (rw_15_30 > -0.5) * exp(-rw_15_30)
    d/dt(rw_15_31) <- (rw_15_31 > -0.5) * (kinfect_super * (ti_15 * g_31 + ti_31 * g_15))
    d/dt(iw_15_31) <- (rw_15_31 > -0.5) * exp(-rw_15_31)
    d/dt(rw_16_16) <- (rw_16_16 > -0.5) * (kinfect_super * ti_16 * g_16)
    d/dt(iw_16_16) <- (rw_16_16 > -0.5) * exp(-rw_16_16)
    d/dt(rw_16_17) <- (rw_16_17 > -0.5) * (kinfect_super * (ti_16 * g_17 + ti_17 * g_16))
    d/dt(iw_16_17) <- (rw_16_17 > -0.5) * exp(-rw_16_17)
    d/dt(rw_16_18) <- (rw_16_18 > -0.5) * (kinfect_super * (ti_16 * g_18 + ti_18 * g_16))
    d/dt(iw_16_18) <- (rw_16_18 > -0.5) * exp(-rw_16_18)
    d/dt(rw_16_19) <- (rw_16_19 > -0.5) * (kinfect_super * (ti_16 * g_19 + ti_19 * g_16))
    d/dt(iw_16_19) <- (rw_16_19 > -0.5) * exp(-rw_16_19)
    d/dt(rw_16_20) <- (rw_16_20 > -0.5) * (kinfect_super * (ti_16 * g_20 + ti_20 * g_16))
    d/dt(iw_16_20) <- (rw_16_20 > -0.5) * exp(-rw_16_20)
    d/dt(rw_16_21) <- (rw_16_21 > -0.5) * (kinfect_super * (ti_16 * g_21 + ti_21 * g_16))
    d/dt(iw_16_21) <- (rw_16_21 > -0.5) * exp(-rw_16_21)
    d/dt(rw_16_22) <- (rw_16_22 > -0.5) * (kinfect_super * (ti_16 * g_22 + ti_22 * g_16))
    d/dt(iw_16_22) <- (rw_16_22 > -0.5) * exp(-rw_16_22)
    d/dt(rw_16_23) <- (rw_16_23 > -0.5) * (kinfect_super * (ti_16 * g_23 + ti_23 * g_16))
    d/dt(iw_16_23) <- (rw_16_23 > -0.5) * exp(-rw_16_23)
    d/dt(rw_16_24) <- (rw_16_24 > -0.5) * (kinfect_super * (ti_16 * g_24 + ti_24 * g_16))
    d/dt(iw_16_24) <- (rw_16_24 > -0.5) * exp(-rw_16_24)
    d/dt(rw_16_25) <- (rw_16_25 > -0.5) * (kinfect_super * (ti_16 * g_25 + ti_25 * g_16))
    d/dt(iw_16_25) <- (rw_16_25 > -0.5) * exp(-rw_16_25)
    d/dt(rw_16_26) <- (rw_16_26 > -0.5) * (kinfect_super * (ti_16 * g_26 + ti_26 * g_16))
    d/dt(iw_16_26) <- (rw_16_26 > -0.5) * exp(-rw_16_26)
    d/dt(rw_16_27) <- (rw_16_27 > -0.5) * (kinfect_super * (ti_16 * g_27 + ti_27 * g_16))
    d/dt(iw_16_27) <- (rw_16_27 > -0.5) * exp(-rw_16_27)
    d/dt(rw_16_28) <- (rw_16_28 > -0.5) * (kinfect_super * (ti_16 * g_28 + ti_28 * g_16))
    d/dt(iw_16_28) <- (rw_16_28 > -0.5) * exp(-rw_16_28)
    d/dt(rw_16_29) <- (rw_16_29 > -0.5) * (kinfect_super * (ti_16 * g_29 + ti_29 * g_16))
    d/dt(iw_16_29) <- (rw_16_29 > -0.5) * exp(-rw_16_29)
    d/dt(rw_16_30) <- (rw_16_30 > -0.5) * (kinfect_super * (ti_16 * g_30 + ti_30 * g_16))
    d/dt(iw_16_30) <- (rw_16_30 > -0.5) * exp(-rw_16_30)
    d/dt(rw_16_31) <- (rw_16_31 > -0.5) * (kinfect_super * (ti_16 * g_31 + ti_31 * g_16))
    d/dt(iw_16_31) <- (rw_16_31 > -0.5) * exp(-rw_16_31)
    d/dt(rw_17_17) <- (rw_17_17 > -0.5) * (kinfect_super * ti_17 * g_17)
    d/dt(iw_17_17) <- (rw_17_17 > -0.5) * exp(-rw_17_17)
    d/dt(rw_17_18) <- (rw_17_18 > -0.5) * (kinfect_super * (ti_17 * g_18 + ti_18 * g_17))
    d/dt(iw_17_18) <- (rw_17_18 > -0.5) * exp(-rw_17_18)
    d/dt(rw_17_19) <- (rw_17_19 > -0.5) * (kinfect_super * (ti_17 * g_19 + ti_19 * g_17))
    d/dt(iw_17_19) <- (rw_17_19 > -0.5) * exp(-rw_17_19)
    d/dt(rw_17_20) <- (rw_17_20 > -0.5) * (kinfect_super * (ti_17 * g_20 + ti_20 * g_17))
    d/dt(iw_17_20) <- (rw_17_20 > -0.5) * exp(-rw_17_20)
    d/dt(rw_17_21) <- (rw_17_21 > -0.5) * (kinfect_super * (ti_17 * g_21 + ti_21 * g_17))
    d/dt(iw_17_21) <- (rw_17_21 > -0.5) * exp(-rw_17_21)
    d/dt(rw_17_22) <- (rw_17_22 > -0.5) * (kinfect_super * (ti_17 * g_22 + ti_22 * g_17))
    d/dt(iw_17_22) <- (rw_17_22 > -0.5) * exp(-rw_17_22)
    d/dt(rw_17_23) <- (rw_17_23 > -0.5) * (kinfect_super * (ti_17 * g_23 + ti_23 * g_17))
    d/dt(iw_17_23) <- (rw_17_23 > -0.5) * exp(-rw_17_23)
    d/dt(rw_17_24) <- (rw_17_24 > -0.5) * (kinfect_super * (ti_17 * g_24 + ti_24 * g_17))
    d/dt(iw_17_24) <- (rw_17_24 > -0.5) * exp(-rw_17_24)
    d/dt(rw_17_25) <- (rw_17_25 > -0.5) * (kinfect_super * (ti_17 * g_25 + ti_25 * g_17))
    d/dt(iw_17_25) <- (rw_17_25 > -0.5) * exp(-rw_17_25)
    d/dt(rw_17_26) <- (rw_17_26 > -0.5) * (kinfect_super * (ti_17 * g_26 + ti_26 * g_17))
    d/dt(iw_17_26) <- (rw_17_26 > -0.5) * exp(-rw_17_26)
    d/dt(rw_17_27) <- (rw_17_27 > -0.5) * (kinfect_super * (ti_17 * g_27 + ti_27 * g_17))
    d/dt(iw_17_27) <- (rw_17_27 > -0.5) * exp(-rw_17_27)
    d/dt(rw_17_28) <- (rw_17_28 > -0.5) * (kinfect_super * (ti_17 * g_28 + ti_28 * g_17))
    d/dt(iw_17_28) <- (rw_17_28 > -0.5) * exp(-rw_17_28)
    d/dt(rw_17_29) <- (rw_17_29 > -0.5) * (kinfect_super * (ti_17 * g_29 + ti_29 * g_17))
    d/dt(iw_17_29) <- (rw_17_29 > -0.5) * exp(-rw_17_29)
    d/dt(rw_17_30) <- (rw_17_30 > -0.5) * (kinfect_super * (ti_17 * g_30 + ti_30 * g_17))
    d/dt(iw_17_30) <- (rw_17_30 > -0.5) * exp(-rw_17_30)
    d/dt(rw_17_31) <- (rw_17_31 > -0.5) * (kinfect_super * (ti_17 * g_31 + ti_31 * g_17))
    d/dt(iw_17_31) <- (rw_17_31 > -0.5) * exp(-rw_17_31)
    d/dt(rw_18_18) <- (rw_18_18 > -0.5) * (kinfect_super * ti_18 * g_18)
    d/dt(iw_18_18) <- (rw_18_18 > -0.5) * exp(-rw_18_18)
    d/dt(rw_18_19) <- (rw_18_19 > -0.5) * (kinfect_super * (ti_18 * g_19 + ti_19 * g_18))
    d/dt(iw_18_19) <- (rw_18_19 > -0.5) * exp(-rw_18_19)
    d/dt(rw_18_20) <- (rw_18_20 > -0.5) * (kinfect_super * (ti_18 * g_20 + ti_20 * g_18))
    d/dt(iw_18_20) <- (rw_18_20 > -0.5) * exp(-rw_18_20)
    d/dt(rw_18_21) <- (rw_18_21 > -0.5) * (kinfect_super * (ti_18 * g_21 + ti_21 * g_18))
    d/dt(iw_18_21) <- (rw_18_21 > -0.5) * exp(-rw_18_21)
    d/dt(rw_18_22) <- (rw_18_22 > -0.5) * (kinfect_super * (ti_18 * g_22 + ti_22 * g_18))
    d/dt(iw_18_22) <- (rw_18_22 > -0.5) * exp(-rw_18_22)
    d/dt(rw_18_23) <- (rw_18_23 > -0.5) * (kinfect_super * (ti_18 * g_23 + ti_23 * g_18))
    d/dt(iw_18_23) <- (rw_18_23 > -0.5) * exp(-rw_18_23)
    d/dt(rw_18_24) <- (rw_18_24 > -0.5) * (kinfect_super * (ti_18 * g_24 + ti_24 * g_18))
    d/dt(iw_18_24) <- (rw_18_24 > -0.5) * exp(-rw_18_24)
    d/dt(rw_18_25) <- (rw_18_25 > -0.5) * (kinfect_super * (ti_18 * g_25 + ti_25 * g_18))
    d/dt(iw_18_25) <- (rw_18_25 > -0.5) * exp(-rw_18_25)
    d/dt(rw_18_26) <- (rw_18_26 > -0.5) * (kinfect_super * (ti_18 * g_26 + ti_26 * g_18))
    d/dt(iw_18_26) <- (rw_18_26 > -0.5) * exp(-rw_18_26)
    d/dt(rw_18_27) <- (rw_18_27 > -0.5) * (kinfect_super * (ti_18 * g_27 + ti_27 * g_18))
    d/dt(iw_18_27) <- (rw_18_27 > -0.5) * exp(-rw_18_27)
    d/dt(rw_18_28) <- (rw_18_28 > -0.5) * (kinfect_super * (ti_18 * g_28 + ti_28 * g_18))
    d/dt(iw_18_28) <- (rw_18_28 > -0.5) * exp(-rw_18_28)
    d/dt(rw_18_29) <- (rw_18_29 > -0.5) * (kinfect_super * (ti_18 * g_29 + ti_29 * g_18))
    d/dt(iw_18_29) <- (rw_18_29 > -0.5) * exp(-rw_18_29)
    d/dt(rw_18_30) <- (rw_18_30 > -0.5) * (kinfect_super * (ti_18 * g_30 + ti_30 * g_18))
    d/dt(iw_18_30) <- (rw_18_30 > -0.5) * exp(-rw_18_30)
    d/dt(rw_18_31) <- (rw_18_31 > -0.5) * (kinfect_super * (ti_18 * g_31 + ti_31 * g_18))
    d/dt(iw_18_31) <- (rw_18_31 > -0.5) * exp(-rw_18_31)
    d/dt(rw_19_19) <- (rw_19_19 > -0.5) * (kinfect_super * ti_19 * g_19)
    d/dt(iw_19_19) <- (rw_19_19 > -0.5) * exp(-rw_19_19)
    d/dt(rw_19_20) <- (rw_19_20 > -0.5) * (kinfect_super * (ti_19 * g_20 + ti_20 * g_19))
    d/dt(iw_19_20) <- (rw_19_20 > -0.5) * exp(-rw_19_20)
    d/dt(rw_19_21) <- (rw_19_21 > -0.5) * (kinfect_super * (ti_19 * g_21 + ti_21 * g_19))
    d/dt(iw_19_21) <- (rw_19_21 > -0.5) * exp(-rw_19_21)
    d/dt(rw_19_22) <- (rw_19_22 > -0.5) * (kinfect_super * (ti_19 * g_22 + ti_22 * g_19))
    d/dt(iw_19_22) <- (rw_19_22 > -0.5) * exp(-rw_19_22)
    d/dt(rw_19_23) <- (rw_19_23 > -0.5) * (kinfect_super * (ti_19 * g_23 + ti_23 * g_19))
    d/dt(iw_19_23) <- (rw_19_23 > -0.5) * exp(-rw_19_23)
    d/dt(rw_19_24) <- (rw_19_24 > -0.5) * (kinfect_super * (ti_19 * g_24 + ti_24 * g_19))
    d/dt(iw_19_24) <- (rw_19_24 > -0.5) * exp(-rw_19_24)
    d/dt(rw_19_25) <- (rw_19_25 > -0.5) * (kinfect_super * (ti_19 * g_25 + ti_25 * g_19))
    d/dt(iw_19_25) <- (rw_19_25 > -0.5) * exp(-rw_19_25)
    d/dt(rw_19_26) <- (rw_19_26 > -0.5) * (kinfect_super * (ti_19 * g_26 + ti_26 * g_19))
    d/dt(iw_19_26) <- (rw_19_26 > -0.5) * exp(-rw_19_26)
    d/dt(rw_19_27) <- (rw_19_27 > -0.5) * (kinfect_super * (ti_19 * g_27 + ti_27 * g_19))
    d/dt(iw_19_27) <- (rw_19_27 > -0.5) * exp(-rw_19_27)
    d/dt(rw_19_28) <- (rw_19_28 > -0.5) * (kinfect_super * (ti_19 * g_28 + ti_28 * g_19))
    d/dt(iw_19_28) <- (rw_19_28 > -0.5) * exp(-rw_19_28)
    d/dt(rw_19_29) <- (rw_19_29 > -0.5) * (kinfect_super * (ti_19 * g_29 + ti_29 * g_19))
    d/dt(iw_19_29) <- (rw_19_29 > -0.5) * exp(-rw_19_29)
    d/dt(rw_19_30) <- (rw_19_30 > -0.5) * (kinfect_super * (ti_19 * g_30 + ti_30 * g_19))
    d/dt(iw_19_30) <- (rw_19_30 > -0.5) * exp(-rw_19_30)
    d/dt(rw_19_31) <- (rw_19_31 > -0.5) * (kinfect_super * (ti_19 * g_31 + ti_31 * g_19))
    d/dt(iw_19_31) <- (rw_19_31 > -0.5) * exp(-rw_19_31)
    d/dt(rw_20_20) <- (rw_20_20 > -0.5) * (kinfect_super * ti_20 * g_20)
    d/dt(iw_20_20) <- (rw_20_20 > -0.5) * exp(-rw_20_20)
    d/dt(rw_20_21) <- (rw_20_21 > -0.5) * (kinfect_super * (ti_20 * g_21 + ti_21 * g_20))
    d/dt(iw_20_21) <- (rw_20_21 > -0.5) * exp(-rw_20_21)
    d/dt(rw_20_22) <- (rw_20_22 > -0.5) * (kinfect_super * (ti_20 * g_22 + ti_22 * g_20))
    d/dt(iw_20_22) <- (rw_20_22 > -0.5) * exp(-rw_20_22)
    d/dt(rw_20_23) <- (rw_20_23 > -0.5) * (kinfect_super * (ti_20 * g_23 + ti_23 * g_20))
    d/dt(iw_20_23) <- (rw_20_23 > -0.5) * exp(-rw_20_23)
    d/dt(rw_20_24) <- (rw_20_24 > -0.5) * (kinfect_super * (ti_20 * g_24 + ti_24 * g_20))
    d/dt(iw_20_24) <- (rw_20_24 > -0.5) * exp(-rw_20_24)
    d/dt(rw_20_25) <- (rw_20_25 > -0.5) * (kinfect_super * (ti_20 * g_25 + ti_25 * g_20))
    d/dt(iw_20_25) <- (rw_20_25 > -0.5) * exp(-rw_20_25)
    d/dt(rw_20_26) <- (rw_20_26 > -0.5) * (kinfect_super * (ti_20 * g_26 + ti_26 * g_20))
    d/dt(iw_20_26) <- (rw_20_26 > -0.5) * exp(-rw_20_26)
    d/dt(rw_20_27) <- (rw_20_27 > -0.5) * (kinfect_super * (ti_20 * g_27 + ti_27 * g_20))
    d/dt(iw_20_27) <- (rw_20_27 > -0.5) * exp(-rw_20_27)
    d/dt(rw_20_28) <- (rw_20_28 > -0.5) * (kinfect_super * (ti_20 * g_28 + ti_28 * g_20))
    d/dt(iw_20_28) <- (rw_20_28 > -0.5) * exp(-rw_20_28)
    d/dt(rw_20_29) <- (rw_20_29 > -0.5) * (kinfect_super * (ti_20 * g_29 + ti_29 * g_20))
    d/dt(iw_20_29) <- (rw_20_29 > -0.5) * exp(-rw_20_29)
    d/dt(rw_20_30) <- (rw_20_30 > -0.5) * (kinfect_super * (ti_20 * g_30 + ti_30 * g_20))
    d/dt(iw_20_30) <- (rw_20_30 > -0.5) * exp(-rw_20_30)
    d/dt(rw_20_31) <- (rw_20_31 > -0.5) * (kinfect_super * (ti_20 * g_31 + ti_31 * g_20))
    d/dt(iw_20_31) <- (rw_20_31 > -0.5) * exp(-rw_20_31)
    d/dt(rw_21_21) <- (rw_21_21 > -0.5) * (kinfect_super * ti_21 * g_21)
    d/dt(iw_21_21) <- (rw_21_21 > -0.5) * exp(-rw_21_21)
    d/dt(rw_21_22) <- (rw_21_22 > -0.5) * (kinfect_super * (ti_21 * g_22 + ti_22 * g_21))
    d/dt(iw_21_22) <- (rw_21_22 > -0.5) * exp(-rw_21_22)
    d/dt(rw_21_23) <- (rw_21_23 > -0.5) * (kinfect_super * (ti_21 * g_23 + ti_23 * g_21))
    d/dt(iw_21_23) <- (rw_21_23 > -0.5) * exp(-rw_21_23)
    d/dt(rw_21_24) <- (rw_21_24 > -0.5) * (kinfect_super * (ti_21 * g_24 + ti_24 * g_21))
    d/dt(iw_21_24) <- (rw_21_24 > -0.5) * exp(-rw_21_24)
    d/dt(rw_21_25) <- (rw_21_25 > -0.5) * (kinfect_super * (ti_21 * g_25 + ti_25 * g_21))
    d/dt(iw_21_25) <- (rw_21_25 > -0.5) * exp(-rw_21_25)
    d/dt(rw_21_26) <- (rw_21_26 > -0.5) * (kinfect_super * (ti_21 * g_26 + ti_26 * g_21))
    d/dt(iw_21_26) <- (rw_21_26 > -0.5) * exp(-rw_21_26)
    d/dt(rw_21_27) <- (rw_21_27 > -0.5) * (kinfect_super * (ti_21 * g_27 + ti_27 * g_21))
    d/dt(iw_21_27) <- (rw_21_27 > -0.5) * exp(-rw_21_27)
    d/dt(rw_21_28) <- (rw_21_28 > -0.5) * (kinfect_super * (ti_21 * g_28 + ti_28 * g_21))
    d/dt(iw_21_28) <- (rw_21_28 > -0.5) * exp(-rw_21_28)
    d/dt(rw_21_29) <- (rw_21_29 > -0.5) * (kinfect_super * (ti_21 * g_29 + ti_29 * g_21))
    d/dt(iw_21_29) <- (rw_21_29 > -0.5) * exp(-rw_21_29)
    d/dt(rw_21_30) <- (rw_21_30 > -0.5) * (kinfect_super * (ti_21 * g_30 + ti_30 * g_21))
    d/dt(iw_21_30) <- (rw_21_30 > -0.5) * exp(-rw_21_30)
    d/dt(rw_21_31) <- (rw_21_31 > -0.5) * (kinfect_super * (ti_21 * g_31 + ti_31 * g_21))
    d/dt(iw_21_31) <- (rw_21_31 > -0.5) * exp(-rw_21_31)
    d/dt(rw_22_22) <- (rw_22_22 > -0.5) * (kinfect_super * ti_22 * g_22)
    d/dt(iw_22_22) <- (rw_22_22 > -0.5) * exp(-rw_22_22)
    d/dt(rw_22_23) <- (rw_22_23 > -0.5) * (kinfect_super * (ti_22 * g_23 + ti_23 * g_22))
    d/dt(iw_22_23) <- (rw_22_23 > -0.5) * exp(-rw_22_23)
    d/dt(rw_22_24) <- (rw_22_24 > -0.5) * (kinfect_super * (ti_22 * g_24 + ti_24 * g_22))
    d/dt(iw_22_24) <- (rw_22_24 > -0.5) * exp(-rw_22_24)
    d/dt(rw_22_25) <- (rw_22_25 > -0.5) * (kinfect_super * (ti_22 * g_25 + ti_25 * g_22))
    d/dt(iw_22_25) <- (rw_22_25 > -0.5) * exp(-rw_22_25)
    d/dt(rw_22_26) <- (rw_22_26 > -0.5) * (kinfect_super * (ti_22 * g_26 + ti_26 * g_22))
    d/dt(iw_22_26) <- (rw_22_26 > -0.5) * exp(-rw_22_26)
    d/dt(rw_22_27) <- (rw_22_27 > -0.5) * (kinfect_super * (ti_22 * g_27 + ti_27 * g_22))
    d/dt(iw_22_27) <- (rw_22_27 > -0.5) * exp(-rw_22_27)
    d/dt(rw_22_28) <- (rw_22_28 > -0.5) * (kinfect_super * (ti_22 * g_28 + ti_28 * g_22))
    d/dt(iw_22_28) <- (rw_22_28 > -0.5) * exp(-rw_22_28)
    d/dt(rw_22_29) <- (rw_22_29 > -0.5) * (kinfect_super * (ti_22 * g_29 + ti_29 * g_22))
    d/dt(iw_22_29) <- (rw_22_29 > -0.5) * exp(-rw_22_29)
    d/dt(rw_22_30) <- (rw_22_30 > -0.5) * (kinfect_super * (ti_22 * g_30 + ti_30 * g_22))
    d/dt(iw_22_30) <- (rw_22_30 > -0.5) * exp(-rw_22_30)
    d/dt(rw_22_31) <- (rw_22_31 > -0.5) * (kinfect_super * (ti_22 * g_31 + ti_31 * g_22))
    d/dt(iw_22_31) <- (rw_22_31 > -0.5) * exp(-rw_22_31)
    d/dt(rw_23_23) <- (rw_23_23 > -0.5) * (kinfect_super * ti_23 * g_23)
    d/dt(iw_23_23) <- (rw_23_23 > -0.5) * exp(-rw_23_23)
    d/dt(rw_23_24) <- (rw_23_24 > -0.5) * (kinfect_super * (ti_23 * g_24 + ti_24 * g_23))
    d/dt(iw_23_24) <- (rw_23_24 > -0.5) * exp(-rw_23_24)
    d/dt(rw_23_25) <- (rw_23_25 > -0.5) * (kinfect_super * (ti_23 * g_25 + ti_25 * g_23))
    d/dt(iw_23_25) <- (rw_23_25 > -0.5) * exp(-rw_23_25)
    d/dt(rw_23_26) <- (rw_23_26 > -0.5) * (kinfect_super * (ti_23 * g_26 + ti_26 * g_23))
    d/dt(iw_23_26) <- (rw_23_26 > -0.5) * exp(-rw_23_26)
    d/dt(rw_23_27) <- (rw_23_27 > -0.5) * (kinfect_super * (ti_23 * g_27 + ti_27 * g_23))
    d/dt(iw_23_27) <- (rw_23_27 > -0.5) * exp(-rw_23_27)
    d/dt(rw_23_28) <- (rw_23_28 > -0.5) * (kinfect_super * (ti_23 * g_28 + ti_28 * g_23))
    d/dt(iw_23_28) <- (rw_23_28 > -0.5) * exp(-rw_23_28)
    d/dt(rw_23_29) <- (rw_23_29 > -0.5) * (kinfect_super * (ti_23 * g_29 + ti_29 * g_23))
    d/dt(iw_23_29) <- (rw_23_29 > -0.5) * exp(-rw_23_29)
    d/dt(rw_23_30) <- (rw_23_30 > -0.5) * (kinfect_super * (ti_23 * g_30 + ti_30 * g_23))
    d/dt(iw_23_30) <- (rw_23_30 > -0.5) * exp(-rw_23_30)
    d/dt(rw_23_31) <- (rw_23_31 > -0.5) * (kinfect_super * (ti_23 * g_31 + ti_31 * g_23))
    d/dt(iw_23_31) <- (rw_23_31 > -0.5) * exp(-rw_23_31)
    d/dt(rw_24_24) <- (rw_24_24 > -0.5) * (kinfect_super * ti_24 * g_24)
    d/dt(iw_24_24) <- (rw_24_24 > -0.5) * exp(-rw_24_24)
    d/dt(rw_24_25) <- (rw_24_25 > -0.5) * (kinfect_super * (ti_24 * g_25 + ti_25 * g_24))
    d/dt(iw_24_25) <- (rw_24_25 > -0.5) * exp(-rw_24_25)
    d/dt(rw_24_26) <- (rw_24_26 > -0.5) * (kinfect_super * (ti_24 * g_26 + ti_26 * g_24))
    d/dt(iw_24_26) <- (rw_24_26 > -0.5) * exp(-rw_24_26)
    d/dt(rw_24_27) <- (rw_24_27 > -0.5) * (kinfect_super * (ti_24 * g_27 + ti_27 * g_24))
    d/dt(iw_24_27) <- (rw_24_27 > -0.5) * exp(-rw_24_27)
    d/dt(rw_24_28) <- (rw_24_28 > -0.5) * (kinfect_super * (ti_24 * g_28 + ti_28 * g_24))
    d/dt(iw_24_28) <- (rw_24_28 > -0.5) * exp(-rw_24_28)
    d/dt(rw_24_29) <- (rw_24_29 > -0.5) * (kinfect_super * (ti_24 * g_29 + ti_29 * g_24))
    d/dt(iw_24_29) <- (rw_24_29 > -0.5) * exp(-rw_24_29)
    d/dt(rw_24_30) <- (rw_24_30 > -0.5) * (kinfect_super * (ti_24 * g_30 + ti_30 * g_24))
    d/dt(iw_24_30) <- (rw_24_30 > -0.5) * exp(-rw_24_30)
    d/dt(rw_24_31) <- (rw_24_31 > -0.5) * (kinfect_super * (ti_24 * g_31 + ti_31 * g_24))
    d/dt(iw_24_31) <- (rw_24_31 > -0.5) * exp(-rw_24_31)
    d/dt(rw_25_25) <- (rw_25_25 > -0.5) * (kinfect_super * ti_25 * g_25)
    d/dt(iw_25_25) <- (rw_25_25 > -0.5) * exp(-rw_25_25)
    d/dt(rw_25_26) <- (rw_25_26 > -0.5) * (kinfect_super * (ti_25 * g_26 + ti_26 * g_25))
    d/dt(iw_25_26) <- (rw_25_26 > -0.5) * exp(-rw_25_26)
    d/dt(rw_25_27) <- (rw_25_27 > -0.5) * (kinfect_super * (ti_25 * g_27 + ti_27 * g_25))
    d/dt(iw_25_27) <- (rw_25_27 > -0.5) * exp(-rw_25_27)
    d/dt(rw_25_28) <- (rw_25_28 > -0.5) * (kinfect_super * (ti_25 * g_28 + ti_28 * g_25))
    d/dt(iw_25_28) <- (rw_25_28 > -0.5) * exp(-rw_25_28)
    d/dt(rw_25_29) <- (rw_25_29 > -0.5) * (kinfect_super * (ti_25 * g_29 + ti_29 * g_25))
    d/dt(iw_25_29) <- (rw_25_29 > -0.5) * exp(-rw_25_29)
    d/dt(rw_25_30) <- (rw_25_30 > -0.5) * (kinfect_super * (ti_25 * g_30 + ti_30 * g_25))
    d/dt(iw_25_30) <- (rw_25_30 > -0.5) * exp(-rw_25_30)
    d/dt(rw_25_31) <- (rw_25_31 > -0.5) * (kinfect_super * (ti_25 * g_31 + ti_31 * g_25))
    d/dt(iw_25_31) <- (rw_25_31 > -0.5) * exp(-rw_25_31)
    d/dt(rw_26_26) <- (rw_26_26 > -0.5) * (kinfect_super * ti_26 * g_26)
    d/dt(iw_26_26) <- (rw_26_26 > -0.5) * exp(-rw_26_26)
    d/dt(rw_26_27) <- (rw_26_27 > -0.5) * (kinfect_super * (ti_26 * g_27 + ti_27 * g_26))
    d/dt(iw_26_27) <- (rw_26_27 > -0.5) * exp(-rw_26_27)
    d/dt(rw_26_28) <- (rw_26_28 > -0.5) * (kinfect_super * (ti_26 * g_28 + ti_28 * g_26))
    d/dt(iw_26_28) <- (rw_26_28 > -0.5) * exp(-rw_26_28)
    d/dt(rw_26_29) <- (rw_26_29 > -0.5) * (kinfect_super * (ti_26 * g_29 + ti_29 * g_26))
    d/dt(iw_26_29) <- (rw_26_29 > -0.5) * exp(-rw_26_29)
    d/dt(rw_26_30) <- (rw_26_30 > -0.5) * (kinfect_super * (ti_26 * g_30 + ti_30 * g_26))
    d/dt(iw_26_30) <- (rw_26_30 > -0.5) * exp(-rw_26_30)
    d/dt(rw_26_31) <- (rw_26_31 > -0.5) * (kinfect_super * (ti_26 * g_31 + ti_31 * g_26))
    d/dt(iw_26_31) <- (rw_26_31 > -0.5) * exp(-rw_26_31)
    d/dt(rw_27_27) <- (rw_27_27 > -0.5) * (kinfect_super * ti_27 * g_27)
    d/dt(iw_27_27) <- (rw_27_27 > -0.5) * exp(-rw_27_27)
    d/dt(rw_27_28) <- (rw_27_28 > -0.5) * (kinfect_super * (ti_27 * g_28 + ti_28 * g_27))
    d/dt(iw_27_28) <- (rw_27_28 > -0.5) * exp(-rw_27_28)
    d/dt(rw_27_29) <- (rw_27_29 > -0.5) * (kinfect_super * (ti_27 * g_29 + ti_29 * g_27))
    d/dt(iw_27_29) <- (rw_27_29 > -0.5) * exp(-rw_27_29)
    d/dt(rw_27_30) <- (rw_27_30 > -0.5) * (kinfect_super * (ti_27 * g_30 + ti_30 * g_27))
    d/dt(iw_27_30) <- (rw_27_30 > -0.5) * exp(-rw_27_30)
    d/dt(rw_27_31) <- (rw_27_31 > -0.5) * (kinfect_super * (ti_27 * g_31 + ti_31 * g_27))
    d/dt(iw_27_31) <- (rw_27_31 > -0.5) * exp(-rw_27_31)
    d/dt(rw_28_28) <- (rw_28_28 > -0.5) * (kinfect_super * ti_28 * g_28)
    d/dt(iw_28_28) <- (rw_28_28 > -0.5) * exp(-rw_28_28)
    d/dt(rw_28_29) <- (rw_28_29 > -0.5) * (kinfect_super * (ti_28 * g_29 + ti_29 * g_28))
    d/dt(iw_28_29) <- (rw_28_29 > -0.5) * exp(-rw_28_29)
    d/dt(rw_28_30) <- (rw_28_30 > -0.5) * (kinfect_super * (ti_28 * g_30 + ti_30 * g_28))
    d/dt(iw_28_30) <- (rw_28_30 > -0.5) * exp(-rw_28_30)
    d/dt(rw_28_31) <- (rw_28_31 > -0.5) * (kinfect_super * (ti_28 * g_31 + ti_31 * g_28))
    d/dt(iw_28_31) <- (rw_28_31 > -0.5) * exp(-rw_28_31)
    d/dt(rw_29_29) <- (rw_29_29 > -0.5) * (kinfect_super * ti_29 * g_29)
    d/dt(iw_29_29) <- (rw_29_29 > -0.5) * exp(-rw_29_29)
    d/dt(rw_29_30) <- (rw_29_30 > -0.5) * (kinfect_super * (ti_29 * g_30 + ti_30 * g_29))
    d/dt(iw_29_30) <- (rw_29_30 > -0.5) * exp(-rw_29_30)
    d/dt(rw_29_31) <- (rw_29_31 > -0.5) * (kinfect_super * (ti_29 * g_31 + ti_31 * g_29))
    d/dt(iw_29_31) <- (rw_29_31 > -0.5) * exp(-rw_29_31)
    d/dt(rw_30_30) <- (rw_30_30 > -0.5) * (kinfect_super * ti_30 * g_30)
    d/dt(iw_30_30) <- (rw_30_30 > -0.5) * exp(-rw_30_30)
    d/dt(rw_30_31) <- (rw_30_31 > -0.5) * (kinfect_super * (ti_30 * g_31 + ti_31 * g_30))
    d/dt(iw_30_31) <- (rw_30_31 > -0.5) * exp(-rw_30_31)
    d/dt(rw_31_31) <- (rw_31_31 > -0.5) * (kinfect_super * ti_31 * g_31)
    d/dt(iw_31_31) <- (rw_31_31 > -0.5) * exp(-rw_31_31)

    # ---- passage boundary: reset target, cells, and unemerged waiting integrals ----
    if (t + 0.5 * dt_check >= kpass * t_passage) {
      replace(kpass + 1, kpass)
      replace(target0, target)
      if (ti_0 > 1e-6) { replace(0, ti_0) }
      if (ti_1 > 1e-6) { replace(0, ti_1) }
      if (ti_2 > 1e-6) { replace(0, ti_2) }
      if (ti_3 > 1e-6) { replace(0, ti_3) }
      if (ti_4 > 1e-6) { replace(0, ti_4) }
      if (ti_5 > 1e-6) { replace(0, ti_5) }
      if (ti_6 > 1e-6) { replace(0, ti_6) }
      if (ti_7 > 1e-6) { replace(0, ti_7) }
      if (ti_8 > 1e-6) { replace(0, ti_8) }
      if (ti_9 > 1e-6) { replace(0, ti_9) }
      if (ti_10 > 1e-6) { replace(0, ti_10) }
      if (ti_11 > 1e-6) { replace(0, ti_11) }
      if (ti_12 > 1e-6) { replace(0, ti_12) }
      if (ti_13 > 1e-6) { replace(0, ti_13) }
      if (ti_14 > 1e-6) { replace(0, ti_14) }
      if (ti_15 > 1e-6) { replace(0, ti_15) }
      if (ti_16 > 1e-6) { replace(0, ti_16) }
      if (ti_17 > 1e-6) { replace(0, ti_17) }
      if (ti_18 > 1e-6) { replace(0, ti_18) }
      if (ti_19 > 1e-6) { replace(0, ti_19) }
      if (ti_20 > 1e-6) { replace(0, ti_20) }
      if (ti_21 > 1e-6) { replace(0, ti_21) }
      if (ti_22 > 1e-6) { replace(0, ti_22) }
      if (ti_23 > 1e-6) { replace(0, ti_23) }
      if (ti_24 > 1e-6) { replace(0, ti_24) }
      if (ti_25 > 1e-6) { replace(0, ti_25) }
      if (ti_26 > 1e-6) { replace(0, ti_26) }
      if (ti_27 > 1e-6) { replace(0, ti_27) }
      if (ti_28 > 1e-6) { replace(0, ti_28) }
      if (ti_29 > 1e-6) { replace(0, ti_29) }
      if (ti_30 > 1e-6) { replace(0, ti_30) }
      if (ti_31 > 1e-6) { replace(0, ti_31) }
      if (tij_0_0 > 1e-6) { replace(0, tij_0_0) }
      if (tij_0_1 > 1e-6) { replace(0, tij_0_1) }
      if (tij_0_2 > 1e-6) { replace(0, tij_0_2) }
      if (tij_0_3 > 1e-6) { replace(0, tij_0_3) }
      if (tij_0_4 > 1e-6) { replace(0, tij_0_4) }
      if (tij_0_5 > 1e-6) { replace(0, tij_0_5) }
      if (tij_0_6 > 1e-6) { replace(0, tij_0_6) }
      if (tij_0_7 > 1e-6) { replace(0, tij_0_7) }
      if (tij_0_8 > 1e-6) { replace(0, tij_0_8) }
      if (tij_0_9 > 1e-6) { replace(0, tij_0_9) }
      if (tij_0_10 > 1e-6) { replace(0, tij_0_10) }
      if (tij_0_11 > 1e-6) { replace(0, tij_0_11) }
      if (tij_0_12 > 1e-6) { replace(0, tij_0_12) }
      if (tij_0_13 > 1e-6) { replace(0, tij_0_13) }
      if (tij_0_14 > 1e-6) { replace(0, tij_0_14) }
      if (tij_0_15 > 1e-6) { replace(0, tij_0_15) }
      if (tij_0_16 > 1e-6) { replace(0, tij_0_16) }
      if (tij_0_17 > 1e-6) { replace(0, tij_0_17) }
      if (tij_0_18 > 1e-6) { replace(0, tij_0_18) }
      if (tij_0_19 > 1e-6) { replace(0, tij_0_19) }
      if (tij_0_20 > 1e-6) { replace(0, tij_0_20) }
      if (tij_0_21 > 1e-6) { replace(0, tij_0_21) }
      if (tij_0_22 > 1e-6) { replace(0, tij_0_22) }
      if (tij_0_23 > 1e-6) { replace(0, tij_0_23) }
      if (tij_0_24 > 1e-6) { replace(0, tij_0_24) }
      if (tij_0_25 > 1e-6) { replace(0, tij_0_25) }
      if (tij_0_26 > 1e-6) { replace(0, tij_0_26) }
      if (tij_0_27 > 1e-6) { replace(0, tij_0_27) }
      if (tij_0_28 > 1e-6) { replace(0, tij_0_28) }
      if (tij_0_29 > 1e-6) { replace(0, tij_0_29) }
      if (tij_0_30 > 1e-6) { replace(0, tij_0_30) }
      if (tij_0_31 > 1e-6) { replace(0, tij_0_31) }
      if (tij_1_1 > 1e-6) { replace(0, tij_1_1) }
      if (tij_1_2 > 1e-6) { replace(0, tij_1_2) }
      if (tij_1_3 > 1e-6) { replace(0, tij_1_3) }
      if (tij_1_4 > 1e-6) { replace(0, tij_1_4) }
      if (tij_1_5 > 1e-6) { replace(0, tij_1_5) }
      if (tij_1_6 > 1e-6) { replace(0, tij_1_6) }
      if (tij_1_7 > 1e-6) { replace(0, tij_1_7) }
      if (tij_1_8 > 1e-6) { replace(0, tij_1_8) }
      if (tij_1_9 > 1e-6) { replace(0, tij_1_9) }
      if (tij_1_10 > 1e-6) { replace(0, tij_1_10) }
      if (tij_1_11 > 1e-6) { replace(0, tij_1_11) }
      if (tij_1_12 > 1e-6) { replace(0, tij_1_12) }
      if (tij_1_13 > 1e-6) { replace(0, tij_1_13) }
      if (tij_1_14 > 1e-6) { replace(0, tij_1_14) }
      if (tij_1_15 > 1e-6) { replace(0, tij_1_15) }
      if (tij_1_16 > 1e-6) { replace(0, tij_1_16) }
      if (tij_1_17 > 1e-6) { replace(0, tij_1_17) }
      if (tij_1_18 > 1e-6) { replace(0, tij_1_18) }
      if (tij_1_19 > 1e-6) { replace(0, tij_1_19) }
      if (tij_1_20 > 1e-6) { replace(0, tij_1_20) }
      if (tij_1_21 > 1e-6) { replace(0, tij_1_21) }
      if (tij_1_22 > 1e-6) { replace(0, tij_1_22) }
      if (tij_1_23 > 1e-6) { replace(0, tij_1_23) }
      if (tij_1_24 > 1e-6) { replace(0, tij_1_24) }
      if (tij_1_25 > 1e-6) { replace(0, tij_1_25) }
      if (tij_1_26 > 1e-6) { replace(0, tij_1_26) }
      if (tij_1_27 > 1e-6) { replace(0, tij_1_27) }
      if (tij_1_28 > 1e-6) { replace(0, tij_1_28) }
      if (tij_1_29 > 1e-6) { replace(0, tij_1_29) }
      if (tij_1_30 > 1e-6) { replace(0, tij_1_30) }
      if (tij_1_31 > 1e-6) { replace(0, tij_1_31) }
      if (tij_2_2 > 1e-6) { replace(0, tij_2_2) }
      if (tij_2_3 > 1e-6) { replace(0, tij_2_3) }
      if (tij_2_4 > 1e-6) { replace(0, tij_2_4) }
      if (tij_2_5 > 1e-6) { replace(0, tij_2_5) }
      if (tij_2_6 > 1e-6) { replace(0, tij_2_6) }
      if (tij_2_7 > 1e-6) { replace(0, tij_2_7) }
      if (tij_2_8 > 1e-6) { replace(0, tij_2_8) }
      if (tij_2_9 > 1e-6) { replace(0, tij_2_9) }
      if (tij_2_10 > 1e-6) { replace(0, tij_2_10) }
      if (tij_2_11 > 1e-6) { replace(0, tij_2_11) }
      if (tij_2_12 > 1e-6) { replace(0, tij_2_12) }
      if (tij_2_13 > 1e-6) { replace(0, tij_2_13) }
      if (tij_2_14 > 1e-6) { replace(0, tij_2_14) }
      if (tij_2_15 > 1e-6) { replace(0, tij_2_15) }
      if (tij_2_16 > 1e-6) { replace(0, tij_2_16) }
      if (tij_2_17 > 1e-6) { replace(0, tij_2_17) }
      if (tij_2_18 > 1e-6) { replace(0, tij_2_18) }
      if (tij_2_19 > 1e-6) { replace(0, tij_2_19) }
      if (tij_2_20 > 1e-6) { replace(0, tij_2_20) }
      if (tij_2_21 > 1e-6) { replace(0, tij_2_21) }
      if (tij_2_22 > 1e-6) { replace(0, tij_2_22) }
      if (tij_2_23 > 1e-6) { replace(0, tij_2_23) }
      if (tij_2_24 > 1e-6) { replace(0, tij_2_24) }
      if (tij_2_25 > 1e-6) { replace(0, tij_2_25) }
      if (tij_2_26 > 1e-6) { replace(0, tij_2_26) }
      if (tij_2_27 > 1e-6) { replace(0, tij_2_27) }
      if (tij_2_28 > 1e-6) { replace(0, tij_2_28) }
      if (tij_2_29 > 1e-6) { replace(0, tij_2_29) }
      if (tij_2_30 > 1e-6) { replace(0, tij_2_30) }
      if (tij_2_31 > 1e-6) { replace(0, tij_2_31) }
      if (tij_3_3 > 1e-6) { replace(0, tij_3_3) }
      if (tij_3_4 > 1e-6) { replace(0, tij_3_4) }
      if (tij_3_5 > 1e-6) { replace(0, tij_3_5) }
      if (tij_3_6 > 1e-6) { replace(0, tij_3_6) }
      if (tij_3_7 > 1e-6) { replace(0, tij_3_7) }
      if (tij_3_8 > 1e-6) { replace(0, tij_3_8) }
      if (tij_3_9 > 1e-6) { replace(0, tij_3_9) }
      if (tij_3_10 > 1e-6) { replace(0, tij_3_10) }
      if (tij_3_11 > 1e-6) { replace(0, tij_3_11) }
      if (tij_3_12 > 1e-6) { replace(0, tij_3_12) }
      if (tij_3_13 > 1e-6) { replace(0, tij_3_13) }
      if (tij_3_14 > 1e-6) { replace(0, tij_3_14) }
      if (tij_3_15 > 1e-6) { replace(0, tij_3_15) }
      if (tij_3_16 > 1e-6) { replace(0, tij_3_16) }
      if (tij_3_17 > 1e-6) { replace(0, tij_3_17) }
      if (tij_3_18 > 1e-6) { replace(0, tij_3_18) }
      if (tij_3_19 > 1e-6) { replace(0, tij_3_19) }
      if (tij_3_20 > 1e-6) { replace(0, tij_3_20) }
      if (tij_3_21 > 1e-6) { replace(0, tij_3_21) }
      if (tij_3_22 > 1e-6) { replace(0, tij_3_22) }
      if (tij_3_23 > 1e-6) { replace(0, tij_3_23) }
      if (tij_3_24 > 1e-6) { replace(0, tij_3_24) }
      if (tij_3_25 > 1e-6) { replace(0, tij_3_25) }
      if (tij_3_26 > 1e-6) { replace(0, tij_3_26) }
      if (tij_3_27 > 1e-6) { replace(0, tij_3_27) }
      if (tij_3_28 > 1e-6) { replace(0, tij_3_28) }
      if (tij_3_29 > 1e-6) { replace(0, tij_3_29) }
      if (tij_3_30 > 1e-6) { replace(0, tij_3_30) }
      if (tij_3_31 > 1e-6) { replace(0, tij_3_31) }
      if (tij_4_4 > 1e-6) { replace(0, tij_4_4) }
      if (tij_4_5 > 1e-6) { replace(0, tij_4_5) }
      if (tij_4_6 > 1e-6) { replace(0, tij_4_6) }
      if (tij_4_7 > 1e-6) { replace(0, tij_4_7) }
      if (tij_4_8 > 1e-6) { replace(0, tij_4_8) }
      if (tij_4_9 > 1e-6) { replace(0, tij_4_9) }
      if (tij_4_10 > 1e-6) { replace(0, tij_4_10) }
      if (tij_4_11 > 1e-6) { replace(0, tij_4_11) }
      if (tij_4_12 > 1e-6) { replace(0, tij_4_12) }
      if (tij_4_13 > 1e-6) { replace(0, tij_4_13) }
      if (tij_4_14 > 1e-6) { replace(0, tij_4_14) }
      if (tij_4_15 > 1e-6) { replace(0, tij_4_15) }
      if (tij_4_16 > 1e-6) { replace(0, tij_4_16) }
      if (tij_4_17 > 1e-6) { replace(0, tij_4_17) }
      if (tij_4_18 > 1e-6) { replace(0, tij_4_18) }
      if (tij_4_19 > 1e-6) { replace(0, tij_4_19) }
      if (tij_4_20 > 1e-6) { replace(0, tij_4_20) }
      if (tij_4_21 > 1e-6) { replace(0, tij_4_21) }
      if (tij_4_22 > 1e-6) { replace(0, tij_4_22) }
      if (tij_4_23 > 1e-6) { replace(0, tij_4_23) }
      if (tij_4_24 > 1e-6) { replace(0, tij_4_24) }
      if (tij_4_25 > 1e-6) { replace(0, tij_4_25) }
      if (tij_4_26 > 1e-6) { replace(0, tij_4_26) }
      if (tij_4_27 > 1e-6) { replace(0, tij_4_27) }
      if (tij_4_28 > 1e-6) { replace(0, tij_4_28) }
      if (tij_4_29 > 1e-6) { replace(0, tij_4_29) }
      if (tij_4_30 > 1e-6) { replace(0, tij_4_30) }
      if (tij_4_31 > 1e-6) { replace(0, tij_4_31) }
      if (tij_5_5 > 1e-6) { replace(0, tij_5_5) }
      if (tij_5_6 > 1e-6) { replace(0, tij_5_6) }
      if (tij_5_7 > 1e-6) { replace(0, tij_5_7) }
      if (tij_5_8 > 1e-6) { replace(0, tij_5_8) }
      if (tij_5_9 > 1e-6) { replace(0, tij_5_9) }
      if (tij_5_10 > 1e-6) { replace(0, tij_5_10) }
      if (tij_5_11 > 1e-6) { replace(0, tij_5_11) }
      if (tij_5_12 > 1e-6) { replace(0, tij_5_12) }
      if (tij_5_13 > 1e-6) { replace(0, tij_5_13) }
      if (tij_5_14 > 1e-6) { replace(0, tij_5_14) }
      if (tij_5_15 > 1e-6) { replace(0, tij_5_15) }
      if (tij_5_16 > 1e-6) { replace(0, tij_5_16) }
      if (tij_5_17 > 1e-6) { replace(0, tij_5_17) }
      if (tij_5_18 > 1e-6) { replace(0, tij_5_18) }
      if (tij_5_19 > 1e-6) { replace(0, tij_5_19) }
      if (tij_5_20 > 1e-6) { replace(0, tij_5_20) }
      if (tij_5_21 > 1e-6) { replace(0, tij_5_21) }
      if (tij_5_22 > 1e-6) { replace(0, tij_5_22) }
      if (tij_5_23 > 1e-6) { replace(0, tij_5_23) }
      if (tij_5_24 > 1e-6) { replace(0, tij_5_24) }
      if (tij_5_25 > 1e-6) { replace(0, tij_5_25) }
      if (tij_5_26 > 1e-6) { replace(0, tij_5_26) }
      if (tij_5_27 > 1e-6) { replace(0, tij_5_27) }
      if (tij_5_28 > 1e-6) { replace(0, tij_5_28) }
      if (tij_5_29 > 1e-6) { replace(0, tij_5_29) }
      if (tij_5_30 > 1e-6) { replace(0, tij_5_30) }
      if (tij_5_31 > 1e-6) { replace(0, tij_5_31) }
      if (tij_6_6 > 1e-6) { replace(0, tij_6_6) }
      if (tij_6_7 > 1e-6) { replace(0, tij_6_7) }
      if (tij_6_8 > 1e-6) { replace(0, tij_6_8) }
      if (tij_6_9 > 1e-6) { replace(0, tij_6_9) }
      if (tij_6_10 > 1e-6) { replace(0, tij_6_10) }
      if (tij_6_11 > 1e-6) { replace(0, tij_6_11) }
      if (tij_6_12 > 1e-6) { replace(0, tij_6_12) }
      if (tij_6_13 > 1e-6) { replace(0, tij_6_13) }
      if (tij_6_14 > 1e-6) { replace(0, tij_6_14) }
      if (tij_6_15 > 1e-6) { replace(0, tij_6_15) }
      if (tij_6_16 > 1e-6) { replace(0, tij_6_16) }
      if (tij_6_17 > 1e-6) { replace(0, tij_6_17) }
      if (tij_6_18 > 1e-6) { replace(0, tij_6_18) }
      if (tij_6_19 > 1e-6) { replace(0, tij_6_19) }
      if (tij_6_20 > 1e-6) { replace(0, tij_6_20) }
      if (tij_6_21 > 1e-6) { replace(0, tij_6_21) }
      if (tij_6_22 > 1e-6) { replace(0, tij_6_22) }
      if (tij_6_23 > 1e-6) { replace(0, tij_6_23) }
      if (tij_6_24 > 1e-6) { replace(0, tij_6_24) }
      if (tij_6_25 > 1e-6) { replace(0, tij_6_25) }
      if (tij_6_26 > 1e-6) { replace(0, tij_6_26) }
      if (tij_6_27 > 1e-6) { replace(0, tij_6_27) }
      if (tij_6_28 > 1e-6) { replace(0, tij_6_28) }
      if (tij_6_29 > 1e-6) { replace(0, tij_6_29) }
      if (tij_6_30 > 1e-6) { replace(0, tij_6_30) }
      if (tij_6_31 > 1e-6) { replace(0, tij_6_31) }
      if (tij_7_7 > 1e-6) { replace(0, tij_7_7) }
      if (tij_7_8 > 1e-6) { replace(0, tij_7_8) }
      if (tij_7_9 > 1e-6) { replace(0, tij_7_9) }
      if (tij_7_10 > 1e-6) { replace(0, tij_7_10) }
      if (tij_7_11 > 1e-6) { replace(0, tij_7_11) }
      if (tij_7_12 > 1e-6) { replace(0, tij_7_12) }
      if (tij_7_13 > 1e-6) { replace(0, tij_7_13) }
      if (tij_7_14 > 1e-6) { replace(0, tij_7_14) }
      if (tij_7_15 > 1e-6) { replace(0, tij_7_15) }
      if (tij_7_16 > 1e-6) { replace(0, tij_7_16) }
      if (tij_7_17 > 1e-6) { replace(0, tij_7_17) }
      if (tij_7_18 > 1e-6) { replace(0, tij_7_18) }
      if (tij_7_19 > 1e-6) { replace(0, tij_7_19) }
      if (tij_7_20 > 1e-6) { replace(0, tij_7_20) }
      if (tij_7_21 > 1e-6) { replace(0, tij_7_21) }
      if (tij_7_22 > 1e-6) { replace(0, tij_7_22) }
      if (tij_7_23 > 1e-6) { replace(0, tij_7_23) }
      if (tij_7_24 > 1e-6) { replace(0, tij_7_24) }
      if (tij_7_25 > 1e-6) { replace(0, tij_7_25) }
      if (tij_7_26 > 1e-6) { replace(0, tij_7_26) }
      if (tij_7_27 > 1e-6) { replace(0, tij_7_27) }
      if (tij_7_28 > 1e-6) { replace(0, tij_7_28) }
      if (tij_7_29 > 1e-6) { replace(0, tij_7_29) }
      if (tij_7_30 > 1e-6) { replace(0, tij_7_30) }
      if (tij_7_31 > 1e-6) { replace(0, tij_7_31) }
      if (tij_8_8 > 1e-6) { replace(0, tij_8_8) }
      if (tij_8_9 > 1e-6) { replace(0, tij_8_9) }
      if (tij_8_10 > 1e-6) { replace(0, tij_8_10) }
      if (tij_8_11 > 1e-6) { replace(0, tij_8_11) }
      if (tij_8_12 > 1e-6) { replace(0, tij_8_12) }
      if (tij_8_13 > 1e-6) { replace(0, tij_8_13) }
      if (tij_8_14 > 1e-6) { replace(0, tij_8_14) }
      if (tij_8_15 > 1e-6) { replace(0, tij_8_15) }
      if (tij_8_16 > 1e-6) { replace(0, tij_8_16) }
      if (tij_8_17 > 1e-6) { replace(0, tij_8_17) }
      if (tij_8_18 > 1e-6) { replace(0, tij_8_18) }
      if (tij_8_19 > 1e-6) { replace(0, tij_8_19) }
      if (tij_8_20 > 1e-6) { replace(0, tij_8_20) }
      if (tij_8_21 > 1e-6) { replace(0, tij_8_21) }
      if (tij_8_22 > 1e-6) { replace(0, tij_8_22) }
      if (tij_8_23 > 1e-6) { replace(0, tij_8_23) }
      if (tij_8_24 > 1e-6) { replace(0, tij_8_24) }
      if (tij_8_25 > 1e-6) { replace(0, tij_8_25) }
      if (tij_8_26 > 1e-6) { replace(0, tij_8_26) }
      if (tij_8_27 > 1e-6) { replace(0, tij_8_27) }
      if (tij_8_28 > 1e-6) { replace(0, tij_8_28) }
      if (tij_8_29 > 1e-6) { replace(0, tij_8_29) }
      if (tij_8_30 > 1e-6) { replace(0, tij_8_30) }
      if (tij_8_31 > 1e-6) { replace(0, tij_8_31) }
      if (tij_9_9 > 1e-6) { replace(0, tij_9_9) }
      if (tij_9_10 > 1e-6) { replace(0, tij_9_10) }
      if (tij_9_11 > 1e-6) { replace(0, tij_9_11) }
      if (tij_9_12 > 1e-6) { replace(0, tij_9_12) }
      if (tij_9_13 > 1e-6) { replace(0, tij_9_13) }
      if (tij_9_14 > 1e-6) { replace(0, tij_9_14) }
      if (tij_9_15 > 1e-6) { replace(0, tij_9_15) }
      if (tij_9_16 > 1e-6) { replace(0, tij_9_16) }
      if (tij_9_17 > 1e-6) { replace(0, tij_9_17) }
      if (tij_9_18 > 1e-6) { replace(0, tij_9_18) }
      if (tij_9_19 > 1e-6) { replace(0, tij_9_19) }
      if (tij_9_20 > 1e-6) { replace(0, tij_9_20) }
      if (tij_9_21 > 1e-6) { replace(0, tij_9_21) }
      if (tij_9_22 > 1e-6) { replace(0, tij_9_22) }
      if (tij_9_23 > 1e-6) { replace(0, tij_9_23) }
      if (tij_9_24 > 1e-6) { replace(0, tij_9_24) }
      if (tij_9_25 > 1e-6) { replace(0, tij_9_25) }
      if (tij_9_26 > 1e-6) { replace(0, tij_9_26) }
      if (tij_9_27 > 1e-6) { replace(0, tij_9_27) }
      if (tij_9_28 > 1e-6) { replace(0, tij_9_28) }
      if (tij_9_29 > 1e-6) { replace(0, tij_9_29) }
      if (tij_9_30 > 1e-6) { replace(0, tij_9_30) }
      if (tij_9_31 > 1e-6) { replace(0, tij_9_31) }
      if (tij_10_10 > 1e-6) { replace(0, tij_10_10) }
      if (tij_10_11 > 1e-6) { replace(0, tij_10_11) }
      if (tij_10_12 > 1e-6) { replace(0, tij_10_12) }
      if (tij_10_13 > 1e-6) { replace(0, tij_10_13) }
      if (tij_10_14 > 1e-6) { replace(0, tij_10_14) }
      if (tij_10_15 > 1e-6) { replace(0, tij_10_15) }
      if (tij_10_16 > 1e-6) { replace(0, tij_10_16) }
      if (tij_10_17 > 1e-6) { replace(0, tij_10_17) }
      if (tij_10_18 > 1e-6) { replace(0, tij_10_18) }
      if (tij_10_19 > 1e-6) { replace(0, tij_10_19) }
      if (tij_10_20 > 1e-6) { replace(0, tij_10_20) }
      if (tij_10_21 > 1e-6) { replace(0, tij_10_21) }
      if (tij_10_22 > 1e-6) { replace(0, tij_10_22) }
      if (tij_10_23 > 1e-6) { replace(0, tij_10_23) }
      if (tij_10_24 > 1e-6) { replace(0, tij_10_24) }
      if (tij_10_25 > 1e-6) { replace(0, tij_10_25) }
      if (tij_10_26 > 1e-6) { replace(0, tij_10_26) }
      if (tij_10_27 > 1e-6) { replace(0, tij_10_27) }
      if (tij_10_28 > 1e-6) { replace(0, tij_10_28) }
      if (tij_10_29 > 1e-6) { replace(0, tij_10_29) }
      if (tij_10_30 > 1e-6) { replace(0, tij_10_30) }
      if (tij_10_31 > 1e-6) { replace(0, tij_10_31) }
      if (tij_11_11 > 1e-6) { replace(0, tij_11_11) }
      if (tij_11_12 > 1e-6) { replace(0, tij_11_12) }
      if (tij_11_13 > 1e-6) { replace(0, tij_11_13) }
      if (tij_11_14 > 1e-6) { replace(0, tij_11_14) }
      if (tij_11_15 > 1e-6) { replace(0, tij_11_15) }
      if (tij_11_16 > 1e-6) { replace(0, tij_11_16) }
      if (tij_11_17 > 1e-6) { replace(0, tij_11_17) }
      if (tij_11_18 > 1e-6) { replace(0, tij_11_18) }
      if (tij_11_19 > 1e-6) { replace(0, tij_11_19) }
      if (tij_11_20 > 1e-6) { replace(0, tij_11_20) }
      if (tij_11_21 > 1e-6) { replace(0, tij_11_21) }
      if (tij_11_22 > 1e-6) { replace(0, tij_11_22) }
      if (tij_11_23 > 1e-6) { replace(0, tij_11_23) }
      if (tij_11_24 > 1e-6) { replace(0, tij_11_24) }
      if (tij_11_25 > 1e-6) { replace(0, tij_11_25) }
      if (tij_11_26 > 1e-6) { replace(0, tij_11_26) }
      if (tij_11_27 > 1e-6) { replace(0, tij_11_27) }
      if (tij_11_28 > 1e-6) { replace(0, tij_11_28) }
      if (tij_11_29 > 1e-6) { replace(0, tij_11_29) }
      if (tij_11_30 > 1e-6) { replace(0, tij_11_30) }
      if (tij_11_31 > 1e-6) { replace(0, tij_11_31) }
      if (tij_12_12 > 1e-6) { replace(0, tij_12_12) }
      if (tij_12_13 > 1e-6) { replace(0, tij_12_13) }
      if (tij_12_14 > 1e-6) { replace(0, tij_12_14) }
      if (tij_12_15 > 1e-6) { replace(0, tij_12_15) }
      if (tij_12_16 > 1e-6) { replace(0, tij_12_16) }
      if (tij_12_17 > 1e-6) { replace(0, tij_12_17) }
      if (tij_12_18 > 1e-6) { replace(0, tij_12_18) }
      if (tij_12_19 > 1e-6) { replace(0, tij_12_19) }
      if (tij_12_20 > 1e-6) { replace(0, tij_12_20) }
      if (tij_12_21 > 1e-6) { replace(0, tij_12_21) }
      if (tij_12_22 > 1e-6) { replace(0, tij_12_22) }
      if (tij_12_23 > 1e-6) { replace(0, tij_12_23) }
      if (tij_12_24 > 1e-6) { replace(0, tij_12_24) }
      if (tij_12_25 > 1e-6) { replace(0, tij_12_25) }
      if (tij_12_26 > 1e-6) { replace(0, tij_12_26) }
      if (tij_12_27 > 1e-6) { replace(0, tij_12_27) }
      if (tij_12_28 > 1e-6) { replace(0, tij_12_28) }
      if (tij_12_29 > 1e-6) { replace(0, tij_12_29) }
      if (tij_12_30 > 1e-6) { replace(0, tij_12_30) }
      if (tij_12_31 > 1e-6) { replace(0, tij_12_31) }
      if (tij_13_13 > 1e-6) { replace(0, tij_13_13) }
      if (tij_13_14 > 1e-6) { replace(0, tij_13_14) }
      if (tij_13_15 > 1e-6) { replace(0, tij_13_15) }
      if (tij_13_16 > 1e-6) { replace(0, tij_13_16) }
      if (tij_13_17 > 1e-6) { replace(0, tij_13_17) }
      if (tij_13_18 > 1e-6) { replace(0, tij_13_18) }
      if (tij_13_19 > 1e-6) { replace(0, tij_13_19) }
      if (tij_13_20 > 1e-6) { replace(0, tij_13_20) }
      if (tij_13_21 > 1e-6) { replace(0, tij_13_21) }
      if (tij_13_22 > 1e-6) { replace(0, tij_13_22) }
      if (tij_13_23 > 1e-6) { replace(0, tij_13_23) }
      if (tij_13_24 > 1e-6) { replace(0, tij_13_24) }
      if (tij_13_25 > 1e-6) { replace(0, tij_13_25) }
      if (tij_13_26 > 1e-6) { replace(0, tij_13_26) }
      if (tij_13_27 > 1e-6) { replace(0, tij_13_27) }
      if (tij_13_28 > 1e-6) { replace(0, tij_13_28) }
      if (tij_13_29 > 1e-6) { replace(0, tij_13_29) }
      if (tij_13_30 > 1e-6) { replace(0, tij_13_30) }
      if (tij_13_31 > 1e-6) { replace(0, tij_13_31) }
      if (tij_14_14 > 1e-6) { replace(0, tij_14_14) }
      if (tij_14_15 > 1e-6) { replace(0, tij_14_15) }
      if (tij_14_16 > 1e-6) { replace(0, tij_14_16) }
      if (tij_14_17 > 1e-6) { replace(0, tij_14_17) }
      if (tij_14_18 > 1e-6) { replace(0, tij_14_18) }
      if (tij_14_19 > 1e-6) { replace(0, tij_14_19) }
      if (tij_14_20 > 1e-6) { replace(0, tij_14_20) }
      if (tij_14_21 > 1e-6) { replace(0, tij_14_21) }
      if (tij_14_22 > 1e-6) { replace(0, tij_14_22) }
      if (tij_14_23 > 1e-6) { replace(0, tij_14_23) }
      if (tij_14_24 > 1e-6) { replace(0, tij_14_24) }
      if (tij_14_25 > 1e-6) { replace(0, tij_14_25) }
      if (tij_14_26 > 1e-6) { replace(0, tij_14_26) }
      if (tij_14_27 > 1e-6) { replace(0, tij_14_27) }
      if (tij_14_28 > 1e-6) { replace(0, tij_14_28) }
      if (tij_14_29 > 1e-6) { replace(0, tij_14_29) }
      if (tij_14_30 > 1e-6) { replace(0, tij_14_30) }
      if (tij_14_31 > 1e-6) { replace(0, tij_14_31) }
      if (tij_15_15 > 1e-6) { replace(0, tij_15_15) }
      if (tij_15_16 > 1e-6) { replace(0, tij_15_16) }
      if (tij_15_17 > 1e-6) { replace(0, tij_15_17) }
      if (tij_15_18 > 1e-6) { replace(0, tij_15_18) }
      if (tij_15_19 > 1e-6) { replace(0, tij_15_19) }
      if (tij_15_20 > 1e-6) { replace(0, tij_15_20) }
      if (tij_15_21 > 1e-6) { replace(0, tij_15_21) }
      if (tij_15_22 > 1e-6) { replace(0, tij_15_22) }
      if (tij_15_23 > 1e-6) { replace(0, tij_15_23) }
      if (tij_15_24 > 1e-6) { replace(0, tij_15_24) }
      if (tij_15_25 > 1e-6) { replace(0, tij_15_25) }
      if (tij_15_26 > 1e-6) { replace(0, tij_15_26) }
      if (tij_15_27 > 1e-6) { replace(0, tij_15_27) }
      if (tij_15_28 > 1e-6) { replace(0, tij_15_28) }
      if (tij_15_29 > 1e-6) { replace(0, tij_15_29) }
      if (tij_15_30 > 1e-6) { replace(0, tij_15_30) }
      if (tij_15_31 > 1e-6) { replace(0, tij_15_31) }
      if (tij_16_16 > 1e-6) { replace(0, tij_16_16) }
      if (tij_16_17 > 1e-6) { replace(0, tij_16_17) }
      if (tij_16_18 > 1e-6) { replace(0, tij_16_18) }
      if (tij_16_19 > 1e-6) { replace(0, tij_16_19) }
      if (tij_16_20 > 1e-6) { replace(0, tij_16_20) }
      if (tij_16_21 > 1e-6) { replace(0, tij_16_21) }
      if (tij_16_22 > 1e-6) { replace(0, tij_16_22) }
      if (tij_16_23 > 1e-6) { replace(0, tij_16_23) }
      if (tij_16_24 > 1e-6) { replace(0, tij_16_24) }
      if (tij_16_25 > 1e-6) { replace(0, tij_16_25) }
      if (tij_16_26 > 1e-6) { replace(0, tij_16_26) }
      if (tij_16_27 > 1e-6) { replace(0, tij_16_27) }
      if (tij_16_28 > 1e-6) { replace(0, tij_16_28) }
      if (tij_16_29 > 1e-6) { replace(0, tij_16_29) }
      if (tij_16_30 > 1e-6) { replace(0, tij_16_30) }
      if (tij_16_31 > 1e-6) { replace(0, tij_16_31) }
      if (tij_17_17 > 1e-6) { replace(0, tij_17_17) }
      if (tij_17_18 > 1e-6) { replace(0, tij_17_18) }
      if (tij_17_19 > 1e-6) { replace(0, tij_17_19) }
      if (tij_17_20 > 1e-6) { replace(0, tij_17_20) }
      if (tij_17_21 > 1e-6) { replace(0, tij_17_21) }
      if (tij_17_22 > 1e-6) { replace(0, tij_17_22) }
      if (tij_17_23 > 1e-6) { replace(0, tij_17_23) }
      if (tij_17_24 > 1e-6) { replace(0, tij_17_24) }
      if (tij_17_25 > 1e-6) { replace(0, tij_17_25) }
      if (tij_17_26 > 1e-6) { replace(0, tij_17_26) }
      if (tij_17_27 > 1e-6) { replace(0, tij_17_27) }
      if (tij_17_28 > 1e-6) { replace(0, tij_17_28) }
      if (tij_17_29 > 1e-6) { replace(0, tij_17_29) }
      if (tij_17_30 > 1e-6) { replace(0, tij_17_30) }
      if (tij_17_31 > 1e-6) { replace(0, tij_17_31) }
      if (tij_18_18 > 1e-6) { replace(0, tij_18_18) }
      if (tij_18_19 > 1e-6) { replace(0, tij_18_19) }
      if (tij_18_20 > 1e-6) { replace(0, tij_18_20) }
      if (tij_18_21 > 1e-6) { replace(0, tij_18_21) }
      if (tij_18_22 > 1e-6) { replace(0, tij_18_22) }
      if (tij_18_23 > 1e-6) { replace(0, tij_18_23) }
      if (tij_18_24 > 1e-6) { replace(0, tij_18_24) }
      if (tij_18_25 > 1e-6) { replace(0, tij_18_25) }
      if (tij_18_26 > 1e-6) { replace(0, tij_18_26) }
      if (tij_18_27 > 1e-6) { replace(0, tij_18_27) }
      if (tij_18_28 > 1e-6) { replace(0, tij_18_28) }
      if (tij_18_29 > 1e-6) { replace(0, tij_18_29) }
      if (tij_18_30 > 1e-6) { replace(0, tij_18_30) }
      if (tij_18_31 > 1e-6) { replace(0, tij_18_31) }
      if (tij_19_19 > 1e-6) { replace(0, tij_19_19) }
      if (tij_19_20 > 1e-6) { replace(0, tij_19_20) }
      if (tij_19_21 > 1e-6) { replace(0, tij_19_21) }
      if (tij_19_22 > 1e-6) { replace(0, tij_19_22) }
      if (tij_19_23 > 1e-6) { replace(0, tij_19_23) }
      if (tij_19_24 > 1e-6) { replace(0, tij_19_24) }
      if (tij_19_25 > 1e-6) { replace(0, tij_19_25) }
      if (tij_19_26 > 1e-6) { replace(0, tij_19_26) }
      if (tij_19_27 > 1e-6) { replace(0, tij_19_27) }
      if (tij_19_28 > 1e-6) { replace(0, tij_19_28) }
      if (tij_19_29 > 1e-6) { replace(0, tij_19_29) }
      if (tij_19_30 > 1e-6) { replace(0, tij_19_30) }
      if (tij_19_31 > 1e-6) { replace(0, tij_19_31) }
      if (tij_20_20 > 1e-6) { replace(0, tij_20_20) }
      if (tij_20_21 > 1e-6) { replace(0, tij_20_21) }
      if (tij_20_22 > 1e-6) { replace(0, tij_20_22) }
      if (tij_20_23 > 1e-6) { replace(0, tij_20_23) }
      if (tij_20_24 > 1e-6) { replace(0, tij_20_24) }
      if (tij_20_25 > 1e-6) { replace(0, tij_20_25) }
      if (tij_20_26 > 1e-6) { replace(0, tij_20_26) }
      if (tij_20_27 > 1e-6) { replace(0, tij_20_27) }
      if (tij_20_28 > 1e-6) { replace(0, tij_20_28) }
      if (tij_20_29 > 1e-6) { replace(0, tij_20_29) }
      if (tij_20_30 > 1e-6) { replace(0, tij_20_30) }
      if (tij_20_31 > 1e-6) { replace(0, tij_20_31) }
      if (tij_21_21 > 1e-6) { replace(0, tij_21_21) }
      if (tij_21_22 > 1e-6) { replace(0, tij_21_22) }
      if (tij_21_23 > 1e-6) { replace(0, tij_21_23) }
      if (tij_21_24 > 1e-6) { replace(0, tij_21_24) }
      if (tij_21_25 > 1e-6) { replace(0, tij_21_25) }
      if (tij_21_26 > 1e-6) { replace(0, tij_21_26) }
      if (tij_21_27 > 1e-6) { replace(0, tij_21_27) }
      if (tij_21_28 > 1e-6) { replace(0, tij_21_28) }
      if (tij_21_29 > 1e-6) { replace(0, tij_21_29) }
      if (tij_21_30 > 1e-6) { replace(0, tij_21_30) }
      if (tij_21_31 > 1e-6) { replace(0, tij_21_31) }
      if (tij_22_22 > 1e-6) { replace(0, tij_22_22) }
      if (tij_22_23 > 1e-6) { replace(0, tij_22_23) }
      if (tij_22_24 > 1e-6) { replace(0, tij_22_24) }
      if (tij_22_25 > 1e-6) { replace(0, tij_22_25) }
      if (tij_22_26 > 1e-6) { replace(0, tij_22_26) }
      if (tij_22_27 > 1e-6) { replace(0, tij_22_27) }
      if (tij_22_28 > 1e-6) { replace(0, tij_22_28) }
      if (tij_22_29 > 1e-6) { replace(0, tij_22_29) }
      if (tij_22_30 > 1e-6) { replace(0, tij_22_30) }
      if (tij_22_31 > 1e-6) { replace(0, tij_22_31) }
      if (tij_23_23 > 1e-6) { replace(0, tij_23_23) }
      if (tij_23_24 > 1e-6) { replace(0, tij_23_24) }
      if (tij_23_25 > 1e-6) { replace(0, tij_23_25) }
      if (tij_23_26 > 1e-6) { replace(0, tij_23_26) }
      if (tij_23_27 > 1e-6) { replace(0, tij_23_27) }
      if (tij_23_28 > 1e-6) { replace(0, tij_23_28) }
      if (tij_23_29 > 1e-6) { replace(0, tij_23_29) }
      if (tij_23_30 > 1e-6) { replace(0, tij_23_30) }
      if (tij_23_31 > 1e-6) { replace(0, tij_23_31) }
      if (tij_24_24 > 1e-6) { replace(0, tij_24_24) }
      if (tij_24_25 > 1e-6) { replace(0, tij_24_25) }
      if (tij_24_26 > 1e-6) { replace(0, tij_24_26) }
      if (tij_24_27 > 1e-6) { replace(0, tij_24_27) }
      if (tij_24_28 > 1e-6) { replace(0, tij_24_28) }
      if (tij_24_29 > 1e-6) { replace(0, tij_24_29) }
      if (tij_24_30 > 1e-6) { replace(0, tij_24_30) }
      if (tij_24_31 > 1e-6) { replace(0, tij_24_31) }
      if (tij_25_25 > 1e-6) { replace(0, tij_25_25) }
      if (tij_25_26 > 1e-6) { replace(0, tij_25_26) }
      if (tij_25_27 > 1e-6) { replace(0, tij_25_27) }
      if (tij_25_28 > 1e-6) { replace(0, tij_25_28) }
      if (tij_25_29 > 1e-6) { replace(0, tij_25_29) }
      if (tij_25_30 > 1e-6) { replace(0, tij_25_30) }
      if (tij_25_31 > 1e-6) { replace(0, tij_25_31) }
      if (tij_26_26 > 1e-6) { replace(0, tij_26_26) }
      if (tij_26_27 > 1e-6) { replace(0, tij_26_27) }
      if (tij_26_28 > 1e-6) { replace(0, tij_26_28) }
      if (tij_26_29 > 1e-6) { replace(0, tij_26_29) }
      if (tij_26_30 > 1e-6) { replace(0, tij_26_30) }
      if (tij_26_31 > 1e-6) { replace(0, tij_26_31) }
      if (tij_27_27 > 1e-6) { replace(0, tij_27_27) }
      if (tij_27_28 > 1e-6) { replace(0, tij_27_28) }
      if (tij_27_29 > 1e-6) { replace(0, tij_27_29) }
      if (tij_27_30 > 1e-6) { replace(0, tij_27_30) }
      if (tij_27_31 > 1e-6) { replace(0, tij_27_31) }
      if (tij_28_28 > 1e-6) { replace(0, tij_28_28) }
      if (tij_28_29 > 1e-6) { replace(0, tij_28_29) }
      if (tij_28_30 > 1e-6) { replace(0, tij_28_30) }
      if (tij_28_31 > 1e-6) { replace(0, tij_28_31) }
      if (tij_29_29 > 1e-6) { replace(0, tij_29_29) }
      if (tij_29_30 > 1e-6) { replace(0, tij_29_30) }
      if (tij_29_31 > 1e-6) { replace(0, tij_29_31) }
      if (tij_30_30 > 1e-6) { replace(0, tij_30_30) }
      if (tij_30_31 > 1e-6) { replace(0, tij_30_31) }
      if (tij_31_31 > 1e-6) { replace(0, tij_31_31) }
      if (rw_0 > 1e-9) { replace(0, rw_0); replace(0, iw_0) }
      if (rw_1 > 1e-9) { replace(0, rw_1); replace(0, iw_1) }
      if (rw_2 > 1e-9) { replace(0, rw_2); replace(0, iw_2) }
      if (rw_3 > 1e-9) { replace(0, rw_3); replace(0, iw_3) }
      if (rw_4 > 1e-9) { replace(0, rw_4); replace(0, iw_4) }
      if (rw_5 > 1e-9) { replace(0, rw_5); replace(0, iw_5) }
      if (rw_6 > 1e-9) { replace(0, rw_6); replace(0, iw_6) }
      if (rw_7 > 1e-9) { replace(0, rw_7); replace(0, iw_7) }
      if (rw_8 > 1e-9) { replace(0, rw_8); replace(0, iw_8) }
      if (rw_9 > 1e-9) { replace(0, rw_9); replace(0, iw_9) }
      if (rw_10 > 1e-9) { replace(0, rw_10); replace(0, iw_10) }
      if (rw_11 > 1e-9) { replace(0, rw_11); replace(0, iw_11) }
      if (rw_12 > 1e-9) { replace(0, rw_12); replace(0, iw_12) }
      if (rw_13 > 1e-9) { replace(0, rw_13); replace(0, iw_13) }
      if (rw_14 > 1e-9) { replace(0, rw_14); replace(0, iw_14) }
      if (rw_15 > 1e-9) { replace(0, rw_15); replace(0, iw_15) }
      if (rw_16 > 1e-9) { replace(0, rw_16); replace(0, iw_16) }
      if (rw_17 > 1e-9) { replace(0, rw_17); replace(0, iw_17) }
      if (rw_18 > 1e-9) { replace(0, rw_18); replace(0, iw_18) }
      if (rw_19 > 1e-9) { replace(0, rw_19); replace(0, iw_19) }
      if (rw_20 > 1e-9) { replace(0, rw_20); replace(0, iw_20) }
      if (rw_21 > 1e-9) { replace(0, rw_21); replace(0, iw_21) }
      if (rw_22 > 1e-9) { replace(0, rw_22); replace(0, iw_22) }
      if (rw_23 > 1e-9) { replace(0, rw_23); replace(0, iw_23) }
      if (rw_24 > 1e-9) { replace(0, rw_24); replace(0, iw_24) }
      if (rw_25 > 1e-9) { replace(0, rw_25); replace(0, iw_25) }
      if (rw_26 > 1e-9) { replace(0, rw_26); replace(0, iw_26) }
      if (rw_27 > 1e-9) { replace(0, rw_27); replace(0, iw_27) }
      if (rw_28 > 1e-9) { replace(0, rw_28); replace(0, iw_28) }
      if (rw_29 > 1e-9) { replace(0, rw_29); replace(0, iw_29) }
      if (rw_30 > 1e-9) { replace(0, rw_30); replace(0, iw_30) }
      if (rw_31 > 1e-9) { replace(0, rw_31); replace(0, iw_31) }
      if (rw_0_0 > 1e-9) { replace(0, rw_0_0); replace(0, iw_0_0) }
      if (rw_0_1 > 1e-9) { replace(0, rw_0_1); replace(0, iw_0_1) }
      if (rw_0_2 > 1e-9) { replace(0, rw_0_2); replace(0, iw_0_2) }
      if (rw_0_3 > 1e-9) { replace(0, rw_0_3); replace(0, iw_0_3) }
      if (rw_0_4 > 1e-9) { replace(0, rw_0_4); replace(0, iw_0_4) }
      if (rw_0_5 > 1e-9) { replace(0, rw_0_5); replace(0, iw_0_5) }
      if (rw_0_6 > 1e-9) { replace(0, rw_0_6); replace(0, iw_0_6) }
      if (rw_0_7 > 1e-9) { replace(0, rw_0_7); replace(0, iw_0_7) }
      if (rw_0_8 > 1e-9) { replace(0, rw_0_8); replace(0, iw_0_8) }
      if (rw_0_9 > 1e-9) { replace(0, rw_0_9); replace(0, iw_0_9) }
      if (rw_0_10 > 1e-9) { replace(0, rw_0_10); replace(0, iw_0_10) }
      if (rw_0_11 > 1e-9) { replace(0, rw_0_11); replace(0, iw_0_11) }
      if (rw_0_12 > 1e-9) { replace(0, rw_0_12); replace(0, iw_0_12) }
      if (rw_0_13 > 1e-9) { replace(0, rw_0_13); replace(0, iw_0_13) }
      if (rw_0_14 > 1e-9) { replace(0, rw_0_14); replace(0, iw_0_14) }
      if (rw_0_15 > 1e-9) { replace(0, rw_0_15); replace(0, iw_0_15) }
      if (rw_0_16 > 1e-9) { replace(0, rw_0_16); replace(0, iw_0_16) }
      if (rw_0_17 > 1e-9) { replace(0, rw_0_17); replace(0, iw_0_17) }
      if (rw_0_18 > 1e-9) { replace(0, rw_0_18); replace(0, iw_0_18) }
      if (rw_0_19 > 1e-9) { replace(0, rw_0_19); replace(0, iw_0_19) }
      if (rw_0_20 > 1e-9) { replace(0, rw_0_20); replace(0, iw_0_20) }
      if (rw_0_21 > 1e-9) { replace(0, rw_0_21); replace(0, iw_0_21) }
      if (rw_0_22 > 1e-9) { replace(0, rw_0_22); replace(0, iw_0_22) }
      if (rw_0_23 > 1e-9) { replace(0, rw_0_23); replace(0, iw_0_23) }
      if (rw_0_24 > 1e-9) { replace(0, rw_0_24); replace(0, iw_0_24) }
      if (rw_0_25 > 1e-9) { replace(0, rw_0_25); replace(0, iw_0_25) }
      if (rw_0_26 > 1e-9) { replace(0, rw_0_26); replace(0, iw_0_26) }
      if (rw_0_27 > 1e-9) { replace(0, rw_0_27); replace(0, iw_0_27) }
      if (rw_0_28 > 1e-9) { replace(0, rw_0_28); replace(0, iw_0_28) }
      if (rw_0_29 > 1e-9) { replace(0, rw_0_29); replace(0, iw_0_29) }
      if (rw_0_30 > 1e-9) { replace(0, rw_0_30); replace(0, iw_0_30) }
      if (rw_0_31 > 1e-9) { replace(0, rw_0_31); replace(0, iw_0_31) }
      if (rw_1_1 > 1e-9) { replace(0, rw_1_1); replace(0, iw_1_1) }
      if (rw_1_2 > 1e-9) { replace(0, rw_1_2); replace(0, iw_1_2) }
      if (rw_1_3 > 1e-9) { replace(0, rw_1_3); replace(0, iw_1_3) }
      if (rw_1_4 > 1e-9) { replace(0, rw_1_4); replace(0, iw_1_4) }
      if (rw_1_5 > 1e-9) { replace(0, rw_1_5); replace(0, iw_1_5) }
      if (rw_1_6 > 1e-9) { replace(0, rw_1_6); replace(0, iw_1_6) }
      if (rw_1_7 > 1e-9) { replace(0, rw_1_7); replace(0, iw_1_7) }
      if (rw_1_8 > 1e-9) { replace(0, rw_1_8); replace(0, iw_1_8) }
      if (rw_1_9 > 1e-9) { replace(0, rw_1_9); replace(0, iw_1_9) }
      if (rw_1_10 > 1e-9) { replace(0, rw_1_10); replace(0, iw_1_10) }
      if (rw_1_11 > 1e-9) { replace(0, rw_1_11); replace(0, iw_1_11) }
      if (rw_1_12 > 1e-9) { replace(0, rw_1_12); replace(0, iw_1_12) }
      if (rw_1_13 > 1e-9) { replace(0, rw_1_13); replace(0, iw_1_13) }
      if (rw_1_14 > 1e-9) { replace(0, rw_1_14); replace(0, iw_1_14) }
      if (rw_1_15 > 1e-9) { replace(0, rw_1_15); replace(0, iw_1_15) }
      if (rw_1_16 > 1e-9) { replace(0, rw_1_16); replace(0, iw_1_16) }
      if (rw_1_17 > 1e-9) { replace(0, rw_1_17); replace(0, iw_1_17) }
      if (rw_1_18 > 1e-9) { replace(0, rw_1_18); replace(0, iw_1_18) }
      if (rw_1_19 > 1e-9) { replace(0, rw_1_19); replace(0, iw_1_19) }
      if (rw_1_20 > 1e-9) { replace(0, rw_1_20); replace(0, iw_1_20) }
      if (rw_1_21 > 1e-9) { replace(0, rw_1_21); replace(0, iw_1_21) }
      if (rw_1_22 > 1e-9) { replace(0, rw_1_22); replace(0, iw_1_22) }
      if (rw_1_23 > 1e-9) { replace(0, rw_1_23); replace(0, iw_1_23) }
      if (rw_1_24 > 1e-9) { replace(0, rw_1_24); replace(0, iw_1_24) }
      if (rw_1_25 > 1e-9) { replace(0, rw_1_25); replace(0, iw_1_25) }
      if (rw_1_26 > 1e-9) { replace(0, rw_1_26); replace(0, iw_1_26) }
      if (rw_1_27 > 1e-9) { replace(0, rw_1_27); replace(0, iw_1_27) }
      if (rw_1_28 > 1e-9) { replace(0, rw_1_28); replace(0, iw_1_28) }
      if (rw_1_29 > 1e-9) { replace(0, rw_1_29); replace(0, iw_1_29) }
      if (rw_1_30 > 1e-9) { replace(0, rw_1_30); replace(0, iw_1_30) }
      if (rw_1_31 > 1e-9) { replace(0, rw_1_31); replace(0, iw_1_31) }
      if (rw_2_2 > 1e-9) { replace(0, rw_2_2); replace(0, iw_2_2) }
      if (rw_2_3 > 1e-9) { replace(0, rw_2_3); replace(0, iw_2_3) }
      if (rw_2_4 > 1e-9) { replace(0, rw_2_4); replace(0, iw_2_4) }
      if (rw_2_5 > 1e-9) { replace(0, rw_2_5); replace(0, iw_2_5) }
      if (rw_2_6 > 1e-9) { replace(0, rw_2_6); replace(0, iw_2_6) }
      if (rw_2_7 > 1e-9) { replace(0, rw_2_7); replace(0, iw_2_7) }
      if (rw_2_8 > 1e-9) { replace(0, rw_2_8); replace(0, iw_2_8) }
      if (rw_2_9 > 1e-9) { replace(0, rw_2_9); replace(0, iw_2_9) }
      if (rw_2_10 > 1e-9) { replace(0, rw_2_10); replace(0, iw_2_10) }
      if (rw_2_11 > 1e-9) { replace(0, rw_2_11); replace(0, iw_2_11) }
      if (rw_2_12 > 1e-9) { replace(0, rw_2_12); replace(0, iw_2_12) }
      if (rw_2_13 > 1e-9) { replace(0, rw_2_13); replace(0, iw_2_13) }
      if (rw_2_14 > 1e-9) { replace(0, rw_2_14); replace(0, iw_2_14) }
      if (rw_2_15 > 1e-9) { replace(0, rw_2_15); replace(0, iw_2_15) }
      if (rw_2_16 > 1e-9) { replace(0, rw_2_16); replace(0, iw_2_16) }
      if (rw_2_17 > 1e-9) { replace(0, rw_2_17); replace(0, iw_2_17) }
      if (rw_2_18 > 1e-9) { replace(0, rw_2_18); replace(0, iw_2_18) }
      if (rw_2_19 > 1e-9) { replace(0, rw_2_19); replace(0, iw_2_19) }
      if (rw_2_20 > 1e-9) { replace(0, rw_2_20); replace(0, iw_2_20) }
      if (rw_2_21 > 1e-9) { replace(0, rw_2_21); replace(0, iw_2_21) }
      if (rw_2_22 > 1e-9) { replace(0, rw_2_22); replace(0, iw_2_22) }
      if (rw_2_23 > 1e-9) { replace(0, rw_2_23); replace(0, iw_2_23) }
      if (rw_2_24 > 1e-9) { replace(0, rw_2_24); replace(0, iw_2_24) }
      if (rw_2_25 > 1e-9) { replace(0, rw_2_25); replace(0, iw_2_25) }
      if (rw_2_26 > 1e-9) { replace(0, rw_2_26); replace(0, iw_2_26) }
      if (rw_2_27 > 1e-9) { replace(0, rw_2_27); replace(0, iw_2_27) }
      if (rw_2_28 > 1e-9) { replace(0, rw_2_28); replace(0, iw_2_28) }
      if (rw_2_29 > 1e-9) { replace(0, rw_2_29); replace(0, iw_2_29) }
      if (rw_2_30 > 1e-9) { replace(0, rw_2_30); replace(0, iw_2_30) }
      if (rw_2_31 > 1e-9) { replace(0, rw_2_31); replace(0, iw_2_31) }
      if (rw_3_3 > 1e-9) { replace(0, rw_3_3); replace(0, iw_3_3) }
      if (rw_3_4 > 1e-9) { replace(0, rw_3_4); replace(0, iw_3_4) }
      if (rw_3_5 > 1e-9) { replace(0, rw_3_5); replace(0, iw_3_5) }
      if (rw_3_6 > 1e-9) { replace(0, rw_3_6); replace(0, iw_3_6) }
      if (rw_3_7 > 1e-9) { replace(0, rw_3_7); replace(0, iw_3_7) }
      if (rw_3_8 > 1e-9) { replace(0, rw_3_8); replace(0, iw_3_8) }
      if (rw_3_9 > 1e-9) { replace(0, rw_3_9); replace(0, iw_3_9) }
      if (rw_3_10 > 1e-9) { replace(0, rw_3_10); replace(0, iw_3_10) }
      if (rw_3_11 > 1e-9) { replace(0, rw_3_11); replace(0, iw_3_11) }
      if (rw_3_12 > 1e-9) { replace(0, rw_3_12); replace(0, iw_3_12) }
      if (rw_3_13 > 1e-9) { replace(0, rw_3_13); replace(0, iw_3_13) }
      if (rw_3_14 > 1e-9) { replace(0, rw_3_14); replace(0, iw_3_14) }
      if (rw_3_15 > 1e-9) { replace(0, rw_3_15); replace(0, iw_3_15) }
      if (rw_3_16 > 1e-9) { replace(0, rw_3_16); replace(0, iw_3_16) }
      if (rw_3_17 > 1e-9) { replace(0, rw_3_17); replace(0, iw_3_17) }
      if (rw_3_18 > 1e-9) { replace(0, rw_3_18); replace(0, iw_3_18) }
      if (rw_3_19 > 1e-9) { replace(0, rw_3_19); replace(0, iw_3_19) }
      if (rw_3_20 > 1e-9) { replace(0, rw_3_20); replace(0, iw_3_20) }
      if (rw_3_21 > 1e-9) { replace(0, rw_3_21); replace(0, iw_3_21) }
      if (rw_3_22 > 1e-9) { replace(0, rw_3_22); replace(0, iw_3_22) }
      if (rw_3_23 > 1e-9) { replace(0, rw_3_23); replace(0, iw_3_23) }
      if (rw_3_24 > 1e-9) { replace(0, rw_3_24); replace(0, iw_3_24) }
      if (rw_3_25 > 1e-9) { replace(0, rw_3_25); replace(0, iw_3_25) }
      if (rw_3_26 > 1e-9) { replace(0, rw_3_26); replace(0, iw_3_26) }
      if (rw_3_27 > 1e-9) { replace(0, rw_3_27); replace(0, iw_3_27) }
      if (rw_3_28 > 1e-9) { replace(0, rw_3_28); replace(0, iw_3_28) }
      if (rw_3_29 > 1e-9) { replace(0, rw_3_29); replace(0, iw_3_29) }
      if (rw_3_30 > 1e-9) { replace(0, rw_3_30); replace(0, iw_3_30) }
      if (rw_3_31 > 1e-9) { replace(0, rw_3_31); replace(0, iw_3_31) }
      if (rw_4_4 > 1e-9) { replace(0, rw_4_4); replace(0, iw_4_4) }
      if (rw_4_5 > 1e-9) { replace(0, rw_4_5); replace(0, iw_4_5) }
      if (rw_4_6 > 1e-9) { replace(0, rw_4_6); replace(0, iw_4_6) }
      if (rw_4_7 > 1e-9) { replace(0, rw_4_7); replace(0, iw_4_7) }
      if (rw_4_8 > 1e-9) { replace(0, rw_4_8); replace(0, iw_4_8) }
      if (rw_4_9 > 1e-9) { replace(0, rw_4_9); replace(0, iw_4_9) }
      if (rw_4_10 > 1e-9) { replace(0, rw_4_10); replace(0, iw_4_10) }
      if (rw_4_11 > 1e-9) { replace(0, rw_4_11); replace(0, iw_4_11) }
      if (rw_4_12 > 1e-9) { replace(0, rw_4_12); replace(0, iw_4_12) }
      if (rw_4_13 > 1e-9) { replace(0, rw_4_13); replace(0, iw_4_13) }
      if (rw_4_14 > 1e-9) { replace(0, rw_4_14); replace(0, iw_4_14) }
      if (rw_4_15 > 1e-9) { replace(0, rw_4_15); replace(0, iw_4_15) }
      if (rw_4_16 > 1e-9) { replace(0, rw_4_16); replace(0, iw_4_16) }
      if (rw_4_17 > 1e-9) { replace(0, rw_4_17); replace(0, iw_4_17) }
      if (rw_4_18 > 1e-9) { replace(0, rw_4_18); replace(0, iw_4_18) }
      if (rw_4_19 > 1e-9) { replace(0, rw_4_19); replace(0, iw_4_19) }
      if (rw_4_20 > 1e-9) { replace(0, rw_4_20); replace(0, iw_4_20) }
      if (rw_4_21 > 1e-9) { replace(0, rw_4_21); replace(0, iw_4_21) }
      if (rw_4_22 > 1e-9) { replace(0, rw_4_22); replace(0, iw_4_22) }
      if (rw_4_23 > 1e-9) { replace(0, rw_4_23); replace(0, iw_4_23) }
      if (rw_4_24 > 1e-9) { replace(0, rw_4_24); replace(0, iw_4_24) }
      if (rw_4_25 > 1e-9) { replace(0, rw_4_25); replace(0, iw_4_25) }
      if (rw_4_26 > 1e-9) { replace(0, rw_4_26); replace(0, iw_4_26) }
      if (rw_4_27 > 1e-9) { replace(0, rw_4_27); replace(0, iw_4_27) }
      if (rw_4_28 > 1e-9) { replace(0, rw_4_28); replace(0, iw_4_28) }
      if (rw_4_29 > 1e-9) { replace(0, rw_4_29); replace(0, iw_4_29) }
      if (rw_4_30 > 1e-9) { replace(0, rw_4_30); replace(0, iw_4_30) }
      if (rw_4_31 > 1e-9) { replace(0, rw_4_31); replace(0, iw_4_31) }
      if (rw_5_5 > 1e-9) { replace(0, rw_5_5); replace(0, iw_5_5) }
      if (rw_5_6 > 1e-9) { replace(0, rw_5_6); replace(0, iw_5_6) }
      if (rw_5_7 > 1e-9) { replace(0, rw_5_7); replace(0, iw_5_7) }
      if (rw_5_8 > 1e-9) { replace(0, rw_5_8); replace(0, iw_5_8) }
      if (rw_5_9 > 1e-9) { replace(0, rw_5_9); replace(0, iw_5_9) }
      if (rw_5_10 > 1e-9) { replace(0, rw_5_10); replace(0, iw_5_10) }
      if (rw_5_11 > 1e-9) { replace(0, rw_5_11); replace(0, iw_5_11) }
      if (rw_5_12 > 1e-9) { replace(0, rw_5_12); replace(0, iw_5_12) }
      if (rw_5_13 > 1e-9) { replace(0, rw_5_13); replace(0, iw_5_13) }
      if (rw_5_14 > 1e-9) { replace(0, rw_5_14); replace(0, iw_5_14) }
      if (rw_5_15 > 1e-9) { replace(0, rw_5_15); replace(0, iw_5_15) }
      if (rw_5_16 > 1e-9) { replace(0, rw_5_16); replace(0, iw_5_16) }
      if (rw_5_17 > 1e-9) { replace(0, rw_5_17); replace(0, iw_5_17) }
      if (rw_5_18 > 1e-9) { replace(0, rw_5_18); replace(0, iw_5_18) }
      if (rw_5_19 > 1e-9) { replace(0, rw_5_19); replace(0, iw_5_19) }
      if (rw_5_20 > 1e-9) { replace(0, rw_5_20); replace(0, iw_5_20) }
      if (rw_5_21 > 1e-9) { replace(0, rw_5_21); replace(0, iw_5_21) }
      if (rw_5_22 > 1e-9) { replace(0, rw_5_22); replace(0, iw_5_22) }
      if (rw_5_23 > 1e-9) { replace(0, rw_5_23); replace(0, iw_5_23) }
      if (rw_5_24 > 1e-9) { replace(0, rw_5_24); replace(0, iw_5_24) }
      if (rw_5_25 > 1e-9) { replace(0, rw_5_25); replace(0, iw_5_25) }
      if (rw_5_26 > 1e-9) { replace(0, rw_5_26); replace(0, iw_5_26) }
      if (rw_5_27 > 1e-9) { replace(0, rw_5_27); replace(0, iw_5_27) }
      if (rw_5_28 > 1e-9) { replace(0, rw_5_28); replace(0, iw_5_28) }
      if (rw_5_29 > 1e-9) { replace(0, rw_5_29); replace(0, iw_5_29) }
      if (rw_5_30 > 1e-9) { replace(0, rw_5_30); replace(0, iw_5_30) }
      if (rw_5_31 > 1e-9) { replace(0, rw_5_31); replace(0, iw_5_31) }
      if (rw_6_6 > 1e-9) { replace(0, rw_6_6); replace(0, iw_6_6) }
      if (rw_6_7 > 1e-9) { replace(0, rw_6_7); replace(0, iw_6_7) }
      if (rw_6_8 > 1e-9) { replace(0, rw_6_8); replace(0, iw_6_8) }
      if (rw_6_9 > 1e-9) { replace(0, rw_6_9); replace(0, iw_6_9) }
      if (rw_6_10 > 1e-9) { replace(0, rw_6_10); replace(0, iw_6_10) }
      if (rw_6_11 > 1e-9) { replace(0, rw_6_11); replace(0, iw_6_11) }
      if (rw_6_12 > 1e-9) { replace(0, rw_6_12); replace(0, iw_6_12) }
      if (rw_6_13 > 1e-9) { replace(0, rw_6_13); replace(0, iw_6_13) }
      if (rw_6_14 > 1e-9) { replace(0, rw_6_14); replace(0, iw_6_14) }
      if (rw_6_15 > 1e-9) { replace(0, rw_6_15); replace(0, iw_6_15) }
      if (rw_6_16 > 1e-9) { replace(0, rw_6_16); replace(0, iw_6_16) }
      if (rw_6_17 > 1e-9) { replace(0, rw_6_17); replace(0, iw_6_17) }
      if (rw_6_18 > 1e-9) { replace(0, rw_6_18); replace(0, iw_6_18) }
      if (rw_6_19 > 1e-9) { replace(0, rw_6_19); replace(0, iw_6_19) }
      if (rw_6_20 > 1e-9) { replace(0, rw_6_20); replace(0, iw_6_20) }
      if (rw_6_21 > 1e-9) { replace(0, rw_6_21); replace(0, iw_6_21) }
      if (rw_6_22 > 1e-9) { replace(0, rw_6_22); replace(0, iw_6_22) }
      if (rw_6_23 > 1e-9) { replace(0, rw_6_23); replace(0, iw_6_23) }
      if (rw_6_24 > 1e-9) { replace(0, rw_6_24); replace(0, iw_6_24) }
      if (rw_6_25 > 1e-9) { replace(0, rw_6_25); replace(0, iw_6_25) }
      if (rw_6_26 > 1e-9) { replace(0, rw_6_26); replace(0, iw_6_26) }
      if (rw_6_27 > 1e-9) { replace(0, rw_6_27); replace(0, iw_6_27) }
      if (rw_6_28 > 1e-9) { replace(0, rw_6_28); replace(0, iw_6_28) }
      if (rw_6_29 > 1e-9) { replace(0, rw_6_29); replace(0, iw_6_29) }
      if (rw_6_30 > 1e-9) { replace(0, rw_6_30); replace(0, iw_6_30) }
      if (rw_6_31 > 1e-9) { replace(0, rw_6_31); replace(0, iw_6_31) }
      if (rw_7_7 > 1e-9) { replace(0, rw_7_7); replace(0, iw_7_7) }
      if (rw_7_8 > 1e-9) { replace(0, rw_7_8); replace(0, iw_7_8) }
      if (rw_7_9 > 1e-9) { replace(0, rw_7_9); replace(0, iw_7_9) }
      if (rw_7_10 > 1e-9) { replace(0, rw_7_10); replace(0, iw_7_10) }
      if (rw_7_11 > 1e-9) { replace(0, rw_7_11); replace(0, iw_7_11) }
      if (rw_7_12 > 1e-9) { replace(0, rw_7_12); replace(0, iw_7_12) }
      if (rw_7_13 > 1e-9) { replace(0, rw_7_13); replace(0, iw_7_13) }
      if (rw_7_14 > 1e-9) { replace(0, rw_7_14); replace(0, iw_7_14) }
      if (rw_7_15 > 1e-9) { replace(0, rw_7_15); replace(0, iw_7_15) }
      if (rw_7_16 > 1e-9) { replace(0, rw_7_16); replace(0, iw_7_16) }
      if (rw_7_17 > 1e-9) { replace(0, rw_7_17); replace(0, iw_7_17) }
      if (rw_7_18 > 1e-9) { replace(0, rw_7_18); replace(0, iw_7_18) }
      if (rw_7_19 > 1e-9) { replace(0, rw_7_19); replace(0, iw_7_19) }
      if (rw_7_20 > 1e-9) { replace(0, rw_7_20); replace(0, iw_7_20) }
      if (rw_7_21 > 1e-9) { replace(0, rw_7_21); replace(0, iw_7_21) }
      if (rw_7_22 > 1e-9) { replace(0, rw_7_22); replace(0, iw_7_22) }
      if (rw_7_23 > 1e-9) { replace(0, rw_7_23); replace(0, iw_7_23) }
      if (rw_7_24 > 1e-9) { replace(0, rw_7_24); replace(0, iw_7_24) }
      if (rw_7_25 > 1e-9) { replace(0, rw_7_25); replace(0, iw_7_25) }
      if (rw_7_26 > 1e-9) { replace(0, rw_7_26); replace(0, iw_7_26) }
      if (rw_7_27 > 1e-9) { replace(0, rw_7_27); replace(0, iw_7_27) }
      if (rw_7_28 > 1e-9) { replace(0, rw_7_28); replace(0, iw_7_28) }
      if (rw_7_29 > 1e-9) { replace(0, rw_7_29); replace(0, iw_7_29) }
      if (rw_7_30 > 1e-9) { replace(0, rw_7_30); replace(0, iw_7_30) }
      if (rw_7_31 > 1e-9) { replace(0, rw_7_31); replace(0, iw_7_31) }
      if (rw_8_8 > 1e-9) { replace(0, rw_8_8); replace(0, iw_8_8) }
      if (rw_8_9 > 1e-9) { replace(0, rw_8_9); replace(0, iw_8_9) }
      if (rw_8_10 > 1e-9) { replace(0, rw_8_10); replace(0, iw_8_10) }
      if (rw_8_11 > 1e-9) { replace(0, rw_8_11); replace(0, iw_8_11) }
      if (rw_8_12 > 1e-9) { replace(0, rw_8_12); replace(0, iw_8_12) }
      if (rw_8_13 > 1e-9) { replace(0, rw_8_13); replace(0, iw_8_13) }
      if (rw_8_14 > 1e-9) { replace(0, rw_8_14); replace(0, iw_8_14) }
      if (rw_8_15 > 1e-9) { replace(0, rw_8_15); replace(0, iw_8_15) }
      if (rw_8_16 > 1e-9) { replace(0, rw_8_16); replace(0, iw_8_16) }
      if (rw_8_17 > 1e-9) { replace(0, rw_8_17); replace(0, iw_8_17) }
      if (rw_8_18 > 1e-9) { replace(0, rw_8_18); replace(0, iw_8_18) }
      if (rw_8_19 > 1e-9) { replace(0, rw_8_19); replace(0, iw_8_19) }
      if (rw_8_20 > 1e-9) { replace(0, rw_8_20); replace(0, iw_8_20) }
      if (rw_8_21 > 1e-9) { replace(0, rw_8_21); replace(0, iw_8_21) }
      if (rw_8_22 > 1e-9) { replace(0, rw_8_22); replace(0, iw_8_22) }
      if (rw_8_23 > 1e-9) { replace(0, rw_8_23); replace(0, iw_8_23) }
      if (rw_8_24 > 1e-9) { replace(0, rw_8_24); replace(0, iw_8_24) }
      if (rw_8_25 > 1e-9) { replace(0, rw_8_25); replace(0, iw_8_25) }
      if (rw_8_26 > 1e-9) { replace(0, rw_8_26); replace(0, iw_8_26) }
      if (rw_8_27 > 1e-9) { replace(0, rw_8_27); replace(0, iw_8_27) }
      if (rw_8_28 > 1e-9) { replace(0, rw_8_28); replace(0, iw_8_28) }
      if (rw_8_29 > 1e-9) { replace(0, rw_8_29); replace(0, iw_8_29) }
      if (rw_8_30 > 1e-9) { replace(0, rw_8_30); replace(0, iw_8_30) }
      if (rw_8_31 > 1e-9) { replace(0, rw_8_31); replace(0, iw_8_31) }
      if (rw_9_9 > 1e-9) { replace(0, rw_9_9); replace(0, iw_9_9) }
      if (rw_9_10 > 1e-9) { replace(0, rw_9_10); replace(0, iw_9_10) }
      if (rw_9_11 > 1e-9) { replace(0, rw_9_11); replace(0, iw_9_11) }
      if (rw_9_12 > 1e-9) { replace(0, rw_9_12); replace(0, iw_9_12) }
      if (rw_9_13 > 1e-9) { replace(0, rw_9_13); replace(0, iw_9_13) }
      if (rw_9_14 > 1e-9) { replace(0, rw_9_14); replace(0, iw_9_14) }
      if (rw_9_15 > 1e-9) { replace(0, rw_9_15); replace(0, iw_9_15) }
      if (rw_9_16 > 1e-9) { replace(0, rw_9_16); replace(0, iw_9_16) }
      if (rw_9_17 > 1e-9) { replace(0, rw_9_17); replace(0, iw_9_17) }
      if (rw_9_18 > 1e-9) { replace(0, rw_9_18); replace(0, iw_9_18) }
      if (rw_9_19 > 1e-9) { replace(0, rw_9_19); replace(0, iw_9_19) }
      if (rw_9_20 > 1e-9) { replace(0, rw_9_20); replace(0, iw_9_20) }
      if (rw_9_21 > 1e-9) { replace(0, rw_9_21); replace(0, iw_9_21) }
      if (rw_9_22 > 1e-9) { replace(0, rw_9_22); replace(0, iw_9_22) }
      if (rw_9_23 > 1e-9) { replace(0, rw_9_23); replace(0, iw_9_23) }
      if (rw_9_24 > 1e-9) { replace(0, rw_9_24); replace(0, iw_9_24) }
      if (rw_9_25 > 1e-9) { replace(0, rw_9_25); replace(0, iw_9_25) }
      if (rw_9_26 > 1e-9) { replace(0, rw_9_26); replace(0, iw_9_26) }
      if (rw_9_27 > 1e-9) { replace(0, rw_9_27); replace(0, iw_9_27) }
      if (rw_9_28 > 1e-9) { replace(0, rw_9_28); replace(0, iw_9_28) }
      if (rw_9_29 > 1e-9) { replace(0, rw_9_29); replace(0, iw_9_29) }
      if (rw_9_30 > 1e-9) { replace(0, rw_9_30); replace(0, iw_9_30) }
      if (rw_9_31 > 1e-9) { replace(0, rw_9_31); replace(0, iw_9_31) }
      if (rw_10_10 > 1e-9) { replace(0, rw_10_10); replace(0, iw_10_10) }
      if (rw_10_11 > 1e-9) { replace(0, rw_10_11); replace(0, iw_10_11) }
      if (rw_10_12 > 1e-9) { replace(0, rw_10_12); replace(0, iw_10_12) }
      if (rw_10_13 > 1e-9) { replace(0, rw_10_13); replace(0, iw_10_13) }
      if (rw_10_14 > 1e-9) { replace(0, rw_10_14); replace(0, iw_10_14) }
      if (rw_10_15 > 1e-9) { replace(0, rw_10_15); replace(0, iw_10_15) }
      if (rw_10_16 > 1e-9) { replace(0, rw_10_16); replace(0, iw_10_16) }
      if (rw_10_17 > 1e-9) { replace(0, rw_10_17); replace(0, iw_10_17) }
      if (rw_10_18 > 1e-9) { replace(0, rw_10_18); replace(0, iw_10_18) }
      if (rw_10_19 > 1e-9) { replace(0, rw_10_19); replace(0, iw_10_19) }
      if (rw_10_20 > 1e-9) { replace(0, rw_10_20); replace(0, iw_10_20) }
      if (rw_10_21 > 1e-9) { replace(0, rw_10_21); replace(0, iw_10_21) }
      if (rw_10_22 > 1e-9) { replace(0, rw_10_22); replace(0, iw_10_22) }
      if (rw_10_23 > 1e-9) { replace(0, rw_10_23); replace(0, iw_10_23) }
      if (rw_10_24 > 1e-9) { replace(0, rw_10_24); replace(0, iw_10_24) }
      if (rw_10_25 > 1e-9) { replace(0, rw_10_25); replace(0, iw_10_25) }
      if (rw_10_26 > 1e-9) { replace(0, rw_10_26); replace(0, iw_10_26) }
      if (rw_10_27 > 1e-9) { replace(0, rw_10_27); replace(0, iw_10_27) }
      if (rw_10_28 > 1e-9) { replace(0, rw_10_28); replace(0, iw_10_28) }
      if (rw_10_29 > 1e-9) { replace(0, rw_10_29); replace(0, iw_10_29) }
      if (rw_10_30 > 1e-9) { replace(0, rw_10_30); replace(0, iw_10_30) }
      if (rw_10_31 > 1e-9) { replace(0, rw_10_31); replace(0, iw_10_31) }
      if (rw_11_11 > 1e-9) { replace(0, rw_11_11); replace(0, iw_11_11) }
      if (rw_11_12 > 1e-9) { replace(0, rw_11_12); replace(0, iw_11_12) }
      if (rw_11_13 > 1e-9) { replace(0, rw_11_13); replace(0, iw_11_13) }
      if (rw_11_14 > 1e-9) { replace(0, rw_11_14); replace(0, iw_11_14) }
      if (rw_11_15 > 1e-9) { replace(0, rw_11_15); replace(0, iw_11_15) }
      if (rw_11_16 > 1e-9) { replace(0, rw_11_16); replace(0, iw_11_16) }
      if (rw_11_17 > 1e-9) { replace(0, rw_11_17); replace(0, iw_11_17) }
      if (rw_11_18 > 1e-9) { replace(0, rw_11_18); replace(0, iw_11_18) }
      if (rw_11_19 > 1e-9) { replace(0, rw_11_19); replace(0, iw_11_19) }
      if (rw_11_20 > 1e-9) { replace(0, rw_11_20); replace(0, iw_11_20) }
      if (rw_11_21 > 1e-9) { replace(0, rw_11_21); replace(0, iw_11_21) }
      if (rw_11_22 > 1e-9) { replace(0, rw_11_22); replace(0, iw_11_22) }
      if (rw_11_23 > 1e-9) { replace(0, rw_11_23); replace(0, iw_11_23) }
      if (rw_11_24 > 1e-9) { replace(0, rw_11_24); replace(0, iw_11_24) }
      if (rw_11_25 > 1e-9) { replace(0, rw_11_25); replace(0, iw_11_25) }
      if (rw_11_26 > 1e-9) { replace(0, rw_11_26); replace(0, iw_11_26) }
      if (rw_11_27 > 1e-9) { replace(0, rw_11_27); replace(0, iw_11_27) }
      if (rw_11_28 > 1e-9) { replace(0, rw_11_28); replace(0, iw_11_28) }
      if (rw_11_29 > 1e-9) { replace(0, rw_11_29); replace(0, iw_11_29) }
      if (rw_11_30 > 1e-9) { replace(0, rw_11_30); replace(0, iw_11_30) }
      if (rw_11_31 > 1e-9) { replace(0, rw_11_31); replace(0, iw_11_31) }
      if (rw_12_12 > 1e-9) { replace(0, rw_12_12); replace(0, iw_12_12) }
      if (rw_12_13 > 1e-9) { replace(0, rw_12_13); replace(0, iw_12_13) }
      if (rw_12_14 > 1e-9) { replace(0, rw_12_14); replace(0, iw_12_14) }
      if (rw_12_15 > 1e-9) { replace(0, rw_12_15); replace(0, iw_12_15) }
      if (rw_12_16 > 1e-9) { replace(0, rw_12_16); replace(0, iw_12_16) }
      if (rw_12_17 > 1e-9) { replace(0, rw_12_17); replace(0, iw_12_17) }
      if (rw_12_18 > 1e-9) { replace(0, rw_12_18); replace(0, iw_12_18) }
      if (rw_12_19 > 1e-9) { replace(0, rw_12_19); replace(0, iw_12_19) }
      if (rw_12_20 > 1e-9) { replace(0, rw_12_20); replace(0, iw_12_20) }
      if (rw_12_21 > 1e-9) { replace(0, rw_12_21); replace(0, iw_12_21) }
      if (rw_12_22 > 1e-9) { replace(0, rw_12_22); replace(0, iw_12_22) }
      if (rw_12_23 > 1e-9) { replace(0, rw_12_23); replace(0, iw_12_23) }
      if (rw_12_24 > 1e-9) { replace(0, rw_12_24); replace(0, iw_12_24) }
      if (rw_12_25 > 1e-9) { replace(0, rw_12_25); replace(0, iw_12_25) }
      if (rw_12_26 > 1e-9) { replace(0, rw_12_26); replace(0, iw_12_26) }
      if (rw_12_27 > 1e-9) { replace(0, rw_12_27); replace(0, iw_12_27) }
      if (rw_12_28 > 1e-9) { replace(0, rw_12_28); replace(0, iw_12_28) }
      if (rw_12_29 > 1e-9) { replace(0, rw_12_29); replace(0, iw_12_29) }
      if (rw_12_30 > 1e-9) { replace(0, rw_12_30); replace(0, iw_12_30) }
      if (rw_12_31 > 1e-9) { replace(0, rw_12_31); replace(0, iw_12_31) }
      if (rw_13_13 > 1e-9) { replace(0, rw_13_13); replace(0, iw_13_13) }
      if (rw_13_14 > 1e-9) { replace(0, rw_13_14); replace(0, iw_13_14) }
      if (rw_13_15 > 1e-9) { replace(0, rw_13_15); replace(0, iw_13_15) }
      if (rw_13_16 > 1e-9) { replace(0, rw_13_16); replace(0, iw_13_16) }
      if (rw_13_17 > 1e-9) { replace(0, rw_13_17); replace(0, iw_13_17) }
      if (rw_13_18 > 1e-9) { replace(0, rw_13_18); replace(0, iw_13_18) }
      if (rw_13_19 > 1e-9) { replace(0, rw_13_19); replace(0, iw_13_19) }
      if (rw_13_20 > 1e-9) { replace(0, rw_13_20); replace(0, iw_13_20) }
      if (rw_13_21 > 1e-9) { replace(0, rw_13_21); replace(0, iw_13_21) }
      if (rw_13_22 > 1e-9) { replace(0, rw_13_22); replace(0, iw_13_22) }
      if (rw_13_23 > 1e-9) { replace(0, rw_13_23); replace(0, iw_13_23) }
      if (rw_13_24 > 1e-9) { replace(0, rw_13_24); replace(0, iw_13_24) }
      if (rw_13_25 > 1e-9) { replace(0, rw_13_25); replace(0, iw_13_25) }
      if (rw_13_26 > 1e-9) { replace(0, rw_13_26); replace(0, iw_13_26) }
      if (rw_13_27 > 1e-9) { replace(0, rw_13_27); replace(0, iw_13_27) }
      if (rw_13_28 > 1e-9) { replace(0, rw_13_28); replace(0, iw_13_28) }
      if (rw_13_29 > 1e-9) { replace(0, rw_13_29); replace(0, iw_13_29) }
      if (rw_13_30 > 1e-9) { replace(0, rw_13_30); replace(0, iw_13_30) }
      if (rw_13_31 > 1e-9) { replace(0, rw_13_31); replace(0, iw_13_31) }
      if (rw_14_14 > 1e-9) { replace(0, rw_14_14); replace(0, iw_14_14) }
      if (rw_14_15 > 1e-9) { replace(0, rw_14_15); replace(0, iw_14_15) }
      if (rw_14_16 > 1e-9) { replace(0, rw_14_16); replace(0, iw_14_16) }
      if (rw_14_17 > 1e-9) { replace(0, rw_14_17); replace(0, iw_14_17) }
      if (rw_14_18 > 1e-9) { replace(0, rw_14_18); replace(0, iw_14_18) }
      if (rw_14_19 > 1e-9) { replace(0, rw_14_19); replace(0, iw_14_19) }
      if (rw_14_20 > 1e-9) { replace(0, rw_14_20); replace(0, iw_14_20) }
      if (rw_14_21 > 1e-9) { replace(0, rw_14_21); replace(0, iw_14_21) }
      if (rw_14_22 > 1e-9) { replace(0, rw_14_22); replace(0, iw_14_22) }
      if (rw_14_23 > 1e-9) { replace(0, rw_14_23); replace(0, iw_14_23) }
      if (rw_14_24 > 1e-9) { replace(0, rw_14_24); replace(0, iw_14_24) }
      if (rw_14_25 > 1e-9) { replace(0, rw_14_25); replace(0, iw_14_25) }
      if (rw_14_26 > 1e-9) { replace(0, rw_14_26); replace(0, iw_14_26) }
      if (rw_14_27 > 1e-9) { replace(0, rw_14_27); replace(0, iw_14_27) }
      if (rw_14_28 > 1e-9) { replace(0, rw_14_28); replace(0, iw_14_28) }
      if (rw_14_29 > 1e-9) { replace(0, rw_14_29); replace(0, iw_14_29) }
      if (rw_14_30 > 1e-9) { replace(0, rw_14_30); replace(0, iw_14_30) }
      if (rw_14_31 > 1e-9) { replace(0, rw_14_31); replace(0, iw_14_31) }
      if (rw_15_15 > 1e-9) { replace(0, rw_15_15); replace(0, iw_15_15) }
      if (rw_15_16 > 1e-9) { replace(0, rw_15_16); replace(0, iw_15_16) }
      if (rw_15_17 > 1e-9) { replace(0, rw_15_17); replace(0, iw_15_17) }
      if (rw_15_18 > 1e-9) { replace(0, rw_15_18); replace(0, iw_15_18) }
      if (rw_15_19 > 1e-9) { replace(0, rw_15_19); replace(0, iw_15_19) }
      if (rw_15_20 > 1e-9) { replace(0, rw_15_20); replace(0, iw_15_20) }
      if (rw_15_21 > 1e-9) { replace(0, rw_15_21); replace(0, iw_15_21) }
      if (rw_15_22 > 1e-9) { replace(0, rw_15_22); replace(0, iw_15_22) }
      if (rw_15_23 > 1e-9) { replace(0, rw_15_23); replace(0, iw_15_23) }
      if (rw_15_24 > 1e-9) { replace(0, rw_15_24); replace(0, iw_15_24) }
      if (rw_15_25 > 1e-9) { replace(0, rw_15_25); replace(0, iw_15_25) }
      if (rw_15_26 > 1e-9) { replace(0, rw_15_26); replace(0, iw_15_26) }
      if (rw_15_27 > 1e-9) { replace(0, rw_15_27); replace(0, iw_15_27) }
      if (rw_15_28 > 1e-9) { replace(0, rw_15_28); replace(0, iw_15_28) }
      if (rw_15_29 > 1e-9) { replace(0, rw_15_29); replace(0, iw_15_29) }
      if (rw_15_30 > 1e-9) { replace(0, rw_15_30); replace(0, iw_15_30) }
      if (rw_15_31 > 1e-9) { replace(0, rw_15_31); replace(0, iw_15_31) }
      if (rw_16_16 > 1e-9) { replace(0, rw_16_16); replace(0, iw_16_16) }
      if (rw_16_17 > 1e-9) { replace(0, rw_16_17); replace(0, iw_16_17) }
      if (rw_16_18 > 1e-9) { replace(0, rw_16_18); replace(0, iw_16_18) }
      if (rw_16_19 > 1e-9) { replace(0, rw_16_19); replace(0, iw_16_19) }
      if (rw_16_20 > 1e-9) { replace(0, rw_16_20); replace(0, iw_16_20) }
      if (rw_16_21 > 1e-9) { replace(0, rw_16_21); replace(0, iw_16_21) }
      if (rw_16_22 > 1e-9) { replace(0, rw_16_22); replace(0, iw_16_22) }
      if (rw_16_23 > 1e-9) { replace(0, rw_16_23); replace(0, iw_16_23) }
      if (rw_16_24 > 1e-9) { replace(0, rw_16_24); replace(0, iw_16_24) }
      if (rw_16_25 > 1e-9) { replace(0, rw_16_25); replace(0, iw_16_25) }
      if (rw_16_26 > 1e-9) { replace(0, rw_16_26); replace(0, iw_16_26) }
      if (rw_16_27 > 1e-9) { replace(0, rw_16_27); replace(0, iw_16_27) }
      if (rw_16_28 > 1e-9) { replace(0, rw_16_28); replace(0, iw_16_28) }
      if (rw_16_29 > 1e-9) { replace(0, rw_16_29); replace(0, iw_16_29) }
      if (rw_16_30 > 1e-9) { replace(0, rw_16_30); replace(0, iw_16_30) }
      if (rw_16_31 > 1e-9) { replace(0, rw_16_31); replace(0, iw_16_31) }
      if (rw_17_17 > 1e-9) { replace(0, rw_17_17); replace(0, iw_17_17) }
      if (rw_17_18 > 1e-9) { replace(0, rw_17_18); replace(0, iw_17_18) }
      if (rw_17_19 > 1e-9) { replace(0, rw_17_19); replace(0, iw_17_19) }
      if (rw_17_20 > 1e-9) { replace(0, rw_17_20); replace(0, iw_17_20) }
      if (rw_17_21 > 1e-9) { replace(0, rw_17_21); replace(0, iw_17_21) }
      if (rw_17_22 > 1e-9) { replace(0, rw_17_22); replace(0, iw_17_22) }
      if (rw_17_23 > 1e-9) { replace(0, rw_17_23); replace(0, iw_17_23) }
      if (rw_17_24 > 1e-9) { replace(0, rw_17_24); replace(0, iw_17_24) }
      if (rw_17_25 > 1e-9) { replace(0, rw_17_25); replace(0, iw_17_25) }
      if (rw_17_26 > 1e-9) { replace(0, rw_17_26); replace(0, iw_17_26) }
      if (rw_17_27 > 1e-9) { replace(0, rw_17_27); replace(0, iw_17_27) }
      if (rw_17_28 > 1e-9) { replace(0, rw_17_28); replace(0, iw_17_28) }
      if (rw_17_29 > 1e-9) { replace(0, rw_17_29); replace(0, iw_17_29) }
      if (rw_17_30 > 1e-9) { replace(0, rw_17_30); replace(0, iw_17_30) }
      if (rw_17_31 > 1e-9) { replace(0, rw_17_31); replace(0, iw_17_31) }
      if (rw_18_18 > 1e-9) { replace(0, rw_18_18); replace(0, iw_18_18) }
      if (rw_18_19 > 1e-9) { replace(0, rw_18_19); replace(0, iw_18_19) }
      if (rw_18_20 > 1e-9) { replace(0, rw_18_20); replace(0, iw_18_20) }
      if (rw_18_21 > 1e-9) { replace(0, rw_18_21); replace(0, iw_18_21) }
      if (rw_18_22 > 1e-9) { replace(0, rw_18_22); replace(0, iw_18_22) }
      if (rw_18_23 > 1e-9) { replace(0, rw_18_23); replace(0, iw_18_23) }
      if (rw_18_24 > 1e-9) { replace(0, rw_18_24); replace(0, iw_18_24) }
      if (rw_18_25 > 1e-9) { replace(0, rw_18_25); replace(0, iw_18_25) }
      if (rw_18_26 > 1e-9) { replace(0, rw_18_26); replace(0, iw_18_26) }
      if (rw_18_27 > 1e-9) { replace(0, rw_18_27); replace(0, iw_18_27) }
      if (rw_18_28 > 1e-9) { replace(0, rw_18_28); replace(0, iw_18_28) }
      if (rw_18_29 > 1e-9) { replace(0, rw_18_29); replace(0, iw_18_29) }
      if (rw_18_30 > 1e-9) { replace(0, rw_18_30); replace(0, iw_18_30) }
      if (rw_18_31 > 1e-9) { replace(0, rw_18_31); replace(0, iw_18_31) }
      if (rw_19_19 > 1e-9) { replace(0, rw_19_19); replace(0, iw_19_19) }
      if (rw_19_20 > 1e-9) { replace(0, rw_19_20); replace(0, iw_19_20) }
      if (rw_19_21 > 1e-9) { replace(0, rw_19_21); replace(0, iw_19_21) }
      if (rw_19_22 > 1e-9) { replace(0, rw_19_22); replace(0, iw_19_22) }
      if (rw_19_23 > 1e-9) { replace(0, rw_19_23); replace(0, iw_19_23) }
      if (rw_19_24 > 1e-9) { replace(0, rw_19_24); replace(0, iw_19_24) }
      if (rw_19_25 > 1e-9) { replace(0, rw_19_25); replace(0, iw_19_25) }
      if (rw_19_26 > 1e-9) { replace(0, rw_19_26); replace(0, iw_19_26) }
      if (rw_19_27 > 1e-9) { replace(0, rw_19_27); replace(0, iw_19_27) }
      if (rw_19_28 > 1e-9) { replace(0, rw_19_28); replace(0, iw_19_28) }
      if (rw_19_29 > 1e-9) { replace(0, rw_19_29); replace(0, iw_19_29) }
      if (rw_19_30 > 1e-9) { replace(0, rw_19_30); replace(0, iw_19_30) }
      if (rw_19_31 > 1e-9) { replace(0, rw_19_31); replace(0, iw_19_31) }
      if (rw_20_20 > 1e-9) { replace(0, rw_20_20); replace(0, iw_20_20) }
      if (rw_20_21 > 1e-9) { replace(0, rw_20_21); replace(0, iw_20_21) }
      if (rw_20_22 > 1e-9) { replace(0, rw_20_22); replace(0, iw_20_22) }
      if (rw_20_23 > 1e-9) { replace(0, rw_20_23); replace(0, iw_20_23) }
      if (rw_20_24 > 1e-9) { replace(0, rw_20_24); replace(0, iw_20_24) }
      if (rw_20_25 > 1e-9) { replace(0, rw_20_25); replace(0, iw_20_25) }
      if (rw_20_26 > 1e-9) { replace(0, rw_20_26); replace(0, iw_20_26) }
      if (rw_20_27 > 1e-9) { replace(0, rw_20_27); replace(0, iw_20_27) }
      if (rw_20_28 > 1e-9) { replace(0, rw_20_28); replace(0, iw_20_28) }
      if (rw_20_29 > 1e-9) { replace(0, rw_20_29); replace(0, iw_20_29) }
      if (rw_20_30 > 1e-9) { replace(0, rw_20_30); replace(0, iw_20_30) }
      if (rw_20_31 > 1e-9) { replace(0, rw_20_31); replace(0, iw_20_31) }
      if (rw_21_21 > 1e-9) { replace(0, rw_21_21); replace(0, iw_21_21) }
      if (rw_21_22 > 1e-9) { replace(0, rw_21_22); replace(0, iw_21_22) }
      if (rw_21_23 > 1e-9) { replace(0, rw_21_23); replace(0, iw_21_23) }
      if (rw_21_24 > 1e-9) { replace(0, rw_21_24); replace(0, iw_21_24) }
      if (rw_21_25 > 1e-9) { replace(0, rw_21_25); replace(0, iw_21_25) }
      if (rw_21_26 > 1e-9) { replace(0, rw_21_26); replace(0, iw_21_26) }
      if (rw_21_27 > 1e-9) { replace(0, rw_21_27); replace(0, iw_21_27) }
      if (rw_21_28 > 1e-9) { replace(0, rw_21_28); replace(0, iw_21_28) }
      if (rw_21_29 > 1e-9) { replace(0, rw_21_29); replace(0, iw_21_29) }
      if (rw_21_30 > 1e-9) { replace(0, rw_21_30); replace(0, iw_21_30) }
      if (rw_21_31 > 1e-9) { replace(0, rw_21_31); replace(0, iw_21_31) }
      if (rw_22_22 > 1e-9) { replace(0, rw_22_22); replace(0, iw_22_22) }
      if (rw_22_23 > 1e-9) { replace(0, rw_22_23); replace(0, iw_22_23) }
      if (rw_22_24 > 1e-9) { replace(0, rw_22_24); replace(0, iw_22_24) }
      if (rw_22_25 > 1e-9) { replace(0, rw_22_25); replace(0, iw_22_25) }
      if (rw_22_26 > 1e-9) { replace(0, rw_22_26); replace(0, iw_22_26) }
      if (rw_22_27 > 1e-9) { replace(0, rw_22_27); replace(0, iw_22_27) }
      if (rw_22_28 > 1e-9) { replace(0, rw_22_28); replace(0, iw_22_28) }
      if (rw_22_29 > 1e-9) { replace(0, rw_22_29); replace(0, iw_22_29) }
      if (rw_22_30 > 1e-9) { replace(0, rw_22_30); replace(0, iw_22_30) }
      if (rw_22_31 > 1e-9) { replace(0, rw_22_31); replace(0, iw_22_31) }
      if (rw_23_23 > 1e-9) { replace(0, rw_23_23); replace(0, iw_23_23) }
      if (rw_23_24 > 1e-9) { replace(0, rw_23_24); replace(0, iw_23_24) }
      if (rw_23_25 > 1e-9) { replace(0, rw_23_25); replace(0, iw_23_25) }
      if (rw_23_26 > 1e-9) { replace(0, rw_23_26); replace(0, iw_23_26) }
      if (rw_23_27 > 1e-9) { replace(0, rw_23_27); replace(0, iw_23_27) }
      if (rw_23_28 > 1e-9) { replace(0, rw_23_28); replace(0, iw_23_28) }
      if (rw_23_29 > 1e-9) { replace(0, rw_23_29); replace(0, iw_23_29) }
      if (rw_23_30 > 1e-9) { replace(0, rw_23_30); replace(0, iw_23_30) }
      if (rw_23_31 > 1e-9) { replace(0, rw_23_31); replace(0, iw_23_31) }
      if (rw_24_24 > 1e-9) { replace(0, rw_24_24); replace(0, iw_24_24) }
      if (rw_24_25 > 1e-9) { replace(0, rw_24_25); replace(0, iw_24_25) }
      if (rw_24_26 > 1e-9) { replace(0, rw_24_26); replace(0, iw_24_26) }
      if (rw_24_27 > 1e-9) { replace(0, rw_24_27); replace(0, iw_24_27) }
      if (rw_24_28 > 1e-9) { replace(0, rw_24_28); replace(0, iw_24_28) }
      if (rw_24_29 > 1e-9) { replace(0, rw_24_29); replace(0, iw_24_29) }
      if (rw_24_30 > 1e-9) { replace(0, rw_24_30); replace(0, iw_24_30) }
      if (rw_24_31 > 1e-9) { replace(0, rw_24_31); replace(0, iw_24_31) }
      if (rw_25_25 > 1e-9) { replace(0, rw_25_25); replace(0, iw_25_25) }
      if (rw_25_26 > 1e-9) { replace(0, rw_25_26); replace(0, iw_25_26) }
      if (rw_25_27 > 1e-9) { replace(0, rw_25_27); replace(0, iw_25_27) }
      if (rw_25_28 > 1e-9) { replace(0, rw_25_28); replace(0, iw_25_28) }
      if (rw_25_29 > 1e-9) { replace(0, rw_25_29); replace(0, iw_25_29) }
      if (rw_25_30 > 1e-9) { replace(0, rw_25_30); replace(0, iw_25_30) }
      if (rw_25_31 > 1e-9) { replace(0, rw_25_31); replace(0, iw_25_31) }
      if (rw_26_26 > 1e-9) { replace(0, rw_26_26); replace(0, iw_26_26) }
      if (rw_26_27 > 1e-9) { replace(0, rw_26_27); replace(0, iw_26_27) }
      if (rw_26_28 > 1e-9) { replace(0, rw_26_28); replace(0, iw_26_28) }
      if (rw_26_29 > 1e-9) { replace(0, rw_26_29); replace(0, iw_26_29) }
      if (rw_26_30 > 1e-9) { replace(0, rw_26_30); replace(0, iw_26_30) }
      if (rw_26_31 > 1e-9) { replace(0, rw_26_31); replace(0, iw_26_31) }
      if (rw_27_27 > 1e-9) { replace(0, rw_27_27); replace(0, iw_27_27) }
      if (rw_27_28 > 1e-9) { replace(0, rw_27_28); replace(0, iw_27_28) }
      if (rw_27_29 > 1e-9) { replace(0, rw_27_29); replace(0, iw_27_29) }
      if (rw_27_30 > 1e-9) { replace(0, rw_27_30); replace(0, iw_27_30) }
      if (rw_27_31 > 1e-9) { replace(0, rw_27_31); replace(0, iw_27_31) }
      if (rw_28_28 > 1e-9) { replace(0, rw_28_28); replace(0, iw_28_28) }
      if (rw_28_29 > 1e-9) { replace(0, rw_28_29); replace(0, iw_28_29) }
      if (rw_28_30 > 1e-9) { replace(0, rw_28_30); replace(0, iw_28_30) }
      if (rw_28_31 > 1e-9) { replace(0, rw_28_31); replace(0, iw_28_31) }
      if (rw_29_29 > 1e-9) { replace(0, rw_29_29); replace(0, iw_29_29) }
      if (rw_29_30 > 1e-9) { replace(0, rw_29_30); replace(0, iw_29_30) }
      if (rw_29_31 > 1e-9) { replace(0, rw_29_31); replace(0, iw_29_31) }
      if (rw_30_30 > 1e-9) { replace(0, rw_30_30); replace(0, iw_30_30) }
      if (rw_30_31 > 1e-9) { replace(0, rw_30_31); replace(0, iw_30_31) }
      if (rw_31_31 > 1e-9) { replace(0, rw_31_31); replace(0, iw_31_31) }
    }

    # ---- emergence latches (singly): emerge when exp(-R_i) <= r_i*(tau - I_i) ----
    if (rw_0 > -0.5 && exp(-rw_0) <= (kinfect * target * g_0) * (tau - iw_0)) { replace(-1, rw_0); replace(ic_emerge, ti_0) }
    if (rw_1 > -0.5 && exp(-rw_1) <= (kinfect * target * g_1) * (tau - iw_1)) { replace(-1, rw_1); replace(ic_emerge, ti_1) }
    if (rw_2 > -0.5 && exp(-rw_2) <= (kinfect * target * g_2) * (tau - iw_2)) { replace(-1, rw_2); replace(ic_emerge, ti_2) }
    if (rw_3 > -0.5 && exp(-rw_3) <= (kinfect * target * g_3) * (tau - iw_3)) { replace(-1, rw_3); replace(ic_emerge, ti_3) }
    if (rw_4 > -0.5 && exp(-rw_4) <= (kinfect * target * g_4) * (tau - iw_4)) { replace(-1, rw_4); replace(ic_emerge, ti_4) }
    if (rw_5 > -0.5 && exp(-rw_5) <= (kinfect * target * g_5) * (tau - iw_5)) { replace(-1, rw_5); replace(ic_emerge, ti_5) }
    if (rw_6 > -0.5 && exp(-rw_6) <= (kinfect * target * g_6) * (tau - iw_6)) { replace(-1, rw_6); replace(ic_emerge, ti_6) }
    if (rw_7 > -0.5 && exp(-rw_7) <= (kinfect * target * g_7) * (tau - iw_7)) { replace(-1, rw_7); replace(ic_emerge, ti_7) }
    if (rw_8 > -0.5 && exp(-rw_8) <= (kinfect * target * g_8) * (tau - iw_8)) { replace(-1, rw_8); replace(ic_emerge, ti_8) }
    if (rw_9 > -0.5 && exp(-rw_9) <= (kinfect * target * g_9) * (tau - iw_9)) { replace(-1, rw_9); replace(ic_emerge, ti_9) }
    if (rw_10 > -0.5 && exp(-rw_10) <= (kinfect * target * g_10) * (tau - iw_10)) { replace(-1, rw_10); replace(ic_emerge, ti_10) }
    if (rw_11 > -0.5 && exp(-rw_11) <= (kinfect * target * g_11) * (tau - iw_11)) { replace(-1, rw_11); replace(ic_emerge, ti_11) }
    if (rw_12 > -0.5 && exp(-rw_12) <= (kinfect * target * g_12) * (tau - iw_12)) { replace(-1, rw_12); replace(ic_emerge, ti_12) }
    if (rw_13 > -0.5 && exp(-rw_13) <= (kinfect * target * g_13) * (tau - iw_13)) { replace(-1, rw_13); replace(ic_emerge, ti_13) }
    if (rw_14 > -0.5 && exp(-rw_14) <= (kinfect * target * g_14) * (tau - iw_14)) { replace(-1, rw_14); replace(ic_emerge, ti_14) }
    if (rw_15 > -0.5 && exp(-rw_15) <= (kinfect * target * g_15) * (tau - iw_15)) { replace(-1, rw_15); replace(ic_emerge, ti_15) }
    if (rw_16 > -0.5 && exp(-rw_16) <= (kinfect * target * g_16) * (tau - iw_16)) { replace(-1, rw_16); replace(ic_emerge, ti_16) }
    if (rw_17 > -0.5 && exp(-rw_17) <= (kinfect * target * g_17) * (tau - iw_17)) { replace(-1, rw_17); replace(ic_emerge, ti_17) }
    if (rw_18 > -0.5 && exp(-rw_18) <= (kinfect * target * g_18) * (tau - iw_18)) { replace(-1, rw_18); replace(ic_emerge, ti_18) }
    if (rw_19 > -0.5 && exp(-rw_19) <= (kinfect * target * g_19) * (tau - iw_19)) { replace(-1, rw_19); replace(ic_emerge, ti_19) }
    if (rw_20 > -0.5 && exp(-rw_20) <= (kinfect * target * g_20) * (tau - iw_20)) { replace(-1, rw_20); replace(ic_emerge, ti_20) }
    if (rw_21 > -0.5 && exp(-rw_21) <= (kinfect * target * g_21) * (tau - iw_21)) { replace(-1, rw_21); replace(ic_emerge, ti_21) }
    if (rw_22 > -0.5 && exp(-rw_22) <= (kinfect * target * g_22) * (tau - iw_22)) { replace(-1, rw_22); replace(ic_emerge, ti_22) }
    if (rw_23 > -0.5 && exp(-rw_23) <= (kinfect * target * g_23) * (tau - iw_23)) { replace(-1, rw_23); replace(ic_emerge, ti_23) }
    if (rw_24 > -0.5 && exp(-rw_24) <= (kinfect * target * g_24) * (tau - iw_24)) { replace(-1, rw_24); replace(ic_emerge, ti_24) }
    if (rw_25 > -0.5 && exp(-rw_25) <= (kinfect * target * g_25) * (tau - iw_25)) { replace(-1, rw_25); replace(ic_emerge, ti_25) }
    if (rw_26 > -0.5 && exp(-rw_26) <= (kinfect * target * g_26) * (tau - iw_26)) { replace(-1, rw_26); replace(ic_emerge, ti_26) }
    if (rw_27 > -0.5 && exp(-rw_27) <= (kinfect * target * g_27) * (tau - iw_27)) { replace(-1, rw_27); replace(ic_emerge, ti_27) }
    if (rw_28 > -0.5 && exp(-rw_28) <= (kinfect * target * g_28) * (tau - iw_28)) { replace(-1, rw_28); replace(ic_emerge, ti_28) }
    if (rw_29 > -0.5 && exp(-rw_29) <= (kinfect * target * g_29) * (tau - iw_29)) { replace(-1, rw_29); replace(ic_emerge, ti_29) }
    if (rw_30 > -0.5 && exp(-rw_30) <= (kinfect * target * g_30) * (tau - iw_30)) { replace(-1, rw_30); replace(ic_emerge, ti_30) }
    if (rw_31 > -0.5 && exp(-rw_31) <= (kinfect * target * g_31) * (tau - iw_31)) { replace(-1, rw_31); replace(ic_emerge, ti_31) }

    # ---- emergence latches (doubly) ----
    if (rw_0_0 > -0.5 && exp(-rw_0_0) <= (kinfect_super * ti_0 * g_0) * (tau - iw_0_0)) { replace(-1, rw_0_0); replace(ic_emerge, tij_0_0) }
    if (rw_0_1 > -0.5 && exp(-rw_0_1) <= (kinfect_super * (ti_0 * g_1 + ti_1 * g_0)) * (tau - iw_0_1)) { replace(-1, rw_0_1); replace(ic_emerge, tij_0_1) }
    if (rw_0_2 > -0.5 && exp(-rw_0_2) <= (kinfect_super * (ti_0 * g_2 + ti_2 * g_0)) * (tau - iw_0_2)) { replace(-1, rw_0_2); replace(ic_emerge, tij_0_2) }
    if (rw_0_3 > -0.5 && exp(-rw_0_3) <= (kinfect_super * (ti_0 * g_3 + ti_3 * g_0)) * (tau - iw_0_3)) { replace(-1, rw_0_3); replace(ic_emerge, tij_0_3) }
    if (rw_0_4 > -0.5 && exp(-rw_0_4) <= (kinfect_super * (ti_0 * g_4 + ti_4 * g_0)) * (tau - iw_0_4)) { replace(-1, rw_0_4); replace(ic_emerge, tij_0_4) }
    if (rw_0_5 > -0.5 && exp(-rw_0_5) <= (kinfect_super * (ti_0 * g_5 + ti_5 * g_0)) * (tau - iw_0_5)) { replace(-1, rw_0_5); replace(ic_emerge, tij_0_5) }
    if (rw_0_6 > -0.5 && exp(-rw_0_6) <= (kinfect_super * (ti_0 * g_6 + ti_6 * g_0)) * (tau - iw_0_6)) { replace(-1, rw_0_6); replace(ic_emerge, tij_0_6) }
    if (rw_0_7 > -0.5 && exp(-rw_0_7) <= (kinfect_super * (ti_0 * g_7 + ti_7 * g_0)) * (tau - iw_0_7)) { replace(-1, rw_0_7); replace(ic_emerge, tij_0_7) }
    if (rw_0_8 > -0.5 && exp(-rw_0_8) <= (kinfect_super * (ti_0 * g_8 + ti_8 * g_0)) * (tau - iw_0_8)) { replace(-1, rw_0_8); replace(ic_emerge, tij_0_8) }
    if (rw_0_9 > -0.5 && exp(-rw_0_9) <= (kinfect_super * (ti_0 * g_9 + ti_9 * g_0)) * (tau - iw_0_9)) { replace(-1, rw_0_9); replace(ic_emerge, tij_0_9) }
    if (rw_0_10 > -0.5 && exp(-rw_0_10) <= (kinfect_super * (ti_0 * g_10 + ti_10 * g_0)) * (tau - iw_0_10)) { replace(-1, rw_0_10); replace(ic_emerge, tij_0_10) }
    if (rw_0_11 > -0.5 && exp(-rw_0_11) <= (kinfect_super * (ti_0 * g_11 + ti_11 * g_0)) * (tau - iw_0_11)) { replace(-1, rw_0_11); replace(ic_emerge, tij_0_11) }
    if (rw_0_12 > -0.5 && exp(-rw_0_12) <= (kinfect_super * (ti_0 * g_12 + ti_12 * g_0)) * (tau - iw_0_12)) { replace(-1, rw_0_12); replace(ic_emerge, tij_0_12) }
    if (rw_0_13 > -0.5 && exp(-rw_0_13) <= (kinfect_super * (ti_0 * g_13 + ti_13 * g_0)) * (tau - iw_0_13)) { replace(-1, rw_0_13); replace(ic_emerge, tij_0_13) }
    if (rw_0_14 > -0.5 && exp(-rw_0_14) <= (kinfect_super * (ti_0 * g_14 + ti_14 * g_0)) * (tau - iw_0_14)) { replace(-1, rw_0_14); replace(ic_emerge, tij_0_14) }
    if (rw_0_15 > -0.5 && exp(-rw_0_15) <= (kinfect_super * (ti_0 * g_15 + ti_15 * g_0)) * (tau - iw_0_15)) { replace(-1, rw_0_15); replace(ic_emerge, tij_0_15) }
    if (rw_0_16 > -0.5 && exp(-rw_0_16) <= (kinfect_super * (ti_0 * g_16 + ti_16 * g_0)) * (tau - iw_0_16)) { replace(-1, rw_0_16); replace(ic_emerge, tij_0_16) }
    if (rw_0_17 > -0.5 && exp(-rw_0_17) <= (kinfect_super * (ti_0 * g_17 + ti_17 * g_0)) * (tau - iw_0_17)) { replace(-1, rw_0_17); replace(ic_emerge, tij_0_17) }
    if (rw_0_18 > -0.5 && exp(-rw_0_18) <= (kinfect_super * (ti_0 * g_18 + ti_18 * g_0)) * (tau - iw_0_18)) { replace(-1, rw_0_18); replace(ic_emerge, tij_0_18) }
    if (rw_0_19 > -0.5 && exp(-rw_0_19) <= (kinfect_super * (ti_0 * g_19 + ti_19 * g_0)) * (tau - iw_0_19)) { replace(-1, rw_0_19); replace(ic_emerge, tij_0_19) }
    if (rw_0_20 > -0.5 && exp(-rw_0_20) <= (kinfect_super * (ti_0 * g_20 + ti_20 * g_0)) * (tau - iw_0_20)) { replace(-1, rw_0_20); replace(ic_emerge, tij_0_20) }
    if (rw_0_21 > -0.5 && exp(-rw_0_21) <= (kinfect_super * (ti_0 * g_21 + ti_21 * g_0)) * (tau - iw_0_21)) { replace(-1, rw_0_21); replace(ic_emerge, tij_0_21) }
    if (rw_0_22 > -0.5 && exp(-rw_0_22) <= (kinfect_super * (ti_0 * g_22 + ti_22 * g_0)) * (tau - iw_0_22)) { replace(-1, rw_0_22); replace(ic_emerge, tij_0_22) }
    if (rw_0_23 > -0.5 && exp(-rw_0_23) <= (kinfect_super * (ti_0 * g_23 + ti_23 * g_0)) * (tau - iw_0_23)) { replace(-1, rw_0_23); replace(ic_emerge, tij_0_23) }
    if (rw_0_24 > -0.5 && exp(-rw_0_24) <= (kinfect_super * (ti_0 * g_24 + ti_24 * g_0)) * (tau - iw_0_24)) { replace(-1, rw_0_24); replace(ic_emerge, tij_0_24) }
    if (rw_0_25 > -0.5 && exp(-rw_0_25) <= (kinfect_super * (ti_0 * g_25 + ti_25 * g_0)) * (tau - iw_0_25)) { replace(-1, rw_0_25); replace(ic_emerge, tij_0_25) }
    if (rw_0_26 > -0.5 && exp(-rw_0_26) <= (kinfect_super * (ti_0 * g_26 + ti_26 * g_0)) * (tau - iw_0_26)) { replace(-1, rw_0_26); replace(ic_emerge, tij_0_26) }
    if (rw_0_27 > -0.5 && exp(-rw_0_27) <= (kinfect_super * (ti_0 * g_27 + ti_27 * g_0)) * (tau - iw_0_27)) { replace(-1, rw_0_27); replace(ic_emerge, tij_0_27) }
    if (rw_0_28 > -0.5 && exp(-rw_0_28) <= (kinfect_super * (ti_0 * g_28 + ti_28 * g_0)) * (tau - iw_0_28)) { replace(-1, rw_0_28); replace(ic_emerge, tij_0_28) }
    if (rw_0_29 > -0.5 && exp(-rw_0_29) <= (kinfect_super * (ti_0 * g_29 + ti_29 * g_0)) * (tau - iw_0_29)) { replace(-1, rw_0_29); replace(ic_emerge, tij_0_29) }
    if (rw_0_30 > -0.5 && exp(-rw_0_30) <= (kinfect_super * (ti_0 * g_30 + ti_30 * g_0)) * (tau - iw_0_30)) { replace(-1, rw_0_30); replace(ic_emerge, tij_0_30) }
    if (rw_0_31 > -0.5 && exp(-rw_0_31) <= (kinfect_super * (ti_0 * g_31 + ti_31 * g_0)) * (tau - iw_0_31)) { replace(-1, rw_0_31); replace(ic_emerge, tij_0_31) }
    if (rw_1_1 > -0.5 && exp(-rw_1_1) <= (kinfect_super * ti_1 * g_1) * (tau - iw_1_1)) { replace(-1, rw_1_1); replace(ic_emerge, tij_1_1) }
    if (rw_1_2 > -0.5 && exp(-rw_1_2) <= (kinfect_super * (ti_1 * g_2 + ti_2 * g_1)) * (tau - iw_1_2)) { replace(-1, rw_1_2); replace(ic_emerge, tij_1_2) }
    if (rw_1_3 > -0.5 && exp(-rw_1_3) <= (kinfect_super * (ti_1 * g_3 + ti_3 * g_1)) * (tau - iw_1_3)) { replace(-1, rw_1_3); replace(ic_emerge, tij_1_3) }
    if (rw_1_4 > -0.5 && exp(-rw_1_4) <= (kinfect_super * (ti_1 * g_4 + ti_4 * g_1)) * (tau - iw_1_4)) { replace(-1, rw_1_4); replace(ic_emerge, tij_1_4) }
    if (rw_1_5 > -0.5 && exp(-rw_1_5) <= (kinfect_super * (ti_1 * g_5 + ti_5 * g_1)) * (tau - iw_1_5)) { replace(-1, rw_1_5); replace(ic_emerge, tij_1_5) }
    if (rw_1_6 > -0.5 && exp(-rw_1_6) <= (kinfect_super * (ti_1 * g_6 + ti_6 * g_1)) * (tau - iw_1_6)) { replace(-1, rw_1_6); replace(ic_emerge, tij_1_6) }
    if (rw_1_7 > -0.5 && exp(-rw_1_7) <= (kinfect_super * (ti_1 * g_7 + ti_7 * g_1)) * (tau - iw_1_7)) { replace(-1, rw_1_7); replace(ic_emerge, tij_1_7) }
    if (rw_1_8 > -0.5 && exp(-rw_1_8) <= (kinfect_super * (ti_1 * g_8 + ti_8 * g_1)) * (tau - iw_1_8)) { replace(-1, rw_1_8); replace(ic_emerge, tij_1_8) }
    if (rw_1_9 > -0.5 && exp(-rw_1_9) <= (kinfect_super * (ti_1 * g_9 + ti_9 * g_1)) * (tau - iw_1_9)) { replace(-1, rw_1_9); replace(ic_emerge, tij_1_9) }
    if (rw_1_10 > -0.5 && exp(-rw_1_10) <= (kinfect_super * (ti_1 * g_10 + ti_10 * g_1)) * (tau - iw_1_10)) { replace(-1, rw_1_10); replace(ic_emerge, tij_1_10) }
    if (rw_1_11 > -0.5 && exp(-rw_1_11) <= (kinfect_super * (ti_1 * g_11 + ti_11 * g_1)) * (tau - iw_1_11)) { replace(-1, rw_1_11); replace(ic_emerge, tij_1_11) }
    if (rw_1_12 > -0.5 && exp(-rw_1_12) <= (kinfect_super * (ti_1 * g_12 + ti_12 * g_1)) * (tau - iw_1_12)) { replace(-1, rw_1_12); replace(ic_emerge, tij_1_12) }
    if (rw_1_13 > -0.5 && exp(-rw_1_13) <= (kinfect_super * (ti_1 * g_13 + ti_13 * g_1)) * (tau - iw_1_13)) { replace(-1, rw_1_13); replace(ic_emerge, tij_1_13) }
    if (rw_1_14 > -0.5 && exp(-rw_1_14) <= (kinfect_super * (ti_1 * g_14 + ti_14 * g_1)) * (tau - iw_1_14)) { replace(-1, rw_1_14); replace(ic_emerge, tij_1_14) }
    if (rw_1_15 > -0.5 && exp(-rw_1_15) <= (kinfect_super * (ti_1 * g_15 + ti_15 * g_1)) * (tau - iw_1_15)) { replace(-1, rw_1_15); replace(ic_emerge, tij_1_15) }
    if (rw_1_16 > -0.5 && exp(-rw_1_16) <= (kinfect_super * (ti_1 * g_16 + ti_16 * g_1)) * (tau - iw_1_16)) { replace(-1, rw_1_16); replace(ic_emerge, tij_1_16) }
    if (rw_1_17 > -0.5 && exp(-rw_1_17) <= (kinfect_super * (ti_1 * g_17 + ti_17 * g_1)) * (tau - iw_1_17)) { replace(-1, rw_1_17); replace(ic_emerge, tij_1_17) }
    if (rw_1_18 > -0.5 && exp(-rw_1_18) <= (kinfect_super * (ti_1 * g_18 + ti_18 * g_1)) * (tau - iw_1_18)) { replace(-1, rw_1_18); replace(ic_emerge, tij_1_18) }
    if (rw_1_19 > -0.5 && exp(-rw_1_19) <= (kinfect_super * (ti_1 * g_19 + ti_19 * g_1)) * (tau - iw_1_19)) { replace(-1, rw_1_19); replace(ic_emerge, tij_1_19) }
    if (rw_1_20 > -0.5 && exp(-rw_1_20) <= (kinfect_super * (ti_1 * g_20 + ti_20 * g_1)) * (tau - iw_1_20)) { replace(-1, rw_1_20); replace(ic_emerge, tij_1_20) }
    if (rw_1_21 > -0.5 && exp(-rw_1_21) <= (kinfect_super * (ti_1 * g_21 + ti_21 * g_1)) * (tau - iw_1_21)) { replace(-1, rw_1_21); replace(ic_emerge, tij_1_21) }
    if (rw_1_22 > -0.5 && exp(-rw_1_22) <= (kinfect_super * (ti_1 * g_22 + ti_22 * g_1)) * (tau - iw_1_22)) { replace(-1, rw_1_22); replace(ic_emerge, tij_1_22) }
    if (rw_1_23 > -0.5 && exp(-rw_1_23) <= (kinfect_super * (ti_1 * g_23 + ti_23 * g_1)) * (tau - iw_1_23)) { replace(-1, rw_1_23); replace(ic_emerge, tij_1_23) }
    if (rw_1_24 > -0.5 && exp(-rw_1_24) <= (kinfect_super * (ti_1 * g_24 + ti_24 * g_1)) * (tau - iw_1_24)) { replace(-1, rw_1_24); replace(ic_emerge, tij_1_24) }
    if (rw_1_25 > -0.5 && exp(-rw_1_25) <= (kinfect_super * (ti_1 * g_25 + ti_25 * g_1)) * (tau - iw_1_25)) { replace(-1, rw_1_25); replace(ic_emerge, tij_1_25) }
    if (rw_1_26 > -0.5 && exp(-rw_1_26) <= (kinfect_super * (ti_1 * g_26 + ti_26 * g_1)) * (tau - iw_1_26)) { replace(-1, rw_1_26); replace(ic_emerge, tij_1_26) }
    if (rw_1_27 > -0.5 && exp(-rw_1_27) <= (kinfect_super * (ti_1 * g_27 + ti_27 * g_1)) * (tau - iw_1_27)) { replace(-1, rw_1_27); replace(ic_emerge, tij_1_27) }
    if (rw_1_28 > -0.5 && exp(-rw_1_28) <= (kinfect_super * (ti_1 * g_28 + ti_28 * g_1)) * (tau - iw_1_28)) { replace(-1, rw_1_28); replace(ic_emerge, tij_1_28) }
    if (rw_1_29 > -0.5 && exp(-rw_1_29) <= (kinfect_super * (ti_1 * g_29 + ti_29 * g_1)) * (tau - iw_1_29)) { replace(-1, rw_1_29); replace(ic_emerge, tij_1_29) }
    if (rw_1_30 > -0.5 && exp(-rw_1_30) <= (kinfect_super * (ti_1 * g_30 + ti_30 * g_1)) * (tau - iw_1_30)) { replace(-1, rw_1_30); replace(ic_emerge, tij_1_30) }
    if (rw_1_31 > -0.5 && exp(-rw_1_31) <= (kinfect_super * (ti_1 * g_31 + ti_31 * g_1)) * (tau - iw_1_31)) { replace(-1, rw_1_31); replace(ic_emerge, tij_1_31) }
    if (rw_2_2 > -0.5 && exp(-rw_2_2) <= (kinfect_super * ti_2 * g_2) * (tau - iw_2_2)) { replace(-1, rw_2_2); replace(ic_emerge, tij_2_2) }
    if (rw_2_3 > -0.5 && exp(-rw_2_3) <= (kinfect_super * (ti_2 * g_3 + ti_3 * g_2)) * (tau - iw_2_3)) { replace(-1, rw_2_3); replace(ic_emerge, tij_2_3) }
    if (rw_2_4 > -0.5 && exp(-rw_2_4) <= (kinfect_super * (ti_2 * g_4 + ti_4 * g_2)) * (tau - iw_2_4)) { replace(-1, rw_2_4); replace(ic_emerge, tij_2_4) }
    if (rw_2_5 > -0.5 && exp(-rw_2_5) <= (kinfect_super * (ti_2 * g_5 + ti_5 * g_2)) * (tau - iw_2_5)) { replace(-1, rw_2_5); replace(ic_emerge, tij_2_5) }
    if (rw_2_6 > -0.5 && exp(-rw_2_6) <= (kinfect_super * (ti_2 * g_6 + ti_6 * g_2)) * (tau - iw_2_6)) { replace(-1, rw_2_6); replace(ic_emerge, tij_2_6) }
    if (rw_2_7 > -0.5 && exp(-rw_2_7) <= (kinfect_super * (ti_2 * g_7 + ti_7 * g_2)) * (tau - iw_2_7)) { replace(-1, rw_2_7); replace(ic_emerge, tij_2_7) }
    if (rw_2_8 > -0.5 && exp(-rw_2_8) <= (kinfect_super * (ti_2 * g_8 + ti_8 * g_2)) * (tau - iw_2_8)) { replace(-1, rw_2_8); replace(ic_emerge, tij_2_8) }
    if (rw_2_9 > -0.5 && exp(-rw_2_9) <= (kinfect_super * (ti_2 * g_9 + ti_9 * g_2)) * (tau - iw_2_9)) { replace(-1, rw_2_9); replace(ic_emerge, tij_2_9) }
    if (rw_2_10 > -0.5 && exp(-rw_2_10) <= (kinfect_super * (ti_2 * g_10 + ti_10 * g_2)) * (tau - iw_2_10)) { replace(-1, rw_2_10); replace(ic_emerge, tij_2_10) }
    if (rw_2_11 > -0.5 && exp(-rw_2_11) <= (kinfect_super * (ti_2 * g_11 + ti_11 * g_2)) * (tau - iw_2_11)) { replace(-1, rw_2_11); replace(ic_emerge, tij_2_11) }
    if (rw_2_12 > -0.5 && exp(-rw_2_12) <= (kinfect_super * (ti_2 * g_12 + ti_12 * g_2)) * (tau - iw_2_12)) { replace(-1, rw_2_12); replace(ic_emerge, tij_2_12) }
    if (rw_2_13 > -0.5 && exp(-rw_2_13) <= (kinfect_super * (ti_2 * g_13 + ti_13 * g_2)) * (tau - iw_2_13)) { replace(-1, rw_2_13); replace(ic_emerge, tij_2_13) }
    if (rw_2_14 > -0.5 && exp(-rw_2_14) <= (kinfect_super * (ti_2 * g_14 + ti_14 * g_2)) * (tau - iw_2_14)) { replace(-1, rw_2_14); replace(ic_emerge, tij_2_14) }
    if (rw_2_15 > -0.5 && exp(-rw_2_15) <= (kinfect_super * (ti_2 * g_15 + ti_15 * g_2)) * (tau - iw_2_15)) { replace(-1, rw_2_15); replace(ic_emerge, tij_2_15) }
    if (rw_2_16 > -0.5 && exp(-rw_2_16) <= (kinfect_super * (ti_2 * g_16 + ti_16 * g_2)) * (tau - iw_2_16)) { replace(-1, rw_2_16); replace(ic_emerge, tij_2_16) }
    if (rw_2_17 > -0.5 && exp(-rw_2_17) <= (kinfect_super * (ti_2 * g_17 + ti_17 * g_2)) * (tau - iw_2_17)) { replace(-1, rw_2_17); replace(ic_emerge, tij_2_17) }
    if (rw_2_18 > -0.5 && exp(-rw_2_18) <= (kinfect_super * (ti_2 * g_18 + ti_18 * g_2)) * (tau - iw_2_18)) { replace(-1, rw_2_18); replace(ic_emerge, tij_2_18) }
    if (rw_2_19 > -0.5 && exp(-rw_2_19) <= (kinfect_super * (ti_2 * g_19 + ti_19 * g_2)) * (tau - iw_2_19)) { replace(-1, rw_2_19); replace(ic_emerge, tij_2_19) }
    if (rw_2_20 > -0.5 && exp(-rw_2_20) <= (kinfect_super * (ti_2 * g_20 + ti_20 * g_2)) * (tau - iw_2_20)) { replace(-1, rw_2_20); replace(ic_emerge, tij_2_20) }
    if (rw_2_21 > -0.5 && exp(-rw_2_21) <= (kinfect_super * (ti_2 * g_21 + ti_21 * g_2)) * (tau - iw_2_21)) { replace(-1, rw_2_21); replace(ic_emerge, tij_2_21) }
    if (rw_2_22 > -0.5 && exp(-rw_2_22) <= (kinfect_super * (ti_2 * g_22 + ti_22 * g_2)) * (tau - iw_2_22)) { replace(-1, rw_2_22); replace(ic_emerge, tij_2_22) }
    if (rw_2_23 > -0.5 && exp(-rw_2_23) <= (kinfect_super * (ti_2 * g_23 + ti_23 * g_2)) * (tau - iw_2_23)) { replace(-1, rw_2_23); replace(ic_emerge, tij_2_23) }
    if (rw_2_24 > -0.5 && exp(-rw_2_24) <= (kinfect_super * (ti_2 * g_24 + ti_24 * g_2)) * (tau - iw_2_24)) { replace(-1, rw_2_24); replace(ic_emerge, tij_2_24) }
    if (rw_2_25 > -0.5 && exp(-rw_2_25) <= (kinfect_super * (ti_2 * g_25 + ti_25 * g_2)) * (tau - iw_2_25)) { replace(-1, rw_2_25); replace(ic_emerge, tij_2_25) }
    if (rw_2_26 > -0.5 && exp(-rw_2_26) <= (kinfect_super * (ti_2 * g_26 + ti_26 * g_2)) * (tau - iw_2_26)) { replace(-1, rw_2_26); replace(ic_emerge, tij_2_26) }
    if (rw_2_27 > -0.5 && exp(-rw_2_27) <= (kinfect_super * (ti_2 * g_27 + ti_27 * g_2)) * (tau - iw_2_27)) { replace(-1, rw_2_27); replace(ic_emerge, tij_2_27) }
    if (rw_2_28 > -0.5 && exp(-rw_2_28) <= (kinfect_super * (ti_2 * g_28 + ti_28 * g_2)) * (tau - iw_2_28)) { replace(-1, rw_2_28); replace(ic_emerge, tij_2_28) }
    if (rw_2_29 > -0.5 && exp(-rw_2_29) <= (kinfect_super * (ti_2 * g_29 + ti_29 * g_2)) * (tau - iw_2_29)) { replace(-1, rw_2_29); replace(ic_emerge, tij_2_29) }
    if (rw_2_30 > -0.5 && exp(-rw_2_30) <= (kinfect_super * (ti_2 * g_30 + ti_30 * g_2)) * (tau - iw_2_30)) { replace(-1, rw_2_30); replace(ic_emerge, tij_2_30) }
    if (rw_2_31 > -0.5 && exp(-rw_2_31) <= (kinfect_super * (ti_2 * g_31 + ti_31 * g_2)) * (tau - iw_2_31)) { replace(-1, rw_2_31); replace(ic_emerge, tij_2_31) }
    if (rw_3_3 > -0.5 && exp(-rw_3_3) <= (kinfect_super * ti_3 * g_3) * (tau - iw_3_3)) { replace(-1, rw_3_3); replace(ic_emerge, tij_3_3) }
    if (rw_3_4 > -0.5 && exp(-rw_3_4) <= (kinfect_super * (ti_3 * g_4 + ti_4 * g_3)) * (tau - iw_3_4)) { replace(-1, rw_3_4); replace(ic_emerge, tij_3_4) }
    if (rw_3_5 > -0.5 && exp(-rw_3_5) <= (kinfect_super * (ti_3 * g_5 + ti_5 * g_3)) * (tau - iw_3_5)) { replace(-1, rw_3_5); replace(ic_emerge, tij_3_5) }
    if (rw_3_6 > -0.5 && exp(-rw_3_6) <= (kinfect_super * (ti_3 * g_6 + ti_6 * g_3)) * (tau - iw_3_6)) { replace(-1, rw_3_6); replace(ic_emerge, tij_3_6) }
    if (rw_3_7 > -0.5 && exp(-rw_3_7) <= (kinfect_super * (ti_3 * g_7 + ti_7 * g_3)) * (tau - iw_3_7)) { replace(-1, rw_3_7); replace(ic_emerge, tij_3_7) }
    if (rw_3_8 > -0.5 && exp(-rw_3_8) <= (kinfect_super * (ti_3 * g_8 + ti_8 * g_3)) * (tau - iw_3_8)) { replace(-1, rw_3_8); replace(ic_emerge, tij_3_8) }
    if (rw_3_9 > -0.5 && exp(-rw_3_9) <= (kinfect_super * (ti_3 * g_9 + ti_9 * g_3)) * (tau - iw_3_9)) { replace(-1, rw_3_9); replace(ic_emerge, tij_3_9) }
    if (rw_3_10 > -0.5 && exp(-rw_3_10) <= (kinfect_super * (ti_3 * g_10 + ti_10 * g_3)) * (tau - iw_3_10)) { replace(-1, rw_3_10); replace(ic_emerge, tij_3_10) }
    if (rw_3_11 > -0.5 && exp(-rw_3_11) <= (kinfect_super * (ti_3 * g_11 + ti_11 * g_3)) * (tau - iw_3_11)) { replace(-1, rw_3_11); replace(ic_emerge, tij_3_11) }
    if (rw_3_12 > -0.5 && exp(-rw_3_12) <= (kinfect_super * (ti_3 * g_12 + ti_12 * g_3)) * (tau - iw_3_12)) { replace(-1, rw_3_12); replace(ic_emerge, tij_3_12) }
    if (rw_3_13 > -0.5 && exp(-rw_3_13) <= (kinfect_super * (ti_3 * g_13 + ti_13 * g_3)) * (tau - iw_3_13)) { replace(-1, rw_3_13); replace(ic_emerge, tij_3_13) }
    if (rw_3_14 > -0.5 && exp(-rw_3_14) <= (kinfect_super * (ti_3 * g_14 + ti_14 * g_3)) * (tau - iw_3_14)) { replace(-1, rw_3_14); replace(ic_emerge, tij_3_14) }
    if (rw_3_15 > -0.5 && exp(-rw_3_15) <= (kinfect_super * (ti_3 * g_15 + ti_15 * g_3)) * (tau - iw_3_15)) { replace(-1, rw_3_15); replace(ic_emerge, tij_3_15) }
    if (rw_3_16 > -0.5 && exp(-rw_3_16) <= (kinfect_super * (ti_3 * g_16 + ti_16 * g_3)) * (tau - iw_3_16)) { replace(-1, rw_3_16); replace(ic_emerge, tij_3_16) }
    if (rw_3_17 > -0.5 && exp(-rw_3_17) <= (kinfect_super * (ti_3 * g_17 + ti_17 * g_3)) * (tau - iw_3_17)) { replace(-1, rw_3_17); replace(ic_emerge, tij_3_17) }
    if (rw_3_18 > -0.5 && exp(-rw_3_18) <= (kinfect_super * (ti_3 * g_18 + ti_18 * g_3)) * (tau - iw_3_18)) { replace(-1, rw_3_18); replace(ic_emerge, tij_3_18) }
    if (rw_3_19 > -0.5 && exp(-rw_3_19) <= (kinfect_super * (ti_3 * g_19 + ti_19 * g_3)) * (tau - iw_3_19)) { replace(-1, rw_3_19); replace(ic_emerge, tij_3_19) }
    if (rw_3_20 > -0.5 && exp(-rw_3_20) <= (kinfect_super * (ti_3 * g_20 + ti_20 * g_3)) * (tau - iw_3_20)) { replace(-1, rw_3_20); replace(ic_emerge, tij_3_20) }
    if (rw_3_21 > -0.5 && exp(-rw_3_21) <= (kinfect_super * (ti_3 * g_21 + ti_21 * g_3)) * (tau - iw_3_21)) { replace(-1, rw_3_21); replace(ic_emerge, tij_3_21) }
    if (rw_3_22 > -0.5 && exp(-rw_3_22) <= (kinfect_super * (ti_3 * g_22 + ti_22 * g_3)) * (tau - iw_3_22)) { replace(-1, rw_3_22); replace(ic_emerge, tij_3_22) }
    if (rw_3_23 > -0.5 && exp(-rw_3_23) <= (kinfect_super * (ti_3 * g_23 + ti_23 * g_3)) * (tau - iw_3_23)) { replace(-1, rw_3_23); replace(ic_emerge, tij_3_23) }
    if (rw_3_24 > -0.5 && exp(-rw_3_24) <= (kinfect_super * (ti_3 * g_24 + ti_24 * g_3)) * (tau - iw_3_24)) { replace(-1, rw_3_24); replace(ic_emerge, tij_3_24) }
    if (rw_3_25 > -0.5 && exp(-rw_3_25) <= (kinfect_super * (ti_3 * g_25 + ti_25 * g_3)) * (tau - iw_3_25)) { replace(-1, rw_3_25); replace(ic_emerge, tij_3_25) }
    if (rw_3_26 > -0.5 && exp(-rw_3_26) <= (kinfect_super * (ti_3 * g_26 + ti_26 * g_3)) * (tau - iw_3_26)) { replace(-1, rw_3_26); replace(ic_emerge, tij_3_26) }
    if (rw_3_27 > -0.5 && exp(-rw_3_27) <= (kinfect_super * (ti_3 * g_27 + ti_27 * g_3)) * (tau - iw_3_27)) { replace(-1, rw_3_27); replace(ic_emerge, tij_3_27) }
    if (rw_3_28 > -0.5 && exp(-rw_3_28) <= (kinfect_super * (ti_3 * g_28 + ti_28 * g_3)) * (tau - iw_3_28)) { replace(-1, rw_3_28); replace(ic_emerge, tij_3_28) }
    if (rw_3_29 > -0.5 && exp(-rw_3_29) <= (kinfect_super * (ti_3 * g_29 + ti_29 * g_3)) * (tau - iw_3_29)) { replace(-1, rw_3_29); replace(ic_emerge, tij_3_29) }
    if (rw_3_30 > -0.5 && exp(-rw_3_30) <= (kinfect_super * (ti_3 * g_30 + ti_30 * g_3)) * (tau - iw_3_30)) { replace(-1, rw_3_30); replace(ic_emerge, tij_3_30) }
    if (rw_3_31 > -0.5 && exp(-rw_3_31) <= (kinfect_super * (ti_3 * g_31 + ti_31 * g_3)) * (tau - iw_3_31)) { replace(-1, rw_3_31); replace(ic_emerge, tij_3_31) }
    if (rw_4_4 > -0.5 && exp(-rw_4_4) <= (kinfect_super * ti_4 * g_4) * (tau - iw_4_4)) { replace(-1, rw_4_4); replace(ic_emerge, tij_4_4) }
    if (rw_4_5 > -0.5 && exp(-rw_4_5) <= (kinfect_super * (ti_4 * g_5 + ti_5 * g_4)) * (tau - iw_4_5)) { replace(-1, rw_4_5); replace(ic_emerge, tij_4_5) }
    if (rw_4_6 > -0.5 && exp(-rw_4_6) <= (kinfect_super * (ti_4 * g_6 + ti_6 * g_4)) * (tau - iw_4_6)) { replace(-1, rw_4_6); replace(ic_emerge, tij_4_6) }
    if (rw_4_7 > -0.5 && exp(-rw_4_7) <= (kinfect_super * (ti_4 * g_7 + ti_7 * g_4)) * (tau - iw_4_7)) { replace(-1, rw_4_7); replace(ic_emerge, tij_4_7) }
    if (rw_4_8 > -0.5 && exp(-rw_4_8) <= (kinfect_super * (ti_4 * g_8 + ti_8 * g_4)) * (tau - iw_4_8)) { replace(-1, rw_4_8); replace(ic_emerge, tij_4_8) }
    if (rw_4_9 > -0.5 && exp(-rw_4_9) <= (kinfect_super * (ti_4 * g_9 + ti_9 * g_4)) * (tau - iw_4_9)) { replace(-1, rw_4_9); replace(ic_emerge, tij_4_9) }
    if (rw_4_10 > -0.5 && exp(-rw_4_10) <= (kinfect_super * (ti_4 * g_10 + ti_10 * g_4)) * (tau - iw_4_10)) { replace(-1, rw_4_10); replace(ic_emerge, tij_4_10) }
    if (rw_4_11 > -0.5 && exp(-rw_4_11) <= (kinfect_super * (ti_4 * g_11 + ti_11 * g_4)) * (tau - iw_4_11)) { replace(-1, rw_4_11); replace(ic_emerge, tij_4_11) }
    if (rw_4_12 > -0.5 && exp(-rw_4_12) <= (kinfect_super * (ti_4 * g_12 + ti_12 * g_4)) * (tau - iw_4_12)) { replace(-1, rw_4_12); replace(ic_emerge, tij_4_12) }
    if (rw_4_13 > -0.5 && exp(-rw_4_13) <= (kinfect_super * (ti_4 * g_13 + ti_13 * g_4)) * (tau - iw_4_13)) { replace(-1, rw_4_13); replace(ic_emerge, tij_4_13) }
    if (rw_4_14 > -0.5 && exp(-rw_4_14) <= (kinfect_super * (ti_4 * g_14 + ti_14 * g_4)) * (tau - iw_4_14)) { replace(-1, rw_4_14); replace(ic_emerge, tij_4_14) }
    if (rw_4_15 > -0.5 && exp(-rw_4_15) <= (kinfect_super * (ti_4 * g_15 + ti_15 * g_4)) * (tau - iw_4_15)) { replace(-1, rw_4_15); replace(ic_emerge, tij_4_15) }
    if (rw_4_16 > -0.5 && exp(-rw_4_16) <= (kinfect_super * (ti_4 * g_16 + ti_16 * g_4)) * (tau - iw_4_16)) { replace(-1, rw_4_16); replace(ic_emerge, tij_4_16) }
    if (rw_4_17 > -0.5 && exp(-rw_4_17) <= (kinfect_super * (ti_4 * g_17 + ti_17 * g_4)) * (tau - iw_4_17)) { replace(-1, rw_4_17); replace(ic_emerge, tij_4_17) }
    if (rw_4_18 > -0.5 && exp(-rw_4_18) <= (kinfect_super * (ti_4 * g_18 + ti_18 * g_4)) * (tau - iw_4_18)) { replace(-1, rw_4_18); replace(ic_emerge, tij_4_18) }
    if (rw_4_19 > -0.5 && exp(-rw_4_19) <= (kinfect_super * (ti_4 * g_19 + ti_19 * g_4)) * (tau - iw_4_19)) { replace(-1, rw_4_19); replace(ic_emerge, tij_4_19) }
    if (rw_4_20 > -0.5 && exp(-rw_4_20) <= (kinfect_super * (ti_4 * g_20 + ti_20 * g_4)) * (tau - iw_4_20)) { replace(-1, rw_4_20); replace(ic_emerge, tij_4_20) }
    if (rw_4_21 > -0.5 && exp(-rw_4_21) <= (kinfect_super * (ti_4 * g_21 + ti_21 * g_4)) * (tau - iw_4_21)) { replace(-1, rw_4_21); replace(ic_emerge, tij_4_21) }
    if (rw_4_22 > -0.5 && exp(-rw_4_22) <= (kinfect_super * (ti_4 * g_22 + ti_22 * g_4)) * (tau - iw_4_22)) { replace(-1, rw_4_22); replace(ic_emerge, tij_4_22) }
    if (rw_4_23 > -0.5 && exp(-rw_4_23) <= (kinfect_super * (ti_4 * g_23 + ti_23 * g_4)) * (tau - iw_4_23)) { replace(-1, rw_4_23); replace(ic_emerge, tij_4_23) }
    if (rw_4_24 > -0.5 && exp(-rw_4_24) <= (kinfect_super * (ti_4 * g_24 + ti_24 * g_4)) * (tau - iw_4_24)) { replace(-1, rw_4_24); replace(ic_emerge, tij_4_24) }
    if (rw_4_25 > -0.5 && exp(-rw_4_25) <= (kinfect_super * (ti_4 * g_25 + ti_25 * g_4)) * (tau - iw_4_25)) { replace(-1, rw_4_25); replace(ic_emerge, tij_4_25) }
    if (rw_4_26 > -0.5 && exp(-rw_4_26) <= (kinfect_super * (ti_4 * g_26 + ti_26 * g_4)) * (tau - iw_4_26)) { replace(-1, rw_4_26); replace(ic_emerge, tij_4_26) }
    if (rw_4_27 > -0.5 && exp(-rw_4_27) <= (kinfect_super * (ti_4 * g_27 + ti_27 * g_4)) * (tau - iw_4_27)) { replace(-1, rw_4_27); replace(ic_emerge, tij_4_27) }
    if (rw_4_28 > -0.5 && exp(-rw_4_28) <= (kinfect_super * (ti_4 * g_28 + ti_28 * g_4)) * (tau - iw_4_28)) { replace(-1, rw_4_28); replace(ic_emerge, tij_4_28) }
    if (rw_4_29 > -0.5 && exp(-rw_4_29) <= (kinfect_super * (ti_4 * g_29 + ti_29 * g_4)) * (tau - iw_4_29)) { replace(-1, rw_4_29); replace(ic_emerge, tij_4_29) }
    if (rw_4_30 > -0.5 && exp(-rw_4_30) <= (kinfect_super * (ti_4 * g_30 + ti_30 * g_4)) * (tau - iw_4_30)) { replace(-1, rw_4_30); replace(ic_emerge, tij_4_30) }
    if (rw_4_31 > -0.5 && exp(-rw_4_31) <= (kinfect_super * (ti_4 * g_31 + ti_31 * g_4)) * (tau - iw_4_31)) { replace(-1, rw_4_31); replace(ic_emerge, tij_4_31) }
    if (rw_5_5 > -0.5 && exp(-rw_5_5) <= (kinfect_super * ti_5 * g_5) * (tau - iw_5_5)) { replace(-1, rw_5_5); replace(ic_emerge, tij_5_5) }
    if (rw_5_6 > -0.5 && exp(-rw_5_6) <= (kinfect_super * (ti_5 * g_6 + ti_6 * g_5)) * (tau - iw_5_6)) { replace(-1, rw_5_6); replace(ic_emerge, tij_5_6) }
    if (rw_5_7 > -0.5 && exp(-rw_5_7) <= (kinfect_super * (ti_5 * g_7 + ti_7 * g_5)) * (tau - iw_5_7)) { replace(-1, rw_5_7); replace(ic_emerge, tij_5_7) }
    if (rw_5_8 > -0.5 && exp(-rw_5_8) <= (kinfect_super * (ti_5 * g_8 + ti_8 * g_5)) * (tau - iw_5_8)) { replace(-1, rw_5_8); replace(ic_emerge, tij_5_8) }
    if (rw_5_9 > -0.5 && exp(-rw_5_9) <= (kinfect_super * (ti_5 * g_9 + ti_9 * g_5)) * (tau - iw_5_9)) { replace(-1, rw_5_9); replace(ic_emerge, tij_5_9) }
    if (rw_5_10 > -0.5 && exp(-rw_5_10) <= (kinfect_super * (ti_5 * g_10 + ti_10 * g_5)) * (tau - iw_5_10)) { replace(-1, rw_5_10); replace(ic_emerge, tij_5_10) }
    if (rw_5_11 > -0.5 && exp(-rw_5_11) <= (kinfect_super * (ti_5 * g_11 + ti_11 * g_5)) * (tau - iw_5_11)) { replace(-1, rw_5_11); replace(ic_emerge, tij_5_11) }
    if (rw_5_12 > -0.5 && exp(-rw_5_12) <= (kinfect_super * (ti_5 * g_12 + ti_12 * g_5)) * (tau - iw_5_12)) { replace(-1, rw_5_12); replace(ic_emerge, tij_5_12) }
    if (rw_5_13 > -0.5 && exp(-rw_5_13) <= (kinfect_super * (ti_5 * g_13 + ti_13 * g_5)) * (tau - iw_5_13)) { replace(-1, rw_5_13); replace(ic_emerge, tij_5_13) }
    if (rw_5_14 > -0.5 && exp(-rw_5_14) <= (kinfect_super * (ti_5 * g_14 + ti_14 * g_5)) * (tau - iw_5_14)) { replace(-1, rw_5_14); replace(ic_emerge, tij_5_14) }
    if (rw_5_15 > -0.5 && exp(-rw_5_15) <= (kinfect_super * (ti_5 * g_15 + ti_15 * g_5)) * (tau - iw_5_15)) { replace(-1, rw_5_15); replace(ic_emerge, tij_5_15) }
    if (rw_5_16 > -0.5 && exp(-rw_5_16) <= (kinfect_super * (ti_5 * g_16 + ti_16 * g_5)) * (tau - iw_5_16)) { replace(-1, rw_5_16); replace(ic_emerge, tij_5_16) }
    if (rw_5_17 > -0.5 && exp(-rw_5_17) <= (kinfect_super * (ti_5 * g_17 + ti_17 * g_5)) * (tau - iw_5_17)) { replace(-1, rw_5_17); replace(ic_emerge, tij_5_17) }
    if (rw_5_18 > -0.5 && exp(-rw_5_18) <= (kinfect_super * (ti_5 * g_18 + ti_18 * g_5)) * (tau - iw_5_18)) { replace(-1, rw_5_18); replace(ic_emerge, tij_5_18) }
    if (rw_5_19 > -0.5 && exp(-rw_5_19) <= (kinfect_super * (ti_5 * g_19 + ti_19 * g_5)) * (tau - iw_5_19)) { replace(-1, rw_5_19); replace(ic_emerge, tij_5_19) }
    if (rw_5_20 > -0.5 && exp(-rw_5_20) <= (kinfect_super * (ti_5 * g_20 + ti_20 * g_5)) * (tau - iw_5_20)) { replace(-1, rw_5_20); replace(ic_emerge, tij_5_20) }
    if (rw_5_21 > -0.5 && exp(-rw_5_21) <= (kinfect_super * (ti_5 * g_21 + ti_21 * g_5)) * (tau - iw_5_21)) { replace(-1, rw_5_21); replace(ic_emerge, tij_5_21) }
    if (rw_5_22 > -0.5 && exp(-rw_5_22) <= (kinfect_super * (ti_5 * g_22 + ti_22 * g_5)) * (tau - iw_5_22)) { replace(-1, rw_5_22); replace(ic_emerge, tij_5_22) }
    if (rw_5_23 > -0.5 && exp(-rw_5_23) <= (kinfect_super * (ti_5 * g_23 + ti_23 * g_5)) * (tau - iw_5_23)) { replace(-1, rw_5_23); replace(ic_emerge, tij_5_23) }
    if (rw_5_24 > -0.5 && exp(-rw_5_24) <= (kinfect_super * (ti_5 * g_24 + ti_24 * g_5)) * (tau - iw_5_24)) { replace(-1, rw_5_24); replace(ic_emerge, tij_5_24) }
    if (rw_5_25 > -0.5 && exp(-rw_5_25) <= (kinfect_super * (ti_5 * g_25 + ti_25 * g_5)) * (tau - iw_5_25)) { replace(-1, rw_5_25); replace(ic_emerge, tij_5_25) }
    if (rw_5_26 > -0.5 && exp(-rw_5_26) <= (kinfect_super * (ti_5 * g_26 + ti_26 * g_5)) * (tau - iw_5_26)) { replace(-1, rw_5_26); replace(ic_emerge, tij_5_26) }
    if (rw_5_27 > -0.5 && exp(-rw_5_27) <= (kinfect_super * (ti_5 * g_27 + ti_27 * g_5)) * (tau - iw_5_27)) { replace(-1, rw_5_27); replace(ic_emerge, tij_5_27) }
    if (rw_5_28 > -0.5 && exp(-rw_5_28) <= (kinfect_super * (ti_5 * g_28 + ti_28 * g_5)) * (tau - iw_5_28)) { replace(-1, rw_5_28); replace(ic_emerge, tij_5_28) }
    if (rw_5_29 > -0.5 && exp(-rw_5_29) <= (kinfect_super * (ti_5 * g_29 + ti_29 * g_5)) * (tau - iw_5_29)) { replace(-1, rw_5_29); replace(ic_emerge, tij_5_29) }
    if (rw_5_30 > -0.5 && exp(-rw_5_30) <= (kinfect_super * (ti_5 * g_30 + ti_30 * g_5)) * (tau - iw_5_30)) { replace(-1, rw_5_30); replace(ic_emerge, tij_5_30) }
    if (rw_5_31 > -0.5 && exp(-rw_5_31) <= (kinfect_super * (ti_5 * g_31 + ti_31 * g_5)) * (tau - iw_5_31)) { replace(-1, rw_5_31); replace(ic_emerge, tij_5_31) }
    if (rw_6_6 > -0.5 && exp(-rw_6_6) <= (kinfect_super * ti_6 * g_6) * (tau - iw_6_6)) { replace(-1, rw_6_6); replace(ic_emerge, tij_6_6) }
    if (rw_6_7 > -0.5 && exp(-rw_6_7) <= (kinfect_super * (ti_6 * g_7 + ti_7 * g_6)) * (tau - iw_6_7)) { replace(-1, rw_6_7); replace(ic_emerge, tij_6_7) }
    if (rw_6_8 > -0.5 && exp(-rw_6_8) <= (kinfect_super * (ti_6 * g_8 + ti_8 * g_6)) * (tau - iw_6_8)) { replace(-1, rw_6_8); replace(ic_emerge, tij_6_8) }
    if (rw_6_9 > -0.5 && exp(-rw_6_9) <= (kinfect_super * (ti_6 * g_9 + ti_9 * g_6)) * (tau - iw_6_9)) { replace(-1, rw_6_9); replace(ic_emerge, tij_6_9) }
    if (rw_6_10 > -0.5 && exp(-rw_6_10) <= (kinfect_super * (ti_6 * g_10 + ti_10 * g_6)) * (tau - iw_6_10)) { replace(-1, rw_6_10); replace(ic_emerge, tij_6_10) }
    if (rw_6_11 > -0.5 && exp(-rw_6_11) <= (kinfect_super * (ti_6 * g_11 + ti_11 * g_6)) * (tau - iw_6_11)) { replace(-1, rw_6_11); replace(ic_emerge, tij_6_11) }
    if (rw_6_12 > -0.5 && exp(-rw_6_12) <= (kinfect_super * (ti_6 * g_12 + ti_12 * g_6)) * (tau - iw_6_12)) { replace(-1, rw_6_12); replace(ic_emerge, tij_6_12) }
    if (rw_6_13 > -0.5 && exp(-rw_6_13) <= (kinfect_super * (ti_6 * g_13 + ti_13 * g_6)) * (tau - iw_6_13)) { replace(-1, rw_6_13); replace(ic_emerge, tij_6_13) }
    if (rw_6_14 > -0.5 && exp(-rw_6_14) <= (kinfect_super * (ti_6 * g_14 + ti_14 * g_6)) * (tau - iw_6_14)) { replace(-1, rw_6_14); replace(ic_emerge, tij_6_14) }
    if (rw_6_15 > -0.5 && exp(-rw_6_15) <= (kinfect_super * (ti_6 * g_15 + ti_15 * g_6)) * (tau - iw_6_15)) { replace(-1, rw_6_15); replace(ic_emerge, tij_6_15) }
    if (rw_6_16 > -0.5 && exp(-rw_6_16) <= (kinfect_super * (ti_6 * g_16 + ti_16 * g_6)) * (tau - iw_6_16)) { replace(-1, rw_6_16); replace(ic_emerge, tij_6_16) }
    if (rw_6_17 > -0.5 && exp(-rw_6_17) <= (kinfect_super * (ti_6 * g_17 + ti_17 * g_6)) * (tau - iw_6_17)) { replace(-1, rw_6_17); replace(ic_emerge, tij_6_17) }
    if (rw_6_18 > -0.5 && exp(-rw_6_18) <= (kinfect_super * (ti_6 * g_18 + ti_18 * g_6)) * (tau - iw_6_18)) { replace(-1, rw_6_18); replace(ic_emerge, tij_6_18) }
    if (rw_6_19 > -0.5 && exp(-rw_6_19) <= (kinfect_super * (ti_6 * g_19 + ti_19 * g_6)) * (tau - iw_6_19)) { replace(-1, rw_6_19); replace(ic_emerge, tij_6_19) }
    if (rw_6_20 > -0.5 && exp(-rw_6_20) <= (kinfect_super * (ti_6 * g_20 + ti_20 * g_6)) * (tau - iw_6_20)) { replace(-1, rw_6_20); replace(ic_emerge, tij_6_20) }
    if (rw_6_21 > -0.5 && exp(-rw_6_21) <= (kinfect_super * (ti_6 * g_21 + ti_21 * g_6)) * (tau - iw_6_21)) { replace(-1, rw_6_21); replace(ic_emerge, tij_6_21) }
    if (rw_6_22 > -0.5 && exp(-rw_6_22) <= (kinfect_super * (ti_6 * g_22 + ti_22 * g_6)) * (tau - iw_6_22)) { replace(-1, rw_6_22); replace(ic_emerge, tij_6_22) }
    if (rw_6_23 > -0.5 && exp(-rw_6_23) <= (kinfect_super * (ti_6 * g_23 + ti_23 * g_6)) * (tau - iw_6_23)) { replace(-1, rw_6_23); replace(ic_emerge, tij_6_23) }
    if (rw_6_24 > -0.5 && exp(-rw_6_24) <= (kinfect_super * (ti_6 * g_24 + ti_24 * g_6)) * (tau - iw_6_24)) { replace(-1, rw_6_24); replace(ic_emerge, tij_6_24) }
    if (rw_6_25 > -0.5 && exp(-rw_6_25) <= (kinfect_super * (ti_6 * g_25 + ti_25 * g_6)) * (tau - iw_6_25)) { replace(-1, rw_6_25); replace(ic_emerge, tij_6_25) }
    if (rw_6_26 > -0.5 && exp(-rw_6_26) <= (kinfect_super * (ti_6 * g_26 + ti_26 * g_6)) * (tau - iw_6_26)) { replace(-1, rw_6_26); replace(ic_emerge, tij_6_26) }
    if (rw_6_27 > -0.5 && exp(-rw_6_27) <= (kinfect_super * (ti_6 * g_27 + ti_27 * g_6)) * (tau - iw_6_27)) { replace(-1, rw_6_27); replace(ic_emerge, tij_6_27) }
    if (rw_6_28 > -0.5 && exp(-rw_6_28) <= (kinfect_super * (ti_6 * g_28 + ti_28 * g_6)) * (tau - iw_6_28)) { replace(-1, rw_6_28); replace(ic_emerge, tij_6_28) }
    if (rw_6_29 > -0.5 && exp(-rw_6_29) <= (kinfect_super * (ti_6 * g_29 + ti_29 * g_6)) * (tau - iw_6_29)) { replace(-1, rw_6_29); replace(ic_emerge, tij_6_29) }
    if (rw_6_30 > -0.5 && exp(-rw_6_30) <= (kinfect_super * (ti_6 * g_30 + ti_30 * g_6)) * (tau - iw_6_30)) { replace(-1, rw_6_30); replace(ic_emerge, tij_6_30) }
    if (rw_6_31 > -0.5 && exp(-rw_6_31) <= (kinfect_super * (ti_6 * g_31 + ti_31 * g_6)) * (tau - iw_6_31)) { replace(-1, rw_6_31); replace(ic_emerge, tij_6_31) }
    if (rw_7_7 > -0.5 && exp(-rw_7_7) <= (kinfect_super * ti_7 * g_7) * (tau - iw_7_7)) { replace(-1, rw_7_7); replace(ic_emerge, tij_7_7) }
    if (rw_7_8 > -0.5 && exp(-rw_7_8) <= (kinfect_super * (ti_7 * g_8 + ti_8 * g_7)) * (tau - iw_7_8)) { replace(-1, rw_7_8); replace(ic_emerge, tij_7_8) }
    if (rw_7_9 > -0.5 && exp(-rw_7_9) <= (kinfect_super * (ti_7 * g_9 + ti_9 * g_7)) * (tau - iw_7_9)) { replace(-1, rw_7_9); replace(ic_emerge, tij_7_9) }
    if (rw_7_10 > -0.5 && exp(-rw_7_10) <= (kinfect_super * (ti_7 * g_10 + ti_10 * g_7)) * (tau - iw_7_10)) { replace(-1, rw_7_10); replace(ic_emerge, tij_7_10) }
    if (rw_7_11 > -0.5 && exp(-rw_7_11) <= (kinfect_super * (ti_7 * g_11 + ti_11 * g_7)) * (tau - iw_7_11)) { replace(-1, rw_7_11); replace(ic_emerge, tij_7_11) }
    if (rw_7_12 > -0.5 && exp(-rw_7_12) <= (kinfect_super * (ti_7 * g_12 + ti_12 * g_7)) * (tau - iw_7_12)) { replace(-1, rw_7_12); replace(ic_emerge, tij_7_12) }
    if (rw_7_13 > -0.5 && exp(-rw_7_13) <= (kinfect_super * (ti_7 * g_13 + ti_13 * g_7)) * (tau - iw_7_13)) { replace(-1, rw_7_13); replace(ic_emerge, tij_7_13) }
    if (rw_7_14 > -0.5 && exp(-rw_7_14) <= (kinfect_super * (ti_7 * g_14 + ti_14 * g_7)) * (tau - iw_7_14)) { replace(-1, rw_7_14); replace(ic_emerge, tij_7_14) }
    if (rw_7_15 > -0.5 && exp(-rw_7_15) <= (kinfect_super * (ti_7 * g_15 + ti_15 * g_7)) * (tau - iw_7_15)) { replace(-1, rw_7_15); replace(ic_emerge, tij_7_15) }
    if (rw_7_16 > -0.5 && exp(-rw_7_16) <= (kinfect_super * (ti_7 * g_16 + ti_16 * g_7)) * (tau - iw_7_16)) { replace(-1, rw_7_16); replace(ic_emerge, tij_7_16) }
    if (rw_7_17 > -0.5 && exp(-rw_7_17) <= (kinfect_super * (ti_7 * g_17 + ti_17 * g_7)) * (tau - iw_7_17)) { replace(-1, rw_7_17); replace(ic_emerge, tij_7_17) }
    if (rw_7_18 > -0.5 && exp(-rw_7_18) <= (kinfect_super * (ti_7 * g_18 + ti_18 * g_7)) * (tau - iw_7_18)) { replace(-1, rw_7_18); replace(ic_emerge, tij_7_18) }
    if (rw_7_19 > -0.5 && exp(-rw_7_19) <= (kinfect_super * (ti_7 * g_19 + ti_19 * g_7)) * (tau - iw_7_19)) { replace(-1, rw_7_19); replace(ic_emerge, tij_7_19) }
    if (rw_7_20 > -0.5 && exp(-rw_7_20) <= (kinfect_super * (ti_7 * g_20 + ti_20 * g_7)) * (tau - iw_7_20)) { replace(-1, rw_7_20); replace(ic_emerge, tij_7_20) }
    if (rw_7_21 > -0.5 && exp(-rw_7_21) <= (kinfect_super * (ti_7 * g_21 + ti_21 * g_7)) * (tau - iw_7_21)) { replace(-1, rw_7_21); replace(ic_emerge, tij_7_21) }
    if (rw_7_22 > -0.5 && exp(-rw_7_22) <= (kinfect_super * (ti_7 * g_22 + ti_22 * g_7)) * (tau - iw_7_22)) { replace(-1, rw_7_22); replace(ic_emerge, tij_7_22) }
    if (rw_7_23 > -0.5 && exp(-rw_7_23) <= (kinfect_super * (ti_7 * g_23 + ti_23 * g_7)) * (tau - iw_7_23)) { replace(-1, rw_7_23); replace(ic_emerge, tij_7_23) }
    if (rw_7_24 > -0.5 && exp(-rw_7_24) <= (kinfect_super * (ti_7 * g_24 + ti_24 * g_7)) * (tau - iw_7_24)) { replace(-1, rw_7_24); replace(ic_emerge, tij_7_24) }
    if (rw_7_25 > -0.5 && exp(-rw_7_25) <= (kinfect_super * (ti_7 * g_25 + ti_25 * g_7)) * (tau - iw_7_25)) { replace(-1, rw_7_25); replace(ic_emerge, tij_7_25) }
    if (rw_7_26 > -0.5 && exp(-rw_7_26) <= (kinfect_super * (ti_7 * g_26 + ti_26 * g_7)) * (tau - iw_7_26)) { replace(-1, rw_7_26); replace(ic_emerge, tij_7_26) }
    if (rw_7_27 > -0.5 && exp(-rw_7_27) <= (kinfect_super * (ti_7 * g_27 + ti_27 * g_7)) * (tau - iw_7_27)) { replace(-1, rw_7_27); replace(ic_emerge, tij_7_27) }
    if (rw_7_28 > -0.5 && exp(-rw_7_28) <= (kinfect_super * (ti_7 * g_28 + ti_28 * g_7)) * (tau - iw_7_28)) { replace(-1, rw_7_28); replace(ic_emerge, tij_7_28) }
    if (rw_7_29 > -0.5 && exp(-rw_7_29) <= (kinfect_super * (ti_7 * g_29 + ti_29 * g_7)) * (tau - iw_7_29)) { replace(-1, rw_7_29); replace(ic_emerge, tij_7_29) }
    if (rw_7_30 > -0.5 && exp(-rw_7_30) <= (kinfect_super * (ti_7 * g_30 + ti_30 * g_7)) * (tau - iw_7_30)) { replace(-1, rw_7_30); replace(ic_emerge, tij_7_30) }
    if (rw_7_31 > -0.5 && exp(-rw_7_31) <= (kinfect_super * (ti_7 * g_31 + ti_31 * g_7)) * (tau - iw_7_31)) { replace(-1, rw_7_31); replace(ic_emerge, tij_7_31) }
    if (rw_8_8 > -0.5 && exp(-rw_8_8) <= (kinfect_super * ti_8 * g_8) * (tau - iw_8_8)) { replace(-1, rw_8_8); replace(ic_emerge, tij_8_8) }
    if (rw_8_9 > -0.5 && exp(-rw_8_9) <= (kinfect_super * (ti_8 * g_9 + ti_9 * g_8)) * (tau - iw_8_9)) { replace(-1, rw_8_9); replace(ic_emerge, tij_8_9) }
    if (rw_8_10 > -0.5 && exp(-rw_8_10) <= (kinfect_super * (ti_8 * g_10 + ti_10 * g_8)) * (tau - iw_8_10)) { replace(-1, rw_8_10); replace(ic_emerge, tij_8_10) }
    if (rw_8_11 > -0.5 && exp(-rw_8_11) <= (kinfect_super * (ti_8 * g_11 + ti_11 * g_8)) * (tau - iw_8_11)) { replace(-1, rw_8_11); replace(ic_emerge, tij_8_11) }
    if (rw_8_12 > -0.5 && exp(-rw_8_12) <= (kinfect_super * (ti_8 * g_12 + ti_12 * g_8)) * (tau - iw_8_12)) { replace(-1, rw_8_12); replace(ic_emerge, tij_8_12) }
    if (rw_8_13 > -0.5 && exp(-rw_8_13) <= (kinfect_super * (ti_8 * g_13 + ti_13 * g_8)) * (tau - iw_8_13)) { replace(-1, rw_8_13); replace(ic_emerge, tij_8_13) }
    if (rw_8_14 > -0.5 && exp(-rw_8_14) <= (kinfect_super * (ti_8 * g_14 + ti_14 * g_8)) * (tau - iw_8_14)) { replace(-1, rw_8_14); replace(ic_emerge, tij_8_14) }
    if (rw_8_15 > -0.5 && exp(-rw_8_15) <= (kinfect_super * (ti_8 * g_15 + ti_15 * g_8)) * (tau - iw_8_15)) { replace(-1, rw_8_15); replace(ic_emerge, tij_8_15) }
    if (rw_8_16 > -0.5 && exp(-rw_8_16) <= (kinfect_super * (ti_8 * g_16 + ti_16 * g_8)) * (tau - iw_8_16)) { replace(-1, rw_8_16); replace(ic_emerge, tij_8_16) }
    if (rw_8_17 > -0.5 && exp(-rw_8_17) <= (kinfect_super * (ti_8 * g_17 + ti_17 * g_8)) * (tau - iw_8_17)) { replace(-1, rw_8_17); replace(ic_emerge, tij_8_17) }
    if (rw_8_18 > -0.5 && exp(-rw_8_18) <= (kinfect_super * (ti_8 * g_18 + ti_18 * g_8)) * (tau - iw_8_18)) { replace(-1, rw_8_18); replace(ic_emerge, tij_8_18) }
    if (rw_8_19 > -0.5 && exp(-rw_8_19) <= (kinfect_super * (ti_8 * g_19 + ti_19 * g_8)) * (tau - iw_8_19)) { replace(-1, rw_8_19); replace(ic_emerge, tij_8_19) }
    if (rw_8_20 > -0.5 && exp(-rw_8_20) <= (kinfect_super * (ti_8 * g_20 + ti_20 * g_8)) * (tau - iw_8_20)) { replace(-1, rw_8_20); replace(ic_emerge, tij_8_20) }
    if (rw_8_21 > -0.5 && exp(-rw_8_21) <= (kinfect_super * (ti_8 * g_21 + ti_21 * g_8)) * (tau - iw_8_21)) { replace(-1, rw_8_21); replace(ic_emerge, tij_8_21) }
    if (rw_8_22 > -0.5 && exp(-rw_8_22) <= (kinfect_super * (ti_8 * g_22 + ti_22 * g_8)) * (tau - iw_8_22)) { replace(-1, rw_8_22); replace(ic_emerge, tij_8_22) }
    if (rw_8_23 > -0.5 && exp(-rw_8_23) <= (kinfect_super * (ti_8 * g_23 + ti_23 * g_8)) * (tau - iw_8_23)) { replace(-1, rw_8_23); replace(ic_emerge, tij_8_23) }
    if (rw_8_24 > -0.5 && exp(-rw_8_24) <= (kinfect_super * (ti_8 * g_24 + ti_24 * g_8)) * (tau - iw_8_24)) { replace(-1, rw_8_24); replace(ic_emerge, tij_8_24) }
    if (rw_8_25 > -0.5 && exp(-rw_8_25) <= (kinfect_super * (ti_8 * g_25 + ti_25 * g_8)) * (tau - iw_8_25)) { replace(-1, rw_8_25); replace(ic_emerge, tij_8_25) }
    if (rw_8_26 > -0.5 && exp(-rw_8_26) <= (kinfect_super * (ti_8 * g_26 + ti_26 * g_8)) * (tau - iw_8_26)) { replace(-1, rw_8_26); replace(ic_emerge, tij_8_26) }
    if (rw_8_27 > -0.5 && exp(-rw_8_27) <= (kinfect_super * (ti_8 * g_27 + ti_27 * g_8)) * (tau - iw_8_27)) { replace(-1, rw_8_27); replace(ic_emerge, tij_8_27) }
    if (rw_8_28 > -0.5 && exp(-rw_8_28) <= (kinfect_super * (ti_8 * g_28 + ti_28 * g_8)) * (tau - iw_8_28)) { replace(-1, rw_8_28); replace(ic_emerge, tij_8_28) }
    if (rw_8_29 > -0.5 && exp(-rw_8_29) <= (kinfect_super * (ti_8 * g_29 + ti_29 * g_8)) * (tau - iw_8_29)) { replace(-1, rw_8_29); replace(ic_emerge, tij_8_29) }
    if (rw_8_30 > -0.5 && exp(-rw_8_30) <= (kinfect_super * (ti_8 * g_30 + ti_30 * g_8)) * (tau - iw_8_30)) { replace(-1, rw_8_30); replace(ic_emerge, tij_8_30) }
    if (rw_8_31 > -0.5 && exp(-rw_8_31) <= (kinfect_super * (ti_8 * g_31 + ti_31 * g_8)) * (tau - iw_8_31)) { replace(-1, rw_8_31); replace(ic_emerge, tij_8_31) }
    if (rw_9_9 > -0.5 && exp(-rw_9_9) <= (kinfect_super * ti_9 * g_9) * (tau - iw_9_9)) { replace(-1, rw_9_9); replace(ic_emerge, tij_9_9) }
    if (rw_9_10 > -0.5 && exp(-rw_9_10) <= (kinfect_super * (ti_9 * g_10 + ti_10 * g_9)) * (tau - iw_9_10)) { replace(-1, rw_9_10); replace(ic_emerge, tij_9_10) }
    if (rw_9_11 > -0.5 && exp(-rw_9_11) <= (kinfect_super * (ti_9 * g_11 + ti_11 * g_9)) * (tau - iw_9_11)) { replace(-1, rw_9_11); replace(ic_emerge, tij_9_11) }
    if (rw_9_12 > -0.5 && exp(-rw_9_12) <= (kinfect_super * (ti_9 * g_12 + ti_12 * g_9)) * (tau - iw_9_12)) { replace(-1, rw_9_12); replace(ic_emerge, tij_9_12) }
    if (rw_9_13 > -0.5 && exp(-rw_9_13) <= (kinfect_super * (ti_9 * g_13 + ti_13 * g_9)) * (tau - iw_9_13)) { replace(-1, rw_9_13); replace(ic_emerge, tij_9_13) }
    if (rw_9_14 > -0.5 && exp(-rw_9_14) <= (kinfect_super * (ti_9 * g_14 + ti_14 * g_9)) * (tau - iw_9_14)) { replace(-1, rw_9_14); replace(ic_emerge, tij_9_14) }
    if (rw_9_15 > -0.5 && exp(-rw_9_15) <= (kinfect_super * (ti_9 * g_15 + ti_15 * g_9)) * (tau - iw_9_15)) { replace(-1, rw_9_15); replace(ic_emerge, tij_9_15) }
    if (rw_9_16 > -0.5 && exp(-rw_9_16) <= (kinfect_super * (ti_9 * g_16 + ti_16 * g_9)) * (tau - iw_9_16)) { replace(-1, rw_9_16); replace(ic_emerge, tij_9_16) }
    if (rw_9_17 > -0.5 && exp(-rw_9_17) <= (kinfect_super * (ti_9 * g_17 + ti_17 * g_9)) * (tau - iw_9_17)) { replace(-1, rw_9_17); replace(ic_emerge, tij_9_17) }
    if (rw_9_18 > -0.5 && exp(-rw_9_18) <= (kinfect_super * (ti_9 * g_18 + ti_18 * g_9)) * (tau - iw_9_18)) { replace(-1, rw_9_18); replace(ic_emerge, tij_9_18) }
    if (rw_9_19 > -0.5 && exp(-rw_9_19) <= (kinfect_super * (ti_9 * g_19 + ti_19 * g_9)) * (tau - iw_9_19)) { replace(-1, rw_9_19); replace(ic_emerge, tij_9_19) }
    if (rw_9_20 > -0.5 && exp(-rw_9_20) <= (kinfect_super * (ti_9 * g_20 + ti_20 * g_9)) * (tau - iw_9_20)) { replace(-1, rw_9_20); replace(ic_emerge, tij_9_20) }
    if (rw_9_21 > -0.5 && exp(-rw_9_21) <= (kinfect_super * (ti_9 * g_21 + ti_21 * g_9)) * (tau - iw_9_21)) { replace(-1, rw_9_21); replace(ic_emerge, tij_9_21) }
    if (rw_9_22 > -0.5 && exp(-rw_9_22) <= (kinfect_super * (ti_9 * g_22 + ti_22 * g_9)) * (tau - iw_9_22)) { replace(-1, rw_9_22); replace(ic_emerge, tij_9_22) }
    if (rw_9_23 > -0.5 && exp(-rw_9_23) <= (kinfect_super * (ti_9 * g_23 + ti_23 * g_9)) * (tau - iw_9_23)) { replace(-1, rw_9_23); replace(ic_emerge, tij_9_23) }
    if (rw_9_24 > -0.5 && exp(-rw_9_24) <= (kinfect_super * (ti_9 * g_24 + ti_24 * g_9)) * (tau - iw_9_24)) { replace(-1, rw_9_24); replace(ic_emerge, tij_9_24) }
    if (rw_9_25 > -0.5 && exp(-rw_9_25) <= (kinfect_super * (ti_9 * g_25 + ti_25 * g_9)) * (tau - iw_9_25)) { replace(-1, rw_9_25); replace(ic_emerge, tij_9_25) }
    if (rw_9_26 > -0.5 && exp(-rw_9_26) <= (kinfect_super * (ti_9 * g_26 + ti_26 * g_9)) * (tau - iw_9_26)) { replace(-1, rw_9_26); replace(ic_emerge, tij_9_26) }
    if (rw_9_27 > -0.5 && exp(-rw_9_27) <= (kinfect_super * (ti_9 * g_27 + ti_27 * g_9)) * (tau - iw_9_27)) { replace(-1, rw_9_27); replace(ic_emerge, tij_9_27) }
    if (rw_9_28 > -0.5 && exp(-rw_9_28) <= (kinfect_super * (ti_9 * g_28 + ti_28 * g_9)) * (tau - iw_9_28)) { replace(-1, rw_9_28); replace(ic_emerge, tij_9_28) }
    if (rw_9_29 > -0.5 && exp(-rw_9_29) <= (kinfect_super * (ti_9 * g_29 + ti_29 * g_9)) * (tau - iw_9_29)) { replace(-1, rw_9_29); replace(ic_emerge, tij_9_29) }
    if (rw_9_30 > -0.5 && exp(-rw_9_30) <= (kinfect_super * (ti_9 * g_30 + ti_30 * g_9)) * (tau - iw_9_30)) { replace(-1, rw_9_30); replace(ic_emerge, tij_9_30) }
    if (rw_9_31 > -0.5 && exp(-rw_9_31) <= (kinfect_super * (ti_9 * g_31 + ti_31 * g_9)) * (tau - iw_9_31)) { replace(-1, rw_9_31); replace(ic_emerge, tij_9_31) }
    if (rw_10_10 > -0.5 && exp(-rw_10_10) <= (kinfect_super * ti_10 * g_10) * (tau - iw_10_10)) { replace(-1, rw_10_10); replace(ic_emerge, tij_10_10) }
    if (rw_10_11 > -0.5 && exp(-rw_10_11) <= (kinfect_super * (ti_10 * g_11 + ti_11 * g_10)) * (tau - iw_10_11)) { replace(-1, rw_10_11); replace(ic_emerge, tij_10_11) }
    if (rw_10_12 > -0.5 && exp(-rw_10_12) <= (kinfect_super * (ti_10 * g_12 + ti_12 * g_10)) * (tau - iw_10_12)) { replace(-1, rw_10_12); replace(ic_emerge, tij_10_12) }
    if (rw_10_13 > -0.5 && exp(-rw_10_13) <= (kinfect_super * (ti_10 * g_13 + ti_13 * g_10)) * (tau - iw_10_13)) { replace(-1, rw_10_13); replace(ic_emerge, tij_10_13) }
    if (rw_10_14 > -0.5 && exp(-rw_10_14) <= (kinfect_super * (ti_10 * g_14 + ti_14 * g_10)) * (tau - iw_10_14)) { replace(-1, rw_10_14); replace(ic_emerge, tij_10_14) }
    if (rw_10_15 > -0.5 && exp(-rw_10_15) <= (kinfect_super * (ti_10 * g_15 + ti_15 * g_10)) * (tau - iw_10_15)) { replace(-1, rw_10_15); replace(ic_emerge, tij_10_15) }
    if (rw_10_16 > -0.5 && exp(-rw_10_16) <= (kinfect_super * (ti_10 * g_16 + ti_16 * g_10)) * (tau - iw_10_16)) { replace(-1, rw_10_16); replace(ic_emerge, tij_10_16) }
    if (rw_10_17 > -0.5 && exp(-rw_10_17) <= (kinfect_super * (ti_10 * g_17 + ti_17 * g_10)) * (tau - iw_10_17)) { replace(-1, rw_10_17); replace(ic_emerge, tij_10_17) }
    if (rw_10_18 > -0.5 && exp(-rw_10_18) <= (kinfect_super * (ti_10 * g_18 + ti_18 * g_10)) * (tau - iw_10_18)) { replace(-1, rw_10_18); replace(ic_emerge, tij_10_18) }
    if (rw_10_19 > -0.5 && exp(-rw_10_19) <= (kinfect_super * (ti_10 * g_19 + ti_19 * g_10)) * (tau - iw_10_19)) { replace(-1, rw_10_19); replace(ic_emerge, tij_10_19) }
    if (rw_10_20 > -0.5 && exp(-rw_10_20) <= (kinfect_super * (ti_10 * g_20 + ti_20 * g_10)) * (tau - iw_10_20)) { replace(-1, rw_10_20); replace(ic_emerge, tij_10_20) }
    if (rw_10_21 > -0.5 && exp(-rw_10_21) <= (kinfect_super * (ti_10 * g_21 + ti_21 * g_10)) * (tau - iw_10_21)) { replace(-1, rw_10_21); replace(ic_emerge, tij_10_21) }
    if (rw_10_22 > -0.5 && exp(-rw_10_22) <= (kinfect_super * (ti_10 * g_22 + ti_22 * g_10)) * (tau - iw_10_22)) { replace(-1, rw_10_22); replace(ic_emerge, tij_10_22) }
    if (rw_10_23 > -0.5 && exp(-rw_10_23) <= (kinfect_super * (ti_10 * g_23 + ti_23 * g_10)) * (tau - iw_10_23)) { replace(-1, rw_10_23); replace(ic_emerge, tij_10_23) }
    if (rw_10_24 > -0.5 && exp(-rw_10_24) <= (kinfect_super * (ti_10 * g_24 + ti_24 * g_10)) * (tau - iw_10_24)) { replace(-1, rw_10_24); replace(ic_emerge, tij_10_24) }
    if (rw_10_25 > -0.5 && exp(-rw_10_25) <= (kinfect_super * (ti_10 * g_25 + ti_25 * g_10)) * (tau - iw_10_25)) { replace(-1, rw_10_25); replace(ic_emerge, tij_10_25) }
    if (rw_10_26 > -0.5 && exp(-rw_10_26) <= (kinfect_super * (ti_10 * g_26 + ti_26 * g_10)) * (tau - iw_10_26)) { replace(-1, rw_10_26); replace(ic_emerge, tij_10_26) }
    if (rw_10_27 > -0.5 && exp(-rw_10_27) <= (kinfect_super * (ti_10 * g_27 + ti_27 * g_10)) * (tau - iw_10_27)) { replace(-1, rw_10_27); replace(ic_emerge, tij_10_27) }
    if (rw_10_28 > -0.5 && exp(-rw_10_28) <= (kinfect_super * (ti_10 * g_28 + ti_28 * g_10)) * (tau - iw_10_28)) { replace(-1, rw_10_28); replace(ic_emerge, tij_10_28) }
    if (rw_10_29 > -0.5 && exp(-rw_10_29) <= (kinfect_super * (ti_10 * g_29 + ti_29 * g_10)) * (tau - iw_10_29)) { replace(-1, rw_10_29); replace(ic_emerge, tij_10_29) }
    if (rw_10_30 > -0.5 && exp(-rw_10_30) <= (kinfect_super * (ti_10 * g_30 + ti_30 * g_10)) * (tau - iw_10_30)) { replace(-1, rw_10_30); replace(ic_emerge, tij_10_30) }
    if (rw_10_31 > -0.5 && exp(-rw_10_31) <= (kinfect_super * (ti_10 * g_31 + ti_31 * g_10)) * (tau - iw_10_31)) { replace(-1, rw_10_31); replace(ic_emerge, tij_10_31) }
    if (rw_11_11 > -0.5 && exp(-rw_11_11) <= (kinfect_super * ti_11 * g_11) * (tau - iw_11_11)) { replace(-1, rw_11_11); replace(ic_emerge, tij_11_11) }
    if (rw_11_12 > -0.5 && exp(-rw_11_12) <= (kinfect_super * (ti_11 * g_12 + ti_12 * g_11)) * (tau - iw_11_12)) { replace(-1, rw_11_12); replace(ic_emerge, tij_11_12) }
    if (rw_11_13 > -0.5 && exp(-rw_11_13) <= (kinfect_super * (ti_11 * g_13 + ti_13 * g_11)) * (tau - iw_11_13)) { replace(-1, rw_11_13); replace(ic_emerge, tij_11_13) }
    if (rw_11_14 > -0.5 && exp(-rw_11_14) <= (kinfect_super * (ti_11 * g_14 + ti_14 * g_11)) * (tau - iw_11_14)) { replace(-1, rw_11_14); replace(ic_emerge, tij_11_14) }
    if (rw_11_15 > -0.5 && exp(-rw_11_15) <= (kinfect_super * (ti_11 * g_15 + ti_15 * g_11)) * (tau - iw_11_15)) { replace(-1, rw_11_15); replace(ic_emerge, tij_11_15) }
    if (rw_11_16 > -0.5 && exp(-rw_11_16) <= (kinfect_super * (ti_11 * g_16 + ti_16 * g_11)) * (tau - iw_11_16)) { replace(-1, rw_11_16); replace(ic_emerge, tij_11_16) }
    if (rw_11_17 > -0.5 && exp(-rw_11_17) <= (kinfect_super * (ti_11 * g_17 + ti_17 * g_11)) * (tau - iw_11_17)) { replace(-1, rw_11_17); replace(ic_emerge, tij_11_17) }
    if (rw_11_18 > -0.5 && exp(-rw_11_18) <= (kinfect_super * (ti_11 * g_18 + ti_18 * g_11)) * (tau - iw_11_18)) { replace(-1, rw_11_18); replace(ic_emerge, tij_11_18) }
    if (rw_11_19 > -0.5 && exp(-rw_11_19) <= (kinfect_super * (ti_11 * g_19 + ti_19 * g_11)) * (tau - iw_11_19)) { replace(-1, rw_11_19); replace(ic_emerge, tij_11_19) }
    if (rw_11_20 > -0.5 && exp(-rw_11_20) <= (kinfect_super * (ti_11 * g_20 + ti_20 * g_11)) * (tau - iw_11_20)) { replace(-1, rw_11_20); replace(ic_emerge, tij_11_20) }
    if (rw_11_21 > -0.5 && exp(-rw_11_21) <= (kinfect_super * (ti_11 * g_21 + ti_21 * g_11)) * (tau - iw_11_21)) { replace(-1, rw_11_21); replace(ic_emerge, tij_11_21) }
    if (rw_11_22 > -0.5 && exp(-rw_11_22) <= (kinfect_super * (ti_11 * g_22 + ti_22 * g_11)) * (tau - iw_11_22)) { replace(-1, rw_11_22); replace(ic_emerge, tij_11_22) }
    if (rw_11_23 > -0.5 && exp(-rw_11_23) <= (kinfect_super * (ti_11 * g_23 + ti_23 * g_11)) * (tau - iw_11_23)) { replace(-1, rw_11_23); replace(ic_emerge, tij_11_23) }
    if (rw_11_24 > -0.5 && exp(-rw_11_24) <= (kinfect_super * (ti_11 * g_24 + ti_24 * g_11)) * (tau - iw_11_24)) { replace(-1, rw_11_24); replace(ic_emerge, tij_11_24) }
    if (rw_11_25 > -0.5 && exp(-rw_11_25) <= (kinfect_super * (ti_11 * g_25 + ti_25 * g_11)) * (tau - iw_11_25)) { replace(-1, rw_11_25); replace(ic_emerge, tij_11_25) }
    if (rw_11_26 > -0.5 && exp(-rw_11_26) <= (kinfect_super * (ti_11 * g_26 + ti_26 * g_11)) * (tau - iw_11_26)) { replace(-1, rw_11_26); replace(ic_emerge, tij_11_26) }
    if (rw_11_27 > -0.5 && exp(-rw_11_27) <= (kinfect_super * (ti_11 * g_27 + ti_27 * g_11)) * (tau - iw_11_27)) { replace(-1, rw_11_27); replace(ic_emerge, tij_11_27) }
    if (rw_11_28 > -0.5 && exp(-rw_11_28) <= (kinfect_super * (ti_11 * g_28 + ti_28 * g_11)) * (tau - iw_11_28)) { replace(-1, rw_11_28); replace(ic_emerge, tij_11_28) }
    if (rw_11_29 > -0.5 && exp(-rw_11_29) <= (kinfect_super * (ti_11 * g_29 + ti_29 * g_11)) * (tau - iw_11_29)) { replace(-1, rw_11_29); replace(ic_emerge, tij_11_29) }
    if (rw_11_30 > -0.5 && exp(-rw_11_30) <= (kinfect_super * (ti_11 * g_30 + ti_30 * g_11)) * (tau - iw_11_30)) { replace(-1, rw_11_30); replace(ic_emerge, tij_11_30) }
    if (rw_11_31 > -0.5 && exp(-rw_11_31) <= (kinfect_super * (ti_11 * g_31 + ti_31 * g_11)) * (tau - iw_11_31)) { replace(-1, rw_11_31); replace(ic_emerge, tij_11_31) }
    if (rw_12_12 > -0.5 && exp(-rw_12_12) <= (kinfect_super * ti_12 * g_12) * (tau - iw_12_12)) { replace(-1, rw_12_12); replace(ic_emerge, tij_12_12) }
    if (rw_12_13 > -0.5 && exp(-rw_12_13) <= (kinfect_super * (ti_12 * g_13 + ti_13 * g_12)) * (tau - iw_12_13)) { replace(-1, rw_12_13); replace(ic_emerge, tij_12_13) }
    if (rw_12_14 > -0.5 && exp(-rw_12_14) <= (kinfect_super * (ti_12 * g_14 + ti_14 * g_12)) * (tau - iw_12_14)) { replace(-1, rw_12_14); replace(ic_emerge, tij_12_14) }
    if (rw_12_15 > -0.5 && exp(-rw_12_15) <= (kinfect_super * (ti_12 * g_15 + ti_15 * g_12)) * (tau - iw_12_15)) { replace(-1, rw_12_15); replace(ic_emerge, tij_12_15) }
    if (rw_12_16 > -0.5 && exp(-rw_12_16) <= (kinfect_super * (ti_12 * g_16 + ti_16 * g_12)) * (tau - iw_12_16)) { replace(-1, rw_12_16); replace(ic_emerge, tij_12_16) }
    if (rw_12_17 > -0.5 && exp(-rw_12_17) <= (kinfect_super * (ti_12 * g_17 + ti_17 * g_12)) * (tau - iw_12_17)) { replace(-1, rw_12_17); replace(ic_emerge, tij_12_17) }
    if (rw_12_18 > -0.5 && exp(-rw_12_18) <= (kinfect_super * (ti_12 * g_18 + ti_18 * g_12)) * (tau - iw_12_18)) { replace(-1, rw_12_18); replace(ic_emerge, tij_12_18) }
    if (rw_12_19 > -0.5 && exp(-rw_12_19) <= (kinfect_super * (ti_12 * g_19 + ti_19 * g_12)) * (tau - iw_12_19)) { replace(-1, rw_12_19); replace(ic_emerge, tij_12_19) }
    if (rw_12_20 > -0.5 && exp(-rw_12_20) <= (kinfect_super * (ti_12 * g_20 + ti_20 * g_12)) * (tau - iw_12_20)) { replace(-1, rw_12_20); replace(ic_emerge, tij_12_20) }
    if (rw_12_21 > -0.5 && exp(-rw_12_21) <= (kinfect_super * (ti_12 * g_21 + ti_21 * g_12)) * (tau - iw_12_21)) { replace(-1, rw_12_21); replace(ic_emerge, tij_12_21) }
    if (rw_12_22 > -0.5 && exp(-rw_12_22) <= (kinfect_super * (ti_12 * g_22 + ti_22 * g_12)) * (tau - iw_12_22)) { replace(-1, rw_12_22); replace(ic_emerge, tij_12_22) }
    if (rw_12_23 > -0.5 && exp(-rw_12_23) <= (kinfect_super * (ti_12 * g_23 + ti_23 * g_12)) * (tau - iw_12_23)) { replace(-1, rw_12_23); replace(ic_emerge, tij_12_23) }
    if (rw_12_24 > -0.5 && exp(-rw_12_24) <= (kinfect_super * (ti_12 * g_24 + ti_24 * g_12)) * (tau - iw_12_24)) { replace(-1, rw_12_24); replace(ic_emerge, tij_12_24) }
    if (rw_12_25 > -0.5 && exp(-rw_12_25) <= (kinfect_super * (ti_12 * g_25 + ti_25 * g_12)) * (tau - iw_12_25)) { replace(-1, rw_12_25); replace(ic_emerge, tij_12_25) }
    if (rw_12_26 > -0.5 && exp(-rw_12_26) <= (kinfect_super * (ti_12 * g_26 + ti_26 * g_12)) * (tau - iw_12_26)) { replace(-1, rw_12_26); replace(ic_emerge, tij_12_26) }
    if (rw_12_27 > -0.5 && exp(-rw_12_27) <= (kinfect_super * (ti_12 * g_27 + ti_27 * g_12)) * (tau - iw_12_27)) { replace(-1, rw_12_27); replace(ic_emerge, tij_12_27) }
    if (rw_12_28 > -0.5 && exp(-rw_12_28) <= (kinfect_super * (ti_12 * g_28 + ti_28 * g_12)) * (tau - iw_12_28)) { replace(-1, rw_12_28); replace(ic_emerge, tij_12_28) }
    if (rw_12_29 > -0.5 && exp(-rw_12_29) <= (kinfect_super * (ti_12 * g_29 + ti_29 * g_12)) * (tau - iw_12_29)) { replace(-1, rw_12_29); replace(ic_emerge, tij_12_29) }
    if (rw_12_30 > -0.5 && exp(-rw_12_30) <= (kinfect_super * (ti_12 * g_30 + ti_30 * g_12)) * (tau - iw_12_30)) { replace(-1, rw_12_30); replace(ic_emerge, tij_12_30) }
    if (rw_12_31 > -0.5 && exp(-rw_12_31) <= (kinfect_super * (ti_12 * g_31 + ti_31 * g_12)) * (tau - iw_12_31)) { replace(-1, rw_12_31); replace(ic_emerge, tij_12_31) }
    if (rw_13_13 > -0.5 && exp(-rw_13_13) <= (kinfect_super * ti_13 * g_13) * (tau - iw_13_13)) { replace(-1, rw_13_13); replace(ic_emerge, tij_13_13) }
    if (rw_13_14 > -0.5 && exp(-rw_13_14) <= (kinfect_super * (ti_13 * g_14 + ti_14 * g_13)) * (tau - iw_13_14)) { replace(-1, rw_13_14); replace(ic_emerge, tij_13_14) }
    if (rw_13_15 > -0.5 && exp(-rw_13_15) <= (kinfect_super * (ti_13 * g_15 + ti_15 * g_13)) * (tau - iw_13_15)) { replace(-1, rw_13_15); replace(ic_emerge, tij_13_15) }
    if (rw_13_16 > -0.5 && exp(-rw_13_16) <= (kinfect_super * (ti_13 * g_16 + ti_16 * g_13)) * (tau - iw_13_16)) { replace(-1, rw_13_16); replace(ic_emerge, tij_13_16) }
    if (rw_13_17 > -0.5 && exp(-rw_13_17) <= (kinfect_super * (ti_13 * g_17 + ti_17 * g_13)) * (tau - iw_13_17)) { replace(-1, rw_13_17); replace(ic_emerge, tij_13_17) }
    if (rw_13_18 > -0.5 && exp(-rw_13_18) <= (kinfect_super * (ti_13 * g_18 + ti_18 * g_13)) * (tau - iw_13_18)) { replace(-1, rw_13_18); replace(ic_emerge, tij_13_18) }
    if (rw_13_19 > -0.5 && exp(-rw_13_19) <= (kinfect_super * (ti_13 * g_19 + ti_19 * g_13)) * (tau - iw_13_19)) { replace(-1, rw_13_19); replace(ic_emerge, tij_13_19) }
    if (rw_13_20 > -0.5 && exp(-rw_13_20) <= (kinfect_super * (ti_13 * g_20 + ti_20 * g_13)) * (tau - iw_13_20)) { replace(-1, rw_13_20); replace(ic_emerge, tij_13_20) }
    if (rw_13_21 > -0.5 && exp(-rw_13_21) <= (kinfect_super * (ti_13 * g_21 + ti_21 * g_13)) * (tau - iw_13_21)) { replace(-1, rw_13_21); replace(ic_emerge, tij_13_21) }
    if (rw_13_22 > -0.5 && exp(-rw_13_22) <= (kinfect_super * (ti_13 * g_22 + ti_22 * g_13)) * (tau - iw_13_22)) { replace(-1, rw_13_22); replace(ic_emerge, tij_13_22) }
    if (rw_13_23 > -0.5 && exp(-rw_13_23) <= (kinfect_super * (ti_13 * g_23 + ti_23 * g_13)) * (tau - iw_13_23)) { replace(-1, rw_13_23); replace(ic_emerge, tij_13_23) }
    if (rw_13_24 > -0.5 && exp(-rw_13_24) <= (kinfect_super * (ti_13 * g_24 + ti_24 * g_13)) * (tau - iw_13_24)) { replace(-1, rw_13_24); replace(ic_emerge, tij_13_24) }
    if (rw_13_25 > -0.5 && exp(-rw_13_25) <= (kinfect_super * (ti_13 * g_25 + ti_25 * g_13)) * (tau - iw_13_25)) { replace(-1, rw_13_25); replace(ic_emerge, tij_13_25) }
    if (rw_13_26 > -0.5 && exp(-rw_13_26) <= (kinfect_super * (ti_13 * g_26 + ti_26 * g_13)) * (tau - iw_13_26)) { replace(-1, rw_13_26); replace(ic_emerge, tij_13_26) }
    if (rw_13_27 > -0.5 && exp(-rw_13_27) <= (kinfect_super * (ti_13 * g_27 + ti_27 * g_13)) * (tau - iw_13_27)) { replace(-1, rw_13_27); replace(ic_emerge, tij_13_27) }
    if (rw_13_28 > -0.5 && exp(-rw_13_28) <= (kinfect_super * (ti_13 * g_28 + ti_28 * g_13)) * (tau - iw_13_28)) { replace(-1, rw_13_28); replace(ic_emerge, tij_13_28) }
    if (rw_13_29 > -0.5 && exp(-rw_13_29) <= (kinfect_super * (ti_13 * g_29 + ti_29 * g_13)) * (tau - iw_13_29)) { replace(-1, rw_13_29); replace(ic_emerge, tij_13_29) }
    if (rw_13_30 > -0.5 && exp(-rw_13_30) <= (kinfect_super * (ti_13 * g_30 + ti_30 * g_13)) * (tau - iw_13_30)) { replace(-1, rw_13_30); replace(ic_emerge, tij_13_30) }
    if (rw_13_31 > -0.5 && exp(-rw_13_31) <= (kinfect_super * (ti_13 * g_31 + ti_31 * g_13)) * (tau - iw_13_31)) { replace(-1, rw_13_31); replace(ic_emerge, tij_13_31) }
    if (rw_14_14 > -0.5 && exp(-rw_14_14) <= (kinfect_super * ti_14 * g_14) * (tau - iw_14_14)) { replace(-1, rw_14_14); replace(ic_emerge, tij_14_14) }
    if (rw_14_15 > -0.5 && exp(-rw_14_15) <= (kinfect_super * (ti_14 * g_15 + ti_15 * g_14)) * (tau - iw_14_15)) { replace(-1, rw_14_15); replace(ic_emerge, tij_14_15) }
    if (rw_14_16 > -0.5 && exp(-rw_14_16) <= (kinfect_super * (ti_14 * g_16 + ti_16 * g_14)) * (tau - iw_14_16)) { replace(-1, rw_14_16); replace(ic_emerge, tij_14_16) }
    if (rw_14_17 > -0.5 && exp(-rw_14_17) <= (kinfect_super * (ti_14 * g_17 + ti_17 * g_14)) * (tau - iw_14_17)) { replace(-1, rw_14_17); replace(ic_emerge, tij_14_17) }
    if (rw_14_18 > -0.5 && exp(-rw_14_18) <= (kinfect_super * (ti_14 * g_18 + ti_18 * g_14)) * (tau - iw_14_18)) { replace(-1, rw_14_18); replace(ic_emerge, tij_14_18) }
    if (rw_14_19 > -0.5 && exp(-rw_14_19) <= (kinfect_super * (ti_14 * g_19 + ti_19 * g_14)) * (tau - iw_14_19)) { replace(-1, rw_14_19); replace(ic_emerge, tij_14_19) }
    if (rw_14_20 > -0.5 && exp(-rw_14_20) <= (kinfect_super * (ti_14 * g_20 + ti_20 * g_14)) * (tau - iw_14_20)) { replace(-1, rw_14_20); replace(ic_emerge, tij_14_20) }
    if (rw_14_21 > -0.5 && exp(-rw_14_21) <= (kinfect_super * (ti_14 * g_21 + ti_21 * g_14)) * (tau - iw_14_21)) { replace(-1, rw_14_21); replace(ic_emerge, tij_14_21) }
    if (rw_14_22 > -0.5 && exp(-rw_14_22) <= (kinfect_super * (ti_14 * g_22 + ti_22 * g_14)) * (tau - iw_14_22)) { replace(-1, rw_14_22); replace(ic_emerge, tij_14_22) }
    if (rw_14_23 > -0.5 && exp(-rw_14_23) <= (kinfect_super * (ti_14 * g_23 + ti_23 * g_14)) * (tau - iw_14_23)) { replace(-1, rw_14_23); replace(ic_emerge, tij_14_23) }
    if (rw_14_24 > -0.5 && exp(-rw_14_24) <= (kinfect_super * (ti_14 * g_24 + ti_24 * g_14)) * (tau - iw_14_24)) { replace(-1, rw_14_24); replace(ic_emerge, tij_14_24) }
    if (rw_14_25 > -0.5 && exp(-rw_14_25) <= (kinfect_super * (ti_14 * g_25 + ti_25 * g_14)) * (tau - iw_14_25)) { replace(-1, rw_14_25); replace(ic_emerge, tij_14_25) }
    if (rw_14_26 > -0.5 && exp(-rw_14_26) <= (kinfect_super * (ti_14 * g_26 + ti_26 * g_14)) * (tau - iw_14_26)) { replace(-1, rw_14_26); replace(ic_emerge, tij_14_26) }
    if (rw_14_27 > -0.5 && exp(-rw_14_27) <= (kinfect_super * (ti_14 * g_27 + ti_27 * g_14)) * (tau - iw_14_27)) { replace(-1, rw_14_27); replace(ic_emerge, tij_14_27) }
    if (rw_14_28 > -0.5 && exp(-rw_14_28) <= (kinfect_super * (ti_14 * g_28 + ti_28 * g_14)) * (tau - iw_14_28)) { replace(-1, rw_14_28); replace(ic_emerge, tij_14_28) }
    if (rw_14_29 > -0.5 && exp(-rw_14_29) <= (kinfect_super * (ti_14 * g_29 + ti_29 * g_14)) * (tau - iw_14_29)) { replace(-1, rw_14_29); replace(ic_emerge, tij_14_29) }
    if (rw_14_30 > -0.5 && exp(-rw_14_30) <= (kinfect_super * (ti_14 * g_30 + ti_30 * g_14)) * (tau - iw_14_30)) { replace(-1, rw_14_30); replace(ic_emerge, tij_14_30) }
    if (rw_14_31 > -0.5 && exp(-rw_14_31) <= (kinfect_super * (ti_14 * g_31 + ti_31 * g_14)) * (tau - iw_14_31)) { replace(-1, rw_14_31); replace(ic_emerge, tij_14_31) }
    if (rw_15_15 > -0.5 && exp(-rw_15_15) <= (kinfect_super * ti_15 * g_15) * (tau - iw_15_15)) { replace(-1, rw_15_15); replace(ic_emerge, tij_15_15) }
    if (rw_15_16 > -0.5 && exp(-rw_15_16) <= (kinfect_super * (ti_15 * g_16 + ti_16 * g_15)) * (tau - iw_15_16)) { replace(-1, rw_15_16); replace(ic_emerge, tij_15_16) }
    if (rw_15_17 > -0.5 && exp(-rw_15_17) <= (kinfect_super * (ti_15 * g_17 + ti_17 * g_15)) * (tau - iw_15_17)) { replace(-1, rw_15_17); replace(ic_emerge, tij_15_17) }
    if (rw_15_18 > -0.5 && exp(-rw_15_18) <= (kinfect_super * (ti_15 * g_18 + ti_18 * g_15)) * (tau - iw_15_18)) { replace(-1, rw_15_18); replace(ic_emerge, tij_15_18) }
    if (rw_15_19 > -0.5 && exp(-rw_15_19) <= (kinfect_super * (ti_15 * g_19 + ti_19 * g_15)) * (tau - iw_15_19)) { replace(-1, rw_15_19); replace(ic_emerge, tij_15_19) }
    if (rw_15_20 > -0.5 && exp(-rw_15_20) <= (kinfect_super * (ti_15 * g_20 + ti_20 * g_15)) * (tau - iw_15_20)) { replace(-1, rw_15_20); replace(ic_emerge, tij_15_20) }
    if (rw_15_21 > -0.5 && exp(-rw_15_21) <= (kinfect_super * (ti_15 * g_21 + ti_21 * g_15)) * (tau - iw_15_21)) { replace(-1, rw_15_21); replace(ic_emerge, tij_15_21) }
    if (rw_15_22 > -0.5 && exp(-rw_15_22) <= (kinfect_super * (ti_15 * g_22 + ti_22 * g_15)) * (tau - iw_15_22)) { replace(-1, rw_15_22); replace(ic_emerge, tij_15_22) }
    if (rw_15_23 > -0.5 && exp(-rw_15_23) <= (kinfect_super * (ti_15 * g_23 + ti_23 * g_15)) * (tau - iw_15_23)) { replace(-1, rw_15_23); replace(ic_emerge, tij_15_23) }
    if (rw_15_24 > -0.5 && exp(-rw_15_24) <= (kinfect_super * (ti_15 * g_24 + ti_24 * g_15)) * (tau - iw_15_24)) { replace(-1, rw_15_24); replace(ic_emerge, tij_15_24) }
    if (rw_15_25 > -0.5 && exp(-rw_15_25) <= (kinfect_super * (ti_15 * g_25 + ti_25 * g_15)) * (tau - iw_15_25)) { replace(-1, rw_15_25); replace(ic_emerge, tij_15_25) }
    if (rw_15_26 > -0.5 && exp(-rw_15_26) <= (kinfect_super * (ti_15 * g_26 + ti_26 * g_15)) * (tau - iw_15_26)) { replace(-1, rw_15_26); replace(ic_emerge, tij_15_26) }
    if (rw_15_27 > -0.5 && exp(-rw_15_27) <= (kinfect_super * (ti_15 * g_27 + ti_27 * g_15)) * (tau - iw_15_27)) { replace(-1, rw_15_27); replace(ic_emerge, tij_15_27) }
    if (rw_15_28 > -0.5 && exp(-rw_15_28) <= (kinfect_super * (ti_15 * g_28 + ti_28 * g_15)) * (tau - iw_15_28)) { replace(-1, rw_15_28); replace(ic_emerge, tij_15_28) }
    if (rw_15_29 > -0.5 && exp(-rw_15_29) <= (kinfect_super * (ti_15 * g_29 + ti_29 * g_15)) * (tau - iw_15_29)) { replace(-1, rw_15_29); replace(ic_emerge, tij_15_29) }
    if (rw_15_30 > -0.5 && exp(-rw_15_30) <= (kinfect_super * (ti_15 * g_30 + ti_30 * g_15)) * (tau - iw_15_30)) { replace(-1, rw_15_30); replace(ic_emerge, tij_15_30) }
    if (rw_15_31 > -0.5 && exp(-rw_15_31) <= (kinfect_super * (ti_15 * g_31 + ti_31 * g_15)) * (tau - iw_15_31)) { replace(-1, rw_15_31); replace(ic_emerge, tij_15_31) }
    if (rw_16_16 > -0.5 && exp(-rw_16_16) <= (kinfect_super * ti_16 * g_16) * (tau - iw_16_16)) { replace(-1, rw_16_16); replace(ic_emerge, tij_16_16) }
    if (rw_16_17 > -0.5 && exp(-rw_16_17) <= (kinfect_super * (ti_16 * g_17 + ti_17 * g_16)) * (tau - iw_16_17)) { replace(-1, rw_16_17); replace(ic_emerge, tij_16_17) }
    if (rw_16_18 > -0.5 && exp(-rw_16_18) <= (kinfect_super * (ti_16 * g_18 + ti_18 * g_16)) * (tau - iw_16_18)) { replace(-1, rw_16_18); replace(ic_emerge, tij_16_18) }
    if (rw_16_19 > -0.5 && exp(-rw_16_19) <= (kinfect_super * (ti_16 * g_19 + ti_19 * g_16)) * (tau - iw_16_19)) { replace(-1, rw_16_19); replace(ic_emerge, tij_16_19) }
    if (rw_16_20 > -0.5 && exp(-rw_16_20) <= (kinfect_super * (ti_16 * g_20 + ti_20 * g_16)) * (tau - iw_16_20)) { replace(-1, rw_16_20); replace(ic_emerge, tij_16_20) }
    if (rw_16_21 > -0.5 && exp(-rw_16_21) <= (kinfect_super * (ti_16 * g_21 + ti_21 * g_16)) * (tau - iw_16_21)) { replace(-1, rw_16_21); replace(ic_emerge, tij_16_21) }
    if (rw_16_22 > -0.5 && exp(-rw_16_22) <= (kinfect_super * (ti_16 * g_22 + ti_22 * g_16)) * (tau - iw_16_22)) { replace(-1, rw_16_22); replace(ic_emerge, tij_16_22) }
    if (rw_16_23 > -0.5 && exp(-rw_16_23) <= (kinfect_super * (ti_16 * g_23 + ti_23 * g_16)) * (tau - iw_16_23)) { replace(-1, rw_16_23); replace(ic_emerge, tij_16_23) }
    if (rw_16_24 > -0.5 && exp(-rw_16_24) <= (kinfect_super * (ti_16 * g_24 + ti_24 * g_16)) * (tau - iw_16_24)) { replace(-1, rw_16_24); replace(ic_emerge, tij_16_24) }
    if (rw_16_25 > -0.5 && exp(-rw_16_25) <= (kinfect_super * (ti_16 * g_25 + ti_25 * g_16)) * (tau - iw_16_25)) { replace(-1, rw_16_25); replace(ic_emerge, tij_16_25) }
    if (rw_16_26 > -0.5 && exp(-rw_16_26) <= (kinfect_super * (ti_16 * g_26 + ti_26 * g_16)) * (tau - iw_16_26)) { replace(-1, rw_16_26); replace(ic_emerge, tij_16_26) }
    if (rw_16_27 > -0.5 && exp(-rw_16_27) <= (kinfect_super * (ti_16 * g_27 + ti_27 * g_16)) * (tau - iw_16_27)) { replace(-1, rw_16_27); replace(ic_emerge, tij_16_27) }
    if (rw_16_28 > -0.5 && exp(-rw_16_28) <= (kinfect_super * (ti_16 * g_28 + ti_28 * g_16)) * (tau - iw_16_28)) { replace(-1, rw_16_28); replace(ic_emerge, tij_16_28) }
    if (rw_16_29 > -0.5 && exp(-rw_16_29) <= (kinfect_super * (ti_16 * g_29 + ti_29 * g_16)) * (tau - iw_16_29)) { replace(-1, rw_16_29); replace(ic_emerge, tij_16_29) }
    if (rw_16_30 > -0.5 && exp(-rw_16_30) <= (kinfect_super * (ti_16 * g_30 + ti_30 * g_16)) * (tau - iw_16_30)) { replace(-1, rw_16_30); replace(ic_emerge, tij_16_30) }
    if (rw_16_31 > -0.5 && exp(-rw_16_31) <= (kinfect_super * (ti_16 * g_31 + ti_31 * g_16)) * (tau - iw_16_31)) { replace(-1, rw_16_31); replace(ic_emerge, tij_16_31) }
    if (rw_17_17 > -0.5 && exp(-rw_17_17) <= (kinfect_super * ti_17 * g_17) * (tau - iw_17_17)) { replace(-1, rw_17_17); replace(ic_emerge, tij_17_17) }
    if (rw_17_18 > -0.5 && exp(-rw_17_18) <= (kinfect_super * (ti_17 * g_18 + ti_18 * g_17)) * (tau - iw_17_18)) { replace(-1, rw_17_18); replace(ic_emerge, tij_17_18) }
    if (rw_17_19 > -0.5 && exp(-rw_17_19) <= (kinfect_super * (ti_17 * g_19 + ti_19 * g_17)) * (tau - iw_17_19)) { replace(-1, rw_17_19); replace(ic_emerge, tij_17_19) }
    if (rw_17_20 > -0.5 && exp(-rw_17_20) <= (kinfect_super * (ti_17 * g_20 + ti_20 * g_17)) * (tau - iw_17_20)) { replace(-1, rw_17_20); replace(ic_emerge, tij_17_20) }
    if (rw_17_21 > -0.5 && exp(-rw_17_21) <= (kinfect_super * (ti_17 * g_21 + ti_21 * g_17)) * (tau - iw_17_21)) { replace(-1, rw_17_21); replace(ic_emerge, tij_17_21) }
    if (rw_17_22 > -0.5 && exp(-rw_17_22) <= (kinfect_super * (ti_17 * g_22 + ti_22 * g_17)) * (tau - iw_17_22)) { replace(-1, rw_17_22); replace(ic_emerge, tij_17_22) }
    if (rw_17_23 > -0.5 && exp(-rw_17_23) <= (kinfect_super * (ti_17 * g_23 + ti_23 * g_17)) * (tau - iw_17_23)) { replace(-1, rw_17_23); replace(ic_emerge, tij_17_23) }
    if (rw_17_24 > -0.5 && exp(-rw_17_24) <= (kinfect_super * (ti_17 * g_24 + ti_24 * g_17)) * (tau - iw_17_24)) { replace(-1, rw_17_24); replace(ic_emerge, tij_17_24) }
    if (rw_17_25 > -0.5 && exp(-rw_17_25) <= (kinfect_super * (ti_17 * g_25 + ti_25 * g_17)) * (tau - iw_17_25)) { replace(-1, rw_17_25); replace(ic_emerge, tij_17_25) }
    if (rw_17_26 > -0.5 && exp(-rw_17_26) <= (kinfect_super * (ti_17 * g_26 + ti_26 * g_17)) * (tau - iw_17_26)) { replace(-1, rw_17_26); replace(ic_emerge, tij_17_26) }
    if (rw_17_27 > -0.5 && exp(-rw_17_27) <= (kinfect_super * (ti_17 * g_27 + ti_27 * g_17)) * (tau - iw_17_27)) { replace(-1, rw_17_27); replace(ic_emerge, tij_17_27) }
    if (rw_17_28 > -0.5 && exp(-rw_17_28) <= (kinfect_super * (ti_17 * g_28 + ti_28 * g_17)) * (tau - iw_17_28)) { replace(-1, rw_17_28); replace(ic_emerge, tij_17_28) }
    if (rw_17_29 > -0.5 && exp(-rw_17_29) <= (kinfect_super * (ti_17 * g_29 + ti_29 * g_17)) * (tau - iw_17_29)) { replace(-1, rw_17_29); replace(ic_emerge, tij_17_29) }
    if (rw_17_30 > -0.5 && exp(-rw_17_30) <= (kinfect_super * (ti_17 * g_30 + ti_30 * g_17)) * (tau - iw_17_30)) { replace(-1, rw_17_30); replace(ic_emerge, tij_17_30) }
    if (rw_17_31 > -0.5 && exp(-rw_17_31) <= (kinfect_super * (ti_17 * g_31 + ti_31 * g_17)) * (tau - iw_17_31)) { replace(-1, rw_17_31); replace(ic_emerge, tij_17_31) }
    if (rw_18_18 > -0.5 && exp(-rw_18_18) <= (kinfect_super * ti_18 * g_18) * (tau - iw_18_18)) { replace(-1, rw_18_18); replace(ic_emerge, tij_18_18) }
    if (rw_18_19 > -0.5 && exp(-rw_18_19) <= (kinfect_super * (ti_18 * g_19 + ti_19 * g_18)) * (tau - iw_18_19)) { replace(-1, rw_18_19); replace(ic_emerge, tij_18_19) }
    if (rw_18_20 > -0.5 && exp(-rw_18_20) <= (kinfect_super * (ti_18 * g_20 + ti_20 * g_18)) * (tau - iw_18_20)) { replace(-1, rw_18_20); replace(ic_emerge, tij_18_20) }
    if (rw_18_21 > -0.5 && exp(-rw_18_21) <= (kinfect_super * (ti_18 * g_21 + ti_21 * g_18)) * (tau - iw_18_21)) { replace(-1, rw_18_21); replace(ic_emerge, tij_18_21) }
    if (rw_18_22 > -0.5 && exp(-rw_18_22) <= (kinfect_super * (ti_18 * g_22 + ti_22 * g_18)) * (tau - iw_18_22)) { replace(-1, rw_18_22); replace(ic_emerge, tij_18_22) }
    if (rw_18_23 > -0.5 && exp(-rw_18_23) <= (kinfect_super * (ti_18 * g_23 + ti_23 * g_18)) * (tau - iw_18_23)) { replace(-1, rw_18_23); replace(ic_emerge, tij_18_23) }
    if (rw_18_24 > -0.5 && exp(-rw_18_24) <= (kinfect_super * (ti_18 * g_24 + ti_24 * g_18)) * (tau - iw_18_24)) { replace(-1, rw_18_24); replace(ic_emerge, tij_18_24) }
    if (rw_18_25 > -0.5 && exp(-rw_18_25) <= (kinfect_super * (ti_18 * g_25 + ti_25 * g_18)) * (tau - iw_18_25)) { replace(-1, rw_18_25); replace(ic_emerge, tij_18_25) }
    if (rw_18_26 > -0.5 && exp(-rw_18_26) <= (kinfect_super * (ti_18 * g_26 + ti_26 * g_18)) * (tau - iw_18_26)) { replace(-1, rw_18_26); replace(ic_emerge, tij_18_26) }
    if (rw_18_27 > -0.5 && exp(-rw_18_27) <= (kinfect_super * (ti_18 * g_27 + ti_27 * g_18)) * (tau - iw_18_27)) { replace(-1, rw_18_27); replace(ic_emerge, tij_18_27) }
    if (rw_18_28 > -0.5 && exp(-rw_18_28) <= (kinfect_super * (ti_18 * g_28 + ti_28 * g_18)) * (tau - iw_18_28)) { replace(-1, rw_18_28); replace(ic_emerge, tij_18_28) }
    if (rw_18_29 > -0.5 && exp(-rw_18_29) <= (kinfect_super * (ti_18 * g_29 + ti_29 * g_18)) * (tau - iw_18_29)) { replace(-1, rw_18_29); replace(ic_emerge, tij_18_29) }
    if (rw_18_30 > -0.5 && exp(-rw_18_30) <= (kinfect_super * (ti_18 * g_30 + ti_30 * g_18)) * (tau - iw_18_30)) { replace(-1, rw_18_30); replace(ic_emerge, tij_18_30) }
    if (rw_18_31 > -0.5 && exp(-rw_18_31) <= (kinfect_super * (ti_18 * g_31 + ti_31 * g_18)) * (tau - iw_18_31)) { replace(-1, rw_18_31); replace(ic_emerge, tij_18_31) }
    if (rw_19_19 > -0.5 && exp(-rw_19_19) <= (kinfect_super * ti_19 * g_19) * (tau - iw_19_19)) { replace(-1, rw_19_19); replace(ic_emerge, tij_19_19) }
    if (rw_19_20 > -0.5 && exp(-rw_19_20) <= (kinfect_super * (ti_19 * g_20 + ti_20 * g_19)) * (tau - iw_19_20)) { replace(-1, rw_19_20); replace(ic_emerge, tij_19_20) }
    if (rw_19_21 > -0.5 && exp(-rw_19_21) <= (kinfect_super * (ti_19 * g_21 + ti_21 * g_19)) * (tau - iw_19_21)) { replace(-1, rw_19_21); replace(ic_emerge, tij_19_21) }
    if (rw_19_22 > -0.5 && exp(-rw_19_22) <= (kinfect_super * (ti_19 * g_22 + ti_22 * g_19)) * (tau - iw_19_22)) { replace(-1, rw_19_22); replace(ic_emerge, tij_19_22) }
    if (rw_19_23 > -0.5 && exp(-rw_19_23) <= (kinfect_super * (ti_19 * g_23 + ti_23 * g_19)) * (tau - iw_19_23)) { replace(-1, rw_19_23); replace(ic_emerge, tij_19_23) }
    if (rw_19_24 > -0.5 && exp(-rw_19_24) <= (kinfect_super * (ti_19 * g_24 + ti_24 * g_19)) * (tau - iw_19_24)) { replace(-1, rw_19_24); replace(ic_emerge, tij_19_24) }
    if (rw_19_25 > -0.5 && exp(-rw_19_25) <= (kinfect_super * (ti_19 * g_25 + ti_25 * g_19)) * (tau - iw_19_25)) { replace(-1, rw_19_25); replace(ic_emerge, tij_19_25) }
    if (rw_19_26 > -0.5 && exp(-rw_19_26) <= (kinfect_super * (ti_19 * g_26 + ti_26 * g_19)) * (tau - iw_19_26)) { replace(-1, rw_19_26); replace(ic_emerge, tij_19_26) }
    if (rw_19_27 > -0.5 && exp(-rw_19_27) <= (kinfect_super * (ti_19 * g_27 + ti_27 * g_19)) * (tau - iw_19_27)) { replace(-1, rw_19_27); replace(ic_emerge, tij_19_27) }
    if (rw_19_28 > -0.5 && exp(-rw_19_28) <= (kinfect_super * (ti_19 * g_28 + ti_28 * g_19)) * (tau - iw_19_28)) { replace(-1, rw_19_28); replace(ic_emerge, tij_19_28) }
    if (rw_19_29 > -0.5 && exp(-rw_19_29) <= (kinfect_super * (ti_19 * g_29 + ti_29 * g_19)) * (tau - iw_19_29)) { replace(-1, rw_19_29); replace(ic_emerge, tij_19_29) }
    if (rw_19_30 > -0.5 && exp(-rw_19_30) <= (kinfect_super * (ti_19 * g_30 + ti_30 * g_19)) * (tau - iw_19_30)) { replace(-1, rw_19_30); replace(ic_emerge, tij_19_30) }
    if (rw_19_31 > -0.5 && exp(-rw_19_31) <= (kinfect_super * (ti_19 * g_31 + ti_31 * g_19)) * (tau - iw_19_31)) { replace(-1, rw_19_31); replace(ic_emerge, tij_19_31) }
    if (rw_20_20 > -0.5 && exp(-rw_20_20) <= (kinfect_super * ti_20 * g_20) * (tau - iw_20_20)) { replace(-1, rw_20_20); replace(ic_emerge, tij_20_20) }
    if (rw_20_21 > -0.5 && exp(-rw_20_21) <= (kinfect_super * (ti_20 * g_21 + ti_21 * g_20)) * (tau - iw_20_21)) { replace(-1, rw_20_21); replace(ic_emerge, tij_20_21) }
    if (rw_20_22 > -0.5 && exp(-rw_20_22) <= (kinfect_super * (ti_20 * g_22 + ti_22 * g_20)) * (tau - iw_20_22)) { replace(-1, rw_20_22); replace(ic_emerge, tij_20_22) }
    if (rw_20_23 > -0.5 && exp(-rw_20_23) <= (kinfect_super * (ti_20 * g_23 + ti_23 * g_20)) * (tau - iw_20_23)) { replace(-1, rw_20_23); replace(ic_emerge, tij_20_23) }
    if (rw_20_24 > -0.5 && exp(-rw_20_24) <= (kinfect_super * (ti_20 * g_24 + ti_24 * g_20)) * (tau - iw_20_24)) { replace(-1, rw_20_24); replace(ic_emerge, tij_20_24) }
    if (rw_20_25 > -0.5 && exp(-rw_20_25) <= (kinfect_super * (ti_20 * g_25 + ti_25 * g_20)) * (tau - iw_20_25)) { replace(-1, rw_20_25); replace(ic_emerge, tij_20_25) }
    if (rw_20_26 > -0.5 && exp(-rw_20_26) <= (kinfect_super * (ti_20 * g_26 + ti_26 * g_20)) * (tau - iw_20_26)) { replace(-1, rw_20_26); replace(ic_emerge, tij_20_26) }
    if (rw_20_27 > -0.5 && exp(-rw_20_27) <= (kinfect_super * (ti_20 * g_27 + ti_27 * g_20)) * (tau - iw_20_27)) { replace(-1, rw_20_27); replace(ic_emerge, tij_20_27) }
    if (rw_20_28 > -0.5 && exp(-rw_20_28) <= (kinfect_super * (ti_20 * g_28 + ti_28 * g_20)) * (tau - iw_20_28)) { replace(-1, rw_20_28); replace(ic_emerge, tij_20_28) }
    if (rw_20_29 > -0.5 && exp(-rw_20_29) <= (kinfect_super * (ti_20 * g_29 + ti_29 * g_20)) * (tau - iw_20_29)) { replace(-1, rw_20_29); replace(ic_emerge, tij_20_29) }
    if (rw_20_30 > -0.5 && exp(-rw_20_30) <= (kinfect_super * (ti_20 * g_30 + ti_30 * g_20)) * (tau - iw_20_30)) { replace(-1, rw_20_30); replace(ic_emerge, tij_20_30) }
    if (rw_20_31 > -0.5 && exp(-rw_20_31) <= (kinfect_super * (ti_20 * g_31 + ti_31 * g_20)) * (tau - iw_20_31)) { replace(-1, rw_20_31); replace(ic_emerge, tij_20_31) }
    if (rw_21_21 > -0.5 && exp(-rw_21_21) <= (kinfect_super * ti_21 * g_21) * (tau - iw_21_21)) { replace(-1, rw_21_21); replace(ic_emerge, tij_21_21) }
    if (rw_21_22 > -0.5 && exp(-rw_21_22) <= (kinfect_super * (ti_21 * g_22 + ti_22 * g_21)) * (tau - iw_21_22)) { replace(-1, rw_21_22); replace(ic_emerge, tij_21_22) }
    if (rw_21_23 > -0.5 && exp(-rw_21_23) <= (kinfect_super * (ti_21 * g_23 + ti_23 * g_21)) * (tau - iw_21_23)) { replace(-1, rw_21_23); replace(ic_emerge, tij_21_23) }
    if (rw_21_24 > -0.5 && exp(-rw_21_24) <= (kinfect_super * (ti_21 * g_24 + ti_24 * g_21)) * (tau - iw_21_24)) { replace(-1, rw_21_24); replace(ic_emerge, tij_21_24) }
    if (rw_21_25 > -0.5 && exp(-rw_21_25) <= (kinfect_super * (ti_21 * g_25 + ti_25 * g_21)) * (tau - iw_21_25)) { replace(-1, rw_21_25); replace(ic_emerge, tij_21_25) }
    if (rw_21_26 > -0.5 && exp(-rw_21_26) <= (kinfect_super * (ti_21 * g_26 + ti_26 * g_21)) * (tau - iw_21_26)) { replace(-1, rw_21_26); replace(ic_emerge, tij_21_26) }
    if (rw_21_27 > -0.5 && exp(-rw_21_27) <= (kinfect_super * (ti_21 * g_27 + ti_27 * g_21)) * (tau - iw_21_27)) { replace(-1, rw_21_27); replace(ic_emerge, tij_21_27) }
    if (rw_21_28 > -0.5 && exp(-rw_21_28) <= (kinfect_super * (ti_21 * g_28 + ti_28 * g_21)) * (tau - iw_21_28)) { replace(-1, rw_21_28); replace(ic_emerge, tij_21_28) }
    if (rw_21_29 > -0.5 && exp(-rw_21_29) <= (kinfect_super * (ti_21 * g_29 + ti_29 * g_21)) * (tau - iw_21_29)) { replace(-1, rw_21_29); replace(ic_emerge, tij_21_29) }
    if (rw_21_30 > -0.5 && exp(-rw_21_30) <= (kinfect_super * (ti_21 * g_30 + ti_30 * g_21)) * (tau - iw_21_30)) { replace(-1, rw_21_30); replace(ic_emerge, tij_21_30) }
    if (rw_21_31 > -0.5 && exp(-rw_21_31) <= (kinfect_super * (ti_21 * g_31 + ti_31 * g_21)) * (tau - iw_21_31)) { replace(-1, rw_21_31); replace(ic_emerge, tij_21_31) }
    if (rw_22_22 > -0.5 && exp(-rw_22_22) <= (kinfect_super * ti_22 * g_22) * (tau - iw_22_22)) { replace(-1, rw_22_22); replace(ic_emerge, tij_22_22) }
    if (rw_22_23 > -0.5 && exp(-rw_22_23) <= (kinfect_super * (ti_22 * g_23 + ti_23 * g_22)) * (tau - iw_22_23)) { replace(-1, rw_22_23); replace(ic_emerge, tij_22_23) }
    if (rw_22_24 > -0.5 && exp(-rw_22_24) <= (kinfect_super * (ti_22 * g_24 + ti_24 * g_22)) * (tau - iw_22_24)) { replace(-1, rw_22_24); replace(ic_emerge, tij_22_24) }
    if (rw_22_25 > -0.5 && exp(-rw_22_25) <= (kinfect_super * (ti_22 * g_25 + ti_25 * g_22)) * (tau - iw_22_25)) { replace(-1, rw_22_25); replace(ic_emerge, tij_22_25) }
    if (rw_22_26 > -0.5 && exp(-rw_22_26) <= (kinfect_super * (ti_22 * g_26 + ti_26 * g_22)) * (tau - iw_22_26)) { replace(-1, rw_22_26); replace(ic_emerge, tij_22_26) }
    if (rw_22_27 > -0.5 && exp(-rw_22_27) <= (kinfect_super * (ti_22 * g_27 + ti_27 * g_22)) * (tau - iw_22_27)) { replace(-1, rw_22_27); replace(ic_emerge, tij_22_27) }
    if (rw_22_28 > -0.5 && exp(-rw_22_28) <= (kinfect_super * (ti_22 * g_28 + ti_28 * g_22)) * (tau - iw_22_28)) { replace(-1, rw_22_28); replace(ic_emerge, tij_22_28) }
    if (rw_22_29 > -0.5 && exp(-rw_22_29) <= (kinfect_super * (ti_22 * g_29 + ti_29 * g_22)) * (tau - iw_22_29)) { replace(-1, rw_22_29); replace(ic_emerge, tij_22_29) }
    if (rw_22_30 > -0.5 && exp(-rw_22_30) <= (kinfect_super * (ti_22 * g_30 + ti_30 * g_22)) * (tau - iw_22_30)) { replace(-1, rw_22_30); replace(ic_emerge, tij_22_30) }
    if (rw_22_31 > -0.5 && exp(-rw_22_31) <= (kinfect_super * (ti_22 * g_31 + ti_31 * g_22)) * (tau - iw_22_31)) { replace(-1, rw_22_31); replace(ic_emerge, tij_22_31) }
    if (rw_23_23 > -0.5 && exp(-rw_23_23) <= (kinfect_super * ti_23 * g_23) * (tau - iw_23_23)) { replace(-1, rw_23_23); replace(ic_emerge, tij_23_23) }
    if (rw_23_24 > -0.5 && exp(-rw_23_24) <= (kinfect_super * (ti_23 * g_24 + ti_24 * g_23)) * (tau - iw_23_24)) { replace(-1, rw_23_24); replace(ic_emerge, tij_23_24) }
    if (rw_23_25 > -0.5 && exp(-rw_23_25) <= (kinfect_super * (ti_23 * g_25 + ti_25 * g_23)) * (tau - iw_23_25)) { replace(-1, rw_23_25); replace(ic_emerge, tij_23_25) }
    if (rw_23_26 > -0.5 && exp(-rw_23_26) <= (kinfect_super * (ti_23 * g_26 + ti_26 * g_23)) * (tau - iw_23_26)) { replace(-1, rw_23_26); replace(ic_emerge, tij_23_26) }
    if (rw_23_27 > -0.5 && exp(-rw_23_27) <= (kinfect_super * (ti_23 * g_27 + ti_27 * g_23)) * (tau - iw_23_27)) { replace(-1, rw_23_27); replace(ic_emerge, tij_23_27) }
    if (rw_23_28 > -0.5 && exp(-rw_23_28) <= (kinfect_super * (ti_23 * g_28 + ti_28 * g_23)) * (tau - iw_23_28)) { replace(-1, rw_23_28); replace(ic_emerge, tij_23_28) }
    if (rw_23_29 > -0.5 && exp(-rw_23_29) <= (kinfect_super * (ti_23 * g_29 + ti_29 * g_23)) * (tau - iw_23_29)) { replace(-1, rw_23_29); replace(ic_emerge, tij_23_29) }
    if (rw_23_30 > -0.5 && exp(-rw_23_30) <= (kinfect_super * (ti_23 * g_30 + ti_30 * g_23)) * (tau - iw_23_30)) { replace(-1, rw_23_30); replace(ic_emerge, tij_23_30) }
    if (rw_23_31 > -0.5 && exp(-rw_23_31) <= (kinfect_super * (ti_23 * g_31 + ti_31 * g_23)) * (tau - iw_23_31)) { replace(-1, rw_23_31); replace(ic_emerge, tij_23_31) }
    if (rw_24_24 > -0.5 && exp(-rw_24_24) <= (kinfect_super * ti_24 * g_24) * (tau - iw_24_24)) { replace(-1, rw_24_24); replace(ic_emerge, tij_24_24) }
    if (rw_24_25 > -0.5 && exp(-rw_24_25) <= (kinfect_super * (ti_24 * g_25 + ti_25 * g_24)) * (tau - iw_24_25)) { replace(-1, rw_24_25); replace(ic_emerge, tij_24_25) }
    if (rw_24_26 > -0.5 && exp(-rw_24_26) <= (kinfect_super * (ti_24 * g_26 + ti_26 * g_24)) * (tau - iw_24_26)) { replace(-1, rw_24_26); replace(ic_emerge, tij_24_26) }
    if (rw_24_27 > -0.5 && exp(-rw_24_27) <= (kinfect_super * (ti_24 * g_27 + ti_27 * g_24)) * (tau - iw_24_27)) { replace(-1, rw_24_27); replace(ic_emerge, tij_24_27) }
    if (rw_24_28 > -0.5 && exp(-rw_24_28) <= (kinfect_super * (ti_24 * g_28 + ti_28 * g_24)) * (tau - iw_24_28)) { replace(-1, rw_24_28); replace(ic_emerge, tij_24_28) }
    if (rw_24_29 > -0.5 && exp(-rw_24_29) <= (kinfect_super * (ti_24 * g_29 + ti_29 * g_24)) * (tau - iw_24_29)) { replace(-1, rw_24_29); replace(ic_emerge, tij_24_29) }
    if (rw_24_30 > -0.5 && exp(-rw_24_30) <= (kinfect_super * (ti_24 * g_30 + ti_30 * g_24)) * (tau - iw_24_30)) { replace(-1, rw_24_30); replace(ic_emerge, tij_24_30) }
    if (rw_24_31 > -0.5 && exp(-rw_24_31) <= (kinfect_super * (ti_24 * g_31 + ti_31 * g_24)) * (tau - iw_24_31)) { replace(-1, rw_24_31); replace(ic_emerge, tij_24_31) }
    if (rw_25_25 > -0.5 && exp(-rw_25_25) <= (kinfect_super * ti_25 * g_25) * (tau - iw_25_25)) { replace(-1, rw_25_25); replace(ic_emerge, tij_25_25) }
    if (rw_25_26 > -0.5 && exp(-rw_25_26) <= (kinfect_super * (ti_25 * g_26 + ti_26 * g_25)) * (tau - iw_25_26)) { replace(-1, rw_25_26); replace(ic_emerge, tij_25_26) }
    if (rw_25_27 > -0.5 && exp(-rw_25_27) <= (kinfect_super * (ti_25 * g_27 + ti_27 * g_25)) * (tau - iw_25_27)) { replace(-1, rw_25_27); replace(ic_emerge, tij_25_27) }
    if (rw_25_28 > -0.5 && exp(-rw_25_28) <= (kinfect_super * (ti_25 * g_28 + ti_28 * g_25)) * (tau - iw_25_28)) { replace(-1, rw_25_28); replace(ic_emerge, tij_25_28) }
    if (rw_25_29 > -0.5 && exp(-rw_25_29) <= (kinfect_super * (ti_25 * g_29 + ti_29 * g_25)) * (tau - iw_25_29)) { replace(-1, rw_25_29); replace(ic_emerge, tij_25_29) }
    if (rw_25_30 > -0.5 && exp(-rw_25_30) <= (kinfect_super * (ti_25 * g_30 + ti_30 * g_25)) * (tau - iw_25_30)) { replace(-1, rw_25_30); replace(ic_emerge, tij_25_30) }
    if (rw_25_31 > -0.5 && exp(-rw_25_31) <= (kinfect_super * (ti_25 * g_31 + ti_31 * g_25)) * (tau - iw_25_31)) { replace(-1, rw_25_31); replace(ic_emerge, tij_25_31) }
    if (rw_26_26 > -0.5 && exp(-rw_26_26) <= (kinfect_super * ti_26 * g_26) * (tau - iw_26_26)) { replace(-1, rw_26_26); replace(ic_emerge, tij_26_26) }
    if (rw_26_27 > -0.5 && exp(-rw_26_27) <= (kinfect_super * (ti_26 * g_27 + ti_27 * g_26)) * (tau - iw_26_27)) { replace(-1, rw_26_27); replace(ic_emerge, tij_26_27) }
    if (rw_26_28 > -0.5 && exp(-rw_26_28) <= (kinfect_super * (ti_26 * g_28 + ti_28 * g_26)) * (tau - iw_26_28)) { replace(-1, rw_26_28); replace(ic_emerge, tij_26_28) }
    if (rw_26_29 > -0.5 && exp(-rw_26_29) <= (kinfect_super * (ti_26 * g_29 + ti_29 * g_26)) * (tau - iw_26_29)) { replace(-1, rw_26_29); replace(ic_emerge, tij_26_29) }
    if (rw_26_30 > -0.5 && exp(-rw_26_30) <= (kinfect_super * (ti_26 * g_30 + ti_30 * g_26)) * (tau - iw_26_30)) { replace(-1, rw_26_30); replace(ic_emerge, tij_26_30) }
    if (rw_26_31 > -0.5 && exp(-rw_26_31) <= (kinfect_super * (ti_26 * g_31 + ti_31 * g_26)) * (tau - iw_26_31)) { replace(-1, rw_26_31); replace(ic_emerge, tij_26_31) }
    if (rw_27_27 > -0.5 && exp(-rw_27_27) <= (kinfect_super * ti_27 * g_27) * (tau - iw_27_27)) { replace(-1, rw_27_27); replace(ic_emerge, tij_27_27) }
    if (rw_27_28 > -0.5 && exp(-rw_27_28) <= (kinfect_super * (ti_27 * g_28 + ti_28 * g_27)) * (tau - iw_27_28)) { replace(-1, rw_27_28); replace(ic_emerge, tij_27_28) }
    if (rw_27_29 > -0.5 && exp(-rw_27_29) <= (kinfect_super * (ti_27 * g_29 + ti_29 * g_27)) * (tau - iw_27_29)) { replace(-1, rw_27_29); replace(ic_emerge, tij_27_29) }
    if (rw_27_30 > -0.5 && exp(-rw_27_30) <= (kinfect_super * (ti_27 * g_30 + ti_30 * g_27)) * (tau - iw_27_30)) { replace(-1, rw_27_30); replace(ic_emerge, tij_27_30) }
    if (rw_27_31 > -0.5 && exp(-rw_27_31) <= (kinfect_super * (ti_27 * g_31 + ti_31 * g_27)) * (tau - iw_27_31)) { replace(-1, rw_27_31); replace(ic_emerge, tij_27_31) }
    if (rw_28_28 > -0.5 && exp(-rw_28_28) <= (kinfect_super * ti_28 * g_28) * (tau - iw_28_28)) { replace(-1, rw_28_28); replace(ic_emerge, tij_28_28) }
    if (rw_28_29 > -0.5 && exp(-rw_28_29) <= (kinfect_super * (ti_28 * g_29 + ti_29 * g_28)) * (tau - iw_28_29)) { replace(-1, rw_28_29); replace(ic_emerge, tij_28_29) }
    if (rw_28_30 > -0.5 && exp(-rw_28_30) <= (kinfect_super * (ti_28 * g_30 + ti_30 * g_28)) * (tau - iw_28_30)) { replace(-1, rw_28_30); replace(ic_emerge, tij_28_30) }
    if (rw_28_31 > -0.5 && exp(-rw_28_31) <= (kinfect_super * (ti_28 * g_31 + ti_31 * g_28)) * (tau - iw_28_31)) { replace(-1, rw_28_31); replace(ic_emerge, tij_28_31) }
    if (rw_29_29 > -0.5 && exp(-rw_29_29) <= (kinfect_super * ti_29 * g_29) * (tau - iw_29_29)) { replace(-1, rw_29_29); replace(ic_emerge, tij_29_29) }
    if (rw_29_30 > -0.5 && exp(-rw_29_30) <= (kinfect_super * (ti_29 * g_30 + ti_30 * g_29)) * (tau - iw_29_30)) { replace(-1, rw_29_30); replace(ic_emerge, tij_29_30) }
    if (rw_29_31 > -0.5 && exp(-rw_29_31) <= (kinfect_super * (ti_29 * g_31 + ti_31 * g_29)) * (tau - iw_29_31)) { replace(-1, rw_29_31); replace(ic_emerge, tij_29_31) }
    if (rw_30_30 > -0.5 && exp(-rw_30_30) <= (kinfect_super * ti_30 * g_30) * (tau - iw_30_30)) { replace(-1, rw_30_30); replace(ic_emerge, tij_30_30) }
    if (rw_30_31 > -0.5 && exp(-rw_30_31) <= (kinfect_super * (ti_30 * g_31 + ti_31 * g_30)) * (tau - iw_30_31)) { replace(-1, rw_30_31); replace(ic_emerge, tij_30_31) }
    if (rw_31_31 > -0.5 && exp(-rw_31_31) <= (kinfect_super * ti_31 * g_31) * (tau - iw_31_31)) { replace(-1, rw_31_31); replace(ic_emerge, tij_31_31) }

    # ---- counter state and initial conditions ----
    d/dt(kpass) <- 0
    kpass(0) <- 1  # 1-based passage counter (non-zero init keeps the dead-state check happy; moved only by replace())
    target(0) <- target0
    v_0_0(0) <- virus0

    # ---- outputs ----
    Vhom_m0 <- v_0_0
    Vhom_m1 <- v_1_1 + v_2_2 + v_4_4 + v_8_8 + v_16_16
    Vhom_m2 <- v_3_3 + v_5_5 + v_6_6 + v_9_9 + v_10_10 + v_12_12 + v_17_17 + v_18_18 + v_20_20 + v_24_24
    Vhom_m3 <- v_7_7 + v_11_11 + v_13_13 + v_14_14 + v_19_19 + v_21_21 + v_22_22 + v_25_25 + v_26_26 + v_28_28
    Vhom_m4 <- v_15_15 + v_23_23 + v_27_27 + v_29_29 + v_30_30
    Vhom_m5 <- v_31_31
    Tinf <- ti_0 + ti_1 + ti_2 + ti_3 + ti_4 + ti_5 + ti_6 + ti_7 + ti_8 + ti_9 + ti_10 + ti_11 + ti_12 + ti_13 + ti_14 + ti_15 + ti_16 + ti_17 + ti_18 + ti_19 + ti_20 + ti_21 + ti_22 + ti_23 + ti_24 + ti_25 + ti_26 + ti_27 + ti_28 + ti_29 + ti_30 + ti_31
    Vinf <- Vtot
    Tuninf <- target
    emerged_full <- (rw_31 < -0.5)   # 1 once the fully-resistant genome has emerged (time = W)
    emerged_m1 <- ((rw_1 < -0.5) + (rw_2 < -0.5) + (rw_4 < -0.5) + (rw_8 < -0.5) + (rw_16 < -0.5)) > 0.5
    emerged_m2 <- ((rw_3 < -0.5) + (rw_5 < -0.5) + (rw_6 < -0.5) + (rw_9 < -0.5) + (rw_10 < -0.5) + (rw_12 < -0.5) + (rw_17 < -0.5) + (rw_18 < -0.5) + (rw_20 < -0.5) + (rw_24 < -0.5)) > 0.5
    emerged_m3 <- ((rw_7 < -0.5) + (rw_11 < -0.5) + (rw_13 < -0.5) + (rw_14 < -0.5) + (rw_19 < -0.5) + (rw_21 < -0.5) + (rw_22 < -0.5) + (rw_25 < -0.5) + (rw_26 < -0.5) + (rw_28 < -0.5)) > 0.5
    emerged_m4 <- ((rw_15 < -0.5) + (rw_23 < -0.5) + (rw_27 < -0.5) + (rw_29 < -0.5) + (rw_30 < -0.5)) > 0.5
    emerged_m5 <- ((rw_31 < -0.5)) > 0.5
  })
}
