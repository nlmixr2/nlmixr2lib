Arora_2009_tipranavir_n4_qsp <- function() {
  description <- "QSP. Deterministic HIV-1 viral-dynamics and resistance-evolution model for a protease inhibitor with a genetic barrier of n = 4 resistance mutations (Arora 2009), applied to tipranavir in-vitro serial-passage experiments. All 2^4 = 16 viral genomes (each a binary string over 4 resistance loci), their singly- and doubly-infected host cells and homozygous/heterozygous virions are enumerated explicitly (Eqs 1-9), with mutation and recombination between loci setting the reverse-transcription probabilities. The paper's defining mechanism is the expected waiting time for the first stochastic appearance of each genome: a Heaviside gate turns on production of an infected-cell state only once the running waiting-time estimate (continuous ODE form of Text S1; emergence when exp(-R_i) <= r_i*(tau - I_i)) drops below the within-passage elapsed time, and the estimate is reset for unemerged genomes at each 3.5-day passage. W, the waiting time for the fully-resistant genome, is output as emerged_full. Simulation only (no residual error, no between-subject variability). Solve with rxSolve(..., method = 'dop853') over a dense time grid (dt_check day) so the emergence and passage-reset checkpoints fire; the n = 4 model has 595 ODE states."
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
      analyte = "cells singly infected by provirus genome 0000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_1 = list(
      analyte = "cells singly infected by provirus genome 0001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_2 = list(
      analyte = "cells singly infected by provirus genome 0010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_3 = list(
      analyte = "cells singly infected by provirus genome 0011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_4 = list(
      analyte = "cells singly infected by provirus genome 0100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_5 = list(
      analyte = "cells singly infected by provirus genome 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_6 = list(
      analyte = "cells singly infected by provirus genome 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_7 = list(
      analyte = "cells singly infected by provirus genome 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_8 = list(
      analyte = "cells singly infected by provirus genome 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_9 = list(
      analyte = "cells singly infected by provirus genome 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_10 = list(
      analyte = "cells singly infected by provirus genome 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_11 = list(
      analyte = "cells singly infected by provirus genome 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_12 = list(
      analyte = "cells singly infected by provirus genome 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_13 = list(
      analyte = "cells singly infected by provirus genome 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_14 = list(
      analyte = "cells singly infected by provirus genome 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    ti_15 = list(
      analyte = "cells singly infected by provirus genome 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_0 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_1 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_2 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_3 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_4 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_5 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_6 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_7 = list(
      analyte = "cells doubly infected by proviruses 0000 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_8 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_9 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_10 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_11 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_12 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_13 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_14 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_0_15 = list(
      analyte = "cells doubly infected by proviruses 0000 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_1 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_2 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_3 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_4 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_5 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_6 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_7 = list(
      analyte = "cells doubly infected by proviruses 0001 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_8 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_9 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_10 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_11 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_12 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_13 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_14 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_1_15 = list(
      analyte = "cells doubly infected by proviruses 0001 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_2 = list(
      analyte = "cells doubly infected by proviruses 0010 and 0010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_3 = list(
      analyte = "cells doubly infected by proviruses 0010 and 0011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_4 = list(
      analyte = "cells doubly infected by proviruses 0010 and 0100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_5 = list(
      analyte = "cells doubly infected by proviruses 0010 and 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_6 = list(
      analyte = "cells doubly infected by proviruses 0010 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_7 = list(
      analyte = "cells doubly infected by proviruses 0010 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_8 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_9 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_10 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_11 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_12 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_13 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_14 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_2_15 = list(
      analyte = "cells doubly infected by proviruses 0010 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_3 = list(
      analyte = "cells doubly infected by proviruses 0011 and 0011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_4 = list(
      analyte = "cells doubly infected by proviruses 0011 and 0100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_5 = list(
      analyte = "cells doubly infected by proviruses 0011 and 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_6 = list(
      analyte = "cells doubly infected by proviruses 0011 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_7 = list(
      analyte = "cells doubly infected by proviruses 0011 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_8 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_9 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_10 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_11 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_12 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_13 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_14 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_3_15 = list(
      analyte = "cells doubly infected by proviruses 0011 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_4 = list(
      analyte = "cells doubly infected by proviruses 0100 and 0100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_5 = list(
      analyte = "cells doubly infected by proviruses 0100 and 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_6 = list(
      analyte = "cells doubly infected by proviruses 0100 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_7 = list(
      analyte = "cells doubly infected by proviruses 0100 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_8 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_9 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_10 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_11 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_12 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_13 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_14 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_4_15 = list(
      analyte = "cells doubly infected by proviruses 0100 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_5 = list(
      analyte = "cells doubly infected by proviruses 0101 and 0101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_6 = list(
      analyte = "cells doubly infected by proviruses 0101 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_7 = list(
      analyte = "cells doubly infected by proviruses 0101 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_8 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_9 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_10 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_11 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_12 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_13 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_14 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_5_15 = list(
      analyte = "cells doubly infected by proviruses 0101 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_6 = list(
      analyte = "cells doubly infected by proviruses 0110 and 0110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_7 = list(
      analyte = "cells doubly infected by proviruses 0110 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_8 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_9 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_10 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_11 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_12 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_13 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_14 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_6_15 = list(
      analyte = "cells doubly infected by proviruses 0110 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_7 = list(
      analyte = "cells doubly infected by proviruses 0111 and 0111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_8 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_9 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_10 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_11 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_12 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_13 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_14 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_7_15 = list(
      analyte = "cells doubly infected by proviruses 0111 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_8 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1000",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_9 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_10 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_11 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_12 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_13 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_14 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_8_15 = list(
      analyte = "cells doubly infected by proviruses 1000 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_9 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1001",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_10 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_11 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_12 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_13 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_14 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_9_15 = list(
      analyte = "cells doubly infected by proviruses 1001 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_10 = list(
      analyte = "cells doubly infected by proviruses 1010 and 1010",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_11 = list(
      analyte = "cells doubly infected by proviruses 1010 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_12 = list(
      analyte = "cells doubly infected by proviruses 1010 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_13 = list(
      analyte = "cells doubly infected by proviruses 1010 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_14 = list(
      analyte = "cells doubly infected by proviruses 1010 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_10_15 = list(
      analyte = "cells doubly infected by proviruses 1010 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_11 = list(
      analyte = "cells doubly infected by proviruses 1011 and 1011",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_12 = list(
      analyte = "cells doubly infected by proviruses 1011 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_13 = list(
      analyte = "cells doubly infected by proviruses 1011 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_14 = list(
      analyte = "cells doubly infected by proviruses 1011 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_11_15 = list(
      analyte = "cells doubly infected by proviruses 1011 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_12 = list(
      analyte = "cells doubly infected by proviruses 1100 and 1100",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_13 = list(
      analyte = "cells doubly infected by proviruses 1100 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_14 = list(
      analyte = "cells doubly infected by proviruses 1100 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_12_15 = list(
      analyte = "cells doubly infected by proviruses 1100 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_13 = list(
      analyte = "cells doubly infected by proviruses 1101 and 1101",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_14 = list(
      analyte = "cells doubly infected by proviruses 1101 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_13_15 = list(
      analyte = "cells doubly infected by proviruses 1101 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_14 = list(
      analyte = "cells doubly infected by proviruses 1110 and 1110",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_14_15 = list(
      analyte = "cells doubly infected by proviruses 1110 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    tij_15_15 = list(
      analyte = "cells doubly infected by proviruses 1111 and 1111",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_0 = list(
      analyte = "infectious homozygous virions, genome 0000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_1 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_2 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_0_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0000 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_1 = list(
      analyte = "infectious homozygous virions, genome 0001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_2 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 0010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 0011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 0100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 0101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_1_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0001 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_2 = list(
      analyte = "infectious homozygous virions, genome 0010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_3 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 0011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 0100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 0101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_2_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0010 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_3 = list(
      analyte = "infectious homozygous virions, genome 0011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_4 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 0100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 0101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_3_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0011 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_4 = list(
      analyte = "infectious homozygous virions, genome 0100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_5 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 0101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_4_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0100 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_5 = list(
      analyte = "infectious homozygous virions, genome 0101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_6 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_5_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0101 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_6 = list(
      analyte = "infectious homozygous virions, genome 0110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_7 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_6_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0110 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_7 = list(
      analyte = "infectious homozygous virions, genome 0111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_8 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_7_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 0111 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_8 = list(
      analyte = "infectious homozygous virions, genome 1000",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_9 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_8_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1000 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_9 = list(
      analyte = "infectious homozygous virions, genome 1001",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_10 = list(
      analyte = "infectious heterozygous virions carrying genomes 1001 and 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 1001 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 1001 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 1001 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 1001 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_9_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1001 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_10 = list(
      analyte = "infectious homozygous virions, genome 1010",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_11 = list(
      analyte = "infectious heterozygous virions carrying genomes 1010 and 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 1010 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 1010 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 1010 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_10_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1010 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_11 = list(
      analyte = "infectious homozygous virions, genome 1011",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_12 = list(
      analyte = "infectious heterozygous virions carrying genomes 1011 and 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 1011 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 1011 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_11_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1011 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_12 = list(
      analyte = "infectious homozygous virions, genome 1100",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_13 = list(
      analyte = "infectious heterozygous virions carrying genomes 1100 and 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 1100 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_12_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1100 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_13 = list(
      analyte = "infectious homozygous virions, genome 1101",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_14 = list(
      analyte = "infectious heterozygous virions carrying genomes 1101 and 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_13_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1101 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_14 = list(
      analyte = "infectious homozygous virions, genome 1110",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_14_15 = list(
      analyte = "infectious heterozygous virions carrying genomes 1110 and 1111",
      units = "virions",
      specimen = "not applicable",
      verified = TRUE
    ),
    v_15_15 = list(
      analyte = "infectious homozygous virions, genome 1111",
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
      analyte = "cumulative formation-rate integral R for genome 0000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0 = list(
      analyte = "survival-weighted integral I for genome 0000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1 = list(
      analyte = "cumulative formation-rate integral R for genome 0001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1 = list(
      analyte = "survival-weighted integral I for genome 0001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2 = list(
      analyte = "cumulative formation-rate integral R for genome 0010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2 = list(
      analyte = "survival-weighted integral I for genome 0010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3 = list(
      analyte = "cumulative formation-rate integral R for genome 0011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3 = list(
      analyte = "survival-weighted integral I for genome 0011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4 = list(
      analyte = "cumulative formation-rate integral R for genome 0100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4 = list(
      analyte = "survival-weighted integral I for genome 0100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5 = list(
      analyte = "cumulative formation-rate integral R for genome 0101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5 = list(
      analyte = "survival-weighted integral I for genome 0101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6 = list(
      analyte = "cumulative formation-rate integral R for genome 0110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6 = list(
      analyte = "survival-weighted integral I for genome 0110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7 = list(
      analyte = "cumulative formation-rate integral R for genome 0111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7 = list(
      analyte = "survival-weighted integral I for genome 0111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8 = list(
      analyte = "cumulative formation-rate integral R for genome 1000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8 = list(
      analyte = "survival-weighted integral I for genome 1000 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9 = list(
      analyte = "cumulative formation-rate integral R for genome 1001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9 = list(
      analyte = "survival-weighted integral I for genome 1001 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10 = list(
      analyte = "cumulative formation-rate integral R for genome 1010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10 = list(
      analyte = "survival-weighted integral I for genome 1010 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11 = list(
      analyte = "cumulative formation-rate integral R for genome 1011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11 = list(
      analyte = "survival-weighted integral I for genome 1011 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12 = list(
      analyte = "cumulative formation-rate integral R for genome 1100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12 = list(
      analyte = "survival-weighted integral I for genome 1100 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13 = list(
      analyte = "cumulative formation-rate integral R for genome 1101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13 = list(
      analyte = "survival-weighted integral I for genome 1101 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14 = list(
      analyte = "cumulative formation-rate integral R for genome 1110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14 = list(
      analyte = "survival-weighted integral I for genome 1110 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15 = list(
      analyte = "cumulative formation-rate integral R for genome 1111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15 = list(
      analyte = "survival-weighted integral I for genome 1111 (waiting time)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_0 = list(
      analyte = "waiting-time integral R for the 0000/0000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_0 = list(
      analyte = "waiting-time integral I for the 0000/0000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_1 = list(
      analyte = "waiting-time integral R for the 0000/0001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_1 = list(
      analyte = "waiting-time integral I for the 0000/0001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_2 = list(
      analyte = "waiting-time integral R for the 0000/0010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_2 = list(
      analyte = "waiting-time integral I for the 0000/0010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_3 = list(
      analyte = "waiting-time integral R for the 0000/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_3 = list(
      analyte = "waiting-time integral I for the 0000/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_4 = list(
      analyte = "waiting-time integral R for the 0000/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_4 = list(
      analyte = "waiting-time integral I for the 0000/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_5 = list(
      analyte = "waiting-time integral R for the 0000/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_5 = list(
      analyte = "waiting-time integral I for the 0000/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_6 = list(
      analyte = "waiting-time integral R for the 0000/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_6 = list(
      analyte = "waiting-time integral I for the 0000/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_7 = list(
      analyte = "waiting-time integral R for the 0000/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_7 = list(
      analyte = "waiting-time integral I for the 0000/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_8 = list(
      analyte = "waiting-time integral R for the 0000/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_8 = list(
      analyte = "waiting-time integral I for the 0000/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_9 = list(
      analyte = "waiting-time integral R for the 0000/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_9 = list(
      analyte = "waiting-time integral I for the 0000/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_10 = list(
      analyte = "waiting-time integral R for the 0000/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_10 = list(
      analyte = "waiting-time integral I for the 0000/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_11 = list(
      analyte = "waiting-time integral R for the 0000/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_11 = list(
      analyte = "waiting-time integral I for the 0000/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_12 = list(
      analyte = "waiting-time integral R for the 0000/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_12 = list(
      analyte = "waiting-time integral I for the 0000/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_13 = list(
      analyte = "waiting-time integral R for the 0000/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_13 = list(
      analyte = "waiting-time integral I for the 0000/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_14 = list(
      analyte = "waiting-time integral R for the 0000/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_14 = list(
      analyte = "waiting-time integral I for the 0000/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_0_15 = list(
      analyte = "waiting-time integral R for the 0000/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_0_15 = list(
      analyte = "waiting-time integral I for the 0000/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_1 = list(
      analyte = "waiting-time integral R for the 0001/0001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_1 = list(
      analyte = "waiting-time integral I for the 0001/0001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_2 = list(
      analyte = "waiting-time integral R for the 0001/0010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_2 = list(
      analyte = "waiting-time integral I for the 0001/0010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_3 = list(
      analyte = "waiting-time integral R for the 0001/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_3 = list(
      analyte = "waiting-time integral I for the 0001/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_4 = list(
      analyte = "waiting-time integral R for the 0001/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_4 = list(
      analyte = "waiting-time integral I for the 0001/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_5 = list(
      analyte = "waiting-time integral R for the 0001/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_5 = list(
      analyte = "waiting-time integral I for the 0001/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_6 = list(
      analyte = "waiting-time integral R for the 0001/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_6 = list(
      analyte = "waiting-time integral I for the 0001/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_7 = list(
      analyte = "waiting-time integral R for the 0001/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_7 = list(
      analyte = "waiting-time integral I for the 0001/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_8 = list(
      analyte = "waiting-time integral R for the 0001/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_8 = list(
      analyte = "waiting-time integral I for the 0001/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_9 = list(
      analyte = "waiting-time integral R for the 0001/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_9 = list(
      analyte = "waiting-time integral I for the 0001/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_10 = list(
      analyte = "waiting-time integral R for the 0001/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_10 = list(
      analyte = "waiting-time integral I for the 0001/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_11 = list(
      analyte = "waiting-time integral R for the 0001/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_11 = list(
      analyte = "waiting-time integral I for the 0001/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_12 = list(
      analyte = "waiting-time integral R for the 0001/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_12 = list(
      analyte = "waiting-time integral I for the 0001/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_13 = list(
      analyte = "waiting-time integral R for the 0001/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_13 = list(
      analyte = "waiting-time integral I for the 0001/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_14 = list(
      analyte = "waiting-time integral R for the 0001/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_14 = list(
      analyte = "waiting-time integral I for the 0001/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_1_15 = list(
      analyte = "waiting-time integral R for the 0001/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_1_15 = list(
      analyte = "waiting-time integral I for the 0001/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_2 = list(
      analyte = "waiting-time integral R for the 0010/0010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_2 = list(
      analyte = "waiting-time integral I for the 0010/0010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_3 = list(
      analyte = "waiting-time integral R for the 0010/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_3 = list(
      analyte = "waiting-time integral I for the 0010/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_4 = list(
      analyte = "waiting-time integral R for the 0010/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_4 = list(
      analyte = "waiting-time integral I for the 0010/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_5 = list(
      analyte = "waiting-time integral R for the 0010/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_5 = list(
      analyte = "waiting-time integral I for the 0010/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_6 = list(
      analyte = "waiting-time integral R for the 0010/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_6 = list(
      analyte = "waiting-time integral I for the 0010/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_7 = list(
      analyte = "waiting-time integral R for the 0010/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_7 = list(
      analyte = "waiting-time integral I for the 0010/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_8 = list(
      analyte = "waiting-time integral R for the 0010/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_8 = list(
      analyte = "waiting-time integral I for the 0010/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_9 = list(
      analyte = "waiting-time integral R for the 0010/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_9 = list(
      analyte = "waiting-time integral I for the 0010/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_10 = list(
      analyte = "waiting-time integral R for the 0010/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_10 = list(
      analyte = "waiting-time integral I for the 0010/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_11 = list(
      analyte = "waiting-time integral R for the 0010/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_11 = list(
      analyte = "waiting-time integral I for the 0010/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_12 = list(
      analyte = "waiting-time integral R for the 0010/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_12 = list(
      analyte = "waiting-time integral I for the 0010/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_13 = list(
      analyte = "waiting-time integral R for the 0010/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_13 = list(
      analyte = "waiting-time integral I for the 0010/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_14 = list(
      analyte = "waiting-time integral R for the 0010/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_14 = list(
      analyte = "waiting-time integral I for the 0010/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_2_15 = list(
      analyte = "waiting-time integral R for the 0010/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_2_15 = list(
      analyte = "waiting-time integral I for the 0010/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_3 = list(
      analyte = "waiting-time integral R for the 0011/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_3 = list(
      analyte = "waiting-time integral I for the 0011/0011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_4 = list(
      analyte = "waiting-time integral R for the 0011/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_4 = list(
      analyte = "waiting-time integral I for the 0011/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_5 = list(
      analyte = "waiting-time integral R for the 0011/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_5 = list(
      analyte = "waiting-time integral I for the 0011/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_6 = list(
      analyte = "waiting-time integral R for the 0011/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_6 = list(
      analyte = "waiting-time integral I for the 0011/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_7 = list(
      analyte = "waiting-time integral R for the 0011/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_7 = list(
      analyte = "waiting-time integral I for the 0011/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_8 = list(
      analyte = "waiting-time integral R for the 0011/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_8 = list(
      analyte = "waiting-time integral I for the 0011/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_9 = list(
      analyte = "waiting-time integral R for the 0011/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_9 = list(
      analyte = "waiting-time integral I for the 0011/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_10 = list(
      analyte = "waiting-time integral R for the 0011/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_10 = list(
      analyte = "waiting-time integral I for the 0011/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_11 = list(
      analyte = "waiting-time integral R for the 0011/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_11 = list(
      analyte = "waiting-time integral I for the 0011/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_12 = list(
      analyte = "waiting-time integral R for the 0011/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_12 = list(
      analyte = "waiting-time integral I for the 0011/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_13 = list(
      analyte = "waiting-time integral R for the 0011/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_13 = list(
      analyte = "waiting-time integral I for the 0011/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_14 = list(
      analyte = "waiting-time integral R for the 0011/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_14 = list(
      analyte = "waiting-time integral I for the 0011/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_3_15 = list(
      analyte = "waiting-time integral R for the 0011/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_3_15 = list(
      analyte = "waiting-time integral I for the 0011/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_4 = list(
      analyte = "waiting-time integral R for the 0100/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_4 = list(
      analyte = "waiting-time integral I for the 0100/0100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_5 = list(
      analyte = "waiting-time integral R for the 0100/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_5 = list(
      analyte = "waiting-time integral I for the 0100/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_6 = list(
      analyte = "waiting-time integral R for the 0100/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_6 = list(
      analyte = "waiting-time integral I for the 0100/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_7 = list(
      analyte = "waiting-time integral R for the 0100/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_7 = list(
      analyte = "waiting-time integral I for the 0100/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_8 = list(
      analyte = "waiting-time integral R for the 0100/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_8 = list(
      analyte = "waiting-time integral I for the 0100/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_9 = list(
      analyte = "waiting-time integral R for the 0100/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_9 = list(
      analyte = "waiting-time integral I for the 0100/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_10 = list(
      analyte = "waiting-time integral R for the 0100/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_10 = list(
      analyte = "waiting-time integral I for the 0100/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_11 = list(
      analyte = "waiting-time integral R for the 0100/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_11 = list(
      analyte = "waiting-time integral I for the 0100/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_12 = list(
      analyte = "waiting-time integral R for the 0100/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_12 = list(
      analyte = "waiting-time integral I for the 0100/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_13 = list(
      analyte = "waiting-time integral R for the 0100/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_13 = list(
      analyte = "waiting-time integral I for the 0100/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_14 = list(
      analyte = "waiting-time integral R for the 0100/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_14 = list(
      analyte = "waiting-time integral I for the 0100/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_4_15 = list(
      analyte = "waiting-time integral R for the 0100/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_4_15 = list(
      analyte = "waiting-time integral I for the 0100/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_5 = list(
      analyte = "waiting-time integral R for the 0101/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_5 = list(
      analyte = "waiting-time integral I for the 0101/0101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_6 = list(
      analyte = "waiting-time integral R for the 0101/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_6 = list(
      analyte = "waiting-time integral I for the 0101/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_7 = list(
      analyte = "waiting-time integral R for the 0101/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_7 = list(
      analyte = "waiting-time integral I for the 0101/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_8 = list(
      analyte = "waiting-time integral R for the 0101/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_8 = list(
      analyte = "waiting-time integral I for the 0101/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_9 = list(
      analyte = "waiting-time integral R for the 0101/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_9 = list(
      analyte = "waiting-time integral I for the 0101/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_10 = list(
      analyte = "waiting-time integral R for the 0101/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_10 = list(
      analyte = "waiting-time integral I for the 0101/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_11 = list(
      analyte = "waiting-time integral R for the 0101/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_11 = list(
      analyte = "waiting-time integral I for the 0101/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_12 = list(
      analyte = "waiting-time integral R for the 0101/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_12 = list(
      analyte = "waiting-time integral I for the 0101/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_13 = list(
      analyte = "waiting-time integral R for the 0101/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_13 = list(
      analyte = "waiting-time integral I for the 0101/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_14 = list(
      analyte = "waiting-time integral R for the 0101/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_14 = list(
      analyte = "waiting-time integral I for the 0101/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_5_15 = list(
      analyte = "waiting-time integral R for the 0101/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_5_15 = list(
      analyte = "waiting-time integral I for the 0101/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_6 = list(
      analyte = "waiting-time integral R for the 0110/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_6 = list(
      analyte = "waiting-time integral I for the 0110/0110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_7 = list(
      analyte = "waiting-time integral R for the 0110/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_7 = list(
      analyte = "waiting-time integral I for the 0110/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_8 = list(
      analyte = "waiting-time integral R for the 0110/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_8 = list(
      analyte = "waiting-time integral I for the 0110/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_9 = list(
      analyte = "waiting-time integral R for the 0110/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_9 = list(
      analyte = "waiting-time integral I for the 0110/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_10 = list(
      analyte = "waiting-time integral R for the 0110/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_10 = list(
      analyte = "waiting-time integral I for the 0110/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_11 = list(
      analyte = "waiting-time integral R for the 0110/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_11 = list(
      analyte = "waiting-time integral I for the 0110/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_12 = list(
      analyte = "waiting-time integral R for the 0110/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_12 = list(
      analyte = "waiting-time integral I for the 0110/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_13 = list(
      analyte = "waiting-time integral R for the 0110/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_13 = list(
      analyte = "waiting-time integral I for the 0110/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_14 = list(
      analyte = "waiting-time integral R for the 0110/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_14 = list(
      analyte = "waiting-time integral I for the 0110/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_6_15 = list(
      analyte = "waiting-time integral R for the 0110/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_6_15 = list(
      analyte = "waiting-time integral I for the 0110/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_7 = list(
      analyte = "waiting-time integral R for the 0111/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_7 = list(
      analyte = "waiting-time integral I for the 0111/0111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_8 = list(
      analyte = "waiting-time integral R for the 0111/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_8 = list(
      analyte = "waiting-time integral I for the 0111/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_9 = list(
      analyte = "waiting-time integral R for the 0111/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_9 = list(
      analyte = "waiting-time integral I for the 0111/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_10 = list(
      analyte = "waiting-time integral R for the 0111/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_10 = list(
      analyte = "waiting-time integral I for the 0111/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_11 = list(
      analyte = "waiting-time integral R for the 0111/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_11 = list(
      analyte = "waiting-time integral I for the 0111/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_12 = list(
      analyte = "waiting-time integral R for the 0111/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_12 = list(
      analyte = "waiting-time integral I for the 0111/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_13 = list(
      analyte = "waiting-time integral R for the 0111/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_13 = list(
      analyte = "waiting-time integral I for the 0111/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_14 = list(
      analyte = "waiting-time integral R for the 0111/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_14 = list(
      analyte = "waiting-time integral I for the 0111/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_7_15 = list(
      analyte = "waiting-time integral R for the 0111/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_7_15 = list(
      analyte = "waiting-time integral I for the 0111/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_8 = list(
      analyte = "waiting-time integral R for the 1000/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_8 = list(
      analyte = "waiting-time integral I for the 1000/1000 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_9 = list(
      analyte = "waiting-time integral R for the 1000/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_9 = list(
      analyte = "waiting-time integral I for the 1000/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_10 = list(
      analyte = "waiting-time integral R for the 1000/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_10 = list(
      analyte = "waiting-time integral I for the 1000/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_11 = list(
      analyte = "waiting-time integral R for the 1000/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_11 = list(
      analyte = "waiting-time integral I for the 1000/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_12 = list(
      analyte = "waiting-time integral R for the 1000/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_12 = list(
      analyte = "waiting-time integral I for the 1000/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_13 = list(
      analyte = "waiting-time integral R for the 1000/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_13 = list(
      analyte = "waiting-time integral I for the 1000/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_14 = list(
      analyte = "waiting-time integral R for the 1000/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_14 = list(
      analyte = "waiting-time integral I for the 1000/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_8_15 = list(
      analyte = "waiting-time integral R for the 1000/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_8_15 = list(
      analyte = "waiting-time integral I for the 1000/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_9 = list(
      analyte = "waiting-time integral R for the 1001/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_9 = list(
      analyte = "waiting-time integral I for the 1001/1001 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_10 = list(
      analyte = "waiting-time integral R for the 1001/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_10 = list(
      analyte = "waiting-time integral I for the 1001/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_11 = list(
      analyte = "waiting-time integral R for the 1001/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_11 = list(
      analyte = "waiting-time integral I for the 1001/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_12 = list(
      analyte = "waiting-time integral R for the 1001/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_12 = list(
      analyte = "waiting-time integral I for the 1001/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_13 = list(
      analyte = "waiting-time integral R for the 1001/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_13 = list(
      analyte = "waiting-time integral I for the 1001/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_14 = list(
      analyte = "waiting-time integral R for the 1001/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_14 = list(
      analyte = "waiting-time integral I for the 1001/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_9_15 = list(
      analyte = "waiting-time integral R for the 1001/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_9_15 = list(
      analyte = "waiting-time integral I for the 1001/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_10 = list(
      analyte = "waiting-time integral R for the 1010/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_10 = list(
      analyte = "waiting-time integral I for the 1010/1010 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_11 = list(
      analyte = "waiting-time integral R for the 1010/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_11 = list(
      analyte = "waiting-time integral I for the 1010/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_12 = list(
      analyte = "waiting-time integral R for the 1010/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_12 = list(
      analyte = "waiting-time integral I for the 1010/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_13 = list(
      analyte = "waiting-time integral R for the 1010/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_13 = list(
      analyte = "waiting-time integral I for the 1010/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_14 = list(
      analyte = "waiting-time integral R for the 1010/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_14 = list(
      analyte = "waiting-time integral I for the 1010/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_10_15 = list(
      analyte = "waiting-time integral R for the 1010/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_10_15 = list(
      analyte = "waiting-time integral I for the 1010/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_11 = list(
      analyte = "waiting-time integral R for the 1011/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_11 = list(
      analyte = "waiting-time integral I for the 1011/1011 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_12 = list(
      analyte = "waiting-time integral R for the 1011/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_12 = list(
      analyte = "waiting-time integral I for the 1011/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_13 = list(
      analyte = "waiting-time integral R for the 1011/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_13 = list(
      analyte = "waiting-time integral I for the 1011/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_14 = list(
      analyte = "waiting-time integral R for the 1011/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_14 = list(
      analyte = "waiting-time integral I for the 1011/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_11_15 = list(
      analyte = "waiting-time integral R for the 1011/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_11_15 = list(
      analyte = "waiting-time integral I for the 1011/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_12 = list(
      analyte = "waiting-time integral R for the 1100/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_12 = list(
      analyte = "waiting-time integral I for the 1100/1100 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_13 = list(
      analyte = "waiting-time integral R for the 1100/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_13 = list(
      analyte = "waiting-time integral I for the 1100/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_14 = list(
      analyte = "waiting-time integral R for the 1100/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_14 = list(
      analyte = "waiting-time integral I for the 1100/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_12_15 = list(
      analyte = "waiting-time integral R for the 1100/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_12_15 = list(
      analyte = "waiting-time integral I for the 1100/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_13 = list(
      analyte = "waiting-time integral R for the 1101/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_13 = list(
      analyte = "waiting-time integral I for the 1101/1101 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_14 = list(
      analyte = "waiting-time integral R for the 1101/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_14 = list(
      analyte = "waiting-time integral I for the 1101/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_13_15 = list(
      analyte = "waiting-time integral R for the 1101/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_13_15 = list(
      analyte = "waiting-time integral I for the 1101/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_14 = list(
      analyte = "waiting-time integral R for the 1110/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_14 = list(
      analyte = "waiting-time integral I for the 1110/1110 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_14_15 = list(
      analyte = "waiting-time integral R for the 1110/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_14_15 = list(
      analyte = "waiting-time integral I for the 1110/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    rw_15_15 = list(
      analyte = "waiting-time integral R for the 1111/1111 doubly infected cell",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    iw_15_15 = list(
      analyte = "waiting-time integral I for the 1111/1111 doubly infected cell",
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
    notes = "Genetic barrier n = 4. No parameters were estimated here: every value is a fixed literature constant (Arora 2009 Methods). The packaged barriers n = 2..5 use the number-of-mutations efficacy profile of Fig 3; the n = 6 tipranavir parameterization (Tables S1-S2, per-genome IC50 and escalating drug concentrations) reproduces Fig 6 but is not packaged for ODE-compile cost."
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
    # Time in days. Genomes indexed 0..15 (binary over n=4 resistance loci; bit=1 is a resistance mutation).

    # ---- recombination / mutation probability building blocks ----
    rl <- f_recombination_site * l_locus              # per-adjacent-locus crossover parameter (rho*l)
    pe_1 <- exp(-1 * rl) * cosh(1 * rl)   # even-crossover prob over 1 loci
    po_1 <- exp(-1 * rl) * sinh(1 * rl)   # odd-crossover prob over 1 loci
    pe_2 <- exp(-2 * rl) * cosh(2 * rl)   # even-crossover prob over 2 loci
    po_2 <- exp(-2 * rl) * sinh(2 * rl)   # odd-crossover prob over 2 loci
    pe_3 <- exp(-3 * rl) * cosh(3 * rl)   # even-crossover prob over 3 loci
    po_3 <- exp(-3 * rl) * sinh(3 * rl)   # odd-crossover prob over 3 loci
    pm_0 <- f_mutation_site^0 * (1 - f_mutation_site)^4        # mutation prob, 0 differing site(s)
    pm_1 <- f_mutation_site^1 * (1 - f_mutation_site)^3        # mutation prob, 1 differing site(s)
    pm_2 <- f_mutation_site^2 * (1 - f_mutation_site)^2        # mutation prob, 2 differing site(s)
    pm_3 <- f_mutation_site^3 * (1 - f_mutation_site)^1        # mutation prob, 3 differing site(s)
    pm_4 <- f_mutation_site^4 * (1 - f_mutation_site)^0        # mutation prob, 4 differing site(s)

    # ---- drug efficacy by mutation count (Fig 3 epistasis form) ----
    lf0 <- log(1 - efficacy_wildtype)
    lfn <- log(1 - efficacy_resistant)
    aepi <- (lfn - lf0 - 6 * epistasis_e) / 4   # per-mutation log-fitness increment
    eps_m0 <- 1 - exp(lf0 + 0 * aepi + 0 * epistasis_e)
    eps_m1 <- 1 - exp(lf0 + 1 * aepi + 0 * epistasis_e)
    eps_m2 <- 1 - exp(lf0 + 2 * aepi + 1 * epistasis_e)
    eps_m3 <- 1 - exp(lf0 + 3 * aepi + 3 * epistasis_e)
    eps_m4 <- 1 - exp(lf0 + 4 * aepi + 6 * epistasis_e)

    # ---- total infectious virions ----
    Vtot <- v_0_0 + v_0_1 + v_0_2 + v_0_3 + v_0_4 + v_0_5 + v_0_6 + v_0_7 + v_0_8 + v_0_9 + v_0_10 + v_0_11 + v_0_12 + v_0_13 + v_0_14 + v_0_15 + v_1_1 + v_1_2 + v_1_3 + v_1_4 + v_1_5 + v_1_6 + v_1_7 + v_1_8 + v_1_9 + v_1_10 + v_1_11 + v_1_12 + v_1_13 + v_1_14 + v_1_15 + v_2_2 + v_2_3 + v_2_4 + v_2_5 + v_2_6 + v_2_7 + v_2_8 + v_2_9 + v_2_10 + v_2_11 + v_2_12 + v_2_13 + v_2_14 + v_2_15 + v_3_3 + v_3_4 + v_3_5 + v_3_6 + v_3_7 + v_3_8 + v_3_9 + v_3_10 + v_3_11 + v_3_12 + v_3_13 + v_3_14 + v_3_15 + v_4_4 + v_4_5 + v_4_6 + v_4_7 + v_4_8 + v_4_9 + v_4_10 + v_4_11 + v_4_12 + v_4_13 + v_4_14 + v_4_15 + v_5_5 + v_5_6 + v_5_7 + v_5_8 + v_5_9 + v_5_10 + v_5_11 + v_5_12 + v_5_13 + v_5_14 + v_5_15 + v_6_6 + v_6_7 + v_6_8 + v_6_9 + v_6_10 + v_6_11 + v_6_12 + v_6_13 + v_6_14 + v_6_15 + v_7_7 + v_7_8 + v_7_9 + v_7_10 + v_7_11 + v_7_12 + v_7_13 + v_7_14 + v_7_15 + v_8_8 + v_8_9 + v_8_10 + v_8_11 + v_8_12 + v_8_13 + v_8_14 + v_8_15 + v_9_9 + v_9_10 + v_9_11 + v_9_12 + v_9_13 + v_9_14 + v_9_15 + v_10_10 + v_10_11 + v_10_12 + v_10_13 + v_10_14 + v_10_15 + v_11_11 + v_11_12 + v_11_13 + v_11_14 + v_11_15 + v_12_12 + v_12_13 + v_12_14 + v_12_15 + v_13_13 + v_13_14 + v_13_15 + v_14_14 + v_14_15 + v_15_15

    # ---- recombination fluxes into each genome k ----
    recflux_0 <- 1*v_0_0 + 0.5*v_0_1 + 0.5*v_0_2 + 0.5*pe_1*v_0_3 + 0.5*v_0_4 + 0.5*pe_2*v_0_5 + 0.5*pe_1*v_0_6 + 0.5*pe_1*pe_1*v_0_7 + 0.5*v_0_8 + 0.5*pe_3*v_0_9 + 0.5*pe_2*v_0_10 + 0.5*pe_1*pe_2*v_0_11 + 0.5*pe_1*v_0_12 + 0.5*pe_2*pe_1*v_0_13 + 0.5*pe_1*pe_1*v_0_14 + 0.5*pe_1*pe_1*pe_1*v_0_15 + 0.5*po_1*v_1_2 + 0.5*po_2*v_1_4 + 0.5*po_1*pe_1*v_1_6 + 0.5*po_3*v_1_8 + 0.5*po_1*pe_2*v_1_10 + 0.5*po_2*pe_1*v_1_12 + 0.5*po_1*pe_1*pe_1*v_1_14 + 0.5*po_1*v_2_4 + 0.5*po_1*po_1*v_2_5 + 0.5*po_2*v_2_8 + 0.5*po_1*po_2*v_2_9 + 0.5*po_1*pe_1*v_2_12 + 0.5*po_1*po_1*pe_1*v_2_13 + 0.5*pe_1*po_1*v_3_4 + 0.5*pe_1*po_2*v_3_8 + 0.5*pe_1*po_1*pe_1*v_3_12 + 0.5*po_1*v_4_8 + 0.5*po_2*po_1*v_4_9 + 0.5*po_1*po_1*v_4_10 + 0.5*pe_1*po_1*po_1*v_4_11 + 0.5*pe_2*po_1*v_5_8 + 0.5*po_1*po_1*po_1*v_5_10 + 0.5*pe_1*po_1*v_6_8 + 0.5*po_1*pe_1*po_1*v_6_9 + 0.5*pe_1*pe_1*po_1*v_7_8
    recflux_1 <- 0.5*v_0_1 + 0.5*po_1*v_0_3 + 0.5*po_2*v_0_5 + 0.5*po_1*pe_1*v_0_7 + 0.5*po_3*v_0_9 + 0.5*po_1*pe_2*v_0_11 + 0.5*po_2*pe_1*v_0_13 + 0.5*po_1*pe_1*pe_1*v_0_15 + 1*v_1_1 + 0.5*pe_1*v_1_2 + 0.5*v_1_3 + 0.5*pe_2*v_1_4 + 0.5*v_1_5 + 0.5*pe_1*pe_1*v_1_6 + 0.5*pe_1*v_1_7 + 0.5*pe_3*v_1_8 + 0.5*v_1_9 + 0.5*pe_1*pe_2*v_1_10 + 0.5*pe_2*v_1_11 + 0.5*pe_2*pe_1*v_1_12 + 0.5*pe_1*v_1_13 + 0.5*pe_1*pe_1*pe_1*v_1_14 + 0.5*pe_1*pe_1*v_1_15 + 0.5*pe_1*po_1*v_2_5 + 0.5*pe_1*po_2*v_2_9 + 0.5*pe_1*po_1*pe_1*v_2_13 + 0.5*po_1*po_1*v_3_4 + 0.5*po_1*v_3_5 + 0.5*po_1*po_2*v_3_8 + 0.5*po_2*v_3_9 + 0.5*po_1*po_1*pe_1*v_3_12 + 0.5*po_1*pe_1*v_3_13 + 0.5*pe_2*po_1*v_4_9 + 0.5*po_1*po_1*po_1*v_4_11 + 0.5*po_2*po_1*v_5_8 + 0.5*po_1*v_5_9 + 0.5*pe_1*po_1*po_1*v_5_10 + 0.5*po_1*po_1*v_5_11 + 0.5*pe_1*pe_1*po_1*v_6_9 + 0.5*po_1*pe_1*po_1*v_7_8 + 0.5*pe_1*po_1*v_7_9
    recflux_2 <- 0.5*v_0_2 + 0.5*po_1*v_0_3 + 0.5*po_1*v_0_6 + 0.5*po_1*po_1*v_0_7 + 0.5*po_2*v_0_10 + 0.5*po_1*po_2*v_0_11 + 0.5*po_1*pe_1*v_0_14 + 0.5*po_1*po_1*pe_1*v_0_15 + 0.5*pe_1*v_1_2 + 0.5*pe_1*po_1*v_1_6 + 0.5*pe_1*po_2*v_1_10 + 0.5*pe_1*po_1*pe_1*v_1_14 + 1*v_2_2 + 0.5*v_2_3 + 0.5*pe_1*v_2_4 + 0.5*pe_1*pe_1*v_2_5 + 0.5*v_2_6 + 0.5*pe_2*v_2_7 + 0.5*pe_2*v_2_8 + 0.5*pe_1*pe_2*v_2_9 + 0.5*v_2_10 + 0.5*pe_3*v_2_11 + 0.5*pe_1*pe_1*v_2_12 + 0.5*pe_1*pe_1*pe_1*v_2_13 + 0.5*pe_1*v_2_14 + 0.5*pe_2*pe_1*v_2_15 + 0.5*po_1*pe_1*v_3_4 + 0.5*po_2*v_3_6 + 0.5*po_1*pe_2*v_3_8 + 0.5*po_3*v_3_10 + 0.5*po_1*pe_1*pe_1*v_3_12 + 0.5*po_2*pe_1*v_3_14 + 0.5*pe_1*po_1*v_4_10 + 0.5*po_1*pe_1*po_1*v_4_11 + 0.5*pe_1*pe_1*po_1*v_5_10 + 0.5*po_1*po_1*v_6_8 + 0.5*pe_1*po_1*po_1*v_6_9 + 0.5*po_1*v_6_10 + 0.5*po_2*po_1*v_6_11 + 0.5*po_1*po_1*po_1*v_7_8 + 0.5*pe_2*po_1*v_7_10
    recflux_3 <- 0.5*pe_1*v_0_3 + 0.5*pe_1*po_1*v_0_7 + 0.5*pe_1*po_2*v_0_11 + 0.5*pe_1*po_1*pe_1*v_0_15 + 0.5*po_1*v_1_2 + 0.5*v_1_3 + 0.5*po_1*po_1*v_1_6 + 0.5*po_1*v_1_7 + 0.5*po_1*po_2*v_1_10 + 0.5*po_2*v_1_11 + 0.5*po_1*po_1*pe_1*v_1_14 + 0.5*po_1*pe_1*v_1_15 + 0.5*v_2_3 + 0.5*po_1*pe_1*v_2_5 + 0.5*po_2*v_2_7 + 0.5*po_1*pe_2*v_2_9 + 0.5*po_3*v_2_11 + 0.5*po_1*pe_1*pe_1*v_2_13 + 0.5*po_2*pe_1*v_2_15 + 1*v_3_3 + 0.5*pe_1*pe_1*v_3_4 + 0.5*pe_1*v_3_5 + 0.5*pe_2*v_3_6 + 0.5*v_3_7 + 0.5*pe_1*pe_2*v_3_8 + 0.5*pe_2*v_3_9 + 0.5*pe_3*v_3_10 + 0.5*v_3_11 + 0.5*pe_1*pe_1*pe_1*v_3_12 + 0.5*pe_1*pe_1*v_3_13 + 0.5*pe_2*pe_1*v_3_14 + 0.5*pe_1*v_3_15 + 0.5*pe_1*pe_1*po_1*v_4_11 + 0.5*po_1*pe_1*po_1*v_5_10 + 0.5*pe_1*po_1*v_5_11 + 0.5*po_1*po_1*po_1*v_6_9 + 0.5*pe_2*po_1*v_6_11 + 0.5*pe_1*po_1*po_1*v_7_8 + 0.5*po_1*po_1*v_7_9 + 0.5*po_2*po_1*v_7_10 + 0.5*po_1*v_7_11
    recflux_4 <- 0.5*v_0_4 + 0.5*po_2*v_0_5 + 0.5*po_1*v_0_6 + 0.5*pe_1*po_1*v_0_7 + 0.5*po_1*v_0_12 + 0.5*po_2*po_1*v_0_13 + 0.5*po_1*po_1*v_0_14 + 0.5*pe_1*po_1*po_1*v_0_15 + 0.5*pe_2*v_1_4 + 0.5*po_1*po_1*v_1_6 + 0.5*pe_2*po_1*v_1_12 + 0.5*po_1*po_1*po_1*v_1_14 + 0.5*pe_1*v_2_4 + 0.5*po_1*pe_1*v_2_5 + 0.5*pe_1*po_1*v_2_12 + 0.5*po_1*pe_1*po_1*v_2_13 + 0.5*pe_1*pe_1*v_3_4 + 0.5*pe_1*pe_1*po_1*v_3_12 + 1*v_4_4 + 0.5*v_4_5 + 0.5*v_4_6 + 0.5*pe_1*v_4_7 + 0.5*pe_1*v_4_8 + 0.5*pe_2*pe_1*v_4_9 + 0.5*pe_1*pe_1*v_4_10 + 0.5*pe_1*pe_1*pe_1*v_4_11 + 0.5*v_4_12 + 0.5*pe_3*v_4_13 + 0.5*pe_2*v_4_14 + 0.5*pe_1*pe_2*v_4_15 + 0.5*po_1*v_5_6 + 0.5*po_2*pe_1*v_5_8 + 0.5*po_1*pe_1*pe_1*v_5_10 + 0.5*po_3*v_5_12 + 0.5*po_1*pe_2*v_5_14 + 0.5*po_1*pe_1*v_6_8 + 0.5*po_1*po_1*pe_1*v_6_9 + 0.5*po_2*v_6_12 + 0.5*po_1*po_2*v_6_13 + 0.5*pe_1*po_1*pe_1*v_7_8 + 0.5*pe_1*po_2*v_7_12
    recflux_5 <- 0.5*pe_2*v_0_5 + 0.5*po_1*po_1*v_0_7 + 0.5*pe_2*po_1*v_0_13 + 0.5*po_1*po_1*po_1*v_0_15 + 0.5*po_2*v_1_4 + 0.5*v_1_5 + 0.5*pe_1*po_1*v_1_6 + 0.5*po_1*v_1_7 + 0.5*po_2*po_1*v_1_12 + 0.5*po_1*v_1_13 + 0.5*pe_1*po_1*po_1*v_1_14 + 0.5*po_1*po_1*v_1_15 + 0.5*pe_1*pe_1*v_2_5 + 0.5*pe_1*pe_1*po_1*v_2_13 + 0.5*po_1*pe_1*v_3_4 + 0.5*pe_1*v_3_5 + 0.5*po_1*pe_1*po_1*v_3_12 + 0.5*pe_1*po_1*v_3_13 + 0.5*v_4_5 + 0.5*po_1*v_4_7 + 0.5*po_2*pe_1*v_4_9 + 0.5*po_1*pe_1*pe_1*v_4_11 + 0.5*po_3*v_4_13 + 0.5*po_1*pe_2*v_4_15 + 1*v_5_5 + 0.5*pe_1*v_5_6 + 0.5*v_5_7 + 0.5*pe_2*pe_1*v_5_8 + 0.5*pe_1*v_5_9 + 0.5*pe_1*pe_1*pe_1*v_5_10 + 0.5*pe_1*pe_1*v_5_11 + 0.5*pe_3*v_5_12 + 0.5*v_5_13 + 0.5*pe_1*pe_2*v_5_14 + 0.5*pe_2*v_5_15 + 0.5*pe_1*po_1*pe_1*v_6_9 + 0.5*pe_1*po_2*v_6_13 + 0.5*po_1*po_1*pe_1*v_7_8 + 0.5*po_1*pe_1*v_7_9 + 0.5*po_1*po_2*v_7_12 + 0.5*po_2*v_7_13
    recflux_6 <- 0.5*pe_1*v_0_6 + 0.5*po_1*pe_1*v_0_7 + 0.5*pe_1*po_1*v_0_14 + 0.5*po_1*pe_1*po_1*v_0_15 + 0.5*pe_1*pe_1*v_1_6 + 0.5*pe_1*pe_1*po_1*v_1_14 + 0.5*po_1*v_2_4 + 0.5*pe_1*po_1*v_2_5 + 0.5*v_2_6 + 0.5*po_2*v_2_7 + 0.5*po_1*po_1*v_2_12 + 0.5*pe_1*po_1*po_1*v_2_13 + 0.5*po_1*v_2_14 + 0.5*po_2*po_1*v_2_15 + 0.5*po_1*po_1*v_3_4 + 0.5*pe_2*v_3_6 + 0.5*po_1*po_1*po_1*v_3_12 + 0.5*pe_2*po_1*v_3_14 + 0.5*v_4_6 + 0.5*po_1*v_4_7 + 0.5*po_1*pe_1*v_4_10 + 0.5*po_1*po_1*pe_1*v_4_11 + 0.5*po_2*v_4_14 + 0.5*po_1*po_2*v_4_15 + 0.5*pe_1*v_5_6 + 0.5*pe_1*po_1*pe_1*v_5_10 + 0.5*pe_1*po_2*v_5_14 + 1*v_6_6 + 0.5*v_6_7 + 0.5*pe_1*pe_1*v_6_8 + 0.5*pe_1*pe_1*pe_1*v_6_9 + 0.5*pe_1*v_6_10 + 0.5*pe_2*pe_1*v_6_11 + 0.5*pe_2*v_6_12 + 0.5*pe_1*pe_2*v_6_13 + 0.5*v_6_14 + 0.5*pe_3*v_6_15 + 0.5*po_1*pe_1*pe_1*v_7_8 + 0.5*po_2*pe_1*v_7_10 + 0.5*po_1*pe_2*v_7_12 + 0.5*po_3*v_7_14
    recflux_7 <- 0.5*pe_1*pe_1*v_0_7 + 0.5*pe_1*pe_1*po_1*v_0_15 + 0.5*po_1*pe_1*v_1_6 + 0.5*pe_1*v_1_7 + 0.5*po_1*pe_1*po_1*v_1_14 + 0.5*pe_1*po_1*v_1_15 + 0.5*po_1*po_1*v_2_5 + 0.5*pe_2*v_2_7 + 0.5*po_1*po_1*po_1*v_2_13 + 0.5*pe_2*po_1*v_2_15 + 0.5*pe_1*po_1*v_3_4 + 0.5*po_1*v_3_5 + 0.5*po_2*v_3_6 + 0.5*v_3_7 + 0.5*pe_1*po_1*po_1*v_3_12 + 0.5*po_1*po_1*v_3_13 + 0.5*po_2*po_1*v_3_14 + 0.5*po_1*v_3_15 + 0.5*pe_1*v_4_7 + 0.5*pe_1*po_1*pe_1*v_4_11 + 0.5*pe_1*po_2*v_4_15 + 0.5*po_1*v_5_6 + 0.5*v_5_7 + 0.5*po_1*po_1*pe_1*v_5_10 + 0.5*po_1*pe_1*v_5_11 + 0.5*po_1*po_2*v_5_14 + 0.5*po_2*v_5_15 + 0.5*v_6_7 + 0.5*po_1*pe_1*pe_1*v_6_9 + 0.5*po_2*pe_1*v_6_11 + 0.5*po_1*pe_2*v_6_13 + 0.5*po_3*v_6_15 + 1*v_7_7 + 0.5*pe_1*pe_1*pe_1*v_7_8 + 0.5*pe_1*pe_1*v_7_9 + 0.5*pe_2*pe_1*v_7_10 + 0.5*pe_1*v_7_11 + 0.5*pe_1*pe_2*v_7_12 + 0.5*pe_2*v_7_13 + 0.5*pe_3*v_7_14 + 0.5*v_7_15
    recflux_8 <- 0.5*v_0_8 + 0.5*po_3*v_0_9 + 0.5*po_2*v_0_10 + 0.5*pe_1*po_2*v_0_11 + 0.5*po_1*v_0_12 + 0.5*pe_2*po_1*v_0_13 + 0.5*pe_1*po_1*v_0_14 + 0.5*pe_1*pe_1*po_1*v_0_15 + 0.5*pe_3*v_1_8 + 0.5*po_1*po_2*v_1_10 + 0.5*po_2*po_1*v_1_12 + 0.5*po_1*pe_1*po_1*v_1_14 + 0.5*pe_2*v_2_8 + 0.5*po_1*pe_2*v_2_9 + 0.5*po_1*po_1*v_2_12 + 0.5*po_1*po_1*po_1*v_2_13 + 0.5*pe_1*pe_2*v_3_8 + 0.5*pe_1*po_1*po_1*v_3_12 + 0.5*pe_1*v_4_8 + 0.5*po_2*pe_1*v_4_9 + 0.5*po_1*pe_1*v_4_10 + 0.5*pe_1*po_1*pe_1*v_4_11 + 0.5*pe_2*pe_1*v_5_8 + 0.5*po_1*po_1*pe_1*v_5_10 + 0.5*pe_1*pe_1*v_6_8 + 0.5*po_1*pe_1*pe_1*v_6_9 + 0.5*pe_1*pe_1*pe_1*v_7_8 + 1*v_8_8 + 0.5*v_8_9 + 0.5*v_8_10 + 0.5*pe_1*v_8_11 + 0.5*v_8_12 + 0.5*pe_2*v_8_13 + 0.5*pe_1*v_8_14 + 0.5*pe_1*pe_1*v_8_15 + 0.5*po_1*v_9_10 + 0.5*po_2*v_9_12 + 0.5*po_1*pe_1*v_9_14 + 0.5*po_1*v_10_12 + 0.5*po_1*po_1*v_10_13 + 0.5*pe_1*po_1*v_11_12
    recflux_9 <- 0.5*pe_3*v_0_9 + 0.5*po_1*po_2*v_0_11 + 0.5*po_2*po_1*v_0_13 + 0.5*po_1*pe_1*po_1*v_0_15 + 0.5*po_3*v_1_8 + 0.5*v_1_9 + 0.5*pe_1*po_2*v_1_10 + 0.5*po_2*v_1_11 + 0.5*pe_2*po_1*v_1_12 + 0.5*po_1*v_1_13 + 0.5*pe_1*pe_1*po_1*v_1_14 + 0.5*pe_1*po_1*v_1_15 + 0.5*pe_1*pe_2*v_2_9 + 0.5*pe_1*po_1*po_1*v_2_13 + 0.5*po_1*pe_2*v_3_8 + 0.5*pe_2*v_3_9 + 0.5*po_1*po_1*po_1*v_3_12 + 0.5*po_1*po_1*v_3_13 + 0.5*pe_2*pe_1*v_4_9 + 0.5*po_1*po_1*pe_1*v_4_11 + 0.5*po_2*pe_1*v_5_8 + 0.5*pe_1*v_5_9 + 0.5*pe_1*po_1*pe_1*v_5_10 + 0.5*po_1*pe_1*v_5_11 + 0.5*pe_1*pe_1*pe_1*v_6_9 + 0.5*po_1*pe_1*pe_1*v_7_8 + 0.5*pe_1*pe_1*v_7_9 + 0.5*v_8_9 + 0.5*po_1*v_8_11 + 0.5*po_2*v_8_13 + 0.5*po_1*pe_1*v_8_15 + 1*v_9_9 + 0.5*pe_1*v_9_10 + 0.5*v_9_11 + 0.5*pe_2*v_9_12 + 0.5*v_9_13 + 0.5*pe_1*pe_1*v_9_14 + 0.5*pe_1*v_9_15 + 0.5*pe_1*po_1*v_10_13 + 0.5*po_1*po_1*v_11_12 + 0.5*po_1*v_11_13
    recflux_10 <- 0.5*pe_2*v_0_10 + 0.5*po_1*pe_2*v_0_11 + 0.5*po_1*po_1*v_0_14 + 0.5*po_1*po_1*po_1*v_0_15 + 0.5*pe_1*pe_2*v_1_10 + 0.5*pe_1*po_1*po_1*v_1_14 + 0.5*po_2*v_2_8 + 0.5*pe_1*po_2*v_2_9 + 0.5*v_2_10 + 0.5*po_3*v_2_11 + 0.5*pe_1*po_1*v_2_12 + 0.5*pe_1*pe_1*po_1*v_2_13 + 0.5*po_1*v_2_14 + 0.5*pe_2*po_1*v_2_15 + 0.5*po_1*po_2*v_3_8 + 0.5*pe_3*v_3_10 + 0.5*po_1*pe_1*po_1*v_3_12 + 0.5*po_2*po_1*v_3_14 + 0.5*pe_1*pe_1*v_4_10 + 0.5*po_1*pe_1*pe_1*v_4_11 + 0.5*pe_1*pe_1*pe_1*v_5_10 + 0.5*po_1*pe_1*v_6_8 + 0.5*pe_1*po_1*pe_1*v_6_9 + 0.5*pe_1*v_6_10 + 0.5*po_2*pe_1*v_6_11 + 0.5*po_1*po_1*pe_1*v_7_8 + 0.5*pe_2*pe_1*v_7_10 + 0.5*v_8_10 + 0.5*po_1*v_8_11 + 0.5*po_1*v_8_14 + 0.5*po_1*po_1*v_8_15 + 0.5*pe_1*v_9_10 + 0.5*pe_1*po_1*v_9_14 + 1*v_10_10 + 0.5*v_10_11 + 0.5*pe_1*v_10_12 + 0.5*pe_1*pe_1*v_10_13 + 0.5*v_10_14 + 0.5*pe_2*v_10_15 + 0.5*po_1*pe_1*v_11_12 + 0.5*po_2*v_11_14
    recflux_11 <- 0.5*pe_1*pe_2*v_0_11 + 0.5*pe_1*po_1*po_1*v_0_15 + 0.5*po_1*pe_2*v_1_10 + 0.5*pe_2*v_1_11 + 0.5*po_1*po_1*po_1*v_1_14 + 0.5*po_1*po_1*v_1_15 + 0.5*po_1*po_2*v_2_9 + 0.5*pe_3*v_2_11 + 0.5*po_1*pe_1*po_1*v_2_13 + 0.5*po_2*po_1*v_2_15 + 0.5*pe_1*po_2*v_3_8 + 0.5*po_2*v_3_9 + 0.5*po_3*v_3_10 + 0.5*v_3_11 + 0.5*pe_1*pe_1*po_1*v_3_12 + 0.5*pe_1*po_1*v_3_13 + 0.5*pe_2*po_1*v_3_14 + 0.5*po_1*v_3_15 + 0.5*pe_1*pe_1*pe_1*v_4_11 + 0.5*po_1*pe_1*pe_1*v_5_10 + 0.5*pe_1*pe_1*v_5_11 + 0.5*po_1*po_1*pe_1*v_6_9 + 0.5*pe_2*pe_1*v_6_11 + 0.5*pe_1*po_1*pe_1*v_7_8 + 0.5*po_1*pe_1*v_7_9 + 0.5*po_2*pe_1*v_7_10 + 0.5*pe_1*v_7_11 + 0.5*pe_1*v_8_11 + 0.5*pe_1*po_1*v_8_15 + 0.5*po_1*v_9_10 + 0.5*v_9_11 + 0.5*po_1*po_1*v_9_14 + 0.5*po_1*v_9_15 + 0.5*v_10_11 + 0.5*po_1*pe_1*v_10_13 + 0.5*po_2*v_10_15 + 1*v_11_11 + 0.5*pe_1*pe_1*v_11_12 + 0.5*pe_1*v_11_13 + 0.5*pe_2*v_11_14 + 0.5*v_11_15
    recflux_12 <- 0.5*pe_1*v_0_12 + 0.5*po_2*pe_1*v_0_13 + 0.5*po_1*pe_1*v_0_14 + 0.5*pe_1*po_1*pe_1*v_0_15 + 0.5*pe_2*pe_1*v_1_12 + 0.5*po_1*po_1*pe_1*v_1_14 + 0.5*pe_1*pe_1*v_2_12 + 0.5*po_1*pe_1*pe_1*v_2_13 + 0.5*pe_1*pe_1*pe_1*v_3_12 + 0.5*po_1*v_4_8 + 0.5*pe_2*po_1*v_4_9 + 0.5*pe_1*po_1*v_4_10 + 0.5*pe_1*pe_1*po_1*v_4_11 + 0.5*v_4_12 + 0.5*po_3*v_4_13 + 0.5*po_2*v_4_14 + 0.5*pe_1*po_2*v_4_15 + 0.5*po_2*po_1*v_5_8 + 0.5*po_1*pe_1*po_1*v_5_10 + 0.5*pe_3*v_5_12 + 0.5*po_1*po_2*v_5_14 + 0.5*po_1*po_1*v_6_8 + 0.5*po_1*po_1*po_1*v_6_9 + 0.5*pe_2*v_6_12 + 0.5*po_1*pe_2*v_6_13 + 0.5*pe_1*po_1*po_1*v_7_8 + 0.5*pe_1*pe_2*v_7_12 + 0.5*v_8_12 + 0.5*po_2*v_8_13 + 0.5*po_1*v_8_14 + 0.5*pe_1*po_1*v_8_15 + 0.5*pe_2*v_9_12 + 0.5*po_1*po_1*v_9_14 + 0.5*pe_1*v_10_12 + 0.5*po_1*pe_1*v_10_13 + 0.5*pe_1*pe_1*v_11_12 + 1*v_12_12 + 0.5*v_12_13 + 0.5*v_12_14 + 0.5*pe_1*v_12_15 + 0.5*po_1*v_13_14
    recflux_13 <- 0.5*pe_2*pe_1*v_0_13 + 0.5*po_1*po_1*pe_1*v_0_15 + 0.5*po_2*pe_1*v_1_12 + 0.5*pe_1*v_1_13 + 0.5*pe_1*po_1*pe_1*v_1_14 + 0.5*po_1*pe_1*v_1_15 + 0.5*pe_1*pe_1*pe_1*v_2_13 + 0.5*po_1*pe_1*pe_1*v_3_12 + 0.5*pe_1*pe_1*v_3_13 + 0.5*po_2*po_1*v_4_9 + 0.5*po_1*pe_1*po_1*v_4_11 + 0.5*pe_3*v_4_13 + 0.5*po_1*po_2*v_4_15 + 0.5*pe_2*po_1*v_5_8 + 0.5*po_1*v_5_9 + 0.5*pe_1*pe_1*po_1*v_5_10 + 0.5*pe_1*po_1*v_5_11 + 0.5*po_3*v_5_12 + 0.5*v_5_13 + 0.5*pe_1*po_2*v_5_14 + 0.5*po_2*v_5_15 + 0.5*pe_1*po_1*po_1*v_6_9 + 0.5*pe_1*pe_2*v_6_13 + 0.5*po_1*po_1*po_1*v_7_8 + 0.5*po_1*po_1*v_7_9 + 0.5*po_1*pe_2*v_7_12 + 0.5*pe_2*v_7_13 + 0.5*pe_2*v_8_13 + 0.5*po_1*po_1*v_8_15 + 0.5*po_2*v_9_12 + 0.5*v_9_13 + 0.5*pe_1*po_1*v_9_14 + 0.5*po_1*v_9_15 + 0.5*pe_1*pe_1*v_10_13 + 0.5*po_1*pe_1*v_11_12 + 0.5*pe_1*v_11_13 + 0.5*v_12_13 + 0.5*po_1*v_12_15 + 1*v_13_13 + 0.5*pe_1*v_13_14 + 0.5*v_13_15
    recflux_14 <- 0.5*pe_1*pe_1*v_0_14 + 0.5*po_1*pe_1*pe_1*v_0_15 + 0.5*pe_1*pe_1*pe_1*v_1_14 + 0.5*po_1*pe_1*v_2_12 + 0.5*pe_1*po_1*pe_1*v_2_13 + 0.5*pe_1*v_2_14 + 0.5*po_2*pe_1*v_2_15 + 0.5*po_1*po_1*pe_1*v_3_12 + 0.5*pe_2*pe_1*v_3_14 + 0.5*po_1*po_1*v_4_10 + 0.5*po_1*po_1*po_1*v_4_11 + 0.5*pe_2*v_4_14 + 0.5*po_1*pe_2*v_4_15 + 0.5*pe_1*po_1*po_1*v_5_10 + 0.5*pe_1*pe_2*v_5_14 + 0.5*pe_1*po_1*v_6_8 + 0.5*pe_1*pe_1*po_1*v_6_9 + 0.5*po_1*v_6_10 + 0.5*pe_2*po_1*v_6_11 + 0.5*po_2*v_6_12 + 0.5*pe_1*po_2*v_6_13 + 0.5*v_6_14 + 0.5*po_3*v_6_15 + 0.5*po_1*pe_1*po_1*v_7_8 + 0.5*po_2*po_1*v_7_10 + 0.5*po_1*po_2*v_7_12 + 0.5*pe_3*v_7_14 + 0.5*pe_1*v_8_14 + 0.5*po_1*pe_1*v_8_15 + 0.5*pe_1*pe_1*v_9_14 + 0.5*po_1*v_10_12 + 0.5*pe_1*po_1*v_10_13 + 0.5*v_10_14 + 0.5*po_2*v_10_15 + 0.5*po_1*po_1*v_11_12 + 0.5*pe_2*v_11_14 + 0.5*v_12_14 + 0.5*po_1*v_12_15 + 0.5*pe_1*v_13_14 + 1*v_14_14 + 0.5*v_14_15
    recflux_15 <- 0.5*pe_1*pe_1*pe_1*v_0_15 + 0.5*po_1*pe_1*pe_1*v_1_14 + 0.5*pe_1*pe_1*v_1_15 + 0.5*po_1*po_1*pe_1*v_2_13 + 0.5*pe_2*pe_1*v_2_15 + 0.5*pe_1*po_1*pe_1*v_3_12 + 0.5*po_1*pe_1*v_3_13 + 0.5*po_2*pe_1*v_3_14 + 0.5*pe_1*v_3_15 + 0.5*pe_1*po_1*po_1*v_4_11 + 0.5*pe_1*pe_2*v_4_15 + 0.5*po_1*po_1*po_1*v_5_10 + 0.5*po_1*po_1*v_5_11 + 0.5*po_1*pe_2*v_5_14 + 0.5*pe_2*v_5_15 + 0.5*po_1*pe_1*po_1*v_6_9 + 0.5*po_2*po_1*v_6_11 + 0.5*po_1*po_2*v_6_13 + 0.5*pe_3*v_6_15 + 0.5*pe_1*pe_1*po_1*v_7_8 + 0.5*pe_1*po_1*v_7_9 + 0.5*pe_2*po_1*v_7_10 + 0.5*po_1*v_7_11 + 0.5*pe_1*po_2*v_7_12 + 0.5*po_2*v_7_13 + 0.5*po_3*v_7_14 + 0.5*v_7_15 + 0.5*pe_1*pe_1*v_8_15 + 0.5*po_1*pe_1*v_9_14 + 0.5*pe_1*v_9_15 + 0.5*po_1*po_1*v_10_13 + 0.5*pe_2*v_10_15 + 0.5*pe_1*po_1*v_11_12 + 0.5*po_1*v_11_13 + 0.5*po_2*v_11_14 + 0.5*v_11_15 + 0.5*pe_1*v_12_15 + 0.5*po_1*v_13_14 + 0.5*v_13_15 + 0.5*v_14_15 + 1*v_15_15

    # ---- provirus formation weights g_i = sum_k P_ik * recflux_k ----
    g_0 <- pm_0*recflux_0 + pm_1*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_4*recflux_15
    g_1 <- pm_1*recflux_0 + pm_0*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_4*recflux_14 + pm_3*recflux_15
    g_2 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_0*recflux_2 + pm_1*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_4*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15
    g_3 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_1*recflux_2 + pm_0*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_4*recflux_12 + pm_3*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15
    g_4 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_0*recflux_4 + pm_1*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_4*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15
    g_5 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_1*recflux_4 + pm_0*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_4*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15
    g_6 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_0*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_4*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15
    g_7 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_1*recflux_6 + pm_0*recflux_7 + pm_4*recflux_8 + pm_3*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15
    g_8 <- pm_1*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_4*recflux_7 + pm_0*recflux_8 + pm_1*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_3*recflux_15
    g_9 <- pm_2*recflux_0 + pm_1*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_4*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_0*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_3*recflux_14 + pm_2*recflux_15
    g_10 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_1*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_4*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_0*recflux_10 + pm_1*recflux_11 + pm_2*recflux_12 + pm_3*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15
    g_11 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_2*recflux_2 + pm_1*recflux_3 + pm_4*recflux_4 + pm_3*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_1*recflux_10 + pm_0*recflux_11 + pm_3*recflux_12 + pm_2*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15
    g_12 <- pm_2*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_4*recflux_3 + pm_1*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_3*recflux_7 + pm_1*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_3*recflux_11 + pm_0*recflux_12 + pm_1*recflux_13 + pm_1*recflux_14 + pm_2*recflux_15
    g_13 <- pm_3*recflux_0 + pm_2*recflux_1 + pm_4*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_1*recflux_5 + pm_3*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_1*recflux_9 + pm_3*recflux_10 + pm_2*recflux_11 + pm_1*recflux_12 + pm_0*recflux_13 + pm_2*recflux_14 + pm_1*recflux_15
    g_14 <- pm_3*recflux_0 + pm_4*recflux_1 + pm_2*recflux_2 + pm_3*recflux_3 + pm_2*recflux_4 + pm_3*recflux_5 + pm_1*recflux_6 + pm_2*recflux_7 + pm_2*recflux_8 + pm_3*recflux_9 + pm_1*recflux_10 + pm_2*recflux_11 + pm_1*recflux_12 + pm_2*recflux_13 + pm_0*recflux_14 + pm_1*recflux_15
    g_15 <- pm_4*recflux_0 + pm_3*recflux_1 + pm_3*recflux_2 + pm_2*recflux_3 + pm_3*recflux_4 + pm_2*recflux_5 + pm_2*recflux_6 + pm_1*recflux_7 + pm_3*recflux_8 + pm_2*recflux_9 + pm_2*recflux_10 + pm_1*recflux_11 + pm_2*recflux_12 + pm_1*recflux_13 + pm_1*recflux_14 + pm_0*recflux_15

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
    d/dt(tij_7_7) <- (rw_7_7 < -0.5) * (kinfect_super * ti_7 * g_7) - kdeath_infected * tij_7_7
    d/dt(tij_7_8) <- (rw_7_8 < -0.5) * (kinfect_super * (ti_7 * g_8 + ti_8 * g_7)) - kdeath_infected * tij_7_8
    d/dt(tij_7_9) <- (rw_7_9 < -0.5) * (kinfect_super * (ti_7 * g_9 + ti_9 * g_7)) - kdeath_infected * tij_7_9
    d/dt(tij_7_10) <- (rw_7_10 < -0.5) * (kinfect_super * (ti_7 * g_10 + ti_10 * g_7)) - kdeath_infected * tij_7_10
    d/dt(tij_7_11) <- (rw_7_11 < -0.5) * (kinfect_super * (ti_7 * g_11 + ti_11 * g_7)) - kdeath_infected * tij_7_11
    d/dt(tij_7_12) <- (rw_7_12 < -0.5) * (kinfect_super * (ti_7 * g_12 + ti_12 * g_7)) - kdeath_infected * tij_7_12
    d/dt(tij_7_13) <- (rw_7_13 < -0.5) * (kinfect_super * (ti_7 * g_13 + ti_13 * g_7)) - kdeath_infected * tij_7_13
    d/dt(tij_7_14) <- (rw_7_14 < -0.5) * (kinfect_super * (ti_7 * g_14 + ti_14 * g_7)) - kdeath_infected * tij_7_14
    d/dt(tij_7_15) <- (rw_7_15 < -0.5) * (kinfect_super * (ti_7 * g_15 + ti_15 * g_7)) - kdeath_infected * tij_7_15
    d/dt(tij_8_8) <- (rw_8_8 < -0.5) * (kinfect_super * ti_8 * g_8) - kdeath_infected * tij_8_8
    d/dt(tij_8_9) <- (rw_8_9 < -0.5) * (kinfect_super * (ti_8 * g_9 + ti_9 * g_8)) - kdeath_infected * tij_8_9
    d/dt(tij_8_10) <- (rw_8_10 < -0.5) * (kinfect_super * (ti_8 * g_10 + ti_10 * g_8)) - kdeath_infected * tij_8_10
    d/dt(tij_8_11) <- (rw_8_11 < -0.5) * (kinfect_super * (ti_8 * g_11 + ti_11 * g_8)) - kdeath_infected * tij_8_11
    d/dt(tij_8_12) <- (rw_8_12 < -0.5) * (kinfect_super * (ti_8 * g_12 + ti_12 * g_8)) - kdeath_infected * tij_8_12
    d/dt(tij_8_13) <- (rw_8_13 < -0.5) * (kinfect_super * (ti_8 * g_13 + ti_13 * g_8)) - kdeath_infected * tij_8_13
    d/dt(tij_8_14) <- (rw_8_14 < -0.5) * (kinfect_super * (ti_8 * g_14 + ti_14 * g_8)) - kdeath_infected * tij_8_14
    d/dt(tij_8_15) <- (rw_8_15 < -0.5) * (kinfect_super * (ti_8 * g_15 + ti_15 * g_8)) - kdeath_infected * tij_8_15
    d/dt(tij_9_9) <- (rw_9_9 < -0.5) * (kinfect_super * ti_9 * g_9) - kdeath_infected * tij_9_9
    d/dt(tij_9_10) <- (rw_9_10 < -0.5) * (kinfect_super * (ti_9 * g_10 + ti_10 * g_9)) - kdeath_infected * tij_9_10
    d/dt(tij_9_11) <- (rw_9_11 < -0.5) * (kinfect_super * (ti_9 * g_11 + ti_11 * g_9)) - kdeath_infected * tij_9_11
    d/dt(tij_9_12) <- (rw_9_12 < -0.5) * (kinfect_super * (ti_9 * g_12 + ti_12 * g_9)) - kdeath_infected * tij_9_12
    d/dt(tij_9_13) <- (rw_9_13 < -0.5) * (kinfect_super * (ti_9 * g_13 + ti_13 * g_9)) - kdeath_infected * tij_9_13
    d/dt(tij_9_14) <- (rw_9_14 < -0.5) * (kinfect_super * (ti_9 * g_14 + ti_14 * g_9)) - kdeath_infected * tij_9_14
    d/dt(tij_9_15) <- (rw_9_15 < -0.5) * (kinfect_super * (ti_9 * g_15 + ti_15 * g_9)) - kdeath_infected * tij_9_15
    d/dt(tij_10_10) <- (rw_10_10 < -0.5) * (kinfect_super * ti_10 * g_10) - kdeath_infected * tij_10_10
    d/dt(tij_10_11) <- (rw_10_11 < -0.5) * (kinfect_super * (ti_10 * g_11 + ti_11 * g_10)) - kdeath_infected * tij_10_11
    d/dt(tij_10_12) <- (rw_10_12 < -0.5) * (kinfect_super * (ti_10 * g_12 + ti_12 * g_10)) - kdeath_infected * tij_10_12
    d/dt(tij_10_13) <- (rw_10_13 < -0.5) * (kinfect_super * (ti_10 * g_13 + ti_13 * g_10)) - kdeath_infected * tij_10_13
    d/dt(tij_10_14) <- (rw_10_14 < -0.5) * (kinfect_super * (ti_10 * g_14 + ti_14 * g_10)) - kdeath_infected * tij_10_14
    d/dt(tij_10_15) <- (rw_10_15 < -0.5) * (kinfect_super * (ti_10 * g_15 + ti_15 * g_10)) - kdeath_infected * tij_10_15
    d/dt(tij_11_11) <- (rw_11_11 < -0.5) * (kinfect_super * ti_11 * g_11) - kdeath_infected * tij_11_11
    d/dt(tij_11_12) <- (rw_11_12 < -0.5) * (kinfect_super * (ti_11 * g_12 + ti_12 * g_11)) - kdeath_infected * tij_11_12
    d/dt(tij_11_13) <- (rw_11_13 < -0.5) * (kinfect_super * (ti_11 * g_13 + ti_13 * g_11)) - kdeath_infected * tij_11_13
    d/dt(tij_11_14) <- (rw_11_14 < -0.5) * (kinfect_super * (ti_11 * g_14 + ti_14 * g_11)) - kdeath_infected * tij_11_14
    d/dt(tij_11_15) <- (rw_11_15 < -0.5) * (kinfect_super * (ti_11 * g_15 + ti_15 * g_11)) - kdeath_infected * tij_11_15
    d/dt(tij_12_12) <- (rw_12_12 < -0.5) * (kinfect_super * ti_12 * g_12) - kdeath_infected * tij_12_12
    d/dt(tij_12_13) <- (rw_12_13 < -0.5) * (kinfect_super * (ti_12 * g_13 + ti_13 * g_12)) - kdeath_infected * tij_12_13
    d/dt(tij_12_14) <- (rw_12_14 < -0.5) * (kinfect_super * (ti_12 * g_14 + ti_14 * g_12)) - kdeath_infected * tij_12_14
    d/dt(tij_12_15) <- (rw_12_15 < -0.5) * (kinfect_super * (ti_12 * g_15 + ti_15 * g_12)) - kdeath_infected * tij_12_15
    d/dt(tij_13_13) <- (rw_13_13 < -0.5) * (kinfect_super * ti_13 * g_13) - kdeath_infected * tij_13_13
    d/dt(tij_13_14) <- (rw_13_14 < -0.5) * (kinfect_super * (ti_13 * g_14 + ti_14 * g_13)) - kdeath_infected * tij_13_14
    d/dt(tij_13_15) <- (rw_13_15 < -0.5) * (kinfect_super * (ti_13 * g_15 + ti_15 * g_13)) - kdeath_infected * tij_13_15
    d/dt(tij_14_14) <- (rw_14_14 < -0.5) * (kinfect_super * ti_14 * g_14) - kdeath_infected * tij_14_14
    d/dt(tij_14_15) <- (rw_14_15 < -0.5) * (kinfect_super * (ti_14 * g_15 + ti_15 * g_14)) - kdeath_infected * tij_14_15
    d/dt(tij_15_15) <- (rw_15_15 < -0.5) * (kinfect_super * ti_15 * g_15) - kdeath_infected * tij_15_15

    # ---- infectious virions (homozygous v_ii and heterozygous v_ij) ----
    d/dt(v_0_0) <- (1 - eps_m0) * n_burst * kdeath_infected * (ti_0 + tij_0_0 + 0.25*(tij_0_1 + tij_0_2 + tij_0_3 + tij_0_4 + tij_0_5 + tij_0_6 + tij_0_7 + tij_0_8 + tij_0_9 + tij_0_10 + tij_0_11 + tij_0_12 + tij_0_13 + tij_0_14 + tij_0_15)) - kel_virus * v_0_0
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
    d/dt(v_1_1) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_1 + tij_1_1 + 0.25*(tij_0_1 + tij_1_2 + tij_1_3 + tij_1_4 + tij_1_5 + tij_1_6 + tij_1_7 + tij_1_8 + tij_1_9 + tij_1_10 + tij_1_11 + tij_1_12 + tij_1_13 + tij_1_14 + tij_1_15)) - kel_virus * v_1_1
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
    d/dt(v_2_2) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_2 + tij_2_2 + 0.25*(tij_0_2 + tij_1_2 + tij_2_3 + tij_2_4 + tij_2_5 + tij_2_6 + tij_2_7 + tij_2_8 + tij_2_9 + tij_2_10 + tij_2_11 + tij_2_12 + tij_2_13 + tij_2_14 + tij_2_15)) - kel_virus * v_2_2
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
    d/dt(v_3_3) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_3 + tij_3_3 + 0.25*(tij_0_3 + tij_1_3 + tij_2_3 + tij_3_4 + tij_3_5 + tij_3_6 + tij_3_7 + tij_3_8 + tij_3_9 + tij_3_10 + tij_3_11 + tij_3_12 + tij_3_13 + tij_3_14 + tij_3_15)) - kel_virus * v_3_3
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
    d/dt(v_4_4) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_4 + tij_4_4 + 0.25*(tij_0_4 + tij_1_4 + tij_2_4 + tij_3_4 + tij_4_5 + tij_4_6 + tij_4_7 + tij_4_8 + tij_4_9 + tij_4_10 + tij_4_11 + tij_4_12 + tij_4_13 + tij_4_14 + tij_4_15)) - kel_virus * v_4_4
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
    d/dt(v_5_5) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_5 + tij_5_5 + 0.25*(tij_0_5 + tij_1_5 + tij_2_5 + tij_3_5 + tij_4_5 + tij_5_6 + tij_5_7 + tij_5_8 + tij_5_9 + tij_5_10 + tij_5_11 + tij_5_12 + tij_5_13 + tij_5_14 + tij_5_15)) - kel_virus * v_5_5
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
    d/dt(v_6_6) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_6 + tij_6_6 + 0.25*(tij_0_6 + tij_1_6 + tij_2_6 + tij_3_6 + tij_4_6 + tij_5_6 + tij_6_7 + tij_6_8 + tij_6_9 + tij_6_10 + tij_6_11 + tij_6_12 + tij_6_13 + tij_6_14 + tij_6_15)) - kel_virus * v_6_6
    d/dt(v_6_7) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_7 - kel_virus * v_6_7
    d/dt(v_6_8) <- (1 - 0.5*(eps_m2 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_6_8 - kel_virus * v_6_8
    d/dt(v_6_9) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_9 - kel_virus * v_6_9
    d/dt(v_6_10) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_10 - kel_virus * v_6_10
    d/dt(v_6_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_11 - kel_virus * v_6_11
    d/dt(v_6_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_6_12 - kel_virus * v_6_12
    d/dt(v_6_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_13 - kel_virus * v_6_13
    d/dt(v_6_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_6_14 - kel_virus * v_6_14
    d/dt(v_6_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_6_15 - kel_virus * v_6_15
    d/dt(v_7_7) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_7 + tij_7_7 + 0.25*(tij_0_7 + tij_1_7 + tij_2_7 + tij_3_7 + tij_4_7 + tij_5_7 + tij_6_7 + tij_7_8 + tij_7_9 + tij_7_10 + tij_7_11 + tij_7_12 + tij_7_13 + tij_7_14 + tij_7_15)) - kel_virus * v_7_7
    d/dt(v_7_8) <- (1 - 0.5*(eps_m3 + eps_m1)) * 0.5 * n_burst * kdeath_infected * tij_7_8 - kel_virus * v_7_8
    d/dt(v_7_9) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_9 - kel_virus * v_7_9
    d/dt(v_7_10) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_10 - kel_virus * v_7_10
    d/dt(v_7_11) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_11 - kel_virus * v_7_11
    d/dt(v_7_12) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_7_12 - kel_virus * v_7_12
    d/dt(v_7_13) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_13 - kel_virus * v_7_13
    d/dt(v_7_14) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_7_14 - kel_virus * v_7_14
    d/dt(v_7_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_7_15 - kel_virus * v_7_15
    d/dt(v_8_8) <- (1 - eps_m1) * n_burst * kdeath_infected * (ti_8 + tij_8_8 + 0.25*(tij_0_8 + tij_1_8 + tij_2_8 + tij_3_8 + tij_4_8 + tij_5_8 + tij_6_8 + tij_7_8 + tij_8_9 + tij_8_10 + tij_8_11 + tij_8_12 + tij_8_13 + tij_8_14 + tij_8_15)) - kel_virus * v_8_8
    d/dt(v_8_9) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_9 - kel_virus * v_8_9
    d/dt(v_8_10) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_10 - kel_virus * v_8_10
    d/dt(v_8_11) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_11 - kel_virus * v_8_11
    d/dt(v_8_12) <- (1 - 0.5*(eps_m1 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_8_12 - kel_virus * v_8_12
    d/dt(v_8_13) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_13 - kel_virus * v_8_13
    d/dt(v_8_14) <- (1 - 0.5*(eps_m1 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_8_14 - kel_virus * v_8_14
    d/dt(v_8_15) <- (1 - 0.5*(eps_m1 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_8_15 - kel_virus * v_8_15
    d/dt(v_9_9) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_9 + tij_9_9 + 0.25*(tij_0_9 + tij_1_9 + tij_2_9 + tij_3_9 + tij_4_9 + tij_5_9 + tij_6_9 + tij_7_9 + tij_8_9 + tij_9_10 + tij_9_11 + tij_9_12 + tij_9_13 + tij_9_14 + tij_9_15)) - kel_virus * v_9_9
    d/dt(v_9_10) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_10 - kel_virus * v_9_10
    d/dt(v_9_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_11 - kel_virus * v_9_11
    d/dt(v_9_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_9_12 - kel_virus * v_9_12
    d/dt(v_9_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_13 - kel_virus * v_9_13
    d/dt(v_9_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_9_14 - kel_virus * v_9_14
    d/dt(v_9_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_9_15 - kel_virus * v_9_15
    d/dt(v_10_10) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_10 + tij_10_10 + 0.25*(tij_0_10 + tij_1_10 + tij_2_10 + tij_3_10 + tij_4_10 + tij_5_10 + tij_6_10 + tij_7_10 + tij_8_10 + tij_9_10 + tij_10_11 + tij_10_12 + tij_10_13 + tij_10_14 + tij_10_15)) - kel_virus * v_10_10
    d/dt(v_10_11) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_11 - kel_virus * v_10_11
    d/dt(v_10_12) <- (1 - 0.5*(eps_m2 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_10_12 - kel_virus * v_10_12
    d/dt(v_10_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_13 - kel_virus * v_10_13
    d/dt(v_10_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_10_14 - kel_virus * v_10_14
    d/dt(v_10_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_10_15 - kel_virus * v_10_15
    d/dt(v_11_11) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_11 + tij_11_11 + 0.25*(tij_0_11 + tij_1_11 + tij_2_11 + tij_3_11 + tij_4_11 + tij_5_11 + tij_6_11 + tij_7_11 + tij_8_11 + tij_9_11 + tij_10_11 + tij_11_12 + tij_11_13 + tij_11_14 + tij_11_15)) - kel_virus * v_11_11
    d/dt(v_11_12) <- (1 - 0.5*(eps_m3 + eps_m2)) * 0.5 * n_burst * kdeath_infected * tij_11_12 - kel_virus * v_11_12
    d/dt(v_11_13) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_13 - kel_virus * v_11_13
    d/dt(v_11_14) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_11_14 - kel_virus * v_11_14
    d/dt(v_11_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_11_15 - kel_virus * v_11_15
    d/dt(v_12_12) <- (1 - eps_m2) * n_burst * kdeath_infected * (ti_12 + tij_12_12 + 0.25*(tij_0_12 + tij_1_12 + tij_2_12 + tij_3_12 + tij_4_12 + tij_5_12 + tij_6_12 + tij_7_12 + tij_8_12 + tij_9_12 + tij_10_12 + tij_11_12 + tij_12_13 + tij_12_14 + tij_12_15)) - kel_virus * v_12_12
    d/dt(v_12_13) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_13 - kel_virus * v_12_13
    d/dt(v_12_14) <- (1 - 0.5*(eps_m2 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_12_14 - kel_virus * v_12_14
    d/dt(v_12_15) <- (1 - 0.5*(eps_m2 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_12_15 - kel_virus * v_12_15
    d/dt(v_13_13) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_13 + tij_13_13 + 0.25*(tij_0_13 + tij_1_13 + tij_2_13 + tij_3_13 + tij_4_13 + tij_5_13 + tij_6_13 + tij_7_13 + tij_8_13 + tij_9_13 + tij_10_13 + tij_11_13 + tij_12_13 + tij_13_14 + tij_13_15)) - kel_virus * v_13_13
    d/dt(v_13_14) <- (1 - 0.5*(eps_m3 + eps_m3)) * 0.5 * n_burst * kdeath_infected * tij_13_14 - kel_virus * v_13_14
    d/dt(v_13_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_13_15 - kel_virus * v_13_15
    d/dt(v_14_14) <- (1 - eps_m3) * n_burst * kdeath_infected * (ti_14 + tij_14_14 + 0.25*(tij_0_14 + tij_1_14 + tij_2_14 + tij_3_14 + tij_4_14 + tij_5_14 + tij_6_14 + tij_7_14 + tij_8_14 + tij_9_14 + tij_10_14 + tij_11_14 + tij_12_14 + tij_13_14 + tij_14_15)) - kel_virus * v_14_14
    d/dt(v_14_15) <- (1 - 0.5*(eps_m3 + eps_m4)) * 0.5 * n_burst * kdeath_infected * tij_14_15 - kel_virus * v_14_15
    d/dt(v_15_15) <- (1 - eps_m4) * n_burst * kdeath_infected * (ti_15 + tij_15_15 + 0.25*(tij_0_15 + tij_1_15 + tij_2_15 + tij_3_15 + tij_4_15 + tij_5_15 + tij_6_15 + tij_7_15 + tij_8_15 + tij_9_15 + tij_10_15 + tij_11_15 + tij_12_15 + tij_13_15 + tij_14_15)) - kel_virus * v_15_15

    # ---- lumped non-infectious virions ----
    d/dt(v_noninf) <- n_burst * kdeath_infected * (eps_m0*(ti_0 + tij_0_0 + 0.25*(tij_0_1 + tij_0_2 + tij_0_3 + tij_0_4 + tij_0_5 + tij_0_6 + tij_0_7 + tij_0_8 + tij_0_9 + tij_0_10 + tij_0_11 + tij_0_12 + tij_0_13 + tij_0_14 + tij_0_15)) + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_1 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_2 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_3 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_4 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_5 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_6 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_7 + 0.5*(eps_m0 + eps_m1)*0.5*tij_0_8 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_9 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_10 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_11 + 0.5*(eps_m0 + eps_m2)*0.5*tij_0_12 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_13 + 0.5*(eps_m0 + eps_m3)*0.5*tij_0_14 + 0.5*(eps_m0 + eps_m4)*0.5*tij_0_15 + eps_m1*(ti_1 + tij_1_1 + 0.25*(tij_0_1 + tij_1_2 + tij_1_3 + tij_1_4 + tij_1_5 + tij_1_6 + tij_1_7 + tij_1_8 + tij_1_9 + tij_1_10 + tij_1_11 + tij_1_12 + tij_1_13 + tij_1_14 + tij_1_15)) + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_2 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_3 + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_4 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_5 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_6 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_7 + 0.5*(eps_m1 + eps_m1)*0.5*tij_1_8 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_1_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_1_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_1_15 + eps_m1*(ti_2 + tij_2_2 + 0.25*(tij_0_2 + tij_1_2 + tij_2_3 + tij_2_4 + tij_2_5 + tij_2_6 + tij_2_7 + tij_2_8 + tij_2_9 + tij_2_10 + tij_2_11 + tij_2_12 + tij_2_13 + tij_2_14 + tij_2_15)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_3 + 0.5*(eps_m1 + eps_m1)*0.5*tij_2_4 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_5 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_6 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_7 + 0.5*(eps_m1 + eps_m1)*0.5*tij_2_8 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_2_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_2_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_2_15 + eps_m2*(ti_3 + tij_3_3 + 0.25*(tij_0_3 + tij_1_3 + tij_2_3 + tij_3_4 + tij_3_5 + tij_3_6 + tij_3_7 + tij_3_8 + tij_3_9 + tij_3_10 + tij_3_11 + tij_3_12 + tij_3_13 + tij_3_14 + tij_3_15)) + 0.5*(eps_m2 + eps_m1)*0.5*tij_3_4 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_5 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_6 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_7 + 0.5*(eps_m2 + eps_m1)*0.5*tij_3_8 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_9 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_3_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_3_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_3_15 + eps_m1*(ti_4 + tij_4_4 + 0.25*(tij_0_4 + tij_1_4 + tij_2_4 + tij_3_4 + tij_4_5 + tij_4_6 + tij_4_7 + tij_4_8 + tij_4_9 + tij_4_10 + tij_4_11 + tij_4_12 + tij_4_13 + tij_4_14 + tij_4_15)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_5 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_6 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_7 + 0.5*(eps_m1 + eps_m1)*0.5*tij_4_8 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_4_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_4_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_4_15 + eps_m2*(ti_5 + tij_5_5 + 0.25*(tij_0_5 + tij_1_5 + tij_2_5 + tij_3_5 + tij_4_5 + tij_5_6 + tij_5_7 + tij_5_8 + tij_5_9 + tij_5_10 + tij_5_11 + tij_5_12 + tij_5_13 + tij_5_14 + tij_5_15)) + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_6 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_7 + 0.5*(eps_m2 + eps_m1)*0.5*tij_5_8 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_9 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_5_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_5_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_5_15 + eps_m2*(ti_6 + tij_6_6 + 0.25*(tij_0_6 + tij_1_6 + tij_2_6 + tij_3_6 + tij_4_6 + tij_5_6 + tij_6_7 + tij_6_8 + tij_6_9 + tij_6_10 + tij_6_11 + tij_6_12 + tij_6_13 + tij_6_14 + tij_6_15)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_7 + 0.5*(eps_m2 + eps_m1)*0.5*tij_6_8 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_9 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_6_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_6_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_6_15 + eps_m3*(ti_7 + tij_7_7 + 0.25*(tij_0_7 + tij_1_7 + tij_2_7 + tij_3_7 + tij_4_7 + tij_5_7 + tij_6_7 + tij_7_8 + tij_7_9 + tij_7_10 + tij_7_11 + tij_7_12 + tij_7_13 + tij_7_14 + tij_7_15)) + 0.5*(eps_m3 + eps_m1)*0.5*tij_7_8 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_9 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_10 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_11 + 0.5*(eps_m3 + eps_m2)*0.5*tij_7_12 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_13 + 0.5*(eps_m3 + eps_m3)*0.5*tij_7_14 + 0.5*(eps_m3 + eps_m4)*0.5*tij_7_15 + eps_m1*(ti_8 + tij_8_8 + 0.25*(tij_0_8 + tij_1_8 + tij_2_8 + tij_3_8 + tij_4_8 + tij_5_8 + tij_6_8 + tij_7_8 + tij_8_9 + tij_8_10 + tij_8_11 + tij_8_12 + tij_8_13 + tij_8_14 + tij_8_15)) + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_9 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_10 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_11 + 0.5*(eps_m1 + eps_m2)*0.5*tij_8_12 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_13 + 0.5*(eps_m1 + eps_m3)*0.5*tij_8_14 + 0.5*(eps_m1 + eps_m4)*0.5*tij_8_15 + eps_m2*(ti_9 + tij_9_9 + 0.25*(tij_0_9 + tij_1_9 + tij_2_9 + tij_3_9 + tij_4_9 + tij_5_9 + tij_6_9 + tij_7_9 + tij_8_9 + tij_9_10 + tij_9_11 + tij_9_12 + tij_9_13 + tij_9_14 + tij_9_15)) + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_10 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_9_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_9_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_9_15 + eps_m2*(ti_10 + tij_10_10 + 0.25*(tij_0_10 + tij_1_10 + tij_2_10 + tij_3_10 + tij_4_10 + tij_5_10 + tij_6_10 + tij_7_10 + tij_8_10 + tij_9_10 + tij_10_11 + tij_10_12 + tij_10_13 + tij_10_14 + tij_10_15)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_11 + 0.5*(eps_m2 + eps_m2)*0.5*tij_10_12 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_10_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_10_15 + eps_m3*(ti_11 + tij_11_11 + 0.25*(tij_0_11 + tij_1_11 + tij_2_11 + tij_3_11 + tij_4_11 + tij_5_11 + tij_6_11 + tij_7_11 + tij_8_11 + tij_9_11 + tij_10_11 + tij_11_12 + tij_11_13 + tij_11_14 + tij_11_15)) + 0.5*(eps_m3 + eps_m2)*0.5*tij_11_12 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_13 + 0.5*(eps_m3 + eps_m3)*0.5*tij_11_14 + 0.5*(eps_m3 + eps_m4)*0.5*tij_11_15 + eps_m2*(ti_12 + tij_12_12 + 0.25*(tij_0_12 + tij_1_12 + tij_2_12 + tij_3_12 + tij_4_12 + tij_5_12 + tij_6_12 + tij_7_12 + tij_8_12 + tij_9_12 + tij_10_12 + tij_11_12 + tij_12_13 + tij_12_14 + tij_12_15)) + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_13 + 0.5*(eps_m2 + eps_m3)*0.5*tij_12_14 + 0.5*(eps_m2 + eps_m4)*0.5*tij_12_15 + eps_m3*(ti_13 + tij_13_13 + 0.25*(tij_0_13 + tij_1_13 + tij_2_13 + tij_3_13 + tij_4_13 + tij_5_13 + tij_6_13 + tij_7_13 + tij_8_13 + tij_9_13 + tij_10_13 + tij_11_13 + tij_12_13 + tij_13_14 + tij_13_15)) + 0.5*(eps_m3 + eps_m3)*0.5*tij_13_14 + 0.5*(eps_m3 + eps_m4)*0.5*tij_13_15 + eps_m3*(ti_14 + tij_14_14 + 0.25*(tij_0_14 + tij_1_14 + tij_2_14 + tij_3_14 + tij_4_14 + tij_5_14 + tij_6_14 + tij_7_14 + tij_8_14 + tij_9_14 + tij_10_14 + tij_11_14 + tij_12_14 + tij_13_14 + tij_14_15)) + 0.5*(eps_m3 + eps_m4)*0.5*tij_14_15 + eps_m4*(ti_15 + tij_15_15 + 0.25*(tij_0_15 + tij_1_15 + tij_2_15 + tij_3_15 + tij_4_15 + tij_5_15 + tij_6_15 + tij_7_15 + tij_8_15 + tij_9_15 + tij_10_15 + tij_11_15 + tij_12_15 + tij_13_15 + tij_14_15))) - kel_virus * v_noninf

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
    d/dt(rw_12_12) <- (rw_12_12 > -0.5) * (kinfect_super * ti_12 * g_12)
    d/dt(iw_12_12) <- (rw_12_12 > -0.5) * exp(-rw_12_12)
    d/dt(rw_12_13) <- (rw_12_13 > -0.5) * (kinfect_super * (ti_12 * g_13 + ti_13 * g_12))
    d/dt(iw_12_13) <- (rw_12_13 > -0.5) * exp(-rw_12_13)
    d/dt(rw_12_14) <- (rw_12_14 > -0.5) * (kinfect_super * (ti_12 * g_14 + ti_14 * g_12))
    d/dt(iw_12_14) <- (rw_12_14 > -0.5) * exp(-rw_12_14)
    d/dt(rw_12_15) <- (rw_12_15 > -0.5) * (kinfect_super * (ti_12 * g_15 + ti_15 * g_12))
    d/dt(iw_12_15) <- (rw_12_15 > -0.5) * exp(-rw_12_15)
    d/dt(rw_13_13) <- (rw_13_13 > -0.5) * (kinfect_super * ti_13 * g_13)
    d/dt(iw_13_13) <- (rw_13_13 > -0.5) * exp(-rw_13_13)
    d/dt(rw_13_14) <- (rw_13_14 > -0.5) * (kinfect_super * (ti_13 * g_14 + ti_14 * g_13))
    d/dt(iw_13_14) <- (rw_13_14 > -0.5) * exp(-rw_13_14)
    d/dt(rw_13_15) <- (rw_13_15 > -0.5) * (kinfect_super * (ti_13 * g_15 + ti_15 * g_13))
    d/dt(iw_13_15) <- (rw_13_15 > -0.5) * exp(-rw_13_15)
    d/dt(rw_14_14) <- (rw_14_14 > -0.5) * (kinfect_super * ti_14 * g_14)
    d/dt(iw_14_14) <- (rw_14_14 > -0.5) * exp(-rw_14_14)
    d/dt(rw_14_15) <- (rw_14_15 > -0.5) * (kinfect_super * (ti_14 * g_15 + ti_15 * g_14))
    d/dt(iw_14_15) <- (rw_14_15 > -0.5) * exp(-rw_14_15)
    d/dt(rw_15_15) <- (rw_15_15 > -0.5) * (kinfect_super * ti_15 * g_15)
    d/dt(iw_15_15) <- (rw_15_15 > -0.5) * exp(-rw_15_15)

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
      if (tij_7_7 > 1e-6) { replace(0, tij_7_7) }
      if (tij_7_8 > 1e-6) { replace(0, tij_7_8) }
      if (tij_7_9 > 1e-6) { replace(0, tij_7_9) }
      if (tij_7_10 > 1e-6) { replace(0, tij_7_10) }
      if (tij_7_11 > 1e-6) { replace(0, tij_7_11) }
      if (tij_7_12 > 1e-6) { replace(0, tij_7_12) }
      if (tij_7_13 > 1e-6) { replace(0, tij_7_13) }
      if (tij_7_14 > 1e-6) { replace(0, tij_7_14) }
      if (tij_7_15 > 1e-6) { replace(0, tij_7_15) }
      if (tij_8_8 > 1e-6) { replace(0, tij_8_8) }
      if (tij_8_9 > 1e-6) { replace(0, tij_8_9) }
      if (tij_8_10 > 1e-6) { replace(0, tij_8_10) }
      if (tij_8_11 > 1e-6) { replace(0, tij_8_11) }
      if (tij_8_12 > 1e-6) { replace(0, tij_8_12) }
      if (tij_8_13 > 1e-6) { replace(0, tij_8_13) }
      if (tij_8_14 > 1e-6) { replace(0, tij_8_14) }
      if (tij_8_15 > 1e-6) { replace(0, tij_8_15) }
      if (tij_9_9 > 1e-6) { replace(0, tij_9_9) }
      if (tij_9_10 > 1e-6) { replace(0, tij_9_10) }
      if (tij_9_11 > 1e-6) { replace(0, tij_9_11) }
      if (tij_9_12 > 1e-6) { replace(0, tij_9_12) }
      if (tij_9_13 > 1e-6) { replace(0, tij_9_13) }
      if (tij_9_14 > 1e-6) { replace(0, tij_9_14) }
      if (tij_9_15 > 1e-6) { replace(0, tij_9_15) }
      if (tij_10_10 > 1e-6) { replace(0, tij_10_10) }
      if (tij_10_11 > 1e-6) { replace(0, tij_10_11) }
      if (tij_10_12 > 1e-6) { replace(0, tij_10_12) }
      if (tij_10_13 > 1e-6) { replace(0, tij_10_13) }
      if (tij_10_14 > 1e-6) { replace(0, tij_10_14) }
      if (tij_10_15 > 1e-6) { replace(0, tij_10_15) }
      if (tij_11_11 > 1e-6) { replace(0, tij_11_11) }
      if (tij_11_12 > 1e-6) { replace(0, tij_11_12) }
      if (tij_11_13 > 1e-6) { replace(0, tij_11_13) }
      if (tij_11_14 > 1e-6) { replace(0, tij_11_14) }
      if (tij_11_15 > 1e-6) { replace(0, tij_11_15) }
      if (tij_12_12 > 1e-6) { replace(0, tij_12_12) }
      if (tij_12_13 > 1e-6) { replace(0, tij_12_13) }
      if (tij_12_14 > 1e-6) { replace(0, tij_12_14) }
      if (tij_12_15 > 1e-6) { replace(0, tij_12_15) }
      if (tij_13_13 > 1e-6) { replace(0, tij_13_13) }
      if (tij_13_14 > 1e-6) { replace(0, tij_13_14) }
      if (tij_13_15 > 1e-6) { replace(0, tij_13_15) }
      if (tij_14_14 > 1e-6) { replace(0, tij_14_14) }
      if (tij_14_15 > 1e-6) { replace(0, tij_14_15) }
      if (tij_15_15 > 1e-6) { replace(0, tij_15_15) }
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
      if (rw_7_7 > 1e-9) { replace(0, rw_7_7); replace(0, iw_7_7) }
      if (rw_7_8 > 1e-9) { replace(0, rw_7_8); replace(0, iw_7_8) }
      if (rw_7_9 > 1e-9) { replace(0, rw_7_9); replace(0, iw_7_9) }
      if (rw_7_10 > 1e-9) { replace(0, rw_7_10); replace(0, iw_7_10) }
      if (rw_7_11 > 1e-9) { replace(0, rw_7_11); replace(0, iw_7_11) }
      if (rw_7_12 > 1e-9) { replace(0, rw_7_12); replace(0, iw_7_12) }
      if (rw_7_13 > 1e-9) { replace(0, rw_7_13); replace(0, iw_7_13) }
      if (rw_7_14 > 1e-9) { replace(0, rw_7_14); replace(0, iw_7_14) }
      if (rw_7_15 > 1e-9) { replace(0, rw_7_15); replace(0, iw_7_15) }
      if (rw_8_8 > 1e-9) { replace(0, rw_8_8); replace(0, iw_8_8) }
      if (rw_8_9 > 1e-9) { replace(0, rw_8_9); replace(0, iw_8_9) }
      if (rw_8_10 > 1e-9) { replace(0, rw_8_10); replace(0, iw_8_10) }
      if (rw_8_11 > 1e-9) { replace(0, rw_8_11); replace(0, iw_8_11) }
      if (rw_8_12 > 1e-9) { replace(0, rw_8_12); replace(0, iw_8_12) }
      if (rw_8_13 > 1e-9) { replace(0, rw_8_13); replace(0, iw_8_13) }
      if (rw_8_14 > 1e-9) { replace(0, rw_8_14); replace(0, iw_8_14) }
      if (rw_8_15 > 1e-9) { replace(0, rw_8_15); replace(0, iw_8_15) }
      if (rw_9_9 > 1e-9) { replace(0, rw_9_9); replace(0, iw_9_9) }
      if (rw_9_10 > 1e-9) { replace(0, rw_9_10); replace(0, iw_9_10) }
      if (rw_9_11 > 1e-9) { replace(0, rw_9_11); replace(0, iw_9_11) }
      if (rw_9_12 > 1e-9) { replace(0, rw_9_12); replace(0, iw_9_12) }
      if (rw_9_13 > 1e-9) { replace(0, rw_9_13); replace(0, iw_9_13) }
      if (rw_9_14 > 1e-9) { replace(0, rw_9_14); replace(0, iw_9_14) }
      if (rw_9_15 > 1e-9) { replace(0, rw_9_15); replace(0, iw_9_15) }
      if (rw_10_10 > 1e-9) { replace(0, rw_10_10); replace(0, iw_10_10) }
      if (rw_10_11 > 1e-9) { replace(0, rw_10_11); replace(0, iw_10_11) }
      if (rw_10_12 > 1e-9) { replace(0, rw_10_12); replace(0, iw_10_12) }
      if (rw_10_13 > 1e-9) { replace(0, rw_10_13); replace(0, iw_10_13) }
      if (rw_10_14 > 1e-9) { replace(0, rw_10_14); replace(0, iw_10_14) }
      if (rw_10_15 > 1e-9) { replace(0, rw_10_15); replace(0, iw_10_15) }
      if (rw_11_11 > 1e-9) { replace(0, rw_11_11); replace(0, iw_11_11) }
      if (rw_11_12 > 1e-9) { replace(0, rw_11_12); replace(0, iw_11_12) }
      if (rw_11_13 > 1e-9) { replace(0, rw_11_13); replace(0, iw_11_13) }
      if (rw_11_14 > 1e-9) { replace(0, rw_11_14); replace(0, iw_11_14) }
      if (rw_11_15 > 1e-9) { replace(0, rw_11_15); replace(0, iw_11_15) }
      if (rw_12_12 > 1e-9) { replace(0, rw_12_12); replace(0, iw_12_12) }
      if (rw_12_13 > 1e-9) { replace(0, rw_12_13); replace(0, iw_12_13) }
      if (rw_12_14 > 1e-9) { replace(0, rw_12_14); replace(0, iw_12_14) }
      if (rw_12_15 > 1e-9) { replace(0, rw_12_15); replace(0, iw_12_15) }
      if (rw_13_13 > 1e-9) { replace(0, rw_13_13); replace(0, iw_13_13) }
      if (rw_13_14 > 1e-9) { replace(0, rw_13_14); replace(0, iw_13_14) }
      if (rw_13_15 > 1e-9) { replace(0, rw_13_15); replace(0, iw_13_15) }
      if (rw_14_14 > 1e-9) { replace(0, rw_14_14); replace(0, iw_14_14) }
      if (rw_14_15 > 1e-9) { replace(0, rw_14_15); replace(0, iw_14_15) }
      if (rw_15_15 > 1e-9) { replace(0, rw_15_15); replace(0, iw_15_15) }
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
    if (rw_7_7 > -0.5 && exp(-rw_7_7) <= (kinfect_super * ti_7 * g_7) * (tau - iw_7_7)) { replace(-1, rw_7_7); replace(ic_emerge, tij_7_7) }
    if (rw_7_8 > -0.5 && exp(-rw_7_8) <= (kinfect_super * (ti_7 * g_8 + ti_8 * g_7)) * (tau - iw_7_8)) { replace(-1, rw_7_8); replace(ic_emerge, tij_7_8) }
    if (rw_7_9 > -0.5 && exp(-rw_7_9) <= (kinfect_super * (ti_7 * g_9 + ti_9 * g_7)) * (tau - iw_7_9)) { replace(-1, rw_7_9); replace(ic_emerge, tij_7_9) }
    if (rw_7_10 > -0.5 && exp(-rw_7_10) <= (kinfect_super * (ti_7 * g_10 + ti_10 * g_7)) * (tau - iw_7_10)) { replace(-1, rw_7_10); replace(ic_emerge, tij_7_10) }
    if (rw_7_11 > -0.5 && exp(-rw_7_11) <= (kinfect_super * (ti_7 * g_11 + ti_11 * g_7)) * (tau - iw_7_11)) { replace(-1, rw_7_11); replace(ic_emerge, tij_7_11) }
    if (rw_7_12 > -0.5 && exp(-rw_7_12) <= (kinfect_super * (ti_7 * g_12 + ti_12 * g_7)) * (tau - iw_7_12)) { replace(-1, rw_7_12); replace(ic_emerge, tij_7_12) }
    if (rw_7_13 > -0.5 && exp(-rw_7_13) <= (kinfect_super * (ti_7 * g_13 + ti_13 * g_7)) * (tau - iw_7_13)) { replace(-1, rw_7_13); replace(ic_emerge, tij_7_13) }
    if (rw_7_14 > -0.5 && exp(-rw_7_14) <= (kinfect_super * (ti_7 * g_14 + ti_14 * g_7)) * (tau - iw_7_14)) { replace(-1, rw_7_14); replace(ic_emerge, tij_7_14) }
    if (rw_7_15 > -0.5 && exp(-rw_7_15) <= (kinfect_super * (ti_7 * g_15 + ti_15 * g_7)) * (tau - iw_7_15)) { replace(-1, rw_7_15); replace(ic_emerge, tij_7_15) }
    if (rw_8_8 > -0.5 && exp(-rw_8_8) <= (kinfect_super * ti_8 * g_8) * (tau - iw_8_8)) { replace(-1, rw_8_8); replace(ic_emerge, tij_8_8) }
    if (rw_8_9 > -0.5 && exp(-rw_8_9) <= (kinfect_super * (ti_8 * g_9 + ti_9 * g_8)) * (tau - iw_8_9)) { replace(-1, rw_8_9); replace(ic_emerge, tij_8_9) }
    if (rw_8_10 > -0.5 && exp(-rw_8_10) <= (kinfect_super * (ti_8 * g_10 + ti_10 * g_8)) * (tau - iw_8_10)) { replace(-1, rw_8_10); replace(ic_emerge, tij_8_10) }
    if (rw_8_11 > -0.5 && exp(-rw_8_11) <= (kinfect_super * (ti_8 * g_11 + ti_11 * g_8)) * (tau - iw_8_11)) { replace(-1, rw_8_11); replace(ic_emerge, tij_8_11) }
    if (rw_8_12 > -0.5 && exp(-rw_8_12) <= (kinfect_super * (ti_8 * g_12 + ti_12 * g_8)) * (tau - iw_8_12)) { replace(-1, rw_8_12); replace(ic_emerge, tij_8_12) }
    if (rw_8_13 > -0.5 && exp(-rw_8_13) <= (kinfect_super * (ti_8 * g_13 + ti_13 * g_8)) * (tau - iw_8_13)) { replace(-1, rw_8_13); replace(ic_emerge, tij_8_13) }
    if (rw_8_14 > -0.5 && exp(-rw_8_14) <= (kinfect_super * (ti_8 * g_14 + ti_14 * g_8)) * (tau - iw_8_14)) { replace(-1, rw_8_14); replace(ic_emerge, tij_8_14) }
    if (rw_8_15 > -0.5 && exp(-rw_8_15) <= (kinfect_super * (ti_8 * g_15 + ti_15 * g_8)) * (tau - iw_8_15)) { replace(-1, rw_8_15); replace(ic_emerge, tij_8_15) }
    if (rw_9_9 > -0.5 && exp(-rw_9_9) <= (kinfect_super * ti_9 * g_9) * (tau - iw_9_9)) { replace(-1, rw_9_9); replace(ic_emerge, tij_9_9) }
    if (rw_9_10 > -0.5 && exp(-rw_9_10) <= (kinfect_super * (ti_9 * g_10 + ti_10 * g_9)) * (tau - iw_9_10)) { replace(-1, rw_9_10); replace(ic_emerge, tij_9_10) }
    if (rw_9_11 > -0.5 && exp(-rw_9_11) <= (kinfect_super * (ti_9 * g_11 + ti_11 * g_9)) * (tau - iw_9_11)) { replace(-1, rw_9_11); replace(ic_emerge, tij_9_11) }
    if (rw_9_12 > -0.5 && exp(-rw_9_12) <= (kinfect_super * (ti_9 * g_12 + ti_12 * g_9)) * (tau - iw_9_12)) { replace(-1, rw_9_12); replace(ic_emerge, tij_9_12) }
    if (rw_9_13 > -0.5 && exp(-rw_9_13) <= (kinfect_super * (ti_9 * g_13 + ti_13 * g_9)) * (tau - iw_9_13)) { replace(-1, rw_9_13); replace(ic_emerge, tij_9_13) }
    if (rw_9_14 > -0.5 && exp(-rw_9_14) <= (kinfect_super * (ti_9 * g_14 + ti_14 * g_9)) * (tau - iw_9_14)) { replace(-1, rw_9_14); replace(ic_emerge, tij_9_14) }
    if (rw_9_15 > -0.5 && exp(-rw_9_15) <= (kinfect_super * (ti_9 * g_15 + ti_15 * g_9)) * (tau - iw_9_15)) { replace(-1, rw_9_15); replace(ic_emerge, tij_9_15) }
    if (rw_10_10 > -0.5 && exp(-rw_10_10) <= (kinfect_super * ti_10 * g_10) * (tau - iw_10_10)) { replace(-1, rw_10_10); replace(ic_emerge, tij_10_10) }
    if (rw_10_11 > -0.5 && exp(-rw_10_11) <= (kinfect_super * (ti_10 * g_11 + ti_11 * g_10)) * (tau - iw_10_11)) { replace(-1, rw_10_11); replace(ic_emerge, tij_10_11) }
    if (rw_10_12 > -0.5 && exp(-rw_10_12) <= (kinfect_super * (ti_10 * g_12 + ti_12 * g_10)) * (tau - iw_10_12)) { replace(-1, rw_10_12); replace(ic_emerge, tij_10_12) }
    if (rw_10_13 > -0.5 && exp(-rw_10_13) <= (kinfect_super * (ti_10 * g_13 + ti_13 * g_10)) * (tau - iw_10_13)) { replace(-1, rw_10_13); replace(ic_emerge, tij_10_13) }
    if (rw_10_14 > -0.5 && exp(-rw_10_14) <= (kinfect_super * (ti_10 * g_14 + ti_14 * g_10)) * (tau - iw_10_14)) { replace(-1, rw_10_14); replace(ic_emerge, tij_10_14) }
    if (rw_10_15 > -0.5 && exp(-rw_10_15) <= (kinfect_super * (ti_10 * g_15 + ti_15 * g_10)) * (tau - iw_10_15)) { replace(-1, rw_10_15); replace(ic_emerge, tij_10_15) }
    if (rw_11_11 > -0.5 && exp(-rw_11_11) <= (kinfect_super * ti_11 * g_11) * (tau - iw_11_11)) { replace(-1, rw_11_11); replace(ic_emerge, tij_11_11) }
    if (rw_11_12 > -0.5 && exp(-rw_11_12) <= (kinfect_super * (ti_11 * g_12 + ti_12 * g_11)) * (tau - iw_11_12)) { replace(-1, rw_11_12); replace(ic_emerge, tij_11_12) }
    if (rw_11_13 > -0.5 && exp(-rw_11_13) <= (kinfect_super * (ti_11 * g_13 + ti_13 * g_11)) * (tau - iw_11_13)) { replace(-1, rw_11_13); replace(ic_emerge, tij_11_13) }
    if (rw_11_14 > -0.5 && exp(-rw_11_14) <= (kinfect_super * (ti_11 * g_14 + ti_14 * g_11)) * (tau - iw_11_14)) { replace(-1, rw_11_14); replace(ic_emerge, tij_11_14) }
    if (rw_11_15 > -0.5 && exp(-rw_11_15) <= (kinfect_super * (ti_11 * g_15 + ti_15 * g_11)) * (tau - iw_11_15)) { replace(-1, rw_11_15); replace(ic_emerge, tij_11_15) }
    if (rw_12_12 > -0.5 && exp(-rw_12_12) <= (kinfect_super * ti_12 * g_12) * (tau - iw_12_12)) { replace(-1, rw_12_12); replace(ic_emerge, tij_12_12) }
    if (rw_12_13 > -0.5 && exp(-rw_12_13) <= (kinfect_super * (ti_12 * g_13 + ti_13 * g_12)) * (tau - iw_12_13)) { replace(-1, rw_12_13); replace(ic_emerge, tij_12_13) }
    if (rw_12_14 > -0.5 && exp(-rw_12_14) <= (kinfect_super * (ti_12 * g_14 + ti_14 * g_12)) * (tau - iw_12_14)) { replace(-1, rw_12_14); replace(ic_emerge, tij_12_14) }
    if (rw_12_15 > -0.5 && exp(-rw_12_15) <= (kinfect_super * (ti_12 * g_15 + ti_15 * g_12)) * (tau - iw_12_15)) { replace(-1, rw_12_15); replace(ic_emerge, tij_12_15) }
    if (rw_13_13 > -0.5 && exp(-rw_13_13) <= (kinfect_super * ti_13 * g_13) * (tau - iw_13_13)) { replace(-1, rw_13_13); replace(ic_emerge, tij_13_13) }
    if (rw_13_14 > -0.5 && exp(-rw_13_14) <= (kinfect_super * (ti_13 * g_14 + ti_14 * g_13)) * (tau - iw_13_14)) { replace(-1, rw_13_14); replace(ic_emerge, tij_13_14) }
    if (rw_13_15 > -0.5 && exp(-rw_13_15) <= (kinfect_super * (ti_13 * g_15 + ti_15 * g_13)) * (tau - iw_13_15)) { replace(-1, rw_13_15); replace(ic_emerge, tij_13_15) }
    if (rw_14_14 > -0.5 && exp(-rw_14_14) <= (kinfect_super * ti_14 * g_14) * (tau - iw_14_14)) { replace(-1, rw_14_14); replace(ic_emerge, tij_14_14) }
    if (rw_14_15 > -0.5 && exp(-rw_14_15) <= (kinfect_super * (ti_14 * g_15 + ti_15 * g_14)) * (tau - iw_14_15)) { replace(-1, rw_14_15); replace(ic_emerge, tij_14_15) }
    if (rw_15_15 > -0.5 && exp(-rw_15_15) <= (kinfect_super * ti_15 * g_15) * (tau - iw_15_15)) { replace(-1, rw_15_15); replace(ic_emerge, tij_15_15) }

    # ---- counter state and initial conditions ----
    d/dt(kpass) <- 0
    kpass(0) <- 1  # 1-based passage counter (non-zero init keeps the dead-state check happy; moved only by replace())
    target(0) <- target0
    v_0_0(0) <- virus0

    # ---- outputs ----
    Vhom_m0 <- v_0_0
    Vhom_m1 <- v_1_1 + v_2_2 + v_4_4 + v_8_8
    Vhom_m2 <- v_3_3 + v_5_5 + v_6_6 + v_9_9 + v_10_10 + v_12_12
    Vhom_m3 <- v_7_7 + v_11_11 + v_13_13 + v_14_14
    Vhom_m4 <- v_15_15
    Tinf <- ti_0 + ti_1 + ti_2 + ti_3 + ti_4 + ti_5 + ti_6 + ti_7 + ti_8 + ti_9 + ti_10 + ti_11 + ti_12 + ti_13 + ti_14 + ti_15
    Vinf <- Vtot
    Tuninf <- target
    emerged_full <- (rw_15 < -0.5)   # 1 once the fully-resistant genome has emerged (time = W)
    emerged_m1 <- ((rw_1 < -0.5) + (rw_2 < -0.5) + (rw_4 < -0.5) + (rw_8 < -0.5)) > 0.5
    emerged_m2 <- ((rw_3 < -0.5) + (rw_5 < -0.5) + (rw_6 < -0.5) + (rw_9 < -0.5) + (rw_10 < -0.5) + (rw_12 < -0.5)) > 0.5
    emerged_m3 <- ((rw_7 < -0.5) + (rw_11 < -0.5) + (rw_13 < -0.5) + (rw_14 < -0.5)) > 0.5
    emerged_m4 <- ((rw_15 < -0.5)) > 0.5
  })
}
