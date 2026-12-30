Gross_2023_cellcycle_21mt1 <- function() {
  description <- paste(
    "In vitro (21MT1 basal HER2-positive human breast cancer cell line). QSP. Gross 2023 linear-chain-trick",
    "(LCT) cell-cycle model of breast cancer cell drug response: G1 is split",
    "into 8 and S-G2 into 20 sequential subphases (gamma-distributed phase",
    "durations), grouped into 4 parts per phase, each part with its own",
    "progression and death rate. Every rate is a Hill function of the static",
    "medium concentration of each of 6 drugs (paclitaxel, palbociclib, trametinib, dactolisib, doxorubicin, gemcitabine),",
    "supplied as CONC_<DRUG>_NM covariates; drugs given together combine",
    "by Bliss independence on the progression rates and additively on the",
    "death rates. Starts from 1 cell in the untreated stable cell-cycle",
    "distribution; outputs G1, S-G2 and total cell numbers relative to the",
    "starting number and the cumulative number of dead cells. Joint fit of the six 21MT1 single-drug dose responses (Supplementary Figure 6).",
    "Deterministic least-squares fit (no IIV, no residual error). Time in hours."
  )
  reference <- paste(
    "Gross SM, Mohammadi F, Sanchez-Aguila C, Zhan PJ, Liby TA, Dane MA, Meyer AS,",
    "Heiser LM. (2023). Analysis and modeling of cancer drug responses using",
    "cell cycle phase-specific rate effects. Nat Commun 14(1):3450.",
    "doi:10.1038/s41467-023-39122-z.",
    "Fitted parameter values from the authors' deposited code,",
    "github.com/meyer-lab/DrugResponseModel.jl (commit 377638d), src/figures/figureS5.jl ps_mt1."
  )
  vignette <- "Gross_2023_cell_cycle_lct"

  paper_specific_compartment_pattern <- "^(g1_[1-8]|sg2_([1-9]|1[0-9]|20)|dead)$"

  units <- list(
    time = "h",
    dosing = "n/a (drug exposure is the static medium concentration, supplied as CONC_<DRUG>_NM covariates; the model has no dosing compartment)",
    concentration = "nM for the CONC_<DRUG>_NM covariates; cell states are cell numbers relative to the starting cell number (1 cell at time 0)"
  )

  covariateData <- list(
    CONC_PACLITAXEL_NM = list(
      description = "Static paclitaxel concentration in the culture medium (taxane microtubule stabiliser).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "Paclitaxel"
    ),
    CONC_PALBOCICLIB_NM = list(
      description = "Static palbociclib concentration in the culture medium (CDK4/6 inhibitor).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "Palbociclib"
    ),
    CONC_TRAMETINIB_NM = list(
      description = "Static trametinib concentration in the culture medium (MEK1/2 inhibitor).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "Trametinib"
    ),
    CONC_DACTOLISIB_NM = list(
      description = "Static dactolisib (BEZ235) concentration in the culture medium (dual PI3K/mTOR inhibitor).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "BEZ235"
    ),
    CONC_DOXORUBICIN_NM = list(
      description = "Static doxorubicin concentration in the culture medium (anthracycline topoisomerase II inhibitor).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "Doxorubicin"
    ),
    CONC_GEMCITABINE_NM = list(
      description = "Static gemcitabine concentration in the culture medium (nucleoside analogue antimetabolite).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "Gemcitabine"
    )
  )

  paper_specific_parameters <- c(
    "k_progression_g1_part1_dactolisib",
    "k_progression_g1_part1_doxorubicin",
    "k_progression_g1_part1_gemcitabine",
    "k_progression_g1_part1_paclitaxel",
    "k_progression_g1_part1_palbociclib",
    "k_progression_g1_part1_trametinib",
    "k_progression_g1_part2",
    "k_progression_g1_part2_dactolisib",
    "k_progression_g1_part2_doxorubicin",
    "k_progression_g1_part2_gemcitabine",
    "k_progression_g1_part2_paclitaxel",
    "k_progression_g1_part2_palbociclib",
    "k_progression_g1_part2_trametinib",
    "k_progression_g1_part3",
    "k_progression_g1_part3_dactolisib",
    "k_progression_g1_part3_doxorubicin",
    "k_progression_g1_part3_gemcitabine",
    "k_progression_g1_part3_paclitaxel",
    "k_progression_g1_part3_palbociclib",
    "k_progression_g1_part3_trametinib",
    "k_progression_g1_part4",
    "k_progression_g1_part4_dactolisib",
    "k_progression_g1_part4_doxorubicin",
    "k_progression_g1_part4_gemcitabine",
    "k_progression_g1_part4_paclitaxel",
    "k_progression_g1_part4_palbociclib",
    "k_progression_g1_part4_trametinib",
    "k_progression_sg2_part1_dactolisib",
    "k_progression_sg2_part1_doxorubicin",
    "k_progression_sg2_part1_gemcitabine",
    "k_progression_sg2_part1_paclitaxel",
    "k_progression_sg2_part1_palbociclib",
    "k_progression_sg2_part1_trametinib",
    "k_progression_sg2_part2_dactolisib",
    "k_progression_sg2_part2_doxorubicin",
    "k_progression_sg2_part2_gemcitabine",
    "k_progression_sg2_part2_paclitaxel",
    "k_progression_sg2_part2_palbociclib",
    "k_progression_sg2_part2_trametinib",
    "k_progression_sg2_part3",
    "k_progression_sg2_part3_dactolisib",
    "k_progression_sg2_part3_doxorubicin",
    "k_progression_sg2_part3_gemcitabine",
    "k_progression_sg2_part3_paclitaxel",
    "k_progression_sg2_part3_palbociclib",
    "k_progression_sg2_part3_trametinib",
    "k_progression_sg2_part4",
    "k_progression_sg2_part4_dactolisib",
    "k_progression_sg2_part4_doxorubicin",
    "k_progression_sg2_part4_gemcitabine",
    "k_progression_sg2_part4_paclitaxel",
    "k_progression_sg2_part4_palbociclib",
    "k_progression_sg2_part4_trametinib",
    "gamma11_dactolisib",
    "gamma11_doxorubicin",
    "gamma11_gemcitabine",
    "gamma11_paclitaxel",
    "gamma11_palbociclib",
    "gamma11_trametinib",
    "gamma12_dactolisib",
    "gamma12_doxorubicin",
    "gamma12_gemcitabine",
    "gamma12_paclitaxel",
    "gamma12_palbociclib",
    "gamma12_trametinib",
    "gamma13_dactolisib",
    "gamma13_doxorubicin",
    "gamma13_gemcitabine",
    "gamma13_paclitaxel",
    "gamma13_palbociclib",
    "gamma13_trametinib",
    "gamma14_dactolisib",
    "gamma14_doxorubicin",
    "gamma14_gemcitabine",
    "gamma14_paclitaxel",
    "gamma14_palbociclib",
    "gamma14_trametinib",
    "gamma21_dactolisib",
    "gamma21_doxorubicin",
    "gamma21_gemcitabine",
    "gamma21_paclitaxel",
    "gamma21_palbociclib",
    "gamma21_trametinib",
    "gamma22_dactolisib",
    "gamma22_doxorubicin",
    "gamma22_gemcitabine",
    "gamma22_paclitaxel",
    "gamma22_palbociclib",
    "gamma22_trametinib",
    "gamma23_dactolisib",
    "gamma23_doxorubicin",
    "gamma23_gemcitabine",
    "gamma23_paclitaxel",
    "gamma23_palbociclib",
    "gamma23_trametinib",
    "gamma24_dactolisib",
    "gamma24_doxorubicin",
    "gamma24_gemcitabine",
    "gamma24_paclitaxel",
    "gamma24_palbociclib",
    "gamma24_trametinib",
    "k_progression_g1_part1",
    "k_progression_sg2_part1",
    "k_progression_sg2_part2"
  )

  compartmentData <- list(
    g1_1 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 1 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_2 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 2 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_3 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 3 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_4 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 4 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_5 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 5 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_6 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 6 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_7 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 7 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_8 = list(
      analyte = "21MT1 (basal, HER2+) cells in G1 subphase 8 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_1 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 1 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_2 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 2 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_3 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 3 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_4 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 4 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_5 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 5 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_6 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 6 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_7 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 7 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_8 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 8 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_9 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 9 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_10 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 10 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_11 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 11 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_12 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 12 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_13 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 13 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_14 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 14 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_15 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 15 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_16 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 16 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_17 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 17 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_18 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 18 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_19 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 19 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_20 = list(
      analyte = "21MT1 (basal, HER2+) cells in S-G2 subphase 20 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    dead = list(
      analyte = "cumulative number of dead 21MT1 (basal, HER2+) cells",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (21MT1 basal HER2-positive human breast cancer cell line)",
    n_subjects = "One cell line; 5,000 cells plated per well of a 24-well plate, three biological replicate experiments, four image fields per well.",
    n_studies = 1L,
    disease_state = "Breast cancer cell line 21MT1 (basal, HER2+) stably expressing the clover-HDHB cell-cycle reporter and nuclear mCherry",
    dose_range = "8-point dose response per drug (nM), Supplementary Figure 6",
    regions = "In vitro (Oregon Health and Science University)",
    notes = "Cells imaged every 2 h for 96 h without a medium refresh; automated Cellpose segmentation and tracking. Fitted by minimising the sum of squared errors between the model and the mean of three replicates for G1 and S-G2 cell numbers, all drugs and concentrations jointly with shared untreated rates (adaptive differential evolution, BlackBoxOptim.jl)."
  )

  ini({
    # Untreated progression rates through the four parts of G1 (alpha) and
    # S-G2 (beta), shared by every drug; untreated death rates are 0.
    k_progression_g1_part1 <- 3.99449
    label("Untreated progression rate through G1 part 1 (1/h)") # ps_mt1[109] = 3.99449
    k_progression_g1_part2 <- 0.603004
    label("Untreated progression rate through G1 part 2 (1/h)") # ps_mt1[110] = 0.603004
    k_progression_g1_part3 <- 2.4585
    label("Untreated progression rate through G1 part 3 (1/h)") # ps_mt1[111] = 2.4585
    k_progression_g1_part4 <- 3.99946
    label("Untreated progression rate through G1 part 4 (1/h)") # ps_mt1[112] = 3.99946
    k_progression_sg2_part1 <- 2.5756
    label("Untreated progression rate through S-G2 part 1 (1/h)") # ps_mt1[113] = 2.5756
    k_progression_sg2_part2 <- 3.28379
    label("Untreated progression rate through S-G2 part 2 (1/h)") # ps_mt1[114] = 3.28379
    k_progression_sg2_part3 <- 0.512648
    label("Untreated progression rate through S-G2 part 3 (1/h)") # ps_mt1[115] = 0.512648
    k_progression_sg2_part4 <- 2.64776
    label("Untreated progression rate through S-G2 part 4 (1/h)") # ps_mt1[116] = 2.64776

    # Paclitaxel: ps_mt1[1:18]
    ec50_paclitaxel <- 1.55185
    label("Paclitaxel concentration giving half the maximal effect EC50 (nM)") # ps_mt1[1] = 1.55185; Supplementary Table 2: 1.55
    hill_paclitaxel <- 1.45433
    label("Paclitaxel Hill steepness k (unitless)") # ps_mt1[2] = 1.45433
    k_progression_g1_part1_paclitaxel <- 3.99842
    label("G1 part 1 progression rate at saturating paclitaxel (1/h)") # ps_mt1[3] = 3.99842
    k_progression_g1_part2_paclitaxel <- 0.00724615
    label("G1 part 2 progression rate at saturating paclitaxel (1/h)") # ps_mt1[4] = 0.00724615
    k_progression_g1_part3_paclitaxel <- 2.46356
    label("G1 part 3 progression rate at saturating paclitaxel (1/h)") # ps_mt1[5] = 2.46356
    k_progression_g1_part4_paclitaxel <- 0.102305
    label("G1 part 4 progression rate at saturating paclitaxel (1/h)") # ps_mt1[6] = 0.102305
    k_progression_sg2_part1_paclitaxel <- 2.60303
    label("S-G2 part 1 progression rate at saturating paclitaxel (1/h)") # ps_mt1[7] = 2.60303
    k_progression_sg2_part2_paclitaxel <- 3.3045
    label("S-G2 part 2 progression rate at saturating paclitaxel (1/h)") # ps_mt1[8] = 3.3045
    k_progression_sg2_part3_paclitaxel <- 1.04112
    label("S-G2 part 3 progression rate at saturating paclitaxel (1/h)") # ps_mt1[9] = 1.04112
    k_progression_sg2_part4_paclitaxel <- 2.71372
    label("S-G2 part 4 progression rate at saturating paclitaxel (1/h)") # ps_mt1[10] = 2.71372
    gamma11_paclitaxel <- 1.82752e-05
    label("G1 part 1 death rate at saturating paclitaxel (1/h)") # ps_mt1[11] = 1.82752e-05
    gamma12_paclitaxel <- 0.0057077
    label("G1 part 2 death rate at saturating paclitaxel (1/h)") # ps_mt1[12] = 0.0057077
    gamma13_paclitaxel <- 1.04167e-05
    label("G1 part 3 death rate at saturating paclitaxel (1/h)") # ps_mt1[13] = 1.04167e-05
    gamma14_paclitaxel <- 0.445341
    label("G1 part 4 death rate at saturating paclitaxel (1/h)") # ps_mt1[14] = 0.445341
    gamma21_paclitaxel <- 5.64574e-05
    label("S-G2 part 1 death rate at saturating paclitaxel (1/h)") # ps_mt1[15] = 5.64574e-05
    gamma22_paclitaxel <- 3.24302e-05
    label("S-G2 part 2 death rate at saturating paclitaxel (1/h)") # ps_mt1[16] = 3.24302e-05
    gamma23_paclitaxel <- 8.55308e-07
    label("S-G2 part 3 death rate at saturating paclitaxel (1/h)") # ps_mt1[17] = 8.55308e-07
    gamma24_paclitaxel <- 3.00144e-05
    label("S-G2 part 4 death rate at saturating paclitaxel (1/h)") # ps_mt1[18] = 3.00144e-05

    # Palbociclib: ps_mt1[19:36]
    ec50_palbociclib <- 19.1045
    label("Palbociclib concentration giving half the maximal effect EC50 (nM)") # ps_mt1[19] = 19.1045; Supplementary Table 2: 19.1
    hill_palbociclib <- 0.698229
    label("Palbociclib Hill steepness k (unitless)") # ps_mt1[20] = 0.698229
    k_progression_g1_part1_palbociclib <- 1.04623
    label("G1 part 1 progression rate at saturating palbociclib (1/h)") # ps_mt1[21] = 1.04623
    k_progression_g1_part2_palbociclib <- 0.086005
    label("G1 part 2 progression rate at saturating palbociclib (1/h)") # ps_mt1[22] = 0.086005
    k_progression_g1_part3_palbociclib <- 1.00304
    label("G1 part 3 progression rate at saturating palbociclib (1/h)") # ps_mt1[23] = 1.00304
    k_progression_g1_part4_palbociclib <- 1.84451e-06
    label("G1 part 4 progression rate at saturating palbociclib (1/h)") # ps_mt1[24] = 1.84451e-06
    k_progression_sg2_part1_palbociclib <- 2.55208
    label("S-G2 part 1 progression rate at saturating palbociclib (1/h)") # ps_mt1[25] = 2.55208
    k_progression_sg2_part2_palbociclib <- 3.29383
    label("S-G2 part 2 progression rate at saturating palbociclib (1/h)") # ps_mt1[26] = 3.29383
    k_progression_sg2_part3_palbociclib <- 0.606597
    label("S-G2 part 3 progression rate at saturating palbociclib (1/h)") # ps_mt1[27] = 0.606597
    k_progression_sg2_part4_palbociclib <- 2.67352
    label("S-G2 part 4 progression rate at saturating palbociclib (1/h)") # ps_mt1[28] = 2.67352
    gamma11_palbociclib <- 3.3935e-06
    label("G1 part 1 death rate at saturating palbociclib (1/h)") # ps_mt1[29] = 3.3935e-06
    gamma12_palbociclib <- 5.37281e-07
    label("G1 part 2 death rate at saturating palbociclib (1/h)") # ps_mt1[30] = 5.37281e-07
    gamma13_palbociclib <- 0.000554417
    label("G1 part 3 death rate at saturating palbociclib (1/h)") # ps_mt1[31] = 0.000554417
    gamma14_palbociclib <- 0.00117723
    label("G1 part 4 death rate at saturating palbociclib (1/h)") # ps_mt1[32] = 0.00117723
    gamma21_palbociclib <- 1.21694e-05
    label("S-G2 part 1 death rate at saturating palbociclib (1/h)") # ps_mt1[33] = 1.21694e-05
    gamma22_palbociclib <- 7.34184e-05
    label("S-G2 part 2 death rate at saturating palbociclib (1/h)") # ps_mt1[34] = 7.34184e-05
    gamma23_palbociclib <- 1.15653e-05
    label("S-G2 part 3 death rate at saturating palbociclib (1/h)") # ps_mt1[35] = 1.15653e-05
    gamma24_palbociclib <- 4.54135e-06
    label("S-G2 part 4 death rate at saturating palbociclib (1/h)") # ps_mt1[36] = 4.54135e-06

    # Trametinib: ps_mt1[37:54]
    ec50_trametinib <- 220.841
    label("Trametinib concentration giving half the maximal effect EC50 (nM)") # ps_mt1[37] = 220.841; Supplementary Table 2: 220.8
    hill_trametinib <- 14.6972
    label("Trametinib Hill steepness k (unitless)") # ps_mt1[38] = 14.6972
    k_progression_g1_part1_trametinib <- 3.83869
    label("G1 part 1 progression rate at saturating trametinib (1/h)") # ps_mt1[39] = 3.83869
    k_progression_g1_part2_trametinib <- 0.0975135
    label("G1 part 2 progression rate at saturating trametinib (1/h)") # ps_mt1[40] = 0.0975135
    k_progression_g1_part3_trametinib <- 2.15286
    label("G1 part 3 progression rate at saturating trametinib (1/h)") # ps_mt1[41] = 2.15286
    k_progression_g1_part4_trametinib <- 0.302349
    label("G1 part 4 progression rate at saturating trametinib (1/h)") # ps_mt1[42] = 0.302349
    k_progression_sg2_part1_trametinib <- 2.5924
    label("S-G2 part 1 progression rate at saturating trametinib (1/h)") # ps_mt1[43] = 2.5924
    k_progression_sg2_part2_trametinib <- 3.29021
    label("S-G2 part 2 progression rate at saturating trametinib (1/h)") # ps_mt1[44] = 3.29021
    k_progression_sg2_part3_trametinib <- 0.438998
    label("S-G2 part 3 progression rate at saturating trametinib (1/h)") # ps_mt1[45] = 0.438998
    k_progression_sg2_part4_trametinib <- 2.65367
    label("S-G2 part 4 progression rate at saturating trametinib (1/h)") # ps_mt1[46] = 2.65367
    gamma11_trametinib <- 0.000445606
    label("G1 part 1 death rate at saturating trametinib (1/h)") # ps_mt1[47] = 0.000445606
    gamma12_trametinib <- 7.23863e-06
    label("G1 part 2 death rate at saturating trametinib (1/h)") # ps_mt1[48] = 7.23863e-06
    gamma13_trametinib <- 0.00012159
    label("G1 part 3 death rate at saturating trametinib (1/h)") # ps_mt1[49] = 0.00012159
    gamma14_trametinib <- 1.74178e-05
    label("G1 part 4 death rate at saturating trametinib (1/h)") # ps_mt1[50] = 1.74178e-05
    gamma21_trametinib <- 1.34838e-05
    label("S-G2 part 1 death rate at saturating trametinib (1/h)") # ps_mt1[51] = 1.34838e-05
    gamma22_trametinib <- 5.1107e-05
    label("S-G2 part 2 death rate at saturating trametinib (1/h)") # ps_mt1[52] = 5.1107e-05
    gamma23_trametinib <- 3.84569e-06
    label("S-G2 part 3 death rate at saturating trametinib (1/h)") # ps_mt1[53] = 3.84569e-06
    gamma24_trametinib <- 3.03796e-05
    label("S-G2 part 4 death rate at saturating trametinib (1/h)") # ps_mt1[54] = 3.03796e-05

    # Dactolisib (BEZ235): ps_mt1[55:72]
    ec50_dactolisib <- 12.5217
    label("Dactolisib (BEZ235) concentration giving half the maximal effect EC50 (nM)") # ps_mt1[55] = 12.5217; Supplementary Table 2: 12.52
    hill_dactolisib <- 2.23514
    label("Dactolisib (BEZ235) Hill steepness k (unitless)") # ps_mt1[56] = 2.23514
    k_progression_g1_part1_dactolisib <- 0.161317
    label("G1 part 1 progression rate at saturating dactolisib (1/h)") # ps_mt1[57] = 0.161317
    k_progression_g1_part2_dactolisib <- 0.249599
    label("G1 part 2 progression rate at saturating dactolisib (1/h)") # ps_mt1[58] = 0.249599
    k_progression_g1_part3_dactolisib <- 2.47102
    label("G1 part 3 progression rate at saturating dactolisib (1/h)") # ps_mt1[59] = 2.47102
    k_progression_g1_part4_dactolisib <- 0.0467338
    label("G1 part 4 progression rate at saturating dactolisib (1/h)") # ps_mt1[60] = 0.0467338
    k_progression_sg2_part1_dactolisib <- 0.0740153
    label("S-G2 part 1 progression rate at saturating dactolisib (1/h)") # ps_mt1[61] = 0.0740153
    k_progression_sg2_part2_dactolisib <- 1.24226
    label("S-G2 part 2 progression rate at saturating dactolisib (1/h)") # ps_mt1[62] = 1.24226
    k_progression_sg2_part3_dactolisib <- 0.495188
    label("S-G2 part 3 progression rate at saturating dactolisib (1/h)") # ps_mt1[63] = 0.495188
    k_progression_sg2_part4_dactolisib <- 0.67336
    label("S-G2 part 4 progression rate at saturating dactolisib (1/h)") # ps_mt1[64] = 0.67336
    gamma11_dactolisib <- 3.46356e-07
    label("G1 part 1 death rate at saturating dactolisib (1/h)") # ps_mt1[65] = 3.46356e-07
    gamma12_dactolisib <- 3.85531e-06
    label("G1 part 2 death rate at saturating dactolisib (1/h)") # ps_mt1[66] = 3.85531e-06
    gamma13_dactolisib <- 4.22593e-05
    label("G1 part 3 death rate at saturating dactolisib (1/h)") # ps_mt1[67] = 4.22593e-05
    gamma14_dactolisib <- 9.41142e-08
    label("G1 part 4 death rate at saturating dactolisib (1/h)") # ps_mt1[68] = 9.41142e-08
    gamma21_dactolisib <- 6.0454e-07
    label("S-G2 part 1 death rate at saturating dactolisib (1/h)") # ps_mt1[69] = 6.0454e-07
    gamma22_dactolisib <- 2.56087e-07
    label("S-G2 part 2 death rate at saturating dactolisib (1/h)") # ps_mt1[70] = 2.56087e-07
    gamma23_dactolisib <- 4.66992e-07
    label("S-G2 part 3 death rate at saturating dactolisib (1/h)") # ps_mt1[71] = 4.66992e-07
    gamma24_dactolisib <- 2.07443e-07
    label("S-G2 part 4 death rate at saturating dactolisib (1/h)") # ps_mt1[72] = 2.07443e-07

    # Doxorubicin: ps_mt1[73:90]
    ec50_doxorubicin <- 51.6852
    label("Doxorubicin concentration giving half the maximal effect EC50 (nM)") # ps_mt1[73] = 51.6852; Supplementary Table 2: 51.68
    hill_doxorubicin <- 2.10108
    label("Doxorubicin Hill steepness k (unitless)") # ps_mt1[74] = 2.10108
    k_progression_g1_part1_doxorubicin <- 0.0332774
    label("G1 part 1 progression rate at saturating doxorubicin (1/h)") # ps_mt1[75] = 0.0332774
    k_progression_g1_part2_doxorubicin <- 0.00824266
    label("G1 part 2 progression rate at saturating doxorubicin (1/h)") # ps_mt1[76] = 0.00824266
    k_progression_g1_part3_doxorubicin <- 0.00151619
    label("G1 part 3 progression rate at saturating doxorubicin (1/h)") # ps_mt1[77] = 0.00151619
    k_progression_g1_part4_doxorubicin <- 0.000457234
    label("G1 part 4 progression rate at saturating doxorubicin (1/h)") # ps_mt1[78] = 0.000457234
    k_progression_sg2_part1_doxorubicin <- 2.60334
    label("S-G2 part 1 progression rate at saturating doxorubicin (1/h)") # ps_mt1[79] = 2.60334
    k_progression_sg2_part2_doxorubicin <- 3.28454
    label("S-G2 part 2 progression rate at saturating doxorubicin (1/h)") # ps_mt1[80] = 3.28454
    k_progression_sg2_part3_doxorubicin <- 0.0951307
    label("S-G2 part 3 progression rate at saturating doxorubicin (1/h)") # ps_mt1[81] = 0.0951307
    k_progression_sg2_part4_doxorubicin <- 2.10065e-05
    label("S-G2 part 4 progression rate at saturating doxorubicin (1/h)") # ps_mt1[82] = 2.10065e-05
    gamma11_doxorubicin <- 0.0132314
    label("G1 part 1 death rate at saturating doxorubicin (1/h)") # ps_mt1[83] = 0.0132314
    gamma12_doxorubicin <- 0.000176011
    label("G1 part 2 death rate at saturating doxorubicin (1/h)") # ps_mt1[84] = 0.000176011
    gamma13_doxorubicin <- 0.646514
    label("G1 part 3 death rate at saturating doxorubicin (1/h)") # ps_mt1[85] = 0.646514
    gamma14_doxorubicin <- 3.2941
    label("G1 part 4 death rate at saturating doxorubicin (1/h)") # ps_mt1[86] = 3.2941
    gamma21_doxorubicin <- 9.48263e-05
    label("S-G2 part 1 death rate at saturating doxorubicin (1/h)") # ps_mt1[87] = 9.48263e-05
    gamma22_doxorubicin <- 1.80983e-06
    label("S-G2 part 2 death rate at saturating doxorubicin (1/h)") # ps_mt1[88] = 1.80983e-06
    gamma23_doxorubicin <- 1.39552e-06
    label("S-G2 part 3 death rate at saturating doxorubicin (1/h)") # ps_mt1[89] = 1.39552e-06
    gamma24_doxorubicin <- 2.5178e-07
    label("S-G2 part 4 death rate at saturating doxorubicin (1/h)") # ps_mt1[90] = 2.5178e-07

    # Gemcitabine: ps_mt1[91:108]
    ec50_gemcitabine <- 1.51555
    label("Gemcitabine concentration giving half the maximal effect EC50 (nM)") # ps_mt1[91] = 1.51555; Supplementary Table 2: 1.51
    hill_gemcitabine <- 2.32919
    label("Gemcitabine Hill steepness k (unitless)") # ps_mt1[92] = 2.32919
    k_progression_g1_part1_gemcitabine <- 1.65229
    label("G1 part 1 progression rate at saturating gemcitabine (1/h)") # ps_mt1[93] = 1.65229
    k_progression_g1_part2_gemcitabine <- 0.0336268
    label("G1 part 2 progression rate at saturating gemcitabine (1/h)") # ps_mt1[94] = 0.0336268
    k_progression_g1_part3_gemcitabine <- 0.329872
    label("G1 part 3 progression rate at saturating gemcitabine (1/h)") # ps_mt1[95] = 0.329872
    k_progression_g1_part4_gemcitabine <- 0.000369634
    label("G1 part 4 progression rate at saturating gemcitabine (1/h)") # ps_mt1[96] = 0.000369634
    k_progression_sg2_part1_gemcitabine <- 2.53846
    label("S-G2 part 1 progression rate at saturating gemcitabine (1/h)") # ps_mt1[97] = 2.53846
    k_progression_sg2_part2_gemcitabine <- 4.65599e-05
    label("S-G2 part 2 progression rate at saturating gemcitabine (1/h)") # ps_mt1[98] = 4.65599e-05
    k_progression_sg2_part3_gemcitabine <- 0.420307
    label("S-G2 part 3 progression rate at saturating gemcitabine (1/h)") # ps_mt1[99] = 0.420307
    k_progression_sg2_part4_gemcitabine <- 4.96256e-05
    label("S-G2 part 4 progression rate at saturating gemcitabine (1/h)") # ps_mt1[100] = 4.96256e-05
    gamma11_gemcitabine <- 4.27684e-06
    label("G1 part 1 death rate at saturating gemcitabine (1/h)") # ps_mt1[101] = 4.27684e-06
    gamma12_gemcitabine <- 2.02799e-06
    label("G1 part 2 death rate at saturating gemcitabine (1/h)") # ps_mt1[102] = 2.02799e-06
    gamma13_gemcitabine <- 1.51012e-07
    label("G1 part 3 death rate at saturating gemcitabine (1/h)") # ps_mt1[103] = 1.51012e-07
    gamma14_gemcitabine <- 5.99119e-07
    label("G1 part 4 death rate at saturating gemcitabine (1/h)") # ps_mt1[104] = 5.99119e-07
    gamma21_gemcitabine <- 2.30595e-05
    label("S-G2 part 1 death rate at saturating gemcitabine (1/h)") # ps_mt1[105] = 2.30595e-05
    gamma22_gemcitabine <- 3.27434e-07
    label("S-G2 part 2 death rate at saturating gemcitabine (1/h)") # ps_mt1[106] = 3.27434e-07
    gamma23_gemcitabine <- 3.62375e-06
    label("S-G2 part 3 death rate at saturating gemcitabine (1/h)") # ps_mt1[107] = 3.62375e-06
    gamma24_gemcitabine <- 9.15975e-08
    label("S-G2 part 4 death rate at saturating gemcitabine (1/h)") # ps_mt1[108] = 9.15975e-08
  })
  model({
    # Hill fraction of the maximal effect for each drug (Methods Eq 6,
    # Hill(C) = Emin + (Emax - Emin) / (1 + (EC50/C)^k), written so that it is
    # 0 at C = 0).
    hf_paclitaxel <- CONC_PACLITAXEL_NM^hill_paclitaxel / (ec50_paclitaxel^hill_paclitaxel + CONC_PACLITAXEL_NM^hill_paclitaxel)
    hf_palbociclib <- CONC_PALBOCICLIB_NM^hill_palbociclib / (ec50_palbociclib^hill_palbociclib + CONC_PALBOCICLIB_NM^hill_palbociclib)
    hf_trametinib <- CONC_TRAMETINIB_NM^hill_trametinib / (ec50_trametinib^hill_trametinib + CONC_TRAMETINIB_NM^hill_trametinib)
    hf_dactolisib <- CONC_DACTOLISIB_NM^hill_dactolisib / (ec50_dactolisib^hill_dactolisib + CONC_DACTOLISIB_NM^hill_dactolisib)
    hf_doxorubicin <- CONC_DOXORUBICIN_NM^hill_doxorubicin / (ec50_doxorubicin^hill_doxorubicin + CONC_DOXORUBICIN_NM^hill_doxorubicin)
    hf_gemcitabine <- CONC_GEMCITABINE_NM^hill_gemcitabine / (ec50_gemcitabine^hill_gemcitabine + CONC_GEMCITABINE_NM^hill_gemcitabine)

    # Progression rates: each drug moves a rate from its untreated value to
    # its saturating value; drugs combine by Bliss independence on the rate
    # fraction relative to untreated. Death rates are 0 untreated and add
    # across drugs.
    a1 <- k_progression_g1_part1 *
      (1 + (k_progression_g1_part1_paclitaxel / k_progression_g1_part1 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part1_palbociclib / k_progression_g1_part1 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part1_trametinib / k_progression_g1_part1 - 1) * hf_trametinib) *
      (1 + (k_progression_g1_part1_dactolisib / k_progression_g1_part1 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part1_doxorubicin / k_progression_g1_part1 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part1_gemcitabine / k_progression_g1_part1 - 1) * hf_gemcitabine)
    a2 <- k_progression_g1_part2 *
      (1 + (k_progression_g1_part2_paclitaxel / k_progression_g1_part2 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part2_palbociclib / k_progression_g1_part2 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part2_trametinib / k_progression_g1_part2 - 1) * hf_trametinib) *
      (1 + (k_progression_g1_part2_dactolisib / k_progression_g1_part2 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part2_doxorubicin / k_progression_g1_part2 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part2_gemcitabine / k_progression_g1_part2 - 1) * hf_gemcitabine)
    a3 <- k_progression_g1_part3 *
      (1 + (k_progression_g1_part3_paclitaxel / k_progression_g1_part3 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part3_palbociclib / k_progression_g1_part3 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part3_trametinib / k_progression_g1_part3 - 1) * hf_trametinib) *
      (1 + (k_progression_g1_part3_dactolisib / k_progression_g1_part3 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part3_doxorubicin / k_progression_g1_part3 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part3_gemcitabine / k_progression_g1_part3 - 1) * hf_gemcitabine)
    a4 <- k_progression_g1_part4 *
      (1 + (k_progression_g1_part4_paclitaxel / k_progression_g1_part4 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part4_palbociclib / k_progression_g1_part4 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part4_trametinib / k_progression_g1_part4 - 1) * hf_trametinib) *
      (1 + (k_progression_g1_part4_dactolisib / k_progression_g1_part4 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part4_doxorubicin / k_progression_g1_part4 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part4_gemcitabine / k_progression_g1_part4 - 1) * hf_gemcitabine)
    b1 <- k_progression_sg2_part1 *
      (1 + (k_progression_sg2_part1_paclitaxel / k_progression_sg2_part1 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part1_palbociclib / k_progression_sg2_part1 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part1_trametinib / k_progression_sg2_part1 - 1) * hf_trametinib) *
      (1 + (k_progression_sg2_part1_dactolisib / k_progression_sg2_part1 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part1_doxorubicin / k_progression_sg2_part1 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part1_gemcitabine / k_progression_sg2_part1 - 1) * hf_gemcitabine)
    b2 <- k_progression_sg2_part2 *
      (1 + (k_progression_sg2_part2_paclitaxel / k_progression_sg2_part2 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part2_palbociclib / k_progression_sg2_part2 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part2_trametinib / k_progression_sg2_part2 - 1) * hf_trametinib) *
      (1 + (k_progression_sg2_part2_dactolisib / k_progression_sg2_part2 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part2_doxorubicin / k_progression_sg2_part2 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part2_gemcitabine / k_progression_sg2_part2 - 1) * hf_gemcitabine)
    b3 <- k_progression_sg2_part3 *
      (1 + (k_progression_sg2_part3_paclitaxel / k_progression_sg2_part3 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part3_palbociclib / k_progression_sg2_part3 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part3_trametinib / k_progression_sg2_part3 - 1) * hf_trametinib) *
      (1 + (k_progression_sg2_part3_dactolisib / k_progression_sg2_part3 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part3_doxorubicin / k_progression_sg2_part3 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part3_gemcitabine / k_progression_sg2_part3 - 1) * hf_gemcitabine)
    b4 <- k_progression_sg2_part4 *
      (1 + (k_progression_sg2_part4_paclitaxel / k_progression_sg2_part4 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part4_palbociclib / k_progression_sg2_part4 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part4_trametinib / k_progression_sg2_part4 - 1) * hf_trametinib) *
      (1 + (k_progression_sg2_part4_dactolisib / k_progression_sg2_part4 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part4_doxorubicin / k_progression_sg2_part4 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part4_gemcitabine / k_progression_sg2_part4 - 1) * hf_gemcitabine)
    d11 <- gamma11_paclitaxel * hf_paclitaxel +
      gamma11_palbociclib * hf_palbociclib +
      gamma11_trametinib * hf_trametinib +
      gamma11_dactolisib * hf_dactolisib +
      gamma11_doxorubicin * hf_doxorubicin +
      gamma11_gemcitabine * hf_gemcitabine
    d12 <- gamma12_paclitaxel * hf_paclitaxel +
      gamma12_palbociclib * hf_palbociclib +
      gamma12_trametinib * hf_trametinib +
      gamma12_dactolisib * hf_dactolisib +
      gamma12_doxorubicin * hf_doxorubicin +
      gamma12_gemcitabine * hf_gemcitabine
    d13 <- gamma13_paclitaxel * hf_paclitaxel +
      gamma13_palbociclib * hf_palbociclib +
      gamma13_trametinib * hf_trametinib +
      gamma13_dactolisib * hf_dactolisib +
      gamma13_doxorubicin * hf_doxorubicin +
      gamma13_gemcitabine * hf_gemcitabine
    d14 <- gamma14_paclitaxel * hf_paclitaxel +
      gamma14_palbociclib * hf_palbociclib +
      gamma14_trametinib * hf_trametinib +
      gamma14_dactolisib * hf_dactolisib +
      gamma14_doxorubicin * hf_doxorubicin +
      gamma14_gemcitabine * hf_gemcitabine
    d21 <- gamma21_paclitaxel * hf_paclitaxel +
      gamma21_palbociclib * hf_palbociclib +
      gamma21_trametinib * hf_trametinib +
      gamma21_dactolisib * hf_dactolisib +
      gamma21_doxorubicin * hf_doxorubicin +
      gamma21_gemcitabine * hf_gemcitabine
    d22 <- gamma22_paclitaxel * hf_paclitaxel +
      gamma22_palbociclib * hf_palbociclib +
      gamma22_trametinib * hf_trametinib +
      gamma22_dactolisib * hf_dactolisib +
      gamma22_doxorubicin * hf_doxorubicin +
      gamma22_gemcitabine * hf_gemcitabine
    d23 <- gamma23_paclitaxel * hf_paclitaxel +
      gamma23_palbociclib * hf_palbociclib +
      gamma23_trametinib * hf_trametinib +
      gamma23_dactolisib * hf_dactolisib +
      gamma23_doxorubicin * hf_doxorubicin +
      gamma23_gemcitabine * hf_gemcitabine
    d24 <- gamma24_paclitaxel * hf_paclitaxel +
      gamma24_palbociclib * hf_palbociclib +
      gamma24_trametinib * hf_trametinib +
      gamma24_dactolisib * hf_dactolisib +
      gamma24_doxorubicin * hf_doxorubicin +
      gamma24_gemcitabine * hf_gemcitabine

    # Initial state: 1 cell in the stable (asynchronously growing) cell-cycle
    # distribution of the untreated system, i.e. the eigenvector of its
    # positive eigenvalue lam. lam solves 2 * prod(r_i / (lam + r_i)) = 1 over
    # the 28 subphase rates r_i; six Newton steps from 0 converge to machine
    # precision because the log of the left side is convex and decreasing.
    lam0 <- 0
    glam1 <- log(2) +
      2 * (log(k_progression_g1_part1 / (lam0 + k_progression_g1_part1)) + log(k_progression_g1_part2 / (lam0 + k_progression_g1_part2)) + log(k_progression_g1_part3 / (lam0 + k_progression_g1_part3)) + log(k_progression_g1_part4 / (lam0 + k_progression_g1_part4))) +
      5 * (log(k_progression_sg2_part1 / (lam0 + k_progression_sg2_part1)) + log(k_progression_sg2_part2 / (lam0 + k_progression_sg2_part2)) + log(k_progression_sg2_part3 / (lam0 + k_progression_sg2_part3)) + log(k_progression_sg2_part4 / (lam0 + k_progression_sg2_part4)))
    dlam1 <- 2 * (1 / (lam0 + k_progression_g1_part1) + 1 / (lam0 + k_progression_g1_part2) + 1 / (lam0 + k_progression_g1_part3) + 1 / (lam0 + k_progression_g1_part4)) +
      5 * (1 / (lam0 + k_progression_sg2_part1) + 1 / (lam0 + k_progression_sg2_part2) + 1 / (lam0 + k_progression_sg2_part3) + 1 / (lam0 + k_progression_sg2_part4))
    lam1 <- lam0 + glam1 / dlam1
    glam2 <- log(2) +
      2 * (log(k_progression_g1_part1 / (lam1 + k_progression_g1_part1)) + log(k_progression_g1_part2 / (lam1 + k_progression_g1_part2)) + log(k_progression_g1_part3 / (lam1 + k_progression_g1_part3)) + log(k_progression_g1_part4 / (lam1 + k_progression_g1_part4))) +
      5 * (log(k_progression_sg2_part1 / (lam1 + k_progression_sg2_part1)) + log(k_progression_sg2_part2 / (lam1 + k_progression_sg2_part2)) + log(k_progression_sg2_part3 / (lam1 + k_progression_sg2_part3)) + log(k_progression_sg2_part4 / (lam1 + k_progression_sg2_part4)))
    dlam2 <- 2 * (1 / (lam1 + k_progression_g1_part1) + 1 / (lam1 + k_progression_g1_part2) + 1 / (lam1 + k_progression_g1_part3) + 1 / (lam1 + k_progression_g1_part4)) +
      5 * (1 / (lam1 + k_progression_sg2_part1) + 1 / (lam1 + k_progression_sg2_part2) + 1 / (lam1 + k_progression_sg2_part3) + 1 / (lam1 + k_progression_sg2_part4))
    lam2 <- lam1 + glam2 / dlam2
    glam3 <- log(2) +
      2 * (log(k_progression_g1_part1 / (lam2 + k_progression_g1_part1)) + log(k_progression_g1_part2 / (lam2 + k_progression_g1_part2)) + log(k_progression_g1_part3 / (lam2 + k_progression_g1_part3)) + log(k_progression_g1_part4 / (lam2 + k_progression_g1_part4))) +
      5 * (log(k_progression_sg2_part1 / (lam2 + k_progression_sg2_part1)) + log(k_progression_sg2_part2 / (lam2 + k_progression_sg2_part2)) + log(k_progression_sg2_part3 / (lam2 + k_progression_sg2_part3)) + log(k_progression_sg2_part4 / (lam2 + k_progression_sg2_part4)))
    dlam3 <- 2 * (1 / (lam2 + k_progression_g1_part1) + 1 / (lam2 + k_progression_g1_part2) + 1 / (lam2 + k_progression_g1_part3) + 1 / (lam2 + k_progression_g1_part4)) +
      5 * (1 / (lam2 + k_progression_sg2_part1) + 1 / (lam2 + k_progression_sg2_part2) + 1 / (lam2 + k_progression_sg2_part3) + 1 / (lam2 + k_progression_sg2_part4))
    lam3 <- lam2 + glam3 / dlam3
    glam4 <- log(2) +
      2 * (log(k_progression_g1_part1 / (lam3 + k_progression_g1_part1)) + log(k_progression_g1_part2 / (lam3 + k_progression_g1_part2)) + log(k_progression_g1_part3 / (lam3 + k_progression_g1_part3)) + log(k_progression_g1_part4 / (lam3 + k_progression_g1_part4))) +
      5 * (log(k_progression_sg2_part1 / (lam3 + k_progression_sg2_part1)) + log(k_progression_sg2_part2 / (lam3 + k_progression_sg2_part2)) + log(k_progression_sg2_part3 / (lam3 + k_progression_sg2_part3)) + log(k_progression_sg2_part4 / (lam3 + k_progression_sg2_part4)))
    dlam4 <- 2 * (1 / (lam3 + k_progression_g1_part1) + 1 / (lam3 + k_progression_g1_part2) + 1 / (lam3 + k_progression_g1_part3) + 1 / (lam3 + k_progression_g1_part4)) +
      5 * (1 / (lam3 + k_progression_sg2_part1) + 1 / (lam3 + k_progression_sg2_part2) + 1 / (lam3 + k_progression_sg2_part3) + 1 / (lam3 + k_progression_sg2_part4))
    lam4 <- lam3 + glam4 / dlam4
    glam5 <- log(2) +
      2 * (log(k_progression_g1_part1 / (lam4 + k_progression_g1_part1)) + log(k_progression_g1_part2 / (lam4 + k_progression_g1_part2)) + log(k_progression_g1_part3 / (lam4 + k_progression_g1_part3)) + log(k_progression_g1_part4 / (lam4 + k_progression_g1_part4))) +
      5 * (log(k_progression_sg2_part1 / (lam4 + k_progression_sg2_part1)) + log(k_progression_sg2_part2 / (lam4 + k_progression_sg2_part2)) + log(k_progression_sg2_part3 / (lam4 + k_progression_sg2_part3)) + log(k_progression_sg2_part4 / (lam4 + k_progression_sg2_part4)))
    dlam5 <- 2 * (1 / (lam4 + k_progression_g1_part1) + 1 / (lam4 + k_progression_g1_part2) + 1 / (lam4 + k_progression_g1_part3) + 1 / (lam4 + k_progression_g1_part4)) +
      5 * (1 / (lam4 + k_progression_sg2_part1) + 1 / (lam4 + k_progression_sg2_part2) + 1 / (lam4 + k_progression_sg2_part3) + 1 / (lam4 + k_progression_sg2_part4))
    lam5 <- lam4 + glam5 / dlam5
    glam6 <- log(2) +
      2 * (log(k_progression_g1_part1 / (lam5 + k_progression_g1_part1)) + log(k_progression_g1_part2 / (lam5 + k_progression_g1_part2)) + log(k_progression_g1_part3 / (lam5 + k_progression_g1_part3)) + log(k_progression_g1_part4 / (lam5 + k_progression_g1_part4))) +
      5 * (log(k_progression_sg2_part1 / (lam5 + k_progression_sg2_part1)) + log(k_progression_sg2_part2 / (lam5 + k_progression_sg2_part2)) + log(k_progression_sg2_part3 / (lam5 + k_progression_sg2_part3)) + log(k_progression_sg2_part4 / (lam5 + k_progression_sg2_part4)))
    dlam6 <- 2 * (1 / (lam5 + k_progression_g1_part1) + 1 / (lam5 + k_progression_g1_part2) + 1 / (lam5 + k_progression_g1_part3) + 1 / (lam5 + k_progression_g1_part4)) +
      5 * (1 / (lam5 + k_progression_sg2_part1) + 1 / (lam5 + k_progression_sg2_part2) + 1 / (lam5 + k_progression_sg2_part3) + 1 / (lam5 + k_progression_sg2_part4))
    lam6 <- lam5 + glam6 / dlam6
    lam <- lam6
    x1 <- 1
    x2 <- x1 * k_progression_g1_part1 / (lam + k_progression_g1_part1)
    x3 <- x2 * k_progression_g1_part1 / (lam + k_progression_g1_part2)
    x4 <- x3 * k_progression_g1_part2 / (lam + k_progression_g1_part2)
    x5 <- x4 * k_progression_g1_part2 / (lam + k_progression_g1_part3)
    x6 <- x5 * k_progression_g1_part3 / (lam + k_progression_g1_part3)
    x7 <- x6 * k_progression_g1_part3 / (lam + k_progression_g1_part4)
    x8 <- x7 * k_progression_g1_part4 / (lam + k_progression_g1_part4)
    x9 <- x8 * k_progression_g1_part4 / (lam + k_progression_sg2_part1)
    x10 <- x9 * k_progression_sg2_part1 / (lam + k_progression_sg2_part1)
    x11 <- x10 * k_progression_sg2_part1 / (lam + k_progression_sg2_part1)
    x12 <- x11 * k_progression_sg2_part1 / (lam + k_progression_sg2_part1)
    x13 <- x12 * k_progression_sg2_part1 / (lam + k_progression_sg2_part1)
    x14 <- x13 * k_progression_sg2_part1 / (lam + k_progression_sg2_part2)
    x15 <- x14 * k_progression_sg2_part2 / (lam + k_progression_sg2_part2)
    x16 <- x15 * k_progression_sg2_part2 / (lam + k_progression_sg2_part2)
    x17 <- x16 * k_progression_sg2_part2 / (lam + k_progression_sg2_part2)
    x18 <- x17 * k_progression_sg2_part2 / (lam + k_progression_sg2_part2)
    x19 <- x18 * k_progression_sg2_part2 / (lam + k_progression_sg2_part3)
    x20 <- x19 * k_progression_sg2_part3 / (lam + k_progression_sg2_part3)
    x21 <- x20 * k_progression_sg2_part3 / (lam + k_progression_sg2_part3)
    x22 <- x21 * k_progression_sg2_part3 / (lam + k_progression_sg2_part3)
    x23 <- x22 * k_progression_sg2_part3 / (lam + k_progression_sg2_part3)
    x24 <- x23 * k_progression_sg2_part3 / (lam + k_progression_sg2_part4)
    x25 <- x24 * k_progression_sg2_part4 / (lam + k_progression_sg2_part4)
    x26 <- x25 * k_progression_sg2_part4 / (lam + k_progression_sg2_part4)
    x27 <- x26 * k_progression_sg2_part4 / (lam + k_progression_sg2_part4)
    x28 <- x27 * k_progression_sg2_part4 / (lam + k_progression_sg2_part4)
    xsum <- x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10 + x11 + x12 + x13 + x14 + x15 + x16 + x17 + x18 + x19 + x20 + x21 + x22 + x23 + x24 + x25 + x26 + x27 + x28

    # Linear chain trick ODEs (Methods Eqs 1-5). Cells leaving the last S-G2
    # subphase divide into two cells entering G1.
    d/dt(g1_1) <- 2 * b4 * sg2_20 - (a1 + d11) * g1_1
    d/dt(g1_2) <- a1 * g1_1 - (a1 + d11) * g1_2
    d/dt(g1_3) <- a1 * g1_2 - (a2 + d12) * g1_3
    d/dt(g1_4) <- a2 * g1_3 - (a2 + d12) * g1_4
    d/dt(g1_5) <- a2 * g1_4 - (a3 + d13) * g1_5
    d/dt(g1_6) <- a3 * g1_5 - (a3 + d13) * g1_6
    d/dt(g1_7) <- a3 * g1_6 - (a4 + d14) * g1_7
    d/dt(g1_8) <- a4 * g1_7 - (a4 + d14) * g1_8
    d/dt(sg2_1) <- a4 * g1_8 - (b1 + d21) * sg2_1
    d/dt(sg2_2) <- b1 * sg2_1 - (b1 + d21) * sg2_2
    d/dt(sg2_3) <- b1 * sg2_2 - (b1 + d21) * sg2_3
    d/dt(sg2_4) <- b1 * sg2_3 - (b1 + d21) * sg2_4
    d/dt(sg2_5) <- b1 * sg2_4 - (b1 + d21) * sg2_5
    d/dt(sg2_6) <- b1 * sg2_5 - (b2 + d22) * sg2_6
    d/dt(sg2_7) <- b2 * sg2_6 - (b2 + d22) * sg2_7
    d/dt(sg2_8) <- b2 * sg2_7 - (b2 + d22) * sg2_8
    d/dt(sg2_9) <- b2 * sg2_8 - (b2 + d22) * sg2_9
    d/dt(sg2_10) <- b2 * sg2_9 - (b2 + d22) * sg2_10
    d/dt(sg2_11) <- b2 * sg2_10 - (b3 + d23) * sg2_11
    d/dt(sg2_12) <- b3 * sg2_11 - (b3 + d23) * sg2_12
    d/dt(sg2_13) <- b3 * sg2_12 - (b3 + d23) * sg2_13
    d/dt(sg2_14) <- b3 * sg2_13 - (b3 + d23) * sg2_14
    d/dt(sg2_15) <- b3 * sg2_14 - (b3 + d23) * sg2_15
    d/dt(sg2_16) <- b3 * sg2_15 - (b4 + d24) * sg2_16
    d/dt(sg2_17) <- b4 * sg2_16 - (b4 + d24) * sg2_17
    d/dt(sg2_18) <- b4 * sg2_17 - (b4 + d24) * sg2_18
    d/dt(sg2_19) <- b4 * sg2_18 - (b4 + d24) * sg2_19
    d/dt(sg2_20) <- b4 * sg2_19 - (b4 + d24) * sg2_20
    # Cumulative dead cells (Methods, 'Calculating relative number of cell deaths').
    d/dt(dead) <- d11 * g1_1 +
      d11 * g1_2 +
      d12 * g1_3 +
      d12 * g1_4 +
      d13 * g1_5 +
      d13 * g1_6 +
      d14 * g1_7 +
      d14 * g1_8 +
      d21 * sg2_1 +
      d21 * sg2_2 +
      d21 * sg2_3 +
      d21 * sg2_4 +
      d21 * sg2_5 +
      d22 * sg2_6 +
      d22 * sg2_7 +
      d22 * sg2_8 +
      d22 * sg2_9 +
      d22 * sg2_10 +
      d23 * sg2_11 +
      d23 * sg2_12 +
      d23 * sg2_13 +
      d23 * sg2_14 +
      d23 * sg2_15 +
      d24 * sg2_16 +
      d24 * sg2_17 +
      d24 * sg2_18 +
      d24 * sg2_19 +
      d24 * sg2_20

    g1_1(0) <- x1 / xsum
    g1_2(0) <- x2 / xsum
    g1_3(0) <- x3 / xsum
    g1_4(0) <- x4 / xsum
    g1_5(0) <- x5 / xsum
    g1_6(0) <- x6 / xsum
    g1_7(0) <- x7 / xsum
    g1_8(0) <- x8 / xsum
    sg2_1(0) <- x9 / xsum
    sg2_2(0) <- x10 / xsum
    sg2_3(0) <- x11 / xsum
    sg2_4(0) <- x12 / xsum
    sg2_5(0) <- x13 / xsum
    sg2_6(0) <- x14 / xsum
    sg2_7(0) <- x15 / xsum
    sg2_8(0) <- x16 / xsum
    sg2_9(0) <- x17 / xsum
    sg2_10(0) <- x18 / xsum
    sg2_11(0) <- x19 / xsum
    sg2_12(0) <- x20 / xsum
    sg2_13(0) <- x21 / xsum
    sg2_14(0) <- x22 / xsum
    sg2_15(0) <- x23 / xsum
    sg2_16(0) <- x24 / xsum
    sg2_17(0) <- x25 / xsum
    sg2_18(0) <- x26 / xsum
    sg2_19(0) <- x27 / xsum
    sg2_20(0) <- x28 / xsum
    dead(0) <- 0

    g1cells <- g1_1 + g1_2 + g1_3 + g1_4 + g1_5 + g1_6 + g1_7 + g1_8
    sg2cells <- sg2_1 +
      sg2_2 +
      sg2_3 +
      sg2_4 +
      sg2_5 +
      sg2_6 +
      sg2_7 +
      sg2_8 +
      sg2_9 +
      sg2_10 +
      sg2_11 +
      sg2_12 +
      sg2_13 +
      sg2_14 +
      sg2_15 +
      sg2_16 +
      sg2_17 +
      sg2_18 +
      sg2_19 +
      sg2_20
    cells <- g1cells + sg2cells
    g1frac <- g1cells / cells
  })
}
