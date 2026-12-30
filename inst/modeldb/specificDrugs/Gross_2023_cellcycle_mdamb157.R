Gross_2023_cellcycle_mdamb157 <- function() {
  description <- paste(
    "In vitro (MDA-MB-157 claudin-low HER2-negative human breast cancer cell line). QSP. Gross 2023 linear-chain-trick",
    "(LCT) cell-cycle model of breast cancer cell drug response: G1 is split",
    "into 8 and S-G2 into 20 sequential subphases (gamma-distributed phase",
    "durations), grouped into 4 parts per phase, each part with its own",
    "progression and death rate. Every rate is a Hill function of the static",
    "medium concentration of each of 6 drugs (paclitaxel, palbociclib, trametinib, dactolisib, doxorubicin, gemcitabine),",
    "supplied as CONC_<DRUG>_NM covariates; drugs given together combine",
    "by Bliss independence on the progression rates and additively on the",
    "death rates. Starts from 1 cell in the untreated stable cell-cycle",
    "distribution; outputs G1, S-G2 and total cell numbers relative to the",
    "starting number and the cumulative number of dead cells. Joint fit of the six MDA-MB-157 single-drug dose responses (Supplementary Figure 7).",
    "Deterministic least-squares fit (no IIV, no residual error). Time in hours."
  )
  reference <- paste(
    "Gross SM, Mohammadi F, Sanchez-Aguila C, Zhan PJ, Liby TA, Dane MA, Meyer AS,",
    "Heiser LM. (2023). Analysis and modeling of cancer drug responses using",
    "cell cycle phase-specific rate effects. Nat Commun 14(1):3450.",
    "doi:10.1038/s41467-023-39122-z.",
    "Fitted parameter values from the authors' deposited code,",
    "github.com/meyer-lab/DrugResponseModel.jl (commit 377638d), src/figures/figureS5.jl ps_mda."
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
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 1 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_2 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 2 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_3 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 3 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_4 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 4 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_5 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 5 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_6 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 6 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_7 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 7 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_8 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in G1 subphase 8 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_1 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 1 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_2 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 2 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_3 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 3 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_4 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 4 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_5 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 5 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_6 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 6 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_7 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 7 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_8 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 8 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_9 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 9 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_10 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 10 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_11 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 11 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_12 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 12 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_13 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 13 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_14 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 14 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_15 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 15 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_16 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 16 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_17 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 17 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_18 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 18 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_19 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 19 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_20 = list(
      analyte = "MDAMB157 (claudin-low, HER2-) cells in S-G2 subphase 20 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    dead = list(
      analyte = "cumulative number of dead MDAMB157 (claudin-low, HER2-) cells",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (MDA-MB-157 claudin-low HER2-negative human breast cancer cell line)",
    n_subjects = "One cell line; 25,000 cells plated per well of a 24-well plate, three biological replicate experiments, four image fields per well.",
    n_studies = 1L,
    disease_state = "Breast cancer cell line MDAMB157 (claudin-low, HER2-) stably expressing the clover-HDHB cell-cycle reporter and nuclear mCherry",
    dose_range = "8-point dose response per drug (nM), Supplementary Figure 7",
    regions = "In vitro (Oregon Health and Science University)",
    notes = "Cells imaged every 2 h for 96 h without a medium refresh; automated Cellpose segmentation and tracking. Fitted by minimising the sum of squared errors between the model and the mean of three replicates for G1 and S-G2 cell numbers, all drugs and concentrations jointly with shared untreated rates (adaptive differential evolution, BlackBoxOptim.jl)."
  )

  ini({
    # Untreated progression rates through the four parts of G1 (alpha) and
    # S-G2 (beta), shared by every drug; untreated death rates are 0.
    k_progression_g1_part1 <- 3.99998
    label("Untreated progression rate through G1 part 1 (1/h)") # ps_mda[109] = 3.99998
    k_progression_g1_part2 <- 3.99998
    label("Untreated progression rate through G1 part 2 (1/h)") # ps_mda[110] = 3.99998
    k_progression_g1_part3 <- 0.123506
    label("Untreated progression rate through G1 part 3 (1/h)") # ps_mda[111] = 0.123506
    k_progression_g1_part4 <- 3.99037
    label("Untreated progression rate through G1 part 4 (1/h)") # ps_mda[112] = 3.99037
    k_progression_sg2_part1 <- 3.99998
    label("Untreated progression rate through S-G2 part 1 (1/h)") # ps_mda[113] = 3.99998
    k_progression_sg2_part2 <- 0.270454
    label("Untreated progression rate through S-G2 part 2 (1/h)") # ps_mda[114] = 0.270454
    k_progression_sg2_part3 <- 4
    label("Untreated progression rate through S-G2 part 3 (1/h)") # ps_mda[115] = 4
    k_progression_sg2_part4 <- 0.780807
    label("Untreated progression rate through S-G2 part 4 (1/h)") # ps_mda[116] = 0.780807

    # Paclitaxel: ps_mda[1:18]
    ec50_paclitaxel <- 2.01648
    label("Paclitaxel concentration giving half the maximal effect EC50 (nM)") # ps_mda[1] = 2.01648; Supplementary Table 2: 2.01
    hill_paclitaxel <- 2.7393
    label("Paclitaxel Hill steepness k (unitless)") # ps_mda[2] = 2.7393
    k_progression_g1_part1_paclitaxel <- 0.381298
    label("G1 part 1 progression rate at saturating paclitaxel (1/h)") # ps_mda[3] = 0.381298
    k_progression_g1_part2_paclitaxel <- 0.282195
    label("G1 part 2 progression rate at saturating paclitaxel (1/h)") # ps_mda[4] = 0.282195
    k_progression_g1_part3_paclitaxel <- 0.0426087
    label("G1 part 3 progression rate at saturating paclitaxel (1/h)") # ps_mda[5] = 0.0426087
    k_progression_g1_part4_paclitaxel <- 0.00438904
    label("G1 part 4 progression rate at saturating paclitaxel (1/h)") # ps_mda[6] = 0.00438904
    k_progression_sg2_part1_paclitaxel <- 3.99969
    label("S-G2 part 1 progression rate at saturating paclitaxel (1/h)") # ps_mda[7] = 3.99969
    k_progression_sg2_part2_paclitaxel <- 0.38872
    label("S-G2 part 2 progression rate at saturating paclitaxel (1/h)") # ps_mda[8] = 0.38872
    k_progression_sg2_part3_paclitaxel <- 3.99991
    label("S-G2 part 3 progression rate at saturating paclitaxel (1/h)") # ps_mda[9] = 3.99991
    k_progression_sg2_part4_paclitaxel <- 2.56698e-07
    label("S-G2 part 4 progression rate at saturating paclitaxel (1/h)") # ps_mda[10] = 2.56698e-07
    gamma11_paclitaxel <- 2.74086e-07
    label("G1 part 1 death rate at saturating paclitaxel (1/h)") # ps_mda[11] = 2.74086e-07
    gamma12_paclitaxel <- 3.53968e-07
    label("G1 part 2 death rate at saturating paclitaxel (1/h)") # ps_mda[12] = 3.53968e-07
    gamma13_paclitaxel <- 4.66013e-07
    label("G1 part 3 death rate at saturating paclitaxel (1/h)") # ps_mda[13] = 4.66013e-07
    gamma14_paclitaxel <- 0.31455
    label("G1 part 4 death rate at saturating paclitaxel (1/h)") # ps_mda[14] = 0.31455
    gamma21_paclitaxel <- 8.04555e-07
    label("S-G2 part 1 death rate at saturating paclitaxel (1/h)") # ps_mda[15] = 8.04555e-07
    gamma22_paclitaxel <- 1.79967e-07
    label("S-G2 part 2 death rate at saturating paclitaxel (1/h)") # ps_mda[16] = 1.79967e-07
    gamma23_paclitaxel <- 1.42038e-08
    label("S-G2 part 3 death rate at saturating paclitaxel (1/h)") # ps_mda[17] = 1.42038e-08
    gamma24_paclitaxel <- 0.0394145
    label("S-G2 part 4 death rate at saturating paclitaxel (1/h)") # ps_mda[18] = 0.0394145

    # Palbociclib: ps_mda[19:36]
    ec50_palbociclib <- 3594.01
    label("Palbociclib concentration giving half the maximal effect EC50 (nM)") # ps_mda[19] = 3594.01; Supplementary Table 2: 3594.01
    hill_palbociclib <- 38.8183
    label("Palbociclib Hill steepness k (unitless)") # ps_mda[20] = 38.8183
    k_progression_g1_part1_palbociclib <- 3.97541
    label("G1 part 1 progression rate at saturating palbociclib (1/h)") # ps_mda[21] = 3.97541
    k_progression_g1_part2_palbociclib <- 3.98819
    label("G1 part 2 progression rate at saturating palbociclib (1/h)") # ps_mda[22] = 3.98819
    k_progression_g1_part3_palbociclib <- 0.0427238
    label("G1 part 3 progression rate at saturating palbociclib (1/h)") # ps_mda[23] = 0.0427238
    k_progression_g1_part4_palbociclib <- 1.01873
    label("G1 part 4 progression rate at saturating palbociclib (1/h)") # ps_mda[24] = 1.01873
    k_progression_sg2_part1_palbociclib <- 0.0825609
    label("S-G2 part 1 progression rate at saturating palbociclib (1/h)") # ps_mda[25] = 0.0825609
    k_progression_sg2_part2_palbociclib <- 0.365346
    label("S-G2 part 2 progression rate at saturating palbociclib (1/h)") # ps_mda[26] = 0.365346
    k_progression_sg2_part3_palbociclib <- 3.99997
    label("S-G2 part 3 progression rate at saturating palbociclib (1/h)") # ps_mda[27] = 3.99997
    k_progression_sg2_part4_palbociclib <- 0.237293
    label("S-G2 part 4 progression rate at saturating palbociclib (1/h)") # ps_mda[28] = 0.237293
    gamma11_palbociclib <- 9.11982e-08
    label("G1 part 1 death rate at saturating palbociclib (1/h)") # ps_mda[29] = 9.11982e-08
    gamma12_palbociclib <- 2.1046e-07
    label("G1 part 2 death rate at saturating palbociclib (1/h)") # ps_mda[30] = 2.1046e-07
    gamma13_palbociclib <- 1.09047e-08
    label("G1 part 3 death rate at saturating palbociclib (1/h)") # ps_mda[31] = 1.09047e-08
    gamma14_palbociclib <- 1.41151e-08
    label("G1 part 4 death rate at saturating palbociclib (1/h)") # ps_mda[32] = 1.41151e-08
    gamma21_palbociclib <- 6.54729e-09
    label("S-G2 part 1 death rate at saturating palbociclib (1/h)") # ps_mda[33] = 6.54729e-09
    gamma22_palbociclib <- 2.89062e-08
    label("S-G2 part 2 death rate at saturating palbociclib (1/h)") # ps_mda[34] = 2.89062e-08
    gamma23_palbociclib <- 1.86293e-06
    label("S-G2 part 3 death rate at saturating palbociclib (1/h)") # ps_mda[35] = 1.86293e-06
    gamma24_palbociclib <- 1.22863e-08
    label("S-G2 part 4 death rate at saturating palbociclib (1/h)") # ps_mda[36] = 1.22863e-08

    # Trametinib: ps_mda[37:54]
    ec50_trametinib <- 658.205
    label("Trametinib concentration giving half the maximal effect EC50 (nM)") # ps_mda[37] = 658.205; Supplementary Table 2: 658.20
    hill_trametinib <- 2.11387
    label("Trametinib Hill steepness k (unitless)") # ps_mda[38] = 2.11387
    k_progression_g1_part1_trametinib <- 3.99996
    label("G1 part 1 progression rate at saturating trametinib (1/h)") # ps_mda[39] = 3.99996
    k_progression_g1_part2_trametinib <- 0.150384
    label("G1 part 2 progression rate at saturating trametinib (1/h)") # ps_mda[40] = 0.150384
    k_progression_g1_part3_trametinib <- 0.0246126
    label("G1 part 3 progression rate at saturating trametinib (1/h)") # ps_mda[41] = 0.0246126
    k_progression_g1_part4_trametinib <- 4
    label("G1 part 4 progression rate at saturating trametinib (1/h)") # ps_mda[42] = 4
    k_progression_sg2_part1_trametinib <- 3.7199
    label("S-G2 part 1 progression rate at saturating trametinib (1/h)") # ps_mda[43] = 3.7199
    k_progression_sg2_part2_trametinib <- 0.296986
    label("S-G2 part 2 progression rate at saturating trametinib (1/h)") # ps_mda[44] = 0.296986
    k_progression_sg2_part3_trametinib <- 3.99558
    label("S-G2 part 3 progression rate at saturating trametinib (1/h)") # ps_mda[45] = 3.99558
    k_progression_sg2_part4_trametinib <- 0.619582
    label("S-G2 part 4 progression rate at saturating trametinib (1/h)") # ps_mda[46] = 0.619582
    gamma11_trametinib <- 9.13771e-08
    label("G1 part 1 death rate at saturating trametinib (1/h)") # ps_mda[47] = 9.13771e-08
    gamma12_trametinib <- 4.40758e-08
    label("G1 part 2 death rate at saturating trametinib (1/h)") # ps_mda[48] = 4.40758e-08
    gamma13_trametinib <- 2.34502e-08
    label("G1 part 3 death rate at saturating trametinib (1/h)") # ps_mda[49] = 2.34502e-08
    gamma14_trametinib <- 0.804942
    label("G1 part 4 death rate at saturating trametinib (1/h)") # ps_mda[50] = 0.804942
    gamma21_trametinib <- 3.73842e-07
    label("S-G2 part 1 death rate at saturating trametinib (1/h)") # ps_mda[51] = 3.73842e-07
    gamma22_trametinib <- 1.71125e-08
    label("S-G2 part 2 death rate at saturating trametinib (1/h)") # ps_mda[52] = 1.71125e-08
    gamma23_trametinib <- 8.63841e-07
    label("S-G2 part 3 death rate at saturating trametinib (1/h)") # ps_mda[53] = 8.63841e-07
    gamma24_trametinib <- 3.34926e-08
    label("S-G2 part 4 death rate at saturating trametinib (1/h)") # ps_mda[54] = 3.34926e-08

    # Dactolisib (BEZ235): ps_mda[55:72]
    ec50_dactolisib <- 10.9042
    label("Dactolisib (BEZ235) concentration giving half the maximal effect EC50 (nM)") # ps_mda[55] = 10.9042; Supplementary Table 2: 10.90
    hill_dactolisib <- 4.84963
    label("Dactolisib (BEZ235) Hill steepness k (unitless)") # ps_mda[56] = 4.84963
    k_progression_g1_part1_dactolisib <- 3.99996
    label("G1 part 1 progression rate at saturating dactolisib (1/h)") # ps_mda[57] = 3.99996
    k_progression_g1_part2_dactolisib <- 0.0861652
    label("G1 part 2 progression rate at saturating dactolisib (1/h)") # ps_mda[58] = 0.0861652
    k_progression_g1_part3_dactolisib <- 0.0428161
    label("G1 part 3 progression rate at saturating dactolisib (1/h)") # ps_mda[59] = 0.0428161
    k_progression_g1_part4_dactolisib <- 0.24123
    label("G1 part 4 progression rate at saturating dactolisib (1/h)") # ps_mda[60] = 0.24123
    k_progression_sg2_part1_dactolisib <- 0.0676982
    label("S-G2 part 1 progression rate at saturating dactolisib (1/h)") # ps_mda[61] = 0.0676982
    k_progression_sg2_part2_dactolisib <- 0.127572
    label("S-G2 part 2 progression rate at saturating dactolisib (1/h)") # ps_mda[62] = 0.127572
    k_progression_sg2_part3_dactolisib <- 3.1579
    label("S-G2 part 3 progression rate at saturating dactolisib (1/h)") # ps_mda[63] = 3.1579
    k_progression_sg2_part4_dactolisib <- 0.367814
    label("S-G2 part 4 progression rate at saturating dactolisib (1/h)") # ps_mda[64] = 0.367814
    gamma11_dactolisib <- 4.89605e-07
    label("G1 part 1 death rate at saturating dactolisib (1/h)") # ps_mda[65] = 4.89605e-07
    gamma12_dactolisib <- 0.000408088
    label("G1 part 2 death rate at saturating dactolisib (1/h)") # ps_mda[66] = 0.000408088
    gamma13_dactolisib <- 1.35047e-08
    label("G1 part 3 death rate at saturating dactolisib (1/h)") # ps_mda[67] = 1.35047e-08
    gamma14_dactolisib <- 8.0359e-07
    label("G1 part 4 death rate at saturating dactolisib (1/h)") # ps_mda[68] = 8.0359e-07
    gamma21_dactolisib <- 1.64854e-07
    label("S-G2 part 1 death rate at saturating dactolisib (1/h)") # ps_mda[69] = 1.64854e-07
    gamma22_dactolisib <- 7.10794e-09
    label("S-G2 part 2 death rate at saturating dactolisib (1/h)") # ps_mda[70] = 7.10794e-09
    gamma23_dactolisib <- 1.41167e-07
    label("S-G2 part 3 death rate at saturating dactolisib (1/h)") # ps_mda[71] = 1.41167e-07
    gamma24_dactolisib <- 2.52954e-08
    label("S-G2 part 4 death rate at saturating dactolisib (1/h)") # ps_mda[72] = 2.52954e-08

    # Doxorubicin: ps_mda[73:90]
    ec50_doxorubicin <- 247.586
    label("Doxorubicin concentration giving half the maximal effect EC50 (nM)") # ps_mda[73] = 247.586; Supplementary Table 2: 247.58
    hill_doxorubicin <- 42.2574
    label("Doxorubicin Hill steepness k (unitless)") # ps_mda[74] = 42.2574
    k_progression_g1_part1_doxorubicin <- 0.699003
    label("G1 part 1 progression rate at saturating doxorubicin (1/h)") # ps_mda[75] = 0.699003
    k_progression_g1_part2_doxorubicin <- 0.0740976
    label("G1 part 2 progression rate at saturating doxorubicin (1/h)") # ps_mda[76] = 0.0740976
    k_progression_g1_part3_doxorubicin <- 0.00144902
    label("G1 part 3 progression rate at saturating doxorubicin (1/h)") # ps_mda[77] = 0.00144902
    k_progression_g1_part4_doxorubicin <- 3.9916
    label("G1 part 4 progression rate at saturating doxorubicin (1/h)") # ps_mda[78] = 3.9916
    k_progression_sg2_part1_doxorubicin <- 0.0833487
    label("S-G2 part 1 progression rate at saturating doxorubicin (1/h)") # ps_mda[79] = 0.0833487
    k_progression_sg2_part2_doxorubicin <- 0.338742
    label("S-G2 part 2 progression rate at saturating doxorubicin (1/h)") # ps_mda[80] = 0.338742
    k_progression_sg2_part3_doxorubicin <- 3.97948
    label("S-G2 part 3 progression rate at saturating doxorubicin (1/h)") # ps_mda[81] = 3.97948
    k_progression_sg2_part4_doxorubicin <- 0.175912
    label("S-G2 part 4 progression rate at saturating doxorubicin (1/h)") # ps_mda[82] = 0.175912
    gamma11_doxorubicin <- 7.82846e-07
    label("G1 part 1 death rate at saturating doxorubicin (1/h)") # ps_mda[83] = 7.82846e-07
    gamma12_doxorubicin <- 7.6491e-08
    label("G1 part 2 death rate at saturating doxorubicin (1/h)") # ps_mda[84] = 7.6491e-08
    gamma13_doxorubicin <- 0.0300662
    label("G1 part 3 death rate at saturating doxorubicin (1/h)") # ps_mda[85] = 0.0300662
    gamma14_doxorubicin <- 9.54405e-08
    label("G1 part 4 death rate at saturating doxorubicin (1/h)") # ps_mda[86] = 9.54405e-08
    gamma21_doxorubicin <- 2.03674e-06
    label("S-G2 part 1 death rate at saturating doxorubicin (1/h)") # ps_mda[87] = 2.03674e-06
    gamma22_doxorubicin <- 9.53742e-08
    label("S-G2 part 2 death rate at saturating doxorubicin (1/h)") # ps_mda[88] = 9.53742e-08
    gamma23_doxorubicin <- 1.03249e-06
    label("S-G2 part 3 death rate at saturating doxorubicin (1/h)") # ps_mda[89] = 1.03249e-06
    gamma24_doxorubicin <- 3.34538e-08
    label("S-G2 part 4 death rate at saturating doxorubicin (1/h)") # ps_mda[90] = 3.34538e-08

    # Gemcitabine: ps_mda[91:108]
    ec50_gemcitabine <- 0.642888
    label("Gemcitabine concentration giving half the maximal effect EC50 (nM)") # ps_mda[91] = 0.642888; Supplementary Table 2: 0.64
    hill_gemcitabine <- 7.62552
    label("Gemcitabine Hill steepness k (unitless)") # ps_mda[92] = 7.62552
    k_progression_g1_part1_gemcitabine <- 3.99996
    label("G1 part 1 progression rate at saturating gemcitabine (1/h)") # ps_mda[93] = 3.99996
    k_progression_g1_part2_gemcitabine <- 0.117966
    label("G1 part 2 progression rate at saturating gemcitabine (1/h)") # ps_mda[94] = 0.117966
    k_progression_g1_part3_gemcitabine <- 0.344893
    label("G1 part 3 progression rate at saturating gemcitabine (1/h)") # ps_mda[95] = 0.344893
    k_progression_g1_part4_gemcitabine <- 0.236656
    label("G1 part 4 progression rate at saturating gemcitabine (1/h)") # ps_mda[96] = 0.236656
    k_progression_sg2_part1_gemcitabine <- 0.080841
    label("S-G2 part 1 progression rate at saturating gemcitabine (1/h)") # ps_mda[97] = 0.080841
    k_progression_sg2_part2_gemcitabine <- 0.306802
    label("S-G2 part 2 progression rate at saturating gemcitabine (1/h)") # ps_mda[98] = 0.306802
    k_progression_sg2_part3_gemcitabine <- 3.9999
    label("S-G2 part 3 progression rate at saturating gemcitabine (1/h)") # ps_mda[99] = 3.9999
    k_progression_sg2_part4_gemcitabine <- 0.807695
    label("S-G2 part 4 progression rate at saturating gemcitabine (1/h)") # ps_mda[100] = 0.807695
    gamma11_gemcitabine <- 3.52664e-07
    label("G1 part 1 death rate at saturating gemcitabine (1/h)") # ps_mda[101] = 3.52664e-07
    gamma12_gemcitabine <- 1.25166e-08
    label("G1 part 2 death rate at saturating gemcitabine (1/h)") # ps_mda[102] = 1.25166e-08
    gamma13_gemcitabine <- 7.37586e-08
    label("G1 part 3 death rate at saturating gemcitabine (1/h)") # ps_mda[103] = 7.37586e-08
    gamma14_gemcitabine <- 4.40688e-09
    label("G1 part 4 death rate at saturating gemcitabine (1/h)") # ps_mda[104] = 4.40688e-09
    gamma21_gemcitabine <- 1.28515e-08
    label("S-G2 part 1 death rate at saturating gemcitabine (1/h)") # ps_mda[105] = 1.28515e-08
    gamma22_gemcitabine <- 0.0340858
    label("S-G2 part 2 death rate at saturating gemcitabine (1/h)") # ps_mda[106] = 0.0340858
    gamma23_gemcitabine <- 1.90609e-07
    label("S-G2 part 3 death rate at saturating gemcitabine (1/h)") # ps_mda[107] = 1.90609e-07
    gamma24_gemcitabine <- 8.55822e-09
    label("S-G2 part 4 death rate at saturating gemcitabine (1/h)") # ps_mda[108] = 8.55822e-09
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
