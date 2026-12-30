Gross_2023_cellcycle_hcc1143 <- function() {
  description <- paste(
    "In vitro (HCC1143 basal HER2-negative human breast cancer cell line). QSP. Gross 2023 linear-chain-trick",
    "(LCT) cell-cycle model of breast cancer cell drug response: G1 is split",
    "into 8 and S-G2 into 20 sequential subphases (gamma-distributed phase",
    "durations), grouped into 4 parts per phase, each part with its own",
    "progression and death rate. Every rate is a Hill function of the static",
    "medium concentration of each of 6 drugs (dactolisib, doxorubicin, gemcitabine, paclitaxel, palbociclib, trametinib),",
    "supplied as CONC_<DRUG>_NM covariates; drugs given together combine",
    "by Bliss independence on the progression rates and additively on the",
    "death rates. Starts from 1 cell in the untreated stable cell-cycle",
    "distribution; outputs G1, S-G2 and total cell numbers relative to the",
    "starting number and the cumulative number of dead cells. Joint fit of the six HCC1143 single-drug dose responses (Supplementary Figure 5).",
    "Deterministic least-squares fit (no IIV, no residual error). Time in hours."
  )
  reference <- paste(
    "Gross SM, Mohammadi F, Sanchez-Aguila C, Zhan PJ, Liby TA, Dane MA, Meyer AS,",
    "Heiser LM. (2023). Analysis and modeling of cancer drug responses using",
    "cell cycle phase-specific rate effects. Nat Commun 14(1):3450.",
    "doi:10.1038/s41467-023-39122-z.",
    "Fitted parameter values from the authors' deposited code,",
    "github.com/meyer-lab/DrugResponseModel.jl (commit 377638d), src/figures/figureS5.jl ps_hcc."
  )
  vignette <- "Gross_2023_cell_cycle_lct"

  paper_specific_compartment_pattern <- "^(g1_[1-8]|sg2_([1-9]|1[0-9]|20)|dead)$"

  units <- list(
    time = "h",
    dosing = "n/a (drug exposure is the static medium concentration, supplied as CONC_<DRUG>_NM covariates; the model has no dosing compartment)",
    concentration = "nM for the CONC_<DRUG>_NM covariates; cell states are cell numbers relative to the starting cell number (1 cell at time 0)"
  )

  covariateData <- list(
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
    ),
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
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 1 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_2 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 2 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_3 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 3 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_4 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 4 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_5 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 5 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_6 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 6 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_7 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 7 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_8 = list(
      analyte = "HCC1143 (basal, HER2-) cells in G1 subphase 8 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_1 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 1 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_2 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 2 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_3 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 3 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_4 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 4 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_5 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 5 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_6 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 6 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_7 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 7 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_8 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 8 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_9 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 9 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_10 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 10 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_11 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 11 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_12 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 12 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_13 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 13 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_14 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 14 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_15 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 15 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_16 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 16 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_17 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 17 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_18 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 18 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_19 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 19 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_20 = list(
      analyte = "HCC1143 (basal, HER2-) cells in S-G2 subphase 20 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    dead = list(
      analyte = "cumulative number of dead HCC1143 (basal, HER2-) cells",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (HCC1143 basal HER2-negative human breast cancer cell line)",
    n_subjects = "One cell line; 25,000 cells plated per well of a 24-well plate, three biological replicate experiments, four image fields per well.",
    n_studies = 1L,
    disease_state = "Breast cancer cell line HCC1143 (basal, HER2-) stably expressing the clover-HDHB cell-cycle reporter and nuclear mCherry",
    dose_range = "8-point dose response per drug (nM), Supplementary Figure 5",
    regions = "In vitro (Oregon Health and Science University)",
    notes = "Cells imaged every 2 h for 96 h without a medium refresh; automated Cellpose segmentation and tracking. Fitted by minimising the sum of squared errors between the model and the mean of three replicates for G1 and S-G2 cell numbers, all drugs and concentrations jointly with shared untreated rates (adaptive differential evolution, BlackBoxOptim.jl)."
  )

  ini({
    # Untreated progression rates through the four parts of G1 (alpha) and
    # S-G2 (beta), shared by every drug; untreated death rates are 0.
    k_progression_g1_part1 <- 3.98591
    label("Untreated progression rate through G1 part 1 (1/h)") # ps_hcc[109] = 3.98591
    k_progression_g1_part2 <- 0.588244
    label("Untreated progression rate through G1 part 2 (1/h)") # ps_hcc[110] = 0.588244
    k_progression_g1_part3 <- 3.98874
    label("Untreated progression rate through G1 part 3 (1/h)") # ps_hcc[111] = 3.98874
    k_progression_g1_part4 <- 0.268013
    label("Untreated progression rate through G1 part 4 (1/h)") # ps_hcc[112] = 0.268013
    k_progression_sg2_part1 <- 0.441755
    label("Untreated progression rate through S-G2 part 1 (1/h)") # ps_hcc[113] = 0.441755
    k_progression_sg2_part2 <- 3.99003
    label("Untreated progression rate through S-G2 part 2 (1/h)") # ps_hcc[114] = 3.99003
    k_progression_sg2_part3 <- 0.365446
    label("Untreated progression rate through S-G2 part 3 (1/h)") # ps_hcc[115] = 0.365446
    k_progression_sg2_part4 <- 0.505571
    label("Untreated progression rate through S-G2 part 4 (1/h)") # ps_hcc[116] = 0.505571

    # Dactolisib (BEZ235): ps_hcc[1:18]
    ec50_dactolisib <- 34.9432
    label("Dactolisib (BEZ235) concentration giving half the maximal effect EC50 (nM)") # ps_hcc[1] = 34.9432; Supplementary Table 2: 34.94
    hill_dactolisib <- 27.829
    label("Dactolisib (BEZ235) Hill steepness k (unitless)") # ps_hcc[2] = 27.829
    k_progression_g1_part1_dactolisib <- 0.291144
    label("G1 part 1 progression rate at saturating dactolisib (1/h)") # ps_hcc[3] = 0.291144
    k_progression_g1_part2_dactolisib <- 0.0244977
    label("G1 part 2 progression rate at saturating dactolisib (1/h)") # ps_hcc[4] = 0.0244977
    k_progression_g1_part3_dactolisib <- 2.64026
    label("G1 part 3 progression rate at saturating dactolisib (1/h)") # ps_hcc[5] = 2.64026
    k_progression_g1_part4_dactolisib <- 0.115686
    label("G1 part 4 progression rate at saturating dactolisib (1/h)") # ps_hcc[6] = 0.115686
    k_progression_sg2_part1_dactolisib <- 0.442475
    label("S-G2 part 1 progression rate at saturating dactolisib (1/h)") # ps_hcc[7] = 0.442475
    k_progression_sg2_part2_dactolisib <- 3.61059e-05
    label("S-G2 part 2 progression rate at saturating dactolisib (1/h)") # ps_hcc[8] = 3.61059e-05
    k_progression_sg2_part3_dactolisib <- 0.422046
    label("S-G2 part 3 progression rate at saturating dactolisib (1/h)") # ps_hcc[9] = 0.422046
    k_progression_sg2_part4_dactolisib <- 0.330667
    label("S-G2 part 4 progression rate at saturating dactolisib (1/h)") # ps_hcc[10] = 0.330667
    gamma11_dactolisib <- 9.47844e-06
    label("G1 part 1 death rate at saturating dactolisib (1/h)") # ps_hcc[11] = 9.47844e-06
    gamma12_dactolisib <- 3.39363e-06
    label("G1 part 2 death rate at saturating dactolisib (1/h)") # ps_hcc[12] = 3.39363e-06
    gamma13_dactolisib <- 0.000705232
    label("G1 part 3 death rate at saturating dactolisib (1/h)") # ps_hcc[13] = 0.000705232
    gamma14_dactolisib <- 2.34289e-05
    label("G1 part 4 death rate at saturating dactolisib (1/h)") # ps_hcc[14] = 2.34289e-05
    gamma21_dactolisib <- 1.23165e-05
    label("S-G2 part 1 death rate at saturating dactolisib (1/h)") # ps_hcc[15] = 1.23165e-05
    gamma22_dactolisib <- 2.20203e-06
    label("S-G2 part 2 death rate at saturating dactolisib (1/h)") # ps_hcc[16] = 2.20203e-06
    gamma23_dactolisib <- 2.92093
    label("S-G2 part 3 death rate at saturating dactolisib (1/h)") # ps_hcc[17] = 2.92093
    gamma24_dactolisib <- 8.09313e-06
    label("S-G2 part 4 death rate at saturating dactolisib (1/h)") # ps_hcc[18] = 8.09313e-06

    # Doxorubicin: ps_hcc[19:36]
    ec50_doxorubicin <- 159.166
    label("Doxorubicin concentration giving half the maximal effect EC50 (nM)") # ps_hcc[19] = 159.166; Supplementary Table 2: 159.16
    hill_doxorubicin <- 13.0877
    label("Doxorubicin Hill steepness k (unitless)") # ps_hcc[20] = 13.0877
    k_progression_g1_part1_doxorubicin <- 1.5532
    label("G1 part 1 progression rate at saturating doxorubicin (1/h)") # ps_hcc[21] = 1.5532
    k_progression_g1_part2_doxorubicin <- 0.00387504
    label("G1 part 2 progression rate at saturating doxorubicin (1/h)") # ps_hcc[22] = 0.00387504
    k_progression_g1_part3_doxorubicin <- 3.63611
    label("G1 part 3 progression rate at saturating doxorubicin (1/h)") # ps_hcc[23] = 3.63611
    k_progression_g1_part4_doxorubicin <- 0.260283
    label("G1 part 4 progression rate at saturating doxorubicin (1/h)") # ps_hcc[24] = 0.260283
    k_progression_sg2_part1_doxorubicin <- 0.450801
    label("S-G2 part 1 progression rate at saturating doxorubicin (1/h)") # ps_hcc[25] = 0.450801
    k_progression_sg2_part2_doxorubicin <- 0.0250362
    label("S-G2 part 2 progression rate at saturating doxorubicin (1/h)") # ps_hcc[26] = 0.0250362
    k_progression_sg2_part3_doxorubicin <- 0.367939
    label("S-G2 part 3 progression rate at saturating doxorubicin (1/h)") # ps_hcc[27] = 0.367939
    k_progression_sg2_part4_doxorubicin <- 0.252831
    label("S-G2 part 4 progression rate at saturating doxorubicin (1/h)") # ps_hcc[28] = 0.252831
    gamma11_doxorubicin <- 0.00107609
    label("G1 part 1 death rate at saturating doxorubicin (1/h)") # ps_hcc[29] = 0.00107609
    gamma12_doxorubicin <- 0.000115707
    label("G1 part 2 death rate at saturating doxorubicin (1/h)") # ps_hcc[30] = 0.000115707
    gamma13_doxorubicin <- 0.00260766
    label("G1 part 3 death rate at saturating doxorubicin (1/h)") # ps_hcc[31] = 0.00260766
    gamma14_doxorubicin <- 6.82032e-05
    label("G1 part 4 death rate at saturating doxorubicin (1/h)") # ps_hcc[32] = 6.82032e-05
    gamma21_doxorubicin <- 4.10667e-05
    label("S-G2 part 1 death rate at saturating doxorubicin (1/h)") # ps_hcc[33] = 4.10667e-05
    gamma22_doxorubicin <- 9.84008e-06
    label("S-G2 part 2 death rate at saturating doxorubicin (1/h)") # ps_hcc[34] = 9.84008e-06
    gamma23_doxorubicin <- 1.46092
    label("S-G2 part 3 death rate at saturating doxorubicin (1/h)") # ps_hcc[35] = 1.46092
    gamma24_doxorubicin <- 0.000134889
    label("S-G2 part 4 death rate at saturating doxorubicin (1/h)") # ps_hcc[36] = 0.000134889

    # Gemcitabine: ps_hcc[37:54]
    ec50_gemcitabine <- 0.741738
    label("Gemcitabine concentration giving half the maximal effect EC50 (nM)") # ps_hcc[37] = 0.741738; Supplementary Table 2: 0.74
    hill_gemcitabine <- 2.4431
    label("Gemcitabine Hill steepness k (unitless)") # ps_hcc[38] = 2.4431
    k_progression_g1_part1_gemcitabine <- 3.9629
    label("G1 part 1 progression rate at saturating gemcitabine (1/h)") # ps_hcc[39] = 3.9629
    k_progression_g1_part2_gemcitabine <- 0.000761489
    label("G1 part 2 progression rate at saturating gemcitabine (1/h)") # ps_hcc[40] = 0.000761489
    k_progression_g1_part3_gemcitabine <- 3.94527
    label("G1 part 3 progression rate at saturating gemcitabine (1/h)") # ps_hcc[41] = 3.94527
    k_progression_g1_part4_gemcitabine <- 0.348368
    label("G1 part 4 progression rate at saturating gemcitabine (1/h)") # ps_hcc[42] = 0.348368
    k_progression_sg2_part1_gemcitabine <- 0.331174
    label("S-G2 part 1 progression rate at saturating gemcitabine (1/h)") # ps_hcc[43] = 0.331174
    k_progression_sg2_part2_gemcitabine <- 2.27071
    label("S-G2 part 2 progression rate at saturating gemcitabine (1/h)") # ps_hcc[44] = 2.27071
    k_progression_sg2_part3_gemcitabine <- 0.0737219
    label("S-G2 part 3 progression rate at saturating gemcitabine (1/h)") # ps_hcc[45] = 0.0737219
    k_progression_sg2_part4_gemcitabine <- 0.591972
    label("S-G2 part 4 progression rate at saturating gemcitabine (1/h)") # ps_hcc[46] = 0.591972
    gamma11_gemcitabine <- 0.00185578
    label("G1 part 1 death rate at saturating gemcitabine (1/h)") # ps_hcc[47] = 0.00185578
    gamma12_gemcitabine <- 0.0162289
    label("G1 part 2 death rate at saturating gemcitabine (1/h)") # ps_hcc[48] = 0.0162289
    gamma13_gemcitabine <- 0.00154473
    label("G1 part 3 death rate at saturating gemcitabine (1/h)") # ps_hcc[49] = 0.00154473
    gamma14_gemcitabine <- 2.32892e-05
    label("G1 part 4 death rate at saturating gemcitabine (1/h)") # ps_hcc[50] = 2.32892e-05
    gamma21_gemcitabine <- 1.1137e-07
    label("S-G2 part 1 death rate at saturating gemcitabine (1/h)") # ps_hcc[51] = 1.1137e-07
    gamma22_gemcitabine <- 5.03267e-05
    label("S-G2 part 2 death rate at saturating gemcitabine (1/h)") # ps_hcc[52] = 5.03267e-05
    gamma23_gemcitabine <- 7.37255e-07
    label("S-G2 part 3 death rate at saturating gemcitabine (1/h)") # ps_hcc[53] = 7.37255e-07
    gamma24_gemcitabine <- 0.00531612
    label("S-G2 part 4 death rate at saturating gemcitabine (1/h)") # ps_hcc[54] = 0.00531612

    # Paclitaxel: ps_hcc[55:72]
    ec50_paclitaxel <- 1.46012
    label("Paclitaxel concentration giving half the maximal effect EC50 (nM)") # ps_hcc[55] = 1.46012; Supplementary Table 2: 1.46
    hill_paclitaxel <- 4.8298
    label("Paclitaxel Hill steepness k (unitless)") # ps_hcc[56] = 4.8298
    k_progression_g1_part1_paclitaxel <- 0.517965
    label("G1 part 1 progression rate at saturating paclitaxel (1/h)") # ps_hcc[57] = 0.517965
    k_progression_g1_part2_paclitaxel <- 0.08571
    label("G1 part 2 progression rate at saturating paclitaxel (1/h)") # ps_hcc[58] = 0.08571
    k_progression_g1_part3_paclitaxel <- 0.736769
    label("G1 part 3 progression rate at saturating paclitaxel (1/h)") # ps_hcc[59] = 0.736769
    k_progression_g1_part4_paclitaxel <- 0.0322651
    label("G1 part 4 progression rate at saturating paclitaxel (1/h)") # ps_hcc[60] = 0.0322651
    k_progression_sg2_part1_paclitaxel <- 0.290752
    label("S-G2 part 1 progression rate at saturating paclitaxel (1/h)") # ps_hcc[61] = 0.290752
    k_progression_sg2_part2_paclitaxel <- 3.31035
    label("S-G2 part 2 progression rate at saturating paclitaxel (1/h)") # ps_hcc[62] = 3.31035
    k_progression_sg2_part3_paclitaxel <- 0.0641698
    label("S-G2 part 3 progression rate at saturating paclitaxel (1/h)") # ps_hcc[63] = 0.0641698
    k_progression_sg2_part4_paclitaxel <- 0.292762
    label("S-G2 part 4 progression rate at saturating paclitaxel (1/h)") # ps_hcc[64] = 0.292762
    gamma11_paclitaxel <- 9.08443e-05
    label("G1 part 1 death rate at saturating paclitaxel (1/h)") # ps_hcc[65] = 9.08443e-05
    gamma12_paclitaxel <- 5.09103e-05
    label("G1 part 2 death rate at saturating paclitaxel (1/h)") # ps_hcc[66] = 5.09103e-05
    gamma13_paclitaxel <- 0.000280376
    label("G1 part 3 death rate at saturating paclitaxel (1/h)") # ps_hcc[67] = 0.000280376
    gamma14_paclitaxel <- 0.00737825
    label("G1 part 4 death rate at saturating paclitaxel (1/h)") # ps_hcc[68] = 0.00737825
    gamma21_paclitaxel <- 0.000304891
    label("S-G2 part 1 death rate at saturating paclitaxel (1/h)") # ps_hcc[69] = 0.000304891
    gamma22_paclitaxel <- 0.00129649
    label("S-G2 part 2 death rate at saturating paclitaxel (1/h)") # ps_hcc[70] = 0.00129649
    gamma23_paclitaxel <- 3.0795e-05
    label("S-G2 part 3 death rate at saturating paclitaxel (1/h)") # ps_hcc[71] = 3.0795e-05
    gamma24_paclitaxel <- 4.0636e-05
    label("S-G2 part 4 death rate at saturating paclitaxel (1/h)") # ps_hcc[72] = 4.0636e-05

    # Palbociclib: ps_hcc[73:90]
    ec50_palbociclib <- 86.4606
    label("Palbociclib concentration giving half the maximal effect EC50 (nM)") # ps_hcc[73] = 86.4606; Supplementary Table 2: 86.46
    hill_palbociclib <- 0.338272
    label("Palbociclib Hill steepness k (unitless)") # ps_hcc[74] = 0.338272
    k_progression_g1_part1_palbociclib <- 3.88389
    label("G1 part 1 progression rate at saturating palbociclib (1/h)") # ps_hcc[75] = 3.88389
    k_progression_g1_part2_palbociclib <- 0.00102644
    label("G1 part 2 progression rate at saturating palbociclib (1/h)") # ps_hcc[76] = 0.00102644
    k_progression_g1_part3_palbociclib <- 3.58318
    label("G1 part 3 progression rate at saturating palbociclib (1/h)") # ps_hcc[77] = 3.58318
    k_progression_g1_part4_palbociclib <- 0.000195763
    label("G1 part 4 progression rate at saturating palbociclib (1/h)") # ps_hcc[78] = 0.000195763
    k_progression_sg2_part1_palbociclib <- 0.104922
    label("S-G2 part 1 progression rate at saturating palbociclib (1/h)") # ps_hcc[79] = 0.104922
    k_progression_sg2_part2_palbociclib <- 3.96811
    label("S-G2 part 2 progression rate at saturating palbociclib (1/h)") # ps_hcc[80] = 3.96811
    k_progression_sg2_part3_palbociclib <- 0.24616
    label("S-G2 part 3 progression rate at saturating palbociclib (1/h)") # ps_hcc[81] = 0.24616
    k_progression_sg2_part4_palbociclib <- 0.657727
    label("S-G2 part 4 progression rate at saturating palbociclib (1/h)") # ps_hcc[82] = 0.657727
    gamma11_palbociclib <- 0.000600609
    label("G1 part 1 death rate at saturating palbociclib (1/h)") # ps_hcc[83] = 0.000600609
    gamma12_palbociclib <- 0.0132196
    label("G1 part 2 death rate at saturating palbociclib (1/h)") # ps_hcc[84] = 0.0132196
    gamma13_palbociclib <- 0.000113768
    label("G1 part 3 death rate at saturating palbociclib (1/h)") # ps_hcc[85] = 0.000113768
    gamma14_palbociclib <- 3.56294e-06
    label("G1 part 4 death rate at saturating palbociclib (1/h)") # ps_hcc[86] = 3.56294e-06
    gamma21_palbociclib <- 4.42152e-06
    label("S-G2 part 1 death rate at saturating palbociclib (1/h)") # ps_hcc[87] = 4.42152e-06
    gamma22_palbociclib <- 4.73675e-05
    label("S-G2 part 2 death rate at saturating palbociclib (1/h)") # ps_hcc[88] = 4.73675e-05
    gamma23_palbociclib <- 8.75234e-06
    label("S-G2 part 3 death rate at saturating palbociclib (1/h)") # ps_hcc[89] = 8.75234e-06
    gamma24_palbociclib <- 2.35412e-05
    label("S-G2 part 4 death rate at saturating palbociclib (1/h)") # ps_hcc[90] = 2.35412e-05

    # Trametinib: ps_hcc[91:108]
    ec50_trametinib <- 3.716
    label("Trametinib concentration giving half the maximal effect EC50 (nM)") # ps_hcc[91] = 3.716; Supplementary Table 2: 3.71
    hill_trametinib <- 1.19482
    label("Trametinib Hill steepness k (unitless)") # ps_hcc[92] = 1.19482
    k_progression_g1_part1_trametinib <- 0.564743
    label("G1 part 1 progression rate at saturating trametinib (1/h)") # ps_hcc[93] = 0.564743
    k_progression_g1_part2_trametinib <- 0.0361228
    label("G1 part 2 progression rate at saturating trametinib (1/h)") # ps_hcc[94] = 0.0361228
    k_progression_g1_part3_trametinib <- 3.98035
    label("G1 part 3 progression rate at saturating trametinib (1/h)") # ps_hcc[95] = 3.98035
    k_progression_g1_part4_trametinib <- 0.110105
    label("G1 part 4 progression rate at saturating trametinib (1/h)") # ps_hcc[96] = 0.110105
    k_progression_sg2_part1_trametinib <- 0.403263
    label("S-G2 part 1 progression rate at saturating trametinib (1/h)") # ps_hcc[97] = 0.403263
    k_progression_sg2_part2_trametinib <- 3.96816
    label("S-G2 part 2 progression rate at saturating trametinib (1/h)") # ps_hcc[98] = 3.96816
    k_progression_sg2_part3_trametinib <- 0.421521
    label("S-G2 part 3 progression rate at saturating trametinib (1/h)") # ps_hcc[99] = 0.421521
    k_progression_sg2_part4_trametinib <- 0.640074
    label("S-G2 part 4 progression rate at saturating trametinib (1/h)") # ps_hcc[100] = 0.640074
    gamma11_trametinib <- 0.0878646
    label("G1 part 1 death rate at saturating trametinib (1/h)") # ps_hcc[101] = 0.0878646
    gamma12_trametinib <- 0.000286413
    label("G1 part 2 death rate at saturating trametinib (1/h)") # ps_hcc[102] = 0.000286413
    gamma13_trametinib <- 0.000384056
    label("G1 part 3 death rate at saturating trametinib (1/h)") # ps_hcc[103] = 0.000384056
    gamma14_trametinib <- 1.16993e-05
    label("G1 part 4 death rate at saturating trametinib (1/h)") # ps_hcc[104] = 1.16993e-05
    gamma21_trametinib <- 1.07933e-05
    label("S-G2 part 1 death rate at saturating trametinib (1/h)") # ps_hcc[105] = 1.07933e-05
    gamma22_trametinib <- 0.00215579
    label("S-G2 part 2 death rate at saturating trametinib (1/h)") # ps_hcc[106] = 0.00215579
    gamma23_trametinib <- 8.21145e-05
    label("S-G2 part 3 death rate at saturating trametinib (1/h)") # ps_hcc[107] = 8.21145e-05
    gamma24_trametinib <- 0.000489024
    label("S-G2 part 4 death rate at saturating trametinib (1/h)") # ps_hcc[108] = 0.000489024
  })
  model({
    # Hill fraction of the maximal effect for each drug (Methods Eq 6,
    # Hill(C) = Emin + (Emax - Emin) / (1 + (EC50/C)^k), written so that it is
    # 0 at C = 0).
    hf_dactolisib <- CONC_DACTOLISIB_NM^hill_dactolisib / (ec50_dactolisib^hill_dactolisib + CONC_DACTOLISIB_NM^hill_dactolisib)
    hf_doxorubicin <- CONC_DOXORUBICIN_NM^hill_doxorubicin / (ec50_doxorubicin^hill_doxorubicin + CONC_DOXORUBICIN_NM^hill_doxorubicin)
    hf_gemcitabine <- CONC_GEMCITABINE_NM^hill_gemcitabine / (ec50_gemcitabine^hill_gemcitabine + CONC_GEMCITABINE_NM^hill_gemcitabine)
    hf_paclitaxel <- CONC_PACLITAXEL_NM^hill_paclitaxel / (ec50_paclitaxel^hill_paclitaxel + CONC_PACLITAXEL_NM^hill_paclitaxel)
    hf_palbociclib <- CONC_PALBOCICLIB_NM^hill_palbociclib / (ec50_palbociclib^hill_palbociclib + CONC_PALBOCICLIB_NM^hill_palbociclib)
    hf_trametinib <- CONC_TRAMETINIB_NM^hill_trametinib / (ec50_trametinib^hill_trametinib + CONC_TRAMETINIB_NM^hill_trametinib)

    # Progression rates: each drug moves a rate from its untreated value to
    # its saturating value; drugs combine by Bliss independence on the rate
    # fraction relative to untreated. Death rates are 0 untreated and add
    # across drugs.
    a1 <- k_progression_g1_part1 *
      (1 + (k_progression_g1_part1_dactolisib / k_progression_g1_part1 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part1_doxorubicin / k_progression_g1_part1 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part1_gemcitabine / k_progression_g1_part1 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part1_paclitaxel / k_progression_g1_part1 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part1_palbociclib / k_progression_g1_part1 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part1_trametinib / k_progression_g1_part1 - 1) * hf_trametinib)
    a2 <- k_progression_g1_part2 *
      (1 + (k_progression_g1_part2_dactolisib / k_progression_g1_part2 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part2_doxorubicin / k_progression_g1_part2 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part2_gemcitabine / k_progression_g1_part2 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part2_paclitaxel / k_progression_g1_part2 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part2_palbociclib / k_progression_g1_part2 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part2_trametinib / k_progression_g1_part2 - 1) * hf_trametinib)
    a3 <- k_progression_g1_part3 *
      (1 + (k_progression_g1_part3_dactolisib / k_progression_g1_part3 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part3_doxorubicin / k_progression_g1_part3 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part3_gemcitabine / k_progression_g1_part3 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part3_paclitaxel / k_progression_g1_part3 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part3_palbociclib / k_progression_g1_part3 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part3_trametinib / k_progression_g1_part3 - 1) * hf_trametinib)
    a4 <- k_progression_g1_part4 *
      (1 + (k_progression_g1_part4_dactolisib / k_progression_g1_part4 - 1) * hf_dactolisib) *
      (1 + (k_progression_g1_part4_doxorubicin / k_progression_g1_part4 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part4_gemcitabine / k_progression_g1_part4 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part4_paclitaxel / k_progression_g1_part4 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part4_palbociclib / k_progression_g1_part4 - 1) * hf_palbociclib) *
      (1 + (k_progression_g1_part4_trametinib / k_progression_g1_part4 - 1) * hf_trametinib)
    b1 <- k_progression_sg2_part1 *
      (1 + (k_progression_sg2_part1_dactolisib / k_progression_sg2_part1 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part1_doxorubicin / k_progression_sg2_part1 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part1_gemcitabine / k_progression_sg2_part1 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part1_paclitaxel / k_progression_sg2_part1 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part1_palbociclib / k_progression_sg2_part1 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part1_trametinib / k_progression_sg2_part1 - 1) * hf_trametinib)
    b2 <- k_progression_sg2_part2 *
      (1 + (k_progression_sg2_part2_dactolisib / k_progression_sg2_part2 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part2_doxorubicin / k_progression_sg2_part2 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part2_gemcitabine / k_progression_sg2_part2 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part2_paclitaxel / k_progression_sg2_part2 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part2_palbociclib / k_progression_sg2_part2 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part2_trametinib / k_progression_sg2_part2 - 1) * hf_trametinib)
    b3 <- k_progression_sg2_part3 *
      (1 + (k_progression_sg2_part3_dactolisib / k_progression_sg2_part3 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part3_doxorubicin / k_progression_sg2_part3 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part3_gemcitabine / k_progression_sg2_part3 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part3_paclitaxel / k_progression_sg2_part3 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part3_palbociclib / k_progression_sg2_part3 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part3_trametinib / k_progression_sg2_part3 - 1) * hf_trametinib)
    b4 <- k_progression_sg2_part4 *
      (1 + (k_progression_sg2_part4_dactolisib / k_progression_sg2_part4 - 1) * hf_dactolisib) *
      (1 + (k_progression_sg2_part4_doxorubicin / k_progression_sg2_part4 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part4_gemcitabine / k_progression_sg2_part4 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part4_paclitaxel / k_progression_sg2_part4 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part4_palbociclib / k_progression_sg2_part4 - 1) * hf_palbociclib) *
      (1 + (k_progression_sg2_part4_trametinib / k_progression_sg2_part4 - 1) * hf_trametinib)
    d11 <- gamma11_dactolisib * hf_dactolisib +
      gamma11_doxorubicin * hf_doxorubicin +
      gamma11_gemcitabine * hf_gemcitabine +
      gamma11_paclitaxel * hf_paclitaxel +
      gamma11_palbociclib * hf_palbociclib +
      gamma11_trametinib * hf_trametinib
    d12 <- gamma12_dactolisib * hf_dactolisib +
      gamma12_doxorubicin * hf_doxorubicin +
      gamma12_gemcitabine * hf_gemcitabine +
      gamma12_paclitaxel * hf_paclitaxel +
      gamma12_palbociclib * hf_palbociclib +
      gamma12_trametinib * hf_trametinib
    d13 <- gamma13_dactolisib * hf_dactolisib +
      gamma13_doxorubicin * hf_doxorubicin +
      gamma13_gemcitabine * hf_gemcitabine +
      gamma13_paclitaxel * hf_paclitaxel +
      gamma13_palbociclib * hf_palbociclib +
      gamma13_trametinib * hf_trametinib
    d14 <- gamma14_dactolisib * hf_dactolisib +
      gamma14_doxorubicin * hf_doxorubicin +
      gamma14_gemcitabine * hf_gemcitabine +
      gamma14_paclitaxel * hf_paclitaxel +
      gamma14_palbociclib * hf_palbociclib +
      gamma14_trametinib * hf_trametinib
    d21 <- gamma21_dactolisib * hf_dactolisib +
      gamma21_doxorubicin * hf_doxorubicin +
      gamma21_gemcitabine * hf_gemcitabine +
      gamma21_paclitaxel * hf_paclitaxel +
      gamma21_palbociclib * hf_palbociclib +
      gamma21_trametinib * hf_trametinib
    d22 <- gamma22_dactolisib * hf_dactolisib +
      gamma22_doxorubicin * hf_doxorubicin +
      gamma22_gemcitabine * hf_gemcitabine +
      gamma22_paclitaxel * hf_paclitaxel +
      gamma22_palbociclib * hf_palbociclib +
      gamma22_trametinib * hf_trametinib
    d23 <- gamma23_dactolisib * hf_dactolisib +
      gamma23_doxorubicin * hf_doxorubicin +
      gamma23_gemcitabine * hf_gemcitabine +
      gamma23_paclitaxel * hf_paclitaxel +
      gamma23_palbociclib * hf_palbociclib +
      gamma23_trametinib * hf_trametinib
    d24 <- gamma24_dactolisib * hf_dactolisib +
      gamma24_doxorubicin * hf_doxorubicin +
      gamma24_gemcitabine * hf_gemcitabine +
      gamma24_paclitaxel * hf_paclitaxel +
      gamma24_palbociclib * hf_palbociclib +
      gamma24_trametinib * hf_trametinib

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
