Gross_2023_cellcycle_au565 <- function() {
  description <- paste(
    "In vitro (AU565 HER2-positive human breast cancer cell line). QSP. Gross 2023 linear-chain-trick",
    "(LCT) cell-cycle model of breast cancer cell drug response: G1 is split",
    "into 8 and S-G2 into 20 sequential subphases (gamma-distributed phase",
    "durations), grouped into 4 parts per phase, each part with its own",
    "progression and death rate. Every rate is a Hill function of the static",
    "medium concentration of each of 5 drugs (lapatinib, doxorubicin, gemcitabine, paclitaxel, palbociclib),",
    "supplied as CONC_<DRUG>_NM covariates; drugs given together combine",
    "by Bliss independence on the progression rates and additively on the",
    "death rates. Starts from 1 cell in the untreated stable cell-cycle",
    "distribution; outputs G1, S-G2 and total cell numbers relative to the",
    "starting number and the cumulative number of dead cells. Joint fit of the five AU565 single-drug dose responses (Figures 1-3).",
    "Deterministic least-squares fit (no IIV, no residual error). Time in hours."
  )
  reference <- paste(
    "Gross SM, Mohammadi F, Sanchez-Aguila C, Zhan PJ, Liby TA, Dane MA, Meyer AS,",
    "Heiser LM. (2023). Analysis and modeling of cancer drug responses using",
    "cell cycle phase-specific rate effects. Nat Commun 14(1):3450.",
    "doi:10.1038/s41467-023-39122-z.",
    "Fitted parameter values from the authors' deposited code,",
    "github.com/meyer-lab/DrugResponseModel.jl (commit 377638d), src/allDrugs.jl parameters()."
  )
  vignette <- "Gross_2023_cell_cycle_lct"

  paper_specific_compartment_pattern <- "^(g1_[1-8]|sg2_([1-9]|1[0-9]|20)|dead)$"

  units <- list(
    time = "h",
    dosing = "n/a (drug exposure is the static medium concentration, supplied as CONC_<DRUG>_NM covariates; the model has no dosing compartment)",
    concentration = "nM for the CONC_<DRUG>_NM covariates; cell states are cell numbers relative to the starting cell number (1 cell at time 0)"
  )

  covariateData <- list(
    CONC_LAPATINIB_NM = list(
      description = "Static lapatinib concentration in the culture medium (EGFR/HER2 tyrosine kinase inhibitor).",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 96 h assay; 0 for a drug-free well. Enters a Hill function of every progression and death rate (Gross 2023 Methods Eq 6).",
      source_name = "Lapatinib"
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
    )
  )

  paper_specific_parameters <- c(
    "k_progression_g1_part1_doxorubicin",
    "k_progression_g1_part1_gemcitabine",
    "k_progression_g1_part1_lapatinib",
    "k_progression_g1_part1_paclitaxel",
    "k_progression_g1_part1_palbociclib",
    "k_progression_g1_part2",
    "k_progression_g1_part2_doxorubicin",
    "k_progression_g1_part2_gemcitabine",
    "k_progression_g1_part2_lapatinib",
    "k_progression_g1_part2_paclitaxel",
    "k_progression_g1_part2_palbociclib",
    "k_progression_g1_part3",
    "k_progression_g1_part3_doxorubicin",
    "k_progression_g1_part3_gemcitabine",
    "k_progression_g1_part3_lapatinib",
    "k_progression_g1_part3_paclitaxel",
    "k_progression_g1_part3_palbociclib",
    "k_progression_g1_part4",
    "k_progression_g1_part4_doxorubicin",
    "k_progression_g1_part4_gemcitabine",
    "k_progression_g1_part4_lapatinib",
    "k_progression_g1_part4_paclitaxel",
    "k_progression_g1_part4_palbociclib",
    "k_progression_sg2_part1_doxorubicin",
    "k_progression_sg2_part1_gemcitabine",
    "k_progression_sg2_part1_lapatinib",
    "k_progression_sg2_part1_paclitaxel",
    "k_progression_sg2_part1_palbociclib",
    "k_progression_sg2_part2_doxorubicin",
    "k_progression_sg2_part2_gemcitabine",
    "k_progression_sg2_part2_lapatinib",
    "k_progression_sg2_part2_paclitaxel",
    "k_progression_sg2_part2_palbociclib",
    "k_progression_sg2_part3",
    "k_progression_sg2_part3_doxorubicin",
    "k_progression_sg2_part3_gemcitabine",
    "k_progression_sg2_part3_lapatinib",
    "k_progression_sg2_part3_paclitaxel",
    "k_progression_sg2_part3_palbociclib",
    "k_progression_sg2_part4",
    "k_progression_sg2_part4_doxorubicin",
    "k_progression_sg2_part4_gemcitabine",
    "k_progression_sg2_part4_lapatinib",
    "k_progression_sg2_part4_paclitaxel",
    "k_progression_sg2_part4_palbociclib",
    "gamma11_doxorubicin",
    "gamma11_gemcitabine",
    "gamma11_lapatinib",
    "gamma11_paclitaxel",
    "gamma11_palbociclib",
    "gamma12_doxorubicin",
    "gamma12_gemcitabine",
    "gamma12_lapatinib",
    "gamma12_paclitaxel",
    "gamma12_palbociclib",
    "gamma13_doxorubicin",
    "gamma13_gemcitabine",
    "gamma13_lapatinib",
    "gamma13_paclitaxel",
    "gamma13_palbociclib",
    "gamma14_doxorubicin",
    "gamma14_gemcitabine",
    "gamma14_lapatinib",
    "gamma14_paclitaxel",
    "gamma14_palbociclib",
    "gamma21_doxorubicin",
    "gamma21_gemcitabine",
    "gamma21_lapatinib",
    "gamma21_paclitaxel",
    "gamma21_palbociclib",
    "gamma22_doxorubicin",
    "gamma22_gemcitabine",
    "gamma22_lapatinib",
    "gamma22_paclitaxel",
    "gamma22_palbociclib",
    "gamma23_doxorubicin",
    "gamma23_gemcitabine",
    "gamma23_lapatinib",
    "gamma23_paclitaxel",
    "gamma23_palbociclib",
    "gamma24_doxorubicin",
    "gamma24_gemcitabine",
    "gamma24_lapatinib",
    "gamma24_paclitaxel",
    "gamma24_palbociclib",
    "k_progression_g1_part1",
    "k_progression_sg2_part1",
    "k_progression_sg2_part2"
  )

  compartmentData <- list(
    g1_1 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 1 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_2 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 2 of 8 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_3 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 3 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_4 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 4 of 8 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_5 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 5 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_6 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 6 of 8 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_7 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 7 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    g1_8 = list(
      analyte = "AU565 (HER2+) cells in G1 subphase 8 of 8 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_1 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 1 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_2 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 2 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_3 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 3 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_4 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 4 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_5 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 5 of 20 (part 1)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_6 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 6 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_7 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 7 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_8 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 8 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_9 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 9 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_10 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 10 of 20 (part 2)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_11 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 11 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_12 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 12 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_13 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 13 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_14 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 14 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_15 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 15 of 20 (part 3)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_16 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 16 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_17 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 17 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_18 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 18 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_19 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 19 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    sg2_20 = list(
      analyte = "AU565 (HER2+) cells in S-G2 subphase 20 of 20 (part 4)",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    ),
    dead = list(
      analyte = "cumulative number of dead AU565 (HER2+) cells",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (AU565 HER2-positive human breast cancer cell line)",
    n_subjects = "One cell line; 25,000 cells plated per well of a 24-well plate, three biological replicate experiments, four image fields per well.",
    n_studies = 1L,
    disease_state = "Breast cancer cell line AU565 (HER2+) stably expressing the clover-HDHB cell-cycle reporter and nuclear mCherry",
    dose_range = "8-point dose response per drug (nM): lapatinib and palbociclib 0-500, doxorubicin 0-500, gemcitabine 0-100, paclitaxel 0-15 (deposited data/AU565_round1/concentrations.csv)",
    regions = "In vitro (Oregon Health and Science University)",
    notes = "AU565 cells imaged every 30 min for 96 h; at 48 h the medium and drug were replaced at the same concentration. Cell counts normalised to the mean of the first three images. Fitted by minimising the sum of squared errors between the model and the mean of three replicates for G1 and S-G2 cell numbers, all drugs and concentrations jointly with shared untreated rates (adaptive differential evolution, BlackBoxOptim.jl)."
  )

  ini({
    # Untreated progression rates through the four parts of G1 (alpha) and
    # S-G2 (beta), shared by every drug; untreated death rates are 0.
    k_progression_g1_part1 <- 1.99713
    label("Untreated progression rate through G1 part 1 (1/h)") # parameters()[91] = 1.99713
    k_progression_g1_part2 <- 0.10733
    label("Untreated progression rate through G1 part 2 (1/h)") # parameters()[92] = 0.10733
    k_progression_g1_part3 <- 1.99997
    label("Untreated progression rate through G1 part 3 (1/h)") # parameters()[93] = 1.99997
    k_progression_g1_part4 <- 0.988148
    label("Untreated progression rate through G1 part 4 (1/h)") # parameters()[94] = 0.988148
    k_progression_sg2_part1 <- 1.74038
    label("Untreated progression rate through S-G2 part 1 (1/h)") # parameters()[95] = 1.74038
    k_progression_sg2_part2 <- 1.99998
    label("Untreated progression rate through S-G2 part 2 (1/h)") # parameters()[96] = 1.99998
    k_progression_sg2_part3 <- 0.20115
    label("Untreated progression rate through S-G2 part 3 (1/h)") # parameters()[97] = 0.20115
    k_progression_sg2_part4 <- 1.84866
    label("Untreated progression rate through S-G2 part 4 (1/h)") # parameters()[98] = 1.84866

    # Lapatinib: parameters()[1:18]
    ec50_lapatinib <- 34.6303
    label("Lapatinib concentration giving half the maximal effect EC50 (nM)") # parameters()[1] = 34.6303
    hill_lapatinib <- 1.35959
    label("Lapatinib Hill steepness k (unitless)") # parameters()[2] = 1.35959
    k_progression_g1_part1_lapatinib <- 0.360926
    label("G1 part 1 progression rate at saturating lapatinib (1/h)") # parameters()[3] = 0.360926
    k_progression_g1_part2_lapatinib <- 0.020735
    label("G1 part 2 progression rate at saturating lapatinib (1/h)") # parameters()[4] = 0.020735
    k_progression_g1_part3_lapatinib <- 2.14239e-06
    label("G1 part 3 progression rate at saturating lapatinib (1/h)") # parameters()[5] = 2.14239e-06
    k_progression_g1_part4_lapatinib <- 0.00873742
    label("G1 part 4 progression rate at saturating lapatinib (1/h)") # parameters()[6] = 0.00873742
    k_progression_sg2_part1_lapatinib <- 0.291827
    label("S-G2 part 1 progression rate at saturating lapatinib (1/h)") # parameters()[7] = 0.291827
    k_progression_sg2_part2_lapatinib <- 6.23808e-06
    label("S-G2 part 2 progression rate at saturating lapatinib (1/h)") # parameters()[8] = 6.23808e-06
    k_progression_sg2_part3_lapatinib <- 0.263093
    label("S-G2 part 3 progression rate at saturating lapatinib (1/h)") # parameters()[9] = 0.263093
    k_progression_sg2_part4_lapatinib <- 1.86469
    label("S-G2 part 4 progression rate at saturating lapatinib (1/h)") # parameters()[10] = 1.86469
    gamma11_lapatinib <- 0.0638457
    label("G1 part 1 death rate at saturating lapatinib (1/h)") # parameters()[11] = 0.0638457
    gamma12_lapatinib <- 5.26201e-07
    label("G1 part 2 death rate at saturating lapatinib (1/h)") # parameters()[12] = 5.26201e-07
    gamma13_lapatinib <- 0.0357197
    label("G1 part 3 death rate at saturating lapatinib (1/h)") # parameters()[13] = 0.0357197
    gamma14_lapatinib <- 3.38634e-07
    label("G1 part 4 death rate at saturating lapatinib (1/h)") # parameters()[14] = 3.38634e-07
    gamma21_lapatinib <- 1.71977e-05
    label("S-G2 part 1 death rate at saturating lapatinib (1/h)") # parameters()[15] = 1.71977e-05
    gamma22_lapatinib <- 4.20002e-07
    label("S-G2 part 2 death rate at saturating lapatinib (1/h)") # parameters()[16] = 4.20002e-07
    gamma23_lapatinib <- 0.00385455
    label("S-G2 part 3 death rate at saturating lapatinib (1/h)") # parameters()[17] = 0.00385455
    gamma24_lapatinib <- 2.82233e-05
    label("S-G2 part 4 death rate at saturating lapatinib (1/h)") # parameters()[18] = 2.82233e-05

    # Doxorubicin: parameters()[19:36]
    ec50_doxorubicin <- 19.8599
    label("Doxorubicin concentration giving half the maximal effect EC50 (nM)") # parameters()[19] = 19.8599
    hill_doxorubicin <- 1.48917
    label("Doxorubicin Hill steepness k (unitless)") # parameters()[20] = 1.48917
    k_progression_g1_part1_doxorubicin <- 1.99969
    label("G1 part 1 progression rate at saturating doxorubicin (1/h)") # parameters()[21] = 1.99969
    k_progression_g1_part2_doxorubicin <- 0.179443
    label("G1 part 2 progression rate at saturating doxorubicin (1/h)") # parameters()[22] = 0.179443
    k_progression_g1_part3_doxorubicin <- 7.98855e-07
    label("G1 part 3 progression rate at saturating doxorubicin (1/h)") # parameters()[23] = 7.98855e-07
    k_progression_g1_part4_doxorubicin <- 0.00299272
    label("G1 part 4 progression rate at saturating doxorubicin (1/h)") # parameters()[24] = 0.00299272
    k_progression_sg2_part1_doxorubicin <- 1.75263
    label("S-G2 part 1 progression rate at saturating doxorubicin (1/h)") # parameters()[25] = 1.75263
    k_progression_sg2_part2_doxorubicin <- 1.99766
    label("S-G2 part 2 progression rate at saturating doxorubicin (1/h)") # parameters()[26] = 1.99766
    k_progression_sg2_part3_doxorubicin <- 0.114934
    label("S-G2 part 3 progression rate at saturating doxorubicin (1/h)") # parameters()[27] = 0.114934
    k_progression_sg2_part4_doxorubicin <- 1.87553
    label("S-G2 part 4 progression rate at saturating doxorubicin (1/h)") # parameters()[28] = 1.87553
    gamma11_doxorubicin <- 3.65302e-05
    label("G1 part 1 death rate at saturating doxorubicin (1/h)") # parameters()[29] = 3.65302e-05
    gamma12_doxorubicin <- 1.13364e-07
    label("G1 part 2 death rate at saturating doxorubicin (1/h)") # parameters()[30] = 1.13364e-07
    gamma13_doxorubicin <- 0.0543858
    label("G1 part 3 death rate at saturating doxorubicin (1/h)") # parameters()[31] = 0.0543858
    gamma14_doxorubicin <- 7.83016e-07
    label("G1 part 4 death rate at saturating doxorubicin (1/h)") # parameters()[32] = 7.83016e-07
    gamma21_doxorubicin <- 0.222225
    label("S-G2 part 1 death rate at saturating doxorubicin (1/h)") # parameters()[33] = 0.222225
    gamma22_doxorubicin <- 0.0277672
    label("S-G2 part 2 death rate at saturating doxorubicin (1/h)") # parameters()[34] = 0.0277672
    gamma23_doxorubicin <- 6.12458e-07
    label("S-G2 part 3 death rate at saturating doxorubicin (1/h)") # parameters()[35] = 6.12458e-07
    gamma24_doxorubicin <- 0.144828
    label("S-G2 part 4 death rate at saturating doxorubicin (1/h)") # parameters()[36] = 0.144828

    # Gemcitabine: parameters()[37:54]
    ec50_gemcitabine <- 5.17319
    label("Gemcitabine concentration giving half the maximal effect EC50 (nM)") # parameters()[37] = 5.17319
    hill_gemcitabine <- 1.8511
    label("Gemcitabine Hill steepness k (unitless)") # parameters()[38] = 1.8511
    k_progression_g1_part1_gemcitabine <- 2
    label("G1 part 1 progression rate at saturating gemcitabine (1/h)") # parameters()[39] = 2
    k_progression_g1_part2_gemcitabine <- 0.324095
    label("G1 part 2 progression rate at saturating gemcitabine (1/h)") # parameters()[40] = 0.324095
    k_progression_g1_part3_gemcitabine <- 0.503695
    label("G1 part 3 progression rate at saturating gemcitabine (1/h)") # parameters()[41] = 0.503695
    k_progression_g1_part4_gemcitabine <- 0.293661
    label("G1 part 4 progression rate at saturating gemcitabine (1/h)") # parameters()[42] = 0.293661
    k_progression_sg2_part1_gemcitabine <- 0.416597
    label("S-G2 part 1 progression rate at saturating gemcitabine (1/h)") # parameters()[43] = 0.416597
    k_progression_sg2_part2_gemcitabine <- 0.220342
    label("S-G2 part 2 progression rate at saturating gemcitabine (1/h)") # parameters()[44] = 0.220342
    k_progression_sg2_part3_gemcitabine <- 0.261569
    label("S-G2 part 3 progression rate at saturating gemcitabine (1/h)") # parameters()[45] = 0.261569
    k_progression_sg2_part4_gemcitabine <- 1.88773
    label("S-G2 part 4 progression rate at saturating gemcitabine (1/h)") # parameters()[46] = 1.88773
    gamma11_gemcitabine <- 3.2247e-06
    label("G1 part 1 death rate at saturating gemcitabine (1/h)") # parameters()[47] = 3.2247e-06
    gamma12_gemcitabine <- 1.82269e-07
    label("G1 part 2 death rate at saturating gemcitabine (1/h)") # parameters()[48] = 1.82269e-07
    gamma13_gemcitabine <- 1.2028e-06
    label("G1 part 3 death rate at saturating gemcitabine (1/h)") # parameters()[49] = 1.2028e-06
    gamma14_gemcitabine <- 1.09096e-07
    label("G1 part 4 death rate at saturating gemcitabine (1/h)") # parameters()[50] = 1.09096e-07
    gamma21_gemcitabine <- 8.27941e-08
    label("S-G2 part 1 death rate at saturating gemcitabine (1/h)") # parameters()[51] = 8.27941e-08
    gamma22_gemcitabine <- 0.0768722
    label("S-G2 part 2 death rate at saturating gemcitabine (1/h)") # parameters()[52] = 0.0768722
    gamma23_gemcitabine <- 2.0273e-07
    label("S-G2 part 3 death rate at saturating gemcitabine (1/h)") # parameters()[53] = 2.0273e-07
    gamma24_gemcitabine <- 2.94502e-06
    label("S-G2 part 4 death rate at saturating gemcitabine (1/h)") # parameters()[54] = 2.94502e-06

    # Paclitaxel: parameters()[55:72]
    ec50_paclitaxel <- 2.55094
    label("Paclitaxel concentration giving half the maximal effect EC50 (nM)") # parameters()[55] = 2.55094
    hill_paclitaxel <- 2.78168
    label("Paclitaxel Hill steepness k (unitless)") # parameters()[56] = 2.78168
    k_progression_g1_part1_paclitaxel <- 0.986578
    label("G1 part 1 progression rate at saturating paclitaxel (1/h)") # parameters()[57] = 0.986578
    k_progression_g1_part2_paclitaxel <- 0.0695119
    label("G1 part 2 progression rate at saturating paclitaxel (1/h)") # parameters()[58] = 0.0695119
    k_progression_g1_part3_paclitaxel <- 0.353046
    label("G1 part 3 progression rate at saturating paclitaxel (1/h)") # parameters()[59] = 0.353046
    k_progression_g1_part4_paclitaxel <- 0.0467065
    label("G1 part 4 progression rate at saturating paclitaxel (1/h)") # parameters()[60] = 0.0467065
    k_progression_sg2_part1_paclitaxel <- 0.220959
    label("S-G2 part 1 progression rate at saturating paclitaxel (1/h)") # parameters()[61] = 0.220959
    k_progression_sg2_part2_paclitaxel <- 1.99977
    label("S-G2 part 2 progression rate at saturating paclitaxel (1/h)") # parameters()[62] = 1.99977
    k_progression_sg2_part3_paclitaxel <- 0.318245
    label("S-G2 part 3 progression rate at saturating paclitaxel (1/h)") # parameters()[63] = 0.318245
    k_progression_sg2_part4_paclitaxel <- 0.0387224
    label("S-G2 part 4 progression rate at saturating paclitaxel (1/h)") # parameters()[64] = 0.0387224
    gamma11_paclitaxel <- 1.01961e-05
    label("G1 part 1 death rate at saturating paclitaxel (1/h)") # parameters()[65] = 1.01961e-05
    gamma12_paclitaxel <- 1.36537e-07
    label("G1 part 2 death rate at saturating paclitaxel (1/h)") # parameters()[66] = 1.36537e-07
    gamma13_paclitaxel <- 2.60407e-06
    label("G1 part 3 death rate at saturating paclitaxel (1/h)") # parameters()[67] = 2.60407e-06
    gamma14_paclitaxel <- 1.63094e-07
    label("G1 part 4 death rate at saturating paclitaxel (1/h)") # parameters()[68] = 1.63094e-07
    gamma21_paclitaxel <- 0.136062
    label("S-G2 part 1 death rate at saturating paclitaxel (1/h)") # parameters()[69] = 0.136062
    gamma22_paclitaxel <- 6.90303e-06
    label("S-G2 part 2 death rate at saturating paclitaxel (1/h)") # parameters()[70] = 6.90303e-06
    gamma23_paclitaxel <- 1.4639e-07
    label("S-G2 part 3 death rate at saturating paclitaxel (1/h)") # parameters()[71] = 1.4639e-07
    gamma24_paclitaxel <- 0.0362207
    label("S-G2 part 4 death rate at saturating paclitaxel (1/h)") # parameters()[72] = 0.0362207

    # Palbociclib: parameters()[73:90]
    ec50_palbociclib <- 35.9225
    label("Palbociclib concentration giving half the maximal effect EC50 (nM)") # parameters()[73] = 35.9225
    hill_palbociclib <- 1.10826
    label("Palbociclib Hill steepness k (unitless)") # parameters()[74] = 1.10826
    k_progression_g1_part1_palbociclib <- 1.99851
    label("G1 part 1 progression rate at saturating palbociclib (1/h)") # parameters()[75] = 1.99851
    k_progression_g1_part2_palbociclib <- 0.0419418
    label("G1 part 2 progression rate at saturating palbociclib (1/h)") # parameters()[76] = 0.0419418
    k_progression_g1_part3_palbociclib <- 0.769692
    label("G1 part 3 progression rate at saturating palbociclib (1/h)") # parameters()[77] = 0.769692
    k_progression_g1_part4_palbociclib <- 0.26942
    label("G1 part 4 progression rate at saturating palbociclib (1/h)") # parameters()[78] = 0.26942
    k_progression_sg2_part1_palbociclib <- 1.43254
    label("S-G2 part 1 progression rate at saturating palbociclib (1/h)") # parameters()[79] = 1.43254
    k_progression_sg2_part2_palbociclib <- 1.54905
    label("S-G2 part 2 progression rate at saturating palbociclib (1/h)") # parameters()[80] = 1.54905
    k_progression_sg2_part3_palbociclib <- 0.299407
    label("S-G2 part 3 progression rate at saturating palbociclib (1/h)") # parameters()[81] = 0.299407
    k_progression_sg2_part4_palbociclib <- 1.86994
    label("S-G2 part 4 progression rate at saturating palbociclib (1/h)") # parameters()[82] = 1.86994
    gamma11_palbociclib <- 2.81656e-05
    label("G1 part 1 death rate at saturating palbociclib (1/h)") # parameters()[83] = 2.81656e-05
    gamma12_palbociclib <- 5.32358e-07
    label("G1 part 2 death rate at saturating palbociclib (1/h)") # parameters()[84] = 5.32358e-07
    gamma13_palbociclib <- 1.687e-06
    label("G1 part 3 death rate at saturating palbociclib (1/h)") # parameters()[85] = 1.687e-06
    gamma14_palbociclib <- 1.45854e-06
    label("G1 part 4 death rate at saturating palbociclib (1/h)") # parameters()[86] = 1.45854e-06
    gamma21_palbociclib <- 2.97086e-05
    label("S-G2 part 1 death rate at saturating palbociclib (1/h)") # parameters()[87] = 2.97086e-05
    gamma22_palbociclib <- 0.0353744
    label("S-G2 part 2 death rate at saturating palbociclib (1/h)") # parameters()[88] = 0.0353744
    gamma23_palbociclib <- 0.0254184
    label("S-G2 part 3 death rate at saturating palbociclib (1/h)") # parameters()[89] = 0.0254184
    gamma24_palbociclib <- 2.32567e-05
    label("S-G2 part 4 death rate at saturating palbociclib (1/h)") # parameters()[90] = 2.32567e-05
  })
  model({
    # Hill fraction of the maximal effect for each drug (Methods Eq 6,
    # Hill(C) = Emin + (Emax - Emin) / (1 + (EC50/C)^k), written so that it is
    # 0 at C = 0).
    hf_lapatinib <- CONC_LAPATINIB_NM^hill_lapatinib / (ec50_lapatinib^hill_lapatinib + CONC_LAPATINIB_NM^hill_lapatinib)
    hf_doxorubicin <- CONC_DOXORUBICIN_NM^hill_doxorubicin / (ec50_doxorubicin^hill_doxorubicin + CONC_DOXORUBICIN_NM^hill_doxorubicin)
    hf_gemcitabine <- CONC_GEMCITABINE_NM^hill_gemcitabine / (ec50_gemcitabine^hill_gemcitabine + CONC_GEMCITABINE_NM^hill_gemcitabine)
    hf_paclitaxel <- CONC_PACLITAXEL_NM^hill_paclitaxel / (ec50_paclitaxel^hill_paclitaxel + CONC_PACLITAXEL_NM^hill_paclitaxel)
    hf_palbociclib <- CONC_PALBOCICLIB_NM^hill_palbociclib / (ec50_palbociclib^hill_palbociclib + CONC_PALBOCICLIB_NM^hill_palbociclib)

    # Progression rates: each drug moves a rate from its untreated value to
    # its saturating value; drugs combine by Bliss independence on the rate
    # fraction relative to untreated. Death rates are 0 untreated and add
    # across drugs.
    a1 <- k_progression_g1_part1 *
      (1 + (k_progression_g1_part1_lapatinib / k_progression_g1_part1 - 1) * hf_lapatinib) *
      (1 + (k_progression_g1_part1_doxorubicin / k_progression_g1_part1 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part1_gemcitabine / k_progression_g1_part1 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part1_paclitaxel / k_progression_g1_part1 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part1_palbociclib / k_progression_g1_part1 - 1) * hf_palbociclib)
    a2 <- k_progression_g1_part2 *
      (1 + (k_progression_g1_part2_lapatinib / k_progression_g1_part2 - 1) * hf_lapatinib) *
      (1 + (k_progression_g1_part2_doxorubicin / k_progression_g1_part2 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part2_gemcitabine / k_progression_g1_part2 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part2_paclitaxel / k_progression_g1_part2 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part2_palbociclib / k_progression_g1_part2 - 1) * hf_palbociclib)
    a3 <- k_progression_g1_part3 *
      (1 + (k_progression_g1_part3_lapatinib / k_progression_g1_part3 - 1) * hf_lapatinib) *
      (1 + (k_progression_g1_part3_doxorubicin / k_progression_g1_part3 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part3_gemcitabine / k_progression_g1_part3 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part3_paclitaxel / k_progression_g1_part3 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part3_palbociclib / k_progression_g1_part3 - 1) * hf_palbociclib)
    a4 <- k_progression_g1_part4 *
      (1 + (k_progression_g1_part4_lapatinib / k_progression_g1_part4 - 1) * hf_lapatinib) *
      (1 + (k_progression_g1_part4_doxorubicin / k_progression_g1_part4 - 1) * hf_doxorubicin) *
      (1 + (k_progression_g1_part4_gemcitabine / k_progression_g1_part4 - 1) * hf_gemcitabine) *
      (1 + (k_progression_g1_part4_paclitaxel / k_progression_g1_part4 - 1) * hf_paclitaxel) *
      (1 + (k_progression_g1_part4_palbociclib / k_progression_g1_part4 - 1) * hf_palbociclib)
    b1 <- k_progression_sg2_part1 *
      (1 + (k_progression_sg2_part1_lapatinib / k_progression_sg2_part1 - 1) * hf_lapatinib) *
      (1 + (k_progression_sg2_part1_doxorubicin / k_progression_sg2_part1 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part1_gemcitabine / k_progression_sg2_part1 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part1_paclitaxel / k_progression_sg2_part1 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part1_palbociclib / k_progression_sg2_part1 - 1) * hf_palbociclib)
    b2 <- k_progression_sg2_part2 *
      (1 + (k_progression_sg2_part2_lapatinib / k_progression_sg2_part2 - 1) * hf_lapatinib) *
      (1 + (k_progression_sg2_part2_doxorubicin / k_progression_sg2_part2 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part2_gemcitabine / k_progression_sg2_part2 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part2_paclitaxel / k_progression_sg2_part2 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part2_palbociclib / k_progression_sg2_part2 - 1) * hf_palbociclib)
    b3 <- k_progression_sg2_part3 *
      (1 + (k_progression_sg2_part3_lapatinib / k_progression_sg2_part3 - 1) * hf_lapatinib) *
      (1 + (k_progression_sg2_part3_doxorubicin / k_progression_sg2_part3 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part3_gemcitabine / k_progression_sg2_part3 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part3_paclitaxel / k_progression_sg2_part3 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part3_palbociclib / k_progression_sg2_part3 - 1) * hf_palbociclib)
    b4 <- k_progression_sg2_part4 *
      (1 + (k_progression_sg2_part4_lapatinib / k_progression_sg2_part4 - 1) * hf_lapatinib) *
      (1 + (k_progression_sg2_part4_doxorubicin / k_progression_sg2_part4 - 1) * hf_doxorubicin) *
      (1 + (k_progression_sg2_part4_gemcitabine / k_progression_sg2_part4 - 1) * hf_gemcitabine) *
      (1 + (k_progression_sg2_part4_paclitaxel / k_progression_sg2_part4 - 1) * hf_paclitaxel) *
      (1 + (k_progression_sg2_part4_palbociclib / k_progression_sg2_part4 - 1) * hf_palbociclib)
    d11 <- gamma11_lapatinib * hf_lapatinib +
      gamma11_doxorubicin * hf_doxorubicin +
      gamma11_gemcitabine * hf_gemcitabine +
      gamma11_paclitaxel * hf_paclitaxel +
      gamma11_palbociclib * hf_palbociclib
    d12 <- gamma12_lapatinib * hf_lapatinib +
      gamma12_doxorubicin * hf_doxorubicin +
      gamma12_gemcitabine * hf_gemcitabine +
      gamma12_paclitaxel * hf_paclitaxel +
      gamma12_palbociclib * hf_palbociclib
    d13 <- gamma13_lapatinib * hf_lapatinib +
      gamma13_doxorubicin * hf_doxorubicin +
      gamma13_gemcitabine * hf_gemcitabine +
      gamma13_paclitaxel * hf_paclitaxel +
      gamma13_palbociclib * hf_palbociclib
    d14 <- gamma14_lapatinib * hf_lapatinib +
      gamma14_doxorubicin * hf_doxorubicin +
      gamma14_gemcitabine * hf_gemcitabine +
      gamma14_paclitaxel * hf_paclitaxel +
      gamma14_palbociclib * hf_palbociclib
    d21 <- gamma21_lapatinib * hf_lapatinib +
      gamma21_doxorubicin * hf_doxorubicin +
      gamma21_gemcitabine * hf_gemcitabine +
      gamma21_paclitaxel * hf_paclitaxel +
      gamma21_palbociclib * hf_palbociclib
    d22 <- gamma22_lapatinib * hf_lapatinib +
      gamma22_doxorubicin * hf_doxorubicin +
      gamma22_gemcitabine * hf_gemcitabine +
      gamma22_paclitaxel * hf_paclitaxel +
      gamma22_palbociclib * hf_palbociclib
    d23 <- gamma23_lapatinib * hf_lapatinib +
      gamma23_doxorubicin * hf_doxorubicin +
      gamma23_gemcitabine * hf_gemcitabine +
      gamma23_paclitaxel * hf_paclitaxel +
      gamma23_palbociclib * hf_palbociclib
    d24 <- gamma24_lapatinib * hf_lapatinib +
      gamma24_doxorubicin * hf_doxorubicin +
      gamma24_gemcitabine * hf_gemcitabine +
      gamma24_paclitaxel * hf_paclitaxel +
      gamma24_palbociclib * hf_palbociclib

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
