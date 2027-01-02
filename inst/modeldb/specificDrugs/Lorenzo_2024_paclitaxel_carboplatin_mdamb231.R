Lorenzo_2024_paclitaxel_carboplatin_mdamb231 <- function() {
  description <- paste(
    "In vitro (MDA-MB-231 (claudin-low, mesenchymal-like) human triple-negative breast cancer cell line). QSP.",
    "Lorenzo 2024 normalised two-drug MuSyC pharmacodynamic model of the net",
    "tumour-cell proliferation (drug-induced-proliferation, DIP) rate under",
    "paclitaxel (drug 1) plus carboplatin (drug 2), supplied as static",
    "CONC_<DRUG>_NM medium-concentration covariates. The rate rho(d1, d2) follows the",
    "MuSyC multi-dimensional synergy formalism (Eqs 8-13): half-maximal effective",
    "concentrations ec50, Hill coefficients hill, normalised single-drug maximal",
    "effects musyc_emax1/musyc_emax2, synergistic potencies musyc_alpha1/musyc_alpha2",
    "and synergistic efficacy musyc_beta. Drives exponential cell growth over the 120 h",
    "assay (one tumour state, starting from 1 relative cell). This in vitro layer set",
    "the parameter ranges for the paper's organ-scale 3D reaction-diffusion sensitivity",
    "analysis, which is not reproduced here (see the vignette Errata).",
    "Deterministic least-squares MuSyC fit (no IIV, no residual error). Time in hours."
  )
  reference <- paste(
    "Lorenzo G, Jarrett AM, Meyer CT, DiCarlo JC, Virostko J, Quaranta V, Tyson DR,",
    "Yankeelov TE. (2024). A global sensitivity analysis of a mechanistic model of",
    "neoadjuvant chemotherapy for triple negative breast cancer constrained by in vitro",
    "and in vivo imaging data. Eng Comput 40:1469-1499. doi:10.1007/s00366-023-01873-0.",
    "In vitro MuSyC pharmacodynamic parameters from Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column;",
    "MuSyC equation from Section 2.3.3.2, Eqs (6)-(13)."
  )
  vignette <- "Lorenzo_2024_tnbc_musyc"

  units <- list(
    time = "h",
    dosing = "n/a (drug exposure is the static medium concentration, supplied as CONC_<DRUG>_NM covariates; the model has no dosing compartment)",
    concentration = "nM for the CONC_<DRUG>_NM covariates; the tumor state is cell number relative to the starting number (1 at time 0)"
  )

  covariateData <- list(
    CONC_PACLITAXEL_NM = list(
      description = "Static paclitaxel concentration in the culture medium, drug 1 of the combination.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 120 h assay; 0 for a drug-free well. Enters the MuSyC rate as the normalised concentration dhat1 = CONC/ec50_paclitaxel (Eq 6).",
      source_name = "paclitaxel"
    ),
    CONC_CARBOPLATIN_NM = list(
      description = "Static carboplatin concentration in the culture medium, drug 2 of the combination.",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-invariant over the 120 h assay; 0 for a drug-free well. Enters the MuSyC rate as the normalised concentration dhat2 = CONC/ec50_carboplatin (Eq 6).",
      source_name = "carboplatin"
    )
  )

  paper_specific_parameters <- c(
    "musyc_rho0",
    "musyc_emax1",
    "musyc_emax2",
    "musyc_alpha1",
    "musyc_alpha2",
    "musyc_beta"
  )

  compartmentData <- list(
    tumor = list(
      analyte = "MDA-MB-231 tumour-cell number relative to the starting number",
      units = "cells relative to the starting cell number",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (MDA-MB-231 (claudin-low, mesenchymal-like) human triple-negative breast cancer cell line)",
    n_subjects = "One cell line; ~400 cells plated per well of a 384-well plate, high-throughput time-resolved automated fluorescence microscopy.",
    n_studies = 1L,
    disease_state = "Triple-negative breast cancer cell line MDA-MB-231 (claudin-low, mesenchymal-like)",
    dose_range = "Varying paclitaxel + carboplatin concentrations delivered in combination (dose-response grid), Supplementary Table S2",
    regions = "In vitro (Vanderbilt University)",
    notes = "Viable cell count tracked over 120 h with a media refresh at 72 h; drug-induced-proliferation (DIP) rates extracted and fitted with the MuSyC multi-dimensional synergy formalism. The paper reports the average value and 95% CI of each MuSyC parameter; the model uses the average values. These in vitro estimates bounded the Table 1 parameter ranges for the paper's organ-scale 3D sensitivity analysis."
  )

  ini({
    musyc_rho0 <- 0.0302
    label("MuSyC baseline (drug-free) net tumour-cell proliferation rate rho0 (1/h)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, rho0 = 0.0302 1/h
    musyc_emax1 <- -0.04
    label("MuSyC normalised maximal effect of paclitaxel drug 1, Ehat1 = E1 divided by rho0 (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, Ehat1 = -0.04
    musyc_emax2 <- 0.35
    label("MuSyC normalised maximal effect of carboplatin drug 2, Ehat2 = E2 divided by rho0 (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, Ehat2 = 0.35
    ec50_paclitaxel <- 1.78
    label("paclitaxel half-maximal effective concentration C1 (nM)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, C1 = 1.78e-9 M = 1.78 nM
    ec50_carboplatin <- 566
    label("carboplatin half-maximal effective concentration C2 (nM)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, C2 = 5.66e-7 M = 566 nM
    hill_paclitaxel <- 2.4
    label("paclitaxel Hill coefficient h1 (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, h1 = 2.4
    hill_carboplatin <- 0.48
    label("carboplatin Hill coefficient h2 (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, h2 = 0.48
    musyc_alpha1 <- 10000
    label("MuSyC synergistic potency of paclitaxel on carboplatin alpha1 (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, alpha1 = 10000
    musyc_alpha2 <- 0.00093
    label("MuSyC synergistic potency of carboplatin on paclitaxel alpha2 (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, alpha2 = 0.00093
    musyc_beta <- 0.0586
    label("MuSyC synergistic efficacy beta (unitless)") # Supplementary Table S2 (paclitaxel + carboplatin), MDA-MB-231 column, beta = 0.0586
  })
  model({
    # Normalised drug concentrations (Eq 6): dhat_i = d_i / C_i, unitless.
    dhat1 <- CONC_PACLITAXEL_NM / ec50_paclitaxel
    dhat2 <- CONC_CARBOPLATIN_NM / ec50_carboplatin
    # Normalised combined maximal effect (Eq 13).
    emax3 <- (1 + musyc_beta) * min(musyc_emax1, musyc_emax2) - musyc_beta
    # MuSyC denominator-grouping functions (Eqs 9-12). ec50 = C_i (nM),
    # hill = h_i, musyc_alpha = alpha_i.
    g0 <- ec50_paclitaxel^hill_paclitaxel + ec50_carboplatin^hill_carboplatin +
      (ec50_paclitaxel * musyc_alpha2 * dhat1)^hill_paclitaxel +
      (ec50_carboplatin * musyc_alpha1 * dhat2)^hill_carboplatin
    g1 <- ec50_paclitaxel^hill_paclitaxel + ec50_carboplatin^hill_carboplatin +
      (ec50_paclitaxel * musyc_alpha2 * dhat1)^hill_paclitaxel +
      musyc_alpha2^hill_paclitaxel * (ec50_carboplatin * dhat2)^hill_carboplatin
    g2 <- ec50_paclitaxel^hill_paclitaxel + ec50_carboplatin^hill_carboplatin +
      musyc_alpha1^hill_carboplatin * (ec50_paclitaxel * dhat1)^hill_paclitaxel +
      (ec50_carboplatin * musyc_alpha1 * dhat2)^hill_carboplatin
    g3 <- (ec50_paclitaxel * musyc_alpha2)^hill_paclitaxel +
      (ec50_carboplatin * musyc_alpha1)^hill_carboplatin +
      musyc_alpha1^hill_carboplatin * (ec50_paclitaxel * musyc_alpha2 * dhat1)^hill_paclitaxel +
      musyc_alpha2^hill_paclitaxel * (ec50_carboplatin * musyc_alpha1 * dhat2)^hill_carboplatin
    # Net tumour-cell proliferation rate (Eq 8), 1/h.
    rho <- musyc_rho0 *
      (g0 + g1 * dhat1^hill_paclitaxel * musyc_emax1 +
        g2 * dhat2^hill_carboplatin * musyc_emax2 +
        g3 * dhat1^hill_paclitaxel * dhat2^hill_carboplatin * emax3) /
      (g0 + g1 * dhat1^hill_paclitaxel +
        g2 * dhat2^hill_carboplatin +
        g3 * dhat1^hill_paclitaxel * dhat2^hill_carboplatin)
    # Exponential in-vitro cell growth: the reduced Eq (1) with no spatial
    # diffusion and a sub-confluent (logistic ~ 1) culture, so the net rate is
    # the DIP rate rho.
    d/dt(tumor) <- rho * tumor
    tumor(0) <- 1
  })
}
