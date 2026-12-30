Krupinsky_2025_Mtb_lymphnode_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (nonhuman primate, Cynomolgus macaque). Krupinsky 2025",
    "multi-scale quantitative systems pharmacology model of Mycobacterium",
    "tuberculosis (Mtb) infection within lung-draining lymph nodes (LNs). The",
    "model couples a single well-mixed blood compartment (16 T cell states) to",
    "five independent lymph nodes (15 states each: naive, precursor, effector,",
    "central-memory and effector-memory CD4+ and CD8+ T cells, both",
    "Mtb-specific and non-specific), with an embedded LN-granuloma sub-model",
    "(7 states: resting, infected and activated macrophages, intracellular and",
    "extracellular Mtb, and granuloma-involved CD4+ and CD8+ T cells)",
    "instantiated in two of the five LNs. 151 ODE states and 395 parameters.",
    "Antigen-presenting cells enter each LN as an external forcing function",
    "APC(t)/5 (the covariate column 'apc'), taken from the authors' HostSim",
    "whole-host model; Mtb is seeded (one infected macrophage and one",
    "intracellular bacterium) into LN1 and LN2 at day 20. Deterministic: the",
    "authors generated a virtual host population by Latin hypercube sampling of",
    "the parameter ranges in S2 Appendix, so no etas and no residual error are",
    "encoded. Equations and parameters translated from the authors' SBML",
    "deposit (LN_Blood_coupled_ODEs_SBML.xml); the six nonlinear granuloma",
    "bacterial fluxes per LN (intracellular replication, macrophage bursting",
    "and T cell-driven apoptosis) were zero-stubbed by the MOCCASIN SBML",
    "exporter and were reconstructed from S1 Appendix section 3 with the Hill",
    "exponent Power = 2, verified term-by-term against the SBML's intact",
    "infection and natural-death terms. See the vignette Errata.",
    sep = " "
  )
  reference <- paste(
    "Krupinsky KC, Michael CT, Nanda P, Mattila J, Kirschner D (2025).",
    "Distinguishing multiple roles of T cell and macrophage involvement in",
    "determining lymph node fates during Mycobacterium tuberculosis infection.",
    "PLoS Comput Biol 21(5):e1013033. doi:10.1371/journal.pcbi.1013033.",
    "PMCID: PMC12084042. Model equations from S1 Appendix; parameter ranges",
    "from S2 Appendix; equations, default parameter values and initial",
    "conditions translated from the authors' SBML and CSV deposit at",
    "http://malthus.micro.med.umich.edu/lab/lymphSim/ (LN_Blood_coupled_ODEs_SBML.xml,",
    "paramRanges.csv, latentApcVector.csv).",
    sep = " "
  )
  vignette <- "Krupinsky_2025_Mtb_lymphnode_qsp"

  units <- list(
    time = "day",
    dosing = paste(
      "none in the PK sense; Mtb is seeded as a unit dose (1 cell) into the",
      "Ln1MI, Ln1BI, Ln2MI and Ln2BI states at day 20, and antigen-presenting",
      "cells enter via the external forcing covariate 'apc' (APC(t)/5 per LN)",
      sep = " "
    ),
    concentration = paste(
      "blood T cell states in cells/uL; all lymph node and granuloma states in",
      "absolute cell counts; bacteria in CFU (cell counts)",
      sep = " "
    )
  )

  # APC(t) is the whole-host antigen-presenting-cell trajectory from the
  # authors' HostSim model (S1 Appendix: APC is not an ODE state). It enters
  # every LN as apc/5 and is supplied as a time-varying covariate column.
  covariateData <- list(
    apc = list(
      description = paste(
        "Total lung-sourced antigen-presenting cell count over time from the",
        "HostSim whole-host model (latentApcVector.csv / activeApcVector.csv in",
        "the deposit); divided evenly among the five LNs as APC(t)/5",
        sep = " "
      ),
      source_name = "APC",
      units = "cells",
      type = "continuous",
      default_value = 1000
    )
  )

  # Mtb is seeded (one infected macrophage and one intracellular bacterium) into
  # the two involved LNs at day 20-21; these are the dose target states.
  dosing <- c("Ln1MI", "Ln1BI", "Ln2MI", "Ln2BI")

  population <- list(
    species = "nonhuman primate (Cynomolgus macaque)",
    disease_state = "Mycobacterium tuberculosis infection (latent or active pulmonary), with lung-draining lymph node granulomas",
    n_subjects = 1000,
    notes = paste(
      "Calibrated to Cynomolgus macaque LN data (Flynn lab, ref 13) using",
      "CaliPro Latin hypercube sampling; each virtual host carries five",
      "independently parameterised LNs, two of which are seeded with Mtb. The",
      "deposit ships per-host parameter and initial-condition matrices for six",
      "scenarios (involved/uninvolved/uninfected x active/latent); this model",
      "file carries the SBML default (uninfected-equilibrium) parameterisation.",
      sep = " "
    )
  )

  paper_specific_compartments <- c(
    "BlN4C",
    "BlE4C",
    "BlCM4C",
    "BlEM4C",
    "BlN8C",
    "BlE8C",
    "BlCM8C",
    "BlEM8C",
    "BlN4NC",
    "BlE4NC",
    "BlCM4NC",
    "BlEM4NC",
    "BlN8NC",
    "BlE8NC",
    "BlCM8NC",
    "BlEM8NC",
    "Ln1N4C",
    "Ln1P4C",
    "Ln1E4C",
    "Ln1G4C",
    "Ln1CM4C",
    "Ln1EM4C",
    "Ln1N8C",
    "Ln1P8C",
    "Ln1E8C",
    "Ln1G8C",
    "Ln1CM8C",
    "Ln1EM8C",
    "Ln1N4NC",
    "Ln1CM4NC",
    "Ln1N8NC",
    "Ln1CM8NC",
    "Ln1MR",
    "Ln1MI",
    "Ln1MA",
    "Ln1BI",
    "Ln1BE",
    "Ln2N4C",
    "Ln2P4C",
    "Ln2E4C",
    "Ln2G4C",
    "Ln2CM4C",
    "Ln2EM4C",
    "Ln2N8C",
    "Ln2P8C",
    "Ln2E8C",
    "Ln2G8C",
    "Ln2CM8C",
    "Ln2EM8C",
    "Ln2N4NC",
    "Ln2CM4NC",
    "Ln2N8NC",
    "Ln2CM8NC",
    "Ln2MR",
    "Ln2MI",
    "Ln2MA",
    "Ln2BI",
    "Ln2BE",
    "Ln3N4C",
    "Ln3P4C",
    "Ln3E4C",
    "Ln3G4C",
    "Ln3CM4C",
    "Ln3EM4C",
    "Ln3N8C",
    "Ln3P8C",
    "Ln3E8C",
    "Ln3G8C",
    "Ln3CM8C",
    "Ln3EM8C",
    "Ln3N4NC",
    "Ln3CM4NC",
    "Ln3N8NC",
    "Ln3CM8NC",
    "Ln3MR",
    "Ln3MI",
    "Ln3MA",
    "Ln3BI",
    "Ln3BE",
    "Ln4N4C",
    "Ln4P4C",
    "Ln4E4C",
    "Ln4G4C",
    "Ln4CM4C",
    "Ln4EM4C",
    "Ln4N8C",
    "Ln4P8C",
    "Ln4E8C",
    "Ln4G8C",
    "Ln4CM8C",
    "Ln4EM8C",
    "Ln4N4NC",
    "Ln4CM4NC",
    "Ln4N8NC",
    "Ln4CM8NC",
    "Ln4MR",
    "Ln4MI",
    "Ln4MA",
    "Ln4BI",
    "Ln4BE",
    "Ln5N4C",
    "Ln5P4C",
    "Ln5E4C",
    "Ln5G4C",
    "Ln5CM4C",
    "Ln5EM4C",
    "Ln5N8C",
    "Ln5P8C",
    "Ln5E8C",
    "Ln5G8C",
    "Ln5CM8C",
    "Ln5EM8C",
    "Ln5N4NC",
    "Ln5CM4NC",
    "Ln5N8NC",
    "Ln5CM8NC",
    "Ln5MR",
    "Ln5MI",
    "Ln5MA",
    "Ln5BI",
    "Ln5BE",
    "Ln1E4Efflux",
    "Ln2E4Efflux",
    "Ln3E4Efflux",
    "Ln4E4Efflux",
    "Ln5E4Efflux",
    "Ln1E8Efflux",
    "Ln2E8Efflux",
    "Ln3E8Efflux",
    "Ln4E8Efflux",
    "Ln5E8Efflux",
    "Ln1E4DiffIn",
    "Ln2E4DiffIn",
    "Ln3E4DiffIn",
    "Ln4E4DiffIn",
    "Ln5E4DiffIn",
    "Ln1E8DiffIn",
    "Ln2E8DiffIn",
    "Ln3E8DiffIn",
    "Ln4E8DiffIn",
    "Ln5E8DiffIn",
    "Ln1E4DiffOut",
    "Ln2E4DiffOut",
    "Ln3E4DiffOut",
    "Ln4E4DiffOut",
    "Ln5E4DiffOut",
    "Ln1E8DiffOut",
    "Ln2E8DiffOut",
    "Ln3E8DiffOut",
    "Ln4E8DiffOut",
    "Ln5E8DiffOut"
  )
  paper_specific_parameters <- c(
    "Blood_Semnc4",
    "Blood_Semnc8",
    "Blood_Senc4",
    "Blood_Senc8",
    "Blood_Sn4",
    "Blood_Sn8",
    "Blood_lambda",
    "Blood_mu1",
    "Blood_mu2",
    "Blood_mu3",
    "Blood_mu4",
    "Blood_mu8",
    "Blood_mu9",
    "Blood_xiE4C",
    "Blood_xiE8C",
    "Blood_xiEM4C",
    "Blood_xiEM8C",
    "LN1_hs1",
    "LN1_hs10",
    "LN1_hs11",
    "LN1_hs13",
    "LN1_hs14",
    "LN1_hs16",
    "LN1_hs17",
    "LN1_hs4",
    "LN1_hs5",
    "LN1_hs6",
    "LN1_hs8",
    "LN1_k1",
    "LN1_k10",
    "LN1_k11",
    "LN1_k12",
    "LN1_k13",
    "LN1_k14",
    "LN1_k15",
    "LN1_k16",
    "LN1_k17",
    "LN1_k19",
    "LN1_k2",
    "LN1_k3",
    "LN1_k4",
    "LN1_k5",
    "LN1_k6",
    "LN1_k7",
    "LN1_k8",
    "LN1_k9",
    "LN1_mu6",
    "LN1_mu7",
    "LN1_rho1",
    "LN1_rho2",
    "LN1_rho3",
    "LN2_hs1",
    "LN2_hs10",
    "LN2_hs11",
    "LN2_hs13",
    "LN2_hs14",
    "LN2_hs16",
    "LN2_hs17",
    "LN2_hs4",
    "LN2_hs5",
    "LN2_hs6",
    "LN2_hs8",
    "LN2_k1",
    "LN2_k10",
    "LN2_k11",
    "LN2_k12",
    "LN2_k13",
    "LN2_k14",
    "LN2_k15",
    "LN2_k16",
    "LN2_k17",
    "LN2_k19",
    "LN2_k2",
    "LN2_k3",
    "LN2_k4",
    "LN2_k5",
    "LN2_k6",
    "LN2_k7",
    "LN2_k8",
    "LN2_k9",
    "LN2_mu6",
    "LN2_mu7",
    "LN2_rho1",
    "LN2_rho2",
    "LN2_rho3",
    "LN3_hs1",
    "LN3_hs10",
    "LN3_hs11",
    "LN3_hs13",
    "LN3_hs14",
    "LN3_hs16",
    "LN3_hs17",
    "LN3_hs4",
    "LN3_hs5",
    "LN3_hs6",
    "LN3_hs8",
    "LN3_k1",
    "LN3_k10",
    "LN3_k11",
    "LN3_k12",
    "LN3_k13",
    "LN3_k14",
    "LN3_k15",
    "LN3_k16",
    "LN3_k17",
    "LN3_k19",
    "LN3_k2",
    "LN3_k3",
    "LN3_k4",
    "LN3_k5",
    "LN3_k6",
    "LN3_k7",
    "LN3_k8",
    "LN3_k9",
    "LN3_mu6",
    "LN3_mu7",
    "LN3_rho1",
    "LN3_rho2",
    "LN3_rho3",
    "LN4_hs1",
    "LN4_hs10",
    "LN4_hs11",
    "LN4_hs13",
    "LN4_hs14",
    "LN4_hs16",
    "LN4_hs17",
    "LN4_hs4",
    "LN4_hs5",
    "LN4_hs6",
    "LN4_hs8",
    "LN4_k1",
    "LN4_k10",
    "LN4_k11",
    "LN4_k12",
    "LN4_k13",
    "LN4_k14",
    "LN4_k15",
    "LN4_k16",
    "LN4_k17",
    "LN4_k19",
    "LN4_k2",
    "LN4_k3",
    "LN4_k4",
    "LN4_k5",
    "LN4_k6",
    "LN4_k7",
    "LN4_k8",
    "LN4_k9",
    "LN4_mu6",
    "LN4_mu7",
    "LN4_rho1",
    "LN4_rho2",
    "LN4_rho3",
    "LN5_hs1",
    "LN5_hs10",
    "LN5_hs11",
    "LN5_hs13",
    "LN5_hs14",
    "LN5_hs16",
    "LN5_hs17",
    "LN5_hs4",
    "LN5_hs5",
    "LN5_hs6",
    "LN5_hs8",
    "LN5_k1",
    "LN5_k10",
    "LN5_k11",
    "LN5_k12",
    "LN5_k13",
    "LN5_k14",
    "LN5_k15",
    "LN5_k16",
    "LN5_k17",
    "LN5_k19",
    "LN5_k2",
    "LN5_k3",
    "LN5_k4",
    "LN5_k5",
    "LN5_k6",
    "LN5_k7",
    "LN5_k8",
    "LN5_k9",
    "LN5_mu6",
    "LN5_mu7",
    "LN5_rho1",
    "LN5_rho2",
    "LN5_rho3",
    "LNBlood_Wp4",
    "LNBlood_alfa",
    "LNBlood_xi1",
    "LNBlood_xi10",
    "LNBlood_xi11",
    "LNBlood_xi12",
    "LNBlood_xi2",
    "LNBlood_xi3",
    "LNBlood_xi4",
    "LNBlood_xi5",
    "LNBlood_xi6",
    "LNBlood_xi7",
    "LNBlood_xi8",
    "LNBlood_xi9",
    "Ln1_hs6",
    "Ln2_hs6",
    "Ln3_hs6",
    "Ln4_hs6",
    "Ln5_hs6",
    "LymphGran1_xi3",
    "LymphGran1_xi9",
    "LymphGran2_xi9",
    "LymphGran3_xi3",
    "LymphGran3_xi9",
    "LymphGran4_xi3",
    "LymphGran4_xi9",
    "LymphGran5_xi3",
    "LymphGran5_xi9",
    "lymphGran1_Power",
    "lymphGran1_alpha19",
    "lymphGran1_alpha20",
    "lymphGran1_alpha4a",
    "lymphGran1_c52",
    "lymphGran1_c8",
    "lymphGran1_c9",
    "lymphGran1_cLnE4C",
    "lymphGran1_frac",
    "lymphGran1_hs4",
    "lymphGran1_k15",
    "lymphGran1_k17",
    "lymphGran1_k18",
    "lymphGran1_k2",
    "lymphGran1_k3",
    "lymphGran1_k52",
    "lymphGran1_muBE",
    "lymphGran1_muBI",
    "lymphGran1_muMA",
    "lymphGran1_muMI",
    "lymphGran1_muMR",
    "lymphGran1_n1",
    "lymphGran1_n2",
    "lymphGran1_n3",
    "lymphGran1_nfracc",
    "lymphGran1_w1",
    "lymphGran1_w2",
    "lymphGran2_Power",
    "lymphGran2_alpha19",
    "lymphGran2_alpha20",
    "lymphGran2_alpha4a",
    "lymphGran2_c52",
    "lymphGran2_c8",
    "lymphGran2_c9",
    "lymphGran2_cLnE4C",
    "lymphGran2_frac",
    "lymphGran2_hs4",
    "lymphGran2_k15",
    "lymphGran2_k17",
    "lymphGran2_k18",
    "lymphGran2_k2",
    "lymphGran2_k3",
    "lymphGran2_k52",
    "lymphGran2_muBE",
    "lymphGran2_muBI",
    "lymphGran2_muMA",
    "lymphGran2_muMI",
    "lymphGran2_muMR",
    "lymphGran2_n1",
    "lymphGran2_n2",
    "lymphGran2_n3",
    "lymphGran2_nfracc",
    "lymphGran2_w1",
    "lymphGran2_w2",
    "lymphGran3_Power",
    "lymphGran3_alpha19",
    "lymphGran3_alpha20",
    "lymphGran3_alpha4a",
    "lymphGran3_c52",
    "lymphGran3_c8",
    "lymphGran3_c9",
    "lymphGran3_cLnE4C",
    "lymphGran3_frac",
    "lymphGran3_hs4",
    "lymphGran3_k15",
    "lymphGran3_k17",
    "lymphGran3_k18",
    "lymphGran3_k2",
    "lymphGran3_k3",
    "lymphGran3_k52",
    "lymphGran3_muBE",
    "lymphGran3_muBI",
    "lymphGran3_muMA",
    "lymphGran3_muMI",
    "lymphGran3_muMR",
    "lymphGran3_n1",
    "lymphGran3_n2",
    "lymphGran3_n3",
    "lymphGran3_nfracc",
    "lymphGran3_w1",
    "lymphGran3_w2",
    "lymphGran4_Power",
    "lymphGran4_alpha19",
    "lymphGran4_alpha20",
    "lymphGran4_alpha4a",
    "lymphGran4_c52",
    "lymphGran4_c8",
    "lymphGran4_c9",
    "lymphGran4_cLnE4C",
    "lymphGran4_frac",
    "lymphGran4_hs4",
    "lymphGran4_k15",
    "lymphGran4_k17",
    "lymphGran4_k18",
    "lymphGran4_k2",
    "lymphGran4_k3",
    "lymphGran4_k52",
    "lymphGran4_muBE",
    "lymphGran4_muBI",
    "lymphGran4_muMA",
    "lymphGran4_muMI",
    "lymphGran4_muMR",
    "lymphGran4_n1",
    "lymphGran4_n2",
    "lymphGran4_n3",
    "lymphGran4_nfracc",
    "lymphGran4_w1",
    "lymphGran4_w2",
    "lymphGran5_Power",
    "lymphGran5_alpha19",
    "lymphGran5_alpha20",
    "lymphGran5_alpha4a",
    "lymphGran5_c52",
    "lymphGran5_c8",
    "lymphGran5_c9",
    "lymphGran5_cLnE4C",
    "lymphGran5_frac",
    "lymphGran5_hs4",
    "lymphGran5_k15",
    "lymphGran5_k17",
    "lymphGran5_k18",
    "lymphGran5_k2",
    "lymphGran5_k3",
    "lymphGran5_k52",
    "lymphGran5_muBE",
    "lymphGran5_muBI",
    "lymphGran5_muMA",
    "lymphGran5_muMI",
    "lymphGran5_muMR",
    "lymphGran5_n1",
    "lymphGran5_n2",
    "lymphGran5_n3",
    "lymphGran5_nfracc",
    "lymphGran5_w1",
    "lymphGran5_w2"
  )
  compartmentData <- list(
    BlN4C = list(
      analyte = "Blood concentration of Mtb-specific CD4+ naive T cells [S1 Appendix Blood state BlN4C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlE4C = list(
      analyte = "Blood concentration of Mtb-specific CD4+ effector T cells [S1 Appendix Blood state BlE4C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlCM4C = list(
      analyte = "Blood concentration of Mtb-specific CD4+ central memory T cells [S1 Appendix Blood state BlCM4C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlEM4C = list(
      analyte = "Blood concentration of Mtb-specific CD4+ effector memory T cells [S1 Appendix Blood state BlEM4C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlN8C = list(
      analyte = "Blood concentration of Mtb-specific CD8+ naive T cells [S1 Appendix Blood state BlN8C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlE8C = list(
      analyte = "Blood concentration of Mtb-specific CD8+ effector T cells [S1 Appendix Blood state BlE8C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlCM8C = list(
      analyte = "Blood concentration of Mtb-specific CD8+ central memory T cells [S1 Appendix Blood state BlCM8C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlEM8C = list(
      analyte = "Blood concentration of Mtb-specific CD8+ effector memory T cells [S1 Appendix Blood state BlEM8C]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlN4NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD4+ naive T cells [S1 Appendix Blood state BlN4NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlE4NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD4+ effector T cells [S1 Appendix Blood state BlE4NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlCM4NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD4+ central memory T cells [S1 Appendix Blood state BlCM4NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlEM4NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD4+ effector memory T cells [S1 Appendix Blood state BlEM4NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlN8NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD8+ naive T cells [S1 Appendix Blood state BlN8NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlE8NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD8+ effector T cells [S1 Appendix Blood state BlE8NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlCM8NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD8+ central memory T cells [S1 Appendix Blood state BlCM8NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    BlEM8NC = list(
      analyte = "Blood concentration of Mtb-non-specific CD8+ effector memory T cells [S1 Appendix Blood state BlEM8NC]",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    Ln1N4C = list(
      analyte = "LN 1 Mtb-specific CD4+ naive T cells [S1 Appendix lymph node state Ln1N4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1P4C = list(
      analyte = "LN 1 Mtb-specific CD4+ precursor T cells [S1 Appendix lymph node state Ln1P4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E4C = list(
      analyte = "LN 1 Mtb-specific CD4+ effector T cells [S1 Appendix lymph node state Ln1E4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1G4C = list(
      analyte = "LN 1 granuloma CD4+ granuloma-involved T cells [S1 Appendix granuloma state Ln1G4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1CM4C = list(
      analyte = "LN 1 Mtb-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln1CM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1EM4C = list(
      analyte = "LN 1 Mtb-specific CD4+ effector memory T cells [S1 Appendix lymph node state Ln1EM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1N8C = list(
      analyte = "LN 1 Mtb-specific CD8+ naive T cells [S1 Appendix lymph node state Ln1N8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1P8C = list(
      analyte = "LN 1 Mtb-specific CD8+ precursor T cells [S1 Appendix lymph node state Ln1P8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E8C = list(
      analyte = "LN 1 Mtb-specific CD8+ effector T cells [S1 Appendix lymph node state Ln1E8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1G8C = list(
      analyte = "LN 1 granuloma CD8+ granuloma-involved T cells [S1 Appendix granuloma state Ln1G8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1CM8C = list(
      analyte = "LN 1 Mtb-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln1CM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1EM8C = list(
      analyte = "LN 1 Mtb-specific CD8+ effector memory T cells [S1 Appendix lymph node state Ln1EM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1N4NC = list(
      analyte = "LN 1 Mtb-non-specific CD4+ naive T cells [S1 Appendix lymph node state Ln1N4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1CM4NC = list(
      analyte = "LN 1 Mtb-non-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln1CM4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1N8NC = list(
      analyte = "LN 1 Mtb-non-specific CD8+ naive T cells [S1 Appendix lymph node state Ln1N8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1CM8NC = list(
      analyte = "LN 1 Mtb-non-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln1CM8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1MR = list(
      analyte = "LN 1 granuloma resting macrophages [S1 Appendix granuloma state Ln1MR]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1MI = list(
      analyte = "LN 1 granuloma infected macrophages [S1 Appendix granuloma state Ln1MI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1MA = list(
      analyte = "LN 1 granuloma activated macrophages [S1 Appendix granuloma state Ln1MA]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1BI = list(
      analyte = "LN 1 granuloma intracellular Mtb bacteria [S1 Appendix granuloma state Ln1BI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1BE = list(
      analyte = "LN 1 granuloma extracellular Mtb bacteria [S1 Appendix granuloma state Ln1BE]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2N4C = list(
      analyte = "LN 2 Mtb-specific CD4+ naive T cells [S1 Appendix lymph node state Ln2N4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2P4C = list(
      analyte = "LN 2 Mtb-specific CD4+ precursor T cells [S1 Appendix lymph node state Ln2P4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E4C = list(
      analyte = "LN 2 Mtb-specific CD4+ effector T cells [S1 Appendix lymph node state Ln2E4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2G4C = list(
      analyte = "LN 2 granuloma CD4+ granuloma-involved T cells [S1 Appendix granuloma state Ln2G4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2CM4C = list(
      analyte = "LN 2 Mtb-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln2CM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2EM4C = list(
      analyte = "LN 2 Mtb-specific CD4+ effector memory T cells [S1 Appendix lymph node state Ln2EM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2N8C = list(
      analyte = "LN 2 Mtb-specific CD8+ naive T cells [S1 Appendix lymph node state Ln2N8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2P8C = list(
      analyte = "LN 2 Mtb-specific CD8+ precursor T cells [S1 Appendix lymph node state Ln2P8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E8C = list(
      analyte = "LN 2 Mtb-specific CD8+ effector T cells [S1 Appendix lymph node state Ln2E8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2G8C = list(
      analyte = "LN 2 granuloma CD8+ granuloma-involved T cells [S1 Appendix granuloma state Ln2G8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2CM8C = list(
      analyte = "LN 2 Mtb-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln2CM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2EM8C = list(
      analyte = "LN 2 Mtb-specific CD8+ effector memory T cells [S1 Appendix lymph node state Ln2EM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2N4NC = list(
      analyte = "LN 2 Mtb-non-specific CD4+ naive T cells [S1 Appendix lymph node state Ln2N4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2CM4NC = list(
      analyte = "LN 2 Mtb-non-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln2CM4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2N8NC = list(
      analyte = "LN 2 Mtb-non-specific CD8+ naive T cells [S1 Appendix lymph node state Ln2N8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2CM8NC = list(
      analyte = "LN 2 Mtb-non-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln2CM8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2MR = list(
      analyte = "LN 2 granuloma resting macrophages [S1 Appendix granuloma state Ln2MR]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2MI = list(
      analyte = "LN 2 granuloma infected macrophages [S1 Appendix granuloma state Ln2MI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2MA = list(
      analyte = "LN 2 granuloma activated macrophages [S1 Appendix granuloma state Ln2MA]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2BI = list(
      analyte = "LN 2 granuloma intracellular Mtb bacteria [S1 Appendix granuloma state Ln2BI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2BE = list(
      analyte = "LN 2 granuloma extracellular Mtb bacteria [S1 Appendix granuloma state Ln2BE]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3N4C = list(
      analyte = "LN 3 Mtb-specific CD4+ naive T cells [S1 Appendix lymph node state Ln3N4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3P4C = list(
      analyte = "LN 3 Mtb-specific CD4+ precursor T cells [S1 Appendix lymph node state Ln3P4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E4C = list(
      analyte = "LN 3 Mtb-specific CD4+ effector T cells [S1 Appendix lymph node state Ln3E4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3G4C = list(
      analyte = "LN 3 granuloma CD4+ granuloma-involved T cells [S1 Appendix granuloma state Ln3G4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3CM4C = list(
      analyte = "LN 3 Mtb-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln3CM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3EM4C = list(
      analyte = "LN 3 Mtb-specific CD4+ effector memory T cells [S1 Appendix lymph node state Ln3EM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3N8C = list(
      analyte = "LN 3 Mtb-specific CD8+ naive T cells [S1 Appendix lymph node state Ln3N8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3P8C = list(
      analyte = "LN 3 Mtb-specific CD8+ precursor T cells [S1 Appendix lymph node state Ln3P8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E8C = list(
      analyte = "LN 3 Mtb-specific CD8+ effector T cells [S1 Appendix lymph node state Ln3E8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3G8C = list(
      analyte = "LN 3 granuloma CD8+ granuloma-involved T cells [S1 Appendix granuloma state Ln3G8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3CM8C = list(
      analyte = "LN 3 Mtb-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln3CM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3EM8C = list(
      analyte = "LN 3 Mtb-specific CD8+ effector memory T cells [S1 Appendix lymph node state Ln3EM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3N4NC = list(
      analyte = "LN 3 Mtb-non-specific CD4+ naive T cells [S1 Appendix lymph node state Ln3N4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3CM4NC = list(
      analyte = "LN 3 Mtb-non-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln3CM4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3N8NC = list(
      analyte = "LN 3 Mtb-non-specific CD8+ naive T cells [S1 Appendix lymph node state Ln3N8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3CM8NC = list(
      analyte = "LN 3 Mtb-non-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln3CM8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3MR = list(
      analyte = "LN 3 granuloma resting macrophages [S1 Appendix granuloma state Ln3MR]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3MI = list(
      analyte = "LN 3 granuloma infected macrophages [S1 Appendix granuloma state Ln3MI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3MA = list(
      analyte = "LN 3 granuloma activated macrophages [S1 Appendix granuloma state Ln3MA]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3BI = list(
      analyte = "LN 3 granuloma intracellular Mtb bacteria [S1 Appendix granuloma state Ln3BI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3BE = list(
      analyte = "LN 3 granuloma extracellular Mtb bacteria [S1 Appendix granuloma state Ln3BE]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4N4C = list(
      analyte = "LN 4 Mtb-specific CD4+ naive T cells [S1 Appendix lymph node state Ln4N4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4P4C = list(
      analyte = "LN 4 Mtb-specific CD4+ precursor T cells [S1 Appendix lymph node state Ln4P4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E4C = list(
      analyte = "LN 4 Mtb-specific CD4+ effector T cells [S1 Appendix lymph node state Ln4E4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4G4C = list(
      analyte = "LN 4 granuloma CD4+ granuloma-involved T cells [S1 Appendix granuloma state Ln4G4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4CM4C = list(
      analyte = "LN 4 Mtb-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln4CM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4EM4C = list(
      analyte = "LN 4 Mtb-specific CD4+ effector memory T cells [S1 Appendix lymph node state Ln4EM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4N8C = list(
      analyte = "LN 4 Mtb-specific CD8+ naive T cells [S1 Appendix lymph node state Ln4N8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4P8C = list(
      analyte = "LN 4 Mtb-specific CD8+ precursor T cells [S1 Appendix lymph node state Ln4P8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E8C = list(
      analyte = "LN 4 Mtb-specific CD8+ effector T cells [S1 Appendix lymph node state Ln4E8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4G8C = list(
      analyte = "LN 4 granuloma CD8+ granuloma-involved T cells [S1 Appendix granuloma state Ln4G8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4CM8C = list(
      analyte = "LN 4 Mtb-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln4CM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4EM8C = list(
      analyte = "LN 4 Mtb-specific CD8+ effector memory T cells [S1 Appendix lymph node state Ln4EM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4N4NC = list(
      analyte = "LN 4 Mtb-non-specific CD4+ naive T cells [S1 Appendix lymph node state Ln4N4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4CM4NC = list(
      analyte = "LN 4 Mtb-non-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln4CM4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4N8NC = list(
      analyte = "LN 4 Mtb-non-specific CD8+ naive T cells [S1 Appendix lymph node state Ln4N8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4CM8NC = list(
      analyte = "LN 4 Mtb-non-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln4CM8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4MR = list(
      analyte = "LN 4 granuloma resting macrophages [S1 Appendix granuloma state Ln4MR]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4MI = list(
      analyte = "LN 4 granuloma infected macrophages [S1 Appendix granuloma state Ln4MI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4MA = list(
      analyte = "LN 4 granuloma activated macrophages [S1 Appendix granuloma state Ln4MA]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4BI = list(
      analyte = "LN 4 granuloma intracellular Mtb bacteria [S1 Appendix granuloma state Ln4BI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4BE = list(
      analyte = "LN 4 granuloma extracellular Mtb bacteria [S1 Appendix granuloma state Ln4BE]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5N4C = list(
      analyte = "LN 5 Mtb-specific CD4+ naive T cells [S1 Appendix lymph node state Ln5N4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5P4C = list(
      analyte = "LN 5 Mtb-specific CD4+ precursor T cells [S1 Appendix lymph node state Ln5P4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E4C = list(
      analyte = "LN 5 Mtb-specific CD4+ effector T cells [S1 Appendix lymph node state Ln5E4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5G4C = list(
      analyte = "LN 5 granuloma CD4+ granuloma-involved T cells [S1 Appendix granuloma state Ln5G4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5CM4C = list(
      analyte = "LN 5 Mtb-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln5CM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5EM4C = list(
      analyte = "LN 5 Mtb-specific CD4+ effector memory T cells [S1 Appendix lymph node state Ln5EM4C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5N8C = list(
      analyte = "LN 5 Mtb-specific CD8+ naive T cells [S1 Appendix lymph node state Ln5N8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5P8C = list(
      analyte = "LN 5 Mtb-specific CD8+ precursor T cells [S1 Appendix lymph node state Ln5P8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E8C = list(
      analyte = "LN 5 Mtb-specific CD8+ effector T cells [S1 Appendix lymph node state Ln5E8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5G8C = list(
      analyte = "LN 5 granuloma CD8+ granuloma-involved T cells [S1 Appendix granuloma state Ln5G8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5CM8C = list(
      analyte = "LN 5 Mtb-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln5CM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5EM8C = list(
      analyte = "LN 5 Mtb-specific CD8+ effector memory T cells [S1 Appendix lymph node state Ln5EM8C]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5N4NC = list(
      analyte = "LN 5 Mtb-non-specific CD4+ naive T cells [S1 Appendix lymph node state Ln5N4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5CM4NC = list(
      analyte = "LN 5 Mtb-non-specific CD4+ central memory T cells [S1 Appendix lymph node state Ln5CM4NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5N8NC = list(
      analyte = "LN 5 Mtb-non-specific CD8+ naive T cells [S1 Appendix lymph node state Ln5N8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5CM8NC = list(
      analyte = "LN 5 Mtb-non-specific CD8+ central memory T cells [S1 Appendix lymph node state Ln5CM8NC]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5MR = list(
      analyte = "LN 5 granuloma resting macrophages [S1 Appendix granuloma state Ln5MR]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5MI = list(
      analyte = "LN 5 granuloma infected macrophages [S1 Appendix granuloma state Ln5MI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5MA = list(
      analyte = "LN 5 granuloma activated macrophages [S1 Appendix granuloma state Ln5MA]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5BI = list(
      analyte = "LN 5 granuloma intracellular Mtb bacteria [S1 Appendix granuloma state Ln5BI]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5BE = list(
      analyte = "LN 5 granuloma extracellular Mtb bacteria [S1 Appendix granuloma state Ln5BE]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E4Efflux = list(
      analyte = "LN 1 cumulative effluxed Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln1E4Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E4Efflux = list(
      analyte = "LN 2 cumulative effluxed Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln2E4Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E4Efflux = list(
      analyte = "LN 3 cumulative effluxed Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln3E4Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E4Efflux = list(
      analyte = "LN 4 cumulative effluxed Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln4E4Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E4Efflux = list(
      analyte = "LN 5 cumulative effluxed Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln5E4Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E8Efflux = list(
      analyte = "LN 1 cumulative effluxed Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln1E8Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E8Efflux = list(
      analyte = "LN 2 cumulative effluxed Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln2E8Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E8Efflux = list(
      analyte = "LN 3 cumulative effluxed Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln3E8Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E8Efflux = list(
      analyte = "LN 4 cumulative effluxed Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln4E8Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E8Efflux = list(
      analyte = "LN 5 cumulative effluxed Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln5E8Efflux]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E4DiffIn = list(
      analyte = "LN 1 cumulative differentiated-in Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln1E4DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E4DiffIn = list(
      analyte = "LN 2 cumulative differentiated-in Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln2E4DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E4DiffIn = list(
      analyte = "LN 3 cumulative differentiated-in Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln3E4DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E4DiffIn = list(
      analyte = "LN 4 cumulative differentiated-in Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln4E4DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E4DiffIn = list(
      analyte = "LN 5 cumulative differentiated-in Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln5E4DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E8DiffIn = list(
      analyte = "LN 1 cumulative differentiated-in Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln1E8DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E8DiffIn = list(
      analyte = "LN 2 cumulative differentiated-in Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln2E8DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E8DiffIn = list(
      analyte = "LN 3 cumulative differentiated-in Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln3E8DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E8DiffIn = list(
      analyte = "LN 4 cumulative differentiated-in Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln4E8DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E8DiffIn = list(
      analyte = "LN 5 cumulative differentiated-in Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln5E8DiffIn]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E4DiffOut = list(
      analyte = "LN 1 cumulative differentiated-out Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln1E4DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E4DiffOut = list(
      analyte = "LN 2 cumulative differentiated-out Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln2E4DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E4DiffOut = list(
      analyte = "LN 3 cumulative differentiated-out Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln3E4DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E4DiffOut = list(
      analyte = "LN 4 cumulative differentiated-out Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln4E4DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E4DiffOut = list(
      analyte = "LN 5 cumulative differentiated-out Mtb-specific CD4 effector T cells [S1 Appendix collector state Ln5E4DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln1E8DiffOut = list(
      analyte = "LN 1 cumulative differentiated-out Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln1E8DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln2E8DiffOut = list(
      analyte = "LN 2 cumulative differentiated-out Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln2E8DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln3E8DiffOut = list(
      analyte = "LN 3 cumulative differentiated-out Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln3E8DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln4E8DiffOut = list(
      analyte = "LN 4 cumulative differentiated-out Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln4E8DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    ),
    Ln5E8DiffOut = list(
      analyte = "LN 5 cumulative differentiated-out Mtb-specific CD8 effector T cells [S1 Appendix collector state Ln5E8DiffOut]",
      units = "cells",
      specimen = "lymph",
      verified = TRUE
    )
  )

  ini({
    Blood_Semnc4 <- fixed(0.5108); label("blood effector-memory CD4 T cell output from thymus (count/day)")  # SBML parameter Blood_Semnc4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_Semnc8 <- fixed(0.7843); label("blood effector-memory CD8 T cell output from thymus (count/day)")  # SBML parameter Blood_Semnc8 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_Senc4 <- fixed(54.6973); label("blood effector CD4 T cell output from thymus (count/day)")  # SBML parameter Blood_Senc4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_Senc8 <- fixed(54.6973); label("blood effector CD8 T cell output from thymus (count/day)")  # SBML parameter Blood_Senc8 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_Sn4 <- fixed(1937.1716); label("blood naive CD4 T cell output from thymus (count/day)")  # SBML parameter Blood_Sn4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_Sn8 <- fixed(8.0773); label("blood naive CD8 T cell output from thymus (count/day)")  # SBML parameter Blood_Sn8 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_lambda <- fixed(0.0398); label("blood frequency of Mtb-specific naive CD4 T cells (cells/uL)")  # SBML Blood_lambda; LHS uniform [1e-04, 0.1] (paramRanges.csv)
    Blood_mu1 <- fixed(0.2); label("blood death of effector CD4 T cells (1/day)")  # SBML parameter Blood_mu1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_mu2 <- fixed(0.0017); label("blood death of effector-memory CD4 T cells (1/day)")  # SBML Blood_mu2; LHS uniform [0.00136892539356605, 0.0027378507871321] (paramRanges.csv)
    Blood_mu3 <- fixed(0.2); label("blood death of effector CD8 T cells (1/day)")  # SBML parameter Blood_mu3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Blood_mu4 <- fixed(0.0026); label("blood death of effector-memory CD8 T cells (1/day)")  # SBML Blood_mu4; LHS uniform [0.00136892539356605, 0.0027378507871321] (paramRanges.csv)
    Blood_mu8 <- fixed(2.5654); label("blood death of naive CD4 T cells (1/day)")  # SBML Blood_mu8; LHS uniform [0.003, 3] (paramRanges.csv)
    Blood_mu9 <- fixed(0.0107); label("blood death of naive CD8 T cells (1/day)")  # SBML Blood_mu9; LHS log-uniform [5e-04, 0.05] (paramRanges.csv)
    Blood_xiE4C <- fixed(0.485); label("blood trafficking to the lung of Mtb-specific effector CD4 (1/day)")  # SBML Blood_xiE4C; LHS uniform [0.1, 0.9] (paramRanges.csv)
    Blood_xiE8C <- fixed(0.2706); label("blood trafficking to the lung of Mtb-specific effector CD8 (1/day)")  # SBML Blood_xiE8C; LHS uniform [0.1, 0.9] (paramRanges.csv)
    Blood_xiEM4C <- fixed(0.1929); label("blood trafficking to the lung of Mtb-specific effector-memory CD4 (1/day)")  # SBML Blood_xiEM4C; LHS uniform [0.1, 0.9] (paramRanges.csv)
    Blood_xiEM8C <- fixed(0.7526); label("blood trafficking to the lung of Mtb-specific effector-memory CD8 (1/day)")  # SBML Blood_xiEM8C; LHS uniform [0.1, 0.9] (paramRanges.csv)
    LN1_hs1 <- fixed(11080.6688); label("LN1 half-saturation of naive CD4 recruitment (count)")  # SBML LN1_hs1; LHS uniform [2492.85466979732, 22802.91] (paramRanges.csv)
    LN1_hs10 <- fixed(10036.4499); label("LN1 half-saturation of naive CD8 recruitment (count)")  # SBML LN1_hs10; LHS uniform [2975.20424847807, 10848.2873521552] (paramRanges.csv)
    LN1_hs11 <- fixed(48.3697); label("LN1 half-saturation of naive CD8 priming (count)")  # SBML LN1_hs11; LHS uniform [14.3124631388937, 473.411932173334] (paramRanges.csv)
    LN1_hs13 <- fixed(12767.6045); label("LN1 half-saturation of precursor CD8 proliferation (count)")  # SBML LN1_hs13; LHS uniform [9268.37156309241, 79663.637513] (paramRanges.csv)
    LN1_hs14 <- fixed(17723.8538); label("LN1 half-saturation of precursor CD8 differentiation (count)")  # SBML LN1_hs14; LHS uniform [16896.35, 41088.057237295] (paramRanges.csv)
    LN1_hs16 <- fixed(6750.1799); label("LN1 granuloma half-saturation of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN1_hs16 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN1_hs17 <- fixed(225.6358); label("LN1 half-saturation of central-memory CD8 recruitment (count)")  # SBML LN1_hs17; LHS uniform [89.2604, 10713.6560970978] (paramRanges.csv)
    LN1_hs4 <- fixed(20621.7398); label("LN1 half-saturation of precursor CD4 proliferation (count)")  # SBML LN1_hs4; LHS uniform [4057.53689152382, 28401.2710553585] (paramRanges.csv)
    LN1_hs5 <- fixed(35417.4151); label("LN1 LN half-saturation, unused in the deposit (count)")  # SBML LN1_hs5; LHS uniform [19269.0834611702, 51193.1385947587] (paramRanges.csv)
    LN1_hs6 <- fixed(7457.0309); label("LN1 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML LN1_hs6; LHS log-uniform [200.05938, 9000.29861] (paramRanges.csv)
    LN1_hs8 <- fixed(4661.4511); label("LN1 half-saturation of central-memory CD4 recruitment (count)")  # SBML LN1_hs8; LHS uniform [4134.37833189007, 8006.25838910663] (paramRanges.csv)
    LN1_k1 <- fixed(1.1337); label("LN1 recruitment of naive CD4 (1/day)")  # SBML LN1_k1; LHS uniform [0.388027308448121, 1.319173] (paramRanges.csv)
    LN1_k10 <- fixed(0.3063); label("LN1 recruitment of naive CD8 (1/day)")  # SBML LN1_k10; LHS uniform [0.252868496022211, 0.306718691388511] (paramRanges.csv)
    LN1_k11 <- fixed(0.4837); label("LN1 priming of naive CD8 (1/day)")  # SBML LN1_k11; LHS uniform [0.250430196160711, 0.957506934181827] (paramRanges.csv)
    LN1_k12 <- fixed(0.061); label("LN1 reactivation of central-memory CD8 (1/day)")  # SBML LN1_k12; LHS uniform [0.001535146268, 0.09539606] (paramRanges.csv)
    LN1_k13 <- fixed(3.6102); label("LN1 proliferation of precursor CD8 (1/day)")  # SBML LN1_k13; LHS uniform [2.0874937706797, 4.62939379166997] (paramRanges.csv)
    LN1_k14 <- fixed(0.5754); label("LN1 differentiation of precursor CD8 to effector CD8 (1/day)")  # SBML LN1_k14; LHS uniform [0.294396110010666, 1.533147] (paramRanges.csv)
    LN1_k15 <- fixed(0.2263); label("LN1 differentiation of precursor CD8 to central-memory CD8 (1/day)")  # SBML LN1_k15; LHS uniform [0.060594253468, 1.27945425663248] (paramRanges.csv)
    LN1_k16 <- fixed(0.9501); label("LN1 differentiation of precursor CD8 to effector-memory CD8 (1/day)")  # SBML LN1_k16; LHS uniform [0.618456858580845, 1.240694] (paramRanges.csv)
    LN1_k17 <- fixed(0.0463); label("LN1 recruitment of central-memory CD8 (1/day)")  # SBML LN1_k17; LHS log-uniform [3.147292e-06, 0.600284219561912] (paramRanges.csv)
    LN1_k19 <- fixed(0.1348); label("LN1 granuloma proliferation of granuloma CD8 T cells (1/day)")  # SBML parameter LN1_k19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN1_k2 <- fixed(0.7896); label("LN1 priming of naive CD4 (1/day)")  # SBML LN1_k2; LHS uniform [0.239582769135427, 1.63329065104755] (paramRanges.csv)
    LN1_k3 <- fixed(0.044); label("LN1 reactivation of central-memory CD4 (1/day)")  # SBML LN1_k3; LHS uniform [0.0319203089437252, 0.0564714504897236] (paramRanges.csv)
    LN1_k4 <- fixed(2.088); label("LN1 proliferation of precursor CD4 (1/day)")  # SBML LN1_k4; LHS uniform [2.08336915640368, 4.73199891193214] (paramRanges.csv)
    LN1_k5 <- fixed(0.3897); label("LN1 LN rate constant, unused in the deposit (1/day)")  # SBML LN1_k5; LHS uniform [0.363380736631299, 0.553931466012291] (paramRanges.csv)
    LN1_k6 <- fixed(0.6192); label("LN1 differentiation of precursor CD4 to central-memory CD4 (1/day)")  # SBML LN1_k6; LHS uniform [0.002786287536, 1.315238] (paramRanges.csv)
    LN1_k7 <- fixed(0.8896); label("LN1 LN rate constant, unused in the deposit (1/day)")  # SBML LN1_k7; LHS uniform [0.622084011076457, 0.924939917301281] (paramRanges.csv)
    LN1_k8 <- fixed(0.053); label("LN1 recruitment of central-memory CD4 (1/day)")  # SBML LN1_k8; LHS uniform [0.0379577780076744, 0.0679408276312515] (paramRanges.csv)
    LN1_k9 <- fixed(1.0486); label("LN1 granuloma proliferation of granuloma CD4 T cells (1/day)")  # SBML parameter LN1_k9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN1_mu6 <- fixed(0.0005); label("LN1 death of precursor CD4 (1/day)")  # SBML parameter LN1_mu6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN1_mu7 <- fixed(0.015); label("LN1 death of precursor CD8 (1/day)")  # SBML parameter LN1_mu7 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN1_rho1 <- fixed(1215514.7885); label("LN1 carrying capacity of precursor CD4 proliferation (count)")  # SBML LN1_rho1; LHS log-uniform [495.326504949, 14650451.8418408] (paramRanges.csv)
    LN1_rho2 <- fixed(11436.1815); label("LN1 granuloma carrying capacity of granuloma CD4 T-cell proliferation (count)")  # SBML parameter LN1_rho2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN1_rho3 <- fixed(941880.3506); label("LN1 granuloma carrying capacity of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN1_rho3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_hs1 <- fixed(12918.477); label("LN2 half-saturation of naive CD4 recruitment (count)")  # SBML LN2_hs1; LHS uniform [2492.85466979732, 22802.91] (paramRanges.csv)
    LN2_hs10 <- fixed(3319.1581); label("LN2 half-saturation of naive CD8 recruitment (count)")  # SBML LN2_hs10; LHS uniform [2975.20424847807, 10848.2873521552] (paramRanges.csv)
    LN2_hs11 <- fixed(142.9639); label("LN2 half-saturation of naive CD8 priming (count)")  # SBML LN2_hs11; LHS uniform [14.3124631388937, 473.411932173334] (paramRanges.csv)
    LN2_hs13 <- fixed(12081.4878); label("LN2 half-saturation of precursor CD8 proliferation (count)")  # SBML LN2_hs13; LHS uniform [9268.37156309241, 79663.637513] (paramRanges.csv)
    LN2_hs14 <- fixed(21134.405); label("LN2 half-saturation of precursor CD8 differentiation (count)")  # SBML LN2_hs14; LHS uniform [16896.35, 41088.057237295] (paramRanges.csv)
    LN2_hs16 <- fixed(7822.4719); label("LN2 granuloma half-saturation of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN2_hs16 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_hs17 <- fixed(6837.1401); label("LN2 half-saturation of central-memory CD8 recruitment (count)")  # SBML LN2_hs17; LHS uniform [89.2604, 10713.6560970978] (paramRanges.csv)
    LN2_hs4 <- fixed(14359.4826); label("LN2 half-saturation of precursor CD4 proliferation (count)")  # SBML LN2_hs4; LHS uniform [4057.53689152382, 28401.2710553585] (paramRanges.csv)
    LN2_hs5 <- fixed(33000.6997); label("LN2 LN half-saturation, unused in the deposit (count)")  # SBML LN2_hs5; LHS uniform [19269.0834611702, 51193.1385947587] (paramRanges.csv)
    LN2_hs6 <- fixed(6907.9893); label("LN2 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML LN2_hs6; LHS log-uniform [200.05938, 9000.29861] (paramRanges.csv)
    LN2_hs8 <- fixed(6280.5106); label("LN2 half-saturation of central-memory CD4 recruitment (count)")  # SBML LN2_hs8; LHS uniform [4134.37833189007, 8006.25838910663] (paramRanges.csv)
    LN2_k1 <- fixed(0.683); label("LN2 recruitment of naive CD4 (1/day)")  # SBML LN2_k1; LHS uniform [0.388027308448121, 1.319173] (paramRanges.csv)
    LN2_k10 <- fixed(0.2756); label("LN2 recruitment of naive CD8 (1/day)")  # SBML LN2_k10; LHS uniform [0.252868496022211, 0.306718691388511] (paramRanges.csv)
    LN2_k11 <- fixed(0.6077); label("LN2 priming of naive CD8 (1/day)")  # SBML LN2_k11; LHS uniform [0.250430196160711, 0.957506934181827] (paramRanges.csv)
    LN2_k12 <- fixed(0.0042); label("LN2 reactivation of central-memory CD8 (1/day)")  # SBML LN2_k12; LHS uniform [0.001535146268, 0.09539606] (paramRanges.csv)
    LN2_k13 <- fixed(3.5528); label("LN2 proliferation of precursor CD8 (1/day)")  # SBML LN2_k13; LHS uniform [2.0874937706797, 4.62939379166997] (paramRanges.csv)
    LN2_k14 <- fixed(0.9381); label("LN2 differentiation of precursor CD8 to effector CD8 (1/day)")  # SBML LN2_k14; LHS uniform [0.294396110010666, 1.533147] (paramRanges.csv)
    LN2_k15 <- fixed(1.1131); label("LN2 differentiation of precursor CD8 to central-memory CD8 (1/day)")  # SBML LN2_k15; LHS uniform [0.060594253468, 1.27945425663248] (paramRanges.csv)
    LN2_k16 <- fixed(0.9326); label("LN2 differentiation of precursor CD8 to effector-memory CD8 (1/day)")  # SBML LN2_k16; LHS uniform [0.618456858580845, 1.240694] (paramRanges.csv)
    LN2_k17 <- fixed(0.0014); label("LN2 recruitment of central-memory CD8 (1/day)")  # SBML LN2_k17; LHS log-uniform [3.147292e-06, 0.600284219561912] (paramRanges.csv)
    LN2_k19 <- fixed(0.0156); label("LN2 granuloma proliferation of granuloma CD8 T cells (1/day)")  # SBML parameter LN2_k19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_k2 <- fixed(1.0152); label("LN2 priming of naive CD4 (1/day)")  # SBML LN2_k2; LHS uniform [0.239582769135427, 1.63329065104755] (paramRanges.csv)
    LN2_k3 <- fixed(0.0489); label("LN2 reactivation of central-memory CD4 (1/day)")  # SBML LN2_k3; LHS uniform [0.0319203089437252, 0.0564714504897236] (paramRanges.csv)
    LN2_k4 <- fixed(2.9194); label("LN2 proliferation of precursor CD4 (1/day)")  # SBML LN2_k4; LHS uniform [2.08336915640368, 4.73199891193214] (paramRanges.csv)
    LN2_k5 <- fixed(0.5496); label("LN2 LN rate constant, unused in the deposit (1/day)")  # SBML LN2_k5; LHS uniform [0.363380736631299, 0.553931466012291] (paramRanges.csv)
    LN2_k6 <- fixed(0.2344); label("LN2 differentiation of precursor CD4 to central-memory CD4 (1/day)")  # SBML LN2_k6; LHS uniform [0.002786287536, 1.315238] (paramRanges.csv)
    LN2_k7 <- fixed(0.7946); label("LN2 LN rate constant, unused in the deposit (1/day)")  # SBML LN2_k7; LHS uniform [0.622084011076457, 0.924939917301281] (paramRanges.csv)
    LN2_k8 <- fixed(0.053); label("LN2 recruitment of central-memory CD4 (1/day)")  # SBML LN2_k8; LHS uniform [0.0379577780076744, 0.0679408276312515] (paramRanges.csv)
    LN2_k9 <- fixed(1.9485); label("LN2 granuloma proliferation of granuloma CD4 T cells (1/day)")  # SBML parameter LN2_k9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_mu6 <- fixed(0.0005); label("LN2 death of precursor CD4 (1/day)")  # SBML parameter LN2_mu6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_mu7 <- fixed(0.015); label("LN2 death of precursor CD8 (1/day)")  # SBML parameter LN2_mu7 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_rho1 <- fixed(30611.7295); label("LN2 carrying capacity of precursor CD4 proliferation (count)")  # SBML LN2_rho1; LHS log-uniform [495.326504949, 14650451.8418408] (paramRanges.csv)
    LN2_rho2 <- fixed(24290.7549); label("LN2 granuloma carrying capacity of granuloma CD4 T-cell proliferation (count)")  # SBML parameter LN2_rho2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN2_rho3 <- fixed(1064.5826); label("LN2 granuloma carrying capacity of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN2_rho3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_hs1 <- fixed(15407.8748); label("LN3 half-saturation of naive CD4 recruitment (count)")  # SBML LN3_hs1; LHS uniform [2492.85466979732, 22802.91] (paramRanges.csv)
    LN3_hs10 <- fixed(10818.0222); label("LN3 half-saturation of naive CD8 recruitment (count)")  # SBML LN3_hs10; LHS uniform [2975.20424847807, 10848.2873521552] (paramRanges.csv)
    LN3_hs11 <- fixed(259.3146); label("LN3 half-saturation of naive CD8 priming (count)")  # SBML LN3_hs11; LHS uniform [14.3124631388937, 473.411932173334] (paramRanges.csv)
    LN3_hs13 <- fixed(56929.5184); label("LN3 half-saturation of precursor CD8 proliferation (count)")  # SBML LN3_hs13; LHS uniform [9268.37156309241, 79663.637513] (paramRanges.csv)
    LN3_hs14 <- fixed(24517.5371); label("LN3 half-saturation of precursor CD8 differentiation (count)")  # SBML LN3_hs14; LHS uniform [16896.35, 41088.057237295] (paramRanges.csv)
    LN3_hs16 <- fixed(2434.801); label("LN3 granuloma half-saturation of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN3_hs16 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_hs17 <- fixed(3998.5982); label("LN3 half-saturation of central-memory CD8 recruitment (count)")  # SBML LN3_hs17; LHS uniform [89.2604, 10713.6560970978] (paramRanges.csv)
    LN3_hs4 <- fixed(28315.5543); label("LN3 half-saturation of precursor CD4 proliferation (count)")  # SBML LN3_hs4; LHS uniform [4057.53689152382, 28401.2710553585] (paramRanges.csv)
    LN3_hs5 <- fixed(31123.8105); label("LN3 LN half-saturation, unused in the deposit (count)")  # SBML LN3_hs5; LHS uniform [19269.0834611702, 51193.1385947587] (paramRanges.csv)
    LN3_hs6 <- fixed(2965.9904); label("LN3 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML LN3_hs6; LHS log-uniform [200.05938, 9000.29861] (paramRanges.csv)
    LN3_hs8 <- fixed(5429.0172); label("LN3 half-saturation of central-memory CD4 recruitment (count)")  # SBML LN3_hs8; LHS uniform [4134.37833189007, 8006.25838910663] (paramRanges.csv)
    LN3_k1 <- fixed(1.1005); label("LN3 recruitment of naive CD4 (1/day)")  # SBML LN3_k1; LHS uniform [0.388027308448121, 1.319173] (paramRanges.csv)
    LN3_k10 <- fixed(0.2958); label("LN3 recruitment of naive CD8 (1/day)")  # SBML LN3_k10; LHS uniform [0.252868496022211, 0.306718691388511] (paramRanges.csv)
    LN3_k11 <- fixed(0.8986); label("LN3 priming of naive CD8 (1/day)")  # SBML LN3_k11; LHS uniform [0.250430196160711, 0.957506934181827] (paramRanges.csv)
    LN3_k12 <- fixed(0.0039); label("LN3 reactivation of central-memory CD8 (1/day)")  # SBML LN3_k12; LHS uniform [0.001535146268, 0.09539606] (paramRanges.csv)
    LN3_k13 <- fixed(3.0369); label("LN3 proliferation of precursor CD8 (1/day)")  # SBML LN3_k13; LHS uniform [2.0874937706797, 4.62939379166997] (paramRanges.csv)
    LN3_k14 <- fixed(1.1787); label("LN3 differentiation of precursor CD8 to effector CD8 (1/day)")  # SBML LN3_k14; LHS uniform [0.294396110010666, 1.533147] (paramRanges.csv)
    LN3_k15 <- fixed(0.0942); label("LN3 differentiation of precursor CD8 to central-memory CD8 (1/day)")  # SBML LN3_k15; LHS uniform [0.060594253468, 1.27945425663248] (paramRanges.csv)
    LN3_k16 <- fixed(0.6486); label("LN3 differentiation of precursor CD8 to effector-memory CD8 (1/day)")  # SBML LN3_k16; LHS uniform [0.618456858580845, 1.240694] (paramRanges.csv)
    LN3_k17 <- fixed(0.0008); label("LN3 recruitment of central-memory CD8 (1/day)")  # SBML LN3_k17; LHS log-uniform [3.147292e-06, 0.600284219561912] (paramRanges.csv)
    LN3_k19 <- fixed(1.7451); label("LN3 granuloma proliferation of granuloma CD8 T cells (1/day)")  # SBML parameter LN3_k19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_k2 <- fixed(1.1407); label("LN3 priming of naive CD4 (1/day)")  # SBML LN3_k2; LHS uniform [0.239582769135427, 1.63329065104755] (paramRanges.csv)
    LN3_k3 <- fixed(0.0349); label("LN3 reactivation of central-memory CD4 (1/day)")  # SBML LN3_k3; LHS uniform [0.0319203089437252, 0.0564714504897236] (paramRanges.csv)
    LN3_k4 <- fixed(2.7015); label("LN3 proliferation of precursor CD4 (1/day)")  # SBML LN3_k4; LHS uniform [2.08336915640368, 4.73199891193214] (paramRanges.csv)
    LN3_k5 <- fixed(0.4714); label("LN3 LN rate constant, unused in the deposit (1/day)")  # SBML LN3_k5; LHS uniform [0.363380736631299, 0.553931466012291] (paramRanges.csv)
    LN3_k6 <- fixed(0.2554); label("LN3 differentiation of precursor CD4 to central-memory CD4 (1/day)")  # SBML LN3_k6; LHS uniform [0.002786287536, 1.315238] (paramRanges.csv)
    LN3_k7 <- fixed(0.7811); label("LN3 LN rate constant, unused in the deposit (1/day)")  # SBML LN3_k7; LHS uniform [0.622084011076457, 0.924939917301281] (paramRanges.csv)
    LN3_k8 <- fixed(0.0418); label("LN3 recruitment of central-memory CD4 (1/day)")  # SBML LN3_k8; LHS uniform [0.0379577780076744, 0.0679408276312515] (paramRanges.csv)
    LN3_k9 <- fixed(0.8385); label("LN3 granuloma proliferation of granuloma CD4 T cells (1/day)")  # SBML parameter LN3_k9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_mu6 <- fixed(0.0005); label("LN3 death of precursor CD4 (1/day)")  # SBML parameter LN3_mu6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_mu7 <- fixed(0.015); label("LN3 death of precursor CD8 (1/day)")  # SBML parameter LN3_mu7 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_rho1 <- fixed(1766551.4363); label("LN3 carrying capacity of precursor CD4 proliferation (count)")  # SBML LN3_rho1; LHS log-uniform [495.326504949, 14650451.8418408] (paramRanges.csv)
    LN3_rho2 <- fixed(3579.7948); label("LN3 granuloma carrying capacity of granuloma CD4 T-cell proliferation (count)")  # SBML parameter LN3_rho2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN3_rho3 <- fixed(5885.0313); label("LN3 granuloma carrying capacity of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN3_rho3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_hs1 <- fixed(19705.1554); label("LN4 half-saturation of naive CD4 recruitment (count)")  # SBML LN4_hs1; LHS uniform [2492.85466979732, 22802.91] (paramRanges.csv)
    LN4_hs10 <- fixed(5403.8481); label("LN4 half-saturation of naive CD8 recruitment (count)")  # SBML LN4_hs10; LHS uniform [2975.20424847807, 10848.2873521552] (paramRanges.csv)
    LN4_hs11 <- fixed(217.0826); label("LN4 half-saturation of naive CD8 priming (count)")  # SBML LN4_hs11; LHS uniform [14.3124631388937, 473.411932173334] (paramRanges.csv)
    LN4_hs13 <- fixed(38069.9502); label("LN4 half-saturation of precursor CD8 proliferation (count)")  # SBML LN4_hs13; LHS uniform [9268.37156309241, 79663.637513] (paramRanges.csv)
    LN4_hs14 <- fixed(41016.1173); label("LN4 half-saturation of precursor CD8 differentiation (count)")  # SBML LN4_hs14; LHS uniform [16896.35, 41088.057237295] (paramRanges.csv)
    LN4_hs16 <- fixed(8410.8807); label("LN4 granuloma half-saturation of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN4_hs16 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_hs17 <- fixed(5162.7172); label("LN4 half-saturation of central-memory CD8 recruitment (count)")  # SBML LN4_hs17; LHS uniform [89.2604, 10713.6560970978] (paramRanges.csv)
    LN4_hs4 <- fixed(9267.0134); label("LN4 half-saturation of precursor CD4 proliferation (count)")  # SBML LN4_hs4; LHS uniform [4057.53689152382, 28401.2710553585] (paramRanges.csv)
    LN4_hs5 <- fixed(31020.3435); label("LN4 LN half-saturation, unused in the deposit (count)")  # SBML LN4_hs5; LHS uniform [19269.0834611702, 51193.1385947587] (paramRanges.csv)
    LN4_hs6 <- fixed(2400.7719); label("LN4 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML LN4_hs6; LHS log-uniform [200.05938, 9000.29861] (paramRanges.csv)
    LN4_hs8 <- fixed(7245.813); label("LN4 half-saturation of central-memory CD4 recruitment (count)")  # SBML LN4_hs8; LHS uniform [4134.37833189007, 8006.25838910663] (paramRanges.csv)
    LN4_k1 <- fixed(1.0996); label("LN4 recruitment of naive CD4 (1/day)")  # SBML LN4_k1; LHS uniform [0.388027308448121, 1.319173] (paramRanges.csv)
    LN4_k10 <- fixed(0.3023); label("LN4 recruitment of naive CD8 (1/day)")  # SBML LN4_k10; LHS uniform [0.252868496022211, 0.306718691388511] (paramRanges.csv)
    LN4_k11 <- fixed(0.5401); label("LN4 priming of naive CD8 (1/day)")  # SBML LN4_k11; LHS uniform [0.250430196160711, 0.957506934181827] (paramRanges.csv)
    LN4_k12 <- fixed(0.0667); label("LN4 reactivation of central-memory CD8 (1/day)")  # SBML LN4_k12; LHS uniform [0.001535146268, 0.09539606] (paramRanges.csv)
    LN4_k13 <- fixed(3.1843); label("LN4 proliferation of precursor CD8 (1/day)")  # SBML LN4_k13; LHS uniform [2.0874937706797, 4.62939379166997] (paramRanges.csv)
    LN4_k14 <- fixed(1.5173); label("LN4 differentiation of precursor CD8 to effector CD8 (1/day)")  # SBML LN4_k14; LHS uniform [0.294396110010666, 1.533147] (paramRanges.csv)
    LN4_k15 <- fixed(0.0739); label("LN4 differentiation of precursor CD8 to central-memory CD8 (1/day)")  # SBML LN4_k15; LHS uniform [0.060594253468, 1.27945425663248] (paramRanges.csv)
    LN4_k16 <- fixed(1.159); label("LN4 differentiation of precursor CD8 to effector-memory CD8 (1/day)")  # SBML LN4_k16; LHS uniform [0.618456858580845, 1.240694] (paramRanges.csv)
    LN4_k17 <- fixed(0.068); label("LN4 recruitment of central-memory CD8 (1/day)")  # SBML LN4_k17; LHS log-uniform [3.147292e-06, 0.600284219561912] (paramRanges.csv)
    LN4_k19 <- fixed(0.0399); label("LN4 granuloma proliferation of granuloma CD8 T cells (1/day)")  # SBML parameter LN4_k19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_k2 <- fixed(0.5421); label("LN4 priming of naive CD4 (1/day)")  # SBML LN4_k2; LHS uniform [0.239582769135427, 1.63329065104755] (paramRanges.csv)
    LN4_k3 <- fixed(0.0352); label("LN4 reactivation of central-memory CD4 (1/day)")  # SBML LN4_k3; LHS uniform [0.0319203089437252, 0.0564714504897236] (paramRanges.csv)
    LN4_k4 <- fixed(4.5415); label("LN4 proliferation of precursor CD4 (1/day)")  # SBML LN4_k4; LHS uniform [2.08336915640368, 4.73199891193214] (paramRanges.csv)
    LN4_k5 <- fixed(0.4851); label("LN4 LN rate constant, unused in the deposit (1/day)")  # SBML LN4_k5; LHS uniform [0.363380736631299, 0.553931466012291] (paramRanges.csv)
    LN4_k6 <- fixed(1.2433); label("LN4 differentiation of precursor CD4 to central-memory CD4 (1/day)")  # SBML LN4_k6; LHS uniform [0.002786287536, 1.315238] (paramRanges.csv)
    LN4_k7 <- fixed(0.7264); label("LN4 LN rate constant, unused in the deposit (1/day)")  # SBML LN4_k7; LHS uniform [0.622084011076457, 0.924939917301281] (paramRanges.csv)
    LN4_k8 <- fixed(0.0394); label("LN4 recruitment of central-memory CD4 (1/day)")  # SBML LN4_k8; LHS uniform [0.0379577780076744, 0.0679408276312515] (paramRanges.csv)
    LN4_k9 <- fixed(0.1305); label("LN4 granuloma proliferation of granuloma CD4 T cells (1/day)")  # SBML parameter LN4_k9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_mu6 <- fixed(0.0005); label("LN4 death of precursor CD4 (1/day)")  # SBML parameter LN4_mu6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_mu7 <- fixed(0.015); label("LN4 death of precursor CD8 (1/day)")  # SBML parameter LN4_mu7 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_rho1 <- fixed(4509781.1096); label("LN4 carrying capacity of precursor CD4 proliferation (count)")  # SBML LN4_rho1; LHS log-uniform [495.326504949, 14650451.8418408] (paramRanges.csv)
    LN4_rho2 <- fixed(613500.0763); label("LN4 granuloma carrying capacity of granuloma CD4 T-cell proliferation (count)")  # SBML parameter LN4_rho2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN4_rho3 <- fixed(430156.6489); label("LN4 granuloma carrying capacity of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN4_rho3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_hs1 <- fixed(16833.3689); label("LN5 half-saturation of naive CD4 recruitment (count)")  # SBML LN5_hs1; LHS uniform [2492.85466979732, 22802.91] (paramRanges.csv)
    LN5_hs10 <- fixed(4868.3049); label("LN5 half-saturation of naive CD8 recruitment (count)")  # SBML LN5_hs10; LHS uniform [2975.20424847807, 10848.2873521552] (paramRanges.csv)
    LN5_hs11 <- fixed(227.1097); label("LN5 half-saturation of naive CD8 priming (count)")  # SBML LN5_hs11; LHS uniform [14.3124631388937, 473.411932173334] (paramRanges.csv)
    LN5_hs13 <- fixed(72869.7802); label("LN5 half-saturation of precursor CD8 proliferation (count)")  # SBML LN5_hs13; LHS uniform [9268.37156309241, 79663.637513] (paramRanges.csv)
    LN5_hs14 <- fixed(33816.8506); label("LN5 half-saturation of precursor CD8 differentiation (count)")  # SBML LN5_hs14; LHS uniform [16896.35, 41088.057237295] (paramRanges.csv)
    LN5_hs16 <- fixed(7054.6223); label("LN5 granuloma half-saturation of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN5_hs16 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_hs17 <- fixed(10004.1916); label("LN5 half-saturation of central-memory CD8 recruitment (count)")  # SBML LN5_hs17; LHS uniform [89.2604, 10713.6560970978] (paramRanges.csv)
    LN5_hs4 <- fixed(13708.4325); label("LN5 half-saturation of precursor CD4 proliferation (count)")  # SBML LN5_hs4; LHS uniform [4057.53689152382, 28401.2710553585] (paramRanges.csv)
    LN5_hs5 <- fixed(35198.3892); label("LN5 LN half-saturation, unused in the deposit (count)")  # SBML LN5_hs5; LHS uniform [19269.0834611702, 51193.1385947587] (paramRanges.csv)
    LN5_hs6 <- fixed(6414.9466); label("LN5 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML LN5_hs6; LHS log-uniform [200.05938, 9000.29861] (paramRanges.csv)
    LN5_hs8 <- fixed(7522.8454); label("LN5 half-saturation of central-memory CD4 recruitment (count)")  # SBML LN5_hs8; LHS uniform [4134.37833189007, 8006.25838910663] (paramRanges.csv)
    LN5_k1 <- fixed(0.5958); label("LN5 recruitment of naive CD4 (1/day)")  # SBML LN5_k1; LHS uniform [0.388027308448121, 1.319173] (paramRanges.csv)
    LN5_k10 <- fixed(0.2767); label("LN5 recruitment of naive CD8 (1/day)")  # SBML LN5_k10; LHS uniform [0.252868496022211, 0.306718691388511] (paramRanges.csv)
    LN5_k11 <- fixed(0.9324); label("LN5 priming of naive CD8 (1/day)")  # SBML LN5_k11; LHS uniform [0.250430196160711, 0.957506934181827] (paramRanges.csv)
    LN5_k12 <- fixed(0.0157); label("LN5 reactivation of central-memory CD8 (1/day)")  # SBML LN5_k12; LHS uniform [0.001535146268, 0.09539606] (paramRanges.csv)
    LN5_k13 <- fixed(3.2182); label("LN5 proliferation of precursor CD8 (1/day)")  # SBML LN5_k13; LHS uniform [2.0874937706797, 4.62939379166997] (paramRanges.csv)
    LN5_k14 <- fixed(0.7034); label("LN5 differentiation of precursor CD8 to effector CD8 (1/day)")  # SBML LN5_k14; LHS uniform [0.294396110010666, 1.533147] (paramRanges.csv)
    LN5_k15 <- fixed(0.984); label("LN5 differentiation of precursor CD8 to central-memory CD8 (1/day)")  # SBML LN5_k15; LHS uniform [0.060594253468, 1.27945425663248] (paramRanges.csv)
    LN5_k16 <- fixed(0.7291); label("LN5 differentiation of precursor CD8 to effector-memory CD8 (1/day)")  # SBML LN5_k16; LHS uniform [0.618456858580845, 1.240694] (paramRanges.csv)
    LN5_k17 <- fixed(0.011); label("LN5 recruitment of central-memory CD8 (1/day)")  # SBML LN5_k17; LHS log-uniform [3.147292e-06, 0.600284219561912] (paramRanges.csv)
    LN5_k19 <- fixed(0.05); label("LN5 granuloma proliferation of granuloma CD8 T cells (1/day)")  # SBML parameter LN5_k19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_k2 <- fixed(1.0862); label("LN5 priming of naive CD4 (1/day)")  # SBML LN5_k2; LHS uniform [0.239582769135427, 1.63329065104755] (paramRanges.csv)
    LN5_k3 <- fixed(0.0515); label("LN5 reactivation of central-memory CD4 (1/day)")  # SBML LN5_k3; LHS uniform [0.0319203089437252, 0.0564714504897236] (paramRanges.csv)
    LN5_k4 <- fixed(2.1576); label("LN5 proliferation of precursor CD4 (1/day)")  # SBML LN5_k4; LHS uniform [2.08336915640368, 4.73199891193214] (paramRanges.csv)
    LN5_k5 <- fixed(0.4681); label("LN5 LN rate constant, unused in the deposit (1/day)")  # SBML LN5_k5; LHS uniform [0.363380736631299, 0.553931466012291] (paramRanges.csv)
    LN5_k6 <- fixed(0.7825); label("LN5 differentiation of precursor CD4 to central-memory CD4 (1/day)")  # SBML LN5_k6; LHS uniform [0.002786287536, 1.315238] (paramRanges.csv)
    LN5_k7 <- fixed(0.6616); label("LN5 LN rate constant, unused in the deposit (1/day)")  # SBML LN5_k7; LHS uniform [0.622084011076457, 0.924939917301281] (paramRanges.csv)
    LN5_k8 <- fixed(0.049); label("LN5 recruitment of central-memory CD4 (1/day)")  # SBML LN5_k8; LHS uniform [0.0379577780076744, 0.0679408276312515] (paramRanges.csv)
    LN5_k9 <- fixed(0.093); label("LN5 granuloma proliferation of granuloma CD4 T cells (1/day)")  # SBML parameter LN5_k9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_mu6 <- fixed(0.0005); label("LN5 death of precursor CD4 (1/day)")  # SBML parameter LN5_mu6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_mu7 <- fixed(0.015); label("LN5 death of precursor CD8 (1/day)")  # SBML parameter LN5_mu7 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_rho1 <- fixed(2093.3772); label("LN5 carrying capacity of precursor CD4 proliferation (count)")  # SBML LN5_rho1; LHS log-uniform [495.326504949, 14650451.8418408] (paramRanges.csv)
    LN5_rho2 <- fixed(1004956.8433); label("LN5 granuloma carrying capacity of granuloma CD4 T-cell proliferation (count)")  # SBML parameter LN5_rho2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LN5_rho3 <- fixed(30033.3214); label("LN5 granuloma carrying capacity of granuloma CD8 T-cell proliferation (count)")  # SBML parameter LN5_rho3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_Wp4 <- fixed(0.7355); label("blood/LN contribution of Mtb-specific precursor CD4 to Mtb-specific naive CD8 priming (fraction)")  # SBML parameter LNBlood_Wp4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_alfa <- fixed(360000); label("blood/LN total volume of blood within a host (uL)")  # SBML parameter LNBlood_alfa (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_xi1 <- fixed(0.0002); label("blood/LN blood influx of naive CD4 (1/day)")  # SBML parameter LNBlood_xi1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_xi10 <- fixed(0.0002); label("blood/LN blood influx of central-memory CD8 (1/day)")  # SBML parameter LNBlood_xi10 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_xi11 <- fixed(1.544); label("blood/LN blood efflux of central-memory CD8 (1/day)")  # SBML LNBlood_xi11; LHS uniform [1.12750003325008, 2.22333219530207] (paramRanges.csv)
    LNBlood_xi12 <- fixed(0.0001); label("blood/LN blood efflux of effector-memory CD8 (1/day)")  # SBML LNBlood_xi12; LHS log-uniform [1.219016e-06, 0.252148409657822] (paramRanges.csv)
    LNBlood_xi2 <- fixed(1.8288); label("blood/LN blood efflux of naive CD4 (1/day)")  # SBML LNBlood_xi2; LHS uniform [1.19942120598947, 2.5066406181568] (paramRanges.csv)
    LNBlood_xi3 <- fixed(0.0036); label("blood/LN xi3 (1/day)")  # SBML LNBlood_xi3; LHS log-uniform [0.000193723657, 2.60178660613959] (paramRanges.csv)
    LNBlood_xi4 <- fixed(0.0002); label("blood/LN blood influx of central-memory CD4 (1/day)")  # SBML parameter LNBlood_xi4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_xi5 <- fixed(1.7688); label("blood/LN blood efflux of central-memory CD4 (1/day)")  # SBML LNBlood_xi5; LHS uniform [1.07179023558477, 2.9185974043502] (paramRanges.csv)
    LNBlood_xi6 <- fixed(0.0124); label("blood/LN blood efflux of effector-memory CD4 (1/day)")  # SBML LNBlood_xi6; LHS log-uniform [0.001567576426, 29.2311196779589] (paramRanges.csv)
    LNBlood_xi7 <- fixed(0.0004); label("blood/LN blood influx of naive CD8 (1/day)")  # SBML parameter LNBlood_xi7 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LNBlood_xi8 <- fixed(4.5077); label("blood/LN blood efflux of naive CD8 (1/day)")  # SBML LNBlood_xi8; LHS uniform [1.16344829018074, 5.21407091188198] (paramRanges.csv)
    LNBlood_xi9 <- fixed(0.0028); label("blood/LN blood efflux of effector CD8 (1/day)")  # SBML LNBlood_xi9; LHS log-uniform [1.873495e-06, 0.249352806893861] (paramRanges.csv)
    Ln1_hs6 <- fixed(5534.1885); label("LN1 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML parameter Ln1_hs6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Ln2_hs6 <- fixed(1817.4265); label("LN2 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML parameter Ln2_hs6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Ln3_hs6 <- fixed(446.7823); label("LN3 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML parameter Ln3_hs6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Ln4_hs6 <- fixed(2039.9709); label("LN4 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML parameter Ln4_hs6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    Ln5_hs6 <- fixed(679.0932); label("LN5 half-saturation of granuloma T-cell recruitment from LN (count)")  # SBML parameter Ln5_hs6 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran1_xi3 <- fixed(22.3506); label("LN1 granuloma recruitment of granuloma CD4 T cells (1/day)")  # SBML parameter LymphGran1_xi3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran1_xi9 <- fixed(23.344); label("LN1 granuloma recruitment of granuloma CD8 T cells (1/day)")  # SBML parameter LymphGran1_xi9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran2_xi9 <- fixed(21.7815); label("LN2 granuloma recruitment of granuloma CD8 T cells (1/day)")  # SBML parameter LymphGran2_xi9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran3_xi3 <- fixed(21.9353); label("LN3 granuloma recruitment of granuloma CD4 T cells (1/day)")  # SBML parameter LymphGran3_xi3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran3_xi9 <- fixed(23.5965); label("LN3 granuloma recruitment of granuloma CD8 T cells (1/day)")  # SBML parameter LymphGran3_xi9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran4_xi3 <- fixed(23.2969); label("LN4 granuloma recruitment of granuloma CD4 T cells (1/day)")  # SBML parameter LymphGran4_xi3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran4_xi9 <- fixed(24.0636); label("LN4 granuloma recruitment of granuloma CD8 T cells (1/day)")  # SBML parameter LymphGran4_xi9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran5_xi3 <- fixed(18.5339); label("LN5 granuloma recruitment of granuloma CD4 T cells (1/day)")  # SBML parameter LymphGran5_xi3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    LymphGran5_xi9 <- fixed(22.8004); label("LN5 granuloma recruitment of granuloma CD8 T cells (1/day)")  # SBML parameter LymphGran5_xi9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran1_Power <- fixed(2); label("LN1 granuloma Hill exponent for infected-macrophage bursting (unitless)")  # SBML parameter lymphGran1_Power (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran1_alpha19 <- fixed(0.1252); label("LN1 granuloma growth of intracellular bacteria (1/day)")  # SBML lymphGran1_alpha19; LHS log-uniform [0.086734685485258, 1.3242290251026] (paramRanges.csv)
    lymphGran1_alpha20 <- fixed(0.1205); label("LN1 granuloma growth of extracellular bacteria (1/day)")  # SBML lymphGran1_alpha20; LHS uniform [0.025258221713547, 0.943192057117942] (paramRanges.csv)
    lymphGran1_alpha4a <- fixed(0.2082); label("LN1 granuloma recruitment of resting macrophages (1/day)")  # SBML lymphGran1_alpha4a; LHS uniform [0.085172780600394, 0.459594056964559] (paramRanges.csv)
    lymphGran1_c52 <- fixed(85586.6956); label("LN1 granuloma half-saturation of T-cell-induced infected-macrophage apoptosis (count)")  # SBML lymphGran1_c52; LHS log-uniform [51779, 1617700] (paramRanges.csv)
    lymphGran1_c8 <- fixed(3719.8738); label("LN1 granuloma half-saturation of extracellular and intracellular bacteria on resting-macrophage activation (count)")  # SBML lymphGran1_c8; LHS uniform [3644.38784001401, 8085.21066144214] (paramRanges.csv)
    lymphGran1_c9 <- fixed(2372.0993); label("LN1 granuloma half-saturation of extracellular bacteria on resting-macrophage infection (count)")  # SBML lymphGran1_c9; LHS uniform [1309.06226201589, 9190.02428179214] (paramRanges.csv)
    lymphGran1_cLnE4C <- fixed(5439.5765); label("LN1 granuloma half-saturation of granuloma CD4 T cells on infected-macrophage apoptosis (count)")  # SBML lymphGran1_cLnE4C; LHS log-uniform [45.2893, 1769800] (paramRanges.csv)
    lymphGran1_frac <- fixed(0.001); label("LN1 granuloma fraction of intracellular bacteria released by natural infected-macrophage death (fraction)")  # SBML lymphGran1_frac; LHS uniform [0.000941086537105443, 0.00110962731509978] (paramRanges.csv)
    lymphGran1_hs4 <- fixed(15825.2519); label("LN1 granuloma half-saturation of granuloma CD4 T cells on resting-macrophage activation (count)")  # SBML lymphGran1_hs4; LHS log-uniform [84.7976, 51000.3926] (paramRanges.csv)
    lymphGran1_k15 <- fixed(0.0326); label("LN1 granuloma activated-macrophage-mediated death of extracellular bacteria (1/day)")  # SBML lymphGran1_k15; LHS uniform [0.0069118638539087, 0.103172874865829] (paramRanges.csv)
    lymphGran1_k17 <- fixed(0.1403); label("LN1 granuloma bursting of infected macrophages (1/day)")  # SBML lymphGran1_k17; LHS uniform [0.0884341772503376, 0.238476392262075] (paramRanges.csv)
    lymphGran1_k18 <- fixed(0.0002); label("LN1 granuloma k18 (1/day)")  # SBML lymphGran1_k18; LHS uniform [7.26427355890686e-05, 0.00055057431754] (paramRanges.csv)
    lymphGran1_k2 <- fixed(2.1704); label("LN1 granuloma infection of resting macrophages (1/day)")  # SBML lymphGran1_k2; LHS uniform [0.135747206061326, 2.31337796357052] (paramRanges.csv)
    lymphGran1_k3 <- fixed(0.0384); label("LN1 granuloma activation of resting macrophages (1/day)")  # SBML lymphGran1_k3; LHS uniform [0.0343796277073228, 0.0454654090246505] (paramRanges.csv)
    lymphGran1_k52 <- fixed(2.6047); label("LN1 granuloma T-cell-mediated death of infected macrophages (1/day)")  # SBML lymphGran1_k52; LHS log-uniform [0.00954765055251136, 3.91063401575021] (paramRanges.csv)
    lymphGran1_muBE <- fixed(0); label("LN1 granuloma natural death of extracellular bacteria (1/day)")  # SBML lymphGran1_muBE; LHS uniform [4.10704433165878e-09, 7.40546790716227e-09] (paramRanges.csv)
    lymphGran1_muBI <- fixed(0.0001); label("LN1 granuloma natural death of intracellular bacteria (1/day)")  # SBML lymphGran1_muBI; LHS uniform [5.94769064123045e-05, 9.04238630880454e-05] (paramRanges.csv)
    lymphGran1_muMA <- fixed(0.0508); label("LN1 granuloma natural death of activated macrophages (1/day)")  # SBML lymphGran1_muMA; LHS uniform [0.05, 0.1] (paramRanges.csv)
    lymphGran1_muMI <- fixed(0.0038); label("LN1 granuloma natural death of infected macrophages (1/day)")  # SBML lymphGran1_muMI; LHS uniform [0.00296581731935906, 0.00379960996499806] (paramRanges.csv)
    lymphGran1_muMR <- fixed(0.0048); label("LN1 granuloma natural death of resting macrophages (1/day)")  # SBML lymphGran1_muMR; LHS uniform [0.00443263504756514, 0.00569590378858769] (paramRanges.csv)
    lymphGran1_n1 <- fixed(11.2892); label("LN1 granuloma carrying capacity of bacteria within an infected macrophage (count)")  # SBML lymphGran1_n1; LHS log-uniform [0.602752554136774, 2707.25449283041] (paramRanges.csv)
    lymphGran1_n2 <- fixed(10721376.4871); label("LN1 granuloma carrying capacity of resting macrophages (count)")  # SBML lymphGran1_n2; LHS uniform [8921047.56382618, 12032495.7382956] (paramRanges.csv)
    lymphGran1_n3 <- fixed(7508553.8299); label("LN1 granuloma carrying capacity of extracellular bacteria within LN granuloma (count)")  # SBML lymphGran1_n3; LHS uniform [692104.756382618, 9032495.7382956] (paramRanges.csv)
    lymphGran1_nfracc <- fixed(0.3092); label("LN1 granuloma fraction of intracellular bacteria released by T-cell killing of infected macrophages (fraction)")  # SBML lymphGran1_nfracc; LHS uniform [0.307464198533433, 0.789306841505857] (paramRanges.csv)
    lymphGran1_w1 <- fixed(0.5038); label("LN1 granuloma contribution of intracellular bacteria to resting-macrophage activation (fraction)")  # SBML lymphGran1_w1; LHS uniform [0.260138138928349, 0.563283974315711] (paramRanges.csv)
    lymphGran1_w2 <- fixed(0.8473); label("LN1 granuloma contribution of infected macrophages to resting-macrophage recruitment (fraction)")  # SBML lymphGran1_w2; LHS uniform [0.35720612745694, 1.17252790446081] (paramRanges.csv)
    lymphGran2_Power <- fixed(2); label("LN2 granuloma Hill exponent for infected-macrophage bursting (unitless)")  # SBML parameter lymphGran2_Power (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran2_alpha19 <- fixed(0.092); label("LN2 granuloma growth of intracellular bacteria (1/day)")  # SBML lymphGran2_alpha19; LHS log-uniform [0.086734685485258, 1.3242290251026] (paramRanges.csv)
    lymphGran2_alpha20 <- fixed(0.9183); label("LN2 granuloma growth of extracellular bacteria (1/day)")  # SBML lymphGran2_alpha20; LHS uniform [0.025258221713547, 0.943192057117942] (paramRanges.csv)
    lymphGran2_alpha4a <- fixed(0.1625); label("LN2 granuloma recruitment of resting macrophages (1/day)")  # SBML lymphGran2_alpha4a; LHS uniform [0.085172780600394, 0.459594056964559] (paramRanges.csv)
    lymphGran2_c52 <- fixed(254685.0759); label("LN2 granuloma half-saturation of T-cell-induced infected-macrophage apoptosis (count)")  # SBML lymphGran2_c52; LHS log-uniform [51779, 1617700] (paramRanges.csv)
    lymphGran2_c8 <- fixed(5494.9939); label("LN2 granuloma half-saturation of extracellular and intracellular bacteria on resting-macrophage activation (count)")  # SBML lymphGran2_c8; LHS uniform [3644.38784001401, 8085.21066144214] (paramRanges.csv)
    lymphGran2_c9 <- fixed(3201.3863); label("LN2 granuloma half-saturation of extracellular bacteria on resting-macrophage infection (count)")  # SBML lymphGran2_c9; LHS uniform [1309.06226201589, 9190.02428179214] (paramRanges.csv)
    lymphGran2_cLnE4C <- fixed(362.0857); label("LN2 granuloma half-saturation of granuloma CD4 T cells on infected-macrophage apoptosis (count)")  # SBML lymphGran2_cLnE4C; LHS log-uniform [45.2893, 1769800] (paramRanges.csv)
    lymphGran2_frac <- fixed(0.001); label("LN2 granuloma fraction of intracellular bacteria released by natural infected-macrophage death (fraction)")  # SBML lymphGran2_frac; LHS uniform [0.000941086537105443, 0.00110962731509978] (paramRanges.csv)
    lymphGran2_hs4 <- fixed(5531.6482); label("LN2 granuloma half-saturation of granuloma CD4 T cells on resting-macrophage activation (count)")  # SBML lymphGran2_hs4; LHS log-uniform [84.7976, 51000.3926] (paramRanges.csv)
    lymphGran2_k15 <- fixed(0.0496); label("LN2 granuloma activated-macrophage-mediated death of extracellular bacteria (1/day)")  # SBML lymphGran2_k15; LHS uniform [0.0069118638539087, 0.103172874865829] (paramRanges.csv)
    lymphGran2_k17 <- fixed(0.1903); label("LN2 granuloma bursting of infected macrophages (1/day)")  # SBML lymphGran2_k17; LHS uniform [0.0884341772503376, 0.238476392262075] (paramRanges.csv)
    lymphGran2_k18 <- fixed(0.0005); label("LN2 granuloma k18 (1/day)")  # SBML lymphGran2_k18; LHS uniform [7.26427355890686e-05, 0.00055057431754] (paramRanges.csv)
    lymphGran2_k2 <- fixed(2.2496); label("LN2 granuloma infection of resting macrophages (1/day)")  # SBML lymphGran2_k2; LHS uniform [0.135747206061326, 2.31337796357052] (paramRanges.csv)
    lymphGran2_k3 <- fixed(0.0421); label("LN2 granuloma activation of resting macrophages (1/day)")  # SBML lymphGran2_k3; LHS uniform [0.0343796277073228, 0.0454654090246505] (paramRanges.csv)
    lymphGran2_k52 <- fixed(0.1186); label("LN2 granuloma T-cell-mediated death of infected macrophages (1/day)")  # SBML lymphGran2_k52; LHS log-uniform [0.00954765055251136, 3.91063401575021] (paramRanges.csv)
    lymphGran2_muBE <- fixed(0); label("LN2 granuloma natural death of extracellular bacteria (1/day)")  # SBML lymphGran2_muBE; LHS uniform [4.10704433165878e-09, 7.40546790716227e-09] (paramRanges.csv)
    lymphGran2_muBI <- fixed(0.0001); label("LN2 granuloma natural death of intracellular bacteria (1/day)")  # SBML lymphGran2_muBI; LHS uniform [5.94769064123045e-05, 9.04238630880454e-05] (paramRanges.csv)
    lymphGran2_muMA <- fixed(0.0901); label("LN2 granuloma natural death of activated macrophages (1/day)")  # SBML lymphGran2_muMA; LHS uniform [0.05, 0.1] (paramRanges.csv)
    lymphGran2_muMI <- fixed(0.0038); label("LN2 granuloma natural death of infected macrophages (1/day)")  # SBML lymphGran2_muMI; LHS uniform [0.00296581731935906, 0.00379960996499806] (paramRanges.csv)
    lymphGran2_muMR <- fixed(0.0048); label("LN2 granuloma natural death of resting macrophages (1/day)")  # SBML lymphGran2_muMR; LHS uniform [0.00443263504756514, 0.00569590378858769] (paramRanges.csv)
    lymphGran2_n1 <- fixed(2.4172); label("LN2 granuloma carrying capacity of bacteria within an infected macrophage (count)")  # SBML lymphGran2_n1; LHS log-uniform [0.602752554136774, 2707.25449283041] (paramRanges.csv)
    lymphGran2_n2 <- fixed(10096909.454); label("LN2 granuloma carrying capacity of resting macrophages (count)")  # SBML lymphGran2_n2; LHS uniform [8921047.56382618, 12032495.7382956] (paramRanges.csv)
    lymphGran2_n3 <- fixed(7087932.8698); label("LN2 granuloma carrying capacity of extracellular bacteria within LN granuloma (count)")  # SBML lymphGran2_n3; LHS uniform [692104.756382618, 9032495.7382956] (paramRanges.csv)
    lymphGran2_nfracc <- fixed(0.7469); label("LN2 granuloma fraction of intracellular bacteria released by T-cell killing of infected macrophages (fraction)")  # SBML lymphGran2_nfracc; LHS uniform [0.307464198533433, 0.789306841505857] (paramRanges.csv)
    lymphGran2_w1 <- fixed(0.3309); label("LN2 granuloma contribution of intracellular bacteria to resting-macrophage activation (fraction)")  # SBML lymphGran2_w1; LHS uniform [0.260138138928349, 0.563283974315711] (paramRanges.csv)
    lymphGran2_w2 <- fixed(0.7422); label("LN2 granuloma contribution of infected macrophages to resting-macrophage recruitment (fraction)")  # SBML lymphGran2_w2; LHS uniform [0.35720612745694, 1.17252790446081] (paramRanges.csv)
    lymphGran3_Power <- fixed(2); label("LN3 granuloma Hill exponent for infected-macrophage bursting (unitless)")  # SBML parameter lymphGran3_Power (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_alpha19 <- fixed(0.3469); label("LN3 granuloma growth of intracellular bacteria (1/day)")  # SBML parameter lymphGran3_alpha19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_alpha20 <- fixed(0.4803); label("LN3 granuloma growth of extracellular bacteria (1/day)")  # SBML parameter lymphGran3_alpha20 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_alpha4a <- fixed(0.2278); label("LN3 granuloma recruitment of resting macrophages (1/day)")  # SBML parameter lymphGran3_alpha4a (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_c52 <- fixed(89248.4076); label("LN3 granuloma half-saturation of T-cell-induced infected-macrophage apoptosis (count)")  # SBML parameter lymphGran3_c52 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_c8 <- fixed(7251.6505); label("LN3 granuloma half-saturation of extracellular and intracellular bacteria on resting-macrophage activation (count)")  # SBML parameter lymphGran3_c8 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_c9 <- fixed(5264.1875); label("LN3 granuloma half-saturation of extracellular bacteria on resting-macrophage infection (count)")  # SBML parameter lymphGran3_c9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_cLnE4C <- fixed(631.3); label("LN3 granuloma half-saturation of granuloma CD4 T cells on infected-macrophage apoptosis (count)")  # SBML parameter lymphGran3_cLnE4C (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_frac <- fixed(0.001); label("LN3 granuloma fraction of intracellular bacteria released by natural infected-macrophage death (fraction)")  # SBML parameter lymphGran3_frac (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_hs4 <- fixed(24299.2864); label("LN3 granuloma half-saturation of granuloma CD4 T cells on resting-macrophage activation (count)")  # SBML parameter lymphGran3_hs4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_k15 <- fixed(0.0417); label("LN3 granuloma activated-macrophage-mediated death of extracellular bacteria (1/day)")  # SBML parameter lymphGran3_k15 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_k17 <- fixed(0.2247); label("LN3 granuloma bursting of infected macrophages (1/day)")  # SBML parameter lymphGran3_k17 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_k18 <- fixed(0.0001); label("LN3 granuloma k18 (1/day)")  # SBML parameter lymphGran3_k18 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_k2 <- fixed(1.282); label("LN3 granuloma infection of resting macrophages (1/day)")  # SBML parameter lymphGran3_k2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_k3 <- fixed(0.0346); label("LN3 granuloma activation of resting macrophages (1/day)")  # SBML parameter lymphGran3_k3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_k52 <- fixed(0.0464); label("LN3 granuloma T-cell-mediated death of infected macrophages (1/day)")  # SBML parameter lymphGran3_k52 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_muBE <- fixed(0); label("LN3 granuloma natural death of extracellular bacteria (1/day)")  # SBML parameter lymphGran3_muBE (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_muBI <- fixed(0.0001); label("LN3 granuloma natural death of intracellular bacteria (1/day)")  # SBML parameter lymphGran3_muBI (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_muMA <- fixed(0.0849); label("LN3 granuloma natural death of activated macrophages (1/day)")  # SBML parameter lymphGran3_muMA (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_muMI <- fixed(0.0035); label("LN3 granuloma natural death of infected macrophages (1/day)")  # SBML parameter lymphGran3_muMI (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_muMR <- fixed(0.0051); label("LN3 granuloma natural death of resting macrophages (1/day)")  # SBML parameter lymphGran3_muMR (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_n1 <- fixed(17.7856); label("LN3 granuloma carrying capacity of bacteria within an infected macrophage (count)")  # SBML parameter lymphGran3_n1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_n2 <- fixed(10970611.7792); label("LN3 granuloma carrying capacity of resting macrophages (count)")  # SBML parameter lymphGran3_n2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_n3 <- fixed(7347740.2438); label("LN3 granuloma carrying capacity of extracellular bacteria within LN granuloma (count)")  # SBML parameter lymphGran3_n3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_nfracc <- fixed(0.58); label("LN3 granuloma fraction of intracellular bacteria released by T-cell killing of infected macrophages (fraction)")  # SBML parameter lymphGran3_nfracc (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_w1 <- fixed(0.3424); label("LN3 granuloma contribution of intracellular bacteria to resting-macrophage activation (fraction)")  # SBML parameter lymphGran3_w1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran3_w2 <- fixed(0.858); label("LN3 granuloma contribution of infected macrophages to resting-macrophage recruitment (fraction)")  # SBML parameter lymphGran3_w2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_Power <- fixed(2); label("LN4 granuloma Hill exponent for infected-macrophage bursting (unitless)")  # SBML parameter lymphGran4_Power (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_alpha19 <- fixed(0.5959); label("LN4 granuloma growth of intracellular bacteria (1/day)")  # SBML parameter lymphGran4_alpha19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_alpha20 <- fixed(0.3965); label("LN4 granuloma growth of extracellular bacteria (1/day)")  # SBML parameter lymphGran4_alpha20 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_alpha4a <- fixed(0.3493); label("LN4 granuloma recruitment of resting macrophages (1/day)")  # SBML parameter lymphGran4_alpha4a (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_c52 <- fixed(99328.6963); label("LN4 granuloma half-saturation of T-cell-induced infected-macrophage apoptosis (count)")  # SBML parameter lymphGran4_c52 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_c8 <- fixed(3790.723); label("LN4 granuloma half-saturation of extracellular and intracellular bacteria on resting-macrophage activation (count)")  # SBML parameter lymphGran4_c8 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_c9 <- fixed(4976.7879); label("LN4 granuloma half-saturation of extracellular bacteria on resting-macrophage infection (count)")  # SBML parameter lymphGran4_c9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_cLnE4C <- fixed(1940.2381); label("LN4 granuloma half-saturation of granuloma CD4 T cells on infected-macrophage apoptosis (count)")  # SBML parameter lymphGran4_cLnE4C (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_frac <- fixed(0.001); label("LN4 granuloma fraction of intracellular bacteria released by natural infected-macrophage death (fraction)")  # SBML parameter lymphGran4_frac (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_hs4 <- fixed(9599.7514); label("LN4 granuloma half-saturation of granuloma CD4 T cells on resting-macrophage activation (count)")  # SBML parameter lymphGran4_hs4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_k15 <- fixed(0.0734); label("LN4 granuloma activated-macrophage-mediated death of extracellular bacteria (1/day)")  # SBML parameter lymphGran4_k15 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_k17 <- fixed(0.1404); label("LN4 granuloma bursting of infected macrophages (1/day)")  # SBML parameter lymphGran4_k17 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_k18 <- fixed(0.0003); label("LN4 granuloma k18 (1/day)")  # SBML parameter lymphGran4_k18 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_k2 <- fixed(0.1873); label("LN4 granuloma infection of resting macrophages (1/day)")  # SBML parameter lymphGran4_k2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_k3 <- fixed(0.0356); label("LN4 granuloma activation of resting macrophages (1/day)")  # SBML parameter lymphGran4_k3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_k52 <- fixed(0.0453); label("LN4 granuloma T-cell-mediated death of infected macrophages (1/day)")  # SBML parameter lymphGran4_k52 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_muBE <- fixed(0); label("LN4 granuloma natural death of extracellular bacteria (1/day)")  # SBML parameter lymphGran4_muBE (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_muBI <- fixed(0.0001); label("LN4 granuloma natural death of intracellular bacteria (1/day)")  # SBML parameter lymphGran4_muBI (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_muMA <- fixed(0.0599); label("LN4 granuloma natural death of activated macrophages (1/day)")  # SBML parameter lymphGran4_muMA (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_muMI <- fixed(0.003); label("LN4 granuloma natural death of infected macrophages (1/day)")  # SBML parameter lymphGran4_muMI (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_muMR <- fixed(0.0049); label("LN4 granuloma natural death of resting macrophages (1/day)")  # SBML parameter lymphGran4_muMR (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_n1 <- fixed(3.4311); label("LN4 granuloma carrying capacity of bacteria within an infected macrophage (count)")  # SBML parameter lymphGran4_n1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_n2 <- fixed(10195005.9457); label("LN4 granuloma carrying capacity of resting macrophages (count)")  # SBML parameter lymphGran4_n2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_n3 <- fixed(758073.6537); label("LN4 granuloma carrying capacity of extracellular bacteria within LN granuloma (count)")  # SBML parameter lymphGran4_n3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_nfracc <- fixed(0.6705); label("LN4 granuloma fraction of intracellular bacteria released by T-cell killing of infected macrophages (fraction)")  # SBML parameter lymphGran4_nfracc (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_w1 <- fixed(0.2817); label("LN4 granuloma contribution of intracellular bacteria to resting-macrophage activation (fraction)")  # SBML parameter lymphGran4_w1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran4_w2 <- fixed(0.7628); label("LN4 granuloma contribution of infected macrophages to resting-macrophage recruitment (fraction)")  # SBML parameter lymphGran4_w2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_Power <- fixed(2); label("LN5 granuloma Hill exponent for infected-macrophage bursting (unitless)")  # SBML parameter lymphGran5_Power (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_alpha19 <- fixed(0.8579); label("LN5 granuloma growth of intracellular bacteria (1/day)")  # SBML parameter lymphGran5_alpha19 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_alpha20 <- fixed(0.5617); label("LN5 granuloma growth of extracellular bacteria (1/day)")  # SBML parameter lymphGran5_alpha20 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_alpha4a <- fixed(0.2007); label("LN5 granuloma recruitment of resting macrophages (1/day)")  # SBML parameter lymphGran5_alpha4a (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_c52 <- fixed(895394.1291); label("LN5 granuloma half-saturation of T-cell-induced infected-macrophage apoptosis (count)")  # SBML parameter lymphGran5_c52 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_c8 <- fixed(5098.4412); label("LN5 granuloma half-saturation of extracellular and intracellular bacteria on resting-macrophage activation (count)")  # SBML parameter lymphGran5_c8 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_c9 <- fixed(8313.7418); label("LN5 granuloma half-saturation of extracellular bacteria on resting-macrophage infection (count)")  # SBML parameter lymphGran5_c9 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_cLnE4C <- fixed(407660.2859); label("LN5 granuloma half-saturation of granuloma CD4 T cells on infected-macrophage apoptosis (count)")  # SBML parameter lymphGran5_cLnE4C (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_frac <- fixed(0.001); label("LN5 granuloma fraction of intracellular bacteria released by natural infected-macrophage death (fraction)")  # SBML parameter lymphGran5_frac (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_hs4 <- fixed(2739.6891); label("LN5 granuloma half-saturation of granuloma CD4 T cells on resting-macrophage activation (count)")  # SBML parameter lymphGran5_hs4 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_k15 <- fixed(0.0367); label("LN5 granuloma activated-macrophage-mediated death of extracellular bacteria (1/day)")  # SBML parameter lymphGran5_k15 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_k17 <- fixed(0.1989); label("LN5 granuloma bursting of infected macrophages (1/day)")  # SBML parameter lymphGran5_k17 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_k18 <- fixed(0.0002); label("LN5 granuloma k18 (1/day)")  # SBML parameter lymphGran5_k18 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_k2 <- fixed(1.2293); label("LN5 granuloma infection of resting macrophages (1/day)")  # SBML parameter lymphGran5_k2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_k3 <- fixed(0.0392); label("LN5 granuloma activation of resting macrophages (1/day)")  # SBML parameter lymphGran5_k3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_k52 <- fixed(0.1829); label("LN5 granuloma T-cell-mediated death of infected macrophages (1/day)")  # SBML parameter lymphGran5_k52 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_muBE <- fixed(0); label("LN5 granuloma natural death of extracellular bacteria (1/day)")  # SBML parameter lymphGran5_muBE (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_muBI <- fixed(0.0001); label("LN5 granuloma natural death of intracellular bacteria (1/day)")  # SBML parameter lymphGran5_muBI (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_muMA <- fixed(0.0857); label("LN5 granuloma natural death of activated macrophages (1/day)")  # SBML parameter lymphGran5_muMA (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_muMI <- fixed(0.0031); label("LN5 granuloma natural death of infected macrophages (1/day)")  # SBML parameter lymphGran5_muMI (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_muMR <- fixed(0.0049); label("LN5 granuloma natural death of resting macrophages (1/day)")  # SBML parameter lymphGran5_muMR (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_n1 <- fixed(23.5578); label("LN5 granuloma carrying capacity of bacteria within an infected macrophage (count)")  # SBML parameter lymphGran5_n1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_n2 <- fixed(11299832.2311); label("LN5 granuloma carrying capacity of resting macrophages (count)")  # SBML parameter lymphGran5_n2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_n3 <- fixed(2039303.6695); label("LN5 granuloma carrying capacity of extracellular bacteria within LN granuloma (count)")  # SBML parameter lymphGran5_n3 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_nfracc <- fixed(0.6117); label("LN5 granuloma fraction of intracellular bacteria released by T-cell killing of infected macrophages (fraction)")  # SBML parameter lymphGran5_nfracc (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_w1 <- fixed(0.4228); label("LN5 granuloma contribution of intracellular bacteria to resting-macrophage activation (fraction)")  # SBML parameter lymphGran5_w1 (deposit LN_Blood_coupled_ODEs_SBML.xml)
    lymphGran5_w2 <- fixed(0.9366); label("LN5 granuloma contribution of infected macrophages to resting-macrophage recruitment (fraction)")  # SBML parameter lymphGran5_w2 (deposit LN_Blood_coupled_ODEs_SBML.xml)
  })

  model({
    # ============ algebraic assignments (SBML assignmentRules, APC forcing,
    #              and reconstructed granuloma fluxes), topologically ordered ============
    # APC(t)/5 per LN (external forcing covariate apc); granuloma bacterial fluxes
    # ICGrowth/MiBurst*/MiKill*/BEApopTcell reconstructed from S1 Appendix sec 3
    # (Hill exponent Power=2), verified vs the SBML intact infection/death terms.
    Ln1APC <- apc/5  # APC forcing (S1 Appendix sec 2)
    Ln2APC <- apc/5  # APC forcing (S1 Appendix sec 2)
    Ln3APC <- apc/5  # APC forcing (S1 Appendix sec 2)
    Ln4APC <- apc/5  # APC forcing (S1 Appendix sec 2)
    Ln5APC <- apc/5  # APC forcing (S1 Appendix sec 2)
    BlCM4Cprime <- (((((((((((((((((((((0 + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln1CM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln2CM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln3CM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln4CM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln5CM4C)))) - (((LNBlood_xi4) * (BlCM4C))))) - (((LNBlood_xi4) * (BlCM4C))))) - (((LNBlood_xi4) * (BlCM4C))))) - (((LNBlood_xi4) * (BlCM4C))))) - (((LNBlood_xi4) * (BlCM4C))))) - (((LN1_k8) * (BlCM4C) * (((Ln1APC) / ((Ln1APC + LN1_hs8)))))))) - (((LN2_k8) * (BlCM4C) * (((Ln2APC) / ((Ln2APC + LN2_hs8)))))))) - (((LN3_k8) * (BlCM4C) * (((Ln3APC) / ((Ln3APC + LN3_hs8)))))))) - (((LN4_k8) * (BlCM4C) * (((Ln4APC) / ((Ln4APC + LN4_hs8)))))))) - (((LN5_k8) * (BlCM4C) * (((Ln5APC) / ((Ln5APC + LN5_hs8)))))))  # d/dt(BlCM4C) RHS (SBML assignmentRule)
    BlCM4NCprime <- (((((((((((((((((((((0 + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln1CM4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln2CM4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln3CM4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln4CM4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi5) * (Ln5CM4NC)))) - (((LNBlood_xi4) * (BlCM4NC))))) - (((LNBlood_xi4) * (BlCM4NC))))) - (((LNBlood_xi4) * (BlCM4NC))))) - (((LNBlood_xi4) * (BlCM4NC))))) - (((LNBlood_xi4) * (BlCM4NC))))) - (((LN1_k8) * (BlCM4NC) * (((Ln1APC) / ((Ln1APC + LN1_hs8)))))))) - (((LN2_k8) * (BlCM4NC) * (((Ln2APC) / ((Ln2APC + LN2_hs8)))))))) - (((LN3_k8) * (BlCM4NC) * (((Ln3APC) / ((Ln3APC + LN3_hs8)))))))) - (((LN4_k8) * (BlCM4NC) * (((Ln4APC) / ((Ln4APC + LN4_hs8)))))))) - (((LN5_k8) * (BlCM4NC) * (((Ln5APC) / ((Ln5APC + LN5_hs8)))))))  # d/dt(BlCM4NC) RHS (SBML assignmentRule)
    BlCM8Cprime <- (((((((((((((((((((((0 + ((((1) / (LNBlood_alfa))) * (LNBlood_xi11) * ((Ln1CM8C + Ln2CM8C + Ln3CM8C + Ln4CM8C + Ln5CM8C))))) - (((LNBlood_xi10) * (BlCM8C))))) - (((LNBlood_xi10) * (BlCM8C))))) - (((LNBlood_xi10) * (BlCM8C))))) - (((LNBlood_xi10) * (BlCM8C))))) - (((LNBlood_xi10) * (BlCM8C))))) - (((LN1_k17) * (BlCM8C) * (((Ln1APC) / ((Ln1APC + LN1_hs17)))))))) - (((LN2_k17) * (BlCM8C) * (((Ln2APC) / ((Ln2APC + LN2_hs17)))))))) - (((LN3_k17) * (BlCM8C) * (((Ln3APC) / ((Ln3APC + LN3_hs17)))))))) - (((LN4_k17) * (BlCM8C) * (((Ln4APC) / ((Ln4APC + LN4_hs17)))))))) - (((LN5_k17) * (BlCM8C) * (((Ln5APC) / ((Ln5APC + LN5_hs17)))))))  # d/dt(BlCM8C) RHS (SBML assignmentRule)
    BlCM8NCprime <- (((((((((((((((((((((0 + ((((1) / (LNBlood_alfa))) * (LNBlood_xi11) * (Ln1CM8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi11) * (Ln2CM8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi11) * (Ln3CM8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi11) * (Ln4CM8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi11) * (Ln5CM8NC)))) - (((LNBlood_xi10) * (BlCM8NC))))) - (((LNBlood_xi10) * (BlCM8NC))))) - (((LNBlood_xi10) * (BlCM8NC))))) - (((LNBlood_xi10) * (BlCM8NC))))) - (((LNBlood_xi10) * (BlCM8NC))))) - (((LN1_k17) * (BlCM8NC) * (((Ln1APC) / ((Ln1APC + LN1_hs17)))))))) - (((LN2_k17) * (BlCM8NC) * (((Ln2APC) / ((Ln2APC + LN2_hs17)))))))) - (((LN3_k17) * (BlCM8NC) * (((Ln3APC) / ((Ln3APC + LN3_hs17)))))))) - (((LN4_k17) * (BlCM8NC) * (((Ln4APC) / ((Ln4APC + LN4_hs17)))))))) - (((LN5_k17) * (BlCM8NC) * (((Ln5APC) / ((Ln5APC + LN5_hs17)))))))  # d/dt(BlCM8NC) RHS (SBML assignmentRule)
    lymphGran1MacsSat <- (((((lymphGran1_w2) * (Ln1MI)) + Ln1MA)) / ((((lymphGran1_w2) * (Ln1MI)) + Ln1MA + Ln1_hs6)))  # SBML assignmentRule
    Ln1E4Effluxprime <- ((((1) - (lymphGran1MacsSat))) * (LNBlood_xi3) * (Ln1E4C))  # d/dt(Ln1E4Efflux) RHS (SBML assignmentRule)
    lymphGran2MacsSat <- (((((lymphGran2_w2) * (Ln2MI)) + Ln2MA)) / ((((lymphGran2_w2) * (Ln2MI)) + Ln2MA + Ln2_hs6)))  # SBML assignmentRule
    Ln2E4Effluxprime <- ((((1) - (lymphGran2MacsSat))) * (LNBlood_xi3) * (Ln2E4C))  # d/dt(Ln2E4Efflux) RHS (SBML assignmentRule)
    lymphGran3MacsSat <- (((((lymphGran3_w2) * (Ln3MI)) + Ln3MA)) / ((((lymphGran3_w2) * (Ln3MI)) + Ln3MA + Ln3_hs6)))  # SBML assignmentRule
    Ln3E4Effluxprime <- ((((1) - (lymphGran3MacsSat))) * (LNBlood_xi3) * (Ln3E4C))  # d/dt(Ln3E4Efflux) RHS (SBML assignmentRule)
    lymphGran4MacsSat <- (((((lymphGran4_w2) * (Ln4MI)) + Ln4MA)) / ((((lymphGran4_w2) * (Ln4MI)) + Ln4MA + Ln4_hs6)))  # SBML assignmentRule
    Ln4E4Effluxprime <- ((((1) - (lymphGran4MacsSat))) * (LNBlood_xi3) * (Ln4E4C))  # d/dt(Ln4E4Efflux) RHS (SBML assignmentRule)
    lymphGran5MacsSat <- (((((lymphGran5_w2) * (Ln5MI)) + Ln5MA)) / ((((lymphGran5_w2) * (Ln5MI)) + Ln5MA + Ln5_hs6)))  # SBML assignmentRule
    Ln5E4Effluxprime <- ((((1) - (lymphGran5MacsSat))) * (LNBlood_xi3) * (Ln5E4C))  # d/dt(Ln5E4Efflux) RHS (SBML assignmentRule)
    BlE4Cprime <- (((((0 + ((((1) / (LNBlood_alfa))) * (Ln1E4Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln2E4Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln3E4Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln4E4Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln5E4Effluxprime)))) - (((Blood_mu1) * (BlE4C))))) - (((Blood_xiE4C) * (BlE4C))))  # d/dt(BlE4C) RHS (SBML assignmentRule)
    BlE4NCprime <- (((0 + Blood_Senc4)) - (((Blood_mu1) * (BlE4NC))))  # d/dt(BlE4NC) RHS (SBML assignmentRule)
    Ln1E8Effluxprime <- ((((1) - (lymphGran1MacsSat))) * (LNBlood_xi9) * (Ln1E8C))  # d/dt(Ln1E8Efflux) RHS (SBML assignmentRule)
    Ln2E8Effluxprime <- ((((1) - (lymphGran2MacsSat))) * (LNBlood_xi9) * (Ln2E8C))  # d/dt(Ln2E8Efflux) RHS (SBML assignmentRule)
    Ln3E8Effluxprime <- ((((1) - (lymphGran3MacsSat))) * (LNBlood_xi9) * (Ln3E8C))  # d/dt(Ln3E8Efflux) RHS (SBML assignmentRule)
    Ln4E8Effluxprime <- ((((1) - (lymphGran4MacsSat))) * (LNBlood_xi9) * (Ln4E8C))  # d/dt(Ln4E8Efflux) RHS (SBML assignmentRule)
    Ln5E8Effluxprime <- ((((1) - (lymphGran5MacsSat))) * (LNBlood_xi9) * (Ln5E8C))  # d/dt(Ln5E8Efflux) RHS (SBML assignmentRule)
    BlE8Cprime <- (((((0 + ((((1) / (LNBlood_alfa))) * (Ln1E8Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln2E8Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln3E8Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln4E8Effluxprime)) + ((((1) / (LNBlood_alfa))) * (Ln5E8Effluxprime)))) - (((Blood_mu3) * (BlE8C))))) - (((Blood_xiE8C) * (BlE8C))))  # d/dt(BlE8C) RHS (SBML assignmentRule)
    BlE8NCprime <- (((0 + Blood_Senc8)) - (((Blood_mu3) * (BlE8NC))))  # d/dt(BlE8NC) RHS (SBML assignmentRule)
    BlEM4Cprime <- (((((0 + ((((1) / (LNBlood_alfa))) * (LNBlood_xi6) * (Ln1EM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi6) * (Ln2EM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi6) * (Ln3EM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi6) * (Ln4EM4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi6) * (Ln5EM4C)))) - (((Blood_mu2) * (BlEM4C))))) - (((Blood_xiEM4C) * (BlEM4C))))  # d/dt(BlEM4C) RHS (SBML assignmentRule)
    BlEM4NCprime <- (((0 + Blood_Semnc4)) - (((Blood_mu2) * (BlEM4NC))))  # d/dt(BlEM4NC) RHS (SBML assignmentRule)
    BlEM8Cprime <- (((((0 + ((((1) / (LNBlood_alfa))) * (LNBlood_xi12) * (Ln1EM8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi12) * (Ln2EM8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi12) * (Ln3EM8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi12) * (Ln4EM8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi12) * (Ln5EM8C)))) - (((Blood_mu4) * (BlEM8C))))) - (((Blood_xiEM8C) * (BlEM8C))))  # d/dt(BlEM8C) RHS (SBML assignmentRule)
    BlEM8NCprime <- (((0 + Blood_Semnc8)) - (((Blood_mu4) * (BlEM8NC))))  # d/dt(BlEM8NC) RHS (SBML assignmentRule)
    BlN4Cprime <- (((((((((((((((((((((((0 + ((Blood_lambda) * (Blood_Sn4)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln1N4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln2N4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln3N4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln4N4C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln5N4C)))) - (((LNBlood_xi1) * (BlN4C))))) - (((LNBlood_xi1) * (BlN4C))))) - (((LNBlood_xi1) * (BlN4C))))) - (((LNBlood_xi1) * (BlN4C))))) - (((LNBlood_xi1) * (BlN4C))))) - (((LN1_k1) * (BlN4C) * (((Ln1APC) / ((Ln1APC + LN1_hs1)))))))) - (((LN2_k1) * (BlN4C) * (((Ln2APC) / ((Ln2APC + LN2_hs1)))))))) - (((LN3_k1) * (BlN4C) * (((Ln3APC) / ((Ln3APC + LN3_hs1)))))))) - (((LN4_k1) * (BlN4C) * (((Ln4APC) / ((Ln4APC + LN4_hs1)))))))) - (((LN5_k1) * (BlN4C) * (((Ln5APC) / ((Ln5APC + LN5_hs1)))))))) - (((Blood_mu8) * (BlN4C))))  # d/dt(BlN4C) RHS (SBML assignmentRule)
    BlN4NCprime <- (((((((((((((((((((((((0 + ((((1) - (Blood_lambda))) * (Blood_Sn4)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln1N4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln2N4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln3N4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln4N4NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi2) * (Ln5N4NC)))) - (((LNBlood_xi1) * (BlN4NC))))) - (((LNBlood_xi1) * (BlN4NC))))) - (((LNBlood_xi1) * (BlN4NC))))) - (((LNBlood_xi1) * (BlN4NC))))) - (((LNBlood_xi1) * (BlN4NC))))) - (((LN1_k1) * (BlN4NC) * (((Ln1APC) / ((Ln1APC + LN1_hs1)))))))) - (((LN2_k1) * (BlN4NC) * (((Ln2APC) / ((Ln2APC + LN2_hs1)))))))) - (((LN3_k1) * (BlN4NC) * (((Ln3APC) / ((Ln3APC + LN3_hs1)))))))) - (((LN4_k1) * (BlN4NC) * (((Ln4APC) / ((Ln4APC + LN4_hs1)))))))) - (((LN5_k1) * (BlN4NC) * (((Ln5APC) / ((Ln5APC + LN5_hs1)))))))) - (((Blood_mu8) * (BlN4NC))))  # d/dt(BlN4NC) RHS (SBML assignmentRule)
    BlN8Cprime <- (((((((((((((((((((((((0 + ((Blood_lambda) * (Blood_Sn8)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln1N8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln2N8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln3N8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln4N8C)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln5N8C)))) - (((LN1_k10) * (BlN8C) * (((Ln1APC) / ((Ln1APC + LN1_hs10)))))))) - (((LN2_k10) * (BlN8C) * (((Ln2APC) / ((Ln2APC + LN2_hs10)))))))) - (((LN3_k10) * (BlN8C) * (((Ln3APC) / ((Ln3APC + LN3_hs10)))))))) - (((LN4_k10) * (BlN8C) * (((Ln4APC) / ((Ln4APC + LN4_hs10)))))))) - (((LN5_k10) * (BlN8C) * (((Ln5APC) / ((Ln5APC + LN5_hs10)))))))) - (((LNBlood_xi7) * (BlN8C))))) - (((LNBlood_xi7) * (BlN8C))))) - (((LNBlood_xi7) * (BlN8C))))) - (((LNBlood_xi7) * (BlN8C))))) - (((LNBlood_xi7) * (BlN8C))))) - (((Blood_mu9) * (BlN8C))))  # d/dt(BlN8C) RHS (SBML assignmentRule)
    BlN8NCprime <- (((((((((((((((((((((((0 + ((((1) - (Blood_lambda))) * (Blood_Sn8)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln1N8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln2N8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln3N8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln4N8NC)) + ((((1) / (LNBlood_alfa))) * (LNBlood_xi8) * (Ln5N8NC)))) - (((LNBlood_xi7) * (BlN8NC))))) - (((LNBlood_xi7) * (BlN8NC))))) - (((LNBlood_xi7) * (BlN8NC))))) - (((LNBlood_xi7) * (BlN8NC))))) - (((LNBlood_xi7) * (BlN8NC))))) - (((LN1_k10) * (BlN8NC) * (((Ln1APC) / ((Ln1APC + LN1_hs10)))))))) - (((LN2_k10) * (BlN8NC) * (((Ln2APC) / ((Ln2APC + LN2_hs10)))))))) - (((LN3_k10) * (BlN8NC) * (((Ln3APC) / ((Ln3APC + LN3_hs10)))))))) - (((LN4_k10) * (BlN8NC) * (((Ln4APC) / ((Ln4APC + LN4_hs10)))))))) - (((LN5_k10) * (BlN8NC) * (((Ln5APC) / ((Ln5APC + LN5_hs10)))))))) - (((Blood_mu9) * (BlN8NC))))  # d/dt(BlN8NC) RHS (SBML assignmentRule)
    Ln1BEApopTcell <- (lymphGran1_k52)*(lymphGran1_nfracc)*(Ln1BI)*((((Ln1G8C)*((Ln1G4C)/((Ln1G4C)+(lymphGran1_cLnE4C))) + (lymphGran1_w1)*(Ln1G4C))) / ((((Ln1G8C)*((Ln1G4C)/((Ln1G4C)+(lymphGran1_cLnE4C))) + (lymphGran1_w1)*(Ln1G4C))) + (Ln1MI)*(lymphGran1_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln1MiBurstBact <- (lymphGran1_k17)*(lymphGran1_n1)*(Ln1MI)*((Ln1BI)^(lymphGran1_Power) / ((Ln1BI)^(lymphGran1_Power) + ((lymphGran1_n1)*(Ln1MI))^(lymphGran1_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln1BEprime <- (((((((((0 + ((lymphGran1_alpha20) * (Ln1BE) * (((1) - (((Ln1BE) / (lymphGran1_n3)))))) + ((lymphGran1_muMI) * (lymphGran1_frac) * (Ln1BI)) + Ln1MiBurstBact + Ln1BEApopTcell)) - (((lymphGran1_k2) * (((lymphGran1_n1) / (2))) * (Ln1MR) * (((Ln1BE) / ((Ln1BE + lymphGran1_c9)))))))) - (((lymphGran1_k15) * (Ln1MA) * (Ln1BE))))) - (((lymphGran1_k18) * (Ln1MR) * (Ln1BE))))) - (((lymphGran1_muBE) * (Ln1BE))))  # d/dt(Ln1BE) RHS (SBML assignmentRule)
    Ln1ICGrowth <- (lymphGran1_alpha19)*(Ln1BI)*(1 - (Ln1BI)/((Ln1MI)*(lymphGran1_n1)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln1MiKillBact <- (lymphGran1_k52)*(Ln1BI)*((((Ln1G8C)*((Ln1G4C)/((Ln1G4C)+(lymphGran1_cLnE4C))) + (lymphGran1_w1)*(Ln1G4C))) / ((((Ln1G8C)*((Ln1G4C)/((Ln1G4C)+(lymphGran1_cLnE4C))) + (lymphGran1_w1)*(Ln1G4C))) + (Ln1MI)*(lymphGran1_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln1BIprime <- (((((((((0 + Ln1ICGrowth + ((lymphGran1_k2) * (((lymphGran1_n1) / (2))) * (Ln1MR) * (((Ln1BE) / ((Ln1BE + lymphGran1_c9))))))) - (Ln1MiBurstBact))) - (Ln1MiKillBact))) - (((lymphGran1_muMI) * (Ln1BI))))) - (((lymphGran1_muBI) * (Ln1BI))))  # d/dt(Ln1BI) RHS (SBML assignmentRule)
    Ln1CM4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN1_k8) * (BlCM4C) * (((Ln1APC) / ((Ln1APC + LN1_hs8))))) + ((LNBlood_xi4) * (BlCM4C))))) + ((LN1_k6) * (Ln1P4C) * (((1) - (((Ln1APC) / ((Ln1APC + LN1_hs5))))))))) - (((LN1_k3) * (Ln1CM4C) * (Ln1APC))))) - (((LNBlood_xi5) * (Ln1CM4C))))  # d/dt(Ln1CM4C) RHS (SBML assignmentRule)
    Ln1CM4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN1_k8) * (BlCM4NC) * (((Ln1APC) / ((Ln1APC + LN1_hs8))))) + ((LNBlood_xi4) * (BlCM4NC))))))) - (((LNBlood_xi5) * (Ln1CM4NC))))  # d/dt(Ln1CM4NC) RHS (SBML assignmentRule)
    Ln1CM8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN1_k17) * (BlCM8C) * (((Ln1APC) / ((Ln1APC + LN1_hs17))))) + ((LNBlood_xi10) * (BlCM8C))))) + ((LN1_k15) * (Ln1P8C) * (((1) - (((Ln1APC) / ((Ln1APC + LN1_hs14))))))))) - (((LN1_k12) * (Ln1CM8C) * (Ln1APC))))) - (((LNBlood_xi11) * (Ln1CM8C))))  # d/dt(Ln1CM8C) RHS (SBML assignmentRule)
    Ln1CM8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN1_k17) * (BlCM8NC) * (((Ln1APC) / ((Ln1APC + LN1_hs17))))) + ((LNBlood_xi10) * (BlCM8NC))))))) - (((LNBlood_xi11) * (Ln1CM8NC))))  # d/dt(Ln1CM8NC) RHS (SBML assignmentRule)
    Ln1E4DiffInprime <- ((LN1_k5) * (Ln1P4C) * (((Ln1APC) / ((Ln1APC + LN1_hs5)))))  # d/dt(Ln1E4DiffIn) RHS (SBML assignmentRule)
    Ln1E4DiffOutprime <- ((LN1_k7) * (Ln1E4C))  # d/dt(Ln1E4DiffOut) RHS (SBML assignmentRule)
    Ln1GranulomaE4Recruit <- ((lymphGran1MacsSat) * (LymphGran1_xi3) * (Ln1E4C))  # SBML assignmentRule
    Ln1E4Cprime <- (((((((0 + Ln1E4DiffInprime)) - (Ln1E4Effluxprime))) - (Ln1GranulomaE4Recruit))) - (Ln1E4DiffOutprime))  # d/dt(Ln1E4C) RHS (SBML assignmentRule)
    Ln1E8DiffInprime <- ((LN1_k14) * (Ln1P8C) * (((Ln1APC) / ((Ln1APC + LN1_hs14)))))  # d/dt(Ln1E8DiffIn) RHS (SBML assignmentRule)
    Ln1E8DiffOutprime <- ((LN1_k16) * (Ln1E8C))  # d/dt(Ln1E8DiffOut) RHS (SBML assignmentRule)
    Ln1GranulomaE8Recruit <- ((lymphGran1MacsSat) * (LymphGran1_xi9) * (Ln1E8C))  # SBML assignmentRule
    Ln1E8Cprime <- (((((((0 + Ln1E8DiffInprime)) - (Ln1E8Effluxprime))) - (Ln1GranulomaE8Recruit))) - (Ln1E8DiffOutprime))  # d/dt(Ln1E8C) RHS (SBML assignmentRule)
    Ln1EM4Cprime <- (((0 + ((LN1_k7) * (Ln1E4C)))) - (((LNBlood_xi6) * (Ln1EM4C))))  # d/dt(Ln1EM4C) RHS (SBML assignmentRule)
    Ln1EM8Cprime <- (((0 + ((LN1_k16) * (Ln1E8C)))) - (((LNBlood_xi12) * (Ln1EM8C))))  # d/dt(Ln1EM8C) RHS (SBML assignmentRule)
    Ln1G4Cprime <- (0 + Ln1GranulomaE4Recruit + ((LN1_k9) * (Ln1G4C) * (((LN1_rho2) / ((Ln1G4C + LN1_rho2)))) * (((Ln1MI) / ((Ln1MI + LN1_hs6))))))  # d/dt(Ln1G4C) RHS (SBML assignmentRule)
    Ln1G8Cprime <- (0 + Ln1GranulomaE8Recruit + ((LN1_k19) * (Ln1G8C) * (((LN1_rho3) / ((Ln1G8C + LN1_rho3)))) * (((Ln1MI) / ((Ln1MI + LN1_hs16))))))  # d/dt(Ln1G8C) RHS (SBML assignmentRule)
    Ln1MAprime <- (((0 + ((lymphGran1_k3) * (Ln1MR) * ((((Ln1BE + ((lymphGran1_w1) * (Ln1BI)))) / ((Ln1BE + ((lymphGran1_w1) * (Ln1BI)) + lymphGran1_c8)))) * (((Ln1G4C) / ((Ln1G4C + lymphGran1_hs4))))))) - (((lymphGran1_muMA) * (Ln1MA))))  # d/dt(Ln1MA) RHS (SBML assignmentRule)
    Ln1MiBurst <- (lymphGran1_k17)*(Ln1MI)*((Ln1BI)^(lymphGran1_Power) / ((Ln1BI)^(lymphGran1_Power) + ((lymphGran1_n1)*(Ln1MI))^(lymphGran1_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln1MiKill <- (lymphGran1_k52)*(Ln1MI)*((((Ln1G8C)*((Ln1G4C)/((Ln1G4C)+(lymphGran1_cLnE4C))) + (lymphGran1_w1)*(Ln1G4C))) / ((((Ln1G8C)*((Ln1G4C)/((Ln1G4C)+(lymphGran1_cLnE4C))) + (lymphGran1_w1)*(Ln1G4C))) + (Ln1MI)*(lymphGran1_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln1MIprime <- (((((((0 + ((lymphGran1_k2) * (Ln1MR) * (((Ln1BE) / ((Ln1BE + lymphGran1_c9))))))) - (Ln1MiBurst))) - (Ln1MiKill))) - (((lymphGran1_muMI) * (Ln1MI))))  # d/dt(Ln1MI) RHS (SBML assignmentRule)
    Ln1MRprime <- (((((((0 + ((lymphGran1_alpha4a) * ((Ln1MA + ((lymphGran1_w2) * (Ln1MI)))) * (((1) - (((Ln1MR) / (lymphGran1_n2)))))))) - (((lymphGran1_k2) * (Ln1MR) * (((Ln1BE) / ((Ln1BE + lymphGran1_c9)))))))) - (((lymphGran1_k3) * (Ln1MR) * ((((Ln1BE + ((lymphGran1_w1) * (Ln1BI)))) / ((Ln1BE + ((lymphGran1_w1) * (Ln1BI)) + lymphGran1_c8)))) * (((Ln1G4C) / ((Ln1G4C + lymphGran1_hs4)))))))) - (((lymphGran1_muMR) * (Ln1MR))))  # d/dt(Ln1MR) RHS (SBML assignmentRule)
    Ln1N4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN1_k1) * (BlN4C) * (((Ln1APC) / ((Ln1APC + LN1_hs1))))) + ((LNBlood_xi1) * (BlN4C))))))) - (((LNBlood_xi2) * (Ln1N4C))))) - (((LN1_k2) * (Ln1N4C) * (Ln1APC))))  # d/dt(Ln1N4C) RHS (SBML assignmentRule)
    Ln1N4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN1_k1) * (BlN4NC) * (((Ln1APC) / ((Ln1APC + LN1_hs1))))) + ((LNBlood_xi1) * (BlN4NC))))))) - (((LNBlood_xi2) * (Ln1N4NC))))  # d/dt(Ln1N4NC) RHS (SBML assignmentRule)
    Ln1N8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN1_k10) * (BlN8C) * (((Ln1APC) / ((Ln1APC + LN1_hs10))))) + ((LNBlood_xi7) * (BlN8C))))))) - (((LNBlood_xi8) * (Ln1N8C))))) - (((LN1_k11) * (Ln1N8C) * (Ln1APC) * ((((Ln1E4C + ((LNBlood_Wp4) * (Ln1P4C)))) / ((Ln1E4C + ((LNBlood_Wp4) * (Ln1P4C)) + LN1_hs11)))))))  # d/dt(Ln1N8C) RHS (SBML assignmentRule)
    Ln1N8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN1_k10) * (BlN8NC) * (((Ln1APC) / ((Ln1APC + LN1_hs10))))) + ((LNBlood_xi7) * (BlN8NC))))))) - (((LNBlood_xi8) * (Ln1N8NC))))  # d/dt(Ln1N8NC) RHS (SBML assignmentRule)
    Ln1P4Cprime <- (((((((0 + ((Ln1APC) * ((((LN1_k2) * (Ln1N4C)) + ((LN1_k3) * (Ln1CM4C))))) + ((LN1_k4) * (Ln1P4C) * (((1) - (((Ln1P4C) / (LN1_rho1))))) * (((Ln1APC) / ((Ln1APC + LN1_hs4))))))) - (((LN1_k5) * (Ln1P4C) * (((Ln1APC) / ((Ln1APC + LN1_hs5)))))))) - (((LN1_k6) * (Ln1P4C) * (((1) - (((Ln1APC) / ((Ln1APC + LN1_hs5)))))))))) - (((LN1_mu6) * (Ln1P4C))))  # d/dt(Ln1P4C) RHS (SBML assignmentRule)
    Ln1P8Cprime <- (((((((0 + ((LN1_k11) * (Ln1N8C) * (Ln1APC) * ((((Ln1E4C + ((LNBlood_Wp4) * (Ln1P4C)))) / ((Ln1E4C + ((LNBlood_Wp4) * (Ln1P4C)) + LN1_hs11))))) + ((LN1_k12) * (Ln1CM8C) * (Ln1APC)) + ((LN1_k13) * (Ln1P8C) * (((1) - (((Ln1P8C) / (LN1_rho1))))) * (((Ln1APC) / ((Ln1APC + LN1_hs13))))))) - (((LN1_k14) * (Ln1P8C) * (((Ln1APC) / ((Ln1APC + LN1_hs14)))))))) - (((LN1_k15) * (Ln1P8C) * (((1) - (((Ln1APC) / ((Ln1APC + LN1_hs14)))))))))) - (((LN1_mu7) * (Ln1P8C))))  # d/dt(Ln1P8C) RHS (SBML assignmentRule)
    Ln2BEApopTcell <- (lymphGran2_k52)*(lymphGran2_nfracc)*(Ln2BI)*((((Ln2G8C)*((Ln2G4C)/((Ln2G4C)+(lymphGran2_cLnE4C))) + (lymphGran2_w1)*(Ln2G4C))) / ((((Ln2G8C)*((Ln2G4C)/((Ln2G4C)+(lymphGran2_cLnE4C))) + (lymphGran2_w1)*(Ln2G4C))) + (Ln2MI)*(lymphGran2_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln2MiBurstBact <- (lymphGran2_k17)*(lymphGran2_n1)*(Ln2MI)*((Ln2BI)^(lymphGran2_Power) / ((Ln2BI)^(lymphGran2_Power) + ((lymphGran2_n1)*(Ln2MI))^(lymphGran2_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln2BEprime <- (((((((((0 + ((lymphGran2_alpha20) * (Ln2BE) * (((1) - (((Ln2BE) / (lymphGran2_n3)))))) + ((lymphGran2_muMI) * (lymphGran2_frac) * (Ln2BI)) + Ln2MiBurstBact + Ln2BEApopTcell)) - (((lymphGran2_k2) * (((lymphGran2_n1) / (2))) * (Ln2MR) * (((Ln2BE) / ((Ln2BE + lymphGran2_c9)))))))) - (((lymphGran2_k15) * (Ln2MA) * (Ln2BE))))) - (((lymphGran2_k18) * (Ln2MR) * (Ln2BE))))) - (((lymphGran2_muBE) * (Ln2BE))))  # d/dt(Ln2BE) RHS (SBML assignmentRule)
    Ln2ICGrowth <- (lymphGran2_alpha19)*(Ln2BI)*(1 - (Ln2BI)/((Ln2MI)*(lymphGran2_n1)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln2MiKillBact <- (lymphGran2_k52)*(Ln2BI)*((((Ln2G8C)*((Ln2G4C)/((Ln2G4C)+(lymphGran2_cLnE4C))) + (lymphGran2_w1)*(Ln2G4C))) / ((((Ln2G8C)*((Ln2G4C)/((Ln2G4C)+(lymphGran2_cLnE4C))) + (lymphGran2_w1)*(Ln2G4C))) + (Ln2MI)*(lymphGran2_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln2BIprime <- (((((((((0 + Ln2ICGrowth + ((lymphGran2_k2) * (((lymphGran2_n1) / (2))) * (Ln2MR) * (((Ln2BE) / ((Ln2BE + lymphGran2_c9))))))) - (Ln2MiBurstBact))) - (Ln2MiKillBact))) - (((lymphGran2_muMI) * (Ln2BI))))) - (((lymphGran2_muBI) * (Ln2BI))))  # d/dt(Ln2BI) RHS (SBML assignmentRule)
    Ln2CM4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN2_k8) * (BlCM4C) * (((Ln2APC) / ((Ln2APC + LN2_hs8))))) + ((LNBlood_xi4) * (BlCM4C))))) + ((LN2_k6) * (Ln2P4C) * (((1) - (((Ln2APC) / ((Ln2APC + LN2_hs5))))))))) - (((LN2_k3) * (Ln2CM4C) * (Ln2APC))))) - (((LNBlood_xi5) * (Ln2CM4C))))  # d/dt(Ln2CM4C) RHS (SBML assignmentRule)
    Ln2CM4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN2_k8) * (BlCM4NC) * (((Ln2APC) / ((Ln2APC + LN2_hs8))))) + ((LNBlood_xi4) * (BlCM4NC))))))) - (((LNBlood_xi5) * (Ln2CM4NC))))  # d/dt(Ln2CM4NC) RHS (SBML assignmentRule)
    Ln2CM8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN2_k17) * (BlCM8C) * (((Ln2APC) / ((Ln2APC + LN2_hs17))))) + ((LNBlood_xi10) * (BlCM8C))))) + ((LN2_k15) * (Ln2P8C) * (((1) - (((Ln2APC) / ((Ln2APC + LN2_hs14))))))))) - (((LN2_k12) * (Ln2CM8C) * (Ln2APC))))) - (((LNBlood_xi11) * (Ln2CM8C))))  # d/dt(Ln2CM8C) RHS (SBML assignmentRule)
    Ln2CM8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN2_k17) * (BlCM8NC) * (((Ln2APC) / ((Ln2APC + LN2_hs17))))) + ((LNBlood_xi10) * (BlCM8NC))))))) - (((LNBlood_xi11) * (Ln2CM8NC))))  # d/dt(Ln2CM8NC) RHS (SBML assignmentRule)
    Ln2E4DiffInprime <- ((LN2_k5) * (Ln2P4C) * (((Ln2APC) / ((Ln2APC + LN2_hs5)))))  # d/dt(Ln2E4DiffIn) RHS (SBML assignmentRule)
    Ln2E4DiffOutprime <- ((LN2_k7) * (Ln2E4C))  # d/dt(Ln2E4DiffOut) RHS (SBML assignmentRule)
    Ln2GranulomaE4Recruit <- ((lymphGran2MacsSat) * (LymphGran1_xi3) * (Ln2E4C))  # SBML assignmentRule
    Ln2E4Cprime <- (((((((0 + Ln2E4DiffInprime)) - (Ln2E4Effluxprime))) - (Ln2GranulomaE4Recruit))) - (Ln2E4DiffOutprime))  # d/dt(Ln2E4C) RHS (SBML assignmentRule)
    Ln2E8DiffInprime <- ((LN2_k14) * (Ln2P8C) * (((Ln2APC) / ((Ln2APC + LN2_hs14)))))  # d/dt(Ln2E8DiffIn) RHS (SBML assignmentRule)
    Ln2E8DiffOutprime <- ((LN2_k16) * (Ln2E8C))  # d/dt(Ln2E8DiffOut) RHS (SBML assignmentRule)
    Ln2GranulomaE8Recruit <- ((lymphGran2MacsSat) * (LymphGran2_xi9) * (Ln2E8C))  # SBML assignmentRule
    Ln2E8Cprime <- (((((((0 + Ln2E8DiffInprime)) - (Ln2E8Effluxprime))) - (Ln2GranulomaE8Recruit))) - (Ln2E8DiffOutprime))  # d/dt(Ln2E8C) RHS (SBML assignmentRule)
    Ln2EM4Cprime <- (((0 + ((LN2_k7) * (Ln2E4C)))) - (((LNBlood_xi6) * (Ln2EM4C))))  # d/dt(Ln2EM4C) RHS (SBML assignmentRule)
    Ln2EM8Cprime <- (((0 + ((LN2_k16) * (Ln2E8C)))) - (((LNBlood_xi12) * (Ln2EM8C))))  # d/dt(Ln2EM8C) RHS (SBML assignmentRule)
    Ln2G4Cprime <- (0 + Ln2GranulomaE4Recruit + ((LN2_k9) * (Ln2G4C) * (((LN2_rho2) / ((Ln2G4C + LN2_rho2)))) * (((Ln2MI) / ((Ln2MI + LN2_hs6))))))  # d/dt(Ln2G4C) RHS (SBML assignmentRule)
    Ln2G8Cprime <- (0 + Ln2GranulomaE8Recruit + ((LN2_k19) * (Ln2G8C) * (((LN2_rho3) / ((Ln2G8C + LN2_rho3)))) * (((Ln2MI) / ((Ln2MI + LN2_hs16))))))  # d/dt(Ln2G8C) RHS (SBML assignmentRule)
    Ln2MAprime <- (((0 + ((lymphGran2_k3) * (Ln2MR) * ((((Ln2BE + ((lymphGran2_w1) * (Ln2BI)))) / ((Ln2BE + ((lymphGran2_w1) * (Ln2BI)) + lymphGran2_c8)))) * (((Ln2G4C) / ((Ln2G4C + lymphGran2_hs4))))))) - (((lymphGran2_muMA) * (Ln2MA))))  # d/dt(Ln2MA) RHS (SBML assignmentRule)
    Ln2MiBurst <- (lymphGran2_k17)*(Ln2MI)*((Ln2BI)^(lymphGran2_Power) / ((Ln2BI)^(lymphGran2_Power) + ((lymphGran2_n1)*(Ln2MI))^(lymphGran2_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln2MiKill <- (lymphGran2_k52)*(Ln2MI)*((((Ln2G8C)*((Ln2G4C)/((Ln2G4C)+(lymphGran2_cLnE4C))) + (lymphGran2_w1)*(Ln2G4C))) / ((((Ln2G8C)*((Ln2G4C)/((Ln2G4C)+(lymphGran2_cLnE4C))) + (lymphGran2_w1)*(Ln2G4C))) + (Ln2MI)*(lymphGran2_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln2MIprime <- (((((((0 + ((lymphGran2_k2) * (Ln2MR) * (((Ln2BE) / ((Ln2BE + lymphGran2_c9))))))) - (Ln2MiBurst))) - (Ln2MiKill))) - (((lymphGran2_muMI) * (Ln2MI))))  # d/dt(Ln2MI) RHS (SBML assignmentRule)
    Ln2MRprime <- (((((((0 + ((lymphGran2_alpha4a) * ((Ln2MA + ((lymphGran2_w2) * (Ln2MI)))) * (((1) - (((Ln2MR) / (lymphGran2_n2)))))))) - (((lymphGran2_k2) * (Ln2MR) * (((Ln2BE) / ((Ln2BE + lymphGran2_c9)))))))) - (((lymphGran2_k3) * (Ln2MR) * ((((Ln2BE + ((lymphGran2_w1) * (Ln2BI)))) / ((Ln2BE + ((lymphGran2_w1) * (Ln2BI)) + lymphGran2_c8)))) * (((Ln2G4C) / ((Ln2G4C + lymphGran2_hs4)))))))) - (((lymphGran2_muMR) * (Ln2MR))))  # d/dt(Ln2MR) RHS (SBML assignmentRule)
    Ln2N4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN2_k1) * (BlN4C) * (((Ln2APC) / ((Ln2APC + LN2_hs1))))) + ((LNBlood_xi1) * (BlN4C))))))) - (((LNBlood_xi2) * (Ln2N4C))))) - (((LN2_k2) * (Ln2N4C) * (Ln2APC))))  # d/dt(Ln2N4C) RHS (SBML assignmentRule)
    Ln2N4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN2_k1) * (BlN4NC) * (((Ln2APC) / ((Ln2APC + LN2_hs1))))) + ((LNBlood_xi1) * (BlN4NC))))))) - (((LNBlood_xi2) * (Ln2N4NC))))  # d/dt(Ln2N4NC) RHS (SBML assignmentRule)
    Ln2N8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN2_k10) * (BlN8C) * (((Ln2APC) / ((Ln2APC + LN2_hs10))))) + ((LNBlood_xi7) * (BlN8C))))))) - (((LNBlood_xi8) * (Ln2N8C))))) - (((LN2_k11) * (Ln2N8C) * (Ln2APC) * ((((Ln2E4C + ((LNBlood_Wp4) * (Ln2P4C)))) / ((Ln2E4C + ((LNBlood_Wp4) * (Ln2P4C)) + LN2_hs11)))))))  # d/dt(Ln2N8C) RHS (SBML assignmentRule)
    Ln2N8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN2_k10) * (BlN8NC) * (((Ln2APC) / ((Ln2APC + LN2_hs10))))) + ((LNBlood_xi7) * (BlN8NC))))))) - (((LNBlood_xi8) * (Ln2N8NC))))  # d/dt(Ln2N8NC) RHS (SBML assignmentRule)
    Ln2P4Cprime <- (((((((0 + ((Ln2APC) * ((((LN2_k2) * (Ln2N4C)) + ((LN2_k3) * (Ln2CM4C))))) + ((LN2_k4) * (Ln2P4C) * (((1) - (((Ln2P4C) / (LN2_rho1))))) * (((Ln2APC) / ((Ln2APC + LN2_hs4))))))) - (((LN2_k5) * (Ln2P4C) * (((Ln2APC) / ((Ln2APC + LN2_hs5)))))))) - (((LN2_k6) * (Ln2P4C) * (((1) - (((Ln2APC) / ((Ln2APC + LN2_hs5)))))))))) - (((LN2_mu6) * (Ln2P4C))))  # d/dt(Ln2P4C) RHS (SBML assignmentRule)
    Ln2P8Cprime <- (((((((0 + ((LN2_k11) * (Ln2N8C) * (Ln2APC) * ((((Ln2E4C + ((LNBlood_Wp4) * (Ln2P4C)))) / ((Ln2E4C + ((LNBlood_Wp4) * (Ln2P4C)) + LN2_hs11))))) + ((LN2_k12) * (Ln2CM8C) * (Ln2APC)) + ((LN2_k13) * (Ln2P8C) * (((1) - (((Ln2P8C) / (LN2_rho1))))) * (((Ln2APC) / ((Ln2APC + LN2_hs13))))))) - (((LN2_k14) * (Ln2P8C) * (((Ln2APC) / ((Ln2APC + LN2_hs14)))))))) - (((LN2_k15) * (Ln2P8C) * (((1) - (((Ln2APC) / ((Ln2APC + LN2_hs14)))))))))) - (((LN2_mu7) * (Ln2P8C))))  # d/dt(Ln2P8C) RHS (SBML assignmentRule)
    Ln3BEApopTcell <- (lymphGran3_k52)*(lymphGran3_nfracc)*(Ln3BI)*((((Ln3G8C)*((Ln3G4C)/((Ln3G4C)+(lymphGran3_cLnE4C))) + (lymphGran3_w1)*(Ln3G4C))) / ((((Ln3G8C)*((Ln3G4C)/((Ln3G4C)+(lymphGran3_cLnE4C))) + (lymphGran3_w1)*(Ln3G4C))) + (Ln3MI)*(lymphGran3_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln3MiBurstBact <- (lymphGran3_k17)*(lymphGran3_n1)*(Ln3MI)*((Ln3BI)^(lymphGran3_Power) / ((Ln3BI)^(lymphGran3_Power) + ((lymphGran3_n1)*(Ln3MI))^(lymphGran3_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln3BEprime <- (((((((((0 + ((lymphGran3_alpha20) * (Ln3BE) * (((1) - (((Ln3BE) / (lymphGran3_n3)))))) + ((lymphGran3_muMI) * (lymphGran3_frac) * (Ln3BI)) + Ln3MiBurstBact + Ln3BEApopTcell)) - (((lymphGran3_k2) * (((lymphGran3_n1) / (2))) * (Ln3MR) * (((Ln3BE) / ((Ln3BE + lymphGran3_c9)))))))) - (((lymphGran3_k15) * (Ln3MA) * (Ln3BE))))) - (((lymphGran3_k18) * (Ln3MR) * (Ln3BE))))) - (((lymphGran3_muBE) * (Ln3BE))))  # d/dt(Ln3BE) RHS (SBML assignmentRule)
    Ln3ICGrowth <- (lymphGran3_alpha19)*(Ln3BI)*(1 - (Ln3BI)/((Ln3MI)*(lymphGran3_n1)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln3MiKillBact <- (lymphGran3_k52)*(Ln3BI)*((((Ln3G8C)*((Ln3G4C)/((Ln3G4C)+(lymphGran3_cLnE4C))) + (lymphGran3_w1)*(Ln3G4C))) / ((((Ln3G8C)*((Ln3G4C)/((Ln3G4C)+(lymphGran3_cLnE4C))) + (lymphGran3_w1)*(Ln3G4C))) + (Ln3MI)*(lymphGran3_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln3BIprime <- (((((((((0 + Ln3ICGrowth + ((lymphGran3_k2) * (((lymphGran3_n1) / (2))) * (Ln3MR) * (((Ln3BE) / ((Ln3BE + lymphGran3_c9))))))) - (Ln3MiBurstBact))) - (Ln3MiKillBact))) - (((lymphGran3_muMI) * (Ln3BI))))) - (((lymphGran3_muBI) * (Ln3BI))))  # d/dt(Ln3BI) RHS (SBML assignmentRule)
    Ln3CM4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN3_k8) * (BlCM4C) * (((Ln3APC) / ((Ln3APC + LN3_hs8))))) + ((LNBlood_xi4) * (BlCM4C))))) + ((LN3_k6) * (Ln3P4C) * (((1) - (((Ln3APC) / ((Ln3APC + LN3_hs5))))))))) - (((LN3_k3) * (Ln3CM4C) * (Ln3APC))))) - (((LNBlood_xi5) * (Ln3CM4C))))  # d/dt(Ln3CM4C) RHS (SBML assignmentRule)
    Ln3CM4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN3_k8) * (BlCM4NC) * (((Ln3APC) / ((Ln3APC + LN3_hs8))))) + ((LNBlood_xi4) * (BlCM4NC))))))) - (((LNBlood_xi5) * (Ln3CM4NC))))  # d/dt(Ln3CM4NC) RHS (SBML assignmentRule)
    Ln3CM8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN3_k17) * (BlCM8C) * (((Ln3APC) / ((Ln3APC + LN3_hs17))))) + ((LNBlood_xi10) * (BlCM8C))))) + ((LN3_k15) * (Ln3P8C) * (((1) - (((Ln3APC) / ((Ln3APC + LN3_hs14))))))))) - (((LN3_k12) * (Ln3CM8C) * (Ln3APC))))) - (((LNBlood_xi11) * (Ln3CM8C))))  # d/dt(Ln3CM8C) RHS (SBML assignmentRule)
    Ln3CM8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN3_k17) * (BlCM8NC) * (((Ln3APC) / ((Ln3APC + LN3_hs17))))) + ((LNBlood_xi10) * (BlCM8NC))))))) - (((LNBlood_xi11) * (Ln3CM8NC))))  # d/dt(Ln3CM8NC) RHS (SBML assignmentRule)
    Ln3E4DiffInprime <- ((LN3_k5) * (Ln3P4C) * (((Ln3APC) / ((Ln3APC + LN3_hs5)))))  # d/dt(Ln3E4DiffIn) RHS (SBML assignmentRule)
    Ln3E4DiffOutprime <- ((LN3_k7) * (Ln3E4C))  # d/dt(Ln3E4DiffOut) RHS (SBML assignmentRule)
    Ln3GranulomaE4Recruit <- ((lymphGran3MacsSat) * (LymphGran3_xi3) * (Ln3E4C))  # SBML assignmentRule
    Ln3E4Cprime <- (((((((0 + Ln3E4DiffInprime)) - (Ln3E4Effluxprime))) - (Ln3GranulomaE4Recruit))) - (Ln3E4DiffOutprime))  # d/dt(Ln3E4C) RHS (SBML assignmentRule)
    Ln3E8DiffInprime <- ((LN3_k14) * (Ln3P8C) * (((Ln3APC) / ((Ln3APC + LN3_hs14)))))  # d/dt(Ln3E8DiffIn) RHS (SBML assignmentRule)
    Ln3E8DiffOutprime <- ((LN3_k16) * (Ln3E8C))  # d/dt(Ln3E8DiffOut) RHS (SBML assignmentRule)
    Ln3GranulomaE8Recruit <- ((lymphGran3MacsSat) * (LymphGran3_xi9) * (Ln3E8C))  # SBML assignmentRule
    Ln3E8Cprime <- (((((((0 + Ln3E8DiffInprime)) - (Ln3E8Effluxprime))) - (Ln3GranulomaE8Recruit))) - (Ln3E8DiffOutprime))  # d/dt(Ln3E8C) RHS (SBML assignmentRule)
    Ln3EM4Cprime <- (((0 + ((LN3_k7) * (Ln3E4C)))) - (((LNBlood_xi6) * (Ln3EM4C))))  # d/dt(Ln3EM4C) RHS (SBML assignmentRule)
    Ln3EM8Cprime <- (((0 + ((LN3_k16) * (Ln3E8C)))) - (((LNBlood_xi12) * (Ln3EM8C))))  # d/dt(Ln3EM8C) RHS (SBML assignmentRule)
    Ln3G4Cprime <- (0 + Ln3GranulomaE4Recruit + ((LN3_k9) * (Ln3G4C) * (((LN3_rho2) / ((Ln3G4C + LN3_rho2)))) * (((Ln3MI) / ((Ln3MI + LN3_hs6))))))  # d/dt(Ln3G4C) RHS (SBML assignmentRule)
    Ln3G8Cprime <- (0 + Ln3GranulomaE8Recruit + ((LN3_k19) * (Ln3G8C) * (((LN3_rho3) / ((Ln3G8C + LN3_rho3)))) * (((Ln3MI) / ((Ln3MI + LN3_hs16))))))  # d/dt(Ln3G8C) RHS (SBML assignmentRule)
    Ln3MAprime <- (((0 + ((lymphGran3_k3) * (Ln3MR) * ((((Ln3BE + ((lymphGran3_w1) * (Ln3BI)))) / ((Ln3BE + ((lymphGran3_w1) * (Ln3BI)) + lymphGran3_c8)))) * (((Ln3G4C) / ((Ln3G4C + lymphGran3_hs4))))))) - (((lymphGran3_muMA) * (Ln3MA))))  # d/dt(Ln3MA) RHS (SBML assignmentRule)
    Ln3MiBurst <- (lymphGran3_k17)*(Ln3MI)*((Ln3BI)^(lymphGran3_Power) / ((Ln3BI)^(lymphGran3_Power) + ((lymphGran3_n1)*(Ln3MI))^(lymphGran3_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln3MiKill <- (lymphGran3_k52)*(Ln3MI)*((((Ln3G8C)*((Ln3G4C)/((Ln3G4C)+(lymphGran3_cLnE4C))) + (lymphGran3_w1)*(Ln3G4C))) / ((((Ln3G8C)*((Ln3G4C)/((Ln3G4C)+(lymphGran3_cLnE4C))) + (lymphGran3_w1)*(Ln3G4C))) + (Ln3MI)*(lymphGran3_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln3MIprime <- (((((((0 + ((lymphGran3_k2) * (Ln3MR) * (((Ln3BE) / ((Ln3BE + lymphGran3_c9))))))) - (Ln3MiBurst))) - (Ln3MiKill))) - (((lymphGran3_muMI) * (Ln3MI))))  # d/dt(Ln3MI) RHS (SBML assignmentRule)
    Ln3MRprime <- (((((((0 + ((lymphGran3_alpha4a) * ((Ln3MA + ((lymphGran3_w2) * (Ln3MI)))) * (((1) - (((Ln3MR) / (lymphGran3_n2)))))))) - (((lymphGran3_k2) * (Ln3MR) * (((Ln3BE) / ((Ln3BE + lymphGran3_c9)))))))) - (((lymphGran3_k3) * (Ln3MR) * ((((Ln3BE + ((lymphGran3_w1) * (Ln3BI)))) / ((Ln3BE + ((lymphGran3_w1) * (Ln3BI)) + lymphGran3_c8)))) * (((Ln3G4C) / ((Ln3G4C + lymphGran3_hs4)))))))) - (((lymphGran3_muMR) * (Ln3MR))))  # d/dt(Ln3MR) RHS (SBML assignmentRule)
    Ln3N4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN3_k1) * (BlN4C) * (((Ln3APC) / ((Ln3APC + LN3_hs1))))) + ((LNBlood_xi1) * (BlN4C))))))) - (((LNBlood_xi2) * (Ln3N4C))))) - (((LN3_k2) * (Ln3N4C) * (Ln3APC))))  # d/dt(Ln3N4C) RHS (SBML assignmentRule)
    Ln3N4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN3_k1) * (BlN4NC) * (((Ln3APC) / ((Ln3APC + LN3_hs1))))) + ((LNBlood_xi1) * (BlN4NC))))))) - (((LNBlood_xi2) * (Ln3N4NC))))  # d/dt(Ln3N4NC) RHS (SBML assignmentRule)
    Ln3N8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN3_k10) * (BlN8C) * (((Ln3APC) / ((Ln3APC + LN3_hs10))))) + ((LNBlood_xi7) * (BlN8C))))))) - (((LNBlood_xi8) * (Ln3N8C))))) - (((LN3_k11) * (Ln3N8C) * (Ln3APC) * ((((Ln3E4C + ((LNBlood_Wp4) * (Ln3P4C)))) / ((Ln3E4C + ((LNBlood_Wp4) * (Ln3P4C)) + LN3_hs11)))))))  # d/dt(Ln3N8C) RHS (SBML assignmentRule)
    Ln3N8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN3_k10) * (BlN8NC) * (((Ln3APC) / ((Ln3APC + LN3_hs10))))) + ((LNBlood_xi7) * (BlN8NC))))))) - (((LNBlood_xi8) * (Ln3N8NC))))  # d/dt(Ln3N8NC) RHS (SBML assignmentRule)
    Ln3P4Cprime <- (((((((0 + ((Ln3APC) * ((((LN3_k2) * (Ln3N4C)) + ((LN3_k3) * (Ln3CM4C))))) + ((LN3_k4) * (Ln3P4C) * (((1) - (((Ln3P4C) / (LN3_rho1))))) * (((Ln3APC) / ((Ln3APC + LN3_hs4))))))) - (((LN3_k5) * (Ln3P4C) * (((Ln3APC) / ((Ln3APC + LN3_hs5)))))))) - (((LN3_k6) * (Ln3P4C) * (((1) - (((Ln3APC) / ((Ln3APC + LN3_hs5)))))))))) - (((LN3_mu6) * (Ln3P4C))))  # d/dt(Ln3P4C) RHS (SBML assignmentRule)
    Ln3P8Cprime <- (((((((0 + ((LN3_k11) * (Ln3N8C) * (Ln3APC) * ((((Ln3E4C + ((LNBlood_Wp4) * (Ln3P4C)))) / ((Ln3E4C + ((LNBlood_Wp4) * (Ln3P4C)) + LN3_hs11))))) + ((LN3_k12) * (Ln3CM8C) * (Ln3APC)) + ((LN3_k13) * (Ln3P8C) * (((1) - (((Ln3P8C) / (LN3_rho1))))) * (((Ln3APC) / ((Ln3APC + LN3_hs13))))))) - (((LN3_k14) * (Ln3P8C) * (((Ln3APC) / ((Ln3APC + LN3_hs14)))))))) - (((LN3_k15) * (Ln3P8C) * (((1) - (((Ln3APC) / ((Ln3APC + LN3_hs14)))))))))) - (((LN3_mu7) * (Ln3P8C))))  # d/dt(Ln3P8C) RHS (SBML assignmentRule)
    Ln4BEApopTcell <- (lymphGran4_k52)*(lymphGran4_nfracc)*(Ln4BI)*((((Ln4G8C)*((Ln4G4C)/((Ln4G4C)+(lymphGran4_cLnE4C))) + (lymphGran4_w1)*(Ln4G4C))) / ((((Ln4G8C)*((Ln4G4C)/((Ln4G4C)+(lymphGran4_cLnE4C))) + (lymphGran4_w1)*(Ln4G4C))) + (Ln4MI)*(lymphGran4_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln4MiBurstBact <- (lymphGran4_k17)*(lymphGran4_n1)*(Ln4MI)*((Ln4BI)^(lymphGran4_Power) / ((Ln4BI)^(lymphGran4_Power) + ((lymphGran4_n1)*(Ln4MI))^(lymphGran4_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln4BEprime <- (((((((((0 + ((lymphGran4_alpha20) * (Ln4BE) * (((1) - (((Ln4BE) / (lymphGran4_n3)))))) + ((lymphGran4_muMI) * (lymphGran4_frac) * (Ln4BI)) + Ln4MiBurstBact + Ln4BEApopTcell)) - (((lymphGran4_k2) * (((lymphGran4_n1) / (2))) * (Ln4MR) * (((Ln4BE) / ((Ln4BE + lymphGran4_c9)))))))) - (((lymphGran4_k15) * (Ln4MA) * (Ln4BE))))) - (((lymphGran4_k18) * (Ln4MR) * (Ln4BE))))) - (((lymphGran4_muBE) * (Ln4BE))))  # d/dt(Ln4BE) RHS (SBML assignmentRule)
    Ln4ICGrowth <- (lymphGran4_alpha19)*(Ln4BI)*(1 - (Ln4BI)/((Ln4MI)*(lymphGran4_n1)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln4MiKillBact <- (lymphGran4_k52)*(Ln4BI)*((((Ln4G8C)*((Ln4G4C)/((Ln4G4C)+(lymphGran4_cLnE4C))) + (lymphGran4_w1)*(Ln4G4C))) / ((((Ln4G8C)*((Ln4G4C)/((Ln4G4C)+(lymphGran4_cLnE4C))) + (lymphGran4_w1)*(Ln4G4C))) + (Ln4MI)*(lymphGran4_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln4BIprime <- (((((((((0 + Ln4ICGrowth + ((lymphGran4_k2) * (((lymphGran4_n1) / (2))) * (Ln4MR) * (((Ln4BE) / ((Ln4BE + lymphGran4_c9))))))) - (Ln4MiBurstBact))) - (Ln4MiKillBact))) - (((lymphGran4_muMI) * (Ln4BI))))) - (((lymphGran4_muBI) * (Ln4BI))))  # d/dt(Ln4BI) RHS (SBML assignmentRule)
    Ln4CM4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN4_k8) * (BlCM4C) * (((Ln4APC) / ((Ln4APC + LN4_hs8))))) + ((LNBlood_xi4) * (BlCM4C))))) + ((LN4_k6) * (Ln4P4C) * (((1) - (((Ln4APC) / ((Ln4APC + LN4_hs5))))))))) - (((LN4_k3) * (Ln4CM4C) * (Ln4APC))))) - (((LNBlood_xi5) * (Ln4CM4C))))  # d/dt(Ln4CM4C) RHS (SBML assignmentRule)
    Ln4CM4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN4_k8) * (BlCM4NC) * (((Ln4APC) / ((Ln4APC + LN4_hs8))))) + ((LNBlood_xi4) * (BlCM4NC))))))) - (((LNBlood_xi5) * (Ln4CM4NC))))  # d/dt(Ln4CM4NC) RHS (SBML assignmentRule)
    Ln4CM8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN4_k17) * (BlCM8C) * (((Ln4APC) / ((Ln4APC + LN4_hs17))))) + ((LNBlood_xi10) * (BlCM8C))))) + ((LN4_k15) * (Ln4P8C) * (((1) - (((Ln4APC) / ((Ln4APC + LN4_hs14))))))))) - (((LN4_k12) * (Ln4CM8C) * (Ln4APC))))) - (((LNBlood_xi11) * (Ln4CM8C))))  # d/dt(Ln4CM8C) RHS (SBML assignmentRule)
    Ln4CM8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN4_k17) * (BlCM8NC) * (((Ln4APC) / ((Ln4APC + LN4_hs17))))) + ((LNBlood_xi10) * (BlCM8NC))))))) - (((LNBlood_xi11) * (Ln4CM8NC))))  # d/dt(Ln4CM8NC) RHS (SBML assignmentRule)
    Ln4E4DiffInprime <- ((LN4_k5) * (Ln4P4C) * (((Ln4APC) / ((Ln4APC + LN4_hs5)))))  # d/dt(Ln4E4DiffIn) RHS (SBML assignmentRule)
    Ln4E4DiffOutprime <- ((LN4_k7) * (Ln4E4C))  # d/dt(Ln4E4DiffOut) RHS (SBML assignmentRule)
    Ln4GranulomaE4Recruit <- ((lymphGran4MacsSat) * (LymphGran4_xi3) * (Ln4E4C))  # SBML assignmentRule
    Ln4E4Cprime <- (((((((0 + Ln4E4DiffInprime)) - (Ln4E4Effluxprime))) - (Ln4GranulomaE4Recruit))) - (Ln4E4DiffOutprime))  # d/dt(Ln4E4C) RHS (SBML assignmentRule)
    Ln4E8DiffInprime <- ((LN4_k14) * (Ln4P8C) * (((Ln4APC) / ((Ln4APC + LN4_hs14)))))  # d/dt(Ln4E8DiffIn) RHS (SBML assignmentRule)
    Ln4E8DiffOutprime <- ((LN4_k16) * (Ln4E8C))  # d/dt(Ln4E8DiffOut) RHS (SBML assignmentRule)
    Ln4GranulomaE8Recruit <- ((lymphGran4MacsSat) * (LymphGran4_xi9) * (Ln4E8C))  # SBML assignmentRule
    Ln4E8Cprime <- (((((((0 + Ln4E8DiffInprime)) - (Ln4E8Effluxprime))) - (Ln4GranulomaE8Recruit))) - (Ln4E8DiffOutprime))  # d/dt(Ln4E8C) RHS (SBML assignmentRule)
    Ln4EM4Cprime <- (((0 + ((LN4_k7) * (Ln4E4C)))) - (((LNBlood_xi6) * (Ln4EM4C))))  # d/dt(Ln4EM4C) RHS (SBML assignmentRule)
    Ln4EM8Cprime <- (((0 + ((LN4_k16) * (Ln4E8C)))) - (((LNBlood_xi12) * (Ln4EM8C))))  # d/dt(Ln4EM8C) RHS (SBML assignmentRule)
    Ln4G4Cprime <- (0 + Ln4GranulomaE4Recruit + ((LN4_k9) * (Ln4G4C) * (((LN4_rho2) / ((Ln4G4C + LN4_rho2)))) * (((Ln4MI) / ((Ln4MI + LN4_hs6))))))  # d/dt(Ln4G4C) RHS (SBML assignmentRule)
    Ln4G8Cprime <- (0 + Ln4GranulomaE8Recruit + ((LN4_k19) * (Ln4G8C) * (((LN4_rho3) / ((Ln4G8C + LN4_rho3)))) * (((Ln4MI) / ((Ln4MI + LN4_hs16))))))  # d/dt(Ln4G8C) RHS (SBML assignmentRule)
    Ln4MAprime <- (((0 + ((lymphGran4_k3) * (Ln4MR) * ((((Ln4BE + ((lymphGran4_w1) * (Ln4BI)))) / ((Ln4BE + ((lymphGran4_w1) * (Ln4BI)) + lymphGran4_c8)))) * (((Ln4G4C) / ((Ln4G4C + lymphGran4_hs4))))))) - (((lymphGran4_muMA) * (Ln4MA))))  # d/dt(Ln4MA) RHS (SBML assignmentRule)
    Ln4MiBurst <- (lymphGran4_k17)*(Ln4MI)*((Ln4BI)^(lymphGran4_Power) / ((Ln4BI)^(lymphGran4_Power) + ((lymphGran4_n1)*(Ln4MI))^(lymphGran4_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln4MiKill <- (lymphGran4_k52)*(Ln4MI)*((((Ln4G8C)*((Ln4G4C)/((Ln4G4C)+(lymphGran4_cLnE4C))) + (lymphGran4_w1)*(Ln4G4C))) / ((((Ln4G8C)*((Ln4G4C)/((Ln4G4C)+(lymphGran4_cLnE4C))) + (lymphGran4_w1)*(Ln4G4C))) + (Ln4MI)*(lymphGran4_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln4MIprime <- (((((((0 + ((lymphGran4_k2) * (Ln4MR) * (((Ln4BE) / ((Ln4BE + lymphGran4_c9))))))) - (Ln4MiBurst))) - (Ln4MiKill))) - (((lymphGran4_muMI) * (Ln4MI))))  # d/dt(Ln4MI) RHS (SBML assignmentRule)
    Ln4MRprime <- (((((((0 + ((lymphGran4_alpha4a) * ((Ln4MA + ((lymphGran4_w2) * (Ln4MI)))) * (((1) - (((Ln4MR) / (lymphGran4_n2)))))))) - (((lymphGran4_k2) * (Ln4MR) * (((Ln4BE) / ((Ln4BE + lymphGran4_c9)))))))) - (((lymphGran4_k3) * (Ln4MR) * ((((Ln4BE + ((lymphGran4_w1) * (Ln4BI)))) / ((Ln4BE + ((lymphGran4_w1) * (Ln4BI)) + lymphGran4_c8)))) * (((Ln4G4C) / ((Ln4G4C + lymphGran4_hs4)))))))) - (((lymphGran4_muMR) * (Ln4MR))))  # d/dt(Ln4MR) RHS (SBML assignmentRule)
    Ln4N4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN4_k1) * (BlN4C) * (((Ln4APC) / ((Ln4APC + LN4_hs1))))) + ((LNBlood_xi1) * (BlN4C))))))) - (((LNBlood_xi2) * (Ln4N4C))))) - (((LN4_k2) * (Ln4N4C) * (Ln4APC))))  # d/dt(Ln4N4C) RHS (SBML assignmentRule)
    Ln4N4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN4_k1) * (BlN4NC) * (((Ln4APC) / ((Ln4APC + LN4_hs1))))) + ((LNBlood_xi1) * (BlN4NC))))))) - (((LNBlood_xi2) * (Ln4N4NC))))  # d/dt(Ln4N4NC) RHS (SBML assignmentRule)
    Ln4N8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN4_k10) * (BlN8C) * (((Ln4APC) / ((Ln4APC + LN4_hs10))))) + ((LNBlood_xi7) * (BlN8C))))))) - (((LNBlood_xi8) * (Ln4N8C))))) - (((LN4_k11) * (Ln4N8C) * (Ln4APC) * ((((Ln4E4C + ((LNBlood_Wp4) * (Ln4P4C)))) / ((Ln4E4C + ((LNBlood_Wp4) * (Ln4P4C)) + LN4_hs11)))))))  # d/dt(Ln4N8C) RHS (SBML assignmentRule)
    Ln4N8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN4_k10) * (BlN8NC) * (((Ln4APC) / ((Ln4APC + LN4_hs10))))) + ((LNBlood_xi7) * (BlN8NC))))))) - (((LNBlood_xi8) * (Ln4N8NC))))  # d/dt(Ln4N8NC) RHS (SBML assignmentRule)
    Ln4P4Cprime <- (((((((0 + ((Ln4APC) * ((((LN4_k2) * (Ln4N4C)) + ((LN4_k3) * (Ln4CM4C))))) + ((LN4_k4) * (Ln4P4C) * (((1) - (((Ln4P4C) / (LN4_rho1))))) * (((Ln4APC) / ((Ln4APC + LN4_hs4))))))) - (((LN4_k5) * (Ln4P4C) * (((Ln4APC) / ((Ln4APC + LN4_hs5)))))))) - (((LN4_k6) * (Ln4P4C) * (((1) - (((Ln4APC) / ((Ln4APC + LN4_hs5)))))))))) - (((LN4_mu6) * (Ln4P4C))))  # d/dt(Ln4P4C) RHS (SBML assignmentRule)
    Ln4P8Cprime <- (((((((0 + ((LN4_k11) * (Ln4N8C) * (Ln4APC) * ((((Ln4E4C + ((LNBlood_Wp4) * (Ln4P4C)))) / ((Ln4E4C + ((LNBlood_Wp4) * (Ln4P4C)) + LN4_hs11))))) + ((LN4_k12) * (Ln4CM8C) * (Ln4APC)) + ((LN4_k13) * (Ln4P8C) * (((1) - (((Ln4P8C) / (LN4_rho1))))) * (((Ln4APC) / ((Ln4APC + LN4_hs13))))))) - (((LN4_k14) * (Ln4P8C) * (((Ln4APC) / ((Ln4APC + LN4_hs14)))))))) - (((LN4_k15) * (Ln4P8C) * (((1) - (((Ln4APC) / ((Ln4APC + LN4_hs14)))))))))) - (((LN4_mu7) * (Ln4P8C))))  # d/dt(Ln4P8C) RHS (SBML assignmentRule)
    Ln5BEApopTcell <- (lymphGran5_k52)*(lymphGran5_nfracc)*(Ln5BI)*((((Ln5G8C)*((Ln5G4C)/((Ln5G4C)+(lymphGran5_cLnE4C))) + (lymphGran5_w1)*(Ln5G4C))) / ((((Ln5G8C)*((Ln5G4C)/((Ln5G4C)+(lymphGran5_cLnE4C))) + (lymphGran5_w1)*(Ln5G4C))) + (Ln5MI)*(lymphGran5_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln5MiBurstBact <- (lymphGran5_k17)*(lymphGran5_n1)*(Ln5MI)*((Ln5BI)^(lymphGran5_Power) / ((Ln5BI)^(lymphGran5_Power) + ((lymphGran5_n1)*(Ln5MI))^(lymphGran5_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln5BEprime <- (((((((((0 + ((lymphGran5_alpha20) * (Ln5BE) * (((1) - (((Ln5BE) / (lymphGran5_n3)))))) + ((lymphGran5_muMI) * (lymphGran5_frac) * (Ln5BI)) + Ln5MiBurstBact + Ln5BEApopTcell)) - (((lymphGran5_k2) * (((lymphGran5_n1) / (2))) * (Ln5MR) * (((Ln5BE) / ((Ln5BE + lymphGran5_c9)))))))) - (((lymphGran5_k15) * (Ln5MA) * (Ln5BE))))) - (((lymphGran5_k18) * (Ln5MR) * (Ln5BE))))) - (((lymphGran5_muBE) * (Ln5BE))))  # d/dt(Ln5BE) RHS (SBML assignmentRule)
    Ln5ICGrowth <- (lymphGran5_alpha19)*(Ln5BI)*(1 - (Ln5BI)/((Ln5MI)*(lymphGran5_n1)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln5MiKillBact <- (lymphGran5_k52)*(Ln5BI)*((((Ln5G8C)*((Ln5G4C)/((Ln5G4C)+(lymphGran5_cLnE4C))) + (lymphGran5_w1)*(Ln5G4C))) / ((((Ln5G8C)*((Ln5G4C)/((Ln5G4C)+(lymphGran5_cLnE4C))) + (lymphGran5_w1)*(Ln5G4C))) + (Ln5MI)*(lymphGran5_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln5BIprime <- (((((((((0 + Ln5ICGrowth + ((lymphGran5_k2) * (((lymphGran5_n1) / (2))) * (Ln5MR) * (((Ln5BE) / ((Ln5BE + lymphGran5_c9))))))) - (Ln5MiBurstBact))) - (Ln5MiKillBact))) - (((lymphGran5_muMI) * (Ln5BI))))) - (((lymphGran5_muBI) * (Ln5BI))))  # d/dt(Ln5BI) RHS (SBML assignmentRule)
    Ln5CM4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN5_k8) * (BlCM4C) * (((Ln5APC) / ((Ln5APC + LN5_hs8))))) + ((LNBlood_xi4) * (BlCM4C))))) + ((LN5_k6) * (Ln5P4C) * (((1) - (((Ln5APC) / ((Ln5APC + LN5_hs5))))))))) - (((LN5_k3) * (Ln5CM4C) * (Ln5APC))))) - (((LNBlood_xi5) * (Ln5CM4C))))  # d/dt(Ln5CM4C) RHS (SBML assignmentRule)
    Ln5CM4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN5_k8) * (BlCM4NC) * (((Ln5APC) / ((Ln5APC + LN5_hs8))))) + ((LNBlood_xi4) * (BlCM4NC))))))) - (((LNBlood_xi5) * (Ln5CM4NC))))  # d/dt(Ln5CM4NC) RHS (SBML assignmentRule)
    Ln5CM8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN5_k17) * (BlCM8C) * (((Ln5APC) / ((Ln5APC + LN5_hs17))))) + ((LNBlood_xi10) * (BlCM8C))))) + ((LN5_k15) * (Ln5P8C) * (((1) - (((Ln5APC) / ((Ln5APC + LN5_hs14))))))))) - (((LN5_k12) * (Ln5CM8C) * (Ln5APC))))) - (((LNBlood_xi11) * (Ln5CM8C))))  # d/dt(Ln5CM8C) RHS (SBML assignmentRule)
    Ln5CM8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN5_k17) * (BlCM8NC) * (((Ln5APC) / ((Ln5APC + LN5_hs17))))) + ((LNBlood_xi10) * (BlCM8NC))))))) - (((LNBlood_xi11) * (Ln5CM8NC))))  # d/dt(Ln5CM8NC) RHS (SBML assignmentRule)
    Ln5E4DiffInprime <- ((LN5_k5) * (Ln5P4C) * (((Ln5APC) / ((Ln5APC + LN5_hs5)))))  # d/dt(Ln5E4DiffIn) RHS (SBML assignmentRule)
    Ln5E4DiffOutprime <- ((LN5_k7) * (Ln5E4C))  # d/dt(Ln5E4DiffOut) RHS (SBML assignmentRule)
    Ln5GranulomaE4Recruit <- ((lymphGran5MacsSat) * (LymphGran5_xi3) * (Ln5E4C))  # SBML assignmentRule
    Ln5E4Cprime <- (((((((0 + Ln5E4DiffInprime)) - (Ln5E4Effluxprime))) - (Ln5GranulomaE4Recruit))) - (Ln5E4DiffOutprime))  # d/dt(Ln5E4C) RHS (SBML assignmentRule)
    Ln5E8DiffInprime <- ((LN5_k14) * (Ln5P8C) * (((Ln5APC) / ((Ln5APC + LN5_hs14)))))  # d/dt(Ln5E8DiffIn) RHS (SBML assignmentRule)
    Ln5E8DiffOutprime <- ((LN5_k16) * (Ln5E8C))  # d/dt(Ln5E8DiffOut) RHS (SBML assignmentRule)
    Ln5GranulomaE8Recruit <- ((lymphGran5MacsSat) * (LymphGran5_xi9) * (Ln5E8C))  # SBML assignmentRule
    Ln5E8Cprime <- (((((((0 + Ln5E8DiffInprime)) - (Ln5E8Effluxprime))) - (Ln5GranulomaE8Recruit))) - (Ln5E8DiffOutprime))  # d/dt(Ln5E8C) RHS (SBML assignmentRule)
    Ln5EM4Cprime <- (((0 + ((LN5_k7) * (Ln5E4C)))) - (((LNBlood_xi6) * (Ln5EM4C))))  # d/dt(Ln5EM4C) RHS (SBML assignmentRule)
    Ln5EM8Cprime <- (((0 + ((LN5_k16) * (Ln5E8C)))) - (((LNBlood_xi12) * (Ln5EM8C))))  # d/dt(Ln5EM8C) RHS (SBML assignmentRule)
    Ln5G4Cprime <- (0 + Ln5GranulomaE4Recruit + ((LN5_k9) * (Ln5G4C) * (((LN5_rho2) / ((Ln5G4C + LN5_rho2)))) * (((Ln5MI) / ((Ln5MI + LN5_hs6))))))  # d/dt(Ln5G4C) RHS (SBML assignmentRule)
    Ln5G8Cprime <- (0 + Ln5GranulomaE8Recruit + ((LN5_k19) * (Ln5G8C) * (((LN5_rho3) / ((Ln5G8C + LN5_rho3)))) * (((Ln5MI) / ((Ln5MI + LN5_hs16))))))  # d/dt(Ln5G8C) RHS (SBML assignmentRule)
    Ln5MAprime <- (((0 + ((lymphGran5_k3) * (Ln5MR) * ((((Ln5BE + ((lymphGran5_w1) * (Ln5BI)))) / ((Ln5BE + ((lymphGran5_w1) * (Ln5BI)) + lymphGran5_c8)))) * (((Ln5G4C) / ((Ln5G4C + lymphGran5_hs4))))))) - (((lymphGran5_muMA) * (Ln5MA))))  # d/dt(Ln5MA) RHS (SBML assignmentRule)
    Ln5MiBurst <- (lymphGran5_k17)*(Ln5MI)*((Ln5BI)^(lymphGran5_Power) / ((Ln5BI)^(lymphGran5_Power) + ((lymphGran5_n1)*(Ln5MI))^(lymphGran5_Power)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln5MiKill <- (lymphGran5_k52)*(Ln5MI)*((((Ln5G8C)*((Ln5G4C)/((Ln5G4C)+(lymphGran5_cLnE4C))) + (lymphGran5_w1)*(Ln5G4C))) / ((((Ln5G8C)*((Ln5G4C)/((Ln5G4C)+(lymphGran5_cLnE4C))) + (lymphGran5_w1)*(Ln5G4C))) + (Ln5MI)*(lymphGran5_c52)))  # reconstructed granuloma flux (S1 Appendix sec 3)
    Ln5MIprime <- (((((((0 + ((lymphGran5_k2) * (Ln5MR) * (((Ln5BE) / ((Ln5BE + lymphGran5_c9))))))) - (Ln5MiBurst))) - (Ln5MiKill))) - (((lymphGran5_muMI) * (Ln5MI))))  # d/dt(Ln5MI) RHS (SBML assignmentRule)
    Ln5MRprime <- (((((((0 + ((lymphGran5_alpha4a) * ((Ln5MA + ((lymphGran5_w2) * (Ln5MI)))) * (((1) - (((Ln5MR) / (lymphGran5_n2)))))))) - (((lymphGran5_k2) * (Ln5MR) * (((Ln5BE) / ((Ln5BE + lymphGran5_c9)))))))) - (((lymphGran5_k3) * (Ln5MR) * ((((Ln5BE + ((lymphGran5_w1) * (Ln5BI)))) / ((Ln5BE + ((lymphGran5_w1) * (Ln5BI)) + lymphGran5_c8)))) * (((Ln5G4C) / ((Ln5G4C + lymphGran5_hs4)))))))) - (((lymphGran5_muMR) * (Ln5MR))))  # d/dt(Ln5MR) RHS (SBML assignmentRule)
    Ln5N4Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN5_k1) * (BlN4C) * (((Ln5APC) / ((Ln5APC + LN5_hs1))))) + ((LNBlood_xi1) * (BlN4C))))))) - (((LNBlood_xi2) * (Ln5N4C))))) - (((LN5_k2) * (Ln5N4C) * (Ln5APC))))  # d/dt(Ln5N4C) RHS (SBML assignmentRule)
    Ln5N4NCprime <- (((0 + ((LNBlood_alfa) * ((((LN5_k1) * (BlN4NC) * (((Ln5APC) / ((Ln5APC + LN5_hs1))))) + ((LNBlood_xi1) * (BlN4NC))))))) - (((LNBlood_xi2) * (Ln5N4NC))))  # d/dt(Ln5N4NC) RHS (SBML assignmentRule)
    Ln5N8Cprime <- (((((0 + ((LNBlood_alfa) * ((((LN5_k10) * (BlN8C) * (((Ln5APC) / ((Ln5APC + LN5_hs10))))) + ((LNBlood_xi7) * (BlN8C))))))) - (((LNBlood_xi8) * (Ln5N8C))))) - (((LN5_k11) * (Ln5N8C) * (Ln5APC) * ((((Ln5E4C + ((LNBlood_Wp4) * (Ln5P4C)))) / ((Ln5E4C + ((LNBlood_Wp4) * (Ln5P4C)) + LN5_hs11)))))))  # d/dt(Ln5N8C) RHS (SBML assignmentRule)
    Ln5N8NCprime <- (((0 + ((LNBlood_alfa) * ((((LN5_k10) * (BlN8NC) * (((Ln5APC) / ((Ln5APC + LN5_hs10))))) + ((LNBlood_xi7) * (BlN8NC))))))) - (((LNBlood_xi8) * (Ln5N8NC))))  # d/dt(Ln5N8NC) RHS (SBML assignmentRule)
    Ln5P4Cprime <- (((((((0 + ((Ln5APC) * ((((LN5_k2) * (Ln5N4C)) + ((LN5_k3) * (Ln5CM4C))))) + ((LN5_k4) * (Ln5P4C) * (((1) - (((Ln5P4C) / (LN5_rho1))))) * (((Ln5APC) / ((Ln5APC + LN5_hs4))))))) - (((LN5_k5) * (Ln5P4C) * (((Ln5APC) / ((Ln5APC + LN5_hs5)))))))) - (((LN5_k6) * (Ln5P4C) * (((1) - (((Ln5APC) / ((Ln5APC + LN5_hs5)))))))))) - (((LN5_mu6) * (Ln5P4C))))  # d/dt(Ln5P4C) RHS (SBML assignmentRule)
    Ln5P8Cprime <- (((((((0 + ((LN5_k11) * (Ln5N8C) * (Ln5APC) * ((((Ln5E4C + ((LNBlood_Wp4) * (Ln5P4C)))) / ((Ln5E4C + ((LNBlood_Wp4) * (Ln5P4C)) + LN5_hs11))))) + ((LN5_k12) * (Ln5CM8C) * (Ln5APC)) + ((LN5_k13) * (Ln5P8C) * (((1) - (((Ln5P8C) / (LN5_rho1))))) * (((Ln5APC) / ((Ln5APC + LN5_hs13))))))) - (((LN5_k14) * (Ln5P8C) * (((Ln5APC) / ((Ln5APC + LN5_hs14)))))))) - (((LN5_k15) * (Ln5P8C) * (((1) - (((Ln5APC) / ((Ln5APC + LN5_hs14)))))))))) - (((LN5_mu7) * (Ln5P8C))))  # d/dt(Ln5P8C) RHS (SBML assignmentRule)

    # ============ ODEs: d/dt(state) = <state>prime ============
    d/dt(BlN4C) <- BlN4Cprime
    d/dt(BlE4C) <- BlE4Cprime
    d/dt(BlCM4C) <- BlCM4Cprime
    d/dt(BlEM4C) <- BlEM4Cprime
    d/dt(BlN8C) <- BlN8Cprime
    d/dt(BlE8C) <- BlE8Cprime
    d/dt(BlCM8C) <- BlCM8Cprime
    d/dt(BlEM8C) <- BlEM8Cprime
    d/dt(BlN4NC) <- BlN4NCprime
    d/dt(BlE4NC) <- BlE4NCprime
    d/dt(BlCM4NC) <- BlCM4NCprime
    d/dt(BlEM4NC) <- BlEM4NCprime
    d/dt(BlN8NC) <- BlN8NCprime
    d/dt(BlE8NC) <- BlE8NCprime
    d/dt(BlCM8NC) <- BlCM8NCprime
    d/dt(BlEM8NC) <- BlEM8NCprime
    d/dt(Ln1N4C) <- Ln1N4Cprime
    d/dt(Ln1P4C) <- Ln1P4Cprime
    d/dt(Ln1E4C) <- Ln1E4Cprime
    d/dt(Ln1G4C) <- Ln1G4Cprime
    d/dt(Ln1CM4C) <- Ln1CM4Cprime
    d/dt(Ln1EM4C) <- Ln1EM4Cprime
    d/dt(Ln1N8C) <- Ln1N8Cprime
    d/dt(Ln1P8C) <- Ln1P8Cprime
    d/dt(Ln1E8C) <- Ln1E8Cprime
    d/dt(Ln1G8C) <- Ln1G8Cprime
    d/dt(Ln1CM8C) <- Ln1CM8Cprime
    d/dt(Ln1EM8C) <- Ln1EM8Cprime
    d/dt(Ln1N4NC) <- Ln1N4NCprime
    d/dt(Ln1CM4NC) <- Ln1CM4NCprime
    d/dt(Ln1N8NC) <- Ln1N8NCprime
    d/dt(Ln1CM8NC) <- Ln1CM8NCprime
    d/dt(Ln1MR) <- Ln1MRprime
    d/dt(Ln1MI) <- Ln1MIprime
    d/dt(Ln1MA) <- Ln1MAprime
    d/dt(Ln1BI) <- Ln1BIprime
    d/dt(Ln1BE) <- Ln1BEprime
    d/dt(Ln2N4C) <- Ln2N4Cprime
    d/dt(Ln2P4C) <- Ln2P4Cprime
    d/dt(Ln2E4C) <- Ln2E4Cprime
    d/dt(Ln2G4C) <- Ln2G4Cprime
    d/dt(Ln2CM4C) <- Ln2CM4Cprime
    d/dt(Ln2EM4C) <- Ln2EM4Cprime
    d/dt(Ln2N8C) <- Ln2N8Cprime
    d/dt(Ln2P8C) <- Ln2P8Cprime
    d/dt(Ln2E8C) <- Ln2E8Cprime
    d/dt(Ln2G8C) <- Ln2G8Cprime
    d/dt(Ln2CM8C) <- Ln2CM8Cprime
    d/dt(Ln2EM8C) <- Ln2EM8Cprime
    d/dt(Ln2N4NC) <- Ln2N4NCprime
    d/dt(Ln2CM4NC) <- Ln2CM4NCprime
    d/dt(Ln2N8NC) <- Ln2N8NCprime
    d/dt(Ln2CM8NC) <- Ln2CM8NCprime
    d/dt(Ln2MR) <- Ln2MRprime
    d/dt(Ln2MI) <- Ln2MIprime
    d/dt(Ln2MA) <- Ln2MAprime
    d/dt(Ln2BI) <- Ln2BIprime
    d/dt(Ln2BE) <- Ln2BEprime
    d/dt(Ln3N4C) <- Ln3N4Cprime
    d/dt(Ln3P4C) <- Ln3P4Cprime
    d/dt(Ln3E4C) <- Ln3E4Cprime
    d/dt(Ln3G4C) <- Ln3G4Cprime
    d/dt(Ln3CM4C) <- Ln3CM4Cprime
    d/dt(Ln3EM4C) <- Ln3EM4Cprime
    d/dt(Ln3N8C) <- Ln3N8Cprime
    d/dt(Ln3P8C) <- Ln3P8Cprime
    d/dt(Ln3E8C) <- Ln3E8Cprime
    d/dt(Ln3G8C) <- Ln3G8Cprime
    d/dt(Ln3CM8C) <- Ln3CM8Cprime
    d/dt(Ln3EM8C) <- Ln3EM8Cprime
    d/dt(Ln3N4NC) <- Ln3N4NCprime
    d/dt(Ln3CM4NC) <- Ln3CM4NCprime
    d/dt(Ln3N8NC) <- Ln3N8NCprime
    d/dt(Ln3CM8NC) <- Ln3CM8NCprime
    d/dt(Ln3MR) <- Ln3MRprime
    d/dt(Ln3MI) <- Ln3MIprime
    d/dt(Ln3MA) <- Ln3MAprime
    d/dt(Ln3BI) <- Ln3BIprime
    d/dt(Ln3BE) <- Ln3BEprime
    d/dt(Ln4N4C) <- Ln4N4Cprime
    d/dt(Ln4P4C) <- Ln4P4Cprime
    d/dt(Ln4E4C) <- Ln4E4Cprime
    d/dt(Ln4G4C) <- Ln4G4Cprime
    d/dt(Ln4CM4C) <- Ln4CM4Cprime
    d/dt(Ln4EM4C) <- Ln4EM4Cprime
    d/dt(Ln4N8C) <- Ln4N8Cprime
    d/dt(Ln4P8C) <- Ln4P8Cprime
    d/dt(Ln4E8C) <- Ln4E8Cprime
    d/dt(Ln4G8C) <- Ln4G8Cprime
    d/dt(Ln4CM8C) <- Ln4CM8Cprime
    d/dt(Ln4EM8C) <- Ln4EM8Cprime
    d/dt(Ln4N4NC) <- Ln4N4NCprime
    d/dt(Ln4CM4NC) <- Ln4CM4NCprime
    d/dt(Ln4N8NC) <- Ln4N8NCprime
    d/dt(Ln4CM8NC) <- Ln4CM8NCprime
    d/dt(Ln4MR) <- Ln4MRprime
    d/dt(Ln4MI) <- Ln4MIprime
    d/dt(Ln4MA) <- Ln4MAprime
    d/dt(Ln4BI) <- Ln4BIprime
    d/dt(Ln4BE) <- Ln4BEprime
    d/dt(Ln5N4C) <- Ln5N4Cprime
    d/dt(Ln5P4C) <- Ln5P4Cprime
    d/dt(Ln5E4C) <- Ln5E4Cprime
    d/dt(Ln5G4C) <- Ln5G4Cprime
    d/dt(Ln5CM4C) <- Ln5CM4Cprime
    d/dt(Ln5EM4C) <- Ln5EM4Cprime
    d/dt(Ln5N8C) <- Ln5N8Cprime
    d/dt(Ln5P8C) <- Ln5P8Cprime
    d/dt(Ln5E8C) <- Ln5E8Cprime
    d/dt(Ln5G8C) <- Ln5G8Cprime
    d/dt(Ln5CM8C) <- Ln5CM8Cprime
    d/dt(Ln5EM8C) <- Ln5EM8Cprime
    d/dt(Ln5N4NC) <- Ln5N4NCprime
    d/dt(Ln5CM4NC) <- Ln5CM4NCprime
    d/dt(Ln5N8NC) <- Ln5N8NCprime
    d/dt(Ln5CM8NC) <- Ln5CM8NCprime
    d/dt(Ln5MR) <- Ln5MRprime
    d/dt(Ln5MI) <- Ln5MIprime
    d/dt(Ln5MA) <- Ln5MAprime
    d/dt(Ln5BI) <- Ln5BIprime
    d/dt(Ln5BE) <- Ln5BEprime
    d/dt(Ln1E4Efflux) <- Ln1E4Effluxprime
    d/dt(Ln2E4Efflux) <- Ln2E4Effluxprime
    d/dt(Ln3E4Efflux) <- Ln3E4Effluxprime
    d/dt(Ln4E4Efflux) <- Ln4E4Effluxprime
    d/dt(Ln5E4Efflux) <- Ln5E4Effluxprime
    d/dt(Ln1E8Efflux) <- Ln1E8Effluxprime
    d/dt(Ln2E8Efflux) <- Ln2E8Effluxprime
    d/dt(Ln3E8Efflux) <- Ln3E8Effluxprime
    d/dt(Ln4E8Efflux) <- Ln4E8Effluxprime
    d/dt(Ln5E8Efflux) <- Ln5E8Effluxprime
    d/dt(Ln1E4DiffIn) <- Ln1E4DiffInprime
    d/dt(Ln2E4DiffIn) <- Ln2E4DiffInprime
    d/dt(Ln3E4DiffIn) <- Ln3E4DiffInprime
    d/dt(Ln4E4DiffIn) <- Ln4E4DiffInprime
    d/dt(Ln5E4DiffIn) <- Ln5E4DiffInprime
    d/dt(Ln1E8DiffIn) <- Ln1E8DiffInprime
    d/dt(Ln2E8DiffIn) <- Ln2E8DiffInprime
    d/dt(Ln3E8DiffIn) <- Ln3E8DiffInprime
    d/dt(Ln4E8DiffIn) <- Ln4E8DiffInprime
    d/dt(Ln5E8DiffIn) <- Ln5E8DiffInprime
    d/dt(Ln1E4DiffOut) <- Ln1E4DiffOutprime
    d/dt(Ln2E4DiffOut) <- Ln2E4DiffOutprime
    d/dt(Ln3E4DiffOut) <- Ln3E4DiffOutprime
    d/dt(Ln4E4DiffOut) <- Ln4E4DiffOutprime
    d/dt(Ln5E4DiffOut) <- Ln5E4DiffOutprime
    d/dt(Ln1E8DiffOut) <- Ln1E8DiffOutprime
    d/dt(Ln2E8DiffOut) <- Ln2E8DiffOutprime
    d/dt(Ln3E8DiffOut) <- Ln3E8DiffOutprime
    d/dt(Ln4E8DiffOut) <- Ln4E8DiffOutprime
    d/dt(Ln5E8DiffOut) <- Ln5E8DiffOutprime

    # ============ initial conditions (SBML initialConcentration) ============
    BlN4C(0) <- 59.0185
    BlE4C(0) <- 0
    BlCM4C(0) <- 0
    BlEM4C(0) <- 0
    BlN8C(0) <- 59.0185
    BlE8C(0) <- 0
    BlCM8C(0) <- 0
    BlEM8C(0) <- 0
    BlN4NC(0) <- 763.2646
    BlE4NC(0) <- 176.5329
    BlCM4NC(0) <- 269.4076
    BlEM4NC(0) <- 127.433
    BlN8NC(0) <- 763.2646
    BlE8NC(0) <- 176.5329
    BlCM8NC(0) <- 269.4076
    BlEM8NC(0) <- 127.433
    Ln1N4C(0) <- 2283.5927
    Ln1P4C(0) <- 0
    Ln1E4C(0) <- 0
    Ln1G4C(0) <- 0
    Ln1CM4C(0) <- 0
    Ln1EM4C(0) <- 0
    Ln1N8C(0) <- 2283.5927
    Ln1P8C(0) <- 0
    Ln1E8C(0) <- 0
    Ln1G8C(0) <- 0
    Ln1CM8C(0) <- 0
    Ln1EM8C(0) <- 0
    Ln1N4NC(0) <- 29532.8446
    Ln1CM4NC(0) <- 10424.1339
    Ln1N8NC(0) <- 29532.8446
    Ln1CM8NC(0) <- 10424.1339
    Ln1MR(0) <- 0
    Ln1MI(0) <- 0
    Ln1MA(0) <- 0
    Ln1BI(0) <- 0
    Ln1BE(0) <- 0
    Ln2N4C(0) <- 2283.5927
    Ln2P4C(0) <- 0
    Ln2E4C(0) <- 0
    Ln2G4C(0) <- 0
    Ln2CM4C(0) <- 0
    Ln2EM4C(0) <- 0
    Ln2N8C(0) <- 2283.5927
    Ln2P8C(0) <- 0
    Ln2E8C(0) <- 0
    Ln2G8C(0) <- 0
    Ln2CM8C(0) <- 0
    Ln2EM8C(0) <- 0
    Ln2N4NC(0) <- 29532.8446
    Ln2CM4NC(0) <- 10424.1339
    Ln2N8NC(0) <- 29532.8446
    Ln2CM8NC(0) <- 10424.1339
    Ln2MR(0) <- 0
    Ln2MI(0) <- 0
    Ln2MA(0) <- 0
    Ln2BI(0) <- 0
    Ln2BE(0) <- 0
    Ln3N4C(0) <- 2283.5927
    Ln3P4C(0) <- 0
    Ln3E4C(0) <- 0
    Ln3G4C(0) <- 0
    Ln3CM4C(0) <- 0
    Ln3EM4C(0) <- 0
    Ln3N8C(0) <- 2283.5927
    Ln3P8C(0) <- 0
    Ln3E8C(0) <- 0
    Ln3G8C(0) <- 0
    Ln3CM8C(0) <- 0
    Ln3EM8C(0) <- 0
    Ln3N4NC(0) <- 29532.8446
    Ln3CM4NC(0) <- 10424.1339
    Ln3N8NC(0) <- 29532.8446
    Ln3CM8NC(0) <- 10424.1339
    Ln3MR(0) <- 0
    Ln3MI(0) <- 0
    Ln3MA(0) <- 0
    Ln3BI(0) <- 0
    Ln3BE(0) <- 0
    Ln4N4C(0) <- 2283.5927
    Ln4P4C(0) <- 0
    Ln4E4C(0) <- 0
    Ln4G4C(0) <- 0
    Ln4CM4C(0) <- 0
    Ln4EM4C(0) <- 0
    Ln4N8C(0) <- 2283.5927
    Ln4P8C(0) <- 0
    Ln4E8C(0) <- 0
    Ln4G8C(0) <- 0
    Ln4CM8C(0) <- 0
    Ln4EM8C(0) <- 0
    Ln4N4NC(0) <- 29532.8446
    Ln4CM4NC(0) <- 10424.1339
    Ln4N8NC(0) <- 29532.8446
    Ln4CM8NC(0) <- 10424.1339
    Ln4MR(0) <- 0
    Ln4MI(0) <- 0
    Ln4MA(0) <- 0
    Ln4BI(0) <- 0
    Ln4BE(0) <- 0
    Ln5N4C(0) <- 2283.5927
    Ln5P4C(0) <- 0
    Ln5E4C(0) <- 0
    Ln5G4C(0) <- 0
    Ln5CM4C(0) <- 0
    Ln5EM4C(0) <- 0
    Ln5N8C(0) <- 2283.5927
    Ln5P8C(0) <- 0
    Ln5E8C(0) <- 0
    Ln5G8C(0) <- 0
    Ln5CM8C(0) <- 0
    Ln5EM8C(0) <- 0
    Ln5N4NC(0) <- 29532.8446
    Ln5CM4NC(0) <- 10424.1339
    Ln5N8NC(0) <- 29532.8446
    Ln5CM8NC(0) <- 10424.1339
    Ln5MR(0) <- 0
    Ln5MI(0) <- 0
    Ln5MA(0) <- 0
    Ln5BI(0) <- 0
    Ln5BE(0) <- 0
    Ln1E4Efflux(0) <- 0
    Ln2E4Efflux(0) <- 0
    Ln3E4Efflux(0) <- 0
    Ln4E4Efflux(0) <- 0
    Ln5E4Efflux(0) <- 0
    Ln1E8Efflux(0) <- 0
    Ln2E8Efflux(0) <- 0
    Ln3E8Efflux(0) <- 0
    Ln4E8Efflux(0) <- 0
    Ln5E8Efflux(0) <- 0
    Ln1E4DiffIn(0) <- 0
    Ln2E4DiffIn(0) <- 0
    Ln3E4DiffIn(0) <- 0
    Ln4E4DiffIn(0) <- 0
    Ln5E4DiffIn(0) <- 0
    Ln1E8DiffIn(0) <- 0
    Ln2E8DiffIn(0) <- 0
    Ln3E8DiffIn(0) <- 0
    Ln4E8DiffIn(0) <- 0
    Ln5E8DiffIn(0) <- 0
    Ln1E4DiffOut(0) <- 0
    Ln2E4DiffOut(0) <- 0
    Ln3E4DiffOut(0) <- 0
    Ln4E4DiffOut(0) <- 0
    Ln5E4DiffOut(0) <- 0
    Ln1E8DiffOut(0) <- 0
    Ln2E8DiffOut(0) <- 0
    Ln3E8DiffOut(0) <- 0
    Ln4E8DiffOut(0) <- 0
    Ln5E8DiffOut(0) <- 0

    # ============ derived outputs ============
    Btot_LN1 <- Ln1BI + Ln1BE   # total LN 1 granuloma bacterial load (CFU)
    Btot_LN2 <- Ln2BI + Ln2BE   # total LN 2 granuloma bacterial load (CFU)
    sFDG_LN1 <- 2*Ln1P4C + 4*Ln1E4C + 4*Ln1G4C + 3*Ln1CM4C + 3*Ln1EM4C + 2*Ln1P8C + 4*Ln1E8C + 4*Ln1G8C + 3*Ln1CM8C + 3*Ln1EM8C + 5*Ln1MI + 6*Ln1MA   # simulated FDG avidity (eq e033)
    sFDG_LN2 <- 2*Ln2P4C + 4*Ln2E4C + 4*Ln2G4C + 3*Ln2CM4C + 3*Ln2EM4C + 2*Ln2P8C + 4*Ln2E8C + 4*Ln2G8C + 3*Ln2CM8C + 3*Ln2EM8C + 5*Ln2MI + 6*Ln2MA   # simulated FDG avidity (eq e033)
  })
}
