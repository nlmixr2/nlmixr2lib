Cadot_2024_ibrutinib_cll_phl <- function() {
  description <- paste(
    "QSP / semi-mechanistic cell-kinetic model. Deterministic model of leukemic B-cell and T-cell dynamics in",
    "blood and lymph nodes of patients with chronic lymphocytic leukemia (CLL) during ibrutinib treatment,",
    "fitted by least squares to the group-mean cell counts of the prolonged-hyperlymphocytosis (pHL) group of",
    "Cadot 2024 cohort 1 (ALC at month 3 larger than at month 0; n = 13). Same six normalised ODE states as",
    "the paper's mixed-effects model (leukemic CD19+/CD5+ B cells in lymph nodes and blood; CD4, CD8, NK",
    "and regulatory T cells in blood), all starting at 1. Ibrutinib is not an input: time 0 is the start of",
    "continuous treatment. No inter-individual variability and no residual-error model (values not",
    "reported). The six pre-treatment counts are covariates. Companion fits:",
    "modellib('Cadot_2024_ibrutinib_cll_thl') (tHL group) and modellib('Cadot_2024_ibrutinib_cll')",
    "(nonlinear mixed-effects model)."
  )
  reference <- paste(
    "Cadot S, Audebert C, Dion C, Ken S, Dupre L, Largeaud L, Laurent C, Ysebaert L, Crauste F,",
    "Quillet-Mary A. New pharmacodynamic parameters linked with ibrutinib responses in chronic",
    "lymphocytic leukemia: Prospective study in real-world patients and mathematical modeling.",
    "PLoS Med. 2024;21(7):e1004430. doi:10.1371/journal.pmed.1004430.",
    "Structure from main-text Fig 4A and S1 File Modeling Section 1 (selected model 26);",
    "parameter values from S5 Table (pHL group)."
  )
  vignette <- "Cadot_2024_ibrutinib_cll"
  paper_specific_compartments <- c(
    "cll_lnode",
    "cll_blood",
    "cd4_blood",
    "cd8_blood",
    "nk_blood",
    "treg_blood"
  )
  paper_specific_parameters <- c("lk_cll_lnode_cll_blood")

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; time 0 is the start of continuous ibrutinib treatment)",
    concentration = "normalised cell count (fraction of the pre-treatment count; 1 = baseline)"
  )

  covariateData <- list(
    LEUKEMIC_BCELL_LYMPH_NODE_BASE = list(
      description = paste(
        "Pre-treatment leukemic (CD19+/CD5+) B-cell count in lymph nodes, B_LN^0, estimated from",
        "whole-body MRI lymph-node volume."
      ),
      units = "10^9 cells",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Group-mean value for the pHL group. Cadot 2024 prints neither the value nor the unit of B_LN^0 nor",
        "the MRI-volume-to-count conversion; the unit 10^9 cells is inferred. It must be on the scale of Fin",
        "(S5 Table 'cells.d-1'); the lymph-node panel of Fig 4C implies about 1000 for this group (see the",
        "vignette). Every long-run steady state of the model is independent of B_LN^0; it shapes only the",
        "transient."
      ),
      source_name = "B_LN^0"
    ),
    BLBCELL = list(
      description = "Pre-treatment leukemic CD19+/CD5+ B-cell count in blood, B_bl^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Group-mean value. Divided by 1000 in the model to give the paper's G/L (10^9 cells/L). pHL",
        "cohort-1 mean read from Fig 2C: about 68 x 10^9 cells/L (68000 cells/uL)."
      ),
      source_name = "B_bl^0"
    ),
    CD4_ABS = list(
      description = "Pre-treatment CD4 T-cell count in blood, T_4^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline only. Divided by 1000 in the model (10^9 cells/L); pHL mean from Fig 2A about 1.07 x 10^9 cells/L.",
      source_name = "T_4^0"
    ),
    CD8_ABS = list(
      description = "Pre-treatment CD8 T-cell count in blood, T_8^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline only. Divided by 1000 in the model (10^9 cells/L); pHL mean from Fig 2A about 1.10 x 10^9 cells/L.",
      source_name = "T_8^0"
    ),
    NATURAL_KILLER_CELL_ABS = list(
      description = "Pre-treatment natural killer (NK) cell count in blood, T_NK^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline only. Divided by 1000 in the model (10^9 cells/L); pHL mean from Fig 2A about 0.23 x 10^9 cells/L.",
      source_name = "T_NK^0"
    ),
    REGULATORY_TCELL_ABS = list(
      description = "Pre-treatment regulatory CD4 T-cell (Treg) count in blood, T_regs^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline only. Divided by 1000 in the model (10^9 cells/L); it also multiplies every Treg-mediated",
        "death term. pHL mean from Fig 2A ('CD4/Treg') about 0.046 x 10^9 cells/L."
      ),
      source_name = "T_regs^0"
    )
  )

  compartmentData <- list(
    cll_lnode = list(
      analyte = "leukemic CD19+/CD5+ B cells (CLL cells)",
      units = "fraction of pre-treatment count",
      specimen = "tissue",
      verified = TRUE
    ),
    cll_blood = list(
      analyte = "leukemic CD19+/CD5+ B cells (CLL cells)",
      units = "fraction of pre-treatment count",
      specimen = "blood cell",
      verified = TRUE
    ),
    cd4_blood = list(
      analyte = "CD4 T cells",
      units = "fraction of pre-treatment count",
      specimen = "blood cell",
      verified = TRUE
    ),
    cd8_blood = list(
      analyte = "CD8 T cells",
      units = "fraction of pre-treatment count",
      specimen = "blood cell",
      verified = TRUE
    ),
    nk_blood = list(
      analyte = "natural killer cells",
      units = "fraction of pre-treatment count",
      specimen = "blood cell",
      verified = TRUE
    ),
    treg_blood = list(
      analyte = "regulatory CD4 T cells (Tregs)",
      units = "fraction of pre-treatment count",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 13L,
    n_studies = 1L,
    age_median = "70 years (cohort 1 overall)",
    disease_state = paste(
      "Chronic lymphocytic leukemia (CLL) treated with single-agent ibrutinib; prolonged-hyperlymphocytosis",
      "(pHL) group of cohort 1 (32% of 41 patients)"
    ),
    dose_range = "Ibrutinib at the approved CLL dose (dose not stated in the paper); followed for 24 months",
    regions = "France (Toulouse; ClinicalTrials.gov NCT02824159)",
    notes = paste(
      "Fitted to group means of blood counts at months 1, 2, 3, 6, 12, 18 and 24 and of MRI-derived",
      "lymph-node leukemic B-cell counts at months 1, 12 and 24 (S1 File Modeling Section 1.2), with",
      "Data2Dynamics (MATLAB R2019b); confidence intervals from the profile likelihood. Model 26 of 26",
      "candidates had the lowest AICc in both groups (S1 File Modeling Table 2)."
    )
  )

  ini({
    # S5 Table, pHL group column (value and profile-likelihood CI).
    lk_cll_lnode_cll_blood <- log(0.031)
    label("Leukemic B-cell lymph-node exit rate Fout (1/day)") # S5 Table pHL Fout = 0.031 [0.028;0.033] d-1
    lkprod_cll_lnode <- log(3.26)
    label("Leukemic B-cell production rate in lymph nodes Fin (10^9 cells/day)") # S5 Table pHL Fin = 3.26 [3.256;3.261] cells.d-1
    lkdeath <- log(0.021)
    label("Leukemic B-cell death rate muB, same in lymph nodes and blood (1/day)") # S5 Table pHL muB = 0.021 [0.018;0.024] d-1
    lkdeath_cd4_treg <- log(23)
    label("CD4 T-cell Treg-mediated death coefficient mu4 (L/(10^9 cells*day))") # S5 Table pHL mu4 = 23 [18;29] cells-1.d-1
    lkdeath_cd8_treg <- log(23)
    label("CD8 T-cell Treg-mediated death coefficient mu8 (L/(10^9 cells*day))") # S5 Table pHL mu8 = 23 [18;29] cells-1.d-1
    lkdeath_nk_treg <- log(56)
    label("NK-cell Treg-mediated death coefficient muNK (L/(10^9 cells*day))") # S5 Table pHL muNK = 56 [47;67] cells-1.d-1
    lkdeath_treg_treg <- log(270)
    label("Treg self-mediated death coefficient mureg (L/(10^9 cells*day))") # S5 Table pHL mureg = 270 [215;345] cells-1.d-1
  })

  model({
    bln0 <- LEUKEMIC_BCELL_LYMPH_NODE_BASE
    bbl0 <- BLBCELL / 1000
    t40 <- CD4_ABS / 1000
    t80 <- CD8_ABS / 1000
    tnk0 <- NATURAL_KILLER_CELL_ABS / 1000
    treg0 <- REGULATORY_TCELL_ABS / 1000

    k_cll_lnode_cll_blood <- exp(lk_cll_lnode_cll_blood)
    kprod_cll_lnode <- exp(lkprod_cll_lnode)
    kdeath <- exp(lkdeath)
    kdeath_cd4_treg <- exp(lkdeath_cd4_treg)
    kdeath_cd8_treg <- exp(lkdeath_cd8_treg)
    kdeath_nk_treg <- exp(lkdeath_nk_treg)
    kdeath_treg_treg <- exp(lkdeath_treg_treg)

    # Fig 4A; S1 File Modeling System (6) with alpha_in^X = Fout (model 26).
    d/dt(cll_lnode) <- -k_cll_lnode_cll_blood * cll_lnode + kprod_cll_lnode / bln0 - kdeath * cll_lnode
    d/dt(cll_blood) <- k_cll_lnode_cll_blood * (bln0 / bbl0) * cll_lnode - kdeath * cll_blood
    d/dt(cd4_blood) <- k_cll_lnode_cll_blood * (bln0 / t40) * cll_lnode - kdeath_cd4_treg * treg0 * treg_blood * cd4_blood
    d/dt(cd8_blood) <- k_cll_lnode_cll_blood * (bln0 / t80) * cll_lnode - kdeath_cd8_treg * treg0 * treg_blood * cd8_blood
    d/dt(nk_blood) <- k_cll_lnode_cll_blood * (bln0 / tnk0) * cll_lnode - kdeath_nk_treg * treg0 * treg_blood * nk_blood
    d/dt(treg_blood) <- k_cll_lnode_cll_blood * (bln0 / treg0) * cll_lnode - kdeath_treg_treg * treg0 * treg_blood * treg_blood

    cll_lnode(0) <- 1
    cll_blood(0) <- 1
    cd4_blood(0) <- 1
    cd8_blood(0) <- 1
    nk_blood(0) <- 1
    treg_blood(0) <- 1
  })
}
