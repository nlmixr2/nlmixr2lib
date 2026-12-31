Cadot_2024_ibrutinib_cll <- function() {
  description <- paste(
    "QSP / semi-mechanistic cell-kinetic model. Nonlinear mixed-effects model of leukemic B-cell and T-cell",
    "dynamics in blood and lymph nodes of patients with chronic lymphocytic leukemia (CLL) during ibrutinib",
    "treatment (Cadot 2024, cohort 1, n = 41). Six ODE states, every one normalised to the patient's",
    "pre-treatment count so all start at 1: leukemic CD19+/CD5+ B cells in lymph nodes (cll_lnode) and",
    "blood (cll_blood), and CD4, CD8, natural killer (NK) and regulatory CD4 T cells (Tregs) in blood.",
    "Leukemic B cells are produced in lymph nodes at a constant rate Fin, leave them at rate Fout and die at",
    "the same rate in both compartments (Wodarz 2014 structure); each T-cell population enters blood with a",
    "flux Fout * B_LN proportional to the lymph-node leukemic B-cell count and dies at a Tregs-mediated rate",
    "mu_X * Tregs. Ibrutinib is not an input: time 0 is the start of continuous ibrutinib treatment and the",
    "parameters describe the on-treatment dynamics. A categorical covariate for the prolonged-",
    "hyperlymphocytosis (pHL, ALC at month 3 > ALC at month 0) versus transient-hyperlymphocytosis (tHL)",
    "group acts on Fout, Fin and the CD4 T-cell death rate. The six observed pre-treatment counts are",
    "per-subject covariates. Sister models fitted to the group-mean data:",
    "modellib('Cadot_2024_ibrutinib_cll_thl') and modellib('Cadot_2024_ibrutinib_cll_phl')."
  )
  reference <- paste(
    "Cadot S, Audebert C, Dion C, Ken S, Dupre L, Largeaud L, Laurent C, Ysebaert L, Crauste F,",
    "Quillet-Mary A. New pharmacodynamic parameters linked with ibrutinib responses in chronic",
    "lymphocytic leukemia: Prospective study in real-world patients and mathematical modeling.",
    "PLoS Med. 2024;21(7):e1004430. doi:10.1371/journal.pmed.1004430.",
    "Structure from main-text Fig 4A and S1 File Modeling (Sections 1.1 and 2);",
    "parameter values from S6 Table."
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
  paper_specific_parameters <- c("lk_cll_lnode_cll_blood", "cov_lymphocytosis_prolonged_k_cll_lnode_cll_blood")

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; time 0 is the start of continuous ibrutinib treatment)",
    concentration = "normalised cell count (fraction of the patient's pre-treatment count; 1 = baseline)"
  )

  covariateData <- list(
    LYMPHOCYTOSIS_PROLONGED = list(
      description = paste(
        "Ibrutinib-induced lymphocytosis group: 1 = prolonged hyperlymphocytosis (pHL), absolute lymphocyte",
        "count (ALC) at month 3 of treatment larger than at month 0; 0 = transient hyperlymphocytosis (tHL),",
        "ALC at month 3 lower than at month 0."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (transient hyperlymphocytosis, tHL)",
      notes = paste(
        "Time-fixed per subject. The group is defined by the response itself (ALC at month 3 vs month 0), so",
        "it is a post-baseline classification, not a pre-treatment predictor; Cadot 2024 Methods 'Cell count",
        "dynamics study and modeling' and S1 File Modeling Section 2.2.2 (c_i = 1 for pHL, 0 for tHL). Enters",
        "as log(psi) = log(p_pop) + beta * c_i on Fout, Fin and mu_4. Cohort 1: 28 tHL (68%) and 13 pHL (32%)."
      ),
      source_name = "c_i (tHL / pHL group)"
    ),
    LEUKEMIC_BCELL_LYMPH_NODE_BASE = list(
      description = paste(
        "Pre-treatment leukemic (CD19+/CD5+) B-cell count in lymph nodes, B_LN^0, estimated from",
        "whole-body MRI lymph-node volume."
      ),
      units = "10^9 cells",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject; normalises the lymph-node state and scales every lymph-node-to-blood flux.",
        "The unit 10^9 cells is inferred, not printed.",
        "Cadot 2024 does not print the unit or the conversion from MRI volume (mL) to cell count, and reports",
        "no value of B_LN^0. It must be on the same scale as Fin (S6 Table 'cells.d-1') and as the blood",
        "counts, which the model uses in 10^9 cells/L: the long-run blood leukemic B-cell level reproduces",
        "Fig 4C only with the blood baseline in 10^9 cells/L, and the lymph-node panel of Fig 4C then",
        "implies group-mean B_LN^0 of roughly 2500 (tHL) and 1000 (pHL) on that scale (see the vignette)."
      ),
      source_name = "B_LN^0"
    ),
    BLBCELL = list(
      description = "Pre-treatment leukemic CD19+/CD5+ B-cell count in blood, B_bl^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per subject. Cadot 2024 reports counts in G/L (10^9 cells/L = 1000 cells/uL); the model",
        "divides by 1000 to work in 10^9 cells/L. In CLL the CD19+/CD5+ population is the leukemic clone;",
        "cohort-1 group means read from Fig 2C are about 128 (tHL) and 68 (pHL) x 10^9 cells/L."
      ),
      source_name = "B_bl^0"
    ),
    CD4_ABS = list(
      description = "Pre-treatment CD4 T-cell count in blood, T_4^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline only (time-fixed). Divided by 1000 in the model to give 10^9 cells/L (Cadot 2024 G/L);",
        "cohort-1 group means from Fig 2A about 2.13 (tHL) and 1.07 (pHL) x 10^9 cells/L."
      ),
      source_name = "T_4^0"
    ),
    CD8_ABS = list(
      description = "Pre-treatment CD8 T-cell count in blood, T_8^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline only (time-fixed). Divided by 1000 in the model to give 10^9 cells/L (Cadot 2024 G/L);",
        "cohort-1 group means from Fig 2A about 1.55 (tHL) and 1.10 (pHL) x 10^9 cells/L."
      ),
      source_name = "T_8^0"
    ),
    NATURAL_KILLER_CELL_ABS = list(
      description = "Pre-treatment natural killer (NK) cell count in blood, T_NK^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline only (time-fixed). Divided by 1000 in the model to give 10^9 cells/L (Cadot 2024 G/L);",
        "cohort-1 group means from Fig 2A about 0.45 (tHL) and 0.23 (pHL) x 10^9 cells/L."
      ),
      source_name = "T_NK^0"
    ),
    REGULATORY_TCELL_ABS = list(
      description = "Pre-treatment regulatory CD4 T-cell (Treg) count in blood, T_regs^0.",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline only (time-fixed). Divided by 1000 in the model to give 10^9 cells/L (Cadot 2024 G/L).",
        "Besides normalising the Treg state it multiplies every Treg-mediated death term (mu_X * T_regs^0 *",
        "T_regs), so the death coefficients mu_X are per 10^9 cells/L per day. Cohort-1 group means from",
        "Fig 2A ('CD4/Treg') about 0.130 (tHL) and 0.046 (pHL) x 10^9 cells/L."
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
    n_subjects = 41L,
    n_studies = 1L,
    age_median = "70 years (cohort 1)",
    sex_female_pct = 34,
    disease_state = paste(
      "Chronic lymphocytic leukemia (CLL) treated with single-agent ibrutinib in routine care;",
      "14 (34%) first-line and 27 (66%) relapsed/refractory; 28 tHL and 13 pHL"
    ),
    dose_range = "Ibrutinib at the approved CLL dose (dose not stated in the paper); followed for 24 months",
    regions = "France (Toulouse; ClinicalTrials.gov NCT02824159)",
    notes = paste(
      "Cohort 1 of a prospective observational study (2016-2021) with immunophenotyping and blood counts at",
      "months 0, 1, 2, 3, 6, 12, 18 and 24; 26 of the 41 had whole-body MRI at baseline, from which lymph-node",
      "leukemic B-cell counts were estimated. Baseline characteristics from S3 Table (cohort 1 column); the",
      "tHL/pHL split of cohort 1 (68% / 32%) from the Results. Cohort 2 (n = 81) was used only for the",
      "clinical classification, not for the model. Estimation with SAEM in Monolix 2019R1; covariate,",
      "correlation and error model selected with SAMBA (Rsmlx buildmlx / buildVar)."
    )
  )

  ini({
    # Values are the final estimates of S6 Table ('Values are averaged over 10
    # runs with different initial guess'). All patient parameters are
    # log-normal (S1 File Modeling Section 2.1), and the pHL group enters as
    # log(psi) = log(p_pop) + beta * c_i (Section 2.2.2); S6 Table prints the
    # two group values (superscripts t and p), so each beta below is
    # log(p-value / t-value).

    # --- leukemic B cells ------------------------------------------------
    lk_cll_lnode_cll_blood <- log(0.001)
    label("Leukemic B-cell lymph-node exit rate Fout, tHL group (1/day)") # S6 Table Fout^t = 0.001 (SD 0.0003) d-1
    cov_lymphocytosis_prolonged_k_cll_lnode_cll_blood <- log(44)
    label("Log ratio of Fout in the pHL vs the tHL group (unitless)") # S6 Table Fout^p = 0.044 (SD 0.009); log(0.044/0.001); text '44 times higher'
    lkprod_cll_lnode <- log(0.99)
    label("Leukemic B-cell production rate in lymph nodes Fin, tHL group (10^9 cells/day)") # S6 Table Fin^t = 0.99 (SD 0.08) cells.d-1
    cov_lymphocytosis_prolonged_kprod_cll_lnode <- log(0.219 / 0.99)
    label("Log ratio of Fin in the pHL vs the tHL group (unitless)") # S6 Table Fin^p = 0.219 (SD 0.02); log(0.219/0.99); text '5 times lower'
    lkdeath <- log(0.023)
    label("Leukemic B-cell death rate muB, same in lymph nodes and blood (1/day)") # S6 Table muB = 0.023 (SD 0.0004) d-1

    # --- T cells: Treg-mediated death coefficients -------------------------
    lkdeath_cd4_treg <- log(7.17)
    label("CD4 T-cell Treg-mediated death coefficient mu4, tHL group (L/(10^9 cells*day))") # S6 Table mu4^t = 7.17 (SD 0.37) cells-1.d-1
    cov_lymphocytosis_prolonged_kdeath_cd4_treg <- log(9.27 / 7.17)
    label("Log ratio of mu4 in the pHL vs the tHL group (unitless)") # S6 Table mu4^p = 9.27 (SD 0.53); log(9.27/7.17); text '1.3 times higher'
    lkdeath_cd8_treg <- log(9.21)
    label("CD8 T-cell Treg-mediated death coefficient mu8 (L/(10^9 cells*day))") # S6 Table mu8 = 9.21 (SD 0.50) cells-1.d-1
    lkdeath_nk_treg <- log(35.77)
    label("NK-cell Treg-mediated death coefficient muNK (L/(10^9 cells*day))") # S6 Table muNK = 35.77 (SD 2.07) cells-1.d-1
    lkdeath_treg_treg <- log(211.85)
    label("Treg self-mediated death coefficient mureg (L/(10^9 cells*day))") # S6 Table mureg = 211.85 (SD 12.63) cells-1.d-1

    # --- IIV ----------------------------------------------------------------
    # S6 Table omegas are Monolix SDs of the log-scale random effects;
    # variance = omega^2 and covariance = c(x, y) * omega_x * omega_y.
    # Fout/Fin block: 1.89^2 = 3.5721; -0.71 * 1.89 * 1.70 = -2.28123; 1.70^2 = 2.89.
    etalk_cll_lnode_cll_blood + etalkprod_cll_lnode ~ c(3.5721, -2.28123, 2.89) # S6 Table omega_Fout = 1.89, omega_Fin = 1.70, c(Fout, Fin) = -0.71
    etalkdeath ~ 0.4489 # S6 Table omega_muB = 0.67; no correlation with the T-cell block
    # T-cell block, rows mu4, mu8, muNK, mureg; omegas 0.87, 0.69, 1.0, 0.97;
    # correlations c(4,8) = 0.78, c(4,NK) = 0.63, c(4,reg) = 0.87,
    # c(8,NK) = 0.43, c(8,reg) = 0.61, c(NK,reg) = 0.75.
    etalkdeath_cd4_treg + etalkdeath_cd8_treg + etalkdeath_nk_treg + etalkdeath_treg_treg ~ c(
      0.7569,
      0.468234, 0.4761,
      0.5481, 0.2967, 1,
      0.734193, 0.408273, 0.7275, 0.9409
    ) # S6 Table omegas and correlations as listed above

    # --- residual error -----------------------------------------------------
    # Observations are normalised counts (fraction of baseline); S2 Table
    # nlme5 and S6 Table: constant error on B_LN, proportional on the others.
    addSd_cll_lnode <- 0.23
    label("Additive residual error, lymph-node leukemic B cells, on the baseline-normalised scale (fraction)") # S6 Table a_BLN = 0.23
    propSd_cll_blood <- 0.67
    label("Proportional residual error, blood leukemic B cells (fraction)") # S6 Table b_Bbl = 0.67
    propSd_cd4_blood <- 0.36
    label("Proportional residual error, CD4 T cells (fraction)") # S6 Table b_4 = 0.36
    propSd_cd8_blood <- 0.38
    label("Proportional residual error, CD8 T cells (fraction)") # S6 Table b_8 = 0.38
    propSd_nk_blood <- 0.56
    label("Proportional residual error, NK cells (fraction)") # S6 Table b_NK = 0.56
    propSd_treg_blood <- 0.60
    label("Proportional residual error, Tregs (fraction)") # S6 Table b_reg = 0.60
  })

  model({
    # Pre-treatment counts; blood counts converted from cells/uL to the
    # paper's G/L (10^9 cells/L).
    bln0 <- LEUKEMIC_BCELL_LYMPH_NODE_BASE
    bbl0 <- BLBCELL / 1000
    t40 <- CD4_ABS / 1000
    t80 <- CD8_ABS / 1000
    tnk0 <- NATURAL_KILLER_CELL_ABS / 1000
    treg0 <- REGULATORY_TCELL_ABS / 1000

    k_cll_lnode_cll_blood <- exp(lk_cll_lnode_cll_blood + cov_lymphocytosis_prolonged_k_cll_lnode_cll_blood * LYMPHOCYTOSIS_PROLONGED + etalk_cll_lnode_cll_blood)
    kprod_cll_lnode <- exp(lkprod_cll_lnode + cov_lymphocytosis_prolonged_kprod_cll_lnode * LYMPHOCYTOSIS_PROLONGED + etalkprod_cll_lnode)
    kdeath <- exp(lkdeath + etalkdeath)
    kdeath_cd4_treg <- exp(lkdeath_cd4_treg + cov_lymphocytosis_prolonged_kdeath_cd4_treg * LYMPHOCYTOSIS_PROLONGED + etalkdeath_cd4_treg)
    kdeath_cd8_treg <- exp(lkdeath_cd8_treg + etalkdeath_cd8_treg)
    kdeath_nk_treg <- exp(lkdeath_nk_treg + etalkdeath_nk_treg)
    kdeath_treg_treg <- exp(lkdeath_treg_treg + etalkdeath_treg_treg)

    # Fig 4A; S1 File Modeling System (6) with alpha_in^X = Fout (model 26).
    d/dt(cll_lnode) <- -k_cll_lnode_cll_blood * cll_lnode + kprod_cll_lnode / bln0 - kdeath * cll_lnode
    d/dt(cll_blood) <- k_cll_lnode_cll_blood * (bln0 / bbl0) * cll_lnode - kdeath * cll_blood
    d/dt(cd4_blood) <- k_cll_lnode_cll_blood * (bln0 / t40) * cll_lnode - kdeath_cd4_treg * treg0 * treg_blood * cd4_blood
    d/dt(cd8_blood) <- k_cll_lnode_cll_blood * (bln0 / t80) * cll_lnode - kdeath_cd8_treg * treg0 * treg_blood * cd8_blood
    d/dt(nk_blood) <- k_cll_lnode_cll_blood * (bln0 / tnk0) * cll_lnode - kdeath_nk_treg * treg0 * treg_blood * nk_blood
    d/dt(treg_blood) <- k_cll_lnode_cll_blood * (bln0 / treg0) * cll_lnode - kdeath_treg_treg * treg0 * treg_blood * treg_blood

    # All states are counts normalised by their pre-treatment value.
    cll_lnode(0) <- 1
    cll_blood(0) <- 1
    cd4_blood(0) <- 1
    cd8_blood(0) <- 1
    nk_blood(0) <- 1
    treg_blood(0) <- 1

    cll_lnode ~ add(addSd_cll_lnode)
    cll_blood ~ prop(propSd_cll_blood)
    cd4_blood ~ prop(propSd_cd4_blood)
    cd8_blood ~ prop(propSd_cd8_blood)
    nk_blood ~ prop(propSd_nk_blood)
    treg_blood ~ prop(propSd_treg_blood)
  })
}
