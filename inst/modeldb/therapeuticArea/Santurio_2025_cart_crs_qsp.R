Santurio_2025_cart_crs_qsp <- function() {
  description <- paste(
    "QSP. Multi-layer mechanistic model of CAR-T cell therapy and",
    "macrophage-mediated cytokine release syndrome (Santurio 2025). Eight ODE",
    "states in absolute cell numbers (plus IL-6 in ng/L): injected, expander and",
    "persister CAR-T cell phenotypes; antigen-positive and antigen-negative",
    "tumor cells; naive and activated macrophages; and IL-6 concentration.",
    "Phenotypic plasticity of CAR-T cells is driven by antigen recognition on",
    "tumor cells through a Michaelis-Menten response F(TP); expander cells kill",
    "tumor by a Holling type-II (saturating) response; antigen-negative tumor",
    "cells grow logistically with the antigen-positive pool and are killed only",
    "weakly (fraction g0). Macrophage activation integrates three mechanisms:",
    "antigen-binding release of inflammatory signals (betaB), DAMPs release on",
    "tumor killing (betaK) and contact-dependent CD40-CD40L signalling (betaC);",
    "activated macrophages secrete IL-6. Deterministic patient-specific fit",
    "(no IIV, no residual error); parameters are the featured patient M44, a",
    "pediatric B-ALL antigen-negative relapse (Ma et al. cohort). The CAR-T",
    "dose enters as the initial injected-cell count CI(0).",
    sep = " "
  )

  reference <- paste(
    "Santurio DS, Paixao EA, Barros LRC, Almeida RC, Fassoni AC.",
    "Mathematical modeling unveils the timeline of CAR-T cell therapy and",
    "macrophage-mediated cytokine release syndrome. PLoS Comput Biol.",
    "2025;21(4):e1012908. doi:10.1371/journal.pcbi.1012908",
    sep = " "
  )

  vignette <- "Santurio_2025_cart_crs"

  units <- list(
    time = "day",
    dosing = "cells",
    concentration = "cells"
  )

  # The CAR-T dose is encoded as the initial condition of the injected CAR-T
  # cell population CI (Methods, "Model setup": "we assumed the administered
  # dose of CAR-T cells as the initial condition of the injected CAR-T cell
  # population CI(0)"). CI has no inflow term, so it is declared as the
  # dose-receiving compartment.
  dosing <- "CI"

  # Every state is a paper-specific cell population / cytokine of this
  # CAR-T + tumor + macrophage QSP model; none maps to a canonical PK
  # compartment (Santurio 2025 Fig 1, Eqs 1-11).
  paper_specific_compartments <- c(
    "CI",
    "CE",
    "CP",
    "TP",
    "TN",
    "Mi",
    "Ma",
    "IL6"
  )
  paper_specific_parameters <- c("lk_ci_ce", "lsf_kkill_antigen_negative", "lk_cp_ce", "lk_memory_formation")

  compartmentData <- list(
    CI = list(analyte = "injected CAR-T cells", units = "cells", specimen = "blood cell", verified = TRUE),
    CE = list(analyte = "expander CAR-T cells", units = "cells", specimen = "blood cell", verified = TRUE),
    CP = list(analyte = "persister CAR-T cells", units = "cells", specimen = "blood cell", verified = TRUE),
    TP = list(analyte = "antigen-positive tumor cells", units = "cells", specimen = "tumor", verified = TRUE),
    TN = list(analyte = "antigen-negative tumor cells", units = "cells", specimen = "tumor", verified = TRUE),
    Mi = list(analyte = "naive macrophages (monocytes)", units = "cells", specimen = "blood cell", verified = TRUE),
    Ma = list(analyte = "activated macrophages", units = "cells", specimen = "blood cell", verified = TRUE),
    IL6 = list(analyte = "interleukin-6", units = "ng/L", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 5L,
    age_range = "pediatric and adult (digitized time courses pooled from five published cohorts)",
    disease_state = paste(
      "CD19-directed CAR-T cell therapy for B-cell malignancies (B-ALL, ALL,",
      "CLL). Shipped parameters are patient M44: a pediatric B-ALL patient",
      "(37 kg) treated with a single 0.5x10^6 cells/kg 4-1BB CAR-T dose",
      "(1.85x10^7 injected cells), antigen-negative relapse, analyzed to the",
      "progression-free-survival day (120 days), baseline IL-6 4.89 ng/L."
    ),
    dose_range = paste(
      "Across the 25-patient cohort, 0.3-1.4x10^6 CAR-T cells/kg (weight-based",
      "cohorts) or 1.4x10^7-1.7x10^12 absolute cells (fixed-dose cohorts);",
      "single- or split-dose regimens (S1 Table)."
    ),
    notes = paste(
      "Patient time courses digitized from Grupp 2013, Ma 2022, Li 2016,",
      "Porter 2015 and Kalos 2011. The 12 CAR-T/tumor parameters were fit per",
      "patient by a model-informed stepwise procedure (QSP Designer,",
      "Nelder-Mead, weighted least squares); the 8 free macrophage/IL-6",
      "parameters by Monte-Carlo global search plus local refinement",
      "(Mathematica). Each patient's full fitted parameter set is in S3 Table;",
      "parameter bounds, meanings and literature sources are in S2 Table."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # CAR-T and tumor layer (Eqs 1-7). Patient M44 fitted values, S3 Table.
    # All rate/magnitude parameters are log-transformed to stay positive.
    # -------------------------------------------------------------------
    lk_ci_ce <- log(0.0011)
    label("Activation (engraftment) rate of injected CAR-T cells; eta (1/day)") # S3 Table, patient M44 eta = 0.0011
    lkgrow_expander <- log(3.9881)
    label("Expansion rate of CAR-T expander cells; kappa (1/day)") # S3 Table, patient M44 kappa = 3.9881
    lk_memory_formation <- log(0.0101)
    label("Rate of long-term (persister) memory formation; epsilon (1/day)") # S3 Table, patient M44 epsilon = 0.0101
    lkdeath_cart_injected <- log(7.4764)
    label("Death/distribution rate of injected CAR-T cells; muI (1/day)") # S3 Table, patient M44 muI = 7.4764
    lkdeath_cart_expander <- log(0.3697)
    label("Death and exhaustion rate of CAR-T expander cells; muE (1/day)") # S3 Table, patient M44 muE = 0.3697
    lkdeath_cart_persister <- log(0.0046)
    label("Death rate of CAR-T persister cells; muP (1/day)") # S3 Table, patient M44 muP = 0.0046
    lkgrow <- log(0.0871)
    label("Tumor cell proliferation (growth) rate; rho (1/day)") # S3 Table, patient M44 rho = 0.0871
    lkkill <- log(0.6668)
    label("Kill rate of antigen-positive tumor cells by CAR-T expanders; gamma (1/day)") # S3 Table, patient M44 gamma = 0.6668
    lec50_antigen_binding <- log(2.18e7)
    label("Half-saturation constant for antigen-receptor binding F(TP); A (cells)") # S3 Table, patient M44 A = 2.18e7
    lec50_kill_effector <- log(6.12e5)
    label("Half-saturation constant for the tumor-kill functional response; B (cells)") # S3 Table, patient M44 B = 6.12e5
    lsf_kkill_antigen_negative <- log(0.0160)
    label("Reduction factor for killing of antigen-negative tumor cells; g0 (unitless)") # S3 Table, patient M44 g0 = 0.0160

    # Universal (same for all patients), held fixed (S3 Table footnote, S2 Table)
    ltsmax <- fixed(log(4.25e12))
    label("Carrying capacity of tumor cells; K (cells)") # S3 Table footnote K = 4.25e12 (= 100% of blasts)
    lk_cp_ce <- fixed(log(1e-8))
    label("Recruitment rate of persister CAR-T cells; theta (1/day)") # S3 Table footnote theta = 1e-8 (fixed; S2 Table note B)

    # -------------------------------------------------------------------
    # Macrophage and IL-6 layer (Eqs 8-11). Patient M44 fitted values, S3 Table.
    # -------------------------------------------------------------------
    lkprod_macrophage_naive <- log(1.04e8)
    label("Basal production rate of naive macrophages; sigmaM (cells/day)") # S3 Table, patient M44 sigmaM = 1.04e8
    lkdeath_macrophage <- log(0.6286)
    label("Macrophage death rate (naive and activated); deltaM (1/day)") # S3 Table, patient M44 deltaM = 0.6286
    lkprod_il6 <- log(29.901)
    label("Endogenous IL-6 production rate; sigmaI (ng/(L*day))") # S3 Table, patient M44 sigmaI = 29.901 (= deltaI * min IL-6; S2 Table note G)
    lkdeg_il6 <- log(5.9801)
    label("IL-6 natural decay rate; deltaI (1/day)") # S3 Table, patient M44 deltaI = 5.9801
    lksyn_il6_macrophage <- log(1.621e-6)
    label("IL-6 release rate by activated macrophages; alpha (ng/(L*day*cell))") # S3 Table, patient M44 alpha = 1.621e-6
    lkact_macrophage_antigen_binding <- log(9.777e-12)
    label("Macrophage activation rate, antigen-binding mechanism; betaB (1/(day*cell))") # S3 Table, patient M44 betaB = 9.777e-12
    lkact_macrophage_damps <- log(7.038e-15)
    label("Macrophage activation rate, DAMPs-release mechanism; betaK (1/(day*cell))") # S3 Table, patient M44 betaK = 7.038e-15
    lkact_macrophage_cd40_contact <- log(6.92e-9)
    label("Macrophage activation rate, CD40-CD40L contact mechanism; betaC (1/(day*cell))") # S3 Table, patient M44 CD40 term (row 'betaM') = 6.92e-9
    lec50_cd40_contact <- fixed(log(1e10))
    label("Half-saturation constant for CD40-contact activation; C (cells)") # S2/S3 Table C = 1e10 (fixed; within [1e9, 1e11] macrophage range)

    # -------------------------------------------------------------------
    # Initial conditions (patient M44, S3 Table / S1 Table). CE(0), CP(0) and
    # Ma(0) are fixed at zero (S3 Table footnote) and set in model().
    # -------------------------------------------------------------------
    lrbase_cart_injected <- log(1.85e7)
    label("Initial injected CAR-T cells = CAR-T dose; CI(0) (cells)") # S3 Table CI(0) = 1.85e7 (S1 Table: 0.5e6 cells/kg x 37 kg)
    lrbase_tumor_antigen_positive <- log(1.11e8)
    label("Initial antigen-positive tumor burden; TP(0) (cells)") # S3 Table TP(0) = 1.11e8
    lrbase_tumor_antigen_negative <- log(2.34e3)
    label("Initial antigen-negative tumor burden; TN(0) (cells)") # S3 Table TN(0) = 2.34e3
    lrbase_macrophage_naive <- log(9.27e10)
    label("Initial naive macrophage count; Mi(0) (cells)") # S3 Table Mi(0) = 9.27e10
    lrbase_il6 <- log(4.89)
    label("Initial IL-6 concentration; IL6(0) (ng/L)") # S3 Table IL6(0) = 4.89 (first observed point; S2 Table)
  })

  model({
    k_ci_ce <- exp(lk_ci_ce)
    kgrow_expander <- exp(lkgrow_expander)
    k_memory_formation <- exp(lk_memory_formation)
    muI <- exp(lkdeath_cart_injected)
    muE <- exp(lkdeath_cart_expander)
    muP <- exp(lkdeath_cart_persister)
    kgrow <- exp(lkgrow)
    kkill <- exp(lkkill)
    Asat <- exp(lec50_antigen_binding)
    Bsat <- exp(lec50_kill_effector)
    sf_kkill_antigen_negative <- exp(lsf_kkill_antigen_negative)
    tsmax <- exp(ltsmax)
    k_cp_ce <- exp(lk_cp_ce)
    sigmaM <- exp(lkprod_macrophage_naive)
    deltaM <- exp(lkdeath_macrophage)
    sigmaI <- exp(lkprod_il6)
    deltaI <- exp(lkdeg_il6)
    ksyn_il6_macrophage <- exp(lksyn_il6_macrophage)
    betaB <- exp(lkact_macrophage_antigen_binding)
    betaK <- exp(lkact_macrophage_damps)
    betaC <- exp(lkact_macrophage_cd40_contact)
    Csat <- exp(lec50_cd40_contact)

    CI(0) <- exp(lrbase_cart_injected)
    TP(0) <- exp(lrbase_tumor_antigen_positive)
    TN(0) <- exp(lrbase_tumor_antigen_negative)
    Mi(0) <- exp(lrbase_macrophage_naive)
    IL6(0) <- exp(lrbase_il6)

    # Antigen-receptor binding response (Eq 5); antigen-negative cells do not
    # contribute to the antigen-mediated CAR-T processes, so F uses TP only.
    Ftp <- TP / (Asat + TP)
    # Saturating (Holling type-II) CAR-T expander killing response, shared by
    # the tumor-kill terms and the DAMPs activation term.
    satB <- CE / (Bsat + CE)

    # Zero-limit guard (Methods, "Model setup"): proliferation is set to zero
    # for any population below one cell, preventing artificial regrowth from
    # sub-cell numerical residuals. (CI and CP have no self-proliferation term.)
    prolif_CE <- kgrow_expander * Ftp * CE * (CE >= 1)
    grow_TP <- kgrow * TP * (1 - (TP + TN) / tsmax) * (TP >= 1)
    grow_TN <- kgrow * TN * (1 - (TP + TN) / tsmax) * (TN >= 1)

    # CAR-T cell phenotypes (Eqs 1-3)
    d/dt(CI) <- -k_ci_ce * Ftp * CI - muI * CI
    d/dt(CE) <- k_ci_ce * Ftp * CI + prolif_CE -
      k_memory_formation * (1 - Ftp) * CE + k_cp_ce * Ftp * CP - muE * CE
    d/dt(CP) <- k_memory_formation * (1 - Ftp) * CE - k_cp_ce * Ftp * CP - muP * CP

    # Antigen-positive and antigen-negative tumor cells (Eqs 6-7)
    d/dt(TP) <- grow_TP - kkill * satB * TP
    d/dt(TN) <- grow_TN - sf_kkill_antigen_negative * kkill * satB * TN

    # Macrophage activation rate h (Eq 11): antigen-binding + DAMPs + CD40 contact
    hact <- betaB * Ftp * CE +
      betaK * satB * (TP + sf_kkill_antigen_negative * TN) +
      betaC * (Ma / (Csat + Ma)) * CE

    # Macrophages and IL-6 (Eqs 8-10)
    d/dt(Mi) <- sigmaM - hact * Mi - deltaM * Mi
    d/dt(Ma) <- hact * Mi - deltaM * Ma
    d/dt(IL6) <- sigmaI + ksyn_il6_macrophage * Ma - deltaI * IL6

    # Observations
    carT_total <- CI + CE + CP
    tumor_total <- TP + TN
    Cil6 <- IL6
  })
}
