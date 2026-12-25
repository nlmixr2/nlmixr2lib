Derippe_2022_ucart19 <- function() {
  description <- "QSP. Mechanistic population PK/PD model of the interplay between the host immune system, IL-7 and the allogeneic anti-CD19 CAR-T product UCART19 in adults with relapsed/refractory B-cell ALL (CALM phase I trial). Alemtuzumab two-compartment PK and a fludarabine/cyclophosphamide K-PD compartment drive HemTox-like depletion-and-recovery of host T and NK lymphocytes (each with an added transient-expansion compartment). Host-T lymphodepletion stimulates IL-7 production through an indirect-response model. UCART19 is the sum of three memory subpopulations (TSCM, TCM, TEM), each present in blood and tissue, following a progressive differentiation model; expansion is amplified by IL-7 and cells are removed by a host-T-mediated allogeneic elimination. 18 ODE states, 51 population parameters. Outputs: alemtuzumab Cc (ug/mL), host T / host NK / total lymphocytes / UCART19 (all G/L), IL-7 (ng/L). Packaged as a typical-value model (reported inter-individual variability not implemented; see vignette)."
  reference <- paste(
    "Derippe T, Fouliard S, Marchiq I, Dupouy S, Almena-Carrasco M, Geronimi J,",
    "Decleves X, Chenel M, Mager DE. Mechanistic Modeling of the Interplay Between",
    "Host Immune System, IL-7 and UCART19 Allogeneic CAR-T Cells in Adult B-cell",
    "Acute Lymphoblastic Leukemia. Cancer Res Commun. 2022;2(11):1532-1544.",
    "doi:10.1158/2767-9764.CRC-22-0176.",
    "Every ODE and rate constant below is transcribed from the authors' deposited",
    "Monolix code (Supplementary Code S1) and the parameter estimates in",
    "Supplementary Tables S1 (PK/PD model) and S2 (alemtuzumab PK model).",
    sep = " "
  )
  vignette <- "Derippe_2022_ucart19"

  # Units are mixed by construction, as published. Time is in days. The
  # alemtuzumab concentration Cc is ug/mL; all cell populations (host T, host
  # NK, total lymphocytes, UCART19) are G/L (= 10^9 cells/L); IL-7 is ng/L. The
  # UCART19 cell counts are converted to G/L by dividing the summed blood
  # compartments by 5e9 (assuming 5 L of blood), per the deposited code.
  units <- list(
    time = "day",
    dosing = "mg (alemtuzumab), cells (UCART19), normalized dose (FC K-PD)",
    concentration = "ug/mL (Cc, alemtuzumab); G/L (cell states); ng/L (IL-7)"
  )

  # Dosing compartments. Alemtuzumab is a 2 h zero-order infusion into AlCentral
  # (Tk0 = 0.08333 day in the deposited code); the fludarabine/cyclophosphamide
  # K-PD virtual dose lands in FC; UCART19 is split by memory-subpopulation
  # fraction across SCM_BLOOD / CM_BLOOD / EM_BLOOD, and the same SCM dose is
  # also given to the frozen copy SCM_BLOOD2 used by the expansion safeguard.
  dosing <- c("AlCentral", "FC", "SCM_BLOOD", "CM_BLOOD", "EM_BLOOD", "SCM_BLOOD2")

  covariateData <- list()

  covariatesDataExcluded <- list()

  # Paper-mechanistic states. These do not map to canonical PK compartments; the
  # names mirror the deposited Monolix code for traceability.
  paper_specific_compartments <- c(
    "AlCentral", # alemtuzumab central
    "AlPeriph", # alemtuzumab peripheral
    "FC", # fludarabine/cyclophosphamide K-PD virtual
    "HostT1TISSUE", # host T, HemTox recovery, tissue
    "HostT1Blood", # host T, HemTox recovery, blood
    "HostT2", # host T, transient expansion
    "HostNK1TISSUE", # host NK, HemTox recovery, tissue
    "HostNK1Blood", # host NK, HemTox recovery, blood
    "HostNK2", # host NK, transient expansion
    "IL7", # interleukin-7
    "SCM_TISSUE", # UCART19 TSCM, tissue
    "SCM_BLOOD", # UCART19 TSCM, blood
    "CM_TISSUE", # UCART19 TCM, tissue
    "CM_BLOOD", # UCART19 TCM, blood
    "EM_TISSUE", # UCART19 TEM, tissue
    "EM_BLOOD", # UCART19 TEM, blood
    "SCM_TISSUE2", # frozen pre-expansion TSCM copy (tissue), expansion safeguard
    "SCM_BLOOD2" # frozen pre-expansion TSCM copy (blood), expansion safeguard
  )
  paper_specific_parameters <- c(
    "autologous_like",
    "baseline_il7",
    "deltak_cmem",
    "elim_emfold",
    "elim_scmfold",
    "expansion_cm_from_scm",
    "expansion_em_from_scm",
    "gamma_feedback_host_nk",
    "gamma_feedback_host_t",
    "hill_effil7",
    "hill_il7pr",
    "hill_ref_host_t",
    "host_nk2_expansion_t_start",
    "host_t2_expansion_duration",
    "host_t2_expansion_t_start",
    "host_t_ldp50",
    "il7_eff_max",
    "il7_incr_max",
    "k_elim_blood",
    "k_host_t_vs_ucart19",
    "kcmem_low",
    "kefc",
    "keff_al_host_nk",
    "keff_al_host_t",
    "keff_fc_host_nk",
    "keff_fc_host_t",
    "kelim_cm",
    "kelim_host_nk2",
    "kelim_host_t2",
    "khoming",
    "kin_il7",
    "kscmcm_cplmt",
    "ktr_host_nk",
    "ktr_host_t",
    "maxscm",
    "ratio_distrib_cm",
    "ratio_distrib_em",
    "ratio_distrib_scm",
    "ref_host_nk0",
    "ref_host_t0",
    "ref_host_t_last",
    "ref_nk_variation",
    "t_elim_blood_end",
    "t_elim_blood_start",
    "tend_cmemhigh",
    "tendexpand",
    "texpanstart",
    "xfold_host_nk2",
    "xfold_host_t2",
    "xfold_ucart19_pre_il7"
  )

  compartmentData <- list(
    AlCentral = list(analyte = "alemtuzumab", units = "mg", specimen = "serum", verified = TRUE),
    AlPeriph = list(analyte = "alemtuzumab", units = "mg", specimen = "tissue", verified = TRUE),
    FC = list(
      analyte = "fludarabine + cyclophosphamide (K-PD)",
      units = "normalized dose",
      specimen = "not applicable",
      verified = TRUE
    ),
    HostT1TISSUE = list(
      analyte = "host T lymphocytes (HemTox)",
      units = "1e9 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    HostT1Blood = list(
      analyte = "host T lymphocytes (HemTox)",
      units = "1e9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    HostT2 = list(
      analyte = "host T lymphocytes (transient expansion)",
      units = "1e9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    HostNK1TISSUE = list(
      analyte = "host NK cells (HemTox)",
      units = "1e9 cells/L",
      specimen = "tissue",
      verified = TRUE
    ),
    HostNK1Blood = list(
      analyte = "host NK cells (HemTox)",
      units = "1e9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    HostNK2 = list(
      analyte = "host NK cells (transient expansion)",
      units = "1e9 cells/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    IL7 = list(analyte = "interleukin-7", units = "ng/L", specimen = "plasma", verified = TRUE),
    SCM_TISSUE = list(analyte = "UCART19 TSCM cells", units = "cells", specimen = "tissue", verified = TRUE),
    SCM_BLOOD = list(analyte = "UCART19 TSCM cells", units = "cells", specimen = "whole blood", verified = TRUE),
    CM_TISSUE = list(analyte = "UCART19 TCM cells", units = "cells", specimen = "tissue", verified = TRUE),
    CM_BLOOD = list(analyte = "UCART19 TCM cells", units = "cells", specimen = "whole blood", verified = TRUE),
    EM_TISSUE = list(analyte = "UCART19 TEM cells", units = "cells", specimen = "tissue", verified = TRUE),
    EM_BLOOD = list(analyte = "UCART19 TEM cells", units = "cells", specimen = "whole blood", verified = TRUE),
    SCM_TISSUE2 = list(
      analyte = "UCART19 TSCM frozen copy (expansion safeguard)",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    SCM_BLOOD2 = list(
      analyte = "UCART19 TSCM frozen copy (expansion safeguard)",
      units = "cells",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23,
    n_studies = 1,
    disease_state = "Adults with relapsed/refractory CD19+ B-cell acute lymphoblastic leukemia (R/R B-ALL).",
    dose_range = paste(
      "UCART19 three dose levels: 6e6 cells (n=6), 6-8e7 cells (n=12),",
      "1.8-2.4e8 cells (n=8); modelled at a nominal 6e6 cells for all sets.",
      "Lymphodepletion: fludarabine median 165 mg (120-275) days -7 to -5;",
      "cyclophosphamide median 2670 mg (2010-4802) days -4 to -2;",
      "alemtuzumab 40 mg (n=8), 60 mg (n=5) flat or 1 mg/kg (n=11) days -7 to -3."
    ),
    regions = "CALM phase I trial (NCT02746952).",
    notes = paste(
      "25 patients received UCART19 (3 redosed ~80 days apart and treated as",
      "separate sets); 28 PK/PD sets, 2 discarded, 26 used (23 patients).",
      "Flow cytometry measured UCART19, total lymphocytes, host NK and host T;",
      "IL-7 by electrochemiluminescence (20 sets); alemtuzumab by ELISA.",
      "UCART19 administered on model day 14 for all patients (deposited code)."
    )
  )

  ini({
    # ================================================================
    # Alemtuzumab two-compartment PK (Supplementary Table S2).
    # Estimated sequentially (individual EBEs were used as regressors in
    # the full model); the population typical values are used here.
    # ================================================================
    cl <- 0.9648
    label("Alemtuzumab central clearance (L/day)")
    q <- 3.513
    label("Alemtuzumab intercompartmental clearance (L/day)")
    vc_alemtuzumab <- 3.746
    label("Alemtuzumab central volume (L)")
    vp_alemtuzumab <- 6.01
    label("Alemtuzumab peripheral volume (L)")

    # ================================================================
    # Lymphodepletion effects (Supplementary Table S1).
    # ================================================================
    kefc <- fixed(0.5)
    label("First-order elimination rate of the FC K-PD compartment (1/day)") # Table S1 (fixed)
    keff_fc_host_nk <- fixed(2)
    label("Second-order FC elimination factor on host NK, tissue (1/day)") # Table S1 (fixed)
    keff_fc_host_t <- fixed(0.75)
    label("Second-order FC elimination factor on host T, tissue (1/day)") # Table S1 (fixed)
    keff_al_host_nk <- 0.334
    label("Second-order alemtuzumab elimination factor on host NK (mL/ug/day)") # Table S1 (estimated)
    keff_al_host_t <- 1.253
    label("Second-order alemtuzumab elimination factor on host T (mL/ug/day)") # Table S1 (estimated)

    # ================================================================
    # Host T lymphocytes (Supplementary Table S1).
    # ================================================================
    ktr_host_t <- 4.538
    label("Host T HemTox transfer/elimination rate (1/day)") # Table S1 (estimated)
    gamma_feedback_host_t <- 0.08
    label("Host T recovery feedback intensity (unitless)") # Table S1 (estimated)
    ref_host_t_last <- 0.111
    label("Host T final reference value after recovery (1e9 cells/L)") # Table S1 (estimated)
    hill_ref_host_t <- fixed(5)
    label("Hill factor for host T reference-value time transition (unitless)") # Table S1 (fixed)
    host_t2_expansion_t_start <- fixed(14)
    label("Host T2 expansion start time (day)") # Table S1 (fixed)
    host_t2_expansion_duration <- 8.822
    label("Host T2 expansion duration (day)") # Table S1 (estimated)
    xfold_host_t2 <- fixed(100)
    label("Magnitude of host T2 expansion (unitless)") # Table S1 (fixed)
    kelim_host_t2 <- fixed(2)
    label("Host T2 elimination rate after expansion (1/day)") # Table S1 (fixed)

    # ================================================================
    # Host NK cells (Supplementary Table S1).
    # ================================================================
    ktr_host_nk <- 1.361
    label("Host NK HemTox transfer/elimination rate (1/day)") # Table S1 (estimated)
    gamma_feedback_host_nk <- 0.0592
    label("Host NK recovery feedback intensity (unitless)") # Table S1 (estimated)
    ref_nk_variation <- fixed(1)
    label("Host NK reference-value multiplying factor to final value (unitless)") # Table S1 (fixed)
    host_nk2_expansion_t_start <- fixed(14)
    label("Host NK2 expansion start time (day)") # Table S1 (fixed)
    xfold_host_nk2 <- 55.73
    label("Magnitude of host NK2 expansion (unitless)") # Table S1 (estimated)
    kelim_host_nk2 <- 0.134
    label("Host NK2 elimination rate after expansion (1/day)") # Table S1 (estimated)

    # ================================================================
    # IL-7 indirect-response model (Supplementary Table S1).
    # ================================================================
    baseline_il7 <- fixed(3.5)
    label("Baseline IL-7 plasma concentration (ng/L)") # Table S1 (fixed)
    kin_il7 <- 0.598
    label("IL-7 zero-order production rate constant (ng/L/day)") # Table S1 (estimated)
    il7_incr_max <- 9.773
    label("Maximal fold increase in IL-7 production (unitless)") # Table S1 (estimated)
    host_t_ldp50 <- fixed(10)
    label("Host-T lymphodepletion level giving half-maximal IL-7 production (unitless)") # Table S1 (fixed)
    hill_il7pr <- fixed(1)
    label("Hill factor for IL-7 production stimulation (unitless)") # Table S1 (fixed)
    il7_eff_max <- fixed(500)
    label("Maximal multiplying factor of xfoldUCART19preIL7 by IL-7 (unitless)") # Table S1 (fixed)
    il7_50 <- 22.97
    label("IL-7 level giving half of IL7effMax (ng/L)") # Table S1 (estimated)
    hill_effil7 <- fixed(10)
    label("Hill factor for IL-7 effect on UCART19 expansion (unitless)") # Table S1 (fixed)

    # ================================================================
    # UCART19 base distribution / differentiation (Supplementary Table S1).
    # ================================================================
    khoming <- fixed(2)
    label("UCART19 homing rate constant, all subpopulations (1/day)") # Table S1 (fixed)
    ratio_distrib_cm <- fixed(60)
    label("Homing/egress ratio for TCM cells (unitless)") # Table S1 (fixed)
    ratio_distrib_em <- fixed(40)
    label("Homing/egress ratio for TEM cells (unitless)") # Table S1 (fixed)
    ratio_distrib_scm <- fixed(10000)
    label("Homing/egress ratio for TSCM cells (unitless)") # Table S1 (fixed)
    kelim_cm <- 0.00504
    label("First-order elimination rate of UCART19 TCM in tissue (1/day)") # Table S1 (estimated)
    elim_emfold <- fixed(50)
    label("TEM elimination relative to TCM (unitless)") # Table S1 (fixed)
    elim_scmfold <- fixed(0.1)
    label("TSCM elimination relative to TCM (unitless)") # Table S1 (fixed)
    kscmcm_cplmt <- fixed(0.5)
    label("Complement of first-order SCM-to-CM transformation (1/day)") # Table S1 (fixed)
    kcmem_low <- fixed(0.002)
    label("Basal TCM-to-TEM transformation rate (1/day)") # Table S1 (fixed)
    deltak_cmem <- fixed(0.2)
    label("Added TCM-to-TEM rate during expansion and contraction (1/day)") # Table S1 (fixed)
    tend_cmemhigh <- fixed(15)
    label("Time after expansion end when high TCM-to-TEM transformation stops (day)") # Table S1 (fixed)

    # ================================================================
    # UCART19 expansion (Supplementary Table S1).
    # ================================================================
    xfold_ucart19_pre_il7 <- 161731.42
    label("Magnitude of TSCM expansion prior to IL-7 effect (unitless)") # Table S1 (estimated)
    maxscm <- fixed(2e11)
    label("Maximum authorized TSCM count in tissue at end of expansion (cells)") # Table S1 (fixed)
    expansion_cm_from_scm <- fixed(0.7)
    label("Expansion ratio of TCM relative to TSCM (unitless)") # Table S1 (fixed)
    expansion_em_from_scm <- fixed(0.1)
    label("Expansion ratio of TEM relative to TSCM (unitless)") # Table S1 (fixed)
    texpanstart <- 0.832
    label("Time of UCART19 expansion start after administration (day)") # Table S1 (estimated)
    tendexpand <- 25.49
    label("Time of UCART19 expansion end (day)") # Table S1 (estimated)

    # ================================================================
    # UCART19 allogeneic elimination (Supplementary Table S1).
    # ================================================================
    k_host_t_vs_ucart19 <- 39.03
    label("Second-order host-T allogeneic elimination of UCART19 (L/(1e9 cells)/day)") # Table S1 (estimated)

    # ================================================================
    # UCART19 blood-only truncating elimination.
    # Off by default (kElimBlood = 0): this pathway applied only to 2 of 26
    # sets (sets 7 and 14). Set 7 used kElimBlood = 20 /day over a window of
    # 11-22 days post UCART19 (model days 25-36); set 14 used 20 /day over
    # 6-16 days (model days 20-30). See vignette Errata.
    # ================================================================
    k_elim_blood <- fixed(0)
    label("Blood-only truncating elimination rate (1/day)") # Table S1 (set-specific); 0 = typical (off); set 7/14 used 20
    t_elim_blood_start <- fixed(25)
    label("Blood-only truncating elimination start time (day)") # set 7: 14 + 11
    t_elim_blood_end <- fixed(36)
    label("Blood-only truncating elimination end time (day)") # set 7: 14 + 22

    # ================================================================
    # Scenario inputs (per-subject regressors in the deposited code).
    # ================================================================
    autologous_like <- fixed(0)
    label("Allogeneic-elimination-off indicator (unitless)") # deposited regressor autologousLikeID; 1 = no allogeneic elimination (persistence), 0 = typical
    ref_host_t0 <- fixed(0.5)
    label("Initial host T lymphocyte count (1e9 cells/L)") # representative baseline, digitized from Figure 3 (per-subject input in the paper)
    ref_host_nk0 <- fixed(0.1)
    label("Initial host NK cell count (1e9 cells/L)") # representative baseline, digitized from Figure 3 (per-subject input in the paper)

    # Packaged as a typical-value simulation model. The paper reports inter-
    # individual variability on 23 parameters and combined additive +
    # proportional residual error per output (Supplementary Table S1; S2 for
    # alemtuzumab). Neither is implemented here; both are reproduced in the
    # vignette's "Assumptions and deviations" section.
  })

  model({
    # Initial conditions (deposited code). HostT2 / HostNK2 start at a small
    # positive value so the multiplicative expansion ODE can leave zero.
    HostT1TISSUE(0) <- ref_host_t0
    HostT1Blood(0) <- ref_host_t0
    HostT2(0) <- 0.0001
    HostNK1TISSUE(0) <- ref_host_nk0
    HostNK1Blood(0) <- ref_host_nk0
    HostNK2(0) <- 0.0001
    IL7(0) <- baseline_il7

    # ---- Alemtuzumab PK ----
    KE <- cl / vc_alemtuzumab
    K12 <- q / vc_alemtuzumab
    K21 <- q / vp_alemtuzumab
    Cc <- AlCentral / vc_alemtuzumab # alemtuzumab concentration driving lymphocyte elimination

    # ---- Host T reference value and recovery feedback ----
    deltaRefHostT <- ref_host_t0 - ref_host_t_last
    refHostT <- ref_host_t0 -
      deltaRefHostT * t^hill_ref_host_t / (tendexpand^hill_ref_host_t + t^hill_ref_host_t)
    feedbackHostT <- (refHostT / HostT1Blood)^gamma_feedback_host_t

    # ---- Host T transient-expansion time switch ----
    if (t < host_t2_expansion_t_start) {
      bool_expansionHostT2 <- 0
      bool_elimHostT2 <- 0
    } else if (t < host_t2_expansion_t_start + host_t2_expansion_duration) {
      bool_expansionHostT2 <- 1
      bool_elimHostT2 <- 0
    } else {
      bool_expansionHostT2 <- 0
      bool_elimHostT2 <- 1
    }
    HostT_obs <- HostT1Blood + HostT2

    # ---- Host NK reference value and recovery feedback ----
    deltaRefHostNK <- ref_host_nk0 * ref_nk_variation - ref_host_nk0
    refHostNK <- ref_host_nk0 + deltaRefHostNK * t / (tendexpand + t)
    feedbackHostNK <- (refHostNK / HostNK1Blood)^gamma_feedback_host_nk

    # ---- Host NK transient-expansion time switch ----
    if (t < host_nk2_expansion_t_start) {
      bool_expansionHostNK2 <- 0
      bool_elimHostNK2 <- 0
    } else if (t < tendexpand) {
      bool_expansionHostNK2 <- 1
      bool_elimHostNK2 <- 0
    } else {
      bool_expansionHostNK2 <- 0
      bool_elimHostNK2 <- 1
    }
    HostNK_obs <- HostNK1Blood + HostNK2

    # ---- IL-7 indirect response ----
    hostTLDP <- refHostT / HostT_obs
    if (hostTLDP > 1) {
      increaseIL7 <- il7_incr_max * (hostTLDP - 1)^hill_il7pr /
        ((hostTLDP - 1)^hill_il7pr + host_t_ldp50^hill_il7pr)
    } else {
      increaseIL7 <- 0
    }
    koutIL7 <- kin_il7 / baseline_il7

    # ---- UCART19 expansion time handling ----
    durationexpansion <- tendexpand - texpanstart - 14
    if (t < 14 + texpanstart) {
      bool_UCARTexpansion <- 0
      bool_SCM2 <- 1
    } else if (t < tendexpand) {
      bool_UCARTexpansion <- 1
      bool_SCM2 <- 0
    } else {
      bool_UCARTexpansion <- 0
      bool_SCM2 <- 0
    }

    # ---- UCART19 egress / elimination / differentiation rates ----
    kegress_SCM <- khoming / ratio_distrib_scm
    kegress_CM <- khoming / ratio_distrib_cm
    kegress_EM <- khoming / ratio_distrib_em
    kelimSCM <- kelim_cm * elim_scmfold
    kelimEM <- kelim_cm * elim_emfold
    kSCMCM <- kelim_cm * (1 - elim_scmfold) + kscmcm_cplmt

    # Double-slope control of TCM-to-TEM transformation
    if (t < 14 + texpanstart) {
      kCMEM <- kcmem_low
    } else if (t < 14 + texpanstart + durationexpansion + tend_cmemhigh) {
      kCMEM <- kcmem_low + deltak_cmem
    } else {
      kCMEM <- kcmem_low
    }

    # ---- UCART19 expansion rate with the MaxSCM safeguard ----
    kexpanbase <- log(
      xfold_ucart19_pre_il7 *
        (1 + il7_eff_max * IL7^hill_effil7 / (IL7^hill_effil7 + il7_50^hill_effil7))
    ) / durationexpansion
    rateTISSUESCM <- kexpanbase - kelimSCM - kSCMCM
    valueSCMendExpansion <- SCM_TISSUE2 * exp(rateTISSUESCM * durationexpansion)
    if (valueSCMendExpansion > maxscm) {
      kexpan <- log(maxscm / SCM_TISSUE2) / durationexpansion + kelimSCM + kSCMCM
    } else {
      kexpan <- kexpanbase
    }
    if (SCM_TISSUE2 <= 0) {
      expansionSCM <- 0
    } else {
      expansionSCM <- bool_UCARTexpansion * kexpan
    }
    expansionCM <- expansionSCM * expansion_cm_from_scm
    expansionEM <- expansionSCM * expansion_em_from_scm

    # ---- UCART19 allogeneic and blood-only eliminations ----
    elimallo <- HostT_obs * k_host_t_vs_ucart19 * (1 - autologous_like)
    if (t < t_elim_blood_start) {
      ElimBloodbool <- 0
    } else if (t < t_elim_blood_end) {
      ElimBloodbool <- 1
    } else {
      ElimBloodbool <- 0
    }

    # ---- Lymphodepletion PK ----
    d/dt(AlCentral) <- -AlCentral * (K12 + KE) + AlPeriph * K21
    d/dt(AlPeriph) <- -AlPeriph * K21 + AlCentral * K12
    d/dt(FC) <- -FC * kefc

    # ---- Host T lymphocytes ----
    d/dt(HostT1TISSUE) <-
      HostT1TISSUE *
      (ktr_host_t * feedbackHostT - ktr_host_t - Cc * keff_al_host_t - FC * keff_fc_host_t)
    d/dt(HostT1Blood) <-
      HostT1TISSUE * ktr_host_t - HostT1Blood * (ktr_host_t + Cc * keff_al_host_t)
    d/dt(HostT2) <-
      HostT2 *
      (bool_expansionHostT2 * log(xfold_host_t2) / host_t2_expansion_duration -
        kelim_host_t2 * bool_elimHostT2)

    # ---- Host NK cells ----
    d/dt(HostNK1TISSUE) <-
      HostNK1TISSUE *
      (ktr_host_nk * feedbackHostNK - ktr_host_nk - Cc * keff_al_host_nk - FC * keff_fc_host_nk)
    d/dt(HostNK1Blood) <-
      HostNK1TISSUE * ktr_host_nk - HostNK1Blood * (ktr_host_nk + Cc * keff_al_host_nk)
    d/dt(HostNK2) <-
      HostNK2 *
      (bool_expansionHostNK2 * log(xfold_host_nk2) / (tendexpand - host_nk2_expansion_t_start) -
        kelim_host_nk2 * bool_elimHostNK2)

    # ---- IL-7 ----
    d/dt(IL7) <- kin_il7 * (1 + increaseIL7) - koutIL7 * IL7

    # ---- UCART19 TSCM / TCM / TEM, blood and tissue ----
    d/dt(SCM_TISSUE) <-
      SCM_TISSUE * (expansionSCM - kelimSCM - kegress_SCM - kSCMCM) +
      khoming * SCM_BLOOD - SCM_TISSUE * elimallo
    d/dt(SCM_BLOOD) <-
      kegress_SCM * SCM_TISSUE - khoming * SCM_BLOOD -
      ElimBloodbool * k_elim_blood * SCM_BLOOD - SCM_BLOOD * elimallo

    d/dt(CM_TISSUE) <-
      CM_TISSUE * (expansionCM - kelim_cm - kegress_CM - kCMEM) +
      CM_BLOOD * khoming + SCM_TISSUE * kSCMCM - CM_TISSUE * elimallo
    d/dt(CM_BLOOD) <-
      CM_TISSUE * kegress_CM - CM_BLOOD * khoming -
      ElimBloodbool * k_elim_blood * CM_BLOOD - CM_BLOOD * elimallo

    d/dt(EM_TISSUE) <-
      EM_TISSUE * (expansionEM - kegress_EM - kelimEM) +
      EM_BLOOD * khoming + CM_TISSUE * kCMEM - EM_TISSUE * elimallo
    d/dt(EM_BLOOD) <-
      kegress_EM * EM_TISSUE - khoming * EM_BLOOD -
      ElimBloodbool * k_elim_blood * EM_BLOOD - EM_BLOOD * elimallo

    # Frozen pre-expansion TSCM copies used by the expansion safeguard. These
    # reproduce the deposited implementation verbatim, including the + kelimSCM
    # sign (opposite to SCM_TISSUE) and the use of the live SCM_TISSUE /
    # SCM_BLOOD in the allogeneic-elimination term; both ODEs are gated to zero
    # (bool_SCM2 = 0) once expansion begins so the states hold their value.
    d/dt(SCM_TISSUE2) <-
      (SCM_TISSUE2 * (kelimSCM - kegress_SCM - kSCMCM) +
        khoming * SCM_BLOOD2 - SCM_TISSUE * elimallo) * bool_SCM2
    d/dt(SCM_BLOOD2) <-
      (kegress_SCM * SCM_TISSUE2 - khoming * SCM_BLOOD2 - SCM_BLOOD * elimallo) *
        bool_SCM2

    # ---- Observations (deposited code OUTPUT block) ----
    UCART19Blood_obs <- (CM_BLOOD + EM_BLOOD + SCM_BLOOD) / 5e9 # 1e9 cells/L, 5 L of blood
    LymphTotal_obs <- HostT_obs + HostNK_obs + UCART19Blood_obs
    IL7_obs <- IL7
  })
}
