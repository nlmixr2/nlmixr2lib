Ryapolova_2026_rvsvIl12Gmcsf_mouse_qsp <- function() {
  description <- paste(
    "Preclinical (mouse). QSP. Tumour-virus-immune quantitative systems",
    "pharmacology model of a CT26.WT syngeneic colorectal tumour in BALB/c mice",
    "treated with an intratumorally injected recombinant vesicular stomatitis",
    "virus carrying the murine IL-12 / GM-CSF fusion transgene",
    "(rVSV-mIL12-mGMCSF), its unarmed control (rVSV-GFP) and PBS. Six ODE",
    "states (uninfected and VSV-infected tumour cells, free VSV virions, M1-like",
    "and M2-like macrophages, and CD8+ cytotoxic effector T cells) coupled",
    "through 25 reaction fluxes: logistic tumour growth, M2-promoted growth,",
    "macrophage- and T-cell-mediated tumour kill, VSV infection and lytic",
    "burst, macrophage activation/polarisation, and a cancer-immunity cycle in",
    "which tumour-cell death drives dendritic-cell maturation and CD8+ T-cell",
    "influx. Tumour volume (mm^3) is the observed output (1e6 cells = 1 mm^3).",
    "The structural network and most rate constants are inherited from the",
    "Eftimie & Eftimie 2019 macrophage-plasticity oncolytic model",
    "(BioModels BIOMD0000000806); the dendritic-cell-maturation / tumour-cell-death",
    "terms follow Kosinsky 2018. Three parameters were calibrated to this study's",
    "data: p_e (CD8+ T-cell influx, from PBS tumour-growth curves), and d_v_u",
    "(VSV infection rate) and delta (infected-cell lysis rate, from rVSV-GFP",
    "survival); k_dc (dendritic-cell maturation enhancement by mGMCSF) is active",
    "only for the cytokine-armed virus. Deterministic mechanism model: no IIV",
    "and no residual-error model are encoded (the paper represented between-mouse",
    "heterogeneity by varying p_e per animal). See the vignette for the",
    "per-arm parameter settings.",
    sep = " "
  )
  reference <- paste(
    "Ryapolova A, Babaev D, Didych DA, Bezborodova OA, Kondratieva SA, Vorona K,",
    "Shevyrev D, Tsvetkova A, Shujskaya S, Alekseenko IV, Kolpakov F, Ivanov R,",
    "Karabelsky A, Reshetnikov V, Minskaia E. Antitumor Efficacy of",
    "rVSV-mIL12-mGMCSF in a CT26.WT Colorectal Cancer Model and Mathematical",
    "Modeling to Predict Therapy Outcome. Int J Mol Sci. 2026;27(23):10594.",
    "doi:10.3390/ijms272310594. PMCID: PMC13859348.",
    "Model equations and parameters from Supplementary Tables S1-S5; the",
    "structural network and inherited rate constants are from Eftimie R,",
    "Eftimie G, Acta Biotheor 2019;67:321-359 (doi:10.1007/s10441-019-09357-9;",
    "BioModels BIOMD0000000806), with the tumour-cell-death / dendritic-cell",
    "maturation terms from Kosinsky Y et al., J Immunother Cancer 2018;6:17",
    "(doi:10.1186/s40425-018-0327-9).",
    sep = " "
  )
  vignette <- "Ryapolova_2026_oncolytic_vsv_colorectal"

  units <- list(
    time = "day",
    dosing = "PFU (VSV virions)",
    volume = "mm^3"
  )
  dosing <- "virus"

  covariateData <- list()

  # Mechanistic QSP states; none is a canonical nlmixr2lib compartment.
  paper_specific_compartments <- c(
    "tumorUninf",
    "tumorInf",
    "virus",
    "mac1",
    "mac2",
    "teff"
  )
  # Mechanistic rate constants, carrying capacities and the dendritic-cell
  # maturation constants, specific to this publication's network.
  paper_specific_parameters <- c(
    "d_m2_u",
    "d_m1_u",
    "d_e_u",
    "d_v_u",
    "d_m1_i",
    "d_e_i",
    "d_e_v",
    "cov_v",
    "d_m1_v",
    "burst",
    "cov_e",
    "d_u_e",
    "a_m1_u",
    "a_m1_i",
    "a_m1_v",
    "cov_m1",
    "r_m1_0",
    "r_m1_u",
    "r_m2_0",
    "a_m2_u",
    "cov_m2",
    "cap_mac",
    "cap_tum"
  )

  compartmentData <- list(
    tumorUninf = list(
      analyte = "Uninfected CT26.WT tumour cells",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    tumorInf = list(
      analyte = "VSV-infected tumour cells",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    virus = list(
      analyte = "Free vesicular stomatitis virus virions",
      units = "PFU",
      specimen = "tumor",
      verified = TRUE
    ),
    mac1 = list(
      analyte = "M1-like (antitumour) macrophages",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    mac2 = list(
      analyte = "M2-like (protumour) macrophages",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    ),
    teff = list(
      analyte = "CD8+ cytotoxic effector T cells",
      units = "cells",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c, CT26.WT syngeneic colorectal carcinoma)",
    disease_state = "subcutaneous CT26.WT colorectal tumour",
    n_subjects = 51L,
    dose_range = paste(
      "rVSV (rVSV-GFP or rVSV-mIL12-mGMCSF) 1e6 PFU (first experiment) or 2e6",
      "PFU (second and third experiments) intratumorally on days 11, 14 and 17",
      "after tumour inoculation; the supplement model used 2e6 PFU per dose.",
      sep = " "
    ),
    notes = paste(
      "Calibrated across three independent in vivo experiments (23 PBS mice for",
      "the p_e distribution; rVSV-GFP and rVSV-mIL12-mGMCSF survival for d_v_u",
      "and delta). 4e5 CT26.WT cells were inoculated subcutaneously on day 0;",
      "treatment began when tumour volume reached 25 +/- 7 mm^3 (around day 11).",
      "Tumour volume was converted to cell counts assuming 1e6 cells = 1 mm^3.",
      sep = " "
    )
  )

  ini({
    # ==================================================================
    # All parameters are fixed: the published model runs at fixed values
    # (most inherited from Eftimie 2019 / Kosinsky 2018; three calibrated in
    # this study). Time is in DAYS; tumour / immune states in CELLS; virus in
    # PFU. Values are from Supplementary Tables S1, S3 and S5 unless noted.
    # Rate constants keep the paper's symbols (delta -> delta_lysis, alpha ->
    # alpha_dc, M -> cap_mac, T_max -> cap_tum to avoid register collisions).
    # See the vignette source-trace table.
    # ==================================================================

    # ---- tumour growth ----
    kgrow_tumor <- fixed(0.40); label("Tumour-cell proliferation rate constant (1/day)")  # Table S3 (p_u = 0.40, Ref 4)
    cap_tum <- fixed(5.0e9); label("Tumour-cell carrying capacity (cells)")  # Table S3 (T_max = 5.0E9; 1e6 cells ~ 1 mm^3)
    d_m2_u <- fixed(0.40); label("M2-like-macrophage-driven tumour-growth rate constant (1/day)")  # Table S3 (d_m2_u = 0.40)

    # ---- tumour-cell elimination ----
    d_m1_u <- fixed(0.01); label("Tumour-cell elimination rate constant by M1-like macrophages (1/day)")  # Table S3 (d_m1_u = 0.01)
    d_e_u <- fixed(0.44); label("Tumour-cell elimination rate constant by CD8+ T cells (1/day)")  # Table S3 (d_e_u = 0.44)

    # ---- VSV infection and infected-cell dynamics ----
    d_v_u <- fixed(2.2e-2); label("Tumour-cell VSV infection rate constant (cell/day/PFU)")  # Table S3 (d_v_u = 2.2E-2, calibrated to rVSV-GFP tumour growth)
    h_u_v <- fixed(1.0e5); label("Half-saturation tumour-cell count for VSV infection (cells)")  # Table S3 (h_u_v = 1.0E5)
    d_m1_i <- fixed(1.50); label("Infected-tumour-cell elimination rate constant by M1-like macrophages (1/day)")  # Table S3 (d_m1_i = 1.50)
    d_e_i <- fixed(4.40); label("Infected-tumour-cell elimination rate constant by CD8+ T cells (1/day)")  # Table S3 (d_e_i = 4.40)
    kdeath_infected <- fixed(0.48); label("Infected-tumour-cell lytic-burst rate constant (1/day)")  # Table S3 (delta = 0.48; calibrated via rVSV survival)
    burst <- fixed(2500); label("VSV virions released per lysed infected cell (PFU/cell)")  # Table S1 footnote (2500 virions per infected cell, Ref 2)

    # ---- VSV elimination ----
    d_e_v <- fixed(4.40); label("VSV elimination rate constant by CD8+ T cells (1/day)")  # Table S3 (d_e_v = 4.40)
    cov_v <- fixed(2.00); label("Spontaneous VSV elimination rate constant (1/day)")  # Table S3 (cov_v = 2.00)
    d_m1_v <- fixed(1.50); label("VSV elimination rate constant by M1-like macrophages (1/day)")  # Table S3 (d_m1_v = 1.50)

    # ---- CD8+ cytotoxic T cells ----
    kprod_teff <- fixed(230.24); label("CD8+ T-cell influx rate constant via mature dendritic cells (cells/day)")  # Table S3 (p_e = 230.24, calibrated to PBS tumour growth)
    cov_e <- fixed(0.40); label("Spontaneous CD8+ T-cell elimination rate constant (1/day)")  # Table S3 (cov_e = 0.40)
    d_u_e <- fixed(1.0e-10); label("CD8+ T-cell inactivation rate constant by tumour cells (1/cell/day)")  # Table S3 (d_u_e = 1.0E-10)

    # ---- macrophage dynamics ----
    cap_mac <- fixed(1.0e8); label("Macrophage carrying capacity (cells)")  # Table S3 (M = 1.0E8)
    kgrow_mac1 <- fixed(0.22); label("M1-like-macrophage proliferation rate constant (1/day)")  # Table S3 (p_m1 = 0.22)
    kgrow_mac2 <- fixed(0.22); label("M2-like-macrophage proliferation rate constant (1/day)")  # Table S3 (p_m2 = 0.22)
    a_m1_u <- fixed(3.0e-6); label("M1-like-macrophage activation rate constant by tumour cells (1/day)")  # Table S3 (a_m1_u = 3.0E-6)
    a_m1_i <- fixed(1.0e-6); label("M1-like-macrophage activation rate constant by infected tumour cells (1/day)")  # Table S3 (a_m1_i = 1.0E-6)
    a_m1_v <- fixed(1.0e-6); label("M1-like-macrophage activation rate constant by VSV virions (1/day)")  # Table S3 (a_m1_v = 1.0E-6)
    a_m2_u <- fixed(4.0e-8); label("M2-like-macrophage activation rate constant by tumour cells (1/day)")  # Table S3 (a_m2_u = 4.0E-8)
    cov_m1 <- fixed(0.20); label("Spontaneous M1-like-macrophage elimination rate constant (1/day)")  # Table S3 (cov_m1 = 0.20)
    cov_m2 <- fixed(0.20); label("Spontaneous M2-like-macrophage elimination rate constant (1/day)")  # Table S3 (cov_m2 = 0.20)
    r_m1_0 <- fixed(1.0e-3); label("Basal M1-to-M2 polarisation rate constant (1/day)")  # Table S3 (r_m1_0 = 1.0E-3)
    r_m1_u <- fixed(4.00); label("Tumour-induced M1-to-M2 polarisation rate constant (1/day)")  # Table S3 (r_m1_u = 4.00)
    r_m2_0 <- fixed(1.0e-3); label("Basal M2-to-M1 polarisation rate constant (1/day)")  # Table S3 (r_m2_0 = 1.0E-3)

    # ---- half-saturation constants ----
    ec50_teff <- fixed(1.00); label("Half-saturation CD8+ T-cell count for cytotoxic kill (cells)")  # Table S3 (h_e = 1.00)
    ec50_mac2 <- fixed(1000.00); label("Half-saturation M2 count for macrophage-mediated responses (cells)")  # Table S3 (h_m = 1000.00)
    ec50_tumor_polarization <- fixed(5.0e9); label("Half-saturation tumour-cell count for M1-M2 polarisation (cells)")  # Table S3 (h_u = 5.0E9)

    # ---- dendritic-cell maturation (cancer-immunity cycle) ----
    ec50_dc_maturation <- fixed(1); label("Dimension-preserving constant for dendritic-cell maturation (1/day)")  # Table S5 (alpha = 1)
    emax_dc_maturation_mgmcsf <- fixed(8.95); label("mGMCSF-driven dendritic-cell maturation enhancement, 0 for PBS and rVSV-GFP arms (unitless)")  # Table S5 (k_DC = 8.95, calibrated to mGMCSF arm)
  })
  model({
    # Units: time in days; tumour / macrophage / T-cell states in cells; virus
    # in pfu. VSV is dosed into the `virus` state on days 11/14/17 (event
    # table). The mGMCSF arm sets k_dc = 8.95; PBS and rVSV-GFP set k_dc = 0.

    # ---- algebraic quantities (Supplement Table S4) ----
    # Total tumour cell count and tumour volume (1e6 cells = 1 mm^3).
    Ttot <- tumorUninf + tumorInf
    # Floor the ratio denominator at one cell so Ti/Ttot stays finite as the
    # tumour approaches eradication (both states decay only asymptotically, so
    # Ttot > 0 for finite time; the floor is a numerical guard).
    TtotD <- max(Ttot, 1.0)
    # Tumour-cell death rate summarising immune + lytic mechanisms (Modified
    # from Kosinsky 2018, Ref 4).
    TCD <- d_e_u * teff / (ec50_teff + teff) +
      d_m1_u * mac1 / (ec50_mac2 + mac2) +
      (tumorInf / TtotD) *
        (kdeath_infected + d_e_i * teff / (ec50_teff + teff) + d_m1_i * mac1 / (ec50_mac2 + mac2))
    # Mature dendritic cells as an Emax function of tumour-cell death; mGMCSF
    # lowers the half-saturation (alpha/(1+k_dc)), enhancing maturation.
    DCm <- TCD / (TCD + ec50_dc_maturation / (1 + emax_dc_maturation_mgmcsf))
    # Observed tumour volume (mm^3).
    Tvol <- Ttot / 1e6

    # ---- ODEs (Supplement Table S1, reactions 1-25) ----
    # Uninfected tumour: logistic growth (R1), M2-promoted growth (R2), kill by
    # M1 (R3) and CD8+ T cells (R4), and loss to VSV infection (R5).
    d/dt(tumorUninf) <- kgrow_tumor * tumorUninf * (1 - tumorUninf / cap_tum) +
      d_m2_u * tumorUninf * mac2 / (ec50_mac2 + mac2) -
      d_m1_u * tumorUninf * mac1 / (ec50_mac2 + mac2) -
      d_e_u * tumorUninf * teff / (ec50_teff + teff) -
      d_v_u * virus * tumorUninf / (h_u_v + tumorUninf)
    # Infected tumour: gained from infection (R5), killed by M1 (R6) and CD8+
    # T cells (R7), and lysed by VSV burst (R11).
    d/dt(tumorInf) <- d_v_u * virus * tumorUninf / (h_u_v + tumorUninf) -
      d_m1_i * tumorInf * mac1 / (ec50_mac2 + mac2) -
      d_e_i * tumorInf * teff / (ec50_teff + teff) -
      kdeath_infected * tumorInf
    # Free VSV: produced by lytic burst (R11, 2500 virions/cell), cleared by
    # CD8+ T cells (R8), spontaneously (R9) and by M1 macrophages (R10).
    d/dt(virus) <- burst * kdeath_infected * tumorInf -
      d_e_v * virus * teff / (ec50_teff + teff) -
      cov_v * virus -
      d_m1_v * virus * mac1 / (ec50_mac2 + mac2)
    # M1-like macrophages: logistic proliferation (R14), activation by tumour
    # (R15), infected tumour (R16) and VSV (R17); spontaneous loss (R19);
    # polarisation to M2, basal (R20) and tumour-induced (R21); gain from
    # M2-to-M1 (R22).
    d/dt(mac1) <- kgrow_mac1 * mac1 * (1 - (mac1 + mac2) / cap_mac) +
      a_m1_u * tumorUninf + a_m1_i * tumorInf + a_m1_v * virus -
      cov_m1 * mac1 -
      r_m1_0 * mac1 -
      r_m1_u * mac1 * tumorUninf / (ec50_tumor_polarization + tumorUninf) +
      r_m2_0 * mac2
    # M2-like macrophages: gain from M1-to-M2 polarisation, basal (R20) and
    # tumour-induced (R21); loss to M2-to-M1 (R22); logistic proliferation
    # (R23); activation by tumour (R24); spontaneous loss (R25).
    d/dt(mac2) <- r_m1_0 * mac1 +
      r_m1_u * mac1 * tumorUninf / (ec50_tumor_polarization + tumorUninf) -
      r_m2_0 * mac2 +
      kgrow_mac2 * mac2 * (1 - (mac1 + mac2) / cap_mac) +
      a_m2_u * tumorUninf -
      cov_m2 * mac2
    # CD8+ cytotoxic T cells: influx via mature dendritic cells (R12),
    # spontaneous loss (R13), inactivation by tumour cells (R18).
    d/dt(teff) <- kprod_teff * DCm - cov_e * teff - d_u_e * tumorUninf * teff

    # ---- initial conditions ----
    # 4e5 CT26.WT cells inoculated on day 0 (Table S4). The virus, infected
    # tumour and immune states start from rest (rxode2 default 0): in the
    # Eftimie 2019 source model all of these initialise to zero and bootstrap
    # from tumour-driven macrophage activation.
    tumorUninf(0) <- 4e5

    # ---- output ----
    tumor_volume <- Tvol  # tumour volume (mm^3)
  })
}
