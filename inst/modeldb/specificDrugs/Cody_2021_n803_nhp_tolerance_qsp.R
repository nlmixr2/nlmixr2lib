Cody_2021_n803_nhp_tolerance_qsp <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP. Minimal Model #3 (immune regulation",
    "and drug tolerance; no viral escape) for subcutaneous N-803 (IL-15",
    "superagonist) in chronically SIVmac239-infected rhesus macaques (Cody",
    "2021, Table 4, Eqs. 1, 3-15, and 17-18). Quantitatively the best model",
    "by AICc and one of the two minimal models selected by the authors for",
    "mechanistic per-cell killing (Figure 7) and regimen-optimization analyses",
    "(Figure 8). Deterministic model with no IIV and no residual error; fitted",
    "parameters are the minimum-NLL posterior draw from S1 Data (sheet FigS1,",
    "row 1970), which reproduces the published best-fit Figures 4C, 5, and 7",
    "trajectories. Doses are given per kg body weight (0.1 mg/kg = 880 pmol/kg",
    "at 114 kDa into depot)."
  )
  reference <- paste(
    "Cody JW, Ellis-Connell AL, O'Connor SL, Pienaar E. Mathematical modeling",
    "of N-803 treatment in SIV-infected non-human primates. PLoS Comput Biol.",
    "2021;17(7):e1009204. doi:10.1371/journal.pcbi.1009204. PMID 34319980.",
    "PMCID PMC8351941. Model #3 (Table 4; Eqs. 1, 3-15, 17-18, and 22-26 with",
    "viral escape removed); fixed parameters from Table 3 and S1 Appendix;",
    "fitted parameter values from S1 Data (FigS1 and Fig4G-K) with S1 Fig",
    "unit definitions."
  )
  vignette <- "Cody_2021_n803_nhp_qsp"
  paper_specific_parameters <- c("lgk_ratio", "lmaxexp_e", "lmaxexp_k", "ltol_eff", "lf_recovery_tol")

  units <- list(time = "day", dosing = "pmol/kg", concentration = "pM")
  dosing <- "depot"

  paper_specific_compartments <- c(
    "cd8_tcell",
    "nk_cell",
    "reg1",
    "reg2"
  )

  compartmentData <- list(
    depot = list(
      analyte = "N-803",
      units = "pmol/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "N-803",
      units = "pmol/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    infected = list(
      analyte = "SIV-infected cells (single variant V; proportional to plasma CEQ/mL)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    cd8_tcell = list(
      analyte = "CD8+ T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    nk_cell = list(
      analyte = "natural killer (NK) cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    moderator1 = list(
      analyte = "N-803 drug tolerance transit stage 1 (TOL1)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    moderator2 = list(
      analyte = "N-803 drug tolerance transit stage 2 (TOL2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    moderator3 = list(
      analyte = "N-803 drug tolerance transit stage 3 (TOL3)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    moderator4 = list(
      analyte = "N-803 drug tolerance transit stage 4 (TOL4)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    moderator5 = list(
      analyte = "N-803 drug tolerance transit stage 5 (TOL5)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    moderator6 = list(
      analyte = "N-803 long-term drug tolerance state (TOL6)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    reg1 = list(
      analyte = "immune regulation transit stage 1 (REG1)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    ),
    reg2 = list(
      analyte = "immune regulation effector state (REG2)",
      units = "unitless",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 3L,
    n_studies = 1L,
    disease_state = paste(
      "Chronic SIVmac239 infection (>= 1.5 years) in SIV-vaccinated rhesus",
      "macaques (subjects r08016, r09089, r11021; two carrying the Mamu-B*08",
      "MHC class I allele) with prior transient SIV control (Ellis-Connell 2018)"
    ),
    dose_range = paste(
      "0.1 mg/kg (880 pmol/kg at 114 kDa) subcutaneous N-803 weekly across",
      "three 4-dose cycles: cycle 1 weeks 0-3 (days 0, 7, 14, 21), cycle 2",
      "weeks 5-8 (days 35, 42, 49, 56; 2-week break), and cycle 3 weeks 37-40",
      "(days 259, 266, 273, 280; 29-week break)"
    ),
    notes = paste(
      "Model #3 from Table 4 (25 parameters total: 9 fixed including N = 6,",
      "M = 2, and X0 = 880 pmol/kg, 16 fitted; lowest AICc across all five",
      "compared models). Jointly calibrated to 280 uncensored observations",
      "across 3 animals; parallel tempering MCMC (4,000 thinned posterior",
      "samples in S1 Data)."
    )
  )

  ini({
    # ---- Fixed N-803 PK parameters (Table 3 and S1 Appendix) ----------------
    lka <- fixed(log(0.80)); label("N-803 subcutaneous absorption rate constant ka (1/day)") # Table 3, ka = 0.80 /day [18]
    lkel <- fixed(log(2.1)); label("N-803 plasma elimination rate constant ke (1/day)") # Table 3, ke = 2.1 /day [14]
    lvc <- fixed(log(1.3)); label("N-803 apparent volume of distribution vd/F (L/kg)") # Table 3, vd/F = 1.3 L/kg [14,18]

    # ---- Fixed pre-treatment steady-state baselines (Table 3) ---------------
    lrbase_virus <- fixed(log(10^3.83)); label("Initial SIV plasma viral load V0 (copies/mL)") # Table 3, V0 = 3.83 log10(CEQ/mL) [16]
    lrbase_cd8 <- fixed(log(520)); label("Initial peripheral blood CD8+ T cells E0 (cells/uL)") # Table 3, E0 = 520 #/uL [16]
    lrbase_nk <- fixed(log(231)); label("Initial peripheral blood NK cells K0 (cells/uL)") # Table 3, K0 = 231 #/uL [16]

    # ---- Fitted PD, immune, tolerance, and regulation parameters ------------
    # Minimum-NLL draw (row 1970 of 4,000, NLL = 18.3959, AICc = 118.0354) from
    # S1 Data (Cody_2021_PMC8351941_supplement7.xlsx, sheets FigS1 and Fig4G-K).
    # S1 Fig prints log10 values with C_50 in nM (x1000 -> pM), g_E in
    # nL/(cell*day) (/1000 -> uL/(cell*day)), and h in cells/nL (x1000 -> cells/uL).
    lec50 <- log(2.3668947); label("N-803 50% effective concentration C50 (pM)") # S1 Data FigS1 col 52 row 1970: log10(C50_nM) = -2.62582107 -> 2.3668947 pM; Table 3 bounds (1, 1000) pM
    lkkill_cd8 <- log(0.00020798489); label("CD8+ T-cell killing rate constant gE (uL/(cell*day))") # S1 Data FigS1 col 55 row 1970: log10(gE_nL) = -0.68196821 -> 0.00020798489 uL/(cell*day); Table 3 bounds (2e-5, 0.02)
    lgk_ratio <- log(0.11881556); label("NK-to-CD8+ T-cell killing rate ratio gK/gE (unitless)") # S1 Data FigS1 col 56 row 1970: log10(gK/gE) = -0.92512667 -> 0.11881556; Table 3 bounds (0.01, 1)
    lkdeath_cd8 <- log(0.1949174); label("CD8+ T-cell death rate constant dE (1/day)") # S1 Data FigS1 col 57 row 1970: log10(dE) = -0.71014939 -> 0.1949174 /day; Table 3 bounds (0.01, 1)
    lkdeath_nk <- log(0.23661112); label("NK-cell death rate constant dK (1/day)") # S1 Data FigS1 col 58 row 1970: log10(dK) = -0.62596484 -> 0.23661112 /day; Table 3 bounds (0.01, 1)
    lh_prol <- log(42.320389); label("Density-dependent proliferation half-saturation h (cells/uL)") # S1 Data FigS1 col 59 row 1970: log10(h_per_nL) = -1.37345035 -> 42.320389 cells/uL; Table 3 bounds (20, 2000)
    lemax_kill_cd8 <- log(17.626602); label("CD8+ T-cell killing stimulation factor gammaE (unitless)") # S1 Data FigS1 col 60 row 1970: log10(gamE) = 1.24616861 -> 17.626602; Table 3 bounds (0.01, 100)
    lemax_kill_nk <- log(0.19436766); label("NK-cell killing stimulation factor gammaK (unitless)") # S1 Data FigS1 col 61 row 1970: log10(gamK) = -0.71137598 -> 0.19436766; Table 3 bounds (0.01, 100)
    lmaxexp_e <- log(1.6455118); label("CD8+ T-cell maximum expansion rate rhoE*dE (1/day)") # S1 Data FigS1 col 62 row 1970: log10(rhoE*dE) = 0.21630101 -> 1.6455118 /day; Table 3 bounds (0.02, 2)
    lmaxexp_k <- log(1.9115494); label("NK-cell maximum expansion rate rhoK*dK (1/day)") # S1 Data FigS1 col 63 row 1970: log10(rhoK*dK) = 0.28138552 -> 1.9115494 /day; Table 3 bounds (0.02, 2)
    ltol_eff <- log(8.920737); label("Drug tolerance effect factor eta (unitless)") # S1 Data FigS1 col 64 row 1970: log10(eta) = 0.95040073 -> 8.920737; Table 3 bounds (0.01, 100)
    lslope_inhibition_reg_kill <- log(8.948578); label("Immune killing regulation factor lambda (unitless)") # S1 Data FigS1 col 65 row 1970: log10(lambda) = 0.95175403 -> 8.948578; Table 3 bounds (0.01, 100)
    lslope_inhibition_reg_prolif <- log(0.036989418); label("Immune proliferation regulation factor phi (unitless)") # S1 Data FigS1 col 66 row 1970: log10(phi) = -1.43192251 -> 0.036989418; Table 3 bounds (0.01, 100)
    lktr_tol <- log(0.64368804); label("Drug tolerance transit rate constant deltaTOL (1/day)") # S1 Data FigS1 col 53 row 1970: log10(dTOL) = -0.19132456 -> 0.64368804 /day; Table 3 bounds (0.05, 5)
    lktr_reg <- log(3.9574907); label("Immune regulation transit rate constant deltaREG (1/day)") # S1 Data FigS1 col 54 row 1970: log10(dREG) = 0.59741990 -> 3.9574907 /day; Table 3 bounds (0.05, 5)
    lf_recovery_tol <- log(0.005236787); label("Long-term tolerance recovery fraction tau (unitless)") # S1 Data FigS1 col 67 row 1970: log10(tau) = -2.28093509 -> 0.005236787; Table 3 bounds (0.001, 1)
  })

  model({
    # 1. Back-transformed structural parameters
    ka <- exp(lka)
    kel <- exp(lkel)
    vc <- exp(lvc)
    rbase_virus <- exp(lrbase_virus)
    rbase_cd8 <- exp(lrbase_cd8)
    rbase_nk <- exp(lrbase_nk)

    ec50 <- exp(lec50)
    kkill_cd8 <- exp(lkkill_cd8)
    gk <- exp(lgk_ratio) * kkill_cd8
    kdeath_cd8 <- exp(lkdeath_cd8)
    dk <- exp(lkdeath_nk)
    h_prol <- exp(lh_prol)
    emax_kill_cd8 <- exp(lemax_kill_cd8)
    emax_kill_nk <- exp(lemax_kill_nk)
    rho_e <- exp(lmaxexp_e) / kdeath_cd8
    rho_k <- exp(lmaxexp_k) / dk
    tol_eff <- exp(ltol_eff)
    slope_inhibition_reg_kill <- exp(lslope_inhibition_reg_kill)
    slope_inhibition_reg_prolif <- exp(lslope_inhibition_reg_prolif)
    ktr_tol <- exp(lktr_tol)
    ktr_reg <- exp(lktr_reg)
    f_recovery_tol <- exp(lf_recovery_tol)

    # 2. Pre-treatment steady-state derived parameters (Eqs. 15, 17-18)
    q_v <- kkill_cd8 * rbase_cd8 + gk * rbase_nk
    r_e <- kdeath_cd8 * (h_prol + rbase_cd8) / h_prol
    r_k <- dk * (h_prol + rbase_nk) / h_prol

    # 3. Initial conditions (Table 3)
    infected(0) <- rbase_virus
    cd8_tcell(0) <- rbase_cd8
    nk_cell(0) <- rbase_nk

    # 4. N-803 PK (Eqs. 5-6)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    # 5. Drug effect, tolerance (N = 6), and immune regulation (M = 2) (Eqs. 7-14)
    theta_drug <- Cc / (ec50 + Cc)
    omega_tol <- 1 / (1 + tol_eff * (moderator5 + moderator6))
    reg_kill <- 1 / (1 + slope_inhibition_reg_kill * reg2)
    reg_prol <- 1 / (1 + slope_inhibition_reg_prolif * reg2)

    d/dt(moderator1) <- ktr_tol * (theta_drug - moderator1)
    d/dt(moderator2) <- ktr_tol * (moderator1 - moderator2)
    d/dt(moderator3) <- ktr_tol * (moderator2 - moderator3)
    d/dt(moderator4) <- ktr_tol * (moderator3 - moderator4)
    d/dt(moderator5) <- ktr_tol * (moderator4 - (1 + f_recovery_tol) * moderator5)
    d/dt(moderator6) <- ktr_tol * (f_recovery_tol * moderator5 - f_recovery_tol * moderator6)

    d/dt(reg1) <- ktr_reg * (theta_drug - reg1)
    d/dt(reg2) <- ktr_reg * (reg1 - reg2)

    ge_eff <- kkill_cd8 * (1 + emax_kill_cd8 * theta_drug * omega_tol) * reg_kill
    gk_eff <- gk * (1 + emax_kill_nk * theta_drug * omega_tol) * reg_kill
    r_e_eff <- r_e * (1 + rho_e * theta_drug * omega_tol) * reg_prol
    r_k_eff <- r_k * (1 + rho_k * theta_drug * omega_tol) * reg_prol

    # 6. Viral and cytotoxic cell dynamics (Eqs. 1, 3-4)
    d/dt(infected) <- q_v * infected - ge_eff * cd8_tcell * infected - gk_eff * nk_cell * infected
    d/dt(cd8_tcell) <- r_e_eff * (h_prol / (h_prol + cd8_tcell)) * cd8_tcell - kdeath_cd8 * cd8_tcell
    d/dt(nk_cell) <- r_k_eff * (h_prol / (h_prol + nk_cell)) * nk_cell - dk * nk_cell

    # 7. Derived outputs: normalized viral/cell trajectories and PCK (Eqs. 19, 22-26)
    d_viral_load <- log10(infected / rbase_virus)
    fold_cd8 <- cd8_tcell / rbase_cd8
    fold_nk <- nk_cell / rbase_nk

    cyt_total <- cd8_tcell + nk_cell
    e_freq <- cd8_tcell / cyt_total
    k_freq <- nk_cell / cyt_total

    pck <- ge_eff * e_freq + gk_eff * k_freq
    pck0 <- (kkill_cd8 * rbase_cd8 + gk * rbase_nk) / (rbase_cd8 + rbase_nk)
    pck_fold <- pck / pck0
    pck_reg_fold <- reg_kill
    pck_notol <- (kkill_cd8 * (1 + emax_kill_cd8 * theta_drug) * e_freq +
      gk * (1 + emax_kill_nk * theta_drug) * k_freq) * reg_kill
    pck_tol_fold <- pck / pck_notol
    drug_efficacy_tol <- omega_tol
  })
}
