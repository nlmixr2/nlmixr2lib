Cody_2021_n803_nhp_escape_qsp <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP. Minimal Model #1 (immune regulation",
    "and viral escape; no drug tolerance) for subcutaneous N-803 (IL-15",
    "superagonist) in chronically SIVmac239-infected rhesus macaques (Cody",
    "2021, Table 4, Eqs. 1-8 and 13-18). One of the two minimal models",
    "selected by the authors for mechanistic per-cell killing (Figure 6) and",
    "regimen-optimization analyses (Figure 8). Deterministic model with no IIV",
    "and no residual error; fitted parameters are the minimum-NLL posterior",
    "draw from S1 Data (sheet FigS1, row 1381), which reproduces the published",
    "best-fit Figures 4A, 5, and 6 trajectories. Doses are given per kg body",
    "weight (0.1 mg/kg = 880 pmol/kg at 114 kDa into depot)."
  )
  reference <- paste(
    "Cody JW, Ellis-Connell AL, O'Connor SL, Pienaar E. Mathematical modeling",
    "of N-803 treatment in SIV-infected non-human primates. PLoS Comput Biol.",
    "2021;17(7):e1009204. doi:10.1371/journal.pcbi.1009204. PMID 34319980.",
    "PMCID PMC8351941. Model #1 (Table 4; Eqs. 1-8, 13-18, 22-28 with",
    "drug tolerance removed); fixed parameters from Table 3 and S1 Appendix;",
    "fitted parameter values from S1 Data (FigS1 and Fig4G-K) with S1 Fig",
    "unit definitions."
  )
  vignette <- "Cody_2021_n803_nhp_qsp"
  paper_specific_parameters <- c("lf_esc", "lsf_kill_escape", "lgk_ratio", "lmaxexp_e", "lmaxexp_k")

  units <- list(time = "day", dosing = "pmol/kg", concentration = "pM")
  dosing <- "depot"

  paper_specific_compartments <- c(
    "infected_wt",
    "infected_esc",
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
    infected_wt = list(
      analyte = "SIV variant V infected cells (proportional to plasma CEQ/mL)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    infected_esc = list(
      analyte = "SIV CD8+ T-cell escape variant W infected cells (proportional to plasma CEQ/mL)",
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
      "Model #1 from Table 4 (23 parameters total: 8 fixed including M = 2 and",
      "X0 = 880 pmol/kg, 15 fitted). Jointly calibrated to 280 uncensored",
      "observations across 3 animals; parallel tempering MCMC (4,000 thinned",
      "posterior samples in S1 Data)."
    )
  )

  ini({
    # ---- Fixed N-803 PK parameters (Table 3 and S1 Appendix) ----------------
    lka <- fixed(log(0.80)); label("N-803 subcutaneous absorption rate constant ka (1/day)") # Table 3, ka = 0.80 /day [18]
    lkel <- fixed(log(2.1)); label("N-803 plasma elimination rate constant ke (1/day)") # Table 3, ke = 2.1 /day [14]
    lvc <- fixed(log(1.3)); label("N-803 apparent volume of distribution vd/F (L/kg)") # Table 3, vd/F = 1.3 L/kg [14,18]

    # ---- Fixed pre-treatment steady-state baselines (Table 3) ---------------
    lrbase_virus <- fixed(log(10^3.83)); label("Initial total SIV plasma viral load V0+W0 (copies/mL)") # Table 3, V0+W0 = 3.83 log10(CEQ/mL) [16]
    lrbase_cd8 <- fixed(log(520)); label("Initial peripheral blood CD8+ T cells E0 (cells/uL)") # Table 3, E0 = 520 #/uL [16]
    lrbase_nk <- fixed(log(231)); label("Initial peripheral blood NK cells K0 (cells/uL)") # Table 3, K0 = 231 #/uL [16]

    # ---- Fitted PD, viral-escape, immune, and regulation parameters ---------
    # Minimum-NLL draw (row 1381 of 4,000, NLL = 27.4611, AICc = 128.0880) from
    # S1 Data (Cody_2021_PMC8351941_supplement7.xlsx, sheets FigS1 and Fig4G-K).
    # S1 Fig prints log10 values with C_50 in nM (x1000 -> pM), g_E in
    # nL/(cell*day) (/1000 -> uL/(cell*day)), and h in cells/nL (x1000 -> cells/uL).
    lec50 <- log(2.0372381); label("N-803 50% effective concentration C50 (pM)") # S1 Data FigS1 col 21 row 1381: log10(C50_nM) = -2.69095821 -> 2.0372381 pM; Table 3 bounds (1, 1000) pM
    lf_esc <- log(0.1246326); label("Escape variant initial frequency f (fraction)") # S1 Data FigS1 col 20 row 1381: log10(f) = -0.90436836 -> 0.1246326; Table 3 bounds (0.001, 1)
    lsf_kill_escape <- log(0.021106004); label("Escape variant CD8+ T-cell susceptibility factor chi (unitless)") # S1 Data FigS1 col 23 row 1381: log10(chi) = -1.67559399 -> 0.021106004; Table 3 bounds (0.001, 1)
    lkkill_cd8 <- log(0.00073520798); label("CD8+ T-cell killing rate constant gE (uL/(cell*day))") # S1 Data FigS1 col 24 row 1381: log10(gE_nL) = -0.13358979 -> 0.00073520798 uL/(cell*day); Table 3 bounds (2e-5, 0.02)
    lgk_ratio <- log(0.24316307); label("NK-to-CD8+ T-cell killing rate ratio gK/gE (unitless)") # S1 Data FigS1 col 25 row 1381: log10(gK/gE) = -0.61410239 -> 0.24316307; Table 3 bounds (0.01, 1)
    lkdeath_cd8 <- log(0.15711104); label("CD8+ T-cell death rate constant dE (1/day)") # S1 Data FigS1 col 26 row 1381: log10(dE) = -0.80379330 -> 0.15711104 /day; Table 3 bounds (0.01, 1)
    lkdeath_nk <- log(0.36499816); label("NK-cell death rate constant dK (1/day)") # S1 Data FigS1 col 27 row 1381: log10(dK) = -0.43770933 -> 0.36499816 /day; Table 3 bounds (0.01, 1)
    lh_prol <- log(119.60461); label("Density-dependent proliferation half-saturation h (cells/uL)") # S1 Data FigS1 col 28 row 1381: log10(h_per_nL) = -0.92225207 -> 119.60461 cells/uL; Table 3 bounds (20, 2000)
    lemax_kill_cd8 <- log(0.65919261); label("CD8+ T-cell killing stimulation factor gammaE (unitless)") # S1 Data FigS1 col 29 row 1381: log10(gamE) = -0.18098767 -> 0.65919261; Table 3 bounds (0.01, 100)
    lemax_kill_nk <- log(0.069894477); label("NK-cell killing stimulation factor gammaK (unitless)") # S1 Data FigS1 col 30 row 1381: log10(gamK) = -1.15555714 -> 0.069894477; Table 3 bounds (0.01, 100)
    lmaxexp_e <- log(0.99024782); label("CD8+ T-cell maximum expansion rate rhoE*dE (1/day)") # S1 Data FigS1 col 31 row 1381: log10(rhoE*dE) = -0.00425611 -> 0.99024782 /day; Table 3 bounds (0.02, 2)
    lmaxexp_k <- log(1.8642525); label("NK-cell maximum expansion rate rhoK*dK (1/day)") # S1 Data FigS1 col 32 row 1381: log10(rhoK*dK) = 0.27050473 -> 1.8642525 /day; Table 3 bounds (0.02, 2)
    lslope_inhibition_reg_kill <- log(2.5300544); label("Immune killing regulation factor lambda (unitless)") # S1 Data FigS1 col 33 row 1381: log10(lambda) = 0.40312986 -> 2.5300544; Table 3 bounds (0.01, 100)
    lslope_inhibition_reg_prolif <- log(2.8043291); label("Immune proliferation regulation factor phi (unitless)") # S1 Data FigS1 col 34 row 1381: log10(phi) = 0.44782899 -> 2.8043291; Table 3 bounds (0.01, 100)
    lktr_reg <- log(0.33400013); label("Immune regulation transit rate constant deltaREG (1/day)") # S1 Data FigS1 col 22 row 1381: log10(dREG) = -0.47625337 -> 0.33400013 /day; Table 3 bounds (0.05, 5)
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
    f_esc <- exp(lf_esc)
    sf_kill_escape <- exp(lsf_kill_escape)
    kkill_cd8 <- exp(lkkill_cd8)
    gk <- exp(lgk_ratio) * kkill_cd8
    kdeath_cd8 <- exp(lkdeath_cd8)
    dk <- exp(lkdeath_nk)
    h_prol <- exp(lh_prol)
    emax_kill_cd8 <- exp(lemax_kill_cd8)
    emax_kill_nk <- exp(lemax_kill_nk)
    rho_e <- exp(lmaxexp_e) / kdeath_cd8
    rho_k <- exp(lmaxexp_k) / dk
    slope_inhibition_reg_kill <- exp(lslope_inhibition_reg_kill)
    slope_inhibition_reg_prolif <- exp(lslope_inhibition_reg_prolif)
    ktr_reg <- exp(lktr_reg)

    # 2. Pre-treatment steady-state derived parameters (Eqs. 15-18)
    q_v <- kkill_cd8 * rbase_cd8 + gk * rbase_nk
    q_w <- sf_kill_escape * kkill_cd8 * rbase_cd8 + gk * rbase_nk
    r_e <- kdeath_cd8 * (h_prol + rbase_cd8) / h_prol
    r_k <- dk * (h_prol + rbase_nk) / h_prol

    # 3. Initial conditions (Table 3)
    infected_wt(0) <- rbase_virus * (1 - f_esc)
    infected_esc(0) <- rbase_virus * f_esc
    cd8_tcell(0) <- rbase_cd8
    nk_cell(0) <- rbase_nk

    # 4. N-803 PK (Eqs. 5-6)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    # 5. Drug effect and immune regulation (M = 2; no drug tolerance, Eqs. 7-8, 13-14)
    theta_drug <- Cc / (ec50 + Cc)
    reg_kill <- 1 / (1 + slope_inhibition_reg_kill * reg2)
    reg_prol <- 1 / (1 + slope_inhibition_reg_prolif * reg2)

    d/dt(reg1) <- ktr_reg * (theta_drug - reg1)
    d/dt(reg2) <- ktr_reg * (reg1 - reg2)

    ge_eff <- kkill_cd8 * (1 + emax_kill_cd8 * theta_drug) * reg_kill
    gk_eff <- gk * (1 + emax_kill_nk * theta_drug) * reg_kill
    r_e_eff <- r_e * (1 + rho_e * theta_drug) * reg_prol
    r_k_eff <- r_k * (1 + rho_k * theta_drug) * reg_prol

    # 6. Viral and cytotoxic cell dynamics (Eqs. 1-4)
    d/dt(infected_wt) <- q_v * infected_wt - ge_eff * cd8_tcell * infected_wt - gk_eff * nk_cell * infected_wt
    d/dt(infected_esc) <- q_w * infected_esc - sf_kill_escape * ge_eff * cd8_tcell * infected_esc - gk_eff * nk_cell * infected_esc
    d/dt(cd8_tcell) <- r_e_eff * (h_prol / (h_prol + cd8_tcell)) * cd8_tcell - kdeath_cd8 * cd8_tcell
    d/dt(nk_cell) <- r_k_eff * (h_prol / (h_prol + nk_cell)) * nk_cell - dk * nk_cell

    # 7. Derived outputs: normalized viral/cell trajectories and PCK (Eqs. 19, 22-28)
    inf_total <- infected_wt + infected_esc
    d_viral_load <- log10(inf_total / rbase_virus)
    fold_cd8 <- cd8_tcell / rbase_cd8
    fold_nk <- nk_cell / rbase_nk

    v_freq <- infected_wt / inf_total
    w_freq <- infected_esc / inf_total
    cyt_total <- cd8_tcell + nk_cell
    e_freq <- cd8_tcell / cyt_total
    k_freq <- nk_cell / cyt_total

    pck <- (v_freq + sf_kill_escape * w_freq) * ge_eff * e_freq + gk_eff * k_freq
    pck0 <- ((1 - f_esc + sf_kill_escape * f_esc) * kkill_cd8 * rbase_cd8 + gk * rbase_nk) / (rbase_cd8 + rbase_nk)
    pck_fold <- pck / pck0
    pck_reg_fold <- reg_kill
    pck_noesc <- ge_eff * e_freq + gk_eff * k_freq
    pck_esc_fold <- pck / pck_noesc
    viral_fitness_fold <- (q_v * v_freq + q_w * w_freq) / (q_v * (1 - f_esc) + q_w * f_esc)
  })
}
