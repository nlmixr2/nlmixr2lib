Dogra_2021_covid19_human_qsp <- function() {
  description <- paste(
    "QSP. Whole-body semimechanistic infection-dynamics model of",
    "SARS-CoV-2 (COVID-19): the full (human) model with innate and",
    "adaptive immunity. 40 ODE states track healthy and infected",
    "ACE2-expressing target cells and free virus in seven organs (upper",
    "and lower respiratory tract, gastrointestinal tract, mononuclear-",
    "phagocytic system = liver+spleen, heart, kidneys, brain) plus a",
    "plasma virus compartment, interferon, naive antigen-presenting",
    "cells per organ, and a common lymphatic adaptive arm (activated",
    "APCs, naive and effector CD8+/CD4+ T cells, naive and activated B",
    "cells, short- and long-lived plasma cells, and antibodies). Virus",
    "spreads organ-to-organ through phenomenological vascular transport",
    "rates; interferon and tissue macrophages suppress and clear virus;",
    "hepatobiliary excretion removes virus from the MPS. Viral dynamics,",
    "transport and macrophage parameters are fixed from the hamster",
    "reduced-model fit (Dogra_2021_covid19_hamster_qsp); the innate and",
    "adaptive immune parameters are estimated from clinical data of four",
    "untreated mild COVID-19 patients. No drug, no IIV, no residual",
    "error. Companion to the hamster reduced model.",
    sep = " "
  )
  reference <- paste(
    "Dogra P, Ruiz-Ramirez J, Sinha K, Butner JD, Pelaez MJ, Rawat M,",
    "Yellepeddi VK, Pasqualini R, Arap W, Sostman HD, Cristini V, Wang",
    "Z. Innate Immunity Plays a Key Role in Controlling Viral Load in",
    "COVID-19: Mechanistic Insights from a Whole-Body Infection Dynamics",
    "Model. ACS Pharmacol Transl Sci. 2021;4(1):248-265.",
    "doi:10.1021/acsptsci.0c00183. Equations 1-40 (full model);",
    "parameter values from Table 1 (human column, known a priori),",
    "Table 2 (fixed from the hamster reduced-model fit) and Table 3",
    "(estimated from clinical data).",
    sep = " "
  )
  vignette <- "Dogra_2021_covid19_wholebody"

  paper_specific_compartments <- c(
    "yUH",
    "yUI",
    "v_upper",
    "yLH",
    "yLI",
    "vL",
    "yGH",
    "yGI",
    "vG",
    "yMH",
    "yMI",
    "vM",
    "yHH",
    "yHI",
    "vH",
    "yKH",
    "yKI",
    "vK",
    "yBH",
    "yBI",
    "vB",
    "vP",
    "IFN",
    "APCU",
    "APCL",
    "APCG",
    "APCM",
    "APCH",
    "APCK",
    "APCB",
    "APCa",
    "CD8",
    "CD8a",
    "CD4",
    "CD4a",
    "BC",
    "BCa",
    "PS",
    "PL",
    "Ab"
  )

  paper_specific_parameters <- c(
    "prod_virus",
    "k_transport_urt_lrt",
    "k_transport_urt_gi",
    "k_absorption_lrt_plasma",
    "k_absorption_gi_mps",
    "k_transport_hepatic_artery",
    "k_transport_hepatic_vein",
    "k_transport_renal_artery",
    "k_transport_renal_vein",
    "k_transport_coronary_artery",
    "k_transport_coronary_vein",
    "k_transport_carotid_artery",
    "k_transport_jugular_vein",
    "Eexcr",
    "APCbar",
    "APCLbar",
    "APCMbar",
    "CD8bar",
    "BCbar",
    "CD4bar",
    "kdifferentiation_plasma_short_lived",
    "kdifferentiation_plasma_long_lived",
    "kneutralization_virus"
  )

  units <- list(
    time = "d",
    dosing = paste(
      "No drug and no dose event: infection is initialised by the URT",
      "viral-load initial condition vU(0) = vU0 (virus/mL)."
    ),
    concentration = paste(
      "virus: copies (virus)/mL; cells: cells/mL; interferon: pg/mL;",
      "antibodies: arbitrary antibody units/mL. Viral loads are usually",
      "reported as log10 copies/mL."
    )
  )

  compartmentData <- list(
    yUH = list(analyte = "healthy ACE2+ target cells (URT)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    yUI = list(analyte = "infected ACE2+ target cells (URT)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    v_upper = list(analyte = "SARS-CoV-2 free virus (URT)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    yLH = list(analyte = "healthy ACE2+ target cells (LRT)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    yLI = list(analyte = "infected ACE2+ target cells (LRT)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    vL = list(analyte = "SARS-CoV-2 free virus (LRT)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    yGH = list(analyte = "healthy ACE2+ target cells (GI)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    yGI = list(analyte = "infected ACE2+ target cells (GI)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    vG = list(analyte = "SARS-CoV-2 free virus (GI)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    yMH = list(analyte = "healthy ACE2+ target cells (MPS)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    yMI = list(analyte = "infected ACE2+ target cells (MPS)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    vM = list(analyte = "SARS-CoV-2 free virus (MPS)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    yHH = list(
      analyte = "healthy ACE2+ target cells (heart)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    yHI = list(
      analyte = "infected ACE2+ target cells (heart)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    vH = list(analyte = "SARS-CoV-2 free virus (heart)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    yKH = list(
      analyte = "healthy ACE2+ target cells (kidneys)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    yKI = list(
      analyte = "infected ACE2+ target cells (kidneys)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    vK = list(analyte = "SARS-CoV-2 free virus (kidneys)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    yBH = list(
      analyte = "healthy ACE2+ target cells (brain)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    yBI = list(
      analyte = "infected ACE2+ target cells (brain)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    vB = list(analyte = "SARS-CoV-2 free virus (brain)", units = "virus/mL", specimen = "tissue", verified = TRUE),
    vP = list(analyte = "SARS-CoV-2 free virus (plasma)", units = "virus/mL", specimen = "plasma", verified = TRUE),
    IFN = list(analyte = "interferon", units = "pg/mL", specimen = "tissue", verified = TRUE),
    APCU = list(
      analyte = "naive antigen-presenting cells (URT)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCL = list(
      analyte = "naive antigen-presenting cells (LRT)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCG = list(
      analyte = "naive antigen-presenting cells (GI)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCM = list(
      analyte = "naive antigen-presenting cells (MPS)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCH = list(
      analyte = "naive antigen-presenting cells (heart)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCK = list(
      analyte = "naive antigen-presenting cells (kidneys)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCB = list(
      analyte = "naive antigen-presenting cells (brain)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    APCa = list(
      analyte = "activated antigen-presenting cells",
      units = "cells/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    CD8 = list(analyte = "naive CD8+ T cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    CD8a = list(analyte = "effector CD8+ T cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    CD4 = list(analyte = "naive CD4+ T cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    CD4a = list(analyte = "activated CD4+ T cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    BC = list(analyte = "naive B cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    BCa = list(analyte = "activated B cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    PS = list(analyte = "short-lived plasma cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    PL = list(analyte = "long-lived plasma cells", units = "cells/mL", specimen = "lymph", verified = TRUE),
    Ab = list(analyte = "total neutralizing antibodies", units = "antibody/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 4,
    n_studies = 1,
    disease_state = "mild, untreated COVID-19 (SARS-CoV-2 infection)",
    dose_range = "no drug; nasal-route infection seeded by vU(0) ~ 1e6.9 virus/mL",
    notes = paste(
      "The full model's innate and adaptive immune parameters (Table 3)",
      "were estimated by nonlinear regression against published clinical",
      "data for n = 4 untreated patients with mild symptoms (ref 31 in",
      "the paper). Viral-dynamics, intercompartment transport and",
      "tissue-macrophage parameters (Table 2) were fixed from the",
      "hamster reduced-model fit; organ target-cell counts and the",
      "lymphocyte/APC steady states and death rates (Table 1, human",
      "column) are literature constants. An incubation shift tau = 5.77 d",
      "aligned model time to symptom onset during fitting; it is a",
      "data-alignment offset, not an ODE parameter, so it is not encoded",
      "here (t = 0 is time of infection). The model is deterministic:",
      "no between-subject variability or residual error."
    )
  )

  ini({
    # Deterministic QSP model: every value is a published point estimate
    # or a literature constant; there is no IIV and no residual error.
    # fixed() marks a value held constant during the full-model fit
    # (Table 1 human literature constants, and the Table 2 viral /
    # transport / macrophage parameters carried in from the hamster
    # reduced-model fit). Unfixed values were estimated from clinical
    # data in the full model (Table 3). Source-table text is quoted with
    # single quotes so rxode2 does not mis-promote the comment to a
    # label.

    # ---- Viral dynamics and transport (Table 2, fixed from reduced-model fit) ----
    kinfect <- fixed(4.05); label("Infection rate of target cells (mL/virion/day)") # Table 2 'I'
    prod_virus <- fixed(19.03); label("Virus production rate in infected cells (virion/cell/day)") # Table 2 'Pv'
    kdeath_infected <- fixed(0.15); label("Cytopathic death rate of infected cells (1/day)") # Table 2 'D1'
    kel_virus_macrophage_lrt <- fixed(1.31); label("Viral elimination rate by macrophages in LRT (1/day)") # Table 2 'lambda_LMphi'
    kel_virus_macrophage_mps <- fixed(4.24); label("Viral elimination rate by macrophages in MPS (1/day)") # Table 2 'lambda_MMphi'
    k_transport_urt_lrt <- fixed(0.73); label("URT to LRT viral transport rate (1/day)") # Table 2 'C1'
    k_transport_urt_gi <- fixed(0.0016); label("URT to GI viral transport rate (1/day)") # Table 2 'C2'
    k_absorption_lrt_plasma <- fixed(0.33); label("Viral pulmonary absorption rate LRT to plasma (1/day)") # Table 2 'A1'
    k_absorption_gi_mps <- fixed(1.24); label("Viral intestinal absorption rate GI to MPS (1/day)") # Table 2 'A2'
    k_transport_hepatic_artery <- fixed(19.2); label("Hepatic artery-mediated viral transport rate (1/day)") # Table 2 'HA'
    k_transport_hepatic_vein <- fixed(17.8); label("Hepatic vein-mediated viral transport rate (1/day)") # Table 2 'HV'
    k_transport_renal_artery <- fixed(8.5); label("Renal artery-mediated viral transport rate (1/day)") # Table 2 'RA'
    k_transport_renal_vein <- fixed(12.07); label("Renal vein-mediated viral transport rate (1/day)") # Table 2 'RV'
    k_transport_coronary_artery <- fixed(7.2); label("Coronary artery-mediated viral transport rate (1/day)") # Table 2 'COA'
    k_transport_coronary_vein <- fixed(9.3); label("Coronary vein-mediated viral transport rate (1/day)") # Table 2 'COV'
    k_transport_carotid_artery <- fixed(0.97); label("Carotid artery-mediated viral transport rate (1/day)") # Table 2 'CAA'
    k_transport_jugular_vein <- fixed(2.32); label("Jugular vein-mediated viral transport rate (1/day)") # Table 2 'JV'

    # ---- Innate immunity: interferon (Table 1 + Table 3) ----
    kprod_ifn_baseline <- fixed(1.37); label("Baseline IFN production rate (pg/mL/day)") # Table 1 human 'GIFN'
    kdeg_ifn <- fixed(24); label("Degradation rate of IFN (1/day)") # Table 1 human 'DIFN'
    kprod_ifn_infected <- 5.37; label("IFN production rate from infected cells (pg/cell/day)") # Table 3 'PIFN'
    slope_inhibition_ifn <- 4.57; label("IFN effectiveness in suppressing viral production (mL/pg)") # Table 3 'epsilon'

    # ---- Hepatobiliary excretion and antibody clearance (Table 1 human) ----
    Eexcr <- fixed(0.15); label("Hepatobiliary excretion rate from MPS (1/day)") # Table 1 human 'E'
    kdeg_antibody <- fixed(0.04); label("Clearance rate of antibodies (1/day)") # Table 1 human 'ClAb'

    # ---- Adaptive immunity death / re-equilibration rates (Table 1 human) ----
    kdeath_cd4_activated <- fixed(0.0185); label("Death rate of activated CD4 cells (1/day)") # Table 1 human 'DCD4'
    kdeath_plasma_short_lived <- fixed(0.5); label("Death rate of short-lived plasma cells (1/day)") # Table 1 human 'DPS'
    kdeath_plasma_long_lived <- fixed(0.0083); label("Death rate of long-lived plasma cells (1/day)") # Table 1 human 'DPL'
    kdeath_cd8_activated <- fixed(0.0139); label("Death rate of activated CD8 cells (1/day)") # Table 1 human 'lambda_CD8'
    kdeath_apc_activated <- fixed(0.2); label("Death rate for activated APCs (1/day)") # Table 1 human 'DAPC'
    vmax_reequilibration_apc <- fixed(0.1); label("Re-equilibration rate of APCs (cell/mL/day)") # Table 1 human 'GAPC'
    vmax_reequilibration_cd8_naive <- fixed(0.0045); label("Re-equilibration rate of naive CD8 cells (cell/mL/day)") # Table 1 human 'GCD8'
    vmax_reequilibration_bcell_naive <- fixed(1.75); label("Re-equilibration rate of naive B cells (cell/mL/day)") # Table 1 human 'GBC'
    vmax_reequilibration_cd4_naive <- fixed(0.0027); label("Re-equilibration rate of naive CD4 cells (cell/mL/day)") # Table 1 human 'GCD4'

    # ---- Adaptive immunity steady-state concentrations (Table 1 human; log10 values) ----
    APCbar <- fixed(10^5.3); label("Generic steady-state concentration of APCs (cells/mL)") # Table 1 human 'APC'
    APCLbar <- fixed(10^6); label("LRT steady-state concentration of APCs (cells/mL)") # Table 1 human 'APCL'
    APCMbar <- fixed(10^7.65); label("MPS steady-state concentration of APCs (cells/mL)") # Table 1 human 'APCM'
    CD8bar <- fixed(10^5); label("Naive CD8 steady-state concentration (cells/mL)") # Table 1 human 'CD8'
    BCbar <- fixed(10^5); label("Naive B cell steady-state concentration (cells/mL)") # Table 1 human 'BC'
    CD4bar <- fixed(10^5.8); label("Naive CD4 steady-state concentration (cells/mL)") # Table 1 human 'CD4'

    # ---- Initial target-cell concentrations (Table 1 human; log10 values) ----
    rbase_susceptible_cell_urt <- fixed(10^6.7); label("Initial target cells in URT (cells/mL)") # Table 1 human 'yU0'
    rbase_susceptible_cell_lrt <- fixed(10^6.7); label("Initial target cells in LRT (cells/mL)") # Table 1 human 'yL0'
    rbase_susceptible_cell_gi <- fixed(10^6.9); label("Initial target cells in GI (cells/mL)") # Table 1 human 'yG0'
    rbase_susceptible_cell_mps <- fixed(10^6.6); label("Initial target cells in MPS (cells/mL)") # Table 1 human 'yM0'
    rbase_susceptible_cell_heart <- fixed(10^6.3); label("Initial target cells in heart (cells/mL)") # Table 1 human 'yH0'
    rbase_susceptible_cell_kidney <- fixed(10^6.9); label("Initial target cells in kidneys (cells/mL)") # Table 1 human 'yK0'
    rbase_susceptible_cell_brain <- fixed(10^5.7); label("Initial target cells in brain (cells/mL)") # Table 1 human 'yB0'

    # ---- Initial viral load (Table 3, estimated) ----
    v_upper0 <- 10^6.9; label("Initial concentration of viral load in URT (virion/mL)") # Table 3 'vU0'

    # ---- Adaptive immunity transition / production rates (Table 3, estimated) ----
    kact_apc <- 65.2; label("Transition rate of naive APCs into activated APCs (mL/virion/day)") # Table 3 'TAPC'
    kact_tcell <- 0.0062; label("Transition rate of naive CD8/CD4 into effector/activated (mL/cell/day)") # Table 3 'TT-cells'
    kact_bcell <- 0.029; label("Transition rate of naive B cells into activated B cells (mL/cell/day)") # Table 3 'TBC'
    kdifferentiation_plasma_short_lived <- 564.8; label("Transition rate of activated B into short-lived plasma cells (mL/cell/day)") # Table 3 'TBCS'
    kdifferentiation_plasma_long_lived <- 0.36; label("Transition rate of activated B into long-lived plasma cells (mL/cell/day)") # Table 3 'TBCL'
    kprod_antibody_plasma_short_lived <- 0.59; label("Antibody production rate from short-lived plasma cells (molecule/cell/day)") # Table 3 'GPS'
    kprod_antibody_plasma_long_lived <- 1.34; label("Antibody production rate from long-lived plasma cells (molecule/cell/day)") # Table 3 'GPL'
    kdeg_antibody_virus <- 0.0014; label("Antibody loss rate due to viruses (mL/virion/day)") # Table 3 'lambda_Ab'
    kneutralization_virus <- 0.0085; label("Elimination rate of viruses due to antibodies (mL/molecule/day)") # Table 3 'DAb'
    kkill_infected_cd8 <- 0.0037; label("Death rate of infected cells due to effector CD8 (mL/cell/day)") # Table 3 'DCD8'
  })

  model({
    # Shared IFN suppression of viral production (eqs 3,6,10,13,16,19,22):
    # virus production is Pv * infected cells / (1 + epsIFN * IFN).
    supp <- 1 + slope_inhibition_ifn * IFN

    # Total free virus across all organ compartments and plasma, used in
    # the antibody-consumption term (eq 40).
    V_total <- v_upper + vL + vG + vM + vH + vK + vB + vP

    # ---- Upper respiratory tract (URT), eqs 1-3 ----
    d/dt(yUH) <- -kinfect * yUH * v_upper
    d/dt(yUI) <- kinfect * yUH * v_upper - kdeath_infected * yUI - kkill_infected_cd8 * yUI * CD8a
    d/dt(v_upper) <- prod_virus * yUI / supp - k_transport_urt_lrt * v_upper - k_transport_urt_gi * v_upper - kneutralization_virus * v_upper * Ab

    # ---- Lower respiratory tract (LRT), eqs 4-6 ----
    d/dt(yLH) <- -kinfect * yLH * vL
    d/dt(yLI) <- kinfect * yLH * vL - kdeath_infected * yLI - kkill_infected_cd8 * yLI * CD8a
    d/dt(vL) <- prod_virus * yLI / supp + k_transport_urt_lrt * v_upper - k_absorption_lrt_plasma * vL - kneutralization_virus * vL * Ab - kel_virus_macrophage_lrt * vL

    # ---- Interferon (innate immunity), eq 7 ----
    d/dt(IFN) <- kprod_ifn_baseline + kprod_ifn_infected * (yUI + yLI) - kdeg_ifn * IFN

    # ---- Gastrointestinal tract (GI), eqs 8-10 ----
    d/dt(yGH) <- -kinfect * yGH * vG
    d/dt(yGI) <- kinfect * yGH * vG - kdeath_infected * yGI - kkill_infected_cd8 * yGI * CD8a
    d/dt(vG) <- prod_virus * yGI / supp + k_transport_urt_gi * v_upper - k_absorption_gi_mps * vG - kneutralization_virus * vG * Ab

    # ---- Mononuclear phagocytic system (MPS = liver + spleen), eqs 11-13 ----
    d/dt(yMH) <- -kinfect * yMH * vM
    d/dt(yMI) <- kinfect * yMH * vM - kdeath_infected * yMI - kkill_infected_cd8 * yMI * CD8a
    d/dt(vM) <- prod_virus * yMI / supp + k_absorption_gi_mps * vG + k_transport_hepatic_artery * vP - k_transport_hepatic_vein * vM - Eexcr * vM -
      kneutralization_virus * vM * Ab - kel_virus_macrophage_mps * vM

    # ---- Heart, eqs 14-16 ----
    d/dt(yHH) <- -kinfect * yHH * vH
    d/dt(yHI) <- kinfect * yHH * vH - kdeath_infected * yHI - kkill_infected_cd8 * yHI * CD8a
    d/dt(vH) <- prod_virus * yHI / supp + k_transport_coronary_artery * vP - k_transport_coronary_vein * vH - kneutralization_virus * vH * Ab

    # ---- Kidneys, eqs 17-19 ----
    d/dt(yKH) <- -kinfect * yKH * vK
    d/dt(yKI) <- kinfect * yKH * vK - kdeath_infected * yKI - kkill_infected_cd8 * yKI * CD8a
    d/dt(vK) <- prod_virus * yKI / supp + k_transport_renal_artery * vP - k_transport_renal_vein * vK - kneutralization_virus * vK * Ab

    # ---- Brain, eqs 20-22 ----
    d/dt(yBH) <- -kinfect * yBH * vB
    d/dt(yBI) <- kinfect * yBH * vB - kdeath_infected * yBI - kkill_infected_cd8 * yBI * CD8a
    d/dt(vB) <- prod_virus * yBI / supp + k_transport_carotid_artery * vP - k_transport_jugular_vein * vB - kneutralization_virus * vB * Ab

    # ---- Plasma free virus, eq 23 ----
    d/dt(vP) <- k_absorption_lrt_plasma * vL + k_transport_hepatic_vein * vM + k_transport_renal_vein * vK + k_transport_coronary_vein * vH + k_transport_jugular_vein * vB -
      k_transport_hepatic_artery * vP - k_transport_renal_artery * vP - k_transport_coronary_artery * vP - k_transport_carotid_artery * vP - kneutralization_virus * vP * Ab

    # ---- Naive antigen-presenting cells per organ, eqs 24-30 ----
    # Re-equilibration term -GAPC*(APC-APCbar)/(1+|APC-APCbar|) holds each
    # pool near its organ steady state; activation consumes APCs on contact
    # with virus at rate TAPC. LRT and MPS use their own steady states.
    d/dt(APCU) <- -vmax_reequilibration_apc * (APCU - APCbar) / (1 + abs(APCU - APCbar)) - kact_apc * APCU * v_upper
    d/dt(APCL) <- -vmax_reequilibration_apc * (APCL - APCLbar) / (1 + abs(APCL - APCLbar)) - kact_apc * APCL * vL
    d/dt(APCG) <- -vmax_reequilibration_apc * (APCG - APCbar) / (1 + abs(APCG - APCbar)) - kact_apc * APCG * vG
    d/dt(APCM) <- -vmax_reequilibration_apc * (APCM - APCMbar) / (1 + abs(APCM - APCMbar)) - kact_apc * APCM * vM
    d/dt(APCH) <- -vmax_reequilibration_apc * (APCH - APCbar) / (1 + abs(APCH - APCbar)) - kact_apc * APCH * vH
    d/dt(APCK) <- -vmax_reequilibration_apc * (APCK - APCbar) / (1 + abs(APCK - APCbar)) - kact_apc * APCK * vK
    d/dt(APCB) <- -vmax_reequilibration_apc * (APCB - APCbar) / (1 + abs(APCB - APCbar)) - kact_apc * APCB * vB

    # ---- Lymphatic activated APCs, eq 31 ----
    d/dt(APCa) <- kact_apc *
      (APCU * v_upper + APCL * vL + APCG * vG + APCM * vM + APCH * vH + APCK * vK + APCB * vB) -
      kdeath_apc_activated * APCa

    # ---- CD8+ T cells, eqs 32-33 ----
    d/dt(CD8) <- -vmax_reequilibration_cd8_naive * (CD8 - CD8bar) / (1 + abs(CD8 - CD8bar)) - kact_tcell * APCa * CD8
    d/dt(CD8a) <- kact_tcell * APCa * CD8 - kdeath_cd8_activated * CD8a

    # ---- B cells, eqs 34-35 ----
    d/dt(BC) <- -vmax_reequilibration_bcell_naive * (BC - BCbar) / (1 + abs(BC - BCbar)) - kact_bcell * APCa * BC
    d/dt(BCa) <- kact_bcell * APCa * BC - (kdifferentiation_plasma_short_lived + kdifferentiation_plasma_long_lived) * CD4a * BCa

    # ---- CD4+ T cells, eqs 36-37 ----
    d/dt(CD4) <- -vmax_reequilibration_cd4_naive * (CD4 - CD4bar) / (1 + abs(CD4 - CD4bar)) - kact_tcell * APCa * CD4
    d/dt(CD4a) <- kact_tcell * APCa * CD4 - kdeath_cd4_activated * CD4a

    # ---- Plasma cells, eqs 38-39 ----
    d/dt(PS) <- kdifferentiation_plasma_short_lived * CD4a * BCa - kdeath_plasma_short_lived * PS
    d/dt(PL) <- kdifferentiation_plasma_long_lived * CD4a * BCa - kdeath_plasma_long_lived * PL

    # ---- Antibodies, eq 40 ----
    d/dt(Ab) <- kprod_antibody_plasma_short_lived * PS + kprod_antibody_plasma_long_lived * PL - kdeg_antibody_virus * Ab * V_total - kdeg_antibody * Ab

    # ---- Initial conditions (Table 1 target cells; Table 3 vU0; IFN at
    # pre-infection baseline GIFN/DIFN; APC/lymphocyte pools at steady
    # state). Infected cells, downstream virus, activated immune pools and
    # antibodies all start at zero. ----
    yUH(0) <- rbase_susceptible_cell_urt
    yLH(0) <- rbase_susceptible_cell_lrt
    yGH(0) <- rbase_susceptible_cell_gi
    yMH(0) <- rbase_susceptible_cell_mps
    yHH(0) <- rbase_susceptible_cell_heart
    yKH(0) <- rbase_susceptible_cell_kidney
    yBH(0) <- rbase_susceptible_cell_brain
    v_upper(0) <- v_upper0
    IFN(0) <- kprod_ifn_baseline / kdeg_ifn
    APCU(0) <- APCbar
    APCL(0) <- APCLbar
    APCG(0) <- APCbar
    APCM(0) <- APCMbar
    APCH(0) <- APCbar
    APCK(0) <- APCbar
    APCB(0) <- APCbar
    CD8(0) <- CD8bar
    CD4(0) <- CD4bar
    BC(0) <- BCbar

    # ---- Reported outputs ----
    viralURT <- v_upper
    viralLRT <- vL
    viralGI <- vG
    viralMPS <- vM
    viralHeart <- vH
    viralKidney <- vK
    viralBrain <- vB
    viralPlasma <- vP
    IFNconc <- IFN
    CD8eff <- CD8a
    CD4act <- CD4a
    antibody <- Ab
  })
}
