Dogra_2021_covid19_hamster_qsp <- function() {
  description <- paste(
    "QSP (preclinical, hamster). Whole-body semimechanistic infection-",
    "dynamics model of SARS-CoV-2: the reduced model with innate",
    "immunity only (no adaptive arm). 23 ODE states track healthy and",
    "infected ACE2-expressing target cells and free virus in seven",
    "organs (upper and lower respiratory tract, gastrointestinal tract,",
    "mononuclear-phagocytic system = liver+spleen, heart, kidneys,",
    "brain) plus a plasma virus compartment and interferon. Virus",
    "spreads organ-to-organ through phenomenological vascular transport",
    "rates; interferon suppresses viral production and tissue",
    "macrophages (LRT, MPS) clear virus; hepatobiliary excretion removes",
    "virus from the MPS. Viral-dynamics, transport and innate-immunity",
    "parameters were estimated by nonlinear regression against published",
    "in vivo hamster data; these fitted values are then fixed and reused",
    "in the human full model (Dogra_2021_covid19_human_qsp). No drug, no",
    "IIV, no residual error.",
    sep = " "
  )
  reference <- paste(
    "Dogra P, Ruiz-Ramirez J, Sinha K, Butner JD, Pelaez MJ, Rawat M,",
    "Yellepeddi VK, Pasqualini R, Arap W, Sostman HD, Cristini V, Wang",
    "Z. Innate Immunity Plays a Key Role in Controlling Viral Load in",
    "COVID-19: Mechanistic Insights from a Whole-Body Infection Dynamics",
    "Model. ACS Pharmacol Transl Sci. 2021;4(1):248-265.",
    "doi:10.1021/acsptsci.0c00183. Equations 1-23 (reduced model);",
    "parameter values from Table 1 (hamster column, known a priori) and",
    "Table 2 (estimated from in vivo hamster data).",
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
    "IFN"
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
    "Eexcr"
  )

  units <- list(
    time = "d",
    dosing = paste(
      "No drug and no dose event: infection is initialised by the URT",
      "viral-load initial condition vU(0) = vU0 (virus/mL)."
    ),
    concentration = paste(
      "virus: copies (virus)/mL; cells: cells/mL; interferon: mRNA copies",
      "per gamma-actin (relative units). Viral loads are usually reported",
      "as log10 copies/mL."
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
    IFN = list(analyte = "interferon", units = "mRNA/gamma-actin", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "hamster",
    n_subjects = 5,
    n_studies = 1,
    disease_state = "SARS-CoV-2 infection (hamster challenge model)",
    dose_range = "no drug; nasal-route infection seeded by vU(0) ~ 1e5.7 virus/mL",
    notes = paste(
      "The reduced model's viral-dynamics, intercompartment transport",
      "and innate-immunity parameters (Table 2) were estimated by",
      "nonlinear least-squares regression against published in vivo",
      "hamster data (ref 30 in the paper; mean +/- SD of n = 5 animals",
      "per time point) for viral, interferon and target-cell kinetics,",
      "over the first days post-infection before the adaptive response",
      "triggers. Organ target-cell counts, the baseline IFN production",
      "and degradation rates, the hepatobiliary excretion rate and the",
      "initial URT viral load (Table 1, hamster column) are literature",
      "or data-derived constants. The model is deterministic: no",
      "between-subject variability or residual error."
    )
  )

  ini({
    # Deterministic QSP reduced model: innate immunity only (no adaptive
    # arm, no antibodies, no CD8-mediated infected-cell killing). Every
    # value is a published point estimate or a literature constant; there
    # is no IIV and no residual error. fixed() marks the Table 1 hamster
    # literature / data constants; the Table 2 viral, transport and
    # innate parameters were estimated from in vivo hamster data and are
    # left unfixed. Source-table text is quoted with single quotes so
    # rxode2 does not mis-promote the comment to a label.

    # ---- Viral dynamics and transport (Table 2, estimated) ----
    kinfect <- 4.05; label("Infection rate of target cells (mL/virion/day)") # Table 2 'I'
    prod_virus <- 19.03; label("Virus production rate in infected cells (virion/cell/day)") # Table 2 'Pv'
    kdeath_infected <- 0.15; label("Cytopathic death rate of infected cells (1/day)") # Table 2 'D1'
    kel_virus_macrophage_lrt <- 1.31; label("Viral elimination rate by macrophages in LRT (1/day)") # Table 2 'lambda_LMphi'
    kel_virus_macrophage_mps <- 4.24; label("Viral elimination rate by macrophages in MPS (1/day)") # Table 2 'lambda_MMphi'
    k_transport_urt_lrt <- 0.73; label("URT to LRT viral transport rate (1/day)") # Table 2 'C1'
    k_transport_urt_gi <- 0.0016; label("URT to GI viral transport rate (1/day)") # Table 2 'C2'
    k_absorption_lrt_plasma <- 0.33; label("Viral pulmonary absorption rate LRT to plasma (1/day)") # Table 2 'A1'
    k_absorption_gi_mps <- 1.24; label("Viral intestinal absorption rate GI to MPS (1/day)") # Table 2 'A2'
    k_transport_hepatic_artery <- 19.2; label("Hepatic artery-mediated viral transport rate (1/day)") # Table 2 'HA'
    k_transport_hepatic_vein <- 17.8; label("Hepatic vein-mediated viral transport rate (1/day)") # Table 2 'HV'
    k_transport_renal_artery <- 8.5; label("Renal artery-mediated viral transport rate (1/day)") # Table 2 'RA'
    k_transport_renal_vein <- 12.07; label("Renal vein-mediated viral transport rate (1/day)") # Table 2 'RV'
    k_transport_coronary_artery <- 7.2; label("Coronary artery-mediated viral transport rate (1/day)") # Table 2 'COA'
    k_transport_coronary_vein <- 9.3; label("Coronary vein-mediated viral transport rate (1/day)") # Table 2 'COV'
    k_transport_carotid_artery <- 0.97; label("Carotid artery-mediated viral transport rate (1/day)") # Table 2 'CAA'
    k_transport_jugular_vein <- 2.32; label("Jugular vein-mediated viral transport rate (1/day)") # Table 2 'JV'

    # ---- Innate immunity: interferon (Table 1 hamster + Table 2) ----
    kprod_ifn_infected <- 3.67; label("IFN production rate from infected cells, mRNA.mL per gamma-actin per cell per day (not stated)") # Table 2 'PIFN'
    slope_inhibition_ifn <- 2.59; label("IFN efficacy in suppressing viral production, gamma-actin per mRNA (not stated)") # Table 2 'epsilon'
    kprod_ifn_baseline <- fixed(38.8); label("Baseline IFN production rate, mRNA per gamma-actin per day (not stated)") # Table 1 hamster 'GIFN'
    kdeg_ifn <- fixed(24); label("Degradation rate of IFN (1/day)") # Table 1 hamster 'DIFN'

    # ---- Hepatobiliary excretion (Table 1 hamster) ----
    Eexcr <- fixed(2.68); label("Hepatobiliary excretion rate from MPS (1/day)") # Table 1 hamster 'E'

    # ---- Initial target-cell concentrations (Table 1 hamster; log10 values) ----
    rbase_susceptible_cell_urt <- fixed(10^6.9); label("Initial target cells in URT (cells/mL)") # Table 1 hamster 'yU0'
    rbase_susceptible_cell_lrt <- fixed(10^6.9); label("Initial target cells in LRT (cells/mL)") # Table 1 hamster 'yL0'
    rbase_susceptible_cell_gi <- fixed(10^7.4); label("Initial target cells in GI (cells/mL)") # Table 1 hamster 'yG0'
    rbase_susceptible_cell_mps <- fixed(10^6.8); label("Initial target cells in MPS (cells/mL)") # Table 1 hamster 'yM0'
    rbase_susceptible_cell_heart <- fixed(10^6.5); label("Initial target cells in heart (cells/mL)") # Table 1 hamster 'yH0'
    rbase_susceptible_cell_kidney <- fixed(10^7.1); label("Initial target cells in kidneys (cells/mL)") # Table 1 hamster 'yK0'
    rbase_susceptible_cell_brain <- fixed(10^5.9); label("Initial target cells in brain (cells/mL)") # Table 1 hamster 'yB0'

    # ---- Initial viral load (Table 1 hamster; log10 value) ----
    v_upper0 <- fixed(10^5.7); label("Initial concentration of viral load in URT (virion/mL)") # Table 1 hamster 'vU0'
  })

  model({
    # Shared IFN suppression of viral production (eqs 3,6,10,13,16,19,22):
    # virus production is Pv * infected cells / (1 + epsIFN * IFN). The
    # reduced model has no antibody neutralization and no CD8-mediated
    # infected-cell death (those terms appear only in the full model).
    supp <- 1 + slope_inhibition_ifn * IFN

    # ---- Upper respiratory tract (URT), eqs 1-3 ----
    d/dt(yUH) <- -kinfect * yUH * v_upper
    d/dt(yUI) <- kinfect * yUH * v_upper - kdeath_infected * yUI
    d/dt(v_upper) <- prod_virus * yUI / supp - k_transport_urt_lrt * v_upper - k_transport_urt_gi * v_upper

    # ---- Lower respiratory tract (LRT), eqs 4-6 ----
    d/dt(yLH) <- -kinfect * yLH * vL
    d/dt(yLI) <- kinfect * yLH * vL - kdeath_infected * yLI
    d/dt(vL) <- prod_virus * yLI / supp + k_transport_urt_lrt * v_upper - k_absorption_lrt_plasma * vL - kel_virus_macrophage_lrt * vL

    # ---- Interferon (innate immunity), eq 7 ----
    d/dt(IFN) <- kprod_ifn_baseline + kprod_ifn_infected * (yUI + yLI) - kdeg_ifn * IFN

    # ---- Gastrointestinal tract (GI), eqs 8-10 ----
    d/dt(yGH) <- -kinfect * yGH * vG
    d/dt(yGI) <- kinfect * yGH * vG - kdeath_infected * yGI
    d/dt(vG) <- prod_virus * yGI / supp + k_transport_urt_gi * v_upper - k_absorption_gi_mps * vG

    # ---- Mononuclear phagocytic system (MPS = liver + spleen), eqs 11-13 ----
    d/dt(yMH) <- -kinfect * yMH * vM
    d/dt(yMI) <- kinfect * yMH * vM - kdeath_infected * yMI
    d/dt(vM) <- prod_virus * yMI / supp + k_absorption_gi_mps * vG + k_transport_hepatic_artery * vP - k_transport_hepatic_vein * vM - Eexcr * vM - kel_virus_macrophage_mps * vM

    # ---- Heart, eqs 14-16 ----
    d/dt(yHH) <- -kinfect * yHH * vH
    d/dt(yHI) <- kinfect * yHH * vH - kdeath_infected * yHI
    d/dt(vH) <- prod_virus * yHI / supp + k_transport_coronary_artery * vP - k_transport_coronary_vein * vH

    # ---- Kidneys, eqs 17-19 ----
    d/dt(yKH) <- -kinfect * yKH * vK
    d/dt(yKI) <- kinfect * yKH * vK - kdeath_infected * yKI
    d/dt(vK) <- prod_virus * yKI / supp + k_transport_renal_artery * vP - k_transport_renal_vein * vK

    # ---- Brain, eqs 20-22 ----
    d/dt(yBH) <- -kinfect * yBH * vB
    d/dt(yBI) <- kinfect * yBH * vB - kdeath_infected * yBI
    d/dt(vB) <- prod_virus * yBI / supp + k_transport_carotid_artery * vP - k_transport_jugular_vein * vB

    # ---- Plasma free virus, eq 23 ----
    d/dt(vP) <- k_absorption_lrt_plasma * vL + k_transport_hepatic_vein * vM + k_transport_renal_vein * vK + k_transport_coronary_vein * vH + k_transport_jugular_vein * vB -
      k_transport_hepatic_artery * vP - k_transport_renal_artery * vP - k_transport_coronary_artery * vP - k_transport_carotid_artery * vP

    # ---- Initial conditions (Table 1 hamster target cells and URT viral
    # load; IFN at pre-infection baseline GIFN/DIFN). Infected cells and
    # downstream virus start at zero. ----
    yUH(0) <- rbase_susceptible_cell_urt
    yLH(0) <- rbase_susceptible_cell_lrt
    yGH(0) <- rbase_susceptible_cell_gi
    yMH(0) <- rbase_susceptible_cell_mps
    yHH(0) <- rbase_susceptible_cell_heart
    yKH(0) <- rbase_susceptible_cell_kidney
    yBH(0) <- rbase_susceptible_cell_brain
    v_upper(0) <- v_upper0
    IFN(0) <- kprod_ifn_baseline / kdeg_ifn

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
  })
}
