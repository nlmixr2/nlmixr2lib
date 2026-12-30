Fors_2020_rifampicin_isoniazid_pyrazinamide_ethambutol_qsp <- function() {
  description <- paste(
    "QSP. Multi-drug quantitative systems pharmacology model of active",
    "pulmonary tuberculosis (TBsim; Fors 2020) coupling four first-line",
    "antituberculosis drugs -- rifampicin (RIF), isoniazid (INH),",
    "pyrazinamide (PZA), and ethambutol (EMB) -- to lung and lymph-node",
    "cell-mediated immunity (Marino & Kirschner 2004), granuloma formation,",
    "and wild-type plus four mono-resistant Mycobacterium tuberculosis",
    "subpopulations across four infection compartments (extracellular lung,",
    "intracellular lung macrophages, extracellular granuloma, and",
    "intracellular granuloma macrophages). 58 ODE states: 8 one-compartment",
    "oral PK states (4 drugs x depot and central), 12 asymmetric effect",
    "compartments for macrophage and granuloma penetration, 18 immune",
    "states (macrophages, cytokines, T cells, dendritic cells), and 20",
    "bacterial states (5 strains x 4 compartments). Includes rifampicin",
    "linear clearance auto-induction over 17 days, NAT2 rapid-acetylator",
    "clearance scaling on isoniazid (NAT2_RAPID), time-dependent bacterial",
    "kill phases (days 0-2, 3-14, 15+), and log-normal PK and EC50",
    "between-subject variability from Table 2 and the published TBsim",
    "configuration files. No residual-error model (virtual-cohort QSP",
    "simulation platform).",
    sep = " "
  )
  reference <- paste(
    "Fors J, Strydom N, Fox WS, Keizer RJ, Savic RM. Mathematical model and",
    "tool to explore shorter multi-drug therapy options for active pulmonary",
    "tuberculosis. PLoS Comput Biol. 2020;16(8):e1008107.",
    "doi:10.1371/journal.pcbi.1008107. PMID: 32810158. PMCID: PMC7480878.",
    "PK/PD/resistance parameters from Tables 2-8 and Supporting Text 3;",
    "immune ODEs from Supporting Text 1 (Eqs A1-A17, Tables T1-T2,",
    "extending Marino S, Kirschner DE. J Theor Biol. 2004;227:463-486);",
    "implementation details and full immune parameter values verified",
    "against the authors' published C++ TBsim code",
    "(https://github.com/saviclab/TBsim).",
    sep = " "
  )
  vignette <- "Fors_2020_rifampicin_isoniazid_pyrazinamide_ethambutol_qsp"

  paper_specific_parameters <- c(
    "ke_mult_rif",
    "t_ind_rif",
    "m_io_rif",
    "m_gran_rif",
    "t_gran_in_rif",
    "t_gran_out_rif",
    "decay_in_rif",
    "m_io_inh",
    "m_gran_inh",
    "t_gran_in_inh",
    "t_gran_out_inh",
    "decay_in_inh",
    "m_io_pza",
    "m_gran_pza",
    "t_gran_in_pza",
    "t_gran_out_pza",
    "decay_in_pza",
    "m_io_emb",
    "m_gran_emb",
    "t_gran_in_emb",
    "t_gran_out_emb",
    "decay_in_emb",
    "lec50k_rif",
    "hillk_rif",
    "lec50g_rif",
    "hillg_rif",
    "kille1_rif",
    "kille2_rif",
    "kille3_rif",
    "killi1_rif",
    "killi2_rif",
    "killi3_rif",
    "mut_rif",
    "lec50k_inh",
    "hillk_inh",
    "lec50g_inh",
    "hillg_inh",
    "kille1_inh",
    "kille2_inh",
    "kille3_inh",
    "killi1_inh",
    "killi2_inh",
    "killi3_inh",
    "mut_inh",
    "lec50k_pza",
    "hillk_pza",
    "lec50g_pza",
    "hillg_pza",
    "kille1_pza",
    "kille2_pza",
    "kille3_pza",
    "killi1_pza",
    "killi2_pza",
    "killi3_pza",
    "mut_pza",
    "lec50k_emb",
    "hillk_emb",
    "lec50g_emb",
    "hillg_emb",
    "kille1_emb",
    "kille2_emb",
    "kille3_emb",
    "killi1_emb",
    "killi2_emb",
    "killi3_emb",
    "mut_emb",
    "t_tx_start",
    "immune_status",
    "gran_growth",
    "gran_kill",
    "k_gran_form",
    "gran_infec_rate",
    "k_gran_break",
    "inf_init",
    "res_ratio",
    "res_fitness",
    "ksyn_mr",
    "w_mac",
    "k_ma_mr",
    "ec50_il10_ma_mr",
    "ec50_b_ex_mr_mi",
    "k_mr_ma",
    "scale_il4_mr_ma_inhibition",
    "ec50_ifng_mr_ma",
    "ec50_bact_mr_ma",
    "mu_r",
    "mu_a",
    "k_burst_mi",
    "ec50_lysis_t1_mi",
    "mu_i",
    "ksyn_ma_il12_lung",
    "ksyn_mr_il12_lung",
    "mu_il12l",
    "sg",
    "ec50_bact_ifng",
    "ec50_il12_lung_ifng",
    "ksyn_t1_ifng",
    "ec50_ma_t1_ifng",
    "mu_ifn",
    "ksyn_ma_il10",
    "ic50_il10_ma_il10",
    "scale_ifng_ma_il10_inhibition",
    "ksyn_t1_il10",
    "ksyn_t2_il10",
    "ksyn_tp_il10",
    "ksyn_mi_il10",
    "mu_il10",
    "mu_il4",
    "ec50_ma_tp_ln_tp",
    "k_proliferation_tp",
    "ec50_proliferation_tp_ma",
    "mu_tp",
    "k_tp_t1",
    "scale_il4_th1_inhibition",
    "scale_il10_th1_inhibition",
    "ec50_il12_ln_tp_t1",
    "k_tp_t2",
    "scale_ifng_th2_inhibition",
    "ec50_il4_tp_t2",
    "mu_t1",
    "mu_t2",
    "kgrow_b_ex",
    "kgrow_b_in",
    "n_cap",
    "ni_cap",
    "be_max",
    "ksyn_mdc_il12_ln",
    "mu_il12ln",
    "sT",
    "k_recruitment_mdc_t_ln",
    "mu_tln",
    "k_priming_mdc_t_ln",
    "k_proliferation_tp_ln",
    "rho_ln",
    "theta_ln",
    "scale_dc",
    "mu_mdc",
    "kkill_b_ex_idc",
    "sIDC",
    "k_recruitment_idc",
    "ec50_recruitment_idc",
    "k_idc_mdc",
    "ec50_b_ex_idc_mdc",
    "mu_idc",
    "mr_init",
    "tln_init",
    "idc_init",
    "k_recruitment_mr",
    "k_mr_mi",
    "k_lysis_t1_mi",
    "k_naive_t_lymph_node_out"
  )

  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "mg/L"
  )

  dosing <- c("depot_rif", "depot_inh", "depot_pza", "depot_emb")

  covariateData <- list(
    NAT2_RAPID = list(
      description = paste(
        "NAT2 rapid (fast) acetylator indicator for isoniazid elimination:",
        "1 = fast acetylator (ke multiplied by 2.50), 0 = slow acetylator",
        "(baseline ke = 0.22 1/h).",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (slow acetylator)",
      notes = paste(
        "Time-fixed per subject. Paper Methods ('Isoniazid') notes 48% fast",
        "acetylators in the base population; TBsim TBinit.txt sets",
        "shareLowAcetylators = 0.50 (50% slow, 50% fast).",
        sep = " "
      ),
      source_name = "fast vs. slow acetylator (shareLowAcetylators)"
    )
  )

  # 50 paper-mechanistic QSP states (12 drug effect compartments, 18 immune
  # cell/cytokine states, and 20 bacterial compartment-by-strain states).
  # The 8 oral PK states (depot_*, central_*) use canonical names with
  # registered drug suffixes (rif, inh, pza, emb).
  paper_specific_compartments <- c(
    "ce_in_rif",
    "ce_gex_rif",
    "ce_gin_rif",
    "ce_in_inh",
    "ce_gex_inh",
    "ce_gin_inh",
    "ce_in_pza",
    "ce_gex_pza",
    "ce_gin_pza",
    "ce_in_emb",
    "ce_gex_emb",
    "ce_gin_emb",
    "ma_lung",
    "mr_lung",
    "mi_lung",
    "ma_gran",
    "mr_gran",
    "mi_gran",
    "il10",
    "il12_lung",
    "il4",
    "ifng",
    "tp",
    "t1",
    "t2",
    "il12_ln",
    "t_ln",
    "mdc",
    "idc",
    "tp_ln",
    "b_ex_wt",
    "b_ex_rif",
    "b_ex_inh",
    "b_ex_pza",
    "b_ex_emb",
    "b_in_wt",
    "b_in_rif",
    "b_in_inh",
    "b_in_pza",
    "b_in_emb",
    "b_gex_wt",
    "b_gex_rif",
    "b_gex_inh",
    "b_gex_pza",
    "b_gex_emb",
    "b_gin_wt",
    "b_gin_rif",
    "b_gin_inh",
    "b_gin_pza",
    "b_gin_emb"
  )

  compartmentData <- list(
    # Oral PK states (mg)
    depot_rif = list(analyte = "rifampicin", units = "mg", specimen = "administration site", verified = TRUE),
    central_rif = list(analyte = "rifampicin", units = "mg", specimen = "plasma", verified = TRUE),
    depot_inh = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    central_inh = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    depot_pza = list(analyte = "pyrazinamide", units = "mg", specimen = "administration site", verified = TRUE),
    central_pza = list(analyte = "pyrazinamide", units = "mg", specimen = "plasma", verified = TRUE),
    depot_emb = list(analyte = "ethambutol", units = "mg", specimen = "administration site", verified = TRUE),
    central_emb = list(analyte = "ethambutol", units = "mg", specimen = "plasma", verified = TRUE),
    # Effect compartment concentrations (mg/L)
    ce_in_rif = list(
      analyte = "rifampicin (intracellular lung macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gex_rif = list(
      analyte = "rifampicin (extracellular granuloma)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gin_rif = list(
      analyte = "rifampicin (intracellular granuloma macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_in_inh = list(
      analyte = "isoniazid (intracellular lung macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gex_inh = list(
      analyte = "isoniazid (extracellular granuloma)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gin_inh = list(
      analyte = "isoniazid (intracellular granuloma macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_in_pza = list(
      analyte = "pyrazinamide (intracellular lung macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gex_pza = list(
      analyte = "pyrazinamide (extracellular granuloma)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gin_pza = list(
      analyte = "pyrazinamide (intracellular granuloma macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_in_emb = list(
      analyte = "ethambutol (intracellular lung macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gex_emb = list(
      analyte = "ethambutol (extracellular granuloma)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    ce_gin_emb = list(
      analyte = "ethambutol (intracellular granuloma macrophage)",
      units = "mg/L",
      specimen = "tissue",
      verified = TRUE
    ),
    # Immune cells and cytokines (Supporting Text 1, Marino & Kirschner 2004)
    ma_lung = list(
      analyte = "activated macrophages (extra-granuloma lung)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mr_lung = list(
      analyte = "resting macrophages (extra-granuloma lung)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mi_lung = list(
      analyte = "infected macrophages (extra-granuloma lung)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ma_gran = list(
      analyte = "activated macrophages (granuloma)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mr_gran = list(
      analyte = "resting macrophages (granuloma)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    mi_gran = list(
      analyte = "infected macrophages (granuloma)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    il10 = list(analyte = "interleukin-10 (lung)", units = "pg/mL", specimen = "tissue", verified = TRUE),
    il12_lung = list(analyte = "interleukin-12 (lung)", units = "pg/mL", specimen = "tissue", verified = TRUE),
    il4 = list(analyte = "interleukin-4 (lung)", units = "pg/mL", specimen = "tissue", verified = TRUE),
    ifng = list(analyte = "interferon-gamma (lung)", units = "pg/mL", specimen = "tissue", verified = TRUE),
    tp = list(analyte = "precursor Th0 T cells (lung)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    t1 = list(analyte = "Th1 T cells (lung)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    t2 = list(analyte = "Th2 T cells (lung)", units = "cells/mL", specimen = "tissue", verified = TRUE),
    il12_ln = list(
      analyte = "interleukin-12 (draining lymph node)",
      units = "pg/mL",
      specimen = "lymph",
      verified = TRUE
    ),
    t_ln = list(
      analyte = "naive T cells (draining lymph node)",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    mdc = list(
      analyte = "mature dendritic cells (lung/draining lymph node)",
      units = "cells/cm^3",
      specimen = "tissue",
      verified = TRUE
    ),
    idc = list(analyte = "immature dendritic cells (lung)", units = "cells/cm^3", specimen = "tissue", verified = TRUE),
    tp_ln = list(
      analyte = "precursor Th0 T cells (draining lymph node)",
      units = "cells/cm^3",
      specimen = "lymph",
      verified = TRUE
    ),
    # Bacteria in Compartment I (extracellular lung, CFU/mL)
    b_ex_wt = list(
      analyte = "wild-type M. tuberculosis (extracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_ex_rif = list(
      analyte = "rifampicin-resistant M. tuberculosis (extracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_ex_inh = list(
      analyte = "isoniazid-resistant M. tuberculosis (extracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_ex_pza = list(
      analyte = "pyrazinamide-resistant M. tuberculosis (extracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_ex_emb = list(
      analyte = "ethambutol-resistant M. tuberculosis (extracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    # Bacteria in Compartment II (intracellular lung macrophages, CFU/mL)
    b_in_wt = list(
      analyte = "wild-type M. tuberculosis (intracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_in_rif = list(
      analyte = "rifampicin-resistant M. tuberculosis (intracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_in_inh = list(
      analyte = "isoniazid-resistant M. tuberculosis (intracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_in_pza = list(
      analyte = "pyrazinamide-resistant M. tuberculosis (intracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_in_emb = list(
      analyte = "ethambutol-resistant M. tuberculosis (intracellular lung)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    # Bacteria in Compartment III (extracellular granuloma, CFU/mL)
    b_gex_wt = list(
      analyte = "wild-type M. tuberculosis (extracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gex_rif = list(
      analyte = "rifampicin-resistant M. tuberculosis (extracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gex_inh = list(
      analyte = "isoniazid-resistant M. tuberculosis (extracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gex_pza = list(
      analyte = "pyrazinamide-resistant M. tuberculosis (extracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gex_emb = list(
      analyte = "ethambutol-resistant M. tuberculosis (extracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    # Bacteria in Compartment IV (intracellular granuloma macrophages, CFU/mL)
    b_gin_wt = list(
      analyte = "wild-type M. tuberculosis (intracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gin_rif = list(
      analyte = "rifampicin-resistant M. tuberculosis (intracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gin_inh = list(
      analyte = "isoniazid-resistant M. tuberculosis (intracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gin_pza = list(
      analyte = "pyrazinamide-resistant M. tuberculosis (intracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    b_gin_emb = list(
      analyte = "ethambutol-resistant M. tuberculosis (intracellular granuloma)",
      units = "CFU/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (in silico virtual cohort)",
    n_subjects = 5000L,
    n_studies = 14L,
    weight_typical = "60 kg (literature PK parameters scaled to 60-65 kg adult TB patients; Supporting Text 3)",
    disease_state = "Active drug-susceptible pulmonary tuberculosis",
    dose_range = paste(
      "Standard 2HRZE/4HR regimen: daily rifampicin 600 mg and isoniazid",
      "300 mg for 6 months (182 days) with pyrazinamide 1500 mg and",
      "ethambutol 1200 mg for the first 2 months (56 days), initiated at",
      "day 180 post-infection. Alternative regimens explored in the paper",
      "include high-dose rifampicin (1200 mg), 4-month duration, intermittent",
      "dosing (2-3x/week), incomplete adherence, and reduced immunity.",
      sep = " "
    ),
    notes = paste(
      "Parameters were compiled from published clinical popPK studies,",
      "in-vitro hollow-fiber / macrophage PK/PD experiments (Supporting",
      "Text 3), and the Marino & Kirschner (2004) TB immunity model",
      "(Supporting Text 1), then validated against summary relapse rates from",
      "published TB clinical trials (Supporting Text 2, Table 9; Fig 5).",
      "Simulated cohorts in the paper use 5000 virtual patients.",
      sep = " "
    )
  )

  ini({
    # =========================================================================
    # 1. Drug PK parameters (Table 2, Table 3, Table 5, Supporting Text 3,
    #    and TBsim config files RIF.txt, INH.txt, PZA.txt, EMB.txt)
    #    PK rates are stored in published 1/h units and converted to 1/day (*24)
    #    inside model() to match the day-scale immune/bacterial ODE system.
    # =========================================================================

    # --- Rifampicin (RIF) ---
    lka_rif <- fixed(log(1.81)); label("Rifampicin oral absorption rate constant (1/h)") # Table 2 & RIF.txt 'KaMean' = 1.81 /h
    lkel_rif <- fixed(log(0.18)); label("Rifampicin baseline plasma elimination rate constant (1/h)") # Table 2 & RIF.txt 'KeMean' = 0.18 /h (pre-induction)
    lvc_rif <- fixed(log(49.6)); label("Rifampicin apparent central volume of distribution V/F (L)") # Table 2 & RIF.txt 'V1Mean' = 49.6 L
    ke_mult_rif <- fixed(2.02); label("Rifampicin steady-state auto-induction elimination multiplier (unitless)") # Table 2 & RIF.txt 'KeMult' = 2.02
    t_ind_rif <- fixed(17.0); label("Rifampicin auto-induction linear ramp duration (day)") # Table 2 & RIF.txt 'KeTime' = 17 days
    m_io_rif <- fixed(3.7); label("Rifampicin intracellular-to-extracellular macrophage ratio (unitless)") # Table 3 & RIF.txt 'IOfactor' = 3.7
    m_gran_rif <- fixed(0.11); label("Rifampicin granuloma-to-plasma penetration ratio (unitless)") # Supporting Text 3 & RIF.txt 'GRfactor'/'multiplier' = 0.11 (Table 3 prints 0.15)
    t_gran_in_rif <- fixed(5.0); label("Rifampicin granuloma influx half-time Tin1/2 (h)") # Table 5 & RIF.txt 'rise50' = 5 h
    t_gran_out_rif <- fixed(5.0); label("Rifampicin granuloma efflux half-time Tout1/2 (h)") # Table 5 & RIF.txt 'fall50' = 5 h
    decay_in_rif <- fixed(0.3); label("Rifampicin intracellular macrophage hourly decay factor (unitless)") # Table 5 & RIF.txt 'decayFactor' = 0.3

    # --- Isoniazid (INH) ---
    lka_inh <- fixed(log(2.21)); label("Isoniazid oral absorption rate constant (1/h)") # Table 2 & INH.txt 'KaMean' = 2.21 /h
    lkel_inh <- fixed(log(0.22)); label("Isoniazid slow-acetylator plasma elimination rate constant (1/h)") # Table 2 & INH.txt 'KeMean' = 0.22 /h
    lvc_inh <- fixed(log(75.0)); label("Isoniazid apparent central volume of distribution V/F (L)") # Table 2 & INH.txt 'V1Mean' = 75.0 L
    cov_nat2_rapid_kel_inh <- fixed(2.50); label("Isoniazid rapid-to-slow acetylator elimination rate multiplier (unitless)") # Table 2 & INH.txt 'highAcetFactor' = 2.50
    m_io_inh <- fixed(0.95); label("Isoniazid intracellular-to-extracellular macrophage ratio (unitless)") # Table 3 & INH.txt 'IOfactor' = 0.95
    m_gran_inh <- fixed(0.28); label("Isoniazid granuloma-to-plasma penetration ratio (unitless)") # Table 3 & INH.txt 'GRfactor'/'multiplier' = 0.28
    t_gran_in_inh <- fixed(0.1); label("Isoniazid granuloma influx half-time Tin1/2 (h)") # Table 5 & INH.txt 'rise50' = 0.1 h
    t_gran_out_inh <- fixed(1.1); label("Isoniazid granuloma efflux half-time Tout1/2 (h)") # Table 5 & INH.txt 'fall50' = 1.1 h
    decay_in_inh <- fixed(0.9); label("Isoniazid intracellular macrophage hourly decay factor (unitless)") # Table 5 & INH.txt 'decayFactor' = 0.9

    # --- Pyrazinamide (PZA) ---
    lka_pza <- fixed(log(3.42)); label("Pyrazinamide oral absorption rate constant (1/h)") # Table 2 & PZA.txt 'KaMean' = 3.42 /h
    lkel_pza <- fixed(log(0.104)); label("Pyrazinamide plasma elimination rate constant (1/h)") # Table 2 & PZA.txt 'KeMean' = 0.104 /h
    lvc_pza <- fixed(log(39.4)); label("Pyrazinamide apparent central volume of distribution V/F (L)") # Table 2 & PZA.txt 'V1Mean' = 39.4 L
    m_io_pza <- fixed(0.83); label("Pyrazinamide intracellular-to-extracellular macrophage ratio (unitless)") # Table 3 & PZA.txt 'IOfactor' = 0.83
    m_gran_pza <- fixed(1.25); label("Pyrazinamide granuloma-to-plasma penetration ratio (unitless)") # Table 3 & PZA.txt 'GRfactor'/'multiplier' = 1.25
    t_gran_in_pza <- fixed(0.1); label("Pyrazinamide granuloma influx half-time Tin1/2 (h)") # Table 5 & PZA.txt 'rise50' = 0.1 h
    t_gran_out_pza <- fixed(1.1); label("Pyrazinamide granuloma efflux half-time Tout1/2 (h)") # Table 5 & PZA.txt 'fall50' = 1.1 h
    decay_in_pza <- fixed(0.9); label("Pyrazinamide intracellular macrophage hourly decay factor (unitless)") # Table 5 & PZA.txt 'decayFactor' = 0.9

    # --- Ethambutol (EMB) ---
    lka_emb <- fixed(log(0.57)); label("Ethambutol oral absorption rate constant (1/h)") # Table 2 & EMB.txt 'KaMean' = 0.57 /h
    lkel_emb <- fixed(log(0.129)); label("Ethambutol plasma elimination rate constant (1/h)") # Table 2 & EMB.txt 'KeMean' = 0.129 /h
    lvc_emb <- fixed(log(230.0)); label("Ethambutol apparent central volume of distribution V/F (L)") # Table 2 & EMB.txt 'V1Mean' = 230 L
    m_io_emb <- fixed(1.5); label("Ethambutol intracellular-to-extracellular macrophage ratio (unitless)") # Table 3 & EMB.txt 'IOfactor' = 1.5
    m_gran_emb <- fixed(0.45); label("Ethambutol granuloma-to-plasma penetration ratio (unitless)") # Table 3 & EMB.txt 'GRfactor'/'multiplier' = 0.45
    t_gran_in_emb <- fixed(0.1); label("Ethambutol granuloma influx half-time Tin1/2 (h)") # Table 5 & EMB.txt 'rise50' = 0.1 h
    t_gran_out_emb <- fixed(1.1); label("Ethambutol granuloma efflux half-time Tout1/2 (h)") # Table 5 & EMB.txt 'fall50' = 1.1 h
    decay_in_emb <- fixed(0.9); label("Ethambutol intracellular macrophage hourly decay factor (unitless)") # Table 5 & EMB.txt 'decayFactor' = 0.9

    # =========================================================================
    # 2. Drug PD and resistance parameters (Tables 4, 6, 7 & *.txt)
    #    Note: In TBsim dxTB.cpp/SOLUTIONclass.cpp, bacterial ODEs integrate on
    #    a day time-step (dt = 1/24 day) with kill rates applied directly in
    #    1/day (Table 6 prints h^-1; see vignette Assumptions and deviations).
    # =========================================================================

    # --- Rifampicin PD ---
    lec50k_rif <- fixed(log(5.0)); label("Rifampicin bactericidal EC50 (mg/L)") # Table 4 & RIF.txt 'EC50k' = 5.0 mg/L
    hillk_rif <- fixed(0.79); label("Rifampicin bactericidal Hill coefficient (unitless)") # Table 4 & RIF.txt 'ak' = 0.79
    lec50g_rif <- fixed(log(1.5)); label("Rifampicin bacteriostatic EC50 (mg/L)") # Table 4 & RIF.txt 'EC50g' = 1.5 mg/L
    hillg_rif <- fixed(0.36); label("Rifampicin bacteriostatic Hill coefficient (unitless)") # Table 4 & RIF.txt 'ag' = 0.36
    kille1_rif <- fixed(0.5); label("Rifampicin extracellular max kill rate, days 0-2 (1/day)") # Table 6 & RIF.txt 'kill_e1' = 0.5
    kille2_rif <- fixed(0.4); label("Rifampicin extracellular max kill rate, days 3-14 (1/day)") # Table 6 & RIF.txt 'kill_e2' = 0.4
    kille3_rif <- fixed(0.4); label("Rifampicin extracellular max kill rate, days 15+ (1/day)") # Table 6 & RIF.txt 'kill_e3' = 0.4
    killi1_rif <- fixed(0.5); label("Rifampicin intracellular max kill rate, days 0-2 (1/day)") # Table 6 & RIF.txt 'kill_i1' = 0.5
    killi2_rif <- fixed(0.4); label("Rifampicin intracellular max kill rate, days 3-14 (1/day)") # Table 6 & RIF.txt 'kill_i2' = 0.4
    killi3_rif <- fixed(0.4); label("Rifampicin intracellular max kill rate, days 15+ (1/day)") # Table 6 & RIF.txt 'kill_i3' = 0.4
    mut_rif <- fixed(3.7e-10); label("Rifampicin mono-resistance mutation rate per wild-type growth (unitless)") # Table 7 (8.9e-9/24) & RIF.txt 'mutationRate' = 3.7e-10

    # --- Isoniazid PD ---
    lec50k_inh <- fixed(log(0.4)); label("Isoniazid bactericidal EC50 (mg/L)") # Table 4 & INH.txt 'EC50k' = 0.4 mg/L
    hillk_inh <- fixed(1.05); label("Isoniazid bactericidal Hill coefficient (unitless)") # Table 4 & INH.txt 'ak' = 1.05
    lec50g_inh <- fixed(log(0.1)); label("Isoniazid bacteriostatic EC50 (mg/L)") # Table 4 & INH.txt 'EC50g' = 0.1 mg/L
    hillg_inh <- fixed(1.05); label("Isoniazid bacteriostatic Hill coefficient (unitless)") # Table 4 & INH.txt 'ag' = 1.05
    kille1_inh <- fixed(0.4); label("Isoniazid extracellular max kill rate, days 0-2 (1/day)") # Table 6 & INH.txt 'kill_e1' = 0.4
    kille2_inh <- fixed(0.2); label("Isoniazid extracellular max kill rate, days 3-14 (1/day)") # Table 6 & INH.txt 'kill_e2' = 0.2
    kille3_inh <- fixed(0.1); label("Isoniazid extracellular max kill rate, days 15+ (1/day)") # Table 6 & INH.txt 'kill_e3' = 0.1
    killi1_inh <- fixed(0.05); label("Isoniazid intracellular max kill rate, days 0-2 (1/day)") # Table 6 & INH.txt 'kill_i1' = 0.05
    killi2_inh <- fixed(0.02); label("Isoniazid intracellular max kill rate, days 3-14 (1/day)") # Table 6 & INH.txt 'kill_i2' = 0.02
    killi3_inh <- fixed(0.01); label("Isoniazid intracellular max kill rate, days 15+ (1/day)") # Table 6 & INH.txt 'kill_i3' = 0.01
    mut_inh <- fixed(9.2e-10); label("Isoniazid mono-resistance mutation rate per wild-type growth (unitless)") # Table 7 (2.2e-8/24) & INH.txt 'mutationRate' = 9.2e-10

    # --- Pyrazinamide PD ---
    lec50k_pza <- fixed(log(100.0)); label("Pyrazinamide bactericidal EC50 (mg/L)") # Table 4 & PZA.txt 'EC50k' = 100.0 mg/L
    hillk_pza <- fixed(1.21); label("Pyrazinamide bactericidal Hill coefficient (unitless)") # Table 4 & PZA.txt 'ak' = 1.21
    lec50g_pza <- fixed(log(50.0)); label("Pyrazinamide bacteriostatic EC50 (mg/L)") # Table 4 & PZA.txt 'EC50g' = 50.0 mg/L
    hillg_pza <- fixed(1.21); label("Pyrazinamide bacteriostatic Hill coefficient (unitless)") # Table 4 & PZA.txt 'ag' = 1.21
    kille1_pza <- fixed(0.0); label("Pyrazinamide extracellular max kill rate, days 0-2 (1/day)") # Table 6 & PZA.txt 'kill_e1' = 0.0
    kille2_pza <- fixed(0.02); label("Pyrazinamide extracellular max kill rate, days 3-14 (1/day)") # Table 6 & PZA.txt 'kill_e2' = 0.02
    kille3_pza <- fixed(0.02); label("Pyrazinamide extracellular max kill rate, days 15+ (1/day)") # Table 6 & PZA.txt 'kill_e3' = 0.02
    killi1_pza <- fixed(0.0); label("Pyrazinamide intracellular max kill rate, days 0-2 (1/day)") # Table 6 & PZA.txt 'kill_i1' = 0.0
    killi2_pza <- fixed(0.04); label("Pyrazinamide intracellular max kill rate, days 3-14 (1/day)") # Table 6 & PZA.txt 'kill_i2' = 0.04
    killi3_pza <- fixed(0.04); label("Pyrazinamide intracellular max kill rate, days 15+ (1/day)") # Table 6 & PZA.txt 'kill_i3' = 0.04
    mut_pza <- fixed(4.6e-7); label("Pyrazinamide mono-resistance mutation rate per wild-type growth (unitless)") # Table 7 (1.1e-5/24) & PZA.txt 'mutationRate' = 4.6e-7

    # --- Ethambutol PD ---
    lec50k_emb <- fixed(log(4.0)); label("Ethambutol bactericidal EC50 (mg/L)") # Table 4 & EMB.txt 'EC50k' = 4.0 mg/L
    hillk_emb <- fixed(1.0); label("Ethambutol bactericidal Hill coefficient (unitless)") # Table 4 & EMB.txt 'ak' = 1.0
    lec50g_emb <- fixed(log(1.0)); label("Ethambutol bacteriostatic EC50 (mg/L)") # Table 4 & EMB.txt 'EC50g' = 1.0 mg/L
    hillg_emb <- fixed(1.0); label("Ethambutol bacteriostatic Hill coefficient (unitless)") # Table 4 & EMB.txt 'ag' = 1.0
    kille1_emb <- fixed(0.05); label("Ethambutol extracellular max kill rate, days 0-2 (1/day)") # Table 6 & EMB.txt 'kill_e1' = 0.05
    kille2_emb <- fixed(0.04); label("Ethambutol extracellular max kill rate, days 3-14 (1/day)") # Table 6 & EMB.txt 'kill_e2' = 0.04
    kille3_emb <- fixed(0.03); label("Ethambutol extracellular max kill rate, days 15+ (1/day)") # Table 6 & EMB.txt 'kill_e3' = 0.03
    killi1_emb <- fixed(0.05); label("Ethambutol intracellular max kill rate, days 0-2 (1/day)") # Table 6 & EMB.txt 'kill_i1' = 0.05
    killi2_emb <- fixed(0.04); label("Ethambutol intracellular max kill rate, days 3-14 (1/day)") # Table 6 & EMB.txt 'kill_i2' = 0.04
    killi3_emb <- fixed(0.03); label("Ethambutol intracellular max kill rate, days 15+ (1/day)") # Table 6 & EMB.txt 'kill_i3' = 0.03
    mut_emb <- fixed(2.3e-7); label("Ethambutol mono-resistance mutation rate per wild-type growth (unitless)") # Table 7 (5.5e-6/24) & EMB.txt 'mutationRate' = 2.3e-7

    # =========================================================================
    # 3. Granuloma, infection initialization, and therapy settings (TBinit.txt)
    # =========================================================================
    t_tx_start <- fixed(180.0); label("Day post-infection when drug therapy starts (day)") # Fig 3, Fig 4, TBinit.txt 'therapyStart' = 180
    immune_status <- fixed(1.0); label("Fractional immune system strength multiplier (unitless)") # Fig 9 & TBinit.txt 'immuneMean' = 1.0 (0.25-1.0)
    gran_growth <- fixed(0.01); label("Granuloma bacterial growth rate attenuation factor (unitless)") # TBinit.txt 'granulomaGrowth' = 0.01
    gran_kill <- fixed(1.0); label("Granuloma drug bactericidal rate multiplier (unitless)") # TBinit.txt 'granulomaKill' = 1.0
    k_gran_form <- fixed(1e-4); label("Granuloma formation transfer coefficient per log CFU (1/day)") # TBinit.txt 'granulomaFormation' = 1e-4
    gran_infec_rate <- fixed(0.05); label("Granuloma macrophage infection rate multiplier (unitless)") # TBinit.txt 'granulomaInfectionRate' = 0.05
    k_gran_break <- fixed(0.0); label("Granuloma breakup transfer rate constant (1/day)") # TBinit.txt 'granulomaBreakup' = 0
    inf_init <- fixed(100.0); label("Initial extracellular bacterial inoculum (CFU/mL)") # Supporting Text 1 Table T2 & TBinit.txt 'infI' = 100
    res_ratio <- fixed(5.0e-10); label("Initial mono-resistant-to-wild-type bacterial fraction (unitless)") # TBinit.txt 'resistanceRatio' = 5.0e-10
    res_fitness <- fixed(0.8); label("Relative growth fitness of mono-resistant strains (unitless)") # TBinit.txt 'resistanceFitness' = 0.8

    # =========================================================================
    # 4. Immune system parameters (Supporting Text 1 Table T1, Marino &
    #    Kirschner 2004, and TBsim Immune.txt; disease = 5 active primary TB)
    # =========================================================================

    # --- Macrophages (Eqs A1-A3) ---
    ksyn_mr <- fixed(5000.0); label("Resting macrophage source rate in lung (cells/(mL*day))") # Immune.txt 'sM' = 5000
    k_recruitment_mr <- fixed(0.04); label("Macrophage recruitment rate by activated macrophages (1/day)") # Immune.txt 'a4' = 0.04
    w_mac <- fixed(0.14); label("Relative macrophage recruitment contribution of infected macrophages (unitless)") # Immune.txt 'w' = 0.14
    k_ma_mr <- fixed(0.36); label("Macrophage deactivation rate by IL-10 (1/day)") # Immune.txt 'k4' = 0.36
    ec50_il10_ma_mr <- fixed(100.0); label("IL-10 half-saturation constant for macrophage deactivation (pg/mL)") # Immune.txt 's8' = 100
    k_mr_mi <- fixed(0.4); label("Maximum resting macrophage infection rate (1/day)") # Immune.txt 'k2' = 0.4
    ec50_b_ex_mr_mi <- fixed(1.0e6); label("Extracellular bacteria half-saturation constant for macrophage infection (CFU/mL)") # Immune.txt 'c9' = 1e6
    k_mr_ma <- fixed(0.4); label("Maximum resting macrophage activation rate (1/day)") # Immune.txt 'k3' = 0.4
    scale_il4_mr_ma_inhibition <- fixed(2.333); label("IL-4 inhibition scaling factor on IFN-gamma macrophage activation (unitless)") # Immune.txt 'f3' = 2.333
    ec50_ifng_mr_ma <- fixed(150.0); label("IFN-gamma half-saturation constant for macrophage activation (pg/mL)") # Immune.txt 's3' = 150
    ec50_bact_mr_ma <- fixed(5.0e5); label("Total bacteria half-saturation constant for macrophage activation (CFU/mL)") # Immune.txt 'c8' = 5e5
    mu_r <- fixed(0.01); label("Resting macrophage natural death rate (1/day)") # Immune.txt 'mu_r' = 0.01
    mu_a <- fixed(0.01); label("Activated macrophage natural death rate (1/day)") # Immune.txt 'mu_a' = 0.01
    k_burst_mi <- fixed(0.1); label("Maximum bursting rate of infected macrophages (1/day)") # Immune.txt 'k17' = 0.1
    k_lysis_t1_mi <- fixed(1.6); label("Maximum Th1-mediated lysis rate of infected macrophages (1/day)") # Table T1 & Immune.txt 'k14' = 1.6 /day
    ec50_lysis_t1_mi <- fixed(0.15); label("Half-saturation T1-to-Mi ratio for infected macrophage lysis (unitless)") # Immune.txt 'c4' = 0.15
    mu_i <- fixed(0.01); label("Infected macrophage natural death rate (1/day)") # Immune.txt 'mu_i' = 0.01

    # --- Lung cytokines (Eqs A4-A7) ---
    ksyn_ma_il12_lung <- fixed(0.0008); label("Lung IL-12 production rate per activated macrophage (pg/(cell*day))") # Immune.txt 'a8' = 0.0008
    ksyn_mr_il12_lung <- fixed(2.75e-6); label("Lung IL-12 production rate per resting macrophage (pg/(cell*day))") # Immune.txt 'a23' = 2.75e-6
    mu_il12l <- fixed(1.188); label("Lung IL-12 degradation rate (1/day)") # Immune.txt 'mu_IL12L' = 1.188
    sg <- fixed(700.0); label("Maximum innate IFN-gamma production rate (pg/(mL*day))") # Immune.txt 'sg' = 700
    ec50_bact_ifng <- fixed(5.0e3); label("Total bacteria half-saturation constant for innate IFN-gamma production (CFU/mL)") # Immune.txt 'c10' = 5e3
    ec50_il12_lung_ifng <- fixed(50.0); label("Lung IL-12 half-saturation constant for innate IFN-gamma production (pg/mL)") # Immune.txt 's4' = 50
    ksyn_t1_ifng <- fixed(0.02); label("Th1 IFN-gamma production rate (pg/(cell*day))") # Immune.txt 'a5' = 0.02
    ec50_ma_t1_ifng <- fixed(1.0e5); label("Activated macrophage half-saturation constant for Th1 IFN-gamma production (cells/mL)") # Immune.txt 'c5' = 1e5
    mu_ifn <- fixed(3.0); label("IFN-gamma degradation rate (1/day)") # Immune.txt 'mu_IFN' = 3.0
    ksyn_ma_il10 <- fixed(6.0e-3); label("Activated macrophage IL-10 production rate (pg/(cell*day))") # Immune.txt 'a14' = 6e-3
    ic50_il10_ma_il10 <- fixed(51.0); label("IL-10 self-inhibition half-saturation constant (pg/mL)") # Immune.txt 's6' = 51
    scale_ifng_ma_il10_inhibition <- fixed(0.05); label("IFN-gamma inhibition scaling factor on macrophage IL-10 production (unitless)") # Immune.txt 'f6' = 0.05
    ksyn_t1_il10 <- fixed(5.0e-5); label("Th1 IL-10 production rate (pg/(cell*day))") # Immune.txt 'a16' = 5e-5
    ksyn_t2_il10 <- fixed(1.0e-4); label("Th2 IL-10 production rate (pg/(cell*day))") # Immune.txt 'a17' = 1e-4
    ksyn_tp_il10 <- fixed(1.0e-4); label("Precursor Th0 IL-10 production rate (pg/(cell*day))") # Immune.txt 'a18' = 1e-4
    ksyn_mi_il10 <- fixed(1.0e-4); label("Infected macrophage IL-10 production rate (pg/(cell*day))") # Immune.txt 'd7' = 1e-4
    mu_il10 <- fixed(3.6968); label("IL-10 degradation rate (1/day)") # Immune.txt 'mu_IL10' = 3.6968
    ksyn_tp_il4 <- fixed(0.0029); label("Precursor Th0 IL-4 production rate (pg/(cell*day))") # Immune.txt 'a11' = 0.0029
    ksyn_t2_il4 <- fixed(0.0218); label("Th2 IL-4 production rate (pg/(cell*day))") # Immune.txt 'a12' = 0.0218
    mu_il4 <- fixed(2.77); label("IL-4 degradation rate (1/day)") # Immune.txt 'mu_IL4' = 2.77

    # --- Lung T cells (Eqs A8-A10) ---
    ec50_ma_tp_ln_tp <- fixed(1.5e4); label("Activated macrophage half-saturation constant for lymph-node Tp migration (cells/mL)") # Immune.txt 'd6' = 1.5e4
    k_proliferation_tp <- fixed(0.4); label("Maximum lung precursor T-cell proliferation rate (1/day)") # Immune.txt 'a2' = 0.4
    ec50_proliferation_tp_ma <- fixed(1.0e5); label("Activated macrophage half-saturation constant for Tp proliferation (cells/mL)") # Immune.txt 'c15' = 1e5
    mu_tp <- fixed(0.3333); label("Lung precursor T-cell death rate (1/day)") # Immune.txt 'mu_Tp' = 0.3333
    k_tp_t1 <- fixed(1.0e-5); label("Th1 differentiation rate constant (mL/(pg*day))") # Table T1 & Immune.txt 'k6' = 1e-5 mL/pg/day
    scale_il4_th1_inhibition <- fixed(4.1); label("IL-4 inhibition scaling factor on Th1 differentiation (unitless)") # Immune.txt 'f1' = 4.1
    scale_il10_th1_inhibition <- fixed(4.8); label("IL-10 inhibition scaling factor on Th1 differentiation (unitless)") # Immune.txt 'f7' = 4.8
    ec50_il12_ln_tp_t1 <- fixed(30.0); label("Lymph-node IL-12 half-saturation constant for Th1 differentiation (pg/mL)") # Immune.txt 's1' = 30
    k_tp_t2 <- fixed(0.7); label("Th2 differentiation rate constant (1/day)") # Table T1 & Immune.txt 'k7' = 0.7 /day
    scale_ifng_th2_inhibition <- fixed(0.12); label("IFN-gamma inhibition scaling factor on Th2 differentiation (unitless)") # Immune.txt 'f2' = 0.12
    ec50_il4_tp_t2 <- fixed(2.0); label("IL-4 half-saturation constant for Th2 differentiation (pg/mL)") # Immune.txt 's2' = 2.0
    mu_t1 <- fixed(0.3333); label("Lung Th1 cell death rate (1/day)") # Immune.txt 'mu_T1' = 0.3333
    mu_t2 <- fixed(0.3333); label("Lung Th2 cell death rate (1/day)") # Immune.txt 'mu_T2' = 0.3333

    # --- Bacterial intrinsic growth and immune killing (Eqs A16-A17) ---
    kgrow_b_ex <- fixed(0.05); label("Maximum extracellular bacterial growth rate (1/day)") # Table T1 & Immune.txt 'a20' = 0.05 (applied per day in dxTB.cpp)
    kkill_b_ex_ma <- fixed(1.25e-7); label("Extracellular bacterial killing rate per activated macrophage (mL/(cell*day))") # Immune.txt 'k15' = 1.25e-7
    kkill_b_ex_mr <- fixed(1.25e-8); label("Extracellular bacterial killing rate per resting macrophage (mL/(cell*day))") # Immune.txt 'k18' = 1.25e-8
    kgrow_b_in <- fixed(0.09); label("Maximum intracellular bacterial growth rate (1/day)") # Table T1 & Immune.txt 'a19' = 0.09 (applied per day in dxTB.cpp)
    n_cap <- fixed(50.0); label("Maximum bacterial carrying capacity per infected macrophage (CFU/cell)") # Immune.txt 'N' = 50
    ni_cap <- fixed(20.0); label("Average bacteria released per Th1-lysed infected macrophage (CFU/cell)") # Immune.txt 'Ni' = 20
    be_max <- fixed(1.5e9); label("Extracellular bacterial carrying capacity in lung (CFU/mL)") # Immune.txt 'Bemax' = 1.5e9

    # --- Lymph node & dendritic cells (Eqs A11-A15) ---
    ksyn_mdc_il12_ln <- fixed(0.0035); label("Lymph-node IL-12 production rate per mature dendritic cell (pg/(cell*day))") # Immune.txt 'd1' = 0.0035
    mu_il12ln <- fixed(1.188); label("Lymph-node IL-12 degradation rate (1/day)") # Immune.txt 'mu_IL12LN' = 1.188
    sT <- fixed(1000.0); label("Naive T-cell source rate in lymph node (cells/(cm^3*day))") # Immune.txt 'sT' = 1000
    k_recruitment_mdc_t_ln <- fixed(0.1); label("Naive T-cell recruitment rate by mature dendritic cells (1/day)") # Immune.txt 'd2' = 0.1
    k_naive_t_lymph_node_out <- fixed(0.1); label("Naive T-cell efflux rate from lymph node (1/day)") # Immune.txt 'lambda1' = 0.1
    mu_tln <- fixed(0.002); label("Naive T-cell death rate in lymph node (1/day)") # Immune.txt 'mu_T' = 0.002
    k_priming_mdc_t_ln <- fixed(0.0001); label("Naive T-cell priming rate by mature dendritic cells (cm^3/(cell*day))") # Immune.txt 'd4' = 0.0001
    k_proliferation_tp_ln <- fixed(0.9); label("Precursor T-cell proliferation rate in lymph node (1/day)") # Immune.txt 'd5' = 0.9
    rho_ln <- fixed(3000.0); label("Precursor T-cell carrying capacity in lymph node (cells/cm^3)") # Immune.txt 'rho' = 3000
    theta_ln <- fixed(0.9); label("Precursor T-cell migration rate from lymph node to lung (1/day)") # Immune.txt 'theta' = 0.9 (xi in Eqs A8, A13)
    scale_dc <- fixed(1.0); label("Dendritic cell lung-to-lymph-node scaling factor (unitless)") # Immune.txt 'scale' = 1.0 (phi in Eq A14)
    mu_mdc <- fixed(0.02); label("Mature dendritic cell death rate (1/day)") # Immune.txt 'mu_MDC' = 0.02
    kkill_b_ex_idc <- fixed(1.0e-5); label("Extracellular bacterial uptake rate per immature dendritic cell (mL/(cell*day))") # Table T1 & Immune.txt 'd12' = 1e-5
    sIDC <- fixed(500.0); label("Immature dendritic cell source rate in lung (cells/(cm^3*day))") # Immune.txt 'sIDC' = 500
    k_recruitment_idc <- fixed(0.02); label("Maximum immature dendritic cell recruitment rate (1/day)") # Immune.txt 'd8' = 0.02
    ec50_recruitment_idc <- fixed(1.5e5); label("Extracellular bacteria half-saturation constant for IDC recruitment (CFU/mL)") # Immune.txt 'd9' = 1.5e5
    k_idc_mdc <- fixed(0.2); label("Maximum immature dendritic cell maturation rate (1/day)") # Immune.txt 'd10' = 0.2
    ec50_b_ex_idc_mdc <- fixed(100.0); label("Extracellular bacteria half-saturation constant for IDC maturation (CFU/mL)") # Table T1 & Immune.txt 'd11' = 100 CFU/mL
    mu_idc <- fixed(0.01); label("Immature dendritic cell death rate (1/day)") # Immune.txt 'mu_IDC' = 0.01

    # --- Initial immune cell counts (Table T2 & ODEclass.cpp) ---
    mr_init <- fixed(5.0e5); label("Initial resting macrophage density in lung (cells/mL)") # Table T2 & ODEclass.cpp 'xi[1]' = 5e5
    tln_init <- fixed(4.0e3); label("Initial naive T-cell density in lymph node (cells/cm^3)") # Table T2 & ODEclass.cpp 'xi[14]' = 4e3
    idc_init <- fixed(5.0e4); label("Initial immature dendritic cell density in lung (cells/cm^3)") # Table T2 & ODEclass.cpp 'xi[16]' = 5e4

    # =========================================================================
    # 5. Inter-individual variability on drug PK and EC50 (Table 2 & *.txt)
    #    Converted from CV% via omega^2 = log(CV^2 + 1).
    # =========================================================================
    etalka_rif ~ fixed(log(0.48^2 + 1)) # Table 2 & RIF.txt 'KaStdv' = 48% CV
    etalkel_rif ~ fixed(log(0.34^2 + 1)) # Table 2 & RIF.txt 'KeStdv' = 34% CV
    etalvc_rif ~ fixed(log(0.24^2 + 1)) # Table 2 & RIF.txt 'V1Stdv' = 24% CV

    etalka_inh ~ fixed(log(0.76^2 + 1)) # Table 2 & INH.txt 'KaStdv' = 76% CV
    etalkel_inh ~ fixed(log(0.18^2 + 1)) # Table 2 & INH.txt 'KeStdv' = 18% CV
    etalvc_inh ~ fixed(log(0.17^2 + 1)) # Table 2 & INH.txt 'V1Stdv' = 17% CV

    etalka_pza ~ fixed(log(0.62^2 + 1)) # Table 2 & PZA.txt 'KaStdv' = 62% CV
    etalkel_pza ~ fixed(log(0.23^2 + 1)) # Table 2 & PZA.txt 'KeStdv' = 23% CV
    etalvc_pza ~ fixed(log(0.09^2 + 1)) # Table 2 & PZA.txt 'V1Stdv' = 9% CV

    etalka_emb ~ fixed(log(0.28^2 + 1)) # Table 2 & EMB.txt 'KaStdv' = 28% CV
    etalkel_emb ~ fixed(log(0.30^2 + 1)) # Table 2 & EMB.txt 'KeStdv' = 30% CV
    etalvc_emb ~ fixed(log(0.33^2 + 1)) # Table 2 & EMB.txt 'V1Stdv' = 33% CV

    etalec50k_rif ~ fixed(log(0.10^2 + 1)) # Table 8 & RIF.txt 'ECStdv' = 10% CV
    etalec50g_rif ~ fixed(log(0.10^2 + 1)) # Table 8 & RIF.txt 'ECStdv' = 10% CV
    etalec50k_inh ~ fixed(log(0.10^2 + 1)) # Table 8 & INH.txt 'ECStdv' = 10% CV
    etalec50g_inh ~ fixed(log(0.10^2 + 1)) # Table 8 & INH.txt 'ECStdv' = 10% CV
    etalec50k_pza ~ fixed(log(0.10^2 + 1)) # Table 8 & PZA.txt 'ECStdv' = 10% CV
    etalec50g_pza ~ fixed(log(0.10^2 + 1)) # Table 8 & PZA.txt 'ECStdv' = 10% CV
    etalec50k_emb ~ fixed(log(0.10^2 + 1)) # Table 8 & EMB.txt 'ECStdv' = 10% CV
    etalec50g_emb ~ fixed(log(0.10^2 + 1)) # Table 8 & EMB.txt 'ECStdv' = 10% CV
  })

  model({
    # Elapsed days since drug therapy initiation (t_tx_start = 180 d default)
    t_tx <- 0
    if (time > t_tx_start) t_tx <- time - t_tx_start

    # =========================================================================
    # 1. Individual PK parameters (1/h in ini(), converted to 1/day via * 24)
    # =========================================================================
    ka_rif <- exp(lka_rif + etalka_rif)
    kel_rif_base <- exp(lkel_rif + etalkel_rif)
    vc_rif <- exp(lvc_rif + etalvc_rif)
    ind_frac_rif <- min(1, t_tx / t_ind_rif)
    kel_rif <- kel_rif_base * (1 + (ke_mult_rif - 1) * ind_frac_rif)

    ka_inh <- exp(lka_inh + etalka_inh)
    kel_inh <- exp(lkel_inh + etalkel_inh) * (1 + (cov_nat2_rapid_kel_inh - 1) * NAT2_RAPID)
    vc_inh <- exp(lvc_inh + etalvc_inh)

    ka_pza <- exp(lka_pza + etalka_pza)
    kel_pza <- exp(lkel_pza + etalkel_pza)
    vc_pza <- exp(lvc_pza + etalvc_pza)

    ka_emb <- exp(lka_emb + etalka_emb)
    kel_emb <- exp(lkel_emb + etalkel_emb)
    vc_emb <- exp(lvc_emb + etalvc_emb)

    # =========================================================================
    # 2. One-compartment oral PK ODEs (plasma = extracellular lung Comp I)
    # =========================================================================
    d/dt(depot_rif) <- -24 * ka_rif * depot_rif
    d/dt(central_rif) <- 24 * ka_rif * depot_rif - 24 * kel_rif * central_rif
    Cc_rif <- max(0, central_rif / vc_rif)

    d/dt(depot_inh) <- -24 * ka_inh * depot_inh
    d/dt(central_inh) <- 24 * ka_inh * depot_inh - 24 * kel_inh * central_inh
    Cc_inh <- max(0, central_inh / vc_inh)

    d/dt(depot_pza) <- -24 * ka_pza * depot_pza
    d/dt(central_pza) <- 24 * ka_pza * depot_pza - 24 * kel_pza * central_pza
    Cc_pza <- max(0, central_pza / vc_pza)

    d/dt(depot_emb) <- -24 * ka_emb * depot_emb
    d/dt(central_emb) <- 24 * ka_emb * depot_emb - 24 * kel_emb * central_emb
    Cc_emb <- max(0, central_emb / vc_emb)

    # =========================================================================
    # 3. Effect compartments: macrophage (Comp II, IV) and granuloma (Comp III)
    #    Smooth asymmetric rise/fall continuous ODE analogue of TBsim
    #    CONCclass::drugDiffusion (granuloma) and statFunctions::decayVector
    #    (macrophages, with k_fast_up = 72 /day representing Rise factor = 1.0).
    # =========================================================================
    k_fast_up <- 72.0

    # --- Rifampicin effect compartments ---
    targ_gex_rif <- m_gran_rif * Cc_rif
    w_gex_rif <- expit(5 * (targ_gex_rif - ce_gex_rif))
    kg_rif <- 24 * log(2) * (w_gex_rif / t_gran_in_rif + (1 - w_gex_rif) / t_gran_out_rif)
    d/dt(ce_gex_rif) <- kg_rif * (targ_gex_rif - ce_gex_rif)

    targ_in_rif <- m_io_rif * Cc_rif
    w_in_rif <- expit(5 * (targ_in_rif - ce_in_rif))
    ki_rif <- w_in_rif * k_fast_up + (1 - w_in_rif) * (-24 * log(1 - decay_in_rif))
    d/dt(ce_in_rif) <- ki_rif * (targ_in_rif - ce_in_rif)

    targ_gin_rif <- m_io_rif * max(0, ce_gex_rif)
    w_gin_rif <- expit(5 * (targ_gin_rif - ce_gin_rif))
    kgi_rif <- w_gin_rif * k_fast_up + (1 - w_gin_rif) * (-24 * log(1 - decay_in_rif))
    d/dt(ce_gin_rif) <- kgi_rif * (targ_gin_rif - ce_gin_rif)

    # --- Isoniazid effect compartments ---
    targ_gex_inh <- m_gran_inh * Cc_inh
    w_gex_inh <- expit(5 * (targ_gex_inh - ce_gex_inh))
    kg_inh <- 24 * log(2) * (w_gex_inh / t_gran_in_inh + (1 - w_gex_inh) / t_gran_out_inh)
    d/dt(ce_gex_inh) <- kg_inh * (targ_gex_inh - ce_gex_inh)

    targ_in_inh <- m_io_inh * Cc_inh
    w_in_inh <- expit(5 * (targ_in_inh - ce_in_inh))
    ki_inh <- w_in_inh * k_fast_up + (1 - w_in_inh) * (-24 * log(1 - decay_in_inh))
    d/dt(ce_in_inh) <- ki_inh * (targ_in_inh - ce_in_inh)

    targ_gin_inh <- m_io_inh * max(0, ce_gex_inh)
    w_gin_inh <- expit(5 * (targ_gin_inh - ce_gin_inh))
    kgi_inh <- w_gin_inh * k_fast_up + (1 - w_gin_inh) * (-24 * log(1 - decay_in_inh))
    d/dt(ce_gin_inh) <- kgi_inh * (targ_gin_inh - ce_gin_inh)

    # --- Pyrazinamide effect compartments ---
    targ_gex_pza <- m_gran_pza * Cc_pza
    w_gex_pza <- expit(5 * (targ_gex_pza - ce_gex_pza))
    kg_pza <- 24 * log(2) * (w_gex_pza / t_gran_in_pza + (1 - w_gex_pza) / t_gran_out_pza)
    d/dt(ce_gex_pza) <- kg_pza * (targ_gex_pza - ce_gex_pza)

    targ_in_pza <- m_io_pza * Cc_pza
    w_in_pza <- expit(5 * (targ_in_pza - ce_in_pza))
    ki_pza <- w_in_pza * k_fast_up + (1 - w_in_pza) * (-24 * log(1 - decay_in_pza))
    d/dt(ce_in_pza) <- ki_pza * (targ_in_pza - ce_in_pza)

    targ_gin_pza <- m_io_pza * max(0, ce_gex_pza)
    w_gin_pza <- expit(5 * (targ_gin_pza - ce_gin_pza))
    kgi_pza <- w_gin_pza * k_fast_up + (1 - w_gin_pza) * (-24 * log(1 - decay_in_pza))
    d/dt(ce_gin_pza) <- kgi_pza * (targ_gin_pza - ce_gin_pza)

    # --- Ethambutol effect compartments ---
    targ_gex_emb <- m_gran_emb * Cc_emb
    w_gex_emb <- expit(5 * (targ_gex_emb - ce_gex_emb))
    kg_emb <- 24 * log(2) * (w_gex_emb / t_gran_in_emb + (1 - w_gex_emb) / t_gran_out_emb)
    d/dt(ce_gex_emb) <- kg_emb * (targ_gex_emb - ce_gex_emb)

    targ_in_emb <- m_io_emb * Cc_emb
    w_in_emb <- expit(5 * (targ_in_emb - ce_in_emb))
    ki_emb <- w_in_emb * k_fast_up + (1 - w_in_emb) * (-24 * log(1 - decay_in_emb))
    d/dt(ce_in_emb) <- ki_emb * (targ_in_emb - ce_in_emb)

    targ_gin_emb <- m_io_emb * max(0, ce_gex_emb)
    w_gin_emb <- expit(5 * (targ_gin_emb - ce_gin_emb))
    kgi_emb <- w_gin_emb * k_fast_up + (1 - w_gin_emb) * (-24 * log(1 - decay_in_emb))
    d/dt(ce_gin_emb) <- kgi_emb * (targ_gin_emb - ce_gin_emb)

    # =========================================================================
    # 4. Time-dependent bacterial kill phases (Table 6, SOLUTIONclass::getKillPhase)
    #    Days 0-2 -> phase 1; days 3-14 -> phase 2; days 15+ -> phase 3
    # =========================================================================
    ke_rif <- kille3_rif
    ki_r <- killi3_rif
    ke_inh <- kille3_inh
    ki_h <- killi3_inh
    ke_pza <- kille3_pza
    ki_z <- killi3_pza
    ke_emb <- kille3_emb
    ki_e <- killi3_emb
    if (t_tx < 14) {
      ke_rif <- kille2_rif
      ki_r <- killi2_rif
      ke_inh <- kille2_inh
      ki_h <- killi2_inh
      ke_pza <- kille2_pza
      ki_z <- killi2_pza
      ke_emb <- kille2_emb
      ki_e <- killi2_emb
    }
    if (t_tx < 2) {
      ke_rif <- kille1_rif
      ki_r <- killi1_rif
      ke_inh <- kille1_inh
      ki_h <- killi1_inh
      ke_pza <- kille1_pza
      ki_z <- killi1_pza
      ke_emb <- kille1_emb
      ki_e <- killi1_emb
    }

    # =========================================================================
    # 5. Pharmacodynamic bactericidal (Eq 7) and bacteriostatic (Eq 8) effects
    # =========================================================================
    ec50k_rif <- exp(lec50k_rif + etalec50k_rif)
    ec50g_rif <- exp(lec50g_rif + etalec50g_rif)
    ec50k_inh <- exp(lec50k_inh + etalec50k_inh)
    ec50g_inh <- exp(lec50g_inh + etalec50g_inh)
    ec50k_pza <- exp(lec50k_pza + etalec50k_pza)
    ec50g_pza <- exp(lec50g_pza + etalec50g_pza)
    ec50k_emb <- exp(lec50k_emb + etalec50k_emb)
    ec50g_emb <- exp(lec50g_emb + etalec50g_emb)

    # Regularize RIF concentrations near zero so c^hillg_rif (hillg_rif = 0.36 < 1)
    # has finite zero derivative at c = 0 without altering concentrations > 1e-3 mg/L.
    c1_r0 <- max(0, Cc_rif)
    c1_r <- c1_r0^4 / (c1_r0^3 + 1e-15)
    c2_r0 <- max(0, ce_in_rif)
    c2_r <- c2_r0^4 / (c2_r0^3 + 1e-15)
    c3_r0 <- max(0, ce_gex_rif)
    c3_r <- c3_r0^4 / (c3_r0^3 + 1e-15)
    c4_r0 <- max(0, ce_gin_rif)
    c4_r <- c4_r0^4 / (c4_r0^3 + 1e-15)

    c1_h <- max(0, Cc_inh)
    c2_h <- max(0, ce_in_inh)
    c3_h <- max(0, ce_gex_inh)
    c4_h <- max(0, ce_gin_inh)

    c1_z <- max(0, Cc_pza)
    c2_z <- max(0, ce_in_pza)
    c3_z <- max(0, ce_gex_pza)
    c4_z <- max(0, ce_gin_pza)

    c1_e <- max(0, Cc_emb)
    c2_e <- max(0, ce_in_emb)
    c3_e <- max(0, ce_gex_emb)
    c4_e <- max(0, ce_gin_emb)

    # Bactericidal rates per drug and compartment (1/day)
    kr1 <- ke_rif * (c1_r^hillk_rif) / (ec50k_rif^hillk_rif + c1_r^hillk_rif + 1e-20)
    kh1 <- ke_inh * (c1_h^hillk_inh) / (ec50k_inh^hillk_inh + c1_h^hillk_inh + 1e-20)
    kz1 <- ke_pza * (c1_z^hillk_pza) / (ec50k_pza^hillk_pza + c1_z^hillk_pza + 1e-20)
    ke1 <- ke_emb * (c1_e^hillk_emb) / (ec50k_emb^hillk_emb + c1_e^hillk_emb + 1e-20)

    kr2 <- ki_r * (c2_r^hillk_rif) / (ec50k_rif^hillk_rif + c2_r^hillk_rif + 1e-20)
    kh2 <- ki_h * (c2_h^hillk_inh) / (ec50k_inh^hillk_inh + c2_h^hillk_inh + 1e-20)
    kz2 <- ki_z * (c2_z^hillk_pza) / (ec50k_pza^hillk_pza + c2_z^hillk_pza + 1e-20)
    ke2 <- ki_e * (c2_e^hillk_emb) / (ec50k_emb^hillk_emb + c2_e^hillk_emb + 1e-20)

    kr3 <- gran_kill * ke_rif * (c3_r^hillk_rif) / (ec50k_rif^hillk_rif + c3_r^hillk_rif + 1e-20)
    kh3 <- gran_kill * ke_inh * (c3_h^hillk_inh) / (ec50k_inh^hillk_inh + c3_h^hillk_inh + 1e-20)
    kz3 <- gran_kill * ke_pza * (c3_z^hillk_pza) / (ec50k_pza^hillk_pza + c3_z^hillk_pza + 1e-20)
    ke3 <- gran_kill * ke_emb * (c3_e^hillk_emb) / (ec50k_emb^hillk_emb + c3_e^hillk_emb + 1e-20)

    kr4 <- gran_kill * ki_r * (c4_r^hillk_rif) / (ec50k_rif^hillk_rif + c4_r^hillk_rif + 1e-20)
    kh4 <- gran_kill * ki_h * (c4_h^hillk_inh) / (ec50k_inh^hillk_inh + c4_h^hillk_inh + 1e-20)
    kz4 <- gran_kill * ki_z * (c4_z^hillk_pza) / (ec50k_pza^hillk_pza + c4_z^hillk_pza + 1e-20)
    ke4 <- gran_kill * ki_e * (c4_e^hillk_emb) / (ec50k_emb^hillk_emb + c4_e^hillk_emb + 1e-20)

    # Bacteriostatic growth multipliers per drug and compartment (1 = no inhibition)
    gr1 <- 1 - (c1_r^hillg_rif) / (ec50g_rif^hillg_rif + c1_r^hillg_rif + 1e-20)
    gh1 <- 1 - (c1_h^hillg_inh) / (ec50g_inh^hillg_inh + c1_h^hillg_inh + 1e-20)
    gz1 <- 1 - (c1_z^hillg_pza) / (ec50g_pza^hillg_pza + c1_z^hillg_pza + 1e-20)
    ge1 <- 1 - (c1_e^hillg_emb) / (ec50g_emb^hillg_emb + c1_e^hillg_emb + 1e-20)

    gr2 <- 1 - (c2_r^hillg_rif) / (ec50g_rif^hillg_rif + c2_r^hillg_rif + 1e-20)
    gh2 <- 1 - (c2_h^hillg_inh) / (ec50g_inh^hillg_inh + c2_h^hillg_inh + 1e-20)
    gz2 <- 1 - (c2_z^hillg_pza) / (ec50g_pza^hillg_pza + c2_z^hillg_pza + 1e-20)
    ge2 <- 1 - (c2_e^hillg_emb) / (ec50g_emb^hillg_emb + c2_e^hillg_emb + 1e-20)

    gr3 <- 1 - (c3_r^hillg_rif) / (ec50g_rif^hillg_rif + c3_r^hillg_rif + 1e-20)
    gh3 <- 1 - (c3_h^hillg_inh) / (ec50g_inh^hillg_inh + c3_h^hillg_inh + 1e-20)
    gz3 <- 1 - (c3_z^hillg_pza) / (ec50g_pza^hillg_pza + c3_z^hillg_pza + 1e-20)
    ge3 <- 1 - (c3_e^hillg_emb) / (ec50g_emb^hillg_emb + c3_e^hillg_emb + 1e-20)

    gr4 <- 1 - (c4_r^hillg_rif) / (ec50g_rif^hillg_rif + c4_r^hillg_rif + 1e-20)
    gh4 <- 1 - (c4_h^hillg_inh) / (ec50g_inh^hillg_inh + c4_h^hillg_inh + 1e-20)
    gz4 <- 1 - (c4_z^hillg_pza) / (ec50g_pza^hillg_pza + c4_z^hillg_pza + 1e-20)
    ge4 <- 1 - (c4_e^hillg_emb) / (ec50g_emb^hillg_emb + c4_e^hillg_emb + 1e-20)

    # =========================================================================
    # 6. Immune system ODEs (Supporting Text 1 Eqs A1-A15 & dxTB.cpp)
    # =========================================================================
    b1w <- max(0, b_ex_wt)
    b1r <- max(0, b_ex_rif)
    b1h <- max(0, b_ex_inh)
    b1z <- max(0, b_ex_pza)
    b1e <- max(0, b_ex_emb)

    b2w <- max(0, b_in_wt)
    b2r <- max(0, b_in_rif)
    b2h <- max(0, b_in_inh)
    b2z <- max(0, b_in_pza)
    b2e <- max(0, b_in_emb)

    b3w <- max(0, b_gex_wt)
    b3r <- max(0, b_gex_rif)
    b3h <- max(0, b_gex_inh)
    b3z <- max(0, b_gex_pza)
    b3e <- max(0, b_gex_emb)

    b4w <- max(0, b_gin_wt)
    b4r <- max(0, b_gin_rif)
    b4h <- max(0, b_gin_inh)
    b4z <- max(0, b_gin_pza)
    b4e <- max(0, b_gin_emb)

    b1_total <- b1w + b1r + b1h + b1z + b1e + 1e-20
    b2_total <- b2w + b2r + b2h + b2z + b2e + 1e-20
    b3_total <- b3w + b3r + b3h + b3z + b3e + 1e-20
    b4_total <- b4w + b4r + b4h + b4z + b4e + 1e-20
    b12_total <- b1_total + b2_total
    b34_total <- b3_total + b4_total
    b_all <- b12_total + b34_total

    ma12 <- max(0, ma_lung)
    mr12 <- max(0, mr_lung)
    mi12 <- max(0, mi_lung)
    ma34 <- max(0, ma_gran)
    mr34 <- max(0, mr_gran)
    mi34 <- max(0, mi_gran)
    ma_total <- ma12 + ma34
    mr_total <- mr12 + mr34
    mi_total <- mi12 + mi34

    il10_v <- max(0, il10)
    il12l_v <- max(0, il12_lung)
    il4_v <- max(0, il4)
    ifn_v <- max(0, ifng)
    tp_v <- max(0, tp)
    t1_v <- max(0, t1)
    t2_v <- max(0, t2)
    il12ln_v <- max(0, il12_ln)
    tln_v <- max(0, t_ln)
    mdc_v <- max(0, mdc)
    idc_v <- max(0, idc)
    tpln_v <- max(0, tp_ln)

    # Granuloma formation and breakup rates (GRANclass.cpp)
    gr_form <- 0
    if (b12_total > 1.0) gr_form <- k_gran_form * log(b12_total)
    br_gran <- k_gran_break

    # Macrophages in extra-granuloma lung (Comp I & II) and granuloma (Comp III & IV)
    t1_mi12 <- t1_v / (mi12 + 1e-20)
    nmi12 <- n_cap * mi12 + 1e-20
    b2_sq <- b2_total * b2_total
    dma12_loc <- -k_ma_mr * ma12 * il10_v / (il10_v + ec50_il10_ma_mr) +
      k_mr_ma * mr12 * ifn_v / (ifn_v + scale_il4_mr_ma_inhibition * il4_v + ec50_ifng_mr_ma) * b12_total / (b12_total + ec50_bact_mr_ma) -
      mu_a * ma12
    dmr12_loc <- ksyn_mr + k_recruitment_mr * (ma12 + w_mac * mi12) -
      k_mr_mi * mr12 * b1_total / (b1_total + ec50_b_ex_mr_mi) +
      k_ma_mr * ma12 * il10_v / (il10_v + ec50_il10_ma_mr) -
      k_mr_ma * mr12 * ifn_v / (ifn_v + scale_il4_mr_ma_inhibition * il4_v + ec50_ifng_mr_ma) * b12_total / (b12_total + ec50_bact_mr_ma) -
      mu_r * mr12
    dmi12_loc <- -k_burst_mi * mi12 * b2_sq / (b2_sq + nmi12 * nmi12) +
      k_mr_mi * mr12 * b1_total / (b1_total + ec50_b_ex_mr_mi) -
      k_lysis_t1_mi * mi12 * t1_mi12 / (t1_mi12 + ec50_lysis_t1_mi) -
      mu_i * mi12

    t1_mi34 <- t1_v / (mi34 + 1e-20)
    nmi34 <- n_cap * mi34 + 1e-20
    b4_sq <- b4_total * b4_total
    dma34_loc <- -k_ma_mr * ma34 * il10_v / (il10_v + ec50_il10_ma_mr) +
      k_mr_ma * mr34 * ifn_v / (ifn_v + scale_il4_mr_ma_inhibition * il4_v + ec50_ifng_mr_ma) * b34_total / (b34_total + ec50_bact_mr_ma) -
      mu_a * ma34
    dmr34_loc <- ksyn_mr + k_recruitment_mr * (ma34 + w_mac * mi34) -
      k_mr_mi * mr34 * b3_total / (b3_total + ec50_b_ex_mr_mi) +
      k_ma_mr * ma34 * il10_v / (il10_v + ec50_il10_ma_mr) -
      k_mr_ma * mr34 * ifn_v / (ifn_v + scale_il4_mr_ma_inhibition * il4_v + ec50_ifng_mr_ma) * b34_total / (b34_total + ec50_bact_mr_ma) -
      mu_r * mr34
    dmi34_loc <- -k_burst_mi * mi34 * b4_sq / (b4_sq + nmi34 * nmi34) +
      k_mr_mi * mr34 * b3_total / (b3_total + ec50_b_ex_mr_mi) -
      k_lysis_t1_mi * mi34 * t1_mi34 / (t1_mi34 + ec50_lysis_t1_mi) -
      mu_i * mi34

    dma_gran_flux <- ma34 * br_gran - ma12 * gr_form
    dmr_gran_flux <- mr34 * br_gran - mr12 * gr_form
    dmi_gran_flux <- mi34 * br_gran - mi12 * gr_form

    d/dt(ma_lung) <- dma12_loc + dma_gran_flux
    d/dt(mr_lung) <- dmr12_loc + dmr_gran_flux
    d/dt(mi_lung) <- dmi12_loc + dmi_gran_flux
    d/dt(ma_gran) <- dma34_loc - dma_gran_flux
    d/dt(mr_gran) <- dmr34_loc - dmr_gran_flux
    d/dt(mi_gran) <- dmi34_loc - dmi_gran_flux

    # Lung cytokines (Eqs A4-A7)
    d/dt(il10) <- ksyn_ma_il10 * ma_total * ic50_il10_ma_il10 / (il10_v + scale_ifng_ma_il10_inhibition * ifn_v + ic50_il10_ma_il10) +
      ksyn_t1_il10 * t1_v + ksyn_t2_il10 * t2_v + ksyn_tp_il10 * tp_v + ksyn_mi_il10 * mi_total - mu_il10 * il10_v
    d/dt(il12_lung) <- ksyn_ma_il12_lung * ma_total + ksyn_mr_il12_lung * mr_total - mu_il12l * il12l_v
    d/dt(il4) <- ksyn_tp_il4 * tp_v + ksyn_t2_il4 * t2_v - mu_il4 * il4_v
    d/dt(ifng) <- sg * b_all / (b_all + ec50_bact_ifng) * il12l_v / (il12l_v + ec50_il12_lung_ifng) +
      ksyn_t1_ifng * t1_v * ma_total / (ma_total + ec50_ma_t1_ifng) - mu_ifn * ifn_v

    # Lung T cells (Eqs A8-A10)
    th1_diff <- k_tp_t1 * il12l_v * tp_v * il12ln_v / (il12ln_v + scale_il4_th1_inhibition * il4_v + scale_il10_th1_inhibition * il10_v + ec50_il12_ln_tp_t1)
    th2_diff <- k_tp_t2 * tp_v * il4_v / (il4_v + scale_ifng_th2_inhibition * ifn_v + ec50_il4_tp_t2)
    d/dt(tp) <- theta_ln * tpln_v * ma_total / (ma_total + ec50_ma_tp_ln_tp) - th1_diff +
      k_proliferation_tp * tp_v * ma_total / (ma_total + ec50_proliferation_tp_ma) - th2_diff - mu_tp * tp_v
    d/dt(t1) <- th1_diff - mu_t1 * t1_v
    d/dt(t2) <- th2_diff - mu_t2 * t2_v

    # Lymph node & dendritic cells (Eqs A11-A15)
    be_ex_all <- b1_total + b3_total
    d/dt(il12_ln) <- ksyn_mdc_il12_ln * mdc_v - mu_il12ln * il12ln_v
    d/dt(t_ln) <- sT + k_recruitment_mdc_t_ln * mdc_v - k_naive_t_lymph_node_out * tln_v - k_priming_mdc_t_ln * tln_v * mdc_v - mu_tln * tln_v
    d/dt(tp_ln) <- k_priming_mdc_t_ln * tln_v * mdc_v + k_proliferation_tp_ln * tpln_v * (1.0 - tpln_v / rho_ln) - theta_ln * tpln_v
    d/dt(mdc) <- scale_dc * k_idc_mdc * idc_v * be_ex_all / (be_ex_all + ec50_b_ex_idc_mdc) - mu_mdc * mdc_v
    d/dt(idc) <- sIDC + k_recruitment_idc * idc_v * be_ex_all / (be_ex_all + ec50_recruitment_idc) -
      k_idc_mdc * idc_v * be_ex_all / (be_ex_all + ec50_b_ex_idc_mdc) - mu_idc * idc_v

    # =========================================================================
    # 7. Bacterial growth, immune killing, transfer, and mutation (Eqs 1-2, 9, A16-A17)
    # =========================================================================
    g1_base <- kgrow_b_ex * (1.0 - b1_total / be_max)
    g2_base <- kgrow_b_in * (1.0 - (b2_sq + 1e-20) / (b2_sq + 1e-20 + n_cap * n_cap * mi12 * mi12))
    g3_base <- kgrow_b_ex * (1.0 - b3_total / be_max) * gran_growth
    g4_base <- kgrow_b_in * (1.0 - (b4_sq + 1e-20) / (b4_sq + 1e-20 + n_cap * n_cap * mi34 * mi34)) * gran_growth

    # Immune bacterial killing, macrophage bursting/lysis, and phagocytosis.
    # Smooth zero-boundary factors b / (b + 1e-3) prevent unphysical negative
    # intracellular bacterial draw when drug killing depletes B_II / B_IV below
    # macrophage count (continuous analogue of TBsim's per-step non-negativity clamp).
    macro12 <- k_lysis_t1_mi * ni_cap * mi12 * t1_mi12 / (t1_mi12 + ec50_lysis_t1_mi)
    burst12 <- k_burst_mi * nmi12 * b2_sq / (b2_sq + nmi12 * nmi12)
    infec12 <- n_cap * 0.5 * k_mr_mi * mr12 * b1_total / (b1_total + ec50_b_ex_mr_mi) * b1_total / (b1_total + 1e-3)
    bekill12 <- (-kkill_b_ex_mr * mr12 - kkill_b_ex_ma * ma12 - kkill_b_ex_idc * idc_v) * immune_status
    bm12 <- (burst12 + macro12) * b2_total / (b2_total + 1e-3)

    macro34 <- k_lysis_t1_mi * ni_cap * mi34 * t1_mi34 / (t1_mi34 + ec50_lysis_t1_mi)
    burst34 <- k_burst_mi * nmi34 * b4_sq / (b4_sq + nmi34 * nmi34)
    infec34 <- gran_infec_rate * n_cap * 0.5 * k_mr_mi * mr34 * b3_total / (b3_total + ec50_b_ex_mr_mi) * b3_total / (b3_total + 1e-3)
    bm34 <- (burst34 + macro34) * b4_total / (b4_total + 1e-3)

    # Strain shares within each compartment
    f1w <- b1w / b1_total
    f1r <- b1r / b1_total
    f1h <- b1h / b1_total
    f1z <- b1z / b1_total
    f1e <- b1e / b1_total

    f2w <- b2w / b2_total
    f2r <- b2r / b2_total
    f2h <- b2h / b2_total
    f2z <- b2z / b2_total
    f2e <- b2e / b2_total

    f3w <- b3w / b3_total
    f3r <- b3r / b3_total
    f3h <- b3h / b3_total
    f3z <- b3z / b3_total
    f3e <- b3e / b3_total

    f4w <- b4w / b4_total
    f4r <- b4r / b4_total
    f4h <- b4h / b4_total
    f4z <- b4z / b4_total
    f4e <- b4e / b4_total

    # Mutation fluxes from wild-type growth (Eq 9 & SOLUTIONclass::calcMutate)
    gw1 <- gr1 * gh1 * gz1 * ge1
    gw2 <- gr2 * gh2 * gz2 * ge2
    gw3 <- gr3 * gh3 * gz3 * ge3
    gw4 <- gr4 * gh4 * gz4 * ge4

    mut_base1 <- max(0, gw1 * g1_base * b1w)
    mut_base2 <- max(0, gw2 * g2_base * b2w)
    mut_base3 <- max(0, gw3 * g3_base * b3w)
    mut_base4 <- max(0, gw4 * g4_base * b4w)

    # Alias fixed mutation rates before summing (avoids rxode2 theta+theta parse)
    m_rif <- mut_rif
    m_inh <- mut_inh
    m_pza <- mut_pza
    m_emb <- mut_emb
    mut_sum <- m_rif + m_inh + m_pza + m_emb

    # Compartment I: extracellular lung
    d/dt(b_ex_wt) <- b1w * (gw1 * g1_base - (kr1 + kh1 + kz1 + ke1)) +
      (b3w * br_gran - b1w * gr_form) + b1w * bekill12 + (bm12 * f2w - infec12 * f1w) - mut_base1 * mut_sum
    d/dt(b_ex_rif) <- b1r * (res_fitness * gh1 * gz1 * ge1 * g1_base - (kh1 + kz1 + ke1)) +
      (b3r * br_gran - b1r * gr_form) + b1r * bekill12 + (bm12 * f2r - infec12 * f1r) + mut_base1 * m_rif
    d/dt(b_ex_inh) <- b1h * (res_fitness * gr1 * gz1 * ge1 * g1_base - (kr1 + kz1 + ke1)) +
      (b3h * br_gran - b1h * gr_form) + b1h * bekill12 + (bm12 * f2h - infec12 * f1h) + mut_base1 * m_inh
    d/dt(b_ex_pza) <- b1z * (res_fitness * gr1 * gh1 * ge1 * g1_base - (kr1 + kh1 + ke1)) +
      (b3z * br_gran - b1z * gr_form) + b1z * bekill12 + (bm12 * f2z - infec12 * f1z) + mut_base1 * m_pza
    d/dt(b_ex_emb) <- b1e * (res_fitness * gr1 * gh1 * gz1 * g1_base - (kr1 + kh1 + kz1)) +
      (b3e * br_gran - b1e * gr_form) + b1e * bekill12 + (bm12 * f2e - infec12 * f1e) + mut_base1 * m_emb

    # Compartment II: intracellular lung macrophages
    d/dt(b_in_wt) <- b2w * (gw2 * g2_base - (kr2 + kh2 + kz2 + ke2)) +
      (b4w * br_gran - b2w * gr_form) - (bm12 * f2w - infec12 * f1w) - mut_base2 * mut_sum
    d/dt(b_in_rif) <- b2r * (res_fitness * gh2 * gz2 * ge2 * g2_base - (kh2 + kz2 + ke2)) +
      (b4r * br_gran - b2r * gr_form) - (bm12 * f2r - infec12 * f1r) + mut_base2 * m_rif
    d/dt(b_in_inh) <- b2h * (res_fitness * gr2 * gz2 * ge2 * g2_base - (kr2 + kz2 + ke2)) +
      (b4h * br_gran - b2h * gr_form) - (bm12 * f2h - infec12 * f1h) + mut_base2 * m_inh
    d/dt(b_in_pza) <- b2z * (res_fitness * gr2 * gh2 * ge2 * g2_base - (kr2 + kh2 + ke2)) +
      (b4z * br_gran - b2z * gr_form) - (bm12 * f2z - infec12 * f1z) + mut_base2 * m_pza
    d/dt(b_in_emb) <- b2e * (res_fitness * gr2 * gh2 * gz2 * g2_base - (kr2 + kh2 + kz2)) +
      (b4e * br_gran - b2e * gr_form) - (bm12 * f2e - infec12 * f1e) + mut_base2 * m_emb

    # Compartment III: extracellular granuloma (no direct immune killing in TBinit.txt)
    d/dt(b_gex_wt) <- b3w * (gw3 * g3_base - (kr3 + kh3 + kz3 + ke3)) -
      (b3w * br_gran - b1w * gr_form) + (bm34 * f4w - infec34 * f3w) - mut_base3 * mut_sum
    d/dt(b_gex_rif) <- b3r * (res_fitness * gh3 * gz3 * ge3 * g3_base - (kh3 + kz3 + ke3)) -
      (b3r * br_gran - b1r * gr_form) + (bm34 * f4r - infec34 * f3r) + mut_base3 * m_rif
    d/dt(b_gex_inh) <- b3h * (res_fitness * gr3 * gz3 * ge3 * g3_base - (kr3 + kz3 + ke3)) -
      (b3h * br_gran - b1h * gr_form) + (bm34 * f4h - infec34 * f3h) + mut_base3 * m_inh
    d/dt(b_gex_pza) <- b3z * (res_fitness * gr3 * gh3 * ge3 * g3_base - (kr3 + kh3 + ke3)) -
      (b3z * br_gran - b1z * gr_form) + (bm34 * f4z - infec34 * f3z) + mut_base3 * m_pza
    d/dt(b_gex_emb) <- b3e * (res_fitness * gr3 * gh3 * gz3 * g3_base - (kr3 + kh3 + kz3)) -
      (b3e * br_gran - b1e * gr_form) + (bm34 * f4e - infec34 * f3e) + mut_base3 * m_emb

    # Compartment IV: intracellular granuloma macrophages
    d/dt(b_gin_wt) <- b4w * (gw4 * g4_base - (kr4 + kh4 + kz4 + ke4)) -
      (b4w * br_gran - b2w * gr_form) - (bm34 * f4w - infec34 * f3w) - mut_base4 * mut_sum
    d/dt(b_gin_rif) <- b4r * (res_fitness * gh4 * gz4 * ge4 * g4_base - (kh4 + kz4 + ke4)) -
      (b4r * br_gran - b2r * gr_form) - (bm34 * f4r - infec34 * f3r) + mut_base4 * m_rif
    d/dt(b_gin_inh) <- b4h * (res_fitness * gr4 * gz4 * ge4 * g4_base - (kr4 + kz4 + ke4)) -
      (b4h * br_gran - b2h * gr_form) - (bm34 * f4h - infec34 * f3h) + mut_base4 * m_inh
    d/dt(b_gin_pza) <- b4z * (res_fitness * gr4 * gh4 * ge4 * g4_base - (kr4 + kh4 + ke4)) -
      (b4z * br_gran - b2z * gr_form) - (bm34 * f4z - infec34 * f3z) + mut_base4 * m_pza
    d/dt(b_gin_emb) <- b4e * (res_fitness * gr4 * gh4 * gz4 * g4_base - (kr4 + kh4 + kz4)) -
      (b4e * br_gran - b2e * gr_form) - (bm34 * f4e - infec34 * f3e) + mut_base4 * m_emb

    # =========================================================================
    # 8. Initial conditions (Supporting Text 1 Table T2 & ODEclass.cpp)
    # =========================================================================
    mr_lung(0) <- mr_init
    t_ln(0) <- tln_init
    idc(0) <- idc_init
    b_ex_wt(0) <- inf_init
    b_ex_rif(0) <- inf_init * res_ratio
    b_ex_inh(0) <- inf_init * res_ratio
    b_ex_pza(0) <- inf_init * res_ratio
    b_ex_emb(0) <- inf_init * res_ratio

    # =========================================================================
    # 9. Derived bacterial load observables (CFU/mL)
    # =========================================================================
    bact_ex_lung <- b1w + b1r + b1h + b1z + b1e
    bact_in_lung <- b2w + b2r + b2h + b2z + b2e
    bact_ex_gran <- b3w + b3r + b3h + b3z + b3e
    bact_in_gran <- b4w + b4r + b4h + b4z + b4e
    bact_ex_total <- bact_ex_lung + bact_ex_gran
    bact_in_total <- bact_in_lung + bact_in_gran
    bact_total <- bact_ex_total + bact_in_total
    bact_rif_res <- b1r + b2r + b3r + b4r
  })
}
