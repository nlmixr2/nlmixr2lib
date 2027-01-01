Lefevre_2024_tce_il6_mouse_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse). Mechanistic PKPD model describing",
    "interleukin-6 (IL-6) cytokine release, T-cell activation and",
    "desensitization, autocrine IL-2-driven T-cell proliferation, and",
    "tumor cell killing following repeated administration of a CD3",
    "T-cell engager (anti-HER2 T-cell bispecific, 0.5 mg/kg IV in",
    "mammary tumor-bearing mice). Thirteen ODEs couple a one-compartment",
    "linear PK model (adapted from Yu et al. 2019), baseline naive T-cells,",
    "a five-compartment activated T-cell transit chain, desensitized",
    "T-cells that retain tumor-killing capacity without releasing cytokines,",
    "plasma IL-6 turnover, and Simeoni-type proliferating plus three",
    "damaged-tumor-cell transit compartments. Deterministic calibration",
    "to digitized in vivo mouse IL-6 data from Li et al. (2019) across",
    "dosing intervals of 1, 7, 14, 21, and 28 days; no IIV and no",
    "residual error are reported.",
    sep = " "
  )
  reference <- paste(
    "Lefevre A, Parra-Guillen ZP, Troconiz IF, Boetsch C, Frances N.",
    "Mechanistic PKPD modeling to describe cytokine release associated",
    "with CD3 T-cell engager therapies. Front Immunol. 2024;15:1463915",
    "(epub 2025 Jan 17). doi:10.3389/fimmu.2024.1463915. PMID: 39896804;",
    "PMCID: PMC11782561.",
    "Equations 1-15 and Table 1 (main text); digitized mouse IL-6 data",
    "from Li et al. (2019) Sci Transl Med 11(508):eaax8861 in",
    "Supplementary Table S.I.",
    sep = " "
  )
  vignette <- "Lefevre_2024_tce_cytokine_release"

  # Mechanistic T-cell phenotype and activation-transit states specific to
  # Lefevre 2024; `central`, `il6`, `cycling_cells`, and `damaged_cells1..3`
  # are canonical compartments.
  paper_specific_compartments <- c(
    "tnaive",
    "tactdelay1",
    "tactdelay2",
    "tactdelay3",
    "tactdelay4",
    "tactdelay5",
    "tdesens"
  )
  paper_specific_parameters <- c(
    "pow_tact_cyt",
    "k_apop",
    "k_desensitization",
    "k_il2",
    "kdelay_tumor"
  )

  # Time is hours; dosing into `central` is in ug (for a standard 20 g mouse,
  # 0.5 mg/kg = 10 ug, yielding Cpla(0+) = 10 ug / 2.3 mL = 4.35 ug/mL);
  # drug plasma concentration `Cc` is in ug/mL, IL-6 is in pg/mL, and T-cell
  # and tumor-cell states are in cells/uL.
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "anti-HER2 CD3 T-cell engager",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    tnaive = list(
      analyte = "naive T-cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tactdelay1 = list(
      analyte = "activated T-cells, transit compartment 1",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tactdelay2 = list(
      analyte = "activated T-cells, transit compartment 2",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tactdelay3 = list(
      analyte = "activated T-cells, transit compartment 3",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tactdelay4 = list(
      analyte = "activated T-cells, transit compartment 4",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tactdelay5 = list(
      analyte = "activated T-cells, transit compartment 5 (cytokine-releasing)",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    tdesens = list(
      analyte = "desensitized T-cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    il6 = list(
      analyte = "interleukin-6",
      units = "pg/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    cycling_cells = list(
      analyte = "proliferating tumor cells",
      units = "cells/uL",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells1 = list(
      analyte = "damaged tumor cells, transit compartment 1",
      units = "cells/uL",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells2 = list(
      analyte = "damaged tumor cells, transit compartment 2",
      units = "cells/uL",
      specimen = "tumor",
      verified = TRUE
    ),
    damaged_cells3 = list(
      analyte = "damaged tumor cells, transit compartment 3",
      units = "cells/uL",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (mammary tumor-bearing; some literature rates borrowed from human and cynomolgus monkey)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "HER2-positive mammary tumor-bearing mice (in vivo cytokine release data from Li et al. 2019)",
    dose_range = "0.5 mg/kg IV (10 ug per 20 g mouse) given as two doses at intervals of 1, 7, 14, 21, or 28 days",
    notes = paste(
      "Parameters were not estimated by formal regression; they were taken",
      "from literature (human T-cell kinetics, cynomolgus monkey IL-6 turnover,",
      "mouse anti-HER2/CD3 PK from Yu et al. 2019, mouse tumor kinetics from",
      "Simeoni et al. 2004) or hand-calibrated against digitized mean (+/- SEM)",
      "mouse plasma IL-6 concentrations measured 2 h post-dose in Li et al.",
      "(2019) (Supplementary Table S.I). No individual animal demographics or",
      "sample sizes per arm are reported in Lefevre et al. (2024).",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All parameters are held constant (literature values or hand-calibrated
    # deterministic constants from Table 1; Methods: 'parameters could not
    # be estimated'). No IIV and no residual error are reported.
    # =====================================================================

    # PK parameters (Table 1; adapted from Yu et al. 2019 anti-HER2/CD3 TCE)
    lvc <- fixed(log(2.3)); label("Central volume of distribution; adapted from Yu et al. 2019 (mL)") # Table 1: V = 2.3 mL
    lcl <- fixed(log(0.025)); label("Systemic clearance; adapted from Yu et al. 2019 (mL/h)") # Table 1: CL = 0.025 mL/h (Table 1 text mislabels as 'Elimination rate constant', Eq 1 uses CL/V)

    # T-cell kinetics (Table 1; human literature values)
    kin_naive <- fixed(16); label("Zero-order synthesis rate of naive T-cells; from Lythe et al. (cells/uL/h)") # Table 1: kin,naive = 16 cells/uL/h
    k_apop <- fixed(0.01); label("First-order apoptosis rate constant of T-cells; adapted from Friberg et al. (1/h)") # Table 1: kapop = 0.01 1/h

    # T-cell activation (Table 1; calibrated / adapted)
    emax_act <- fixed(1.5); label("Maximum T-cell activation rate constant; calibrated (1/h)") # Table 1: Emax,act = 1.5 1/h
    h_act <- fixed(2); label("Hill coefficient for T-cell activation signal; calibrated (unitless)") # Table 1: hact = 2
    ec50_act <- fixed(1); label("TCE plasma concentration for half-maximal T-cell activation; calibrated (ug/mL)") # Table 1: EC50act = 1 ug/mL
    k_desensitization <- fixed(2.5); label("First-order transit and desensitization rate constant between activated T-cell states; adapted from Li et al. and Friberg et al. (1/h)") # Table 1: kdelay = 2.5 1/h

    # Cytokine release -- IL-6 (Table 1; cynomolgus monkey turnover + calibrated release)
    rbase_il6 <- fixed(10); label("Baseline plasma IL-6 concentration; from Frances et al. 2022 (pg/mL)") # Eq 7 & Table 1: Cyt(t=0) = 10 pg/mL, kin,cyt = 10 * kdeg,cyt
    kdeg_cyt <- fixed(0.41); label("First-order plasma IL-6 degradation rate constant; from Frances et al. 2022 (1/h)") # Table 1: kdeg,cyt = 0.41 1/h
    emax_cyt <- fixed(0.00086); label("Cytokine release potency factor on activated T-cells; calibrated, Table 1 prints pg/mL/h but Eq 7-8 use fKCyt as unitless multiplier (1/(cells/uL)^2)") # Table 1: Emax,cyt = 0.00086
    h_cyt <- fixed(2.5); label("Hill coefficient for cytokine release exposure-response; calibrated (unitless)") # Table 1: hcyt = 2.5
    ec50_cyt <- fixed(5); label("TCE plasma concentration for half-maximal cytokine release; calibrated (ug/mL)") # Table 1: EC50cyt = 5 ug/mL
    pow_tact_cyt <- fixed(2); label("Exponent on fifth-transit activated T-cells in cytokine release function; calibrated (unitless)") # Table 1: alpha = 2

    # T-cell proliferation by IL-2 (Table 1)
    k_il2 <- fixed(0.0008); label("Maximum IL-2-induced T-cell proliferation rate constant; from Macallan et al. (1/h)") # Table 1: kIL2 = 0.0008 1/h
    imax_il2 <- fixed(1); label("Maximum inhibition of IL-2-induced T-cell proliferation at high E:T ratio (unitless)") # Table 1: Imax = 1
    h_il2 <- fixed(5); label("Hill coefficient for E:T inhibition of IL-2 proliferation (unitless)") # Table 1: hIL2 = 5
    ec50_et_il2 <- fixed(7); label("Effector-to-target ratio for half-maximal inhibition of IL-2 proliferation; adapted from Bacac et al. (unitless)") # Table 1: EC50E:T,IL2 = 7

    # Tumor kinetics and killing (Table 1; Simeoni et al. 2004 + Staflin et al. + calibrated)
    kgrow <- fixed(0.006); label("Exponential tumor cell growth rate constant; from Simeoni et al. 2004 (1/h)") # Table 1: kg = 0.006 1/h
    kdelay_tumor <- fixed(0.02); label("First-order transit rate constant between damaged tumor compartments; from Simeoni et al. 2004 (1/h)") # Table 1: kdelay,tumor = 0.02 1/h
    emax_kill <- fixed(0.000025); label("Second-order maximum tumor cell killing rate constant; calibrated (1/(cells/uL)/h)") # Table 1: Emax,kill = 0.000025 1/cells/uL/h
    ec50_kill <- fixed(1); label("TCE plasma concentration for half-maximal tumor cell killing; adapted from Staflin et al. (ug/mL)") # Table 1: EC50kill = 1 ug/mL
  })

  model({
    # 1. Back-transformed PK parameters and micro-constant
    vc <- exp(lvc)
    cl <- exp(lcl)
    kel <- cl / vc

    # 2. Initial conditions (Equations 1, 2, 4-5, 7, 9, 10-13)
    tnaive_0 <- kin_naive / k_apop
    tnaive(0) <- tnaive_0
    il6(0) <- rbase_il6
    cycling_cells(0) <- 0.1 * tnaive_0

    # 3. Derived quantities and non-negativity guards for fractional powers
    Cc <- central / vc
    cpla_pos <- max(Cc, 0)
    tact5_pos <- max(tactdelay5, 0)

    # Equation 3: T-cell activation signal (1/h)
    fKact <- emax_act * (cpla_pos^h_act / (cpla_pos^h_act + ec50_act^h_act))

    # Equation 6: Autocrine IL-2 proliferation inhibited by total E:T ratio (1/h)
    t_total <- tnaive + tactdelay1 + tactdelay2 + tactdelay3 +
      tactdelay4 + tactdelay5 + tdesens
    tumor_total <- cycling_cells + damaged_cells1 + damaged_cells2 + damaged_cells3
    et_ratio <- max(t_total, 0) / max(tumor_total, 1e-12)
    il2_effect <- k_il2 * (1 - imax_il2 * (et_ratio^h_il2 / (et_ratio^h_il2 + ec50_et_il2^h_il2)))

    # Equation 8: Dimensionless fold-stimulation of cytokine synthesis
    kin_cyt <- rbase_il6 * kdeg_cyt
    fKCyt <- emax_cyt * (cpla_pos^h_cyt / (cpla_pos^h_cyt + ec50_cyt^h_cyt)) * (tact5_pos^pow_tact_cyt)

    # Equations 14-15: Tumor cell killing rate (1/h)
    t_kill <- tactdelay1 + tactdelay2 + tactdelay3 + tactdelay4 + tactdelay5 + tdesens
    fKkill <- emax_kill * (cpla_pos / (cpla_pos + ec50_kill)) * max(t_kill, 0)

    # 4. ODE system
    # Equation 1: 1-compartment TCE disposition (central in ug, Cc in ug/mL)
    d/dt(central) <- -kel * central

    # Equations 2, 4, 5, 9: T-cell activation, 5-transit delay, proliferation, and desensitization
    d/dt(tnaive) <- kin_naive - (k_apop + fKact) * tnaive
    d/dt(tactdelay1) <- fKact * tnaive - k_desensitization * tactdelay1 -
      k_apop * tactdelay1 + il2_effect * tactdelay1
    d/dt(tactdelay2) <- k_desensitization * (tactdelay1 - tactdelay2) -
      k_apop * tactdelay2 + il2_effect * tactdelay2
    d/dt(tactdelay3) <- k_desensitization * (tactdelay2 - tactdelay3) -
      k_apop * tactdelay3 + il2_effect * tactdelay3
    d/dt(tactdelay4) <- k_desensitization * (tactdelay3 - tactdelay4) -
      k_apop * tactdelay4 + il2_effect * tactdelay4
    d/dt(tactdelay5) <- k_desensitization * (tactdelay4 - tactdelay5) -
      k_apop * tactdelay5 + il2_effect * tactdelay5
    d/dt(tdesens) <- k_desensitization * tactdelay5 - k_apop * tdesens + il2_effect * tdesens

    # Equation 7: Plasma IL-6 turnover (pg/mL)
    d/dt(il6) <- kin_cyt * (1 + fKCyt) - kdeg_cyt * il6

    # Equations 10-13: Exponential tumor growth and 3-transit damaged-cell killing
    d/dt(cycling_cells) <- cycling_cells * (kgrow - fKkill)
    d/dt(damaged_cells1) <- fKkill * cycling_cells - kdelay_tumor * damaged_cells1
    d/dt(damaged_cells2) <- kdelay_tumor * (damaged_cells1 - damaged_cells2)
    d/dt(damaged_cells3) <- kdelay_tumor * (damaged_cells2 - damaged_cells3)
  })
}
