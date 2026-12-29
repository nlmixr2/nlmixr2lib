Catozzi_2023_oxaliplatin_exvivo_pbpk <- function() {
  description <- paste(
    "Ex vivo (mouse, rat, and human whole blood). PBPK (4 compartments,",
    "deterministic MATLAB CMA-ES fit). Mechanistic whole-blood pharmacokinetic",
    "model of oxaliplatin (measured as platinum, Pt) describing dynamic protein",
    "binding/unbinding in plasma and red blood cells (RBCs) and passive",
    "transmembrane exchange between unbound plasma Pt and unbound RBC Pt",
    "following Fick's first law in a closed 5 mL whole-blood incubation at",
    "37 C. Implements the final hybrid physiologically based interspecies",
    "scaling model (Strategy 3, Table 1 'Joint inter-species fits, full",
    "datasets'): plasma protein binding rate (kb_plasma) is species-specific,",
    "plasma and RBC unbinding rates (ku_plasma, ku_rbc) are species-independent,",
    "RBC binding scales proportionally with RBC hemoglobin concentration, and",
    "RBC uptake/efflux clearances scale proportionally with total RBC surface",
    "area (RBC count x single-RBC surface area). Species selection uses",
    "mutually exclusive SPECIES_MOUSE and SPECIES_RAT indicators (both 0 =",
    "human reference). States hold molar amounts (umol) or percent of initial",
    "Pt (when dosed with amt = 100 into plasma_free); Cc and Cc_free report",
    "total and unbound plasma Pt concentrations (umol/L). Deterministic",
    "population-average fit with no between-subject variability or residual",
    "error. The human whole-body in vivo extension is",
    "Catozzi_2023_oxaliplatin_pbpk.",
    sep = " "
  )
  reference <- paste(
    "Catozzi S, Hill R, Li XM, Dulong S, Collard E, Ballesta A.",
    "Interspecies and in vitro-in vivo scaling for quantitative modeling of",
    "whole-body drug pharmacokinetics in patients: Application to the",
    "anticancer drug oxaliplatin. CPT Pharmacometrics Syst Pharmacol.",
    "2023;12(2):221-235. doi:10.1002/psp4.12895. PMID: 36537068.",
    "PMCID: PMC9931436. Equations: Supplementary File S1 Section 1.1",
    "(Eqs. 1-4) and Supplementary File S2 Section 1.1 (ODEs.m). Parameter",
    "values: Table 1 (Joint inter-species fits, full datasets) and",
    "Supplementary File S1 Tables S1-S2.",
    sep = " "
  )
  vignette <- "Catozzi_2023_oxaliplatin_pbpk"
  units <- list(time = "h", dosing = "umol", concentration = "umol/L")

  # Initial oxaliplatin is added to unbound plasma Pt at time 0 (closed tube).
  dosing <- c("plasma_unbound")

  paper_specific_compartments <- c(
    "plasma_unbound",
    "plasma_bound",
    "rbc_unbound",
    "rbc_bound"
  )

  paper_specific_parameters <- c(
    "lkb_plasma_human",
    "lkb_plasma_mouse",
    "lkb_plasma_rat",
    "lkb_rbc_human",
    "hemoglobin_rbc_human",
    "hemoglobin_rbc_mouse",
    "hemoglobin_rbc_rat",
    "rbc_count_human",
    "rbc_count_mouse",
    "rbc_count_rat",
    "rbc_surface_human",
    "rbc_surface_mouse",
    "rbc_surface_rat"
  )

  compartmentData <- list(
    plasma_unbound = list(
      analyte = "unbound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    plasma_bound = list(
      analyte = "protein-bound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    ),
    rbc_unbound = list(
      analyte = "unbound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "blood cell",
      verified = TRUE
    ),
    rbc_bound = list(
      analyte = "protein-bound platinum (oxaliplatin-derived)",
      units = "umol",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list(
    SPECIES_MOUSE = list(
      description = "Mouse species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = mouse (C57BL/6 whole blood), 0 = another species. Mutually",
        "exclusive with SPECIES_RAT; both 0 selects the human reference",
        "species. Selects mouse plasma binding rate (0.49 1/h) and mouse",
        "physiological constants from Table S2 (hematocrit 39.6%, RBC",
        "hemoglobin 12.9 g/dL, RBC count 8.7e6 cells/mm^3, RBC surface area",
        "0.909 mm^2).",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_RAT = list(
      description = "Rat species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = rat (whole blood), 0 = another species. Mutually exclusive with",
        "SPECIES_MOUSE; both 0 selects the human reference species. Selects",
        "rat plasma binding rate (0.39 1/h) and rat physiological constants",
        "from Table S2 (hematocrit 36%, RBC hemoglobin 13 g/dL, RBC count",
        "6.46e6 cells/mm^3, RBC surface area 1.04 mm^2).",
        sep = " "
      ),
      source_name = "species"
    )
  )

  population <- list(
    species = "human + mouse (C57BL/6) + rat (male, 6-8 weeks)",
    n_subjects = NA_integer_,
    n_studies = 3L,
    disease_state = "Healthy (ex vivo whole-blood incubations from drug-naive individuals)",
    dose_range = "Mouse: 20 ug/mL (50.3 uM); rat: 50 uM (20 ug/mL); human: 5, 10, and 20 ug/mL collated (% Pt recovery) in 5 mL whole blood at 37 C",
    notes = paste(
      "Joint fit to three ex vivo whole-blood datasets (Methods and Supplement",
      "S2 global_variables.m): (1) 16 8-week-old male C57BL/6 mice pooled",
      "into 3 heparinized tubes sampled at 0-6 h (ZT3, ICP-MS); (2) male",
      "rats (6-8 weeks, ~225 g; Pendyala et al. 1995, ref. 34) sampled at",
      "0-12 h; (3) human blood at 5, 10, and 20 ug/mL collated (Pendyala",
      "and Creaven 1993, ref. 35) sampled at 0.1-6 h.",
      sep = " "
    )
  )

  ini({
    # Joint inter-species fits, full datasets (Table 1, Strategy 3)
    # Species-specific plasma Pt protein binding rate constants (1/h)
    lkb_plasma_human <- log(1.18); label("Human plasma platinum binding rate constant (1/h)") # Table 1 Joint inter-species fits (full), Human kbp = 1.18 [0.92, 2.85] h^-1
    lkb_plasma_mouse <- log(0.49); label("Mouse plasma platinum binding rate constant (1/h)") # Table 1 Joint inter-species fits (full), Mouse kbp = 0.49 [0.06, 1.36] h^-1
    lkb_plasma_rat <- log(0.39); label("Rat plasma platinum binding rate constant (1/h)") # Table 1 Joint inter-species fits (full), Rat kbp = 0.39 [0.21, 0.62] h^-1

    # Shared physiologically scaled biochemical parameters, anchored at Human
    # Table 1 values and scaled to mouse/rat by Table S2 physiological ratios
    # (Equations 2-4): reproduces Table 1 Mouse/Rat values within 0.3% rounding
    lkb_rbc_human <- log(8.95); label("Human RBC platinum binding rate constant (1/h)") # Table 1 Joint inter-species fits (full), Human kb = 8.95 [2.95, 67.09] h^-1 (Mouse 7.70, Rat 7.76)
    lku_plasma <- log(0.14); label("Species-independent plasma platinum unbinding rate constant (1/h)") # Table 1 Joint inter-species fits (full), kup = 0.14 [0.00, 0.37] h^-1
    lku_rbc <- log(1.31); label("Species-independent RBC platinum unbinding rate constant (1/h)") # Table 1 Joint inter-species fits (full), ku = 1.31 [0.17, 5.48] h^-1
    lclin_rbc_human <- log(2.12); label("Human plasma-to-RBC platinum uptake clearance (mL/h)") # Table 1 Joint inter-species fits (full), Human kin = 2.12 [1.35, 3.28] mL/h (Mouse 2.29, Rat 1.94)
    lclef_rbc_human <- log(1.61); label("Human RBC-to-plasma platinum efflux clearance (mL/h)") # Table 1 Joint inter-species fits (full), Human kout = 1.61 [0.11, 9.35] mL/h (Mouse 1.73, Rat 1.47)

    # Whole-blood incubation volume and species physiological constants
    # (Supplement S1 Tables S1-S2; Supplement S2 global_variables.m)
    v_blood <- fixed(5); label("Ex vivo whole-blood incubation volume (mL)") # Table S1: Blood volume V = 5 mL (mouse, rat, human in vitro)
    hct_human <- fixed(0.42); label("Human hematocrit (fraction)") # Table S2: Human Hematocrit = 42%
    hct_mouse <- fixed(0.396); label("Mouse hematocrit (fraction)") # Table S2: Mouse Hematocrit = 39.6%
    hct_rat <- fixed(0.36); label("Rat hematocrit (fraction)") # Table S2: Rat Hematocrit = 36%
    hemoglobin_rbc_human <- fixed(15.0); label("Human RBC hemoglobin concentration (g/dL)") # Table S2: Human RBC hemoglobin = 15 g/dL
    hemoglobin_rbc_mouse <- fixed(12.9); label("Mouse RBC hemoglobin concentration (g/dL)") # Table S2: Mouse RBC hemoglobin = 12.9 g/dL
    hemoglobin_rbc_rat <- fixed(13.0); label("Rat RBC hemoglobin concentration (g/dL)") # Table S2: Rat RBC hemoglobin = 13 g/dL
    rbc_count_human <- fixed(5.4); label("Human RBC count (10^6 cells/mm^3)") # Table S2: Human RBC count = 5.4 x 10^6 cells/mm^3
    rbc_count_mouse <- fixed(8.7); label("Mouse RBC count (10^6 cells/mm^3)") # Table S2: Mouse RBC count = 8.7 x 10^6 cells/mm^3
    rbc_count_rat <- fixed(6.46); label("Rat RBC count (10^6 cells/mm^3)") # Table S2: Rat RBC count = 6.46 x 10^6 cells/mm^3
    rbc_surface_human <- fixed(1.36); label("Human single-RBC surface area (mm^2)") # Table S2: Human RBC surface area (SA) = 1.36 mm^2
    rbc_surface_mouse <- fixed(0.909); label("Mouse single-RBC surface area (mm^2)") # Table S2: Mouse RBC surface area (SA) = 0.909 mm^2
    rbc_surface_rat <- fixed(1.04); label("Rat single-RBC surface area (mm^2)") # Table S2: Rat RBC surface area (SA) = 1.04 mm^2

    # Residual error (deterministic weighted least-squares CMA-ES fit; no
    # estimated error model parameter reported)
    propSd <- fixed(0); label("Proportional residual error; zero, not reported by the source (fraction)") # Methods: deterministic CMA-ES least-squares fit
  })

  model({
    # 1. Species selection (human reference when SPECIES_MOUSE == 0 & SPECIES_RAT == 0)
    is_human <- 1 - SPECIES_MOUSE - SPECIES_RAT
    hct <- is_human * hct_human + SPECIES_MOUSE * hct_mouse + SPECIES_RAT * hct_rat
    hgb <- is_human * hemoglobin_rbc_human +
      SPECIES_MOUSE * hemoglobin_rbc_mouse +
      SPECIES_RAT * hemoglobin_rbc_rat
    rbc_area <- is_human * (rbc_count_human * rbc_surface_human) +
      SPECIES_MOUSE * (rbc_count_mouse * rbc_surface_mouse) +
      SPECIES_RAT * (rbc_count_rat * rbc_surface_rat)
    rbc_area_human <- rbc_count_human * rbc_surface_human

    # Plasma and RBC volumes (mL; Table S1)
    v_plasma <- (1 - hct) * v_blood
    v_rbc <- hct * v_blood

    # 2. Physiologically scaled species parameters (Equations 1-4)
    kb_plasma <- is_human * exp(lkb_plasma_human) +
      SPECIES_MOUSE * exp(lkb_plasma_mouse) +
      SPECIES_RAT * exp(lkb_plasma_rat)
    kb_rbc <- exp(lkb_rbc_human) * (hgb / hemoglobin_rbc_human)
    ku_plasma <- exp(lku_plasma)
    ku_rbc <- exp(lku_rbc)
    clin_rbc <- exp(lclin_rbc_human) * (rbc_area / rbc_area_human)
    clef_rbc <- exp(lclef_rbc_human) * (rbc_area / rbc_area_human)

    # 3. Concentrations in umol/mL (or %/mL when amt = 100)
    c_plasma_unbound_ml <- plasma_unbound / v_plasma
    c_plasma_bound_ml <- plasma_bound / v_plasma
    c_rbc_unbound_ml <- rbc_unbound / v_rbc
    c_rbc_bound_ml <- rbc_bound / v_rbc

    # 4. ODE system (amount form of Supplement S1 Section 1.1 Eqs. 1-4)
    d/dt(plasma_unbound) <- clef_rbc * c_rbc_unbound_ml - clin_rbc * c_plasma_unbound_ml +
      ku_plasma * plasma_bound - kb_plasma * plasma_unbound
    d/dt(plasma_bound) <- kb_plasma * plasma_unbound - ku_plasma * plasma_bound
    d/dt(rbc_unbound) <- clin_rbc * c_plasma_unbound_ml - clef_rbc * c_rbc_unbound_ml +
      ku_rbc * rbc_bound - kb_rbc * rbc_unbound
    d/dt(rbc_bound) <- kb_rbc * rbc_unbound - ku_rbc * rbc_bound

    # 5. Outputs: concentrations in umol/L (= 1000 * umol/mL) and total pool amounts
    Cc_unbound <- c_plasma_unbound_ml * 1000
    Cc_bound <- c_plasma_bound_ml * 1000
    Cc <- (c_plasma_unbound_ml + c_plasma_bound_ml) * 1000
    Crbc_unbound <- c_rbc_unbound_ml * 1000
    Crbc_bound <- c_rbc_bound_ml * 1000
    Crbc <- (c_rbc_unbound_ml + c_rbc_bound_ml) * 1000
    Aplasma_total <- plasma_unbound + plasma_bound
    Arbc_total <- rbc_unbound + rbc_bound

    Cc ~ prop(propSd)
  })
}
