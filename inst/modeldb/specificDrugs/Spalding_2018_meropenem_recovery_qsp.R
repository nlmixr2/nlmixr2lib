Spalding_2018_meropenem_recovery_qsp <- function() {
  description <- paste(
    "QSP. In vitro (Pseudomonas aeruginosa PA1008). Four-ODE mechanistic",
    "pharmacodynamic model of meropenem-induced morphological transition from",
    "antibiotic-susceptible rod-shaped cells (H) to cell-wall-deficient",
    "antibiotic-tolerant spherical cells (S), coupled to nutrient-limited",
    "growth (N) and first-order plus irreversible PBP-binding antibiotic decay",
    "(A). Parameter set Theta2 (population recovery): faster antibiotic",
    "depletion (alpha = 5.5e-6 /min, rho_tilde = 8.2e-3 ug/(mL*min) per OD)",
    "predicting post-antibiotic bacterial regrowth at 2 ug/mL meropenem and",
    "eradication at higher concentrations (4-200 ug/mL). Sibling model:",
    "Spalding_2018_meropenem_elimination_qsp (parameter set Theta1, predicting",
    "elimination across all tested concentrations).",
    sep = " "
  )
  reference <- paste(
    "Spalding C, Keen E, Smith DJ, Krachler A-M, Jabbari S.",
    "Mathematical modelling of the antibiotic-induced morphological",
    "transition of Pseudomonas aeruginosa. PLoS Comput Biol.",
    "2018;14(2):e1006012. doi:10.1371/journal.pcbi.1006012.",
    "PMID: 29481562. PMCID: PMC5843380.",
    "Structural equations: Model formulation Eqs 2-6 and Eq 1 (OD weighting).",
    "Parameter estimates (Theta2): Results Eq 10 and Table 3.",
    "Initial rod-shaped density H0: Table 4.",
    sep = " "
  )
  vignette <- "Spalding_2018_meropenem_qsp"
  paper_specific_parameters <- c(
    "kmax_transition",
    "bact_rod0",
    "r_growth",
    "r_nutrient",
    "t50",
    "k_bact_spherical_bact_rod"
  )
  units <- list(time = "min", dosing = "ug/mL", concentration = "ug/mL")

  # Declared explicitly because the initial meropenem concentration A0 (ug/mL)
  # is administered directly into the culture-medium `meropenem` state at t = 0.
  dosing <- "meropenem"

  # Mechanistic in-vitro bacterial morphology, antibiotic, and nutrient states
  # from Table 1 and Eqs 2-5 of Spalding 2018. None map onto canonical clinical
  # PK compartment names.
  paper_specific_compartments <- c(
    "bact_rod",
    "bact_spherical",
    "meropenem",
    "nutrient"
  )

  compartmentData <- list(
    bact_rod = list(
      analyte = "Pseudomonas aeruginosa PA1008 rod-shaped (antibiotic-susceptible) cells",
      units = "OD600 (unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_spherical = list(
      analyte = "Pseudomonas aeruginosa PA1008 spherical (cell-wall-deficient, antibiotic-tolerant) cells",
      units = "OD600 (unitless)",
      specimen = "not applicable",
      verified = TRUE
    ),
    meropenem = list(
      analyte = "meropenem",
      units = "ug/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    nutrient = list(
      analyte = "LB broth nutrient proportion remaining",
      units = "fraction",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (Pseudomonas aeruginosa PA1008)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Pseudomonas aeruginosa strain PA1008, a meropenem-susceptible clinical isolate from a hospital burn unit",
    system = "96-well flat-bottom microtitre plate OD600 growth/kill assays (FLUOstar Omega, read every 30 min for 24 h) and LIVE/DEAD BacLight fluorescence microscopy at 1, 6, and 22 h",
    medium = "LB broth, shaking at 200 rpm (27 min between 30-min OD readings)",
    temperature = "37 C",
    duration = "24 h (1440 min; extended simulations to 15000 min)",
    starting_inoculum = "Normalized to OD600 = 0.2 after 1:1 mixing with meropenem dilution (estimated H0 = 0.17 without antibiotic; 0.22-0.24 for Theta2 across 2-200 ug/mL)",
    dose_range = "Data set 1 (parametrisation): 0, 2, 4, 10, 20, 40, 200 ug/mL meropenem (3 biological replicates x 3 technical repeats); Data set 2 (test): 0, 0.5, 1, 5, 10, 50, 100 ug/mL meropenem (1 biological replicate x 3 technical repeats)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Deterministic ODE model fitted in MATLAB using fminsearch (Nelder-Mead)",
      "minimizing mean relative L2 error R = (1/n)*||(H + S/2) - y||_2 / ||y||_2 (Eq 1).",
      "Non-antibiotic parameters (r, r_tilde, phi) were first fitted to the",
      "meropenem-free growth curve (Eq 10, Fig 3) and held constant during the",
      "meropenem fit (Table 3). Because alpha and rho_tilde were unidentifiable",
      "from OD data alone, Latin hypercube sampling identified two representative",
      "parameter sets: Theta2 (this model, population recovery at 2 ug/mL,",
      "R = 3.56e-3, also used for the transition-inhibition sensitivity analysis",
      "in Fig 10) and Theta1 (sibling model",
      "Spalding_2018_meropenem_elimination_qsp, elimination at all tested",
      "concentrations, R = 3.47e-3).",
      sep = " "
    )
  )

  ini({
    # --- Antibiotic-free bacterial growth and natural death (Eq 10, Table 3) ---
    r_growth <- 5.1e-3; label("Growth rate constant of rod-shaped bacteria (1/min)") # Eq 10 and Table 3: r = 5.1e-3 min^-1 (fitted without meropenem, then held constant)
    r_nutrient <- 8.9e-3; label("Nutrient consumption rate constant by rod-shaped bacteria per unit OD (1/min)") # Eq 10 and Table 3: r_tilde = 8.9e-3 OD^-1 min^-1
    kdeath_bact_rod <- 7.8e-6; label("Natural death rate constant of rod-shaped bacteria (1/min)") # Eq 10 and Table 3: phi = 7.8e-6 min^-1

    # --- Meropenem decay: natural first-order and irreversible PBP binding (Table 3, Theta2) ---
    kdeg_meropenem <- 5.5e-6; label("Natural first-order meropenem decay rate constant, Theta2 (1/min)") # Table 3 (Theta2): alpha = 5.5e-6 min^-1 (LHS-selected; unidentifiable from OD alone)
    vmax_binding_meropenem <- 8.2e-3; label("Maximum meropenem decay rate due to irreversible PBP binding per unit OD, Theta2 (ug/(mL*min))") # Table 3 (Theta2): rho_tilde = 8.2e-3 ug mL^-1 OD^-1 min^-1 (LHS-selected; unidentifiable from OD alone)

    # --- Morphological transition and reversion (Table 3) ---
    kmax_transition <- 5.4e-3; label("Maximum transition rate constant from rod-shaped to spherical cells (1/min)") # Table 3: gamma = 5.4e-3 min^-1
    k_bact_spherical_bact_rod <- 1.8e-3; label("Reversion rate constant from spherical to rod-shaped cells (1/min)") # Table 3: delta = 1.8e-3 min^-1
    ec50_transition <- 0.47; label("Meropenem concentration for half-maximal rod-to-spherical transition rate (ug/mL)") # Table 3 and Eqs 2-3: T50 = 0.47 ug mL^-1 (note: Table 2 prose swaps T50/A50 descriptions; Eqs 2-4 and Methods text govern)

    # --- Spherical-cell natural death and antibiotic-induced rod killing (Table 3) ---
    kdeath_bact_spherical <- 1.2e-5; label("Natural death rate constant of spherical bacteria (1/min)") # Table 3: psi = 1.2e-5 min^-1
    kkill_max_meropenem <- 1.7e-3; label("Maximum antibiotic-induced killing rate constant of rod-shaped bacteria (1/min)") # Table 3: rho = 1.7e-3 min^-1
    a50 <- 0.13; label("Meropenem concentration for half-maximal killing and irreversible-binding rate (ug/mL)") # Table 3 and Eqs 2, 4: A50 = 0.13 ug mL^-1 (note: Table 2 prose swaps T50/A50 descriptions; Eqs 2-4 and Methods text govern)

    # --- Initial conditions (Eq 6, Eq 10, Table 4) ---
    # Default H0 = 0.22 is the Table 4 Theta2 estimate for A0 = 2 ug/mL
    # (override via params = c(h0 = 0.17) for A0 = 0 per Eq 10, 0.23 for 4-20 ug/mL, or 0.24 for 40 and 200 ug/mL).
    bact_rod0 <- 0.22; label("Initial rod-shaped bacterial density at 2 ug/mL meropenem, OD600 (unitless)") # Table 4 (Theta2, A0 = 2 ug/mL): H0 = 0.22 OD
    rbase_nutrient <- fixed(1); label("Initial proportion of nutrient remaining (fraction)") # Eq 6: N(0) = 1 by definition as proportion of initial nutrient
  })

  model({
    # Guard against tiny numerical undershoot below 0 near antibiotic or nutrient exhaustion
    abx_pos <- max(meropenem, 0)
    nut_pos <- max(nutrient, 0)

    # Saturable meropenem-driven rates (Eqs 2-4)
    # T50 governs rod-to-spherical transition (Eqs 2-3); A50 governs killing and binding (Eqs 2, 4).
    k_rod_to_sph <- kmax_transition * abx_pos / (ec50_transition + abx_pos)
    k_abx_kill <- kkill_max_meropenem * abx_pos / (a50 + abx_pos)
    k_abx_bind <- vmax_binding_meropenem * abx_pos / (a50 + abx_pos)

    # Coupled ODE system (Eqs 2-5)
    d/dt(bact_rod) <- r_growth * nut_pos * bact_rod -
      k_rod_to_sph * bact_rod +
      k_bact_spherical_bact_rod * bact_spherical -
      k_abx_kill * bact_rod -
      kdeath_bact_rod * bact_rod
    d/dt(bact_spherical) <- k_rod_to_sph * bact_rod -
      k_bact_spherical_bact_rod * bact_spherical -
      kdeath_bact_spherical * bact_spherical
    d/dt(meropenem) <- -kdeg_meropenem * abx_pos - k_abx_bind * bact_rod
    d/dt(nutrient) <- -r_nutrient * nut_pos * bact_rod

    # Initial conditions (Eq 6); meropenem(0) = A0 is dosed into `meropenem` at t = 0
    bact_rod(0) <- bact_rod0
    bact_spherical(0) <- 0
    nutrient(0) <- rbase_nutrient

    # Derived observables (Eq 1, Fig 4, Fig 8, Table 5, Fig 9)
    # Spherical cells contribute half the OD600 absorbance of rod-shaped cells: OD(t) = H(t) + S(t)/2.
    # No statistical residual error is modelled (deterministic MATLAB fminsearch relative-L2 fit).
    od <- bact_rod + bact_spherical / 2
    cells_total <- bact_rod + bact_spherical
    prop_rod <- bact_rod / max(cells_total, 1e-30)
    prop_spherical <- bact_spherical / max(cells_total, 1e-30)
  })
}
