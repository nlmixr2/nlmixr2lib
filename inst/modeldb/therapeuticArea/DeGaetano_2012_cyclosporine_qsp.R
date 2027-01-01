DeGaetano_2012_cyclosporine_qsp <- function() {
  description <- paste(
    "QSP. De Gaetano 2012 quantitative systems pharmacology model of the",
    "cellular immune response to solid-organ allograft transplantation and",
    "its control by a single immunosuppressant (a calcineurin inhibitor such",
    "as cyclosporine). Eleven ODEs: six antigen species and their four",
    "antigen-specific T-lymphocyte populations, plus the immunosuppressant.",
    "A generic environmental antigen (E) and its T-cells (Ce) sit at a",
    "pre-transplant equilibrium; transplantation at time t_tau injects three",
    "allograft antigen species as impulsive (Dirac) boluses: a regenerating,",
    "indirectly presented antigen (S, logistic self-regeneration) with its",
    "processed form (L) and T-cells (Cl); a non-regenerating, directly",
    "presented antigen (U) with T-cells (Cu); and a non-regenerating,",
    "indirectly presented antigen (Y) with its processed form (Z) and T-cells",
    "(Cz). Each T-cell population undergoes basal production, antigen-driven",
    "clonal expansion, antigen-contact and spontaneous apoptosis. The drug",
    "follows first-order kinetics and acts by exponentially shrinking the",
    "shared clonal-expansion coefficient, so therapy suppresses the whole",
    "T-cell repertoire (graft-specific and environmental alike). The model",
    "was NOT fitted to data: only the maximal clonal-expansion rate kcacF was",
    "measured (a mixed-lymphocyte-reaction experiment); every other parameter",
    "was calibrated by the authors to reproduce physiologically plausible",
    "state time-courses. Deterministic: the source reports no IIV and no",
    "residual-error model. Time is in YEARS.",
    sep = " "
  )
  reference <- paste(
    "De Gaetano A, Micheletti A, Agnelli A, Palumbo P, Reni F, Marra S",
    "(2012). Modeling rejection immunity. Theor Biol Med Model 9:18.",
    "doi:10.1186/1742-4682-9-18. PMCID: PMC3548730.",
    "Model equations from Equations 1-16; parameter values and initial",
    "conditions from Table 2; the drug steady state kappaf/kxf reproduces the",
    "150-350 ng/mL cyclosporine concentrations of the Discussion.",
    sep = " "
  )
  vignette <- "DeGaetano_2012_rejection_immunity"

  # Every state is a paper-mechanistic antigen / T-lymphocyte / drug species;
  # none maps onto a canonical PK compartment role. Names follow the paper's
  # own single/two-letter symbols (Table 1), except that the drug F is renamed
  # "cya" (cyclosporine) because a bare "F" collides with R's FALSE and with
  # rxode2's bioavailability function.
  paper_specific_compartments <- c(
    "E",
    "Ce",
    "S",
    "L",
    "Cl",
    "U",
    "Tcell_U",
    "Y",
    "Z",
    "Cz",
    "cya"
  )

  paper_specific_parameters <- c("Tcell_U0", "Sstar", "kcacF", "k_s_l", "k_Y_Z", "conc_antigen_initial")
  units <- list(
    time = "year",
    dosing = paste(
      "antigen states S, U, Y receive impulsive (Dirac delta) boluses in",
      "ug/L at transplantation; the immunosuppressant cya receives a loading",
      "bolus (kappaf/kxf, ng/mL) plus a continuous infusion (kappaf,",
      "ng/mL/year) that begins at transplantation",
      sep = " "
    ),
    concentration = paste(
      "antigen states (E, S, L, U, Y, Z) in ug/L; T-cell states",
      "(Ce, Cl, Cu, Cz) in 10^3 cells/uL; cya in ng/mL",
      sep = " "
    )
  )

  # The allograft antigen species (S, U, Y) and the immunosuppressant (cya)
  # carry no non-zero initial condition and no source term: they are driven
  # entirely by event-table doses (the impulsive Dirac entries at
  # transplantation and the drug loading bolus plus continuous infusion), so
  # they are declared as dosing compartments.
  dosing <- c("S", "U", "Y", "cya")

  covariateData <- list()

  # What each ODE state holds. Verified against Table 1 (Variables) and
  # Equations 1-16. The two antigen/T-cell amount scales are chosen by the
  # authors so the 10^-3 and 10^3 unit factors in the second-order rate
  # constants cancel against the state values; the tabulated numeric values
  # are therefore used directly in model() with no further scaling.
  compartmentData <- list(
    E = list(
      analyte = "generic environmental antigen",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    Ce = list(analyte = "E-specific T-lymphocytes", units = "10^3 cell/uL", specimen = "whole blood", verified = TRUE),
    S = list(
      analyte = "regenerating allograft antigen, non-processed (indirect presentation)",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    L = list(
      analyte = "regenerating allograft antigen, processed (indirect presentation)",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    Cl = list(analyte = "L-specific T-lymphocytes", units = "10^3 cell/uL", specimen = "whole blood", verified = TRUE),
    U = list(
      analyte = "non-regenerating allograft antigen, directly presented (donor APCs)",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    Tcell_U = list(
      analyte = "U-specific T-lymphocytes",
      units = "10^3 cell/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    Y = list(
      analyte = "non-regenerating allograft antigen, non-processed (indirect presentation)",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    Z = list(
      analyte = "non-regenerating allograft antigen, processed (indirect presentation)",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    ),
    Cz = list(analyte = "Z-specific T-lymphocytes", units = "10^3 cell/uL", specimen = "whole blood", verified = TRUE),
    cya = list(analyte = "immunosuppressant (cyclosporine)", units = "ng/mL", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = paste(
      "Hypothetical adult recipient of a solid-organ allograft (liver,",
      "kidney, pancreas or heart). The model represents the pre-transplant",
      "immune equilibrium, the acute response to transplantation at time",
      "t_tau, and the long-term outcome (rejection, tolerance, or tolerance",
      "at reduced functional tissue mass) under three constant-therapy",
      "scenarios: no drug, moderate drug and high drug.",
      sep = " "
    ),
    dose_range = paste(
      "Three immunosuppressant delivery rates kappaf: 0 (no therapy),",
      "36500 ng/mL/year (moderate, steady state ~100 ng/mL) and",
      "127750 ng/mL/year (high, steady state ~350 ng/mL).",
      sep = " "
    ),
    notes = paste(
      "The model was not fitted to clinical data and no individual-level",
      "subjects exist. The sole experimentally derived parameter is the",
      "maximal T-cell clonal-expansion rate kcacF = 2.92 L/ug/year, measured",
      "by a mixed-lymphocyte-reaction (MLR) experiment on peripheral-blood",
      "mononuclear cells from four healthy donors. All other parameter values",
      "were set by the authors to reproduce physiologically plausible state",
      "time-courses (T-cell concentrations ~750-3600 cells/uL, cyclosporine",
      "150-350 ng/mL). A-priori identifiability was not analysed. Simulations",
      "span 35-60 years of patient life with transplantation at 40 years.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # De Gaetano 2012 Table 2 gives every parameter. The model was NOT fitted
    # to data, so every value is fixed(); only kcacF is experimentally
    # derived (MLR), the rest are author-calibrated. Time is in YEARS.
    #
    # UNIT SCALING (Table 1/2): T-cell states are in 10^3 cells/uL and the
    # second-order C-dependent antigen-elimination constants (kxec..kxzc) are
    # in 10^-3 uL/cell/year; basal lymphocyte production kc is in
    # 10^3 cell/uL/year. These 10^3 / 10^-3 factors cancel, so the tabulated
    # numeric values are used directly in the ODEs (verified: the E/Ce
    # subsystem then equilibrates at Ce ~ 1.1 = Ce0 and every T-cell pool at
    # kc/kxc = 0.3, matching Table 2 initial conditions).
    # =====================================================================

    # --- Environmental antigen E (Eq 1) ---
    kin_antigen <- fixed(1) ; label("Constant environmental antigen entry rate (ug/L/year)")        # Table 2 ke = 1
    kkill_antigen_environmental <- fixed(1.5) ; label("E elimination by Ce, second order (10^-3 uL/cell/year)")   # Table 2 kxec = 1.5 (x10^-3)
    kdeg_antigen_environmental <- fixed(1) ; label("E first-order elimination rate (1/year)")                     # Table 2 kxe = 1

    # --- Regenerating allograft antigen S / L (Eq 3, 4) ---
    kgrow_antigen_regenerating <- fixed(2) ; label("S logistic self-regeneration rate (1/year)")                   # Table 2 ks = 2
    Sstar <- fixed(7) ; label("S carrying capacity (ug/L)")                                # Table 2 S* = 7
    kkill_antigen_regenerating <- fixed(0.15) ; label("S elimination by Cl, second order (10^-3 uL/cell/year)")  # Table 2 kxsc = 0.15 (x10^-3)
    k_s_l <- fixed(1.5) ; label("S to L processing (transfer) rate (1/year)")                # Table 2 kls = 1.5
    kkill_antigen_regenerating_processed <- fixed(0.7) ; label("L elimination by Cl, second order (10^-3 uL/cell/year)")   # Table 2 kxlc = 0.7 (x10^-3)
    kdeg_antigen_regenerating_processed <- fixed(0.7) ; label("L first-order elimination rate (1/year)")                   # Table 2 kxl = 0.7

    # --- Directly presented allograft antigen U (Eq 6) ---
    kkill_antigen_direct <- fixed(0.5) ; label("U elimination by Cu, second order (10^-3 uL/cell/year)")   # Table 2 kxuc = 0.5 (x10^-3)
    kdeg_antigen_direct <- fixed(0.001) ; label("U first-order elimination rate (1/year)")                 # Table 2 kxu = 0.001

    # --- Non-regenerating indirect allograft antigen Y / Z (Eq 8, 9) ---
    kkill_antigen_nonregenerating <- fixed(0.5) ; label("Y elimination by Cz, second order (10^-3 uL/cell/year)")   # Table 2 kxyc = 0.5 (x10^-3)
    kdeg_antigen_nonregenerating <- fixed(0.001) ; label("Y first-order elimination rate (1/year)")                 # Table 2 kxy = 0.001
    k_Y_Z <- fixed(6) ; label("Y to Z processing (transfer) rate (1/year)")                  # Table 2 kzy = 6
    kkill_antigen_nonregenerating_processed <- fixed(1) ; label("Z elimination by Cz, second order (10^-3 uL/cell/year)")     # Table 2 kxzc = 1 (x10^-3)
    kdeg_antigen_nonregenerating_processed <- fixed(1) ; label("Z first-order elimination rate (1/year)")                     # Table 2 kxz = 1

    # --- T-lymphocyte common constants (Eq 2, 5, 7, 10) ---
    kin_tcell <- fixed(0.3) ; label("Basal lymphocyte production (10^3 cell/uL/year)")            # Table 2 kc = 0.3 (x10^3)
    kdeath_tcell <- fixed(1) ; label("T-cell spontaneous (apoptotic) elimination rate (1/year)")    # Table 2 kxc = 1
    kdeath_tcell_environmental <- fixed(1) ; label("Ce elimination by antigen contact with E (L/ug/year)")       # Table 2 kxce = 1
    kdeath_tcell_regenerating <- fixed(0.02) ; label("Cl elimination by antigen contact with S (L/ug/year)")    # Table 2 kxcs = 0.02
    kdeath_tcell_regenerating_processed <- fixed(0.02) ; label("Cl elimination by antigen contact with L (L/ug/year)")    # Table 2 kxcl = 0.02
    kdeath_tcell_direct <- fixed(0.02) ; label("Cu elimination by antigen contact with U (L/ug/year)")    # Table 2 kxcu = 0.02
    kdeath_tcell_nonregenerating <- fixed(0.02) ; label("Cz elimination by antigen contact with Y (L/ug/year)")    # Table 2 kxcy = 0.02
    kdeath_tcell_nonregenerating_processed <- fixed(0.02) ; label("Cz elimination by antigen contact with Z (L/ug/year)")    # Table 2 kxcz = 0.02

    # --- Clonal expansion and drug effect (Eq 11, 16) ---
    kcacF <- fixed(2.92) ; label("Maximal T-cell clonal-expansion rate, MLR-derived (L/ug/year)") # Table 2 kcacF = 2.92; Results: kmax 0.08/day / 10^-5 g/l * 365
    slope_clonal_expansion <- fixed(0.01) ; label("Drug-effect coefficient on clonal expansion (mL/ng)")   # Table 2 lambda = 0.01
    kel <- fixed(365) ; label("Immunosuppressant first-order elimination rate (1/year)")   # Table 2 kxf = 365

    # --- Pre-transplant initial conditions (Table 2). Antigen states S, L, U,
    #     Y, Z and the drug start at 0 (rxode2 default); the nonzero
    #     equilibrium states are set explicitly below in model(). ---
    conc_antigen_initial <- fixed(1.38) ; label("E initial condition (ug/L)")                                # Table 2 E0 = 1.38
    rbase_tcell_environmental <- fixed(1.1) ; label("Ce initial condition (10^3 cell/uL)")                       # Table 2 Ce0 = 1.1
    rbase_tcell_regenerating_processed <- fixed(0.3) ; label("Cl initial condition (10^3 cell/uL)")                       # Table 2 Cl0 = 0.3
    Tcell_U0 <- fixed(0.3) ; label("Cu initial condition (10^3 cell/uL)")                       # Table 2 Cu0 = 0.3
    rbase_tcell_nonregenerating_processed <- fixed(0.3) ; label("Cz initial condition (10^3 cell/uL)")                       # Table 2 Cz0 = 0.3
  })

  model({
    # ===================================================================
    # Drug effect on the shared clonal-expansion coefficient (Eq 16).
    # Before transplant cya = 0 so kcac = kcacF; during therapy increasing
    # drug concentration exponentially shrinks it.
    # ===================================================================
    kcac <- kcacF * exp(-slope_clonal_expansion * cya)

    # ===================================================================
    # Environmental antigen subsystem (Eq 1, 2).
    # ===================================================================
    d/dt(E) <- kin_antigen - kkill_antigen_environmental * Ce * E - kdeg_antigen_environmental * E                                         # Eq 1
    d/dt(Ce) <- kin_tcell + kcac * Ce * E - kdeath_tcell_environmental * E * Ce - kdeath_tcell * Ce                       # Eq 2

    # ===================================================================
    # Regenerating, indirectly presented allograft antigen subsystem
    # (Eq 3, 4, 5). S regenerates logistically toward Sstar; L is its
    # processed form; Cl are the T-cells it primes.
    # ===================================================================
    d/dt(S) <- kgrow_antigen_regenerating * S * (1 - S / Sstar) - kkill_antigen_regenerating * Cl * S                             # Eq 3 (kstau impulse via event)
    d/dt(L) <- k_s_l * S - kkill_antigen_regenerating_processed * Cl * L - kdeg_antigen_regenerating_processed * L                                    # Eq 4
    d/dt(Cl) <- kin_tcell + kcac * Cl * L - kdeath_tcell_regenerating * S * Cl - kdeath_tcell_regenerating_processed * L * Cl - kdeath_tcell * Cl       # Eq 5

    # ===================================================================
    # Non-regenerating, directly presented allograft antigen subsystem
    # (Eq 6, 7). U is injected at transplant and only decays thereafter.
    # ===================================================================
    d/dt(U) <- -kkill_antigen_direct * Tcell_U * U - kdeg_antigen_direct * U                                            # Eq 6 (kutau impulse via event)
    d/dt(Tcell_U) <- kin_tcell + kcac * Tcell_U * U - kdeath_tcell_direct * U * Tcell_U - kdeath_tcell * Tcell_U                       # Eq 7

    # ===================================================================
    # Non-regenerating, indirectly presented allograft antigen subsystem
    # (Eq 8, 9, 10). Y is injected at transplant, processed to Z, which
    # primes Cz.
    # ===================================================================
    d/dt(Y) <- -kkill_antigen_nonregenerating * Cz * Y - kdeg_antigen_nonregenerating * Y                                            # Eq 8 (kytau impulse via event)
    d/dt(Z) <- k_Y_Z * Y - kkill_antigen_nonregenerating_processed * Cz * Z - kdeg_antigen_nonregenerating_processed * Z                                    # Eq 9
    d/dt(Cz) <- kin_tcell + kcac * Cz * Z - kdeath_tcell_nonregenerating * Y * Cz - kdeath_tcell_nonregenerating_processed * Z * Cz - kdeath_tcell * Cz       # Eq 10

    # ===================================================================
    # Immunosuppressant pharmacokinetics (Eq 11, 15). First-order
    # elimination only; the constant delivery rate kf (= kappaf after
    # transplant) enters as a continuous infusion and the loading dose
    # kappaf/kxf as a bolus, both from the event table, so the drug is held
    # at its steady state kappaf/kxf from transplantation onward.
    # ===================================================================
    d/dt(cya) <- -kel * cya                                                         # Eq 11 (kf infusion + loading bolus via event)

    # ===================================================================
    # Pre-transplant initial conditions (Table 2). The S/L/Cl, U/Cu and
    # Y/Z/Cz subsystems start empty of allograft antigen with their T-cells
    # at the basal equilibrium kc/kxc = 0.3; E and Ce start at the tabulated
    # values and relax to the environmental equilibrium before t_tau.
    # ===================================================================
    E(0) <- conc_antigen_initial
    Ce(0) <- rbase_tcell_environmental
    Cl(0) <- rbase_tcell_regenerating_processed
    Tcell_U(0) <- Tcell_U0
    Cz(0) <- rbase_tcell_nonregenerating_processed

    # No residual-error model and no IIV: the model was not fitted to data
    # (Methods: "no formal statistical parameter estimation was attempted"),
    # and the source reports neither inter-individual nor residual variance.
  })
}
