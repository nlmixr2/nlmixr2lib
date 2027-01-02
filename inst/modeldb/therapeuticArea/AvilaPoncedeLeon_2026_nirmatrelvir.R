AvilaPoncedeLeon_2026_nirmatrelvir <- function() {
  description <- paste(
    "QSP (preclinical, rhesus macaque). Within-host SARS-CoV-2 viral",
    "dynamics (eclipse + refractory target-cell model) coupled to a",
    "two-compartment oral PK model and a Hill pharmacodynamic model for",
    "nirmatrelvir, which blocks viral production. Nasal-compartment typical",
    "values (lung/BAL values in comments).",
    sep = " "
  )
  reference <- paste(
    "Avila-Ponce de Leon U, Esmaeili S, Owens K, Schiffer JT (2026).",
    "Plasma concentrations of nirmatrelvir and molnupiravir required for",
    "inhibition of SARS-CoV-2 replication differ between rhesus macaques",
    "and humans. Antimicrob Agents Chemother 70(9):e00307-26.",
    "doi:10.1128/aac.00307-26.",
    "PD (Emax, Hill, in-vitro EC50) fixed from Esmaeili et al. (2024)",
    "Nat Commun 15:5478, doi:10.1038/s41467-024-49458-9.",
    sep = " "
  )
  vignette <- "AvilaPoncedeLeon_2026_sarscov2_antivirals"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  paper_specific_compartments <- c("S", "Ecl", "Icell", "Rref", "Vpfu", "Vni")
  paper_specific_parameters <- c("k_central_lung", "prod_virus", "f_virus_infectious", "k_s_rref", "k_rref_s")

  compartmentData <- list(
    depot = list(analyte = "nirmatrelvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nirmatrelvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "nirmatrelvir", units = "mg", specimen = "tissue", verified = TRUE),
    S = list(analyte = "susceptible target cells", units = "cells/mL", specimen = "not applicable", verified = TRUE),
    Ecl = list(analyte = "eclipse-infected cells", units = "cells/mL", specimen = "not applicable", verified = TRUE),
    Icell = list(
      analyte = "productively infected cells",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    Rref = list(analyte = "refractory cells", units = "cells/mL", specimen = "not applicable", verified = TRUE),
    Vpfu = list(
      analyte = "SARS-CoV-2 infectious virus (TCID50)",
      units = "PFU/mL",
      specimen = "epithelial lining fluid",
      verified = FALSE
    ),
    Vni = list(
      analyte = "SARS-CoV-2 non-infectious virus",
      units = "PFU/mL",
      specimen = "epithelial lining fluid",
      verified = FALSE
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 5,
    n_studies = 1,
    disease_state = "SARS-CoV-2 (delta variant) infection, treated with nirmatrelvir",
    dose_range = "nirmatrelvir 20 mg/kg orally every 12 h (7 doses), 12 h post-infection to day 3.5",
    notes = paste(
      "Viral dynamics fit to 5 nirmatrelvir-treated rhesus macaques",
      "(Rosenke 2023, JCI Insight, doi:10.1172/jci.insight.166485);",
      "population viral-dynamic typical values (Table 1) estimated from 43",
      "untreated animals. PK from 18 uninfected macaques dosed 20/50/300",
      "mg/kg (Table S4). The treatment fits used individual viral-dynamic",
      "parameters with a shared in-vivo EC50; the packaged model uses the",
      "Table 1 population (typical) viral-dynamic values. See the vignette.",
      sep = " "
    )
  )

  ini({
    # ---- Two-compartment oral PK (Table S4; all fixed from the PK fit) ----
    # GI (depot) -> plasma (central) <-> lung tissue (peripheral1); rates /day.
    ka <- fixed(57.89)    ; label("Absorption rate constant, GI to plasma (1/day)")        # Table S4, nirmatrelvir
    k_central_lung <- fixed(2.81)    ; label("Transfer rate constant, plasma to lung tissue (1/day)") # Table S4, nirmatrelvir (kPL)
    k_lung_central <- fixed(1.21)    ; label("Transfer rate constant, lung tissue to plasma (1/day)") # Table S4, nirmatrelvir (kLP)
    kel <- fixed(30.81)   ; label("Elimination rate constant from plasma (1/day)")         # Table S4, nirmatrelvir (kcl)
    v_plasma <- fixed(25058.3) ; label("Apparent plasma volume (mL)")                            # Table S4, nirmatrelvir (Vol)

    # ---- Hill pharmacodynamics (drug blocks viral production) --------------
    # Emax and Hill fixed from in-vitro Calu-3 delta data (Esmaeili 2024
    # Table S4); in-vivo EC50 estimated in this paper (Table 2 / Fig 8).
    emax <- fixed(0.999) ; label("Maximum antiviral efficacy (fraction)")  # Esmaeili 2024 Table S4 (99.9%)
    hill <- fixed(3.16)  ; label("Hill coefficient (unitless)")            # Esmaeili 2024 Table S4
    ec50 <- 100.93       ; label("In-vivo plasma EC50 for viral inhibition (ng/mL)")  # Table 2, NHP nasal = 10^2.004 (lung/BAL = 10^1.78 = 60.26)

    # ---- Within-host viral dynamics (Table 1, nasal typical values) --------
    # beta, pvir, phi, rho reported on log10 scale; stored back-transformed.
    kinfect <- 0.00123027 ; label("Viral infectivity rate (mL/PFU/day)")       # Table 1 nasal = 10^-2.91 (lung = 10^-2.14 = 0.00724436)
    kdeath_infected <- 2.96      ; label("Productively infected cell death rate (1/day)")      # Table 1 nasal (lung = 3.07)
    f_virus_infectious <- 0.0075       ; label("Infectious fraction of produced virus (fraction)")   # Table 1 nasal (lung = 0.018)
    prod_virus <- 63.0957    ; label("Viral production rate per infected cell (1/day)")     # Table 1 nasal = 10^1.8 (lung = 10^1.26 = 18.197)
    k_s_rref <- 2.34423e-5  ; label("Rate of conversion of susceptible to refractory cells (1/cell/day)")  # Table 1 nasal = 10^-4.63 (lung = 10^-4.34 = 4.57088e-5)
    k_rref_s <- 0.0114815   ; label("Rate of reversion of refractory to susceptible cells (1/day)")  # Table 1 nasal = 10^-1.94 (lung = 10^-1.98 = 0.0104713)
    ktr_eclipse <- fixed(4)   ; label("Eclipse-to-productive transition rate (1/day)")      # Methods, fixed
    kel_virus <- fixed(15)  ; label("Free-virus clearance rate (1/day)")                  # Methods, fixed

    # ---- Residual error on the primary observable (log10 total viral RNA) ----
    # Residual SD is not reported numerically; nominal value for structure.
    addSd_log10_viral_load <- 0.5  ; label("Additive residual error on log10 total viral RNA (log10 PFU/mL)")   # not reported; nominal
  })

  model({
    # ---- PK: two-compartment oral (amounts in mg; vol in mL) --------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k_lung_central * peripheral1 - (kel + k_central_lung) * central
    d/dt(peripheral1) <- k_central_lung * central - k_lung_central * peripheral1
    # Plasma concentration in ng/mL (mg/mL * 1e6).
    Cp <- central / v_plasma * 1e6

    # ---- PD: Hill efficacy blocking viral production ----------------------
    eff <- emax * Cp^hill / (Cp^hill + ec50^hill)

    # ---- Within-host viral dynamics (eclipse + refractory) ----------------
    # Infectious virus (Vpfu) is cleared at the free-virus rate cvir, matching
    # the authors' selected model (Table S1 'Eclipse refractory'; the displayed
    # Methods equation showing a delta*Vpfu clearance is an internal
    # inconsistency -- see the vignette Errata).
    d/dt(S) <- -kinfect * Vpfu * S - k_s_rref * Icell * S + k_rref_s * Rref
    d/dt(Ecl) <- kinfect * Vpfu * S - ktr_eclipse * Ecl
    d/dt(Icell) <- ktr_eclipse * Ecl - kdeath_infected * Icell
    d/dt(Rref) <- k_s_rref * Icell * S - k_rref_s * Rref
    d/dt(Vpfu) <- (1 - eff) * f_virus_infectious * prod_virus * Icell - kel_virus * Vpfu
    d/dt(Vni) <- (1 - eff) * (1 - f_virus_infectious) * prod_virus * Icell - kel_virus * Vni

    # ---- Initial conditions (time 0 = intranasal infection) ---------------
    S(0) <- 2.6e6  # susceptible cells/mL (Methods)
    Ecl(0) <- 10   # eclipse cells (Methods, E(0) = 10)
    Vni(0) <- 97   # initial viral inoculum, RNA copies/mL (fixed; upstream framework)

    # ---- Observations: total viral RNA (PCR) and infectious virus (TCID50) -
    log10_viral_load <- log10(Vni + Vpfu)
    log10_infectious_virus <- log10(Vpfu)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
