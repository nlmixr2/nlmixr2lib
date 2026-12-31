AvilaPoncedeLeon_2026_nirmatrelvir_molnupiravir <- function() {
  description <- paste(
    "QSP (preclinical, rhesus macaque). Within-host SARS-CoV-2 viral",
    "dynamics (eclipse + refractory target-cell model) under combination",
    "nirmatrelvir + molnupiravir therapy: two parallel two-compartment oral",
    "PK models drive two Hill pharmacodynamic effects -- nirmatrelvir blocks",
    "viral production and molnupiravir diverts production to a mutated",
    "(PCR-detectable, non-infectious) species. Nasal-compartment typical",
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
    "Nat Commun 15:5478 (nirmatrelvir) and Esmaeili et al. (2025)",
    "J Clin Invest 135:e192052 (molnupiravir).",
    sep = " "
  )
  vignette <- "AvilaPoncedeLeon_2026_sarscov2_antivirals"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  paper_specific_compartments <- c(
    "depot_nir",
    "central_nir",
    "peripheral1_nir",
    "depot_mol",
    "central_mol",
    "peripheral1_mol",
    "S",
    "Ecl",
    "Icell",
    "Rref",
    "Vpfu",
    "Vni",
    "Vmut"
  )
  paper_specific_parameters <- c(
    "k_central_lung_mol",
    "k_central_lung_nir",
    "prod_virus",
    "f_virus_infectious",
    "k_s_rref",
    "k_rref_s"
  )

  dosing <- c("depot_nir", "depot_mol")

  compartmentData <- list(
    depot_nir = list(analyte = "nirmatrelvir", units = "mg", specimen = "administration site", verified = TRUE),
    central_nir = list(analyte = "nirmatrelvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_nir = list(analyte = "nirmatrelvir", units = "mg", specimen = "tissue", verified = TRUE),
    depot_mol = list(analyte = "molnupiravir", units = "mg", specimen = "administration site", verified = TRUE),
    central_mol = list(analyte = "molnupiravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_mol = list(analyte = "molnupiravir", units = "mg", specimen = "tissue", verified = TRUE),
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
    ),
    Vmut = list(
      analyte = "SARS-CoV-2 drug-mutated non-infectious virus",
      units = "PFU/mL",
      specimen = "epithelial lining fluid",
      verified = FALSE
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 5,
    n_studies = 1,
    disease_state = "SARS-CoV-2 (delta variant) infection, treated with nirmatrelvir + molnupiravir",
    dose_range = "nirmatrelvir 20 mg/kg + molnupiravir 130 mg/kg orally every 12 h (7 doses), 12 h post-infection to day 3.5",
    notes = paste(
      "Combination validation fit (Fig 9) to 5 dually-treated rhesus",
      "macaques (Rosenke 2023, JCI Insight, doi:10.1172/jci.insight.166485)",
      "using the population PK-PD parameters of both drugs and the Table 1",
      "population viral-dynamic typical values.",
      sep = " "
    )
  )

  ini({
    # ---- Nirmatrelvir two-compartment oral PK (Table S4; fixed) -----------
    ka_nir <- fixed(57.89)    ; label("Nirmatrelvir absorption rate constant (1/day)")           # Table S4
    k_central_lung_nir <- fixed(2.81)    ; label("Nirmatrelvir plasma-to-lung transfer rate (1/day)")       # Table S4 (kPL)
    k_lung_central_nir <- fixed(1.21)    ; label("Nirmatrelvir lung-to-plasma transfer rate (1/day)")       # Table S4 (kLP)
    kel_nir <- fixed(30.81)   ; label("Nirmatrelvir elimination rate constant (1/day)")          # Table S4 (kcl)
    v_plasma_nir <- fixed(25058.3) ; label("Nirmatrelvir apparent plasma volume (mL)")                # Table S4 (Vol)

    # ---- Molnupiravir two-compartment oral PK (Table S4; fixed) -----------
    ka_mol <- fixed(16.48)    ; label("Molnupiravir absorption rate constant (1/day)")           # Table S4
    k_central_lung_mol <- fixed(2.36)    ; label("Molnupiravir plasma-to-lung transfer rate (1/day)")       # Table S4 (kPL)
    k_lung_central_mol <- fixed(0.71)    ; label("Molnupiravir lung-to-plasma transfer rate (1/day)")       # Table S4 (kLP)
    kel_mol <- fixed(13.55)   ; label("Molnupiravir elimination rate constant (1/day)")          # Table S4 (kcl)
    v_plasma_mol <- fixed(92569.9) ; label("Molnupiravir apparent plasma volume (mL)")                # Table S4 (Vol)

    # ---- Hill pharmacodynamics for each drug (nasal in-vivo EC50) ---------
    emax_nir <- fixed(0.999) ; label("Nirmatrelvir maximum efficacy (fraction)")  # Esmaeili 2024 Table S4
    hill_nir <- fixed(3.16)  ; label("Nirmatrelvir Hill coefficient (unitless)")  # Esmaeili 2024 Table S4
    ec50_nir <- 100.93       ; label("Nirmatrelvir in-vivo plasma EC50 (ng/mL)")  # Table 2, NHP nasal = 10^2.004 (lung = 10^1.78 = 60.26)
    emax_mol <- fixed(1.0)   ; label("Molnupiravir maximum efficacy (fraction)")  # Esmaeili 2025 Suppl Table 2
    hill_mol <- fixed(2.05)  ; label("Molnupiravir Hill coefficient (unitless)")  # Esmaeili 2025 Suppl Table 2
    ec50_mol <- 338.84       ; label("Molnupiravir in-vivo plasma EC50 (ng/mL)")  # Table 2, NHP nasal = 10^2.53 (lung = 10^2.1 = 125.89)

    # ---- Within-host viral dynamics (Table 1, nasal typical values) --------
    kinfect <- 0.00123027 ; label("Viral infectivity rate (mL/PFU/day)")       # Table 1 nasal = 10^-2.91 (lung = 10^-2.14 = 0.00724436)
    kdeath_infected <- 2.96      ; label("Productively infected cell death rate (1/day)")      # Table 1 nasal (lung = 3.07)
    f_virus_infectious <- 0.0075       ; label("Infectious fraction of produced virus (fraction)")   # Table 1 nasal (lung = 0.018)
    prod_virus <- 63.0957    ; label("Viral production rate per infected cell (1/day)")     # Table 1 nasal = 10^1.8 (lung = 10^1.26 = 18.197)
    k_s_rref <- 2.34423e-5  ; label("Rate of conversion of susceptible to refractory cells (1/cell/day)")  # Table 1 nasal = 10^-4.63 (lung = 10^-4.34 = 4.57088e-5)
    k_rref_s <- 0.0114815   ; label("Rate of reversion of refractory to susceptible cells (1/day)")  # Table 1 nasal = 10^-1.94 (lung = 10^-1.98 = 0.0104713)
    ktr_eclipse <- fixed(4)   ; label("Eclipse-to-productive transition rate (1/day)")      # Methods, fixed
    kel_virus <- fixed(15)  ; label("Free-virus clearance rate (1/day)")                  # Methods, fixed

    # ---- Residual error on the primary observable (log10 total viral RNA) ----
    addSd_log10_viral_load <- 0.5  ; label("Additive residual error on log10 total viral RNA (log10 PFU/mL)")   # not reported; nominal
  })

  model({
    # ---- Nirmatrelvir PK (amounts in mg; vol in mL) -----------------------
    d/dt(depot_nir) <- -ka_nir * depot_nir
    d/dt(central_nir) <- ka_nir * depot_nir + k_lung_central_nir * peripheral1_nir - (kel_nir + k_central_lung_nir) * central_nir
    d/dt(peripheral1_nir) <- k_central_lung_nir * central_nir - k_lung_central_nir * peripheral1_nir
    Cp_nir <- central_nir / v_plasma_nir * 1e6  # ng/mL

    # ---- Molnupiravir PK --------------------------------------------------
    d/dt(depot_mol) <- -ka_mol * depot_mol
    d/dt(central_mol) <- ka_mol * depot_mol + k_lung_central_mol * peripheral1_mol - (kel_mol + k_central_lung_mol) * central_mol
    d/dt(peripheral1_mol) <- k_central_lung_mol * central_mol - k_lung_central_mol * peripheral1_mol
    Cp_mol <- central_mol / v_plasma_mol * 1e6  # ng/mL

    # ---- Hill efficacies --------------------------------------------------
    effp <- emax_nir * Cp_nir^hill_nir / (Cp_nir^hill_nir + ec50_nir^hill_nir)  # nirmatrelvir: blocks production
    effm <- emax_mol * Cp_mol^hill_mol / (Cp_mol^hill_mol + ec50_mol^hill_mol)  # molnupiravir: mutagenesis

    # ---- Within-host viral dynamics ---------------------------------------
    # Nirmatrelvir reduces total production by (1 - effp); molnupiravir
    # diverts a fraction effm of production into mutated virus, and the
    # remainder splits into infectious (mu) and non-infectious (1 - mu).
    # Vpfu is cleared at the free-virus rate cvir (authors' selected model;
    # see the vignette Errata). The monotherapy infectious/non-infectious
    # split (Vpfu <- mu) is kept; the paper's combination display swaps mu
    # between the two virus states, an apparent typo (see Errata).
    d/dt(S) <- -kinfect * Vpfu * S - k_s_rref * Icell * S + k_rref_s * Rref
    d/dt(Ecl) <- kinfect * Vpfu * S - ktr_eclipse * Ecl
    d/dt(Icell) <- ktr_eclipse * Ecl - kdeath_infected * Icell
    d/dt(Rref) <- k_s_rref * Icell * S - k_rref_s * Rref
    d/dt(Vpfu) <- (1 - effm) * (1 - effp) * f_virus_infectious * prod_virus * Icell - kel_virus * Vpfu
    d/dt(Vni) <- (1 - effm) * (1 - effp) * (1 - f_virus_infectious) * prod_virus * Icell - kel_virus * Vni
    d/dt(Vmut) <- effm * prod_virus * Icell - kel_virus * Vmut

    # ---- Initial conditions (time 0 = intranasal infection) ---------------
    S(0) <- 2.6e6
    Ecl(0) <- 10
    Vni(0) <- 97

    # ---- Observations -----------------------------------------------------
    log10_viral_load <- log10(Vni + Vpfu + Vmut)
    log10_infectious_virus <- log10(Vpfu)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
