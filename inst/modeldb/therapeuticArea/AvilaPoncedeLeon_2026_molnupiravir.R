AvilaPoncedeLeon_2026_molnupiravir <- function() {
  description <- paste(
    "QSP (preclinical, rhesus macaque). Within-host SARS-CoV-2 viral",
    "dynamics (eclipse + refractory target-cell model) coupled to a",
    "two-compartment oral PK model and a Hill pharmacodynamic model for",
    "molnupiravir, whose lethal-mutagenesis mechanism diverts viral",
    "production to a mutated (PCR-detectable, non-infectious) species.",
    "Nasal-compartment typical values (lung/BAL values in comments).",
    sep = " "
  )
  reference <- paste(
    "Avila-Ponce de Leon U, Esmaeili S, Owens K, Schiffer JT (2026).",
    "Plasma concentrations of nirmatrelvir and molnupiravir required for",
    "inhibition of SARS-CoV-2 replication differ between rhesus macaques",
    "and humans. Antimicrob Agents Chemother 70(9):e00307-26.",
    "doi:10.1128/aac.00307-26.",
    "PD (Emax, Hill, in-vitro EC50) fixed from Esmaeili et al. (2025)",
    "J Clin Invest 135:e192052, doi:10.1172/JCI192052.",
    sep = " "
  )
  vignette <- "AvilaPoncedeLeon_2026_sarscov2_antivirals"
  units <- list(time = "day", dosing = "mg", concentration = "ng/mL")

  paper_specific_compartments <- c("S", "Ecl", "Icell", "Rref", "Vpfu", "Vni", "Vmut")
  paper_specific_parameters <- c("k_central_lung", "prod_virus", "f_virus_infectious", "k_s_rref", "k_rref_s")

  compartmentData <- list(
    depot = list(analyte = "molnupiravir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "molnupiravir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "molnupiravir", units = "mg", specimen = "tissue", verified = TRUE),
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
    disease_state = "SARS-CoV-2 (delta variant) infection, treated with molnupiravir",
    dose_range = "molnupiravir 130 mg/kg orally every 12 h (7 doses), 12 h post-infection to day 3.5",
    notes = paste(
      "Viral dynamics fit to 5 molnupiravir-treated rhesus macaques",
      "(Rosenke 2023, JCI Insight, doi:10.1172/jci.insight.166485);",
      "population viral-dynamic typical values (Table 1) estimated from 43",
      "untreated animals. PK from 8 uninfected macaques dosed 100 mg/kg",
      "(Table S4). The packaged model uses the Table 1 population (typical)",
      "viral-dynamic values. See the vignette.",
      sep = " "
    )
  )

  ini({
    # ---- Two-compartment oral PK (Table S4; all fixed from the PK fit) ----
    ka <- fixed(16.48)    ; label("Absorption rate constant, GI to plasma (1/day)")        # Table S4, molnupiravir
    k_central_lung <- fixed(2.36)    ; label("Transfer rate constant, plasma to lung tissue (1/day)") # Table S4, molnupiravir (kPL)
    k_lung_central <- fixed(0.71)    ; label("Transfer rate constant, lung tissue to plasma (1/day)") # Table S4, molnupiravir (kLP)
    kel <- fixed(13.55)   ; label("Elimination rate constant from plasma (1/day)")         # Table S4, molnupiravir (kcl)
    v_plasma <- fixed(92569.9) ; label("Apparent plasma volume (mL)")                            # Table S4, molnupiravir (Vol)

    # ---- Hill pharmacodynamics (drug drives lethal mutagenesis) -----------
    # Emax and Hill fixed from in-vitro Calu-3 delta data (Esmaeili 2025
    # Supplemental Table 2); in-vivo EC50 estimated in this paper (Table 2 / Fig 8).
    emax <- fixed(1.0)  ; label("Maximum antiviral efficacy (fraction)")  # Esmaeili 2025 Suppl Table 2 (100%)
    hill <- fixed(2.05) ; label("Hill coefficient (unitless)")            # Esmaeili 2025 Suppl Table 2
    ec50 <- 338.84      ; label("In-vivo plasma EC50 for viral inhibition (ng/mL)")  # Table 2, NHP nasal = 10^2.53 (lung/BAL = 10^2.1 = 125.89)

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
    # ---- PK: two-compartment oral (amounts in mg; vol in mL) --------------
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot + k_lung_central * peripheral1 - (kel + k_central_lung) * central
    d/dt(peripheral1) <- k_central_lung * central - k_lung_central * peripheral1
    Cp <- central / v_plasma * 1e6  # plasma concentration, ng/mL

    # ---- PD: Hill efficacy driving mutagenesis ----------------------------
    eff <- emax * Cp^hill / (Cp^hill + ec50^hill)

    # ---- Within-host viral dynamics (eclipse + refractory + mutated virus) -
    # Molnupiravir diverts a fraction eff of production into mutated,
    # non-infectious virus (Vmut, still PCR-detectable); the remaining
    # (1 - eff) splits into infectious (mu) and non-infectious (1 - mu).
    # Vpfu is cleared at the free-virus rate cvir (authors' selected model;
    # see the vignette Errata re: the displayed delta*Vpfu equation).
    d/dt(S) <- -kinfect * Vpfu * S - k_s_rref * Icell * S + k_rref_s * Rref
    d/dt(Ecl) <- kinfect * Vpfu * S - ktr_eclipse * Ecl
    d/dt(Icell) <- ktr_eclipse * Ecl - kdeath_infected * Icell
    d/dt(Rref) <- k_s_rref * Icell * S - k_rref_s * Rref
    d/dt(Vpfu) <- (1 - eff) * f_virus_infectious * prod_virus * Icell - kel_virus * Vpfu
    d/dt(Vni) <- (1 - eff) * (1 - f_virus_infectious) * prod_virus * Icell - kel_virus * Vni
    d/dt(Vmut) <- eff * prod_virus * Icell - kel_virus * Vmut

    # ---- Initial conditions (time 0 = intranasal infection) ---------------
    S(0) <- 2.6e6
    Ecl(0) <- 10
    Vni(0) <- 97

    # ---- Observations: total viral RNA (PCR) and infectious virus (TCID50) -
    # Total PCR-detected RNA includes the drug-mutated species.
    log10_viral_load <- log10(Vni + Vpfu + Vmut)
    log10_infectious_virus <- log10(Vpfu)
    log10_viral_load ~ add(addSd_log10_viral_load)
  })
}
