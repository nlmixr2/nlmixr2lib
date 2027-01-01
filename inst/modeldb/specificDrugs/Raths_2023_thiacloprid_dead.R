Raths_2023_thiacloprid_dead <- function() {
  description <- paste(
    "Ecotoxicology (freshwater amphipod, Gammarus pulex, heat-killed).",
    "Two-compartment toxicokinetic-receptor model of the neonicotinoid",
    "thiacloprid refitted to dead (heat-shock inactivated) gammarids to",
    "separate passive from physiologically active uptake (Raths 2023, SI",
    "A10, Table S12). Same structure as Raths_2023_thiacloprid: uptake from",
    "the water into a structure compartment (ku * Cw), first-order",
    "elimination (ke), and irreversible (koff = 0) saturable binding to a",
    "membrane-protein compartment that is 1% of the structure weight",
    "(kon fixed to 200, capacity Bmax). The water concentration, its",
    "depuration-phase value and the transfer time are exposure-scenario",
    "inputs, not estimates; the defaults reproduce the dead-gammarid",
    "experiment (50 ug/L for 2 days, then clean water for 6 days). No",
    "between-animal variability or residual error was reported."
  )
  reference <- paste(
    "Raths J, Schinz L, Mangold-Doring A, Hollender J. Elimination",
    "Resistance: Characterizing Multi-compartment Toxicokinetics of the",
    "Neonicotinoid Thiacloprid in the Amphipod Gammarus pulex Using",
    "Bioconcentration and Receptor-Binding Assays. Environ Sci Technol.",
    "2023;57(24):8890-8901. doi:10.1021/acs.est.3c01891. Parameters from",
    "Supporting Information Table S12."
  )
  vignette <- "Raths_2023_thiacloprid"
  units <- list(
    time = "day",
    dosing = "none (exposure enters through the water-concentration inputs, umol/L)",
    concentration = "umol/kg (wet weight)"
  )

  # There is no dose: thiacloprid enters through the water concentration
  # cfood_uptake / cfood_depur, and both states start at zero.
  dosing <- character(0)

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "thiacloprid",
      units = "umol/kg structure (wet weight); the structure compartment of the organism",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "thiacloprid bound to membrane proteins (nAChR)",
      units = "umol/kg membrane protein",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "freshwater amphipod (Gammarus pulex, adult, field-collected, heat-killed)",
    n_studies = 1,
    disease_state = paste(
      "none; animals heat-shock inactivated (a few seconds at 53 degC)",
      "before a waterborne thiacloprid exposure"
    ),
    dose_range = paste(
      "50 ug/L thiacloprid (measured 0.223-0.234 umol/L) for 2 days, then",
      "clean water for 6 days (shortened from 8 days by disintegration of",
      "the dead animals)"
    ),
    regions = "Switzerland (creek near Zurich; laboratory study at Eawag)",
    notes = paste(
      "Supporting Information A10: run in parallel with kinetic experiment",
      "I in a separate aquarium without aeration or feeding. Sampled in",
      "duplicate pools of 4 animals. kon was fixed to 200 because the",
      "dataset did not support its estimation. Dead animals lost on",
      "average 37% of their weight after 2 days of elimination, which the",
      "authors suggest inflates the late residual concentration."
    )
  )

  ini({
    # Exposure-scenario inputs for the dead-gammarid experiment.
    cfood_uptake <- fixed(0.2283)
    label("Thiacloprid concentration in the water during the uptake phase, Cw (umol/L)") # SI spreadsheet es3c01891_si_001.xlsx sheet '1_Kinetic_(I)', medium 'Dead' uptake start 0.2228 and end 0.2339 umol/L; mean 0.2283
    cfood_depur <- fixed(0)
    label("Thiacloprid concentration in the water during the elimination phase (umol/L)") # SI spreadsheet es3c01891_si_001.xlsx sheet '1_Kinetic_(I)', 'Dead' elimination medium 0.0016 and 0.0008 umol/L, taken as clean water like the live-animal fit
    tdepur <- fixed(2)
    label("Time of transfer to clean water (day)") # SI A10, set-up analogous to Table 1 experiment I, exposure 2 d

    # TK-receptor model refitted to dead gammarids (Table S12, row 'Dead').
    lkassim <- log(5.7)
    label("Uptake rate constant from water into the structure compartment, ku (L/kg/day)") # Table S12, Dead, ku = 5.7 L kg^-1 d^-1
    lkel <- log(3.6)
    label("Elimination rate constant from the structure compartment, ke (1/day)") # Table S12, Dead, ke = 3.6 d^-1
    lkon <- fixed(log(200))
    label("Association rate constant of the ligand-receptor complex, kon (kg/umol/day)") # SI A10 and Table S12 caption, kon fixed to 200 for dead gammarids
    koff <- fixed(0)
    label("Dissociation rate constant of the ligand-receptor complex, koff (1/day)") # Table S11 / Table 3, koff = 0 fixed (irreversible binding)
    lbmax <- log(28.1)
    label("Maximal binding capacity of the membrane-protein compartment, Bmax; per kg membrane protein (umol/kg)") # Table S12, Dead, Bmax = 28.1 umol_MP kg^-1
    fvol_membrane_protein <- fixed(0.01)
    label("Membrane-protein to structure weight ratio, FMS; kg membrane protein per kg structure (fraction)") # Eq. 6 text and Table S11, FMS = 0.01 kg_MP kg_structure^-1 (fixed)

    addSd <- fixed(0)
    label("Additive residual SD; not reported (umol/kg)") # not reported in Raths 2023
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)
    kon <- exp(lkon)
    bmax <- exp(lbmax)

    # Water concentration: a step at the transfer to clean water. Written
    # without an if-block so the value is defined on every solver call.
    cwater <- cfood_uptake * (t <= tdepur) + cfood_depur * (t > tdepur)

    # Eq. 4 with NR = Bmax - CMP (Eq. 5 when koff = 0): binding flux into the
    # membrane-protein compartment, in umol per kg MP per day.
    bind <- kon * central * (bmax - complex) - koff * complex

    # Eq. 6: the structure compartment loses FMS * bind per kg structure.
    d/dt(central) <- kassim * cwater - kel * central - fvol_membrane_protein * bind
    d/dt(complex) <- bind

    # Eq. 7: total tissue concentration (umol/kg wet weight).
    Cstructure <- central
    Cmp <- complex
    Cc <- central + fvol_membrane_protein * complex
    Cc ~ add(addSd)
  })
}
