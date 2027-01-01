Raths_2023_thiacloprid <- function() {
  description <- paste(
    "Ecotoxicology (freshwater amphipod, Gammarus pulex). Two-compartment",
    "toxicokinetic-receptor model of the neonicotinoid thiacloprid in live",
    "adult gammarids exposed through the water (Raths 2023). Thiacloprid",
    "enters a structure compartment from the water (ku * Cw) and leaves it",
    "by first-order elimination (ke); from the structure it binds",
    "irreversibly (koff = 0) to a saturable membrane-protein (MP)",
    "compartment that holds the nicotinic acetylcholine receptors",
    "(second-order association kon, capacity Bmax). The MP compartment is",
    "1% of the structure weight (FMS), so the total body concentration is",
    "Cstructure + FMS * CMP and saturates at FMS * Bmax = 0.25 umol/kg,",
    "the elimination-resistant fraction. The water concentration, its",
    "depuration-phase value and the transfer time are exposure-scenario",
    "inputs, not estimates; the defaults reproduce kinetic experiment I",
    "(50 ug/L for 2 days, then clean water). Fitted to the replicate total",
    "concentrations with the BYOM parameter-space explorer; no",
    "between-animal variability or residual error was reported."
  )
  reference <- paste(
    "Raths J, Schinz L, Mangold-Doring A, Hollender J. Elimination",
    "Resistance: Characterizing Multi-compartment Toxicokinetics of the",
    "Neonicotinoid Thiacloprid in the Amphipod Gammarus pulex Using",
    "Bioconcentration and Receptor-Binding Assays. Environ Sci Technol.",
    "2023;57(24):8890-8901. doi:10.1021/acs.est.3c01891. Model code:",
    "https://github.com/NikaGoldring/TK-receptor (BYOM 6.2, MATLAB)."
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
    species = "freshwater amphipod (Gammarus pulex, adult, field-collected)",
    n_studies = 1,
    disease_state = "none (waterborne thiacloprid exposure experiments)",
    dose_range = paste(
      "Water concentrations 0.05-5000 ug/L thiacloprid (0.0002-20 umol/L)",
      "for 2-20 days, then clean water for 2-8 days; calibration used the",
      "constant exposures 0.05, 0.5, 5, 50 and 1500 ug/L (Table 1",
      "experiments I-III)"
    ),
    regions = "Switzerland (creek near Zurich; laboratory study at Eawag)",
    notes = paste(
      "Gammarids were collected from the Monchaltdorfer Aa, acclimated in",
      "artificial pond water at 15.5 degC, and sampled as pools of 4",
      "animals per replicate (2-3 replicates per time point). Lipid content",
      "0.7 +/- 0.2% and membrane-protein content 1.0 +/- 0.1% of wet",
      "weight. Concentrations are on a wet-weight basis (dry weight = wet",
      "weight / 5.4). The model was calibrated in MATLAB 2021b with BYOM",
      "6.2 on square-root-transformed total concentrations and validated",
      "against the 500 and 5000 ug/L constant exposures and the 5 and 50",
      "ug/L three-pulse exposures."
    )
  )

  ini({
    # Exposure-scenario inputs. The defaults reproduce kinetic experiment I
    # (Table 1, I): 50 ug/L for 2 days, then clean water. Override them to
    # simulate another exposure.
    cfood_uptake <- fixed(0.2206)
    label("Thiacloprid concentration in the water during the uptake phase, Cw (umol/L)") # Model code byom_TK_receptor_calibration.m, Cw1 scenario 4 '50 ug/L (TK-main)' = 0.2206 uM (measured; Table 1 nominal 50 ug/L = 200 nM)
    cfood_depur <- fixed(0)
    label("Thiacloprid concentration in the water during the elimination phase (umol/L)") # Model code Cw1 scenario 4 = 0 after day 2; elimination medium below LOQ (Results, 'Exposure Medium')
    tdepur <- fixed(2)
    label("Time of transfer to clean water (day)") # Table 1, experiment I, exposure 2 d

    # TK-receptor model (Table 3; Table S11 for the unrounded kon).
    lkassim <- log(10.6)
    label("Uptake rate constant from water into the structure compartment, ku (L/kg/day)") # Table 3 and Table S11, ku = 10.6 L kg_structure^-1 d^-1
    lkel <- log(5.2)
    label("Elimination rate constant from the structure compartment, ke (1/day)") # Table 3 and Table S11, ke = 5.2 d^-1
    lkon <- log(199.6)
    label("Association rate constant of the ligand-receptor complex, kon (kg/umol/day)") # Table S11, kon = 199.6 kg_structure umol^-1 d^-1 (Table 3 prints 200; upper boundary of the parameter-space explorer)
    koff <- fixed(0)
    label("Dissociation rate constant of the ligand-receptor complex, koff (1/day)") # Table 3, koff = 0 fixed (irreversible binding)
    lbmax <- log(25.0)
    label("Maximal binding capacity of the membrane-protein compartment, Bmax; per kg membrane protein (umol/kg)") # Table 3, Bmax = 25.0 umol kg_MP^-1 (Table S11: 25.00)
    fvol_membrane_protein <- fixed(0.01)
    label("Membrane-protein to structure weight ratio, FMS; kg membrane protein per kg structure (fraction)") # Eq. 6 text and Figure 3 caption, FMS = 0.01 kg_MP kg_structure^-1 (measured MP content 1.0%)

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
