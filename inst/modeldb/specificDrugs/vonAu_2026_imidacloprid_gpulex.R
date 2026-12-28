vonAu_2026_imidacloprid_gpulex <- function() {
  description <- paste(
    "Ecotoxicology (amphipod, Gammarus pulex). Two-compartment",
    "toxicokinetic-receptor model of the neonicotinoid imidacloprid (IMI)",
    "in Gammarus pulex exposed through the water medium (von Au 2026, Environ",
    "Sci Technol). The organism is split into a structure compartment",
    "(central, CS) that exchanges reversibly with the water and an",
    "irreversible membrane-protein receptor compartment (complex, CMP). The",
    "structure takes up drug from the water at rate constant kassim * Cw and",
    "loses it with elimination rate constant kel; ligand binds the",
    "nicotinic-acetylcholine-receptor membrane protein with second-order",
    "association constant k1 (kon) toward a maximum binding capacity bmax and",
    "does not dissociate (koff = 0, irreversible binding), which drives the",
    "elimination-resistant fraction. Total tissue concentration is Ctot =",
    "CS + CMP * FMS, where FMS scales the membrane-protein volume to the",
    "structure volume. No growth dilution for the field-collected G. pulex.",
    "Fitted deterministically in the BYOM platform (parameter-space explorer,",
    "no between-animal variability or residual error). The model is intended",
    "for typical-value simulation of whole-body toxicokinetics under a given",
    "water-exposure scenario."
  )
  reference <- paste(
    "von Au C, Madea N, Raths J, Hollender J. Receptor Binding Drives",
    "Toxicokinetic Processes: Insights from Two Amphipod Species Exposed to",
    "Insecticides Targeting the Nicotinic Acetylcholine Receptor. Environ Sci",
    "Technol. 2026. doi:10.1021/acs.est.6c08872. Model structure and the kon",
    "default (200) follow Raths J et al. Environ Sci Technol. 2023;57:8428."
  )
  vignette <- "vonAu_2026_insecticide_toxicokinetics"
  units <- list(
    time = "day",
    dosing = "none (exposure enters through the water-concentration input cw_uptake)",
    concentration = "umol/kg"
  )

  # There is no dose: the insecticide enters through the water-concentration
  # input cw_uptake while t <= tdepur, and both states start at zero
  # (unexposed controls were free of the insecticide at t0).
  dosing <- character(0)

  covariateData <- list()

  paper_specific_parameters <- c("cw_uptake")

  compartmentData <- list(
    central = list(
      analyte = "imidacloprid",
      units = "umol/kg (structure-compartment concentration, CS)",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "imidacloprid",
      units = "umol/kg membrane protein (receptor-bound concentration, CMP)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "amphipod (Gammarus pulex)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "none (aqueous imidacloprid exposure experiment)",
    dose_range = paste(
      "Waterborne exposure. Long-duration calibration experiment G_1:",
      "measured medium imidacloprid 0.041-0.043 umol/L (nominal 10 ug/L)",
      "over a 3-day uptake phase, then clean medium (imidacloprid not",
      "detected) to day 14."
    ),
    regions = "Eawag, Dubendorf, Switzerland (laboratory study)",
    notes = paste(
      "G. pulex collected near Zurich, Switzerland, December 2023-2025; both",
      "sexes, parasite-free adults. Held at 15 C, 12:12 light-dark. Four",
      "individuals per replicate; duplicate/triplicate replicates sampled",
      "through uptake (3 d) and elimination (to day 14). Internal",
      "concentrations by online SPE-LC-HRMS/MS. Calibrated on the",
      "long-duration experiment and validated on a shorter two-time-point",
      "experiment at a second concentration. Model fitted in MATLAB 2021b",
      "with the BYOM platform (v6.2); R2 = 0.96 (calibration)."
    )
  )

  ini({
    # Water-exposure scenario inputs (long-duration calibration experiment
    # G_1, SI-B1). Measured, not fitted; override to simulate another
    # exposure.
    cw_uptake <- fixed(0.0417)
    label("Water imidacloprid concentration during the uptake phase, Cw (umol/L)") # SI-B1 G_1 medium: start 0.0408, end 0.0426 umol/L
    tdepur <- fixed(3)
    label("Time of transfer to clean medium (day)") # SI-B1 G_1: 3-day uptake phase

    # Fitted toxicokinetic parameters (Table 1, best fit, G. pulex at 15 C).
    lkassim <- log(3.0)
    label("Uptake rate constant, ku (L/kg/day)") # Table 1 IMI G. pulex ku = 3.0 (95% CI 2.6-3.6)
    lkel <- log(1.7)
    label("Elimination rate constant, ke (1/day)") # Table 1 IMI G. pulex ke = 1.7 (95% CI 1.2-2.5)
    lbmax <- log(29.8)
    label("Maximum receptor binding capacity, Bmax (umol/kg)") # Table 1 IMI G. pulex Bmax = 29.8 (95% CI 27.1-32.5)

    addSd <- fixed(0)
    label("Additive residual SD; not reported, deterministic BYOM fit (umol/kg)") # not reported in von Au 2026
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)
    bmax <- exp(lbmax)

    # Fixed structural inputs (not fitted in this model).
    # k1 (kon): second-order association rate constant, set to the Raths 2023
    # default because association is quasi-instantaneous relative to uptake.
    k1 <- 200 # kon = 200 kg/umol/day, fixed to the Raths et al. default (Table 1)
    # FMS: membrane-protein volume fraction (kg membrane protein per kg
    # structure), density assumption 1 kg/L.
    fms <- 0.008 # FMS = 0.008 kgMP/kgStructure, G. pulex (Methods, eq 1)
    # koff = 0 (irreversible receptor binding): dissociation term omitted.
    # No growth dilution for field-collected G. pulex (g = 0).

    # Water exposure: constant during uptake, zero after transfer to clean
    # medium (measured medium was constant to <6% through uptake and not
    # detected during elimination).
    cw <- cw_uptake
    if (t > tdepur) {
      cw <- 0
    }

    # Receptor binding flux (eq 2); (bmax - complex) guarded >= 0 per the
    # eq 2 constraint. Irreversible, so the bound ligand only accumulates.
    bindflux <- k1 * central * max(bmax - complex, 0)
    d/dt(complex) <- bindflux
    # Structure compartment (eq 3): uptake from water, first-order
    # elimination, and the binding flux carried into the receptor
    # compartment (scaled by FMS back to the structure volume).
    d/dt(central) <- kassim * cw - kel * central - bindflux * fms

    # Total tissue concentration (eq 1).
    Cc <- central + complex * fms
    Cc ~ add(addSd)
  })
}
