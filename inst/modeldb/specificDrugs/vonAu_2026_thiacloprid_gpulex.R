vonAu_2026_thiacloprid_gpulex <- function() {
  description <- paste(
    "Ecotoxicology (amphipod, Gammarus pulex). Two-compartment",
    "toxicokinetic-receptor model of the neonicotinoid thiacloprid (THI) in",
    "Gammarus pulex exposed through the water medium (von Au 2026, Environ",
    "Sci Technol; structural parameters from Raths et al. 2023). The organism",
    "is split into a structure compartment (central, CS) that exchanges",
    "reversibly with the water and an irreversible membrane-protein receptor",
    "compartment (complex, CMP). The structure takes up drug from the water",
    "at rate constant kassim * Cw and loses it with elimination rate constant",
    "kel; ligand binds the nicotinic-acetylcholine-receptor membrane protein",
    "with second-order association constant k1 (kon) toward a maximum binding",
    "capacity bmax and does not dissociate (koff = 0, irreversible binding),",
    "which drives the elimination-resistant fraction. Total tissue",
    "concentration is Ctot = CS + CMP * FMS. No growth dilution for the",
    "field-collected G. pulex. Fitted deterministically in the BYOM platform",
    "(parameter-space explorer, no between-animal variability or residual",
    "error). Intended for typical-value simulation of whole-body",
    "toxicokinetics under a given water-exposure scenario."
  )
  reference <- paste(
    "von Au C, Madea N, Raths J, Hollender J. Receptor Binding Drives",
    "Toxicokinetic Processes: Insights from Two Amphipod Species Exposed to",
    "Insecticides Targeting the Nicotinic Acetylcholine Receptor. Environ Sci",
    "Technol. 2026. doi:10.1021/acs.est.6c08872. Thiacloprid G. pulex",
    "calibration data and model parameters from Raths J et al. Environ Sci",
    "Technol. 2023;57:8428."
  )
  vignette <- "vonAu_2026_insecticide_toxicokinetics"
  units <- list(
    time = "day",
    dosing = "none (exposure enters through the water-concentration input cw_uptake)",
    concentration = "umol/kg"
  )

  dosing <- character(0)

  covariateData <- list()

  paper_specific_parameters <- c("cw_uptake")

  compartmentData <- list(
    central = list(
      analyte = "thiacloprid",
      units = "umol/kg (structure-compartment concentration, CS)",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "thiacloprid",
      units = "umol/kg membrane protein (receptor-bound concentration, CMP)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "amphipod (Gammarus pulex)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "none (aqueous thiacloprid exposure experiment)",
    dose_range = paste(
      "Waterborne exposure, calibration data from Raths et al. 2023 at",
      "measured medium thiacloprid tiers of 0.02, 0.21 and 0.22 umol/L.",
      "This model file defaults to the 0.21 umol/L tier over a 3-day uptake",
      "phase, then clean medium to day 14."
    ),
    regions = "Eawag, Dubendorf, Switzerland (laboratory study)",
    notes = paste(
      "G. pulex collected near Zurich, Switzerland; both sexes, parasite-free",
      "adults. Held at 15 C, 12:12 light-dark. The structural parameters are",
      "the Raths et al. 2023 thiacloprid G. pulex fit, re-reported in von Au",
      "2026 Table 1. The association rate constant kon was estimated at the",
      "upper boundary 200 (95% CI 37.6-200) for this compound and fixed to",
      "200 for all other compounds. No growth was observed in field-collected",
      "G. pulex. Model fitted with the BYOM platform; R2 = 0.99 (calibration)."
    )
  )

  ini({
    cw_uptake <- fixed(0.21)
    label("Water thiacloprid concentration during the uptake phase, Cw (umol/L)") # Figure 3 caption: G. pulex THI tiers 0.02, 0.21, 0.22 umol/L (Raths et al.)
    tdepur <- fixed(3)
    label("Time of transfer to clean medium (day)") # Raths et al. G. pulex THI uptake phase

    lkassim <- log(10.6)
    label("Uptake rate constant, ku (L/kg/day)") # Table 1 THI G. pulex ku = 10.6 (95% CI 8.5-13.6)
    lkel <- log(5.2)
    label("Elimination rate constant, ke (1/day)") # Table 1 THI G. pulex ke = 5.2 (95% CI 4.2-6.7)
    lbmax <- log(25.0)
    label("Maximum receptor binding capacity, Bmax (umol/kg)") # Table 1 THI G. pulex Bmax = 25.0 (95% CI 22.7-29.4)

    addSd <- fixed(0)
    label("Additive residual SD; not reported, deterministic BYOM fit (umol/kg)") # not reported in von Au 2026
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)
    bmax <- exp(lbmax)

    # k1 (kon): for thiacloprid in G. pulex kon was estimated at the upper
    # boundary 200 (95% CI 37.6-200); equal to the Raths et al. default used
    # as a fixed value for every other compound.
    k1 <- 200 # kon = 200 kg/umol/day (Table 1 THI G. pulex, estimated at boundary)
    fms <- 0.008 # FMS = 0.008 kgMP/kgStructure, G. pulex (Methods, eq 1)
    # koff = 0 (irreversible receptor binding): dissociation term omitted.
    # No growth dilution for field-collected G. pulex (g = 0).

    cw <- cw_uptake
    if (t > tdepur) {
      cw <- 0
    }

    bindflux <- k1 * central * max(bmax - complex, 0)
    d/dt(complex) <- bindflux
    d/dt(central) <- kassim * cw - kel * central - bindflux * fms

    Cc <- central + complex * fms
    Cc ~ add(addSd)
  })
}
