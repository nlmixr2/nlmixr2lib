vonAu_2026_acetamiprid_gpulex <- function() {
  description <- paste(
    "Ecotoxicology (amphipod, Gammarus pulex). Two-compartment",
    "toxicokinetic-receptor model of the neonicotinoid acetamiprid (ACE) in",
    "Gammarus pulex exposed through the water medium (von Au 2026, Environ",
    "Sci Technol). The organism is split into a structure compartment",
    "(central, CS) that exchanges reversibly with the water and an",
    "irreversible membrane-protein receptor compartment (complex, CMP). The",
    "structure takes up drug from the water at rate constant kassim * Cw and",
    "loses it with elimination rate constant kel; ligand binds the",
    "nicotinic-acetylcholine-receptor membrane protein with second-order",
    "association constant k1 (kon) toward a maximum binding capacity bmax and",
    "does not dissociate (koff = 0, irreversible binding), which drives the",
    "elimination-resistant fraction. Total tissue concentration is Ctot =",
    "CS + CMP * FMS. No growth dilution for the field-collected G. pulex.",
    "Fitted deterministically in the BYOM platform (parameter-space explorer,",
    "no between-animal variability or residual error). Intended for",
    "typical-value simulation of whole-body toxicokinetics under a given",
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

  dosing <- character(0)

  covariateData <- list()

  paper_specific_parameters <- c("cw_uptake")

  compartmentData <- list(
    central = list(
      analyte = "acetamiprid",
      units = "umol/kg (structure-compartment concentration, CS)",
      specimen = "tissue",
      verified = TRUE
    ),
    complex = list(
      analyte = "acetamiprid",
      units = "umol/kg membrane protein (receptor-bound concentration, CMP)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "amphipod (Gammarus pulex)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "none (aqueous acetamiprid exposure experiment)",
    dose_range = paste(
      "Waterborne exposure. Long-duration calibration experiment G_1:",
      "measured medium acetamiprid 0.023 umol/L (nominal 5 ug/L) over a",
      "3-day uptake phase, then clean medium to day 14."
    ),
    regions = "Eawag, Dubendorf, Switzerland (laboratory study)",
    notes = paste(
      "G. pulex collected near Zurich, Switzerland; both sexes, parasite-free",
      "adults. Held at 15 C, 12:12 light-dark. Four individuals per",
      "replicate; replicates sampled through uptake (3 d) and elimination (to",
      "day 14). Internal concentrations by online SPE-LC-HRMS/MS. No growth",
      "was observed in field-collected G. pulex. Model fitted in MATLAB 2021b",
      "with the BYOM platform (v6.2); R2 = 0.94 (calibration)."
    )
  )

  ini({
    cw_uptake <- fixed(0.0229)
    label("Water acetamiprid concentration during the uptake phase, Cw (umol/L)") # SI-B1 G_1 medium: start 0.0231, end 0.0228 umol/L
    tdepur <- fixed(3)
    label("Time of transfer to clean medium (day)") # SI-B1 G_1: 3-day uptake phase

    lkassim <- log(4.3)
    label("Uptake rate constant, ku (L/kg/day)") # Table 1 ACE G. pulex ku = 4.3 (95% CI 3.3-6.0)
    lkel <- log(5.0)
    label("Elimination rate constant, ke (1/day)") # Table 1 ACE G. pulex ke = 5.0 (95% CI 3.0-10.8)
    lbmax <- log(18.2)
    label("Maximum receptor binding capacity, Bmax (umol/kg)") # Table 1 ACE G. pulex Bmax = 18.2 (95% CI 16.2-20.7)

    addSd <- fixed(0)
    label("Additive residual SD; not reported, deterministic BYOM fit (umol/kg)") # not reported in von Au 2026
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)
    bmax <- exp(lbmax)

    k1 <- 200 # kon = 200 kg/umol/day, fixed to the Raths et al. default (Table 1)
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
