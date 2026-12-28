vonAu_2026_flupyradifurone_hazteca <- function() {
  description <- paste(
    "Ecotoxicology (amphipod, Hyalella azteca). One-compartment",
    "toxicokinetic model of the butenolide flupyradifurone (FPF) in Hyalella",
    "azteca exposed through the water medium (von Au 2026, Environ Sci",
    "Technol). Unlike the neonicotinoids, flupyradifurone is fully eliminated",
    "(reversible receptor binding), so a single structure compartment",
    "(central, CS) with waterborne uptake kassim * Cw and first-order",
    "elimination kel describes the data (dCS/dt = kassim * Cw - kel * CS);",
    "no irreversible receptor compartment is needed. Total tissue",
    "concentration equals the structure concentration. Fitted",
    "deterministically in the BYOM platform (parameter-space explorer, no",
    "between-animal variability or residual error). Intended for typical-",
    "value simulation of whole-body toxicokinetics under a given water-",
    "exposure scenario."
  )
  reference <- paste(
    "von Au C, Madea N, Raths J, Hollender J. Receptor Binding Drives",
    "Toxicokinetic Processes: Insights from Two Amphipod Species Exposed to",
    "Insecticides Targeting the Nicotinic Acetylcholine Receptor. Environ Sci",
    "Technol. 2026. doi:10.1021/acs.est.6c08872."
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
      analyte = "flupyradifurone",
      units = "umol/kg (whole-body structure concentration, CS)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "amphipod (Hyalella azteca)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "none (aqueous flupyradifurone exposure experiment)",
    dose_range = paste(
      "Waterborne exposure. Long-duration calibration experiment H_1:",
      "measured medium flupyradifurone 0.031-0.032 umol/L (nominal 10 ug/L)",
      "over a 3-day uptake phase, then clean medium to day 18."
    ),
    regions = "Eawag, Dubendorf, Switzerland (laboratory study)",
    notes = paste(
      "H. azteca from a laboratory culture; adult males and females. Held at",
      "21 C, 12:12 light-dark. Ten individuals per replicate; replicates",
      "sampled through uptake (3 d) and elimination (to day 18). A simpler",
      "one-compartment model (no growth term; growth was needed only for the",
      "elimination-resistant neonicotinoids) was selected for this fully",
      "eliminated compound. Validation failed for this experiment (negative",
      "validation R2) because both datasets share a narrow exposure range;",
      "see the vignette. Model fitted in MATLAB 2021b with the BYOM platform",
      "(v6.2); R2 = 0.71 (calibration)."
    )
  )

  ini({
    cw_uptake <- fixed(0.0315)
    label("Water flupyradifurone concentration during the uptake phase, Cw (umol/L)") # SI-B8 H_1 medium: start 0.0320, end 0.0311 umol/L
    tdepur <- fixed(3)
    label("Time of transfer to clean medium (day)") # SI-B8 H_1: 3-day uptake phase

    lkassim <- log(0.8)
    label("Uptake rate constant, ku (L/kg/day)") # Table 1 FPF H. azteca ku = 0.8 (95% CI 0.5-1.2)
    lkel <- log(0.4)
    label("Elimination rate constant, ke (1/day)") # Table 1 FPF H. azteca ke = 0.4 (95% CI 0.2-0.6)

    addSd <- fixed(0)
    label("Additive residual SD; not reported, deterministic BYOM fit (umol/kg)") # not reported in von Au 2026
  })
  model({
    kassim <- exp(lkassim)
    kel <- exp(lkel)

    cw <- cw_uptake
    if (t > tdepur) {
      cw <- 0
    }

    d/dt(central) <- kassim * cw - kel * central

    Cc <- central
    Cc ~ add(addSd)
  })
}
