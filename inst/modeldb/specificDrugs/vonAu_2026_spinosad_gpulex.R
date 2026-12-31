vonAu_2026_spinosad_gpulex <- function() {
  description <- paste(
    "Ecotoxicology (amphipod, Gammarus pulex). One-compartment",
    "toxicokinetic model of the organic biocide spinosad (SPI; sum of",
    "spinosyn A and D) in Gammarus pulex exposed through the water medium",
    "(von Au 2026, Environ Sci Technol). Spinosad is eliminated (an",
    "allosteric nicotinic-receptor modulator with minor lipid-partitioning",
    "retention), so a single structure compartment (central, CS) with",
    "waterborne uptake kassim * Cw and first-order elimination kel describes",
    "the data (dCS/dt = kassim * Cw - kel * CS); no irreversible receptor",
    "compartment and no growth dilution are needed. Spinosad is the most",
    "bioconcentrating compound tested (highest uptake rate constant). Total",
    "tissue concentration equals the structure concentration. Fitted",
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
      analyte = "spinosad (spinosyn A + D)",
      units = "umol/kg (whole-body structure concentration, CS)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "amphipod (Gammarus pulex)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "none (aqueous spinosad exposure experiment)",
    dose_range = paste(
      "Waterborne exposure. Long-duration calibration experiment G_3:",
      "measured medium spinosad 0.052-0.082 umol/L (nominal 48 ug/L; the",
      "geometric mean over time is used because of photolytic/hydrolytic",
      "degradation) over a 3-day uptake phase, then clean medium to day 18."
    ),
    regions = "Eawag, Dubendorf, Switzerland (laboratory study)",
    notes = paste(
      "G. pulex collected near Zurich, Switzerland; both sexes, parasite-free",
      "adults. Held at 15 C, 12:12 light-dark. Four individuals per",
      "replicate; replicates sampled through uptake (3 d) and elimination (to",
      "day 18). Spinosad was tested only in G. pulex. Total spinosad is the",
      "sum of spinosyn A and D. Model fitted in MATLAB 2021b with the BYOM",
      "platform (v6.2); R2 = 0.94 (calibration)."
    )
  )

  ini({
    cw_uptake <- fixed(0.0665)
    label("Water spinosad concentration during the uptake phase, Cw (umol/L)") # SI-B3 G_3 medium: start 0.0819, end 0.0515 umol/L (geometric mean over time used)
    tdepur <- fixed(3)
    label("Time of transfer to clean medium (day)") # SI-B3 G_3: 3-day uptake phase

    lkassim <- log(31.8)
    label("Uptake rate constant, ku (L/kg/day)") # Table 1 SPI G. pulex ku = 31.8 (95% CI 27.7-36.5)
    lkel <- log(0.3)
    label("Elimination rate constant, ke (1/day)") # Table 1 SPI G. pulex ke = 0.3 (95% CI 0.3-0.4)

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
