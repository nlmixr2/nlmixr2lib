Shinohara_2017_nickelOxide_dissolution <- function() {
  description <- paste(
    "In vitro. Reversible first-order dissolution model for nickel oxide",
    "(NiO) nanomaterials suspended in artificial biological fluids. Solid",
    "NiO dissolves to Ni ion at rate k_dis and re-precipitates at rate",
    "k_sol, so the dissolved fraction approaches the equilibrium",
    "k_dis / (k_dis + k_sol). States are fractions of the total Ni with",
    "solid(0) = 1. Default parameters are the NiO B (wire) in artificial",
    "lysosomal solution fit; all four particle types in six solutions",
    "(saline, pure water, hydrogen peroxide 10 and 200 umol/L, artificial",
    "lysosomal, artificial interstitial / Gamble's) are reproduced in the",
    "vignette.",
    sep = " "
  )
  reference <- paste(
    "Shinohara N, Oshima Y, Kobayashi T, Imatanaka N, Nakai M, Ichinose T,",
    "Sasaki T, Zhang G, Fukui H, Gamo M. Kinetics and dissolution of",
    "intratracheally administered nickel oxide nanomaterials in rats.",
    "Part Fibre Toxicol. 2017;14(1):48. doi:10.1186/s12989-017-0229-x.",
    "PMCID: PMC5706298. Structural model: Equation 1.",
    "Parameter estimates: Table 3.",
    sep = " "
  )
  vignette <- "Shinohara_2017_nickel_oxide_nanomaterials"
  paper_specific_parameters <- c(
    "kdissolution",
    "k_sol"
  )

  units <- list(time = "h", dosing = "fraction", concentration = "fraction")
  # The undissolved solid fraction is the dosed state (solid(0) = 1)
  dosing <- "solid"

  paper_specific_compartments <- c("solid", "ion")

  covariateData <- list()

  compartmentData <- list(
    solid = list(
      analyte = "nickel oxide (undissolved solid)",
      units = "fraction of total Ni",
      specimen = "culture medium",
      verified = TRUE
    ),
    ion = list(
      analyte = "nickel ion (dissolved)",
      units = "fraction of total Ni",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (cell-free artificial biological fluids)",
    n_studies = 1L,
    disease_state = "not applicable (in vitro dissolution assay)",
    notes = paste(
      "2.0 mg/mL NiO suspension (10 mL) mixed with artificial fluid (30 mL)",
      "and shaken at 200 rpm; dissolved Ni ion measured by ICP-MS at 12 time",
      "points over 0.5-216 h after ultrafiltration (50 kDa MWCO). Rate",
      "coefficients fitted by least squares with the Excel solver (Table 3).",
      sep = " "
    )
  )

  ini({
    kdissolution <- fixed(0.18)
    label("Dissolution rate coefficient, solid to ion (1/h)") # Table 3, NiO B in artificial lysosomal solution: k = 0.18
    k_sol <- fixed(0.0092)
    label("Solidification (re-precipitation) rate coefficient, ion to solid (1/h)") # Table 3, NiO B in artificial lysosomal solution: k' = 9.2e-3
  })

  model({
    # Equation 1: Solid <=> ion, forward (dissolution) rate kdissolution, reverse
    # (solidification) rate k_sol. The dissolved fraction `fdis` is the
    # quantity reported as "% dissolved" (Figure 2); at equilibrium it
    # equals kdissolution / (kdissolution + k_sol).
    d/dt(solid) <- -kdissolution * solid + k_sol * ion
    d/dt(ion) <- kdissolution * solid - k_sol * ion

    fdis <- ion
  })
}
