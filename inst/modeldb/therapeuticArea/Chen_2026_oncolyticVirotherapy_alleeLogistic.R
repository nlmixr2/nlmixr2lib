Chen_2026_oncolyticVirotherapy_alleeLogistic <- function() {
  description <- paste(
    "QSP. Theoretical (no data fit). Unified Allee logistic model of",
    "oncolytic virotherapy: uninfected tumour cells grow by the cubic",
    "logistic-Allee law a * U * (K - U) * (U - theta) with a signed Allee",
    "threshold (positive = strong Allee effect with an extinction threshold,",
    "negative = weak Allee effect), are infected by free virus through the",
    "frequency-dependent incidence tumor * virus / (tumor + infected), and",
    "infected cells lyse first-order to release virus that is cleared",
    "first-order. Reduced nondimensional system: cell densities are scaled by",
    "1e6 cells/mm^3, the virus is on a cell-equivalent (burst-size-scaled)",
    "scale and the infection-rate coefficient is absorbed into the time",
    "scale. Deterministic: no IIV, no residual error, no dosing; the initial",
    "tumour, infected-cell and virus densities are set with",
    "rxSolve(inits = ). Sibling of Chen_2026_oncolyticVirotherapy_alleeGompertz.",
    sep = " "
  )
  reference <- paste(
    "Chen J, Frascoli F, Zhang T. Allee Effect and Oncolytic Virotherapy:",
    "Different Therapeutic Outcomes for Different Tumour Growth.",
    "Bull Math Biol. 2026;88(10):172. doi:10.1007/s11538-026-01746-9.",
    "Equations are model (2) of Section 2; baseline values are from Table 1",
    "and Section 4.",
    sep = " "
  )
  vignette <- "Chen_2026_oncolytic_virotherapy_allee"

  paper_specific_parameters <- c("K", "a", "allee", "klysis", "kvclear")
  units <- list(
    time = "day",
    dosing = "none (no viral injections; initial densities are set with rxSolve(inits = ))",
    concentration = "scaled cell density (1 = 1e6 cells/mm^3); virus on the same cell-equivalent scale"
  )

  covariateData <- list()

  compartmentData <- list(
    tumor = list(
      analyte = "Uninfected tumour cells, U(t)",
      units = "scaled cell density (1 = 1e6 cells/mm^3)",
      specimen = "tumor",
      verified = TRUE
    ),
    infected = list(
      analyte = "Virus-infected tumour cells, I(t)",
      units = "scaled cell density (1 = 1e6 cells/mm^3)",
      specimen = "tumor",
      verified = TRUE
    ),
    virus = list(
      analyte = "Free oncolytic virus, V(t), divided by the viral burst size",
      units = "scaled cell-equivalent density",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "None (theoretical model; no subjects, no data fit)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "Generic solid tumour treated with an oncolytic virus (colorectal tumour doubling times used for calibration)",
    dose_range = "none (no viral injections; the virus is present from its initial density)",
    notes = paste(
      "Theoretical dynamical-systems analysis. Baseline values (Table 1) were",
      "taken from Kim et al. 2011 and Jenner et al. 2018, 2019 after their",
      "reduced nondimensional scaling, with a = m/K so that the logistic and",
      "Gompertz models share an early growth scale; the Allee threshold theta",
      "has no baseline and is a scenario parameter (theta = 10, -60, -0.1,",
      "20.7628 and -20 in the paper's figures).",
      sep = " "
    )
  )

  ini({
    tsmax <- fixed(100); label("Microenvironmental carrying capacity of the tumour, scaled cell density with 1 = 1e6 cells/mm^3 (unitless)") # Table 1 (K = 100)
    allee <- fixed(10); label("Allee threshold theta; positive = strong, negative = weak Allee effect; scaled cell density with 1 = 1e6 cells/mm^3 (unitless)") # Table 1 lists theta as '--' (scenario parameter); 10 = Fig. 7a strong Allee case, matching the Gompertz sibling
    kgrow_logistic <- fixed(0.0001); label("Logistic growth-rate coefficient a (1/day)") # Table 1 (a = 0.0001); Section 4 'a approx m/K = 0.0001'
    klysis <- fixed(0.01); label("Reduced infected-cell lysis rate b (1/day)") # Table 1 (b = 0.01)
    kvclear <- fixed(0.06); label("Extracellular viral clearance rate c (1/day)") # Table 1 (c = 0.06)
  })
  model({
    # Model (2), Section 2. Frequency-dependent incidence: tumor / (tumor +
    # infected) is the uninfected fraction of the tumour-cell population, so
    # infection is bounded by the virus density. At tumor = infected = 0 the
    # incidence is 0/0; it is defined as 0 because tumor = 0 is an invariant
    # plane (the paper's singular 'BRIS' state E0 = (0, 0, 0)).
    cells <- tumor + infected
    infection <- 0
    if (cells > 0) {
      infection <- tumor * virus / cells
    }

    d/dt(tumor) <- kgrow_logistic * tumor * (tsmax - tumor) * (tumor - allee) - infection
    d/dt(infected) <- infection - klysis * infected
    d/dt(virus) <- klysis * infected - kvclear * virus

    # Total tumour burden (uninfected + infected cells).
    tumor_total <- tumor + infected
  })
}
