StadnickaMichalak_2014_fishcell_tk <- function() {
  description <- paste(
    "In vitro toxicokinetics (RTgill-W1 rainbow trout gill cell line).",
    "Predictive three-compartment (medium, cells, plastic) model of organic",
    "chemical distribution in a 24-well exposure plate (Stadnicka-Michalak",
    "2014). Each compartment exchanges with the medium by first-order uptake",
    "and elimination, dC/dt = kin * Cm - kout * C (Eq. 1). The four rate",
    "constants are predicted from the chemical's log octanol-water partition",
    "coefficient (log KOW) via the paper's empirical regressions (Fig. 3),",
    "so the model predicts the time-course in each compartment for any",
    "non-volatile organic chemical with log KOW between 0.5 and 7 from a",
    "single property. Used by the authors to predict internal effect",
    "concentrations in cells (IEC50) for in vitro-in vivo toxicity",
    "extrapolation. Deterministic least-squares fit; no IIV or residual",
    "error was reported."
  )
  reference <- paste(
    "Stadnicka-Michalak J, Tanneberger K, Schirmer K, Ashauer R.",
    "Measured and modeled toxicokinetics in cultured fish cells and",
    "application to in vitro-in vivo toxicity extrapolation.",
    "PLoS One. 2014;9(3):e92303. doi:10.1371/journal.pone.0092303.",
    "Model equations, the authors' ModelMaker code and the fitted",
    "per-chemical rate constants are in Supporting Information File S1."
  )
  vignette <- "StadnickaMichalak_2014_fishcell_tk"
  paper_specific_parameters <- c(
    "kincell_int",
    "kincell_kow",
    "kinplas_int",
    "kinplas_kow",
    "koutcell_int",
    "koutcell_kow",
    "koutcell_kow2",
    "koutplas_int",
    "koutplas_kow",
    "koutplas_kow2",
    "logkow",
    "mcell",
    "splastic",
    "vmedium"
  )
  units <- list(time = "day", dosing = "ug", concentration = "ug/g")
  dosing <- "medium"

  # No patient-style covariates. The chemical is selected through the fixed
  # log KOW parameter (override logkow to model another chemical), mirroring
  # the exposure-input-as-fixed-parameter pattern of Skip_2014_cadmium.R.
  covariateData <- list()

  # medium / cells / plastic are the three matrices of the in vitro well, not
  # canonical PK compartments; declared so checkModelConventions() does not
  # flag them. The states hold chemical AMOUNT (ug); concentrations are derived
  # in model() using each matrix's size (volume / mass / surface).
  paper_specific_compartments <- c("medium", "cells", "plastic")

  compartmentData <- list(
    medium = list(analyte = "organic chemical", units = "ug", specimen = "culture medium", verified = TRUE),
    cells = list(analyte = "organic chemical", units = "ug", specimen = "tissue", verified = TRUE),
    plastic = list(analyte = "organic chemical", units = "ug", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "in vitro (RTgill-W1 rainbow trout gill cell line)",
    n_subjects = 11,
    n_studies = 1,
    disease_state = "none (in vitro chemical-distribution experiment)",
    dose_range = paste(
      "Single addition of a 14C-labelled organic chemical to the medium of a",
      "24-well plate; nominal medium concentrations 1.3-64 ug/L for the eight",
      "non-volatile calibration chemicals (Table 1). Cells sampled at 0, 1, 2,",
      "4, 8, 16, 24 and 48 h at 19 C."
    ),
    regions = "Switzerland (Eawag, laboratory study)",
    notes = paste(
      "RTgill-W1 cells from rainbow trout (Oncorhynchus mykiss) gills, ~400,000",
      "cells per well forming a confluent monolayer, exposed in L15/ex medium.",
      "The empirical log KOW regressions (Fig. 3B cells, Fig. 3A plastic) were",
      "calibrated on eight non-volatile chemicals spanning log KOW 0.58-6.6",
      "(imidacloprid, dimethoate, carbendazim, malathion, cyproconazole,",
      "propiconazole, pentachlorophenol, cypermethrin); predictions are stated",
      "to apply over log KOW 0.5-7. Volatile chemicals were excluded from the",
      "model (their plastic rate constants were affected by an experimental",
      "artifact), so the headspace compartment is not modelled. Well geometry",
      "(File S1): medium volume 2 mL, cell mass 0.000707 g wet weight, plastic",
      "surface 5.04 cm2. The default logkow is propiconazole (3.72)."
    )
  )

  ini({
    # Chemical selector: the log octanol-water partition coefficient. Override
    # to model another non-volatile organic chemical with log KOW in 0.5-7.
    # Default is propiconazole (log KOW 3.72, Table 1).
    logkow <- fixed(3.72)
    label("Log octanol-water partition coefficient, log KOW (unitless)") # Table 1 (propiconazole)

    # Empirical regressions of log10(rate constant) on log KOW for the CELLS
    # compartment (Fig. 3B caption): log kin = 0.0641 * logKOW + 1.9898;
    # log kout = -0.0447 * (logKOW)^2 + 0.0619 * logKOW + 0.525.
    # kin is reported per kg wet cells (L/(kg*d)); the ODE geometry below uses
    # cell mass in g, so model() divides kin by 1000 to the per-g scale the
    # authors' ModelMaker code uses (File S1 glossary: kin_cell L/(g*d)).
    kincell_int <- fixed(1.9898)
    label("Cells log10 kin intercept vs log KOW (unitless)") # Fig. 3B caption
    kincell_kow <- fixed(0.0641)
    label("Cells log10 kin slope on log KOW (unitless)") # Fig. 3B caption
    koutcell_int <- fixed(0.525)
    label("Cells log10 kout intercept vs log KOW (unitless)") # Fig. 3B caption
    koutcell_kow <- fixed(0.0619)
    label("Cells log10 kout linear term on log KOW (unitless)") # Fig. 3B caption
    koutcell_kow2 <- fixed(-0.0447)
    label("Cells log10 kout quadratic term on log KOW (unitless)") # Fig. 3B caption

    # Empirical regressions for the PLASTIC compartment (Fig. 3A caption):
    # log kin = 0.2602 * logKOW + 0.5385;
    # log kout = -0.0388 * (logKOW)^2 + 0.0272 * logKOW + 0.7982.
    kinplas_int <- fixed(0.5385)
    label("Plastic log10 kin intercept vs log KOW (unitless)") # Fig. 3A caption
    kinplas_kow <- fixed(0.2602)
    label("Plastic log10 kin slope on log KOW (unitless)") # Fig. 3A caption
    koutplas_int <- fixed(0.7982)
    label("Plastic log10 kout intercept vs log KOW (unitless)") # Fig. 3A caption
    koutplas_kow <- fixed(0.0272)
    label("Plastic log10 kout linear term on log KOW (unitless)") # Fig. 3A caption
    koutplas_kow2 <- fixed(-0.0388)
    label("Plastic log10 kout quadratic term on log KOW (unitless)") # Fig. 3A caption

    # Well geometry (File S1, 'Converting chemical radioactivity to
    # concentration'). Override vmedium to a large value to model a constant
    # external exposure (the IEC50 scenario: cells driven by a fixed medium
    # concentration).
    vmedium <- fixed(0.002)
    label("Medium volume (L)") # File S1: medium 2 mL
    mcell <- fixed(0.000707)
    label("Cell mass per well, wet weight (g)") # File S1: 400,000 cells x 1.77 ng/cell
    splastic <- fixed(5.04)
    label("Plastic surface exposed to medium (cm^2)") # File S1: 5.04 cm2

    addSd <- fixed(0)
    label("Additive residual SD; not reported, least-squares fit (ug/g)") # not reported in Stadnicka-Michalak 2014
  })

  model({
    # Rate constants predicted from log KOW (Fig. 3 regressions, log base 10).
    # kin is converted from the reported per-kg scale to the per-g scale used
    # by the ODE geometry (cell mass in g; plastic uptake not mass-normalised),
    # matching the authors' ModelMaker code (File S1).
    kin_cell <- 10^(kincell_kow * logkow + kincell_int) / 1000
    kout_cell <- 10^(koutcell_kow2 * logkow^2 + koutcell_kow * logkow + koutcell_int)
    kin_plastic <- 10^(kinplas_kow * logkow + kinplas_int) / 1000
    kout_plastic <- 10^(koutplas_kow2 * logkow^2 + koutplas_kow * logkow + koutplas_int)

    # Medium concentration (ug/L) drives uptake into cells and plastic.
    Cmed <- medium / vmedium

    # Closed-system mass balance (File S1 'Code example'): uptake into a matrix
    # is the matching loss from the medium, so medium + cells + plastic is
    # conserved. States are amounts (ug); dose (ug) enters the medium.
    d/dt(cells) <- kin_cell * Cmed * mcell - kout_cell * cells
    d/dt(medium) <- -kin_cell * Cmed * mcell + kout_cell * cells -
      kin_plastic * medium + kout_plastic * plastic
    d/dt(plastic) <- kin_plastic * medium - kout_plastic * plastic

    # Concentrations: cells per g wet weight (the internal effect concentration
    # endpoint), plastic per cm2. Cc is the primary (cells) observable.
    Cc <- cells / mcell
    Cplas <- plastic / splastic
    Cc ~ add(addSd)
  })
}
