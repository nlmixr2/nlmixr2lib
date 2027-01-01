Snoussi_2018_ll37 <- function() {
  description <- "In vitro (Escherichia coli K12 NCM3722 derivative ST08). Deterministic inoculum-effect model of the human antimicrobial peptide LL37: growing bacteria divide at a fixed first-order rate and are killed at a rate proportional to the free LL37 concentration (second-order mass action), and each killed cell sequesters a fixed number of LL37 molecules, so free peptide is depleted in proportion to the number of cells killed. The minimum inhibitory concentration therefore rises with the starting cell density and sub-MIC exposure delays regrowth. No between-well variability and no residual error model were estimated."
  reference <- "Snoussi M, Talledo JP, Del Rosario N-A, Mohammadi S, Ha B-Y, Kosmrlj A, Taheri-Araghi S. Heterogeneous absorption of antimicrobial peptide LL37 in Escherichia coli cells enhances population survivability. eLife. 2018;7:e38174. doi:10.7554/eLife.38174. Structural equations: Results, Equations 1-2. Parameter values: Results, 'Mathematical model based on peptide absorption reproduces and explains experimental observations' and Materials and methods."
  vignette <- "Snoussi_2018_ll37"
  units <- list(time = "min", dosing = "umol/L", concentration = "umol/L")

  covariateData <- list(
    INOC_LOG10CFU = list(
      description = "Starting (time-zero) density of growing E. coli in the well, on the log10 scale; sets the initial bacterial state as 10^INOC_LOG10CFU cells/mL.",
      units = "log10 CFU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "The paper quantifies the inoculum as cells/mL from OD600 calibrated against hemocytometer counts (6.09e8 cells/mL per OD600 unit; Materials and methods, 'Cell counting experiments and calibration'), not as plated CFU. Every counted cell is taken to be a viable, growing cell, so 1 cell/mL is read as 1 CFU/mL. Experimental inocula spanned about 0.4e6-6.1e6 cells/mL in the two-dimensional MIC plate (Figure 1B, Figure 4C) and up to 24.4e6 cells/mL in the dense-culture MIC experiments (Results, 'The MIC increases as a function of cell density').",
      source_name = "[B](0), inoculum size"
    )
  )

  compartmentData <- list(
    bacteria = list(
      analyte = "Escherichia coli ST08 (growing cells)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    central = list(
      analyte = "LL37 (free peptide)",
      units = "umol/L",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli K12 NCM3722 derivative ST08)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Not applicable (in vitro). Non-motile E. coli strain ST08 (NCM3722 delta-motA) grown to early or mid exponential phase in MOPS-based rich defined medium (RDM, Teknova) at 37 degrees C, average generation time 23 min.",
    model_system = "Two-dimensional 96-well microplate dilution of LL37 (AnaSpec) against E. coli cell density, 100 uL per well, incubated 24 h at 37 degrees C with orbital shaking and OD600 read every 15 min; growth or no growth per well defines the MIC at each inoculum (Figure 1A-B, Appendix 1). Four biological repeats.",
    dose_range = "LL37 static initial concentrations about 0.5-6 uM; inocula about 0.4e6-6.1e6 cells/mL in the MIC plate",
    notes = paste(
      "The two unknown parameters (kk and N) were fitted in Mathematica (NDSolve over Tmax = 1000 min, MIC by bisection on [P(Tmax)] = kD/kk, minimisation by FindMinimum) to the average MIC versus inoculum size of Figure 4C.",
      "The doubling time was fixed at the measured 23 min; no uncertainty, between-well variability or residual error was reported."
    )
  )

  paper_specific_parameters <- c("ln_sequestered")

  ini({
    lkgrow <- fixed(log(log(2) / 23)); label("Bacterial division rate constant kD = ln 2 / TD with TD = 23 min (1/min)") # Results, model section: 'kD = ln 2/TD, where TD ~ 23 min is the average doubling time'; Materials and methods: 'average generation time ... was 23 min'; 'our model assumes a fixed cell doubling time of 23 min'
    lkirrev <- log(0.040); label("Second-order LL37 killing rate constant of growing bacteria kk (L/umol/min)") # Results, model section: 'The fit resulted in a killing rate kk = 0.040 uM^-1 min^-1'
    ln_sequestered <- log(3.8e7); label("LL37 molecules sequestered by each killed cell N (molecules/cell)") # Results, model section: 'N = 3.8 x 10^7 AMPs absorbed per dead cell'
  })

  model({
    kgrow <- exp(lkgrow)
    kirrev <- exp(lkirrev)
    n_sequestered <- exp(ln_sequestered)

    # 1 umol/L = 1e-9 mol/mL * 6.02214076e23 molecules/mol
    #          = 6.02214076e14 molecules/mL (Avogadro constant, SI 2019).
    # Equation 2 removes N molecules per killed cell; dividing by this factor
    # turns (molecules/cell) * (cells/mL/min) into umol/L/min.
    molecules_per_mL_per_umolL <- 6.02214076e14

    bacteria(0) <- 10^INOC_LOG10CFU

    # Equation 1: d[B]/dt = kD [B] - kk [B][P]
    d/dt(bacteria) <- kgrow * bacteria - kirrev * bacteria * central
    # Equation 2: d[P]/dt = -N kk [B][P]
    d/dt(central) <- -(n_sequestered / molecules_per_mL_per_umolL) * kirrev * bacteria * central

    Cc <- central
  })
}
