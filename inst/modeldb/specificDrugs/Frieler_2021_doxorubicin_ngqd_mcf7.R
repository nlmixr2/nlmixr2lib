Frieler_2021_doxorubicin_ngqd_mcf7 <- function() {
  description <- "In vitro (MCF-7 human breast cancer cell line). Logistic cell-growth model with an Emax-type reduction of the growth rate by doxorubicin delivered on nitrogen-doped graphene quantum dots (DOX-N-GQD, non-covalent complex) applied at a constant medium concentration (Frieler 2021 Section 2.7, Eq 1 and the Emax drug-efficacy equation; Figure 5a/5c, QD + DOX row). The cell number N grows as dN/dt = lambda * (1 - eps) * N * (1 - N / K) with eps = Emax * D / (D + IC50), where D is the doxorubicin content of the complex (covariate CONC_DOXORUBICIN_UGML). lambda and K were fitted to the N-GQD-only control (matched N-GQD concentration, no drug) and IC50 and Emax to the treated curves by least squares (no residual-error model reported). The initial cell number is set by dosing the plated count into cells at t = 0 (1000 cells per well reproduces the N-GQD-only curve of Figure 5a). Deterministic; no IIV or residual error. Sibling model: Frieler_2021_doxorubicin_mcf7 (free doxorubicin)."
  reference <- "Frieler M, Pho C, Lee BH, Dobrovolny H, Akkaraju GR, Naumov AV. Effects of Doxorubicin Delivery by Nitrogen-Doped Graphene Quantum Dots on Cancer Cell Growth: Experimental Study and Mathematical Modeling. Nanomaterials (Basel). 2021;11(1):140. doi:10.3390/nano11010140"
  vignette <- "Frieler_2021_doxorubicin"

  paper_specific_parameters <- c(
    "lcellmax"
  )

  units <- list(
    time = "day",
    dosing = "cells (initial cell number, dosed into cells at t = 0)",
    concentration = "cells per well (cell number; CONC_DOXORUBICIN_UGML is in ug/mL of doxorubicin content)"
  )

  dosing <- "cells"

  compartmentData <- list(
    cells = list(
      analyte = "MCF-7 cells (hemocytometer count per well)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CONC_DOXORUBICIN_UGML = list(
      description = "Doxorubicin content of the DOX-N-GQD complex applied to the culture medium, held constant over the growth experiment",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Concentrations of the complex are expressed by their doxorubicin content (Section 3.2, from the ~500 nm DOX absorption peak). Levels in the growth assay: 0 (N-GQDs alone, the control of this fit), 0.00005, 0.0005, 0.005 and 0.05 ug/mL (Figure 4b, Figure 5a). The N-GQD carrier itself is not a covariate: its concentration is matched to the drug loading and its effect is absorbed into lambda and K. Constant within a simulation.",
      source_name = "D (Section 2.7, Emax equation)"
    )
  )

  population <- list(
    species = "in vitro (MCF-7 human breast cancer cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "breast cancer (MCF-7). Cells plated on 12-well trays at 500, 1000 or 2000 cells per well in 2 mL DMEM (10% FBS), 37 C and 5% CO2; DOX-N-GQD complex added 24 h after plating; triplicate wells counted by hemocytometer every other day for 14 days.",
    dose_range = "DOX-N-GQD complex at 0.00005-0.05 ug/mL doxorubicin content (four tenfold levels) plus an N-GQD-only control.",
    cell_line = "MCF-7 (human breast adenocarcinoma).",
    formulation = "Non-covalent pi-stacked complex of doxorubicin (1 mL of 0.0041 mg/mL) with N-GQDs (1 mg/mL aqueous, synthesised from glucosamine-HCl by hydrothermal microwave treatment; 3-5 nm), sonicated 7 x 30 s at 1 W (Section 2.4).",
    notes = "Two-step least-squares fit (SciPy Nelder-Mead): lambda and K from the N-GQD-only control, then IC50 and Emax simultaneously from the treated curves; 95% CIs from 1000 bootstrap replicates (Figure 5c). The initial cell number used in the fit is not reported."
  )

  ini({
    lkgrow   <- log(0.460)   ; label("Logistic growth rate constant lambda (1/day)")                      # Figure 5c, QD + DOX: lambda = 0.460 /d (95% CI 0.433-0.488)
    lcellmax <- log(2.19e5)  ; label("Carrying capacity of the well K (cells)")                           # Figure 5c, QD + DOX: K = 2.19 x 10^5 cells (95% CI 1.82-2.73 x 10^5)
    limax    <- log(0.820)   ; label("Maximum fractional reduction of the growth rate eps_max (unitless)") # Figure 5c, QD + DOX: eps_max = 0.820 (95% CI 0.387-1.00)
    lic50    <- log(1.12e-3) ; label("Doxorubicin concentration giving half-maximal growth-rate reduction IC50 (ug/mL)") # Figure 5c, QD + DOX: IC50 = 1.12 x 10^-3 ug/mL (95% CI 0.307-4.60 x 10^-3)
  })

  model({
    kgrow   <- exp(lkgrow)
    cellmax <- exp(lcellmax)
    imax    <- exp(limax)
    ic50    <- exp(lic50)

    # Section 2.7 Emax equation: drug efficacy eps = Emax * D / (D + IC50)
    eff <- imax * CONC_DOXORUBICIN_UGML / (CONC_DOXORUBICIN_UGML + ic50)

    # Section 2.7 / Eq 1: logistic growth with the growth rate multiplied by (1 - eps)
    d/dt(cells) <- kgrow * (1 - eff) * cells * (1 - cells / cellmax)
  })
}
