Frieler_2021_doxorubicin_mcf7 <- function() {
  description <- "In vitro (MCF-7 human breast cancer cell line). Logistic cell-growth model with an Emax-type reduction of the growth rate by free doxorubicin (DOX alone) applied at a constant medium concentration (Frieler 2021 Section 2.7, Eq 1 and the Emax drug-efficacy equation; Figure 5b/5c, DOX alone row). The cell number N grows as dN/dt = lambda * (1 - eps) * N * (1 - N / K) with eps = Emax * D / (D + IC50), where D is the applied doxorubicin concentration (covariate CONC_DOXORUBICIN_UGML). lambda and K were fitted to the untreated-control growth curve and IC50 and Emax to the treated curves by least squares (no residual-error model reported). The initial cell number is set by dosing the plated count into cells at t = 0 (1000 cells per well of a 12-well plate reproduces Figure 5b). Deterministic; no IIV or residual error. Sibling model: Frieler_2021_doxorubicin_ngqd_mcf7 (doxorubicin delivered by nitrogen-doped graphene quantum dots)."
  reference <- "Frieler M, Pho C, Lee BH, Dobrovolny H, Akkaraju GR, Naumov AV. Effects of Doxorubicin Delivery by Nitrogen-Doped Graphene Quantum Dots on Cancer Cell Growth: Experimental Study and Mathematical Modeling. Nanomaterials (Basel). 2021;11(1):140. doi:10.3390/nano11010140"
  vignette <- "Frieler_2021_doxorubicin"

  paper_specific_parameters <- c(
    "lcellmax"
  )

  units <- list(
    time = "day",
    dosing = "cells (initial cell number, dosed into cells at t = 0)",
    concentration = "cells per well (cell number; CONC_DOXORUBICIN_UGML is in ug/mL)"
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
      description = "Doxorubicin concentration applied to the culture medium, held constant over the growth experiment",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Applied experimental concentration of free doxorubicin. Levels in the growth assay: 0 (untreated control), 0.00005, 0.0005, 0.005 and 0.05 ug/mL (Section 2.2; Figure 1d, Figure 5b). Constant within a simulation.",
      source_name = "D (Section 2.7, Emax equation)"
    )
  )

  population <- list(
    species = "in vitro (MCF-7 human breast cancer cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "breast cancer (MCF-7). Cells plated on 12-well trays at 500, 1000 or 2000 cells per well in 2 mL DMEM (10% FBS), 37 C and 5% CO2; drug added 24 h after plating; triplicate wells counted by hemocytometer every other day for 14 days.",
    dose_range = "Free doxorubicin 0.00005-0.05 ug/mL (four tenfold levels) plus untreated control.",
    cell_line = "MCF-7 (human breast adenocarcinoma).",
    notes = "Two-step least-squares fit (SciPy Nelder-Mead): lambda and K from the untreated control, then IC50 and Emax simultaneously from the treated curves; 95% CIs from 1000 bootstrap replicates (Figure 5c). The initial cell number used in the fit is not reported."
  )

  ini({
    lkgrow   <- log(0.652)   ; label("Logistic growth rate constant lambda (1/day)")                      # Figure 5c, DOX alone: lambda = 0.652 /d (95% CI 0.492-0.964)
    lcellmax <- log(2.45e5)  ; label("Carrying capacity of the well K (cells)")                           # Figure 5c, DOX alone: K = 2.45 x 10^5 cells (95% CI 1.51-4.66 x 10^5)
    limax    <- log(0.745)   ; label("Maximum fractional reduction of the growth rate eps_max (unitless)") # Figure 5c, DOX alone: eps_max = 0.745 (95% CI 0.359-1.00)
    lic50    <- log(6.06e-3) ; label("Doxorubicin concentration giving half-maximal growth-rate reduction IC50 (ug/mL)") # Figure 5c, DOX alone: IC50 = 6.06 x 10^-3 ug/mL (95% CI 0.937-29.7 x 10^-3)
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
