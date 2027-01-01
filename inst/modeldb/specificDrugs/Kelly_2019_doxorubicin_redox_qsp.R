Kelly_2019_doxorubicin_redox_qsp <- function() {
  description <- paste(
    "In vitro (cell-free) / in silico. QSP. Kelly 2019 doxorubicin quinone",
    "redox-cycling model (the selected 'triad' variant): a single",
    "well-stirred compartment in which the parent quinone (Q) is reduced to",
    "the semiquinone radical anion (SQ.-), which either re-oxidises back to Q",
    "with formation of superoxide (O2.-) or is further reduced to the",
    "hydroquinone (H2Q); superoxide dismutates to hydrogen peroxide (H2O2).",
    "Mass-action kinetics (reactions R1-R4), time in hours, concentrations in",
    "uM, molecular oxygen held constant (lumped into ko2). The observable is",
    "the oxygen consumption rate OCR = R2, fitted to cell-free extracellular",
    "flux data for doxorubicin auto-oxidation. Deterministic: no IIV and no",
    "residual error. The paper additionally couples this triad model to the",
    "Reed et al. 2008 hepatic glutathione metabolism model (BioModels",
    "BIOMD0000000268) via adduct formation (R5) and superoxide dismutase",
    "(R6) to study GSH depletion; that combined model is not packaged here",
    "(see the vignette Errata).",
    sep = " "
  )
  reference <- paste(
    "Kelly RA, Leedale J, Calleja D, Enoch SJ, Harrell A, Chadwick AE,",
    "Webb SD (2019). Modelling changes in glutathione homeostasis as a",
    "function of quinone redox metabolism. Sci Rep 9:6333.",
    "doi:10.1038/s41598-019-42799-2. PMCID: PMC6474874.",
    "Rate equations (Table 1 / supplement eqs 1-4), fitted parameters",
    "(supplement Table 8) and initial conditions (supplement Table 10).",
    sep = " "
  )
  vignette <- "Kelly_2019_doxorubicin_redox_qsp"

  # Every state is a redox species of the published quinone-cycling network;
  # none maps onto a canonical PK compartment role.
  paper_specific_compartments <- c(
    "quinone",
    "semiquinone",
    "hydroquinone",
    "superoxide",
    "peroxide"
  )
  # Mass-action forward (kp) and reverse (km) rate constants indexed by
  # reaction, plus the lumped molecular-oxygen constant ko2. Paper-specific:
  # they do not generalise beyond this redox network.
  paper_specific_parameters <- c(
    "k_quinone_semiquinone",
    "k_semiquinone_quinone",
    "k_semiquinone_quinone_oxygen",
    "k_quinone_semiquinone_superoxide",
    "k_superoxide_peroxide",
    "k_semiquinone_hydroquinone",
    "k_hydroquinone_semiquinone",
    "conc_oxygen"
  )

  units <- list(
    time = "h",
    dosing = paste(
      "none; doxorubicin enters as the initial quinone concentration",
      "(uM), set by quinone(0) (default 50, the supplement Table 10 case).",
      "Vary it with inits = c(quinone = conc); the paper studied 10, 12.5,",
      "25, 37.5 and 50 uM",
      sep = " "
    ),
    concentration = "uM"
  )

  covariateData <- list()

  compartmentData <- list(
    quinone = list(
      analyte = "doxorubicin (oxidised quinone form)",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    ),
    semiquinone = list(
      analyte = "doxorubicin semiquinone radical anion (SQ.-)",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    ),
    hydroquinone = list(
      analyte = "doxorubicin hydroquinone / quinol (H2Q)",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    ),
    superoxide = list(
      analyte = "superoxide radical anion (O2.-)",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    ),
    peroxide = list(
      analyte = "hydrogen peroxide (H2O2)",
      units = "uM",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (cell-free)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = paste(
      "Cell-free system: doxorubicin in unbuffered Seahorse XF assay medium",
      "at pH 7.0, 37 C. Oxygen consumption rate (OCR) measured by",
      "extracellular flux analysis (Agilent XFe96) reflects hydroquinone",
      "auto-oxidation.",
      sep = " "
    ),
    dose_range = paste(
      "Doxorubicin 10, 12.5, 25, 37.5 and 50 uM (final well concentration).",
      "The 37.5 and 25 uM profiles were the training data; 50, 12.5 and",
      "10 uM were withheld for blind validation.",
      sep = " "
    ),
    notes = paste(
      "The triad model was selected over the reduced and comproportionation",
      "variants by AIC/BIC and a Sobol global sensitivity analysis",
      "(supplement Table 2, Figure 4). Parameters were fitted with MATLAB",
      "LSQNONLIN to the OCR data; no estimation uncertainty is reported.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # All values are fixed constants of the published triad model. Time is
    # in HOURS and concentrations in uM. Fitted values are supplement
    # Table 8 (Kelly 2019); molecular oxygen is held constant and absorbed
    # into ko2. Rate equations are supplement eqs 1-4 (which supersede the
    # main-text Table 1 for R3 and R4; see the vignette Source trace).
    # =====================================================================
    k_quinone_semiquinone <- fixed(3600) ; label("R1 forward rate: quinone single-electron reduction (1/h)")  # supplement Table 8 kp1 = 3600
    k_semiquinone_quinone <- fixed(72000) ; label("R1 reverse rate: semiquinone oxidation to quinone (1/h)")  # supplement Table 8 km1 = 72000
    k_semiquinone_quinone_oxygen <- fixed(0.11) ; label("R2 forward rate: superoxide formation (1/(uM*h))")  # supplement Table 8 kp2 = 0.11
    k_quinone_semiquinone_superoxide <- fixed(0.36) ; label("R2 reverse rate: superoxide-driven quinone reformation (1/(uM*h))")  # supplement Table 8 km2 = 0.36
    k_superoxide_peroxide <- fixed(1.44) ; label("R3 rate: superoxide dismutation to H2O2 (1/(uM*h))")  # supplement Table 8 kp3 = 1.44
    k_semiquinone_hydroquinone <- fixed(72000) ; label("R4 forward rate: semiquinone reduction to hydroquinone (1/h)")  # supplement Table 8 kp4 = 72000
    k_hydroquinone_semiquinone <- fixed(27000) ; label("R4 reverse rate: hydroquinone re-oxidation to semiquinone (1/h)")  # supplement Table 8 km4 = 27000
    conc_oxygen <- fixed(293.80) ; label("Lumped constant molecular-oxygen concentration (uM)")  # supplement Table 8 kO2 = 293.80
  })

  model({
    # ===================================================================
    # Mass-action reaction fluxes (uM/hr). Supplement eqs 1-4. Note:
    #   * R3 uses [superoxide]^2 (supplement eq 3, 'superoxide
    #     dismutation'), NOT [semiquinone]^2 as mis-printed in main-text
    #     Table 1 -- confirmed by the Appendix C ODE d[O2.-]/dt = R2 - 2*R3.
    #   * R4 reverse term is km4*[hydroquinone] (main-text Table 1, and the
    #     reaction is 'semiquinone reduction (reversible)' SQ <-> H2Q). The
    #     supplement eq 4 prints km4*[quinone], but that form drives H2Q
    #     negative at t=0 (r4 = -km4*Q) so it is numerically impossible to
    #     fit; the main-text [H2Q] form is self-limiting and is the one the
    #     authors' fit (Table 8 km4) and Figure 5 require. Recorded as an
    #     error-class author query.
    # The combined-model reactions R5 (adduct formation) and R6 (enzymatic
    # SOD) require the Reed GSH model and are omitted from this standalone
    # triad model.
    # ===================================================================
    r1 <- k_quinone_semiquinone * quinone - k_semiquinone_quinone * semiquinone
    r2 <- k_semiquinone_quinone_oxygen * conc_oxygen * semiquinone - k_quinone_semiquinone_superoxide * quinone * superoxide
    r3 <- k_superoxide_peroxide * superoxide^2
    r4 <- k_semiquinone_hydroquinone * semiquinone - k_hydroquinone_semiquinone * hydroquinone

    # ===================================================================
    # Balance equations (supplement Appendix C eqs 55-59, with R5 = R6 = 0).
    # The total quinone pool (quinone + semiquinone + hydroquinone) is
    # conserved in this standalone model (no adduct removal).
    # ===================================================================
    d/dt(quinone) <- -r1 + r2
    d/dt(semiquinone) <- r1 - r2 - r4
    d/dt(hydroquinone) <- r4
    d/dt(superoxide) <- r2 - 2 * r3
    d/dt(peroxide) <- r3

    # Initial conditions (supplement Table 10, the 50 uM case): the quinone
    # pool starts at 50 uM with a small H2O2 seed; all other species start at
    # 0. Override quinone(0) with inits = c(quinone = conc) for other doses.
    quinone(0) <- 50
    peroxide(0) <- 0.01

    # ===================================================================
    # Observables. OCR = R2 is the superoxide-formation flux fitted to the
    # extracellular-flux data (eq 6). quinone_total is the conserved pool
    # used for the mass-balance check in the vignette.
    # ===================================================================
    ocr <- r2
    quinone_total <- quinone + semiquinone + hydroquinone
  })
}
