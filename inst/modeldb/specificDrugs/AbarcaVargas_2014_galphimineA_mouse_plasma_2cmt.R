AbarcaVargas_2014_galphimineA_mouse_plasma_2cmt <- function() {
  description <- paste(
    "Preclinical (mouse, ICR albino). Two-compartment oral pharmacokinetic",
    "model for galphimine-A in mouse plasma following a single 200 mg/kg",
    "oral dose in 5% beta-cyclodextrin, co-reported alongside the",
    "one-compartment model in PKSolver (Abarca Vargas 2014, Table 5 and",
    "Figure 3; R^2 = 0.9899, AIC = -4.6565, SC = -3.1436). Deterministic",
    "typical-value model fitted to mean concentration-time data from",
    "destructive sampling (no between-subject random effects or",
    "residual-error estimate reported). Doses are in mg/kg, apparent",
    "central volume in L/kg, apparent clearance in L/min/kg, distribution",
    "micro-constants in 1/min, and plasma concentrations in ug/mL.",
    "Companion models from the same paper:",
    "modellib('AbarcaVargas_2014_galphimineA_mouse_plasma_1cmt') and",
    "modellib('AbarcaVargas_2014_galphimineA_mouse_brain').",
    sep = " "
  )
  reference <- paste(
    "Abarca Vargas R, Zamilpa A, Alarcon Aguilar F, Herrera-Ruiz M,",
    "Tortoriello J, Jimenez-Ferrer E. Pharmacokinetic Study in Mice of",
    "Galphimine-A, an Anxiolytic Compound from Galphimia glauca.",
    "Molecules. 2014;19(3):3120-3134.",
    "doi:10.3390/molecules19033120. PMID: 24625685. PMCID: PMC6270976.",
    sep = " "
  )
  vignette <- "AbarcaVargas_2014_galphimineA"
  units <- list(
    time = "min",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "galphimine-A",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "galphimine-A",
      units = "mg/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "galphimine-A",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (ICR albino)",
    n_subjects = 88L,
    n_studies = 1L,
    weight_range = "30-36 g",
    disease_state = "healthy",
    dose_range = "200 mg/kg single oral dose in 5% beta-cyclodextrin solution",
    regions = "Mexico (Centro de Investigacion Biomedica del Sur, IMSS, Xochitepec, Morelos)",
    notes = paste(
      "88 ICR albino mice (Harlan Mexico, 30-36 g) randomly divided into",
      "11 groups of 8 mice each for destructive blood and brain sampling at",
      "0, 5, 10, 15, 30, 60, 120, 240, 480, 720, and 1440 min (Sections",
      "3.4 and 3.7; Table 4). Mean plasma concentrations were fitted in",
      "PKSolver (Section 3.16; Table 5). Sex was not reported.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Abarca Vargas 2014 Table 5,
    # 'Two-Compartament Value' column. Table units (mg/kg)/(ug/mL) = L/kg
    # and (mg/kg)/(ug/mL)/min = L/min/kg. Parameterised directly with the
    # reported CL/F, V/F, k12, and k21 (which reproduce Table 5 Cmax, Tmax,
    # AUC0-1440, and AUC0-inf within 0.5%).
    lka  <- log(0.164);   label("First-order oral absorption rate constant ka (1/min)")             # Table 5, Two-Compartment column: ka = 0.164 1/min
    lcl  <- log(0.098);   label("Apparent oral plasma clearance CL/F (L/min/kg)")                   # Table 5, Two-Compartment column: CL/F = 0.098 (mg/kg)/(ug/mL)/min
    lvc  <- log(55.49);   label("Apparent central volume of distribution V/F (L/kg)")               # Table 5, Two-Compartment column: V/F = 55.49 (mg/kg)/(ug/mL)
    lk12 <- log(0.00017); label("Central-to-peripheral distribution rate constant k12 (1/min)")     # Table 5, Two-Compartment column: k12 = 0.00017 1/min
    lk21 <- log(0.00195); label("Peripheral-to-central distribution rate constant k21 (1/min)")     # Table 5, Two-Compartment column: k21 = 0.00195 1/min

    # Deterministic mean-profile fit in PKSolver; no IIV or residual-error
    # variance was reported (Section 3.16). Set to zero to preserve exact
    # typical-value predictions without inventing variability.
    addSd <- fixed(0); label("Additive residual error on plasma concentration; not reported (ug/mL)")  # not reported (PKSolver mean-profile fit)
  })

  model({
    ka  <- exp(lka)
    cl  <- exp(lcl)
    vc  <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    kel <- cl / vc

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # Dose in mg/kg divided by V/F in L/kg gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
