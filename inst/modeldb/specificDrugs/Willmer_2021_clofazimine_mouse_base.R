Willmer_2021_clofazimine_mouse_base <- function() {
  description <- paste(
    "Preclinical (mouse). Base two-compartment population PK model for",
    "clofazimine in healthy BALB/c mice receiving 25 mg/kg oral gavage",
    "Monday-Friday for 20 weeks, with constant spleen volume of distribution",
    "(f(t) = 1), direct central dosing, bidirectional serum-spleen transfer,",
    "and first-order elimination from serum (Willmer 2021 Table 1 Base Model)."
  )
  reference <- paste(
    "Willmer AR, Dunne S, Swanson R, Almeida D, Ammerman NC, Stringer KA,",
    "Capparelli EV, Rosania GR. An Adaptive Biosystems Engineering Approach",
    "towards Modeling the Soluble-to-Insoluble Phase Transition of",
    "Clofazimine. Pharmaceutics. 2021;14(1):17.",
    "doi:10.3390/pharmaceutics14010017 (PMID: 35056913; PMCID: PMC8779763)."
  )
  vignette <- "Willmer_2021_clofazimine_mouse"

  # Table S2 and Figure S2 report per-mouse volumes in L (Table 1 misprints
  # the column headers as L/kg). With dosing in mg per mouse (0.625 mg for a
  # 25 g mouse given 25 mg/kg), central / vc and spleen / v_spleen yield
  # concentrations in mg/L = ug/mL.
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    spleen = list(
      analyte = "clofazimine",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = 20L,
    n_studies = 1L,
    disease_state = "healthy",
    dose_range = paste(
      "25 mg/kg oral gavage once daily Monday-Friday for 20 weeks",
      "(0.625 mg/dose for a 25 g mouse; dosed directly into central",
      "compartment with absorption omitted)"
    ),
    notes = paste(
      "Healthy BALB/c mice from Swanson et al. 2015 (ref. 13); 3 mice",
      "sacrificed per timepoint at days 7, 14 (n = 2), 28, 56, 84, 112",
      "(text states 114), and 140 prior to daily dosing (20 mice total in",
      "the 20-week dataset). Serum and spleen clofazimine concentrations",
      "assayed by LC/MS; mean spleen mass 0.179 g (assumed density 1.0 g/mL)."
    )
  )

  ini({
    # Structural PK parameters - Table 1 row 'Base Model' (R2 = 0.84, AIC = 319.05).
    # V1 and K12 are held at soluble-phase model B estimates (Table 1 footnote '^').
    lvc <- fixed(log(2.43))
    label("Serum (central) volume of distribution V1; soluble-phase value (L)") # Table 1 '^ V1' = 2.43 (Table S2/Fig S2 units: L)
    lv_spleen <- log(0.00516)
    label("Spleen volume of distribution V2 (L)") # Table 1 'Base Model' V2 = 0.00516 (0% CV)
    lkel <- log(0.033)
    label("Serum elimination rate constant K (1/day)") # Table 1 'Base Model' K = 0.033 1/day (0% CV)
    lk_central_spleen <- fixed(log(0.183))
    label("Serum-to-spleen transfer rate constant K12; soluble-phase value (1/day)") # Table 1 '^ K12' = 0.183 1/day
    lk_spleen_central <- log(0.00287)
    label("Spleen-to-serum transfer rate constant K21 (1/day)") # Table 1 'Base Model' K21 = 0.00287 1/day (33.8% CV)

    # Residual error - Methods 2.2 specifies a multiplicative error model across
    # all evaluated models, but numerical SD estimates are not reported in the
    # article or supplement; held at zero.
    propSd <- fixed(0)
    label("Serum proportional residual error; not reported in source (fraction)") # Methods 2.2: multiplicative error model, magnitude unreported
    propSd_Cspleen <- fixed(0)
    label("Spleen proportional residual error; not reported in source (fraction)") # Methods 2.2: multiplicative error model, magnitude unreported
  })

  model({
    vc <- exp(lvc)
    v_spleen <- exp(lv_spleen)
    kel <- exp(lkel)
    k_central_spleen <- exp(lk_central_spleen)
    k_spleen_central <- exp(lk_spleen_central)

    # Bidirectional 2-compartment ODEs with constant Vd (Figure 1A, f(t) = 1;
    # Table S1 Model 3a).
    d/dt(central) <- k_spleen_central * spleen - (k_central_spleen + kel) * central
    d/dt(spleen) <- k_central_spleen * central - k_spleen_central * spleen

    Cc <- central / vc
    Cspleen <- spleen / v_spleen

    Cc ~ prop(propSd)
    Cspleen ~ prop(propSd_Cspleen)
  })
}
