Willmer_2021_clofazimine_mouse_3cmt <- function() {
  description <- paste(
    "Preclinical (mouse). Standard three-compartment comparator population PK",
    "model (serum, spleen, and peripheral compartment, constant Vd) for",
    "clofazimine in healthy BALB/c mice receiving 25 mg/kg oral gavage",
    "Monday-Friday for 20 weeks (Willmer 2021 Supplemental Figure S2)."
  )
  reference <- paste(
    "Willmer AR, Dunne S, Swanson R, Almeida D, Ammerman NC, Stringer KA,",
    "Capparelli EV, Rosania GR. An Adaptive Biosystems Engineering Approach",
    "towards Modeling the Soluble-to-Insoluble Phase Transition of",
    "Clofazimine. Pharmaceutics. 2021;14(1):17.",
    "doi:10.3390/pharmaceutics14010017 (PMID: 35056913; PMCID: PMC8779763)."
  )
  vignette <- "Willmer_2021_clofazimine_mouse"

  # Figure S2 explicitly reports volumes in L (V1 = 2.43 L, V2 = 0.00622 L,
  # V3 = 0.56 L). With dosing in mg per mouse (0.625 mg for a 25 g mouse given
  # 25 mg/kg), central / vc and spleen / v_spleen yield concentrations in
  # mg/L = ug/mL.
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
    ),
    peripheral1 = list(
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
    # Structural PK parameters - Supplemental Figure S2 (R2 = 0.92, AIC = 300.8).
    # V1 and K12 are held at soluble-phase model B estimates (Figure S2 footnote '^').
    lvc <- fixed(log(2.43))
    label("Serum (central) volume of distribution V1; soluble-phase value (L)") # Figure S2 '^V1' = 2.43 L
    lv_spleen <- log(0.00622)
    label("Spleen volume of distribution V2 (L)") # Figure S2 'V2' = 0.00622 L (9.9% CV)
    lvp <- log(0.56)
    label("Peripheral compartment volume of distribution V3 (L)") # Figure S2 'V3' = 0.56 L (0% CV)
    lkel <- log(0.007)
    label("Serum elimination rate constant K (1/day)") # Figure S2 'K' = 0.007 1/day (165.6% CV)
    lk_central_spleen <- fixed(log(0.183))
    label("Serum-to-spleen transfer rate constant K12; soluble-phase value (1/day)") # Figure S2 '^K12' = 0.183 1/day
    lk_spleen_central <- log(0.0225)
    label("Spleen-to-serum transfer rate constant K21 (1/day)") # Figure S2 'K21' = 0.0225 1/day (0% CV)
    lk13 <- log(603)
    label("Serum-to-peripheral transfer rate constant K13 (1/day)") # Figure S2 'K13' = 603 1/day (157.8% CV)
    lk31 <- log(57.8)
    label("Peripheral-to-serum transfer rate constant K31 (1/day)") # Figure S2 'K31' = 57.8 1/day (164.6% CV)

    # Residual error - Methods 2.2 specifies a multiplicative error model;
    # numerical SD estimates are not reported in the article or supplement.
    propSd <- fixed(0)
    label("Serum proportional residual error; not reported in source (fraction)") # Methods 2.2: multiplicative error model, magnitude unreported
    propSd_Cspleen <- fixed(0)
    label("Spleen proportional residual error; not reported in source (fraction)") # Methods 2.2: multiplicative error model, magnitude unreported
  })

  model({
    vc <- exp(lvc)
    v_spleen <- exp(lv_spleen)
    vp <- exp(lvp)
    kel <- exp(lkel)
    k_central_spleen <- exp(lk_central_spleen)
    k_spleen_central <- exp(lk_spleen_central)
    k13 <- exp(lk13)
    k31 <- exp(lk31)

    # 3-compartment ODEs (Supplemental Figure S2).
    d/dt(central) <- k_spleen_central * spleen + k31 * peripheral1 -
      (k_central_spleen + k13 + kel) * central
    d/dt(spleen) <- k_central_spleen * central - k_spleen_central * spleen
    d/dt(peripheral1) <- k13 * central - k31 * peripheral1

    Cc <- central / vc
    Cspleen <- spleen / v_spleen

    Cc ~ prop(propSd)
    Cspleen ~ prop(propSd_Cspleen)
  })
}
