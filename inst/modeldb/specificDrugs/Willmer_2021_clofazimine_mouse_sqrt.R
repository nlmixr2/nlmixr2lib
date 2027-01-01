Willmer_2021_clofazimine_mouse_sqrt <- function() {
  description <- paste(
    "Preclinical (mouse). Adaptive volume-of-distribution two-compartment",
    "population PK model with rational square-root sigmoid spleen expansion",
    "for clofazimine in healthy BALB/c mice receiving 25 mg/kg oral gavage",
    "Monday-Friday for 20 weeks, capturing macrophage CLDI bioaccumulation",
    "(Willmer 2021 Table 1 Rational Square Root Sigmoid)."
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
    # Structural PK parameters - Table 1 row 'Rational Square Root Sigmoid'
    # (R2 = 0.99, AIC = 200.8). V1 and K12 are held at soluble-phase model B
    # estimates (Table 1 footnote '^').
    lvc <- fixed(log(2.43))
    label("Serum (central) volume of distribution V1; soluble-phase value (L)") # Table 1 '^ V1' = 2.43 (Table S2/Fig S2 units: L)
    lv_spleen <- log(0.00533)
    label("Initial spleen volume of distribution V2 (L)") # Table 1 'Rational Square Root Sigmoid' V2 = 0.00533 (2.00% CV)
    lkel <- log(0.107)
    label("Initial serum elimination rate constant K (1/day)") # Table 1 'Rational Square Root Sigmoid' K = 0.107 1/day (54.1% CV)
    lk_central_spleen <- fixed(log(0.183))
    label("Serum-to-spleen transfer rate constant K12; soluble-phase value (1/day)") # Table 1 '^ K12' = 0.183 1/day
    lk_spleen_central <- log(2.16)
    label("Initial spleen-to-serum transfer rate constant K21 (1/day)") # Table 1 'Rational Square Root Sigmoid' K21 = 2.16 1/day (53.4% CV)

    # Rational square-root sigmoid expansion parameters (Figure 1B).
    v_spleen_time_fmax <- 1150
    label("Maximum fold spleen-volume expansion B1 (unitless)") # Table 1 'Rational Square Root Sigmoid' Variable 1 ('* B1') = 1150 (32.3% CV)
    v_spleen_t50 <- 80.2
    label("Inflection / half-maximum time of spleen-volume expansion B2 (day)") # Table 1 'Rational Square Root Sigmoid' Variable 2 ('B2') = 80.2 day (3.20% CV)
    v_spleen_time_shape <- 8.84
    label("Squared transition-width parameter B3 (day^2)") # Table 1 'Rational Square Root Sigmoid' Variable 3 ('* B3') = 8.84 day^2 (36.5% CV)

    # IIV - Table 1 footnote '*' marks B1 and B3 as carrying ETAs, but
    # numerical OMEGA variances are not reported in the article or supplement.
    etav_spleen_time_fmax ~ fixed(0) # Table 1 footnote '*': ETA on B1; variance not reported in source
    etav_spleen_time_shape ~ fixed(0) # Table 1 footnote '*': ETA on B3; variance not reported in source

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
    kel <- exp(lkel)
    k_central_spleen <- exp(lk_central_spleen)
    k_spleen_central <- exp(lk_spleen_central)

    v_spleen_time_fmax_i <- v_spleen_time_fmax * exp(etav_spleen_time_fmax)
    v_spleen_time_shape_i <- v_spleen_time_shape * exp(etav_spleen_time_shape)

    # Figure 1B rational square-root sigmoid expansion function f(t).
    dt_inflect <- t - v_spleen_t50
    f_exp <- v_spleen_time_fmax_i * dt_inflect /
      (2 * sqrt(v_spleen_time_shape_i + dt_inflect^2)) +
      v_spleen_time_fmax_i / 2

    d/dt(central) <- (k_spleen_central / f_exp) * spleen -
      (k_central_spleen + kel / f_exp) * central
    d/dt(spleen) <- k_central_spleen * central - (k_spleen_central / f_exp) * spleen

    Cc <- central / vc
    Cspleen <- spleen / v_spleen

    Cc ~ prop(propSd)
    Cspleen ~ prop(propSd_Cspleen)
  })
}
