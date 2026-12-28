Willmer_2021_clofazimine_mouse_hill <- function() {
  description <- paste(
    "Preclinical (mouse). Adaptive volume-of-distribution two-compartment",
    "population PK model with exponential Hill spleen expansion for",
    "clofazimine in healthy BALB/c mice receiving 25 mg/kg oral gavage",
    "Monday-Friday for 20 weeks, capturing macrophage CLDI bioaccumulation",
    "(Willmer 2021 Table 1 Exponential Hill Equation)."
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
    # Structural PK parameters - Table 1 row 'Exponential Hill Equation'
    # (R2 = 0.98, AIC = 211.9). V1 and K12 are held at soluble-phase model B
    # estimates (Table 1 footnote '^').
    lvc <- fixed(log(2.43))
    label("Serum (central) volume of distribution V1; soluble-phase value (L)") # Table 1 '^ V1' = 2.43 (Table S2/Fig S2 units: L)
    lv_spleen <- log(0.00708)
    label("Initial spleen volume of distribution V2 (L)") # Table 1 'Exponential Hill Equation' V2 = 0.00708 (1.61% CV)
    lkel <- log(0.229)
    label("Initial serum elimination rate constant K (1/day)") # Table 1 'Exponential Hill Equation' K = 0.229 1/day (12.6% CV)
    lk_central_spleen <- fixed(log(0.183))
    label("Serum-to-spleen transfer rate constant K12; soluble-phase value (1/day)") # Table 1 '^ K12' = 0.183 1/day
    lk_spleen_central <- log(3.36)
    label("Initial spleen-to-serum transfer rate constant K21 (1/day)") # Table 1 'Exponential Hill Equation' K21 = 3.36 1/day (1.53% CV)

    # Exponential Hill expansion parameters (Figure 1B).
    v_spleen_time_max <- 6.99
    label("Maximal log-scale spleen-volume expansion Emax (unitless)") # Table 1 'Exponential Hill Equation' Variable 1 ('* Emax') = 6.99 (0% CV)
    v_spleen_t50 <- 49
    label("Half-maximum time of spleen-volume expansion T50 (day)") # Table 1 'Exponential Hill Equation' Variable 2 ('* T50') = 49 day (2.68% CV)
    v_spleen_time_hill <- 3.71
    label("Hill exponent of spleen-volume expansion (unitless)") # Table 1 'Exponential Hill Equation' Variable 3 ('Hill') = 3.71 (2.59% CV)

    # IIV - Table 1 footnote '*' marks Emax and T50; Section 3.3 reports both
    # ETA variances as 4.00e-6 (prose writes 'Hill coefficient and Emax').
    etav_spleen_time_max ~ 4e-6 # Section 3.3: ETA variance 4.00e-6 on Emax (Table 1 '*')
    etav_spleen_t50 ~ 4e-6 # Section 3.3: ETA variance 4.00e-6 (Table 1 '*' on T50)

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

    v_spleen_time_max_i <- v_spleen_time_max * exp(etav_spleen_time_max)
    v_spleen_t50_i <- v_spleen_t50 * exp(etav_spleen_t50)

    # Figure 1B exponential Hill expansion function f(t).
    t_ratio_h <- (t / v_spleen_t50_i)^v_spleen_time_hill
    f_exp <- exp(v_spleen_time_max_i * t_ratio_h / (1 + t_ratio_h))

    d/dt(central) <- (k_spleen_central / f_exp) * spleen -
      (k_central_spleen + kel / f_exp) * central
    d/dt(spleen) <- k_central_spleen * central - (k_spleen_central / f_exp) * spleen

    Cc <- central / vc
    Cspleen <- spleen / v_spleen

    Cc ~ prop(propSd)
    Cspleen ~ prop(propSd_Cspleen)
  })
}
