Yarnvitayalert_2025_andrographolide_adaptive_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Target-cell-limited SARS-CoV-2 model",
    "with target-cell turnover, an eclipse phase and specific lytic/non-lytic",
    "immune responses (Model 2, Eq. 5 of Yarnvitayalert & Saleewong 2025)",
    "under andrographolide therapy, fitted to nasopharyngeal viral load data",
    "from 4 patients with mild COVID-19 treated with 180 mg/day",
    "andrographolide for 5 days. Five ODE states: uninfected target cells",
    "'target' (T, cells/mL), eclipse-phase infected cells 'eclipse' (I1,",
    "cells/mL), productively infected cells 'infected' (I2, cells/mL), free",
    "virions 'virus' (V, copies/mL) and specific immune cells 'immune' (F,",
    "cells/mL). Encodes Eq. (5) verbatim: dT/dt = lambda - delta_T -",
    "beta * T * V / (sigma * F + 1), where delta_T is zero-order (not",
    "multiplied by T), matching the authors' equilibrium Eq. (10) and",
    "Jacobian Eq. (11) despite Table 2 printing day^-1 units for lambda and",
    "delta_T; see the vignette Errata for this dimensional discrepancy and",
    "its divergence from Figures 4D-F and 5D-F. Andrographolide enters via",
    "the tabulated scalar 5-day average efficacy eps_bar (default 0.6713 for",
    "180 mg/day from Yarnvitayalert & Saleewong 2023, Eng. Proc. 55:81;",
    "overrideable per Table 5). Parameter values are the 4-patient averages",
    "from Table 4 (deterministic, no IIV or residual error); V(0) = 1000",
    "copies/mL is read from the t = 0 y-intercept of Figures 4B, 4E and 5E.",
    "The nonspecific innate immune companion model (Model 1, Eq. 4) is",
    "packaged in Yarnvitayalert_2025_andrographolide_innate_qsp.",
    sep = " "
  )

  reference <- paste(
    "Yarnvitayalert P, Saleewong T.",
    "Mathematical Modeling of Andrographolide Therapy Effects and Immune",
    "Response in In Vivo Dynamics of SARS-CoV-2 Infection.",
    "Viruses. 2025;17(7):891. doi:10.3390/v17070891.",
    "Scalar 5-day average andrographolide efficacy eps_bar is imported from",
    "Yarnvitayalert P, Saleewong T. Dynamic model of andrographolide therapy",
    "for COVID-19. Eng Proc. 2023;55(1):81. doi:10.3390/engproc2023055081.",
    "Clinical viral-load data from Satayavivad J. J Chulabhon Royal Acad.",
    "2022;4:1-14 (n = 4 mild COVID-19 patients).",
    sep = " "
  )
  vignette <- "Yarnvitayalert_2025_andrographolide_qsp"

  paper_specific_compartments <- c("eclipse", "immune")
  paper_specific_parameters <- c("lg_imm", "lk_production_virus", "lrloss_target")

  units <- list(
    time = "day",
    dosing = paste(
      "no dosing (viral-dynamic QSP layer; 5-day average andrographolide",
      "efficacy enters via scalar eps_bar, default 0.6713 for 180 mg/day)"
    ),
    concentration = paste(
      "copies/mL for virus (log10 copies/mL for log10_viral_load);",
      "cells/mL for target, eclipse, infected and immune cells"
    )
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected respiratory epithelial target cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productively infected) epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected epithelial cells",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "SARS-CoV-2 virions (free virus)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    immune = list(
      analyte = "specific lytic and non-lytic immune effector cells",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4L,
    n_studies = 1L,
    age_range = "Not reported in Yarnvitayalert 2025.",
    weight_range = "Not reported in Yarnvitayalert 2025.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported (hospitalized cohort in Thailand).",
    disease_state = "Mild SARS-CoV-2 infection (COVID-19) under hospital observation.",
    dose_range = paste(
      "180 mg/day andrographolide (Andrographis paniculata extract) for 5 days",
      "(fitted dataset; Section 2.1 notes 180 mg t.i.d. while Section 2.3 and",
      "Table 5 treat 180 mg/day as the reference daily dosage); simulation",
      "scenarios in Table 5 and Figure 5 span 20, 30, 45, 60, 180 and 360 mg/day."
    ),
    regions = "Thailand",
    notes = paste(
      "Exploratory within-host fit to nasopharyngeal swab viral loads measured",
      "on days 3, 5 and 7 post-infection in 4 patients with mild COVID-19 from",
      "Satayavivad (2022) [Ref 4]. Each patient was fitted separately for beta",
      "and c (Table 4); this file encodes the 4-patient Average row. No IIV or",
      "residual error was estimated. Baseline demographics are not tabulated."
    )
  )

  ini({
    # =========================================================================
    # Estimated viral-dynamic parameters (Table 4, 'Average' row across
    # Patients 1-4; identical to Table 3).
    # =========================================================================
    lkinfect <- log(4.48e-2)
    label("Target-cell infection rate constant beta (mL/copies/day)") # Table 4, Average row: beta = 4.48 x 10^-2 (Patients 1-4: 4.20e-4, 8.71e-3, 8.00e-2, 9.00e-2)

    lkel_virus <- log(262.75)
    label("Free-virion clearance rate constant c (1/day)") # Table 4, Average row: c = 262.75 (Patients 1-4: 700, 226, 50, 75)

    # =========================================================================
    # Target-cell turnover parameters added in Model 2 (Eq. 5, Table 2, Table 4).
    # Table 2 cites Wodarz 2005 [Ref 10] ('estimated [10]') and prints day^-1
    # for both, and all 4 patients in Table 4 share identical values (10, 0.1).
    # In literal Eq. (5), both enter dT/dt as zero-order terms (cells/mL/day),
    # confirmed by equilibrium Eq. (10) and Jacobian Eq. (11).
    # =========================================================================
    lkprod_target <- fixed(log(10))
    label("Target-cell growth rate lambda in verbatim Eq. 5; Table 2 prints day^-1 (cells/mL/day)") # Table 2 ('estimated [10]') and Table 4 (all 4 patients): lambda = 10

    lrloss_target <- fixed(log(0.1))
    label("Target-cell death term delta_T in verbatim zero-order Eq. 5; Table 2 prints day^-1 (cells/mL/day)") # Table 2 ('estimated [10]') and Table 4 (all 4 patients): delta_T = 0.1

    # =========================================================================
    # Literature-sourced parameters held constant across all 4 patients
    # (Table 2: 'assumed' with Refs [5, 6, 10]; Section 5: fixed).
    # Note on sigma units in Model 2: sigma * F in (sigma * F + 1) must be
    # dimensionless, so with F in cells/mL sigma has operational units mL/cells
    # (Table 2 prints mL/cells/day, matching Model 1's sigma * T * F form).
    # =========================================================================
    lslope_inhibition_immune <- fixed(log(1.97e-6))
    label("Non-lytic immune inhibition potency sigma in Eq. 5 denominator; Table 2 prints mL/cells/day (mL/cells)") # Table 2 ('assumed [10]') and Table 4: sigma = 1.97 x 10^-6

    lktr_eclipse <- fixed(log(3))
    label("Eclipse-to-productive transition rate constant k (1/day)") # Table 2 ('assumed [6]') and Table 4: k = 3 1/day

    lkdeath_infected <- fixed(log(0.6))
    label("Death rate constant of productively infected cells delta_I2 (1/day)") # Table 2 ('assumed [6]') and Table 4: delta_I2 = 0.6 1/day

    lk_production_virus <- fixed(log(27))
    label("Virion production rate per productively infected cell p (copies/cell/day)") # Table 2 ('assumed [5]', printed unit 'day^-1') and Table 4: p = 27

    lkdeath_immune <- fixed(log(0.4))
    label("Natural decay rate constant of immune cells omega (1/day)") # Table 2 ('assumed [10]') and Table 4: omega = 0.4 1/day

    lg_imm <- fixed(log(1))
    label("Immune cell proliferation rate constant g (1/day)") # Table 2 ('assumed [10]') and Table 4: g = 1 1/day

    # =========================================================================
    # Andrographolide 5-day average antiviral efficacy eps_bar (Eq. 3, Tables 4
    # and 5; imported from upstream Yarnvitayalert & Saleewong 2023 [Ref 11]).
    # =========================================================================
    efficacy_andrographolide <- fixed(0.6713)
    label("Five-day mean antiviral efficacy of andrographolide at 180 mg/day (fraction)") # Table 4 & Table 5 (180 mg/day row, from Ref [11]): eps_bar = 0.6713

    # =========================================================================
    # Initial conditions (Table 2; V(0) figure-derived from Figures 4B/4E/5E).
    # =========================================================================
    ltarget0 <- fixed(log(1.33e5))
    label("Initial uninfected target-cell density T(0) (cells/mL)") # Table 2 ('initial value: 1.33 x 10^5 [5]') and Section 5: T0 = 1.33e5

    # FIGURE-DERIVED, not printed in text or tables: Table 2 lists V(t) as
    # 'assumed' without a numeric value; every simulated viral-load curve in
    # Figures 4B, 4E and 5E starts at exactly 1000 copies/mL at t = 0.
    lvirus0 <- fixed(log(1000))
    label("Initial free-virion concentration V(0), read from Figure 4B/4E/5E y-intercept (copies/mL)") # Figures 4B, 4E, 5E t = 0 y-intercept = 1000 copies/mL (Table 2 prints 'assumed' only)
  })

  model({
    # 1. Back-transform parameters (deterministic model, no random effects)
    kinfect      <- exp(lkinfect)
    kel_virus         <- exp(lkel_virus)
    kprod_target  <- exp(lkprod_target)
    rloss_target   <- exp(lrloss_target)
    slope_inhibition_immune     <- exp(lslope_inhibition_immune)
    ktr_eclipse         <- exp(lktr_eclipse)
    delta_I2  <- exp(lkdeath_infected)
    p         <- exp(lk_production_virus)
    kdeath_immune <- exp(lkdeath_immune)
    g_imm     <- exp(lg_imm)
    T0        <- exp(ltarget0)
    V0        <- exp(lvirus0)

    # 2. Model 2 ODE system (Eq. 5 verbatim, specific lytic/non-lytic immune
    # responses). Note that delta_t is zero-order (no factor of target),
    # matching Eq. (5), equilibrium Eq. (10) and Jacobian Eq. (11).
    d/dt(target)   <- kprod_target - rloss_target - kinfect * target * virus / (slope_inhibition_immune * immune + 1)
    d/dt(eclipse)  <- kinfect * target * virus / (slope_inhibition_immune * immune + 1) - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - delta_I2 * infected
    d/dt(virus)    <- (1 - efficacy_andrographolide) * p * infected - kel_virus * virus
    d/dt(immune)   <- g_imm * eclipse - kdeath_immune * immune

    # 3. Initial conditions (Table 2; V(0) from Figures 4B/4E/5E)
    target(0)   <- T0
    eclipse(0)  <- 0
    infected(0) <- 0
    virus(0)    <- V0
    immune(0)   <- 0

    # 4. Derived outputs (within-host R0 from Eq. 17; viral-load observables)
    R0               <- (1 - efficacy_andrographolide) * p * kinfect * T0 / (kel_virus * delta_I2 * (slope_inhibition_immune * immune + 1))
    viral_load       <- virus
    log10_viral_load <- log10(max(virus, 0) + 1e-12)
  })
}
