Yarnvitayalert_2025_andrographolide_innate_qsp <- function() {
  description <- paste(
    "QSP (within-host viral dynamics). Target-cell-limited SARS-CoV-2 model",
    "with an eclipse phase and a nonspecific innate immune response (Model 1,",
    "Eq. 4 of Yarnvitayalert & Saleewong 2025) under andrographolide therapy,",
    "fitted to nasopharyngeal viral load data from 4 patients with mild",
    "COVID-19 treated with 180 mg/day andrographolide for 5 days.",
    "Five ODE states: uninfected target cells 'target' (T, cells/mL),",
    "eclipse-phase infected cells 'eclipse' (I1, cells/mL), productively",
    "infected cells 'infected' (I2, cells/mL), free virions 'virus' (V,",
    "copies/mL) and nonspecific innate immune cells 'immune' (F, cells/mL).",
    "Andrographolide suppresses virion production by (1 - eps_bar) * p * I2;",
    "the upstream 2-compartment PK/PD submodel (Eqs. 1-3, Table 1) is",
    "unreported on disk (referenced to Yarnvitayalert & Saleewong 2023,",
    "Eng. Proc. 55:81) and enters the viral-dynamic ODEs solely through the",
    "tabulated scalar 5-day average efficacy eps_bar (default 0.6713 for",
    "180 mg/day; overrideable to Table 5 dose-specific values for 30, 45,",
    "60, 180 and 360 mg/day, or 0 for untreated). Parameter values are the",
    "4-patient averages from Table 3 (deterministic, no IIV or residual",
    "error); initial viral load V(0) = 1000 copies/mL is read from the",
    "t = 0 y-intercept of Figures 4B, 4E and 5E. The adaptive lytic/",
    "non-lytic immune companion model (Model 2, Eq. 5) is packaged in",
    "Yarnvitayalert_2025_andrographolide_adaptive_qsp.",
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
  paper_specific_parameters <- c("lg_imm", "lk_target_refractory", "lk_production_virus")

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
      analyte = "nonspecific innate immune effector cells",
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
      "and c (Table 3); this file encodes the 4-patient Average row. No IIV or",
      "residual error was estimated. Baseline demographics are not tabulated."
    )
  )

  ini({
    # =========================================================================
    # Estimated viral-dynamic parameters (Table 3, 'Average' row across
    # Patients 1-4; Table 2 lists both beta and c as 'estimated').
    # Note on beta units: Table 2 prints 'mL/cells/day', but in Eq. (4)
    # beta * T * V produces cells/mL/day from T (cells/mL) and V (copies/mL),
    # so beta has operational units mL/copies/day.
    # =========================================================================
    lkinfect <- log(4.48e-2)
    label("Target-cell infection rate constant beta (mL/copies/day)") # Table 3, Average row: beta = 4.48 x 10^-2 (Patients 1-4: 4.20e-4, 8.71e-3, 8.00e-2, 9.00e-2)

    lkel_virus <- log(262.75)
    label("Free-virion clearance rate constant c (1/day)") # Table 3, Average row: c = 262.75 (Patients 1-4: 700, 226, 50, 75)

    # =========================================================================
    # Literature-sourced parameters held constant across all 4 patients
    # (Table 2: 'assumed' with Refs [5, 6, 10]; Section 5: 'we have fixed the
    # parameters T0, sigma, k, delta_I2, p, omega and g').
    # =========================================================================
    lk_target_refractory <- fixed(log(1.97e-6))
    label("Rate of innate-immune inhibition of target-cell infection sigma (mL/cells/day)") # Table 2 ('assumed [10]') and Table 3: sigma = 1.97 x 10^-6

    lktr_eclipse <- fixed(log(3))
    label("Eclipse-to-productive transition rate constant k (1/day)") # Table 2 ('assumed [6]') and Table 3: k = 3 1/day

    lkdeath_infected <- fixed(log(0.6))
    label("Death rate constant of productively infected cells delta_I2 (1/day)") # Table 2 ('assumed [6]') and Table 3: delta_I2 = 0.6 1/day

    lk_production_virus <- fixed(log(27))
    label("Virion production rate per productively infected cell p (copies/cell/day)") # Table 2 ('assumed [5]', printed unit 'day^-1') and Table 3: p = 27

    lkdeath_immune <- fixed(log(0.4))
    label("Natural decay rate constant of innate immune cells omega (1/day)") # Table 2 ('assumed [10]') and Table 3: omega = 0.4 1/day

    lg_imm <- fixed(log(1))
    label("Innate immune cell proliferation rate constant g (1/day)") # Table 2 ('assumed [10]') and Table 3: g = 1 1/day

    # =========================================================================
    # Andrographolide 5-day average antiviral efficacy eps_bar (Eq. 3, Tables 3
    # and 5; imported from upstream Yarnvitayalert & Saleewong 2023 [Ref 11]).
    # Default 0.6713 corresponds to 180 mg/day; override via params or event
    # columns to simulate Table 5 doses (30 mg/day: 0.6630; 45 mg/day: 0.6990;
    # 60 mg/day: 0.7211; 180 mg/day: 0.6713; 360 mg/day: 0.6534; untreated: 0).
    # =========================================================================
    efficacy_andrographolide <- fixed(0.6713)
    label("Five-day mean antiviral efficacy of andrographolide at 180 mg/day (fraction)") # Table 3 & Table 5 (180 mg/day row, from Ref [11]): eps_bar = 0.6713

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
    k_target_refractory     <- exp(lk_target_refractory)
    ktr_eclipse         <- exp(lktr_eclipse)
    delta_I2  <- exp(lkdeath_infected)
    p         <- exp(lk_production_virus)
    kdeath_immune <- exp(lkdeath_immune)
    g_imm     <- exp(lg_imm)
    T0        <- exp(ltarget0)
    V0        <- exp(lvirus0)

    # 2. Model 1 ODE system (Eq. 4, nonspecific innate immune response)
    d/dt(target)   <- -kinfect * target * virus - k_target_refractory * target * immune
    d/dt(eclipse)  <-  kinfect * target * virus - ktr_eclipse * eclipse
    d/dt(infected) <-  ktr_eclipse * eclipse - delta_I2 * infected
    d/dt(virus)    <-  (1 - efficacy_andrographolide) * p * infected - kel_virus * virus
    d/dt(immune)   <-  g_imm * eclipse - kdeath_immune * immune

    # 3. Initial conditions (Table 2; V(0) from Figures 4B/4E/5E)
    target(0)   <- T0
    eclipse(0)  <- 0
    infected(0) <- 0
    virus(0)    <- V0
    immune(0)   <- 0

    # 4. Derived outputs (within-host R0 from Eq. 14; viral-load observables)
    R0               <- (1 - efficacy_andrographolide) * p * kinfect * T0 / (kel_virus * delta_I2)
    viral_load       <- virus
    log10_viral_load <- log10(max(virus, 0) + 1e-12)
  })
}
