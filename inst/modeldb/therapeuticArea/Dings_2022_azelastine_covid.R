Dings_2022_azelastine_covid <- function() {
  description <- paste(
    "QSP. Coupled azelastine PK / SARS-CoV-2 virus-kinetic / COVID-19",
    "symptom-score model (Dings et al. 2022), fit by nonlinear mixed",
    "effects (NONMEM) to viral load and daily symptom records of 82",
    "mild-COVID-19 outpatients of the CARVIN trial who received placebo",
    "or intranasal azelastine nasal spray three times daily. The virus",
    "kinetics are the Goyal et al. 2020 within-host cytolytic model (this",
    "paper's reference 14): target cells 'target' are infected by free",
    "virus 'virus' at rate beta_t; infected cells 'infected' produce virus",
    "at rate prodv and die by an early density-dependent (innate) response",
    "delta*infected^kdens and a late saturable (acquired) response",
    "mkill*effector^rhill/(effector^rhill+phi_e^rhill); the acquired",
    "effector cascade runs precursor1 -> precursor2 -> effector. Azelastine",
    "is modelled as a local intranasal amount (the paper's PK model B): a",
    "bolus into a K-PD body-amount compartment 'depot_kpd' cleared at the",
    "nasal mucociliary rate kel, whose amount accelerates viral clearance",
    "through an Emax term clearv*(1+emax_drug*A/(A+ec50_drug)). A turnover",
    "model drives the COVID-19 symptom sum score 'symptom_score' from the",
    "number of infected cells via a Hill input, reported with an offset of",
    "20 (a sum score of 20 is the absence of symptoms). Estimated typical",
    "values (beta_t, clearv, the infection-to-diagnosis lag tdiag, the",
    "azelastine and symptom Emax terms, and the age/sex covariate effects",
    "on the effector-precursor proliferation rate) are from Table 2; the",
    "remaining virus-kinetic constants are fixed to Goyal 2020 as the paper",
    "reports. Interindividual variability was estimated on tdiag and on the",
    "symptom Emax; no IIV or residual variability was estimated for the PK",
    "because no azelastine concentrations were measured (see vignette).",
    sep = " "
  )

  reference <- paste(
    "Dings C, Meiser P, Holzer F, Flegel M, Selzer D, Nordmann E,",
    "Mahfoud F, Lehr T. (2022). Pharmacometric Modeling of the Impact of",
    "Azelastine Nasal Spray on SARS-CoV-2 Viral Load and Related Symptoms",
    "in COVID-19 Patients. Pharmaceutics 14(10):2059.",
    "doi:10.3390/pharmaceutics14102059.",
    sep = " "
  )
  vignette <- "Dings_2022_azelastine_covid"

  units <- list(
    time = "day",
    dosing = paste(
      "azelastine amount in micrograms, placed as a bolus into the K-PD",
      "compartment depot_kpd (the local intranasal amount of PK model B)"
    ),
    concentration = paste(
      "virus in copies/mL (log10 for the fitted output); target / infected",
      "cells and the effector-precursor cascade as cell counts; symptom",
      "sum score as a unitless 20-100 clinical score"
    )
  )

  # Within-host viral-dynamics states follow the registered canonicals
  # (target / infected / virus) and the numbered precursor chain
  # (precursor1 / precursor2). 'effector' is the paper-specific acquired
  # cytolytic effector-cell pool; 'symptom_score' is the paper-specific
  # turnover state carrying the symptom sum score in excess of the
  # symptom-free value of 20; 'symptom_sum_score' is the reported output
  # (state + 20).
  paper_specific_compartments <- c(
    "effector",
    "symptom_score",
    "symptom_sum_score"
  )

  # Mechanistic virus-kinetic, PK-effect, symptom-turnover and covariate
  # parameters specific to this paper's own model. beta_t (infectivity),
  # delta (infected-cell loss), emax / ec50 (sigmoid Emax), hill, kel and
  # kout are registered canonicals used directly.
  paper_specific_parameters <- c(
    "clearv",
    "ltdiag",
    "tdiag",
    "emax_drug",
    "ec50_drug",
    "emax_sym",
    "lemax_sym",
    "ec50_sym",
    "fem_prolif",
    "age_exp_prolif",
    "kdens",
    "prodv",
    "kprolif",
    "qdiff",
    "deltaE",
    "mkill",
    "rhill",
    "phi_e",
    "t0_target",
    "i0_infected",
    "m0_precursor"
  )

  dosing <- c("depot_kpd")

  compartmentData <- list(
    depot_kpd = list(
      analyte = "local intranasal azelastine amount (PK model B)",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    target = list(analyte = "susceptible target cells T", units = "cells", specimen = "tissue", verified = TRUE),
    infected = list(analyte = "SARS-CoV-2-infected cells I", units = "cells", specimen = "tissue", verified = TRUE),
    virus = list(analyte = "free SARS-CoV-2 virus V", units = "copies/mL", specimen = "tissue", verified = TRUE),
    precursor1 = list(
      analyte = "effector-precursor stage 1 (M1)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(
      analyte = "effector-precursor stage 2 (M2)",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    effector = list(
      analyte = "SARS-CoV-2-specific cytolytic effector cells E",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    symptom_score = list(
      analyte = "COVID-19 symptom sum score in excess of 20",
      units = "score",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AGE = list(
      description = "Age at study inclusion.",
      units = "years",
      type = "continuous",
      source_name = "age",
      notes = paste(
        "Covariate on the effector-precursor proliferation rate kprolif",
        "(late T-cell response) as (AGE/32)^age_exp_prolif; 32 years is the",
        "study-population median (Table 1). Older patients show a reduced",
        "late T-cell response (age_exp_prolif = -0.287)."
      )
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male).",
      units = "(binary)",
      type = "categorical",
      reference_category = "male (SEXF = 0)",
      source_name = "sex",
      notes = paste(
        "Covariate on the effector-precursor proliferation rate kprolif as",
        "fem_prolif^SEXF; female patients have a 95% increased late T-cell",
        "response (fem_prolif = 1.95)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 82L,
    n_studies = 1L,
    age_range = "19-60 years (median 32)",
    weight_range = "50-129 kg (median 72)",
    sex_female_pct = 51.2,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Mild COVID-19 outpatients (SARS-CoV-2 positive, not requiring",
      "hospitalisation) of the double-blind CARVIN trial. Most infections",
      "(92% of the 66% with a known variant) were the Alpha (B.1.1.7)",
      "variant. 8 of 90 enrolled patients were excluded for negative PCRs",
      "on >= 5 of 7 measurements; 565 viral-load and 859 symptom records",
      "from the remaining 82 patients were used."
    ),
    dose_range = paste(
      "Intranasal azelastine nasal spray, two puffs (one puff per nostril,",
      "140 uL/puff -> 0.28 mL) three times daily: placebo, 0.02% (0.2",
      "mg/mL -> 56 ug/administration) or 0.1% (1 mg/mL -> 280",
      "ug/administration), assumed at 08:00 / 14:00 / 20:00 for 11 days."
    ),
    regions = "Germany (CARVIN trial; data collected 3 March - 28 April 2021).",
    notes = paste(
      "The virus-kinetic structure and its fixed constants are the Goyal",
      "et al. 2020 within-host cytolytic model (reference 14). The PK",
      "driving the drug effect is the paper's PK model B (local intranasal",
      "amount, bolus into a K-PD compartment cleared at the 20-min nasal",
      "mucociliary rate); the companion plasma PK model A is packaged",
      "separately as Dings_2022_azelastine. The time origin of the ODE is",
      "the (per-subject) time of infection; study treatment and sampling",
      "begin at diagnosis, tdiag days later, implemented as an alag() on",
      "the azelastine dose."
    )
  )

  ini({
    # =======================================================================
    # Estimated typical values (Dings 2022 Table 2). All on the natural
    # scale as the paper reports, except tdiag and emax_sym which carry
    # lognormal IIV and so are entered log-transformed.
    # =======================================================================
    beta_t <- 8.89e-9
    label("Viral infectivity beta (1/virion/day)") # Table 2: beta = 8.89e-9 (RSE 1.2%), estimated
    clearv <- 1.92
    label("Virus elimination (clearance) rate gamma (1/day)") # Table 2: gamma = 1.92 (RSE 6.7%), estimated
    ltdiag <- log(6.51)
    label("Time between infection and diagnosis ALAG (day)") # Table 2: ALAG = 6.51 (RSE 3.2%), estimated
    emax_drug <- 0.37
    label("Maximum fractional acceleration of viral clearance by azelastine EmaxA (fraction)") # Table 2: EmaxA = 0.37 (RSE 2.9%), estimated
    ec50_drug <- 0.0629
    label("Intranasal azelastine amount for half-maximal clearance effect EC50A (ug)") # Table 2: EC50A = 0.0629 ug (RSE 5.1%), estimated
    fem_prolif <- 1.95
    label("Female multiplier on the effector-precursor proliferation rate, Sex-omega (unitless)") # Table 2: Sex-omega = 1.95 (RSE 9.8%), estimated
    age_exp_prolif <- -0.287
    label("Age exponent on the effector-precursor proliferation rate, Age-omega (unitless)") # Table 2: Age-omega = -0.287 (RSE 2.9%), estimated
    lemax_sym <- log(15)
    label("Log maximum symptom-score input rate EmaxI (unitless)") # Table 2: EmaxI = 15 (RSE 8.3%), estimated
    ec50_sym <- 5.01e5
    label("Infected-cell count for half-maximal symptom input EC50I (cells)") # Table 2: EC50I = 5.01e5 (RSE 9%), estimated
    hill <- 0.298
    label("Hill coefficient of the symptom-score input (unitless)") # Table 2: hill = 0.298 (RSE 5.9%), estimated
    kout <- 0.37
    label("Symptom-score output (turnover) rate Kout (1/day)") # Table 2: Kout = 0.37 (RSE 5.9%), estimated

    # =======================================================================
    # Fixed virus-kinetic constants (Goyal et al. 2020, this paper's
    # reference 14), as tabulated in Dings 2022 Table 2.
    # =======================================================================
    delta <- fixed(3.1)
    label("Innate density-dependent infected-cell death coefficient delta (1/day)") # Table 2: delta = 3.1 1/day [14], fixed
    kdens <- fixed(0.08)
    label("Density-dependence exponent k of the innate response (unitless)") # Table 2: k = 0.08 [14], fixed
    prodv <- fixed(398)
    label("Virus production rate pi (virions/cell/day)") # Table 2: pi = 398 1/day [14], fixed
    kprolif <- fixed(2.75e-5)
    label("Effector-precursor proliferation rate omega (1/day/cell)") # Table 2: omega = 2.75e-5 1/day/cell [14], fixed (typical value before covariates)
    qdiff <- fixed(2.4e-5)
    label("Effector-precursor differentiation rate q (1/day)") # Table 2: q = 2.4e-5 1/day [14], fixed
    deltaE <- fixed(1)
    label("Effector-cell elimination rate deltaE (1/day)") # Table 2: deltaE = 1 1/day [14], fixed
    mkill <- fixed(3)
    label("Maximum acquired (effector) per-cell killing rate m (1/day)") # Table 2: m = 3 1/day [14], fixed
    rhill <- fixed(10)
    label("Hill coefficient r of the acquired killing term (unitless)") # Table 2: r = 10 [14], fixed
    phi_e <- fixed(100)
    label("Effector level for half-maximal acquired killing phi (cells)") # Table 2: phi = 100 cells [14], fixed
    t0_target <- fixed(1e7)
    label("Baseline number of target cells T0 (cells)") # Table 2: T0 = 1e7 cells [14], fixed
    i0_infected <- fixed(1)
    label("Baseline number of infected cells I0 (cells)") # Table 2: I0 = 1 cell [14], fixed
    m0_precursor <- fixed(1)
    label("Baseline number of effector-precursor cells M0 (cells)") # Table 2: M0 = 1 cell [14], fixed

    # =======================================================================
    # PK model B (local intranasal azelastine amount): first-order K-PD
    # elimination at the nasal mucociliary-clearance rate.
    # =======================================================================
    lkel <- fixed(log(49.9))
    label("Local intranasal azelastine elimination rate (1/day)") # Table 2: kel = 49.9 1/day [20] (t1/2 = 20 min nasal mucociliary clearance), fixed

    # =======================================================================
    # Interindividual variability (Table 2) and residual error.
    # =======================================================================
    etaltdiag ~ 0.2906
    label("IIV on the infection-to-diagnosis lag tdiag") # Table 2: IIV ALAG = 58.0 %CV -> log(1 + 0.58^2) = 0.2906
    etalemax_sym ~ 0.4823
    label("IIV on the symptom-score EmaxI") # Table 2: IIV Emax = 78.7 %CV -> log(1 + 0.787^2) = 0.4823

    addSd_log10_viral_load <- 1.2
    label("Additive residual error on log10 viral load (log10 copies/mL)") # Table 2: AE = 1.2 SD log cp/mL (RSE 0.8%), estimated
    propSd_symptom_sum_score <- fixed(1e-9)
    label("Proportional residual error on the symptom sum score (fraction)") # Table 2: PE = 1e-9 %CV (RSE 2.6%), estimated at the boundary (essentially zero)
  })

  model({
    # =======================================================================
    # Individual infection-to-diagnosis lag and symptom Emax (lognormal IIV).
    # =======================================================================
    tdiag <- exp(ltdiag + etaltdiag)
    emax_sym <- exp(lemax_sym + etalemax_sym)
    kel <- exp(lkel)

    # =======================================================================
    # Covariate model on the effector-precursor proliferation rate (late
    # T-cell response): female and younger patients mount a stronger
    # response (Dings 2022 Table 2, Figure 1). Reference age = median 32 y.
    # =======================================================================
    kprolif_i <- kprolif * fem_prolif^SEXF * (AGE / 32)^age_exp_prolif

    # =======================================================================
    # Local intranasal azelastine amount (PK model B) accelerates viral
    # clearance through a sigmoid Emax term (Dings 2022 Figure 1).
    # =======================================================================
    drug_effect <- 1 + emax_drug * depot_kpd / (depot_kpd + ec50_drug)

    # =======================================================================
    # Per-cell infected-cell killing (Goyal 2020 Eq. 1 / Figure 1):
    #   innate (density-dependent): delta * infected^kdens
    #   acquired (saturable in E)  : mkill * effector^rhill/(effector^rhill + phi_e^rhill)
    # =======================================================================
    innate_percell <- delta * infected^kdens
    acquired_percell <- mkill * effector^rhill / (effector^rhill + phi_e^rhill)

    # =======================================================================
    # Within-host SARS-CoV-2 viral dynamics with the azelastine clearance
    # effect on the free-virus state (Dings 2022 Figure 1).
    # =======================================================================
    d/dt(depot_kpd) <- -kel * depot_kpd
    d/dt(target) <- -beta_t * virus * target
    d/dt(infected) <- beta_t * virus * target -
      innate_percell * infected - acquired_percell * infected
    d/dt(virus) <- prodv * infected - clearv * drug_effect * virus
    d/dt(precursor1) <- kprolif_i * infected * precursor1 - qdiff * precursor1
    d/dt(precursor2) <- qdiff * (precursor1 - precursor2)
    d/dt(effector) <- qdiff * precursor2 - deltaE * effector

    # Symptom sum-score turnover, driven by the number of infected cells
    # (Dings 2022 Figure 1, red). The state carries the score in excess of
    # the symptom-free value of 20.
    d/dt(symptom_score) <- emax_sym * infected^hill /
      (infected^hill + ec50_sym^hill) - kout * symptom_score

    # Time origin = time of infection; treatment and sampling start at
    # diagnosis (tdiag days later). The azelastine dose is lagged by tdiag.
    alag(depot_kpd) <- tdiag

    # Initial conditions (Goyal 2020; V0 = prodv*I0/clearv, M2(0) = E(0) = 0,
    # symptom excess 0 at infection).
    target(0) <- t0_target
    infected(0) <- i0_infected
    virus(0) <- prodv * i0_infected / clearv
    precursor1(0) <- m0_precursor
    precursor2(0) <- 0
    effector(0) <- 0
    symptom_score(0) <- 0

    # =======================================================================
    # Outputs: log10 viral load (fitted, additive residual on the log scale)
    # and the symptom sum score (state + the symptom-free offset of 20).
    # =======================================================================
    log10_viral_load <- log10(virus + 1e-12)
    log10_viral_load ~ add(addSd_log10_viral_load)

    symptom_sum_score <- symptom_score + 20
    symptom_sum_score ~ prop(propSd_symptom_sum_score)
  })
}
