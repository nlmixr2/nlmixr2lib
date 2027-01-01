Baral_2018_hepatitisC_patient1_qsp <- function() {
  description <- paste(
    "QSP. Deterministic within-host hepatitis C virus (HCV) viral-kinetics model",
    "with cytotoxic T lymphocyte (CTL) activation and exhaustion (the 'immunologic",
    "hypothesis' for cure after the end of direct-acting antiviral treatment,",
    "EOT+/SVR) of Baral et al. (2018), parameterised for patient 1 (sofosbuvir +",
    "ribavirin for 27 days; Figure 3a, Table 1). Four ODEs: target hepatocytes,",
    "infected hepatocytes, free virus and the scaled CTL population. Treatment is a",
    "constant efficacy eps that blocks virion production for 0 <= t <= t_treat and",
    "vanishes afterwards; no dosing events. Initial conditions are the untreated",
    "chronic steady state implied by the printed parameters; the CTL killing",
    "constant m is derived from delta = omega + m * E0. No between-subject",
    "variability and no residual error. Companion file for patient 2:",
    "Baral_2018_hepatitisC_patient2_qsp."
  )
  reference <- paste(
    "Baral S, Roy R, Dixit NM. Modeling how reversal of immune exhaustion elicits",
    "cure of chronic hepatitis C after the end of treatment with direct-acting",
    "antiviral agents. Immunol Cell Biol. 2018;96(9):969-980.",
    "doi:10.1111/imcb.12161. PMID 29744934. PMCID PMC6220890.",
    "Structural model: Results, Equations 1-4. Parameter values: Table 1 and the",
    "Figure 3a legend; n = 3 and the steady-state relations from Methods",
    "('Comparisons of model predictions with patient data'). Patient data from",
    "Meissner et al., Open Forum Infect Dis 2014;1:ofu013 (doi:10.1093/ofid/ofu013)."
  )
  vignette <- "Baral_2018_hepatitisC_qsp"

  units <- list(
    time = "day",
    dosing = "no dosing events (treatment enters as a constant efficacy eps on virion production for 0 <= t <= t_treat days)",
    concentration = "cells/mL for target, infected and ctl; copies/mL for virus"
  )

  # The scaled HCV-specific CTL (effector) population E of Equation 4 has no
  # canonical state; `target`, `infected` and `virus` are canonical.
  paper_specific_compartments <- c("ctl")

  paper_specific_parameters <- c(
    "s_target",
    "d_target",
    "beta_inf",
    "omega_inf",
    "eps",
    "t_treat",
    "lambda_ctl",
    "b_ctl",
    "mu_ctl",
    "kb_ctl",
    "lc_virus",
    "lp_virus",
    "ld_exh",
    "lkd_exh",
    "n_exh"
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected target hepatocytes (T)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected hepatocytes (I)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free HCV virions in plasma (V)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    ctl = list(
      analyte = "scaled HCV-specific cytotoxic T lymphocyte (effector) population (E)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    disease_state = paste(
      "Chronic hepatitis C who achieved sustained virological response despite",
      "detectable viremia at the end of an ultra-short DAA course (EOT+/SVR)"
    ),
    dose_range = "Sofosbuvir plus ribavirin for 27 days (doses not restated in Baral 2018)",
    regions = "United States (case from Meissner 2014)",
    notes = paste(
      "Individual fit to digitised viral loads of a single published case",
      "(Meissner 2014): last on-treatment sample at day 21, next sample at day",
      "475 (undetectable). Only the on-treatment data were fitted (MATLAB",
      "NLINFIT, reduced basic model with E held at E0) for delta, eps and c;",
      "the exhaustion parameters dE and kD are the minimal values giving SVR",
      "after 27 days but not after any shorter course. Demographics are not",
      "reported in Baral 2018."
    )
  )

  ini({
    # ---- Fixed host and CTL constants (Table 1; Methods 'Parameter estimates') ----
    s_target <- fixed(1e5); label("Target hepatocyte production rate s (cells/mL/day)") # Table 1: s = 10^5 cells mL-1 day-1
    d_target <- fixed(0.01); label("Target hepatocyte death rate constant dT (1/day)") # Table 1: dT = 0.01 day-1
    beta_inf <- fixed(1e-8); label("Infectivity of free virus beta (mL/(copies*day))") # Table 1: beta = 1 x 10^-8 mL cells-1 day-1
    omega_inf <- fixed(0.01); label("CTL-independent death rate constant of infected cells omega (1/day)") # Table 1: omega = 0.01 day-1 (omega = dT)
    lambda_ctl <- fixed(1); label("Effector cell recruitment rate lambda (cells/mL/day)") # Table 1: lambda = 1 cells mL-1 day-1
    b_ctl <- fixed(1); label("Antigen-induced proliferation rate constant of effector cells bE (1/day)") # Table 1: bE = 1 day-1
    mu_ctl <- fixed(2); label("Death rate constant of effector cells mu (1/day)") # Table 1: mu = 2 day-1
    kb_ctl <- fixed(1e3); label("Infected-cell level for half-maximal effector proliferation kB (cells/mL)") # Table 1: kB = 10^3 cells mL-1
    n_exh <- fixed(3); label("Hill coefficient for effector exhaustion n (unitless)") # Methods: 'we let n = 3, a value used previously' (Table 1: n > 1)

    # ---- Patient 1 viral-kinetic estimates (Table 1; Figure 3a legend) ----
    ldelta <- log(0.059); label("Total death rate constant of infected cells at baseline delta = omega + m*E0 (1/day)") # Table 1: delta = 0.059 [0.026-0.092] day-1 (best fit, Figure 3a)
    eps <- 0.9991; label("Efficacy of DAA treatment in blocking virion production eps (fraction)") # Table 1: eps = 0.9991 [0.9988-0.9994] (best fit, Figure 3a)
    lc_virus <- log(6.3); label("Free-virus clearance rate constant c (1/day)") # Table 1: c = 6.3 [5.8-6.8] day-1 (best fit, Figure 3a)
    lp_virus <- log(4.4); label("Virion production rate per infected cell p (copies/cell/day)") # Table 1: p = 4.4 virions cell-1 day-1 (derived from V0, Figure 3a legend)
    ld_exh <- log(4); label("Antigen-induced exhaustion rate constant of effector cells dE (1/day)") # Table 1: dE = 4 day-1 (minimal value, Figure 3a)
    lkd_exh <- log(2.67e4); label("Infected-cell level for half-maximal effector exhaustion kD (cells/mL)") # Figure 3a legend: kD = 2.67 x 10^4 cells mL-1 (Table 1 rounds to 2.7 x 10^4)
    t_treat <- fixed(27); label("Duration of DAA treatment tau_d (day)") # Methods 'Patient data': sofosbuvir and ribavirin for 27 days
  })

  model({
    # 1. Back-transformed parameters
    delta <- exp(ldelta)
    c_virus <- exp(lc_virus)
    p_virus <- exp(lp_virus)
    d_exh <- exp(ld_exh)
    kd_exh <- exp(lkd_exh)

    # 2. Pre-treatment chronic steady state (Methods): T0 = s/(dT + beta*V0),
    # I0 = beta*V0*T0/delta and p = c*V0/I0, solved here for V0 from the printed p;
    # E0 sets Equation 4 to zero and m follows from delta = omega + m*E0.
    v0 <- p_virus * s_target / (c_virus * delta) - d_target / beta_inf
    t0 <- s_target / (d_target + beta_inf * v0)
    i0 <- beta_inf * v0 * t0 / delta
    e0 <- lambda_ctl /
      (mu_ctl + d_exh * i0^n_exh / (kd_exh^n_exh + i0^n_exh) - b_ctl * i0 / (kb_ctl + i0))
    m_ctl <- (delta - omega_inf) / e0

    target(0) <- t0
    infected(0) <- i0
    virus(0) <- v0
    ctl(0) <- e0

    # 3. Treatment: constant efficacy during 0 <= t <= t_treat, zero afterwards
    eps_t <- eps * (t <= t_treat)

    # 4. ODE system (Equations 1-4)
    act_ctl <- b_ctl * infected / (kb_ctl + infected)
    exh_ctl <- d_exh * infected^n_exh / (kd_exh^n_exh + infected^n_exh)

    d/dt(target) <- s_target - d_target * target - beta_inf * virus * target
    d/dt(infected) <- beta_inf * virus * target - omega_inf * infected - m_ctl * ctl * infected
    d/dt(virus) <- p_virus * (1 - eps_t) * infected - c_virus * virus
    d/dt(ctl) <- lambda_ctl + act_ctl * ctl - exh_ctl * ctl - mu_ctl * ctl

    # 5. Outputs
    viral_load <- virus
    log10_viral_load <- log10(max(virus, 1e-30))
  })
}
