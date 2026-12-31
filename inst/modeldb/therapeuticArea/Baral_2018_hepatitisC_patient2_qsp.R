Baral_2018_hepatitisC_patient2_qsp <- function() {
  description <- paste(
    "QSP. Deterministic within-host hepatitis C virus (HCV) viral-kinetics model",
    "with cytotoxic T lymphocyte (CTL) activation and exhaustion (the 'immunologic",
    "hypothesis' for cure after the end of direct-acting antiviral treatment,",
    "EOT+/SVR) of Baral et al. (2018), parameterised for patient 2 (paritaprevir/ritonavir",
    "+ ombitasvir + dasabuvir + ribavirin for 24 days; Figure 3b, Table 1 footnote). Four ODEs: target hepatocytes,",
    "infected hepatocytes, free virus and the scaled CTL population. Treatment is a",
    "constant efficacy eps that blocks virion production for 0 <= t <= t_treat and",
    "vanishes afterwards; no dosing events. Initial conditions are the untreated",
    "chronic steady state implied by the printed parameters; the CTL killing",
    "constant m is derived from delta = omega + m * E0. No between-subject",
    "variability and no residual error. Companion file for patient 1:",
    "Baral_2018_hepatitisC_patient1_qsp."
  )
  reference <- paste(
    "Baral S, Roy R, Dixit NM. Modeling how reversal of immune exhaustion elicits",
    "cure of chronic hepatitis C after the end of treatment with direct-acting",
    "antiviral agents. Immunol Cell Biol. 2018;96(9):969-980.",
    "doi:10.1111/imcb.12161. PMID 29744934. PMCID PMC6220890.",
    "Structural model: Results, Equations 1-4. Parameter values: Table 1, its",
    "footnote for the Figure 3b patient and the Figure 3b legend; n = 3 and the steady-state relations from Methods",
    "('Comparisons of model predictions with patient data'). Patient data from",
    "Hasin et al., World J Hepatol 2016;8:858-862 (doi:10.4254/wjh.v8.i20.858)."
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
    dose_range = "Paritaprevir/ritonavir, ombitasvir and dasabuvir plus ribavirin for 24 days (doses not restated in Baral 2018)",
    regions = "Israel (case from Hasin 2016)",
    notes = paste(
      "Individual fit to digitised viral loads of a single published case",
      "(Hasin 2016): last on-treatment sample at day 14, first post-treatment",
      "sample at day 64 (undetectable, and undetectable for over 7 months past",
      "the end of treatment). Because sampling was sparse, eps and c were fixed",
      "to the patient 1 estimates and only delta was fitted (MATLAB NLINFIT,",
      "reduced basic model with E held at E0); dE and kD are the minimal values",
      "giving SVR after 24 days but not after any shorter course. Demographics",
      "are not reported in Baral 2018."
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

    # ---- Patient 2 viral-kinetic estimates (Table 1 footnote; Figure 3b legend) ----
    ldelta <- log(0.204); label("Total death rate constant of infected cells at baseline delta = omega + m*E0 (1/day)") # Figure 3b legend: delta = 0.204 (0.200-0.208) day-1 (Table 1 footnote rounds to 0.2)
    eps <- fixed(0.9991); label("Efficacy of DAA treatment in blocking virion production eps (fraction)") # Figure 3b legend: eps = 0.9991, the same as patient 1 (Methods: set to the patient 1 estimate)
    lc_virus <- fixed(log(6.3)); label("Free-virus clearance rate constant c (1/day)") # Figure 3b legend: c = 6.3 day-1, the same as patient 1 (Methods: set to the patient 1 estimate)
    lp_virus <- log(35.7); label("Virion production rate per infected cell p (copies/cell/day)") # Table 1 footnote and Figure 3b legend: p = 35.7 virions cell-1 day-1
    ld_exh <- log(6); label("Antigen-induced exhaustion rate constant of effector cells dE (1/day)") # Table 1 footnote and Figure 3b legend: dE = 6 day-1 (minimal estimate)
    lkd_exh <- log(1.95e3); label("Infected-cell level for half-maximal effector exhaustion kD (cells/mL)") # Table 1 footnote and Figure 3b legend: kD = 1.95 x 10^3 cells mL-1 (minimal estimate)
    t_treat <- fixed(24); label("Duration of DAA treatment tau_d (day)") # Methods 'Patient data': paritaprevir, ombitasvir, dasabuvir plus ritonavir and ribavirin for 24 days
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
