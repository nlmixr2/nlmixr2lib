Ghosh_2021_covid19_patientA_qsp <- function() {
  description <- paste(
    "QSP. Within-host SARS-CoV-2 viral dynamics model with innate and",
    "adaptive immune responses and antiviral/vaccination interventions,",
    "calibrated to sputum viral load of COVID-19 Patient A from Wolfel et al.",
    "(2020). Eight ODE states: healthy uninfected target cells (target, H),",
    "infected cells (infected, I), free virus (virus, V), cytokines",
    "(cytokine, C), natural killer cells (nkcell, N), cytotoxic T lymphocytes",
    "(tcell, T), B lymphocytes (bcell, B), and antibodies (antibody, A) with",
    "a Heaviside step-function activation delay tau_ab (0 for vaccinated",
    "hosts). Antiviral efficacy enters via fractional blockade of infection",
    "(eps1) and viral production (eps2), both defaulting to 0 (untreated,",
    "Eq. 1). Deterministic nonlinear least-squares fit: five viral-kinetics",
    "parameters (beta, k1, p2, p3, mu3) were estimated per patient with no",
    "IIV or residual error reported. Sibling model for Patient B is",
    "Ghosh_2021_covid19_patientB_qsp.",
    sep = " "
  )
  reference <- paste(
    "Ghosh I (2021). Within Host Dynamics of SARS-CoV-2 in Humans: Modeling",
    "Immune Responses and Antiviral Treatments. SN Computer Science 2(6):482.",
    "doi:10.1007/s42979-021-00919-8. PMID:34661166. PMCID:PMC8506088.",
    "Calibrated to daily sputum viral load data (Appendix A, Table 2)",
    "digitized from Wolfel et al. (2020) Nature 581(7809):465-469,",
    "doi:10.1038/s41586-020-2196-x.",
    sep = " "
  )
  vignette <- "Ghosh_2021_covid19_qsp"

  paper_specific_compartments <- c("cytokine", "nkcell", "tcell", "antibody")

  paper_specific_parameters <- c(
    "lk_neutralization_antibody",
    "lprod_ab",
    "infected0",
    "cytokine0",
    "nkcell0",
    "tcell0",
    "bcell0",
    "antibody0",
    "lk_neutralization_cytokine"
  )

  units <- list(
    time = "day",
    dosing = "none (antiviral treatment enters as fractional efficacies eps1 and eps2; vaccination sets tau_ab = 0)",
    concentration = "copies/mL for virus (observed as log10 copies/mL); cells/mL for target, infected, cytokine, nkcell, tcell, and bcell; molecules/mL for antibody"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "healthy uninfected host target cells (H)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    infected = list(
      analyte = "SARS-CoV-2 infected host cells (I)",
      units = "cells/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "free SARS-CoV-2 viral particles (V)",
      units = "copies/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    cytokine = list(
      analyte = "innate immune cytokines / interferons (C)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    nkcell = list(
      analyte = "natural killer (NK) cells (N)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    tcell = list(
      analyte = "cytotoxic T lymphocytes (T)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    bcell = list(
      analyte = "B lymphocytes (B)",
      units = "cells/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    antibody = list(
      analyte = "SARS-CoV-2-specific IgM/IgG antibodies (A)",
      units = "molecules/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_observations = 19L,
    n_studies = 1L,
    disease_state = "hospitalized COVID-19 (SARS-CoV-2 infection)",
    dose_range = "No antiviral treatment during observed sputum sampling; antiviral efficacies eps1 and eps2 (0-1) evaluated by simulation.",
    regions = "Germany (Munich hospital cohort from Wolfel et al. 2020)",
    notes = paste(
      "Patient A of Ghosh (2021) Model Validation Using Real Data (Appendix A,",
      "Table 2): 19 daily sputum viral load measurements (days 4 to 22, log10",
      "RNA copies/mL) digitized from Wolfel et al. (2020). No patient-level",
      "demographics (age, sex, body weight) are reported in Ghosh (2021).",
      "Sibling Patient B fit is Ghosh_2021_covid19_patientB_qsp.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Estimated viral-kinetics parameters for Patient A
    # (Section 'Model Validation Using Real Data', MATLAB fminsearchbnd)
    # ------------------------------------------------------------------
    lkinfect <- log(1.7505e-6)
    label("Infection rate of healthy cells by free virus beta (mL/(copies*day))") # Model Validation Using Real Data: Patient A beta = 1.7505e-6 mL/(RNA copies*day)
    lprod_virus <- log(379)
    label("Viral production rate from infected cells k1 (1/day)") # Model Validation Using Real Data: Patient A k1 = 379 day^-1 (Table 1 unit day^-1)
    lk_neutralization_cytokine <- log(0.2805)
    label("Viral neutralization rate by cytokines p2 (mL/(cells*day))") # Model Validation Using Real Data: Patient A p2 = 0.2805 mL/(cells*day)
    lk_neutralization_antibody <- log(0.0316)
    label("Viral neutralization rate by antibodies p3 (mL/(molecules*day))") # Model Validation Using Real Data: Patient A p3 = 0.0316 mL/(molecules*day)
    lkel_virus <- log(0.8108)
    label("Clearance rate of free virus mu3 (1/day)") # Model Validation Using Real Data: Patient A mu3 = 0.8108 day^-1

    # ------------------------------------------------------------------
    # Literature and assumed parameters held constant during fitting
    # (Table 1 and Section 'Model Validation Using Real Data')
    # ------------------------------------------------------------------
    lkprod_target <- fixed(log(4e3))
    label("Production rate of healthy cells Pi (cells/mL/day)") # Table 1: Pi = 4e3 cells mL^-1 day^-1 [41]
    lslope_inhibition_virus <- fixed(log(0.5))
    label("Strength of viral immunosuppression gamma; assumed (mL/copies)") # Table 1: gamma = 0.5 mL (RNA copies)^-1 (assumed)
    lkkill_tcell <- fixed(log(0.001))
    label("Rate of infected-cell killing by T cells p1; assumed (mL/(cells*day))") # Table 1: p1 = 0.001 mL cells^-1 day^-1 (assumed)
    lkdeg_antibody_virus <- fixed(log(3e-7))
    label("Rate of antibody neutralization by virus p4; assumed (mL/(copies*day))") # Table 1: p4 = 3e-7 mL (RNA copies)^-1 day^-1 (assumed)
    lkkill_nkcell <- fixed(log(5.74e-4))
    label("Rate of infected-cell killing by NK cells p5 (mL/(cells*day))") # Table 1: p5 = 5.74e-4 mL cells^-1 day^-1 [37]
    lkprod_cytokine <- fixed(log(5))
    label("Cytokine production rate by infected cells k2; assumed (1/day)") # Table 1 range (0-10) day^-1 (assumed); Model Validation Using Real Data: k2 = 5
    lkprod_nkcell <- fixed(log(0.52))
    label("Activation rate of NK cells by cytokines r (1/day)") # Table 1: r = 0.52 day^-1 [37]
    lkgrow_tcell <- fixed(log(0.1))
    label("Activation rate of T cells by cytokines lambda1 (mL/(cells*day))") # Table 1: lambda1 = 0.1 mL cells^-1 day^-1 [35]
    lkgrow_bcell <- fixed(log(0.01))
    label("Activation rate of B cells by T cells lambda2 (mL/(cells*day))") # Table 1: lambda2 = 0.01 mL cells^-1 day^-1 [35]
    lprod_ab <- fixed(log(0.05))
    label("Antibody production rate by B cells eta; assumed (1/day)") # Table 1 range (0-1) day^-1 (assumed); Model Validation Using Real Data: eta = 0.05
    lkdeath_target <- fixed(log(0.14))
    label("Natural death rate of healthy cells mu1 (1/day)") # Table 1: mu1 = 0.14 day^-1 [35]
    lkdeath_infected <- fixed(log(0.65))
    label("Natural death rate of infected cells mu2; assumed (1/day)") # Table 1 range (0-1) day^-1 (assumed); Model Validation Using Real Data: mu2 = 0.65
    lkdeg_cytokine <- fixed(log(0.7))
    label("Natural death rate of cytokines mu4; assumed (1/day)") # Table 1: mu4 = 0.7 day^-1 (assumed)
    lkdeath_nkcell <- fixed(log(0.07))
    label("Natural death rate of NK cells mu5 (1/day)") # Table 1: mu5 = 0.07 day^-1 [37]
    lkdeath_tcell <- fixed(log(1))
    label("Natural death rate of T cells mu6; assumed (1/day)") # Table 1: mu6 = 1 day^-1 (assumed)
    lkdeath_bcell <- fixed(log(0.2))
    label("Natural death rate of B cells mu7; assumed (1/day)") # Table 1: mu7 = 0.2 day^-1 (assumed)
    lkdeg_antibody <- fixed(log(0.07))
    label("Natural death rate of antibodies mu8; assumed (1/day)") # Table 1: mu8 = 0.07 day^-1 (assumed)
    tdelay_antibody <- fixed(7)
    label("Time delay for antibody production tau; 0 when vaccinated (day)") # Table 1 range 7-14 days [42]; Figs. 2-7: tau = 7 days (0 for vaccinated hosts in Fig. 7)

    # ------------------------------------------------------------------
    # Antiviral treatment efficacy parameters (Eq. 6; 0 = untreated)
    # ------------------------------------------------------------------
    efficacy_infection <- fixed(0)
    label("Antiviral efficacy blocking healthy-cell infection epsilon1; 0 untreated (fraction)") # Eq. 6, Model with Antiviral Treatment: (1 - eps1) * beta * H * V
    efficacy_production <- fixed(0)
    label("Antiviral efficacy blocking viral production epsilon2; 0 untreated (fraction)") # Eq. 6, Model with Antiviral Treatment: (1 - eps2) * k1 * I

    # ------------------------------------------------------------------
    # Initial conditions (Section 'Numerical Simulation')
    # ------------------------------------------------------------------
    target0 <- fixed(4e5)
    label("Initial healthy cell concentration H(0) (cells/mL)") # Numerical Simulation: H(0) = 4e5 cells/mL
    infected0 <- fixed(3e-4)
    label("Initial infected cell concentration I(0) (cells/mL)") # Numerical Simulation: I(0) = 3e-4 cells/mL
    virus0 <- fixed(357)
    label("Initial viral load V(0) (copies/mL)") # Numerical Simulation: V(0) = 357 RNA copies/mL
    cytokine0 <- fixed(0)
    label("Initial cytokine concentration C(0) (cells/mL)") # Numerical Simulation: C(0) = 0 cells/mL
    nkcell0 <- fixed(100)
    label("Initial NK cell concentration N(0) (cells/mL)") # Numerical Simulation: N(0) = 100 cells/mL
    tcell0 <- fixed(500)
    label("Initial T cell concentration T(0) (cells/mL)") # Numerical Simulation: T(0) = 500 cells/mL
    bcell0 <- fixed(100)
    label("Initial B cell concentration B(0) (cells/mL)") # Numerical Simulation: B(0) = 100 cells/mL
    antibody0 <- fixed(0)
    label("Initial antibody concentration A(0) (molecules/mL)") # Numerical Simulation: A(0) = 0 molecules/mL
  })

  model({
    # Back-transform log-scale positive rate constants
    kinfect <- exp(lkinfect)
    prod_virus <- exp(lprod_virus)
    k_neutralization_cytokine <- exp(lk_neutralization_cytokine)
    k_neutralization_antibody <- exp(lk_neutralization_antibody)
    kel_virus <- exp(lkel_virus)

    kprod_target <- exp(lkprod_target)
    slope_inhibition_virus <- exp(lslope_inhibition_virus)
    kkill_tcell <- exp(lkkill_tcell)
    kdeg_antibody_virus <- exp(lkdeg_antibody_virus)
    kkill_nkcell <- exp(lkkill_nkcell)
    kprod_cytokine <- exp(lkprod_cytokine)
    kprod_nkcell <- exp(lkprod_nkcell)
    kgrow_tcell <- exp(lkgrow_tcell)
    kgrow_bcell <- exp(lkgrow_bcell)
    prod_ab <- exp(lprod_ab)
    kdeath_target <- exp(lkdeath_target)
    kdeath_infected <- exp(lkdeath_infected)
    kdeg_cytokine <- exp(lkdeg_cytokine)
    kdeath_nkcell <- exp(lkdeath_nkcell)
    kdeath_tcell <- exp(lkdeath_tcell)
    kdeath_bcell <- exp(lkdeath_bcell)
    kdeg_antibody <- exp(lkdeg_antibody)

    # Initial conditions (Section 'Numerical Simulation')
    target(0) <- target0
    infected(0) <- infected0
    virus(0) <- virus0
    cytokine(0) <- cytokine0
    nkcell(0) <- nkcell0
    tcell(0) <- tcell0
    bcell(0) <- bcell0
    antibody(0) <- antibody0

    # Heaviside step function G(t - tau) for adaptive antibody activation
    # (Eq. 1 and Eq. 6: 1 if t > tau, 0 if t < tau; vaccination sets tau_ab = 0)
    ab_active <- (t > tdelay_antibody)

    # Eight-state ODE system (Eq. 1 when eps1 = eps2 = 0; Eq. 6 with antivirals)
    d/dt(target) <- kprod_target - (1 - efficacy_infection) * kinfect * target * virus - kdeath_target * target
    d/dt(infected) <- (1 - efficacy_infection) * kinfect * target * virus -
      kkill_tcell * tcell * infected - kkill_nkcell * nkcell * infected - kdeath_infected * infected
    d/dt(virus) <- (1 - efficacy_production) * prod_virus * infected -
      k_neutralization_cytokine * cytokine * virus - k_neutralization_antibody * antibody * virus - kel_virus * virus
    d/dt(cytokine) <- kprod_cytokine * infected / (1 + slope_inhibition_virus * virus) - kdeg_cytokine * cytokine
    d/dt(nkcell) <- kprod_nkcell * cytokine - kdeath_nkcell * nkcell
    d/dt(tcell) <- kgrow_tcell * cytokine * tcell - kdeath_tcell * tcell
    d/dt(bcell) <- kgrow_bcell * tcell * bcell - kdeath_bcell * bcell
    d/dt(antibody) <- ab_active * prod_ab * bcell -
      kdeg_antibody_virus * antibody * virus - kdeg_antibody * antibody

    # Derived reproduction numbers (Eq. 2 and Eq. 7) and log10 viral load
    R0 <- kprod_target * kinfect * prod_virus / (kdeath_target * kdeath_infected * kel_virus)
    Rc <- (1 - efficacy_infection) * (1 - efficacy_production) * R0
    log10_viral_load <- log10(max(virus, 1e-12))
  })
}
