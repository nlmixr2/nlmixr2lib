Mainou_2026_shiv_rebound_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (infant rhesus macaque, Macaca mulatta). Within-host",
    "standard viral-dynamics (target-cell-limited) model of SHIV acute",
    "infection and post-ATI viral rebound, fit in a nonlinear mixed-effects",
    "framework to plasma viral-load measurements in 10 postnatally",
    "SHIV.C.CH505.375H.dCT-infected, ART-treated infant rhesus macaques",
    "(the 'Late ART' arm). Three ODE states: rescaled uninfected target",
    "cells 'target' (T/T0, dimensionless, target(0) = 1), rescaled infected",
    "cells 'infected' (I/T0) and free virus 'virus' (copies/mL). Target",
    "cells are produced at rate lambda = d_target * T0, die at rate",
    "d_target (fixed 0.01/day) and are infected by free virus at mass-action",
    "rate beta; infected cells die at rate delta; free virus is produced at",
    "the structurally composite rate pT0 (= viral production rate p times the",
    "initial target-cell number T0, which are not separately identifiable) and",
    "cleared at rate c (fixed population value, with between-subject",
    "variability retained). Infection stage (acute vs post-ATI rebound) enters",
    "as the binary covariate REBOUND acting additively on log10(pT0) and",
    "log10(beta): rebound decreases pT0 (by ~2 log10) and increases beta. The",
    "observation log10_viral_load = log10(virus) carries a constant (additive)",
    "residual error on the log10 scale. tstart gates the onset of exponential",
    "viral growth; the small viral seed virus(0) is a non-identifiable",
    "modelling convention (fixed to 1 copy/mL) whose value only shifts the",
    "absolute onset time, which tstart absorbs. This packaged model is the",
    "author's fully-reported worked example (Table 2 = Supplementary Figure",
    "S2 = ensemble model code 111AC1, with viral clearance fixed to c = 3/day",
    "and a correlation between the random effects of c and log10(beta)); it is",
    "one of an ensemble of 13 comparably-supported parameterizations that",
    "differ only in which parameters carry the acute-vs-rebound covariate",
    "(the structural ODEs are identical). Deterministic/mechanistic model fit",
    "in Monolix; no drug PK is modelled (ART only suppresses virus between the",
    "acute and rebound phases).",
    sep = " "
  )
  reference <- paste(
    "Mainou E, Berendam SJ, Obregon-Perko V, Uffman EA, Phan CT, Shaw GM,",
    "Bar KJ, Kumar MR, Fray EJ, Siliciano JM, Siliciano RF, Silvestri G,",
    "Permar SR, Fouda GG, McCarthy J, Chahroudi A, Conway JM, Chan C. (2026).",
    "Comparative Analysis of Within-Host Dynamics of Acute Infection and Viral",
    "Rebound Dynamics in Postnatally SHIV-Infected ART-Treated Infant Rhesus",
    "Macaques. Viruses 18(10):1076. doi:10.3390/v18101076.",
    "Structural model from Methods 'The Model' (Figure 2) and Table 1;",
    "parameter values from Supplementary Table S7 (model 111AC1), consistent",
    "with the rounded main-text Table 2.",
    sep = " "
  )
  vignette <- "Mainou_2026_shiv_rebound"

  # target / infected / virus are canonical within-host viral-dynamics
  # compartments (also used by Dodds_2021_covid19_viralkinetic and
  # Canini_2015_danoprevir). No paper-specific compartments.

  units <- list(
    time = "day",
    dosing = "no dosing (within-host viral-dynamics model; no drug in the model)",
    concentration = paste(
      "virus in copies/mL; target and infected cells are rescaled by the",
      "initial target-cell number T0 and are dimensionless (target(0) = 1)"
    )
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. verified = TRUE -- checked against Mainou 2026
  # Methods 'The Model' and Table 1.
  paper_specific_parameters <- c(
    "log10pt0",
    "ltstart",
    "rebound_log10beta",
    "rebound_log10pt0"
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected target cells, rescaled by initial target-cell number T0 (T/T0)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells, rescaled by initial target-cell number T0 (I/T0)",
      units = "dimensionless",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "plasma free virus (SHIV RNA)",
      units = "copies/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  # REBOUND is an infection-phase (epoch) indicator specific to this
  # within-host acute-vs-rebound comparison design, not a reusable
  # subject-level demographic covariate, so it is documented here as a
  # paper-specific covariate rather than added to the canonical register
  # (the same treatment Pires de Mello 2018 gives its in-vitro driver
  # covariate). checkModelConventions() emits an advisory warning for it.
  covariateData <- list(
    REBOUND = list(
      description = paste(
        "Infection-stage indicator. 1 = post-ATI viral rebound phase;",
        "0 = acute (pre-ART) infection phase. In Mainou 2026 the stage of",
        "infection is treated as a categorical covariate; in the packaged",
        "model (ensemble model 111AC1) it acts additively on log10(pT0) and",
        "log10(beta)."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (acute infection phase)",
      notes = paste(
        "Paper-specific covariate, not in inst/references/covariate-columns.md:",
        "it indexes the infection epoch (acute vs post-treatment-interruption",
        "rebound) within the same animal, not a subject-level demographic.",
        "Rebound decreases log10(pT0) by 2.107 and increases log10(beta) by",
        "1.185 (Supplementary Table S7, model 111AC1)."
      ),
      source_name = "Dynamics (acute / rebound), Mainou 2026 Methods 'Model Fitting'"
    )
  )

  population <- list(
    species = "rhesus macaque (infant, Macaca mulatta)",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "Infants; orally challenged with SHIV at 4-5 weeks of age",
    disease_state = paste(
      "Postnatal oral SHIV.C.CH505.375H.dCT infection ('Late ART' arm:",
      "ART started 8 weeks post-infection, continued at least 52 weeks,",
      "then analytic treatment interruption (ATI) with monitoring to a",
      "common endpoint of 168 days post-ATI)."
    ),
    notes = paste(
      "Plasma viral load monitored weekly pre-ART (acute phase) and twice",
      "weekly post-ATI (rebound phase); assay limit of detection 60",
      "copies/mL (values below were treated as censored in the fit). Only",
      "the Late-ART arm (10 of 30 animals) had sufficient acute-phase",
      "longitudinal data for the comparison. Daily ART was subcutaneous",
      "dolutegravir + tenofovir + emtricitabine; the drugs are not part of",
      "this within-host model, which describes only the untreated acute and",
      "post-ATI rebound viral kinetics."
    )
  )

  ini({
    # =====================================================================
    # Structural viral-dynamics parameters. Mainou 2026 rescales target and
    # infected cells by the initial target-cell number T0, fixes the target-
    # cell death rate d = 0.01/day and sets lambda = d * T0, and estimates
    # beta, delta, the composite pT0 (= p * T0), c and tstart. Values are the
    # population estimates of ensemble model 111AC1 (Supplementary Table S7;
    # rounded in main-text Table 2). log10(pT0) and log10(beta) are estimated
    # on the log10 scale (Normal) as the paper reports them and are back-
    # transformed with 10^(.) in model(); delta, c and tstart are log-normal.
    # =====================================================================
    ldelta <- log(0.17)
    label("Infected-cell death rate delta (1/day)") # Table S7 model 111AC1: delta_pop = 0.17

    log10pt0 <- 6.416
    label("log10 of the composite viral production rate x initial target-cell number pT0 (copies/mL/day)") # Table S7 model 111AC1: log10pT0_pop = 6.416
    rebound_log10pt0 <- -2.107
    label("Additive rebound effect on log10 pT0 (unitless)") # Table S7 model 111AC1: rebound modifier on log10pT0 = -2.107

    lc <- fixed(log(3))
    label("Virion clearance rate c (1/day)") # Methods: c fixed to 3/day; Table S7 model 111AC1 c = 3

    log10beta <- -4.946
    label("log10 of the mass-action infectivity beta (mL/day)") # Table S7 model 111AC1: log10beta_pop = -4.946
    rebound_log10beta <- 1.185
    label("Additive rebound effect on log10 beta (unitless)") # Table S7 model 111AC1: rebound modifier on log10beta = 1.185

    ltstart <- log(3.114)
    label("Onset of exponential viral growth tstart (day)") # Table S7 model 111AC1: tstart_pop = 3.114

    ld_target <- fixed(log(0.01))
    label("Target-cell death rate d (1/day)") # Methods: d fixed to 0.01/day (Stafford 2000)

    virus0 <- fixed(1)
    label("Initial (seed) free virus at infection onset (copies/mL)") # non-identifiable seed; absolute onset absorbed by tstart (see vignette Errata)

    # Between-subject variability (Supplementary Table S7, model 111AC1).
    # omega values are SDs of the random effects on their respective scales
    # (log scale for the log-normal parameters, log10 scale for log10pT0 and
    # log10beta). The random effects of c and log10(beta) are correlated
    # (correlation 0.922).
    etaldelta ~ 0.751689 # SD(omega_delta) = 0.867 -> 0.867^2
    etalog10pt0 ~ 0.0441 # SD(omega_log10pT0) = 0.21 -> 0.21^2
    etaltstart ~ 0.638401 # SD(omega_tstart) = 0.799 -> 0.799^2
    etalc + etalog10beta ~ c(
      3.644281, # SD(omega_c) = 1.909 -> 1.909^2
      0.825550, # cov = corr 0.922 * 1.909 * 0.469
      0.219961 # SD(omega_log10beta) = 0.469 -> 0.469^2
    )

    addSd <- 0.59
    label("Additive residual SD on the log10 viral-load scale (unitless)") # Table S7 model 111AC1: a = 0.59
  })

  model({
    # Back-transform. log10(pT0) and log10(beta) carry the additive rebound
    # covariate effect; delta, c and tstart are log-normal.
    delta <- exp(ldelta + etaldelta)
    pt0 <- 10^(log10pt0 + rebound_log10pt0 * REBOUND + etalog10pt0)
    c <- exp(lc + etalc)
    beta <- 10^(log10beta + rebound_log10beta * REBOUND + etalog10beta)
    tstart <- exp(ltstart + etaltstart)
    d_target <- exp(ld_target)

    # Exponential growth is gated to begin at tstart (the onset of detectable
    # viral growth); before tstart the system is held at its pre-growth
    # seed (target = 1, infected = 0, virus = virus0). Encoded as an
    # arithmetic (t >= tstart) so the ODE right-hand side stays smooth.
    grow <- (t >= tstart)

    # Standard target-cell-limited viral-dynamics model, with target and
    # infected cells rescaled by T0 (Mainou 2026 Methods 'The Model'):
    #   dT/dt = lambda - d*T - beta*T*V, with lambda = d*T0, rescaled to
    #           d_target*(1 - target) - beta*target*virus
    #   dI/dt = beta*T*V - delta*I
    #   dV/dt = p*I - c*V, with p*T0 estimated as the composite pt0
    d/dt(target) <- grow * (d_target * (1 - target) - beta * target * virus)
    d/dt(infected) <- grow * (beta * target * virus - delta * infected)
    d/dt(virus) <- grow * (pt0 * infected - c * virus)

    target(0) <- 1
    virus(0) <- virus0

    # Observation: log10 plasma viral load (copies/mL). max(virus, 1e-30) keeps
    # the transform finite and guards against the small negative undershoot the
    # solver can produce as virus is driven toward clearance. Constant
    # (additive) residual error on the log10 scale (Monolix constant error
    # model a).
    log10_viral_load <- log10(max(virus, 1e-30))
    log10_viral_load ~ add(addSd)
  })
}
