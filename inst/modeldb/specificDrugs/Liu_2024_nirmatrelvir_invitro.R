Liu_2024_nirmatrelvir_invitro <- function() {
  description <- paste(
    "In vitro (ACE2-A549 cell line). QSP. Target-cell-limited (TCL)",
    "SARS-CoV-2 viral dynamic model under static nirmatrelvir exposure",
    "in 6-well plates (Liu 2024, PAGE 32 abstract 11227). Uninfected",
    "target cells (target, T) are infected by free infectious virus",
    "(virus, V) at second-order rate beta to yield productively infected",
    "cells (infected, I) that die at rate delta and produce free virus at",
    "rate rho; free virus is cleared at rate c (no eclipse phase stated).",
    "Nirmatrelvir inhibits viral production via a sigmoidal Emax function",
    "of the static medium concentration CONC_NIRMATRELVIR_UGML (ug/mL):",
    "rho * (1 - emax * C^hill / (ec50^hill + C^hill)). Kinetic parameters",
    "delta and c were fixed to their control-group estimates when fitting",
    "the drug-effect model in nlmixr2 (FOCEi). Initial conditions T0 = 2e6",
    "cells and V0 = 6e4 PFU are inferred from the Methods (2e6 cells",
    "inoculated at MOI 0.03), yielding dimensional consistency with beta",
    "(1/(PFU*day)) and rho (PFU/cell/day) and a basic reproduction number",
    "R0 = 3.27. Inter-individual variability is not reported in the",
    "abstract and omitted; additive residual error is stated without a",
    "numeric value and encoded as addSd = fixed(0)."
  )
  reference <- paste(
    "Liu X, Hanrahan KC, Avedissian S, Franco EJ, van Hasselt JGC,",
    "Brown AN, Martson AG. Viral dynamic modeling of nirmatrelvir",
    "against SARS-CoV-2 in an in vitro infection model. PAGE 32 (2024)",
    "Abstr 11227 [www.page-meeting.org/?abstract=11227]."
  )
  vignette <- "Liu_2024_nirmatrelvir_invitro"
  units <- list(
    time = "day",
    dosing = "none (driven by the static medium-concentration covariate CONC_NIRMATRELVIR_UGML)",
    concentration = paste(
      "ug/mL (nirmatrelvir, CONC_NIRMATRELVIR_UGML);",
      "PFU (free infectious virus state, numerically PFU/mL at a 1 mL reference volume);",
      "log10 PFU/mL (log10_viral_load)"
    )
  )

  covariateData <- list(
    CONC_NIRMATRELVIR_UGML = list(
      description = "Static (time-invariant) nirmatrelvir concentration in the tissue culture medium",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Static concentrations evaluated in 6-well plates alongside a",
        "non-treatment control (0 ug/mL): 0.004, 0.0156, 0.0625, 0.25,",
        "and 1 ug/mL (Liu 2024 Methods). Can also be supplied as a",
        "piecewise-constant time-varying covariate (0 before therapy",
        "initiation, C thereafter) to simulate delayed treatment start."
      ),
      source_name = "nirmatrelvir concentration"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected susceptible ACE2-A549 target cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively SARS-CoV-2-infected ACE2-A549 cells",
      units = "cells",
      specimen = "not applicable",
      verified = TRUE
    ),
    virus = list(
      analyte = "free infectious SARS-CoV-2 virus",
      units = "PFU",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (ACE2-A549 cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "In vitro SARS-CoV-2 infection assay in ACE2-A549 monolayers",
    dose_range = "Static nirmatrelvir concentrations: 0 (control), 0.004, 0.0156, 0.0625, 0.25, and 1 ug/mL",
    model_system = paste(
      "6-well plates seeded with 2e6 ACE2-A549 cells inoculated with",
      "SARS-CoV-2 at MOI 0.03 for 1 h, then washed and replaced with",
      "tissue culture medium containing static nirmatrelvir; viral",
      "supernatants collected over 4 days and assayed by plaque assay on",
      "Vero E6 cells (PFU/mL)."
    ),
    notes = paste(
      "PAGE 32 (2024) conference abstract 11227 (no full paper or poster",
      "PDF on disk). Model fitted in nlmixr2 with FOCEi and an additive",
      "residual error model. Basic TCL structure adapted from Zhang et",
      "al. (2023, CPT Pharmacometrics Syst Pharmacol 12:1450-1460)."
    )
  )

  ini({
    # Viral kinetic parameters (Liu 2024 Results). delta and c were first
    # estimated on the control experiments alone and then held constant
    # when fitting the nirmatrelvir Emax effect model.
    lkinfect <- log(4.62e-8)
    label("Viral infection rate constant beta (1/(PFU*day))") # Results: beta = 4.62x10^-8 (1.28% RSE) PFU^-1/day
    lkdeath_infected <- fixed(log(8))
    label("Death rate constant of infected cells delta; from control-group fit (1/day)") # Results: delta = 8 day^-1 (fix)
    lkel_virus <- fixed(log(3.46))
    label("Free-virus clearance rate constant c; from control-group fit (1/day)") # Results: c = 3.46 day^-1 (fix)
    lprod_virus <- log(980)
    label("Viral production rate per infected cell rho (PFU/cell/day)") # Results: rho = 980 (2.81% RSE) PFU/cell/day

    # Nirmatrelvir Emax inhibition on viral production rho (Liu 2024 Results).
    # Hill coefficient kept on its natural scale (estimation scale unstated).
    lemax <- log(0.712)
    label("Maximum fractional inhibition of viral production Emax (fraction)") # Results: Emax = 0.712 (42.2% RSE)
    hill <- 1.47
    label("Hill coefficient of nirmatrelvir viral-production inhibition (unitless)") # Results: hill coefficient = 1.47 (137% RSE)
    lec50 <- log(0.039)
    label("Nirmatrelvir concentration for half-maximal inhibition EC50 (ug/mL)") # Results: EC50 = 0.039 (11.8% RSE) ug/mL

    # Initial conditions implied by Methods ('2 x 10^6 cells were inoculated
    # with an multiplicity of infection (MOI) of 0.03'); not tabulated
    # explicitly as model parameters in the abstract (see vignette Errata).
    target0 <- fixed(2e6)
    label("Initial uninfected ACE2-A549 target cells T0; from assay design (cells)") # Methods: 2 x 10^6 cells inoculated
    virus0 <- fixed(6e4)
    label("Initial free SARS-CoV-2 virus V0; 2e6 cells x MOI 0.03 (PFU)") # Methods: 2 x 10^6 cells at MOI 0.03 -> 6e4 PFU

    # Residual error: Methods state 'An additive residual error model was
    # applied in all the models tested', but no numeric estimate is printed
    # in the abstract. Inter-individual variability is not reported either
    # and is omitted (typical-value trajectory only; see vignette Errata).
    addSd <- fixed(0)
    label("Additive residual SD on log10 viral load; not reported in abstract (log10 PFU/mL)") # Methods: additive residual error model; value not reported in abstract
  })

  model({
    # 1. Structural viral-dynamic and drug-effect parameters
    kinfect <- exp(lkinfect)
    kdeath_infected <- exp(lkdeath_infected)
    kel_virus <- exp(lkel_virus)
    prod_virus <- exp(lprod_virus)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # 2. Nirmatrelvir Emax inhibition of viral production
    c_nirm <- max(CONC_NIRMATRELVIR_UGML, 0)
    eff <- emax * c_nirm^hill / (ec50^hill + c_nirm^hill)

    # 3. Target-cell-limited (TCL) viral dynamics ODEs (Methods, ref [1])
    virus_pos <- max(virus, 0)
    d/dt(target) <- -kinfect * target * virus_pos
    d/dt(infected) <- kinfect * target * virus_pos - kdeath_infected * infected
    d/dt(virus) <- (1 - eff) * prod_virus * infected - kel_virus * virus

    # 4. Initial conditions (infected cells start at 0)
    target(0) <- target0
    infected(0) <- 0
    virus(0) <- virus0

    # 5. Viral-load observation and additive residual error
    log10_viral_load <- log10(max(virus_pos, 1e-10))
    log10_viral_load ~ add(addSd)
  })
}
