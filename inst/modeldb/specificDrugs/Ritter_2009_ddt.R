Ritter_2009_ddt <- function() {
  description <- "Environmental toxicokinetics (persistent organic pollutant, DDT/DDE). One-compartment multi-individual body-burden model under an exponentially declining dietary intake, from Ritter 2009; default parameters are the Figure 2 illustrative slowly-eliminated chemical (t1/2 elimination 8 y, t1/2 intake-decline 12 y), representative of p,p'-DDE. DDT/DDE case-study half-lives are applied in the vignette."
  reference <- "Ritter R, Scheringer M, MacLeod M, Schenker U, Hungerbuhler K. A multi-individual pharmacokinetic model framework for interpreting time trends of persistent chemicals in human populations: application to a postban situation. Environ Health Perspect. 2009 Aug;117(8):1280-1286. doi:10.1289/ehp.0900648. PMID:19672409; PMCID:PMC2721873."
  vignette <- "Ritter_2009_ddt"
  units <- list(time = "year", dosing = "none", concentration = "ng/g lipid")

  population <- list(
    species = "human",
    disease_state = "General adult population under background (dietary) exposure to a persistent organic pollutant (POP). The model represents an average individual born in a given year; body burden is lipid-normalized whole-body concentration. The framework underlies the interpretation of cross-sectional trend data (CSTD) of banned POPs. The case study is p,p'-DDE and p,p'-DDT biomonitoring in Sweden and the United Kingdom.",
    n_subjects = NA_integer_,
    notes = "Deterministic mechanistic (toxicokinetic) model; no IIV, no residual error, no dosing events. The state starts at zero body burden at the individual's birth (boundary condition C(t0)=0). Model time t is in years relative to a reference time t0 for an individual born at t0; for an individual born later, scale the reference intake i0 by exp(-kdecint * tbirth) (Equation 4). Default parameters are Ritter 2009 Figure 2 chemical 1 (the slowly-eliminated illustrative POP): t1/2 elimination = 8 y and t1/2 intake-decline = 12 y, with i0 = 20000 ng/person/day from the Figure 2 caption. The paper's p,p'-DDE / p,p'-DDT elimination half-lives (Sweden: DDE 6.2 y, DDT 2.2 y; UK: DDE 7.6 y, DDT 2.1 y) and intake-decline half-lives (DDE 8.8 y, DDT 6.3 y) are reproduced in the vignette. The physiological scale constants bw and flipid (and the chemical-specific reference intake i0 for DDT/DDE) are reported only in the Supplemental Material, which is EHP-legacy content currently unretrievable; bw is set to the 70 kg adult reference and flipid is back-calculated from the Figure 2 concentration scale (lipid mass bw*flipid ~ 19.6 kg). These scale only the absolute body burden and do not affect the dynamics (half-lives), which are the paper's quantitative content."
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c(
    "ea",
    "flipid",
    "rbase_intake",
    "kdecint",
    "kelim"
  )

  compartmentData <- list(
    central = list(
      analyte = "persistent organic pollutant (p,p'-DDE illustrative)",
      units = NA_character_,
      specimen = "tissue",
      verified = FALSE
    )
  )

  ini({
    # Elimination and intake-decline rate constants are the quantities the
    # framework estimates; default values are the Figure 2 illustrative chemical.
    kelim <- 0.0866434
    label("Whole-body (human) elimination rate constant (1/year)") # Ritter 2009 Fig 2: t1/2elim = 8 y -> ln(2)/8 = 0.0866434
    kdecint <- 0.0577623
    label("First-order rate constant of decline in daily intake (1/year)") # Ritter 2009 Fig 2: t1/2dec = 12 y -> ln(2)/12 = 0.0577623
    rbase_intake <- 20000
    label("Daily intake at the reference time t0, per person (ng/day)") # Ritter 2009 Fig 2 caption: I0 = 20000 ng/person/day
    ea <- fixed(0.9)
    label("Fraction of chemical absorbed (fraction)") # Ritter 2009 Methods (Eq 2), Moser & McLachlan 2001
    bw <- fixed(70)
    label("Body weight; standard adult reference (kg)") # assumed 70 kg standard adult; exact value in the unretrievable Supplemental Material
    flipid <- fixed(0.28)
    label("Lipid fraction of the body (fraction)") # back-calculated from the Fig 2 body-burden scale (lipid mass bw*flipid ~ 19.6 kg); exact value in the unretrievable Supplemental Material
  })

  model({
    # Unit conversion factor U (Ritter 2009 Eq 2), units day*kg/(year*g):
    # intake is ng/person/day and bw*flipid is kg, so dividing gives
    # ng/(day*kg); U = 365.25 (day/year) / 1000 (g/kg) = 0.36525 converts this
    # to ng/(g lipid * year), the units of the lipid-normalized body burden.
    uconv <- 0.36525

    # Equation 1: exponentially declining daily intake; t is years since t0.
    intake <- rbase_intake * exp(-kdecint * t)

    # Equation 2: one-compartment body burden on a lipid-normalized basis.
    # The single compartment holds concentration (ng/g lipid) directly, so the
    # distribution volume is implicitly unity and Cc equals the state value.
    d/dt(central) <- -kelim * central + uconv * ea * intake / (bw * flipid)
    central(0) <- 0 # boundary condition C(t0) = 0 (Ritter 2009 Eq 3)

    # Body burden observable (ng/g lipid). Deterministic mechanistic model:
    # no residual error, matching the paper's analytical fit of cohort means.
    Cc <- central
  })
}
