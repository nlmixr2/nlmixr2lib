Holt_2022_trimethoprim <- function() {
  description <- paste0(
    "In vitro (Escherichia coli UTI89). Mechanistic QSP model of the ",
    "competition between bacterial growth and bacteria-activated prodrug ",
    "activation, for the thiomaltose-conjugated trimethoprim prodrug TM-TMP: ",
    "thiomaltose targets the prodrug to bacterial maltodextrin transporters, ",
    "then a self-immolative disulfide linker is cleaved by free thiols to ",
    "release the active parent drug TMP-OH. Three populations: Bacteria ",
    "(logistic growth to carrying capacity Bmax, killed in proportion to the ",
    "unlocked drug), Locked prodrug (converted to unlocked drug by the ",
    "bacteria via Michaelis-Menten kinetics, with the effective kcat lumping ",
    "both uptake and thiol-mediated cleavage), and Unlocked parent drug ",
    "(TMP-OH, which kills bacteria and itself decays). The ratio of growth ",
    "rate r to activation rate kcat defines the dimensionless Bacterial ",
    "Advantage Heuristic (BAH = log10(r/kcat)); above a critical value ",
    "BAHcrit ~ -11.3 the bacteria escape treatment, below it the prodrug ",
    "succeeds. Units are per-millilitre, following the authors' published ",
    "MATLAB code. Sibling model: Holt_2022_polyarginine (the same ODE ",
    "structure for DH5-alpha E. coli and an OmpT-activated antimicrobial-",
    "peptide prodrug, in per-microlitre units)."
  )
  reference <- paste(
    "Holt B, Tuttle M, Xu Y, Su M, Roise J, Wang X, Murthy N, Kwong G.",
    "Dimensionless parameter predicts bacterial prodrug success. Mol Syst",
    "Biol. 2022;18(1):e10495. doi:10.15252/msb.202110495. PMID: 35005851.",
    "PMCID: PMC8744131. Model structure: Results, 'A computational model of",
    "bacteria-prodrug activation kinetics', Equations 1.1-1.3. Parameter",
    "values: Table EV4 (UTI89 + TM-TMP prodrug); growth rates r for the",
    "high-growth (75% broth) and low-growth (0% broth) conditions: Results,",
    "'Validating the model ... with TM-TMP and UTI89 E. coli'. Implementation,",
    "run-units and initial conditions: the authors' MATLAB code (Fig5.m) at",
    "https://github.com/brandon-holt/bacterial-advantage-heuristic.",
    sep = " "
  )
  vignette <- "Holt_2022_bacterial_prodrug"
  paper_specific_parameters <- c(
    "binit"
  )

  units <- list(
    time = "h",
    dosing = "copies/mL (locked prodrug placed in the system at t=0)",
    concentration = "CFU/mL (bacteria)"
  )

  # The locked prodrug is placed into the static in vitro system at time 0.
  dosing <- c("locked")

  # Three paper-mechanistic states (paper symbols B, L, U; Equations 1.1-1.3).
  paper_specific_compartments <- c("bacteria", "locked", "unlocked")

  compartmentData <- list(
    bacteria = list(
      analyte = "Escherichia coli UTI89, viable count",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    locked = list(
      analyte = "Locked prodrug TM-TMP (thiomaltose-conjugated trimethoprim)",
      units = "copies/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    unlocked = list(
      analyte = "Unlocked parent drug TMP-OH (active trimethoprim released on disulfide cleavage)",
      units = "copies/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli UTI89)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli UTI89 (a uropathogenic strain used in mouse models of urinary tract infection)",
    system = paste(
      "Static culture in LB broth or PBS at 37 C; viable counts by serial",
      "dilution and spot plating over a ~25 h window"
    ),
    prodrug = "TM-TMP: thiomaltose conjugated to trimethoprim through a self-immolative disulfide linker (Wang et al, 2018)",
    carrying_capacity = "Bmax = 1.5e9 CFU/mL (code Fig5.m)",
    mic_values = c(
      `TMP (parent)` = "3.2 uM",
      `TM-TMP (prodrug)` = "50 uM"
    ),
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Growth rate r was controlled by broth concentration: r = 1.7 /h at 75%",
      "broth (high growth, BAH above threshold, prodrug escape) and r = 0.1 /h",
      "at 0% broth / PBS (low growth, BAH below threshold, prodrug success).",
      "The effective activation rate kcat lumps prodrug uptake through",
      "maltodextrin transporters and thiol-mediated disulfide cleavage; adding",
      "glutathione (GSH) raises kcat. The death rate a and decay rate b were",
      "measured once and held constant within the system (Table EV4)."
    )
  )

  ini({
    # ---- Bacterial growth (Equation 1.1, Table EV4) ----------------------
    # Growth rate r is set by broth concentration. Default is the high-growth
    # 75% broth condition (r = 1.7 /h, BAH = -10.8, prodrug escape); override
    # with rxSolve(params = c(r = 0.1)) for the low-growth 0% broth condition
    # (BAH = -12.0, prodrug success).
    kgrow <- fixed(1.7); label("Bacterial growth rate, 75% broth / high-growth condition (1/h)")  # Results: r75% = 1.7 /h. Low-growth (0% broth) r = 0.1 /h
    bmax <- fixed(1.5e9); label("Maximum (carrying-capacity) bacterial concentration (CFU/mL)") # Code Fig5.m: Bmax = 1.5e9 CFU/mL
    kdeath_bacteria <- fixed(3e-16); label("Bacterial death rate constant (mL/h)")                          # Table EV4: a = 3e-16 mL/h (held constant within the system)

    # ---- Prodrug activation (Equations 1.2-1.3, Table EV4) ---------------
    kcat <- fixed(1e11); label("Effective prodrug activation (catalytic) rate (1/h)")         # Table EV4: kcat = 1e11 /h
    km <- fixed(1e16); label("Michaelis constant for prodrug activation (copies/mL)")         # Code Fig5.m: Km = 1e16 copies/mL (Table EV4: 16 uM)
    kdecay_unlocked <- fixed(1e-5); label("Unlocked-drug decay rate constant (mL/h)")                       # Table EV4: b = 1e-5 mL/h (gives the paper's reported a/b = 3e-11; the Fig5.m time-course script carried an alternate b = 0.33e-6, see vignette Errata)

    # ---- Initial bacterial inoculum (code Fig5.m) ------------------------
    binit <- fixed(4000); label("Initial bacterial inoculum (CFU/mL)")                        # Code init = [4000 7.525e15 0]: 4000 bacteria/mL

    # ---- Residual error --------------------------------------------------
    # Deterministic mechanistic model; no residual error or IIV reported.
    addSd <- fixed(0); label("Additive residual SD on the bacterial count; not reported (CFU/mL)") # No residual-error model reported (deterministic ODE fit)
  })

  model({
    # Michaelis-Menten activation of locked prodrug by the bacteria.
    act <- kcat * bacteria * locked / (km + locked)

    # Eq 1.1: logistic growth minus unlocked-drug-dependent killing.
    d/dt(bacteria) <- kgrow * bacteria * (1 - bacteria / bmax) - kdeath_bacteria * bacteria * unlocked
    # Eq 1.2: locked prodrug consumed by activation (no source term).
    d/dt(locked) <- -act
    # Eq 1.3: unlocked drug produced by activation, lost by bacteria-dependent decay.
    d/dt(unlocked) <- act - kdecay_unlocked * bacteria * unlocked

    # Bacterial inoculum at t=0; locked prodrug is dosed into `locked` and the
    # unlocked state starts empty (code init U0 = 0).
    bacteria(0) <- binit

    cfu <- bacteria
    cfu ~ add(addSd)
  })
}
