Holt_2022_polyarginine <- function() {
  description <- paste0(
    "In vitro (Escherichia coli DH5-alpha). Mechanistic QSP model of the ",
    "competition between bacterial growth and bacteria-activated prodrug ",
    "activation, for a protease (OmpT)-activated antimicrobial-peptide (AMP) ",
    "prodrug: cationic polyarginine (R9) locked by an anionic polyglutamate ",
    "(E13) through an OmpT-cleavable linker. Three populations: Bacteria ",
    "(logistic growth to carrying capacity Bmax, killed in proportion to the ",
    "unlocked drug), Locked prodrug (converted to unlocked drug by the ",
    "bacteria via Michaelis-Menten kinetics with the bacteria as the ",
    "enzymatic unit), and Unlocked parent drug (polyarginine AMP, which kills ",
    "bacteria and itself decays). The ratio of growth rate r to activation ",
    "rate kcat defines the dimensionless Bacterial Advantage Heuristic ",
    "(BAH = log10(r/kcat)); above a critical value BAHcrit ~ -11.37 the ",
    "bacteria escape treatment, below it the prodrug succeeds. Units are ",
    "per-microlitre, following the authors' published MATLAB code. Sibling ",
    "model: Holt_2022_trimethoprim (the same ODE structure re-parameterised ",
    "for UTI89 E. coli and the thiomaltose-trimethoprim prodrug TM-TMP, in ",
    "per-millilitre units)."
  )
  reference <- paste(
    "Holt B, Tuttle M, Xu Y, Su M, Roise J, Wang X, Murthy N, Kwong G.",
    "Dimensionless parameter predicts bacterial prodrug success. Mol Syst",
    "Biol. 2022;18(1):e10495. doi:10.15252/msb.202110495. PMID: 35005851.",
    "PMCID: PMC8744131. Model structure: Results, 'A computational model of",
    "bacteria-prodrug activation kinetics', Equations 1.1-1.3. Parameter",
    "values: Table EV2 (DH5a + AMP prodrug) and Table EV3 (the nine r / kcat",
    "conditions A1-C3). Implementation, run-units and initial conditions:",
    "the authors' MATLAB code (singleEquation.m, Fig4.m) at",
    "https://github.com/brandon-holt/bacterial-advantage-heuristic.",
    sep = " "
  )
  vignette <- "Holt_2022_bacterial_prodrug"
  paper_specific_parameters <- c(
    "binit"
  )

  units <- list(
    time = "h",
    dosing = "copies/uL (locked prodrug placed in the system at t=0)",
    concentration = "CFU/uL (bacteria)"
  )

  # The locked prodrug is placed into the static in vitro system at time 0
  # (there is no canonical depot/central route), following the in-vitro dosing
  # convention of HernandezLozano_2025_apramycin_invitro.R.
  dosing <- c("locked")

  # Three paper-mechanistic states (paper symbols B, L, U; Equations 1.1-1.3).
  # None maps to a canonical PK compartment, so they are declared explicitly.
  paper_specific_compartments <- c("bacteria", "locked", "unlocked")

  compartmentData <- list(
    bacteria = list(
      analyte = "Escherichia coli DH5-alpha, viable count",
      units = "CFU/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    locked = list(
      analyte = "Locked AMP prodrug (polyarginine R9 complexed with polyglutamate E13 lock through an OmpT-cleavable linker)",
      units = "copies/uL",
      specimen = "not applicable",
      verified = TRUE
    ),
    unlocked = list(
      analyte = "Unlocked parent drug (free polyarginine R9 antimicrobial peptide)",
      units = "copies/uL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (Escherichia coli DH5-alpha)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "Escherichia coli DH5-alpha (a gift from the Sulchek BioMEMS lab, Georgia Tech)",
    system = paste(
      "Static culture in LB broth (Lennox) at controlled temperature; viable",
      "counts by serial 10-fold dilution and spot plating on LB agar over a",
      "24 h treatment window"
    ),
    prodrug = "Locked AMP: polyarginine (R9) AMP charge-complexed with a polyglutamate (E13) lock through an OmpT-cleavable linker (default linker 1, RRSRRV)",
    carrying_capacity = "Bmax = 5e5 CFU/uL (Fig EV3; all media/temperature conditions eventually reach this value)",
    disease_state = "not applicable (in vitro)",
    notes = paste(
      "Nine environmental conditions (A1-A3, B1-B3, C1-C3) were produced by",
      "varying incubation temperature (30 or 37 C) and LB-broth concentration",
      "(0-66% by volume), which jointly set the growth rate r and the",
      "effective activation rate kcat (Table EV3). The bacterial death rate a",
      "and drug decay rate b were measured once and held constant within the",
      "system (Table EV2). Parameters were measured in isolated subsystems",
      "(enzyme alone, bacteria alone, bacteria + activity probe) rather than",
      "fitted to the combined bacteria + prodrug data."
    )
  )

  ini({
    # ---- Bacterial growth (Equation 1.1, Table EV2) ----------------------
    # Growth rate r and activation rate kcat are the two parameters the
    # authors varied across the nine conditions (Table EV3) to move the system
    # across BAHcrit; override them with rxSolve(params=) to reproduce any
    # condition. The defaults below are condition A1 (37 C, 0% broth), a clear
    # prodrug-success case (BAH = -12.4).
    #   label     r       kcat(x1e10)   BAH      outcome
    #   A1        0.10    25.0          -12.40   success
    #   A2        0.14    13.6          -11.99   success
    #   A3        0.30    22.0          -11.87   success
    #   B1        0.50    15.0          -11.48   success
    #   B2        0.85    13.6          -11.20   escape
    #   B3        2.20     1.0           -9.66   escape
    #   C1        1.40     5.2          -10.57   escape
    #   C2        1.60     4.0          -10.40   escape
    #   C3        3.00     6.0          -10.30   escape
    kgrow <- fixed(0.1); label("Bacterial growth rate, condition A1 (1/h)")                     # Table EV3 condition A1: r = 0.1 /h. Range 0.1-3 /h across A1-C3
    bmax <- fixed(5e5); label("Maximum (carrying-capacity) bacterial concentration (CFU/uL)") # Table EV2: Bmax = 5e5 CFU/uL
    kdeath_bacteria <- fixed(1e-13); label("Bacterial death rate constant (uL/h)")                        # Table EV2: a = 1e-13 uL/h (held constant within the system)

    # ---- Prodrug activation (Equations 1.2-1.3, Table EV2) ---------------
    kcat <- fixed(2.5e11); label("Effective prodrug activation (catalytic) rate, condition A1 (1/h)") # Table EV3 condition A1: kcat = 25e10 = 2.5e11 /h. Range 0.7e10-25e10 across A1-C3
    km <- fixed(9e12); label("Michaelis constant for prodrug activation (copies/uL)")       # Code singleEquation.m/Fig4.m: Km = 9e12 copies/uL (Table EV2 rounds to 10 uM; 9e12 copies/uL ~ 15 uM)
    kdecay_unlocked <- fixed(2e-2); label("Unlocked-drug decay rate constant (uL/h)")                     # Table EV2: b = 2e-2 uL/h (held constant within the system)

    # ---- Initial bacterial inoculum (code singleEquation.m/Fig4.m) -------
    binit <- fixed(500); label("Initial bacterial inoculum (CFU/uL)")                       # Code init = [500 4.8e14 0]: 500 bacteria/uL (1000x dilution)

    # ---- Residual error --------------------------------------------------
    # Deterministic mechanistic model: parameters were measured independently,
    # not fit by mixed-effects estimation, so the paper reports no residual
    # error or IIV. Held at 0; see the vignette Errata.
    addSd <- fixed(0); label("Additive residual SD on the bacterial count; not reported (CFU/uL)") # No residual-error model reported (deterministic ODE fit)
  })

  model({
    # Michaelis-Menten activation of locked prodrug by the bacteria (the
    # bacteria are modelled as the enzymatic unit): rate = kcat*B*L/(Km+L).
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
