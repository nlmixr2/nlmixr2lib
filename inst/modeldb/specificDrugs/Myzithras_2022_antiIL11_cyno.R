Myzithras_2022_antiIL11_cyno <- function() {
  description <- paste(
    "Preclinical (cynomolgus monkey). QSP. Two-compartment mechanistic PK/PD",
    "(explicit-binding TMDD) model for an unnamed humanized IgG anti-IL-11",
    "monoclonal antibody therapeutic binding soluble interleukin-11 (IL-11)",
    "in cynomolgus monkey (2.5 kg reference). Antibody enters from an",
    "extravascular depot (SC) into the central plasma compartment,",
    "distributes reversibly to a peripheral tissue compartment, undergoes",
    "first-order elimination, and binds reversibly (1:1) to circulating",
    "soluble IL-11 (19 kDa monomer) to form a drug-target complex eliminated",
    "at the same first-order rate as free antibody. All states are molar",
    "amounts (nmol); outputs Cc, Cfree_target, and Ctotal_target are plasma",
    "concentrations (nM). Deterministic forward-simulation model",
    "parameterized from literature typical mAb PK, recombinant IL-11",
    "clearance, and in-house Simoa SP-X baseline IL-11 measurements (no IIV",
    "or residual error reported). Siblings: Myzithras_2022_antiIL11_human",
    "and Myzithras_2022_antiIL11_mouse.",
    sep = " "
  )
  reference <- paste(
    "Myzithras M, Lin S, Radden L, Hess Kenny C, Cai Z, MacDonald A,",
    "Binetti R, Marlow M, Fracasso P, Gibson G, Bartlett C, Hawkins J,",
    "Hansel S. Development of novel ultra-sensitive IL-11 target engagement",
    "assays to support mechanistic PK/PD modeling for an anti-IL-11 antibody",
    "therapeutic. mAbs. 2022;14(1):2104153.",
    "doi:10.1080/19420862.2022.2104153.",
    "ODEs from Materials and methods (PK/PD model structure, Fig. 8);",
    "cynomolgus monkey (2.5 kg) parameter values from Table 2.",
    sep = " "
  )
  vignette <- "Myzithras_2022_antiIL11"
  units <- list(time = "h", dosing = "nmol", concentration = "nM")
  dosing <- c("depot", "central")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "anti-IL-11 mAb",
      units = "nmol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "anti-IL-11 mAb (free)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "anti-IL-11 mAb (free)",
      units = "nmol",
      specimen = "tissue",
      verified = TRUE
    ),
    target = list(
      analyte = "soluble IL-11 (free)",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    ),
    complex = list(
      analyte = "anti-IL-11 mAb-IL-11 complex",
      units = "nmol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "cynomolgus monkey",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    weight_median = "2.5 kg (reference body weight, Table 2)",
    disease_state = "Healthy control cynomolgus monkeys (baseline plasma IL-11 measured in BioIVT control plasma; Fig. 7)",
    dose_range = "Single 1.5 mg/kg SC dose simulated (3.75 mg = 25 nmol for a 2.5 kg monkey at 150 kDa IgG MW; Fig. 10)",
    notes = paste(
      "Forward-simulation mechanistic TMDD model parameterized without",
      "fitting to anti-IL-11 mAb cynomolgus monkey PK data. Antibody PK",
      "parameters (V, k10, k12, k21, ka, F) represent a typical humanized IgG",
      "targeting a low-abundance soluble antigen (refs 23-25); IL-11 kdeg",
      "reflects glomerular filtration / recombinant IL-11 clearance in cyno",
      "(refs 20, 21, 26); ksyn sets baseline IL-11 to ksyn/kdeg/V = 2.005e-5",
      "nM (0.381 pg/mL at 19 kDa, matching Fig. 10b dashed baseline); kon/koff",
      "give KD = 500 pM (ref 27); complex elimination k20 is assumed equal to",
      "mAb k10 (ref 28). All parameters are held constant with no IIV or",
      "residual error reported."
    )
  )

  ini({
    # -- Antibody PK parameters (Myzithras 2022 Table 2, Cyno 2.5 kg) --------
    lvc     <- fixed(log(0.1));       label("Central volume of distribution (L)")                                        # Table 2, Cyno (2.5 kg): V = 0.1 L (refs 23, 24)
    lkel    <- fixed(log(0.0052));    label("First-order mAb elimination rate constant from central compartment (1/h)")  # Table 2, Cyno (2.5 kg): k10 = 0.0052 1/h (refs 23, 24)
    lk12    <- fixed(log(0.026));     label("Central-to-peripheral distribution rate constant (1/h)")                    # Table 2, Cyno (2.5 kg): k12 = 0.026 1/h (refs 23, 24)
    lk21    <- fixed(log(0.030));     label("Peripheral-to-central distribution rate constant (1/h)")                    # Table 2, Cyno (2.5 kg): k21 = 0.030 1/h (refs 23, 24)
    lka     <- fixed(log(0.016));     label("First-order subcutaneous absorption rate constant (1/h)")                   # Table 2, Cyno (2.5 kg): ka = 0.016 1/h (refs 23, 25)
    lfdepot <- fixed(log(0.70));      label("Subcutaneous bioavailability (fraction)")                                   # Table 2, Cyno (2.5 kg): F = 70% = 0.70 (refs 23, 25)

    # -- Soluble IL-11 turnover and binding (Myzithras 2022 Table 2, Cyno) ---
    lksyn <- fixed(log(7.62e-6));     label("Zero-order soluble IL-11 synthesis rate (nmol/h)")                          # Table 2, Cyno (2.5 kg): ksyn = 0.00000762 nmol/h (refs 20, 21)
    lkdeg <- fixed(log(3.8));         label("First-order soluble IL-11 degradation rate constant (1/h)")                 # Table 2, Cyno (2.5 kg): kdeg = 3.8 1/h (refs 20, 21, 26)
    # Table 2 prints kon unit as 'nM*h'; dimensional analysis of kon*(A2/V)*A4
    # and KD = koff/kon = 1.8/3.6 = 0.5 nM = 500 pM confirm 1/(nM*h) = L/(nmol*h).
    lkon  <- fixed(log(3.6));         label("Association rate constant for mAb-IL-11 binding (1/(nM*h))")                # Table 2, Cyno (2.5 kg): kon = 3.6 1/(nM*h) (ref 27; Table 2 prints 'nM*h')
    lkoff <- fixed(log(1.8));         label("Dissociation rate constant of mAb-IL-11 complex (1/h)")                     # Table 2, Cyno (2.5 kg): koff = 1.8 1/h (ref 27; KD = koff/kon = 500 pM)
    lkint <- fixed(log(0.0052));      label("First-order elimination rate constant of mAb-IL-11 complex (1/h)")          # Table 2, Cyno (2.5 kg): k20 = 0.0052 1/h (assumed equal to k10; ref 28)

    # -- Residual error (not reported; deterministic simulation model) -------
    propSd               <- fixed(0); label("Proportional residual error on free anti-IL-11 mAb; not reported in source (fraction)")    # Not reported; deterministic forward simulation
    propSd_Ctarget_unbound  <- fixed(0); label("Proportional residual error on free soluble IL-11; not reported in source (fraction)")     # Not reported; deterministic forward simulation
    propSd_Ctarget_total <- fixed(0); label("Proportional residual error on total soluble IL-11; not reported in source (fraction)")    # Not reported; deterministic forward simulation
  })

  model({
    # 1. Structural parameters
    vc     <- exp(lvc)
    kel    <- exp(lkel)
    k12    <- exp(lk12)
    k21    <- exp(lk21)
    ka     <- exp(lka)
    fdepot <- exp(lfdepot)

    ksyn <- exp(lksyn)
    kdeg <- exp(lkdeg)
    kon  <- exp(lkon)
    koff <- exp(lkoff)
    kint <- exp(lkint)

    # 2. ODE system (Myzithras 2022 Materials and methods, Eqs 1-5; Fig. 8)
    # All five states (A1=depot, A2=central, A3=peripheral1, A4=target,
    # A5=complex) are molar amounts in nmol. The concentration ratio
    # (central / vc) is written inline inside d/dt() rather than via a named
    # intermediate so nlmixr2/rxode2 retains the binding term cleanly.
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - (kel + k12) * central + k21 * peripheral1 -
      kon * (central / vc) * target + koff * complex
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1
    d/dt(target)      <-  ksyn - kdeg * target -
      kon * (central / vc) * target + koff * complex
    d/dt(complex)     <-  kon * (central / vc) * target - (kint + koff) * complex

    # 3. Initial condition and bioavailability
    # Drug-free baseline: target(0) = ksyn / kdeg (nmol); complex(0) = 0.
    target(0) <- ksyn / kdeg
    f(depot)  <- fdepot

    # 4. Observations (plasma concentrations in nM = nmol/L)
    Cc            <- central / vc
    Ctarget_unbound  <- target / vc
    Ctarget_total <- (target + complex) / vc

    Cc            ~ prop(propSd)
    Ctarget_unbound  ~ prop(propSd_Ctarget_unbound)
    Ctarget_total ~ prop(propSd_Ctarget_total)
  })
}
