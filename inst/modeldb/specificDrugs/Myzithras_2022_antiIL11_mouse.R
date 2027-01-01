Myzithras_2022_antiIL11_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). QSP. Two-compartment mechanistic PK/PD",
    "(explicit-binding TMDD) model for an unnamed humanized IgG anti-IL-11",
    "monoclonal antibody therapeutic binding soluble interleukin-11 (IL-11)",
    "in mouse (0.025 kg reference). Antibody enters from an extravascular",
    "depot (SC/IP) into the central plasma compartment, distributes",
    "reversibly to a peripheral tissue compartment, undergoes first-order",
    "elimination, and binds reversibly (1:1) to circulating soluble IL-11",
    "(19 kDa monomer) to form a drug-target complex eliminated at the same",
    "first-order rate as free antibody. All states are molar amounts (nmol);",
    "outputs Cc, Cfree_target, and Ctotal_target are plasma concentrations",
    "(nM). Deterministic forward-simulation model parameterized from",
    "literature typical mAb PK, glomerular-filtration IL-11 clearance, and",
    "in-house Simoa SP-X baseline IL-11 measurements (no IIV or residual",
    "error reported). Siblings: Myzithras_2022_antiIL11_human and",
    "Myzithras_2022_antiIL11_cyno.",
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
    "mouse (0.025 kg) parameter values from Table 2.",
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
    species = "mouse",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    weight_median = "0.025 kg (reference body weight, Table 2)",
    disease_state = "Healthy control mice (baseline plasma IL-11 measured in BioIVT control plasma; Fig. 7)",
    dose_range = "1 mg/kg twice weekly IP simulated over 6 weeks (0.025 mg = 0.1667 nmol per dose for a 0.025 kg mouse at 150 kDa IgG MW; Fig. 9)",
    notes = paste(
      "Forward-simulation mechanistic TMDD model parameterized without",
      "fitting to anti-IL-11 mAb mouse PK data. Antibody PK parameters",
      "(V, k10, k12, k21, ka, F) represent a typical humanized IgG targeting",
      "a low-abundance soluble antigen (refs 23-25); IL-11 kdeg reflects",
      "assumed glomerular filtration for a 19 kDa monomer (refs 20, 21, 26);",
      "ksyn sets baseline IL-11 to ksyn/kdeg/V = 1.502e-5 nM (0.285 pg/mL",
      "at 19 kDa, matching Fig. 9b dashed baseline); kon/koff give KD = 500",
      "pM (ref 27); complex elimination k20 is assumed equal to mAb k10 (ref",
      "28). All parameters are held constant with no IIV or residual error",
      "reported."
    )
  )

  ini({
    # -- Antibody PK parameters (Myzithras 2022 Table 2, Mouse 0.025 kg) -----
    lvc     <- fixed(log(0.00128168)); label("Central volume of distribution (L)")                                        # Table 2, Mouse (0.025 kg): V = 0.00128168 L (refs 23, 24)
    lkel    <- fixed(log(0.0055));     label("First-order mAb elimination rate constant from central compartment (1/h)")  # Table 2, Mouse (0.025 kg): k10 = 0.0055 1/h (refs 23, 24)
    lk12    <- fixed(log(0.086));      label("Central-to-peripheral distribution rate constant (1/h)")                    # Table 2, Mouse (0.025 kg): k12 = 0.086 1/h (refs 23, 24)
    lk21    <- fixed(log(0.063));      label("Peripheral-to-central distribution rate constant (1/h)")                    # Table 2, Mouse (0.025 kg): k21 = 0.063 1/h (refs 23, 24)
    lka     <- fixed(log(0.152));      label("First-order extravascular absorption rate constant (1/h)")                  # Table 2, Mouse (0.025 kg): ka = 0.152 1/h (refs 23, 25)
    lfdepot <- fixed(log(0.70));       label("Extravascular bioavailability (fraction)")                                  # Table 2, Mouse (0.025 kg): F = 70% = 0.70 (refs 23, 25)

    # -- Soluble IL-11 turnover and binding (Myzithras 2022 Table 2, Mouse) --
    lksyn <- fixed(log(2.0399e-7));    label("Zero-order soluble IL-11 synthesis rate (nmol/h)")                          # Table 2, Mouse (0.025 kg): ksyn = 2.0399E-07 nmol/h (refs 20, 21)
    lkdeg <- fixed(log(10.6));         label("First-order soluble IL-11 degradation rate constant (1/h)")                 # Table 2, Mouse (0.025 kg): kdeg = 10.6 1/h (refs 20, 21, 26)
    # Table 2 prints kon unit as 'nM*h'; dimensional analysis of kon*(A2/V)*A4
    # and KD = koff/kon = 1.8/3.6 = 0.5 nM = 500 pM confirm 1/(nM*h) = L/(nmol*h).
    lkon  <- fixed(log(3.6));          label("Association rate constant for mAb-IL-11 binding (1/(nM*h))")                # Table 2, Mouse (0.025 kg): kon = 3.6 1/(nM*h) (ref 27; Table 2 prints 'nM*h')
    lkoff <- fixed(log(1.8));          label("Dissociation rate constant of mAb-IL-11 complex (1/h)")                     # Table 2, Mouse (0.025 kg): koff = 1.8 1/h (ref 27; KD = koff/kon = 500 pM)
    lkint <- fixed(log(0.0055));       label("First-order elimination rate constant of mAb-IL-11 complex (1/h)")          # Table 2, Mouse (0.025 kg): k20 = 0.0055 1/h (assumed equal to k10; ref 28)

    # -- Residual error (not reported; deterministic simulation model) -------
    propSd               <- fixed(0);  label("Proportional residual error on free anti-IL-11 mAb; not reported in source (fraction)")    # Not reported; deterministic forward simulation
    propSd_Ctarget_unbound  <- fixed(0);  label("Proportional residual error on free soluble IL-11; not reported in source (fraction)")     # Not reported; deterministic forward simulation
    propSd_Ctarget_total <- fixed(0);  label("Proportional residual error on total soluble IL-11; not reported in source (fraction)")    # Not reported; deterministic forward simulation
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
