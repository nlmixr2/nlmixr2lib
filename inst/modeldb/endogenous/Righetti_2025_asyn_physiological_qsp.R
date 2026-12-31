Righetti_2025_asyn_physiological_qsp <- function() {
  description <- paste(
    "In vitro (recombinant human alpha-synuclein). QSP mechanistic",
    "chemical-kinetics model of alpha-synuclein aggregation (Righetti 2025),",
    "physiological-conditions recalibration (Table 3, Fig 3): pure protein",
    "fibrillation under neutral pH (7.4) and cytosolic ionic strength with",
    "preformed fibril seeds, fitted to combined ThT fibril-mass and",
    "single-molecule-microfluidics oligomer-mass data (Xu 2025). Short-lived",
    "oligomers: the oligomer dissociation rate is raised to kd = 1 /h and the",
    "kc2/kc1 = 0.15 constraint is removed (fibril formation outpaces",
    "inter-oligomer conversion, kc2/kc1 ~ 2). Shares the full 12-ODE system",
    "(free monomer, type-A/B oligomers, newly generated / pure / lipidic",
    "fibril number and mass, and lipid vesicles) with the other",
    "Righetti_2025_asyn_* scenarios. Deterministic, no IIV or residual error.",
    "Concentrations in uM, time in hours; initial monomer m0 = 100 uM with a",
    "1% preformed pure fibril seed and no vesicles.",
    sep = " "
  )
  reference <- paste(
    "Righetti E, Marchetti L, Domenici E, Reali F.",
    "A mechanistic model of pure and lipidic alpha-synuclein aggregation",
    "for advancing Parkinson's therapies.",
    "Commun Chem. 2025;8:186. doi:10.1038/s42004-025-01558-3.",
    "Model code: github.com/cosbi-research/aSynAggMod.",
    sep = " "
  )
  vignette <- "Righetti_2025_asyn_qsp"
  units <- list(time = "h", dosing = "umol", concentration = "uM")

  # Twelve mechanistic species (Righetti 2025 Table 1; Methods ODE system).
  # Symbol in the paper -> state name here:
  #   m    -> monomer    free aSyn monomer concentration
  #   A    -> oligA      type-A on-pathway oligomer number concentration
  #   B    -> oligB      type-B on-pathway oligomer number concentration
  #   F*   -> fibNew     newly generated fibril number concentration
  #   MF*  -> massNew    newly generated fibril mass concentration
  #   Fp   -> fibPure    pure fibril number concentration
  #   MF,p -> massPure   pure fibril mass concentration
  #   Fl   -> fibLip     lipidic fibril number concentration
  #   MF,l -> massLip    lipidic fibril mass concentration
  #   VF,b -> vesBound   fibril-bound monomer-coated vesicle concentration
  #   Vf   -> vesFree    free vesicle concentration
  #   Vb   -> vesCoat    monomer-coated vesicle concentration
  paper_specific_compartments <- c(
    "monomer",
    "oligA",
    "oligB",
    "fibNew",
    "massNew",
    "fibPure",
    "massPure",
    "fibLip",
    "massLip",
    "ves_bound",
    "ves_unbound",
    "vesCoat"
  )
  paper_specific_parameters <- c(
    "dmps0",
    "kbind_off",
    "k_oliga_oligb",
    "k_oligb_fibril",
    "k_elongation_fibpure",
    "k_elongation_fiblip",
    "kmax_iil",
    "kmax_iip",
    "kmax_iistar",
    "kmaxi",
    "lipids_per_vesicle",
    "seed_len",
    "seed_mass",
    "monomers_per_vesicle_binding",
    "k_nucleation_homogeneous",
    "monomer0",
    "monomers_per_nucleus",
    "k_oliga_monomer",
    "lipids_per_monomer"
  )

  compartmentData <- list(
    monomer = list(
      analyte = "free alpha-synuclein monomer",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    oligA = list(
      analyte = "type-A on-pathway oligomer number concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    oligB = list(
      analyte = "type-B on-pathway oligomer number concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    fibNew = list(
      analyte = "newly generated fibril number concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    massNew = list(
      analyte = "newly generated fibril mass concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    fibPure = list(
      analyte = "pure fibril number concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    massPure = list(
      analyte = "pure fibril mass concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    fibLip = list(
      analyte = "lipidic fibril number concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    massLip = list(
      analyte = "lipidic fibril mass concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    ves_bound = list(
      analyte = "fibril-bound monomer-coated vesicle concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    ves_unbound = list(
      analyte = "free vesicle concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    ),
    vesCoat = list(
      analyte = "monomer-coated vesicle concentration",
      units = "uM",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (recombinant human alpha-synuclein)",
    disease_state = paste(
      "In vitro aggregation assay of recombinant purified human",
      "alpha-synuclein under neutral pH (7.4), cytosolic ionic strength,",
      "quiescent solution, T = 37 C, with varying preformed fibril seeds;",
      "total oligomer mass and fibril mass measured by single-molecule",
      "microfluidics and Thioflavin-T fluorescence respectively, normalized",
      "to total protein content m_tot = 100 uM (Xu 2025). No subject-level",
      "data were fitted; parameters are literature-derived or calibrated on",
      "the published in vitro dataset.",
      sep = " "
    ),
    notes = paste(
      "Recalibration for short-lived cytosolic oligomers: the oligomer",
      "dissociation rate is raised to kd = 1 /h (vs 2.4e-03 /h in the other",
      "scenarios) and the fixed kc2/kc1 = 0.15 constraint is removed, giving",
      "kc2/kc1 ~ 2 (fibril formation outpaces inter-oligomer conversion).",
      "Secondary nucleation and primary nucleation / elongation are carried",
      "from the acidic calibration. Seed fibrils are ~180 monomers long, so",
      "the seed number is MF,p(0)/180. Monomer and vesicle conservation laws",
      "are returned as mtotCheck and vtotCheck.",
      sep = " "
    )
  )

  ini({
    # All parameters are fixed. Values are the physiological-conditions
    # recalibration, Righetti 2025 Table 3 (Supplementary Fig 3d). The shared
    # lipid machinery is inert here: no vesicles are present (dmps0 = 0) and
    # kon = kbind_off = 0, so every lipid-related flux is identically zero;
    # kl2 and y are kept at their literature values only so the shared ODE
    # denominator stays well-defined.

    # --- Nucleus size ----------------------------------------------------
    monomers_per_nucleus <- fixed(2); label("Number of monomers per nucleus (unitless)") # Table 3 'n' = 2; fixed to the literature value (ref 55)

    # --- Primary nucleation ----------------------------------------------
    k_nucleation_homogeneous <- fixed(1.21e-06); label("Homogeneous primary nucleation rate constant (1/(uM*h))") # Table 3 'kn' = 1.21e-06 uM^-1 h^-1 (homogeneous primary nucleation), carried over
    kmaxi <- fixed(6.32e-03); label("Heterogeneous primary nucleation maximum rate (uM/h)") # Table 3 'kmax,I' = 6.32e-03 uM/h (heterogeneous primary nucleation); the main-text table prints this row as 'kmax,II' but Supp Fig 2d/3d and its uM/h units confirm it is kmax,I
    km_heterogeneous_nucleation <- fixed(5.25); label("Heterogeneous nucleation equilibrium constant (uM)") # Table 3 'KP' = 5.25 uM (heterogeneous nucleation equilibrium constant), carried over

    # --- Secondary nucleation (pure fibril surfaces only) ----------------
    kmax_iip <- fixed(6.67); label("Secondary nucleation rate on pure fibril surfaces (1/h)") # Table 3 'kmax,II' = 6.67 1/h (secondary nucleation on pure fibrils), fitted
    kmax_iil <- fixed(0); label("Secondary nucleation rate on lipidic fibril surfaces (1/h)") # lipidic-fibril secondary nucleation off (no lipids)
    kmax_iistar <- fixed(0); label("Secondary nucleation rate on newly generated fibril surfaces (1/h)") # newly-generated-fibril secondary nucleation off (Supp Fig 4 + code; kmax,II,* = 0)
    km_secondary_nucleation <- fixed(44.40); label("Secondary nucleation equilibrium constant (uM)") # Table 3 'KS' = 44.40 uM (secondary nucleation equilibrium constant), fitted

    # --- Oligomer conversion / dissociation ------------------------------
    k_oliga_oligb <- fixed(8.67e-03); label("Type-A to type-B oligomer conversion rate (1/h)") # Table 3 'kc1' = 8.67e-03 1/h (type-A -> type-B oligomer conversion), fitted
    k_oliga_monomer <- fixed(1); label("Oligomer dissociation rate to monomer (1/h)") # Table 3 'kd' = 1 1/h (oligomer dissociation; raised for short-lived oligomers; literature ref 35)
    k_oligb_fibril <- fixed(1.71e-02); label("Type-B oligomer to fibril formation rate (1/h)") # Table 3 'kc2' = 1.71e-02 1/h (type-B oligomer -> fibril formation; kc2/kc1 ~ 2), fitted

    # --- Fibril elongation -----------------------------------------------
    k_elongation_fibpure <- fixed(7.92); label("Pure fibril elongation rate constant (1/(uM*h))") # Table 3 'kl1' = 7.92 uM^-1 h^-1 (pure fibril elongation; literature ref 36)
    k_elongation_fiblip <- fixed(7.92); label("Lipidic fibril elongation rate constant (1/(uM*h))") # lipidic elongation inactive here (no vesicles); kept at the literature value as an inert denominator guard
    monomers_per_vesicle_binding <- fixed(457.5); label("Monomers added per fibril end on vesicle binding (unitless)") # vesicle-mediated elongation coefficient; inactive here (no vesicles)

    # --- Monomer-vesicle and vesicle-fibril interactions (inactive) ------
    kon <- fixed(0); label("Vesicle-fibril binding rate constant (1/(uM*h))") # vesicle-fibril binding off: no vesicles in the physiological scenario
    kd <- fixed(3.8e-01); label("Monomer-vesicle dissociation constant (uM)") # monomer-vesicle dissociation constant (literature ref 32); inactive here
    kbind_off <- fixed(0); label("Backward monomer-vesicle binding rate constant (1/h)") # backward monomer-vesicle binding off: no vesicles
    lipids_per_monomer <- fixed(30); label("Lipids bound per monomer (unitless)") # lipids bound per monomer (literature ref 32); inactive here
    lipids_per_vesicle <- fixed(6000); label("Average lipid count per vesicle (unitless)") # average lipid count per vesicle (literature ref 32); inactive here

    # --- Experimental initial conditions (set per simulation) ------------
    monomer0 <- fixed(100); label("Initial free monomer concentration (uM)") # initial monomer concentration m_tot = 100 uM (Fig 3; normalized to total protein content)
    seed_mass <- fixed(1); label("Initial preformed pure fibril seed mass (uM)") # preformed pure fibril seed mass MF,p(0) = 1 uM (1% of 100 uM; Fig 3 seeds 0 / 0.1 / 1%)
    seed_len <- fixed(180); label("Monomers per preformed seed fibril (unitless)") # monomers per preformed seed fibril (~180, Supp Note 2); seed number = seedMass/seedLen
    dmps0 <- fixed(0); label("Initial total DMPS lipid concentration (uM)") # no DMPS vesicles in the physiological scenario
  })

  model({
    # Righetti 2025 Methods ODE system (equations for dm/dt ... dVb/dt) and
    # the authors' MATLAB implementation asyn_agg_model.m. The same 12-ODE
    # block is shared by every Righetti_2025_asyn_* scenario; the scenarios
    # differ only in the ini() parameter values and initial conditions.

    kbind_on <- kbind_off / kd # k+ = k- / KD (forward monomer-vesicle binding), Table 1

    # Saturating (Hill, order n) nucleation factors.
    hillP <- monomer^monomers_per_nucleus / (monomer^monomers_per_nucleus + km_heterogeneous_nucleation^monomers_per_nucleus) # heterogeneous primary nucleation saturation
    hillS <- monomer^monomers_per_nucleus / (monomer^monomers_per_nucleus + km_secondary_nucleation^monomers_per_nucleus) # secondary nucleation saturation

    # Mature (seed-excluding) fibril mass and total aggregate bookkeeping.
    massPureTilde <- massPure - massNew # M~F,p = MF,p - MF* (mature pure fibril mass)
    massLipTilde <- massLip - massNew # M~F,l = MF,l - MF* (mature lipidic fibril mass)

    # Vesicle-mediated (lipidic) fibril elongation flux core (Methods eq. 4,
    # from Dear et al.). Multiplied by kon*vesCoat / y*kon*vesCoat below.
    elong <- k_elongation_fiblip * monomer * fibLip / (k_elongation_fiblip * monomer + monomers_per_vesicle_binding * kon * vesCoat)

    # Free monomer (dm/dt): homogeneous + heterogeneous primary nucleation,
    # three secondary nucleation channels, oligomer dissociation, net
    # monomer-vesicle binding, pure fibril elongation, and vesicle-mediated
    # (lipidic) elongation.
    d/dt(monomer) <- -monomers_per_nucleus * k_nucleation_homogeneous * monomer^monomers_per_nucleus -
      monomers_per_nucleus * kmaxi * hillP -
      monomers_per_nucleus * kmax_iip * hillS * massPureTilde -
      monomers_per_nucleus * kmax_iil * hillS * massLipTilde -
      monomers_per_nucleus * kmax_iistar * hillS * massNew +
      monomers_per_nucleus * k_oliga_monomer * oligA +
      lipids_per_vesicle / lipids_per_monomer * (-kbind_on * monomer * ves_unbound + kbind_off * vesCoat) -
      k_elongation_fibpure * monomer * fibPure -
      monomers_per_vesicle_binding * kon * vesCoat * elong

    # Type-A oligomers (dA/dt): formed by all nucleation channels, lost by
    # conversion to type-B (kc1) and dissociation (kd).
    d/dt(oligA) <- k_nucleation_homogeneous * monomer^monomers_per_nucleus +
      kmaxi * hillP +
      kmax_iip * hillS * massPureTilde +
      kmax_iil * hillS * massLipTilde +
      kmax_iistar * hillS * massNew -
      k_oliga_oligb * oligA -
      k_oliga_monomer * oligA

    # Type-B oligomers (dB/dt): oligomer conversion in, fibril formation out.
    d/dt(oligB) <- k_oliga_oligb * oligA - k_oligb_fibril * oligB

    # Newly generated fibrils, number (dF*/dt) and mass (dMF*/dt): created by
    # fibril formation, removed as they elongate into pure (kl1*m) or lipidic
    # (kon*vesCoat) fibrils.
    d/dt(fibNew) <- k_oligb_fibril * oligB - k_elongation_fibpure * monomer * fibNew - kon * vesCoat * fibNew
    d/dt(massNew) <- monomers_per_nucleus * k_oligb_fibril * oligB - k_elongation_fibpure * monomer * massNew - kon * vesCoat * massNew

    # Pure fibrils, number (dFp/dt) and mass (dMF,p/dt).
    d/dt(fibPure) <- k_oligb_fibril * oligB - kon * vesCoat * fibNew
    d/dt(massPure) <- monomers_per_nucleus * k_oligb_fibril * oligB + k_elongation_fibpure * monomer * fibPure - kon * vesCoat * massNew

    # Lipidic fibrils, number (dFl/dt) and mass (dMF,l/dt).
    d/dt(fibLip) <- k_oligb_fibril * oligB - k_elongation_fibpure * monomer * fibNew
    d/dt(massLip) <- monomers_per_nucleus * k_oligb_fibril * oligB - k_elongation_fibpure * monomer * massNew + monomers_per_vesicle_binding * kon * vesCoat * elong

    # Lipid vesicles: fibril-bound (dVF,b/dt), free (dVf/dt), monomer-coated
    # (dVb/dt). Monomer-coated vesicles form from free vesicles binding
    # monomer and are consumed by vesicle-mediated fibril elongation.
    d/dt(ves_bound) <- kon * vesCoat * elong
    d/dt(ves_unbound) <- -kbind_on * monomer * ves_unbound + kbind_off * vesCoat
    d/dt(vesCoat) <- kbind_on * monomer * ves_unbound - kbind_off * vesCoat - kon * vesCoat * elong

    # Experimental initial conditions (these override an inits= argument).
    monomer(0) <- monomer0
    massPure(0) <- seed_mass
    fibPure(0) <- seed_mass / seed_len
    ves_unbound(0) <- dmps0 / lipids_per_vesicle

    # Derived outputs. Fibril totals subtract the double-counted newly
    # generated fibrils (Methods: MF,TOT = MF,p + MF,l - MF*).
    mass_fib_total <- massPure + massLip - massNew # MF,TOT total fibril mass (uM)
    fib_num_total <- fibPure + fibLip - fibNew # F,TOT total fibril number (uM)
    olig_mass_total <- monomers_per_nucleus * (oligA + oligB) # MO,TOT total oligomer mass (uM)
    pureFibMass <- massPure # MF,p pure fibril mass (uM)
    mb <- lipids_per_vesicle / lipids_per_monomer * vesCoat # vesicle-bound monomer (uM)
    mFb <- lipids_per_vesicle / lipids_per_monomer * ves_bound # fibril-bound vesicle-coating monomer (uM)
    # Conservation laws (should hold constant): monomer and vesicle totals.
    monomer_total_check <- monomer + mb + mFb + monomers_per_nucleus * (oligA + oligB) + mass_fib_total
    ves_total_check <- ves_unbound + vesCoat + ves_bound
  })
}
