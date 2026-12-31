Righetti_2025_asyn_qsp <- function() {
  description <- paste(
    "In vitro (recombinant human alpha-synuclein). QSP mechanistic",
    "chemical-kinetics model of pure and lipid (DMPS-vesicle) mediated",
    "alpha-synuclein aggregation (Righetti 2025): 12 ODEs for free monomer,",
    "type-A and type-B on-pathway oligomers, newly generated / pure / lipidic",
    "fibril number and mass concentrations, and free / monomer-coated /",
    "fibril-bound lipid vesicles, with two algebraic conservation laws",
    "(total monomer and total vesicle). Unified pure + lipidic virtual-lab",
    "parameterisation (Figs 4-5): both aggregation routes active with equal",
    "pure and lipidic elongation rate constants (kl1 = kl2) and secondary",
    "nucleation restricted to pure fibril surfaces (kmax,II,l = kmax,II,* = 0).",
    "Deterministic, no IIV or residual error. Concentrations in uM, time in",
    "hours. The experimental inputs (initial monomer m0, preformed pure",
    "fibril seed mass seedMass, and total DMPS lipid dmps0) are model",
    "parameters so a cohort can sweep them; here m0 = 50 uM with DMPS vesicles",
    "and no seeds, as in the Fig 4 lipid-to-aSyn ratio scan.",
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
  # These do not map onto any canonical PK/turnover compartment, so they are
  # declared as paper-specific states. Symbol in the paper -> state name here:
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
      "alpha-synuclein with anionic DMPS small unilamellar vesicles",
      "(quiescent solution, neutral pH, T = 30 C); the unified parameter set",
      "combines this lipid-vesicle calibration with the mildly acidic pH +",
      "seeding pure-protein calibration to let both aggregation routes act",
      "simultaneously (Righetti 2025 Figs 4-5). No subject-level data were",
      "fitted; parameters are literature-derived or calibrated on published",
      "in vitro time-course datasets.",
      sep = " "
    ),
    notes = paste(
      "Virtual in silico lab. Total monomer fixed at 50 uM while the initial",
      "lipid-to-aSyn ratio R = DMPS_tot / m_tot is scanned (DMPS 0-5000 uM in",
      "Fig 4). The two conservation laws (monomer and vesicle totals) are",
      "returned as mtotCheck and vtotCheck for mass-balance validation.",
      sep = " "
    )
  )

  ini({
    # All parameters are fixed: none was estimated from subject-level data in
    # the packaged model. Values are the lipid-vesicle calibration (Table 2c)
    # combined with the acidic-pH + seeding calibration (Table 2b) as used for
    # Figs 4-5 and reproduced verbatim in the authors' MATLAB code
    # (main_aSyn_agg_model.m, 'Pure and lipidic aggregation' block).

    # --- Nucleus size ----------------------------------------------------
    monomers_per_nucleus <- fixed(2); label("Number of monomers per nucleus (unitless)") # Table 2 'n' = 2; fixed to the literature value (ref 55)

    # --- Primary nucleation ----------------------------------------------
    k_nucleation_homogeneous <- fixed(0); label("Homogeneous primary nucleation rate constant (1/(uM*h))") # main_aSyn_agg_model.m 'kn = 0': homogeneous primary nucleation switched off in the lipid/unified scenario
    kmaxi <- fixed(3.09e-03); label("Heterogeneous primary nucleation maximum rate (uM/h)") # Table 2(c) 'kmax,I' = 3.09e-03 uM/h (heterogeneous primary nucleation max rate)
    km_heterogeneous_nucleation <- fixed(5.25); label("Heterogeneous nucleation equilibrium constant (uM)") # Table 2(c) 'KP' = 5.25 uM (heterogeneous nucleation equilibrium constant)

    # --- Secondary nucleation (pure fibril surfaces only) ----------------
    kmax_iip <- fixed(7.89e-03); label("Secondary nucleation rate on pure fibril surfaces (1/h)") # Table 2(b) 'kmax,II' = 7.89e-03 1/h, carried into the lipid/unified scenario
    kmax_iil <- fixed(0); label("Secondary nucleation rate on lipidic fibril surfaces (1/h)") # Supp Fig 4 + code: lipidic-fibril secondary nucleation off (kmax,II,l = 0)
    kmax_iistar <- fixed(0); label("Secondary nucleation rate on newly generated fibril surfaces (1/h)") # Supp Fig 4 + code: newly-generated-fibril secondary nucleation off (kmax,II,* = 0)
    km_secondary_nucleation <- fixed(2.13); label("Secondary nucleation equilibrium constant (uM)") # Table 2(b) 'KS' = 2.13 uM (secondary nucleation equilibrium constant), carried over

    # --- Oligomer conversion / dissociation ------------------------------
    k_oliga_oligb <- fixed(5.91e-01); label("Type-A to type-B oligomer conversion rate (1/h)") # Table 2(c) 'kc1' = 5.91e-01 1/h (type-A -> type-B oligomer conversion)
    k_oliga_monomer <- fixed(2.4e-03); label("Oligomer dissociation rate to monomer (1/h)") # Table 2(c) 'kd' = 2.4e-03 1/h (oligomer dissociation to monomer; literature refs 3,31)
    k_oligb_fibril <- fixed(8.86e-02); label("Type-B oligomer to fibril formation rate (1/h)") # Table 2(c) 'kc2' = 8.86e-02 1/h (= 0.15 * kc1; type-B oligomer -> fibril formation)

    # --- Fibril elongation -----------------------------------------------
    k_elongation_fibpure <- fixed(7.92); label("Pure fibril elongation rate constant (1/(uM*h))") # main_aSyn_agg_model.m 'kl1_lip_pure = 7.92' uM^-1 h^-1 (pure fibril elongation; kl1 = kl2 in the unified scenario)
    k_elongation_fiblip <- fixed(7.92); label("Lipidic fibril elongation rate constant (1/(uM*h))") # Table 2(c) 'kl2' = 7.92 uM^-1 h^-1 (lipidic fibril elongation; literature ref 36)
    monomers_per_vesicle_binding <- fixed(457.5); label("Monomers added per fibril end on vesicle binding (unitless)") # Table 2(c) 'y' = 457.5 (monomers added per fibril end upon vesicle binding)

    # --- Monomer-vesicle and vesicle-fibril interactions -----------------
    kon <- fixed(75.24); label("Vesicle-fibril binding rate constant (1/(uM*h))") # Table 2(c) 'kon' = 7.52e01 uM^-1 h^-1 (= 9.5 * kl2; vesicle-fibril binding)
    kd <- fixed(3.8e-01); label("Monomer-vesicle dissociation constant (uM)") # Table 2(c) 'KD' = 3.8e-01 uM (monomer-vesicle dissociation constant; literature ref 32)
    kbind_off <- fixed(1.63e-03); label("Backward monomer-vesicle binding rate constant (1/h)") # Table 2(c) 'k-' = 1.63e-03 1/h (backward monomer-vesicle binding)
    lipids_per_monomer <- fixed(30); label("Lipids bound per monomer (unitless)") # Table 2(c) 'gamma' = 3e01 (lipids bound per monomer; literature ref 32)
    lipids_per_vesicle <- fixed(6000); label("Average lipid count per vesicle (unitless)") # Table 2(c) 'Ms' = 6e03 (average lipid count per vesicle; literature ref 32)

    # --- Experimental initial conditions (set per simulation) ------------
    monomer0 <- fixed(50); label("Initial free monomer concentration (uM)") # initial monomer concentration m_tot (uM); Fig 4 fixes it at 50 uM
    seed_mass <- fixed(0); label("Initial preformed pure fibril seed mass (uM)") # initial preformed pure fibril mass MF,p(0) (uM); no seeds in the lipid/unified scenario
    seed_len <- fixed(180); label("Monomers per preformed seed fibril (unitless)") # monomers per preformed seed fibril (Supp Note 2, ~180); sets seed number = seedMass/seedLen
    dmps0 <- fixed(500); label("Initial total DMPS lipid concentration (uM)") # initial total DMPS lipid concentration (uM); representative Fig 4 value, swept 0-5000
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
