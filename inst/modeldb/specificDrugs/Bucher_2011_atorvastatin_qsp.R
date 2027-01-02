Bucher_2011_atorvastatin_qsp <- function() {
  description <- paste(
    "QSP (in vitro, primary human hepatocytes). De novo deterministic systems-biology",
    "model of atorvastatin biotransformation in cultured primary human hepatocytes",
    "(Bucher 2011). Six atorvastatin species -- the acid (AS) and lactone (ASL) and",
    "their para- and ortho-hydroxy metabolites (ASpOH, ASoOH, ASLpOH, ASLoOH) -- are",
    "each tracked in three states: the extracellular medium, the free intracellular",
    "pool, and an unspecifically protein-bound intracellular pool (18 ODE states).",
    "AS and ASL are hydroxylated by CYP3A4 (competitive Michaelis-Menten with a",
    "shared denominator over all four acid/lactone substrates); AS is lactonized to",
    "ASL by UGT1A3 (substrate-inhibition kinetics); the lactones are hydrolyzed back",
    "to the acids chemically (medium and cell) and enzymatically by paraoxonase (PON,",
    "cell only). Each species crosses the membrane by lumped first-order active",
    "import and export (apparent volumetric rate constants, the full model's OATP/MDR1",
    "transport collapsed after sensitivity analysis), and binds intracellular",
    "macromolecules reversibly. The default parameters are the as-run deposited model",
    "for donor individual 1 (BioModels / Additional file 7). Inter-individual",
    "variability is driven through the relative-abundance scalars cyp3a4_rel and",
    "ugt1a3_rel (eq 11), which scale the CYP3A4 and UGT1A3 maximal rates linearly with",
    "enzyme expression (reference = individual 1). There is no between-subject random",
    "effect and no residual-error model: the source is a deterministic least-squares",
    "fit to mean metabolite time-courses.",
    sep = " "
  )
  reference <- paste(
    "Bucher J, Riedmaier S, Schnabel A, Marcus K, Vacun G, Weiss TS, Thasler WE,",
    "Nussler AK, Zanger UM, Reuss M. A systems biology approach to dynamic modeling",
    "and inter-subject variability of statin pharmacokinetics in human hepatocytes.",
    "BMC Syst Biol. 2011;5:66. doi:10.1186/1752-0509-5-66. PMID: 21548957.",
    "PMCID: PMC3117731. ODE structure: Methods 'Mathematical modeling' (eqs 1-13)",
    "and Figures 1 and 3. Fixed Michaelis-Menten and inhibition constants: Table 2.",
    "Maximal rates (rmax), paraoxonase and transport rate constants for individual 1:",
    "Tables 3 and 5. Fraction unbound, binding and chemical-hydrolysis constants and",
    "all numeric values used here: the deposited SBML model of individual 1",
    "(Additional file 7), which prints the as-run substance-flux parameters; each is",
    "noted inline alongside its paper-table equivalent (SBML value = table value",
    "scaled by the relevant compartment volume).",
    sep = " "
  )
  vignette <- "Bucher_2011_atorvastatin_qsp"

  paper_specific_parameters <- c(
    "ASL_m0",
    "AS_m0",
    "cyp3a4_rel",
    "k_hydrolysis_chemical",
    "k_pon_asl",
    "k_pon_oh",
    "kex_as",
    "kex_asl",
    "kex_aslooh",
    "kex_aslpoh",
    "kex_asooh",
    "kex_aspoh",
    "ki_ugt",
    "kim_as",
    "kim_asl",
    "kim_aslooh",
    "kim_aslpoh",
    "kim_asooh",
    "kim_aspoh",
    "rmax_aslooh",
    "rmax_aslpoh",
    "rmax_asooh",
    "rmax_aspoh",
    "rmax_ugt",
    "ugt1a3_rel",
    "k_unspecific_binding_relaxation"
  )
  units <- list(
    time = "min",
    dosing = "not applicable (no dosing events; initial medium concentrations set via AS_m0/ASL_m0)",
    concentration = "pmol/mL",
    volume = "mL",
    transport = "mL/min (apparent volumetric transport rate constant)"
  )

  # 18 paper-specific states, no canonical compartment role. Suffixes:
  #   _m = extracellular medium (free), _c = intracellular free,
  #   _b = intracellular unspecifically protein-bound.
  # Species: AS = atorvastatin acid, ASL = atorvastatin lactone,
  #   ASpOH/ASoOH = para-/ortho-hydroxy acid, ASLpOH/ASLoOH = para-/ortho-hydroxy
  #   lactone.
  paper_specific_compartments <- c(
    "AS_m",
    "ASL_m",
    "ASpOH_m",
    "ASoOH_m",
    "ASLpOH_m",
    "ASLoOH_m",
    "AS_c",
    "ASL_c",
    "ASpOH_c",
    "ASoOH_c",
    "ASLpOH_c",
    "ASLoOH_c",
    "AS_b",
    "ASL_b",
    "ASpOH_b",
    "ASoOH_b",
    "ASLpOH_b",
    "ASLoOH_b"
  )

  compartmentData <- list(
    AS_m = list(analyte = "atorvastatin acid", units = "pmol/mL", specimen = "culture medium", verified = TRUE),
    ASL_m = list(analyte = "atorvastatin lactone", units = "pmol/mL", specimen = "culture medium", verified = TRUE),
    ASpOH_m = list(
      analyte = "para-hydroxy atorvastatin acid",
      units = "pmol/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    ASoOH_m = list(
      analyte = "ortho-hydroxy atorvastatin acid",
      units = "pmol/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    ASLpOH_m = list(
      analyte = "para-hydroxy atorvastatin lactone",
      units = "pmol/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    ASLoOH_m = list(
      analyte = "ortho-hydroxy atorvastatin lactone",
      units = "pmol/mL",
      specimen = "culture medium",
      verified = TRUE
    ),
    AS_c = list(
      analyte = "free intracellular atorvastatin acid",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASL_c = list(
      analyte = "free intracellular atorvastatin lactone",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASpOH_c = list(
      analyte = "free intracellular para-hydroxy atorvastatin acid",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASoOH_c = list(
      analyte = "free intracellular ortho-hydroxy atorvastatin acid",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASLpOH_c = list(
      analyte = "free intracellular para-hydroxy atorvastatin lactone",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASLoOH_c = list(
      analyte = "free intracellular ortho-hydroxy atorvastatin lactone",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    AS_b = list(
      analyte = "protein-bound intracellular atorvastatin acid",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASL_b = list(
      analyte = "protein-bound intracellular atorvastatin lactone",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASpOH_b = list(
      analyte = "protein-bound intracellular para-hydroxy atorvastatin acid",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASoOH_b = list(
      analyte = "protein-bound intracellular ortho-hydroxy atorvastatin acid",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASLpOH_b = list(
      analyte = "protein-bound intracellular para-hydroxy atorvastatin lactone",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    ),
    ASLoOH_b = list(
      analyte = "protein-bound intracellular ortho-hydroxy atorvastatin lactone",
      units = "pmol/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (primary human hepatocytes, 3 donors)",
    n_subjects = 3L,
    n_studies = 1L,
    system = paste(
      "Primary human hepatocytes isolated from partial-hepatectomy liver",
      "resections, cultured on collagen-coated 6-well plates at 1.5e6 cells/well",
      "in serum-free Williams Medium E, incubated with 10 uM atorvastatin acid",
      "in 2 mL medium and sampled for extracellular and intracellular metabolites",
      "over 600 min (individuals 1-3)."
    ),
    protein_data = paste(
      "CYP3A4 and UGT1A3 protein expression measured in each donor (Table 4) and",
      "across a liver bank of n = 150 microsome samples (Figure 6), used to drive",
      "the dynamic inter-individual variability analysis via the relative-abundance",
      "approach."
    ),
    disease_state = "individual 3 was diagnosed with type 2 diabetes mellitus",
    notes = paste(
      "The deposited model (Additional file 7) and these defaults are donor",
      "individual 1. Individuals 2 and 3 scale the CYP3A4/UGT1A3 maximal rates by",
      "relative abundance (Table 4) and re-estimate the PON and transport rate",
      "constants (Table 5); individual 3 additionally invoked a putative",
      "beta-oxidation route, which is not encoded here (see vignette)."
    )
  )

  ini({
    # --- Compartment volumes (Methods 'Mathematical modeling'; SBML listOfCompartments) ---
    # Medium volume = the 2 mL of culture medium used. Cell volume = total
    # intracellular volume of all cells = cell number x single-hepatocyte volume
    # (14.1 pL, from a 30 um-diameter sphere); 0.0142 mL for individual 1.
    v_med <- fixed(2)
    label("Volume of extracellular culture medium (mL)") # SBML compartment 'medium' size = 2; Methods: 2 mL SFM
    v_cell <- fixed(0.0142)
    label("Total intracellular volume of all hepatocytes (mL)") # SBML compartment 'cell' size = 0.0142; Methods: 14.1 pL per hepatocyte x cell number

    # --- Initial medium concentrations (SBML initialConcentration, individual 1) ---
    # The ~10 uM atorvastatin-acid dose placed in the medium; a little lactone is
    # already present at t = 0 from interconversion (measured, individual 1).
    AS_m0 <- fixed(8797.15)
    label("Initial extracellular atorvastatin-acid concentration (pmol/mL)") # SBML AS_m initialConcentration; Additional file 3 t=0 (8797.1); Methods nominal 10 uM
    ASL_m0 <- fixed(30.56)
    label("Initial extracellular atorvastatin-lactone concentration (pmol/mL)") # SBML ASL_m initialConcentration; Additional file 3 t=0 (30.5)

    # --- CYP3A4 competitive hydroxylation (eq 2/eq4; Tables 2 and 3/5) ---
    # rmax = SBML Vmax / v_cell (e.g. 15.7336 / 0.0142 = 1108). Km fixed from
    # recombinant/microsomal studies (Table 2).
    rmax_aspoh <- fixed(1108)
    label("CYP3A4 maximal rate forming para-hydroxy atorvastatin acid (pmol/min/mL)") # Table 3/5 rmax,3A4,ASpOH; SBML Vmax 15.7336 / v_cell
    rmax_asooh <- fixed(3345)
    label("CYP3A4 maximal rate forming ortho-hydroxy atorvastatin acid (pmol/min/mL)") # Table 3/5 rmax,3A4,ASoOH; SBML Vmax 47.4985 / v_cell
    rmax_aslpoh <- fixed(1228)
    label("CYP3A4 maximal rate forming para-hydroxy atorvastatin lactone (pmol/min/mL)") # Table 3/5 rmax,3A4,ASLpOH; SBML Vmax 17.4446 / v_cell
    rmax_aslooh <- fixed(2756)
    label("CYP3A4 maximal rate forming ortho-hydroxy atorvastatin lactone (pmol/min/mL)") # Table 3/5 rmax,3A4,ASLoOH; SBML Vmax 39.1342 / v_cell
    km_aspoh <- fixed(25600)
    label("CYP3A4 Michaelis constant, AS to para-hydroxy acid (pmol/mL)") # Table 2 KM,3A4,ASpOH; SBML CYP3A4_ASpOH_Km1
    km_asooh <- fixed(29700)
    label("CYP3A4 Michaelis constant, AS to ortho-hydroxy acid (pmol/mL)") # Table 2 KM,3A4,ASoOH; SBML CYP3A4_ASoOH_Km1
    km_aslpoh <- fixed(1400)
    label("CYP3A4 Michaelis constant, ASL to para-hydroxy lactone (pmol/mL)") # Table 2 KM,3A4,ASLpOH; SBML CYP3A4_ASLpOH_Km1
    km_aslooh <- fixed(3900)
    label("CYP3A4 Michaelis constant, ASL to ortho-hydroxy lactone (pmol/mL)") # Table 2 KM,3A4,ASLoOH; SBML CYP3A4_ASLoOH_Km1

    # --- UGT1A3 lactonization of AS, substrate inhibition (eq 3/eq5; Tables 2, 3/5) ---
    rmax_ugt <- fixed(957)
    label("UGT1A3 maximal rate of AS lactonization to ASL (pmol/min/mL)") # Table 3/5 rmax,1A3,AS; SBML UGT1A3_AS_Vmax 13.5862 / v_cell
    km_ugt <- fixed(12000)
    label("UGT1A3 Michaelis constant for AS lactonization (pmol/mL)") # Table 2 KM,1A3,AS; SBML UGT1A3_AS_Km1
    ki_ugt <- fixed(75000)
    label("UGT1A3 substrate-inhibition constant for AS lactonization (pmol/mL)") # Table 2 KI,1A3,AS; SBML UGT1A3_AS_KI1

    # --- Lactone hydrolysis (eq 4 in text; first order) ---
    # Chemical (spontaneous) hydrolysis, same constant in medium and cell:
    # SBML medium k 0.005/v_med and cell k 3.55e-5/v_cell both equal 0.0025/min.
    k_hydrolysis_chemical <- fixed(0.0025)
    label("Chemical (spontaneous) lactone-to-acid hydrolysis rate constant (1/min)") # Table 2 kCR; SBML k_CR_ASL_m 0.005/v_med = k_CR_ASL_c 3.55e-5/v_cell
    # Enzymatic (PON) hydrolysis, intracellular, individual 1 (Table 5, 1e-3/min):
    k_pon_asl <- fixed(0.308)
    label("Intracellular paraoxonase hydrolysis rate constant, ASL to AS (1/min)") # Table 5 kappaPON,ASL ind1 = 308e-3; SBML k_PON_ASL_c 0.0043734 / v_cell
    k_pon_oh <- fixed(0.280)
    label("Intracellular paraoxonase hydrolysis rate constant, hydroxy lactones to acids (1/min)") # Table 5 kappaPON,ASLOH ind1 = 280e-3; SBML k_PON_OH_c 0.0039829 / v_cell

    # --- Unspecific intracellular protein binding (eq 5/eq7; Table 2) ---
    k_unspecific_binding_relaxation <- fixed(600)
    label("Intracellular unspecific-binding relaxation rate constant (1/min)") # Table 2 kdis; SBML Prot_k1 8.52 / v_cell
    # Fraction unbound: estimated per species class; the as-run fit landed both at
    # 0.22 (the optimization constraint fu_AS >= fu_ASL was not strictly active).
    fu_as <- fixed(0.22)
    label("Intracellular fraction unbound of the acid species (unitless)") # SBML fu_AS; eq 6
    fu_asl <- fixed(0.22)
    label("Intracellular fraction unbound of the lactone species (unitless)") # SBML fu_ASL; eq 6

    # --- Lumped membrane transport, individual 1 (eq 12/13; Table 5) ---
    # Apparent volumetric import/export rate constants (mL/min). Table 5 prints
    # these in uL/min (e.g. kappa_im,AS = 20.3); SBML stores mL/min with more
    # significant figures and is used here.
    kim_as <- fixed(0.020335)
    label("Apparent import rate constant, AS (mL/min)") # SBML Import_AS_k; Table 5 kappa_im,AS 20.3 uL/min
    kim_asl <- fixed(0.2754)
    label("Apparent import rate constant, ASL (mL/min)") # SBML Import_ASL_k; Table 5 kappa_im,ASL 275 uL/min
    kim_aspoh <- fixed(0.0039614)
    label("Apparent import rate constant, ASpOH (mL/min)") # SBML Import_ASpOH_k; Table 5 kappa_im,ASpOH 3.96 uL/min
    kim_asooh <- fixed(0.00038875)
    label("Apparent import rate constant, ASoOH (mL/min)") # SBML Import_ASoOH_k; Table 5 kappa_im,ASoOH 0.39 uL/min
    kim_aslpoh <- fixed(0.033729)
    label("Apparent import rate constant, ASLpOH (mL/min)") # SBML Import_ASLpOH_k; Table 5 ASLpOH import 33.7 uL/min
    kim_aslooh <- fixed(0.026122)
    label("Apparent import rate constant, ASLoOH (mL/min)") # SBML Import_ASLoOH_k; Table 5 kappa_im,ASLoOH 26.1 uL/min
    kex_as <- fixed(0.002166)
    label("Apparent export rate constant, AS (mL/min)") # SBML Export_AS_k; Table 5 kappa_ex,AS 2.17 uL/min
    kex_asl <- fixed(0.021822)
    label("Apparent export rate constant, ASL (mL/min)") # SBML Export_ASL_k; Table 5 kappa_ex,ASL 21.8 uL/min
    kex_aspoh <- fixed(0.00079526)
    label("Apparent export rate constant, ASpOH (mL/min)") # SBML Export_ASpOH_k; Table 5 kappa_ex,ASpOH 0.80 uL/min
    kex_asooh <- fixed(0.0015983)
    label("Apparent export rate constant, ASoOH (mL/min)") # SBML Export_ASoOH_k; Table 5 kappa_ex,ASoOH 1.60 uL/min
    kex_aslpoh <- fixed(0.0011319)
    label("Apparent export rate constant, ASLpOH (mL/min)") # SBML Export_ASLpOH_k; Table 5 kappa_ex,ASLpOH 1.13 uL/min
    kex_aslooh <- fixed(0.0026674)
    label("Apparent export rate constant, ASLoOH (mL/min)") # SBML Export_ASLoOH_k; Table 5 kappa_ex,ASLoOH 2.67 uL/min

    # --- Relative enzyme abundance scalars (eq 11; reference = individual 1) ---
    # Set to the donor/liver CYP3A4 and UGT1A3 expression relative to individual 1
    # (Table 4) to drive inter-individual variability; both 1 reproduce the
    # deposited individual-1 model.
    cyp3a4_rel <- fixed(1)
    label("Relative CYP3A4 abundance vs individual 1 (unitless)") # eq 11; Table 4 CYP3A4 individual 1 = 1027 pmol/mL (reference)
    ugt1a3_rel <- fixed(1)
    label("Relative UGT1A3 abundance vs individual 1 (unitless)") # eq 11; Table 4 UGT1A3 individual 1 = 1.00 (reference)
  })

  model({
    # Relative-abundance scaling of the maximal rates (eq 11).
    rmax_aspoh_e <- rmax_aspoh * cyp3a4_rel
    rmax_asooh_e <- rmax_asooh * cyp3a4_rel
    rmax_aslpoh_e <- rmax_aslpoh * cyp3a4_rel
    rmax_aslooh_e <- rmax_aslooh * cyp3a4_rel
    rmax_ugt_e <- rmax_ugt * ugt1a3_rel

    # CYP3A4 competitive hydroxylation: one shared denominator over all four
    # acid/lactone substrates (eq 4). Concentration rates (pmol/mL/min); rmax
    # already carries the /v_cell factor, so these intracellular reaction terms
    # are NOT divided again.
    cyp_den <- 1 + AS_c / km_aspoh + AS_c / km_asooh + ASL_c / km_aslpoh + ASL_c / km_aslooh
    v_cyp_aspoh <- rmax_aspoh_e / km_aspoh * AS_c / cyp_den
    v_cyp_asooh <- rmax_asooh_e / km_asooh * AS_c / cyp_den
    v_cyp_aslpoh <- rmax_aslpoh_e / km_aslpoh * ASL_c / cyp_den
    v_cyp_aslooh <- rmax_aslooh_e / km_aslooh * ASL_c / cyp_den

    # UGT1A3 lactonization of AS with substrate inhibition (eq 5).
    v_ugt <- rmax_ugt_e * AS_c / (km_ugt + AS_c + AS_c * AS_c / ki_ugt)

    # Lactone -> acid hydrolysis (chemical in both compartments, PON in cell).
    v_hyd_asl_c <- (k_hydrolysis_chemical + k_pon_asl) * ASL_c
    v_hyd_aslpoh_c <- (k_hydrolysis_chemical + k_pon_oh) * ASLpOH_c
    v_hyd_aslooh_c <- (k_hydrolysis_chemical + k_pon_oh) * ASLoOH_c
    v_hyd_asl_m <- k_hydrolysis_chemical * ASL_m
    v_hyd_aslpoh_m <- k_hydrolysis_chemical * ASLpOH_m
    v_hyd_aslooh_m <- k_hydrolysis_chemical * ASLoOH_m

    # Reversible unspecific binding to intracellular macromolecules (eq 7):
    # r = kdis * ((1 - fu)/fu * c_free - c_bound). Concentration rate, not
    # divided by v_cell (kdis already carries the /v_cell factor).
    b_as <- k_unspecific_binding_relaxation * ((1 - fu_as) / fu_as * AS_c - AS_b)
    b_asl <- k_unspecific_binding_relaxation * ((1 - fu_asl) / fu_asl * ASL_c - ASL_b)
    b_aspoh <- k_unspecific_binding_relaxation * ((1 - fu_as) / fu_as * ASpOH_c - ASpOH_b)
    b_asooh <- k_unspecific_binding_relaxation * ((1 - fu_as) / fu_as * ASoOH_c - ASoOH_b)
    b_aslpoh <- k_unspecific_binding_relaxation * ((1 - fu_asl) / fu_asl * ASLpOH_c - ASLpOH_b)
    b_aslooh <- k_unspecific_binding_relaxation * ((1 - fu_asl) / fu_asl * ASLoOH_c - ASLoOH_b)

    # Membrane transport fluxes (pmol/min = mL/min x pmol/mL). These cross
    # compartments, so each is divided by the volume of the compartment whose
    # concentration it changes (eq 1: V_comp * dc/dt = sum of fluxes).
    f_im_as <- kim_as * AS_m
    f_ex_as <- kex_as * AS_c
    f_im_asl <- kim_asl * ASL_m
    f_ex_asl <- kex_asl * ASL_c
    f_im_aspoh <- kim_aspoh * ASpOH_m
    f_ex_aspoh <- kex_aspoh * ASpOH_c
    f_im_asooh <- kim_asooh * ASoOH_m
    f_ex_asooh <- kex_asooh * ASoOH_c
    f_im_aslpoh <- kim_aslpoh * ASLpOH_m
    f_ex_aslpoh <- kex_aslpoh * ASLpOH_c
    f_im_aslooh <- kim_aslooh * ASLoOH_m
    f_ex_aslooh <- kex_aslooh * ASLoOH_c

    # Extracellular medium (transport divided by v_med; chemical hydrolysis is
    # first order in concentration and needs no volume factor).
    d/dt(AS_m) <- (f_ex_as - f_im_as) / v_med + v_hyd_asl_m
    d/dt(ASL_m) <- (f_ex_asl - f_im_asl) / v_med - v_hyd_asl_m
    d/dt(ASpOH_m) <- (f_ex_aspoh - f_im_aspoh) / v_med + v_hyd_aslpoh_m
    d/dt(ASoOH_m) <- (f_ex_asooh - f_im_asooh) / v_med + v_hyd_aslooh_m
    d/dt(ASLpOH_m) <- (f_ex_aslpoh - f_im_aslpoh) / v_med - v_hyd_aslpoh_m
    d/dt(ASLoOH_m) <- (f_ex_aslooh - f_im_aslooh) / v_med - v_hyd_aslooh_m

    # Free intracellular pool (transport divided by v_cell; reactions already in
    # concentration-rate form).
    d/dt(AS_c) <- (f_im_as - f_ex_as) / v_cell - v_cyp_aspoh - v_cyp_asooh - v_ugt + v_hyd_asl_c - b_as
    d/dt(ASL_c) <- (f_im_asl - f_ex_asl) / v_cell - v_cyp_aslpoh - v_cyp_aslooh + v_ugt - v_hyd_asl_c - b_asl
    d/dt(ASpOH_c) <- (f_im_aspoh - f_ex_aspoh) / v_cell + v_cyp_aspoh + v_hyd_aslpoh_c - b_aspoh
    d/dt(ASoOH_c) <- (f_im_asooh - f_ex_asooh) / v_cell + v_cyp_asooh + v_hyd_aslooh_c - b_asooh
    d/dt(ASLpOH_c) <- (f_im_aslpoh - f_ex_aslpoh) / v_cell + v_cyp_aslpoh - v_hyd_aslpoh_c - b_aslpoh
    d/dt(ASLoOH_c) <- (f_im_aslooh - f_ex_aslooh) / v_cell + v_cyp_aslooh - v_hyd_aslooh_c - b_aslooh

    # Protein-bound intracellular pool.
    d/dt(AS_b) <- b_as
    d/dt(ASL_b) <- b_asl
    d/dt(ASpOH_b) <- b_aspoh
    d/dt(ASoOH_b) <- b_asooh
    d/dt(ASLpOH_b) <- b_aslpoh
    d/dt(ASLoOH_b) <- b_aslooh

    # Initial conditions: the dose sits in the medium; all intracellular pools
    # start empty (SBML initialConcentration).
    AS_m(0) <- AS_m0
    ASL_m(0) <- ASL_m0
  })
}
