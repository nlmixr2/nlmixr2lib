Fiandaca_2026_trail_qsp <- function() {
  description <- paste(
    "QSP. In vitro (HeLa IC-RP human cervical cancer cell line). Mechanistic",
    "10-ODE model of the TRAIL-induced extrinsic apoptosis pathway with",
    "c-FLIP-mediated control of initiator caspase-8 activation (Fiandaca et al.",
    "2026). Describes cooperative TRAIL binding to trimeric death receptors (R)",
    "to form complex Z0, recruitment of two procaspase-8 (pC8) molecules to",
    "form the DISC complex Z1, dual c-FLIP regulation (competitive sequestration",
    "of Z0 into anti-apoptotic complex Z3 and modification of Z1 into weakly",
    "pro-apoptotic complex Z2), active caspase-8 (C8) generation with saturable",
    "degradation, and cleavage of the IC-RP FRET biosensor. ODEs are scaled from",
    "the paper's dimensionless time (t_hat = K1 * t) to actual time in minutes",
    "via k1_scale so all tabulated parameters retain their published values.",
    "Dosing adds initial TRAIL molecules to the trail state (750, 1500, or 3000",
    "molecules for 25, 50, or 100 ng/mL). Deterministic single-cell model (no",
    "IIV or residual error); the five cell-specific parameters (alpha0_c8,",
    "alpha1_c8, kdeg_c8, pc80, flip0) default to Table 1 reference values and",
    "can be varied per virtual cell."
  )
  reference <- paste(
    "Fiandaca G, Pere M, Bonhomme K, Chaves M, Roux J.",
    "Drug-tolerant persisters to TRAIL emerge from a dose-dependent surface",
    "in a cell-state continuum of sensitivity.",
    "NPJ Syst Biol Appl. 2026;12:188.",
    "doi:10.1038/s41540-026-00782-4.",
    "Model equations: Eq. (2)-(3); parameters and initial conditions: Table 1",
    "and Supplementary Information Code (Figure_2.m, common_parameters.mat).",
    "Single-cell experimental FRET data originate from Roux et al. (2015)",
    "Mol Syst Biol 11:803.",
    sep = " "
  )
  vignette <- "Fiandaca_2026_trail_qsp"

  units <- list(
    time = "min",
    dosing = "molecules (initial TRAIL molecules added to trail: 750, 1500, or 3000 for 25, 50, or 100 ng/mL)",
    concentration = "molecules (molecular copy numbers per cell; fret is in arbitrary FRET reporter units)"
  )

  # buildModelDb() auto-detects only `depot` and `central`; declare the TRAIL
  # dosing state explicitly so users dose TRAIL molecules into `trail`.
  dosing <- "trail"

  covariateData <- list()

  paper_specific_compartments <- c(
    "trail",
    "receptor",
    "disc_z0",
    "disc_z1",
    "disc_z2",
    "disc_z3",
    "pc8",
    "flip",
    "c8",
    "fret"
  )

  paper_specific_parameters <- c("ratio_kon_pc8_trail", "ratio_kon_flip_trail", "kcleave_fret")

  compartmentData <- list(
    trail = list(
      analyte = "TRAIL (TNF-related apoptosis-inducing ligand)",
      units = "molecules",
      specimen = "culture medium",
      verified = TRUE
    ),
    receptor = list(
      analyte = "TRAIL death receptor (R)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    disc_z0 = list(
      analyte = "TRAIL-receptor trimer complex (Z0)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    disc_z1 = list(
      analyte = "DISC complex with two procaspase-8 molecules (Z1)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    disc_z2 = list(
      analyte = "c-FLIP-modified DISC complex (Z2)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    disc_z3 = list(
      analyte = "c-FLIP-sequestered TRAIL-receptor complex (Z3)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    pc8 = list(
      analyte = "procaspase-8 (pC8)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    flip = list(
      analyte = "c-FLIP (FLIP)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    c8 = list(
      analyte = "active caspase-8 (C8)",
      units = "molecules",
      specimen = "not applicable",
      verified = TRUE
    ),
    fret = list(
      analyte = "cleaved IC-RP FRET caspase-8 activity reporter (FRET)",
      units = "FRET units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (HeLa IC-RP human cervical cancer cell line)",
    n_subjects = 1324L,
    n_studies = 1L,
    disease_state = "Clonal HeLa IC-RP human cervical adenocarcinoma cells expressing an initiator-caspase FRET reporter",
    dose_range = "25, 50, and 100 ng/mL TRAIL (corresponding to 750, 1500, and 3000 molecules per cell)",
    notes = paste(
      "Single-cell FRET trajectories over a 10 h (600 min) observation window",
      "sampled every 5 min, reused from Roux et al. (2015) Mol Syst Biol 11:803.",
      "Total n = 1324 fitted single-cell trajectories across 3 TRAIL doses:",
      "25 ng/mL (177 sensitive, 150 tolerant; 54.1% sensitive),",
      "50 ng/mL (300 sensitive, 114 tolerant; 72.5% sensitive), and",
      "100 ng/mL (518 sensitive, 65 tolerant; 88.9% sensitive).",
      "Nine pathway constants and two initial conditions were fixed across all",
      "cells; five cell-specific parameters (alpha0_c8, alpha1_c8, kdeg_c8,",
      "pc80, flip0) were fitted individually to each cell by constrained least",
      "squares (MATLAB fmincon). No population-level random effects or residual",
      "error variance are estimated.",
      sep = " "
    )
  )

  ini({
    # -----------------------------------------------------------------------
    # Shared pathway constants fixed across all cells (Calibration 1).
    # Values are full double precision from the authors' Supplement 2 MATLAB
    # deposit (Figure_2.m and common_parameters.mat), which round identically
    # to Table 1 of the main text.
    # -----------------------------------------------------------------------
    kon_trail_receptor <- fixed(0.007325300696406)
    label("Time-rescaling TRAIL-receptor binding constant K1 (1/min)") # Table 1 'K1' = 7.3e-3 min^-1; Supplement 2 Figure_2.m K1 = 0.007325300696406
    kd_trail_receptor <- fixed(33.28076739673708)
    label("TRAIL-receptor dissociation ratio K1_hat = K1_bar/K1 (unitless)") # Table 1 'K1_hat' = 33.28; Supplement 2 common_parameters.mat[1]
    kd_pc8_disc <- fixed(119.47849381486571)
    label("Z1/Z2 complex dissociation constant K2_hat = K2_bar/K2 (molecules^2)") # Table 1 'K2_hat' = 119.48 #^2; Supplement 2 common_parameters.mat[2]
    kd_flip_receptor <- fixed(26.04512966131379)
    label("Z3 complex dissociation constant K3_hat = K3_bar/K3 (molecules^3)") # Table 1 'K3_hat' = 26.05 #^3; Supplement 2 common_parameters.mat[3]
    ratio_kon_pc8_trail <- fixed(4.969178117978374)
    label("Relative pC8/FLIP-to-DISC forward binding ratio K4_hat = K2/K1 (1/molecules^2)") # Table 1 'K4_hat' = 4.97 #^-2; Supplement 2 common_parameters.mat[4]
    ratio_kon_flip_trail <- fixed(0.004366149794307581)
    label("Relative FLIP-to-Z0 forward binding ratio K5_hat = K3/K1 (1/molecules^3)") # Table 1 'K5_hat' = 4.4e-3 #^-3; Supplement 2 common_parameters.mat[5]
    ec50_receptor_binding_cubed <- fixed(50.49954235229017)
    label("Cooperative TRAIL-receptor binding half-saturation constant alpha_R (molecules^3)") # Table 1 'alpha_R' = 50.5 # (enters as alpha_R + R^3); Supplement 2 common_parameters.mat[6] 'alphaR_3'
    km_deg_c8 <- fixed(8.49056603773585)
    label("Saturable caspase-8 degradation half-saturation constant alpha_C8 (molecules)") # Table 1 'alpha_C8' = 8.49 #; Supplement 2 common_parameters.mat[7]
    kcleave_fret <- fixed(0.00030046)
    label("Dimensionless-time FRET cleavage rate constant alpha_2 (unitless)") # Table 1 'alpha_2' = 3e-4; Supplement 2 common_parameters.mat[8] 'K_FRET'

    # -----------------------------------------------------------------------
    # Fixed initial molecular counts shared across all cells (Table 1; Ref. 20)
    # -----------------------------------------------------------------------
    rbase_receptor <- fixed(32000)
    label("Initial TRAIL death receptor count R(0), from Roux 2015 (molecules)") # Table 1 'R(0)' = 3.2e4 #; Supplement 2 Figure_2.m R0 = 32000
    rbase_c8 <- fixed(30)
    label("Initial active caspase-8 count C8(0), from Roux 2015 (molecules)") # Table 1 'C8(0)' = 30 #; Supplement 2 Figure_2.m C80 = 30

    # -----------------------------------------------------------------------
    # Cell-specific parameters fitted individually per cell (Eq. 4).
    # Defaults are the Table 1 reference values (not wrapped in fixed() so
    # users can replace them per virtual cell). In Supplement 2 single-cell
    # fits and sampling.mat, these span:
    #   alpha0_c8 in [531.29, 649.35]
    #   alpha1_c8 in [2.0743, 2.5352]
    #   kdeg_c8   in [1245.35, 1522.09]
    #   pc80      in [50000, 450000]
    #   flip0     in [3333.33, 40000]
    # -----------------------------------------------------------------------
    kact_c8_disc <- 562
    label("Dimensionless-time direct caspase-8 activation rate from Z1, alpha_0 (unitless)") # Table 1 'alpha_0' = 5.62e2 (initial guess, Calibration 1)
    kact_c8_disc_flip <- 2.195
    label("Dimensionless-time FLIP-modulated caspase-8 activation rate from Z2, alpha_1 (unitless)") # Table 1 'alpha_1' = 2.195 (initial guess, Calibration 1)
    kdeg_c8 <- 1150
    label("Dimensionless-time maximal saturable caspase-8 degradation flux K_deg (molecules)") # Table 1 'K_deg' = 1.15e3 # (initial guess, Calibration 1)
    rbase_pc8 <- 150000
    label("Initial procaspase-8 molecule count pC8(0) (molecules)") # Table 1 'pC8(0)' = 1.5e5 # (initial guess)
    rbase_flip <- 10000
    label("Initial c-FLIP molecule count FLIP(0) (molecules)") # Table 1 'FLIP(0)' = 1e4 # (initial guess)
  })

  model({
    # -----------------------------------------------------------------------
    # 1. Initial conditions (Table 1; Supplement 2 Figure_2.m IC_0).
    #    TRAIL (trail) is dosed at t = 0 via the event table (750, 1500, or
    #    3000 molecules for 25, 50, or 100 ng/mL). All DISC complexes (Z0-Z3)
    #    and FRET start at 0.
    # -----------------------------------------------------------------------
    receptor(0) <- rbase_receptor
    pc8(0) <- rbase_pc8
    flip(0) <- rbase_flip
    c8(0) <- rbase_c8

    # -----------------------------------------------------------------------
    # 2. Flux terms in dimensionless time t_hat = K1 * t (Eq. 2; Figure_2.m).
    #    Note on dimensionality: in the paper and deposited code, Z1 + FLIP
    #    <-> Z2 reuses k4_hat (units 1/molecules^2) and k2_hat (molecules^2)
    #    from Z0 + 2*pC8 <-> Z1 rather than introducing separate 1:1 constants;
    #    reproduced verbatim to match published fits.
    # -----------------------------------------------------------------------
    tr_bind <- trail * receptor^3 / (ec50_receptor_binding_cubed + receptor^3)
    tr_unbind <- kd_trail_receptor * disc_z0
    z1_form <- ratio_kon_pc8_trail * disc_z0 * pc8^2
    z1_dissoc <- kd_pc8_disc * ratio_kon_pc8_trail * disc_z1
    z2_form <- ratio_kon_pc8_trail * disc_z1 * flip
    z2_dissoc <- kd_pc8_disc * ratio_kon_pc8_trail * disc_z2
    z3_form <- ratio_kon_flip_trail * disc_z0 * flip^3
    z3_dissoc <- kd_flip_receptor * ratio_kon_flip_trail * disc_z3
    c8_act_z1 <- kact_c8_disc * disc_z1
    c8_act_z2 <- kact_c8_disc_flip * disc_z2
    c8_deg <- kdeg_c8 * c8 / (km_deg_c8 + c8)
    fret_cleave <- kcleave_fret * c8

    # -----------------------------------------------------------------------
    # 3. ODE system in actual time t (min), using d/dt = K1 * d/dt_hat
    #    (Eq. 2 and Table 1 footnote: t = t_hat / K1).
    # -----------------------------------------------------------------------
    d/dt(trail) <- kon_trail_receptor * (-tr_bind + tr_unbind)
    d/dt(receptor) <- kon_trail_receptor * (-3 * tr_bind + 3 * tr_unbind)
    d/dt(disc_z0) <- kon_trail_receptor * (tr_bind - tr_unbind - z3_form + z3_dissoc -
      z1_form + z1_dissoc + c8_act_z1)
    d/dt(disc_z1) <- kon_trail_receptor * (z1_form - z1_dissoc - z2_form + z2_dissoc -
      c8_act_z1)
    d/dt(disc_z2) <- kon_trail_receptor * (z2_form - z2_dissoc - c8_act_z2)
    d/dt(disc_z3) <- kon_trail_receptor * (z3_form - z3_dissoc)
    d/dt(pc8) <- kon_trail_receptor * (-2 * z1_form + 2 * z1_dissoc)
    d/dt(flip) <- kon_trail_receptor * (-3 * z3_form + 3 * z3_dissoc - z2_form + z2_dissoc)
    d/dt(c8) <- kon_trail_receptor * (c8_act_z1 + c8_act_z2 - c8_deg - fret_cleave)
    d/dt(fret) <- kon_trail_receptor * fret_cleave

    # -----------------------------------------------------------------------
    # 4. Derived observables: FRET signal and its rate of change in both
    #    dimensionless time (dFRET_dt_hat, matching Eq. 5-7 and Figure 4) and
    #    actual minutes (dFRET_dt).
    # -----------------------------------------------------------------------
    FRET <- fret
    dFRET_dt_hat <- fret_cleave
    dFRET_dt <- kon_trail_receptor * fret_cleave
  })
}
