Gnanasekaran_2011_p2x3_mouse_qsp <- function() {
  description <- paste(
    "QSP. In vitro (mouse trigeminal sensory neurons in culture). Gnanasekaran",
    "2011 cyclic 10-state Markov kinetic model of P2X3 receptor operation",
    "evoked by the selective agonist alpha,beta-methylene ATP",
    "(alpha,beta-meATP). Three sequential agonist-binding steps on the",
    "resting branch (R, AR, A2R, A3R) lead to the open state A3Ro; a parallel",
    "desensitized branch (D, AD, A2D, A3D) ends in the rapidly desensitized",
    "state A3Df; vertical transitions link each resting state to its",
    "desensitized partner. The open-state fraction is the simulated",
    "membrane current. Rate constants for wild-type neurons in control",
    "conditions and after cholesterol depletion with methyl-beta-cyclodextrin",
    "(TRT_MBCD = 1; six of the 26 constants differ). The agonist enters as",
    "the time-varying applied concentration CONC_ABMEATP_MM. Time in",
    "seconds. Deterministic: no IIV and no residual error.",
    sep = " "
  )
  reference <- paste(
    "Gnanasekaran A, Sundukova M, van den Maagdenberg AMJM, Fabbretti E,",
    "Nistri A. Lipid rafts control P2X3 receptor distribution and function in",
    "trigeminal sensory neurons of a transgenic migraine mouse model.",
    "Mol Pain. 2011;7:77. doi:10.1186/1744-8069-7-77. PMCID: PMC3193817.",
    "Reaction scheme from Figure 5A; rate constants from Table 1.",
    sep = " "
  )
  vignette <- "Gnanasekaran_2011_p2x3_mouse_qsp"

  # Every state is a receptor conformation of the published reaction scheme
  # (Figure 5A); none maps onto a canonical PK compartment role. Each holds
  # the fraction of the receptor population in that conformation, so the ten
  # states sum to 1.
  paper_specific_compartments <- c(
    "rec_r",
    "rec_ar",
    "rec_a2r",
    "rec_a3r",
    "rec_a3ro",
    "rec_d",
    "rec_ad",
    "rec_a2d",
    "rec_a3d",
    "rec_a3df"
  )

  # The paper's own rate-constant symbols (Figure 5A, Table 1). The vertical
  # transitions d1-d5 / r1-r5 are written k_d1-k_d5 / k_r1-k_r5 because bare
  # d1 and d2 are the registered zero-order input durations. The _mbcd
  # names are the Table 1 '+ MbCD' column for the six constants that change.
  paper_specific_parameters <- c(
    "k1",
    "k2",
    "k3",
    "k4",
    "k4_mbcd",
    "l1",
    "l2",
    "l3",
    "l4",
    "m1",
    "m2",
    "m3",
    "m4",
    "n1",
    "n1_mbcd",
    "n2",
    "n2_mbcd",
    "n3",
    "n3_mbcd",
    "n4",
    "n4_mbcd",
    "k_d1",
    "k_d2",
    "k_d3",
    "k_d4",
    "k_d5",
    "k_d5_mbcd",
    "k_r1",
    "k_r2",
    "k_r3",
    "k_r4",
    "k_r5"
  )

  units <- list(
    time = "s",
    dosing = "(none -- the agonist is a time-varying covariate, not a dose)",
    concentration = "fraction of receptors (each state, and the open fraction fopen)"
  )

  covariateData <- list(
    CONC_ABMEATP_MM = list(
      description = paste(
        "Applied extracellular alpha,beta-methylene ATP concentration (mM)",
        "at the cell, as set by the rapid solution changer: 0.01 mM",
        "(10 uM) while the agonist flows, 0 during washout."
      ),
      units = "mM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying square-wave input; multiplies the six second-order",
        "binding constants k1-k3 and m1-m3 (mM^-1 s^-1). Supply a record at",
        "every switching time."
      ),
      source_name = "(alpha,beta-meATP, 10 uM, 2-s pulses; Drug application and Figure 5B-C)"
    ),
    TRT_MBCD = list(
      description = paste(
        "Cholesterol-depletion pretreatment: 1 = cells pretreated with",
        "methyl-beta-cyclodextrin (10 mM, 30 min); 0 = control."
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (control cells)",
      notes = paste(
        "Selects the Table 1 '+ MbCD' column for k4, n1, n2, n3, n4 and d5;",
        "the other 20 rate constants are the same in both columns."
      ),
      source_name = "(Table 1 column headers 'Control' and '+ MbCD')"
    )
  )

  compartmentData <- list(
    rec_r = list(
      analyte = "P2X3 receptor, resting unbound state R",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_ar = list(
      analyte = "P2X3 receptor, resting state with one bound agonist AR",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_a2r = list(
      analyte = "P2X3 receptor, resting state with two bound agonists A2R",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_a3r = list(
      analyte = "P2X3 receptor, fully bound closed state A3R",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_a3ro = list(
      analyte = "P2X3 receptor, fully bound open state A3Ro (carries the current)",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_d = list(
      analyte = "P2X3 receptor, desensitized unbound state D",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_ad = list(
      analyte = "P2X3 receptor, desensitized state with one bound agonist AD",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_a2d = list(
      analyte = "P2X3 receptor, desensitized state with two bound agonists A2D",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_a3d = list(
      analyte = "P2X3 receptor, slowly desensitized fully bound state A3D",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    ),
    rec_a3df = list(
      analyte = "P2X3 receptor, rapidly desensitized fully bound state A3Df",
      units = "fraction of receptors",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro (mouse trigeminal sensory neurons in culture)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "Wild-type mouse trigeminal ganglion neurons in primary culture,",
      "whole-cell voltage clamp at -60 mV. Only the wild-type currents were",
      "simulated; knock-in (CaV2.1 R192Q, familial hemiplegic migraine type",
      "1) neurons changed comparably after methyl-beta-cyclodextrin."
    ),
    dose_range = paste(
      "alpha,beta-meATP 10 uM applied for 2 s by rapid solution changer,",
      "paired pulses separated by 30 s; methyl-beta-cyclodextrin 10 mM for",
      "30 min before recording."
    ),
    notes = paste(
      "Rate constants adapted from the rat dorsal root ganglion P2X3 model of",
      "Sokolova et al. 2006 and optimised by hand (in-house Delphi program)",
      "to reproduce the peak amplitude, onset, fast and slow desensitization",
      "time constants and 30-s paired-pulse recovery of the wild-type",
      "currents (WT patch-clamp n = 7-33 cells per measure, Figures 3-4).",
      "No estimation uncertainty is reported."
    )
  )

  ini({
    # All 26 rate constants are the Table 1 values ('Control' column, and
    # the '+ MbCD' column for the six that change). They were set by manual
    # optimisation with no uncertainty reported, so every value is fixed.
    # Second-order binding constants are mM^-1 s^-1; all others are s^-1.

    # --- Resting branch: agonist binding (k) and unbinding (l), Figure 5A top row
    k1 <- fixed(24000) ; label("Binding R -> AR, k1 (1/mM/s)")  # Table 1 k1 = 24000 mM-1 s-1 (both columns)
    l1 <- fixed(15) ; label("Unbinding AR -> R, l1 (1/s)")  # Table 1 l1 = 15 s-1 (both columns)
    k2 <- fixed(16000) ; label("Binding AR -> A2R, k2 (1/mM/s)")  # Table 1 k2 = 16000 mM-1 s-1 (both columns)
    l2 <- fixed(30) ; label("Unbinding A2R -> AR, l2 (1/s)")  # Table 1 l2 = 30 s-1 (both columns)
    k3 <- fixed(8000) ; label("Binding A2R -> A3R, k3 (1/mM/s)")  # Table 1 k3 = 8000 mM-1 s-1 (both columns)
    l3 <- fixed(45) ; label("Unbinding A3R -> A2R, l3 (1/s)")  # Table 1 l3 = 45 s-1 (both columns)

    # --- Gating of the fully bound receptor, Figure 5A top row right
    k4 <- fixed(75) ; label("Opening A3R -> A3Ro, k4, control (1/s)")  # Table 1 k4 Control = 75 s-1
    k4_mbcd <- fixed(40) ; label("Opening A3R -> A3Ro, k4, after MbCD (1/s)")  # Table 1 k4 + MbCD = 40 s-1
    l4 <- fixed(10) ; label("Closing A3Ro -> A3R, l4 (1/s)")  # Table 1 l4 = 10 s-1 (both columns)

    # --- Desensitized branch: agonist binding (m) and unbinding (n), Figure 5A bottom row
    m1 <- fixed(24000) ; label("Binding D -> AD, m1 (1/mM/s)")  # Table 1 m1 = 24000 mM-1 s-1 (both columns)
    n1 <- fixed(0.01) ; label("Unbinding AD -> D, n1, control (1/s)")  # Table 1 n1 Control = 0.01 s-1
    n1_mbcd <- fixed(0.019) ; label("Unbinding AD -> D, n1, after MbCD (1/s)")  # Table 1 n1 + MbCD = 0.019 s-1
    m2 <- fixed(16000) ; label("Binding AD -> A2D, m2 (1/mM/s)")  # Table 1 m2 = 16000 mM-1 s-1 (both columns)
    n2 <- fixed(0.02) ; label("Unbinding A2D -> AD, n2, control (1/s)")  # Table 1 n2 Control = 0.02 s-1
    n2_mbcd <- fixed(0.038) ; label("Unbinding A2D -> AD, n2, after MbCD (1/s)")  # Table 1 n2 + MbCD = 0.038 s-1
    m3 <- fixed(8000) ; label("Binding A2D -> A3D, m3 (1/mM/s)")  # Table 1 m3 = 8000 mM-1 s-1 (both columns)
    n3 <- fixed(0.03) ; label("Unbinding A3D -> A2D, n3, control (1/s)")  # Table 1 n3 Control = 0.03 s-1
    n3_mbcd <- fixed(0.057) ; label("Unbinding A3D -> A2D, n3, after MbCD (1/s)")  # Table 1 n3 + MbCD = 0.057 s-1
    m4 <- fixed(0.001) ; label("Transition A3D -> A3Df, m4 (1/s)")  # Table 1 m4 = 0.001 s-1 (both columns)
    n4 <- fixed(0.44) ; label("Transition A3Df -> A3D, n4, control (1/s)")  # Table 1 n4 Control = 0.44 s-1
    n4_mbcd <- fixed(0.68) ; label("Transition A3Df -> A3D, n4, after MbCD (1/s)")  # Table 1 n4 + MbCD = 0.68 s-1

    # --- Vertical transitions: desensitization d (down) and resensitization r (up), Figure 5A
    k_d1 <- fixed(0.00001) ; label("Desensitization R -> D, d1 (1/s)")  # Table 1 d1 = 0.00001 s-1 (both columns)
    k_r1 <- fixed(10) ; label("Resensitization D -> R, r1 (1/s)")  # Table 1 r1 = 10 s-1 (both columns)
    k_d2 <- fixed(0.12) ; label("Desensitization AR -> AD, d2 (1/s)")  # Table 1 d2 = 0.12 s-1 (both columns)
    k_r2 <- fixed(0.00001) ; label("Resensitization AD -> AR, r2 (1/s)")  # Table 1 r2 = 0.00001 s-1 (both columns)
    k_d3 <- fixed(0.00001) ; label("Desensitization A2R -> A2D, d3 (1/s)")  # Table 1 d3 = 0.00001 s-1 (both columns)
    k_r3 <- fixed(0.00001) ; label("Resensitization A2D -> A2R, r3 (1/s)")  # Table 1 r3 = 0.00001 s-1 (both columns)
    k_d4 <- fixed(0.00001) ; label("Desensitization A3R -> A3D, d4 (1/s)")  # Table 1 d4 = 0.00001 s-1 (both columns)
    k_r4 <- fixed(0.00001) ; label("Resensitization A3D -> A3R, r4 (1/s)")  # Table 1 r4 = 0.00001 s-1 (both columns)
    k_d5 <- fixed(9.0) ; label("Desensitization A3Ro -> A3Df, d5, control (1/s)")  # Table 1 d5 Control = 9.0 s-1
    k_d5_mbcd <- fixed(13.0) ; label("Desensitization A3Ro -> A3Df, d5, after MbCD (1/s)")  # Table 1 d5 + MbCD = 13.0 s-1
    k_r5 <- fixed(1.1) ; label("Resensitization A3Df -> A3Ro, r5 (1/s)")  # Table 1 r5 = 1.1 s-1 (both columns)
  })
  model({
    # Applied agonist concentration (mM).
    conc_ag <- CONC_ABMEATP_MM

    # Table 1 column selected by the cholesterol-depletion pretreatment.
    k4_i <- k4 * (1 - TRT_MBCD) + k4_mbcd * TRT_MBCD
    n1_i <- n1 * (1 - TRT_MBCD) + n1_mbcd * TRT_MBCD
    n2_i <- n2 * (1 - TRT_MBCD) + n2_mbcd * TRT_MBCD
    n3_i <- n3 * (1 - TRT_MBCD) + n3_mbcd * TRT_MBCD
    n4_i <- n4 * (1 - TRT_MBCD) + n4_mbcd * TRT_MBCD
    k_d5_i <- k_d5 * (1 - TRT_MBCD) + k_d5_mbcd * TRT_MBCD

    # Every receptor starts in the resting unbound state.
    rec_r(0) <- 1

    # Figure 5A. Top row R <-> AR <-> A2R <-> A3R <-> A3Ro (forward k,
    # reverse l); bottom row D <-> AD <-> A2D <-> A3D <-> A3Df (forward m,
    # reverse n); vertical transitions down d, up r. The binding constants
    # k1-k3 and m1-m3 already carry the 3:2:1 statistical factors (Table 1
    # 24000 / 16000 / 8000), as l1-l3 carry 1:2:3, so each step is a single
    # mass-action term.
    d/dt(rec_r) <- -k1 * conc_ag * rec_r + l1 * rec_ar - k_d1 * rec_r + k_r1 * rec_d
    d/dt(rec_ar) <- k1 * conc_ag * rec_r - l1 * rec_ar - k2 * conc_ag * rec_ar + l2 * rec_a2r -
      k_d2 * rec_ar + k_r2 * rec_ad
    d/dt(rec_a2r) <- k2 * conc_ag * rec_ar - l2 * rec_a2r - k3 * conc_ag * rec_a2r + l3 * rec_a3r -
      k_d3 * rec_a2r + k_r3 * rec_a2d
    d/dt(rec_a3r) <- k3 * conc_ag * rec_a2r - l3 * rec_a3r - k4_i * rec_a3r + l4 * rec_a3ro -
      k_d4 * rec_a3r + k_r4 * rec_a3d
    d/dt(rec_a3ro) <- k4_i * rec_a3r - l4 * rec_a3ro - k_d5_i * rec_a3ro + k_r5 * rec_a3df
    d/dt(rec_d) <- -m1 * conc_ag * rec_d + n1_i * rec_ad + k_d1 * rec_r - k_r1 * rec_d
    d/dt(rec_ad) <- m1 * conc_ag * rec_d - n1_i * rec_ad - m2 * conc_ag * rec_ad + n2_i * rec_a2d +
      k_d2 * rec_ar - k_r2 * rec_ad
    d/dt(rec_a2d) <- m2 * conc_ag * rec_ad - n2_i * rec_a2d - m3 * conc_ag * rec_a2d + n3_i * rec_a3d +
      k_d3 * rec_a2r - k_r3 * rec_a2d
    d/dt(rec_a3d) <- m3 * conc_ag * rec_a2d - n3_i * rec_a3d - m4 * rec_a3d + n4_i * rec_a3df +
      k_d4 * rec_a3r - k_r4 * rec_a3d
    d/dt(rec_a3df) <- m4 * rec_a3d - n4_i * rec_a3df + k_d5_i * rec_a3ro - k_r5 * rec_a3df

    # Fraction of receptors open: the simulated current (Figure 5B-C
    # 'fraction of active receptors').
    fopen <- rec_a3ro
  })
}
