Anderson_2023_glioblastoma_qsp <- function() {
  description <- paste(
    "QSP. Preclinical (mouse, KR158 orthotopic glioma). Anderson 2023",
    "tumor-immune systems-pharmacology model of glioblastoma (GBM) with",
    "three coupled ODE states: glioma cells, activated (CD3+) T cells and",
    "monocytic myeloid-derived suppressor cells (MDSCs). Glioma cells grow",
    "logistically and are killed by T cells; T cells are activated at a",
    "constant rate and stimulated by the tumor, inhibited by the",
    "PD-L1-PD-1 immune checkpoint (a saturating fraction in T and tumor",
    "cells) and suppressed by MDSCs; MDSCs are recruited by glioma-secreted",
    "CCL2/CCL7 chemokines and expand through a saturable Michaelis-Menten",
    "term. The model is treatment-free: no drug is administered. It was",
    "built to identify therapeutic targets, and the bifurcation analysis",
    "points to the tumor kill rate, PD-L1-PD-1 inhibition and MDSC",
    "suppression of T cells as the parameters whose modulation can drive",
    "the system to the tumor-free equilibrium. Deterministic: 13 parameters",
    "estimated by an Approximate Bayesian Computation (ABC) rejection",
    "method against murine imaging data; the source reports posterior",
    "distributions, not between-subject variance or a residual-error model,",
    "so no IIV or residual error is encoded. The typical-value parameters",
    "below are the posterior means of Table 2, which are the values the",
    "paper simulates as its mean trajectory in Fig. 5a.",
    sep = " "
  )
  reference <- paste(
    "Anderson HG, Takacs GP, Harris DC, Kuang Y, Harrison JK, Stepien TL",
    "(2023). Global stability and parameter analysis reinforce therapeutic",
    "targets of PD-L1-PD-1 and MDSCs for glioblastoma. J Math Biol 88, 10.",
    "doi:10.1007/s00285-023-02027-y. PMID: 38099947. PMCID: PMC10724342.",
    "Model equations from Eqs (1a-1c); typical-value parameters from the",
    "posterior means of Table 2; initial conditions from the Numerical",
    "simulations section; model structure cross-checked against the",
    "authors' deposited MATLAB code (GBMFunc.m,",
    "https://github.com/stepien-lab/glioma-Tcell-MDSC, v1.0.0).",
    sep = " "
  )
  vignette <- "Anderson_2023_glioblastoma_qsp"

  # The three states are paper-mechanistic cell populations, each an absolute
  # cell count in the glioma microenvironment; none maps onto a canonical PK
  # compartment role. Names are readable snake_case forms of the source's C
  # (glioma cells), T (activated T cells) and M (MDSCs).
  paper_specific_compartments <- c(
    "glioma",
    "tcell",
    "mdsc"
  )
  # Every structural parameter is a paper-specific immuno-oncology mechanism
  # constant of this tumor-immune system; none is a canonical PK/PD parameter.
  paper_specific_parameters <- c(
    "glioma0",
    "eta_kill",
    "a_tcell",
    "s_tcell",
    "ratio_pdl1_glioma_tcell",
    "r_mdsc",
    "d_tcell",
    "s_mdsc",
    "d_mdsc"
  )

  units <- list(
    time = "day",
    dosing = paste(
      "none (no drug is administered; the tumor is established as the",
      "glioma initial condition of 35,000 implanted cells, not as a dosing",
      "event)",
      sep = " "
    ),
    concentration = "cell (all three states are absolute cell counts)"
  )

  covariateData <- list()

  # What each ODE state holds. Verified against Eqs (1a-1c), Table 1 and the
  # Mathematical model narrative. All three are absolute cell counts in the
  # glioma microenvironment (the 2D immunofluorescence counts were converted
  # to whole 3D-tumor counts; Online Resource 1, Sect. 2.1).
  compartmentData <- list(
    glioma = list(
      analyte = "glioma (tumor) cells",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    tcell = list(
      analyte = "activated CD3+ T cells (CD4+ and CD8+)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    ),
    mdsc = list(
      analyte = "monocytic myeloid-derived suppressor cells (M-MDSCs)",
      units = "cell",
      specimen = "tumor",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (KR158B orthotopic glioma)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = paste(
      "High-grade murine glioma. CCR2(RFP/WT)/CX3CR1(GFP/WT) mice were",
      "orthotopically implanted with 35,000 KR158B glioma cells into the",
      "right cerebral hemisphere; 1-4 mice were euthanized at days 7, 13,",
      "20, 24, 27 and 34 and tumor, T cell and MDSC counts were quantified",
      "by immunofluorescence (Online Resource 1).",
      sep = " "
    ),
    dose_range = "No drug administered (treatment-free tumor-immune dynamics).",
    notes = paste(
      "Parameters were estimated by an ABC rejection method: 1 million",
      "13-parameter sets were sampled uniformly from literature-derived",
      "ranges (Table 1), ~44,000 were accepted against separate per-cell-type",
      "relative-error thresholds (RC = 0.75, RT = 0.72, RM = 0.78), and the",
      "smallest-25% subset produced the posterior summary statistics of",
      "Table 2. Cell counts come from 2D immunofluorescence sections",
      "converted to whole-tumor 3D counts assuming a spherical tumor at",
      "10^8 cells/cm^3 (Del Monte 2009); two strong glioma/MDSC outliers",
      "informed the carrying-capacity range but were excluded from the ABC.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Anderson 2023 tumor-immune GBM model. Time is in DAYS; all three
    # states are absolute cell counts.
    #
    # The 13 structural parameters are the POSTERIOR MEANS of Table 2 (the
    # "Mean" column). These are the values the paper simulates as its mean
    # trajectory in Fig. 5a (the red "fit solution" curve, produced from
    # meanparam in the deposited GBMnumsim.m). They are estimated (via ABC),
    # not fixed from the literature, so they are left as estimable typical
    # values on the natural scale -- the scale on which ABC sampled them
    # (uniform priors; Table 1 ranges). The model is deterministic: the
    # source reports no between-subject variance and no residual-error
    # magnitude, so no eta and no error model are encoded.
    #
    # glioma0 is the implanted tumor size and is fixed() because it is an
    # experimental setup constant, not an estimated quantity.
    # =====================================================================

    glioma0 <- fixed(35000) ; label("Implanted glioma cell count at t = 0 (cell)")                       # Numerical simulations: C(0) = 35,000 cells; Online Resource 1 Sect. 1.3 (3.5 x 10^4 KR158B cells)

    # --- Glioma cells (C), Eq (1a) ---
    kgrow_glioma <- 0.272                ; label("Glioma cell growth rate (1/day)")                           # Table 2 'lambda_C' mean = 0.272; Table 1 range 0.014-0.45 day-1
    popmax_glioma     <- 1.87e7               ; label("Carrying capacity of glioma cells (cell)")                  # Table 2 'Cmax' mean = 1.87 x 10^7; Table 1 range 4.057e6-4.14e7 cell
    eta_kill <- 1.84e-7              ; label("Kill rate of glioma cells by T cells (1/day/cell)")         # Table 2 'eta' mean = 1.84 x 10^-7; Table 1 eta = 1.1 x 10^-7 day-1 cell-1

    # --- T cells (T), Eq (1b) ---
    a_tcell   <- 2.48e6              ; label("T cell activation rate (cell/day)")                         # Table 2 'a_T' mean = 2.48 x 10^6; Table 1 range 5.25e2-1.18e6 cell day-1
    s_tcell   <- 5.73e6              ; label("Tumor-mediated T cell stimulation rate (1/day/cell)")       # Table 2 's_T' mean = 5.73 x 10^6; Table 1 range 1e5-1e7 day-1 cell-1
    slope_inhibition_pdl1_pd1    <- 0.223               ; label("T cell inhibition by PD-L1-PD-1 complex formation (1/cell^2)") # Table 2 'rho' mean = 0.223; combined non-identifiable constant (Eq 1b, Online Resource 1 Sect. 3.2)
    ratio_pdl1_glioma_tcell <- 37.5                ; label("PD-L1 expression in glioma cells vs. T cells (unitless)") # Table 2 'epsilon_C' mean = 37.5; Table 1 range 1-50
    r_mdsc    <- 2.85e-5             ; label("Suppression rate of T cells by MDSCs (1/day/cell)")         # Table 2 'r' mean = 2.85 x 10^-5; Table 1 range 1e-7-5e-5 day-1 cell-1
    d_tcell   <- 0.402               ; label("Death rate of T cells (1/day)")                             # Table 2 'd_T' mean = 0.402; Table 1 range 0.010-0.303 day-1

    # --- MDSCs (M), Eq (1c) ---
    s_mdsc     <- 0.0492             ; label("MDSC recruitment by CCL2/CCL7 per glioma cell (1/day)")     # Table 2 's_M' mean = 0.0492; Table 1 range 0.0123-0.0144 day-1
    vmax_mdsc_expansion <- 2.52e8             ; label("MDSC expansion coefficient (cell/day)")                     # Table 2 'alpha' mean = 2.52 x 10^8; Table 1 range 1.6e7-1.2e8 cell day-1
    q_mdsc     <- 5.09e10            ; label("Steepness coefficient of the MDSC production curve (cell)")  # Table 2 'q' mean = 5.09 x 10^10; Table 1 q = 10^10 cell
    d_mdsc     <- 0.258              ; label("Death rate of MDSCs (1/day)")                               # Table 2 'd_M' mean = 0.258; Table 1 d_M = 0.19 day-1
  })

  model({
    # ===================================================================
    # Tumor-immune dynamics, Eqs (1a-1c) of Anderson 2023. Verified line by
    # line against the deposited MATLAB model code (GBMFunc.m):
    #   dxdt(1) = lambdaC*C*(1-C/Cmax) - eta*T*C
    #   dxdt(2) = (aT + sT*T*C)/(1 + rho*T*(T + eC*C)) - r*T*M - dT*T
    #   dxdt(3) = sM*C + alpha*C/(q+C) - dM*M
    # ===================================================================

    # Glioma cells: logistic growth minus T-cell killing. Eq (1a).
    d/dt(glioma) <- kgrow_glioma * glioma * (1 - glioma / popmax_glioma) -
      eta_kill * tcell * glioma

    # T cells: constant activation plus tumor-driven stimulation, each
    # suppressed by the PD-L1-PD-1 checkpoint fraction, minus MDSC
    # suppression and natural death. Eq (1b). The quantity (tcell +
    # epsilon_c * glioma) characterizes free PD-L1 and tcell * (that) the
    # PD-L1-PD-1 complex, so the inhibition is the saturating fraction
    # 1 / (1 + rho_pd * tcell * (tcell + epsilon_c * glioma)).
    d/dt(tcell) <- (a_tcell + s_tcell * tcell * glioma) /
      (1 + slope_inhibition_pdl1_pd1 * tcell * (tcell + ratio_pdl1_glioma_tcell * glioma)) -
      r_mdsc * tcell * mdsc -
      d_tcell * tcell

    # MDSCs: chemokine recruitment proportional to glioma, saturable
    # splenic expansion, natural death. Eq (1c).
    d/dt(mdsc) <- s_mdsc * glioma +
      vmax_mdsc_expansion * glioma / (q_mdsc + glioma) -
      d_mdsc * mdsc

    # Initial conditions (Numerical simulations section): the tumor is
    # established with 35,000 implanted glioma cells; MDSCs are absent from
    # the brain before the tumor and activated T cells are initially
    # negligible.
    glioma(0) <- glioma0
    tcell(0) <- 0
    mdsc(0) <- 0

    # No residual-error model and no IIV: Anderson 2023 estimates a single
    # posterior over the population via ABC and reports distributions of
    # parameter values, not between-subject variance or a residual-error
    # magnitude for any of the three observed cell counts.
  })
}
