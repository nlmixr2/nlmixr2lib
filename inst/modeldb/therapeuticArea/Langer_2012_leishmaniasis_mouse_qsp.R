Langer_2012_leishmaniasis_mouse_qsp <- function() {
  description <- "QSP. Preclinical (mouse, BALB/c). Untreated disease-progression model of cutaneous Leishmania amazonensis infection in BALB/c mice, written in the General Mass Action power-law (GMA-PL) formalism. Four normalized states -- parasite load (parasites), antigen-specific lymphocyte proliferation stimulation index (lymphoprolif), and the specific serum IgG1 (igg1) and IgG2a (igg2a) antibody levels -- each have one power-law synthesis flux and one power-law loss flux (rate constants gamma1-gamma8, kinetic orders g1-g14). Parasite growth depends on the parasite load through the non-integer kinetic order g1; parasite loss is first order in parasites and is stimulated by lymphocyte proliferation (g3) and IgG2a (g4); lymphocyte proliferation is driven by parasites (g5) and itself (g6) and lost in proportion to parasites (g7); IgG1 and IgG2a are both driven by lymphocyte proliferation (g9, g12) and inhibit each other's synthesis (negative g10, g13). Time is in weeks after a subcutaneous footpad inoculation of 1e3 promastigotes; the fit covers the first 24 weeks. No drug is modelled: the paper uses parameter scans (raising g1, g6 or gamma2) as stand-ins for therapy, which users reproduce by overriding the corresponding ini() value."
  reference <- paste(
    "Langer BM, Pou-Barreto C, Gonzalez-Alcon C, Valladares B, Wimmer B,",
    "Torres NV. (2012). Modeling of leishmaniasis infection dynamics: novel",
    "application to the design of effective therapies. BMC Syst Biol 6:1.",
    "doi:10.1186/1752-0509-6-1."
  )
  vignette <- "Langer_2012_leishmaniasis_mouse_qsp"

  # The parasite burden uses the canonical `parasites` state. The three host
  # immune states are paper-mechanistic GMA-PL variables with no canonical
  # analogue: `lymphoprolif` is an ex-vivo antigen-stimulated splenocyte
  # proliferation stimulation index (not a Friberg `prol` cell pool), and
  # `igg1` / `igg2a` are antigen-specific ELISA antibody signals (not the
  # endogenous total-IgG FcRn turnover pool `igg`).
  paper_specific_compartments <- c("lymphoprolif", "igg1", "igg2a")

  paper_specific_parameters <- c(
    "order_synthesis_parasites",
    "order_synthesis_igg1_igg2a",
    "order_loss_igg1",
    "order_synthesis_igg2a_lymphoprolif",
    "order_synthesis_igg2a_igg1",
    "order_loss_igg2a",
    "order_loss_parasites",
    "order_loss_parasites_lymphoprolif",
    "order_loss_parasites_igg2a",
    "order_synthesis_lymphoprolif_parasites",
    "order_synthesis_lymphoprolif",
    "order_loss_lymphoprolif_parasites",
    "order_loss_lymphoprolif",
    "order_synthesis_igg1_lymphoprolif",
    "ksyn_lymphoprolif",
    "k_loss_lymphoprolif",
    "ksyn_igg1",
    "k_loss_igg1",
    "ksyn_igg2a",
    "k_loss_igg2a",
    "igg1_0",
    "igg2a_0",
    "lymphoprolif0",
    "parasites0",
    "k_loss_parasites"
  )
  units <- list(
    time = "week",
    dosing = "n/a (no drug is administered; the infection is set by the parasites(0) initial condition)",
    concentration = "dimensionless (each state is normalized; see compartmentData)"
  )

  compartmentData <- list(
    parasites = list(
      analyte = "Leishmania amazonensis parasite load (limiting-dilution assay, parasites per gram of infected tissue)",
      units = "dimensionless; normalized to the mean parasite load of the infected group (Langer 2012 Results, 'Mathematical Model')",
      specimen = "tissue",
      verified = TRUE
    ),
    lymphoprolif = list(
      analyte = "Antigen-specific splenocyte proliferation stimulation index (SRB assay, Langer 2012 equation 4)",
      units = "dimensionless; normalized to the uninfected control group",
      specimen = "tissue",
      verified = TRUE
    ),
    igg1 = list(
      analyte = "Anti-L. amazonensis soluble-antigen IgG1 (indirect ELISA)",
      units = "dimensionless; normalized to the uninfected control group",
      specimen = "serum",
      verified = TRUE
    ),
    igg2a = list(
      analyte = "Anti-L. amazonensis soluble-antigen IgG2a (indirect ELISA)",
      units = "dimensionless; normalized to the uninfected control group",
      specimen = "serum",
      verified = TRUE
    )
  )

  # No subject-level covariates; the model was fitted to group-mean time
  # courses with a genetic algorithm (no IIV, no residual-error model).
  covariateData <- list()

  population <- list(
    species = "mouse (BALB/c)",
    n_subjects = "20 BALB/c mice infected with 1e3 promastigotes (8 followed for IgG1/IgG2a every 2 weeks; 4 sacrificed at each of weeks 8, 16 and 24 for parasite load and lymphocyte proliferation), plus uninfected control groups for normalization",
    n_studies = 1L,
    age_range = "6-8 weeks old at infection",
    disease_state = "Cutaneous leishmaniasis: Leishmania amazonensis (strain MPRO/BR/77/LTB0016) stationary-phase promastigotes injected subcutaneously into the right hind footpad (tarsus)",
    dose_range = "Inoculum 1e3 promastigotes (model fit); 1e6 promastigotes in the validation experiment",
    regions = "Spain (Universidad de La Laguna, Tenerife)",
    notes = "Langer 2012 Methods 'Mice' and 'Parasites and experimental infection of mice'. Sex not reported."
  )

  ini({
    # ==================================================================
    # Rate constants gamma_j -- the numerical coefficients of Langer 2012
    # equation 2 (final GA estimates; objective function 0.0517). Flux
    # numbering follows Figure 1: V1/V2 parasite synthesis/loss, V3/V4
    # lymphocyte proliferation synthesis/loss, V5/V6 IgG1, V7/V8 IgG2a.
    # The paper reports no standard errors for any estimate.
    # ==================================================================
    ksyn_parasites <- 0.1688
    label("Parasite synthesis (multiplication) rate constant gamma1 (1/week)") # Eq 2, dX1/dt term 1
    k_loss_parasites <- 0.0432
    label("Parasite loss (degradation) rate constant gamma2 (1/week)") # Eq 2, dX1/dt term 2; Fig 6B legend '0.043'
    ksyn_lymphoprolif <- 7.7353
    label("Lymphocyte proliferation synthesis rate constant gamma3 (1/week)") # Eq 2, dX2/dt term 1
    k_loss_lymphoprolif <- 6.7737
    label("Lymphocyte proliferation loss rate constant gamma4 (1/week)") # Eq 2, dX2/dt term 2
    ksyn_igg1 <- 6.7417
    label("IgG1 synthesis rate constant gamma5 (1/week)") # Eq 2, dX3/dt term 1
    k_loss_igg1 <- 8.3122
    label("IgG1 loss rate constant gamma6 (1/week)") # Eq 2, dX3/dt term 2
    ksyn_igg2a <- 4.3688
    label("IgG2a synthesis rate constant gamma7 (1/week)") # Eq 2, dX4/dt term 1
    k_loss_igg2a <- 5.7547
    label("IgG2a loss rate constant gamma8 (1/week)") # Eq 2, dX4/dt term 2

    # ==================================================================
    # Kinetic orders g_k -- the exponents of Langer 2012 equation 2. The
    # four outflow self-orders g2, g8, g11 and g14 were set to 1 before
    # fitting (Methods 'Parameter estimation').
    # ==================================================================
    order_synthesis_parasites <- 0.5334
    label("Kinetic order of parasites on parasite synthesis V1 (unitless)") # Eq 2, X1^0.5334; Results '0.53'
    order_loss_parasites <- fixed(1)
    label("Kinetic order of parasites on parasite loss V2 (unitless)") # Methods 'Parameter estimation': set to 1
    order_loss_parasites_lymphoprolif <- 0.0463
    label("Kinetic order of lymphocyte proliferation on parasite loss V2 (unitless)") # Eq 2, X2^0.0463
    order_loss_parasites_igg2a <- 0.081
    label("Kinetic order of IgG2a on parasite loss V2 (unitless)") # Eq 2, X4^0.081
    order_synthesis_lymphoprolif_parasites <- 1.4571
    label("Kinetic order of parasites on lymphocyte proliferation synthesis V3 (unitless)") # Eq 2, X1^1.4571
    order_synthesis_lymphoprolif <- 0.0227
    label("Kinetic order of lymphocyte proliferation on its own synthesis V3 (unitless)") # Eq 2, X2^0.0227; Fig 5 legend '0.022'
    order_loss_lymphoprolif_parasites <- 1.0049
    label("Kinetic order of parasites on lymphocyte proliferation loss V4 (unitless)") # Eq 2, X1^1.0049
    order_loss_lymphoprolif <- fixed(1)
    label("Kinetic order of lymphocyte proliferation on its own loss V4 (unitless)") # Methods 'Parameter estimation': set to 1
    order_synthesis_igg1_lymphoprolif <- 1.8413
    label("Kinetic order of lymphocyte proliferation on IgG1 synthesis V5 (unitless)") # Eq 2, X2^1.8413
    order_synthesis_igg1_igg2a <- -0.0456
    label("Kinetic order of IgG2a on IgG1 synthesis V5, negative = inhibition (unitless)") # Eq 2, X4^-0.0456
    order_loss_igg1 <- fixed(1)
    label("Kinetic order of IgG1 on its own loss V6 (unitless)") # Methods 'Parameter estimation': set to 1
    order_synthesis_igg2a_lymphoprolif <- 1.9438
    label("Kinetic order of lymphocyte proliferation on IgG2a synthesis V7 (unitless)") # Eq 2, X2^1.9438
    order_synthesis_igg2a_igg1 <- -0.19
    label("Kinetic order of IgG1 on IgG2a synthesis V7, negative = inhibition (unitless)") # Eq 2, X3^-0.19
    order_loss_igg2a <- fixed(1)
    label("Kinetic order of IgG2a on its own loss V8 (unitless)") # Methods 'Parameter estimation': set to 1

    # ==================================================================
    # Initial conditions for the 1e3-promastigote fitting experiment.
    # parasites0 is stated in the text; the other three are not printed
    # and were digitized by the maintainers from the t = 0 value of the
    # fitted model curve in Figure 2 (left column, 'Model Data Fitting').
    # ==================================================================
    parasites0 <- fixed(1e-6)
    label("Initial normalized parasite load, 1e3-promastigote inoculum (unitless)") # Methods 'Parameter estimation': '10-6 was used as the initial value'
    lymphoprolif0 <- fixed(0.30)
    label("Initial normalized lymphocyte proliferation stimulation index (unitless)") # digitized: Fig 2 left, row 2, t = 0
    igg1_0 <- fixed(0.10)
    label("Initial normalized IgG1 level (unitless)") # digitized: Fig 2 left, row 3, t = 0
    igg2a_0 <- fixed(0.30)
    label("Initial normalized IgG2a level (unitless)") # digitized: Fig 2 left, row 4, t = 0
  })

  model({
    # ==================================================================
    # Langer 2012 equation 2 (GMA power-law, equation 1 with the
    # stoichiometry of Figure 1). X1 = parasites, X2 = lymphoprolif,
    # X3 = igg1, X4 = igg2a.
    #   dX1/dt = gamma1*X1^g1          - gamma2*X1^g2*X2^g3*X4^g4
    #   dX2/dt = gamma3*X1^g5*X2^g6    - gamma4*X1^g7*X2^g8
    #   dX3/dt = gamma5*X2^g9*X4^g10   - gamma6*X3^g11
    #   dX4/dt = gamma7*X2^g12*X3^g13  - gamma8*X4^g14
    # ==================================================================
    v1 <- ksyn_parasites * parasites^order_synthesis_parasites
    v2 <- k_loss_parasites * parasites^order_loss_parasites * lymphoprolif^order_loss_parasites_lymphoprolif * igg2a^order_loss_parasites_igg2a
    v3 <- ksyn_lymphoprolif * parasites^order_synthesis_lymphoprolif_parasites * lymphoprolif^order_synthesis_lymphoprolif
    v4 <- k_loss_lymphoprolif * parasites^order_loss_lymphoprolif_parasites * lymphoprolif^order_loss_lymphoprolif
    v5 <- ksyn_igg1 * lymphoprolif^order_synthesis_igg1_lymphoprolif * igg2a^order_synthesis_igg1_igg2a
    v6 <- k_loss_igg1 * igg1^order_loss_igg1
    v7 <- ksyn_igg2a * lymphoprolif^order_synthesis_igg2a_lymphoprolif * igg1^order_synthesis_igg2a_igg1
    v8 <- k_loss_igg2a * igg2a^order_loss_igg2a

    d/dt(parasites) <- v1 - v2
    d/dt(lymphoprolif) <- v3 - v4
    d/dt(igg1) <- v5 - v6
    d/dt(igg2a) <- v7 - v8

    parasites(0) <- parasites0
    lymphoprolif(0) <- lymphoprolif0
    igg1(0) <- igg1_0
    igg2a(0) <- igg2a_0
  })
}
