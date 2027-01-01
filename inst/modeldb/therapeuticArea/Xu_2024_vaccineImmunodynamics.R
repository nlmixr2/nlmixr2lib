Xu_2024_vaccineImmunodynamics <- function() {
  description <- paste(
    "QSP (adaptive humoral immune response to vaccination). Nine-state",
    "immunodynamic model of the antibody response elicited by a vaccine,",
    "tracking IgM, IgG, a free antigen, a constant self-antigen and the four",
    "antigen-antibody and self-antigen-antibody complexes, linked by 19",
    "reactions (13 core immune reactions plus antigen replication, five",
    "degradations and mRNA translation). IgM binds antigen reversibly; the",
    "resulting complex is cleared by the immune system and, through a positive",
    "feedback representing T-helper-driven germinal-centre proliferation, also",
    "regenerates IgM; IgM converts to IgG by isotype switching; self-antigen",
    "binding of each isotype sustains long-term antibody levels. The single",
    "structure spans three vaccine types through the dosing and the antigen",
    "replication rate k14: an inactivated (or adenovirus-vectored) vaccine doses",
    "antigen with k14 = 0, an mRNA vaccine doses mRNA (translated to antigen)",
    "with k14 = 0, and an attenuated live-virus vaccine doses a small antigen",
    "inoculum with k14 > 0. Deterministic typical-value model: the rate",
    "constants are the calibrated set of Table 2; interindividual variability",
    "and residual error were not reported as a mixed-effects structure (the",
    "authors fit k1, k2, k3, k16 - plus k18, k19 for mRNA - per individual by",
    "least squares on log-transformed IgG) and are fixed at zero. Solved with",
    "the MATLAB ode15s stiff solver in the source; use a stiff method with a",
    "large maxsteps here. The parameters are the printed Table 2 values. The",
    "paper's own simulation figures were not generated with them: Figures 2,",
    "4, 5 and 10 reproduce within a few percent only with k4 = 0.001 (Table 2",
    "prints 0.005), plus k18 = k19 = 0.05 for Figure 4 and k14 = 0.2 for",
    "Figure 5; the clinical fit of Figure 3 is not reproducible from the",
    "printed Table 5 values. See the vignette."
  )
  reference <- paste(
    "Xu Z, Song J, Zhang H, Wei Z, Wei D, Yang G, Demongeot J, Zeng Q. (2024).",
    "A mathematical model simulating the adaptive immune response in various",
    "vaccines and vaccination strategies.",
    "Scientific Reports 14:23995.",
    "doi:10.1038/s41598-024-74221-x.",
    "Reactions in Table 1, calibrated parameters in Table 2, state initial",
    "values in Table 3, ODEs in Equations 1-9; estimated parameters in",
    "Tables 4-6 and Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Xu_2024_vaccineImmunodynamics"

  # Every state is a paper-specific immunological entity (x1-x9 of Table 3)
  # with no canonical analogue in inst/references/compartment-names.md.
  paper_specific_compartments <- c(
    "igm",
    "antigen",
    "igm_antigen",
    "igg",
    "igg_antigen",
    "self_antigen",
    "igm_self",
    "igg_self",
    "mrna"
  )
  # The 23 mass-action rate constants of Table 2 are this paper's own; km1,
  # km5, km8, km11 are the reverse (dissociation) constants k-1, k-5, k-8,
  # k-11 (a hyphen is not a legal R name character).
  paper_specific_parameters <- c("k_igm_igg")

  units <- list(
    time = "day",
    dosing = "molecules (antigen or mRNA copy number, arbitrary count units)",
    concentration = "molecules (antibody count, arbitrary count units)"
  )
  dosing <- c("antigen", "mrna")

  compartmentData <- list(
    igm = list(
      analyte = "IgM antibody (x1)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    antigen = list(
      analyte = "free vaccine antigen (x2)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    igm_antigen = list(
      analyte = "IgM-antigen complex (x3)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    igg = list(
      analyte = "IgG antibody (x4)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    igg_antigen = list(
      analyte = "IgG-antigen complex (x5)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    self_antigen = list(
      analyte = "self-antigen, held constant (x6)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    igm_self = list(
      analyte = "IgM-self-antigen complex (x7)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    igg_self = list(
      analyte = "IgG-self-antigen complex (x8)",
      units = "molecules",
      specimen = "serum",
      verified = TRUE
    ),
    mrna = list(
      analyte = "vaccine mRNA (x9)",
      units = "molecules",
      specimen = "administration site",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 41L,
    n_studies = 2L,
    age_range = "adults; adenovirus cohort split 18-55 and 56-69 years",
    weight_range = NA_character_,
    sex_female_pct = NA_real_,
    race_ethnicity = NA_character_,
    disease_state = "healthy adults receiving a COVID-19 vaccine (adenovirus-vectored or BNT162b2 mRNA)",
    dose_range = paste(
      "Two doses at time 0 and at a later booster time. Antigen or mRNA",
      "inoculum 1e6 molecules for inactivated/adenovirus and mRNA vaccines;",
      "a small inoculum (1 to 100 molecules) for the attenuated live-virus",
      "scenario."
    ),
    regions = NA_character_,
    notes = paste(
      "The structural (calibrated) parameters of Table 2 come from the authors'",
      "prior immunodynamic work and the cited literature. The model was then",
      "fit to two published clinical datasets: antibody titres of the",
      "adenovirus-vectored COVID-19 vaccine in an 18-55 and a 56-69 age group",
      "(two doses, four sampling times; Table 5), and IgG of 39 of 44",
      "BNT162b2 recipients (four sampling times; Tables 6 and S1, with 10",
      "previously infected and 29 infection-naive). Fits minimised the sum of",
      "squared differences of log-transformed IgG (Equation 10) in MATLAB",
      "(fmincon); parameter distributions are summarised in the vignette."
    )
  )

  ini({
    # Rate constants: Table 2 'Initial value of the calibrated model
    # parameters'. Mass-action reactions of Table 1; km* are the reverse
    # (dissociation) constants k-1, k-5, k-8, k-11.
    kon_igm_antigen <- fixed(1e-5)
    label("IgM-antigen binding constant k1 (1/molecule/day)") # Table 2, k1
    koff_igm_antigen <- fixed(1e-14)
    label("IgM-antigen complex dissociation constant k-1 (1/day)") # Table 2, k-1
    kel_igm_antigen <- fixed(1)
    label("Clearing rate of IgM-antigen complex k2 (1/day)") # Table 2, k2
    kprod_igm_per_igm_antigen <- fixed(2)
    label("Activation constant of IgM-antigen complex on IgM regeneration k3 (1/day)") # Table 2, k3
    k_igm_igg <- fixed(0.005)
    label("Transformation rate of IgG from IgM k4 (1/day)") # Table 2, k4; Figures 2, 4, 5, 10 were run with 0.001
    kon_igm_self_antigen <- fixed(1e-8)
    label("IgM-self-antigen binding constant k5 (1/molecule/day)") # Table 2, k5
    koff_igm_self_antigen <- fixed(1e-14)
    label("IgM-self-antigen complex dissociation constant k-5 (1/day)") # Table 2, k-5
    kel_igm_self <- fixed(1)
    label("Clearing rate of IgM-self-antigen complex k6 (1/day)") # Table 2, k6
    kprod_igm_per_igm_self <- fixed(2)
    label("Activation constant of IgM-self-antigen complex on IgM regeneration k7 (1/day)") # Table 2, k7
    kon_igg_antigen <- fixed(1e-5)
    label("IgG-antigen binding constant k8 (1/molecule/day)") # Table 2, k8
    koff_igg_antigen <- fixed(1e-14)
    label("IgG-antigen complex dissociation constant k-8 (1/day)") # Table 2, k-8
    kel_igg_antigen <- fixed(1)
    label("Clearing rate of IgG-antigen complex k9 (1/day)") # Table 2, k9
    kprod_igg_per_igg_antigen <- fixed(2)
    label("Activation constant of IgG-antigen complex on IgG regeneration k10 (1/day)") # Table 2, k10
    kon_igg_self_antigen <- fixed(1e-8)
    label("IgG-self-antigen binding constant k11 (1/molecule/day)") # Table 2, k11
    koff_igg_self_antigen <- fixed(1e-14)
    label("IgG-self-antigen complex dissociation constant k-11 (1/day)") # Table 2, k-11
    kel_igg_self <- fixed(1)
    label("Clearing rate of IgG-self-antigen complex k12 (1/day)") # Table 2, k12
    kprod_igg_per_igg_self <- fixed(2)
    label("Activation constant of IgG-self-antigen complex on IgG regeneration k13 (1/day)") # Table 2, k13
    kgrow_antigen <- fixed(0)
    label("Replication rate of viral antigens k14, 0 for inactivated/mRNA or 0.3 for attenuated live virus (1/day)") # Table 2, k14; Figure 5 was run with 0.2
    kdeg_igm <- fixed(0.1)
    label("Degradation rate of IgM k15 (1/day)") # Table 2, k15
    kdeg_igg <- fixed(0.02)
    label("Degradation rate of IgG k16 (1/day)") # Table 2, k16
    kdeg_antigen <- fixed(0.02)
    label("Degradation rate of antigen k17 (1/day)") # Table 2, k17
    kprod_antigen_per_mrna <- fixed(0.1)
    label("Translation rate of mRNA to antigen k18 (1/day)") # Table 2, k18; Figure 4 was run with 0.05
    kdeg_mrna <- fixed(0.1)
    label("Degradation rate of mRNA k19 (1/day)") # Table 2, k19; Figure 4 was run with 0.05

    # State initial values: Table 3 'Time-dependent variables'. IgM and
    # self-antigen start at their baselines; antigen and mRNA start at 0 and
    # are set by the dosing events (1e6 for a normal dose).
    rbase_igm <- fixed(100)
    label("Initial IgM level x1(0) (molecules)") # Table 3, x1 IgM initial value
    rbase_self_antigen <- fixed(1e6)
    label("Self-antigen level x6, held constant (molecules)") # Table 3, x6 self-antigen initial value

    # IIV and residual error were not reported as a mixed-effects structure
    # (the authors fit selected rate constants per individual by least
    # squares, Eq 10); encoded as fixed(0).
    propSd <- fixed(0)
    label("Proportional residual error on IgG; not reported in the source (fraction)") # not reported
  })

  model({
    # Initial conditions (Table 3). Antigen (x2) and mRNA (x9) default to 0
    # and are loaded by the dosing events; igm and self_antigen start at
    # their baselines. Self-antigen is held constant (d/dt = 0): the sixth
    # ODE is set to 0 in the source because environmental self-antigen is
    # rapidly replenished.
    igm(0) <- rbase_igm
    self_antigen(0) <- rbase_self_antigen

    # ODEs 1-9 of the source (Equations 1-9). x1 igm, x2 antigen,
    # x3 igm_antigen, x4 igg, x5 igg_antigen, x6 self_antigen, x7 igm_self,
    # x8 igg_self, x9 mrna.
    d/dt(igm) <- -kon_igm_antigen * igm * antigen + koff_igm_antigen * igm_antigen + kprod_igm_per_igm_antigen * igm_antigen -
      kon_igm_self_antigen * igm * self_antigen + koff_igm_self_antigen * igm_self + kprod_igm_per_igm_self * igm_self -
      k_igm_igg * igm - kdeg_igm * igm
    d/dt(antigen) <- -kon_igm_antigen * igm * antigen + koff_igm_antigen * igm_antigen -
      kon_igg_antigen * antigen * igg + koff_igg_antigen * igg_antigen +
      kgrow_antigen * antigen + kprod_antigen_per_mrna * mrna - kdeg_antigen * antigen
    d/dt(igm_antigen) <- kon_igm_antigen * igm * antigen - koff_igm_antigen * igm_antigen - kel_igm_antigen * igm_antigen
    d/dt(igg) <- -kon_igg_antigen * antigen * igg + koff_igg_antigen * igg_antigen + kprod_igg_per_igg_antigen * igg_antigen -
      kon_igg_self_antigen * igg * self_antigen + koff_igg_self_antigen * igg_self + kprod_igg_per_igg_self * igg_self +
      k_igm_igg * igm - kdeg_igg * igg
    d/dt(igg_antigen) <- kon_igg_antigen * antigen * igg - koff_igg_antigen * igg_antigen - kel_igg_antigen * igg_antigen
    d/dt(self_antigen) <- 0
    d/dt(igm_self) <- kon_igm_self_antigen * igm * self_antigen - koff_igm_self_antigen * igm_self - kel_igm_self * igm_self
    d/dt(igg_self) <- kon_igg_self_antigen * igg * self_antigen - koff_igg_self_antigen * igg_self - kel_igg_self * igg_self
    d/dt(mrna) <- -kdeg_mrna * mrna

    igg ~ prop(propSd)
  })
}
