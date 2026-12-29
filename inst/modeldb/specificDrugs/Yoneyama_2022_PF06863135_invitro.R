Yoneyama_2022_PF06863135_invitro <- function() {
  description <- paste(
    "In vitro (L-363 multiple myeloma cell line with human CD3+ T cells, E:T = 5:1).",
    "QSP. Mechanistic bispecific T-cell engager binding and cytotoxicity model",
    "for PF-06863135 (elranatamab, IgG format, 150 kDa, BCMA x CD3) in the",
    "absence or presence of shed BCMA (Panowski et al. 2019; 48 h incubation).",
    "Sequential mass-action binding of TCE to membrane BCMA, CD3 and competitive",
    "shed BCMA forms binary dimers and BCMA-TCE-CD3 immune-synapse trimers that",
    "drive Hill-type killing of exponentially growing L-363 tumor cells, with an",
    "untreated control tumor arm to compute viable tumor fraction (10 ODE states,",
    "S1 Text Eqs S1-S13, Table 1, Fig 2A; Yoneyama 2022 PLoS Comput Biol)."
  )
  reference <- paste(
    "Yoneyama T, Kim MS, Piatkov K, Wang H, Zhu AZX.",
    "Leveraging a physiologically-based quantitative translational modeling",
    "platform for designing B cell maturation antigen-targeting bispecific",
    "T cell engagers for treatment of multiple myeloma.",
    "PLoS Comput Biol. 2022;18(7):e1009715.",
    "doi:10.1371/journal.pcbi.1009715."
  )
  vignette <- "Yoneyama_2022_bcma_tce_platform"

  # Time is days (48 h incubation = 2 days). Every ODE state holds a well
  # concentration in nM (S1 Text Eqs S1-S13). Dose the initial PF-06863135 well
  # concentration (nM) into `central` at time 0; added exogenous shed BCMA (nM;
  # e.g., 1.2, 5, 20 nM in Fig 2A) can be dosed into `target` at time 0 on top
  # of the estimated endogenous baseline sBCMA (0.321 nM).
  paper_specific_parameters <- c(
    "lkkill50",
    "base_frac"
  )

  units <- list(time = "day", dosing = "nM", concentration = "nM")
  dosing <- c("central", "target")

  paper_specific_compartments <- c(
    "target_bcma_central",
    "drug_bcma_central",
    "complex_cd3_sbcma",
    "target_bcma_control"
  )

  compartmentData <- list(
    central = list(analyte = "PF-06863135, free", units = "nM", specimen = "culture medium", verified = TRUE),
    target_bcma_central = list(
      analyte = "membrane BCMA on L-363 cells, free",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    target_cd3_central = list(
      analyte = "CD3 on human T cells, free",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    target = list(analyte = "shed BCMA, free", units = "nM", specimen = "culture medium", verified = TRUE),
    drug_bcma_central = list(
      analyte = "PF-06863135-BCMA dimer",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    drug_cd3_central = list(
      analyte = "PF-06863135-CD3 dimer",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    complex = list(analyte = "PF-06863135-shed BCMA dimer", units = "nM", specimen = "culture medium", verified = TRUE),
    trimer = list(
      analyte = "BCMA-PF-06863135-CD3 immune synapse trimer",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    complex_cd3_sbcma = list(
      analyte = "shed BCMA-PF-06863135-CD3 inactive trimer",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    ),
    target_bcma_control = list(
      analyte = "membrane BCMA on untreated control L-363 cells",
      units = "nM",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (L-363 multiple myeloma cell line + human CD3+ T cells)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "multiple myeloma cell line (luciferase-labelled L-363; 25,000 T cells and 5,000 L-363 cells, E:T = 5:1)",
    dose_range = "1e-4 to 20 nM PF-06863135 with 0, 1.2, 5 or 20 nM added shed BCMA, 48 h incubation (Panowski et al. 2019)",
    notes = paste(
      "Cytotoxicity assessed by luminescence at day 2 (Table 1, Section 4.1, Fig 2A).",
      "Baseline CD3 = 0.0415 nM, baseline BCMA = 0.00105 nM (12,590 BCMA/cell).",
      "Estimated endogenous shed BCMA baseline = 0.321 nM (56.2% RSE) and",
      "kd,shed target = 0.0319 nM (45.0% RSE)."
    )
  )

  ini({
    # Binding kinetics (Table 1, PF-06863135 column)
    kon_all   <- fixed(86);    label("Association rate constant to BCMA, CD3 and shed BCMA (1/(nM*day))") # Table 1 (ref 31): kon = 86
    kd_bcma   <- fixed(0.04);  label("Equilibrium dissociation constant to membrane BCMA (nM)") # Table 1 (ref 29): kd,target = 0.04
    kd_cd3    <- fixed(17);    label("Equilibrium dissociation constant to CD3 (nM)") # Table 1 (ref 29): kd,CD3 = 17
    lkd_sbcma <- log(0.0319);  label("Equilibrium dissociation constant to shed BCMA (nM)") # Table 1: kd,shed target = 0.0319 (45.0% RSE)

    # Baseline in vitro receptor and shed target concentrations (Table 1, E:T = 5:1)
    bl_cd3        <- fixed(0.0415);  label("Baseline CD3 expression concentration at E:T = 5:1 (nM)") # Table 1 (ref 29): CD3 exp = 0.0415
    bl_bcma       <- fixed(0.00105); label("Baseline membrane BCMA expression concentration (nM)") # Table 1 (ref 29): BCMA exp = 0.00105
    lbl_sbcma     <- log(0.321);     label("Baseline endogenous shed BCMA concentration before addition (nM)") # Table 1: sBCMA exp = 0.321 (56.2% RSE)
    bcma_per_cell <- fixed(12590);   label("BCMA receptor expression per multiple myeloma cell (receptors/cell)") # Table 3 & S1 Text Table C: 12590

    # Tumor growth and immune-synapse-mediated killing (Table 1, S1 Text Eqs S10-S13)
    # Note: Table 1 prints unit column 'nM/day', '1/nM/day', 'nM' for kg, kkillmax, kkill50;
    # dimensional analysis of S1 Text Eqs S2, S10, S11 establishes 1/day, 1/day, complexes/cell.
    lkgrow       <- log(0.291); label("Exponential L-363 tumor growth rate constant (1/day)") # Table 1 (ref 33): kg = 0.291 (3.9% RSE)
    lkkill_synapse_max <- log(2.38);  label("Maximum tumor killing rate constant by immune synapses (1/day)") # Table 1: kkillmax = 2.38 (80.8% RSE)
    lkkill50  <- log(12.0);  label("Immune synapses per tumor cell at half-maximal killing rate (complexes/cell)") # Table 1: kkill50 = 12.0 (33.7% RSE)
    hill      <- 5.89;       label("Hill coefficient for synapse-mediated tumor killing (unitless)") # Table 1: hill = 5.89 (189% RSE)
    base_frac <- 1.01;       label("Baseline viable tumor fraction (unitless)") # Table 1: Baseline fraction = 1.01 (1.4% RSE)

    # Residual error on viable tumor fraction (Table 1, PF-06863135 column)
    propSd_viability <- 0.0732;  label("Proportional residual error on viable tumor fraction (fraction)") # Table 1: proportional error = 0.0732
    addSd_viability  <- 0.00593; label("Additive residual error on viable tumor fraction (unitless)") # Table 1: additive error = 0.00593
  })

  model({
    kd_sbcma <- exp(lkd_sbcma)
    bl_sbcma <- exp(lbl_sbcma)
    kgrow       <- exp(lkgrow)
    kkillmax <- exp(lkkill_synapse_max)
    kkill50  <- exp(lkkill50)

    koff_bcma  <- kon_all * kd_bcma
    koff_cd3   <- kon_all * kd_cd3
    koff_sbcma <- kon_all * kd_sbcma

    # Initial conditions (S1 Text Section 1.1)
    target_bcma_central(0) <- bl_bcma
    target_cd3_central(0)  <- bl_cd3
    target(0)              <- bl_sbcma
    target_bcma_control(0) <- bl_bcma

    # Total tumor-associated BCMA, immune synapses per tumor cell and kill rate (Eqs S10-S11)
    bcma_total        <- target_bcma_central + drug_bcma_central + trimer
    trimer_per_cell <- (trimer / bcma_total) * bcma_per_cell
    trimer_pos      <- max(0, trimer_per_cell)
    kkill           <- (kkillmax * trimer_pos^hill) / (kkill50^hill + trimer_pos^hill)

    # Sequential bispecific binding and tumor killing ODEs (S1 Text Eqs S1-S9, S12;
    # dissociation sign on trimer and inactive trimer follows mass balance, correcting
    # the printed '+' sign before koff_TAA and koff_sTAA in S1 Text Eqs S8-S9).
    d/dt(central) <- -(kon_all * central * target_bcma_central - koff_bcma  * drug_bcma_central) -
      (kon_all * central * target_cd3_central - koff_cd3   * drug_cd3_central) -
      (kon_all * central * target             - koff_sbcma * complex)

    d/dt(target_bcma_central) <- kgrow * bcma_total - kkill * target_bcma_central -
      (kon_all * central          * target_bcma_central - koff_bcma * drug_bcma_central) -
      (kon_all * drug_cd3_central * target_bcma_central - koff_bcma * trimer)

    d/dt(target_cd3_central) <- -(kon_all * central           * target_cd3_central - koff_cd3 * drug_cd3_central) -
      (kon_all * drug_bcma_central * target_cd3_central - koff_cd3 * trimer) -
      (kon_all * complex           * target_cd3_central - koff_cd3 * complex_cd3_sbcma)

    d/dt(target) <- -(kon_all * central          * target - koff_sbcma * complex) -
      (kon_all * drug_cd3_central * target - koff_sbcma * complex_cd3_sbcma)

    d/dt(drug_bcma_central) <- (kon_all * central * target_bcma_central - koff_bcma * drug_bcma_central) -
      (kon_all * drug_bcma_central * target_cd3_central - koff_cd3 * trimer) -
      kkill * drug_bcma_central

    d/dt(drug_cd3_central) <- (kon_all * central * target_cd3_central - koff_cd3 * drug_cd3_central) -
      (kon_all * drug_cd3_central * target_bcma_central - koff_bcma  * trimer) -
      (kon_all * drug_cd3_central * target              - koff_sbcma * complex_cd3_sbcma)

    d/dt(complex) <- (kon_all * central * target - koff_sbcma * complex) -
      (kon_all * complex * target_cd3_central - koff_cd3 * complex_cd3_sbcma)

    d/dt(trimer) <- (kon_all * drug_bcma_central * target_cd3_central  - koff_cd3  * trimer) +
      (kon_all * drug_cd3_central  * target_bcma_central - koff_bcma * trimer) -
      kkill * trimer

    d/dt(complex_cd3_sbcma) <- (kon_all * complex          * target_cd3_central - koff_cd3   * complex_cd3_sbcma) +
      (kon_all * drug_cd3_central * target             - koff_sbcma * complex_cd3_sbcma)

    d/dt(target_bcma_control) <- kgrow * target_bcma_control

    # Observations (S1 Text Eq S13, Fig 2A)
    Cc         <- central
    viability  <- base_frac * bcma_total / target_bcma_control
    lysed_frac <- 1 - viability
    viability ~ prop(propSd_viability) + add(addSd_viability)
  })
}
