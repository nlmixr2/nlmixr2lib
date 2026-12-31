FehlingKaschek_2019_trastuzumab_skbr3 <- function() {
  description <- "In vitro (SKBR3 cell line). Mechanistic ODE model of trastuzumab-induced HER2 receptor internalization with two cell-membrane phenotypes (ruffled vs flat); Model B of Fehling-Kaschek 2019, no recycling or degradation."
  reference <- paste(
    "Fehling-Kaschek M, Peckys DB, Kaschek D, Timmer J, de Jonge N.",
    "Mathematical modeling of drug-induced receptor internalization in the",
    "HER2-positive SKBR3 breast cancer cell-line. Sci Rep. 2019;9(1):12709.",
    "doi:10.1038/s41598-019-49019-x. PMID: 31481718; PMCID: PMC6722142.",
    sep = " "
  )
  vignette <- "FehlingKaschek_2019_trastuzumab_skbr3"
  paper_specific_compartments <- c(
    "nm_r",
    "nmt_r",
    "nma_r",
    "nmta_r",
    "nm_f",
    "nmt_f",
    "nma_f",
    "nmta_f",
    "ni_r",
    "nit_r",
    "nia_r",
    "nita_r",
    "ni_f",
    "nit_f",
    "nia_f",
    "nita_f"
  )
  paper_specific_parameters <- c(
    "f_receptor_flat_membrane",
    "scale_fluorescence",
    "drug_start_min",
    "drug_stop_min",
    "affib_start_min",
    "affib_stop_min"
  )

  units <- list(
    time = "min",
    dosing = "dimensionless",
    concentration = "fraction of initial total membrane HER2"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    nm_r = list(
      analyte = "HER2 (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nmt_r = list(
      analyte = "Trastuzumab (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nma_r = list(
      analyte = "HER2-Trastuzumab complex (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nmta_r = list(
      analyte = "Trastuzumab-bound HER2 (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nm_f = list(
      analyte = "HER2 (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nmt_f = list(
      analyte = "Trastuzumab (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nma_f = list(
      analyte = "HER2-Trastuzumab complex (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nmta_f = list(
      analyte = "Trastuzumab-bound HER2 (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    ni_r = list(
      analyte = "Internalized HER2 (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nit_r = list(
      analyte = "Internalized Trastuzumab (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nia_r = list(
      analyte = "HER2-Trastuzumab complex internalized (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nita_r = list(
      analyte = "Trastuzumab-bound HER2 internalized (ruffled membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    ni_f = list(
      analyte = "Internalized HER2 (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nit_f = list(
      analyte = "Internalized Trastuzumab (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nia_f = list(
      analyte = "HER2-Trastuzumab complex internalized (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    ),
    nita_f = list(
      analyte = "Trastuzumab-bound HER2 internalized (flat membrane)",
      units = NA_character_,
      specimen = "administration site",
      verified = FALSE
    )
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (SKBR3 cell line)",
    n_subjects = NA_integer_,
    n_studies = 1,
    cell_line = "SKBR3 (human HER2-overexpressing breast carcinoma; ATCC)",
    n_cells_per_condition = "approximately 200 (range 66-302); Tables 1 and 4",
    drug_concentration = "10 ug/mL trastuzumab in serum-free DMEM",
    affibody_concentration = "0.2 uM anti-HER2 (ZHER2:477)2 Affibody with biotin-streptavidin Qdot-655 label",
    temperature = "37 deg C continuous; cells never cooled below room temperature",
    disease_state = "HER2-overexpressing breast cancer (cell-line model system)",
    regions = "in vitro",
    notes = "Two-population model partitions HER2 between flat membrane regions (NF) and ruffled regions (NR) across the SKBR3 population. The estimated fraction in flat regions (NF(0) = 0.62) exceeds the approximately 6 percent share of completely flat cells because bulk ruffled cells also contain flat membrane sub-areas. The receptor counts are normalized so that NR(0) + NF(0) = 1; absolute counts in the experiments are approximately 2e6 HER2 per cell (Methods)."
  )

  ini({
    # Mechanistic rate constants. All times are minutes. Values are Model B
    # final estimates from Table 3 (right column).
    kact_R_T0 <- 0.4;          label("Effective trastuzumab activation rate on ruffled membrane; kact_R * T0 (1/min)")  # Table 3 Model B
    kact_F_T0 <- fixed(0.41);  label("Effective trastuzumab activation rate on flat membrane; kact_F * T0; paper holds equal to kact_R per footnote * (1/min)") # Table 3 Model B footnote *
    koff_trastuzumab     <- 0.05;         label("Trastuzumab dissociation rate (1/min)")              # Table 3 Model B (5.0e-2 /min)
    kon_a0    <- fixed(1.0);   label("Effective Affibody association rate; kon * A0; non-identifiable in Model B, Model A value per footnote ** (1/min)") # Table 3 Model B footnote **
    koff      <- 6.8e-4;       label("Affibody dissociation rate (1/min)")                  # Table 3 Model B (6.8e-4 /min)
    kint_R_T  <- 49;           label("Internalization rate of trastuzumab-bound HER2 on ruffled membrane; only lower bound identifiable (1/min)") # Table 3 Model B
    kint_F_T  <- 0.0126;       label("Internalization rate of trastuzumab-bound HER2 on flat membrane (1/min)") # Table 3 Model B
    f_receptor_flat_membrane       <- 0.62;         label("Initial fraction of receptors in flat membrane regions; NF(0) (unitless)") # Table 3 Model B
    scale_fluorescence        <- 535;          label("Observation scaling factor sc; arbitrary QD-fluorescence units per fractional receptor (unitless)") # Table 3 Model B

    # Experimental-design switches: when the drug and Affibody bath are
    # available. Encoded as fixed values that the user overrides per
    # simulation via rxSolve(params = ...). Default is the standard 60 min
    # trastuzumab incubation with a 10 min Affibody pre-incubation
    # (Methods: Trastuzumab incubation and labeling of HER2).
    drug_start_min  <- fixed(0);    label("Time trastuzumab bath turns on; user-overridable (min)")
    drug_stop_min   <- fixed(60);   label("Time trastuzumab bath turns off; user-overridable (min)")
    affib_start_min <- fixed(-10);  label("Time Affibody bath turns on; user-overridable. Negative value implements the 10 min pre-incubation described in Methods. (min)")
    affib_stop_min  <- fixed(1e6);  label("Time Affibody bath turns off; user-overridable. Default value keeps Affibody present indefinitely (no washout) (min)")
  })

  model({
    # Region populations sum to 1 by normalization (Results: "the freedom of
    # scale is used to fix NR(t=0) + NF(t=0) to one").
    nr0 <- 1 - f_receptor_flat_membrane

    # Time-gated availability of trastuzumab and Affibody bath. The paper
    # implements these as boolean switches (Results, recycling model
    # paragraph: "T = NT * s_on with [switch definition]"); reproduced here
    # via the time variable. The product of two comparisons evaluates to
    # 1 when the bath is on and 0 otherwise.
    trast_on <- (time >= drug_start_min) * (time < drug_stop_min)
    affib_on <- (time >= affib_start_min) * (time < affib_stop_min)

    flux_actR <- kact_R_T0 * trast_on
    flux_actF <- kact_F_T0 * trast_on
    flux_kon  <- kon_a0    * affib_on

    # ------------------------------------------------------------------
    # Membrane states - ruffled regions (Table 2 + Model B reductions:
    # kprod = 0, kdeg = 0, krec = 0, kint(unbound) = 0).
    # ------------------------------------------------------------------
    d/dt(nm_r)   <- -flux_actR * nm_r   + koff_trastuzumab * nmt_r  - flux_kon * nm_r   + koff * nma_r
    d/dt(nmt_r)  <-  flux_actR * nm_r   - koff_trastuzumab * nmt_r  - kint_R_T * nmt_r  - flux_kon * nmt_r  + koff * nmta_r
    d/dt(nma_r)  <- -flux_actR * nma_r  + koff_trastuzumab * nmta_r + flux_kon * nm_r   - koff * nma_r
    d/dt(nmta_r) <-  flux_actR * nma_r  - koff_trastuzumab * nmta_r - kint_R_T * nmta_r + flux_kon * nmt_r  - koff * nmta_r

    # ------------------------------------------------------------------
    # Membrane states - flat regions
    # ------------------------------------------------------------------
    d/dt(nm_f)   <- -flux_actF * nm_f   + koff_trastuzumab * nmt_f  - flux_kon * nm_f   + koff * nma_f
    d/dt(nmt_f)  <-  flux_actF * nm_f   - koff_trastuzumab * nmt_f  - kint_F_T * nmt_f  - flux_kon * nmt_f  + koff * nmta_f
    d/dt(nma_f)  <- -flux_actF * nma_f  + koff_trastuzumab * nmta_f + flux_kon * nm_f   - koff * nma_f
    d/dt(nmta_f) <-  flux_actF * nma_f  - koff_trastuzumab * nmta_f - kint_F_T * nmta_f + flux_kon * nmt_f  - koff * nmta_f

    # ------------------------------------------------------------------
    # Internal states - ruffled regions. With Model B reductions, the
    # only source of internal trastuzumab-bound receptors is the
    # internalization flux kint_R_T * nmt_r (or nmta_r). Recycling /
    # degradation / unbound internalization are all zero.
    # ------------------------------------------------------------------
    d/dt(ni_r)   <-  koff_trastuzumab * nit_r                       + koff * nia_r
    d/dt(nit_r)  <- -koff_trastuzumab * nit_r   + kint_R_T * nmt_r  + koff * nita_r
    d/dt(nia_r)  <-  koff_trastuzumab * nita_r                      - koff * nia_r
    d/dt(nita_r) <- -koff_trastuzumab * nita_r  + kint_R_T * nmta_r - koff * nita_r

    # ------------------------------------------------------------------
    # Internal states - flat regions
    # ------------------------------------------------------------------
    d/dt(ni_f)   <-  koff_trastuzumab * nit_f                       + koff * nia_f
    d/dt(nit_f)  <- -koff_trastuzumab * nit_f   + kint_F_T * nmt_f  + koff * nita_f
    d/dt(nia_f)  <-  koff_trastuzumab * nita_f                      - koff * nia_f
    d/dt(nita_f) <- -koff_trastuzumab * nita_f  + kint_F_T * nmta_f - koff * nita_f

    # Initial conditions: at t = 0 the system is in equilibrium without
    # drug or Affibody (Methods: pre-experiment serum starvation), so all
    # receptors are unbound on the membrane.
    nm_r(0)   <- nr0
    nm_f(0)   <- f_receptor_flat_membrane
    nmt_r(0)  <- 0
    nmt_f(0)  <- 0
    nma_r(0)  <- 0
    nma_f(0)  <- 0
    nmta_r(0) <- 0
    nmta_f(0) <- 0
    ni_r(0)   <- 0
    ni_f(0)   <- 0
    nit_r(0)  <- 0
    nit_f(0)  <- 0
    nia_r(0)  <- 0
    nia_f(0)  <- 0
    nita_r(0) <- 0
    nita_f(0) <- 0

    # Observation: Affibody-bound receptors on the membrane (only species
    # that contribute to QD fluorescence). Reproduces N_obs definition in
    # the Extended-model section ("the observed receptors on the membrane
    # thereby consist of contributions of both populations...").
    nobs <- scale_fluorescence * (nma_r + nmta_r + nma_f + nmta_f)

    # Diagnostic outputs (not used by the paper's fit but useful for
    # mass-balance and steady-state checks in the validation vignette).
    nm_total  <- nm_r + nmt_r + nma_r + nmta_r + nm_f + nmt_f + nma_f + nmta_f
    ni_total  <- ni_r + nit_r + nia_r + nita_r + ni_f + nit_f + nia_f + nita_f
    n_total   <- nm_total + ni_total
  })
}
