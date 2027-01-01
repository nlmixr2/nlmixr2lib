Franco_2021_chikungunya_HT1080 <- function() {
  description <- paste(
    "In vitro (HT-1080 human fibrosarcoma, connective-tissue cell line).",
    "Mechanism-based pharmacodynamic (MBM) model of chikungunya virus",
    "(CHIKV) replication and its inhibition by favipiravir (FAV),",
    "interferon alpha (IFN), and ribavirin (RBV) as mono- and",
    "combination-therapy. Twelve-state model: uninfected host cells",
    "(uninfected), a five-stage infected-host-cell transit chain",
    "(infected1..infected5) whose last stage dies at virus egress, a",
    "five-stage intracellular-virus maturation transit chain (vi1..vi5),",
    "and extracellular virus (vextra) as the observation output (log10",
    "PFU/mL). IFN inhibits the transformation of uninfected to infected",
    "host cells via a sigmoidal Hill function; FAV and RBV competitively",
    "inhibit the vi4 -> vi5 maturation transit; RBV additionally causes",
    "first-order cytotoxicity (k_cytotox) to host cells and immature",
    "intracellular virus. A rapid-equilibrium device (keq = 100 1/h with",
    "ksyn scaled by 100) synchronises virus release with infected-cell",
    "death. Drug concentrations are static covariates (the in vitro assay",
    "fixes nominal concentrations over the window). A STUDY_SLOWGROWTH",
    "indicator switches the infection rate (kinfect) and synthesis rate",
    "(ksyn) between the fast-growth (reference) and slow-growth assay",
    "batches reported in Table 1. All parameters fixed at the Table 1",
    "point estimates; the 10% between-curve CV reported in the paper is",
    "not encoded as etas (typical-value mechanism)."
  )
  reference <- paste(
    "Franco EJ, Rodriquez JL, Pomeroy JJ, Hanrahan KC, Brown AN. (2021).",
    "Combination regimens of favipiravir plus interferon alpha inhibit",
    "chikungunya virus replication in clinically relevant human cell",
    "lines. Microorganisms 9(2):307. doi:10.3390/microorganisms9020307."
  )
  vignette <- "Franco_2021_chikungunya"

  paper_specific_compartments <- c(
    "uninfected",
    "infected1",
    "infected2",
    "infected3",
    "infected4",
    "infected5",
    "vi1",
    "vi2",
    "vi3",
    "vi4",
    "vi5",
    "vextra"
  )

  paper_specific_parameters <- c(
    "log10kinfect_fast",
    "log10kinfect_slow",
    "log10U0",
    "log10I0",
    "icvextra",
    "kmax_rbv"
  )

  units <- list(
    time = "h",
    dosing = "static covariates (ug/mL FAV, ug/mL RBV, IU/mL IFN) -- not administered events",
    concentration = "log10(PFU/mL) for the model observation log10_viral_load"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  compartmentData <- list(
    uninfected = list(analyte = "host cells", units = NA_character_, specimen = "not applicable", verified = FALSE),
    infected1 = list(analyte = "host cells", units = NA_character_, specimen = "not applicable", verified = FALSE),
    infected2 = list(analyte = "host cells", units = NA_character_, specimen = "not applicable", verified = FALSE),
    infected3 = list(analyte = "host cells", units = NA_character_, specimen = "not applicable", verified = FALSE),
    infected4 = list(analyte = "host cells", units = NA_character_, specimen = "not applicable", verified = FALSE),
    infected5 = list(analyte = "host cells", units = NA_character_, specimen = "not applicable", verified = FALSE),
    vi1 = list(analyte = "virus", units = NA_character_, specimen = "administration site", verified = FALSE),
    vi2 = list(analyte = "virus", units = NA_character_, specimen = "administration site", verified = FALSE),
    vi3 = list(analyte = "virus", units = NA_character_, specimen = "administration site", verified = FALSE),
    vi4 = list(analyte = "virus", units = NA_character_, specimen = "administration site", verified = FALSE),
    vi5 = list(analyte = "virus", units = NA_character_, specimen = "administration site", verified = FALSE),
    vextra = list(analyte = "virus", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    CONC_FAV_UGML = list(
      description = "Static favipiravir extracellular concentration in the in vitro assay (ug/mL)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant per Franco 2021 Materials and Methods (Drug",
        "Assays): monotherapy FAV 0 to 157.10 ug/mL; combination FAV 0 to",
        "157 ug/mL. Set to 0 in regimens without FAV. Drives the competitive",
        "Hill inhibition of the intracellular-virus vi4 -> vi5 transit",
        "(Eqs 15-17). Paper-specific covariate not in",
        "data-raw/registers/covariates/ because the canonical",
        "concentration concept in nlmixr2lib is a state-derived plasma",
        "concentration, not a static exogenous drug concentration driving",
        "an in vitro PD model."
      ),
      source_name = "C_FAV (Franco 2021 Eq 15)"
    ),
    CONC_RBV_UGML = list(
      description = "Static ribavirin extracellular concentration in the in vitro assay (ug/mL)",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant. Monotherapy RBV 0 to 1000 ug/mL. Set to 0 in",
        "regimens without RBV. Drives the competitive Hill inhibition of",
        "the vi4 -> vi5 transit (Eq 16) and the first-order cytotoxicity",
        "rate k_cytotox on host cells and immature intracellular virus",
        "(Eq 7). Paper-specific covariate."
      ),
      source_name = "C_RBV (Franco 2021 Eq 16)"
    ),
    CONC_IFN_IUML = list(
      description = "Static interferon alpha extracellular concentration in the in vitro assay (IU/mL)",
      units = "IU/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-invariant. Monotherapy/combination IFN 0 to 10000 IU/mL. Set",
        "to 0 in regimens without IFN. Drives the Hill inhibition of the",
        "transformation of uninfected to infected host cells (Eq 14),",
        "entering as the factor (1 - INH_IFN) on kinfect * vextra * U.",
        "Paper-specific covariate."
      ),
      source_name = "C_IFN (Franco 2021 Eq 14)"
    ),
    STUDY_SLOWGROWTH = list(
      description = "1 = slow-growth assay batch; 0 = fast-growth assay batch (reference)",
      units = "(binary)",
      type = "categorical",
      reference_category = "0 (fast-growth batch)",
      notes = paste(
        "Franco 2021 estimated different population means for the infection",
        "rate constant (kinfect) and the virus synthesis rate constant",
        "(ksyn) between batches of assays with fast and slow viral-growth",
        "profiles (Materials and Methods, Batch-to-batch variability; Figure",
        "S1). This indicator selects the slow-growth Table 1 values of",
        "kinfect and ksyn when 1, and the fast-growth values (reference)",
        "when 0. A simulation of a new assay defaults to 0 (fast-growth",
        "batch). Well-formed member of the auto-approved STUDY_<id> family:",
        "the two series are experiment batches within one study rather than",
        "registered trials, and the indicator carries an experimental-batch",
        "factor, not a biological difference."
      ),
      source_name = "batch (fast/slow growth), Franco 2021 Table 1"
    )
  )

  population <- list(
    species = "in vitro (HT-1080 human fibrosarcoma cells)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    cell_line = "HT-1080 (ATCC CCL-121); human connective-tissue (fibrosarcoma) cell line",
    virus_strain = "Chikungunya virus vaccine strain 181/clone 25 (BEI Resources)",
    inoculum = paste(
      "Multiplicity of infection 0.1 PFU/cell. Target initial uninfected",
      "host cells = 10^6.30 ~ 1.995e6 cells/mL (Table 1 Log_U fixed);",
      "initial infected cells = 10^4.73 ~ 5.37e4 cells/mL (Table 1 Log_I",
      "estimated); estimated residual extracellular virus ICVextra = 2330",
      "PFU/mL at assay initiation."
    ),
    disease_state = paste(
      "CHIKV in vitro replication experiments in HT-1080 cells maintained",
      "in MEM with 10% FBS at 37 C, 5% CO2. Viral supernatant sampled",
      "daily over three days (monotherapy) or on day 2 (combination) and",
      "quantified by plaque assay on Vero cells (log10 PFU/mL). The Beal",
      "M3 method (S-ADAPT) handled samples below the plaque-assay limit of",
      "detection."
    ),
    dose_range = paste(
      "Static drug concentrations (no PK dosing) as monotherapy and in",
      "FAV + IFN combinations. FAV 0-157 ug/mL; RBV 0-1000 ug/mL; IFN",
      "0-10000 IU/mL. Combination experiments crossed 6 FAV by 6 IFN",
      "concentrations."
    ),
    notes = paste(
      "Single experiment per drug regimen with three independent replicate",
      "samples. Franco 2021 fixed the between-curve variability for all",
      "parameters to a final coefficient of variation of 10% (replicate",
      "variability was small); this CV is NOT encoded as etas here -- the",
      "registry uses the typical-value mechanism. Model fit and parameter",
      "estimation performed in S-ADAPT (version 1.57) via Monte Carlo",
      "parametric expectation maximization; simulations in the original",
      "paper used Berkeley Madonna (version 8.3.18). This file carries the",
      "HT-1080 column of Table 1."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Host-cell infection and virus synthesis (Franco 2021 Table 1).
    # kinfect and ksyn differ between the fast- and slow-growth assay
    # batches; the STUDY_SLOWGROWTH covariate selects between them in
    # model(). log10kinfect is kept on the log10 scale (the paper's form)
    # and back-transformed via kinfect <- 10^log10kinfect.
    # ---------------------------------------------------------------------
    log10kinfect_fast <- fixed(-8.53)
    label("log10 2nd-order infection rate constant, fast-growth batch (mL/PFU/h)")
    # Table 1 'Log10 (kinfect) fast', HT-1080 = -8.53 (RSE 2.6 percent).

    log10kinfect_slow <- fixed(-7.91)
    label("log10 2nd-order infection rate constant, slow-growth batch (mL/PFU/h)")
    # Table 1 'Log10 (kinfect) slow', HT-1080 = -7.91 (RSE 1.3 percent).

    lksyn_fast <- fixed(log(31.3))
    label("ksyn -- intracellular-virus synthesis rate constant, fast-growth batch (1/h)")
    # Table 1 'ksyn fast', HT-1080 = 31.3 1/h (RSE 20.3 percent).

    lksyn_slow <- fixed(log(5.83))
    label("ksyn -- intracellular-virus synthesis rate constant, slow-growth batch (1/h)")
    # Table 1 'ksyn slow', HT-1080 = 5.83 1/h (RSE 14.3 percent).

    lktr <- fixed(log(5 / 0.965))
    label("ktr -- transit rate constant for infected cells and intracellular virus (1/h)")
    # Table 1 'TDelay = 5/ktr', HT-1080 = 0.965 h (RSE 55.7 percent) -> ktr = 5/0.965 = 5.18 1/h.

    lklossvirus <- fixed(log(1 / 18.7))
    label("klossvirus -- first-order loss rate constant for extracellular virus (1/h)")
    # Table 1 'MSTVirus = 1/kloss,virus', HT-1080 = 18.7 h (RSE 5.9 percent) -> kloss = 1/18.7 1/h.

    log10U0 <- fixed(6.30)
    label("log10 initial number of uninfected host cells (cells/mL)")
    # Table 1 'Log_U' = 6.30 (fixed); U(0) = 10^6.30 ~ 1.995e6 cells/mL.

    log10I0 <- fixed(4.73)
    label("log10 initial number of infected host cells, ICI1 (cells/mL)")
    # Table 1 'Log_I', HT-1080 = 4.73 (RSE 1.8 percent); infected1(0) = 10^4.73.

    icvextra <- fixed(2330)
    label("ICVextra -- initial residual extracellular virus (PFU/mL)")
    # Table 1 'ICVextra', HT-1080 = 2330 PFU/mL (RSE 9.5 percent).

    # ---------------------------------------------------------------------
    # IFN inhibition of cellular infection (Franco 2021 Eq 14, Table 1).
    # Imax_IFN fixed to 1.
    # ---------------------------------------------------------------------
    imax_ifn <- fixed(1)
    label("Imax_IFN -- maximum extent of IFN inhibition of cellular infection (fraction)")
    # Methods: ImaxIFN fixed to 1. Results: I values fixed to 1.

    lic50_ifn <- fixed(log(4.86))
    label("IC50_IFN -- IFN concentration causing 50 percent of Imax_IFN (IU/mL)")
    # Table 1 'IC50,IFN', HT-1080 = 4.86 IU/mL (RSE 20.3 percent).

    lhill_ifn <- fixed(log(0.902))
    label("Hill_IFN -- Hill coefficient for IFN inhibition (unitless)")
    # Table 1 'HillIFN', HT-1080 = 0.902 (RSE 61.2 percent).

    # ---------------------------------------------------------------------
    # FAV inhibition of vi4 -> vi5 maturation (Franco 2021 Eqs 15,17).
    # Imax_FAV fixed to 1.
    # ---------------------------------------------------------------------
    imax_fav <- fixed(1)
    label("Imax_FAV -- maximum extent of FAV inhibition of vi4->vi5 transit (fraction)")
    # Methods: ImaxFAV fixed to 1.0.

    lic50_fav <- fixed(log(24.6))
    label("IC50_FAV -- FAV concentration causing 50 percent of Imax_FAV (ug/mL)")
    # Table 1 'IC50,FAV', HT-1080 = 24.6 ug/mL (RSE 16.3 percent).

    lhill_fav <- fixed(log(1.04))
    label("Hill_FAV -- Hill coefficient for FAV inhibition (unitless)")
    # Table 1 'HillFAV', HT-1080 = 1.04 (RSE 12.8 percent).

    # ---------------------------------------------------------------------
    # RBV inhibition of vi4 -> vi5 maturation (Franco 2021 Eqs 16,17) and
    # RBV cytotoxicity (Eq 7). Imax_RBV fixed to 1; cytotoxicity Hill
    # fixed to 1.
    # ---------------------------------------------------------------------
    imax_rbv <- fixed(1)
    label("Imax_RBV -- maximum extent of RBV inhibition of vi4->vi5 transit (fraction)")
    # Methods: ImaxRBV fixed to 1.0.

    lic50_rbv <- fixed(log(294))
    label("IC50_RBV -- RBV concentration causing 50 percent of Imax_RBV (ug/mL)")
    # Table 1 'IC50,RBV', HT-1080 = 294 ug/mL (RSE 14.4 percent).

    lhill_rbv <- fixed(log(1.08))
    label("Hill_RBV -- Hill coefficient for RBV inhibition (unitless)")
    # Table 1 'HillRBV', HT-1080 = 1.08 (RSE 30.6 percent).

    kmax_rbv <- fixed(0.1)
    label("kmaxRBV -- maximum RBV cytotoxicity rate constant (1/h)")
    # Table 1 'kmaxRBV' = 0.1 1/h (fixed).

    lsc50_rbv <- fixed(log(150))
    label("SC50_RBV -- RBV concentration causing 50 percent of kmaxRBV (ug/mL)")
    # Table 1 'SC50,RBV' = 150 ug/mL (fixed).

    # ---------------------------------------------------------------------
    # Residual error (Franco 2021 Table 1 'SDin'; additive on log10 PFU/mL
    # scale, Beal M3 for BLQ).
    # ---------------------------------------------------------------------
    addSd <- fixed(0.420)
    label("addSd -- additive residual SD on log10 PFU/mL scale (unitless)")
    # Table 1 'SDin', HT-1080 = 0.420 (RSE 5.4 percent).
  })

  model({
    # ================================================================
    # 1. Back-transform parameters; select batch-specific kinfect, ksyn.
    #    STUDY_SLOWGROWTH = 0 -> fast-growth batch (reference); = 1 ->
    #    slow-growth batch (Franco 2021 Table 1 fast/slow columns).
    # ================================================================
    log10kinfect <- log10kinfect_fast * (1 - STUDY_SLOWGROWTH) +
      log10kinfect_slow * STUDY_SLOWGROWTH
    lksyn <- lksyn_fast * (1 - STUDY_SLOWGROWTH) +
      lksyn_slow * STUDY_SLOWGROWTH

    kinfect <- 10^log10kinfect
    ksyn <- exp(lksyn)
    ktr <- exp(lktr)
    klossvirus <- exp(lklossvirus)
    ic50_ifn <- exp(lic50_ifn)
    hill_ifn <- exp(lhill_ifn)
    ic50_fav <- exp(lic50_fav)
    hill_fav <- exp(lhill_fav)
    ic50_rbv <- exp(lic50_rbv)
    hill_rbv <- exp(lhill_rbv)
    sc50_rbv <- exp(lsc50_rbv)

    # ================================================================
    # 2. Initial conditions (Franco 2021 Eqs 1-13).
    #    U(0) = 10^Log_U; infected1(0) = 10^Log_I; vextra(0) = ICVextra;
    #    the remaining infected and intracellular-virus stages start at 0.
    # ================================================================
    uninfected(0) <- 10^log10U0
    infected1(0) <- 10^log10I0
    vextra(0) <- icvextra

    # ================================================================
    # 3. Drug-effect terms.
    #    INH_IFN (Eq 14): fractional inhibition of cellular infection.
    #    INH (Eqs 15-17): competitive FAV + RBV inhibition of vi4 -> vi5.
    #    k_cytotox (Eq 7): RBV cytotoxicity, Hill fixed to 1.
    #    The 1e-30 floors guard CONC^Hill at a concentration of exactly 0
    #    (Hill_* > 0 always, so the floor only affects the 0^0 limit).
    # ================================================================
    cfav <- CONC_FAV_UGML + 1e-30
    crbv <- CONC_RBV_UGML + 1e-30
    cifn <- CONC_IFN_IUML + 1e-30

    inh_ifn <- imax_ifn * cifn^hill_ifn /
      (cifn^hill_ifn + ic50_ifn^hill_ifn)

    eff_fav <- (cfav / ic50_fav)^hill_fav
    eff_rbv <- (crbv / ic50_rbv)^hill_rbv
    inh <- (imax_fav * eff_fav + imax_rbv * eff_rbv) /
      (eff_fav + eff_rbv + 1)

    k_cytotox <- kmax_rbv * crbv / (crbv + sc50_rbv)

    # ================================================================
    # 4. ODE system (Franco 2021 Eqs 1-13).
    #    keq = 100 1/h and the factor 100 on ksyn are the rapid-equilibrium
    #    device (Methods, Viral replication) that synchronises virus
    #    release from vi5 with infected-cell death at infected5. Only the
    #    first infected stage (infected1) synthesises virus (Eq 8). IFN
    #    reduces the infection of uninfected cells (Eqs 1-2) but not the
    #    consumption of vextra (Eq 13), per the paper.
    # ================================================================
    d/dt(uninfected) <- -kinfect * (1 - inh_ifn) * vextra * uninfected -
      k_cytotox * uninfected
    d/dt(infected1) <- kinfect * (1 - inh_ifn) * vextra * uninfected -
      k_cytotox * infected1 - ktr * infected1
    d/dt(infected2) <- ktr * infected1 - k_cytotox * infected2 - ktr * infected2
    d/dt(infected3) <- ktr * infected2 - k_cytotox * infected3 - ktr * infected3
    d/dt(infected4) <- ktr * infected3 - k_cytotox * infected4 - ktr * infected4
    d/dt(infected5) <- ktr * infected4 - k_cytotox * infected5 - ktr * infected5
    d/dt(vi1) <- ksyn * 100 * infected1 - 100 * vi1 - ktr * vi1 -
      k_cytotox * vi1
    d/dt(vi2) <- ktr * (vi1 - vi2) - k_cytotox * vi2
    d/dt(vi3) <- ktr * (vi2 - vi3) - k_cytotox * vi3
    d/dt(vi4) <- ktr * (vi3 - vi4) - k_cytotox * vi4
    d/dt(vi5) <- ktr * ((1 - inh) * vi4 - vi5) - k_cytotox * vi5
    d/dt(vextra) <- ktr * vi5 - klossvirus * vextra -
      kinfect * vextra * uninfected

    # ================================================================
    # 5. Observation: log10 PFU/mL of extracellular virus.
    #    Plaque-assay limit of detection handled by the Beal M3 method in
    #    the original fit. The 1e-30 floor avoids -Inf when vextra is
    #    exactly 0.
    # ================================================================
    log10_viral_load <- log10(vextra + 1e-30)
    log10_viral_load ~ add(addSd)
  })
}
