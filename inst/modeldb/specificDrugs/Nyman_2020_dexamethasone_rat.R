Nyman_2020_dexamethasone_rat <- function() {
  description <- paste(
    "Preclinical (rat precision-cut lung slices, ex vivo). QSP.",
    "Nyman 2020 hypothesis B ('direct inactivation of NF-kB'), the accepted",
    "mechanistic model of the sustained anti-inflammatory response of",
    "alveolar macrophages to dexamethasone. Lipopolysaccharide (LPS) in the",
    "buffer activates TLR4 through a saturable term; active TLR4 releases",
    "NF-kB from its IkB-alpha complex; free NF-kB drives transcription of",
    "IkB-alpha mRNA (negative feedback through IkB-alpha protein) and of TNF",
    "mRNA, which is translated and secreted as TNF that accumulates in the",
    "buffer. Dexamethasone binds the glucocorticoid receptor (total receptor",
    "fixed at 1) and the dexamethasone-GR complex inhibits TNF transcription;",
    "slow release of dexamethasone from the complex explains the response",
    "sustained after washout. 9 ODEs, 16 rate parameters plus an",
    "experiment-series scale factor. Buffer concentrations of LPS and",
    "dexamethasone are time-varying covariates (washout = step to 0).",
    "Deterministic: no IIV and no residual error. The published protocol",
    "starts every experiment after a 700 h run-in with no LPS and no",
    "dexamethasone from these initial conditions, with secreted TNF reset to",
    "0 at the start of each experiment and at every buffer change.",
    sep = " "
  )
  reference <- paste(
    "Nyman E, Lindh M, Lovfors W, Simonsson C, Persson A, Eklund D,",
    "Gustafsson M, Ghosh M, Cedersund G. Mechanisms of a Sustained",
    "Anti-inflammatory Drug Response in Alveolar Macrophages Unraveled with",
    "Mathematical Modeling. CPT Pharmacometrics Syst Pharmacol.",
    "2020;9(12):707-717. doi:10.1002/psp4.12568. PMCID: PMC7762867.",
    "Model equations from the Methods; the parameter set is one accepted",
    "set of the authors' deposited ensemble (Supporting Information 2,",
    "Code_HypothesisB/values_alldata.mat).",
    sep = " "
  )
  vignette <- "Nyman_2020_dexamethasone"

  paper_specific_compartments <- c(
    "tlr4",
    "tlr4_act",
    "nfkb",
    "nfkb_ikb",
    "ikb",
    "ikb_mrna",
    "gr_dex",
    "tnf_mrna"
  )

  units <- list(
    time = "h",
    dosing = "uM (dexamethasone) and ng/mL (LPS) as buffer-concentration covariates; no administered events",
    concentration = "pg/mg tissue (secreted TNF); arbitrary units (intracellular states)"
  )

  covariateData <- list(
    CONC_DEXAMETHASONE_UM = list(
      description = "Dexamethasone concentration in the lung-slice incubation buffer",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: the applied concentration while dexamethasone is in",
        "the buffer and 0 after a washout (the paper assumes complete",
        "removal at each buffer change; Discussion). Tested values 0, 0.3",
        "and 3 uM (Figure 3c / 4c, Figure 5b). Enters the binding term",
        "von = kon * Dexa * (1 - DexaGR) (Methods)."
      ),
      source_name = "Dexa"
    ),
    STIM_LIPOPOLYSACCHARIDE_NGML = list(
      description = "Lipopolysaccharide (E. coli) concentration in the lung-slice incubation buffer",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: 0 before stimulation and the applied concentration",
        "after it. Tested values 10-1000 ng/mL (dose-response, Figure 3a /",
        "4a), 100 and 1000 ng/mL (time course, Figure 3b / 4b) and",
        "100 ng/mL in every dexamethasone experiment. Enters the saturable",
        "TLR4 activation v1 = k1 * LPS * TLR4 / (Km1 + LPS) (Methods)."
      ),
      source_name = "LPS"
    ),
    STUDY_NYMAN2020DEXA = list(
      description = "1 = record from the dexamethasone experiment series; 0 = LPS-only series",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (LPS-only dose-response and time-course series, Figure 3a-b / 4a-b)",
      notes = paste(
        "Selects the measurement scale of the observed TNF. The LPS-only",
        "series are compared with the model TNF directly; every series",
        "that includes dexamethasone (Figure 4c, Figure 6b and Figure S6,",
        "including their no-dexamethasone positive controls) is compared",
        "with ky * TNF, where ky is the correction factor for the scaling",
        "difference between the LPS and dexamethasone experiments (Methods,",
        "Data processing)."
      ),
      source_name = "scale (cost_simple.m)"
    )
  )

  compartmentData <- list(
    tlr4 = list(analyte = "inactive Toll-like receptor 4", units = "a.u.", specimen = "tissue", verified = TRUE),
    tlr4_act = list(
      analyte = "active Toll-like receptor 4 (TLR4a)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    nfkb = list(analyte = "free active NF-kB (NFKBa)", units = "a.u.", specimen = "tissue", verified = TRUE),
    nfkb_ikb = list(
      analyte = "NF-kB bound to IkB-alpha (NFKBoIKB, inactive)",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    ikb = list(analyte = "free IkB-alpha protein", units = "a.u.", specimen = "tissue", verified = TRUE),
    ikb_mrna = list(analyte = "IkB-alpha mRNA", units = "a.u.", specimen = "tissue", verified = TRUE),
    gr_dex = list(
      analyte = "dexamethasone-glucocorticoid receptor complex (DexaGR), fraction of total receptor",
      units = "a.u.",
      specimen = "tissue",
      verified = TRUE
    ),
    tnf_mrna = list(analyte = "TNF mRNA", units = "a.u.", specimen = "tissue", verified = TRUE),
    tnf = list(
      analyte = "secreted TNF accumulated in the incubation buffer",
      units = "pg/mg tissue",
      specimen = "culture medium",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Wistar Han, male; precision-cut lung slices, ex vivo)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "225-300 g",
    sex_female_pct = 0,
    disease_state = "healthy drug-naive rats; lung slices stimulated ex vivo with LPS",
    dose_range = paste(
      "LPS 10-1000 ng/mL in the buffer; dexamethasone 0.3 or 3 uM for a",
      "1 h pre-treatment, either kept in the buffer or washed out, and 3 uM",
      "for 1 h followed by a 0, 16 or 22 h wash before 100 ng/mL LPS.",
      sep = " "
    ),
    regions = "Sweden (Gothenburg; AstraZeneca and Linkoping University)",
    notes = paste(
      "500 um lung slices (three per 15 mL buffer dish) from drug-naive",
      "rats; TNF measured by ELISA in the buffer and normalised to slice",
      "weight (pg/mg tissue). 2-6 repeats per experiment, taken from",
      "different slices of the same animal, so the maximal SEM of each",
      "series was used as its measurement error (Methods; Supporting",
      "Information 1). 51 data points: 37 training points (Figure 4a-c)",
      "and 14 test points from the wash experiment (Figure 5b / 6b).",
      sep = " "
    )
  )

  paper_specific_parameters <- c(
    "lkbas_tlr4",
    "lkdeact_tlr4",
    "lkbind_nfkb_ikb",
    "lktx_ikb",
    "lktl_ikb",
    "lktx_tnf",
    "lktl_tnf",
    "lkinh_gr_dex",
    "lky_dexa"
  )

  ini({
    # Point estimates: Supporting Information 2, Code_HypothesisB,
    # values_alldata.mat, row 2140 -- one of the authors' parameter sets
    # accepted against all 51 data points (stored cost 65 < chi2(0.05, 51) = 69).
    # Columns follow the parameter order of Macrophage_simple.txt. The deposit
    # stores every value to two significant figures, which moves the cost of
    # its best rows above the threshold (the stored-cost-63 row recomputes to
    # 73.7); row 2140 has the lowest recomputed cost of all deposited rows
    # with a stored cost of 66 or less. The paper prints no point estimates (the
    # ensemble is shown in Figure S7).
    lkbas_tlr4 <- log(0.014)
    label("Basal TLR4 activation rate constant kbas1 (1/h)") # values_alldata.mat row 2140, kbas1 = 0.014
    lkact_tlr4 <- log(0.26)
    label("Maximal LPS-driven TLR4 activation rate constant k1 (1/h)") # values_alldata.mat row 2140, k1 = 0.26
    lkm_lps <- log(330)
    label("LPS concentration for half-maximal TLR4 activation Km1 (ng/mL)") # values_alldata.mat row 2140, Km1 = 330
    lkdeact_tlr4 <- log(0.12)
    label("TLR4 deactivation rate constant k2 (1/h)") # values_alldata.mat row 2140, k2 = 0.12
    lkrel_nfkb <- log(12)
    label("Release of NF-kB from NF-kB-IkB driven by active TLR4, k3; per arbitrary unit (1/h)") # values_alldata.mat row 2140, k3 = 12
    lkbind_nfkb_ikb <- log(42)
    label("Association of NF-kB with IkB-alpha k4; per arbitrary unit (1/h)") # values_alldata.mat row 2140, k4 = 42
    lktx_ikb <- log(0.014)
    label("NF-kB-driven IkB-alpha mRNA transcription k5 (1/h)") # values_alldata.mat row 2140, k5 = 0.014
    lktl_ikb <- log(830)
    label("IkB-alpha translation k6 (1/h)") # values_alldata.mat row 2140, k6 = 830
    lktx_tnf <- log(990)
    label("NF-kB-driven TNF mRNA transcription k7 (1/h)") # values_alldata.mat row 2140, k7 = 990
    lktl_tnf <- log(2.7)
    label("TNF translation and secretion k8; per mg tissue (pg/mg/(1/h))") # values_alldata.mat row 2140, k8 = 2.7
    lkdeg_ikb_mrna <- log(0.036)
    label("IkB-alpha mRNA degradation kdeg1 (1/h)") # values_alldata.mat row 2140, kdeg1 = 0.036
    lkdeg_ikb <- log(0.0054)
    label("Free IkB-alpha protein degradation kdeg2 (1/h)") # values_alldata.mat row 2140, kdeg2 = 0.0054
    lkdeg_tnf_mrna <- log(21)
    label("TNF mRNA degradation kdeg3 (1/h)") # values_alldata.mat row 2140, kdeg3 = 21
    lkon <- log(0.36)
    label("Dexamethasone-GR association rate constant kon (1/(uM*h))") # values_alldata.mat row 2140, kon = 0.36
    lkoff <- log(0.085)
    label("Dexamethasone-GR dissociation rate constant koff (1/h)") # values_alldata.mat row 2140, koff = 0.085; Results 'Treatment schemes': koff estimated to 0.08-0.1 /h
    lkinh_gr_dex <- log(18)
    label("Inhibition of TNF transcription by the dexamethasone-GR complex kB1; per arbitrary unit (unitless)") # values_alldata.mat row 2140, kB1 = 18
    # ky is not a free parameter in the authors' code: cost_simple.m computes it
    # by linear least squares (lscov) given the other 16 values. The row stores
    # 1.8, its value for the unrounded set; the same lscov step on the rounded
    # values above gives 1.71, kept here at the deposit's two significant
    # figures. With it the authors' cost is 63.8 on all 51 points (< 69) and
    # 48.9 on the 37 training points (< 52); with 1.8 it would be 72.3.
    lky_dexa <- log(1.7)
    label("TNF scale factor ky of the dexamethasone experiment series (unitless)") # cost_simple.m lscov on values_alldata.mat row 2140 (stored scale 1.8); Methods 'Data processing': estimated in the range 1.5-1.9
  })

  model({
    kbas_tlr4 <- exp(lkbas_tlr4)
    kact_tlr4 <- exp(lkact_tlr4)
    km_lps <- exp(lkm_lps)
    kdeact_tlr4 <- exp(lkdeact_tlr4)
    krel_nfkb <- exp(lkrel_nfkb)
    kbind_nfkb_ikb <- exp(lkbind_nfkb_ikb)
    ktx_ikb <- exp(lktx_ikb)
    ktl_ikb <- exp(lktl_ikb)
    ktx_tnf <- exp(lktx_tnf)
    ktl_tnf <- exp(lktl_tnf)
    kdeg_ikb_mrna <- exp(lkdeg_ikb_mrna)
    kdeg_ikb <- exp(lkdeg_ikb)
    kdeg_tnf_mrna <- exp(lkdeg_tnf_mrna)
    kon <- exp(lkon)
    koff <- exp(lkoff)
    kinh_gr_dex <- exp(lkinh_gr_dex)
    ky_dexa <- exp(lky_dexa)

    # Reaction rates (Methods, 'Mathematical modeling'; hypothesis B).
    # Total glucocorticoid receptor is fixed at 1, so the free receptor is
    # 1 - gr_dex.
    v_bas <- kbas_tlr4 * tlr4
    v_act <- kact_tlr4 * STIM_LIPOPOLYSACCHARIDE_NGML * tlr4 / (km_lps + STIM_LIPOPOLYSACCHARIDE_NGML)
    v_deact <- kdeact_tlr4 * tlr4_act
    v_rel <- krel_nfkb * nfkb_ikb * tlr4_act
    v_bind <- kbind_nfkb_ikb * nfkb * ikb
    v_tx_ikb <- ktx_ikb * nfkb
    v_tl_ikb <- ktl_ikb * ikb_mrna
    v_tx_tnf <- ktx_tnf * nfkb / (1 + kinh_gr_dex * gr_dex)
    v_tl_tnf <- ktl_tnf * tnf_mrna
    v_on <- kon * CONC_DEXAMETHASONE_UM * (1 - gr_dex)
    v_off <- koff * gr_dex

    d/dt(tlr4) <- -v_act + v_deact - v_bas
    d/dt(tlr4_act) <- v_act - v_deact + v_bas
    d/dt(nfkb) <- v_rel - v_bind
    d/dt(nfkb_ikb) <- -v_rel + v_bind
    d/dt(ikb) <- v_tl_ikb - v_bind - kdeg_ikb * ikb
    d/dt(ikb_mrna) <- v_tx_ikb - kdeg_ikb_mrna * ikb_mrna
    d/dt(gr_dex) <- v_on - v_off
    d/dt(tnf_mrna) <- v_tx_tnf - kdeg_tnf_mrna * tnf_mrna
    d/dt(tnf) <- v_tl_tnf

    # Initial conditions of the published model (Methods; Macrophage_simple.txt).
    tlr4(0) <- 1
    tlr4_act(0) <- 1
    nfkb(0) <- 1
    nfkb_ikb(0) <- 1
    ikb(0) <- 1
    ikb_mrna(0) <- 1
    gr_dex(0) <- 0
    tnf_mrna(0) <- 1
    tnf(0) <- 1

    # Measured TNF (Methods, y_hat = ky * TNF): ky applies to the
    # dexamethasone experiment series only.
    tnf_measured <- tnf * (1 + (ky_dexa - 1) * STUDY_NYMAN2020DEXA)
  })
}
