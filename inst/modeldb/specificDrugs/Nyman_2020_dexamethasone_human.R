Nyman_2020_dexamethasone_human <- function() {
  description <- paste(
    "QSP. Hypothetical human treatment-scheme projection of the Nyman 2020",
    "alveolar-macrophage dexamethasone model (hypothesis B, 'direct",
    "inactivation of NF-kB'), used by the authors to compare once- to",
    "24-times-daily dexamethasone at the same total daily dose. The",
    "intracellular TLR4 / NF-kB / IkB-alpha / TNF network and its rate",
    "parameters are those fitted to rat lung-slice data (see",
    "Nyman_2020_dexamethasone_rat); two assumed parameters adapt it to a",
    "patient: dexamethasone given as boluses that raise its plasma",
    "concentration (uM) and decline mono-exponentially with a 4 h half-life,",
    "and first-order TNF elimination at 5.65 /h. Inflammation is a constant",
    "LPS stimulus (1 ng/mL in the published scenario). Not fitted to human",
    "data. Deterministic: no IIV and no residual error. The published",
    "protocol starts after a 700 h run-in with no LPS from these initial",
    "conditions (TNF reset to 0), then 72 h of LPS before the first dose.",
    sep = " "
  )
  reference <- paste(
    "Nyman E, Lindh M, Lovfors W, Simonsson C, Persson A, Eklund D,",
    "Gustafsson M, Ghosh M, Cedersund G. Mechanisms of a Sustained",
    "Anti-inflammatory Drug Response in Alveolar Macrophages Unraveled with",
    "Mathematical Modeling. CPT Pharmacometrics Syst Pharmacol.",
    "2020;9(12):707-717. doi:10.1002/psp4.12568. PMCID: PMC7762867.",
    "Treatment-scheme model from the Results ('Treatment schemes'),",
    "Figure 7 and Supporting Information 2 (Code_HypothesisB,",
    "Macrophage_treatment.txt and plot_treatment.m); network parameters",
    "from Code_HypothesisB/values_alldata.mat.",
    sep = " "
  )
  vignette <- "Nyman_2020_dexamethasone"
  dosing <- "central"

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
    dosing = "uM (each bolus is the rise in plasma dexamethasone concentration it produces)",
    concentration = "uM (dexamethasone); arbitrary units (TNF and intracellular states)"
  )

  covariateData <- list(
    STIM_LIPOPOLYSACCHARIDE_NGML = list(
      description = "Lipopolysaccharide concentration representing the inflammatory stimulus",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The published scenario simulates disease as a constant infusion",
        "delivering 1 ng/mL LPS at steady state (Results, 'Treatment",
        "schemes'; plot_treatment.m dose_LPS = 1), applied for 72 h before",
        "the first dexamethasone dose. Enters the saturable TLR4 activation",
        "v1 = k1 * LPS * TLR4 / (Km1 + LPS)."
      ),
      source_name = "LPS"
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
    tnf = list(analyte = "TNF at the site of inflammation", units = "a.u.", specimen = "plasma", verified = TRUE),
    central = list(
      analyte = "dexamethasone (elevation of plasma concentration)",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human (hypothetical patients; network parameters from rat lung slices)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "hypothetical patients with an inflammatory disease (high TNF at the site of inflammation)",
    dose_range = paste(
      "The same total daily dose, corresponding to a 0.3 uM elevation of",
      "plasma dexamethasone, given as 1 x 0.3, 2 x 0.15, 3 x 0.1 or",
      "24 x 0.0125 uM per day (Figure 7).",
      sep = " "
    ),
    notes = paste(
      "A simulation scenario, not a fitted population. The intracellular",
      "parameters come from the rat precision-cut lung-slice fit; the",
      "dexamethasone plasma half-life (4 h) is taken from Queckenberg et",
      "al. (ref. 26) and the TNF elimination rate (5.65 /h) from Held et",
      "al. (ref. 27).",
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
    "lkinh_gr_dex"
  )

  ini({
    # Network parameters: Supporting Information 2, Code_HypothesisB,
    # values_alldata.mat, row 2140 -- identical to Nyman_2020_dexamethasone_rat
    # (two significant figures as deposited; the paper prints no point
    # estimates, Figure 7 uses the accepted all-data ensemble).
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
    label("TNF translation and release k8 (1/h)") # values_alldata.mat row 2140, k8 = 2.7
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

    # Treatment-scheme parameters assumed by the authors (Results,
    # 'Treatment schemes'; Figure 7 legend).
    lkel <- fixed(log(log(2) / 4))
    label("Dexamethasone plasma elimination rate constant; half-life 4 h (1/h)") # Results 'Treatment schemes': half-life 4 h (Queckenberg, ref. 26); Macrophage_treatment.txt Dexa*(1/2)^(time/4)
    lkout_tnf <- fixed(log(5.65))
    label("First-order TNF elimination rate constant (1/h)") # Results 'Treatment schemes' and Figure 7 legend: 5.65 per hour (Held, ref. 27); Macrophage_treatment.txt '- 5.65 * TNF'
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
    kel <- exp(lkel)
    kout_tnf <- exp(lkout_tnf)

    # Reaction rates (Methods, hypothesis B); total receptor fixed at 1.
    v_bas <- kbas_tlr4 * tlr4
    v_act <- kact_tlr4 * STIM_LIPOPOLYSACCHARIDE_NGML * tlr4 / (km_lps + STIM_LIPOPOLYSACCHARIDE_NGML)
    v_deact <- kdeact_tlr4 * tlr4_act
    v_rel <- krel_nfkb * nfkb_ikb * tlr4_act
    v_bind <- kbind_nfkb_ikb * nfkb * ikb
    v_tx_ikb <- ktx_ikb * nfkb
    v_tl_ikb <- ktl_ikb * ikb_mrna
    v_tx_tnf <- ktx_tnf * nfkb / (1 + kinh_gr_dex * gr_dex)
    v_tl_tnf <- ktl_tnf * tnf_mrna
    v_on <- kon * central * (1 - gr_dex)
    v_off <- koff * gr_dex

    d/dt(tlr4) <- -v_act + v_deact - v_bas
    d/dt(tlr4_act) <- v_act - v_deact + v_bas
    d/dt(nfkb) <- v_rel - v_bind
    d/dt(nfkb_ikb) <- -v_rel + v_bind
    d/dt(ikb) <- v_tl_ikb - v_bind - kdeg_ikb * ikb
    d/dt(ikb_mrna) <- v_tx_ikb - kdeg_ikb_mrna * ikb_mrna
    d/dt(gr_dex) <- v_on - v_off
    d/dt(tnf_mrna) <- v_tx_tnf - kdeg_tnf_mrna * tnf_mrna
    d/dt(tnf) <- v_tl_tnf - kout_tnf * tnf
    # Plasma dexamethasone: each bolus adds its concentration rise, which
    # decays with the 4 h half-life (Macrophage_treatment.txt
    # Dexa_dynamic = Dexa * (1/2)^(time/4), with the residual concentration
    # carried into each new dose in plot_treatment.m).
    d/dt(central) <- -kel * central

    tlr4(0) <- 1
    tlr4_act(0) <- 1
    nfkb(0) <- 1
    nfkb_ikb(0) <- 1
    ikb(0) <- 1
    ikb_mrna(0) <- 1
    gr_dex(0) <- 0
    tnf_mrna(0) <- 1
    tnf(0) <- 1

    Cc <- central
  })
}
