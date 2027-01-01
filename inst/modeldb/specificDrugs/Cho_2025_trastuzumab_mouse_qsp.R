Cho_2025_trastuzumab_mouse_qsp <- function() {
  description <- paste(
    "QSP (preclinical, mouse). Nonlinear compartmental model of specific and",
    "nonspecific antibody uptake in a HER2-positive KPL-4 breast-cancer",
    "xenograft, fitted simultaneously to SPECT time-activity curves of the",
    "tumour-targeting anti-HER2 antibody (trastuzumab, hu4D5) and the",
    "non-targeting anti-gD control antibody (hu5B6), each labelled with a",
    "non-residualizing [125I]SIB prosthetic group and with a residualizing",
    "111In-DOTA chelate. Seven states, all in nanomoles: blood, a peripheral",
    "tissue compartment, free antibody in the tumour interstitium, free",
    "cell-surface HER2, the antibody-HER2 complex, and two intracellular",
    "catabolite pools, one filled by nonspecific pinocytosis of free antibody",
    "and one by receptor-mediated internalisation of the complex. HER2 is",
    "synthesised and degraded at a fixed 10 h turnover half-life; binding uses",
    "fixed in-vitro association and dissociation rates; the residualizing label",
    "leaves the catabolite pools first order, while the non-residualizing label",
    "does not accumulate there. The tumour region-of-interest signal adds a",
    "fractional blood volume to the tissue concentration, so the model returns",
    "a non-residualizing (intact-antibody) and a residualizing",
    "(intact-plus-catabolised) tumour channel together with HER2 receptor",
    "occupancy. The non-targeting arm is selected with TRT_TRASTUZUMAB = 0,",
    "which switches the HER2 binding reaction off and leaves every disposition",
    "parameter unchanged, as the authors assumed. Fitted by scatter search to",
    "pooled data from 12 mice; the authors report no interindividual or",
    "residual-error model, so the model is deterministic.",
    sep = " "
  )
  reference <- paste(
    "Cho H, Fuentes E, Ferl GZ, Cheung A, Franc BL, Boswell CA, Tsai SP,",
    "Carter PJ, Marik J, Williams SP, Rafidi H. Measurement of specific and",
    "nonspecific tissue uptake of antibodies in tumor by SPECT imaging and",
    "nonlinear compartmental modeling. EJNMMI Res. 2025;15(1):18.",
    "doi:10.1186/s13550-025-01207-9",
    sep = " "
  )
  vignette <- "Cho_2025_trastuzumab_mouse_qsp"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/mL")

  # Catabolised-antibody pools in the tumour intracellular space. They are
  # mechanistic states of this model (one per uptake route) rather than
  # canonical disposition compartments, and only the residualizing 111In-DOTA
  # label is retained in them.
  paper_specific_compartments <- c("catabolite_pinocytosis", "catabolite_binding")

  # Nonspecific (pinocytotic) counterpart of the registered receptor-mediated
  # `kint`; the `_ns` qualifier follows the register's own nonspecific marker
  # (`fm_<payload>_ns`, `kupns_<organ>`).
  compartmentData <- list(
    central = list(analyte = "antibody", units = "nmol", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "antibody", units = "nmol", specimen = "tissue", verified = TRUE),
    isf = list(analyte = "antibody", units = "nmol", specimen = "tumor", verified = TRUE),
    target_isf = list(analyte = "HER2", units = "nmol", specimen = "tumor", verified = TRUE),
    complex_isf = list(analyte = "antibody-HER2 complex", units = "nmol", specimen = "tumor", verified = TRUE),
    catabolite_pinocytosis = list(
      analyte = "catabolised antibody",
      units = "nmol",
      specimen = "tumor",
      verified = TRUE
    ),
    catabolite_binding = list(analyte = "catabolised antibody", units = "nmol", specimen = "tumor", verified = TRUE)
  )

  covariateData <- list(
    TRT_TRASTUZUMAB = list(
      description = paste(
        "Indicator of which antibody the mouse received: 1 for the",
        "tumour-targeting anti-HER2 antibody (trastuzumab, clone hu4D5) and 0",
        "for the non-targeting anti-glycoprotein-D control antibody (clone",
        "hu5B6). Member of the auto-approved TRT_<treatment> family.",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (anti-gD, the non-targeting control antibody)",
      notes = paste(
        "Mice were randomised to one antibody and one radiolabel, n = 3 per",
        "group (Methods, 'SPECT-CT imaging'). The authors' first modelling",
        "assumption is that the parameters governing nonspecific antibody PK",
        "are equal for anti-gD and anti-HER2, so the indicator gates only the",
        "HER2 binding reaction (Supplementary Fig. 1 Eqn 6): the association",
        "rate used in model() is k1 * TRT_TRASTUZUMAB, which is 0 for anti-gD.",
        "Anti-gD shares the constant region of trastuzumab, which is why the",
        "authors chose it as the control (Discussion). Baseline value, held",
        "constant per animal.",
        sep = " "
      ),
      source_name = "anti-HER2 vs anti-gD"
    )
  )

  population <- list(
    species = "mouse (female C.B-17 SCID beige, KPL-4 human breast-cancer xenograft in the right mammary fat pad)",
    n_subjects = 12,
    n_studies = 1,
    sex_female_pct = 100,
    disease_state = paste(
      "HER2-expressing KPL-4 mammary-fat-pad xenograft; mean tumour volume at",
      "group assignment 320 +/- 43 mm^3 (caliper), mean excised tumour weight",
      "0.334 +/- 0.132 g at the 168 h terminal harvest.",
      sep = " "
    ),
    dose_range = paste(
      "Single intravenous dose of anti-HER2 or anti-gD at a final protein dose",
      "of 10 mg/kg, spiked with 1.85-7.4e6 Bq of [125I]SIB- or",
      "111In-DOTA-labelled antibody.",
      sep = " "
    ),
    regions = "United States (Genentech, South San Francisco)",
    notes = paste(
      "Four groups of n = 3: [125I]SIB-anti-gD, [125I]SIB-anti-HER2,",
      "111In-DOTA-anti-gD and 111In-DOTA-anti-HER2. SPECT-CT imaging to 168 h",
      "gave the blood and tumour time-activity curves the model was fitted to;",
      "heart time-activity curves were used as the blood input and corrected to",
      "%ID/mL by gamma counting of whole blood at 1, 24 and 168 h. The fit was",
      "pooled across animals, so inter-mouse differences are not represented",
      "(Methods, 'Compartmental modeling', assumption 2).",
      sep = " "
    )
  )

  ini({
    # ========================================================================
    # Systemic disposition. Table 1, "Fitted Parameters"; the transport terms
    # they enter are Supplementary Fig. 1 Eqns 1-3. All volumes are in mL and
    # all states are amounts in nmol, as the supplementary figure states.
    # ========================================================================
    lvc <- log(1.55); label("Central (blood) volume (mL)") # Table 1 'VCen' = 1.55 mL (%CV 7.3)
    lvp <- log(1.6); label("Peripheral tissue volume (mL)") # Table 1 'VPer' = 1.6 mL (%CV 9.0)
    lcl <- log(0.0071); label("Nonspecific clearance from blood (mL/h)") # Table 1 'CLns' = 0.0071 mL/h (%CV 16.9); Eqn 3 rate = CLns / VCen * C1
    lq <- log(0.13); label("Distribution clearance to peripheral tissue (mL/h)") # Table 1 'Q12' = 0.13 mL/h (%CV 28.5); Eqns 1-2

    # ========================================================================
    # Blood <-> tumour interstitium exchange. Supplementary Fig. 1 writes the
    # two directions as kinf * kp * C1 (Eqn 4, into the tumour) and kinf * C3
    # (Eqn 5, back to blood), i.e. two first-order rate constants acting on
    # amounts. They are encoded here as the canonical kin_tumor / kout_tumor
    # pair rather than as the paper's (kinf, kp): the paper's kp is a ratio of
    # AMOUNTS, not the concentration ratio that a `kp_<tissue>` partition
    # coefficient denotes: the equilibrium ratio of CONCENTRATIONS is
    # kp * vc / v_tumor_interstitial, larger by a factor of 28.
    # ========================================================================
    lkin_tumor <- log(0.12 * 0.032); label("Blood-to-tumour-interstitium extravasation rate constant (1/h)") # Table 1 'kinf' = 0.12 /h (%CV 29.8) times 'kp' = 0.032 (%CV 30.6); Supplementary Fig. 1 Eqn 4
    lkout_tumor <- log(0.12); label("Tumour-interstitium-to-blood return rate constant (1/h)") # Table 1 'kinf' = 0.12 /h (%CV 29.8); Supplementary Fig. 1 Eqn 5

    # ========================================================================
    # Internalisation and catabolite turnover. Table 1, "Fitted Parameters".
    # ========================================================================
    lkint_ns <- log(0.023); label("Nonspecific pinocytosis rate of free antibody into the tumour intracellular space (1/h)") # Table 1 'kns, int' = 0.023 /h (%CV 48.7); Supplementary Fig. 1 Eqn 8
    lkint <- log(0.08); label("Receptor-mediated internalisation rate of the antibody-HER2 complex (1/h)") # Table 1 'kint' = 0.08 /h (%CV 21.4); Supplementary Fig. 1 Eqn 9
    lkdecay <- log(0.006); label("Loss rate of the residualizing 111In-DOTA catabolite from the tumour intracellular space (1/h)") # Table 1 'kres' = 0.006 /h (%CV 21.7); Supplementary Fig. 1 Eqns 12-13

    # ========================================================================
    # Tumour region-of-interest blood content. Table 1 lists vb among the
    # fitted parameters but no printed equation uses it; it is the vascular
    # fraction of the imaged tumour volume, which is what the `fvasc_<organ>`
    # canonical names, and it enters the observation equations below.
    # ========================================================================
    fvasc_tumor <- 0.007; label("Fractional blood volume of the tumour region of interest, mL blood per mL tumour (fraction)") # Table 1 'vb' = 0.007 (%CV 47.1)

    # ========================================================================
    # Fixed parameters. Table 1, "Fixed Parameters"; sources as cited there.
    # ========================================================================
    v_tumor_interstitial <- fixed(0.056); label("Tumour interstitial volume, the HER2 binding reaction volume; from Boswell 2012 (mL)") # Table 1 'Vinterstitial' = 0.056 mL
    v_tumor_intracellular <- fixed(0.27); label("Tumour intracellular volume; from Boswell 2012 (mL)") # Table 1 'Vintracellular' = 0.27 mL
    lrbase_target <- fixed(log(0.082)); label("Initial free cell-surface HER2 in the tumour; from Monte 2009 (nmol)") # Table 1 'HER20' = 0.082 nmol
    kon_antibody_her2 <- fixed(0.25); label("Anti-HER2 association rate constant; from Ramos 2020 (1/(nM*h))") # Table 1 'kon' = 0.25, unit printed as 'nM/hour'; a second-order on-rate is its reciprocal, and Eqn 6 then needs Vinterstitial in litres (see the binding flux in model())
    koff_antibody_her2 <- fixed(0.39); label("Anti-HER2 dissociation rate constant; from Ramos 2020 (1/h)") # Table 1 'koff' = 0.39 /h; Supplementary Fig. 1 Eqn 7
    kdeg <- fixed(log(2) / 10); label("HER2 synthesis and degradation rate constant, from a 10 h turnover half-life; from Ramos 2020 (1/h)") # Table 1 't1/2,int' = 10 h; Supplementary Fig. 1 Eqns 10-11 use log(2) / t1/2,deg for both synthesis and degradation
  })

  model({
    # ---- Individual parameters -------------------------------------------
    vc <- exp(lvc)
    vp <- exp(lvp)
    cl <- exp(lcl)
    q <- exp(lq)
    kin_tumor <- exp(lkin_tumor)
    kout_tumor <- exp(lkout_tumor)
    kint_ns <- exp(lkint_ns)
    kint <- exp(lkint)
    kdecay <- exp(lkdecay)
    rbase_target <- exp(lrbase_target)

    # Total imaged tumour volume; the two fixed sub-volumes sum to 0.326 mL,
    # which is the 0.334 g mean excised tumour and the 320 mm^3 mean imaged
    # tumour of this cohort.
    v_tumor <- v_tumor_interstitial + v_tumor_intracellular

    # ---- Reaction fluxes (Supplementary Fig. 1) ---------------------------
    # Eqn 6, kon / Vinterstitial * C3 * C4. Table 1 prints the unit of kon as
    # 'nM/hour'; a second-order association rate constant is the reciprocal of
    # that, 1/(nM*h), so the volume that converts the nanomole amounts to
    # nanomolar is the interstitial volume in LITRES (0.056 mL = 5.6e-5 L),
    # giving kon / V = 4464 1/(nmol*h). Reading kon in mL/(nmol*h) instead
    # would make the dissociation constant koff/kon = 1.56 uM, three orders
    # off the roughly 3 nM trastuzumab affinity the Discussion cites, and it
    # reproduces neither the 111In-DOTA-anti-HER2 tumour curve of Figure 5D
    # (21 vs the published 44 %ID/g at 168 h) nor the near-zero free
    # anti-HER2 of Figure 6A. The binding reaction is gated by the antibody
    # indicator: anti-gD does not bind HER2, which is the only structural
    # difference the authors allow between the two antibodies.
    flux_bind <- kon_antibody_her2 * TRT_TRASTUZUMAB / (v_tumor_interstitial / 1000) * isf * target_isf
    flux_unbind <- koff_antibody_her2 * complex_isf # Eqn 7
    flux_pinocytosis <- kint_ns * isf # Eqn 8
    flux_internalize <- kint * complex_isf # Eqn 9

    # ---- ODE system; every state is an amount in nmol ---------------------
    d/dt(central) <-
      -cl / vc * central -
      q / vc * central + q / vp * peripheral1 -
      kin_tumor * central + kout_tumor * isf
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(isf) <-
      kin_tumor * central - kout_tumor * isf -
      flux_bind + flux_unbind - flux_pinocytosis
    d/dt(target_isf) <-
      kdeg * rbase_target - kdeg * target_isf -
      flux_bind + flux_unbind
    d/dt(complex_isf) <- flux_bind - flux_unbind - flux_internalize
    d/dt(catabolite_pinocytosis) <- flux_pinocytosis - kdecay * catabolite_pinocytosis
    d/dt(catabolite_binding) <- flux_internalize - kdecay * catabolite_binding

    # HER2 is at its drug-free steady state before dosing because synthesis
    # and degradation share the same rate constant (Eqns 10-11).
    target_isf(0) <- rbase_target

    # ---- Observations -----------------------------------------------------
    # Blood concentration.
    Cc <- central / vc

    # Tumour region-of-interest concentrations. The non-residualizing
    # [125I]SIB label reports intact antibody only, because its catabolite
    # leaves the cell; the residualizing 111In-DOTA label reports intact plus
    # catabolised antibody. Both add the blood held inside the region of
    # interest.
    Ctumor_intact <- fvasc_tumor * Cc + (isf + complex_isf) / v_tumor
    Ctumor_total <-
      fvasc_tumor * Cc +
      (isf + complex_isf + catabolite_pinocytosis + catabolite_binding) / v_tumor
    Ctumor_catabolized <- Ctumor_total - Ctumor_intact

    # Per-species tumour concentrations, as plotted in Figure 6A and 6B. Every
    # species there is normalised to the WHOLE tumour volume rather than to the
    # sub-volume it occupies: free HER2 starts the figure at about 250 nM,
    # which is HER20 / v_tumor = 0.082 / 0.326, not HER20 /
    # v_tumor_interstitial = 1464 nM. Divide by the sub-volume instead when a
    # reaction-local concentration is wanted.
    Ctumor_unbound <- isf / v_tumor
    Ctumor_bound <- complex_isf / v_tumor
    Ctumor_her2 <- target_isf / v_tumor
    Ctumor_catab_pinocytosis <- catabolite_pinocytosis / v_tumor
    Ctumor_catab_binding <- catabolite_binding / v_tumor

    # HER2 receptor occupancy, as defined in the Methods RO equation.
    RO <- 100 * complex_isf / (complex_isf + target_isf)
  })
}
