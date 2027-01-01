McKenna_2019_doxorubicin_mdamb468mdr1 <- function() {
  description <- "In vitro (MDA-MB-468_MDR1 human triple-negative breast cancer cell line, engineered to over-express the MDR1 efflux pump). Three-compartment cellular pharmacokinetic model of doxorubicin uptake and DNA binding (McKenna 2017 Eqs 1-3, reused by McKenna 2019): drug in the well medium (conc_dox, the extracellular compartment) exchanges with a free intracellular pool (intracellular_free) at rate constants kEF and kFE scaled by the medium-to-cell volume ratio, and free drug binds irreversibly to DNA (intracellular_bound) at kFB. All states are concentrations (nM). The equivalent dose Deq is the maximum DNA-bound concentration CB,max after the free pool washes out. The MDR1 efflux inhibitor tariquidar (TQR), applied as a static co-treatment concentration CONC_TARIQUIDAR_NM, lowers the efflux rate kFE through a digitised piecewise-linear relationship (Fig 2C); kEF and kFB are held at their monotherapy values because the paper's mechanistic hypothesis restricts TQR's effect to kFE (Fig 4G). Deterministic: rate constants are point estimates (prose and Figs 2C/4H, digitised); no between-well variability or residual error was modelled. The intracellular volume vI is not printed in the source and is carried over from the companion MDA-MB-468 fit of McKenna 2017, cross-checked against the McKenna 2019 uptake peaks. Only the cellular PK layer is packaged; the treatment-response (PD) layer of McKenna 2019 is not reconstructable from the source (its carrying capacities and model-averaging weights are neither printed nor plotted). Sibling cell lines of this paper: McKenna_2019_doxorubicin_sum149pt, McKenna_2019_doxorubicin_mdamb468h2b."
  reference <- "McKenna MT, Weis JA, Quaranta V, Yankeelov TE. Leveraging Mathematical Modeling to Quantify Pharmacokinetic and Pharmacodynamic Pathways: Equivalent Dose Metric. Front Physiol. 2019;10:616. doi:10.3389/fphys.2019.00616"
  vignette <- "McKenna_2019_doxorubicin_equivalent_dose"

  paper_specific_parameters <- c(
    "lk_conc_dox_intracellular_unbound",
    "lkfe_mono",
    "kfe_n00",
    "kfe_n01",
    "kfe_n02",
    "kfe_n03",
    "kfe_n04",
    "kfe_n05",
    "kfe_n06",
    "kfe_n07"
  )

  units <- list(
    time = "h",
    dosing = "nM (doxorubicin concentration applied to the well medium, as a bolus into conc_dox)",
    concentration = "nM"
  )

  # The three states are the paper's own compartments (Eqs 1-3 / Fig 1): the
  # well medium, free intracellular drug and DNA-bound intracellular drug. The
  # medium state follows the conc_dox precedent of the McKenna 2017 models and
  # Mody_2023_doxorubicin_dexrazoxane_mdamb468.R; none of the three is a
  # registered canonical compartment.
  paper_specific_compartments <- c("conc_dox", "intracellular_unbound", "intracellular_bound")
  dosing <- c("conc_dox")

  compartmentData <- list(
    conc_dox = list(analyte = "doxorubicin", units = "nM", specimen = "administration site", verified = TRUE),
    intracellular_unbound = list(analyte = "doxorubicin (free)", units = "nM", specimen = "tumor", verified = TRUE),
    intracellular_bound = list(analyte = "doxorubicin (DNA-bound)", units = "nM", specimen = "tumor", verified = TRUE)
  )

  covariateData <- list(
    CONC_TARIQUIDAR_NM = list(
      description = "Static (time-invariant during incubation) tariquidar concentration applied to the well 1 h before doxorubicin",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "MDR1 efflux inhibitor co-treatment. Lowers kFE through the digitised Fig 2C knots on the two-fold lattice TQR = 2, 4, 8, 16, 31, 62, 125, 250 nM. 0 = doxorubicin monotherapy (kFE at its printed monotherapy value 0.313 1/h). Constant within a simulation.",
      source_name = "TQR concentration"
    )
  )

  population <- list(
    species = "in vitro (MDA-MB-468_MDR1 human triple-negative breast cancer cell line, engineered MDR1 over-expressor)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "triple-negative breast cancer (MDA-MB-468, Lehmann basal-like 1 subtype), H2B-mRFP labelled and transduced to express a GFP-tagged MDR1 (ABCB1) efflux pump, then selected in 100 nM doxorubicin for 2 weeks. About 10,000 cells per well of a 96-well plate imaged every 20-25 min by fluorescent microscopy from 1 h before to ~24 h after application of 1 uM doxorubicin, removed by media replacement at 8 h; doxorubicin's intrinsic fluorescence gives the intracellular and extracellular concentration time courses.",
    dose_range = "1 uM (1000 nM) doxorubicin applied for 8 h in the uptake studies; tariquidar co-treatment over a two-fold series 2-250 nM applied 1 h before doxorubicin.",
    cell_line = "MDA-MB-468_MDR1 (ATCC MDA-MB-468 line, engineered).",
    culture = "96-well microtiter plates, 250 uL medium per well, maintained per ATCC recommendations.",
    notes = "The three rate constants were fitted per treatment condition by nonlinear least squares in MATLAB (mean error of the PK fit 45.6 +/- 47.4 nM). Monotherapy kEF, kFE, kFB are printed in the Results; the kFE-vs-TQR relationship is digitised from Fig 2C (the two end points 2 nM -> 0.216 and 250 nM -> 0.046 1/h are printed in the Results)."
  )

  ini({
    lk_conc_dox_intracellular_unbound <- fixed(log(3.08e-06)) ; label("Rate constant from the medium into the free intracellular compartment kEF (1/h)")  # Results, MDA-MB-468_MDR1 monotherapy: kEF = 3.08 x 10^-6 1/h (TQR assumed to leave kEF unchanged, Fig 4G)
    lkon_dna <- fixed(log(0.0212)) ; label("Binding rate constant from free to DNA-bound intracellular doxorubicin kFB (1/h)")  # Results, MDA-MB-468_MDR1 monotherapy: kFB = 0.0212 1/h (TQR assumed to leave kFB unchanged, Fig 4G)
    lkfe_mono <- fixed(log(0.313)) ; label("Efflux rate constant kFE under doxorubicin monotherapy, no tariquidar (1/h)")  # Results, MDA-MB-468_MDR1 monotherapy: kFE = 0.313 1/h

    # kFE as a function of tariquidar concentration: eight knots on the two-fold
    # lattice TQR = 2 * 2^n nM (n = 0..7), digitised from Fig 2C. kFE decreases
    # monotonically with TQR (MDR1 inhibition). Knot 0 (2 nM) and knot 7
    # (250 nM) are the two values printed in the Results.
    kfe_n00 <- fixed(0.216) ; label("Efflux rate constant kFE at tariquidar 2 nM (1/h)")  # Fig 2C / Results: kFE = 0.216 1/h at TQR 2 nM (printed)
    kfe_n01 <- fixed(0.175) ; label("Efflux rate constant kFE at tariquidar 4 nM (1/h)")  # Fig 2C MDA-MB-468_MDR1 (digitised)
    kfe_n02 <- fixed(0.160) ; label("Efflux rate constant kFE at tariquidar 8 nM (1/h)")  # Fig 2C MDA-MB-468_MDR1 (digitised)
    kfe_n03 <- fixed(0.115) ; label("Efflux rate constant kFE at tariquidar 16 nM (1/h)")  # Fig 2C MDA-MB-468_MDR1 (digitised)
    kfe_n04 <- fixed(0.082) ; label("Efflux rate constant kFE at tariquidar 31 nM (1/h)")  # Fig 2C MDA-MB-468_MDR1 (digitised)
    kfe_n05 <- fixed(0.078) ; label("Efflux rate constant kFE at tariquidar 62 nM (1/h)")  # Fig 2C MDA-MB-468_MDR1 (digitised)
    kfe_n06 <- fixed(0.072) ; label("Efflux rate constant kFE at tariquidar 125 nM (1/h)")  # Fig 2C MDA-MB-468_MDR1 (digitised)
    kfe_n07 <- fixed(0.046) ; label("Efflux rate constant kFE at tariquidar 250 nM (1/h)")  # Fig 2C / Results: kFE = 0.046 1/h at TQR 250 nM (printed)

    lv_medium <- fixed(log(250)) ; label("Extracellular (medium) volume vE (uL)")  # Methods: 250 uL medium per well (McKenna 2017 convention)
    # vI carried over from the McKenna 2017 MDA-MB-468 fit (cell volume ~479 um^3
    # x 10,000 seeded cells). The paper does not print vI; the effective product
    # kEF * vE / vI reproduces the monotherapy uptake peak of Fig 2A (~500 nM at
    # ~9 h) and keeps the equivalent dose Deq in the range of the Fig 4 colour
    # bar (max ~1310 nM).
    lv_intracellular <- fixed(log(0.004791)) ; label("Intracellular volume vI (uL)")  # McKenna 2017 MDA-MB-468 value, cross-checked against the McKenna 2019 uptake peaks
  })

  model({
    k_conc_dox_intracellular_unbound <- exp(lk_conc_dox_intracellular_unbound)
    kon_dna <- exp(lkon_dna)
    v_medium <- exp(lv_medium)
    v_intracellular <- exp(lv_intracellular)

    # Position of the co-treatment on the tariquidar knot lattice: knot n sits
    # at TQR = 2 * 2^n nM, so s_tqr = log2(CONC_TARIQUIDAR_NM / 2), clamped to
    # the digitised range [0, 7]. h01..h07 are the hinge fractions of each knot
    # interval, giving a piecewise-linear interpolation in log2(TQR).
    s_tqr <- log(max(CONC_TARIQUIDAR_NM, 2) / 2) / log(2)
    s_tqr <- min(max(s_tqr, 0), 7)
    h01 <- min(max(s_tqr - 0, 0), 1)
    h02 <- min(max(s_tqr - 1, 0), 1)
    h03 <- min(max(s_tqr - 2, 0), 1)
    h04 <- min(max(s_tqr - 3, 0), 1)
    h05 <- min(max(s_tqr - 4, 0), 1)
    h06 <- min(max(s_tqr - 5, 0), 1)
    h07 <- min(max(s_tqr - 6, 0), 1)

    kfe_tqr <- kfe_n00 +
      (kfe_n01 - kfe_n00) * h01 +
      (kfe_n02 - kfe_n01) * h02 +
      (kfe_n03 - kfe_n02) * h03 +
      (kfe_n04 - kfe_n03) * h04 +
      (kfe_n05 - kfe_n04) * h05 +
      (kfe_n06 - kfe_n05) * h06 +
      (kfe_n07 - kfe_n06) * h07

    # Doxorubicin monotherapy (no tariquidar) uses the printed monotherapy kFE.
    kfe <- kfe_tqr
    if (CONC_TARIQUIDAR_NM <= 0) {
      kfe <- exp(lkfe_mono)
    }

    # Eqs 1-3. The free and bound pools share the intracellular volume vI.
    d/dt(conc_dox) <- kfe * v_intracellular / v_medium * intracellular_unbound - k_conc_dox_intracellular_unbound * conc_dox
    d/dt(intracellular_unbound) <- k_conc_dox_intracellular_unbound * v_medium / v_intracellular * conc_dox - kfe * intracellular_unbound - kon_dna * intracellular_unbound
    d/dt(intracellular_bound) <- kon_dna * intracellular_unbound

    # Total intracellular concentration, the quantity imaged in Fig 2A
    cint <- intracellular_unbound + intracellular_bound
  })
}
