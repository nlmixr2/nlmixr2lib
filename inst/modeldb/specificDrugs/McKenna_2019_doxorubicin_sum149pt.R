McKenna_2019_doxorubicin_sum149pt <- function() {
  description <- "In vitro (SUM-149PT human triple-negative breast cancer cell line, BRCA1-mutant). Three-compartment cellular pharmacokinetic model of doxorubicin uptake and DNA binding (McKenna 2017 Eqs 1-3, reused by McKenna 2019): drug in the well medium (conc_dox, the extracellular compartment) exchanges with a free intracellular pool (intracellular_free) at rate constants kEF and kFE scaled by the medium-to-cell volume ratio, and free drug binds to DNA (intracellular_bound) at kFB. All states are concentrations (nM). The equivalent dose Deq is the maximum DNA-bound concentration CB,max after the free pool washes out. The DNA-PK inhibitor NU7441, applied as a static co-treatment concentration CONC_NU7441_NM, does not change doxorubicin uptake but raises the functional net binding rate kFB (binding plus impaired DNA repair) through a digitised piecewise-linear relationship (Fig 6H); kEF and kFE are held at their monotherapy values. Because NU7441 acts on DNA repair rather than uptake, these equivalent-dose kFB values are a functional quantity that the paper states cannot be compared directly to the uptake-study kFB; the monotherapy (NU7441 = 0) case uses the directly-measured uptake kFB 0.236 1/h, co-treatment uses the Fig 6H functional kFB. Deterministic: rate constants are point estimates (prose and Fig 6H, digitised); no between-well variability or residual error was modelled. The intracellular volume vI is not printed in the source and is carried over from the companion SUM-149PT fit of McKenna 2017, cross-checked against the McKenna 2019 uptake peaks. Only the cellular PK layer is packaged; the treatment-response (PD) layer of McKenna 2019 is not reconstructable from the source. Sibling cell lines of this paper: McKenna_2019_doxorubicin_mdamb468mdr1, McKenna_2019_doxorubicin_mdamb468h2b."
  reference <- "McKenna MT, Weis JA, Quaranta V, Yankeelov TE. Leveraging Mathematical Modeling to Quantify Pharmacokinetic and Pharmacodynamic Pathways: Equivalent Dose Metric. Front Physiol. 2019;10:616. doi:10.3389/fphys.2019.00616"
  vignette <- "McKenna_2019_doxorubicin_equivalent_dose"

  paper_specific_parameters <- c("lk_conc_dox_intracellular_unbound", "lk_intracellular_unbound_conc_dox")

  units <- list(
    time = "h",
    dosing = "nM (doxorubicin concentration applied to the well medium, as a bolus into conc_dox)",
    concentration = "nM"
  )

  paper_specific_compartments <- c("conc_dox", "intracellular_unbound", "intracellular_bound")
  dosing <- c("conc_dox")

  compartmentData <- list(
    conc_dox = list(analyte = "doxorubicin", units = "nM", specimen = "administration site", verified = TRUE),
    intracellular_unbound = list(analyte = "doxorubicin (free)", units = "nM", specimen = "tumor", verified = TRUE),
    intracellular_bound = list(analyte = "doxorubicin (DNA-bound)", units = "nM", specimen = "tumor", verified = TRUE)
  )

  covariateData <- list(
    CONC_NU7441_NM = list(
      description = "Static (time-invariant during incubation) NU7441 concentration applied to the well 1 h before doxorubicin",
      units = "nM",
      type = "continuous",
      reference_category = NULL,
      notes = "DNA-PK inhibitor co-treatment. Raises the functional net binding rate kFB through the digitised Fig 6H knots on the two-fold lattice NU7441 = 16, 31, 63, 125, 250, 500, 1000, 2000 nM. 0 = doxorubicin monotherapy (kFB at the directly-measured uptake value 0.236 1/h). The Fig 6H functional kFB (binding plus impaired DNA repair) is estimated from treatment response via the equivalent-dose matching and, per the paper, is not directly comparable to the uptake-study kFB. Constant within a simulation.",
      source_name = "NU7441 concentration"
    )
  )

  population <- list(
    species = "in vitro (SUM-149PT human triple-negative breast cancer cell line, BRCA1 2288delT mutant)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "triple-negative breast cancer (SUM-149PT, Lehmann basal-like 2 subtype, BRCA1 2288delT mutation), H2B-mRFP labelled. About 10,000 cells per well of a 96-well plate imaged every 20-25 min by fluorescent microscopy from 1 h before to ~24 h after application of 1 uM doxorubicin, removed by media replacement at 8 h; doxorubicin's intrinsic fluorescence gives the intracellular and extracellular concentration time courses.",
    dose_range = "1 uM (1000 nM) doxorubicin applied for 8 h in the uptake studies; NU7441 co-treatment over a two-fold series 16-2000 nM applied 1 h before doxorubicin.",
    cell_line = "SUM-149PT (ATCC).",
    culture = "96-well microtiter plates, 250 uL medium per well, maintained per ATCC recommendations.",
    notes = "The three uptake rate constants were fitted per treatment condition by nonlinear least squares in MATLAB (mean error of the PK fit 77.9 +/- 71.4 nM) and did not vary with NU7441 (Fig 5). Monotherapy kEF, kFE, kFB are printed in the Results; the functional kFB-vs-NU7441 relationship (Fig 6H) is digitised and estimated via the equivalent-dose matching of Eq 7."
  )

  ini({
    lk_conc_dox_intracellular_unbound <- fixed(log(4.00e-06)) ; label("Rate constant from the medium into the free intracellular compartment kEF (1/h)")  # Results, SUM-149PT monotherapy: kEF = 4.00 x 10^-6 1/h (NU7441 does not affect uptake, Fig 5)
    lk_intracellular_unbound_conc_dox <- fixed(log(0.165)) ; label("Rate constant from the free intracellular compartment back to the medium kFE (1/h)")  # Results, SUM-149PT monotherapy: kFE = 0.165 1/h (NU7441 does not affect uptake, Fig 5)
    lkon_dna_mono <- fixed(log(0.236)) ; label("Uptake-study binding rate constant kFB under doxorubicin monotherapy, no NU7441 (1/h)")  # Results, SUM-149PT monotherapy uptake: kFB = 0.236 1/h

    # Functional net binding rate kFB as a function of NU7441 concentration:
    # eight knots on the two-fold lattice NU7441 = 16 * 2^n nM (n = 0..7),
    # digitised from Fig 6H and estimated by the equivalent-dose matching
    # (Eq 7), which constrains kFB to increase monotonically with NU7441.
    kon_dna_n00 <- fixed(0.050) ; label("Functional binding rate kFB at NU7441 16 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n01 <- fixed(0.052) ; label("Functional binding rate kFB at NU7441 31 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n02 <- fixed(0.054) ; label("Functional binding rate kFB at NU7441 63 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n03 <- fixed(0.058) ; label("Functional binding rate kFB at NU7441 125 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n04 <- fixed(0.075) ; label("Functional binding rate kFB at NU7441 250 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n05 <- fixed(0.125) ; label("Functional binding rate kFB at NU7441 500 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n06 <- fixed(0.230) ; label("Functional binding rate kFB at NU7441 1000 nM (1/h)")  # Fig 6H SUM-149PT (digitised)
    kon_dna_n07 <- fixed(0.405) ; label("Functional binding rate kFB at NU7441 2000 nM (1/h)")  # Fig 6H SUM-149PT (digitised)

    lv_medium <- fixed(log(250)) ; label("Extracellular (medium) volume vE (uL)")  # Methods: 250 uL medium per well (McKenna 2017 convention)
    # vI carried over from the McKenna 2017 SUM-149PT fit. The paper does not
    # print vI; the effective product kEF * vE / vI reproduces the monotherapy
    # uptake peak of Fig 5A (~1400 nM at ~9 h) to within ~15% and keeps the
    # equivalent dose Deq in the range of the Fig 6 colour bar (max ~6850 nM).
    lv_intracellular <- fixed(log(0.005062)) ; label("Intracellular volume vI (uL)")  # McKenna 2017 SUM-149PT value, cross-checked against the McKenna 2019 uptake peaks
  })

  model({
    k_conc_dox_intracellular_unbound <- exp(lk_conc_dox_intracellular_unbound)
    k_intracellular_unbound_conc_dox <- exp(lk_intracellular_unbound_conc_dox)
    v_medium <- exp(lv_medium)
    v_intracellular <- exp(lv_intracellular)

    # Position of the co-treatment on the NU7441 knot lattice: knot n sits at
    # NU7441 = 16 * 2^n nM, so s_nu = log2(CONC_NU7441_NM / 16), clamped to the
    # digitised range [0, 7]. h01..h07 are the hinge fractions of each knot
    # interval, giving a piecewise-linear interpolation in log2(NU7441).
    s_nu <- log(max(CONC_NU7441_NM, 16) / 16) / log(2)
    s_nu <- min(max(s_nu, 0), 7)
    h01 <- min(max(s_nu - 0, 0), 1)
    h02 <- min(max(s_nu - 1, 0), 1)
    h03 <- min(max(s_nu - 2, 0), 1)
    h04 <- min(max(s_nu - 3, 0), 1)
    h05 <- min(max(s_nu - 4, 0), 1)
    h06 <- min(max(s_nu - 5, 0), 1)
    h07 <- min(max(s_nu - 6, 0), 1)

    kon_dna_nu <- kon_dna_n00 +
      (kon_dna_n01 - kon_dna_n00) * h01 +
      (kon_dna_n02 - kon_dna_n01) * h02 +
      (kon_dna_n03 - kon_dna_n02) * h03 +
      (kon_dna_n04 - kon_dna_n03) * h04 +
      (kon_dna_n05 - kon_dna_n04) * h05 +
      (kon_dna_n06 - kon_dna_n05) * h06 +
      (kon_dna_n07 - kon_dna_n06) * h07

    # Doxorubicin monotherapy (no NU7441) uses the directly-measured uptake kFB.
    kon_dna <- kon_dna_nu
    if (CONC_NU7441_NM <= 0) {
      kon_dna <- exp(lkon_dna_mono)
    }

    # Eqs 1-3. The free and bound pools share the intracellular volume vI.
    d/dt(conc_dox) <- k_intracellular_unbound_conc_dox * v_intracellular / v_medium * intracellular_unbound - k_conc_dox_intracellular_unbound * conc_dox
    d/dt(intracellular_unbound) <- k_conc_dox_intracellular_unbound * v_medium / v_intracellular * conc_dox - k_intracellular_unbound_conc_dox * intracellular_unbound - kon_dna * intracellular_unbound
    d/dt(intracellular_bound) <- kon_dna * intracellular_unbound

    # Total intracellular concentration, the quantity imaged in Fig 5A
    cint <- intracellular_unbound + intracellular_bound
  })
}
