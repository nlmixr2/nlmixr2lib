McKenna_2019_doxorubicin_mdamb468h2b <- function() {
  description <- "In vitro (MDA-MB-468_H2B human triple-negative breast cancer cell line, parental H2B-mRFP line). Three-compartment cellular pharmacokinetic model of doxorubicin uptake and DNA binding (McKenna 2017 Eqs 1-3, reused by McKenna 2019): drug in the well medium (conc_dox, the extracellular compartment) exchanges with a free intracellular pool (intracellular_free) at rate constants kEF and kFE scaled by the medium-to-cell volume ratio, and free drug binds to DNA (intracellular_bound) at kFB. All states are concentrations (nM). The equivalent dose Deq is the maximum DNA-bound concentration CB,max after the free pool washes out. This parental line is the Fig 7 comparator for the engineered MDA-MB-468_MDR1 line: with the MDR1 efflux pump absent the efflux rate kFE is roughly half that of MDR1 (0.052 vs 0.101 1/h in that experiment), so the parental line accumulates more drug for the same exposure. Deterministic: rate constants are point estimates (Fig 7B-D, digitised; kFE printed); no between-well variability or residual error was modelled. The intracellular volume vI is not printed and is carried over from the companion MDA-MB-468 fit of McKenna 2017, cross-checked against the Fig 7A uptake peaks. Only the cellular PK layer is packaged; the treatment-response (PD) layer of McKenna 2019 is not reconstructable from the source. Sibling cell lines of this paper: McKenna_2019_doxorubicin_mdamb468mdr1, McKenna_2019_doxorubicin_sum149pt."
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

  covariateData <- list()

  population <- list(
    species = "in vitro (MDA-MB-468_H2B human triple-negative breast cancer cell line, parental)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "triple-negative breast cancer (MDA-MB-468, Lehmann basal-like 1 subtype), H2B-mRFP labelled parental line (the line from which MDA-MB-468_MDR1 was engineered). About 10,000 cells per well of a 96-well plate imaged every 20-25 min by fluorescent microscopy from 1 h before to ~24 h after application of 1 uM doxorubicin, removed by media replacement at 8 h.",
    dose_range = "1 uM (1000 nM) doxorubicin applied for 8 h in the uptake studies.",
    cell_line = "MDA-MB-468_H2B (ATCC MDA-MB-468 line, H2B-mRFP labelled).",
    culture = "96-well microtiter plates, 250 uL medium per well, maintained per ATCC recommendations.",
    notes = "The three rate constants were fitted by nonlinear least squares in MATLAB (mean error of the PK fit 44.7 nM). kFE is printed in the Results (0.052 1/h); kEF and kFB are digitised from the Fig 7B and 7D bar charts."
  )

  ini({
    lk_conc_dox_intracellular_unbound <- fixed(log(1.85e-06)) ; label("Rate constant from the medium into the free intracellular compartment kEF (1/h)")  # Fig 7B bar, MDA-MB-468_H2B (digitised; axis x10^-6 1/h)
    lk_intracellular_unbound_conc_dox <- fixed(log(0.052)) ; label("Rate constant from the free intracellular compartment back to the medium kFE (1/h)")  # Results / Fig 7C: kFE = 0.52 x 10^-1 = 0.052 1/h for MDA-MB-468_H2B (printed)
    lkon_dna <- fixed(log(0.014)) ; label("Binding rate constant from free to DNA-bound intracellular doxorubicin kFB (1/h)")  # Fig 7D bar, MDA-MB-468_H2B (digitised)
    lv_medium <- fixed(log(250)) ; label("Extracellular (medium) volume vE (uL)")  # Methods: 250 uL medium per well (McKenna 2017 convention)
    # vI carried over from the McKenna 2017 MDA-MB-468 fit. The paper does not
    # print vI; the effective product kEF * vE / vI reproduces the Fig 7A
    # uptake peak (~780 nM at ~9 h) to within ~20%.
    lv_intracellular <- fixed(log(0.004791)) ; label("Intracellular volume vI (uL)")  # McKenna 2017 MDA-MB-468 value, cross-checked against the Fig 7A uptake peak
  })

  model({
    k_conc_dox_intracellular_unbound <- exp(lk_conc_dox_intracellular_unbound)
    k_intracellular_unbound_conc_dox <- exp(lk_intracellular_unbound_conc_dox)
    kon_dna <- exp(lkon_dna)
    v_medium <- exp(lv_medium)
    v_intracellular <- exp(lv_intracellular)

    # Eqs 1-3. The free and bound pools share the intracellular volume vI.
    d/dt(conc_dox) <- k_intracellular_unbound_conc_dox * v_intracellular / v_medium * intracellular_unbound - k_conc_dox_intracellular_unbound * conc_dox
    d/dt(intracellular_unbound) <- k_conc_dox_intracellular_unbound * v_medium / v_intracellular * conc_dox - k_intracellular_unbound_conc_dox * intracellular_unbound - kon_dna * intracellular_unbound
    d/dt(intracellular_bound) <- kon_dna * intracellular_unbound

    # Total intracellular concentration, the quantity imaged in Fig 7A
    cint <- intracellular_unbound + intracellular_bound
  })
}
