Howard_2018_doxorubicin_mixture <- function() {
  description <- "In vitro (MCF-7-EGFP-NLS1 wild-type and MCF-7/ADR doxorubicin-resistant human breast cancer cell lines, mixed). Two-population dose-response model of doxorubicin viability fitted to known mixtures of wild-type and resistant cells to validate the two-state model (Howard 2018 Eq 3 regrouped by mixture, Table 3 'Model' column). This is an ALGEBRAIC model, not an ODE: the fraction of cells viable 24 h after a doxorubicin challenge is a mixture of two logistic dose-response curves in the applied concentration, one for the sensitive (wild-type) and one for the resistant (MCF-7/ADR) cells, weighted by the resistant fraction. The two curves' LD50s and slopes were shared across mixtures and the resistant fraction was estimated per mixture (nominal 0, 25, 50, 75 and 100% MCF-7/ADR). The packaged frac_resistant is the estimate for the nominal 25% MCF-7/ADR mixture; set it to another Table 3 estimate (0.05, 0.44, 0.75, 0.91, 1) to evaluate the other mixtures. The challenge concentration enters as the covariate CONC_DOXORUBICIN; time is not used. The maximum (drug-free) viability Vmax was a per-assay normalisation that the paper does not report; it is fixed to 1 here, so the output is viability relative to the drug-free maximum. Sibling models: Howard_2018_doxorubicin_pulse and Howard_2018_doxorubicin_untreated (the time-resolved MCF-7 fits)."
  reference <- paste(
    "Howard GR, Johnson KE, Rodriguez Ayala A, Yankeelov TE, Brock A (2018).",
    "A multi-state model of chemoresistance to characterize phenotypic",
    "dynamics in breast cancer.",
    "Scientific Reports 8:12058.",
    "doi:10.1038/s41598-018-30467-w.",
    sep = " "
  )
  vignette <- "Howard_2018_doxorubicin_chemoresistance"

  units <- list(
    time = "not used (each mixture is a single 24-h endpoint assay)",
    dosing = "not applicable (the challenge concentration enters as the CONC_DOXORUBICIN covariate)",
    concentration = "uM (CONC_DOXORUBICIN); fraction of cells viable (viability, the readout)"
  )

  depends <- "CONC_DOXORUBICIN"

  compartmentData <- list()

  covariateData <- list(
    CONC_DOXORUBICIN = list(
      description = "Nominal doxorubicin concentration applied to the well in the 24-h drug sensitivity assay",
      units = "uM",
      type = "continuous",
      reference_category = NULL,
      notes = "Experimentally controlled assay input, constant over the 24-h exposure. The mixture assays span 0 to about 600 uM (Figure 5a). The paper's 'dose d'.",
      source_name = "d (Howard 2018 Eq 3, 'dose of doxorubicin (uM)')"
    )
  )

  population <- list(
    species = "in vitro (MCF-7-EGFP-NLS1 and MCF-7/ADR human breast cancer cell lines, mixed)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Estrogen-receptor-positive human breast adenocarcinoma. MCF-7-EGFP-NLS1 is an MCF-7 subline constitutively expressing nuclear EGFP (wild-type drug sensitivity); MCF-7/ADR is a doxorubicin-resistant MCF-7 line maintained in 500 nM doxorubicin.",
    dose_range = "Mixtures of wild-type : MCF-7/ADR cells at 1:0, 3:1, 1:1, 1:3 and 0:1, plated in 12-well plates and challenged with doxorubicin (0 to about 600 uM, Figure 5a) for 24 h; viability by acridine orange / propidium iodide staining on a Nexcelom Cellometer VBA.",
    mixtures = "Measured percent MCF-7/ADR by EGFP fluorescence counting: 7, 30, 54, 83 and 100% (Table 3 'Measured').",
    notes = "Fitted by nonlinear least squares in MATLAB with the LD50s and slopes shared across mixtures and one resistant fraction per mixture; 95% confidence intervals from 500 bootstrap resamples (Table 3)."
  )

  paper_specific_parameters <- c(
    "lic50_sensitive",
    "lic50_resistant",
    "lslope_sensitive",
    "lslope_resistant",
    "frac_resistant"
  )

  ini({
    # Vmax: Table 1 defines it as the baseline viability at 0 uM, a measured
    # normalisation for drug-independent cell death. No value is printed;
    # fixing it at 1 makes the output viability relative to the drug-free
    # maximum.
    lrbase <- fixed(log(1)); label("Maximum (drug-free) viability Vmax (fraction)") # not reported; per-assay normalisation (Table 1), fixed at 1

    # Subpopulation dose-response curves shared by all mixtures (Eq 3).
    lic50_sensitive <- log(35.95); label("LD50 of the wild-type (sensitive) cells, c_sens (uM)") # Table 3 'LD50WT' Model = 35.95 +/- 2.8
    lic50_resistant <- log(186.7); label("LD50 of the MCF-7/ADR (resistant) cells, c_res (uM)") # Table 3 'LD50ADR' Model = 186.7 +/- 4.6
    lslope_sensitive <- log(0.060); label("Logistic slope of the wild-type (sensitive) cells, m_sens (1/uM)") # Table 3 'slopeWT' Model = 0.060 +/- 0.0076
    lslope_resistant <- log(0.028); label("Logistic slope of the MCF-7/ADR (resistant) cells, m_res (1/uM)") # Table 3 'slopeADR' Model = 0.028 +/- 0.0028

    # Resistant fraction, estimated per mixture. Packaged at the nominal 25%
    # MCF-7/ADR mixture; the other Table 3 estimates are 0.05 (0%), 0.75
    # (50%, printed 0.075, read as 0.75 from Figure 5b), 0.91 (75%) and 1
    # (100%).
    frac_resistant <- 0.44; label("Resistant (MCF-7/ADR) fraction of the assayed population (fraction)") # Table 3 'frac25%ADR' Model = 0.44 +/- 0.04

    # No residual magnitude is reported for the mixture fit.
    addSd_viability <- fixed(0); label("Additive residual SD on viability; ZERO - not reported for the mixture fit (fraction)") # not reported
  })

  model({
    rbase <- exp(lrbase)
    ic50_sensitive <- exp(lic50_sensitive)
    ic50_resistant <- exp(lic50_resistant)
    slope_sensitive <- exp(lslope_sensitive)
    slope_resistant <- exp(lslope_resistant)

    # Eq 3: each cell type's viable fraction is a logistic function of the
    # applied concentration; the population viability is their sum weighted
    # by the cell-type fractions. 1 / (1 + exp(m * (d - c))) is written
    # expit(m * (c - d)).
    viability_sensitive <- expit(slope_sensitive * (ic50_sensitive - CONC_DOXORUBICIN))
    viability_resistant <- expit(slope_resistant * (ic50_resistant - CONC_DOXORUBICIN))
    viability <- rbase * ((1 - frac_resistant) * viability_sensitive + frac_resistant * viability_resistant)

    viability ~ add(addSd_viability)
  })
}
