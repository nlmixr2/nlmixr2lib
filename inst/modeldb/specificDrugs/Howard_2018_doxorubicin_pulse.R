Howard_2018_doxorubicin_pulse <- function() {
  description <- "In vitro (MCF-7 human breast cancer cell line). Two-population dynamic dose-response model of doxorubicin chemoresistance after a single 24-h 500 nM doxorubicin pulse (Howard 2018 Eq 3, Table S3 'Treated' column). This is an ALGEBRAIC model, not an ODE: the fraction of cells viable 24 h after a doxorubicin challenge is a mixture of two logistic dose-response curves in the applied concentration, one for a drug-sensitive and one for a drug-resistant subpopulation. The two curves' LD50s and slopes are constant over time; only the resistant fraction changes, and it was estimated separately at each weekly assay (weeks 0-8 after the pulse). The model time is weeks after the pulse; between assay weeks the resistant fraction is interpolated linearly, as the paper's Figure 2c connects the weekly estimates. The challenge concentration enters as the covariate CONC_DOXORUBICIN. The maximum (drug-free) viability Vmax was a per-assay normalisation that the paper does not report; it is fixed to 1 here, so the output is viability relative to the drug-free maximum. Sibling models: Howard_2018_doxorubicin_untreated (the never-pulsed control populations, same LD50s and slopes) and Howard_2018_doxorubicin_mixture (the validation fit to MCF-7 / MCF-7/ADR mixtures)."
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
    time = "week (time after the 24-h 500 nM doxorubicin pulse; each assay is read at an integer week)",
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
      notes = "Experimentally controlled assay input, constant over the 24-h exposure. Weekly assay levels: 0, 4, 14, 24, 36, 48, 60, 72, 84, 96, 120 and 144 uM (Methods, Weekly drug sensitivity assay). The paper's 'dose d'.",
      source_name = "d (Howard 2018 Eqs 1-3, 'dose of doxorubicin (uM)')"
    )
  )

  population <- list(
    species = "in vitro (MCF-7 human breast cancer cell line)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    n_replicates = "five independent MCF-7 populations pulsed and assayed weekly for 8 weeks",
    disease_state = "Estrogen-receptor-positive human breast adenocarcinoma cell line (MCF-7, ATCC), doxorubicin-naive before the pulse.",
    dose_range = "Pulse: 500 nM doxorubicin for 24 h, two days after plating. Weekly challenge assay: 0-144 uM doxorubicin for 24 h on 300,000 cells per 12-well plate, viability by acridine orange / propidium iodide staining on a Nexcelom Cellometer VBA.",
    culture = "MEM with 10% fetal bovine serum and 1% penicillin-streptomycin; cells passaged and counted weekly.",
    notes = "Fitted by nonlinear least squares in MATLAB to the combined data set of all weekly assays; 95% confidence intervals from 500 bootstrap resamples (Table S3)."
  )

  paper_specific_parameters <- c(
    "lic50_sensitive",
    "lic50_resistant",
    "lslope_sensitive",
    "lslope_resistant",
    "frac_resistant_week0",
    "frac_resistant_week1",
    "frac_resistant_week2",
    "frac_resistant_week3",
    "frac_resistant_week4",
    "frac_resistant_week5",
    "frac_resistant_week6",
    "frac_resistant_week7",
    "frac_resistant_week8"
  )

  ini({
    # Vmax: Table 1 defines it as the baseline viability at 0 uM, a measured
    # normalisation for drug-independent cell death. It is not one of the
    # fitted parameters counted in Table 2 and no value is printed; fixing it
    # at 1 makes the output viability relative to the drug-free maximum.
    lrbase <- fixed(log(1)); label("Maximum (drug-free) viability Vmax (fraction)") # not reported; per-assay normalisation (Table 1), fixed at 1

    # Subpopulation dose-response curves, constant over all weeks (Eq 3).
    lic50_sensitive <- log(22.4); label("LD50 of the drug-sensitive subpopulation, c_sens (uM)") # Table S3 'LD50 sens' Treated = 22.4 (95% CI 19.2-25.6); Results text 22.4 +/- 2.0
    lic50_resistant <- log(79.7); label("LD50 of the drug-resistant subpopulation, c_res (uM)") # Table S3 'LD50 res' Treated = 79.7 (95% CI 73.2-86.3); Results text 79.7 +/- 6.5
    lslope_sensitive <- log(0.115); label("Logistic slope of the sensitive subpopulation, m_sens (1/uM)") # Table S3 'slope sens' Treated = 0.115 (95% CI 0.073-0.158)
    lslope_resistant <- log(0.043); label("Logistic slope of the resistant subpopulation, m_res (1/uM)") # Table S3 'slope res' Treated = 0.043 (95% CI 0.037-0.050)

    # Resistant fraction (1 - f_sens) estimated at each weekly assay.
    frac_resistant_week0 <- 0.497; label("Resistant fraction at week 0, before the pulse (fraction)") # Table S3 'fracres t = 0wk' Treated = 0.497
    frac_resistant_week1 <- 0.507; label("Resistant fraction 1 week after the pulse (fraction)") # Table S3 'fracres t = 1wk' Treated = 0.507
    frac_resistant_week2 <- 0.733; label("Resistant fraction 2 weeks after the pulse (fraction)") # Table S3 'fracres t = 2wks' Treated = 0.733
    frac_resistant_week3 <- 0.597; label("Resistant fraction 3 weeks after the pulse (fraction)") # Table S3 'fracres t = 3wks' Treated = 0.597
    frac_resistant_week4 <- 0.585; label("Resistant fraction 4 weeks after the pulse (fraction)") # Table S3 'fracres t = 4wks' Treated = 0.585
    frac_resistant_week5 <- 0.563; label("Resistant fraction 5 weeks after the pulse (fraction)") # Table S3 'fracres t = 5wks' Treated = 0.563
    frac_resistant_week6 <- 0.548; label("Resistant fraction 6 weeks after the pulse (fraction)") # Table S3 'fracres t = 6wks' Treated = 0.548
    frac_resistant_week7 <- 0.551; label("Resistant fraction 7 weeks after the pulse (fraction)") # Table S3 'fracres t = 7wks' Treated = 0.551
    frac_resistant_week8 <- 0.499; label("Resistant fraction 8 weeks after the pulse (fraction)") # Table S3 'fracres t = 8wk' Treated = 0.499

    # Table 2 reports a mean-squared error of 0.024 for the two-population
    # fit; read as the residual variance on the viability-fraction scale.
    addSd_viability <- sqrt(0.024); label("Additive residual SD on viability, sqrt(MSE) (fraction)") # Table 2 'Mean-squared error' two population model = 0.024
  })

  model({
    rbase <- exp(lrbase)
    ic50_sensitive <- exp(lic50_sensitive)
    ic50_resistant <- exp(lic50_resistant)
    slope_sensitive <- exp(lslope_sensitive)
    slope_resistant <- exp(lslope_resistant)

    # Resistant fraction at time t (weeks after the pulse): the weekly
    # estimates, joined linearly between assay weeks and held at the
    # end-points outside weeks 0-8.
    if (t <= 0) {
      frac_resistant <- frac_resistant_week0
    } else if (t < 1) {
      frac_resistant <- frac_resistant_week0 + (frac_resistant_week1 - frac_resistant_week0) * t
    } else if (t < 2) {
      frac_resistant <- frac_resistant_week1 + (frac_resistant_week2 - frac_resistant_week1) * (t - 1)
    } else if (t < 3) {
      frac_resistant <- frac_resistant_week2 + (frac_resistant_week3 - frac_resistant_week2) * (t - 2)
    } else if (t < 4) {
      frac_resistant <- frac_resistant_week3 + (frac_resistant_week4 - frac_resistant_week3) * (t - 3)
    } else if (t < 5) {
      frac_resistant <- frac_resistant_week4 + (frac_resistant_week5 - frac_resistant_week4) * (t - 4)
    } else if (t < 6) {
      frac_resistant <- frac_resistant_week5 + (frac_resistant_week6 - frac_resistant_week5) * (t - 5)
    } else if (t < 7) {
      frac_resistant <- frac_resistant_week6 + (frac_resistant_week7 - frac_resistant_week6) * (t - 6)
    } else if (t < 8) {
      frac_resistant <- frac_resistant_week7 + (frac_resistant_week8 - frac_resistant_week7) * (t - 7)
    } else {
      frac_resistant <- frac_resistant_week8
    }

    # Eq 3: each subpopulation's viable fraction is a logistic function of
    # the applied concentration; the population viability is their sum
    # weighted by the subpopulation fractions. 1 / (1 + exp(m * (d - c))) is
    # written expit(m * (c - d)).
    viability_sensitive <- expit(slope_sensitive * (ic50_sensitive - CONC_DOXORUBICIN))
    viability_resistant <- expit(slope_resistant * (ic50_resistant - CONC_DOXORUBICIN))
    viability <- rbase * ((1 - frac_resistant) * viability_sensitive + frac_resistant * viability_resistant)

    viability ~ add(addSd_viability)
  })
}
