Tsukada_2023_ulotaront_QTcF <- function() {
  description <- paste(
    "Typical-value linear concentration-QTc model (primary Model C) for the",
    "TAAR1 agonist ulotaront (SEP-363856) and its major, pharmacologically",
    "inactive metabolite SEP-383103 in 66 adults with schizophrenia from a",
    "randomized, single-dose, three-period crossover thorough-QT study",
    "(ulotaront 150 mg, placebo, moxifloxacin 400 mg; NCT04369391). The",
    "endpoint is ddQTcF, the placebo-adjusted change from baseline in the",
    "Fridericia-corrected QT interval (ms): ddQTcF = e0 + slope_ulotaront *",
    "CP_ULOTARONT_NGML + slope_sep383103 * CP_SEP383103_NGML, with a",
    "treatment-specific intercept of -1.03 ms and slopes of about 0.011 and",
    "0.0090 ms per ng/mL. The baseline-QTcF and nominal-time fixed effects",
    "cancel in the placebo-adjusted typical prediction; the random intercept",
    "and slopes and the residual error were not reported. PD-only model: both",
    "plasma concentrations are supplied as time-varying covariates. The",
    "positive-control model of the same study is",
    "Tsukada_2023_moxifloxacin_QTcF.R.",
    sep = " "
  )

  reference <- paste(
    "Tsukada H, Milanovic SM, Darpo B, Xue H, Xiong K, Tripp E, Lennek L,",
    "Worden M, Hopkins SC, Galluppi GR. A randomized, single-dose, crossover",
    "study of the effects of ulotaront on electrocardiogram intervals in",
    "subjects with schizophrenia. Clin Transl Sci. 2023;16(6):1063-1074.",
    "doi:10.1111/cts.13512.",
    sep = " "
  )

  vignette <- "Tsukada_2023_ulotaront_QTc"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by external ulotaront and SEP-383103 plasma-concentration covariates)",
    concentration = "(observation QTcF is ddQTcF, the placebo-adjusted change from baseline in the Fridericia-corrected QT interval, ms; driving covariates CP_ULOTARONT_NGML and CP_SEP383103_NGML are in ng/mL)"
  )

  covariateData <- list(
    CP_ULOTARONT_NGML = list(
      description = "Instantaneous ulotaront (SEP-363856, parent) plasma concentration time-matched to each ECG, supplied as a time-varying covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the term slope_ulotaront * CP_ULOTARONT_NGML. Tsukada 2023",
        "Table 2 footnote: concentrations are 0 in the placebo period;",
        "pre-dose values below the limit of quantitation are 0 and post-dose",
        "values below it are half the limit. Observed range up to 835 ng/mL;",
        "geometric-mean Cmax 458 ng/mL after a single 150 mg dose (Results",
        "'Concentration-QTc analysis').",
        "Member of the CP_<analyte> family."
      ),
      source_name = "ulotaront plasma concentration"
    ),
    CP_SEP383103_NGML = list(
      description = "Instantaneous plasma concentration of SEP-383103, the major circulating metabolite of ulotaront (not pharmacologically active in vitro), time-matched to each ECG and supplied as a time-varying covariate.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the term slope_sep383103 * CP_SEP383103_NGML. Same",
        "below-quantitation and placebo handling as CP_ULOTARONT_NGML (Table 2",
        "footnote). Geometric-mean Cmax 213 ng/mL after ulotaront 150 mg;",
        "geometric-mean t1/2 10.0 h (Results 'Concentration-QTc analysis').",
        "Member of the CP_<analyte> family."
      ),
      source_name = "SEP-383103 plasma concentration"
    )
  )

  covariatesDataExcluded <- list(
    CP_SEP363854_NGML = list(
      description = "Plasma concentration of the minor metabolite SEP-363854 (binds TAAR1).",
      units = "ng/mL",
      type = "continuous",
      notes = "Included in candidate Models A, B, D and F of Table S1; none had the smallest AIC, and the primary Model C does not include it. Geometric-mean Cmax 11.3 ng/mL."
    ),
    QTC_BL = list(
      description = "Baseline QTcF, centred on the population mean baseline of the same period.",
      units = "ms",
      type = "continuous",
      notes = "A fixed-effect covariate of the fitted model (Methods 'Concentration-QTc analysis'), but its coefficient is not printed; it cancels from the placebo-adjusted typical prediction at the mean baseline, which is what this file encodes."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    age_range = "24-64 years; mean 48.3",
    weight_range = "57.8-122.8 kg; mean 84.21",
    sex_female_pct = 21.2,
    disease_state = "Clinically stable adults with schizophrenia (DSM-5), PANSS total score <= 80 and CGI-S <= 4; antipsychotics withdrawn for at least 3 days or five half-lives before dosing.",
    dose_range = "Single oral ulotaront 150 mg (fasted), single oral moxifloxacin 400 mg, and placebo in a six-sequence Williams-square three-period crossover with 5-day washouts.",
    regions = "United States (five sites)",
    notes = paste(
      "NCT04369391; enrolled June-November 2020. 68 randomized, 66 dosed",
      "(safety, QTc and PK/QTc analysis populations), 60 completed all three",
      "periods. Mean PANSS total 57.5, mean CGI-S 2.9 at baseline.",
      "Continuous 12-lead Holter ECGs, up to 10 replicates per time point at",
      "pre-dose and 0.5-24 h; time-matched PK samples at 0.5, 1, 2, 2.5, 3,",
      "3.5, 4, 5, 6, 8, 12 and 24 h (Methods; Supplementary Methods)."
    )
  )

  ini({
    # Tsukada 2023 Methods 'Concentration-QTc analysis' and Table 2 footnote:
    #   dQTcF_ijk = intercept + theta_trt * TRT_j + beta_k(time) +
    #               alpha * (BL_QTcF_i - mean BL) + (s1 + r1_i) * C_ulo +
    #               (s2 + r2_i) * C_sep + r0_i + eps
    # The placebo-adjusted typical prediction at the mean baseline (Table 2)
    # is theta_trt + s1 * C_ulo + s2 * C_sep.

    e0 <- -1.03
    label("Treatment-specific intercept of ddQTcF, active minus placebo (ms)") # Table S1 Model C 'Treatment effect-specific intercept' = -1.03 (t = -1.07); Results 'Concentration-QTc analysis'

    slope_ulotaront <- 0.01056
    label("Linear ulotaront concentration-ddQTcF slope (ms/(ng/mL))") # Table S1 Model C ulotaront slope printed 0.011 (P = 0.0164); 0.01056 back-solved from Table 2 (see vignette)

    slope_sep383103 <- 0.009015
    label("Linear SEP-383103 concentration-ddQTcF slope (ms/(ng/mL))") # Table S1 Model C SEP-383103 slope printed 0.0090 (P = 0.4642); 0.009015 back-solved from Table 2 (see vignette)

    # Random intercept and slopes per subject and the residual error of the
    # linear mixed-effects model are not reported, so no etas are declared
    # (typical-value model).
    addSd <- fixed(0)
    label("Additive residual error SD on ddQTcF; not reported in source (ms)")
  })

  model({
    # Placebo-adjusted typical prediction of the primary Model C: treatment
    # intercept plus the two concentration terms (time and centred-baseline
    # terms cancel against placebo at the population-mean baseline).
    QTcF <- e0 + slope_ulotaront * CP_ULOTARONT_NGML +
      slope_sep383103 * CP_SEP383103_NGML
    QTcF ~ add(addSd)
  })
}
