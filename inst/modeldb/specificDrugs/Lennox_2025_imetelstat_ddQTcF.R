Lennox_2025_imetelstat_ddQTcF <- function() {
  description <- paste(
    "Concentration-DeltaDeltaQTcF linear mixed-effects PD model for the",
    "oligonucleotide telomerase inhibitor imetelstat in 45 adults with",
    "lower-risk myelodysplastic syndromes (29 imetelstat, 16 placebo) from",
    "the ventricular repolarization substudy of the phase III IMerge trial",
    "(imetelstat 7.1 mg/kg active dose, equivalent to 7.5 mg/kg imetelstat",
    "sodium, as a 2-h IV infusion; triplicate ECGs and time-matched PK",
    "samples over 0.5-8 h after the start of the first infusion). The",
    "endpoint is the placebo-corrected change from baseline in the",
    "Fridericia-corrected QT interval (DeltaDeltaQTcF, ms). Typical-value",
    "structure: DeltaDeltaQTcF = 4.51 * ON_TREATMENT - 0.024 *",
    "CP_IMETELSTAT_UGML (treatment-specific intercept plus a linear slope),",
    "the active-minus-placebo difference of the prespecified Garnett 2018",
    "model, in which the overall intercept, the centred-baseline-QTcF effect",
    "and the categorical time effects cancel. Neither the slope nor the",
    "intercept is statistically significant (p = 0.50 and 0.126). PD-only",
    "model: imetelstat plasma concentration is supplied as a time-varying",
    "covariate, which GonzalezSales_2024_imetelstat can generate.",
    sep = " "
  )

  reference <- paste(
    "Lennox AL, Sun L, Huang F, Kelly Behrs M, Kleiman R, Xue H, Bhise N,",
    "Wan Y, Berry T, Feller F, Morcos PN. (2025). Low Proarrhythmic Risk",
    "of Imetelstat, a Novel Oligonucleotide Telomerase Inhibitor: A",
    "Translational Analysis. Clin Transl Sci 18(2):e70169.",
    "doi:10.1111/cts.70169.",
    sep = " "
  )

  vignette <- "Lennox_2025_imetelstat"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external imetelstat plasma-concentration covariate)",
    concentration = "(observation QTcF is DeltaDeltaQTcF, the placebo-corrected change from baseline in the Fridericia-corrected QT interval, ms; driving covariate CP_IMETELSTAT_UGML is in ug/mL)"
  )

  covariateData <- list(
    CP_IMETELSTAT_UGML = list(
      description = "Instantaneous imetelstat plasma concentration at the time of each ECG, supplied as a time-varying covariate from observed plasma samples or an external PK source.",
      units = "ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives DeltaDeltaQTcF = cov_on_treatment_e0 * ON_TREATMENT + slope *",
        "CP_IMETELSTAT_UGML. Lennox 2025 regressed on the imetelstat plasma",
        "concentration measured by a validated hybridization-ELISA (LLOQ",
        "0.490 ug/mL) at the ECG time points, set to 0 for placebo",
        "(Methods 'Clinical QTc Substudy Analyses'). Reference exposure:",
        "geometric-mean Cmax 89.5 ug/mL at 7.1 mg/kg active dose (7.5 mg/kg",
        "imetelstat sodium) in LR-MDS, cited from Gonzalez-Sales 2024; the",
        "4896 g/mol imetelstat-sodium molecular weight used by that model",
        "converts its umol/L Cc to this column (1 umol/L = 4.896 ug/mL)."
      ),
      source_name = "imetelstat plasma concentration"
    ),
    ON_TREATMENT = list(
      description = "Treatment indicator: 1 = imetelstat arm, 0 = placebo arm (parallel-group randomised substudy).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = paste(
        "Source paper: 'study treatment (active = 1 or placebo = 0)' as a",
        "fixed effect (Methods 'Clinical QTc Substudy Analyses'); its",
        "coefficient is the 'treatment effect-specific intercept' of 4.51",
        "ms (Results). The placebo-corrected effect is theta_trt * 1 +",
        "slope * C minus theta_trt * 0 at C = 0, i.e. DeltaDeltaQTcF =",
        "theta_trt + slope * C for the active arm and 0 for placebo."
      ),
      source_name = "TRT (study treatment)"
    )
  )

  covariatesDataExcluded <- list(
    QTC_BL = list(
      description = "Baseline QTcF for the individual patient (ms).",
      units = "ms",
      type = "continuous",
      notes = "Entered the prespecified model centred on the population mean baseline QTcF (Methods). Its coefficient and the centring value are not reported, and the term cancels in the placebo-corrected DeltaDeltaQTcF this file encodes."
    ),
    NTIME = list(
      description = "Nominal post-dose ECG time point (0.5, 1, 2, 4, 6, 8 h after the start of infusion), categorical.",
      units = "h",
      type = "categorical",
      notes = "Categorical time fixed effect in the prespecified model (Methods). Coefficients not reported; the term cancels in DeltaDeltaQTcF."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    age_range = "adults (not reported for the substudy)",
    weight_range = "not reported for the substudy",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported for the substudy",
    disease_state = paste(
      "Transfusion-dependent lower-risk (IPSS low or intermediate-1)",
      "myelodysplastic syndromes, relapsed after, refractory to or",
      "ineligible for erythropoiesis-stimulating agents."
    ),
    dose_range = paste(
      "Imetelstat 7.1 mg/kg active dose (equivalent to 7.5 mg/kg",
      "imetelstat sodium) as a 2-h IV infusion every 4 weeks, or placebo;",
      "the C-QTc analysis used cycle 1 day 1 only (single dose)."
    ),
    regions = "Multinational (IMerge, NCT02598661)",
    notes = paste(
      "Ventricular repolarization substudy of the double-blind,",
      "placebo-controlled phase III IMerge trial: 54 randomised (35",
      "imetelstat, 19 placebo), 45 analysed (29 imetelstat, 16 placebo).",
      "Holter-extracted triplicate 12-lead ECGs at -1.0, -0.5 and 0 h",
      "pre-dose and 0.5, 1, 2, 4, 6 and 8 h after the start of infusion,",
      "each followed by a time-matched PK sample. Fitted in SAS 9.4. The",
      "paper also reports an in vitro hERG assay (no inhibition up to 750",
      "ug/mL imetelstat sodium) and a telemetered cynomolgus monkey study",
      "(no QTcF change); neither yields a model."
    )
  )

  ini({
    # Lennox 2025 Results: 'treatment effect-specific intercept of 4.51 ms
    # (90% CI, -0.346 to 9.364; p = 0.1260)'; Figure 4 caption:
    # 'DeltaDeltaQTcF (ms) = 4.51 (ms) -0.024 (ms per ug/mL) x imetelstat
    # plasma concentration (ug/mL)'.
    cov_on_treatment_e0 <- 4.51
    label("Treatment-specific intercept on DeltaDeltaQTcF (ms)")

    # Lennox 2025 Results: 'estimated population slope of the
    # concentration-QTc relationship in the final model was -0.024 ms per
    # ug/mL (90% CI, -0.0827 to 0.0347; p = 0.5000)'.
    slope <- -0.024
    label("Linear concentration-DeltaDeltaQTcF slope (ms/(ug/mL))")

    # The final model kept a random intercept per patient (the random
    # slope was dropped because the G matrix was not positive definite),
    # but neither its variance nor the residual variance is reported, so
    # no eta is declared (typical-value model). The random intercept also
    # cancels in the placebo-corrected contrast.
    addSd <- fixed(0)
    label("Additive residual error SD on DeltaDeltaQTcF; not reported in source (ms)")
  })

  model({
    # Lennox 2025 Methods 'Clinical QTc Substudy Analyses' (Garnett 2018
    # prespecified model): DeltaQTcF = intercept + theta_trt * TRT +
    # slope * C + theta_bl * (QTcF_bl - mean) + time_k + eta. The
    # time-matched active-minus-placebo difference at the population-mean
    # baseline leaves theta_trt * TRT + slope * C (placebo C = 0).
    QTcF <- cov_on_treatment_e0 * ON_TREATMENT + slope * CP_IMETELSTAT_UGML
    QTcF ~ add(addSd)
  })
}
