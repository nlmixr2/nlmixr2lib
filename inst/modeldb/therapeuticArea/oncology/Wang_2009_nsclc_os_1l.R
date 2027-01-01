Wang_2009_nsclc_os_1l <- function() {
  description <- paste(
    "Parametric overall-survival (log-normal accelerated failure time) model",
    "for the INCLUDED population (n = 1,538) of first-line locally advanced or",
    "metastatic non-small-cell lung cancer (NSCLC) patients across two FDA",
    "registration trials (Sandler 2006 PCB/PC; Fossella 2003 DC/DCb/VC),",
    "developed by Wang et al. (2009). Links baseline ECOG performance status",
    "(0 vs 1), baseline tumor size centered at 8.5 cm, and week-8 fractional",
    "tumor reduction from baseline (PTR_wk8 = -RCFB8_SLD) to log(time to",
    "death, days): log(T) = alpha0 + alpha1 * (ECOG == 1) + alpha2 *",
    "(Baseline - 8.5) + alpha3 * PTR_wk8 + eps_TD, eps_TD ~ N(0, sigma_TD^2).",
    "Algebraic and deterministic (no ODE state, no PK input, no IIV, no",
    "residual error): all between-subject survival variability is carried by",
    "the AFT scale parameter sigma_os = 0.71. Outputs survivor function sur(t),",
    "density pdf_os, hazard, cumhazard, and individual median_os (days).",
    "Companion excluded-population model: modellib('Wang_2009_nsclc_os_excluded_1l')."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 3, row 'Included population / First-line'",
    "(p. 169); equation: Eq. 1 (p. 168); ECOG distribution: Table 4 (p. 169).",
    "Companion first-line tumor-size models: Wang_2009_nsclc_tgi_pcb,",
    "Wang_2009_nsclc_tgi_pc, Wang_2009_nsclc_tgi_dc, Wang_2009_nsclc_tgi_dcb,",
    "Wang_2009_nsclc_tgi_vc; companion excluded-population OS model:",
    "modellib('Wang_2009_nsclc_os_excluded_1l').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "day",
    dosing = "n/a (no PK input; treatment effect enters via the week-8 tumor size reduction RCFB8_SLD)",
    concentration = "probability (model output sur is the probability of surviving beyond time t, not a drug concentration)"
  )

  covariateData <- list(
    WHO_PS = list(
      description = "Baseline Eastern Cooperative Oncology Group (ECOG) performance status score (0 or 1 in first-line NSCLC).",
      units = "(score)",
      type = "categorical",
      reference_category = 0,
      notes = paste(
        "Table 3 footnote a: for first-line treatment, alpha1 represents ECOG1 - ECOG0 (ECOG 0 is the reference).",
        "Table 4 first-line included distribution (n = 1,538): ECOG 0 = 799 (52%), ECOG 1 = 739 (48%); no ECOG 2 or 3 patients were enrolled in the first-line included cohort.",
        sep = " "
      ),
      source_name = "ECOG"
    ),
    TUMSZ = list(
      description = "Baseline tumor size (RECIST sum of longest dimensions of measurable target lesions).",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters Eq. 1 centered at 8.5 cm: alpha2 * (TUMSZ - 8.5) with alpha2 = -0.029 1/cm (Table 3).",
        "Units are cm, matching Wang 2009 Eq. 1 and Table 2 M_BASE (8.0-9.2 cm across first-line arms).",
        sep = " "
      ),
      source_name = "Baseline"
    ),
    RCFB8_SLD = list(
      description = "Week-8 relative (fractional) change from baseline in tumor sum of longest dimensions: (TS(week 8) - BASE) / BASE. Negative values indicate tumor shrinkage.",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Wang 2009 Eq. 1 uses percentage tumor reduction from baseline at week 8 (PTR_wk8) expressed as a fraction with positive values indicating shrinkage: PTR_wk8 = (BASE - TS(8)) / BASE = -RCFB8_SLD.",
        "model() converts via ptr_wk8 <- -RCFB8_SLD so the published coefficient alpha3 = +1.07 (Table 3) is preserved verbatim.",
        "Published first-line median PTR_wk8 ranged from 0.15 to 0.29 (15% to 29% reduction; Discussion p. 171).",
        "Typically derived from a companion Table 2 tumor-size model (e.g. Wang_2009_nsclc_tgi_pcb), which exposes rcfb8_sld directly.",
        sep = " "
      ),
      source_name = "PTR_wk8"
    )
  )

  covariatesDataExcluded <- list(
    LDH = list(
      description = "Baseline serum lactate dehydrogenase.",
      units = "IU/L",
      type = "continuous",
      notes = "Table 1: significant in all five first-line arms where available (PCB, PC, DC, DCb, VC), but excluded because the erlotinib and pemetrexed trials lacked LDH data (Results, pp. 167-168)."
    ),
    SEXF = list(
      description = "Sex (female indicator).",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: significant in PCB and PC only; not consistent across the nine arms and not retained."
    ),
    PRIOR_RADIATION = list(
      description = "History of prior radiation therapy.",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: not significant in any first-line arm (significant in DT and PT only); not retained."
    ),
    AGE = list(
      description = "Baseline patient age.",
      units = "years",
      type = "continuous",
      notes = "Table 1: not significant in any of the nine arms; not retained."
    )
  )

  paper_specific_parameters <- c("mean_log_time_os_int_logdays")

  population <- list(
    species = "human",
    n_subjects = 1538L,
    n_studies = 2L,
    age_range = "not reported in Wang 2009 (see Sandler 2006 and Fossella 2003 for trial demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), first-line treatment; included population with pre- and post-baseline tumor measurements and >= 8 weeks survival",
    dose_range = "Pooled across five first-line arms: PCB, PC (trial 1, Sandler 2006) and DC, DCb, VC (trial 2, TAX 326, Fossella 2003)",
    regions = "Multicenter registration trials submitted to the US FDA",
    biomarkers = "Overall survival (time to death, days); predictors ECOG (0/1), baseline tumor size (cm), and week-8 fractional tumor reduction PTR_wk8",
    notes = paste(
      "n_subjects = 1,538 from Table 4 (First line - Included: 799 ECOG 0 [52%], 739 ECOG 1 [48%]).",
      "An additional 554 first-line patients with known ECOG were in the excluded population (Table 4: 254 ECOG 0 [45.8%], 300 ECOG 1 [54.2%]), representing 26.5% of first-line patients; combine with modellib('Wang_2009_nsclc_os_excluded_1l') for full-trial survival simulations.",
      "Additional Table 1 baseline factors screened by Cox stepwise regression and not retained: 6-month weight loss (<5% vs >=5%), prior surgery, and disease stage (III vs IV).",
      "Table 5 observed vs simulated median OS (combined included + excluded): PC 315 vs 328 d, PCB 374 vs 364 d, VC 304 vs 317 d, DC 331 vs 309 d, DCb 277 vs 295 d.",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 3, row 'Included population / First-line' (p. 169); Eq. 1 (p. 168).
    # Fitted in SAS 9.1 as a parametric log-normal survival model (Methods, p. 173).
    mean_log_time_os_int_logdays <- 5.75
    label("Intercept alpha0 of log(time to death) at ECOG 0, baseline tumor size 8.5 cm, PTR_wk8 0; log scale (day)") # Table 3, Included First-line: alpha0 = 5.75 (SE 0.033)
    cov_ecog1_mu_os <- -0.21
    label("Additive effect alpha1 of ECOG 1 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included First-line: alpha1 (ECOG1 - ECOG0) = -0.21 (SE 0.038)
    cov_tsb_mu_os <- -0.029
    label("Slope alpha2 of baseline tumor size centered at 8.5 cm on log(time to death) (1/cm)") # Table 3, Included First-line: alpha2 = -0.029 (SE 0.0035)
    cov_rcfb8_mu_os <- 1.07
    label("Slope alpha3 of week-8 fractional tumor reduction PTR_wk8 on log(time to death) (unitless)") # Table 3, Included First-line: alpha3 = 1.07 (SE 0.080)
    sd_log_time <- 0.71
    label("Scale SD sigma_TD of log(time to death) for the log-normal AFT distribution (unitless)") # Table 3, Included First-line: sigma_TD = 0.71 (SE 0.015); SD of log(T) per SAS LIFEREG
  })

  model({
    # Eq. 1 (p. 168): log(T) = alpha0 + alpha1*ECOG + alpha2*(Baseline - 8.5) + alpha3*PTR_wk8 + eps_TD
    # Convert canonical RCFB8_SLD = (TS(8) - BASE) / BASE to Wang 2009's PTR_wk8 = (BASE - TS(8)) / BASE.
    ptr_wk8 <- -RCFB8_SLD
    mu_os_logdays <- mean_log_time_os_int_logdays +
      cov_ecog1_mu_os * (WHO_PS == 1) +
      cov_tsb_mu_os * (TUMSZ - 8.5) +
      cov_rcfb8_mu_os * ptr_wk8

    # Log-normal survivor function S(t) = 1 - Phi((log(t) - mu) / sigma), density, hazard, and cumulative hazard.
    del_t <- 1e-6
    t_pos <- t + del_t
    z_os <- (log(t_pos) - mu_os_logdays) / sd_log_time
    sur <- 1 - pnorm(z_os)
    pdf_os <- exp(-0.5 * z_os * z_os) / (t_pos * sd_log_time * sqrt(2 * pi))
    hazard <- pdf_os / (sur + 1e-30)
    cumhazard <- -log(sur + 1e-30)

    # Individual median overall survival in days
    median_os <- exp(mu_os_logdays)
  })
}
attr(Wang_2009_nsclc_os_1l, "message") <- paste(
  "Log-normal AFT overall-survival model for first-line NSCLC, included population (Wang 2009 Table 3, n = 1,538).",
  "Eq. 1: log(T in days) = 5.75 - 0.21*(WHO_PS == 1) - 0.029*(TUMSZ - 8.5) + 1.07*(-RCFB8_SLD) + eps, sigma_os = 0.71.",
  "Algebraic and deterministic (no ODE, no IIV, no residual error). Outputs: ptr_wk8, mu_os_logdays, median_os (days), sur, pdf_os, hazard, cumhazard.",
  "Companion excluded-population model: modellib('Wang_2009_nsclc_os_excluded_1l')."
)
Wang_2009_nsclc_os_1l
