Wang_2009_nsclc_os_excluded_1l <- function() {
  description <- paste(
    "Parametric overall-survival (log-normal accelerated failure time) model",
    "for the EXCLUDED population (n = 554 with known ECOG) of first-line",
    "locally advanced or metastatic non-small-cell lung cancer (NSCLC)",
    "patients across two FDA registration trials (Sandler 2006 PCB/PC;",
    "Fossella 2003 DC/DCb/VC), developed by Wang et al. (2009). Excluded",
    "patients lacked pre- or post-baseline tumor measurements or died before",
    "week 8, so only ECOG performance status (0 vs 1) enters the survival",
    "model (Eq. 2): log(T) = alpha0 + alpha1 * (ECOG == 1) + eps_TD,",
    "eps_TD ~ N(0, sigma_TD^2). Algebraic and deterministic (no ODE state,",
    "no PK input, no IIV, no residual error): all between-subject survival",
    "variability is carried by sigma_os = 1.40. Combine in proportion (26.5%",
    "excluded in Table 4) with modellib('Wang_2009_nsclc_os_1l') to simulate",
    "complete first-line NSCLC trials."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 3, row 'Excluded population / First-line'",
    "(p. 169); equation: Eq. 2 (p. 169); ECOG distribution: Table 4 (p. 169).",
    "Companion included-population OS model: modellib('Wang_2009_nsclc_os_1l').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "day",
    dosing = "n/a (no PK input and no treatment-effect term; excluded-population survival depends only on ECOG status)",
    concentration = "probability (model output sur is the probability of surviving beyond time t, not a drug concentration)"
  )

  covariateData <- list(
    WHO_PS = list(
      description = "Baseline Eastern Cooperative Oncology Group (ECOG) performance status score (0 or 1 in first-line NSCLC).",
      units = "(score)",
      type = "categorical",
      reference_category = 0,
      notes = paste(
        "Table 3 footnote a: for first-line excluded patients, alpha1 = -0.51 represents ECOG1 - ECOG0 (ECOG 0 is the reference).",
        "Table 4 first-line excluded distribution (n = 554): ECOG 0 = 254 (45.8%), ECOG 1 = 300 (54.2%).",
        sep = " "
      ),
      source_name = "ECOG"
    )
  )

  covariatesDataExcluded <- list(
    TUMSZ = list(
      description = "Baseline tumor size (RECIST sum of longest dimensions).",
      units = "cm",
      type = "continuous",
      notes = "Results (p. 169): missing in a significant portion of excluded patients (485 across all trials had no baseline measurement); only ECOG was retained in Eq. 2."
    )
  )

  paper_specific_parameters <- c("mean_log_time_os_int_logdays")

  population <- list(
    species = "human",
    n_subjects = 554L,
    n_studies = 2L,
    age_range = "not reported in Wang 2009 (see Sandler 2006 and Fossella 2003 for trial demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), first-line treatment; excluded population (missing pre- or post-baseline tumor measurement or death before week 8)",
    dose_range = "Pooled across five first-line arms: PCB, PC (trial 1) and DC, DCb, VC (trial 2); no treatment term in model",
    regions = "Multicenter registration trials submitted to the US FDA",
    biomarkers = "Overall survival (time to death, days); sole predictor ECOG (0/1)",
    notes = paste(
      "n_subjects = 554 from Table 4 (First line - Excluded: 254 ECOG 0 [45.8%], 300 ECOG 1 [54.2%]), representing 554 / (1538 + 554) = 26.5% of first-line patients with known ECOG.",
      "Across all four trials (3,398 patients), exclusions arose from 485 patients with no baseline measurement, 404 with no post-baseline measurement, 38 with unknown ECOG, and 350 who did not survive to 8 weeks (overlapping categories; Methods, pp. 172-173).",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 3, row 'Excluded population / First-line' (p. 169); Eq. 2 (p. 169).
    mean_log_time_os_int_logdays <- 5.42
    label("Intercept alpha0 of log(time to death) at ECOG 0; log scale (day)") # Table 3, Excluded First-line: alpha0 = 5.42 (SE 0.091)
    cov_ecog1_mu_os <- -0.51
    label("Additive effect alpha1 of ECOG 1 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Excluded First-line: alpha1 (ECOG1 - ECOG0) = -0.51 (SE 0.12)
    sd_log_time <- 1.40
    label("Scale SD sigma_TD of log(time to death) for the log-normal AFT distribution (unitless)") # Table 3, Excluded First-line: sigma_TD = 1.40 (SE 0.048); SD of log(T) per SAS LIFEREG
  })

  model({
    # Eq. 2 (p. 169): log(T) = alpha0 + alpha1 * ECOG + eps_TD
    mu_os_logdays <- mean_log_time_os_int_logdays + cov_ecog1_mu_os * (WHO_PS == 1)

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
attr(Wang_2009_nsclc_os_excluded_1l, "message") <- paste(
  "Log-normal AFT overall-survival model for first-line NSCLC, excluded population (Wang 2009 Table 3, n = 554).",
  "Eq. 2: log(T in days) = 5.42 - 0.51*(WHO_PS == 1) + eps, sigma_os = 1.40.",
  "Algebraic and deterministic (no ODE, no IIV, no residual error). Outputs: mu_os_logdays, median_os (days), sur, pdf_os, hazard, cumhazard.",
  "Combine with modellib('Wang_2009_nsclc_os_1l') for complete first-line NSCLC trial simulations."
)
Wang_2009_nsclc_os_excluded_1l
