Wang_2009_nsclc_os_excluded_2l_placebo <- function() {
  description <- paste(
    "Parametric overall-survival (log-normal accelerated failure time) model",
    "for the EXCLUDED population of second-line placebo (best supportive care)",
    "locally advanced or metastatic non-small-cell lung cancer (NSCLC)",
    "patients (trial 3, BR.21 erlotinib trial placebo arm, Shepherd 2005),",
    "developed by Wang et al. (2009). Modeled separately from active",
    "second-line treatments because of significant differences in parameter",
    "estimates between placebo and active groups (Results, p. 168). Excluded",
    "patients lacked pre- or post-baseline tumor measurements or died before",
    "week 8, so only categorical ECOG performance status (0 reference vs 1,",
    "2, 3) enters the survival model (Eq. 2): log(T) = alpha0 + alpha1_ecog",
    "+ eps_TD, eps_TD ~ N(0, sigma_TD^2). Algebraic and deterministic (no ODE",
    "state, no PK input, no IIV, no residual error): all between-subject",
    "survival variability is carried by sigma_os = 0.94. Combine with",
    "modellib('Wang_2009_nsclc_os_2l_placebo') for complete second-line",
    "placebo arm simulations."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 3, row 'Excluded population / Second-line",
    "(placebo)' (p. 169); equation: Eq. 2 (p. 169); ECOG distribution:",
    "Table 4 (p. 169).",
    "Source clinical trial: Shepherd FA et al., N Engl J Med. 2005;353:123-132.",
    "Companion included-population OS model:",
    "modellib('Wang_2009_nsclc_os_2l_placebo').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "day",
    dosing = "n/a (no PK input; placebo / best supportive care excluded population)",
    concentration = "probability (model output sur is the probability of surviving beyond time t, not a drug concentration)"
  )

  covariateData <- list(
    WHO_PS = list(
      description = "Baseline Eastern Cooperative Oncology Group (ECOG) performance status score (0, 1, 2, or 3 in second-line NSCLC).",
      units = "(score)",
      type = "categorical",
      reference_category = 0,
      notes = paste(
        "Table 3 footnote a: for second-line excluded placebo patients, alpha1 represents ECOG1 - ECOG0 (-0.68), ECOG2 - ECOG0 (-1.41), and ECOG3 - ECOG0 (-1.75), with ECOG 0 as the reference.",
        "Table 4 second-line excluded distribution (n = 362 pooled across active + placebo): ECOG 0 = 41 (11.3%), ECOG 1 = 187 (51.7%), ECOG 2 = 98 (27.1%), ECOG 3 = 36 (9.9%).",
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
      notes = "Results (p. 169): missing in a significant portion of excluded patients; only ECOG was retained in Eq. 2."
    )
  )

  paper_specific_parameters <- c("mean_log_time_os_int_logdays")

  population <- list(
    species = "human",
    n_subjects = 362L,
    n_studies = 1L,
    age_range = "not reported in Wang 2009 (see Shepherd 2005 for BR.21 trial demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), second-line placebo (best supportive care); excluded population (missing pre- or post-baseline tumor measurement or death before week 8)",
    dose_range = "Placebo (PB) arm of registration trial 3 (BR.21, Shepherd 2005); no treatment term in model",
    regions = "Multicenter registration trial submitted to the US FDA",
    biomarkers = "Overall survival (time to death, days); sole predictor ECOG (0/1/2/3)",
    notes = paste(
      "Table 4 pools second-line active and placebo excluded arms (n = 362 with known ECOG); the placebo-only excluded count is not tabulated separately in Wang 2009.",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 3, row 'Excluded population / Second-line (placebo)' (p. 169); Eq. 2 (p. 169).
    mean_log_time_os_int_logdays <- 5.32
    label("Intercept alpha0 of log(time to death) at ECOG 0; log scale (day)") # Table 3, Excluded Second-line (placebo): alpha0 = 5.32 (SE 0.34)
    cov_ecog1_mu_os <- -0.68
    label("Additive effect alpha1 of ECOG 1 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Excluded Second-line (placebo): alpha1 ECOG1-ECOG0 = -0.68 (SE 0.37)
    cov_ecog2_mu_os <- -1.41
    label("Additive effect alpha1 of ECOG 2 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Excluded Second-line (placebo): alpha1 ECOG2-ECOG0 = -1.41 (SE 0.39)
    cov_ecog3_mu_os <- -1.75
    label("Additive effect alpha1 of ECOG 3 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Excluded Second-line (placebo): alpha1 ECOG3-ECOG0 = -1.75 (SE 0.45)
    sd_log_time <- 0.94
    label("Scale SD sigma_TD of log(time to death) for the log-normal AFT distribution (unitless)") # Table 3, Excluded Second-line (placebo): sigma_TD = 0.94 (SE 0.074); SD of log(T) per SAS LIFEREG
  })

  model({
    # Eq. 2 (p. 169): log(T) = alpha0 + alpha1 * ECOG + eps_TD
    mu_os_logdays <- mean_log_time_os_int_logdays +
      cov_ecog1_mu_os * (WHO_PS == 1) +
      cov_ecog2_mu_os * (WHO_PS == 2) +
      cov_ecog3_mu_os * (WHO_PS == 3)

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
attr(Wang_2009_nsclc_os_excluded_2l_placebo, "message") <- paste(
  "Log-normal AFT overall-survival model for second-line placebo NSCLC, excluded population (Wang 2009 Table 3).",
  "Eq. 2: log(T in days) = 5.32 - 0.68*(WHO_PS == 1) - 1.41*(WHO_PS == 2) - 1.75*(WHO_PS == 3) + eps, sigma_os = 0.94.",
  "Algebraic and deterministic (no ODE, no IIV, no residual error). Outputs: mu_os_logdays, median_os (days), sur, pdf_os, hazard, cumhazard.",
  "Combine with modellib('Wang_2009_nsclc_os_2l_placebo') for complete second-line placebo arm simulations."
)
Wang_2009_nsclc_os_excluded_2l_placebo
