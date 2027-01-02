Wang_2009_nsclc_os_2l_placebo <- function() {
  description <- paste(
    "Parametric overall-survival (log-normal accelerated failure time) model",
    "for the INCLUDED population of second-line placebo (best supportive care)",
    "locally advanced or metastatic non-small-cell lung cancer (NSCLC)",
    "patients (trial 3, BR.21 erlotinib trial placebo arm, Shepherd 2005),",
    "developed by Wang et al. (2009). Modeled separately from active second-line",
    "treatments because of significant differences in several parameter",
    "estimates between placebo and active arms (Results, p. 168). Links",
    "categorical baseline ECOG performance status (0 reference vs 1, 2, 3),",
    "baseline tumor size centered at 8.5 cm, and week-8 fractional tumor",
    "reduction from baseline (PTR_wk8 = -RCFB8_SLD) to log(time to death,",
    "days). Algebraic and deterministic (no ODE state, no PK input, no IIV,",
    "no residual error): all between-subject survival variability is carried",
    "by sigma_os = 0.68. Outputs survivor function sur(t), density pdf_os,",
    "hazard, cumhazard, and individual median_os (days). Companion excluded",
    "placebo model: modellib('Wang_2009_nsclc_os_excluded_2l_placebo')."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 3, row 'Included population / Second-line",
    "(placebo)' (p. 169); equation: Eq. 1 (p. 168); ECOG distribution:",
    "Table 4 (p. 169).",
    "Source clinical trial: Shepherd FA et al., N Engl J Med. 2005;353:123-132.",
    "Companion placebo tumor-size model: modellib('Wang_2009_nsclc_tgi_pb');",
    "companion excluded-population OS model:",
    "modellib('Wang_2009_nsclc_os_excluded_2l_placebo').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "day",
    dosing = "n/a (no PK input; placebo / best supportive care arm)",
    concentration = "probability (model output sur is the probability of surviving beyond time t, not a drug concentration)"
  )

  covariateData <- list(
    WHO_PS = list(
      description = "Baseline Eastern Cooperative Oncology Group (ECOG) performance status score (0, 1, 2, or 3 in second-line NSCLC).",
      units = "(score)",
      type = "categorical",
      reference_category = 0,
      notes = paste(
        "Table 3 footnote a: for second-line placebo, alpha1 represents ECOG1 - ECOG0 (-0.51), ECOG2 - ECOG0 (-0.53), and ECOG3 - ECOG0 (-0.94), with ECOG 0 as the reference.",
        "Table 4 second-line included distribution (n = 907 pooled across active + placebo): ECOG 0 = 157 (17.3%), ECOG 1 = 575 (63.4%), ECOG 2 = 148 (16.3%), ECOG 3 = 27 (3%).",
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
        "Enters Eq. 1 centered at 8.5 cm: alpha2 * (TUMSZ - 8.5) with alpha2 = -0.043 1/cm (Table 3).",
        "Units are cm, matching Wang 2009 Eq. 1 and Table 2 M_BASE (8.6 cm for PB).",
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
        "model() converts via ptr_wk8 <- -RCFB8_SLD so the published coefficient alpha3 = +0.38 (Table 3) is preserved verbatim.",
        "Typical slow-group PB patient has PTR_wk8 ~= -0.149 (14.9% tumor growth; Discussion p. 171 notes second-line medians down to -14%).",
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
      notes = "Table 1: not collected in the erlotinib (BR.21) trial; excluded from all survival models."
    ),
    SEXF = list(
      description = "Sex (female indicator).",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: not significant in PB; not retained."
    ),
    PRIOR_RADIATION = list(
      description = "History of prior radiation therapy.",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: not significant in PB; not retained."
    ),
    AGE = list(
      description = "Baseline patient age.",
      units = "years",
      type = "continuous",
      notes = "Table 1: not significant in PB; not retained."
    ),
    PRIOR_CHEMO = list(
      description = "Number of prior chemotherapy treatments.",
      units = "(count)",
      type = "continuous",
      notes = "Table 1: not significant in PB; not retained."
    )
  )

  paper_specific_parameters <- c("mean_log_time_os_int_logdays")

  population <- list(
    species = "human",
    n_subjects = 907L,
    n_studies = 1L,
    age_range = "not reported in Wang 2009 (see Shepherd 2005 for BR.21 trial demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), second-line placebo (best supportive care); included population with pre- and post-baseline tumor measurements and >= 8 weeks survival",
    dose_range = "Placebo (PB) arm of registration trial 3 (BR.21, Shepherd 2005)",
    regions = "Multicenter registration trial submitted to the US FDA",
    biomarkers = "Overall survival (time to death, days); predictors ECOG (0/1/2/3), baseline tumor size (cm), and week-8 fractional tumor reduction PTR_wk8",
    notes = paste(
      "Table 4 pools second-line active and placebo arms (n = 907 included, n = 362 excluded with known ECOG); the placebo-only included count is not tabulated separately in Wang 2009.",
      "Combine with modellib('Wang_2009_nsclc_os_excluded_2l_placebo') for full-arm placebo survival simulations.",
      "Table 5 PB observed vs simulated median OS (combined included + excluded): 143 (95% CI 125, 191) vs 164 (137, 194) days.",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 3, row 'Included population / Second-line (placebo)' (p. 169); Eq. 1 (p. 168).
    # Fitted in SAS 9.1 as a parametric log-normal survival model (Methods, p. 173).
    mean_log_time_os_int_logdays <- 5.93
    label("Intercept alpha0 of log(time to death) at ECOG 0, baseline tumor size 8.5 cm, PTR_wk8 0; log scale (day)") # Table 3, Included Second-line (placebo): alpha0 = 5.93 (SE 0.15)
    cov_ecog1_mu_os <- -0.51
    label("Additive effect alpha1 of ECOG 1 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included Second-line (placebo): alpha1 ECOG1-ECOG0 = -0.51 (SE 0.16)
    cov_ecog2_mu_os <- -0.53
    label("Additive effect alpha1 of ECOG 2 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included Second-line (placebo): alpha1 ECOG2-ECOG0 = -0.53 (SE 0.19)
    cov_ecog3_mu_os <- -0.94
    label("Additive effect alpha1 of ECOG 3 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included Second-line (placebo): alpha1 ECOG3-ECOG0 = -0.94 (SE 0.25)
    cov_tsb_mu_os <- -0.043
    label("Slope alpha2 of baseline tumor size centered at 8.5 cm on log(time to death) (1/cm)") # Table 3, Included Second-line (placebo): alpha2 = -0.043 (SE 0.0097)
    cov_rcfb8_mu_os <- 0.38
    label("Slope alpha3 of week-8 fractional tumor reduction PTR_wk8 on log(time to death) (unitless)") # Table 3, Included Second-line (placebo): alpha3 = 0.38 (SE 0.16)
    sd_log_time <- 0.68
    label("Scale SD sigma_TD of log(time to death) for the log-normal AFT distribution (unitless)") # Table 3, Included Second-line (placebo): sigma_TD = 0.68 (SE 0.04); SD of log(T) per SAS LIFEREG
  })

  model({
    # Eq. 1 (p. 168): log(T) = alpha0 + alpha1*ECOG + alpha2*(Baseline - 8.5) + alpha3*PTR_wk8 + eps_TD
    ptr_wk8 <- -RCFB8_SLD
    mu_os_logdays <- mean_log_time_os_int_logdays +
      cov_ecog1_mu_os * (WHO_PS == 1) +
      cov_ecog2_mu_os * (WHO_PS == 2) +
      cov_ecog3_mu_os * (WHO_PS == 3) +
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
attr(Wang_2009_nsclc_os_2l_placebo, "message") <- paste(
  "Log-normal AFT overall-survival model for second-line placebo NSCLC, included population (Wang 2009 Table 3).",
  "Eq. 1: log(T in days) = 5.93 - 0.51*(WHO_PS == 1) - 0.53*(WHO_PS == 2) - 0.94*(WHO_PS == 3) - 0.043*(TUMSZ - 8.5) + 0.38*(-RCFB8_SLD) + eps, sigma_os = 0.68.",
  "Algebraic and deterministic (no ODE, no IIV, no residual error). Outputs: ptr_wk8, mu_os_logdays, median_os (days), sur, pdf_os, hazard, cumhazard.",
  "Companion excluded-population model: modellib('Wang_2009_nsclc_os_excluded_2l_placebo')."
)
Wang_2009_nsclc_os_2l_placebo
