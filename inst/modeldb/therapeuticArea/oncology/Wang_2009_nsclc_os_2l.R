Wang_2009_nsclc_os_2l <- function() {
  description <- paste(
    "Parametric overall-survival (log-normal accelerated failure time) model",
    "for the INCLUDED population of second-line active-treatment locally",
    "advanced or metastatic non-small-cell lung cancer (NSCLC) patients across",
    "two FDA registration trials (Shepherd 2005 ET; Hanna 2004 DT/PT),",
    "developed by Wang et al. (2009). Links categorical baseline ECOG",
    "performance status (0 reference vs 1, 2, 3), baseline tumor size centered",
    "at 8.5 cm, and week-8 fractional tumor reduction from baseline",
    "(PTR_wk8 = -RCFB8_SLD) to log(time to death, days): log(T) = alpha0 +",
    "alpha1_ecog + alpha2 * (Baseline - 8.5) + alpha3 * PTR_wk8 + eps_TD,",
    "eps_TD ~ N(0, sigma_TD^2). Algebraic and deterministic (no ODE state, no",
    "PK input, no IIV, no residual error): all between-subject survival",
    "variability is carried by sigma_os = 0.72. Outputs survivor function",
    "sur(t), density pdf_os, hazard, cumhazard, and individual median_os",
    "(days). Companion second-line excluded model:",
    "modellib('Wang_2009_nsclc_os_excluded_2l')."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 3, row 'Included population / Second-line",
    "(treatment)' (p. 169); equation: Eq. 1 (p. 168); ECOG distribution:",
    "Table 4 (p. 169).",
    "Companion second-line active-treatment tumor-size models:",
    "Wang_2009_nsclc_tgi_dt, Wang_2009_nsclc_tgi_pt, Wang_2009_nsclc_tgi_et;",
    "companion excluded-population OS model:",
    "modellib('Wang_2009_nsclc_os_excluded_2l').",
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
      description = "Baseline Eastern Cooperative Oncology Group (ECOG) performance status score (0, 1, 2, or 3 in second-line NSCLC).",
      units = "(score)",
      type = "categorical",
      reference_category = 0,
      notes = paste(
        "Table 3 footnote a: for second-line treatment, alpha1 represents ECOG1 - ECOG0 (-0.34), ECOG2 - ECOG0 (-0.61), and ECOG3 - ECOG0 (-0.62), with ECOG 0 as the reference.",
        "Table 4 second-line included distribution (n = 907 across active + placebo): ECOG 0 = 157 (17.3%), ECOG 1 = 575 (63.4%), ECOG 2 = 148 (16.3%), ECOG 3 = 27 (3%).",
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
        "Units are cm, matching Wang 2009 Eq. 1 and Table 2 M_BASE (7.4-8.5 cm across second-line active arms).",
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
        "model() converts via ptr_wk8 <- -RCFB8_SLD so the published coefficient alpha3 = +0.42 (Table 3) is preserved verbatim.",
        "Published second-line median PTR_wk8 ranged from -0.14 (tumor size increase) to 0.12 (Discussion p. 171).",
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
      notes = "Table 1: not collected in the erlotinib and pemetrexed second-line trials; excluded from all survival models (Results, pp. 167-168)."
    ),
    SEXF = list(
      description = "Sex (female indicator).",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: not significant in any second-line arm (PB, ET, DT, PT); not retained."
    ),
    PRIOR_RADIATION = list(
      description = "History of prior radiation therapy.",
      units = "(binary)",
      type = "binary",
      notes = "Table 1: significant in DT and PT only; not consistent across all nine arms and not retained."
    ),
    AGE = list(
      description = "Baseline patient age.",
      units = "years",
      type = "continuous",
      notes = "Table 1: not significant in any of the nine arms; not retained."
    ),
    PRIOR_CHEMO = list(
      description = "Number of prior chemotherapy treatments.",
      units = "(count)",
      type = "continuous",
      notes = "Table 1: evaluated in second-line arms only (PB, ET, DT, PT); not significant in any arm and not retained."
    )
  )

  paper_specific_parameters <- c("mean_log_time_os_int_logdays")

  population <- list(
    species = "human",
    n_subjects = 907L,
    n_studies = 2L,
    age_range = "not reported in Wang 2009 (see Shepherd 2005 and Hanna 2004 for trial demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), second-line active treatment; included population with pre- and post-baseline tumor measurements and >= 8 weeks survival",
    dose_range = "Pooled across three second-line active-treatment arms: ET (trial 3, Shepherd 2005) and DT, PT (trial 4, Hanna 2004)",
    regions = "Multicenter registration trials submitted to the US FDA",
    biomarkers = "Overall survival (time to death, days); predictors ECOG (0/1/2/3), baseline tumor size (cm), and week-8 fractional tumor reduction PTR_wk8",
    notes = paste(
      "Table 4 pools second-line active and placebo arms (n = 907 included, n = 362 excluded with known ECOG); per-arm split between active and placebo is not tabulated separately in Wang 2009.",
      "Combine with modellib('Wang_2009_nsclc_os_excluded_2l') (28.5% excluded across second-line) for full-trial survival simulations.",
      "Additional Table 1 baseline factors screened and not retained: 6-month weight loss (<5% vs >=5%), prior surgery, stage (III vs IV), and best response to prior therapy (CR/PR/SD/PD).",
      "Table 5 observed vs simulated median OS (combined included + excluded): ET 203 vs 196 d, DT 237 vs 243 d, PT 249 vs 247 d.",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 3, row 'Included population / Second-line (treatment)' (p. 169); Eq. 1 (p. 168).
    # Fitted in SAS 9.1 as a parametric log-normal survival model (Methods, p. 173).
    mean_log_time_os_int_logdays <- 5.91
    label("Intercept alpha0 of log(time to death) at ECOG 0, baseline tumor size 8.5 cm, PTR_wk8 0; log scale (day)") # Table 3, Included Second-line (treatment): alpha0 = 5.91 (SE 0.071)
    cov_ecog1_mu_os <- -0.34
    label("Additive effect alpha1 of ECOG 1 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included Second-line (treatment): alpha1 ECOG1-ECOG0 = -0.34 (SE 0.079)
    cov_ecog2_mu_os <- -0.61
    label("Additive effect alpha1 of ECOG 2 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included Second-line (treatment): alpha1 ECOG2-ECOG0 = -0.61 (SE 0.098)
    cov_ecog3_mu_os <- -0.62
    label("Additive effect alpha1 of ECOG 3 vs ECOG 0 on log(time to death) (unitless)") # Table 3, Included Second-line (treatment): alpha1 ECOG3-ECOG0 = -0.62 (SE 0.19)
    cov_tsb_mu_os <- -0.029
    label("Slope alpha2 of baseline tumor size centered at 8.5 cm on log(time to death) (1/cm)") # Table 3, Included Second-line (treatment): alpha2 = -0.029 (SE 0.0048)
    cov_rcfb8_mu_os <- 0.42
    label("Slope alpha3 of week-8 fractional tumor reduction PTR_wk8 on log(time to death) (unitless)") # Table 3, Included Second-line (treatment): alpha3 = 0.42 (SE 0.075)
    sd_log_time <- 0.72
    label("Scale SD sigma_TD of log(time to death) for the log-normal AFT distribution (unitless)") # Table 3, Included Second-line (treatment): sigma_TD = 0.72 (SE 0.023); SD of log(T) per SAS LIFEREG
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
attr(Wang_2009_nsclc_os_2l, "message") <- paste(
  "Log-normal AFT overall-survival model for second-line active-treatment NSCLC, included population (Wang 2009 Table 3).",
  "Eq. 1: log(T in days) = 5.91 - 0.34*(WHO_PS == 1) - 0.61*(WHO_PS == 2) - 0.62*(WHO_PS == 3) - 0.029*(TUMSZ - 8.5) + 0.42*(-RCFB8_SLD) + eps, sigma_os = 0.72.",
  "Algebraic and deterministic (no ODE, no IIV, no residual error). Outputs: ptr_wk8, mu_os_logdays, median_os (days), sur, pdf_os, hazard, cumhazard.",
  "Companion excluded-population model: modellib('Wang_2009_nsclc_os_excluded_2l')."
)
Wang_2009_nsclc_os_2l
