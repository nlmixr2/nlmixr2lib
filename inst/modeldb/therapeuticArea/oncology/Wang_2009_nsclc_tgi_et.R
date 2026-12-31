Wang_2009_nsclc_tgi_et <- function() {
  description <- paste(
    "Dynamic tumor-size model with a two-subpopulation mixture on shrinkage",
    "rate for second-line locally advanced or metastatic non-small-cell lung",
    "cancer (NSCLC) patients treated with erlotinib (ET; registration trial 3,",
    "BR.21, Shepherd 2005), developed by Wang et al. (2009). Empirical mixed",
    "exponential-decay (shrinkage) and linear-growth (progression) model of",
    "RECIST sum of longest dimensions (cm) versus time (week):",
    "TS(t) = BASE * exp(-SR * t) + PR * t, encoded as two ODE states shrink",
    "and growth with TS = shrink + growth. Two distinct shrinkage-rate",
    "subpopulations are drawn per subject via rxode2 mix(): 20% fast",
    "(M_SR = 0.11 1/week, mixest = 1) and 80% slow (M_SR = 0.0045 1/week,",
    "mixest = 2). Log-normal inter-patient variability on BASE, SR, and PR;",
    "exponential residual error on TS. Exposes week-8 fractional tumor",
    "reduction ptr_wk8 and rcfb8_sld = -ptr_wk8 for downstream coupling with",
    "modellib('Wang_2009_nsclc_os_2l')."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 2, row ET and footnote a (p. 169); Results",
    "(p. 168); equations: Eqs. 3-5 (p. 173).",
    "Source clinical trial: Shepherd FA et al., N Engl J Med. 2005;353:123-132.",
    "Companion second-line treatment survival models:",
    "modellib('Wang_2009_nsclc_os_2l') and",
    "modellib('Wang_2009_nsclc_os_excluded_2l').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "week",
    dosing = "n/a (no drug-dosing input; erlotinib regimen effect is absorbed into treatment-specific shrinkage and progression rates)",
    concentration = "cm (tumor size, RECIST sum of longest dimensions of target lesions; not a drug concentration)"
  )

  covariateData <- list()

  compartmentData <- list(
    shrink = list(
      analyte = "tumor size, exponentially shrinking component (RECIST sum of longest dimensions)",
      units = "cm",
      specimen = "not applicable",
      verified = TRUE
    ),
    growth = list(
      analyte = "tumor size, linearly progressing component (RECIST sum of longest dimensions)",
      units = "cm",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 3398L,
    n_studies = 4L,
    age_range = "not reported in Wang 2009 (adults with stage IIIA/B or IV NSCLC; see Shepherd 2005 for BR.21 demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), second-line treatment",
    dose_range = "Erlotinib (ET) per registration trial 3 protocol (BR.21, Shepherd 2005); single regimen per arm, no dose covariate in model",
    regions = "Multicenter registration trial submitted to the US FDA (per-country breakdown not reported in Wang 2009)",
    biomarkers = "Longitudinal tumor size (sum of longest dimensions by RECIST, cm; 76-98% CT scan, 0.8-13% X-ray, 0.2-6.1% other)",
    notes = paste(
      "Wang 2009 pooled 3,398 patients across four NSCLC registration trials (nine treatment arms; 2,445 patients in the included survival population; 907 second-line included).",
      "Per-arm subject counts are not tabulated separately in Wang 2009; n_subjects = 3398 reflects the overall analysis database.",
      "Two-subpopulation mixture model on M_SR (Results p. 168, Table 2 footnote a): 20% fast shrinkage (M_SR = 0.11 1/week) and 80% slow shrinkage (M_SR = 0.0045 1/week). Supply a 'mixest' column (1 = fast, 2 = slow) in the event table to pin a subject to a subpopulation during simulation.",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 2, row ET and footnote a (p. 169); Eq. 3 and Eq. 4 (p. 173).
    lrbase <- log(8.4)
    label("Population median baseline tumor size M_BASE (cm)") # Table 2, row ET: M_BASE = 8.4 cm (SE 0.32)
    lkse_fast <- log(0.11)
    label("Fast-subpopulation median exponential tumor shrinkage rate constant M_SR (1/week)") # Table 2, row ET: M_SR fast = 0.11 1/week (SE 0.05)
    lkse_slow <- log(0.0045)
    label("Slow-subpopulation median exponential tumor shrinkage rate constant M_SR (1/week)") # Table 2, row ET: M_SR slow = 0.0045 1/week (SE 0.001)
    p_cohort1 <- 0.20
    label("Mixing proportion of the fast tumor-shrinkage subpopulation (fraction)") # Table 2 footnote a & Results p. 168: 20% fast group in ET (SE not tabulated)
    lkgrow_linear <- log(0.058)
    label("Population median linear tumor progression rate M_PR (cm/week)") # Table 2, row ET: M_PR = 0.058 cm/week (SE 0.02)

    # Log-normal inter-patient variability (Eq. 4): omega^2 = log(CV^2 + 1).
    etalrbase ~ log(0.67^2 + 1) # Table 2, row ET: omega_BASE = 67% (SE 0.09) -> omega^2 = log(0.67^2 + 1) = 0.3708
    etalkse ~ log(2.80^2 + 1)   # Table 2, row ET: omega_SR = 280% (SE 0.53) -> omega^2 = log(2.80^2 + 1) = 2.1793
    etalkgrow_linear ~ log(0.80^2 + 1)   # Table 2, row ET: omega_PR = 80% (SE 0.34) -> omega^2 = log(0.80^2 + 1) = 0.4947

    # Exponential residual error (Eq. 5): TSO_i(t) = TS_i(t) * exp(eps_i), eps_i ~ N(0, sigma_TS^2).
    expSd <- sqrt(log(0.15^2 + 1))
    label("Exponential residual error log-scale SD sigma_TS (unitless)") # Table 2, row ET: sigma_TS = 15% (SE 0.02) -> sqrt(log(0.15^2 + 1)) = 0.1492
  })

  model({
    # Individual tumor-size parameters (Eq. 4) with 2-component mixture on shrinkage rate.
    # Cohort 1 (mixest = 1, p = 0.20) is the fast-shrinkage subpopulation;
    # Cohort 2 (mixest = 2, p = 0.80) is the slow-shrinkage subpopulation.
    rbase <- exp(lrbase + etalrbase)
    kse <- mix(
      exp(lkse_fast + etalkse), p_cohort1,
      exp(lkse_slow + etalkse)
    )
    kgrow_linear <- exp(lkgrow_linear + etalkgrow_linear)

    # Eq. 3: TS_i(t) = BASE_i * exp(-SR_i * t) + PR_i * t, expressed as two ODE states
    d/dt(shrink) <- -kse * shrink
    d/dt(growth) <- kgrow_linear
    shrink(0) <- rbase
    growth(0) <- 0

    TS <- shrink + growth

    # Derived week-8 tumor response metrics for coupling to Wang_2009_nsclc_os_2l
    ts_wk8 <- rbase * exp(-kse * 8) + kgrow_linear * 8
    ptr_wk8 <- (rbase - ts_wk8) / rbase
    rcfb8_sld <- -ptr_wk8

    # Eq. 5: exponential residual variability
    TS ~ lnorm(expSd)
  })
}
attr(Wang_2009_nsclc_tgi_et, "message") <- paste(
  "Dynamic tumor-size mixture model for second-line NSCLC treated with erlotinib (ET; Wang 2009 Table 2).",
  "Eq. 3: TS(t) = BASE * exp(-SR * t) + PR * t (cm vs week) with rxode2 mix() on SR (20% fast 0.11 1/week, mixest = 1; 80% slow 0.0045 1/week, mixest = 2).",
  "Outputs: TS (observable, cm), ts_wk8, ptr_wk8, rcfb8_sld. Couple with modellib('Wang_2009_nsclc_os_2l') for second-line survival prediction."
)
Wang_2009_nsclc_tgi_et
