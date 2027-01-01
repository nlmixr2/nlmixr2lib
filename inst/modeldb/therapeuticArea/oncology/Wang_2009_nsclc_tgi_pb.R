Wang_2009_nsclc_tgi_pb <- function() {
  description <- paste(
    "Dynamic tumor-size model with a two-subpopulation mixture on shrinkage",
    "rate for second-line locally advanced or metastatic non-small-cell lung",
    "cancer (NSCLC) patients receiving placebo (PB; registration trial 3,",
    "BR.21 erlotinib trial, Shepherd 2005), developed by Wang et al. (2009).",
    "Empirical mixed exponential-decay (shrinkage) and linear-growth",
    "(progression) model of RECIST sum of longest dimensions (cm) versus time",
    "(week): TS(t) = BASE * exp(-SR * t) + PR * t, encoded as two ODE states",
    "shrink and growth with TS = shrink + growth. Two distinct shrinkage-rate",
    "subpopulations are drawn per subject via rxode2 mix(): 12% fast",
    "(M_SR = 0.13 1/week, mixest = 1) and 88% slow (M_SR = 0.0047 1/week,",
    "mixest = 2). Log-normal inter-patient variability on BASE, SR, and PR;",
    "exponential residual error on TS. Exposes week-8 fractional tumor",
    "reduction ptr_wk8 and rcfb8_sld = -ptr_wk8 for downstream coupling with",
    "modellib('Wang_2009_nsclc_os_2l_placebo')."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 2, row PB and footnote a (p. 169); Results",
    "(p. 168); equations: Eqs. 3-5 (p. 173).",
    "Source clinical trial: Shepherd FA et al., N Engl J Med. 2005;353:123-132.",
    "Companion second-line placebo survival models:",
    "modellib('Wang_2009_nsclc_os_2l_placebo') and",
    "modellib('Wang_2009_nsclc_os_excluded_2l_placebo').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "week",
    dosing = "n/a (no drug-dosing input; placebo / best supportive care arm)",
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
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), second-line placebo (best supportive care)",
    dose_range = "Placebo (PB) per registration trial 3 protocol (BR.21, Shepherd 2005); no dose covariate in model",
    regions = "Multicenter registration trial submitted to the US FDA (per-country breakdown not reported in Wang 2009)",
    biomarkers = "Longitudinal tumor size (sum of longest dimensions by RECIST, cm; 76-98% CT scan, 0.8-13% X-ray, 0.2-6.1% other)",
    notes = paste(
      "Wang 2009 pooled 3,398 patients across four NSCLC registration trials (nine treatment arms; 2,445 patients in the included survival population; 907 second-line included).",
      "Per-arm subject counts are not tabulated separately in Wang 2009; n_subjects = 3398 reflects the overall analysis database.",
      "Two-subpopulation mixture model on M_SR (Results p. 168, Table 2 footnote a): 12% fast shrinkage (M_SR = 0.13 1/week) and 88% slow shrinkage (M_SR = 0.0047 1/week). Supply a 'mixest' column (1 = fast, 2 = slow) in the event table to pin a subject to a subpopulation during simulation.",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 2, row PB and footnote a (p. 169); Eq. 3 and Eq. 4 (p. 173).
    lrbase <- log(8.6)
    label("Population median baseline tumor size M_BASE (cm)") # Table 2, row PB: M_BASE = 8.6 cm (SE 0.44)
    lkse_fast <- log(0.13)
    label("Fast-subpopulation median exponential tumor shrinkage rate constant M_SR (1/week)") # Table 2, row PB: M_SR fast = 0.13 1/week (SE 0.004)
    lkse_slow <- log(0.0047)
    label("Slow-subpopulation median exponential tumor shrinkage rate constant M_SR (1/week)") # Table 2, row PB: M_SR slow = 0.0047 1/week (SE 0.001)
    p_cohort1 <- 0.12
    label("Mixing proportion of the fast tumor-shrinkage subpopulation (fraction)") # Table 2 footnote a & Results p. 168: 12% fast group in PB (SE not tabulated)
    lkgrow_linear <- log(0.20)
    label("Population median linear tumor progression rate M_PR (cm/week)") # Table 2, row PB: M_PR = 0.20 cm/week (SE 0.02)

    # Log-normal inter-patient variability (Eq. 4): omega^2 = log(CV^2 + 1).
    etalrbase ~ log(0.66^2 + 1) # Table 2, row PB: omega_BASE = 66% (SE 0.08) -> omega^2 = log(0.66^2 + 1) = 0.3616
    etalkse ~ log(4.30^2 + 1)   # Table 2, row PB: omega_SR = 430% (SE 1.63) -> omega^2 = log(4.30^2 + 1) = 2.9699
    etalkgrow_linear ~ log(0.60^2 + 1)   # Table 2, row PB: omega_PR = 60% (SE 0.56) -> omega^2 = log(0.60^2 + 1) = 0.3075

    # Exponential residual error (Eq. 5): TSO_i(t) = TS_i(t) * exp(eps_i), eps_i ~ N(0, sigma_TS^2).
    expSd <- sqrt(log(0.09^2 + 1))
    label("Exponential residual error log-scale SD sigma_TS (unitless)") # Table 2, row PB: sigma_TS = 9% (SE 0.02) -> sqrt(log(0.09^2 + 1)) = 0.0898
  })

  model({
    # Individual tumor-size parameters (Eq. 4) with 2-component mixture on shrinkage rate.
    # Cohort 1 (mixest = 1, p = 0.12) is the fast-shrinkage subpopulation;
    # Cohort 2 (mixest = 2, p = 0.88) is the slow-shrinkage subpopulation.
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

    # Derived week-8 tumor response metrics for coupling to Wang_2009_nsclc_os_2l_placebo
    ts_wk8 <- rbase * exp(-kse * 8) + kgrow_linear * 8
    ptr_wk8 <- (rbase - ts_wk8) / rbase
    rcfb8_sld <- -ptr_wk8

    # Eq. 5: exponential residual variability
    TS ~ lnorm(expSd)
  })
}
attr(Wang_2009_nsclc_tgi_pb, "message") <- paste(
  "Dynamic tumor-size mixture model for second-line NSCLC receiving placebo (PB; Wang 2009 Table 2).",
  "Eq. 3: TS(t) = BASE * exp(-SR * t) + PR * t (cm vs week) with rxode2 mix() on SR (12% fast 0.13 1/week, mixest = 1; 88% slow 0.0047 1/week, mixest = 2).",
  "Outputs: TS (observable, cm), ts_wk8, ptr_wk8, rcfb8_sld. Couple with modellib('Wang_2009_nsclc_os_2l_placebo') for second-line placebo survival prediction."
)
Wang_2009_nsclc_tgi_pb
