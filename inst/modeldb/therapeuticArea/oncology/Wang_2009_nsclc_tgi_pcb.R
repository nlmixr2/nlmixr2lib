Wang_2009_nsclc_tgi_pcb <- function() {
  description <- paste(
    "Dynamic tumor-size model for first-line locally advanced or metastatic",
    "non-small-cell lung cancer (NSCLC) patients treated with paclitaxel,",
    "carboplatin, and bevacizumab (PCB; registration trial 1, Sandler 2006),",
    "developed by Wang et al. (2009) across four FDA registration trials.",
    "Empirical mixed exponential-decay (shrinkage) and linear-growth",
    "(progression) model of RECIST sum of longest dimensions (cm) versus time",
    "(week): TS(t) = BASE * exp(-SR * t) + PR * t, encoded as two ODE states",
    "shrink and growth with TS = shrink + growth. Log-normal inter-patient",
    "variability on BASE, SR, and PR; exponential residual error on TS.",
    "No drug dose or exposure enters the equations. Exposes week-8 fractional",
    "tumor reduction ptr_wk8 and its canonical sign-flipped counterpart",
    "rcfb8_sld = -ptr_wk8 for downstream coupling with the companion overall",
    "survival model modellib('Wang_2009_nsclc_os_1l')."
  )
  reference <- paste(
    "Wang Y, Sung C, Dartois C, Ramchandani R, Booth BP, Rock E, Gobburu J.",
    "Elucidation of Relationship Between Tumor Size and Survival in",
    "Non-Small-Cell Lung Cancer Patients Can Aid Early Decision Making in",
    "Clinical Drug Development.",
    "Clin Pharmacol Ther. 2009;86(2):167-174.",
    "doi:10.1038/clpt.2009.64.",
    "Parameter estimates: Table 2, row PCB; equations: Eqs. 3-5 (p. 173).",
    "Source clinical trial: Sandler AB et al., N Engl J Med. 2006;355:2542-2550.",
    "Companion first-line survival models: modellib('Wang_2009_nsclc_os_1l')",
    "and modellib('Wang_2009_nsclc_os_excluded_1l').",
    sep = " "
  )
  vignette <- "Wang_2009_nsclc_tumorsize_survival"

  units <- list(
    time = "week",
    dosing = "n/a (no drug-dosing input; regimen effect is absorbed into treatment-specific shrinkage and progression rates)",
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
    age_range = "not reported in Wang 2009 (adults with stage IIIA/B or IV NSCLC; see Sandler 2006 for trial 1 demographics)",
    weight_range = "not reported in Wang 2009",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in Wang 2009",
    disease_state = "Locally advanced or metastatic non-small-cell lung cancer (NSCLC, stage IIIA/B or IV), first-line treatment",
    dose_range = "Paclitaxel, carboplatin, and bevacizumab (PCB) per registration trial 1 protocol (Sandler 2006); single regimen per arm, no dose covariate in model",
    regions = "Multicenter registration trial submitted to the US FDA (per-country breakdown not reported in Wang 2009)",
    biomarkers = "Longitudinal tumor size (sum of longest dimensions by RECIST, cm; 76-98% CT scan, 0.8-13% X-ray, 0.2-6.1% other)",
    notes = paste(
      "Wang 2009 pooled 3,398 patients across four NSCLC registration trials (nine treatment arms; 2,445 patients in the included survival population with pre- and post-baseline tumor measurements and >= 8 weeks survival; 1,538 first-line included).",
      "Per-arm subject counts are not tabulated separately in Wang 2009; n_subjects = 3398 reflects the overall analysis database.",
      "Each of the nine treatment arms was modeled separately in NONMEM V using Eqs. 3-5.",
      "Published first-line median week-8 percentage tumor reduction (PTR_wk8) ranged from 15% to 29% across first-line treatments (Discussion, p. 171).",
      sep = "\n"
    )
  )

  ini({
    # Wang 2009 Table 2, row PCB (p. 169); Eq. 3 and Eq. 4 (p. 173).
    lrbase <- log(9.1)
    label("Population median baseline tumor size M_BASE (cm)") # Table 2, row PCB: M_BASE = 9.1 cm (SE 0.33)
    lkse <- log(0.06)
    label("Population median exponential tumor shrinkage rate constant M_SR (1/week)") # Table 2, row PCB: M_SR = 0.06 1/week (SE 0.004)
    lkgrow_linear <- log(0.13)
    label("Population median linear tumor progression rate M_PR (cm/week)") # Table 2, row PCB: M_PR = 0.13 cm/week (SE 0.02)

    # Log-normal inter-patient variability (Eq. 4): omega^2 = log(CV^2 + 1).
    etalrbase ~ log(0.59^2 + 1) # Table 2, row PCB: omega_BASE = 59% (SE 0.04) -> omega^2 = log(0.59^2 + 1) = 0.2987
    etalkse ~ log(0.73^2 + 1)   # Table 2, row PCB: omega_SR = 73% (SE 0.11) -> omega^2 = log(0.73^2 + 1) = 0.4272
    etalkgrow_linear ~ log(1.10^2 + 1)   # Table 2, row PCB: omega_PR = 110% (SE 0.39) -> omega^2 = log(1.10^2 + 1) = 0.7930

    # Exponential residual error (Eq. 5): TSO_i(t) = TS_i(t) * exp(eps_i), eps_i ~ N(0, sigma_TS^2).
    expSd <- sqrt(log(0.15^2 + 1))
    label("Exponential residual error log-scale SD sigma_TS (unitless)") # Table 2, row PCB: sigma_TS = 15% (SE 0.01) -> sqrt(log(0.15^2 + 1)) = 0.1492
  })

  model({
    # Individual tumor-size parameters (Eq. 4)
    rbase <- exp(lrbase + etalrbase)
    kse <- exp(lkse + etalkse)
    kgrow_linear <- exp(lkgrow_linear + etalkgrow_linear)

    # Eq. 3: TS_i(t) = BASE_i * exp(-SR_i * t) + PR_i * t, expressed as two ODE states
    d/dt(shrink) <- -kse * shrink
    d/dt(growth) <- kgrow_linear
    shrink(0) <- rbase
    growth(0) <- 0

    TS <- shrink + growth

    # Derived week-8 tumor response metrics for coupling to Wang_2009_nsclc_os_1l:
    # PTR_wk8 = (BASE - TS(8)) / BASE (positive = shrinkage); RCFB8_SLD = -PTR_wk8.
    ts_wk8 <- rbase * exp(-kse * 8) + kgrow_linear * 8
    ptr_wk8 <- (rbase - ts_wk8) / rbase
    rcfb8_sld <- -ptr_wk8

    # Eq. 5: exponential residual variability
    TS ~ lnorm(expSd)
  })
}
attr(Wang_2009_nsclc_tgi_pcb, "message") <- paste(
  "Dynamic tumor-size model for first-line NSCLC treated with paclitaxel + carboplatin + bevacizumab (PCB; Wang 2009 Table 2).",
  "Eq. 3: TS(t) = BASE * exp(-SR * t) + PR * t (cm vs week), encoded as shrink + growth ODE states with log-normal IIV and exponential residual error.",
  "Outputs: TS (observable, cm), ts_wk8, ptr_wk8, rcfb8_sld. Couple with modellib('Wang_2009_nsclc_os_1l') for first-line survival prediction."
)
Wang_2009_nsclc_tgi_pcb
