Sheng_2024_sugemalimab_tgi_wang <- function() {
  description <- paste(
    "Empirical tumor-growth-inhibition (TGI) model of Wang et al. (2009)",
    "re-estimated on the phase III GEMSTONE-302 trial of first-line",
    "sugemalimab or placebo plus platinum-based chemotherapy in metastatic",
    "non-small cell lung cancer (Sheng 2024, n = 460). Closed-form tumor size",
    "(sum of the longest diameters of target lesions, mm)",
    "TS(t) = TS0 * exp(-kse * t) + slope_grow * t with t in weeks from the",
    "first dose: exponential shrinkage of the baseline tumor plus linear",
    "(zero-order) progression. The shrinkage and progression rates are",
    "estimated separately in each arm (selected by PLACEBO); baseline size,",
    "log-normal IIV and the additive residual error are shared. One of three",
    "TGI models fitted in the paper; companion models",
    "modellib('Sheng_2024_sugemalimab_tgi_stein'),",
    "modellib('Sheng_2024_sugemalimab_tgi_claret') and the overall-survival",
    "model modellib('Sheng_2024_sugemalimab_os').",
    sep = " "
  )
  reference <- paste(
    "Sheng Y, Teng S-W, Wang J, Wang H, Tse AN.",
    "Tumor growth inhibition-overall survival modeling in non-small cell lung",
    "cancer: A case study from GEMSTONE-302.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13:437-448.",
    "doi:10.1002/psp4.13094.",
    "Structural form from Equation 1; estimates from Table 2 (Wang's model).",
    sep = " "
  )
  vignette <- "Sheng_2024_sugemalimab_tgi_os"
  units <- list(
    time = "week",
    dosing = "n/a (no dose events; treatment enters through the arm indicator PLACEBO)",
    concentration = "mm (tumor size, the sum of the longest diameters of target lesions)"
  )

  covariateData <- list(
    PLACEBO = list(
      description = "Randomized arm: 1 = placebo plus platinum-based chemotherapy, 0 = sugemalimab plus platinum-based chemotherapy.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (sugemalimab plus chemotherapy)",
      notes = "Time-fixed per patient. Selects the arm-specific typical shrinkage and progression rates of Table 2 (Suge vs PBO columns). For the 44 placebo patients who crossed over to sugemalimab after progression, Sheng 2024 omitted the tumor records after the first sugemalimab dose, so the placebo-arm rates describe placebo plus chemotherapy only.",
      source_name = "Suge / PBO"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 460L,
    n_studies = 1L,
    n_observations = 2922L,
    age_range = "median 63 years (range 29-75)",
    weight_range = "median 62 kg (range 41-96)",
    sex_female_pct = 20,
    race_ethnicity = "Asian (all patients)",
    disease_state = "Metastatic (stage IV) squamous or non-squamous non-small cell lung cancer, first line.",
    dose_range = "Sugemalimab (n = 308) or placebo (n = 152) in combination with platinum-based chemotherapy; doses are not restated in Sheng 2024.",
    regions = "China (GEMSTONE-302, phase III).",
    sampling_window = "CT or MRI tumor assessment at baseline, weeks 6 and 12, then every 9 weeks for the first year and every 12 weeks thereafter until progression, loss to follow-up, death or study end.",
    assay = "Sum of the longest diameters of target lesions per RECIST 1.1 (mm).",
    notes = "460 of 479 randomized patients (96 percent) had at least one post-baseline tumor assessment and were analysed (Sheng 2024 Results; Table 1). 2922 tumor-size records. ECOG 1 in 83 percent, non-squamous histology 60 percent, liver metastasis 12 percent, PD-L1 >= 1 percent on tumor cells 61 percent; data cut-off 22 November 2021."
  )

  ini({
    # Sheng 2024 Table 2, Wang's model columns. NONMEM 7.4, FOCE-I. Every
    # structural rate is estimated per arm (Suge = sugemalimab + chemotherapy,
    # PBO = placebo + chemotherapy); TS0, IIV and residual error are shared.
    lrbase <- log(65.8); label("Typical baseline tumor size TS0 (mm)") # Table 2 Wang: TS0 (mm) = 65.8, RSE 2.70%

    lkse_drug <- log(0.0477); label("Typical exponential tumor-shrinkage rate SR, sugemalimab arm (1/week)") # Table 2 Wang: SR (Suge) (1/week) = 0.0477, RSE 6.50%
    lkse_placebo <- log(0.0545); label("Typical exponential tumor-shrinkage rate SR, placebo arm (1/week)") # Table 2 Wang: SR (PBO) (1/week) = 0.0545, RSE 10.40%

    lslope_grow_drug <- log(0.687); label("Typical linear tumor-progression rate PR, sugemalimab arm (mm/week)") # Table 2 Wang: PR (Suge) (mm/week) = 0.687, RSE 8.30%; Discussion restates 0.687 mm/week
    lslope_grow_placebo <- log(1.14); label("Typical linear tumor-progression rate PR, placebo arm (mm/week)") # Table 2 Wang: PR (PBO) (mm/week) = 1.14, RSE 12%; Discussion restates 1.14 mm/week

    # IIV: log-normal (Equation 4), Table 2 reports the variances omega^2
    # directly; no covariance is reported, so the matrix is diagonal.
    etalrbase ~ 0.306 # Table 2 Wang: omega^2 (TS0) = 0.306, RSE 6.80%, shrinkage 4.50%
    etalkse ~ 0.486 # Table 2 Wang: omega^2 (SR) = 0.486, RSE 10.80%, shrinkage 19.40%
    etalslope_grow ~ 1.03 # Table 2 Wang: omega^2 (PR) = 1.03, RSE 9.30%, shrinkage 5.60%

    # Additive residual error (Equation 5). Table 2 reports the variance
    # sigma^2 = 45.5 (printed unit 'mm', i.e. mm^2 for a variance), so the SD
    # is sqrt(45.5) = 6.75 mm.
    addSd <- sqrt(45.5); label("Additive residual SD of tumor size (mm)") # Table 2 Wang: sigma^2 = 45.5, RSE 9.90%
  })
  model({
    # Arm-specific typical values (PLACEBO = 1 selects the placebo column).
    lkse <- lkse_drug * (1 - PLACEBO) + lkse_placebo * PLACEBO
    lslope_grow <- lslope_grow_drug * (1 - PLACEBO) + lslope_grow_placebo * PLACEBO

    # Individual parameters, Equation 4: P_i = P * exp(eta_i).
    rbase <- exp(lrbase + etalrbase)
    kse <- exp(lkse + etalkse)
    slope_grow <- exp(lslope_grow + etalslope_grow)

    # Equation 1: TS_i(t) = TS_i(0) * exp(-SR_i * t) + PR_i * t, t in weeks.
    tumor_size <- rbase * exp(-kse * t) + slope_grow * t

    tumor_size ~ add(addSd)
  })
}
