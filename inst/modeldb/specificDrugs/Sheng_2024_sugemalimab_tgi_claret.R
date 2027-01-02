Sheng_2024_sugemalimab_tgi_claret <- function() {
  description <- paste(
    "Simplified Claret-type tumor-growth-inhibition (TGI) model (constant",
    "exposure, Claret et al. 2013) re-estimated on the phase III GEMSTONE-302",
    "trial of first-line sugemalimab or placebo plus platinum-based",
    "chemotherapy in metastatic non-small cell lung cancer (Sheng 2024,",
    "n = 460). Closed-form tumor size (sum of the longest diameters of target",
    "lesions, mm) TS(t) = TS0 * exp(p * t - kkill * (1 - exp(-res * t)) / res)",
    "with t in weeks from the first dose: exponential growth at rate p (KL),",
    "a tumor-inhibition rate kkill (KDE) that decays with the",
    "resistance-appearance rate res (lambda). The growth, inhibition and",
    "resistance rates are estimated separately in each arm (selected by",
    "PLACEBO); baseline size, log-normal IIV and the additive residual error",
    "are shared. The model also returns the individual time to tumor growth",
    "ttg = (log(kkill) - log(p)) / res (Equation 6, weeks), the TGI metric",
    "that drives modellib('Sheng_2024_sugemalimab_os'). The printed Table 2",
    "KL values (0.587 and 0.995 /week) are read as 100-fold too large and",
    "are encoded as 0.00587 and 0.00995 /week; see the vignette errata.",
    "Companion TGI models modellib('Sheng_2024_sugemalimab_tgi_wang') and",
    "modellib('Sheng_2024_sugemalimab_tgi_stein').",
    sep = " "
  )
  reference <- paste(
    "Sheng Y, Teng S-W, Wang J, Wang H, Tse AN.",
    "Tumor growth inhibition-overall survival modeling in non-small cell lung",
    "cancer: A case study from GEMSTONE-302.",
    "CPT Pharmacometrics Syst Pharmacol. 2024;13:437-448.",
    "doi:10.1002/psp4.13094.",
    "Structural form from Equation 3 and time to tumor growth from Equation 6; estimates from Table 2 (Claret's model), with the KL rows rescaled by 1/100.",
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
      notes = "Time-fixed per patient. Selects the arm-specific typical growth, inhibition and resistance rates of Table 2 (Suge vs PBO columns). For the 44 placebo patients who crossed over to sugemalimab after progression, Sheng 2024 omitted the tumor records after the first sugemalimab dose, so the placebo-arm rates describe placebo plus chemotherapy only.",
      source_name = "Suge / PBO"
    )
  )

  paper_specific_parameters <- c(
    "lres_drug",
    "lres_placebo"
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
    # Sheng 2024 Table 2, Claret's model columns. NONMEM 7.4, FOCE-I. Every
    # structural rate is estimated per arm (Suge = sugemalimab + chemotherapy,
    # PBO = placebo + chemotherapy); TS0, IIV and residual error are shared.
    lrbase <- log(67.4); label("Typical baseline tumor size TS0 (mm)") # Table 2 Claret: TS0 (mm) = 67.4, RSE 2.70%

    # KL is printed as 0.587 (Suge) and 0.995 (PBO) per week. Read as printed,
    # KL exceeds KDE in both arms, so Equation 6 gives a NEGATIVE typical time
    # to tumor growth and the typical tumor never shrinks, contradicting the
    # tumor responses in Figure 2 and giving a predicted median OS of about
    # 5 months against the observed 16.8 / 26.9 months (Table 4). Divided by
    # 100, the typical TTG is 27.6 (Suge) and 16.1 (PBO) weeks and the
    # study-specific OS model returns 26.6 and 18.5 months. The printed values
    # are taken as KL x 10^2; the estimates were not fixed (RSE 19.1% and
    # 23.3%).
    lkgrow_drug <- log(0.587 / 100); label("Typical tumor-growth rate KL, sugemalimab arm (1/week)") # Table 2 Claret: KL (Suge) (1/week) printed 0.587, RSE 19.10%; encoded as 0.587/100 = 0.00587 (scale erratum, see vignette)
    lkgrow_placebo <- log(0.995 / 100); label("Typical tumor-growth rate KL, placebo arm (1/week)") # Table 2 Claret: KL (PBO) (1/week) printed 0.995, RSE 23.30%; encoded as 0.995/100 = 0.00995 (scale erratum, see vignette)

    lkkill_drug <- log(0.0691); label("Typical exposure-adjusted tumor-inhibition rate KDE, sugemalimab arm (1/week)") # Table 2 Claret: KDE (Suge) (1/week) = 0.0691, RSE 6.80%
    lkkill_placebo <- log(0.0697); label("Typical exposure-adjusted tumor-inhibition rate KDE, placebo arm (1/week)") # Table 2 Claret: KDE (PBO) (1/week) = 0.0697, RSE 9.50%

    lres_drug <- log(0.0894); label("Typical resistance-appearance rate lambda, sugemalimab arm (1/week)") # Table 2 Claret: LAMDA (Suge) (1/week) = 0.0894, RSE 11.90%
    lres_placebo <- log(0.121); label("Typical resistance-appearance rate lambda, placebo arm (1/week)") # Table 2 Claret: LAMDA (PBO) (1/week) = 0.121, RSE 18.30%

    # IIV: log-normal (Equation 4), Table 2 reports the variances omega^2
    # directly; no covariance is reported, so the matrix is diagonal.
    etalrbase ~ 0.312 # Table 2 Claret: omega^2 (TS0) = 0.312, RSE 6.80%, shrinkage 3.80%
    etalp ~ 1.93 # Table 2 Claret: omega^2 (KL) = 1.93, RSE 16.20%, shrinkage 19.10%
    etalkkill ~ 0.61 # Table 2 Claret: omega^2 (KDE) = 0.61, RSE 15.30%, shrinkage 20.20%
    etalres ~ 0.471 # Table 2 Claret: omega^2 (LAMDA) = 0.471, RSE 14.50%, shrinkage 38.90%

    # Additive residual error (Equation 5). Table 2 reports the variance
    # sigma^2 = 27.2 (printed unit 'mm', i.e. mm^2 for a variance), so the SD
    # is sqrt(27.2) = 5.22 mm.
    addSd <- sqrt(27.2); label("Additive residual SD of tumor size (mm)") # Table 2 Claret: sigma^2 = 27.2, RSE 13.30%
  })
  model({
    # Arm-specific typical values (PLACEBO = 1 selects the placebo column).
    lp <- lkgrow_drug * (1 - PLACEBO) + lkgrow_placebo * PLACEBO
    lkkill <- lkkill_drug * (1 - PLACEBO) + lkkill_placebo * PLACEBO
    lres <- lres_drug * (1 - PLACEBO) + lres_placebo * PLACEBO

    # Individual parameters, Equation 4: P_i = P * exp(eta_i).
    rbase <- exp(lrbase + etalrbase)
    p <- exp(lp + etalp)
    kkill <- exp(lkkill + etalkkill)
    res <- exp(lres + etalres)

    # Equation 3: TS_i(t) = TS_i(0) * exp(KL_i * t - KDE_i * (1 - exp(-lambda_i * t)) / lambda_i),
    # t in weeks.
    tumor_size <- rbase * exp(p * t - kkill * (1 - exp(-res * t)) / res)

    # Equation 6: time to tumor growth, the time of the tumor-size nadir
    # (dTS/dt = 0 where KL = KDE * exp(-lambda * t)), in weeks. When
    # KDE <= KL the tumor grows from the first dose, Equation 6 is zero or
    # negative and the nadir is at t = 0, so ttg is floored at 0 (the TTG_SLD
    # definition); ttg_eq6 keeps the unfloored Equation 6 value.
    ttg_eq6 <- (log(kkill) - log(p)) / res
    ttg <- ifelse(ttg_eq6 > 0, ttg_eq6, 0)

    tumor_size ~ add(addSd)
  })
}
