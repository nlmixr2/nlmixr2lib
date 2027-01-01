Kassir_2023_alectinib_crizotinib_tgi <- function() {
  description <- paste(
    "Bi-exponential tumor growth inhibition (TGI) model (Stein 2011 / Claret 2018",
    "form) fitted to longitudinal target-lesion tumor size (RECIST 1.1 sum of",
    "longest diameters, mm) from the phase 3 ALEX study of first-line alectinib",
    "600 mg twice daily versus crizotinib 250 mg twice daily in treatment-naive",
    "advanced ALK-positive non-small cell lung cancer (Kassir 2023, n = 286",
    "TGI-evaluable patients, 4003 tumor assessments). For t >= 0,",
    "TS(t) = TS0 * (exp(-KS * t) + exp(KG * t) - 1); for pre-treatment t < 0,",
    "TS(t) = TS0 * exp(KG * t), with time in weeks. Both typical values and",
    "log-normal inter-individual variances of KG and KS are estimated separately",
    "for alectinib and crizotinib (selected by TRT_ALECTINIB), with a shared",
    "baseline tumor size TS0 (with log-normal IIV) and shared additive residual",
    "error. Individual post hoc KG values feed the companion overall-survival",
    "model modellib('Kassir_2023_atezolizumab_os').",
    sep = " "
  )
  reference <- paste(
    "Kassir N, Chan P, Dang S, Bruno R.",
    "External validation of a tumor growth inhibition-overall survival model in",
    "non-small-cell lung cancer based on atezolizumab studies using alectinib data.",
    "Cancer Chemother Pharmacol. 2023;92(3):205-210.",
    "doi:10.1007/s00280-023-04558-z. PMID: 37410154. PMCID: PMC10363035.",
    "Structural equation from Materials and methods; final parameter estimates",
    "from Table 1; baseline summaries from Supplementary Table S1.",
    sep = " "
  )
  vignette <- "Kassir_2023_alectinib_atezolizumab_tgi_os"

  units <- list(
    time = "week",
    dosing = "n/a (no dosing events; treatment arm enters via TRT_ALECTINIB)",
    concentration = "mm (tumor size, RECIST 1.1 sum of longest diameters of target lesions)"
  )

  covariateData <- list(
    TRT_ALECTINIB = list(
      description = "Binary randomized treatment-arm indicator: 1 = alectinib 600 mg twice daily, 0 = crizotinib 250 mg twice daily.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (crizotinib 250 mg twice daily)",
      notes = paste(
        "Time-fixed per patient. Selects the arm-specific typical values AND",
        "arm-specific inter-individual variability variances for KG and KS from",
        "Kassir 2023 Table 1 (KGalectinib, KSalectinib vs KGcrizotinib,",
        "KScrizotinib). Baseline tumor size TS0 and additive residual error are",
        "shared across arms."
      ),
      source_name = "alectinib / crizotinib"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 286L,
    n_studies = 1L,
    n_observations = 4003L,
    age_range = ">= 18 years (inclusion criterion; age summary not tabulated in Kassir 2023)",
    sex_female_pct = 56.6,
    race_ethnicity = c(Asian = 46.5, NonAsian = 53.5),
    disease_state = "Previously untreated stage III/IV ALK-positive non-small cell lung cancer (ALEX phase 3 trial)",
    dose_range = "Alectinib 600 mg orally twice daily vs crizotinib 250 mg orally twice daily (1:1 randomization; no exposure term in TGI model)",
    regions = "Global multicenter (ALEX study, Peters et al. 2017 / Mok et al. 2020)",
    sampling_window = "Baseline and every 8 weeks until disease progression or death; median follow-up 79.6 weeks (range 0.14-271.3 weeks), clinical cut-off 29 November 2019",
    assay = "Sum of longest diameters (SLD, mm) of target lesions per RECIST 1.1 (CT, MRI, or caliper/photography)",
    notes = paste(
      "286 of 303 randomized ITT patients (94 percent; 152 alectinib, 151",
      "crizotinib in ITT) were TGI-evaluable (at least baseline and one",
      "post-baseline SLD measurement), contributing 4003 tumor assessments",
      "(Kassir 2023 Results). Baseline prognostic factors (Supplementary",
      "Table S1, N = 286): female 162 (56.6 percent), Asian 133 (46.5 percent),",
      "ECOG PS 0 in 95 (33.2 percent) / 1 in 175 (61.2 percent) / missing in 16",
      "(5.6 percent), liver metastasis 69 (24.1 percent), albumin mean 39.3 g/L",
      "(SD 5.05, median 40.0, range 22.0-53.5), NLR mean 4.39 (SD 3.22, median",
      "3.47, range 0.714-29.3), baseline SLD mean 74.8 mm (SD 43.6, median 68.0,",
      "range 10.1-206), metastatic sites 1/2/3/4/5+ in 10.1/31.1/33.2/16.4/9.1",
      "percent, and post hoc KG mean 0.00627 1/week (SD 0.00876, median 0.00352,",
      "range 0.0000509-0.0631). Fitted in NONMEM 7.4."
    )
  )

  ini({
    # Kassir 2023 Table 1 ('Parameter estimates from tumor growth inhibition
    # model'), fitted to ALEX SLD data in NONMEM 7.4. Structural parameters KG
    # and KS and their log-normal IIV variances are arm-specific; TS0 and the
    # additive residual variance are shared across arms.
    lrbase <- log(57.0); label("Typical baseline tumor size TS0 at treatment start (mm)") # Table 1: TS0 (mm) = 57.0 (RSE 4.2%)

    lkge_alectinib <- log(0.00196); label("Typical tumor growth rate constant KG, alectinib arm (1/week)") # Table 1: KGalectinib (1/week) = 0.00196 (RSE 13.2%)
    lkse_alectinib <- log(0.0342); label("Typical tumor shrinkage rate constant KS, alectinib arm (1/week)") # Table 1: KSalectinib (1/week) = 0.0342 (RSE 9.8%)

    lkge_crizotinib <- log(0.00438); label("Typical tumor growth rate constant KG, crizotinib arm (1/week)") # Table 1: KGcrizotinib (1/week) = 0.00438 (RSE 12.1%)
    lkse_crizotinib <- log(0.0373); label("Typical tumor shrinkage rate constant KS, crizotinib arm (1/week)") # Table 1: KScrizotinib (1/week) = 0.0373 (RSE 10.5%)

    # Inter-individual variability: log-normal distributions, diagonal OMEGA
    # (no covariances reported in Table 1). Table 1 prints omega^2 directly
    # with sqrt(omega^2)*100% in parentheses as 'IIV CV(%)'.
    etalrbase ~ 0.436 # Table 1: TS0 omega^2 = 0.436 (IIV CV 66.1%, RSE 8.4%, shrinkage 4.9%)
    etalkge_alectinib ~ 1.90 # Table 1: KGalectinib omega^2 = 1.90 (IIV CV 138%, RSE 17.0%, shrinkage 8.8%)
    etalkse_alectinib ~ 0.943 # Table 1: KSalectinib omega^2 = 0.943 (IIV CV 97.1%, RSE 11.8%, shrinkage 11.3%)
    etalkge_crizotinib ~ 1.10 # Table 1: KGcrizotinib omega^2 = 1.10 (IIV CV 105%, RSE 20.8%, shrinkage 9.2%)
    etalkse_crizotinib ~ 0.833 # Table 1: KScrizotinib omega^2 = 0.833 (IIV CV 91.3%, RSE 16.0%, shrinkage 13.7%)

    # Residual error: normal additive error on SLD. Table 1 prints the variance
    # sigma^2 = 42.5 (labeled 'sigma^2 (mm)', i.e. mm^2 for a variance), so the
    # additive SD is sqrt(42.5) = 6.52 mm.
    addSd <- sqrt(42.5); label("Additive residual SD of tumor size (mm)") # Table 1: sigma^2 = 42.5 (RSE 13.4%) -> SD = sqrt(42.5) = 6.52 mm
  })

  model({
    # Individual parameters with log-normal IIV. KG and KS use arm-specific
    # typical values and arm-specific IIV variances selected by TRT_ALECTINIB.
    # Each exp(l... + eta...) sits on its own line for clean mu-referencing.
    rbase <- exp(lrbase + etalrbase)
    kge_alectinib <- exp(lkge_alectinib + etalkge_alectinib)
    kge_crizotinib <- exp(lkge_crizotinib + etalkge_crizotinib)
    kse_alectinib <- exp(lkse_alectinib + etalkse_alectinib)
    kse_crizotinib <- exp(lkse_crizotinib + etalkse_crizotinib)

    kge <- kge_alectinib * TRT_ALECTINIB + kge_crizotinib * (1 - TRT_ALECTINIB)
    kse <- kse_alectinib * TRT_ALECTINIB + kse_crizotinib * (1 - TRT_ALECTINIB)

    # Bi-exponential TGI equation (Materials and methods):
    #   TS(t) = TS0 * exp(KG * t)                        if t < 0
    #   TS(t) = TS0 * (exp(-KS * t) + exp(KG * t) - 1)   if t >= 0
    # Time t is in weeks from treatment start.
    tumor_size <- ifelse(
      t < 0,
      rbase * exp(kge * t),
      rbase * (exp(-kse * t) + exp(kge * t) - 1)
    )

    tumor_size ~ add(addSd)
  })
}
