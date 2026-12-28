Hsu_2021_alectinib_pfs <- function() {
  description <- paste0(
    "Landmark Cox proportional-hazards exposure-efficacy model for ",
    "PROGRESSION-FREE SURVIVAL (independent review committee) in ",
    "ALK-inhibitor-naive adults with ALK-positive advanced non-small cell ",
    "lung cancer randomised to alectinib or crizotinib (Hsu 2021, pooled ",
    "phase III J-ALEX, ALEX and ALESIA, n = 651: alectinib 300 mg twice ",
    "daily in J-ALEX and 600 mg twice daily in ALEX and ALESIA, n = 334; ",
    "crizotinib 250 mg twice daily, n = 317). The model returns the ",
    "RELATIVE hazard against a crizotinib-treated patient with a baseline ",
    "tumour size of 52 mm. Alectinib-treated patients fall into a low or a ",
    "high exposure category by whether their average MOLAR concentration ",
    "of alectinib plus M4 over the first 6 weeks of treatment ",
    "(Caverage_6 week) is below or at/above the cutoff of 1040 nmol/L ",
    "(HR versus crizotinib 0.76 and 0.36); baseline tumour size enters ",
    "linearly (HR 1.008 per mm). NO BASELINE HAZARD IS ENCODED: a Cox ",
    "regression is semiparametric and leaves h0(t) unspecified. No PK ",
    "layer: Caverage_6 week is supplied as a data column, computed in the ",
    "source analysis from the individual post hoc parameters of the ",
    "companion models Hsu_2021_alectinib and Hsu_2021_alectinib_m4. No ",
    "between-subject random effect and no residual error are estimated."
  )
  reference <- paste(
    "Hsu JC, Jaminion F, Guerini E, Balas B, Bordogna W, Morcos PN, Frey N.",
    "Pharmacometric analyses of alectinib to facilitate approval of the",
    "optimal dose for the first-line treatment of anaplastic lymphoma",
    "kinase-positive non-small cell lung cancer.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(11):1357-1370.",
    "doi:10.1002/psp4.12702.",
    "Coefficients are Supplement 3 Table S3 (J-ALEX, ALEX and ALESIA",
    "pooled; the final of three sequential analyses). The exposure column",
    "derives from modellib('Hsu_2021_alectinib') and",
    "modellib('Hsu_2021_alectinib_m4').",
    sep = " "
  )
  vignette <- "Hsu_2021_alectinib"
  units <- list(
    time = "n/a (semiparametric Cox relative hazard; the baseline hazard and therefore the time scale are unspecified by the fit)",
    dosing = "n/a (no dose events; exposure enters as the CAV_ALECTINIB_M4_6WK covariate column)",
    concentration = "hr (relative hazard of progression or death, unitless; also lhr, the log relative hazard)"
  )

  covariateData <- list(
    TRT_ALECTINIB = list(
      description = "Alectinib randomised-arm indicator (1 = alectinib, 0 = crizotinib comparator)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (crizotinib 250 mg twice daily)",
      notes = paste(
        "Both exposure-category coefficients are contrasts against",
        "crizotinib (Supplement 3 Table S3 rows 'Low alectinib exposure vs.",
        "crizotinib' and 'High alectinib exposure vs. crizotinib'), so the",
        "exposure term acts only when TRT_ALECTINIB = 1 and",
        "CAV_ALECTINIB_M4_6WK is ignored for crizotinib patients."
      ),
      source_name = "treatment arm (alectinib vs. crizotinib)"
    ),
    CAV_ALECTINIB_M4_6WK = list(
      description = "Average molar plasma concentration of alectinib plus M4 over the first 6 weeks of treatment (Caverage_6 week)",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Hsu 2021 Methods: 'the cumulative area under the molar",
        "concentration curve of both alectinib and M4 for the first 6 weeks",
        "on treatment derived from population PK models divided by 6",
        "weeks', with molecular weights 482.6 (alectinib) and 456.6 g/mol",
        "(M4). From ng/mL: alectinib / 0.4826 + M4 / 0.4566 gives nmol/L.",
        "The SUM of both analytes, MOLAR, a 6-week LANDMARK average from the",
        "first dose (chosen because no alectinib patient progressed in the",
        "first 6 weeks), not a steady-state dosing-interval average. Used",
        "only through the category (value >= cav_cut). Supplement 2 Table S3",
        "prints the distribution: median 2230 / 1840 / 1240 nmol/L in ALEX",
        "patients < 60 / 60-90 / >= 90 kg at 600 mg twice daily, 2030 in",
        "ALESIA (600 mg) and 1270 in J-ALEX (300 mg)."
      ),
      source_name = "Caverage_6 week"
    ),
    TUM_SLD = list(
      description = "Baseline tumour size (RECIST sum of target-lesion diameters, independent review committee)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters LINEARLY on the log hazard, per mm (Supplement 3 Table S3",
        "beta 0.007832, HR 1.008). Centred here at 52 mm, the reference",
        "patient of Hsu 2021 Figure 3 ('Compared with a patient with a",
        "baseline tumor size of 52 mm ...'); centring changes only what",
        "hr = 1 refers to. Observed range 10.0-238 mm, median 48.7 mm across",
        "the PK populations (Table 2)."
      ),
      source_name = "Baseline tumor size"
    )
  )

  paper_specific_parameters <- c("cav_cut")

  population <- list(
    species = "human",
    n_subjects = 651L,
    n_studies = 3L,
    n_observations = "One progression-free-survival time (event or right-censored) per patient; event counts not reported",
    age_range = "Alectinib arms 21-85 years (medians 61.5 J-ALEX, 57.0 ALEX, 52.0 ALESIA)",
    weight_range = "Alectinib arms 35.0-131.5 kg (medians 56.9 J-ALEX, 65.2 ALEX, 61.0 ALESIA)",
    sex_female_pct = 56,
    race_ethnicity = c(Asian = 77, White = 21, Other = 2),
    disease_state = "ALK-inhibitor-naive ALK-positive advanced or recurrent non-small cell lung cancer",
    dose_range = "Alectinib 300 mg twice daily (J-ALEX, n = 96) or 600 mg twice daily (ALEX n = 143, ALESIA n = 95); crizotinib 250 mg twice daily (n = 104 / 151 / 62)",
    regions = "Japan (J-ALEX), multinational (ALEX), China, South Korea and Thailand (ALESIA)",
    notes = paste(
      "Patient counts from Hsu 2021 Results (CPH sections). Demographic",
      "summaries are for the alectinib PK populations only (Table 2); the",
      "race percentages are computed from Table 2's J-ALEX, ALEX and ALESIA",
      "columns (Asian 259/335, White 69/335). Progression assessed by an",
      "independent review facility (J-ALEX, data cutoff 3 December 2015) or",
      "committee (ALEX, 9 February 2017; ALESIA, 31 May 2018)."
    )
  )

  ini({
    # ==================================================================
    # Hsu 2021 Supplement 3 Table S3, 'Parameter estimates for the Cox
    # proportional-hazards model for PFS (J-ALEX, ALEX and ALESIA)'. The
    # beta column is on the log-hazard scale; HR = exp(beta). This is the
    # last of three sequential fits (Table S1: J-ALEX alone; Table S2:
    # J-ALEX + ALEX) and the one the Results call 'the latest analysis'.
    #
    # NO BASELINE HAZARD IS ENCODED; the model returns the relative
    # hazard only (pattern of Liu_2024_saf189s_pfs.R and
    # Gupta_2020_brigatinib_pfs.R). No variance components are reported.
    # ==================================================================
    cav_cut <- 1040; label("Caverage_6 week cutoff separating low and high alectinib exposure (nmol/L)") # Results: optimal cutoff 1040 nmol/L by log-likelihood profiling (95% CI 990-1130 nmol/L in the pooled analyses)

    cov_cav_low_haz <- -0.2738; label("Log hazard ratio, low alectinib exposure (Caverage_6 week below cutoff) versus crizotinib; HR 0.7605 (unitless)") # Table S3 'Low alectinib exposure vs. crizotinib': beta -0.2738 (SE 0.2545), HR 0.7605 (0.4618-1.252)
    cov_cav_high_haz <- -1.032; label("Log hazard ratio, high alectinib exposure (Caverage_6 week at or above cutoff) versus crizotinib; HR 0.3563 (unitless)") # Table S3 'High alectinib exposure vs. crizotinib': beta -1.032 (SE 0.1305), HR 0.3563 (0.2759-0.4602)
    cov_tumsld_haz <- 0.007832; label("Log hazard ratio per mm of baseline tumour size; HR 1.008 (1/mm)") # Table S3 'Baseline tumor size': beta 0.007832 (SE 0.001099), HR 1.008 (1.006-1.01)
  })

  model({
    # Exposure category of an alectinib-treated patient; the concentration
    # is not used for crizotinib patients (TRT_ALECTINIB = 0).
    cav_high <- (CAV_ALECTINIB_M4_6WK >= cav_cut)

    lhr_exposure <- TRT_ALECTINIB * (cov_cav_low_haz * (1 - cav_high) + cov_cav_high_haz * cav_high)
    lhr_tumour <- cov_tumsld_haz * (TUM_SLD - 52)

    lhr <- lhr_exposure + lhr_tumour
    hr <- exp(lhr)
  })
}
