Kassir_2023_atezolizumab_os <- function() {
  description <- paste(
    "Drug-independent parametric (log-normal accelerated-failure-time) tumor",
    "growth inhibition to overall survival (TGI-OS) model for non-small cell",
    "lung cancer (NSCLC), re-estimated by Kassir et al. (2023) on six",
    "randomized phase 2/3 atezolizumab monotherapy or combination NSCLC trials",
    "(updating Chan 2021 to retain only covariates available in the external",
    "validation trial ALEX, dropping CRP, LDH, and PD-L1 IC/TC expression and",
    "adding baseline SLD and sex). Log survival time (days) is linear in",
    "log(KG) from an upstream bi-exponential TGI model plus nine baseline",
    "prognostic factors (serum albumin, ECOG performance status >= 1, Asian",
    "race, number of metastatic sites capped at 5, neutrophil-to-lymphocyte",
    "ratio, liver metastasis, baseline SLD, second-or-later line of therapy,",
    "and female sex). Treatment enters solely through individual KG (supplied",
    "per subject, e.g. from companion model",
    "modellib('Kassir_2023_alectinib_crizotinib_tgi')). The model has no ODE",
    "state, no inter-individual random effects and no residual error; it",
    "returns the log-scale location mu_logt, scale sd_log_time, median survival",
    "time tmed (days), survival probability surv and cumulative hazard cumhaz.",
    "ERRATUM: Kassir 2023 Table 2 prints Race (Asian vs. non-Asian) as -0.319",
    "with a positive Wald z = +7.36; this file uses +0.319, confirmed by",
    "Supplementary Table S3 (0.319, historical 0.244), the Results text",
    "('increase in survival probability for ... Asian (versus non-Asian)'), and",
    "the Discussion ('directions of the baseline prognostic factor effects were",
    "the same between the historical and the updated models').",
    sep = " "
  )
  reference <- paste(
    "Kassir N, Chan P, Dang S, Bruno R.",
    "External validation of a tumor growth inhibition-overall survival model in",
    "non-small-cell lung cancer based on atezolizumab studies using alectinib data.",
    "Cancer Chemother Pharmacol. 2023;92(3):205-210.",
    "doi:10.1007/s00280-023-04558-z. PMID: 37410154. PMCID: PMC10363035.",
    "Final parameter estimates from Table 2 and Supplementary Table S3 (Updated",
    "Model); first-line atezolizumab cohort covariate summaries from",
    "Supplementary Table S2.",
    sep = " "
  )
  vignette <- "Kassir_2023_alectinib_atezolizumab_tgi_os"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; treatment enters only through the per-subject tumor growth rate constant KG)",
    concentration = "n/a (outputs are survival probability surv, cumulative hazard cumhaz, and median survival time tmed in days)"
  )

  covariateData <- list(
    KG = list(
      description = "Individual on-treatment tumor growth rate constant from a bi-exponential longitudinal model of RECIST 1.1 target-lesion sum of longest diameters.",
      units = "1/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient. Enters the log-scale location as the NATURAL",
        "LOG of KG in 1/week (Table 2 row 'logKG', coefficient -0.642),",
        "uncentred. Must be strictly positive. Unlike Zecchin_2016_survival,",
        "KG is NOT scaled by 1000. In the external validation of Kassir 2023,",
        "individual KG comes from the companion ALEX TGI model",
        "modellib('Kassir_2023_alectinib_crizotinib_tgi'). First-line",
        "atezolizumab training cohort (Table S2, N = 2869): mean 0.0133",
        "(SD 0.0102), median 0.0108 (range 0.000299-0.152) 1/week."
      ),
      source_name = "KG"
    ),
    ALB = list(
      description = "Baseline serum albumin.",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient. Enters linearly per g/L, uncentred (Table 2:",
        "0.0262 per g/L). First-line atezolizumab cohort (Table S2, N = 2869):",
        "mean 38.5 (SD 5.37), median 39.0 (range 10.0-56.4) g/L."
      ),
      source_name = "Albumin (g/L)"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status indicator (1 = ECOG >= 1, 0 = ECOG 0).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status 0)",
      notes = paste(
        "Time-fixed per patient. Table 2 row 'ECOG PS (>= 1 vs. 0)' (-0.270).",
        "First-line atezolizumab cohort (Table S2): ECOG 0 in 41.5 percent,",
        "ECOG 1 in 58.2 percent, missing in 0.3 percent."
      ),
      source_name = "ECOG PS (>= 1 vs. 0)"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = non-Asian).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian)",
      notes = paste(
        "Time-fixed per patient. ERRATUM: Table 2 prints Estimate = -0.319",
        "alongside positive z = +7.36 (0.319 / 0.0433 = +7.37). Supplementary",
        "Table S3 prints +0.319 (historical model +0.244), Results states an",
        "increase in survival probability for Asian versus non-Asian patients,",
        "and Discussion states all eight shared covariate directions matched",
        "the historical model. Encoded as +0.319. First-line atezolizumab",
        "cohort (Table S2): 12.1 percent Asian."
      ),
      source_name = "Race (Asian vs. non-Asian)"
    ),
    METASTATIC_SITE_COUNT = list(
      description = "Number of metastatic sites at baseline.",
      units = "(count)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient. Capped at 5 inside model() via",
        "min(METASTATIC_SITE_COUNT, 5) per Table 2 footnote a ('Number of",
        "metastatic sites was equal to 5 if the number is >= 5, otherwise it is",
        "equal to the number of metastatic sites'), then enters linearly",
        "(-0.0733 per site). First-line atezolizumab cohort (Table S2): 1/2/3/4/5+",
        "sites in 29.8/35.9/22.8/7.8/3.8 percent."
      ),
      source_name = "Number of metastatic sites"
    ),
    NLR = list(
      description = "Baseline neutrophil-to-lymphocyte ratio.",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient. Enters linearly per unit ratio, uncentred",
        "(Table 2: -0.0138). First-line atezolizumab cohort (Table S2): mean",
        "5.28 (SD 5.38), median 3.98 (range 0.0448-97.0)."
      ),
      source_name = "Neutrophil-to-lymphocyte ratio"
    ),
    LMET = list(
      description = "Presence of liver metastasis at baseline (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no liver metastasis)",
      notes = paste(
        "Time-fixed per patient. Table 2 row 'Liver metastasis (yes vs. no)'",
        "(-0.174). First-line atezolizumab cohort (Table S2): 13.6 percent yes."
      ),
      source_name = "Liver metastasis (yes vs. no)"
    ),
    TUM_SLD = list(
      description = "Baseline sum of longest diameters (SLD) of RECIST 1.1 target lesions.",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per patient. Enters linearly per mm, uncentred (Table 2:",
        "-0.00122 per mm). Added in the updated model after removal of CRP,",
        "LDH, and PD-L1 expression. First-line atezolizumab cohort (Table S2):",
        "mean 84.2 (SD 51.0), median 75.0 (range 10.0-392) mm."
      ),
      source_name = "Baseline SLD (mm)"
    ),
    LINE_1L = list(
      description = "First-line therapy indicator (1 = first-line / 1L, 0 = second-or-later line / 2L+).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (2L+); note the paper's reference group is 1L, so model() forms the 2L+ indicator as (1 - LINE_1L)",
      notes = paste(
        "Time-fixed per patient. Table 2 row 'Line of therapy (2+ vs. 1)'",
        "reports -0.103 for 2L+ relative to 1L. Applying cov_line_2l_tmed to",
        "(1 - LINE_1L) keeps both the published intercept (2.87, corresponding",
        "to 1L) and the published coefficient (-0.103) numerically intact. For",
        "external validation on the treatment-naive ALEX study, LINE_1L = 1",
        "for all patients."
      ),
      source_name = "Line of therapy (2+ vs. 1)"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Time-fixed per patient. Table 2 row 'Sex (female vs. Male)' (+0.0840).",
        "Added in the updated model. First-line atezolizumab cohort (Table S2):",
        "35.1 percent female."
      ),
      source_name = "Sex (female vs. Male)"
    )
  )

  covariatesDataExcluded <- list(
    CRP = list(
      description = "Baseline C-reactive protein.",
      units = "mg/L",
      type = "continuous",
      notes = paste(
        "Present in the historical Chan 2021 atezolizumab TGI-OS model",
        "(Supplementary Table S3: -0.00385 per mg/L), but removed when Kassir",
        "2023 re-estimated the model because CRP was not available in the ALEX",
        "external validation dataset."
      )
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase.",
      units = "U/L",
      type = "continuous",
      notes = paste(
        "Present in the historical Chan 2021 atezolizumab TGI-OS model",
        "(Supplementary Table S3: -0.00014 per U/L), but removed when Kassir",
        "2023 re-estimated the model because LDH was not available in the ALEX",
        "external validation dataset."
      )
    ),
    PDL1_TUM_POS = list(
      description = "PD-L1 expression on tumor-infiltrating immune cells or tumor cells (IC or TC > 0 vs. 0).",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Present in the historical Chan 2021 atezolizumab TGI-OS model",
        "(Supplementary Table S3: +0.119 for IC or TC > 0), but removed when",
        "Kassir 2023 re-estimated the model because PD-L1 expression is specific",
        "to anti-PD-1/PD-L1 agents and was not available in ALEX."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2869L,
    n_studies = 6L,
    sex_female_pct = 35.1,
    race_ethnicity = c(Asian = 12.1, NonAsian = 87.9),
    disease_state = "Advanced/metastatic non-small cell lung cancer (1L and 2L+ unselected or PD-L1 selected)",
    dose_range = "Atezolizumab monotherapy or combination regimens across six randomized phase 2/3 NSCLC trials (Chan 2021 dataset; exact doses not restated in Kassir 2023)",
    regions = "Multinational",
    notes = paste(
      "Re-estimated across the six randomized phase 2/3 atezolizumab NSCLC",
      "studies from Chan et al. (2021, CPT Pharmacometrics Syst Pharmacol",
      "10:1171-1182). Kassir 2023 Supplementary Table S2 tabulates baseline",
      "covariates for the four first-line studies only (IMpower130 N = 655,",
      "IMpower131 N = 628, IMpower132 N = 480, IMpower150 N = 1106; subtotal",
      "N = 2869, recorded in n_subjects above); total N including the two",
      "second-or-later-line trials (contributing the Line of therapy 2+ vs. 1",
      "stratum) is not restated in Kassir 2023. Typical OS in the atezolizumab",
      "training studies was 15-20 months (Discussion). Externally validated on",
      "N = 286 TGI-evaluable patients from the ALEX phase 3 trial of alectinib",
      "versus crizotinib (median OS not reached vs. 57.4 months)."
    )
  )

  ini({
    # Kassir 2023 Table 2 ('Parameter estimates from TGI-OS model in
    # atezolizumab NSCLC studies') and Supplementary Table S3 ('Updated Model'
    # column). Log-normal accelerated-failure-time survival regression;
    # footnote states 'Survival time was analyzed in days' and 'scale standard
    # deviation of log (OS)'.
    lt_median <- 2.87; label("Intercept: log median OS at reference covariates (day)") # Table 2 & Table S3: Intercept = 2.87 (SE 0.164, z 17.50, p < 2e-16)

    cov_logkg_tmed <- -0.642; label("Effect of natural log of tumor growth rate KG on log median OS (1/week)") # Table 2 & Table S3: logKG = -0.642 (SE 0.0224, z -28.62, p < 2e-16)
    cov_alb_tmed <- 0.0262; label("Effect of baseline serum albumin on log median OS (1/(g/L))") # Table 2 & Table S3: Albumin (g/L) = 0.0262 (SE 0.00274, z 9.53, p < 2e-16)
    cov_ecogge1_tmed <- -0.270; label("Effect of ECOG performance status >= 1 versus 0 on log median OS (unitless)") # Table 2 & Table S3: ECOG PS (>= 1 vs. 0) = -0.270 (SE 0.0295, z -9.12, p < 2e-16)

    # ERRATUM: Table 2 prints -0.319 with SE 0.0433 and positive z = +7.36
    # (0.319 / 0.0433 = +7.37). Supplementary Table S3 prints +0.319 (alongside
    # Historical Model +0.244), Results states higher survival for Asian vs.
    # non-Asian, and Discussion confirms all 8 shared covariate directions match
    # the historical model. Encoded as +0.319.
    cov_raceasian_tmed <- 0.319; label("Effect of Asian versus non-Asian race on log median OS (unitless)") # Table S3: Race (Asian vs. non-Asian) = 0.319; Table 2 prints -0.319 with SE 0.0433, z = +7.36, p = 1.90e-13 (sign erratum)

    cov_metastatic_site_count_tmed <- -0.0733; label("Effect of number of metastatic sites capped at 5 on log median OS (unitless)") # Table 2 & Table S3: Number of metastatic sites = -0.0733 (SE 0.0147, z -4.97, p = 6.70e-07); footnote a caps at 5
    cov_nlr_tmed <- -0.0138; label("Effect of baseline neutrophil-to-lymphocyte ratio on log median OS (unitless)") # Table 2 & Table S3: Neutrophil-to-lymphocyte ratio = -0.0138 (SE 0.00263, z -5.25, p = 1.50e-07)
    cov_lmet_tmed <- -0.174; label("Effect of baseline liver metastasis versus none on log median OS (unitless)") # Table 2 & Table S3: Liver metastasis (yes vs. no) = -0.174 (SE 0.0396, z -4.39, p = 1.20e-05)
    cov_tumsld_tmed <- -0.00122; label("Effect of baseline SLD on log median OS (1/mm)") # Table 2 & Table S3: Baseline SLD (mm) = -0.00122 (SE 0.000318, z -3.82, p = 0.00013)
    cov_line_2l_tmed <- -0.103; label("Effect of second-or-later versus first line of therapy on log median OS (unitless)") # Table 2 & Table S3: Line of therapy (2+ vs. 1) = -0.103 (SE 0.0346, z -2.97, p = 0.003); multiplied by (1 - LINE_1L)
    cov_sexf_tmed <- 0.0840; label("Effect of female versus male sex on log median OS (unitless)") # Table 2 & Table S3: Sex (female vs. Male) = 0.0840 (SE 0.0300, z 2.80, p = 0.00512)

    lsd_log_time <- -0.225; label("Log of scale sigma of the log-normal OS distribution, SD of log survival time (unitless)") # Table 2 & Table S3: Log(scale) = -0.225 (SE 0.0155, z -14.51, p < 2e-16); sigma = exp(-0.225) = 0.7985
  })

  model({
    # Table 2 footnote a: number of metastatic sites is capped at 5 if >= 5.
    met_capped <- min(METASTATIC_SITE_COUNT, 5)

    # Log-normal accelerated-failure-time location: log(T) = mu_logt + sigma * eps,
    # eps ~ N(0, 1), so exp(mu_logt) is the median overall survival time (days).
    mu_logt <- lt_median +
      cov_logkg_tmed * log(KG) +
      cov_alb_tmed * ALB +
      cov_ecogge1_tmed * ECOG_GE1 +
      cov_raceasian_tmed * RACE_ASIAN +
      cov_metastatic_site_count_tmed * met_capped +
      cov_nlr_tmed * NLR +
      cov_lmet_tmed * LMET +
      cov_tumsld_tmed * TUM_SLD +
      cov_line_2l_tmed * (1 - LINE_1L) +
      cov_sexf_tmed * SEXF

    sd_log_time <- exp(lsd_log_time)

    # Median survival time (days).
    tmed <- exp(mu_logt)

    # Log-normal survival function and cumulative hazard. The 1e-6 offset keeps
    # log(t) finite at t = 0, where the expression already evaluates to 1.
    surv <- 1 - pnorm((log(t + 1e-6) - mu_logt) / sd_log_time)
    cumhaz <- -log(surv)
  })
}
