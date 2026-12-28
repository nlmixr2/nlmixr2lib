Morrissey_2019_atezolizumab_os <- function() {
  description <- paste(
    "Parametric (log-normal accelerated-failure-time) tumor-growth-inhibition",
    "to overall-survival (TGI-OS) model for atezolizumab-treated adults with",
    "previously treated locally advanced or metastatic non-small cell lung",
    "cancer (NSCLC, OAK) or urothelial carcinoma (UC, IMvigor211) (Morrissey",
    "2019, n = 770 TGI-evaluable patients). Log survival time is linear in",
    "the log of the individual tumor growth rate constant KG of a",
    "biexponential sum-of-longest-diameters model, a UC tumor-type factor,",
    "ECOG performance status > 0, baseline albumin, baseline tumor burden,",
    "lactate dehydrogenase, alkaline phosphatase and PD-L1 IC2/3 status.",
    "Cycle-1 atezolizumab exposure (AUC, Cmin or Cmax) was tested on this",
    "final model and was NOT significant (P > 0.01), so the model contains no",
    "drug term: treatment enters only through KG, which is supplied per",
    "subject from a companion tumor-size model that Morrissey 2019 does not",
    "report. The model has no ODE state, no random effects and no residual",
    "error; it exposes the survival probability `surv`, the median survival",
    "time `tmed` and the cumulative hazard `cumhaz`. Time is in days.",
    "Companion logistic exposure-response models:",
    "Morrissey_2019_atezolizumab_orr_auc, _orr_ctrough, _aeg35_auc,",
    "_aeg35_cmax, _aesi_auc and _aesi_cmax."
  )
  reference <- paste(
    "Morrissey KM, Marchand M, Patel H, Zhang R, Wu B, Chan HP, Mecke A,",
    "Girish S, Jin JY, Winter HR, Bruno R. Alternative dosing regimens for",
    "atezolizumab: an example of model-informed drug development in the",
    "postmarketing setting. Cancer Chemother Pharmacol. 2019;84(6):1257-1267.",
    "doi:10.1007/s00280-019-03954-8.",
    "Parameter estimates are in Online Resource (supplementary) Table S2."
  )
  vignette <- "Morrissey_2019_atezolizumab"

  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; treatment enters only through the per-subject tumor growth rate constant KG)",
    concentration = "n/a (the model outputs are a survival probability, a median survival time in days and a cumulative hazard, not a drug concentration)"
  )

  covariateData <- list(
    KG = list(
      description = "Individual tumor growth rate constant from the biexponential longitudinal model of the sum of longest diameters of the target lesions",
      units = "1/week",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the log-scale location as the NATURAL LOG of KG in 1/week",
        "(Morrissey 2019 Table S2 row 'Log(KG, week-1)'), uncentred.",
        "Morrissey 2019 Methods: individual estimates of 'tumor shrinkage",
        "and tumor growth rates in a biexponential longitudinal model of the",
        "SLD of the target lesions per RECIST 1.1', i.e. SLD(t) = SLD0 *",
        "(exp(-KS * t) + exp(KG * t) - 1), fitted to OAK and IMvigor211",
        "(Claret 2018 and Bruno 2018 framework, references 24 and 25 of the",
        "paper). The TGI model parameters themselves are not reported in",
        "Morrissey 2019, so KG must be supplied per subject. Must be",
        "strictly positive. Unlike the Zecchin_2016_survival use of the same",
        "column, the value here is NOT scaled by 1000."
      ),
      source_name = "KG"
    ),
    TUMTP_BLADDER = list(
      description = "Urothelial carcinoma tumor-type indicator (1 = metastatic UC from IMvigor211, 0 = NSCLC from OAK)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC, OAK)",
      notes = paste(
        "Morrissey 2019 Table S2 row 'mUC tumor type' (-0.1661). The pooled",
        "model holds only two tumor types, so NSCLC is the reference. The",
        "IMvigor211 cohort is metastatic urothelial carcinoma without a",
        "bladder versus upper-tract split; mapped to TUMTP_BLADDER as in",
        "vanderWalt_2025_avelumab. Tumor type was added because median OS",
        "differed (NSCLC 467 days, UC 344 days)."
      ),
      source_name = "mUC tumor type"
    ),
    ECOG_GE1 = list(
      description = "Baseline ECOG performance status > 0 indicator (1 = ECOG >= 1, 0 = ECOG 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status 0)",
      notes = "Morrissey 2019 Table S2 row 'ECOG PS > 0' (-0.3406).",
      source_name = "ECOG PS > 0"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Morrissey 2019 Table S2 row 'Albumin (g/L)' (0.02767 per g/L), linear and uncentred.",
      source_name = "Albumin (g/L)"
    ),
    TUM_SLD = list(
      description = "Baseline tumor burden: sum of longest diameters of the RECIST 1.1 target lesions",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Morrissey 2019 Table S2 row 'Tumor burden (mm)' (-0.002817 per mm),",
        "linear and uncentred. The tumor-size measure of the analysis is the",
        "RECIST 1.1 SLD of the target lesions (Methods), hence TUM_SLD."
      ),
      source_name = "Tumor burden (mm)"
    ),
    LDH = list(
      description = "Baseline serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Morrissey 2019 Table S2 row 'Lactate dehydrogenase (IU)'",
        "(-0.0005352 per IU/L), linear and uncentred. IU/L and U/L are the",
        "same unit."
      ),
      source_name = "Lactate dehydrogenase (IU)"
    ),
    ALP = list(
      description = "Baseline serum alkaline phosphatase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Morrissey 2019 Table S2 row 'Alkaline phosphatase (IU)'",
        "(-0.001383 per IU/L), linear and uncentred. IU/L and U/L are the",
        "same unit."
      ),
      source_name = "Alkaline phosphatase (IU)"
    ),
    PDL1_IC23 = list(
      description = "PD-L1 expression on tumor-infiltrating immune cells IC2/3 indicator (1 = IC2/3, 0 = IC0/1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IC0/1)",
      notes = paste(
        "Morrissey 2019 Table S2 row 'IC2/3 (vs IC0/1)' (0.2535); the",
        "abbreviation footnote defines IC as 'PD-L1 expression on",
        "tumor-infiltrating immune cells'. IC2/3 is the atezolizumab-program",
        "immunohistochemistry tier of PD-L1-stained tumor-infiltrating",
        "immune cells covering >= 5 percent of the tumor area (VENTANA SP142);",
        "Morrissey 2019 does not restate the assay or the cut-off."
      ),
      source_name = "IC2/3 (vs IC0/1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 770L,
    n_studies = 2L,
    disease_state = "Locally advanced or metastatic NSCLC (OAK) or urothelial carcinoma (IMvigor211) progressing during or after platinum-containing chemotherapy",
    dose_range = "Atezolizumab 1200 mg IV every 3 weeks; comparators docetaxel (OAK) or chemotherapy (IMvigor211) are not part of this atezolizumab-arm model",
    regions = "Multinational",
    notes = paste(
      "TGI-evaluable atezolizumab-treated patients (at least one",
      "post-treatment SLD assessment): 388 of 425 OAK patients with NSCLC",
      "(first 850 randomized, 91 percent) and 382 of 467 IMvigor211",
      "patients with UC (82 percent); 764 of the 770 had exposure data",
      "(Morrissey 2019 Results and Table S1). Observed median OS 467 days",
      "(95 percent CI 402-508) in OAK and 344 days (290-383) in IMvigor211.",
      "Morrissey 2019 does not tabulate demographics or the distributions",
      "of the model covariates for this cohort."
    )
  )

  ini({
    # Morrissey 2019 Online Resource Table S2, 'Parameter estimates of final
    # multivariate OS model in OAK and IMvigor211 with mUC tumor type as a
    # factor'. Footnotes: 'Survival time was analyzed in days'; 'Scale
    # standard deviation of log(OS)'. A parametric multivariate regression
    # whose scale is the SD of log(OS) is the log-normal accelerated-failure-
    # time model: log(T) = mu + sigma * epsilon with epsilon ~ N(0, 1).
    lt_median <- 2.946
    label("Intercept: log median OS with every covariate term at zero (day)") # Table S2 'Intercept' 2.946 (SE 0.3142)

    cov_tumtpbladder_tmed <- -0.1661
    label("Effect of UC versus NSCLC tumor type on log median OS (unitless)") # Table S2 'mUC tumor type' -0.1661 (SE 0.06302, P = 0.008378)

    cov_logkg_tmed <- -0.6185
    label("Effect of the natural log of the tumor growth rate constant KG on log median OS (1/week)") # Table S2 'Log(KG, week-1)' -0.6185 (SE 0.03816)

    cov_ecogge1_tmed <- -0.3406
    label("Effect of ECOG performance status > 0 on log median OS (unitless)") # Table S2 'ECOG PS > 0' -0.3406 (SE 0.06253)

    cov_alb_tmed <- 0.02767
    label("Effect of baseline albumin on log median OS (1/(g/L))") # Table S2 'Albumin (g/L)' 0.02767 (SE 0.006164)

    cov_tumsld_tmed <- -0.002817
    label("Effect of baseline tumor burden on log median OS (1/mm)") # Table S2 'Tumor burden (mm)' -0.002817 (SE 0.0006747)

    cov_ldh_tmed <- -0.0005352
    label("Effect of baseline lactate dehydrogenase on log median OS (1/(U/L))") # Table S2 'Lactate dehydrogenase (IU)' -0.0005352 (SE 0.0001895)

    cov_pdl1ic23_tmed <- 0.2535
    label("Effect of PD-L1 IC2/3 versus IC0/1 on log median OS (unitless)") # Table S2 'IC2/3 (vs IC0/1)' 0.2535 (SE 0.08514)

    cov_alp_tmed <- -0.001383
    label("Effect of baseline alkaline phosphatase on log median OS (1/(U/L))") # Table S2 'Alkaline phosphatase (IU)' -0.001383 (SE 0.0003242)

    sd_log_time <- exp(-0.3191)
    label("Scale sigma of the log-normal survival distribution (SD of log survival time) (unitless)") # Table S2 'Log(scale)' -0.3191 (SE 0.03497); sigma = exp(-0.3191) = 0.7268
  })
  model({
    # Log-normal AFT location: exp(mu_logt) is the median survival time.
    mu_logt <- lt_median +
      cov_tumtpbladder_tmed * TUMTP_BLADDER +
      cov_logkg_tmed * log(KG) +
      cov_ecogge1_tmed * ECOG_GE1 +
      cov_alb_tmed * ALB +
      cov_tumsld_tmed * TUM_SLD +
      cov_ldh_tmed * LDH +
      cov_pdl1ic23_tmed * PDL1_IC23 +
      cov_alp_tmed * ALP

    # Median survival time, days.
    tmed <- exp(mu_logt)

    # Survival function of the log-normal distribution. The 1e-6 offset keeps
    # log(t) finite at t = 0, where the expression already evaluates to 1.
    surv <- 1 - pnorm((log(t + 1e-6) - mu_logt) / sd_log_time)

    # Cumulative hazard, exposed for convenience when sampling event times.
    cumhaz <- -log(surv)
  })
}
