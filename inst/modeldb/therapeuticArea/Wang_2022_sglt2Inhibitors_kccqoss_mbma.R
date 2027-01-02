Wang_2022_sglt2Inhibitors_kccqoss_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage change",
    "from baseline in the Kansas City Cardiomyopathy Questionnaire overall",
    "summary score (KCCQ-OSS) under the SGLT-2 inhibitors dapagliflozin",
    "10 mg/day and empagliflozin 10 mg/day in adults with heart failure, fitted",
    "in NONMEM 7 to study-arm data from 3 randomised placebo-controlled trials",
    "(Nassif 2021, DAPA-HF, EMPEROR-Preserved). The endpoint is the drug-arm",
    "percentage change minus the placebo-arm percentage change and follows an",
    "Emax-in-time curve kccq_oss_pctcfb = Emax * t / (ET50 + t) with",
    "Emax = 4.84 percent and ET50 = 7.15 weeks. Drug identity (dapagliflozin vs",
    "empagliflozin) was screened and not retained, so one curve serves both",
    "drugs. Between-study variability is exponential on Emax (SD 0.483) and",
    "additive on ET50 (SD 0.079 weeks). The residual error is additive and",
    "weighted by arm size, SD = sqrt(0.020) * sqrt(1000 / N_ARM). The model",
    "simulates study-arm mean trajectories, not individual patients. Companion",
    "models from the same paper: Wang_2022_sglt2Inhibitors_kccqcss_mbma and",
    "Wang_2022_sglt2Inhibitors_kccqtss_mbma."
  )
  reference <- paste(
    "Wang DD, Zhang C, Zhu P, He SM, Chen X (2022).",
    "Quantitative effects of sodium-glucose cotransporter-2 inhibitors",
    "dapagliflozin and empagliflozin on quality of life in heart failure",
    "patients. Front Pharmacol 13:910858. doi:10.3389/fphar.2022.910858."
  )
  vignette <- "Wang_2022_sglt2Inhibitors_kccq"
  units <- list(
    time = "week (duration of SGLT-2 inhibitor treatment; ET50 is reported in weeks)",
    dosing = "n/a (no dose events; every arm received dapagliflozin 10 mg/day or empagliflozin 10 mg/day)",
    concentration = "percent/percent (kccq_oss_pctcfb is the study-arm mean PLACEBO-CORRECTED percentage change from baseline in the KCCQ overall summary score, drug-arm change minus placebo-arm change; positive = better health status. There is no drug-concentration output.)"
  )

  covariateData <- list(
    N_ARM = list(
      description = "Number of participants behind one arm-level aggregate observation; weights the residual SD by sqrt(1000 / N_ARM).",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "N_ARM = 1000 gives the unweighted residual SD. Wang 2022 Equation 3 divides the residual by sqrt(N_kij / 1000). Taken as the SGLT-2 inhibitor arm size in Wang 2022 Table 1 ('Number of people'): 162 (Nassif 2021), 2,222 (Kosiborod 2020, DAPA-HF) and 2,884 (Butler 2022a, EMPEROR-Preserved) for the OSS trials.",
      source_name = "N_kij (Wang 2022 Equation 3); 'Number of people' (Table 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10518L,
    n_studies = 3L,
    age_range = "arm median or mean age 66.2-71.9 years (Wang 2022 Table 1)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; one United States trial and two multinational trials",
    disease_state = "adults with heart failure (reduced or preserved ejection fraction) in randomised placebo-controlled SGLT-2 inhibitor trials reporting the KCCQ overall summary score; baseline OSS 62.3-68.9 points",
    dose_range = "dapagliflozin 10 mg/day (Nassif 2021, Kosiborod 2020) or empagliflozin 10 mg/day (Butler 2022a); 12 to 52 weeks",
    regions = "United States and multinational",
    notes = "Arm-level MBMA. n_subjects sums the drug and placebo arms of the three OSS trials in Wang 2022 Table 1. The modelled quantity is the drug-arm percentage change from baseline minus the placebo-arm one (Equations 1-2); no placebo model was estimated. The whole analysis pooled 14,674 patients from five trials over three KCCQ scores. Drug identity was screened as a covariate on Emax and ET50 and not retained."
  )

  paper_specific_compartments <- c("kccq_oss_pctcfb")

  ini({
    # Wang 2022 Table 2 (OSS) and Abstract. Equation 13 prints a leading
    # minus sign, but the Abstract, Results and Figure 3C give a positive
    # (improving) change, so Emax is entered positive (see the vignette).
    emax <- 4.84
    label("Maximum placebo-corrected percentage change from baseline in KCCQ-OSS (%)") # Wang 2022 Table 2 OSS 'Emax, %' = 4.84
    et50 <- 7.15
    label("Treatment duration giving half of Emax, ET50 (week)") # Wang 2022 Table 2 OSS 'ET50, week' = 7.15

    # Between-study variability. Equations 4-7 allow additive or
    # exponential forms without naming the final one. The Figure 3C
    # bands are reproduced by an exponential effect on Emax with omega
    # read as an SD (vignette). omega ET50 = 0.079 is too small for the
    # figure to tell additive from exponential; it is entered additive,
    # as the CSS model of the same paper requires, and read as an SD
    # like the other omegas of Table 2.
    eta_study_emax ~ 0.233289 # Wang 2022 Table 2 OSS 'omega Emax' = 0.483 (SD, exponential); variance 0.483^2
    eta_study_et50 ~ 0.006241 # Wang 2022 Table 2 OSS 'omega ET50' = 0.079 weeks (SD, additive); variance 0.079^2

    # Residual: additive, divided by sqrt(N / 1000) (Equation 3). Table 2
    # 'epsilon' is the variance sigma^2 of Equation 3 (vignette, residual
    # scale section); the SD at N = 1000 is its square root.
    addSd <- sqrt(0.020)
    label("Additive residual SD for an arm of 1000 participants (%)") # Wang 2022 Table 2 OSS 'epsilon' = 0.020 (variance)
  })

  model({
    # Exponential between-study effect on Emax (Equation 6) and additive
    # effect on ET50 (Equation 5).
    emaxArm <- emax * exp(eta_study_emax)
    et50Arm <- et50 + eta_study_et50

    # Equations 3 and 13; time is treatment duration in weeks.
    kccq_oss_pctcfb <- emaxArm * time / (et50Arm + time)

    # Arm-size weighting of the residual (Equation 3).
    addSdArm <- addSd * sqrt(1000 / N_ARM)
    kccq_oss_pctcfb ~ add(addSdArm)
  })
}
