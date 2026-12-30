Wang_2022_sglt2Inhibitors_kccqtss_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage change",
    "from baseline in the Kansas City Cardiomyopathy Questionnaire total symptom",
    "score (KCCQ-TSS) under the SGLT-2 inhibitors dapagliflozin 10 mg/day and",
    "empagliflozin 10 mg/day in adults with heart failure, fitted in NONMEM 7 to",
    "study-arm data from 3 randomised placebo-controlled trials (DAPA-HF,",
    "EMPEROR-Preserved, and the two EMPERIAL trials of Abraham 2021). The",
    "endpoint is the drug-arm percentage change minus the placebo-arm percentage",
    "change and follows an Emax-in-time curve kccq_tss_pctcfb = Emax * t /",
    "(ET50 + t) with Emax = 4.43 percent and ET50 = 4.37 weeks. Drug identity",
    "(dapagliflozin vs empagliflozin) was screened and not retained, so one",
    "curve serves both drugs. Between-study variability is exponential on Emax",
    "(SD 0.332); none was estimated on ET50. The residual error is additive and",
    "weighted by arm size, SD = sqrt(0.146) * sqrt(1000 / N_ARM). The model",
    "simulates study-arm mean trajectories, not individual patients. Companion",
    "models from the same paper: Wang_2022_sglt2Inhibitors_kccqcss_mbma and",
    "Wang_2022_sglt2Inhibitors_kccqoss_mbma."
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
    concentration = "percent/percent (kccq_tss_pctcfb is the study-arm mean PLACEBO-CORRECTED percentage change from baseline in the KCCQ total symptom score, drug-arm change minus placebo-arm change; positive = better health status. There is no drug-concentration output.)"
  )

  covariateData <- list(
    N_ARM = list(
      description = "Number of participants behind one arm-level aggregate observation; weights the residual SD by sqrt(1000 / N_ARM).",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "N_ARM = 1000 gives the unweighted residual SD. Wang 2022 Equation 3 divides the residual by sqrt(N_kij / 1000). Taken as the SGLT-2 inhibitor arm size in Wang 2022 Table 1 ('Number of people'): 2,222 (Kosiborod 2020, DAPA-HF), 2,884 (Butler 2022a, EMPEROR-Preserved), 156 and 157 (Abraham 2021, EMPERIAL-Reduced and EMPERIAL-Preserved) for the TSS trials.",
      source_name = "N_kij (Wang 2022 Equation 3); 'Number of people' (Table 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10821L,
    n_studies = 3L,
    n_arms = 4L,
    age_range = "arm median or mean age 66.2-75.0 years (Wang 2022 Table 1)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; multinational trials",
    disease_state = "adults with heart failure (reduced or preserved ejection fraction) in randomised placebo-controlled SGLT-2 inhibitor trials reporting the KCCQ total symptom score; baseline TSS 64.6-73.9 points",
    dose_range = "dapagliflozin 10 mg/day (Kosiborod 2020) or empagliflozin 10 mg/day (Butler 2022a, Abraham 2021); 12 to 52 weeks",
    regions = "multinational",
    notes = "Arm-level MBMA. n_subjects sums the drug and placebo arms of the TSS trials in Wang 2022 Table 1; Abraham 2021 contributes two drug-placebo pairs (EMPERIAL-Reduced and EMPERIAL-Preserved), giving four arm pairs from three publications. The modelled quantity is the drug-arm percentage change from baseline minus the placebo-arm one (Equations 1-2); no placebo model was estimated. The whole analysis pooled 14,674 patients from five trials over three KCCQ scores. Drug identity was screened as a covariate on Emax and ET50 and not retained."
  )

  paper_specific_compartments <- c("kccq_tss_pctcfb")

  ini({
    # Wang 2022 Table 2 (TSS) and Abstract. Equation 12 prints a leading
    # minus sign, but the Abstract, Results and Figure 3B give a positive
    # (improving) change, so Emax is entered positive (see the vignette).
    emax <- 4.43
    label("Maximum placebo-corrected percentage change from baseline in KCCQ-TSS (%)") # Wang 2022 Table 2 TSS 'Emax, %' = 4.43
    let50 <- log(4.37)
    label("Log treatment duration giving half of Emax, ET50 (week)") # Wang 2022 Table 2 TSS 'ET50, week' = 4.37

    # Between-study variability on Emax only (Table 2 prints no omega
    # ET50 for TSS). Equations 4 and 6 allow additive or exponential
    # forms; the Figure 3B bands are reproduced by the exponential form
    # with omega read as an SD (vignette).
    eta_study_emax ~ 0.110224 # Wang 2022 Table 2 TSS 'omega Emax' = 0.332 (SD, exponential); variance 0.332^2

    # Residual: additive, divided by sqrt(N / 1000) (Equation 3). Table 2
    # 'epsilon' is the variance sigma^2 of Equation 3 (vignette, residual
    # scale section); the SD at N = 1000 is its square root.
    addSd <- sqrt(0.146)
    label("Additive residual SD for an arm of 1000 participants (%)") # Wang 2022 Table 2 TSS 'epsilon' = 0.146 (variance)
  })

  model({
    # Exponential between-study effect on Emax (Equation 6).
    emaxArm <- emax * exp(eta_study_emax)
    et50 <- exp(let50)

    # Equations 3 and 12; time is treatment duration in weeks.
    kccq_tss_pctcfb <- emaxArm * time / (et50 + time)

    # Arm-size weighting of the residual (Equation 3).
    addSdArm <- addSd * sqrt(1000 / N_ARM)
    kccq_tss_pctcfb ~ add(addSdArm)
  })
}
