Wang_2022_sglt2Inhibitors_kccqcss_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage change",
    "from baseline in the Kansas City Cardiomyopathy Questionnaire clinical",
    "summary score (KCCQ-CSS) under the SGLT-2 inhibitors dapagliflozin",
    "10 mg/day and empagliflozin 10 mg/day in adults with heart failure, fitted",
    "in NONMEM 7 to study-arm data from 4 randomised placebo-controlled trials",
    "(Nassif 2021, DAPA-HF, EMPEROR-Preserved, EMPEROR-Reduced). The endpoint is",
    "the drug-arm percentage change minus the placebo-arm percentage change and",
    "follows an Emax-in-time curve kccq_css_pctcfb = Emax * t / (ET50 + t) with",
    "Emax = 3.74 percent and ET50 = 2.23 weeks. Drug identity (dapagliflozin vs",
    "empagliflozin) was screened and not retained, so one curve serves both",
    "drugs. Between-study variability is exponential on Emax (SD 0.525) and",
    "additive on ET50 (SD 1.881 weeks); about 12 percent of simulated arms draw",
    "a non-positive ET50 (see the vignette). The residual error is additive and",
    "weighted by arm size, SD = sqrt(0.185) * sqrt(1000 / N_ARM). The model",
    "simulates study-arm mean trajectories, not individual patients. Companion",
    "models from the same paper: Wang_2022_sglt2Inhibitors_kccqtss_mbma and",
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
    concentration = "percent/percent (kccq_css_pctcfb is the study-arm mean PLACEBO-CORRECTED percentage change from baseline in the KCCQ clinical summary score, drug-arm change minus placebo-arm change; positive = better health status. There is no drug-concentration output.)"
  )

  covariateData <- list(
    N_ARM = list(
      description = "Number of participants behind one arm-level aggregate observation; weights the residual SD by sqrt(1000 / N_ARM).",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "N_ARM = 1000 gives the unweighted residual SD. Wang 2022 Equation 3 divides the residual by sqrt(N_kij / 1000). Taken as the SGLT-2 inhibitor arm size in Wang 2022 Table 1 ('Number of people'): 162 (Nassif 2021), 2,222 (Kosiborod 2020, DAPA-HF), 2,884 (Butler 2022a, EMPEROR-Preserved) and 1,776 (Butler 2021, EMPEROR-Reduced) for the CSS trials.",
      source_name = "N_kij (Wang 2022 Equation 3); 'Number of people' (Table 1)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14047L,
    n_studies = 4L,
    age_range = "arm median or mean age 66.2-71.9 years (Wang 2022 Table 1)",
    weight_range = "not reported",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported; one United States trial and three multinational trials",
    disease_state = "adults with heart failure (reduced or preserved ejection fraction) in randomised placebo-controlled SGLT-2 inhibitor trials reporting the KCCQ clinical summary score; baseline CSS 61.8-71.3 points",
    dose_range = "dapagliflozin 10 mg/day (Nassif 2021, Kosiborod 2020) or empagliflozin 10 mg/day (Butler 2022a, Butler 2021); 12 weeks to 12 months",
    regions = "United States and multinational",
    notes = "Arm-level MBMA. n_subjects sums the drug and placebo arms of the four CSS trials in Wang 2022 Table 1. The modelled quantity is the drug-arm percentage change from baseline minus the placebo-arm one (Equations 1-2); no placebo model was estimated. The whole analysis pooled 14,674 patients from five trials over three KCCQ scores. Drug identity was screened as a covariate on Emax and ET50 and not retained."
  )

  paper_specific_compartments <- c("kccq_css_pctcfb")

  ini({
    # Wang 2022 Table 2 (CSS) and Abstract. Equation 11 prints a leading
    # minus sign, but the Abstract, Results and Figure 3A give a positive
    # (improving) change, so Emax is entered positive (see the vignette).
    emax <- 3.74
    label("Maximum placebo-corrected percentage change from baseline in KCCQ-CSS (%)") # Wang 2022 Table 2 CSS 'Emax, %' = 3.74
    et50 <- 2.23
    label("Treatment duration giving half of Emax, ET50 (week)") # Wang 2022 Table 2 CSS 'ET50, week' = 2.23

    # Between-study variability. Equations 4-7 allow additive or
    # exponential forms without naming the final one; the Figure 3A
    # bands are reproduced only by an exponential effect on Emax and an
    # additive effect on ET50, with both omegas read as SDs (vignette).
    # ET50 stays on the linear scale because its effect is additive.
    eta_study_emax ~ 0.275625 # Wang 2022 Table 2 CSS 'omega Emax' = 0.525 (SD, exponential); variance 0.525^2
    eta_study_et50 ~ 3.538161 # Wang 2022 Table 2 CSS 'omega ET50' = 1.881 weeks (SD, additive); variance 1.881^2

    # Residual: additive, divided by sqrt(N / 1000) (Equation 3). Table 2
    # 'epsilon' is the variance sigma^2 of Equation 3 (vignette, residual
    # scale section); the SD at N = 1000 is its square root.
    addSd <- sqrt(0.185)
    label("Additive residual SD for an arm of 1000 participants (%)") # Wang 2022 Table 2 CSS 'epsilon' = 0.185 (variance)
  })

  model({
    # Exponential between-study effect on Emax (Equation 6) and additive
    # effect on ET50 (Equation 5). An arm drawing et50Arm <= 0 has no
    # physical meaning; the expression is left as published.
    emaxArm <- emax * exp(eta_study_emax)
    et50Arm <- et50 + eta_study_et50

    # Equations 3 and 11; time is treatment duration in weeks.
    kccq_css_pctcfb <- emaxArm * time / (et50Arm + time)

    # Arm-size weighting of the residual (Equation 3).
    addSdArm <- addSd * sqrt(1000 / N_ARM)
    kccq_css_pctcfb ~ add(addSdArm)
  })
}
