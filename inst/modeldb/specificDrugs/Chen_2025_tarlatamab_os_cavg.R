Chen_2025_tarlatamab_os_cavg <- function() {
  description <- paste(
    "Univariate Cox proportional-hazards exposure-efficacy model for",
    "OVERALL SURVIVAL versus the natural log of the Cavg, first cycle",
    "(CAV, ng/mL) in adults with previously treated small cell lung",
    "cancer receiving tarlatamab, pooled from DeLLphi-300 and",
    "DeLLphi-301 (Chen 2025, n = 377; Eq. E). The hazard ratio is 0.849",
    "per unit increase in log(CAV), so the log relative hazard is",
    "log(0.849) * log(CAV). Outputs lhr and hr only: a Cox fit leaves",
    "the baseline hazard unspecified and the paper prints none. There",
    "is no PK layer and no ODE. One of 21 models in the",
    "Chen_2025_tarlatamab_* family."
  )
  reference <- paste(
    "Chen P-W, Minocha M, Kong S, Jiang T, Anderson ES, Parkes A, Martinez P,",
    "Houk BE, Lin C-W. Tarlatamab Exposure-Efficacy and Exposure-Safety",
    "Relationships to Inform Dose Selection in Patients with Small Cell Lung",
    "Cancer. Clin Cancer Res. 2025;31(22):4688-4697.",
    "doi:10.1158/1078-0432.CCR-25-2134. PMCID PMC12616239.",
    "Hazard ratio from Supplemental Table 1 (OS row)."
  )
  vignette <- "Chen_2025_tarlatamab_exposure_response"
  units <- list(
    time = "n/a (time-invariant relative hazard under proportional hazards)",
    dosing = "n/a (no dose events; exposure enters as a data column)",
    concentration = "hr (relative hazard of death, unitless) and lhr (its natural log); no survival probability is returned"
  )

  covariateData <- list(
    CAV = list(
      description = "Model-predicted average serum tarlatamab concentration over the first treatment cycle (Cavg, first cycle)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data; this model has no PK layer. Chen 2025 Methods:",
        "derived for each patient from the tarlatamab population PK model",
        "of Kong et al. (Clin Pharmacokinet 2025;64:729-41,",
        "doi:10.1007/s40262-025-01499-z) using the actual dosing records.",
        "The paper does not state whether the concentration is total or",
        "free tarlatamab. Enters on the NATURAL-LOG scale (Supplemental",
        "Tables 1-3 footnote: the exposure metric was evaluated as its",
        "logarithm). Because only log(CAV) enters, the hazard RATIO between",
        "two patients does not depend on the concentration unit. Units are",
        "ng/mL, the units of the EC50 / IC50 rows of Supplemental Tables",
        "1-3; Figure 6 plots the same metric in ug/mL. Figure 6 quartile",
        "medians (safety set, n = 412): 0.0616, 0.865, 4.35 and 9.23 ug/mL",
        "(61.6, 865, 4350 and 9230 ng/mL); quartile ranges 0.000185-0.615,",
        "0.615-1.12, 1.12-6.94 and 6.94-15 ug/mL."
      ),
      source_name = "Cavg, first cycle"
    )
  )

  covariatesDataExcluded <- list(
    TUMSZ = list(
      description = "Baseline sum of target lesion diameters",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Retained by the stepwise multivariate OS analysis (Chen 2025",
        "Supplemental Table 4: 'Estimated coefficient 1.00, Standard error",
        "0.000851, P-value 0.00000835'), on top of the Cavg, first cycle",
        "effect. Not encoded: the printed 1.00 is a hazard ratio rounded to",
        "three figures rather than a log-hazard coefficient (a Wald z",
        "recovered from the printed P and SE gives a log-hazard of about",
        "+0.0038 per mm), and the paper does not print the refitted",
        "exposure coefficient of that multivariate model, so the two",
        "coefficients would come from different fits. The covariate was",
        "screened only for the Cavg, first cycle models. See the vignette",
        "Assumptions and deviations."
      ),
      source_name = "Sum of target lesions diameter at baseline"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 377L,
    n_studies = 2L,
    age_range = "32-82 years (median 63)",
    weight_range = "35-149 kg (median 73)",
    sex_female_pct = 36.2,
    race_ethnicity = c(White = 69.4, Asian = 24.3, Black = 1.9, Other = 4.4),
    disease_state = "Small cell lung cancer that progressed or recurred after at least one platinum-based regimen (DeLLphi-300) or after two or more prior lines (DeLLphi-301)",
    dose_range = "Tarlatamab IV 0.003-100 mg every 2 weeks and 200 mg every 3 weeks (DeLLphi-300 dose exploration, including one-step, two-step and extended-infusion cycle-1 regimens); 10 or 100 mg every 2 weeks (DeLLphi-301)",
    regions = "Multinational",
    notes = paste(
      "Efficacy analysis set (Figure 1); Figure 5 shows the Kaplan-Meier",
      "curves by Cavg, first cycle quartile. Pooled DeLLphi-300 (phase I,",
      "n = 195) and DeLLphi-301 (phase II, n = 217) patients who received",
      "at least one dose of tarlatamab monotherapy and had at least one",
      "post-dose concentration (Chen 2025 Table 1 and Figure 1). Table 1",
      "(n = 412): 64% male; 10.0% ADA-positive at any time; median",
      "baseline sum of target lesion diameters 97 mm (11-643; 61",
      "missing); 26% brain and 40% liver metastases at screening; 67%",
      "prior PD-1/PD-L1 therapy; prior anticancer therapies 1 (13%), 2",
      "(53%), 3 (18%), > 3 (15%)."
    )
  )

  ini({
    # Chen 2025 Supplemental Table 1, OS row: 'HR: Hazard ratio using
    # Cavg, first cycle as a predictor' = 0.849 (SE 0.0287, 95% CI [0.794,
    # 0.907]); the footnote states the metric was evaluated as its
    # logarithm. A Cox model estimates on the log-hazard scale, so the
    # coefficient is log(0.849) = -0.16370. NO BASELINE HAZARD IS ENCODED:
    # a Cox regression leaves h0(t) unspecified, so it is a quantity the
    # fit never produced rather than an unreported parameter.
    cov_cav_haz <- log(0.849); label("Log hazard ratio for death per natural-log unit of Cavg, first cycle (unitless)") # Supplemental Table 1 OS 'HR' 0.849, SE 0.0287, 95% CI [0.794, 0.907]
  })

  model({
    # Relative hazard against a patient with CAV = 1 ng/mL. Only
    # ratios of hr between two exposures are meaningful; the subject
    # hazard is h0(t) * hr for any baseline h0(t) the user supplies.
    lhr <- cov_cav_haz * log(CAV)
    hr <- exp(lhr)
  })
}
