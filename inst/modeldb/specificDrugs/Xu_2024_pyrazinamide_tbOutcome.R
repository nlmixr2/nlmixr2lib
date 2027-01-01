Xu_2024_pyrazinamide_tbOutcome <- function() {
  description <- paste(
    "Weibull parametric time-to-event exposure-efficacy model for the time",
    "to a tuberculosis-related unfavorable outcome (treatment failure or",
    "relapse) in participants with drug-susceptible pulmonary tuberculosis",
    "on the 6-month control regimen (isoniazid, rifampicin, pyrazinamide,",
    "ethambutol) of TBTC Study 31 / ACTG A5349 (Xu 2024, primary analysis).",
    "The Weibull scale (labelled 'baseline hazard' by the authors) falls with",
    "the individual steady-state pyrazinamide AUC (power, centred at",
    "323 mg*h/L) and with the baseline Xpert MTB/RIF cycle threshold",
    "(exponential, centred at 17.1 cycles), and rises with age (linear,",
    "centred at 30 years). Time is in days from randomization. No PK layer:",
    "the pyrazinamide AUC enters as a covariate column (see",
    "modellib('Xu_2024_pyrazinamide')). No random effects or residual error.",
    sep = " "
  )
  reference <- paste(
    "Xu AY, Velasquez GE, Zhang N, Chang VK, Phillips PPJ, Nahid P, Dorman SE,",
    "Kurbatova EV, Whitworth WC, Sizemore E, Bryant K, Carr W, Brown NE,",
    "Engle ML, Nhung NV, Nsubuga P, Diacon A, Dooley KE, Chaisson RE,",
    "Swindells S, Savic RM.",
    "Pyrazinamide Safety, Efficacy, and Dosing for Treating Drug-Susceptible",
    "Pulmonary Tuberculosis: A Phase 3, Randomized Controlled Clinical Trial.",
    "Am J Respir Crit Care Med. 2024;210(11):1358-1369.",
    "doi:10.1164/rccm.202401-0165OC.",
    "Estimates from data supplement Table E2 (primary analysis); hazard",
    "function from supplement EQ1-EQ2; covariate centring values checked",
    "against Table E3.",
    sep = " "
  )
  vignette <- "Xu_2024_pyrazinamide"
  units <- list(
    time = "day (from randomization; inferred, see vignette)",
    dosing = "n/a (no dose events; exposure enters as the AUC_PYRAZINAMIDE covariate column)",
    concentration = "sur (probability of remaining free of a TB-related unfavorable outcome, 0-1)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of a TB-related unfavorable outcome",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_PYRAZINAMIDE = list(
      description = "Individual steady-state pyrazinamide plasma AUC over the 24 h dosing interval (AUCss), from the companion population PK model.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Empirical-Bayes AUCss from the final S31/A5349 population PK model",
        "(Table E2 footnote), i.e. F * DOSE / CL for the subject; can be",
        "computed from modellib('Xu_2024_pyrazinamide'). Power effect on the",
        "Weibull scale centred at the population median, 323 mg*h/L (control",
        "arm primary-analysis median in Table E4; Table E3's 25th / 75th",
        "percentile effects, +17% at 269 and -15% at 389 mg*h/L, back-solve to",
        "the same median)."
      ),
      source_name = "Pyrazinamide AUCss"
    ),
    XPERT_CYCLE_THRESHOLD_BL = list(
      description = "Baseline (pre-treatment) Xpert MTB/RIF cycle threshold of the sputum sample.",
      units = "cycles",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Inverse to bacillary burden: a LOWER cycle threshold means a higher",
        "Mycobacterium tuberculosis load, so the negative coefficient means",
        "more bacteria -> higher hazard. Exponential effect on the Weibull",
        "scale centred at the median 17.1 cycles (control arm, Table E4;",
        "Table E3: +20% at 14.9 and -19% at 19.6 cycles, consistent with",
        "17.1). Cepheid Xpert MTB/RIF assay."
      ),
      source_name = "Xpert MTB/RIF cycle threshold"
    ),
    AGE = list(
      description = "Age at baseline.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear effect on the Weibull scale centred at 30 years. The paper",
        "does not print the efficacy-population median age; Table E4 gives",
        "31 years for the control arm safety population, but Table E3's",
        "quantitative effects (+31% at 41 years, -17% at 24 years) are",
        "reproduced only with a centre of 30 years (31 would give +28% /",
        "-20%). See the vignette's Assumptions and deviations."
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 731L,
    n_studies = 1L,
    age_range = "13-77 years",
    age_median = "31 years",
    weight_range = "40-122 kg",
    weight_median = "53 kg",
    sex_female_pct = 29,
    race_ethnicity = c(Black = 72, Asian = 12, `Mixed/multiracial` = 15, White = 1.6),
    disease_state = "Drug-susceptible pulmonary tuberculosis; 6-month control regimen.",
    dose_range = "Pyrazinamide 1000, 1500 or 2000 mg once daily by weight band for 8 weeks, fasting, with isoniazid, rifampicin and ethambutol (then 16 weeks of isoniazid and rifampicin).",
    regions = "International multicentre trial; 74% of control-arm participants at sub-Saharan African sites.",
    notes = paste(
      "Control-arm primary-analysis population with pyrazinamide PK",
      "(Table E4, n = 731); the efficacy analysis used the microbiologically",
      "eligible (modified intention-to-treat) subset of it, whose exact size",
      "is not printed. Outcome: two consecutive positive cultures on or after",
      "week 17, last culture positive when not seen at month 12, or clinical",
      "TB recurrence with treatment re-initiation, over 12 months of",
      "follow-up after randomization. The Weibull hazard was selected over",
      "exponential, Gompertz, log-logistic and surge hazards; NONMEM, first",
      "order method. In the 4-month rifapentine regimens pyrazinamide AUC did",
      "not improve the efficacy model, so this model applies to the control",
      "regimen only."
    )
  )

  ini({
    # Xu 2024 data supplement Table E2, 'Primary analysis' column. Hazard
    # EQ1: h = lambda * beta * (lambda * t)^(beta - 1); survival EQ2:
    # S = exp(-H). The authors label lambda 'Baseline hazard' and list the
    # covariate effects 'on baseline hazard', i.e. on lambda.
    lhaz_rate <- log(10^-3.29); label("Weibull scale lambda at the covariate medians (1/day)") # Table E2: Baseline hazard = 10^-3.29 (RSE 7.5%)
    lhaz_shape <- log(2.46); label("Weibull shape beta (unitless)") # Table E2: Shape = 2.46 (RSE 30.0%)

    # Covariate effects on lambda (Table E2 footnotes give the functional
    # forms: power, exponential and linear, centred at population medians).
    cov_auc_haz <- -0.87; label("Power exponent of pyrazinamide AUCss / 323 on lambda (unitless)") # Table E2: Pyrazinamide exposure = -0.87 (RSE 62.3%), power relationship
    cov_ct_xpert_haz <- -0.083; label("Exponential effect on lambda per Xpert MTB/RIF cycle threshold unit (unitless)") # Table E2: Xpert MTB/RIF cycle threshold = -0.083 (RSE 49.5%), exponential relationship
    cov_age_haz <- 0.028; label("Linear effect of age on lambda, per year above 30 (1/year)") # Table E2: Age = 0.028 (RSE 63.5%), linear relationship
  })

  model({
    haz_rate <- exp(lhaz_rate) *
      (AUC_PYRAZINAMIDE / 323)^cov_auc_haz *
      exp(cov_ct_xpert_haz * (XPERT_CYCLE_THRESHOLD_BL - 17.1)) *
      (1 + cov_age_haz * (AGE - 30))
    haz_shape <- exp(lhaz_shape)

    # Weibull hazard (supplement EQ1). t is time since randomization in days.
    hazard <- haz_rate * haz_shape * (haz_rate * t)^(haz_shape - 1)
    d/dt(cumhaz) <- hazard
    sur <- exp(-cumhaz)
  })
}
