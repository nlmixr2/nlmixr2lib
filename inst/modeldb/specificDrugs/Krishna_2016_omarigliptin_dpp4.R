Krishna_2016_omarigliptin_dpp4 <- function() {
  description <- paste(
    "Direct-effect sigmoid Imax (three-parameter Hill) model relating the",
    "time-matched omarigliptin plasma concentration to the baseline-adjusted",
    "percent inhibition of plasma dipeptidyl peptidase-4 (DPP-4) activity in",
    "healthy male subjects after single oral doses of omarigliptin 0.5-400 mg",
    "(Krishna 2016, first-in-human single ascending dose study):",
    "dpp4_inhibition = Imax * C^gamma / (IC50^gamma + C^gamma) with",
    "Imax = 96.8%, IC50 = 2.5 nM and gamma = 1.1. There is no baseline term",
    "(inhibition is zero at zero concentration). The between-subject random",
    "effects of the population fit and its residual error are not reported;",
    "the residual SD is fixed to zero, so the model returns typical-value",
    "predictions. PD-only model: the omarigliptin plasma concentration is",
    "supplied as the time-varying covariate CP_OMARIGLIPTIN_NM (nmol/L);",
    "placebo records carry 0. The companion concentration-QTcF model from",
    "the same study is Krishna_2016_omarigliptin_QTcF.",
    sep = " "
  )

  reference <- paste(
    "Krishna R, Addy C, Tatosian D, Glasgow XS, Gendrano IN 3rd, Robberechts",
    "M, Haazen W, de Hoon JN, Depre M, Martucci A, Peng JZ, Johnson-Levonas AO,",
    "Wagner JA,",
    "Stoch SA. Pharmacokinetics and pharmacodynamics of omarigliptin, a",
    "once-weekly dipeptidyl peptidase-4 (DPP-4) inhibitor, after single and",
    "multiple doses in healthy subjects. J Clin Pharmacol.",
    "2016;56(12):1528-1537. doi:10.1002/jcph.773. PMCID: PMC5111764.",
    sep = " "
  )

  vignette <- "Krishna_2016_omarigliptin"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by an external omarigliptin plasma-concentration covariate)",
    concentration = "(observation dpp4_inhibition is the baseline-adjusted percent inhibition of plasma DPP-4 activity, %; driving covariate CP_OMARIGLIPTIN_NM is in nmol/L)"
  )

  covariateData <- list(
    CP_OMARIGLIPTIN_NM = list(
      description = "Instantaneous omarigliptin (parent) plasma concentration at the time of each DPP-4 activity sample, supplied as a time-varying covariate from observed plasma samples or an upstream PK source.",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying per event row. Drives the sigmoid Imax term directly; IC50 is reported in nM (Krishna 2016 Results 'Pharmacodynamics'), so no in-model unit rescaling is required.",
        "In Krishna 2016 this was the time-matched observed plasma concentration (LC-MS/MS, LLOQ 1.0 ng/mL; Methods 'Pharmacokinetics').",
        "Placebo records carry 0 (Figure 2B plots placebo samples at zero concentration).",
        "Observed single-dose geometric mean Cmax ranged from 6.5 nM (0.5 mg) to 9290 nM (400 mg) (Table 1)."
      ),
      source_name = "omarigliptin plasma concentration (nM)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "19-45 years (inclusion criterion)",
    weight_range = "59-106 kg (inclusion criterion)",
    sex_female_pct = 0,
    disease_state = "Healthy, normoglycemic, nonobese (BMI 18-30 kg/m^2) nonsmoking men with creatinine clearance of at least 80 mL/min.",
    dose_range = paste(
      "Single oral doses of omarigliptin 0.5, 1.5, 5, 12.5, 25, 50, 100,",
      "200 and 400 mg fasted (alternating panels A and B, 6 active and 2",
      "placebo per period), and 10 mg fasted and after a high-fat breakfast",
      "(panel C); placebo records enter at zero concentration."
    ),
    regions = "Belgium",
    notes = paste(
      "Study 1 of Krishna 2016: double-blind, randomized, placebo-controlled, alternating-panel rising single-dose first-in-human study at SGS Life Science Services, Antwerpen (Methods 'Study design').",
      "Figure 2B pools every single-dose panel, including the 10 mg fed period, against the time-matched concentration.",
      "Fitted as a population three-parameter Emax model in SAS 9.3 (Methods 'DPP-4 Activity and PK-PD Analysis').",
      "The paper reports no baseline demographics beyond the inclusion criteria; age and weight are the inclusion ranges.",
      "Study 2 (multiple once-weekly doses of 10-100 mg, n = 32) is not part of the Figure 2B fit."
    )
  )

  # Percent inhibition of plasma DPP-4 activity, the PD observation of this
  # paper. Declared here rather than registered: it is the first gliptin
  # model to use the spelled-out name.
  paper_specific_compartments <- c("dpp4_inhibition")

  ini({
    # Krishna 2016 Results 'Pharmacodynamics' (PK/PD relationship, Figure 2B):
    # 'an Emax value of 96.8% inhibition (SE 0.2), a half-maximal inhibitory
    # concentration (IC50) value of 2.5 nM (SE 0.05), and a Hill slope
    # gamma = 1.1 (SE 0.03)'. Model form: Methods 'DPP-4 Activity and PK-PD
    # Analysis', 'population-based 3-parameter Emax model ... with parameters
    # Emax, IC50, and Hill slope gamma'.
    limax <- log(96.8)
    label("Maximal inhibition of plasma DPP-4 activity, Emax (%)") # Results: Emax 96.8% inhibition (SE 0.2)
    lic50 <- log(2.5)
    label("Omarigliptin plasma concentration giving half-maximal DPP-4 inhibition, IC50 (nmol/L)") # Results: IC50 2.5 nM (SE 0.05)
    hill <- 1.1
    label("Hill coefficient of the DPP-4 inhibition concentration-response curve (unitless)") # Results: Hill slope gamma 1.1 (SE 0.03)

    # The population fit's random effects and residual variance are not
    # reported, so the residual SD is zero and the model is typical-value.
    addSd <- fixed(0)
    label("Additive residual error SD on DPP-4 inhibition; zero because the source does not report it (%)")
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)

    dpp4_inhibition <- imax * CP_OMARIGLIPTIN_NM^hill /
      (ic50^hill + CP_OMARIGLIPTIN_NM^hill)
    dpp4_inhibition ~ add(addSd)
  })
}
