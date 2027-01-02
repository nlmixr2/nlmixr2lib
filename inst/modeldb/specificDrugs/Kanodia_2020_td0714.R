Kanodia_2020_td0714 <- function() {
  description <- paste(
    "Dose-response (PD-only) Emax model for the steady-state (day 14)",
    "24 h time-averaged change from time-matched baseline in plasma cyclic",
    "guanosine monophosphate (cGMP; AUEC0-24 / 24) as a function of the",
    "once-daily oral dose of the neprilysin inhibitor TD-0714, in healthy",
    "adult and elderly subjects of a multiple-ascending-dose study",
    "(Kanodia 2020). Hyperbolic Emax on dose with an intercept:",
    "cgmpavgcfb = E0 + Emax * DOSE / (ED50 + DOSE). ED50 is printed in the",
    "paper; E0 and Emax are not printed and were back-solved from the",
    "model-predicted points of Figure 3c given the printed ED50. Typical",
    "value only: the paper reports no between-subject or residual variance.",
    "The model has no time dependence and consumes no dose events; the",
    "dose enters as the DOSE_TD0714_MG covariate."
  )
  reference <- paste(
    "Kanodia J, Lo A, Baldwin RM, Colley K, Zhou K, Bourdet DL.",
    "Safety, Pharmacokinetics, and Pharmacodynamics of TD-0714, a",
    "Novel Potent Neprilysin Inhibitor in Healthy Adult and Elderly",
    "Subjects. Clin Transl Sci. 2020;13(6):1307-1315.",
    "doi:10.1111/cts.12831."
  )
  vignette <- "Kanodia_2020_td0714"
  units <- list(
    time = "day (no time dependence; the output is the day-14 steady-state value)",
    dosing = "mg (once-daily oral TD-0714 dose, entered as the DOSE_TD0714_MG covariate; the model has no dose events)",
    concentration = "plasma cGMP concentration units, change from time-matched baseline averaged over 0-24 h (the Figure 3c axis carries no unit; the human plasma cGMP assay reports ng/mL)"
  )

  covariateData <- list(
    DOSE_TD0714_MG = list(
      description = "Once-daily oral TD-0714 dose of the subject's treatment cohort",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "0 for placebo subjects. Kanodia 2020 MAD cohorts received 10, 50, 100 (non-elderly and elderly) or 200 mg once daily for 14 days; the Emax model of Figure 3c is fitted to the day-14 AUEC0-24 of every subject, placebo included.",
      source_name = "TD-0714 dose (mg)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "19-80 years (non-elderly cohorts 19-54 years; elderly cohort 66-80 years)",
    sex_female_pct = 28,
    race_ethnicity = "White 66%, Black or African American 26%, American Indian or Alaska Native 2%, more than one race 6%; Hispanic or Latino 8%",
    disease_state = "Healthy adult and healthy elderly volunteers",
    dose_range = "Placebo or TD-0714 10, 50, 100 or 200 mg orally once daily for 14 days (100 mg also in an elderly cohort)",
    regions = "Not stated (conducted under the US Code of Federal Regulations)",
    notes = "Kanodia 2020 multiple-ascending-dose study (Supplementary Table S2): 5 cohorts of 10 subjects randomized 4:1 (40 TD-0714, 10 placebo); baseline BMI 19.3-31.9 kg/m^2. Plasma cGMP was sampled on day -1, day 1 and day 14 at 0, 2, 4, 8, 12 and 24 h post dose, reported as change from the time-matched day -1 value, and integrated to AUEC0-24 per subject. The companion single-ascending-dose study (50-600 mg) and the rat PK-PD study are not part of this model."
  )

  paper_specific_compartments <- c("cgmpavgcfb")

  ini({
    e0 <- -0.46
    label("Predicted time-averaged cGMP change from baseline at dose 0 (placebo), E0 (not stated)") # Not printed: back-solved by least squares from the five model-predicted points of Figure 3c (red 'Predicted Fit', digitized -0.45, 2.18, 3.49, 3.76, 3.85 at 0, 10, 50, 100, 200 mg) with ED50 fixed at the printed 6.7 mg
    lemax <- log(4.47)
    label("Maximum dose-driven increase in time-averaged cGMP change from baseline, Emax (not stated)") # Not printed: back-solved jointly with E0 from Figure 3c as above; residuals of the five points <= 0.04
    led50 <- log(6.7)
    label("Once-daily dose giving half-maximal effect, ED50 (mg)") # Results 'Plasma and urine cGMP concentrations': 'effective dose for 50% of the population was estimated to be 6.7 mg (95% confidence interval = 1.17-22.7 mg)'

    addSd <- fixed(0)
    label("Additive residual error; ZERO - not reported in source (not stated)") # not reported: the paper names a nonlinear mixed-effects fit but prints no variance estimate
  })
  model({
    # Emax dose-response model of Figure 3c (Results; Supplementary
    # 'PK-PD Analysis in the SAD and MAD Studies'), hyperbolic (no Hill).
    emax <- exp(lemax)
    ed50 <- exp(led50)
    cgmpavgcfb <- e0 + emax * DOSE_TD0714_MG / (ed50 + DOSE_TD0714_MG)
    cgmpavgcfb ~ add(addSd)
  })
}
