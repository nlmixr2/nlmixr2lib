Mitchell_2022_dabigatran_ECT <- function() {
  description <- paste(
    "Pediatric direct concentration-effect pharmacodynamic model relating",
    "total dabigatran plasma concentration (after alkaline cleavage of the",
    "acyl-glucuronide) to the ecarin clotting time (ECT) in children treated",
    "for venous thromboembolism (Mitchell 2022, combined data from five",
    "pediatric trials). ECT rises linearly with dabigatran concentration as",
    "a fold-increase from baseline (Supplementary Table S2, Figure 3), on",
    "average a 0.73% change per ng/mL for a 9-year-old reference child, with",
    "the slope varying with age by a power model. The mean baseline ECT is",
    "higher in children younger than an estimated 5.8-month breakpoint. Sex",
    "was screened and not retained. Only this PD layer is reproduced: the",
    "paper develops no PK model and drives the response with observed total",
    "dabigatran plasma concentration, supplied here by the user as the",
    "time-varying covariate CP_DABIGATRAN_NGML (ng/mL, e.g. the Cc output of",
    "a dabigatran popPK model such as modellib('Yang_2024_dabigatran')).",
    sep = " "
  )
  reference <- paste(
    "Mitchell LG, Brandao LR, Albisetti M, Biss T, Male C, Prins M,",
    "Saracco P, Gropper S, Reilly PA, Brueckmann M, Halton J, on behalf of",
    "the DIVERSITY and 1160.106 Study Investigators.",
    "Anticoagulant Effects of Dabigatran on Coagulation Laboratory",
    "Parameters in Pediatric Patients: Combined Data from Five Pediatric",
    "Clinical Trials. Thromb Haemost. 2022;122(12):2099-2109.",
    "doi:10.1055/s-0042-1744542. PD parameters from Supplementary Table S2",
    "(final ECT model).",
    sep = " "
  )
  vignette <- "Mitchell_2022_dabigatran"

  paper_specific_etas <- c("etalslope")

  paper_specific_parameters <- c(
    "dlbase"
  )

  units <- list(
    time = "h",
    dosing = "(not applicable; total dabigatran plasma concentration is supplied as the CP_DABIGATRAN_NGML covariate, not as a dose record)",
    concentration = "ng/mL (total dabigatran via CP_DABIGATRAN_NGML); the PD output ECT is in seconds"
  )

  covariateData <- list(
    CP_DABIGATRAN_NGML = list(
      description = "Instantaneous total dabigatran plasma concentration (parent plus acyl-glucuronide after alkaline cleavage), ng/mL, supplied as the time-varying driver of the linear ECT equation",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mitchell 2022 Methods ('plasma concentrations of total dabigatran",
        "[after alkaline cleavage of glucuronide conjugates] were obtained by",
        "HPLC tandem mass spectrometry'). This is TOTAL (not unbound) dabigatran",
        "and the unit is ng/mL, so it is distinct from CONC_DABIGATRAN_UNBOUND_UM (the",
        "unbound sum dabigatran in umol/L used by Fuhr_2020_dabigatran.R).",
        "Downstream users supply it from a dabigatran popPK model (e.g. the Cc of",
        "Yang_2024_dabigatran.R or Liesenfeld_2013_dabigatran.R) or from measured",
        "total concentrations. Set to 0 at baseline / pre-dose, which returns ECT",
        "to its baseline value."
      ),
      source_name = "total dabigatran plasma concentration (Mitchell 2022 Methods; Figure 3 x-axis 'Dabigatran concentration (ng/mL)')"
    ),
    AGE = list(
      description = "Age at the observation (years); drives the baseline ECT step at the 5.8-month breakpoint and the ECT slope power model (9-year reference)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mitchell 2022 Supplement: age in months was used in the final model.",
        "Two age effects for ECT: (1) the baseline step below an estimated 5.8-",
        "month breakpoint (= 5.8/12 = 0.483 years), with mean baseline ECT 39.9 s",
        "for children younger than 5.8 months versus 36.4 s for older children",
        "(Supplementary Table S2); (2) a power model on the slope referenced to a",
        "9-year-old child (slope-age effect -0.063). The reference age of 9 years",
        "equals 108 months, so (AGE_years/9) = (AGE_months/108). Time-varying:",
        "time-dependent covariates (body weight, age) used the actual value at",
        "the time of the observation. AGE must be > 0 (log(AGE/9) is used)."
      ),
      source_name = "Age, y / Age, mo (Mitchell 2022 Tables 1-2, Supplementary Table S2)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened on baseline and drug-effect parameters by the stepwise covariate model and not retained for ECT (Mitchell 2022 Methods, Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 357L,
    n_observations = 2929L,
    n_studies = 5L,
    age_range = "birth to <18 years (median 14.5 years; youngest group median 0.2 years)",
    weight_range = "3.7-132 kg",
    sex_female_pct = NA_real_,
    race_ethnicity = "Predominantly Caucasian; few Asian and Black patients (Mitchell 2022 Results; exact proportions not tabulated).",
    disease_state = "Children with venous thromboembolism treated with oral dabigatran etexilate (capsules, pellets, or oral solution) under an age- and weight-based dosing algorithm.",
    dose_range = "Age- and weight-based dabigatran etexilate dosing algorithm (DIVERSITY first dose 1.71 mg/kg [80% of the weight-adjusted adult dose] then 2.14 mg/kg); one dose adjustment allowed if the plasma concentration was <50 or >=250 ng/mL.",
    regions = "Five pediatric trials (NCT02223260, NCT01083732, NCT00844415, DIVERSITY/NCT01895777, NCT02197416), conducted August 2009 to November 2019.",
    notes = paste(
      "The ECT analysis comprised 2,929 ECT measurements from 357 children",
      "(Mitchell 2022 Table 1). The model refines the prior Maas et al. 2013",
      "(reference 16) pediatric linear ECT model. Fit in NONMEM 7.3.0. Age group",
      "median baseline ECT: 0 to <6 mo 40.3 s, 6 mo to <2 y 35.6 s, 2 to <12 y",
      "34.3 s, 12 to <18 y 34.9 s (Table 2). For ECT the slope parameter",
      "describes the drug effect in a 9-year-old reference patient (Supplementary",
      "Table S2 footnote)."
    )
  )

  ini({
    # -------------------------------------------------------------------
    # Pediatric ECT linear model (Mitchell 2022 Supplementary Table S2,
    # Figure 3 'ECT fold increase'):
    #
    #   slope_i  = slope9 * (AGE/9)^slope_age
    #   ECT      = baseline * (1 + slope_i * C)
    #
    # with C = total dabigatran plasma concentration (ng/mL), slope9 the
    # fractional change per ng/mL for a 9-year-old (0.0073 = 0.73% per
    # ng/mL), and slope_age the power exponent on age (reference 9 years).
    # 'baseline' is 36.4 s for age >= 5.8 months and 39.9 s for age < 5.8
    # months. Confirmed against Figure 3 at C = 600 ng/mL: a 3-month-old
    # reaches 1 + 0.0073*(0.25/9)^-0.063 * 600 = 6.49 and an 18-year-old
    # 1 + 0.0073*(18/9)^-0.063 * 600 = 5.19, as plotted (younger steeper).
    # -------------------------------------------------------------------
    lrbase <- log(36.4)
    label("Log baseline ECT for age >= 5.8 months (s)") # Table S2 'Baseline, s' 36.4 (RSE 1.13%)
    dlbase <- log(39.9 / 36.4)
    label("Log fold increase in baseline ECT for age < 5.8 months (unitless)") # Table S2 'Baseline < 5.8 mo, s' 39.9 (RSE 3.90%) vs 36.4
    lslope <- log(0.0073)
    label("Log fractional ECT slope per ng/mL dabigatran for a 9-year-old (1/(ng/mL))") # Table S2 'Slope, ng/mL^-1' 0.0073 (RSE 3.01%)
    slope_age <- -0.063
    label("Power exponent for the age effect on the ECT slope, reference 9 years (unitless)") # Table S2 'Slope-age effect' -0.063 (RSE 26.1%)

    # -------------------------------------------------------------------
    # Inter-individual variability (Mitchell 2022 Supplementary Table S2),
    # omega block between baseline and slope. omega^2 = log(1 + CV^2),
    # covariance = corr * omega_baseline * omega_slope:
    #   baseline CV 0.199 -> omega^2 = log(1 + 0.199^2) = 0.038835
    #   slope    CV 0.450 -> omega^2 = log(1 + 0.450^2) = 0.184411
    #   corr -0.888        -> cov = -0.888 * 0.197065 * 0.429431 = -0.075163
    # -------------------------------------------------------------------
    etalrbase + etalslope ~ c(
      0.038835, # Table S2 'IIV baseline, CV' 0.199 (RSE 11.2%)
      -0.075163, # Table S2 'Correlation' -0.888 (RSE 13.7%)
      0.184411 # Table S2 'IIV slope, CV' 0.450 (RSE 15.7%)
    )

    # -------------------------------------------------------------------
    # Residual error: proportional on ECT (Mitchell 2022 Supplementary
    # Table S2 'Prop RUV, CV' 0.114).
    # -------------------------------------------------------------------
    propSd <- 0.114
    label("Proportional residual error on ECT (fraction)") # Table S2 'Prop RUV, CV' 0.114 (RSE 6.26%)
  })

  model({
    # 1. Total dabigatran plasma concentration (ng/mL), supplied by the
    #    user. Direct effect (no effect compartment).
    conc <- CP_DABIGATRAN_NGML

    # 2. Baseline ECT with the age < 5.8-month step (5.8/12 = 0.483 y).
    infant <- (AGE < 5.8 / 12)
    rbase <- exp(lrbase + infant * dlbase + etalrbase)

    # 3. ECT slope with the age power model (reference 9 years); the eta
    #    on slope applies on the log scale after the age effect.
    slope <- exp(lslope + slope_age * log(AGE / 9) + etalslope)

    # 4. ECT linear fold-increase from baseline (Supplementary Table S2).
    ECT <- rbase * (1 + slope * conc)
    ECT ~ prop(propSd)
  })
}
