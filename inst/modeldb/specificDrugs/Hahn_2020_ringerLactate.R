Hahn_2020_ringerLactate <- function() {
  description <- paste(
    "Two-volume kinetic (population volume kinetic) model for intravenous",
    "lactated Ringer's solution (25 mL/kg over 30 min) infused just after",
    "induction of general anaesthesia in women undergoing open abdominal",
    "hysterectomy. States are the volume expansions (mL) of the central",
    "(plasma) space Vc and the peripheral interstitial space Vt, plus",
    "cumulative urine; fluid leaves Vc by urinary (k10) and non-urinary (kb)",
    "elimination. The dependent variables are the Hb-derived plasma dilution",
    "and the excreted urine volume. Distribution (k12) and kb are almost",
    "completely interrupted and Vc is 30% smaller during the first 20 min of",
    "the infusion; k21 falls with mean arterial pressure, k10 rises with",
    "plasma BNP and Vc rises with body weight."
  )
  reference <- paste0(
    "Hahn RG, Nemme J. Volume kinetic analysis of fluid retention after ",
    "induction of general anesthesia. BMC Anesthesiol. 2020;20(1):95. ",
    "doi:10.1186/s12871-020-01001-1"
  )
  vignette <- "Hahn_2020_ringerLactate"
  # Rate constants are in 1/min; the dose (infused volume) and the volume
  # states are in mL. The primary observable is the unitless plasma dilution;
  # the concentration slot carries the volume-expansion unit of the states.
  units <- list(time = "min", dosing = "mL", concentration = "mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on Vc, reference 74.8 kg (cohort mean; Results, 'Predictive check and covariates'). Assessed once per patient.",
      source_name = "Body_weight"
    ),
    MEAN_ARTERIAL_PRESSURE = list(
      description = "Mean arterial pressure",
      units = "mmHg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING: recorded at every blood sampling time point",
        "(Methods, 'Covariate analysis'; Additional file 1 column 'MAP').",
        "Power effect on k21, reference 85 mmHg (overall intraoperative mean;",
        "Results and Table 1 'During surgery')."
      ),
      source_name = "MAP"
    ),
    B_TYPE_NATRIURETIC_PEPTIDE = list(
      description = "Plasma B-type (brain) natriuretic peptide concentration",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TIME-VARYING: measured at baseline, after induction and 30, 60 and",
        "90 min after the start of the infusion (Methods; Additional file 1",
        "column 'BNP'). The paper reports ng/L, which equals pg/mL. Values",
        "below the 10 ng/L limit of detection were set to 10. Power effect on",
        "k10, reference 20.9 ng/L (mean of all intraoperative measurements;",
        "Results and Table 1)."
      ),
      source_name = "BNP"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Methods, 'Covariate analysis') but not retained in the final model (Results)."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Screened but not retained in the final model (Results)."
    )
  )

  compartmentData <- list(
    central = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "tissue", verified = TRUE),
    urine = list(analyte = "infused crystalloid fluid", units = "mL", specimen = "urine", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    age_range = "25-55 years (inclusion criterion)",
    age_median = "47 years (mean, SD 5)",
    weight_range = "not reported; mean 75 kg (SD 14)",
    weight_median = "75 kg (mean)",
    sex_female_pct = 100,
    disease_state = "women scheduled for elective open abdominal hysterectomy, free from cardiopulmonary or renal disease, studied under general anaesthesia (propofol induction; sevoflurane N = 13 or propofol N = 12 maintenance)",
    dose_range = "Ringer's lactate 25 mL/kg infused over 30 min at the start of surgery (mean 1869 mL, SD 336); no other fluid and no vasopressors",
    regions = "Latvia (Riga Stradins University)",
    notes = paste(
      "298 time points in 25 operations (Results; Table 1). Dependent",
      "variables: Hb-derived plasma dilution and cumulative urinary",
      "excretion. Fitted in Phoenix NLME 1.3 (FOCE ELS final run, Table 2).",
      "Individual data are in Additional file 1. ISRCTN81005631."
    )
  )

  ini({
    # Structural parameters (Table 3, 'Fixed parameter' rows). Rate constants
    # are printed in 10^-3 1/min and converted to 1/min here.
    lvc <- log(3205)
    label("Central (plasma) fluid space Vc at reference covariates, after the first 20 min (mL)") # Table 3 tvVc = 3205 mL
    lk12 <- log(0.0690)
    label("Distribution rate constant Vc -> Vt, k12, after the first 20 min (1/min)") # Table 3 tvk12 = 69.0 x 10^-3 1/min
    lk21 <- log(0.0935)
    label("Return rate constant Vt -> Vc, k21, at MAP 85 mmHg (1/min)") # Table 3 tvk21 = 93.5 x 10^-3 1/min
    lkel_renal <- log(0.00086)
    label("Urinary elimination rate constant k10 at BNP 20.9 ng/L (1/min)") # Table 3 tvk10 = 0.86 x 10^-3 1/min
    lkel_nonren <- log(0.0158)
    label("Non-urinary elimination rate constant kb, after the first 20 min (1/min)") # Table 3 tvkb = 15.8 x 10^-3 1/min

    # Covariate effects (Table 3, 'Covariate effect' rows; footnote: the three
    # 'Time' covariates are exponential models, the others are power models).
    cov_early_k12 <- -16.5
    label("Exponential effect of the first 20 min of infusion on k12 (unitless)") # Table 3 k12 / 'Time <= 20 min' = -16.5
    cov_early_kel_nonren <- -16.5
    label("Exponential effect of the first 20 min of infusion on kb (unitless)") # Table 3 kb / 'Time <= 20 min' = -16.5
    cov_early_vc <- -0.35
    label("Exponential effect of the first 20 min of infusion on Vc (unitless)") # Table 3 Vc / 'Time <= 20 min' = -0.35
    cov_wt_vc <- 1.49
    label("Power exponent of body weight on Vc, reference 74.8 kg (unitless)") # Table 3 Vc / 'Body weight' = 1.49
    cov_b_type_natriuretic_peptide_kel_renal <- 0.37
    label("Power exponent of plasma BNP on k10, reference 20.9 ng/L (unitless)") # Table 3 k10 / 'BNP' = 0.37
    cov_mean_arterial_pressure_k21 <- -1.47
    label("Power exponent of mean arterial pressure on k21, reference 85 mmHg (unitless)") # Table 3 k21 / 'MAP' = -1.47

    # Inter-individual variability: Phoenix NLME estimated random effects
    # (Methods, 'Covariate analysis' uses the CV% of the inter-individual
    # variability as an inclusion criterion), but no variance is reported. The
    # Table 3 'CV%' column is the relative standard error of each estimate (it
    # equals the half-width of the 95% CI / 1.96 / estimate for every row), not
    # the IIV, so the etas are carried as fixed(0).
    etalvc ~ fixed(0) # IIV not reported (Table 3 'CV%' column is the estimate RSE)
    etalk12 ~ fixed(0) # IIV not reported (Table 3 'CV%' column is the estimate RSE)
    etalk21 ~ fixed(0) # IIV not reported (Table 3 'CV%' column is the estimate RSE)
    etalkel_renal ~ fixed(0) # IIV not reported (Table 3 'CV%' column is the estimate RSE)
    etalkel_nonren ~ fixed(0) # IIV not reported (Table 3 'CV%' column is the estimate RSE)

    # Residual error: neither the error model nor its magnitude is reported.
    # Additive error on both dependent variables follows the Phoenix code of
    # the same group's later volume kinetic analyses; magnitudes fixed(0).
    addSd <- fixed(0)
    label("Additive residual SD on plasma dilution; not reported (fraction)") # not reported in the paper
    addSd_urine_vol <- fixed(0)
    label("Additive residual SD on excreted urine volume; not reported (mL)") # not reported in the paper
  })

  model({
    # 'Time <= 20 min' covariate: 1 during the first 20 min after the start of
    # the infusion and 0 afterwards (Methods, 'Covariate analysis'; Results,
    # 'Predictive check and covariates'; Additional file 1 column 'Time 20').
    # The ODEs run with the early values up to t = 20 either way; the strict
    # '<' makes the 20-min observation use the restored Vc, as the authors'
    # predictive check does (Fig. 2a predicted median about 0.39 at 20 min,
    # where an inclusive switch would give about 0.55).
    # tafd() is the time after the start of the (single) infusion; max(0, .)
    # avoids NA before the first dose.
    early_inf <- 0
    if (max(0, tafd()) < 20) early_inf <- 1

    # Individual parameters (Table 3; exponential models for the 'Time'
    # covariate, power models for body weight, BNP and MAP).
    vc <- exp(lvc + etalvc) *
      exp(cov_early_vc * early_inf) *
      (WT / 74.8)^cov_wt_vc
    k12 <- exp(lk12 + etalk12) * exp(cov_early_k12 * early_inf)
    k21 <- exp(lk21 + etalk21) *
      (MEAN_ARTERIAL_PRESSURE / 85)^cov_mean_arterial_pressure_k21
    k10 <- exp(lkel_renal + etalkel_renal) *
      (B_TYPE_NATRIURETIC_PEPTIDE / 20.9)^cov_b_type_natriuretic_peptide_kel_renal
    kb <- exp(lkel_nonren + etalkel_nonren) *
      exp(cov_early_kel_nonren * early_inf)

    # Two-volume kinetic model (Fig. 1a; Equations 1-2). States are volume
    # expansions above baseline: central = (vc - Vc), peripheral1 = (vt - Vt).
    # Fluid is infused into central (Ro). k10 is the urinary route (collected
    # as urine); kb removes fluid that does not equilibrate with Vc or Vt
    # during the study.
    d/dt(central) <- -k12 * central + k21 * peripheral1 - k10 * central -
      kb * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(urine) <- k10 * central

    # Observation variables.
    # Cc: Hb-derived fractional plasma dilution (vc - Vc)/Vc (Equation 3), i.e.
    # the central volume expansion divided by Vc (unitless) -- not a mass
    # concentration; named Cc because it is the canonical central/vc quantity.
    # urine_vol: cumulative excreted urine volume (mL).
    Cc <- central / vc
    urine_vol <- urine

    Cc ~ add(addSd)
    urine_vol ~ add(addSd_urine_vol)
  })
}
