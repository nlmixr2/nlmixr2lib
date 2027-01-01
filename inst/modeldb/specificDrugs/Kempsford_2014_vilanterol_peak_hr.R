Kempsford_2014_vilanterol_peak_hr <- function() {
  description <- paste0(
    "Linear exposure-response model for inhaled vilanterol (given as ",
    "fluticasone furoate/vilanterol 200/25 or 800/100 ug once daily for 7 ",
    "days): the per-subject maximal postdose heart rate over 0-24 h on day 7 ",
    "as a linear function of the day-7 vilanterol Cmax, in healthy adults of ",
    "a four-way crossover thorough QT study (Kempsford 2014). peak_hr = ",
    "exp(le0 + etale0) * (1 + cov_hr_bl_e0 * exp(etacov_hr_bl_e0) * HR_BL / ",
    "60) + slope * CMAX, with the Table 5 intercept 23.6 beats/min, baseline ",
    "coefficient 1.86 and slope 0.0173 beats/min per pg/mL. The paper does ",
    "not print the form of the baseline term or its reference; the baseline ",
    "ratio form is the one under which the printed values reproduce the ",
    "median line of the published visual predictive check (67.5 beats/min ",
    "at Cmax 0), and 60 beats/min is a rounded reference. The Table 5 ",
    "residual 24.2 is read as a variance (SD 4.92 beats/min) and the two ",
    "variabilities 0.0132 and 0.485 as CVs in %. Placebo periods enter with ",
    "CMAX = 0. No PK layer: CMAX is a data column."
  )
  reference <- paste(
    "Kempsford R, Allen A, Kelly K, Saggu P, Crim C. (2014).",
    "A repeat-dose thorough QT study of inhaled fluticasone",
    "furoate/vilanterol combination in healthy subjects.",
    "Br J Clin Pharmacol 77(3):466-479. doi:10.1111/bcp.12243."
  )
  vignette <- "Kempsford_2014_vilanterol"
  units <- list(
    time = "n/a (one per-subject maximum per treatment period; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CMAX covariate column)",
    concentration = "peak_hr (maximal postdose heart rate over 0-24 h on day 7, beats/min)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Vilanterol maximum plasma concentration at steady state (day 7 of once-daily inhaled fluticasone furoate/vilanterol), one value per subject and treatment period.",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "TOTAL plasma vilanterol, steady-state (day 7) Cmax, observed by",
        "noncompartmental analysis (WinNonlin 5.2) of the day-7 profile, not",
        "model-predicted. Placebo periods were entered as Cmax = 0 pg/mL",
        "(Methods, PK-PD modelling). Kempsford 2014 Table 4 geometric means:",
        "115 pg/mL (200/25 ug) and 527 pg/mL (800/100 ug). Figure S3 plots",
        "values up to about 1030 pg/mL."
      ),
      source_name = "VI Cmax"
    ),
    HR_BL = list(
      description = "Baseline heart rate of the subject before dosing.",
      units = "beats/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "From the triplicate 12-lead ECGs. The paper says only that 'baseline'",
        "entered the intercept as a covariate (Results, PK-PD modelling);",
        "whether it is the subject baseline (day -1 and day 1 predose) or the",
        "period baseline (day 7 predose) is not stated, and its cohort median",
        "is not printed. The model normalises it by a rounded reference of",
        "60 beats/min."
      ),
      source_name = "baseline"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 82L,
    n_studies = 1L,
    age_range = "18-65 years (median 28.0; Table 1, all 85 randomised subjects)",
    weight_range = "mean 68.95 kg (SD 11.22); BMI 18.5-29 kg/m^2 by inclusion",
    sex_female_pct = 42,
    race_ethnicity = c(
      White = 71,
      African_American_or_African = 11,
      Asian_East_or_SouthEast = 5,
      Asian_Central_or_South = 12,
      Other = 2
    ),
    disease_state = "Healthy nonsmoking adults with normal ECG at screening (ventricular rate >= 40 beats/min).",
    dose_range = "Inhaled fluticasone furoate/vilanterol 200/25 ug (therapeutic) and 800/100 ug (supratherapeutic) once daily for 7 days by dry-powder inhaler, and placebo, in a four-way crossover with single-dose oral moxifloxacin 400 mg (moxifloxacin periods not in the PK-PD model).",
    regions = "United Kingdom (single site, Hammersmith Medicines Research).",
    notes = "PK population of 82 subjects (Results, Demographics). Demographics from Table 1 are for all 85 randomised subjects. Each subject contributes one maximal heart rate per inhaled period: placebo (Cmax = 0), 200/25 ug and 800/100 ug."
  )

  paper_specific_compartments <- c("peak_hr")

  ini({
    # Kempsford 2014 Table 5, 'Maximal heart rate' column (NONMEM 7, FOCEI).
    le0 <- log(23.6); label("Intercept of the maximal-heart-rate model (beats/min)") # Table 5 'Intercept' = 23.6 beats min-1 [15.2, 32.0], precision 7.4 CV%
    slope <- 0.0173; label("Slope of maximal heart rate on vilanterol Cmax (beats/min/(pg/mL))") # Table 5 'Slope' = 0.01730 beats min-1 pg-1 ml [0.0150, 0.0200]; Results text 0.0173
    cov_hr_bl_e0 <- 1.86; label("Baseline heart-rate effect on the intercept, as a multiple of the intercept per unit of HR_BL/60 (unitless)") # Table 5 'Baseline covariate effect' = 1.86 [0.839, 2.880]

    # Table 5 'Intersubject variability in intercept (%)' = 0.0132 and
    # 'Intersubject variability in baseline (%)' = 0.485, read as CVs in %:
    # omega^2 = log(1 + CV^2) with CV = 0.000132 and 0.00485.
    etale0 ~ 1.7424e-08
    etacov_hr_bl_e0 ~ 2.35222e-05

    # Table 5 'Residual error' = 24.2 beats min-1 [16.8, 31.6] with
    # 'Precision (CV%)' 492 = 100 * sqrt(24.2): read as a variance, SD =
    # sqrt(24.2).
    addSd <- 4.9193; label("Additive residual SD on maximal heart rate (beats/min)") # sqrt(Table 5 'Residual error' 24.2)
  })

  model({
    # Baseline enters the intercept as a ratio to a reference baseline; the
    # reference is not printed and 60 beats/min is a rounded value. At
    # HR_BL = 60 the intercept is 23.6 * (1 + 1.86) = 67.5 beats/min.
    hr_bl_ref <- 60
    e0 <- exp(le0 + etale0) *
      (1 + cov_hr_bl_e0 * exp(etacov_hr_bl_e0) * HR_BL / hr_bl_ref)

    peak_hr <- e0 + slope * CMAX
    peak_hr ~ add(addSd)
  })
}
