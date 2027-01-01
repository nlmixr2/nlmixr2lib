Kempsford_2014_vilanterol_peak_qtcf <- function() {
  description <- paste0(
    "Linear exposure-response model for inhaled vilanterol (given as ",
    "fluticasone furoate/vilanterol 200/25 or 800/100 ug once daily for 7 ",
    "days): the per-subject maximal postdose QTcF (Fridericia) over 0-24 h on ",
    "day 7 as a linear function of the day-7 vilanterol Cmax, in healthy ",
    "adults of a four-way crossover thorough QT study (Kempsford 2014). ",
    "peak_qtcf = exp(le0 + etale0) * (1 + cov_qtc_bl_e0 * QTC_BL / 400) + ",
    "slope * CMAX, with the Table 5 intercept 74.6 ms, baseline coefficient ",
    "4.53 and slope 0.00751 ms per pg/mL. The paper does not print the form ",
    "of the baseline term or its reference; the baseline ratio form is the ",
    "one under which the printed values reproduce the median line of the ",
    "published visual predictive check (412.5 ms at Cmax 0), and 400 ms is ",
    "a rounded reference. The Table 5 residual 50.7 is read as a variance in ",
    "ms^2 (SD 7.12 ms) and the intercept variability 0.446 as a CV in %. ",
    "Placebo periods enter with CMAX = 0. No PK layer: CMAX is a data column."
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
    concentration = "peak_qtcf (maximal postdose QTcF over 0-24 h on day 7, ms)"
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
    QTC_BL = list(
      description = "Baseline QTcF (Fridericia correction) of the subject before dosing.",
      units = "ms",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fridericia-corrected (QTcF = QT / RR^(1/3)). The paper says only that",
        "'baseline' entered the intercept as a covariate (Results, PK-PD",
        "modelling); whether it is the subject baseline (day -1 and day 1",
        "predose) or the period baseline (day 7 predose) is not stated, and",
        "its cohort median is not printed. The model normalises it by a",
        "rounded reference of 400 ms."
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
    disease_state = "Healthy nonsmoking adults with normal ECG at screening (mean QTcF < 450 ms).",
    dose_range = "Inhaled fluticasone furoate/vilanterol 200/25 ug (therapeutic) and 800/100 ug (supratherapeutic) once daily for 7 days by dry-powder inhaler, and placebo, in a four-way crossover with single-dose oral moxifloxacin 400 mg (moxifloxacin periods not in the PK-PD model).",
    regions = "United Kingdom (single site, Hammersmith Medicines Research).",
    notes = "PK population of 82 subjects (Results, Demographics). Demographics from Table 1 are for all 85 randomised subjects. Each subject contributes one maximal QTcF per inhaled period: placebo (Cmax = 0), 200/25 ug and 800/100 ug."
  )

  paper_specific_compartments <- c("peak_qtcf")

  ini({
    # Kempsford 2014 Table 5, 'Maximal QTcF' column (NONMEM 7, FOCEI).
    le0 <- log(74.6); label("Intercept of the maximal-QTcF model (ms)") # Table 5 'Intercept' = 74.6 ms [40.1, 109.0], precision 23.6 CV%
    slope <- 0.00751; label("Slope of maximal QTcF on vilanterol Cmax (ms/(pg/mL))") # Table 5 'Slope' = 0.00751 ms pg-1 ml [0.0040, 0.0110]; also Results text
    cov_qtc_bl_e0 <- 4.53; label("Baseline QTcF effect on the intercept, as a multiple of the intercept per unit of QTC_BL/400 (unitless)") # Table 5 'Baseline covariate effect' = 4.53 [1.98, 7.08]

    # Table 5 'Intersubject variability in intercept (%)' = 0.446, read as a
    # CV of 0.446 %: omega^2 = log(1 + 0.00446^2). 'Intersubject variability
    # in baseline (%)' is 'NC' (not calculated), so no second random effect.
    etale0 ~ 1.98898e-05

    # Table 5 'Residual error' = 50.7 ms [39.2, 62.2] with 'Precision (CV%)'
    # 712 = 100 * sqrt(50.7): read as a variance in ms^2, SD = sqrt(50.7).
    addSd <- 7.1204; label("Additive residual SD on maximal QTcF (ms)") # sqrt(Table 5 'Residual error' 50.7)
  })

  model({
    # Baseline enters the intercept as a ratio to a reference baseline; the
    # reference is not printed and 400 ms is a rounded value. At
    # QTC_BL = 400 the intercept is 74.6 * (1 + 4.53) = 412.5 ms.
    qtc_bl_ref <- 400
    e0 <- exp(le0 + etale0) * (1 + cov_qtc_bl_e0 * QTC_BL / qtc_bl_ref)

    peak_qtcf <- e0 + slope * CMAX
    peak_qtcf ~ add(addSd)
  })
}
