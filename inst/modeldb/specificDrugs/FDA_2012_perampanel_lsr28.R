FDA_2012_perampanel_lsr28 <- function() {
  description <- paste0(
    "Exposure-response efficacy model for natural log-transformed 28-day ",
    "seizure frequency (lsr28) during maintenance treatment in adolescents ",
    "and adults (>=12 years) with partial-onset seizures receiving adjunctive ",
    "perampanel in three pooled Phase 3 trials (Studies E2007-G000-304, 305, ",
    "and 306), fitted by the sponsor (Eisai Co.) and reported in the FDA NDA ",
    "202834 Clinical Pharmacology / Pharmacometric Review (2012-10-22, ",
    "Section 4.2, p. 70). Log_e(seizures/28 days) = LSR28_BL + 0.245 * ",
    "CONMED_CLB - 0.368 - 0.000595 * CAV, where LSR28_BL is the baseline ",
    "natural-log 28-day seizure rate, CONMED_CLB indicates concomitant ",
    "clobazam, and CAV is model-predicted average steady-state perampanel ",
    "plasma concentration in ng/mL from modellib('FDA_2012_perampanel') ",
    "(computed as (DOSE_PERAMPANEL_MGD / 24) * 1000 / (CL/F) at Visits 6-8; ",
    "0 for placebo). The review states that additive inter-individual ",
    "variability (ETA2) was included on the concentration slope, but neither ",
    "the ETA2 variance nor any residual error is printed; accordingly, this ",
    "model returns typical-value predictions only (lsr28, change from ",
    "baseline dlsr28, and natural-scale seiz28 = exp(lsr28))."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Fycompa (perampanel) NDA 202834 (ORIG-1), Clinical",
    "Pharmacology Review (Section 4.2 Consult Review: Pharmacometric Review,",
    "p. 70 / PDF p. 62; Sponsor Exposure-Response Analyses), decision date",
    "2012-10-22.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/202834%20perampanel%20clinpharm_prea.pdf.",
    "Upstream exposure metric derived from modellib('FDA_2012_perampanel').",
    sep = " "
  )
  vignette <- "FDA_2012_perampanel"
  units <- list(
    time = "day",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    LSR28_BL = list(
      description = "Observed baseline natural log-transformed 28-day seizure frequency",
      units = "log(seizures per 28 days)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Natural logarithm of baseline partial-onset seizure frequency per",
        "28 days during the pre-randomization phase. Enters with an implicit",
        "unit slope (+1 * LSR28_BL; Section 4.2 p. 70). Table 3 reports",
        "cohort median 11.3 seizures/28 days (range 2.9-4504.0); p. 70",
        "uses 11.33 seizures/28 days (LSR28_BL = log(11.33) = 2.4275) for",
        "typical-subject maintenance predictions."
      ),
      source_name = "Log (seizures frequency/28days of baseline)"
    ),
    CAV = list(
      description = "Model-predicted average steady-state perampanel plasma concentration (Cav,ss)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Derived from the sponsor Phase 3 population PK model",
        "(modellib('FDA_2012_perampanel')) at Visits 6, 7, and 8 as",
        "Cav,ss = (DOSE_PERAMPANEL_MGD / 24) * 1000 / (CL/F) (Section 4.2",
        "p. 70). Set to 0 for placebo. The prose sentence preceding the",
        "equation writes '(in mg/L)', but the equation explicitly writes",
        "'-0.000595 x Cavss(ng/mL)' and the four printed typical predictions",
        "(7.5, 7.2, 6.7, 6.4 seizures/28 days at 73.5, 146.3, 264.2, and",
        "336.5 ng/mL) confirm CAV is in ng/mL."
      ),
      source_name = "Cavss"
    ),
    CONMED_CLB = list(
      description = "Concomitant clobazam indicator; 1 = co-administered, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant clobazam)",
      notes = paste(
        "115 patients in the Phase 3 PK dataset received clobazam (Section",
        "2.4 p. 39). Adds +0.245 to maintenance log 28-day seizure frequency",
        "(Section 4.2 p. 70)."
      ),
      source_name = "CLOB"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1109L,
    n_studies = 3L,
    age_range = "12-76 years",
    age_median = "33.0 years (mean 34.5, SD 13.4)",
    weight_range = "25.0-142.9 kg",
    weight_median = "69.0 kg (mean 71.1, SD 18.2)",
    sex_female_pct = 51.2,
    race_ethnicity = c(
      White = 75.5,
      Asian = 12.0,
      Chinese = 7.7,
      Black = 2.2,
      AmericanIndian_AlaskaNative = 0.4,
      Other = 2.3
    ),
    disease_state = paste(
      "Adolescent and adult patients (>=12 years) with partial-onset",
      "seizures with or without secondarily generalized seizures on 1-3",
      "concomitant antiepileptic drugs"
    ),
    dose_range = "Placebo or 2, 4, 8, or 12 mg oral perampanel once daily at bedtime",
    regions = "Multinational (three pivotal Phase 3 trials: E2007-G000-304, 305, and 306)",
    notes = paste(
      "Pooled Phase 3 exposure-response efficacy analysis (Studies",
      "E2007-G000-304, 305, and 306; FDA NDA 202834 Clinical Pharmacology",
      "Review, Section 4.2 Pharmacometric Review, p. 70 / PDF p. 62).",
      "Table 3 baseline demographics cover N = 1109 patients (770",
      "perampanel-treated plus 339 placebo); baseline seizure frequency",
      "median 11.3 seizures/28 days (range 2.9-4504.0; typical baseline",
      "11.33 seizures/28 days used on p. 70). Median predicted Cav,ss in",
      "the 2, 4, 8, and 12 mg groups were 73.5, 146.3, 264.2, and",
      "336.5 ng/mL."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Fixed-effect parameters from FDA NDA 202834 Clinical Pharmacology
    # Review, Section 4.2 Pharmacometric Review, p. 70 (PDF p. 62):
    #   Log_e(seizures/28d) = Log_e(baseline seizures/28d)
    #                         + 0.245*CLOB - 0.368 - 0.000595*Cavss(ng/mL)
    # Note: the review text states additive IIV (ETA2) was included on
    # the slope, but neither the ETA2 variance nor any residual error
    # is printed in the review, so this model emits typical-value
    # predictions only.
    # ------------------------------------------------------------------
    e0 <- -0.368; label("Maintenance-phase placebo shift on log 28-day seizure frequency (unitless)")              # Section 4.2 p. 70 (PDF p. 62) equation: -0.368
    cov_conmed_clb_e0 <- 0.245; label("Additive shift on log 28-day seizure frequency with concomitant clobazam (unitless)") # Section 4.2 p. 70 (PDF p. 62) equation: +0.245*CLOB
    slope_drug <- -0.000595; label("Linear concentration-effect slope on log 28-day seizure frequency (mL/ng)")   # Section 4.2 p. 70 (PDF p. 62) equation: -0.000595 x Cavss(ng/mL)
  })

  model({
    # Maintenance log 28-day seizure frequency (Section 4.2 p. 70)
    lsr28  <- LSR28_BL + e0 + cov_conmed_clb_e0 * CONMED_CLB + slope_drug * CAV
    dlsr28 <- lsr28 - LSR28_BL
    seiz28 <- exp(lsr28)
  })
}
