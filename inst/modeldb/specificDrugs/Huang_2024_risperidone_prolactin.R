Huang_2024_risperidone_prolactin <- function() {
  description <- paste(
    "Population pharmacodynamic time-course model of serum prolactin in",
    "Chinese adult inpatients with schizophrenia treated with oral risperidone",
    "3-6 mg/day for 8 weeks (Huang 2024). An ordinary Emax model in time since",
    "the start of treatment, with no drug concentration or dose input:",
    "prolactin rises from its baseline E0 by an absolute Emax, half of which",
    "is reached at a fixed ET50 of 0.1 week. Covariates are course of the",
    "disease, red blood cell count, triglycerides and sex on E0, and body",
    "weight and sex on Emax; E0 and Emax carry exponential IIV."
  )
  reference <- paste(
    "Huang Z, Zhang L, Li Y, Yu Y, Shen Y, Sun X, Lou K, Luo H, Meng Z, Li H,",
    "Wei Y. Population Pharmacodynamic",
    "Models of Risperidone on PANSS Total Scores and Prolactin Levels in",
    "Schizophrenia. Pharmaceuticals (Basel). 2024;17(2):148.",
    "doi:10.3390/ph17020148"
  )
  vignette <- "Huang_2024_risperidone"
  units <- list(
    time = "week",
    dosing = "n/a (no dosing; time is weeks since the start of oral risperidone)",
    concentration = "ng/mL (prolactin)"
  )

  covariateData <- list(
    T_DIAG_SCZ = list(
      description = "Course of the disease: duration of schizophrenia at study entry",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on E0 centred at 5 years, the cohort median (Results",
        "Eq. 5; Table 1 median 5.00, range 0.5-38.0). A longer illness gives",
        "a lower baseline prolactin. Time-fixed."
      ),
      source_name = "CD"
    ),
    RBC = list(
      description = "Red blood cell count",
      units = "10^12 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on E0 centred at 4.5 x 10^12/L, the cohort median",
        "(Results Eq. 5; Figure 3A reference patient). Time-fixed baseline",
        "value assumed (the paper does not say)."
      ),
      source_name = "RBC"
    ),
    TRIG = list(
      description = "Serum triglycerides",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on E0 centred at 0.9 mmol/L, the cohort median",
        "(Results Eq. 5; Figure 3A reference patient). Time-fixed baseline",
        "value assumed."
      ),
      source_name = "TG"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "E0 is multiplied by 1.62^SEXF and Emax by 3.11^SEXF (Results Eqs. 5",
        "and 7, printed as 1.62^Female and 3.11^Female). Figure 3A labels the",
        "rows 'Female on E0' and 'Female on Emax' against a male reference",
        "patient."
      ),
      source_name = "Female"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on Emax centred at 60 kg (Results Eq. 7; Table 1",
        "median 59.3 kg). Time-fixed baseline value assumed."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "year",
      type = "continuous",
      notes = "Screened by stepwise forward inclusion (p < 0.05) and backward elimination (p < 0.01); not retained (Methods 4.3)."
    ),
    LDH = list(
      description = "Serum lactate dehydrogenase",
      units = "U/L",
      type = "continuous",
      notes = "Screened; not retained in the prolactin model (it is retained in the PANSS model)."
    ),
    CALCIUM = list(
      description = "Plasma (serum) total calcium",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened; not retained in the prolactin model (it is retained in the PANSS model)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 144L,
    n_studies = 1L,
    age_range = "18.3-63.4 years",
    age_median = "33.3 years",
    weight_range = "37.0-106.0 kg",
    weight_median = "59.3 kg",
    sex_female_pct = 50.7,
    race_ethnicity = "Chinese (12 sites in China)",
    disease_state = paste(
      "Inpatients with schizophrenia (DSM-IV) and baseline PANSS total score",
      ">= 70; median baseline prolactin 21.6 ng/mL (IQR 10.2-42.6, range",
      "0.596-292); 73 women, 10 of them post-menopausal"
    ),
    dose_range = "Oral risperidone 3-6 mg/day, adjusted for efficacy and tolerance, for 8 weeks",
    regions = "China",
    notes = paste(
      "Risperidone arm of an 8-week randomised, double-blind, double-dummy,",
      "multicentre trial of risperidone versus iloperidone. 144 patients and",
      "531 prolactin concentrations, measured at screening and at the end of",
      "weeks 2, 4 and 8. Plasma risperidone was not measured. NONMEM 7.5,",
      "FOCE with interaction (Table 1; Methods 4.1-4.3)."
    )
  )

  ini({
    # Fixed effects; time in weeks since the start of risperidone
    le0 <- log(15.0); label("Typical baseline prolactin E0, male reference patient (ng/mL)") # Table 3 'E0' = 15.0 (95% CI 11.6, 18.3); Eq. 5
    lt50max <- fixed(log(0.10)); label("Time to half of the maximal prolactin increase ET50 (week)") # Table 3 'ET50' = 0.100 FIX; Eq. 6 (fixed at an empirical value, Discussion)
    lemax <- log(34.0); label("Typical maximal prolactin increase above baseline Emax, male, 60 kg (ng/mL)") # Table 3 'Emax' = 34.0 (28.8, 39.2); Eq. 7

    # Covariate effects
    cov_t_diag_scz_e0 <- -0.162; label("Power exponent of (T_DIAG_SCZ / 5) on E0 (unitless)") # Table 3 'Course of Disease on E0' = -0.162 (-0.257, -0.0675); Eq. 5
    cov_rbc_e0 <- -2.71; label("Power exponent of (RBC / 4.5) on E0 (unitless)") # Table 3 'Red Blood Cells on E0' = -2.71 (-4.38, -1.04); Eq. 5
    cov_trig_e0 <- 0.392; label("Power exponent of (TRIG / 0.9) on E0 (unitless)") # Table 3 'Triglycerides on E0' = 0.392 (0.0685, 0.716); Eq. 5
    cov_sexf_e0 <- 1.62; label("Multiplicative factor on E0 for women vs men (unitless)") # Table 3 'Sex on E0' = 1.62 (1.05, 2.18); Eq. 5 '1.62^Female'
    cov_sexf_emax <- 3.11; label("Multiplicative factor on Emax for women vs men (unitless)") # Table 3 'Sex on Emax' = 3.11 (2.43, 3.78); Eq. 7 '3.11^Female'
    cov_wt_emax <- -0.570; label("Power exponent of (WT / 60) on Emax (unitless)") # Table 3 'Weight on Emax' = -0.570 (-1.03, -0.112); Eq. 7

    # IIV: exponential (Eq. 10). The squared 95% CI bounds of each Table 3
    # percentage average to the squared estimate (E0: (0.563^2 + 0.814^2) / 2 =
    # 0.490 vs 0.700^2 = 0.490), so the percentage is the SD of eta (omega x
    # 100) and variance = (CV / 100)^2.
    etale0 ~ 0.49 # Table 3 IIV 'E0 (%)' 70.0 -> 0.700^2
    etalemax ~ 0.247009 # Table 3 IIV 'Emax (%)' 49.7 -> 0.497^2

    # Mixed residual error Y = IPRED * (1 + epsP) + epsA (Eq. 12)
    propSd <- 0.25; label("Proportional residual error (fraction)") # Table 3 'Proportional Error (%)' = 25.0 (18.5, 29.4)
    addSd <- 6.70; label("Additive residual error (ng/mL)") # Table 3 'Additive Error (ng/mL)' = 6.70 (2.79, 9.06)
  })

  model({
    # Individual parameters (Results Eqs. 5-7)
    e0 <- exp(le0 + etale0) *
      (T_DIAG_SCZ / 5)^cov_t_diag_scz_e0 *
      (RBC / 4.5)^cov_rbc_e0 *
      (TRIG / 0.9)^cov_trig_e0 *
      cov_sexf_e0^SEXF
    t50max <- exp(lt50max)
    emax <- exp(lemax + etalemax) * (WT / 60)^cov_wt_emax * cov_sexf_emax^SEXF

    # Ordinary Emax model in time (Methods Eq. 9); t is weeks since the start
    # of risperidone
    prolactin <- e0 + emax * t / (t50max + t)

    prolactin ~ add(addSd) + prop(propSd)
  })
}
