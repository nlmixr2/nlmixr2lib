Wang_2026_progesterone <- function() {
  description <- "Two-compartment population PK model for subcutaneous aqueous progesterone (25 mg single dose) in healthy Chinese postmenopausal women, with first-order absorption after a lag time, first-order elimination, a power effect of height on CL/F, power effects of body weight on the peripheral volume V2/F and the intercompartmental clearance CL2/F, and a formulation effect on relative bioavailability (GenSci070 test vs Lubion reference) from a two-period crossover bioequivalence study (n = 50)."
  reference <- paste(
    "Wang L, Tang J, Zhou S, Zhao T, Ding Y, Gao W, Zhu X, Shao F.",
    "Development of a Population Pharmacokinetic Model for Aqueous Progesterone",
    "in Chinese Postmenopausal Women: Integrating Machine Learning for Covariate Screening.",
    "Eur J Drug Metab Pharmacokinet. 2026. doi:10.1007/s13318-026-01048-4.",
    sep = " "
  )
  vignette <- "Wang_2026_progesterone"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "progesterone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "progesterone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "progesterone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    HT = list(
      description = "Body height at baseline.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F normalised to the population median 156 cm (Online Resource 1 Eq. 1 and the final-model equation for (CL/F)i; Table 1 median 156 cm, range 145-166 cm).",
      source_name = "Height"
    ),
    WT = list(
      description = "Body weight at baseline.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL2/F and V2/F normalised to 56 kg (Online Resource 1 final-model equations; Table 1 median 55.9 kg, range 45.0-74.3 kg).",
      source_name = "Weight"
    ),
    FORM_PROGESTERONE_GENSCI070 = list(
      description = "Product indicator: 1 = GenSci070 aqueous progesterone 25 mg test injection, 0 = Lubion 25 mg reference injection.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Lubion reference product, Frel = 1 fixed).",
      notes = "Time-varying within subject in the two-period crossover: set per dose record. Relative bioavailability of GenSci070 = exp(-0.0461) = 0.9549 (Table 2 'Form x Frel'; Online Resource 1 Eq. 3).",
      source_name = "Form"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    n_observations = 1393L,
    age_range = "46-64 years",
    age_median = "52 years",
    height_range = "145-166 cm",
    height_median = "156 cm",
    weight_range = "45.0-74.3 kg",
    weight_median = "55.9 kg",
    bmi_range = "19.4-29.8 kg/m^2",
    sex_female_pct = 100,
    race_ethnicity = c(Chinese = 100),
    disease_state = "Healthy postmenopausal women (at least 12 months since the last menstrual period).",
    dose_range = "Single 25 mg subcutaneous injection of GenSci070 or Lubion in each of two crossover periods (14-day washout).",
    regions = "China",
    notes = "Open-label, single-dose, two-period crossover bioequivalence study CTR20221233 (Wang 2026 Methods; Table 1). Sampling pre-dose and 0.25-96 h post-dose. Baseline ALT median 15 IU/L (9-46); AST median 19 IU/L (14-34)."
  )

  ini({
    # Structural parameters: Wang 2026 Table 2 'Final model' (Phoenix NLME
    # FOCE-ELS); typical subject 156 cm, 56 kg, Lubion reference product.
    lka <- log(2.02); label("Absorption rate constant Ka (1/h)") # Table 2 Ka = 2.02 1/h (RSE 7.9%)
    lcl <- log(79.2); label("Apparent clearance CL/F at 156 cm height (L/h)") # Table 2 CL/F = 79.2 L/h (RSE 1.8%)
    lvc <- log(307); label("Apparent central volume V/F (L)") # Table 2 V/F = 307 L (RSE 4.2%)
    lq <- log(203); label("Apparent intercompartmental clearance CL2/F at 56 kg (L/h)") # Table 2 CL2/F = 203 L/h (RSE 7.5%)
    lvp <- log(676); label("Apparent peripheral volume V2/F at 56 kg (L)") # Table 2 V2/F = 676 L (RSE 3.3%)
    ltlag <- log(0.139); label("Absorption lag time Tlag (h)") # Table 2 Tlag = 0.139 h (RSE 5.0%)
    lfdepot <- fixed(log(1)); label("Relative bioavailability of the Lubion reference product (unitless)") # Table 2 Frel = 1 (fixed)

    # Covariate effects: Table 2; equations in Online Resource 1 Eq. 1-3.
    cov_form_progesterone_gensci070_fdepot <- -0.0461; label("Log relative bioavailability of GenSci070 vs Lubion (unitless)") # Table 2 'Form x Frel' = -0.0461 (RSE 28.2%); Frel = exp(-0.0461) = 0.9549
    cov_wt_vp <- 1.36; label("Power exponent of body weight on V2/F (unitless)") # Table 2 'Weight x V2' = 1.36 (RSE 15.9%)
    cov_wt_q <- 2.45; label("Power exponent of body weight on CL2/F (unitless)") # Table 2 'Weight x CL2' = 2.45 (RSE 23.7%)
    cov_ht_cl <- 2.26; label("Power exponent of height on CL/F (unitless)") # Table 2 'Height x CL' = 2.26 (RSE 21.6%)

    # IIV: Table 2 omega^2 values (variances, log-normal, diagonal OMEGA).
    # IIV on V/F was fixed to zero (Results, Model Evaluation) and is omitted.
    etalka ~ 0.231 # Table 2 omega2 Ka = 0.231 (RSE 19.6%, shrinkage 7.4%)
    etalcl ~ 0.0131 # Table 2 omega2 CL = 0.0131 (RSE 27.7%, shrinkage 5.7%)
    etalq ~ 0.253 # Table 2 omega2 CL2 = 0.253 (RSE 25%, shrinkage 5.9%)
    etalvp ~ 0.0385 # Table 2 omega2 V2 = 0.0385 (RSE 24.4%, shrinkage 7.8%)
    etaltlag ~ 0.0355 # Table 2 omega2 Tlag = 0.0355 (RSE 33.3%, shrinkage 31.2%)

    # Residual error: Table 2 sigma_prop = 0.196 (proportional SD).
    propSd <- 0.196; label("Proportional residual error (fraction)") # Table 2 sigma prop = 0.196 (RSE 2.9%)
  })

  model({
    # Online Resource 1 final-model equations (Supplementary Figure 1).
    ka <- exp(lka + etalka)
    cl <- exp(lcl + cov_ht_cl * log(HT / 156) + etalcl)
    vc <- exp(lvc)
    q <- exp(lq + cov_wt_q * log(WT / 56) + etalq)
    vp <- exp(lvp + cov_wt_vp * log(WT / 56) + etalvp)
    tlag <- exp(ltlag + etaltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Online Resource 1 Eq. 3: Frel = 1 for Lubion, exp(theta) for GenSci070.
    f(depot) <- exp(lfdepot + cov_form_progesterone_gensci070_fdepot * FORM_PROGESTERONE_GENSCI070)
    alag(depot) <- tlag

    # Dose in mg and volume in L give mg/L; x 1000 reports ug/L as in the paper.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
