Goudie_2015_insulinAspart <- function() {
  description <- paste(
    "Two-compartment subcutaneous absorption model (Hovorka group form) for",
    "insulin aspart delivered by insulin pump (basal infusion plus prandial",
    "boluses) to pregnant women with type 1 diabetes (Goudie 2015). Insulin",
    "passes through two subcutaneous depots in series, each at the fractional",
    "rate 1/tmax, so the plasma insulin peak after a bolus falls at tmax;",
    "plasma insulin is the appearance rate over the weight-normalised",
    "metabolic clearance rate (instantaneous plasma equilibration, no plasma",
    "volume) plus a linear 'residual insulin' term (level at 5 h post-meal and",
    "its rate of change). Final three-level (woman / visit / meal profile)",
    "Bayesian hierarchical model with covariates: typical values per study",
    "and mealtime, gestational age and diabetes duration on tmax, peak bolus",
    "rate, expected total daily dose and multiple boluses on the residual",
    "insulin slope.",
    sep = " "
  )
  reference <- paste(
    "Goudie RJB, Hovorka R, Murphy HR, Lunn D. Rapid model exploration for",
    "complex hierarchical data: application to pharmacokinetics of insulin",
    "aspart. Stat Med. 2015;34(23):3144-3158. doi:10.1002/sim.6536.",
    sep = " "
  )
  vignette <- "Goudie_2015_insulinAspart"
  # Section 3.1.1: tmax in min, MCR in L/kg/min, insulin amounts in U,
  # infusion and bolus rates in mU/min; plasma insulin, a and b in pmol/L.
  units <- list(time = "min", dosing = "U", concentration = "pmol/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters linearly: MCR is a clearance per kg (Section 3.1.1,",
        "Q2 / (tmax x wt x MCR)). Not summarised in Table 1 (BMI 27, SD 3.3,",
        "kg/m2).",
        sep = " "
      ),
      source_name = "wt"
    ),
    STUDY_ASPART_PREGNANCY2 = list(
      description = paste(
        "Study indicator: 1 = study 2 (12 women, two visits in mid gestation",
        "with standardised meals, snacks and exercise: walks and treadmill",
        "sessions, Section 2), 0 = study 1 (10 women studied in early and in",
        "late gestation under sedentary conditions)",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (study 1)",
      notes = paste(
        "Selects the study-stratified typical values (`_study1` / `_study2`",
        "suffixes). Table 1 'Study 1 [baseline study 2]' is coded the other",
        "way round; the study-by-mealtime typical values of Table 2 make the",
        "orientation immaterial.",
        sep = " "
      ),
      source_name = "Study 1 [baseline study 2]"
    ),
    MEAL_BREAKFAST = list(
      description = paste(
        "Mealtime of the concentration profile: 1 = breakfast profile",
        "(06:30-12:00 on day 2), 0 = dinner profile (17:30-23:00 on day 1)",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (dinner)",
      notes = paste(
        "Profile-level. With the study indicator it selects one of the four",
        "Table 2 study/mealtime typical values.",
        sep = " "
      ),
      source_name = "Breakfast [baseline dinner]"
    ),
    T_MEAL = list(
      description = paste(
        "Time of the profile's meal (start of its prandial bolus) on the",
        "model time axis, in minutes after midnight before day 1",
        sep = " "
      ),
      units = "min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sets t_end = T_MEAL + 300 min, the time 5 h post-meal at which the",
        "residual insulin term equals b (Section 3.1.1). Dinner 18:00 on day",
        "1 = 1080 min; breakfast about 07:00 on day 2 = 1860 min (Figure 3).",
        sep = " "
      ),
      source_name = "t_end - 300"
    ),
    EGA = list(
      description = "Maternal gestational age at the visit",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred at the Table 1 mean of 22 weeks (the model standardised and",
        "centred the continuous covariates; Table 2 effects are per week).",
        sep = " "
      ),
      source_name = "Pregnancy gestation"
    ),
    T_DIAG_T1D = list(
      description = "Duration of type 1 diabetes",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred at the Table 1 mean of 18 years.",
      source_name = "Duration of diabetes"
    ),
    INSULIN_BOLUS_PEAK_RATE = list(
      description = "Peak prandial bolus rate of the profile",
      units = "U/h",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred at the Table 1 mean of 9.3 U/h.",
      source_name = "Peak bolus rate"
    ),
    INSULIN_DAILY_DOSE_EXPECTED = list(
      description = "Expected total daily insulin dose",
      units = "U/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Centred at the Table 1 mean of 55 U/day.",
      source_name = "Expected total daily dose"
    ),
    INSULIN_BOLUS_MULTIPLE = list(
      description = paste(
        "1 = more than one insulin bolus was given in the profile, 0 = a",
        "single prandial bolus",
        sep = " "
      ),
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single bolus)",
      notes = "17 of 88 profiles (Table 1).",
      source_name = "Multiple boluses"
    ),
    OCC = list(
      description = "Visit (admission) index within a woman, 1 or 2",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the between-visit random effects '~ ... | OCC' in ini()",
        "(sigma_chi^V of the three-level visit model). Not referenced in",
        "model().",
        sep = " "
      ),
      source_name = "j"
    ),
    MEAL_PROFILE = list(
      description = paste(
        "Meal-profile index within a woman (1-4: visit 1 dinner, visit 1",
        "breakfast, visit 2 dinner, visit 2 breakfast)",
        sep = " "
      ),
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the within-visit random effects '~ ... | MEAL_PROFILE' in",
        "ini() (sigma_theta of the three-level visit model). Not referenced",
        "in model(). rxode2 needs at least two distinct values in the event",
        "table.",
        sep = " "
      ),
      source_name = "k"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Maternal age",
      units = "years",
      type = "continuous",
      notes = "Screened (Table 1, mean 32 SD 4.5); not selected (Figure 5)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened (Table 1, mean 27 SD 3.3); not selected (Figure 5)."
    ),
    HBA1C = list(
      description = "Glycated haemoglobin at booking",
      units = "%",
      type = "continuous",
      notes = "Screened (Table 1, mean 7.1 SD 1.0); not selected (Figure 5)."
    )
  )

  # Within-visit (meal-profile) random effects nest below the visit level
  # (`| MEAL_PROFILE`); their typical values are the study-stratified parameters.
  paper_specific_etas <- c(
    "etalka_profile",
    "etalcl_profile",
    "etarbase_slope_profile",
    "etarbase_profile"
  )

  compartmentData <- list(
    depot = list(
      analyte = "insulin aspart",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "insulin aspart",
      units = "U",
      specimen = "administration site",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 2L,
    age_range = "mean 32 years (SD 4.5)",
    weight_range = "not reported (BMI mean 27, SD 3.3 kg/m^2)",
    sex_female_pct = 100,
    disease_state = paste(
      "Pregnant women with type 1 diabetes on continuous subcutaneous insulin",
      "infusion (diabetes duration mean 18 years, SD 8.6; HbA1c at booking",
      "7.1%, SD 1.0; gestation 12-33 weeks, mean 22)",
      sep = " "
    ),
    dose_range = paste(
      "Insulin aspart by pump: basal infusion median 0.6 (IQR 0.1-1.2) U/h",
      "under closed-loop or conventional control; prandial boluses median 8.9",
      "(IQR 6.5-12) U at dinner (18:00 day 1) and breakfast (day 2), mostly",
      "delivered over 1 min",
      sep = " "
    ),
    regions = "United Kingdom (Cambridge; 5 women recruited at King's College)",
    notes = paste(
      "Two 24-h inpatient studies (2009-2011): study 1, 10 women studied in",
      "early (12-16 weeks) and late (28-32 weeks) gestation; study 2, 12",
      "women studied twice in mid gestation with exercise. 88 meal profiles",
      "(22 women x 2 visits x 2 meals), 82 fitted, 1302 plasma insulin",
      "concentrations (immunochemiluminometric assay). Two-stage OpenBUGS",
      "fit; profile-specific parameters log-normal (tmax, MCR) or normal (a,",
      "b) without correlations.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Typical values: Table 2 'Typical parameters for each study/mealtime
    # combination' (posterior means) at all continuous and binary covariates
    # zero (centred). Stratified by study; the breakfast-vs-dinner contrast
    # within each study is the ratio (tmax, MCR) or difference (a, b) of the
    # printed breakfast and dinner values, so every Table 2 value is
    # reproduced exactly.
    # ------------------------------------------------------------------------
    lka_study1 <- log(1 / 56)
    label("Fractional transfer rate 1/tmax, study 1 dinner (1/min)")
    # Table 2 'Study 1 dinner' tmax = 56 (3.9) min; ka = 1/tmax (Eqs 1-2)
    lka_study2 <- log(1 / 57)
    label("Fractional transfer rate 1/tmax, study 2 dinner (1/min)")
    # Table 2 'Study 2 dinner' tmax = 57 (4.7) min
    cov_meal_breakfast_ka_study1 <- log(56 / 55)
    label("Log ratio of ka at breakfast vs dinner, study 1 (unitless)")
    # Table 2 'Study 1 breakfast' tmax = 55 (3.8) min vs dinner 56
    cov_meal_breakfast_ka_study2 <- log(57 / 41)
    label("Log ratio of ka at breakfast vs dinner, study 2 (unitless)")
    # Table 2 'Study 2 breakfast' tmax = 41 (3.9) min vs dinner 57

    lcl_study1 <- log(0.025)
    label("Metabolic clearance rate MCR per kg, study 1 dinner (L/kg/min)")
    # Table 2 'Study 1 dinner' MCR = 0.025 (0.0021) L/kg/min
    lcl_study2 <- log(0.022)
    label("Metabolic clearance rate MCR per kg, study 2 dinner (L/kg/min)")
    # Table 2 'Study 2 dinner' MCR = 0.022 (0.0025) L/kg/min
    cov_meal_breakfast_cl_study1 <- log(0.025 / 0.025)
    label("Log ratio of MCR at breakfast vs dinner, study 1 (unitless)")
    # Table 2 'Study 1 breakfast' MCR = 0.025 (0.0021), equal to dinner
    cov_meal_breakfast_cl_study2 <- log(0.028 / 0.022)
    label("Log ratio of MCR at breakfast vs dinner, study 2 (unitless)")
    # Table 2 'Study 2 breakfast' MCR = 0.028 (0.0030) vs dinner 0.022

    rbase_slope_study1 <- -0.034
    label("Residual insulin rate of change a, study 1 dinner (pmol/L/min)")
    # Table 2 'Study 1 dinner' a = -0.034 (0.027) pmol/l/min
    rbase_slope_study2 <- -0.047
    label("Residual insulin rate of change a, study 2 dinner (pmol/L/min)")
    # Table 2 'Study 2 dinner' a = -0.047 (0.033) pmol/l/min
    cov_meal_breakfast_rbase_slope_study1 <- -0.029 - (-0.034)
    label("Breakfast minus dinner residual insulin rate of change, study 1 (pmol/L/min)")
    # Table 2 'Study 1 breakfast' a = -0.029 (0.027) vs dinner -0.034
    cov_meal_breakfast_rbase_slope_study2 <- 0.056 - (-0.047)
    label("Breakfast minus dinner residual insulin rate of change, study 2 (pmol/L/min)")
    # Table 2 'Study 2 breakfast' a = 0.056 (0.044) vs dinner -0.047

    rbase_study1 <- 31
    label("Residual insulin concentration b at 5 h post-meal, study 1 dinner (pmol/L)")
    # Table 2 'Study 1 dinner' b = 31 (10) pmol/l
    rbase_study2 <- 30
    label("Residual insulin concentration b at 5 h post-meal, study 2 dinner (pmol/L)")
    # Table 2 'Study 2 dinner' b = 30 (11) pmol/l
    cov_meal_breakfast_rbase_study1 <- 31 - 31
    label("Breakfast minus dinner residual insulin concentration, study 1 (pmol/L)")
    # Table 2 'Study 1 breakfast' b = 31 (10), equal to dinner
    cov_meal_breakfast_rbase_study2 <- 33 - 30
    label("Breakfast minus dinner residual insulin concentration, study 2 (pmol/L)")
    # Table 2 'Study 2 breakfast' b = 33 (12) vs dinner 30

    # ------------------------------------------------------------------------
    # Covariate effects: Table 2 'Effect sizes', the effects shown in bold
    # (posterior inclusion probability > 0.5). tmax effects are percentage
    # changes per unit (log-linear on tmax, so the sign flips on ka); a
    # effects are absolute changes per unit.
    # ------------------------------------------------------------------------
    cov_ega_ka <- -log(1 + 0.017)
    label("Log change in ka per week of gestation (1/week)")
    # Table 2 'Pregnancy gestation (week)' tmax = 1.7 (0.73)% per week
    cov_t_diag_t1d_ka <- -log(1 - 0.011)
    label("Log change in ka per year of diabetes duration (1/year)")
    # Table 2 'Duration of diabetes (year)' tmax = -1.1 (0.64)% per year
    cov_insulin_bolus_peak_rate_rbase_slope <- 0.012
    label("Change in residual insulin rate of change per U/h of peak bolus rate ((pmol/L/min)/(U/h))")
    # Table 2 'Peak bolus rate (U/h)' a = 0.012 (0.0048)
    cov_insulin_daily_dose_expected_rbase_slope <- -0.0027
    label("Change in residual insulin rate of change per U/day of expected total daily dose ((pmol/L/min)/(U/day))")
    # Table 2 'Expected total dose (U/day)' a = -0.0027 (0.0012)
    cov_insulin_bolus_multiple_rbase_slope <- 0.12
    label("Change in residual insulin rate of change with multiple boluses (pmol/L/min)")
    # Table 2 'Multiple boluses' a = 0.12 (0.049)

    # ------------------------------------------------------------------------
    # Variance components of the three-level (visit) model with covariates:
    # Figure 6 top row, fourth bar of each panel (bar labels = variance x
    # 1e3 for log tmax and log MCR, x 1e4 for a, x 1e-2 for b). Between-woman
    # = sigma_psi^2, between-visit = sigma_chi^V^2, within-visit (profile) =
    # sigma_theta^2. The log tmax variance is carried on log ka (same
    # variance, opposite sign of the eta).
    # ------------------------------------------------------------------------
    etalka ~ 0.013 # Figure 6 log tmax, three-level (visit) with covariates, 'Between woman' label 13 (x 1e3)
    etalcl ~ 0.020 # Figure 6 log MCR, 'Between woman' label 20 (x 1e3)
    etarbase_slope ~ 0.00048 # Figure 6 a, 'Between woman' label 4.8 (x 1e4)
    etarbase ~ 420 # Figure 6 b, 'Between woman' label 4.2 (x 1e-2)

    etaiov_lka ~ 0.033 | OCC # Figure 6 log tmax, 'Between visit' label 33 (x 1e3)
    etaiov_lcl ~ 0.035 | OCC # Figure 6 log MCR, 'Between visit' label 35 (x 1e3)
    etaiov_rbase_slope ~ 0.00087 | OCC # Figure 6 a, 'Between visit' label 8.7 (x 1e4)
    etaiov_rbase ~ 1900 | OCC # Figure 6 b, 'Between visit' label 19 (x 1e-2)

    etalka_profile ~ 0.026 | MEAL_PROFILE # Figure 6 log tmax, 'Residual' (within-visit) label 26 (x 1e3)
    etalcl_profile ~ 0.022 | MEAL_PROFILE # Figure 6 log MCR, 'Residual' label 22 (x 1e3)
    etarbase_slope_profile ~ 0.0051 | MEAL_PROFILE # Figure 6 a, 'Residual' label 51 (x 1e4)
    etarbase_profile ~ 100 | MEAL_PROFILE # Figure 6 b, 'Residual' label 1.0 (x 1e-2)

    # Section 3.1.2: sigma^2 = kappa^2 + lambda^2 mu^2 with profile-specific
    # kappa and lambda treated as nuisance parameters and never summarised;
    # the combined form is kept with both SDs fixed to zero.
    addSd <- fixed(0)
    label("Additive residual error, not reported (pmol/L)")
    propSd <- fixed(0)
    label("Proportional residual error, not reported (fraction)")
  })

  model({
    st2 <- STUDY_ASPART_PREGNANCY2 # 1 = study 2, 0 = study 1
    st1 <- 1 - STUDY_ASPART_PREGNANCY2
    bf <- MEAL_BREAKFAST

    # Study/mealtime typical values (Table 2, top block)
    lka_sm <- st1 * (lka_study1 + bf * cov_meal_breakfast_ka_study1) +
      st2 * (lka_study2 + bf * cov_meal_breakfast_ka_study2)
    lcl_sm <- st1 * (lcl_study1 + bf * cov_meal_breakfast_cl_study1) +
      st2 * (lcl_study2 + bf * cov_meal_breakfast_cl_study2)
    rbase_slope_sm <- st1 * (rbase_slope_study1 + bf * cov_meal_breakfast_rbase_slope_study1) +
      st2 * (rbase_slope_study2 + bf * cov_meal_breakfast_rbase_slope_study2)
    rbase_sm <- st1 * (rbase_study1 + bf * cov_meal_breakfast_rbase_study1) +
      st2 * (rbase_study2 + bf * cov_meal_breakfast_rbase_study2)

    # Individual (profile-specific) parameters: log-normal tmax and MCR,
    # normal a and b (Section 3.2), centred covariates (Table 1 means).
    ka <- exp(lka_sm + cov_ega_ka * (EGA - 22) + cov_t_diag_t1d_ka * (T_DIAG_T1D - 18) +
      etalka + etaiov_lka + etalka_profile)
    tmax <- 1 / ka
    mcr <- exp(lcl_sm + etalcl + etaiov_lcl + etalcl_profile)
    cl <- mcr * WT
    rbase_slope <- rbase_slope_sm +
      cov_insulin_bolus_peak_rate_rbase_slope * (INSULIN_BOLUS_PEAK_RATE - 9.3) +
      cov_insulin_daily_dose_expected_rbase_slope * (INSULIN_DAILY_DOSE_EXPECTED - 55) +
      cov_insulin_bolus_multiple_rbase_slope * INSULIN_BOLUS_MULTIPLE +
      etarbase_slope + etaiov_rbase_slope + etarbase_slope_profile
    rbase <- rbase_sm + etarbase + etaiov_rbase + etarbase_profile

    # Eqs 1-2: basal infusion and boluses enter Q1 (depot), which drains to
    # Q2 (transit1) at 1/tmax; Q2 drains to plasma at 1/tmax.
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- ka * depot - ka * transit1

    # Section 3.1.1 regression function:
    #   mu = Q2 / (tmax x wt x MCR) + a (t - t_end) + b, t_end = 5 h post-meal.
    # Q2 / tmax is the plasma appearance rate (U/min); x 1000 gives mU/min, /
    # cl (L/min) mU/L, x 6 pmol/L (1 mU/L = 6 pmol/L, the Hovorka group's
    # conversion; the paper does not print it).
    tend <- T_MEAL + 300
    Cc <- 6 * 1000 * ka * transit1 / cl + rbase_slope * (time - tend) + rbase
    Cc ~ add(addSd) + prop(propSd)
  })
}
