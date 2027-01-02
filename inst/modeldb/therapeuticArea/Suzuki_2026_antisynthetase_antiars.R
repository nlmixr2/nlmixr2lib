Suzuki_2026_antisynthetase_antiars <- function() {
  description <- paste(
    "Longitudinal log-linear (mono-exponential) model of the serum",
    "anti-aminoacyl-tRNA synthetase (anti-ARS) autoantibody titer",
    "(MESACUP anti-ARS ELISA, index) in treated adults with antisynthetase",
    "syndrome (Suzuki 2026). Linear mixed-effects model of the",
    "log-transformed titer with group (multiple vs isolated organ",
    "involvement), time since the first measurement (days) and their",
    "interaction as fixed effects: log(titer) = intercept + shift(MOI) +",
    "(slope + slope shift(MOI)) * t. The titer falls by about 0.10% per day",
    "with isolated organ involvement and about 0.03% per day with multiple",
    "organ involvement. Treatment (glucocorticoids, tacrolimus and other",
    "immunosuppressants, chosen by the physician) is not an input of the",
    "model. The random patient-intercept variance and the residual variance",
    "are not reported, so the model has no random effects or residual error",
    "and simulates the typical (population-marginal) trajectory only."
  )
  reference <- paste(
    "Suzuki T, Yamaji M, Harada H. An Exploratory Analysis of Antibody",
    "Dynamics in Isolated Organ Involvement of Antisynthetase Syndrome: A",
    "Single-Center Experience. ACR Open Rheumatol. 2026;8:e90079.",
    "doi:10.1002/acr2.90079."
  )
  vignette <- "Suzuki_2026_antisynthetase_antiars"

  # Serum anti-ARS autoantibody titer. Spelled like the registered
  # `antipla2r`, with `anti` joined to the antigen.
  paper_specific_compartments <- c("antiars")

  units <- list(
    time = "day",
    dosing = "(none; immunosuppressive treatment is not an input of the model)",
    concentration = "index (the output antiars is the MESACUP anti-ARS ELISA titer, not a drug concentration)"
  )

  compartmentData <- list(
    antiars = list(
      analyte = "anti-aminoacyl-tRNA synthetase (anti-ARS) IgG autoantibodies (Jo-1, PL-7, PL-12, EJ and KS, measured collectively)",
      units = "index",
      specimen = "serum",
      assay = "MESACUP anti-ARS test (MBL), ELISA; positive at >= 25 index",
      verified = TRUE
    )
  )

  covariateData <- list(
    DIS_ANTISYNTHETASE_MULTIORGAN = list(
      description = "Antisynthetase syndrome with multiple organ involvement (MOI) at diagnosis: 1 = two or more of the four organ domains (interstitial lung disease, arthritis, characteristic rash such as mechanic's hands, myositis) involved; 0 = isolated organ involvement (IOI), exactly one domain involved",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Suzuki 2026 Methods 'Group stratification': organ involvement is",
        "classified at diagnosis and is time-fixed per patient. The",
        "reference category is isolated organ involvement, the 'MOI group'",
        "row of Table 2 being the shift for multiple organ involvement. In",
        "the modelled treated subset (n = 17) 6 of the 7 IOI patients had",
        "interstitial lung disease alone (nonspecific interstitial",
        "pneumonia, with pleuritis in one) and 1 had organizing pneumonia."
      ),
      source_name = "group (IOI vs MOI); Table 2 row 'MOI group'"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at diagnosis",
      units = "years",
      type = "continuous",
      notes = "Reported by group in Table 1 but not a term of the linear mixed-effects model (Methods 'Statistical analyses')."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Reported by group in Table 1 but not a term of the linear mixed-effects model."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "mean 55.9 and 65.9 years in the two groups of the full cohort; Table 1 and the Results text disagree on which group is older",
    sex_female_pct = 65.2,
    race_ethnicity = "Japanese (single centre in Japan; not reported by race)",
    disease_state = paste(
      "Antisynthetase syndrome (anti-ARS antibody positive with at least",
      "one of interstitial lung disease, arthritis, characteristic rash or",
      "myositis), treated, with serial anti-ARS antibody measurements:",
      "7 with isolated organ involvement and 10 with multiple organ",
      "involvement."
    ),
    dose_range = paste(
      "No protocol dosing. Glucocorticoids (steroid pulse in 6 of 12 IOI",
      "and 4 of 11 MOI patients), tacrolimus (most patients), and in the",
      "MOI group also mycophenolate mofetil, cyclosporine, azathioprine,",
      "intravenous cyclophosphamide and rituximab (Table 1)."
    ),
    regions = "Japan (Mitsui Memorial Hospital)",
    notes = paste(
      "Retrospective single-centre cohort, 2014-2024: 23 patients (12 IOI,",
      "11 MOI), of whom the 17 treated patients with longitudinal antibody",
      "data (7 IOI, 10 MOI) enter the mixed-effects model. Median follow-up",
      "15.8 months (IOI) and 63.1 months (MOI); median interval between",
      "antibody measurements 126 days (IOI) and 84 days (MOI). Female sex",
      "is 15 of 23 (65.2%) in the full cohort (Table 1); the modelled",
      "subset is not tabulated separately."
    )
  )

  ini({
    # Suzuki 2026 Table 2: linear mixed-effects model of log-transformed
    # anti-ARS titer, fixed effects group, time (days) and group x time,
    # random patient intercept. Fitted in Python 3.10. The random-intercept
    # variance and the residual variance are not reported.
    lrbase <- 3.8170; label("Log typical anti-ARS titer at the first measurement, isolated organ involvement, titer in index (unitless)") # Table 2, 'Intercept' = 3.8170 (SE 0.3443, 95% CI 3.1421 to 4.4919)
    cov_dis_antisynthetase_multiorgan_lrbase <- 1.0079; label("Shift in log typical anti-ARS titer at the first measurement for multiple organ involvement, titer in index (unitless)") # Table 2, 'MOI group' = 1.0079 (SE 0.4433, 95% CI 0.1390 to 1.8767)
    slope_time <- -0.0010; label("Slope of log anti-ARS titer with time, isolated organ involvement (1/day)") # Table 2, 'Time, days' = -0.0010 (SE 0.0003, 95% CI -0.0016 to -0.0004)
    cov_dis_antisynthetase_multiorgan_slope_time <- 0.0007; label("Shift in the slope of log anti-ARS titer with time for multiple organ involvement (1/day)") # Table 2, 'MOI x time' = 0.0007 (SE 0.0003, 95% CI 0.0001 to 0.0013)
  })
  model({
    # Group-specific intercept and slope (Table 2; reference = isolated
    # organ involvement).
    lantiars0 <- lrbase + cov_dis_antisynthetase_multiorgan_lrbase * DIS_ANTISYNTHETASE_MULTIORGAN
    slope <- slope_time + cov_dis_antisynthetase_multiorgan_slope_time * DIS_ANTISYNTHETASE_MULTIORGAN

    # t = days since the first anti-ARS measurement (Supplementary Figure 2
    # x-axis 'Days', every trajectory starting at 0). Natural log: an
    # intercept of 3.8170 back-transforms to 45.5 index, inside the observed
    # titer range, where log10 would give 6,561 index.
    antiars <- exp(lantiars0 + slope * t)
  })
}
