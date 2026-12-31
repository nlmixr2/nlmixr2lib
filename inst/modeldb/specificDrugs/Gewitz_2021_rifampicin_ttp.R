Gewitz_2021_rifampicin_ttp <- function() {
  description <- "Empirical shifted-logistic model of the longitudinal MGIT liquid-culture time to positivity (TTP) in adults with smear-positive pulmonary tuberculosis given rifampicin 10 mg/kg (with isoniazid, pyrazinamide and ethambutol) during the 8-week intensive phase of TB Trials Consortium Studies 29 and 29X (Gewitz 2021, rifampicin final model). TTP rises from a pre-treatment baseline towards a maximum along a logistic curve in time on treatment; the maximum is a modelling artefact of the 44-day culture limit, above which observations were treated as right-censored (M3). Covariates: chest-radiograph extent of disease and baseline sputum smear grade on the maximum; baseline cough on the time to half-maximum. Exponential IIV on the logistic rate and the time to half-maximum; proportional residual error. A $PRED regression on time with no exposure term (rifampicin exposure was not measured), no differential equations and no dosing events."
  reference <- paste(
    "Gewitz AD, Solans BP, Mac Kenzie WR, Heilig C, Whitworth WC, Johnson JL,",
    "Nsubuga P, Dorman S, Weiner M, Savic RM. Longitudinal model-based",
    "biomarker analysis of exposure-response relationships in adults with",
    "pulmonary tuberculosis. Antimicrob Agents Chemother.",
    "2021;65(10):e0179420. doi:10.1128/AAC.01794-20.",
    "Structure from Supplementary Table 1 (shifted logistic); final estimates",
    "from Table 2.",
    sep = " "
  )
  vignette <- "Gewitz_2021_tb_ttp"
  units <- list(
    time = "week",
    dosing = "mg",
    concentration = "day (ttp, MGIT time to positivity); no drug concentration"
  )

  # No d/dt() states: ttp is the algebraic prediction (canonical output in
  # data-raw/registers/compartments/).

  covariateData <- list(
    CHEST_XRAY_EXTENT_LIMITED = list(
      description = "Limited extent of disease on the baseline chest radiograph (1 = lesions involve less than one quarter of the lung area, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (moderate extent, 25-49% of the lung, the most common level)",
      notes = "Table 2 'radiographic extent 1' (limited), multiplies the maximum TTP by 1.725. Mutually exclusive with CHEST_XRAY_EXTENT_EXTENSIVE; both 0 is moderate extent (Table 2 '2 (ref)'). Table 1 footnote c defines the three levels.",
      source_name = "radiographic extent (1 = limited)"
    ),
    CHEST_XRAY_EXTENT_EXTENSIVE = list(
      description = "Extensive disease on the baseline chest radiograph (1 = lesions involve half or more of the lung area, 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (moderate extent, 25-49% of the lung, the most common level)",
      notes = "Table 2 'radiographic extent 3' (extensive), multiplies the maximum TTP by 0.666.",
      source_name = "radiographic extent (3 = extensive)"
    ),
    SPUTUM_SMEAR_LOW = list(
      description = "Low baseline sputum acid-fast-bacillus smear grade (1 = negative or 1+, paucibacillary; 0 = 3+ or 4+)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (smear grade 3+ or 4+, the most common level)",
      notes = "Table 2 'Maximum: smear grade, 1+ or 0' multiplies the maximum TTP by 1.801. Grades combined as in the paper's Figure S1 (high = 4+ and 3+; low = negative and 1+); Table 1 lists no 2+ category.",
      source_name = "sputum AFB smear grade"
    ),
    COUGH_NONPRODUCTIVE = list(
      description = "Non-productive cough before treatment (1 = non-productive cough, 0 = productive or no cough)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (productive cough, the most common level)",
      notes = "Table 2 'Time shift: productive cough, Nonproductive cough' multiplies the time to half-maximum by 0.784. Mutually exclusive with COUGH_NONE; both 0 is productive cough.",
      source_name = "cough before treatment"
    ),
    COUGH_NONE = list(
      description = "No cough before treatment (1 = no cough, 0 = productive or non-productive cough)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (productive cough, the most common level)",
      notes = "Table 2 'Time shift: productive cough, No cough' multiplies the time to half-maximum by 0.560.",
      source_name = "cough before treatment"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "year",
      type = "continuous",
      notes = "Tested in the stepwise covariate search (Methods 'Structural models') but not retained."
    ),
    SEXF = list(
      description = "Biological sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Tested, not retained."
    ),
    WT = list(description = "Body weight", units = "kg", type = "continuous", notes = "Tested, not retained."),
    BMI = list(description = "Body mass index", units = "kg/m^2", type = "continuous", notes = "Tested, not retained."),
    HIV_POS = list(
      description = "HIV-positive (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = "Tested, not retained."
    ),
    RACE_BLACK = list(
      description = "Black race (1 = yes)",
      units = "(binary)",
      type = "binary",
      notes = "Race was tested, not retained."
    ),
    LUNG_CAVITY = list(
      description = "Cavitation on the baseline chest radiograph",
      units = "(binary)",
      type = "binary",
      notes = "The paper tested the summed diameter of all cavities (none, < 4 cm, >= 4 cm; Table 1); not retained (Discussion)."
    ),
    KARNOFSKY = list(
      description = "Karnofsky performance score",
      units = "(score)",
      type = "continuous",
      notes = "Tested, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 254L,
    n_studies = 2L,
    age_range = "18.2-77.9 years (median 32.9)",
    weight_range = "40.4-130 kg (median 55.0)",
    sex_female_pct = 35,
    race_ethnicity = c(Black = 59, White = 25, Asian = 12, Other = 0.4, `Not reported` = 4),
    disease_state = "Smear-positive, culture-confirmed pulmonary tuberculosis sensitive to isoniazid, rifampicin and pyrazinamide (modified intention-to-treat populations).",
    dose_range = "Rifampicin 10 mg/kg/dose with isoniazid, pyrazinamide and ethambutol for the 8-week intensive phase (Study 29: 5 days per week fasting; Study 29X: daily with food), then rifampicin + isoniazid in the continuation phase.",
    regions = "North and South America, Europe, sub-Saharan Africa and Asia; 54% at African sites.",
    notes = "Gewitz 2021 Table 1 (rifampin column). HIV-positive 13%; smear grade 4+ 39%, 3+ 22%, 1+ 33%, negative 5%; productive cough 89%, non-productive 8%, none 4%; chest-radiograph extent limited 26%, moderate 41%, extensive 33%. MGIT TTP sampled at 2, 4, 6 and 8 weeks and then monthly to 24 weeks; pre-enrolment cultures excluded."
  )

  paper_specific_parameters <- c("lttp_max", "lttp_t50", "lkrise_ttp")

  ini({
    # Table 2, rifampin final model. TTP in days, time on treatment in weeks.
    lrbase <- log(11.0); label("TTP at the asymptotic pre-treatment baseline (day)") # Table 2 final rifampin 'Baseline 11.0 (4)'
    lttp_max <- log(152); label("Maximum modelled TTP, reference covariates (day)") # Table 2 final rifampin 'Maximum 152 (11)'
    lkrise_ttp <- log(0.739); label("Logistic rate of change of TTP with time on treatment (1/week)") # Table 2 final rifampin 'Time effect 0.739 (10)'
    lttp_t50 <- log(8.26); label("Time on treatment at half of the TTP rise, reference covariates (week)") # Table 2 final rifampin 'Time shift 8.26 (5)'

    # Covariate effects, multiplicative factors relative to the reference level.
    cov_chest_xray_extent_limited_ttp_max <- 1.725; label("Limited chest-radiograph extent on the maximum TTP (unitless)") # Table 2 'Maximum: radiographic extent, 1 = 1.725 (61)'
    cov_chest_xray_extent_extensive_ttp_max <- 0.666; label("Extensive chest-radiograph extent on the maximum TTP (unitless)") # Table 2 'Maximum: radiographic extent, 3 = 0.666 (21)'
    cov_smear_low_ttp_max <- 1.801; label("Smear grade 1+ or negative on the maximum TTP (unitless)") # Table 2 'Maximum: smear grade, 1+ or 0 = 1.801 (37)'
    cov_cough_nonproductive_ttp_t50 <- 0.784; label("Non-productive cough on the time to half-maximum (unitless)") # Table 2 'Time shift: productive cough, Nonproductive cough = 0.784 (35)'
    cov_cough_none_ttp_t50 <- 0.560; label("No cough on the time to half-maximum (unitless)") # Table 2 'Time shift: productive cough, No cough = 0.560 (16)'

    # IIV printed as %CV (Table 2 footnote c); omega^2 = log(1 + CV^2).
    etalkrise_ttp ~ 0.11061 # Table 2 final rifampin 'Time effect' IIV 34.2% CV: log(1 + 0.342^2)
    etalttp_t50 ~ 0.06936 # Table 2 final rifampin 'Time shift' IIV 26.8% CV: log(1 + 0.268^2)

    propSd <- 0.390; label("Proportional residual error (fraction)") # Table 2 final rifampin 'RUV 0.390 (3)'; proportional form identified from the Figure 2 VPC plateau
  })

  model({
    rbase <- exp(lrbase)
    ttp_max <- exp(lttp_max) *
      cov_chest_xray_extent_limited_ttp_max^CHEST_XRAY_EXTENT_LIMITED *
      cov_chest_xray_extent_extensive_ttp_max^CHEST_XRAY_EXTENT_EXTENSIVE *
      cov_smear_low_ttp_max^SPUTUM_SMEAR_LOW
    krise_ttp <- exp(lkrise_ttp + etalkrise_ttp)
    ttp_t50 <- exp(lttp_t50 + etalttp_t50) *
      cov_cough_nonproductive_ttp_t50^COUGH_NONPRODUCTIVE *
      cov_cough_none_ttp_t50^COUGH_NONE

    # Supplementary Table 1, shifted logistic: t_assay = t_base +
    # (t_max - t_base) / (1 + exp(-alpha * (t_treatment - t_shift))).
    # Observations above the 44-day MGIT limit are right-censored (M3).
    ttp <- rbase + (ttp_max - rbase) / (1 + exp(-krise_ttp * (time - ttp_t50)))

    ttp ~ prop(propSd)
  })
}
