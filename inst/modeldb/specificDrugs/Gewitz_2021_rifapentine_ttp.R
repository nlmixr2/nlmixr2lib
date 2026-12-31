Gewitz_2021_rifapentine_ttp <- function() {
  description <- "Empirical shifted-logistic exposure-response model of the longitudinal MGIT liquid-culture time to positivity (TTP) in adults with smear-positive pulmonary tuberculosis given rifapentine 10, 15 or 20 mg/kg (with isoniazid, pyrazinamide and ethambutol) during the 8-week intensive phase of TB Trials Consortium Studies 29 and 29X (Gewitz 2021, rifapentine final model). TTP rises from a pre-treatment baseline towards a maximum along a logistic curve in time on treatment; the maximum is a modelling artefact of the 44-day culture limit, above which observations were treated as right-censored (M3). Steady-state rifapentine AUC0-24 shortens the time to half-maximum linearly; non-African site, baseline sputum smear grade 1+ or negative and non-productive or no cough also shorten it. Exponential IIV on the logistic rate and the time to half-maximum; proportional residual error. A $PRED regression on time with no differential equations and no dosing events; the AUC comes from the Savic 2017 rifapentine popPK model (Savic_2017_rifapentine)."
  reference <- paste(
    "Gewitz AD, Solans BP, Mac Kenzie WR, Heilig C, Whitworth WC, Johnson JL,",
    "Nsubuga P, Dorman S, Weiner M, Savic RM. Longitudinal model-based",
    "biomarker analysis of exposure-response relationships in adults with",
    "pulmonary tuberculosis. Antimicrob Agents Chemother.",
    "2021;65(10):e0179420. doi:10.1128/AAC.01794-20.",
    "Structure and exposure-response form from Supplementary Table 1 (shifted",
    "logistic, t_shift = t_shift,pop * (1 - beta * PK_meas)); final estimates",
    "from Table 2. The AUC scaling (AUC in ug*h/mL divided by 1000) is not",
    "printed; it is identified from the Table 3 model-predicted times to",
    "culture conversion at the 5th and 95th AUC percentiles (see the vignette).",
    sep = " "
  )
  vignette <- "Gewitz_2021_tb_ttp"
  units <- list(
    time = "week",
    dosing = "mg",
    concentration = "day (ttp, MGIT time to positivity); exposure enters as the AUC_RIFAPENTINE covariate (ug*h/mL)"
  )

  # No d/dt() states: ttp is the algebraic prediction (canonical output in
  # data-raw/registers/compartments/).

  covariateData <- list(
    AUC_RIFAPENTINE = list(
      description = "Steady-state rifapentine plasma AUC over the 24 h dosing interval",
      units = "ug*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-subject, time-fixed; individual steady-state AUC0-24 from the Savic 2017 one-compartment popPK model (modellib('Savic_2017_rifapentine')). Enters as t50 * (1 - cov_auc_t50 * AUC_RIFAPENTINE / 1000); the divisor is the maintainers' identification from Table 3. Observed 5th and 95th percentiles 169.81 and 689.63 ug*h/mL (Table 3 footnote).",
      source_name = "AUC (PK_meas)"
    ),
    REGION_AFRICA = list(
      description = "Enrolled at an African study site (1 = African site, 0 = non-African site)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (African site, the most common level)",
      notes = "Table 2 'Time shift: African site, No = 0.866' multiplies the time to half-maximum when REGION_AFRICA = 0. 54% of participants were at African sites (Table 1).",
      source_name = "African study site"
    ),
    SPUTUM_SMEAR_LOW = list(
      description = "Low baseline sputum acid-fast-bacillus smear grade (1 = negative or 1+, paucibacillary; 0 = 3+ or 4+)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (smear grade 3+ or 4+, the most common level)",
      notes = "Table 2 'Time shift: smear grade, 1+ or 0 = 0.797'. Grades combined as in the paper's Figure S1; Table 1 lists no 2+ category.",
      source_name = "sputum AFB smear grade"
    ),
    COUGH_NONPRODUCTIVE = list(
      description = "Non-productive cough before treatment (1 = non-productive cough, 0 = productive or no cough)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (productive cough, the most common level)",
      notes = "The rifapentine model pools non-productive and no cough: Table 2 'Nonproductive or no cough = 0.849' applies when COUGH_NONPRODUCTIVE + COUGH_NONE = 1.",
      source_name = "cough before treatment"
    ),
    COUGH_NONE = list(
      description = "No cough before treatment (1 = no cough, 0 = productive or non-productive cough)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (productive cough, the most common level)",
      notes = "Pooled with COUGH_NONPRODUCTIVE in the rifapentine model (see that entry).",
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
    ),
    CHEST_XRAY_EXTENT_LIMITED = list(
      description = "Limited chest-radiograph extent of disease",
      units = "(binary)",
      type = "binary",
      notes = "Retained in the rifampicin model only (Gewitz_2021_rifampicin_ttp)."
    ),
    CHEST_XRAY_EXTENT_EXTENSIVE = list(
      description = "Extensive chest-radiograph extent of disease",
      units = "(binary)",
      type = "binary",
      notes = "Retained in the rifampicin model only (Gewitz_2021_rifampicin_ttp)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 408L,
    n_studies = 2L,
    age_range = "18.1-87.7 years (median 31.0)",
    weight_range = "40.0-92.1 kg (median 55.0)",
    sex_female_pct = 29,
    race_ethnicity = c(Black = 60, White = 19, Asian = 16, Other = 0.7, `Not reported` = 4),
    disease_state = "Smear-positive, culture-confirmed pulmonary tuberculosis sensitive to isoniazid, rifampicin and pyrazinamide (modified intention-to-treat populations).",
    dose_range = "Rifapentine 10 mg/kg (70%), 15 mg/kg (16%) or 20 mg/kg (14%) with isoniazid, pyrazinamide and ethambutol for the 8-week intensive phase (Study 29: 10 mg/kg 5 days per week fasting; Study 29X: 10-20 mg/kg daily with food), then rifampicin + isoniazid in the continuation phase.",
    regions = "North and South America, Europe, sub-Saharan Africa and Asia; 54% at African sites.",
    notes = "Gewitz 2021 Table 1 (rifapentine column). HIV-positive 9%; smear grade 4+ 37%, 3+ 24%, 1+ 31%, negative 8%; productive cough 90%, non-productive 7%, none 3%. Steady-state AUC0-24 5th-95th percentile 169.81-689.63 ug*h/mL (Table 3). 3091 TTP observations; MGIT TTP sampled at 2, 4, 6 and 8 weeks and then monthly to 24 weeks; pre-enrolment cultures excluded."
  )

  paper_specific_parameters <- c("lttp_max", "lttp_t50", "lkrise_ttp")

  ini({
    # Table 2, rifapentine final model. TTP in days, time on treatment in weeks.
    lrbase <- log(12.5); label("TTP at the asymptotic pre-treatment baseline (day)") # Table 2 final rifapentine 'Baseline 12.5 (2)'
    lttp_max <- log(162); label("Maximum modelled TTP (day)") # Table 2 final rifapentine 'Maximum 162 (12)'
    lkrise_ttp <- log(0.866); label("Logistic rate of change of TTP with time on treatment (1/week)") # Table 2 final rifapentine 'Time effect 0.866 (6)'
    lttp_t50 <- log(8.86); label("Time on treatment at half of the TTP rise at zero AUC, reference covariates (week)") # Table 2 final rifapentine 'Time shift 8.86 (5)'

    cov_auc_ttp_t50 <- 0.301; label("Linear AUC0-24 effect on the time to half-maximum, AUC entered in mg*h/mL (mL/(mg*h))") # Table 2 final rifapentine 'Slope 0.301 (32)'; Supplementary Table 1 t_shift = t_shift,pop * (1 - beta * PK_meas)

    # Covariate effects, multiplicative factors relative to the reference level.
    cov_nonafrica_ttp_t50 <- 0.866; label("Non-African study site on the time to half-maximum (unitless)") # Table 2 'Time shift: African site, No = 0.866 (28)'
    cov_smear_low_ttp_t50 <- 0.797; label("Smear grade 1+ or negative on the time to half-maximum (unitless)") # Table 2 'Time shift: smear grade, 1+ or 0 = 0.797 (16)'
    cov_cough_nonproductive_none_ttp_t50 <- 0.849; label("Non-productive or no cough on the time to half-maximum (unitless)") # Table 2 'Time shift: productive cough, Nonproductive or no cough = 0.849 (34)'

    # IIV printed as %CV (Table 2 footnote c); omega^2 = log(1 + CV^2).
    etalkrise_ttp ~ 0.23851 # Table 2 final rifapentine 'Time effect' IIV 51.9% CV: log(1 + 0.519^2)
    etalttp_t50 ~ 0.09982 # Table 2 final rifapentine 'Time shift' IIV 32.4% CV: log(1 + 0.324^2)

    propSd <- 0.381; label("Proportional residual error (fraction)") # Table 2 final rifapentine 'RUV 0.381 (3)'; proportional form identified from the Figure 2 VPC plateau
  })

  model({
    rbase <- exp(lrbase)
    ttp_max <- exp(lttp_max)
    krise_ttp <- exp(lkrise_ttp + etalkrise_ttp)
    ttp_t50 <- exp(lttp_t50 + etalttp_t50) *
      (1 - cov_auc_ttp_t50 * AUC_RIFAPENTINE / 1000) *
      cov_nonafrica_ttp_t50^(1 - REGION_AFRICA) *
      cov_smear_low_ttp_t50^SPUTUM_SMEAR_LOW *
      cov_cough_nonproductive_none_ttp_t50^(COUGH_NONPRODUCTIVE + COUGH_NONE)

    # Supplementary Table 1, shifted logistic: t_assay = t_base +
    # (t_max - t_base) / (1 + exp(-alpha * (t_treatment - t_shift))).
    # Observations above the 44-day MGIT limit are right-censored (M3).
    ttp <- rbase + (ttp_max - rbase) / (1 + exp(-krise_ttp * (time - ttp_t50)))

    ttp ~ prop(propSd)
  })
}
