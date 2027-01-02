Cai_2024_als_os_placebo_mbma <- function() {
  description <- paste0(
    "MBMA. Model-based meta-analysis of OVERALL SURVIVAL in the PLACEBO arms ",
    "of randomized placebo-controlled amyotrophic lateral sclerosis (ALS) ",
    "trials: Kaplan-Meier survival proportions of 30 placebo arms (3781 ",
    "participants) fitted as a parametric log-normal survival model. There ",
    "is no drug, no dose and no PK layer. The base hazard is the log-normal ",
    "hazard with location mu (3.04, log months) and scale sigma (0.916); ",
    "arm-level covariates act proportionally on the hazard, ",
    "h(t) = h_base(t) * exp(0.0317 * (T_SYMPT_ALS - 17.8) - 0.228 * ",
    "CONMED_RILUZOLE_PCT / 100), so the survival proportion is ",
    "sur = (1 - Phi((log(t) - mu) / sigma))^exp(covariate term). ",
    "Between-study variability is exponential on mu and sigma. The residual ",
    "SD of an arm's survival proportion is addSd / sqrt(N_ARM). Simulation ",
    "scope is STUDY-ARM placebo survival curves, NOT individual patients. ",
    "The printed estimates give a typical median OS of 24.7 months at 17.8 ",
    "months symptom duration and 90% riluzole use, below the 29.0 months the ",
    "source reports for the same scenario (see the vignette). Companion ",
    "model of the same paper: Cai_2024_als_alsfrsr_placebo_mbma."
  )
  reference <- paste0(
    "Cai R, Yang J, Wu L, Liu Y, Wang X, Zheng Q, Li L. Accelerating drug ",
    "development for amyotrophic lateral sclerosis: construction and ",
    "application of a disease course model using historical placebo group ",
    "data. Orphanet J Rare Dis. 2024;19:40. doi:10.1186/s13023-024-03057-5. ",
    "PMC10837960. Structural, random-effect, residual and covariate models: ",
    "Additional file 1 Method 2 Equations 1, 5, 7-10 and 13; main-text ",
    "Equation 1. Parameter estimates: main-text Table 2."
  )
  vignette <- "Cai_2024_als_placebo_mbma"

  # No drug, no dose events and no concentration. The units entries follow
  # the placeholder convention of the arm-level MBMA siblings
  # (Wen_2022_osteoarthritis_womacpain_placebo_mbma) so
  # checkModelConventions() sees a parseable dosing / concentration pair.
  units <- list(
    time = "month (months since enrolment; Figure 2a, Figure 3 and Figure 5a axes)",
    dosing = "n/a (placebo arms only; this model consumes NO rxode2 dose events and has no exposure driver)",
    concentration = "fraction (sur is the STUDY-ARM Kaplan-Meier survival proportion, 0-1; it is NOT a drug concentration)"
  )

  covariateData <- list(
    T_SYMPT_ALS = list(
      description = "Study-arm mean (or median) time from the first ALS symptom to trial enrolment.",
      units = "month",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL, not subject-level; hold constant over an arm's records. Enters the hazard as exp(0.0317 * (T_SYMPT_ALS - 17.8)); 17.8 months is the median across the 30 OS arms (Table 1, range 9-36 months). The paper calls it 'disease duration' and defines it as 'the time from first symptom onset to enrollment' (Results, text after Equation 1).",
      source_name = "DURATION (main-text Equation 1; Additional file 1 Equation 13)"
    ),
    CONMED_RILUZOLE_PCT = list(
      description = "Percentage (0-100) of the placebo arm's patients receiving background riluzole.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "TRIAL-ARM-LEVEL. The source's RILUZOLE is the PROPORTION (0-1) of patients on riluzole, so model() divides the column by 100: the hazard multiplier is exp(-0.228 * CONMED_RILUZOLE_PCT / 100). The fraction reading is the only one consistent with the source's statement that each 10% more riluzole use extends the median OS by about 0.4 months (Discussion; Abstract). Median 90.95% across OS arms, range 0-100% (Table 1).",
      source_name = "RILUZOLE (main-text Equation 1; Additional file 1 Equation 13)"
    ),
    N_ARM = list(
      description = "Number of patients in the placebo arm at the observation time.",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Study-design quantity supplied per observation row; the meta-analytic weight of the residual. Additional file 1 Method 2 Equations 8-9: Obs = Pred + w * eps with w = 1 / sqrt(N_i,j), the sample size 'at that time point'. It does not affect the typical-value or between-study prediction.",
      source_name = "N_i,j (Additional file 1 Method 2 Equation 9)"
    )
  )

  # Screened in the source's stepwise covariate search on the OS hazard
  # (Additional file 1 Table S4) and not retained. Only covariates with a
  # register canonical are listed; the rest are named in population$notes.
  covariatesDataExcluded <- list(
    SEXF_PCT = list(
      description = "Percentage of female patients in the study arm. Screened (as the male percentage) on the hazard but NOT retained.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Table S4: 'Male on Hazonw' dOFV 1.782 (< 3.84). SEXF_PCT = 100 - male %. The post hoc subgroup analysis (Figure 4a) found a 4.5-month longer median OS in arms with more than 64% men, which the model does not carry.",
      source_name = "'Gender, male%' (Table 1)"
    ),
    YEAR_PUB = list(
      description = "Publication year of the trial. Examined in the subgroup analysis only.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Not a model covariate. The subgroup analysis (Figure 4a) found a 3-month longer median OS in trials published after 2009, which the model does not carry.",
      source_name = "'Year' (Figure 4)"
    )
  )

  paper_specific_parameters <- c("lmean_log_time")

  population <- list(
    species = "human",
    n_subjects = 3781L,
    n_studies = 30L,
    age_range = "arm-median age 56.2 years (range of arm values 53.5-64.6; Table 1, OS column)",
    sex_female_pct = 36,
    race_ethnicity = "Not reported.",
    disease_state = "Amyotrophic lateral sclerosis (definite or probable by the El Escorial or similar criteria) in the PLACEBO arms of randomized placebo-controlled drug trials. Arm-median symptom duration at enrolment 17.8 months (9-36); arm-median riluzole use 90.95% (0-100%); arm-median baseline ALSFRS-R 38.1 (30.74-42) (Table 1, OS column).",
    dose_range = "n/a (placebo arms only; background riluzole 100 mg daily in a proportion of patients)",
    regions = "International; PubMed and Cochrane Library searched to 21 February 2022 (Additional file 1 Table S1).",
    notes = "MBMA at the STUDY-ARM level: 47 placebo-controlled trials (6118 placebo participants) were included, of which 30 arms (3781 participants; arm size 11-468, median 100) reported overall survival (Results; Table 1). OS was defined as enrolment to death, tracheostomy or continuous ventilatory support; definitions varied across trials and an exploratory analysis found no difference (Figure S4). Survival proportions over time were digitized from published Kaplan-Meier curves with Engauge Digitizer. sex_female_pct is 100 minus the arm-median male percentage of 64 (Table 1). The random effects are BETWEEN-STUDY, not between-subject. Hazard covariates screened and not retained (Table S4): age at onset, male percentage, percentage with bulbar onset and baseline ALSFRS-R score; missing values for covariates with less than 30% missing were median-imputed. Constant, Gompertz, Weibull and log-normal base hazards were compared and the log-normal was selected. Fitted in NONMEM 7.4 with FOCE-I."
  )

  ini({
    # Log-normal base hazard (Additional file 1 Method 2 Equation 5):
    #   h(t) = phi(z) / (sigma * t * (1 - Phi(z))),  z = (ln(t) - mu) / sigma
    # Table 2's footnote calls SIGM 'the median' and MU 'the variance' of the
    # log-normal distribution; Equation 5 and the magnitudes (exp(3.04) =
    # 20.9 months) identify MU as the location (mean of log OS time) and
    # SIGM as the scale (SD of log OS time).
    lmean_log_time <- log(3.04)
    label("Log of the location mu of the log-normal base survival distribution; back-transform 3.04 = mean of log OS time in months (unitless)") # Table 2 'MU' = 3.04 (RSE 2.80%)
    lsd_log_time <- log(0.916)
    label("Log of the scale sigma of the log-normal base survival distribution; back-transform 0.916 = SD of log OS time (unitless)") # Table 2 'SIGM' = 0.916 (RSE 5.80%)

    # Proportional-hazards covariate model (main-text Equation 1;
    # Additional file 1 Equations 10 and 13).
    cov_t_sympt_als_haz <- 0.0317
    label("Log hazard ratio per month of symptom duration above 17.8 months (1/month)") # Table 2 'theta Duration' = 0.0317 (RSE 28.3%); Equation 1
    cov_conmed_riluzole_pct_haz <- -0.228
    label("Log hazard ratio for an arm fully on riluzole vs none; applied to the riluzole fraction (unitless)") # Table 2 'theta Riluzole' = -0.228 (RSE 57.5%); Equation 1

    # Between-STUDY random effects, exponential (Additional file 1 Equation
    # 7). Table 2 reports them as percentages, read as 100 * omega.
    eta_study_lmean_log_time ~ 0.005184 # Table 2 'eta (MU), %' = 7.20 (RSE 19.4%), read as 100 * omega; variance = 0.072^2
    eta_study_lsdlogt ~ 0.063504 # Table 2 'eta (SIGM), %' = 25.2 (RSE 15.6%), read as 100 * omega; variance = 0.252^2

    # Residual (Additional file 1 Equations 8-9): Obs = Pred + eps / sqrt(N).
    addSd <- 0.693
    label("Residual SD of the arm survival proportion for an arm of 1 patient; the per-record SD is addSd / sqrt(N_ARM) (fraction)") # Table 2 'epsilon add' = 0.693 (RSE 17.2%), read as an SD
  })

  model({
    # Additional file 1 Equation 7: P_i = P_pop * exp(eta_i).
    mean_log_time <- exp(lmean_log_time + eta_study_lmean_log_time)
    sd_log_time <- exp(lsd_log_time + eta_study_lsdlogt)

    # Main-text Equation 1: hazard multiplier. RILUZOLE is a proportion.
    hr_cov <- exp(
      cov_t_sympt_als_haz * (T_SYMPT_ALS - 17.8) +
        cov_conmed_riluzole_pct_haz * CONMED_RILUZOLE_PCT / 100
    )

    # Additional file 1 Equation 1: S(t) = exp(-integral of h). The
    # integral of the log-normal hazard is -log(1 - Phi(z)), so the
    # proportional-hazards survival is the base survival raised to hr_cov.
    # The 1e-6 month offset keeps log() finite at t = 0, where sur = 1.
    z_os <- (log(t + 1e-6) - mean_log_time) / sd_log_time
    cumhaz <- -log(1 - pnorm(z_os)) * hr_cov
    sur <- exp(-cumhaz)

    # Additional file 1 Equations 8-9: residual SD of an arm proportion.
    sdArm <- addSd / sqrt(N_ARM)
    sur ~ add(sdArm)
  })
}
