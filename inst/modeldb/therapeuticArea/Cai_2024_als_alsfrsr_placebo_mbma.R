Cai_2024_als_alsfrsr_placebo_mbma <- function() {
  description <- paste0(
    "MBMA. Longitudinal model-based meta-analysis of the PLACEBO-arm mean ",
    "change from baseline in the revised ALS Functional Rating Scale ",
    "(ALSFRS-R, 1999 version, 0-48 points) in randomized placebo-controlled ",
    "amyotrophic lateral sclerosis (ALS) trials, fitted to 29 placebo arms ",
    "(2337 participants) with up to 48 months of follow-up. There is no ",
    "drug, no dose and no PK layer: the arm-mean decline follows a sigmoid ",
    "Emax function of time, alsfrsrcfb = -Emax * t^gamma / (ET50^gamma + ",
    "t^gamma), with typical Emax 26.2 points, ET50 17.5 months and gamma ",
    "1.2. No covariate was retained. Between-study variability is ",
    "exponential on Emax and gamma. The residual SD of an arm mean is ",
    "addSd / sqrt(N_ARM). Simulation scope is STUDY-ARM-MEAN placebo ",
    "trajectories, NOT individual patients. Companion model of the same ",
    "paper: Cai_2024_als_os_placebo_mbma."
  )
  reference <- paste0(
    "Cai R, Yang J, Wu L, Liu Y, Wang X, Zheng Q, Li L. Accelerating drug ",
    "development for amyotrophic lateral sclerosis: construction and ",
    "application of a disease course model using historical placebo group ",
    "data. Orphanet J Rare Dis. 2024;19:40. doi:10.1186/s13023-024-03057-5. ",
    "PMC10837960. Structural, random-effect and residual models: Additional ",
    "file 1 Method 2 Equations 6-9. Parameter estimates: main-text Table 3."
  )
  vignette <- "Cai_2024_als_placebo_mbma"

  # No drug, no dose events and no concentration. The units entries follow
  # the placeholder convention of the arm-level MBMA siblings
  # (Wen_2022_osteoarthritis_womacpain_placebo_mbma) so
  # checkModelConventions() sees a parseable dosing / concentration pair.
  units <- list(
    time = "month (months since the baseline assessment; Table 3 reports ET50 in months, Figure 2b and Figure 3a axes)",
    dosing = "n/a (placebo arms only; this model consumes NO rxode2 dose events and has no exposure driver)",
    concentration = "points/arm (alsfrsrcfb is the STUDY-ARM mean change from baseline in the ALSFRS-R total score on the 0-48 scale; it is NOT a drug concentration)"
  )

  covariateData <- list(
    N_ARM = list(
      description = "Number of patients in the placebo arm at the observation time.",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Study-design quantity supplied per observation row; the meta-analytic weight of the residual. Additional file 1 Method 2 Equations 8-9: Obs = Pred + w * eps with w = 1 / sqrt(N_i,j), the sample size 'at that time point'. It does not affect the typical-value or between-study prediction.",
      source_name = "N_i,j (Additional file 1 Method 2 Equation 9)"
    )
  )

  # Screened and not retained. Additional file 1 Table S4 lists the formal
  # tests on Emax; Figure S2 shows the correlation screen of the remaining
  # covariates against the ALSFRS-R parameters. The source states that 'no
  # covariables related to the ALSFRS-R model parameters were detected'.
  covariatesDataExcluded <- list(
    T_SYMPT_ALS = list(
      description = "Study-arm mean time from the first ALS symptom to enrolment. Screened but NOT retained in the ALSFRS-R model.",
      units = "month",
      type = "continuous",
      reference_category = NULL,
      notes = "Figure S2 correlation screen; not retained. Arm-median 17.5 months (9.6-26.4) across the ALSFRS-R arms (Table 1). Retained in the companion OS model.",
      source_name = "'Disease duration, month' (Table 1)"
    ),
    CONMED_RILUZOLE_PCT = list(
      description = "Percentage (0-100) of the placebo arm's patients on background riluzole. Screened but NOT retained in the ALSFRS-R model.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Figure S2 correlation screen; not retained (Discussion: 'our study did not find a significant effect of the percentage of riluzole use on ALSFRS-R scores'). Arm-median 96.45% (50-100%) across the ALSFRS-R arms (Table 1). Retained in the companion OS model.",
      source_name = "'Riluzole therapy, %' (Table 1)"
    ),
    SEXF_PCT = list(
      description = "Percentage of female patients in the study arm. Screened (as the male percentage) but NOT retained.",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Figure S2 correlation screen and Figure 4b subgroup analysis; no effect. SEXF_PCT = 100 - male %.",
      source_name = "'Gender, male%' (Table 1)"
    ),
    YEAR_PUB = list(
      description = "Publication year of the trial. Examined in the subgroup analysis only.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Figure 4b subgroup analysis (cut-off 2009); no effect on the ALSFRS-R decline.",
      source_name = "'Year' (Figure 4)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2337L,
    n_studies = 29L,
    age_range = "arm-median age 56.0 years (range of arm values 51.2-60.5; Table 1, ALSFRS-R column)",
    sex_female_pct = 38.7,
    race_ethnicity = "Not reported.",
    disease_state = "Amyotrophic lateral sclerosis (definite or probable by the El Escorial or similar criteria) in the PLACEBO arms of randomized placebo-controlled drug trials that reported the 1999 ALSFRS-R (0-48). Arm-median baseline ALSFRS-R 38.15 (32.6-43.24); arm-median symptom duration at enrolment 17.5 months (9.6-26.4); arm-median riluzole use 96.45% (50-100%) (Table 1, ALSFRS-R column).",
    dose_range = "n/a (placebo arms only; background riluzole 100 mg daily in a proportion of patients)",
    regions = "International; PubMed and Cochrane Library searched to 21 February 2022 (Additional file 1 Table S1).",
    notes = "MBMA at the STUDY-ARM level: 47 placebo-controlled trials (6118 placebo participants) were included, of which 29 arms (2337 participants; arm size 11-441, median 52) reported ALSFRS-R change from baseline over time (Results; Table 1). Treatment durations 3-48 months. Values read from figures were digitized with Engauge Digitizer. sex_female_pct is 100 minus the arm-median male percentage of 61.3 (Table 1). The random effects are BETWEEN-STUDY, not between-subject. Covariates screened and not retained: age at onset, male percentage, riluzole percentage, bulbar-onset percentage, symptom duration, baseline ALSFRS-R score, publication year and basic treatment (Table S4, Figure S2, Figure 4b). Fitted in NONMEM 7.4 with FOCE-I."
  )

  paper_specific_compartments <- c("alsfrsrcfb")

  ini({
    # Sigmoid Emax in time (Additional file 1 Method 2 Equation 6):
    #   E(t) = Emax * time^gamma / (ET50^gamma + time^gamma)
    # E is the magnitude of the decline; the observed change from baseline is
    # its negative (Figure 2b, Figure 3a).
    lemax <- log(26.2)
    label("Log maximum decline of the arm-mean ALSFRS-R from baseline; back-transform 26.2 points (unitless)") # Table 3 'Emax (Score)' = 26.2 (RSE 7.0%)
    lt50max <- log(17.5)
    label("Log time to half of the maximum ALSFRS-R decline; back-transform 17.5 months (month)") # Table 3 'ET50 (month)' = 17.5 (RSE 4.4%)
    hill <- 1.2
    label("Shape (Hill) coefficient of the sigmoid time course (unitless)") # Table 3 'gamma' = 1.2 (RSE 5.8%)

    # Between-STUDY random effects, exponential (Additional file 1 Equation
    # 7). Table 3 reports them as percentages, read as 100 * omega.
    eta_study_lemax ~ 0.066564 # Table 3 'eta (Emax), %' = 25.8 (RSE 18.0%), read as 100 * omega; variance = 0.258^2
    eta_study_hill ~ 0.014884 # Table 3 'eta (gamma), %' = 12.2 (RSE 20.0%), read as 100 * omega; variance = 0.122^2

    # Residual (Additional file 1 Equations 8-9): Obs = Pred + eps / sqrt(N).
    addSd <- 4.00
    label("Residual SD of the arm-mean ALSFRS-R change for an arm of 1 patient; the per-record SD is addSd / sqrt(N_ARM) (unitless)") # Table 3 'epsilon add' = 4.00 (RSE 14.9%), read as an SD in points
  })

  model({
    # Additional file 1 Equation 7: P_i = P_pop * exp(eta_i).
    emax_i <- exp(lemax + eta_study_lemax)
    t50max <- exp(lt50max)
    hill_i <- hill * exp(eta_study_hill)

    # Additional file 1 Equation 6; the arm mean declines from baseline.
    alsfrsrcfb <- -emax_i * t^hill_i / (t50max^hill_i + t^hill_i)

    # Additional file 1 Equations 8-9: residual SD of an arm mean.
    sdArm <- addSd / sqrt(N_ARM)
    alsfrsrcfb ~ add(sdArm)
  })
}
