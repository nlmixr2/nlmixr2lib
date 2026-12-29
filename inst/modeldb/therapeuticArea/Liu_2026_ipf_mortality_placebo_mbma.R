Liu_2026_ipf_mortality_placebo_mbma <- function() {
  description <- paste(
    "MBMA. Placebo-arm disease-progression model of cumulative all-cause",
    "mortality in idiopathic pulmonary fibrosis (IPF), fit in NONMEM 7.4",
    "(FOCE-I) to the arm-level cumulative mortality proportions of 29 placebo",
    "arms (4,166 participants) from 32 placebo-controlled randomized trials",
    "published 2004-2024 (Liu 2026). The time to death follows a log-normal",
    "distribution whose hazard is integrated as an ODE, so the arm's",
    "cumulative mortality is prob_death = 1 - exp(-cumhaz) = pnorm((log(t) -",
    "mu) / sigma) with location mu = 5.45 (log months) and scale sigma = 1.84;",
    "the typical arm reaches 2.3%, 5.4% and 10.8% mortality at 6, 12 and 24",
    "months. Between-trial variability is exponential on sigma only (SD",
    "0.274). No covariate was retained. The residual SD is scaled per record",
    "by the binomial standard error sqrt((p + 0.001) * (1 - p + 0.001) /",
    "N_ARM), so the arm size is a required model input. Suitable simulation",
    "scope is the study-arm cumulative mortality of an IPF placebo arm over",
    "roughly 3-30 months, NOT individual-patient survival. Companion",
    "placebo-arm models from the same paper:",
    "modellib('Liu_2026_ipf_fvcpp_placebo_mbma'),",
    "modellib('Liu_2026_ipf_fvc_placebo_mbma'),",
    "modellib('Liu_2026_ipf_6mwd_placebo_mbma') and",
    "modellib('Liu_2026_ipf_dlco_placebo_mbma').",
    sep = " "
  )

  reference <- paste(
    "Liu Y, et al. Construction and application of a disease progression",
    "model for the placebo group in clinical trials of idiopathic pulmonary",
    "fibrosis. BMC Pulm Med. 2026. doi:10.1186/s12890-026-04638-9.",
    "Final estimates are Supplementary Material 2 Table S5; the model",
    "structure is the NONMEM control stream in Supplementary Material 2",
    "Method 7 ('NONMEM codes of all-cause mortality model') and Equations",
    "1 and 5 of Method 5.",
    sep = " "
  )

  vignette <- "Liu_2026_ipf_placebo"

  compartmentData <- list(
    cumhaz = list(
      analyte = "Cumulative hazard of all-cause death in an IPF placebo arm",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  units <- list(
    time = "month (months since randomization)",
    dosing = "(no dose events; placebo arm only)",
    concentration = "(fraction; cumulative all-cause mortality proportion of the arm, 0-1)"
  )

  covariateData <- list(
    N_ARM = list(
      description = "Number of participants in the placebo arm behind the cumulative mortality proportion of the record (the source's 'Size').",
      units = "participants",
      type = "count",
      reference_category = NULL,
      notes = "Enters only the residual weight W = sqrt((p + 0.001) * (1 - p + 0.001) / N_ARM) of the control stream's $ERROR block. Must be strictly positive. Liu 2026 Table 1: 29 arms, 4,166 participants in total; placebo arms ranged from 15 to 330 participants (median 91).",
      source_name = "Size"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_ANTIFIBROTIC = list(
      description = "Whether the placebo arm received background antifibrotic therapy (1 = yes).",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Supplementary Figure S3, Discussion) but not retained: no OFV drop above 6.63. Shown only as a subgroup analysis (Figure 4)."
    ),
    SEX_MALE_PCT = list(
      description = "Percentage of male participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S3) but not retained; subgroup analysis only (Figure 5)."
    ),
    AGE = list(
      description = "Arm-mean age.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S3; Pearson p = 0.03 against the individual sigma) but not retained in the stepwise NONMEM selection."
    ),
    SMOKE_PCT = list(
      description = "Percentage of current or former smokers in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S3; Pearson p = 0.042) but not retained in the stepwise NONMEM selection."
    ),
    RACE_WHITE_PCT = list(
      description = "Percentage of White participants in the arm.",
      units = "%",
      type = "continuous",
      notes = "Screened (Supplementary Figure S3) but not retained."
    ),
    DISEASE_DURATION = list(
      description = "Arm-mean time since IPF diagnosis.",
      units = "year",
      type = "continuous",
      notes = "Screened (Supplementary Figure S3) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 4166L,
    n_studies = 28L,
    n_arms = 29L,
    age_range = "arm-mean age 63.2-71.0 years (median 67.8; Liu 2026 Table 1)",
    weight_range = "not reported",
    sex_female_pct = 24.1,
    race_ethnicity = "arm-level percentage White screened as a covariate; not tabulated in the main text",
    disease_state = "idiopathic pulmonary fibrosis, placebo arms of randomized drug trials",
    dose_range = "placebo only (with or without background antifibrotic therapy)",
    regions = "multinational",
    notes = paste(
      "Arm-level MBMA: each observation is one placebo arm's cumulative",
      "all-cause mortality proportion at one time point. 28 of the 32",
      "included trials reported mortality; Table 1 lists 29 arms. Male",
      "percentage 58.5-83.9% (median 75.9%), so sex_female_pct is",
      "100 - 75.9. Literature search of PubMed, Embase and Cochrane Library",
      "to 12 November 2024 (PROSPERO CRD42024557923)."
    )
  )

  ini({
    lt_median <- 5.45
    label("Location mu of the log-normal time-to-death distribution; log of the median time to death in months (unitless)") # Supplementary Material 2 Table S5 (all-cause mortality) 'theta MU' = 5.45 (RSE 13.3%; bootstrap median 5.5, 95% CI 4.7-7.0). Control stream MU = THETA(2)*EXP(ETA(2)) with $OMEGA 0 FIX on ETA(2), so no IIV is carried on mu.

    lsd_log_time <- log(1.84)
    label("Log of the scale sigma of the log-normal time-to-death distribution, the SD of log time to death (unitless)") # Supplementary Material 2 Table S5 'theta SIGM' = 1.84 (RSE 25.3%; bootstrap median 1.89, 95% CI 1.34-2.94). Control stream SIGM = THETA(1)*EXP(ETA(1)).

    etalsd_log_time ~ 0.075076 # Supplementary Material 2 Table S5 'eta SIGM' = 0.274 (RSE 22.5%), read as an SD: 0.274^2 = 0.075076. Between-trial (inter-arm) variability.

    addSd <- 0.207
    label("Residual SD multiplier on the binomial standard error of the arm's cumulative mortality proportion (unitless)") # Supplementary Material 2 Table S5 'epsilon' = 0.207 (RSE 39.8%), read as an SD. Control stream Y = EFT + W*ERR(1), W = SQRT((IPRED+0.001)*(1-IPRED+0.001)/Size).
  })

  model({
    sd_log_time <- exp(lsd_log_time + etalsd_log_time)

    # Log-normal hazard of the control stream's $DES block, h(t) = phi(z) /
    # (sigma * t * (1 - Phi(z))) with z = (log(t) - mu) / sigma; the 1e-12
    # offset is the control stream's DEL and keeps log(t) finite at t = 0.
    tim <- t + 1e-12
    z_death <- (log(tim) - lt_median) / sd_log_time
    hazard <- exp(-0.5 * z_death^2) / sqrt(2 * pi) / (tim * sd_log_time) / (1 - phi(z_death))

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0

    prob_death <- 1 - exp(-cumhaz)

    # Binomial-standard-error residual weight of the control stream's $ERROR
    # block; the 0.001 offsets keep it positive at p = 0.
    wArm <- sqrt((prob_death + 0.001) * (1 - prob_death + 0.001) / N_ARM)
    sdArm <- addSd * wArm
    prob_death ~ add(sdArm)
  })
}
