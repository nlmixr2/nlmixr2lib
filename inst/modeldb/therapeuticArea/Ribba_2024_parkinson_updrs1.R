Ribba_2024_parkinson_updrs1 <- function() {
  description <- paste0(
    "Population logistic disease-progression model for MDS-UPDRS part I ",
    "(non-motor aspects of experiences of daily living, 0-52 points) in ",
    "early-stage idiopathic Parkinson's disease (PPMI cohort, n = 401; ",
    "genetic forms LRRK2, GBA, and SNCA excluded), fit in nlmixr2 by Ribba ",
    "et al. (2024). Untreated natural disease progression follows a logistic ",
    "ODE from baseline rbase toward carrying capacity tsmax_updrs_part1 with ",
    "second-order rate coefficient log(2) / tprog (linearized progression ",
    "~1 point/year). Concomitant symptomatic dopaminergic therapy enters as ",
    "a direct additive offset proportional to normalised levodopa-equivalent ",
    "daily dose (DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref, ",
    "with reference 200 mg/day); higher LEDD is associated with a small ",
    "positive shift (+0.2 points per normalised LEDD) on non-motor part I ",
    "scores. Log-normal uncorrelated IIV on baseline, plateau, and Tprog; ",
    "normal additive IIV (SD 2.8 points) on the symptomatic effect. ",
    "Combined additive-plus-proportional (combined1) residual error. Time ",
    "is in years since PD diagnosis. Independent companion models for ",
    "MDS-UPDRS part II and part III (OFF) are packaged as ",
    "Ribba_2024_parkinson_updrs2 and Ribba_2024_parkinson_updrs3."
  )
  reference <- paste(
    "Ribba B, Simuni T, Marek K, Siderowf A, Diack C, Pierrillas PB,",
    "Monnet A, Ricci B, Nikolcheva T, Pagano G.",
    "Modeling of Parkinson's Disease Progression and Implications for",
    "Detection of Disease Modification in Treatment Trials.",
    "J Parkinsons Dis. 2024;14(6):1225-1235.",
    "doi:10.3233/JPD-230446.",
    sep = " "
  )
  vignette <- "Ribba_2024_parkinson_progression"

  units <- list(
    time = "year",
    dosing = "(none; symptomatic therapy enters via time-varying DOSE_LEVODOPA_EQUIVALENT_MGD in mg/day)",
    concentration = "points (MDS-UPDRS part I score, 0-52)"
  )

  covariateData <- list(
    DOSE_LEVODOPA_EQUIVALENT_MGD = list(
      description = "Total daily levodopa-equivalent dose (LEDD) summed across all concomitant dopaminergic symptomatic therapies (0 = untreated).",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying per-record covariate. Divided by dose_levodopa_equivalent_ref (fixed at 200 mg/day, the approximate population median LEDD reported in Ribba 2024 Results p. 1229) to form normalised D(t) in Equation 1.",
      source_name = "LEDD"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male).",
      notes = "Screened in stepwise covariate model building (Methods p. 1226; Supplement pp. 5-6) on baseline, growth, and symptomatic-effect parameters; not retained for MDS-UPDRS part I.",
      source_name = "sex"
    ),
    AGE_DIAGNOSIS = list(
      description = "Age at Parkinson's disease diagnosis.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate model building (mean 62.8 yr, SD 4.3 yr in PPMI, Supplementary Table 1); not retained for MDS-UPDRS part I.",
      source_name = "age"
    ),
    DIS_PD_HY = list(
      description = "Hoehn and Yahr motor-severity stage at baseline.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened in stepwise covariate model building (Methods p. 1226; Supplement pp. 5-6); not retained for MDS-UPDRS part I.",
      source_name = "Hoehn and Yahr stage"
    )
  )

  paper_specific_parameters <- c("dose_levodopa_equivalent_ref")

  compartmentData <- list(
    updrs_part1_natural = list(
      analyte = "MDS-UPDRS part I natural-history score",
      units = "points",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 401L,
    n_studies = 1L,
    age_range = "mean (SD) 62.8 (4.3) years at diagnosis (PPMI PD cohort; Supplementary Table 1)",
    age_median = NA_character_,
    weight_range = NA_character_,
    weight_median = NA_character_,
    sex_female_pct = 33.0,
    race_ethnicity = "(not reported in Ribba 2024)",
    disease_state = "Early-stage idiopathic Parkinson's disease (PPMI September 2022 release; LRRK2, GBA, and SNCA mutation carriers excluded; mean time from diagnosis 205 days [SD 207]; mean baseline MDS-UPDRS part III 21.2 [SD 8.8]; mean baseline DaT-SPECT putamen SBR average 0.81 [SD 0.3])",
    dose_range = "n/a (symptomatic dopaminergic therapy modelled via LEDD; >90% of PPMI subjects used symptomatic therapy during follow-up, mean 82.4% [SD 17.9%] of follow-up time, mean of per-subject median LEDD 217 [SD 197] mg/day)",
    regions = "PPMI international multicentre cohort",
    n_observations = 5769L,
    notes = "Supplementary Table 1: 401 PPMI PD participants contributing 5,769 longitudinal MDS-UPDRS part I observations over a mean duration of 7.5 years (SD 3.1) at a mean sampling interval of 6.7 months (SD 5.0). Externally evaluated against the PASADENA Phase 2 placebo arm (n = 105, 826 observations over 1 year, 65% on symptomatic therapy, mean of median LEDD 158 [SD 106] mg/day). Time from diagnosis, baseline MDS-UPDRS part III, and DaT-SPECT putamen SBR average were also screened in the SCM and not retained for part I."
  )

  paper_specific_compartments <- c("updrs_part1_natural")

  ini({
    # Structural parameters -- Ribba 2024 Table 1 (MDS-UPDRS part I) and Results p. 1229
    lrbase <- log(4.3); label("Log baseline MDS-UPDRS part I score S0; points (unitless)") # Table 1 part I: S0 = 4.3 (95% CI 4.0-4.7)
    ltsmax_updrs_part1 <- log(16.2); label("Log logistic carrying capacity plateau theta for MDS-UPDRS part I; points (unitless)") # Table 1 part I: theta = 16.2 (95% CI 14.3-18.2)
    ltprog <- log(69); label("Log logistic progression scale parameter Tprog for MDS-UPDRS part I; points * year (year)") # Table 1 part I: Tprog = 69 (95% CI 53-91)
    cov_dose_levodopa_equivalent_updrs_part1 <- 0.2; label("Direct additive effect alpha of normalised LEDD on MDS-UPDRS part I; points per normalised LEDD (unitless)") # Table 1 part I: alpha = +0.2 (95% CI 0 to +0.4)
    dose_levodopa_equivalent_ref <- fixed(200); label("Reference levodopa-equivalent daily dose used for normalisation (mg/day)") # Results p. 1229: approximate population median LEDD = 200 mg/day

    # Inter-individual variability -- Ribba 2024 Table 1 and Supplement p. 5 (uncorrelated).
    # Log-normal parameters converted from CV% via omega^2 = log(CV^2 + 1).
    # Symptomatic effect alpha is normally distributed with SD = 2.8 (variance = 2.8^2 = 7.84).
    etalrbase ~ log(0.75^2 + 1) # Table 1 part I: S0 IIV CV = 75% -> omega^2 = log(0.75^2 + 1) = 0.4463
    etaltsmax_updrs_part1 ~ log(0.25^2 + 1) # Table 1 part I: theta IIV CV = 25% -> omega^2 = log(0.25^2 + 1) = 0.0606
    etaltprog ~ log(0.91^2 + 1) # Table 1 part I: Tprog IIV CV = 91% -> omega^2 = log(0.91^2 + 1) = 0.6033
    etacov_dose_levodopa_equivalent_updrs_part1 ~ 2.8^2 # Table 1 part I: alpha IIV normal SD = 2.8 -> variance = 7.84

    # Residual error -- Ribba 2024 Supplement p. 5 and Results p. 1228.
    # Combined error g(t) = a + b * f(t) (nlmixr2 combined1).
    addSd_updrs_part1 <- 1.8; label("Additive residual error SD for MDS-UPDRS part I; points (unitless)") # Supplement p. 5: a = 1.8 points (Results p. 1228 rounds to 'approximately 2 points')
    propSd_updrs_part1 <- 0.3; label("Proportional residual error SD for MDS-UPDRS part I (fraction)") # Supplement p. 5: b = 0.3 (Results p. 1228: 30%)
  })

  model({
    # Individual parameters (Supplement p. 5: S0, theta, Tprog log-normal; alpha normal)
    rbase <- exp(lrbase + etalrbase)
    tsmax_updrs_part1 <- exp(ltsmax_updrs_part1 + etaltsmax_updrs_part1)
    tprog <- exp(ltprog + etaltprog)
    cov_dose_levodopa_equivalent_updrs_part1_i <- cov_dose_levodopa_equivalent_updrs_part1 +
      etacov_dose_levodopa_equivalent_updrs_part1

    # Natural-history logistic disease-progression ODE (Methods Eq. 1, offset reading)
    d/dt(updrs_part1_natural) <- (log(2) / tprog) * updrs_part1_natural *
      (tsmax_updrs_part1 - updrs_part1_natural)
    updrs_part1_natural(0) <- rbase

    # Observed MDS-UPDRS part I score with direct symptomatic LEDD offset
    updrs_part1 <- updrs_part1_natural +
      cov_dose_levodopa_equivalent_updrs_part1_i *
      DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref

    updrs_part1 ~ add(addSd_updrs_part1) + prop(propSd_updrs_part1) + combined1()
  })
}
