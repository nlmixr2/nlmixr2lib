Ribba_2024_parkinson_updrs2 <- function() {
  description <- paste0(
    "Population logistic disease-progression model for MDS-UPDRS part II ",
    "(motor aspects of experiences of daily living, 0-52 points) in ",
    "early-stage idiopathic Parkinson's disease (PPMI cohort, n = 401; ",
    "genetic forms LRRK2, GBA, and SNCA excluded), fit in nlmixr2 by Ribba ",
    "et al. (2024). Untreated natural disease progression follows a logistic ",
    "ODE from baseline rbase toward carrying capacity tsmax_updrs_part2 with ",
    "second-order rate coefficient log(2) / tprog (linearized progression ",
    "~1 point/year). Concomitant symptomatic dopaminergic therapy enters as ",
    "a direct additive offset proportional to normalised levodopa-equivalent ",
    "daily dose (DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref, ",
    "with reference 200 mg/day); higher LEDD reduces part II scores (-0.5 ",
    "points per normalised LEDD). Log-normal uncorrelated IIV on baseline, ",
    "plateau, and Tprog; normal additive IIV (SD 2.8 points) on the ",
    "symptomatic effect. Proportional residual error (40%). Time is in years ",
    "since PD diagnosis. Packages the complete Table 1 no-covariate model ",
    "(exploratory SCM identified baseline MDS-UPDRS part III on S0 but full ",
    "covariate-model parameters and covariate centring were not reported). ",
    "Independent companion models for MDS-UPDRS part I and part III (OFF) ",
    "are packaged as Ribba_2024_parkinson_updrs1 and ",
    "Ribba_2024_parkinson_updrs3."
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
    concentration = "points (MDS-UPDRS part II score, 0-52)"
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
      notes = "Screened in stepwise covariate model building (Methods p. 1226; Supplement pp. 5-6); not retained for MDS-UPDRS part II.",
      source_name = "sex"
    ),
    AGE_DIAGNOSIS = list(
      description = "Age at Parkinson's disease diagnosis.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate model building (mean 62.8 yr, SD 4.3 yr in PPMI, Supplementary Table 1); not retained for MDS-UPDRS part II.",
      source_name = "age"
    ),
    DIS_PD_HY = list(
      description = "Hoehn and Yahr motor-severity stage at baseline.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Screened in stepwise covariate model building (Methods p. 1226; Supplement pp. 5-6); not retained for MDS-UPDRS part II.",
      source_name = "Hoehn and Yahr stage"
    )
  )

  paper_specific_parameters <- c("dose_levodopa_equivalent_ref")

  compartmentData <- list(
    updrs_part2_natural = list(
      analyte = "MDS-UPDRS part II natural-history score",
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
    n_observations = 5795L,
    notes = "Supplementary Table 1: 401 PPMI PD participants contributing 5,795 longitudinal MDS-UPDRS part II observations over a mean duration of 7.5 years (SD 3.1) at a mean sampling interval of 6.7 months (SD 5.0). Externally evaluated against the PASADENA Phase 2 placebo arm (n = 105, 829 observations over 1 year). In the exploratory SCM (Results p. 1228; Supplement p. 6), baseline MDS-UPDRS part III was significant on S0 (beta = 0.2, 95% CI 0.1-0.4, dOFV = -37, reducing S0 IIV from 69% to 61%), but re-estimated covariate-model parameters and covariate centring/scaling were not published, so the complete Table 1 model is packaged."
  )

  paper_specific_compartments <- c("updrs_part2_natural")

  ini({
    # Structural parameters -- Ribba 2024 Table 1 (MDS-UPDRS part II) and Results p. 1229
    lrbase <- log(5.5); label("Log baseline MDS-UPDRS part II score S0; points (unitless)") # Table 1 part II: S0 = 5.5 (95% CI 5.0-5.9)
    ltsmax_updrs_part2 <- log(21.3); label("Log logistic carrying capacity plateau theta for MDS-UPDRS part II; points (unitless)") # Table 1 part II: theta = 21.3 (95% CI 19.2-23.6)
    ltprog <- log(84); label("Log logistic progression scale parameter Tprog for MDS-UPDRS part II; points * year (year)") # Table 1 part II: Tprog = 84 (95% CI 68-104)
    cov_dose_levodopa_equivalent_updrs_part2 <- -0.5; label("Direct additive effect alpha of normalised LEDD on MDS-UPDRS part II; points per normalised LEDD (unitless)") # Table 1 part II: alpha = -0.5 (95% CI -0.7 to -0.3)
    dose_levodopa_equivalent_ref <- fixed(200); label("Reference levodopa-equivalent daily dose used for normalisation (mg/day)") # Results p. 1229: approximate population median LEDD = 200 mg/day

    # Inter-individual variability -- Ribba 2024 Table 1 and Supplement p. 5 (uncorrelated).
    # Log-normal parameters converted from CV% via omega^2 = log(CV^2 + 1).
    # Symptomatic effect alpha is normally distributed with SD = 2.8 (variance = 2.8^2 = 7.84).
    etalrbase ~ log(0.69^2 + 1) # Table 1 part II: S0 IIV CV = 69% -> omega^2 = log(0.69^2 + 1) = 0.3894
    etaltsmax_updrs_part2 ~ log(0.21^2 + 1) # Table 1 part II: theta IIV CV = 21% -> omega^2 = log(0.21^2 + 1) = 0.0432
    etaltprog ~ log(0.81^2 + 1) # Table 1 part II: Tprog IIV CV = 81% -> omega^2 = log(0.81^2 + 1) = 0.5045
    etacov_dose_levodopa_equivalent_updrs_part2 ~ 2.8^2 # Table 1 part II: alpha IIV normal SD = 2.8 -> variance = 7.84

    # Residual error -- Ribba 2024 Supplement p. 5 and Results p. 1228 (proportional error)
    propSd_updrs_part2 <- 0.4; label("Proportional residual error SD for MDS-UPDRS part II (fraction)") # Supplement p. 5: b = 0.4 (Results p. 1228: 40%)
  })

  model({
    # Individual parameters (Supplement p. 5: S0, theta, Tprog log-normal; alpha normal)
    rbase <- exp(lrbase + etalrbase)
    tsmax_updrs_part2 <- exp(ltsmax_updrs_part2 + etaltsmax_updrs_part2)
    tprog <- exp(ltprog + etaltprog)
    cov_dose_levodopa_equivalent_updrs_part2_i <- cov_dose_levodopa_equivalent_updrs_part2 +
      etacov_dose_levodopa_equivalent_updrs_part2

    # Natural-history logistic disease-progression ODE (Methods Eq. 1, offset reading)
    d/dt(updrs_part2_natural) <- (log(2) / tprog) * updrs_part2_natural *
      (tsmax_updrs_part2 - updrs_part2_natural)
    updrs_part2_natural(0) <- rbase

    # Observed MDS-UPDRS part II score with direct symptomatic LEDD offset
    updrs_part2 <- updrs_part2_natural +
      cov_dose_levodopa_equivalent_updrs_part2_i *
      DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref

    updrs_part2 ~ prop(propSd_updrs_part2)
  })
}
