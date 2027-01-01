Ribba_2024_parkinson_updrs3 <- function() {
  description <- paste0(
    "Population logistic disease-progression model for MDS-UPDRS part III ",
    "OFF-medication motor examination score (0-132 points) in early-stage ",
    "idiopathic Parkinson's disease (PPMI cohort, n = 401; genetic forms ",
    "LRRK2, GBA, and SNCA excluded), fit in nlmixr2 by Ribba et al. (2024). ",
    "Untreated natural disease progression follows a logistic ODE from ",
    "baseline rbase toward carrying capacity tsmax_updrs_part3 with ",
    "second-order rate coefficient log(2) / tprog (linearized progression ",
    "~3 points/year). Concomitant symptomatic dopaminergic therapy enters as ",
    "a direct additive offset proportional to normalised levodopa-equivalent ",
    "daily dose (DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref, ",
    "with reference 200 mg/day); higher LEDD reduces part III OFF scores ",
    "(-0.6 points per normalised LEDD, approximately 1 point per 300-400 mg ",
    "LEDD). Log-normal uncorrelated IIV on baseline, plateau, and Tprog; ",
    "normal additive IIV (SD 2.8 points) on the symptomatic effect. ",
    "Proportional residual error (20%). Time is in years since PD diagnosis. ",
    "Packages the complete Table 1 no-covariate model (exploratory SCM ",
    "identified Hoehn and Yahr stage on S0 but full covariate-model ",
    "parameters and reference stage were not reported). Independent ",
    "companion models for MDS-UPDRS part I and part II are packaged as ",
    "Ribba_2024_parkinson_updrs1 and Ribba_2024_parkinson_updrs2."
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
    concentration = "points (MDS-UPDRS part III OFF score, 0-132)"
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
      notes = "Screened in stepwise covariate model building (Methods p. 1226; Supplement pp. 5-6); not retained for MDS-UPDRS part III.",
      source_name = "sex"
    ),
    AGE_DIAGNOSIS = list(
      description = "Age at Parkinson's disease diagnosis.",
      units = "year",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in stepwise covariate model building (mean 62.8 yr, SD 4.3 yr in PPMI, Supplementary Table 1); not retained for MDS-UPDRS part III.",
      source_name = "age"
    ),
    DIS_PD_HY = list(
      description = "Hoehn and Yahr motor-severity stage at baseline.",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = "Identified as significant on S0 in the exploratory SCM (beta = 0.5, 95% CI 0.4-0.6, dOFV = -89, reducing S0 IIV 41%->33% and Tprog IIV 87%->78%; Results p. 1228, Supplement p. 6), but re-estimated covariate-model parameters and reference stage were not published, so the complete Table 1 model is packaged.",
      source_name = "Hoehn and Yahr stage"
    )
  )

  paper_specific_parameters <- c("dose_levodopa_equivalent_ref")

  compartmentData <- list(
    updrs_part3_natural = list(
      analyte = "MDS-UPDRS part III (OFF) natural-history score",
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
    n_observations = 3347L,
    notes = "Supplementary Table 1: 401 PPMI PD participants contributing 3,347 longitudinal MDS-UPDRS part III (OFF) observations over a mean duration of 6.5 years (SD 3.0) at a mean sampling interval of 9.9 months (SD 11.3). Externally evaluated against the PASADENA Phase 2 placebo arm (n = 105, 819 observations over 1 year). In the exploratory SCM (Results p. 1228; Supplement p. 6), Hoehn and Yahr stage was significant on S0 (beta = 0.5, 95% CI 0.4-0.6, dOFV = -89), but full covariate-model parameters and reference stage were not published, so the complete Table 1 model is packaged."
  )

  paper_specific_compartments <- c("updrs_part3_natural")

  ini({
    # Structural parameters -- Ribba 2024 Table 1 (MDS-UPDRS part III off) and Results p. 1229
    lrbase <- log(20.5); label("Log baseline MDS-UPDRS part III OFF score S0; points (unitless)") # Table 1 part III (off): S0 = 20.5 (95% CI 19.6-21.5)
    ltsmax_updrs_part3 <- log(43.3); label("Log logistic carrying capacity plateau theta for MDS-UPDRS part III OFF; points (unitless)") # Table 1 part III (off): theta = 43.3 (95% CI 40.7-46.2)
    ltprog <- log(122); label("Log logistic progression scale parameter Tprog for MDS-UPDRS part III OFF; points * year (year)") # Table 1 part III (off): Tprog = 122 (95% CI 99-151)
    cov_dose_levodopa_equivalent_updrs_part3 <- -0.6; label("Direct additive effect alpha of normalised LEDD on MDS-UPDRS part III OFF; points per normalised LEDD (unitless)") # Table 1 part III (off): alpha = -0.6 (95% CI -1.13 to -0.1)
    dose_levodopa_equivalent_ref <- fixed(200); label("Reference levodopa-equivalent daily dose used for normalisation (mg/day)") # Results p. 1229: approximate population median LEDD = 200 mg/day

    # Inter-individual variability -- Ribba 2024 Table 1 and Supplement p. 5 (uncorrelated).
    # Log-normal parameters converted from CV% via omega^2 = log(CV^2 + 1).
    # Symptomatic effect alpha is normally distributed with SD = 2.8 (variance = 2.8^2 = 7.84).
    etalrbase ~ log(0.41^2 + 1) # Table 1 part III (off): S0 IIV CV = 41% -> omega^2 = log(0.41^2 + 1) = 0.1554
    etaltsmax_updrs_part3 ~ log(0.23^2 + 1) # Table 1 part III (off): theta IIV CV = 23% -> omega^2 = log(0.23^2 + 1) = 0.0515
    etaltprog ~ log(0.87^2 + 1) # Table 1 part III (off): Tprog IIV CV = 87% -> omega^2 = log(0.87^2 + 1) = 0.5636
    etacov_dose_levodopa_equivalent_updrs_part3 ~ 2.8^2 # Table 1 part III (off): alpha IIV normal SD = 2.8 -> variance = 7.84

    # Residual error -- Ribba 2024 Supplement p. 5 and Results p. 1228 (proportional error)
    propSd_updrs_part3 <- 0.2; label("Proportional residual error SD for MDS-UPDRS part III OFF (fraction)") # Supplement p. 5: b = 0.2 (Results p. 1228: 20%)
  })

  model({
    # Individual parameters (Supplement p. 5: S0, theta, Tprog log-normal; alpha normal)
    rbase <- exp(lrbase + etalrbase)
    tsmax_updrs_part3 <- exp(ltsmax_updrs_part3 + etaltsmax_updrs_part3)
    tprog <- exp(ltprog + etaltprog)
    cov_dose_levodopa_equivalent_updrs_part3_i <- cov_dose_levodopa_equivalent_updrs_part3 +
      etacov_dose_levodopa_equivalent_updrs_part3

    # Natural-history logistic disease-progression ODE (Methods Eq. 1, offset reading)
    d/dt(updrs_part3_natural) <- (log(2) / tprog) * updrs_part3_natural *
      (tsmax_updrs_part3 - updrs_part3_natural)
    updrs_part3_natural(0) <- rbase

    # Observed MDS-UPDRS part III OFF score with direct symptomatic LEDD offset
    updrs_part3 <- updrs_part3_natural +
      cov_dose_levodopa_equivalent_updrs_part3_i *
      DOSE_LEVODOPA_EQUIVALENT_MGD / dose_levodopa_equivalent_ref

    updrs_part3 ~ prop(propSd_updrs_part3)
  })
}
