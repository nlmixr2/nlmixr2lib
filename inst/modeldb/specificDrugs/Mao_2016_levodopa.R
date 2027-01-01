Mao_2016_levodopa <- function() {
  description <- paste(
    "Disease-progression and dose-response model for the Unified Parkinson's",
    "Disease Rating Scale (UPDRS) Part II + Part III total score in",
    "levodopa-naive early Parkinson's disease treated with carbidopa-levodopa",
    "extended-release capsules (IPX066, Rytary) or placebo (Mao and Modi 2016).",
    "The score is the sum of a linear natural disease progression from a",
    "Hoehn-Yahr-stage-specific baseline, minus an asymptotic exponential",
    "placebo effect (fraction Pmax of baseline), minus an Emax drug effect",
    "(fraction Emax of baseline) driven by an effect-compartment levodopa",
    "DAILY DOSE that equilibrates with the administered daily dose at rate",
    "ke0. ke0 depends on age (power) and female sex (exponential). There is",
    "no pharmacokinetic layer: the daily levodopa dose is supplied as the",
    "covariate DOSE_LEVODOPA_MGD. Log-normal IIV on Pmax, ke0, ED50 and the",
    "baseline (with separate variances for Hoehn-Yahr 1 and 2-3); combined",
    "proportional and additive residual error on the score."
  )
  reference <- paste(
    "Mao ZL, Modi NB.",
    "Dose-Response Analysis of the Effect of Carbidopa-Levodopa",
    "Extended-Release Capsules (IPX066) in Levodopa-Naive Patients With",
    "Parkinson Disease. J Clin Pharmacol. 2016;56(8):974-982.",
    "doi:10.1002/jcph.683"
  )
  vignette <- "Mao_2016_levodopa"
  units <- list(
    time = "day",
    dosing = "(none; the levodopa daily dose enters as the covariate DOSE_LEVODOPA_MGD in mg/day)",
    concentration = "(UPDRS Part II + Part III total score, points; observation updrs_ii_iii)"
  )

  # The effect compartment holds a latent effect-site levodopa DAILY DOSE
  # (Mao 2016 Equation 5), not an amount in a measured matrix.
  compartmentData <- list(
    effect = list(analyte = "levodopa", units = "mg/day", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    DOSE_LEVODOPA_MGD = list(
      description = "Total daily levodopa dose administered as carbidopa-levodopa extended-release capsules (IPX066), in mg/day. 0 for placebo.",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Mao 2016 Equation 5 'Dose_i is the LD daily dose for the i-th",
        "subject'. The study gave 145, 245 or 390 mg levodopa three times a",
        "day, i.e. 435, 735 or 1170 mg/day, against placebo (0 mg/day).",
        "The value is the IPX066 levodopa dose, not a bioavailability-adjusted",
        "systemic dose (the Discussion converts ED50 = 450 mg/day to an",
        "immediate-release-equivalent 305 mg/day). May vary over time (for",
        "example a titration); the effect compartment then follows it at",
        "rate ke0."
      ),
      source_name = "Dose"
    ),
    DIS_PD_HY = list(
      description = "Hoehn and Yahr stage of Parkinson's disease at baseline (1, 2 or 3 in this study).",
      units = "(categorical)",
      type = "categorical",
      reference_category = "2 (the majority stage, 72.5% of subjects; Hoehn-Yahr 2 baseline and slope carry the bare typical values).",
      notes = paste(
        "Mao 2016 Table 1 estimates a separate baseline UPDRS for stage 1, 2",
        "and 3, a single progression slope for stages 1-2 and a faster one",
        "for stage 3, and separate baseline IIV variances for stage 1 and",
        "stages 2-3. Stage 1 is read as DIS_PD_HY < 1.5 and stage 3 as",
        "DIS_PD_HY >= 2.75; the study enrolled whole stages 1-3 only."
      ),
      source_name = "HY"
    ),
    AGE = list(
      description = "Age in years.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on ke0 normalised to 65 years (Mao 2016 Results: 'The equilibrium constant varied by (AGE/65)^-3.93'). Median age of the analysis population 66 years.",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male); the typical ke0 is for a 65-year-old male.",
      notes = "Exponential effect on ke0, exp(1.22 * SEXF) (Mao 2016 Equation 9 and Table 1); the Results state equilibration is 3.4 times faster in women.",
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      notes = "Screened on the placebo model and not retained (Mao 2016 Results, Placebo Effect)."
    ),
    DIS_DURATION = list(
      description = "Duration of Parkinson's disease since diagnosis.",
      units = "years",
      type = "continuous",
      notes = "Screened on the placebo model and not retained (Mao 2016 Results, Placebo Effect); median 1 year since diagnosis."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 171L,
    n_studies = 1L,
    age_range = "Subjects were at least 30 years old at diagnosis; range not reported",
    age_median = "66 years",
    weight_range = NA_character_,
    sex_female_pct = 100 * 60 / 171,
    race_ethnicity = NA_character_,
    disease_state = paste(
      "Levodopa-naive early idiopathic Parkinson's disease, Hoehn-Yahr stage",
      "1-3 (72.5% stage 2), Mini-Mental State Examination >= 26, UPDRS",
      "Part II + Part III >= 18 at entry; mean baseline UPDRS II + III 34.1;",
      "median 1 year since diagnosis; 101 of 171 on stable non-levodopa",
      "Parkinson's therapy (anticholinergics, amantadine, MAO-B inhibitors)."
    ),
    dose_range = "Placebo or IPX066 145, 245 or 390 mg levodopa three times a day (435, 735 or 1170 mg/day) for 30 weeks",
    regions = "North America (56 centres in the United States and Canada)",
    notes = paste(
      "North American cohort (111 male, 60 female) of the randomised,",
      "double-blind, placebo-controlled, fixed-dose, parallel-arm phase 3",
      "study NCT00880620 (APEX-PD). UPDRS assessed at baseline and weeks 4,",
      "9, 16, 23 and 30. Mao 2016 Methods and Results."
    )
  )

  paper_specific_compartments <- c("updrs_ii_iii")

  ini({
    # Baseline UPDRS II + III by Hoehn-Yahr stage (Mao 2016 Table 1). Stage 2
    # carries the typical value; stages 1 and 3 enter as exponential
    # categorical effects (Equation 9) whose values are the log-ratios of the
    # printed stage baselines, so each stage reproduces its Table 1 value.
    lrbase <- log(34.1); label("Baseline UPDRS Part II + III score, Hoehn-Yahr stage 2; points (unitless)") # Table 1 'Baseline UPDRS HY = 2' 34.1
    cov_dis_pd_hy1_rbase <- log(23.3 / 34.1); label("Log-ratio of the Hoehn-Yahr 1 to the Hoehn-Yahr 2 baseline UPDRS (unitless)") # Table 1 'Baseline UPDRS HY* = 1' 23.3
    cov_dis_pd_hy3_rbase <- log(40.9 / 34.1); label("Log-ratio of the Hoehn-Yahr 3 to the Hoehn-Yahr 2 baseline UPDRS (unitless)") # Table 1 'Baseline UPDRS HY = 3' 40.9

    # Linear natural disease progression (Equation 2), reported per year.
    lslope_dp <- log(11.6); label("Natural disease-progression slope, Hoehn-Yahr stage 1-2; points per year (1/year)") # Table 1 'Slope of disease progression HY = 1,2' 11.6 units/year
    cov_dis_pd_hy3_slope_dp <- log(21.1 / 11.6); label("Log-ratio of the Hoehn-Yahr 3 to the Hoehn-Yahr 1-2 progression slope (unitless)") # Table 1 'Slope ... HY = 3' 21.1 units/year; Results '83% faster'

    # Placebo effect (Equation 3).
    lpmax <- log(0.230); label("Maximum placebo effect Pmax as a fraction of baseline UPDRS (fraction)") # Table 1 'Maximum placebo effect (Pmax)' 23.0 % of baseline
    lkplacebo <- log(log(2) / 62.8); label("Placebo-onset rate constant kpl; half-life 62.8 days (1/day)") # Table 1 't1/2 for the onset of placebo effect' 62.8 days

    # Levodopa drug effect (Equations 4-5). Emax is bounded to (0, 1) (Methods,
    # Variability: 'Emax was constrained to be between 0 and 1').
    logitemax <- log(0.767 / (1 - 0.767)); label("Logit of the maximum levodopa effect Emax as a fraction of baseline UPDRS (unitless)") # Table 1 'Maximum drug effect for IPX066 (Emax)' 76.7 % of baseline
    led50 <- log(450); label("IPX066 levodopa daily dose at half-maximal effect ED50 (mg/day)") # Table 1 'IPX066 dose to achieve 50% of Emax (ED50)' 450 mg/day
    lke0 <- log(log(2) / 62.8); label("Effect-compartment equilibration rate constant ke0 for a 65-year-old male; half-life 62.8 days (1/day)") # Table 1 't1/2 of the onset of IPX066 effect (65-year-old male)' 62.8 days
    cov_age_ke0 <- -3.93; label("Power exponent of age/65 on ke0 (unitless)") # Table 1 'Coefficient of age on ke0' -3.93
    cov_sexf_ke0 <- 1.22; label("Exponential coefficient of female sex on ke0 (unitless)") # Table 1 'Coefficient of female sex on ke0' 1.22

    # Interindividual variability (Table 1, omega^2 on the log scale).
    etalpmax ~ 0.561 # Table 1 'Maximum placebo effect (omega2 pmax)' 0.561
    etalke0 ~ 2.70 # Table 1 'Equilibrium constant for effect site compartment (omega2 keo)' 2.70
    etaled50 ~ 0.406 # Table 1 'ED50 (omega2 ED50)' 0.406
    etalrbase_hy1 ~ 0.0514 # Table 1 'Baseline UPDRS [HY = 1]' 0.0514
    etalrbase_hy23 ~ 0.0917 # Table 1 'Baseline UPDRS [HY = 2,3]' 0.0917

    # Residual error y = f * (1 + eps1) + eps2 (Equation 7); Table 1 prints
    # the variances.
    propSd <- sqrt(0.0136); label("Proportional residual SD (fraction)") # Table 1 'Proportional error (delta1^2)' 0.0136
    addSd <- sqrt(6.46); label("Additive residual SD; points (unitless)") # Table 1 'Additive error (delta2^2)' 6.46
  })

  model({
    hy1 <- 0
    if (DIS_PD_HY < 1.5) hy1 <- 1
    hy3 <- 0
    if (DIS_PD_HY >= 2.75) hy3 <- 1

    # Baseline UPDRS II + III; the IIV variance differs between stage 1 and
    # stages 2-3, so each subject draws the eta of its own stage.
    rbase <- exp(lrbase + cov_dis_pd_hy1_rbase * hy1 + cov_dis_pd_hy3_rbase * hy3 +
      etalrbase_hy1 * hy1 + etalrbase_hy23 * (1 - hy1))

    # Natural progression slope converted from points/year to points/day.
    slope_dp <- exp(lslope_dp + cov_dis_pd_hy3_slope_dp * hy3) / 365.25

    pmax <- exp(lpmax + etalpmax)
    kplacebo <- exp(lkplacebo)
    emax <- expit(logitemax)
    ed50 <- exp(led50 + etaled50)
    ke0 <- exp(lke0 + etalke0) * (AGE / 65)^cov_age_ke0 * exp(cov_sexf_ke0 * SEXF)

    # Effect-compartment levodopa daily dose (Equation 5, mg/day); it equals
    # the administered daily dose at steady state.
    d/dt(effect) <- ke0 * (DOSE_LEVODOPA_MGD - effect)

    # Score components (Equations 1-4). The placebo and drug effects are
    # improvements and lower the score.
    ndp <- rbase + slope_dp * t
    placebo_eff <- rbase * pmax * (1 - exp(-kplacebo * t))
    drug_eff <- rbase * emax * effect / (ed50 + effect)

    updrs_ii_iii <- ndp - placebo_eff - drug_eff
    updrs_ii_iii ~ prop(propSd) + add(addSd)
  })
}
