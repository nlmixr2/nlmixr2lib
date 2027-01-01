Ngaimisi_2013_efavirenz_cd4 <- function() {
  description <- paste(
    "Nonlinear mixed-effects model of the absolute CD4+ T-cell count over",
    "the first 48 weeks of efavirenz-based HAART in treatment-naive adult",
    "HIV patients from Ethiopia and Tanzania (Ngaimisi 2013). The count",
    "rises from a baseline e0 by a sigmoid function of time since HAART",
    "start, e0 + emax * t^hill / (t50max^hill + t^hill), with t in days.",
    "The maximum gain emax increases linearly with the subject's baseline",
    "CD4 count (centred on the cohort median of 98 cells/uL) and is 49.5%",
    "higher in Tanzanian than in Ethiopian patients; the shape coefficient",
    "hill (fixed at 0.2) decreases linearly with the baseline CD4 count.",
    "Disease-progression model with no drug-exposure term: efavirenz plasma",
    "and intracellular concentrations were analysed by linear regression in",
    "the same paper and do not enter this model."
  )
  reference <- paste(
    "Ngaimisi E, Habtewold A, Minzi O, Makonnen E, Mugusi S, Amogne W,",
    "Yimer G, Riedel KD, Janabi M, Aderaye G, Mugusi F, Bertilsson L,",
    "Aklillu E, Burhenne J. Importance of ethnicity, CYP2B6 and ABCB1",
    "genotype for efavirenz pharmacokinetics and treatment outcomes: a",
    "parallel-group prospective cohort study in two sub-Saharan Africa",
    "populations. PLoS One. 2013;8(7):e67946.",
    "doi:10.1371/journal.pone.0067946.",
    sep = " "
  )
  vignette <- "Ngaimisi_2013_efavirenz"
  units <- list(
    time = "day",
    dosing = "n/a (disease-progression model with no dosing records; time 0 is the start of efavirenz-based HAART)",
    concentration = "cells/uL (absolute CD4+ T-cell count)"
  )

  covariateData <- list(
    CD4_ABS = list(
      description = "Subject's absolute CD4+ T-cell count at HAART initiation (week 0). Time-fixed baseline value carried on every record.",
      units = "cells/mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline only. Enters emax as (1 + 0.0055 * (CD4_ABS - 98)) and hill as (1 - 0.0025 * (CD4_ABS - 98)), the PsN stepwise-covariate linear form centred on the pooled median of 98 cells/uL (Table 5). Table 5 labels the count unit 'Count/mL'; Table 1 reports the same counts as cells/uL, which is the unit used here. Inclusion required CD4 < 200 cells/uL; cohort medians 103 (Ethiopia) and 95 (Tanzania) cells/uL (Table 1).",
      source_name = "baseline absolute CD4 count"
    ),
    REGION_TANZANIA = list(
      description = "Study country: 1 = Tanzanian patient enrolled in Dar es Salaam, 0 = Ethiopian patient enrolled in Addis Ababa.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Reference is Ethiopia (the larger cohort, n = 285 of 494). Enters emax as (1 + 0.495 * REGION_TANZANIA) (Table 5 'EmaxSITE'). The paper attributes the country difference to both efavirenz exposure and host genetic, environmental or physiological factors.",
      source_name = "SITE / country"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 492L,
    n_studies = 1L,
    age_range = "Adults; median age 34 years (Ethiopia) and 37 years (Tanzania) (Table 1)",
    weight_range = "Median weight 51 kg (Ethiopia) and 56 kg (Tanzania) (Table 1)",
    sex_female_pct = 70.2,
    race_ethnicity = "Black African: Ethiopian (n = 285) and Tanzanian (n = 209) patients",
    disease_state = "Antiretroviral-naive HIV-infected adults with CD4 < 200 cells/uL starting efavirenz-based HAART (efavirenz with lamivudine plus zidovudine, stavudine or tenofovir)",
    dose_range = "Efavirenz-based HAART taken at bedtime without food; the efavirenz dose is not stated in the paper",
    regions = "Ethiopia (Addis Ababa) and Tanzania (Dar es Salaam)",
    baseline_cd4 = "Median 103 cells/uL (Ethiopia) and 95 cells/uL (Tanzania); pooled median 98 cells/uL (Table 1, Table 5)",
    notes = "Parallel-group prospective cohort, September 2007 to June 2010 (PACTR2009040001261177). CD4 counts at weeks 0, 12, 24, 36 and 48 of HAART; 492 of the 494 enrolled patients entered the NONMEM 7.2 model (Table 5). Sex percentage is the enrolment-weighted value from Table 1 (72.6% of 285 and 66.6% of 209 female)."
  )

  ini({
    # Table 5: final nonlinear mixed-effects model for the absolute CD4 count
    # after HAART initiation (NONMEM 7.2, PsN stepwise covariate modelling).
    le0 <- log(100.4)
    label("Typical baseline absolute CD4 count (cells/uL)") # Table 5 'Base' = 100.4 (RSE 2.3%); BSV fixed to 0
    lemax <- log(79.7)
    label("Typical maximum gain in absolute CD4 count, Ethiopian patient with baseline CD4 98 cells/uL (cells/uL)") # Table 5 'Emax' = 79.7 (RSE 5.5%)
    hill <- fixed(0.2)
    label("Steepness / sigmoidicity of the CD4 gain in time, baseline CD4 98 cells/uL (unitless)") # Table 5 'gamma' = 0.2, fixed
    lt50max <- log(235)
    label("Time after HAART start at which half of the maximum CD4 gain is reached (day)") # Table 5 'T50' = 235 days (RSE 2.5%); BSV fixed to 0

    cov_cd4_abs_emax <- 0.0055
    label("Fractional change in emax per cell/uL of baseline CD4 above 98 (1/(cells/uL))") # Table 5 'EmaxCD40' = 0.0055 (RSE 7.3%)
    cov_region_tanzania_emax <- 0.495
    label("Fractional increase in emax for Tanzanian patients, Ethiopia reference (unitless)") # Table 5 'EmaxSITE' = 0.495 (RSE 22.3%)
    cov_cd4_abs_hill <- -0.0025
    label("Fractional change in hill per cell/uL of baseline CD4 above 98 (1/(cells/uL))") # Table 5 'gammaCD40' = -0.0025 (RSE 8.5%)

    # BSV in Table 5 is a percentage; converted as omega^2 = log(1 + CV^2).
    etalemax ~ 0.28135 # Table 5 'Emax' BSV = 57% (RSE 14%): log(1 + 0.57^2)
    etahill ~ 0.62322 # Table 5 'gamma' BSV = 93% (RSE 5.3%): log(1 + 0.93^2)

    addSd <- 74.3
    label("Additive residual error on the absolute CD4 count (cells/uL)") # Table 5 'ADD' = 74.3 (RSE 3.0%)
  })

  model({
    # Time since the start of efavirenz-based HAART, in days.
    e0 <- exp(le0)

    # PsN linear covariate forms: continuous effects are 1 + theta * (cov -
    # median) with the pooled median baseline CD4 of 98 cells/uL; the
    # categorical country effect is 1 + theta for the non-reference level.
    emax <- exp(lemax + etalemax) *
      (1 + cov_cd4_abs_emax * (CD4_ABS - 98)) *
      (1 + cov_region_tanzania_emax * REGION_TANZANIA)
    hill_i <- hill * (1 + cov_cd4_abs_hill * (CD4_ABS - 98)) * exp(etahill)
    t50max <- exp(lt50max)

    blood_cd4_tcells <- e0 + emax * time^hill_i / (t50max^hill_i + time^hill_i)
    blood_cd4_tcells ~ add(addSd)
  })
}
