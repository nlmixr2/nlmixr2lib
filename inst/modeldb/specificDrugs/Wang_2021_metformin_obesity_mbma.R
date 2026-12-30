Wang_2021_metformin_obesity_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage change",
    "from baseline in body mass index (BMI) under metformin in children and",
    "adolescents with obesity, fitted to study-arm-level data from 11 randomised",
    "placebo-controlled trials (871 patients, metformin 1000-2000 mg/day). The",
    "endpoint is an Emax-in-time model E(t) = Emax * t / (ET50 + t) with",
    "Emax = -10% and ET50 = 15.2 weeks, and an additive between-study random",
    "effect on Emax (SD 6.025 percentage points). No covariate was retained;",
    "daily dose and country were screened and rejected, so the model carries no",
    "dose dependence. The residual is additive and weighted by arm size,",
    "SD = sigma * sqrt(100 / N_ARM). The model simulates study-arm mean",
    "trajectories, not individual patients. Companion disease-specific models",
    "from the same paper: Wang_2021_metformin_t1dm_mbma,",
    "Wang_2021_metformin_nafld_mbma and Wang_2021_metformin_precocity_mbma."
  )
  reference <- paste(
    "Wang DD, Mao YZ, He SM, Chen X (2021).",
    "Analysis of Time Course and Dose Effect From Metformin on Body Mass Index",
    "in Children and Adolescents. Front Pharmacol 12:611480.",
    "doi:10.3389/fphar.2021.611480."
  )
  vignette <- "Wang_2021_metformin_bmi"
  units <- list(
    time = "week",
    dosing = "n/a (no dose events; metformin dose was screened as a covariate and not retained)",
    concentration = "percent/percent (bmicfb is the placebo-corrected percentage change from baseline in BMI, not a drug concentration)"
  )

  covariateData <- list(
    N_ARM = list(
      description = "Number of participants behind one arm-level aggregate observation; weights the residual SD by sqrt(100 / N_ARM).",
      units = "participants",
      type = "count",
      notes = paste(
        "Wang 2021 Equation 3 divides the residual by sqrt(N_ij / 100). Table 1 arm sizes for the obesity trials range from 11 to 90 (metformin arms).",
        "Reference: n/a -- count; N_ARM = 100 gives the unweighted residual SD.",
        sep = " "
      ),
      source_name = "N_ij (Wang 2021 Equation 3); 'Number of people' (Table 1)"
    )
  )

  covariatesDataExcluded <- list(
    DOSE_METFORMIN_MGD = list(
      description = "Daily metformin dose of the study arm.",
      units = "mg/day",
      type = "continuous",
      notes = "Screened on Emax (Wang 2021 Methods Equations 8-10, forward dOFV > 3.84, backward dOFV > 6.63); not retained: 'no covariate (in particular dosage) was incorporated into the Emax models' (Results, Modeling). Obesity-trial doses were 1000-2000 mg/day (Table 1)."
    ),
    COUNTRY = list(
      description = "Country in which the trial was run (categorical).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened on Emax as a categorical covariate and not retained (Wang 2021 Discussion). Obesity trials ran in Spain, Mexico, the Netherlands, the United Kingdom, the United States, Canada and Turkey (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 871L,
    n_studies = 11L,
    age_range = "4.4-16.4 years (pooled per-arm ranges; per-arm means 10.1-15.5 years; Wang 2021 Table 1)",
    weight_range = "not reported; baseline BMI 27.1-41.0 kg/m^2 (per-arm means; Wang 2021 Table 1)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "children and adolescents with obesity (11 randomised placebo-controlled trials)",
    dose_range = "metformin 1000-2000 mg/day orally for 12 weeks to 18 months (Wang 2021 Table 1)",
    regions = "Spain, Mexico, Netherlands, United Kingdom, United States, Canada, Turkey",
    notes = "Arm-level MBMA. n_subjects sums the metformin and placebo arms of the 11 obesity trials in Wang 2021 Table 1 (Pastor-Villaescusa 2017 prepubertal and pubertal strata, Garibay-Nieto 2017, van der Aa 2016, Kendall 2013, Gomez-Diaz 2012, Yanovski 2011, Wilson 2010, Clarson 2009, Burgert 2008, Atabek 2008, Love-Osborne 2008). The modelled quantity is the metformin-arm change minus the placebo-arm change (Equation 2); no placebo model was estimated."
  )

  paper_specific_compartments <- c("bmicfb")

  ini({
    # Wang 2021 Table 2, model (A) 'patients with obesity'; Equation 11.
    # Emax is negative (BMI falls) and is not log-transformed.
    emax <- -10
    label("Maximum placebo-corrected percentage change from baseline in BMI (%)") # Wang 2021 Table 2 (A): Emax = -10%
    let50 <- log(15.2)
    label("Log treatment duration giving half of Emax, ET50 (week)") # Wang 2021 Table 2 (A): ET50 = 15.2 week

    # Between-study variability on Emax, additive (Equation 4). Table 2
    # prints omega_Emax = 6.025, which the vignette shows is an SD: it
    # reproduces the Figure 3A 95% band; read as a variance the band is
    # 2.5-fold too narrow. Variance = 6.025^2. omega_ET50 not estimated.
    eta_study_emax ~ 36.300625 # Wang 2021 Table 2 (A): omega Emax = 6.025 (SD); variance 6.025^2

    # Residual: additive, divided by sqrt(N_ij / 100) (Equation 3).
    # Table 2 epsilon = 0.27, read as an SD like omega (see vignette).
    addSd <- 0.27
    label("Additive residual SD for an arm of 100 participants (%)") # Wang 2021 Table 2 (A): epsilon = 0.27
  })

  model({
    # Additive between-study effect on Emax (Wang 2021 Equation 4).
    emaxArm <- emax + eta_study_emax
    et50 <- exp(let50)

    # Equation 3 / 11; time is treatment duration in weeks.
    bmicfb <- emaxArm * time / (et50 + time)

    # Arm-size weighting of the residual (Equation 3).
    addSdArm <- addSd * sqrt(100 / N_ARM)
    bmicfb ~ add(addSdArm)
  })
}
