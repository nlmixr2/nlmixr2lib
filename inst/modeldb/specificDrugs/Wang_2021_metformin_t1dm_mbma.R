Wang_2021_metformin_t1dm_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage change",
    "from baseline in body mass index (BMI) under metformin in children and",
    "adolescents with type 1 diabetes mellitus, fitted to study-arm-level data",
    "from 3 randomised placebo-controlled trials (132 patients, metformin",
    "1000-1700 mg/day, up to 9 months). The endpoint is an Emax-in-time model",
    "E(t) = Emax * t / (ET50 + t) with Emax = -4.31% and ET50 = 25.2 weeks, and",
    "an additive between-study random effect on Emax (SD 1.995 percentage",
    "points). No covariate was retained; daily dose and country were screened",
    "and rejected, so the model carries no dose dependence. The residual is",
    "additive and weighted by arm size, SD = sigma * sqrt(100 / N_ARM). The",
    "model simulates study-arm mean trajectories, not individual patients; the",
    "paper notes that no trial ran beyond 9 months, so predictions past about",
    "39 weeks are extrapolation. Companion disease-specific models from the",
    "same paper: Wang_2021_metformin_obesity_mbma,",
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
        "Wang 2021 Equation 3 divides the residual by sqrt(N_ij / 100). Table 1 arm sizes for the type 1 diabetes trials range from 13 to 40 (metformin arms).",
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
      notes = "Screened on Emax (Wang 2021 Methods Equations 8-10, forward dOFV > 3.84, backward dOFV > 6.63); not retained: 'no covariate (in particular dosage) was incorporated into the Emax models' (Results, Modeling). Type 1 diabetes trial doses were 1000-1700 mg/day (Table 1)."
    ),
    COUNTRY = list(
      description = "Country in which the trial was run (categorical).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened on Emax as a categorical covariate and not retained (Wang 2021 Discussion). The type 1 diabetes trials ran in the United States and Chile (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 132L,
    n_studies = 3L,
    age_range = "per-arm means 14.5-17.7 years (Wang 2021 Table 1)",
    weight_range = "not reported; baseline BMI 23.5-28.0 kg/m^2 (per-arm means; Wang 2021 Table 1)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported",
    disease_state = "children and adolescents with type 1 diabetes mellitus (3 randomised placebo-controlled trials)",
    dose_range = "metformin 1000-1700 mg/day orally for 6 to 9 months (Wang 2021 Table 1)",
    regions = "United States, Chile",
    notes = "Arm-level MBMA. n_subjects sums the metformin and placebo arms of Nwosu 2015, Nadeau 2015 and Codner 2013 in Wang 2021 Table 1. The modelled quantity is the metformin-arm change minus the placebo-arm change (Equation 2); no placebo model was estimated."
  )

  paper_specific_compartments <- c("bmicfb")

  ini({
    # Wang 2021 Table 2, model (B) 'patients with type 1 diabetes
    # mellitus'; Equation 12. Emax is negative and not log-transformed.
    emax <- -4.31
    label("Maximum placebo-corrected percentage change from baseline in BMI (%)") # Wang 2021 Table 2 (B): Emax = -4.31%
    let50 <- log(25.2)
    label("Log treatment duration giving half of Emax, ET50 (week)") # Wang 2021 Table 2 (B): ET50 = 25.2 week

    # Between-study variability on Emax, additive (Equation 4); Table 2
    # omega is an SD (see the obesity model and the vignette).
    eta_study_emax ~ 3.980025 # Wang 2021 Table 2 (B): omega Emax = 1.995 (SD); variance 1.995^2

    # Residual: additive, divided by sqrt(N_ij / 100) (Equation 3).
    addSd <- 2.296
    label("Additive residual SD for an arm of 100 participants (%)") # Wang 2021 Table 2 (B): epsilon = 2.296
  })

  model({
    # Additive between-study effect on Emax (Wang 2021 Equation 4).
    emaxArm <- emax + eta_study_emax
    et50 <- exp(let50)

    # Equation 3 / 12; time is treatment duration in weeks.
    bmicfb <- emaxArm * time / (et50 + time)

    # Arm-size weighting of the residual (Equation 3).
    addSdArm <- addSd * sqrt(100 / N_ARM)
    bmicfb ~ add(addSdArm)
  })
}
