Wang_2021_metformin_precocity_mbma <- function() {
  description <- paste(
    "MBMA. Model-based meta-analysis of the placebo-corrected percentage change",
    "from baseline in body mass index (BMI) under metformin in girls with",
    "precocity (precocious pubarche or early-normal puberty, the two Ibanez",
    "2006 trials), fitted to study-arm-level data from 2 randomised",
    "placebo-controlled trials (60 patients, metformin 425-850 mg/day, 24-36",
    "months). The endpoint is an Emax-in-time model E(t) = Emax * t /",
    "(ET50 + t) with Emax = -9.41% and ET50 = 12.4 weeks, and an additive",
    "between-study random effect on Emax (SD 0.742 percentage points). No",
    "covariate was retained; daily dose and country were screened and",
    "rejected, so the model carries no dose dependence. The residual is",
    "additive and weighted by arm size, SD = sigma * sqrt(100 / N_ARM). The",
    "model simulates study-arm mean trajectories, not individual patients.",
    "Companion disease-specific models from the same paper:",
    "Wang_2021_metformin_obesity_mbma, Wang_2021_metformin_t1dm_mbma and",
    "Wang_2021_metformin_nafld_mbma."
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
        "Wang 2021 Equation 3 divides the residual by sqrt(N_ij / 100). Table 1 metformin-arm sizes for the two precocity trials are 19 and 10.",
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
      notes = "Screened on Emax (Wang 2021 Methods Equations 8-10, forward dOFV > 3.84, backward dOFV > 6.63); not retained: 'no covariate (in particular dosage) was incorporated into the Emax models' (Results, Modeling). Precocity-trial doses were 425 and 850 mg/day (Table 1)."
    ),
    COUNTRY = list(
      description = "Country in which the trial was run (categorical).",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened on Emax as a categorical covariate and not retained (Wang 2021 Discussion). Both precocity trials ran in Spain (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 2L,
    age_range = "per-arm means 7.9-9.1 years (Wang 2021 Table 1)",
    weight_range = "not reported; baseline BMI 18.1-21.0 kg/m^2 (per-arm means; Wang 2021 Table 1)",
    sex_female_pct = 100,
    race_ethnicity = "not reported",
    disease_state = "girls with precocity: precocious pubarche (Ibanez 2006a) and low-birth-weight girls with early-normal onset of puberty (Ibanez 2006b)",
    dose_range = "metformin 425 mg/day for 24 months (Ibanez 2006a) or 850 mg/day for 36 months (Ibanez 2006b) (Wang 2021 Table 1)",
    regions = "Spain",
    notes = "Arm-level MBMA. n_subjects sums the metformin and placebo arms of the two Ibanez 2006 trials in Wang 2021 Table 1. Both trials enrolled girls only, per their titles in the Wang 2021 supplementary reference list; Wang 2021 itself has no sex column. The modelled quantity is the metformin-arm change minus the placebo-arm change (Equation 2); no placebo model was estimated."
  )

  paper_specific_compartments <- c("bmicfb")

  ini({
    # Wang 2021 Table 2, model (D) 'patients with precocity'; Equation 14.
    # Emax is negative and not log-transformed.
    emax <- -9.41
    label("Maximum placebo-corrected percentage change from baseline in BMI (%)") # Wang 2021 Table 2 (D): Emax = -9.41%
    let50 <- log(12.4)
    label("Log treatment duration giving half of Emax, ET50 (week)") # Wang 2021 Table 2 (D): ET50 = 12.4 week

    # Between-study variability on Emax, additive (Equation 4); Table 2
    # omega is an SD (it reproduces the Figure 3D 95% band; see vignette).
    eta_study_emax ~ 0.550564 # Wang 2021 Table 2 (D): omega Emax = 0.742 (SD); variance 0.742^2

    # Residual: additive, divided by sqrt(N_ij / 100) (Equation 3).
    addSd <- 0.01
    label("Additive residual SD for an arm of 100 participants (%)") # Wang 2021 Table 2 (D): epsilon = 0.01
  })

  model({
    # Additive between-study effect on Emax (Wang 2021 Equation 4).
    emaxArm <- emax + eta_study_emax
    et50 <- exp(let50)

    # Equation 3 / 14; time is treatment duration in weeks.
    bmicfb <- emaxArm * time / (et50 + time)

    # Arm-size weighting of the residual (Equation 3).
    addSdArm <- addSd * sqrt(100 / N_ARM)
    bmicfb ~ add(addSdArm)
  })
}
