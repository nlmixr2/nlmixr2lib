GarciaCremades_2022_hiv_tdf2 <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to HIV-1 seroconversion in",
    "HIV-negative heterosexual men and women at high risk receiving PLACEBO",
    "in the TDF2 pre-exposure prophylaxis trial in Botswana (NCT00448669; n",
    "= 606, 24 infections; Garcia-Cremades 2022). Constant (exponential)",
    "hazard of 0.0006 infections per week with no covariates: none of the",
    "collected predictors was significant. No drug exposure term: this is",
    "the background HIV risk without PrEP. Time is in weeks. Outputs",
    "`hazard` (1/week), the cumulative hazard state `cumhaz` and `sur`, the",
    "probability of remaining HIV-uninfected. Sister models from the same",
    "paper: GarciaCremades_2022_hiv_iprex, GarciaCremades_2022_hiv_voice,",
    "GarciaCremades_2022_hiv_partners_prep, GarciaCremades_2022_hiv_bts.",
    sep = " "
  )
  reference <- paste(
    "Garcia-Cremades M, Hendrix CW, Jayachandran P, Strydom N, Jarlsberg L,",
    "Grant R, Celum CL, Martin M, Baeten JM, Marrazzo J, Anderson P,",
    "Choopanya K, Vanichseni S, Glidden DV, Savic RM.",
    "Modeling the Probability of HIV Infection over Time in High-Risk",
    "Seronegative Participants Receiving Placebo in Five Randomized",
    "Double-Blind Placebo-Controlled HIV Pre-Exposure Prophylaxis Trials: A",
    "Patient-Level Pooled Analysis. Pharmaceutics. 2022;14(9):1801.",
    "doi:10.3390/pharmaceutics14091801. PMCID PMC9504389.",
    "Estimate from Table 2 (TDF2 row); model code from the Supplementary",
    "Material, 'NONMEM control stream file for TDF2 study'.",
    sep = " "
  )
  vignette <- "GarciaCremades_2022_hiv_infection_risk"
  units <- list(
    time = "week",
    dosing = "n/a (no dosing events; placebo recipients only)",
    concentration = "probability (the model output `sur` is the probability of remaining HIV-uninfected, not a drug concentration)"
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of HIV-1 infection",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 606L,
    n_events = 24L,
    n_studies = 1L,
    age_range = "18-39 years (median 24)",
    weight_range = "37.3-136.1 kg (median 60)",
    sex_female_pct = 45,
    race_ethnicity = "Black/African 100 percent (Supplementary Table S1e).",
    disease_state = "HIV-1-seronegative heterosexual men and women at high risk of HIV acquisition (94 percent single), placebo arm of the TDF2 (Botswana TDF/FTC Oral HIV Prophylaxis) trial.",
    dose_range = "Placebo (no active drug).",
    regions = "Botswana (Gaborone 54 percent, Francistown 46 percent).",
    notes = "Placebo recipients of TDF2 (NCT00448669) who were HIV-negative at enrolment; 24 seroconversions (Figure 1, cumulative events). Age, education, ethnicity, sex, marital status, sexually transmitted infections and sexual behaviour were tested and none was retained (Table 2; Results 3.3), although the Kaplan-Meier plot suggests a higher risk in women (Results 3.4, Supplementary Figure S5). Single model of a five-study analysis; each study was modelled separately because the collected risk factors differed (Results 3.1)."
  )

  ini({
    # Garcia-Cremades 2022 Table 2, TDF2 row (estimate, RSE). Structure
    # from the Supplementary Material 'NONMEM control stream file for TDF2
    # study' (BASE = THETA(1)*EXP(ETA(1)), DADT(1) = BASE).
    lhaz_base <- log(0.0006)
    label("Baseline hazard of HIV infection (1/week)") # Table 2 TDF2 theta_lambda = 0.0006 (20%)
    # No between-subject variability: the control stream carries
    # '$OMEGA 0 FIX' on the baseline hazard.
  })
  model({
    hazard <- exp(lhaz_base)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
