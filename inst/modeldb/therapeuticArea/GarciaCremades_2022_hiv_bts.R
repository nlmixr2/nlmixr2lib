GarciaCremades_2022_hiv_bts <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to HIV-1 seroconversion in",
    "HIV-negative people who inject drugs receiving PLACEBO in the Bangkok",
    "Tenofovir Study (BTS, NCT00119106; n = 177, 20 infections;",
    "Garcia-Cremades 2022). Constant (exponential) baseline hazard of 0.0005",
    "infections per week, multiplied linearly by (1 + 2.33 * SEXF) * (1 +",
    "2.22 * DRUG_INJ_DAILY). The reference individual is a man who injects",
    "drugs weekly or less often. No drug exposure term: this is the",
    "background HIV risk without PrEP. Time is in weeks. Outputs `hazard`",
    "(1/week), the cumulative hazard state `cumhaz` and `sur`, the",
    "probability of remaining HIV-uninfected. Sister models from the same",
    "paper: GarciaCremades_2022_hiv_iprex, GarciaCremades_2022_hiv_voice,",
    "GarciaCremades_2022_hiv_partners_prep, GarciaCremades_2022_hiv_tdf2.",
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
    "Estimates from Table 2 (BTS rows); model code from the Supplementary",
    "Material, 'NONMEM control stream file for BTS study'.",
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

  covariateData <- list(
    SEXF = list(
      description = "Sex at birth, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; 156 of 177 = 88 percent)",
      notes = "Hazard multiplier 1 + cov_sexf_haz * SEXF. Control stream: IF(SEX.EQ.2) BASESEX = 1 (male); IF(SEX.EQ.1) BASESEX = (1 + THETA(2)) (female), so SEXF = as.integer(SEX == 1) for the BTS 1 = female / 2 = male coding. 21 of 177 (12 percent) female (Supplementary Table S1d).",
      source_name = "SEX"
    ),
    DRUG_INJ_DAILY = list(
      description = "1 = injected drugs daily in the 3 months before enrolment, 0 = weekly or less often (or missing)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (weekly or less often, or missing; 95 + 65 of 177 = 90 percent)",
      notes = "Hazard multiplier 1 + cov_drug_inj_daily_haz * DRUG_INJ_DAILY. Control stream: IF(DGFR.EQ.3) BASEDGFR = (1 + THETA(3)) (daily); codes 1 and 2 (weekly, less than weekly) and missing (-99) all take the reference value 1, so code a missing answer as DRUG_INJ_DAILY = 0. Weekly and less-than-weekly injection did not differ and were combined (Supplementary Additional Results). 17 of 177 (9 percent) daily (Supplementary Table S1d).",
      source_name = "DGFR == 3"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 177L,
    n_events = 20L,
    n_studies = 1L,
    age_range = "median 30 years (Supplementary Table S1d prints the range as '35-54', which cannot contain the median; 12 missing)",
    weight_range = "36.4-93 kg (median 57)",
    sex_female_pct = 12,
    race_ethnicity = "Thai (single-country study).",
    disease_state = "HIV-1-seronegative people who inject drugs, placebo arm of the Bangkok Tenofovir Study.",
    dose_range = "Placebo (no active drug).",
    regions = "Bangkok, Thailand (17 drug-treatment clinics).",
    notes = "Placebo recipients of BTS (NCT00119106) who were HIV-negative at enrolment; 20 seroconversions (Figure 1, cumulative events) over up to 348 weeks of follow-up. Single model of a five-study analysis; each study was modelled separately because the collected risk factors differed (Results 3.1)."
  )

  ini({
    # Garcia-Cremades 2022 Table 2, BTS rows (estimate, RSE). Structure
    # from the Supplementary Material 'NONMEM control stream file for BTS
    # study'; its $THETA block holds initial estimates, the final
    # estimates are Table 2.
    lhaz_base <- log(0.0005)
    label("Baseline hazard of HIV infection for the reference individual (1/week)") # Table 2 BTS theta_lambda = 0.0005 (23%)
    cov_sexf_haz <- 2.33
    label("Fractional change in hazard for female sex at birth (unitless)") # Table 2 BTS theta_Sex(Female) = 2.33 (52%); theta_Sex(Male) = 0
    cov_drug_inj_daily_haz <- 2.22
    label("Fractional change in hazard for daily drug injection (unitless)") # Table 2 BTS theta_DrugFrequency(Daily) = 2.22 (67%); theta_DrugFrequency(Weekly) = 0
    # No between-subject variability: the control stream carries
    # '$OMEGA 0 FIX' on the baseline hazard.
  })
  model({
    haz_base <- exp(lhaz_base)

    hazard <- haz_base *
      (1 + cov_sexf_haz * SEXF) *
      (1 + cov_drug_inj_daily_haz * DRUG_INJ_DAILY)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
