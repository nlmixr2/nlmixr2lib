GarciaCremades_2022_hiv_partners_prep <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to HIV-1 seroconversion in",
    "the HIV-negative partners of HIV-serodiscordant heterosexual couples",
    "receiving PLACEBO in the Partners PrEP trial (NCT00557245; n = 1574, 57",
    "infections; Garcia-Cremades 2022). Constant (exponential) baseline",
    "hazard of 0.000166 infections per week, multiplied linearly by a",
    "piecewise-linear age term with its knot at 34 years (1 - 0.253 * (AGE -",
    "34) at or below 34 years, 1 + 0.0579 * (AGE - 34) above), by (1 + 0.742",
    "* SEXF) and by (1 - 0.0828 * (N_CHILDREN - 3)). The reference",
    "individual is a 34-year-old man with three children. No drug exposure",
    "term: this is the background HIV risk without PrEP. Time is in weeks.",
    "Outputs `hazard` (1/week), the cumulative hazard state `cumhaz` and",
    "`sur`, the probability of remaining HIV-uninfected. The linear",
    "children term makes the hazard negative above 15.1 children (the cohort",
    "spans 0-21). Sister models from the same paper:",
    "GarciaCremades_2022_hiv_iprex, GarciaCremades_2022_hiv_voice,",
    "GarciaCremades_2022_hiv_bts, GarciaCremades_2022_hiv_tdf2.",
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
    "Estimates from Table 2 (Partners PrEP rows); model code from the",
    "Supplementary Material, 'NONMEM control stream file for Partners PrEP",
    "study'.",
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
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Piecewise-linear effect with its knot at 34 years, the Partners PrEP median (Supplementary Table S1c: median 34, range 17-64): 1 + cov_age_le34_haz * (AGE - 34) for AGE <= 34 and 1 + cov_age_gt34_haz * (AGE - 34) above. Risk falls with age up to 34 and rises again after (Supplementary Additional Results). Control stream: IF(AGE.LE.34.00) BASEAGE = (1 + THETA(2)*(AGE - 34)); IF(AGE.GT.34.00) BASEAGE = (1 + THETA(3)*(AGE - 34)).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex at birth, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male; 953 of 1574 = 61 percent)",
      notes = "Hazard multiplier 1 + cov_sexf_haz * SEXF. Control stream: IF(SEX.EQ.0) BASESEX = 1 (male); IF(SEX.EQ.1) BASESEX = (1 + THETA(4)) (female); same orientation as SEXF. 621 of 1574 (39 percent) female (Supplementary Table S1c).",
      source_name = "SEX"
    ),
    N_CHILDREN = list(
      description = "Number of children the participant has (men and women)",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect centred on 3 children, the Partners PrEP median (Supplementary Table S1c: median 3, range 0-21). The multiplier 1 + cov_n_children_haz * (N_CHILDREN - 3) reaches 0 at 15.1 children and is negative above it. Control stream: BASEPARI = (1 + THETA(5)*(PARI - 3)). Not the same quantity as the VOICE live-birth count N_LIVE_BIRTHS in GarciaCremades_2022_hiv_voice: this cohort is mixed-sex and the count is of children, with a different reference (3, not 1) and slope.",
      source_name = "PARI"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1574L,
    n_events = 57L,
    n_studies = 1L,
    age_range = "17-64 years (median 34)",
    weight_range = "39-164 kg (median 60)",
    sex_female_pct = 39,
    race_ethnicity = "Not tabulated; participants enrolled in Kenya and Uganda.",
    disease_state = "HIV-1-seronegative partners in HIV-serodiscordant heterosexual couples (99 percent married), placebo arm of the Partners PrEP trial.",
    dose_range = "Placebo (no active drug).",
    regions = "Uganda (56 percent), Kenya (44 percent).",
    notes = "Placebo recipients of Partners PrEP (NCT00557245) who were HIV-negative at enrolment, with monthly HIV testing; 57 seroconversions (Figure 1, cumulative events). The partner's viral load was a significant predictor in the covariate search but was not retained because it was missing for more than 90 percent of participants (Table 2 footnote). Single model of a five-study analysis; each study was modelled separately because the collected risk factors differed (Results 3.1)."
  )

  ini({
    # Garcia-Cremades 2022 Table 2, Partners PrEP rows (estimate, RSE).
    # Structure from the Supplementary Material 'NONMEM control stream
    # file for Partners PrEP study'; its $THETA block holds initial
    # estimates, the final estimates are Table 2.
    lhaz_base <- log(0.000166)
    label("Baseline hazard of HIV infection for the reference individual (1/week)") # Table 2 Partners PrEP theta_lambda = 0.000166 (43%)
    cov_age_le34_haz <- -0.253
    label("Fractional change in hazard per year of age, at or below 34 years (1/year)") # Table 2 Partners PrEP theta_Age1 = -0.253 (65%)
    cov_age_gt34_haz <- 0.0579
    label("Fractional change in hazard per year of age, above 34 years (1/year)") # Table 2 Partners PrEP theta_Age2 = 0.0579 (145%)
    cov_sexf_haz <- 0.742
    label("Fractional change in hazard for female sex at birth (unitless)") # Table 2 Partners PrEP theta_Sex(Female) = 0.742 (62%); theta_Sex(Male) = 0
    cov_n_children_haz <- -0.0828
    label("Fractional change in hazard per child above three (unitless)") # Table 2 Partners PrEP theta_Children = -0.0828 (82%)
    # No between-subject variability: the control stream carries
    # '$OMEGA 0 FIX' on the baseline hazard.
  })
  model({
    haz_base <- exp(lhaz_base)

    # Table 2: piecewise-linear age term, both branches equal to 1 at the
    # 34-year knot.
    if (AGE <= 34) {
      fage <- 1 + cov_age_le34_haz * (AGE - 34)
    } else {
      fage <- 1 + cov_age_gt34_haz * (AGE - 34)
    }

    hazard <- haz_base * fage *
      (1 + cov_sexf_haz * SEXF) *
      (1 + cov_n_children_haz * (N_CHILDREN - 3))

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
