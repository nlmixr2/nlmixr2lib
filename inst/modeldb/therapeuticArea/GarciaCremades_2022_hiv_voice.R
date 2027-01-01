GarciaCremades_2022_hiv_voice <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to HIV-1 seroconversion in",
    "HIV-negative young women at high sexual risk receiving PLACEBO (oral or",
    "vaginal) in the VOICE pre-exposure prophylaxis trial (NCT00705679; n =",
    "2008, 130 infections; Garcia-Cremades 2022). Constant (exponential)",
    "baseline hazard of 0.001 infections per week, multiplied linearly by",
    "(1 + 0.997 * HSV2_POS) * (1 - 0.813 * MARRIED) * (1 - 0.068 * (AGE -",
    "24)) * (1 - 0.443 * (1 - PARTNER_OTHER_SEX)) * (1 + 0.512 * (1 -",
    "PARTNER_FIN_SUPPORT)) * (1 - 0.162 * (N_LIVE_BIRTHS - 1)). The reference",
    "individual is a 24-year-old unmarried HSV-2-seronegative woman with one",
    "live birth, whose primary partner has other partners (or this is",
    "unknown) and provides financial support. No drug exposure term: this is",
    "the background HIV risk without PrEP. Time is in weeks. Outputs",
    "`hazard` (1/week), the cumulative hazard state `cumhaz` and `sur`, the",
    "probability of remaining HIV-uninfected. The linear age and live-birth",
    "terms make the hazard negative above 38.7 years or above 7.2 live",
    "births (the cohort spans 18-40 years and 0-9 live births), so the model",
    "is not valid at those extremes. Sister models from the same paper:",
    "GarciaCremades_2022_hiv_iprex, GarciaCremades_2022_hiv_partners_prep,",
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
    "Estimates from Table 2 (VOICE rows); model code from the Supplementary",
    "Material, 'NONMEM control stream file for VOICE study'.",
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
    HSV2_POS = list(
      description = "1 = herpes simplex virus 2 seropositive at baseline, 0 = seronegative",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HSV-2 seronegative; 1082 of 2008 = 54 percent)",
      notes = "Hazard multiplier 1 + cov_hsv2_pos_haz * HSV2_POS. Control stream: IF(HSV22.EQ.0) BASEHSV22 = 1; IF(HSV22.EQ.1) BASEHSV22 = (1 + THETA(2)); missing (-99, 8 participants) was given the reference value 1, so code a missing result as HSV2_POS = 0. 918 of 2008 (46 percent) seropositive (Supplementary Table S1b).",
      source_name = "HSV22"
    ),
    MARRIED = list(
      description = "1 = married, 0 = not married (single)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not married; 1582 of 2008 = 79 percent)",
      notes = "Hazard multiplier 1 + cov_married_haz * MARRIED (0.187 for married women). Control stream: IF(MARST.NE.3) BASEMARST = 1; IF(MARST.EQ.3) BASEMARST = (1 + THETA(3)), i.e. marital-status code 3 = married. 426 of 2008 (21 percent) married (Supplementary Table S1b).",
      source_name = "MARST == 3"
    ),
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect centred on 24 years, the VOICE median (Supplementary Table S1b: median 24, range 18-40). The multiplier 1 + cov_age_haz * (AGE - 24) reaches 0 at 38.7 years and is negative above it.",
      source_name = "AGE"
    ),
    PARTNER_OTHER_SEX = list(
      description = "1 = the participant's primary sex partner had other sexual partners in the past 3 months, or this is unknown; 0 = the primary partner had no other partners",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (partner had other partners, or unknown; 231 yes + 1299 missing of 2008 = 76 percent)",
      notes = "The coefficient applies to the NON-reference category 0: the hazard multiplier is 1 + cov_partner_other_sex_haz * (1 - PARTNER_OTHER_SEX), i.e. 0.557 when the partner had no other partners (478 of 2008 = 24 percent). Control stream: IF(A_3MPPSO.EQ.1) BASEA_3MPPSO = 1; IF(A_3MPPSO.EQ.-99) BASEA_3MPPSO = 1; IF(A_3MPPSO.EQ.2) BASEA_3MPPSO = (1 + THETA(5)). Missing answers are deliberately grouped with 'yes' because their Kaplan-Meier risk matched that group (Supplementary Additional Results), so code a missing answer as PARTNER_OTHER_SEX = 1.",
      source_name = "A_3MPPSO"
    ),
    PARTNER_FIN_SUPPORT = list(
      description = "1 = the participant's partner provides financial support, 0 = no financial support",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (financial support provided; 1646 of 2008 = 82 percent)",
      notes = "The coefficient applies to the NON-reference category 0: the hazard multiplier is 1 + cov_partner_fin_support_haz * (1 - PARTNER_FIN_SUPPORT), i.e. 1.512 without financial support (348 of 2008 = 17 percent). Control stream: IF(FIN.EQ.1) BASEFIN = 1; IF(FIN.EQ.2) BASEFIN = (1 + THETA(6)); missing (-99, 14 participants) was given the reference value 1, so code a missing answer as PARTNER_FIN_SUPPORT = 1.",
      source_name = "FIN"
    ),
    N_LIVE_BIRTHS = list(
      description = "Number of live births the participant has had",
      units = "(count)",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect centred on 1 live birth, the VOICE median (Supplementary Table S1b: median 1, range 0-9). The multiplier 1 + cov_n_live_births_haz * (N_LIVE_BIRTHS - 1) reaches 0 at 7.2 live births and is negative above it. Control stream: BASECHILD = (1 + THETA(7)*(CHILD - 1)), where the VOICE column CHILD is the number of live births (Table 1, 'No live birth'); the paper calls the predictor 'Number of Children Birth'.",
      source_name = "CHILD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2008L,
    n_events = 130L,
    n_studies = 1L,
    age_range = "18-40 years (median 24)",
    weight_range = "36-157 kg (median 67)",
    sex_female_pct = 100,
    race_ethnicity = "Black/African 98 percent, mixed/other 2 percent (Supplementary Table S1b).",
    disease_state = "HIV-1-seronegative young women at high sexual risk, placebo arms (oral placebo tablet 50 percent, vaginal placebo gel 50 percent) of the VOICE PrEP trial.",
    dose_range = "Placebo (no active drug).",
    regions = "South Africa (81 percent), Zimbabwe (13 percent), Uganda (6 percent).",
    notes = "Placebo recipients of VOICE (MTN-003, NCT00705679) who were HIV-negative at enrolment, with monthly HIV testing; 130 seroconversions (Figure 1, cumulative events). Single model of a five-study analysis; each study was modelled separately because the collected risk factors differed (Results 3.1)."
  )

  ini({
    # Garcia-Cremades 2022 Table 2, VOICE rows (estimate, RSE). Structure
    # from the Supplementary Material 'NONMEM control stream file for
    # VOICE study'; its $THETA block holds initial estimates, the final
    # estimates are Table 2.
    lhaz_base <- log(0.001)
    label("Baseline hazard of HIV infection for the reference individual (1/week)") # Table 2 VOICE theta_lambda = 0.001 (15%)
    cov_hsv2_pos_haz <- 0.997
    label("Fractional change in hazard for HSV-2 seropositivity (unitless)") # Table 2 VOICE theta_HSV2(+) = 0.997 (37%); theta_HSV2(-) = 0
    cov_married_haz <- -0.813
    label("Fractional change in hazard for married women (unitless)") # Table 2 VOICE theta_Marital(Married) = -0.813 (12%); theta_Marital(No Married) = 0
    cov_age_haz <- -0.068
    label("Fractional change in hazard per year of age above 24 years (1/year)") # Table 2 VOICE theta_Age = -0.068 (26%)
    cov_partner_other_sex_haz <- -0.443
    label("Fractional change in hazard when the primary partner has no other sex partners (unitless)") # Table 2 VOICE theta_Partner(No extra sex) = -0.443 (32%); theta_Partner(Extra sex) = 0
    cov_partner_fin_support_haz <- 0.512
    label("Fractional change in hazard when the partner provides no financial support (unitless)") # Table 2 VOICE theta_Support(No) = 0.512 (60%); theta_Support(Yes) = 0
    cov_n_live_births_haz <- -0.162
    label("Fractional change in hazard per live birth above one (unitless)") # Table 2 VOICE theta_Children = -0.162 (84%)
    # No between-subject variability: the control stream carries
    # '$OMEGA 0 FIX' on the baseline hazard.
  })
  model({
    haz_base <- exp(lhaz_base)

    # Table 2: lambda = theta_lambda times the product of the six linear
    # predictor factors, each 1 + theta * (...).
    hazard <- haz_base *
      (1 + cov_hsv2_pos_haz * HSV2_POS) *
      (1 + cov_married_haz * MARRIED) *
      (1 + cov_age_haz * (AGE - 24)) *
      (1 + cov_partner_other_sex_haz * (1 - PARTNER_OTHER_SEX)) *
      (1 + cov_partner_fin_support_haz * (1 - PARTNER_FIN_SUPPORT)) *
      (1 + cov_n_live_births_haz * (N_LIVE_BIRTHS - 1))

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
