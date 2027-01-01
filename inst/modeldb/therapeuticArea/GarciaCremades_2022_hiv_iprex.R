GarciaCremades_2022_hiv_iprex <- function() {
  description <- paste(
    "Parametric time-to-event model for the time to HIV-1 seroconversion in",
    "HIV-negative men who have sex with men and transgender women receiving",
    "PLACEBO in the iPrEx pre-exposure prophylaxis trial (NCT00458393; n =",
    "1218, 83 infections; Garcia-Cremades 2022). Constant (exponential)",
    "baseline hazard of 0.00103 infections per week, multiplied linearly by",
    "(1 - 0.73 * (1 - RECEPTIVE_ANAL_NO_CONDOM)) * (1 - 0.0305 * (AGE - 24))",
    "* (1 + 0.64 * SYPHILIS_POS). The reference individual is 24 years old,",
    "reports condomless receptive anal intercourse in the 3 months before",
    "screening and is syphilis-negative. No drug exposure term: this is the",
    "background HIV risk without PrEP. Time is in weeks. Outputs `hazard`",
    "(1/week), the cumulative hazard state `cumhaz` and `sur`, the",
    "probability of remaining HIV-uninfected. The linear age term makes the",
    "hazard negative above 56.8 years (the cohort spans 18-64 years), so the",
    "model is not valid for the oldest participants. Sister models from the",
    "same paper: GarciaCremades_2022_hiv_voice,",
    "GarciaCremades_2022_hiv_partners_prep, GarciaCremades_2022_hiv_bts,",
    "GarciaCremades_2022_hiv_tdf2.",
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
    "Estimates from Table 2 (iPrEx rows); model code from the Supplementary",
    "Material, 'NONMEM control stream file for iPrEx study'.",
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
    RECEPTIVE_ANAL_NO_CONDOM = list(
      description = "1 = any condomless receptive anal intercourse in the 3 months before screening, 0 = none (all receptive anal intercourse condom-protected, or none)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (condomless receptive anal intercourse reported; 734 of 1218 = 60 percent of the iPrEx placebo arm)",
      notes = "The coefficient applies to the NON-reference category 0: the hazard multiplier is 1 + cov_receptive_anal_no_condom_haz * (1 - RECEPTIVE_ANAL_NO_CONDOM), i.e. 0.27 for participants who did not report condomless receptive anal intercourse (484 of 1218 = 40 percent; Supplementary Table S1a). Control stream: IF(SCCRAI.EQ.1) BASESCCRAI = 1; IF(SCCRAI.EQ.0) BASESCCRAI = (1 + THETA(2)). Time-fixed baseline value.",
      source_name = "SCCRAI"
    ),
    AGE = list(
      description = "Age at enrolment",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect centred on 24 years, the iPrEx median (Supplementary Table S1a: median 24, range 18-64). The multiplier 1 + cov_age_haz * (AGE - 24) reaches 0 at 56.8 years and is negative above it.",
      source_name = "AGE"
    ),
    SYPHILIS_POS = list(
      description = "1 = syphilis RPR seroreactive at baseline, 0 = non-reactive",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (RPR non-reactive; 1040 of 1218 = 85 percent)",
      notes = "Hazard multiplier 1 + cov_syphilis_pos_haz * SYPHILIS_POS. Control stream: IF(SYP.EQ.0) BASESYP = 1; IF(SYP.EQ.1) BASESYP = (1 + THETA(4)). 178 of 1218 (15 percent) RPR-positive (Supplementary Table S1a). Retained on the strength of the Kaplan-Meier plot although p > 0.05 (Supplementary Additional Results).",
      source_name = "SYP"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1218L,
    n_events = 83L,
    n_studies = 1L,
    age_range = "18-64 years (median 24)",
    weight_range = "42-177.86 kg (median 65.5)",
    sex_female_pct = 0,
    race_ethnicity = "Mixed/other 70 percent, White 17 percent, Black/African American 8 percent, Asian 5 percent; Latino ethnicity 28 percent (Supplementary Table S1a).",
    disease_state = "HIV-1-seronegative men who have sex with men and transgender women (13 percent transgender) at high risk of HIV acquisition, placebo arm of the iPrEx PrEP trial.",
    dose_range = "Placebo (no active drug).",
    regions = "Peru (56 percent), Brazil (15 percent), Ecuador (12 percent), USA (9 percent), Thailand (5 percent), South Africa (3 percent).",
    notes = "Placebo recipients of iPrEx (NCT00458393) who were HIV-negative at enrolment, with monthly HIV testing; 83 seroconversions (Figure 1, cumulative events). Single model of a five-study analysis; each study was modelled separately because the collected risk factors differed (Results 3.1)."
  )

  ini({
    # Garcia-Cremades 2022 Table 2, iPrEx rows (estimate, RSE). The model
    # is the Supplementary Material control stream 'NONMEM control stream
    # file for iPrEx study': $PK multiplies THETA(1) by the three linear
    # covariate factors, $DES integrates DADT(1) = BASE, and $ERROR gives
    # SUR = EXP(-CHZ). The $THETA block there holds initial estimates; the
    # final estimates are Table 2.
    lhaz_base <- log(0.00103)
    label("Baseline hazard of HIV infection for the reference individual (1/week)") # Table 2 iPrEx theta_lambda = 0.00103 (14%)
    cov_receptive_anal_no_condom_haz <- -0.73
    label("Fractional change in hazard when no condomless receptive anal intercourse is reported (unitless)") # Table 2 iPrEx theta_Receptive(Condom) = -0.73 (12%); theta_Receptive(No condom) = 0
    cov_age_haz <- -0.0305
    label("Fractional change in hazard per year of age above 24 years (1/year)") # Table 2 iPrEx theta_Age = -0.0305 (34%)
    cov_syphilis_pos_haz <- 0.64
    label("Fractional change in hazard for syphilis RPR seroreactivity (unitless)") # Table 2 iPrEx theta_Syphilis(+) = 0.64 (70%); theta_Syphilis(-) = 0
    # No between-subject variability: the control stream carries
    # '$OMEGA 0 FIX' on the baseline hazard.
  })
  model({
    haz_base <- exp(lhaz_base)

    # Table 2 footnote: lambda = theta_lambda * theta_RECEPTIVE' *
    # theta_AGE' * theta_SYPHILIS', each factor 1 + theta * (...).
    hazard <- haz_base *
      (1 + cov_receptive_anal_no_condom_haz * (1 - RECEPTIVE_ANAL_NO_CONDOM)) *
      (1 + cov_age_haz * (AGE - 24)) *
      (1 + cov_syphilis_pos_haz * SYPHILIS_POS)

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)
  })
}
