Mould_2026_infliximab_ada_tte <- function() {
  description <- paste0(
    "Constant-hazard time-to-first anti-drug antibody (ADA) detection ",
    "model in biologic-naive adults with moderately to severely active ",
    "Crohn's disease (CT-P13 3.4 trial, infliximab or CT-P13 5 mg/kg; ",
    "Mould 2026; 7 patients ADA-positive at baseline excluded). The ",
    "hazard is exp(-5.72 + 4.79 * (CL_INDIV - 0.32) - 0.891 * ",
    "CONMED_IMMUNOMOD - 0.00344 * (DOSE - 328)) per day, with the ",
    "individual initial infliximab clearance in L/day and the dose in mg: ",
    "hazard ratios 1.61 per 0.1 L/day of clearance, 0.410 on a ",
    "concomitant immunomodulator and 0.709 per 100 mg. The source calls ",
    "it a Cox proportional-hazards model but prints an estimated ",
    "intercept, so the baseline hazard is constant and the survivor ",
    "function is exp(-hazard * t). The individual initial clearance ",
    "comes from the authors' population PK model of the same trial, ",
    "whose parameter values are not published, and is supplied as the ",
    "CL_INDIV column. Companion logistic model: Mould_2026_infliximab_ada."
  )
  reference <- paste(
    "Mould DR, Kutschera M, Primas C, Reinisch S, Novacek G,",
    "Lichtenberger C, Dervieux T, Bae Y, Lee SH, Lee JH, Reinisch W.",
    "Determination of correlation of clearance with clinical outcomes for",
    "inflammatory bowel disease. World J Gastroenterol.",
    "2026;32(5):113505. doi:10.3748/wjg.v32.i5.113505.",
    sep = " "
  )
  vignette <- "Mould_2026_infliximab"
  units <- list(
    time = "day",
    dosing = "n/a (no drug-dosing events; clearance enters as the CL_INDIV covariate column and dose as the DOSE covariate column)",
    concentration = "probability (the output sur is the probability of remaining free of ADA, not a drug concentration)"
  )

  covariateData <- list(
    CL_INDIV = list(
      description = "Individual initial (first-estimated) infliximab clearance",
      units = "L/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "The individual clearance estimated at the first serum infliximab ",
        "sample by the authors' two-compartment population PK model of the ",
        "CT-P13 3.4 trial (parameter values not published). Enters the log ",
        "hazard linearly, centred on 0.32 L/day (Supplementary Table 5 ",
        "hazard function)."
      ),
      source_name = "CL (initial IFX clearance)"
    ),
    CONMED_IMMUNOMOD = list(
      description = "Concomitant immunomodulator use",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = no concomitant immunomodulator",
      notes = paste0(
        "1 = taking a concomitant immunomodulator (IMM). Figure 3B splits ",
        "the 213 analysed patients into 98 with some and 115 with no ",
        "immunomodulator use; the drug class is not itemised in Mould ",
        "2026."
      ),
      source_name = "IMM"
    ),
    DOSE = list(
      description = "Infliximab dose per infusion",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Per-subject infliximab amount per infusion (5 mg/kg x body weight ",
        "in the CT-P13 3.4 trial). Enters the log hazard linearly, centred ",
        "on 328 mg. In an rxode2 event table put the amt column before ",
        "DOSE, or rxode2 reads DOSE as the dose amount."
      ),
      source_name = "DOSE"
    )
  )

  compartmentData <- list(
    cumhaz = list(
      analyte = "cumulative hazard of first ADA detection",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 213L,
    n_studies = 1L,
    n_observations = "one time to first ADA detection per patient, right-censored; ADA sampled before dosing at weeks 0, 14, 30 and 54",
    disease_state = "Biologic-naive adults with moderately to severely active Crohn's disease (CDAI 220-450), ADA-negative at baseline",
    dose_range = "Infliximab (Remicade) or biosimilar CT-P13 5 mg/kg IV at weeks 0, 2 and 6, then every 8 weeks to week 54, with a switch at week 30 in two of four arms",
    regions = "Multinational (CT-P13 3.4, NCT02096861)",
    co_medication = "98 of 213 patients on a concomitant immunomodulator (Figure 3B numbers at risk)",
    notes = paste0(
      "Mould 2026 Methods, 'CT-P13 study analysis': 220 randomised ",
      "patients less 7 with ADA present at baseline. Figure 3A splits ",
      "the 213 by initial clearance: 50 below 0.25 L/day, 111 from 0.25 ",
      "to below 0.4 L/day and 52 at 0.4 L/day or above. Baseline ",
      "covariates screened: sex, age, body weight, disease duration, ",
      "infliximab dose, initial clearance and concomitant immunomodulator ",
      "use."
    )
  )

  ini({
    # Mould 2026 Supplementary Table 5, 'Hazard Parameters for Time to
    # First ADA', with the hazard function printed above it:
    #   h(t) = exp(b0 + b1 * (CL - 0.32) + b2 * IMM + b3 * (DOSE - 328)).
    # The time unit is days: the Figure 3 Kaplan-Meier time axis runs
    # 0-500 with steps at the week-14, week-30 and week-54 ADA visits
    # (about days 98, 210 and 378).
    lhaz_base <- -5.72; label("Baseline hazard of first ADA detection at CL_INDIV = 0.32 L/day, DOSE = 328 mg and no immunomodulator, log scale (1/day)") # Supplementary Table 5 'Intercept' -5.72 (SE 0.123)
    cov_cl_indiv_haz <- 4.79; label("Log hazard ratio of first ADA detection per L/day of individual initial infliximab clearance (day/L)") # Supplementary Table 5 'B1' 4.79 (SE 0.649), HR 1.61 (1.42-1.83) per 0.1 L/day
    cov_conmed_immunomod_haz <- -0.891; label("Log hazard ratio of first ADA detection on a concomitant immunomodulator (unitless)") # Supplementary Table 5 'B2' -0.891 (SE 0.201), HR 0.410 (0.277-0.608)
    cov_dose_haz <- -0.00344; label("Log hazard ratio of first ADA detection per mg of infliximab dose (1/mg)") # Supplementary Table 5 'B3' -0.00344 (SE 0.00146), HR 0.709 (0.533-0.944) per 100 mg
  })
  model({
    hazard <- exp(lhaz_base + cov_cl_indiv_haz * (CL_INDIV - 0.32) +
      cov_conmed_immunomod_haz * CONMED_IMMUNOMOD +
      cov_dose_haz * (DOSE - 328))

    d/dt(cumhaz) <- hazard
    cumhaz(0) <- 0
    sur <- exp(-cumhaz)

    # Constant hazard: the median time to first ADA solves exp(-hazard * t) = 0.5.
    medtte <- log(2) / hazard
  })
}
