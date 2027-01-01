Schmulenson_2020_capecitabine_hfs <- function() {
  description <- paste(
    "Minimal continuous-time Markov model (mCTMM) of patient-reported",
    "hand-foot syndrome (HFS) severity (CTCAE-based grades 0 to 3) in adults",
    "with cancer (mainly colorectal and breast) on oral capecitabine",
    "monotherapy or combination therapy given 14 days on / 7 days off in",
    "3-week cycles (Schmulenson 2020). Four probability states, one per",
    "grade, exchange probability only between adjacent grades; the",
    "transition rate constants follow from one mean equilibration time (MET)",
    "and the equilibrium grade probabilities of a proportional-odds model",
    "whose grade >= 1 logit intercept rises linearly with the absolute daily",
    "capecitabine dose (centred on 3000 mg/day). Time is in therapy cycles.",
    "Every patient starts in grade 0; for the Markov property the four",
    "states are replaced one-hot by the observed grade after each",
    "observation (evid = 5 records in the event table placed after the",
    "observation record, solved with nonmem = TRUE so rxSolve keeps that",
    "order), as in the authors' NONMEM code.",
    sep = " "
  )
  reference <- paste(
    "Schmulenson E, Krolop L, Simons S, Ringsdorf S, Ko YD, Jaehde U.",
    "Evaluation of patient-reported severity of hand-foot syndrome under",
    "capecitabine using a Markov modeling approach.",
    "Cancer Chemother Pharmacol. 2020;86(4):501-508.",
    "doi:10.1007/s00280-020-04128-7.",
    sep = " "
  )
  vignette <- "Schmulenson_2020_capecitabine_hfs"
  units <- list(
    time = "cycle (21 days)",
    dosing = "mg/day (absolute daily capecitabine dose, carried as the covariate DOSE_CAPECITABINE_MGD)",
    concentration = "(probability; HFS grade 0-3)"
  )

  # Markov state-occupancy probabilities of the four patient-reported HFS
  # grade states (s_<state> namespace of data-raw/registers/compartments/).
  paper_specific_compartments <- c("s_hfs0", "s_hfs1", "s_hfs2", "s_hfs3")
  compartmentData <- list(
    s_hfs0 = list(
      analyte = "probability of HFS grade 0",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_hfs1 = list(
      analyte = "probability of HFS grade 1",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_hfs2 = list(
      analyte = "probability of HFS grade 2",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_hfs3 = list(
      analyte = "probability of HFS grade 3",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    DOSE_CAPECITABINE_MGD = list(
      description = "Absolute daily capecitabine dose in force during the current therapy cycle (total of the two daily doses)",
      units = "mg/day",
      type = "continuous",
      notes = "Time-varying between cycles (Methods 'dose was tested as a time-varying covariate between therapy cycles'). Set to 0 after treatment discontinuation (Results). Carry the cycle's value on the record that opens the cycle (rxode2 locf); NONMEM read it from the record that closes the cycle. Reference: 3000 mg/day (population median; the dose effect is centred on it).",
      source_name = "DOSEDAY"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Screened on the logit intercept and on MET (Table 2, dOFV -3.454 and -1.348); not retained.",
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on the logit intercept and on MET (Table 2, dOFV -0.077 and -0.132); not retained.",
      source_name = "AGE"
    ),
    TUMTP_BREAST = list(
      description = "Breast cancer, 1 = yes",
      units = "(binary)",
      type = "binary",
      reference_category = "other tumour entity",
      notes = "Screened (Table 2, dOFV -1.274 and -0.139); not retained.",
      source_name = "MAMMA"
    ),
    TUMTP_CRC = list(
      description = "Colorectal cancer, 1 = yes",
      units = "(binary)",
      type = "binary",
      reference_category = "other tumour entity",
      notes = "Screened (Table 2, dOFV -1.978 and -0.467); not retained.",
      source_name = "COLON"
    ),
    TUMTP_OTHER = list(
      description = "Tumour entity other than colorectal or breast cancer, 1 = yes",
      units = "(binary)",
      type = "binary",
      reference_category = "colorectal or breast cancer",
      notes = "Screened (Table 2, dOFV -0.391 and +0.488); not retained.",
      source_name = "OTHER"
    ),
    CONMED_CHEMO = list(
      description = "Capecitabine given in combination therapy, 1 = yes, 0 = capecitabine monotherapy",
      units = "(binary)",
      type = "binary",
      reference_category = "capecitabine monotherapy",
      notes = "The source column is the inverse indicator MONO (monotherapy yes/no), CONMED_CHEMO = 1 - MONO. Screened (Table 2, dOFV -1.358 and +1.006); not retained. Overall MEMS adherence (three groups) and a time effect were also screened and not retained.",
      source_name = "MONO"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 150L,
    n_studies = 2L,
    n_observations = 911L,
    age_range = "28-93 years (median 62)",
    weight_range = "not collected",
    sex_female_pct = 101 / 150 * 100,
    race_ethnicity = "not reported (German multicentre cohorts)",
    disease_state = "Capecitabine-naive adults with cancer: colorectal 71, breast 67, other 12; capecitabine monotherapy 71, combination therapy 79.",
    dose_range = "Absolute daily capecitabine dose 1000-5000 mg/day (median 3000), twice daily, 14 days on / 7 days off per 3-week cycle; dose modifications at the oncologists' discretion.",
    regions = "Germany (two prospective observational cohort studies on pharmaceutical care and adherence, University of Bonn)",
    biomarkers = "Patient-reported HFS grade (questionnaire based on CTCAE v3.0 grades 0-3), the maximum grade per cycle, reported after each cycle; up to six assessments per patient (mean 5.2 cycles). Patients were taken as grade 0 before the first cycle.",
    notes = "Table 1 of Schmulenson 2020. 33 patients had treatment interruptions and 56 discontinued; 25 patients returned questionnaires after discontinuation and were kept with dose 0."
  )

  ini({
    # Final estimates, Schmulenson 2020 Table 3; the same values are the
    # $THETA / $OMEGA entries of the NONMEM code (Supplementary file 1).
    logit_grade_ge1 <- 1.81; label("Logit intercept for HFS grade >= 1 at 3000 mg/day (unitless)") # Table 3: alpha1 = 1.81 (RSE 14%); Supplement THETA(1)
    dlogit_grade_ge2 <- -1.80; label("Increment b2 such that alpha2 = alpha1 + b2; logit scale (unitless)") # Table 3: b2 = -1.80 (RSE 11%); Supplement THETA(2), upper bound 0
    dlogit_grade_ge3 <- -2.08; label("Increment b3 such that alpha3 = alpha2 + b3; logit scale (unitless)") # Table 3: b3 = -2.08 (RSE 13%); Supplement THETA(3), upper bound 0
    ltime_constant_equilibration <- log(1.09); label("Mean equilibration time MET; in treatment cycles (not stated)") # Table 3: MET = 1.09 cycle (RSE 10%); Supplement THETA(4)
    cov_dose_logit_grade_ge1 <- 8.33e-4; label("Linear effect of the absolute daily dose on the cumulative logits (1/(mg/day))") # Table 3: ThetaDose = 8.33 x 10^-4 (RSE 24%); Supplement THETA(5) = 0.00083

    # Table 3 reports the IIV as standard deviations; variance = SD^2.
    etalogit_grade_ge1 ~ 1.2544 # Table 3: omega alpha1 = 1.12 SD, additive on the logit (Supplement OMEGA 1.25)
    etaltime_constant_equilibration ~ 0.293764 # Table 3: omega MET = 0.542 SD, exponential (Supplement OMEGA 0.294)
  })

  model({
    # Logit of the cumulative equilibrium probabilities (Eqs. 2, 3, 7;
    # Supplement $DES A1, LGE1-LGE3). The dose effect and the eta enter the
    # grade >= 1 intercept and so shift all three cumulative logits.
    lge1 <- logit_grade_ge1 + etalogit_grade_ge1 + cov_dose_logit_grade_ge1 * (DOSE_CAPECITABINE_MGD - 3000)
    lge2 <- lge1 + dlogit_grade_ge2
    lge3 <- lge2 + dlogit_grade_ge3

    pge1 <- expit(lge1)
    pge2 <- expit(lge2)
    pge3 <- expit(lge3)

    # Equilibrium probability of each grade (Supplement P0-P3).
    pss0 <- 1 - pge1
    pss1 <- pge1 - pge2
    pss2 <- pge2 - pge3
    pss3 <- pge3

    # Transition rate constants of the mCTMM (Supplement L01-L32):
    # L01 = 1 / (MET * (1 + P0 / P1)), L10 = L01 * P0 / P1, and so on.
    time_constant_equilibration <- exp(ltime_constant_equilibration + etaltime_constant_equilibration)
    lambda01 <- 1 / (time_constant_equilibration * (1 + pss0 / pss1))
    lambda10 <- lambda01 * pss0 / pss1
    lambda12 <- 1 / (time_constant_equilibration * (1 + pss1 / pss2))
    lambda21 <- lambda12 * pss1 / pss2
    lambda23 <- 1 / (time_constant_equilibration * (1 + pss2 / pss3))
    lambda32 <- lambda23 * pss2 / pss3

    # Probability of each grade (Eq. 1; Supplement DADT(1)-DADT(4)).
    d/dt(s_hfs0) <- lambda10 * s_hfs1 - lambda01 * s_hfs0
    d/dt(s_hfs1) <- lambda01 * s_hfs0 + lambda21 * s_hfs2 - (lambda10 + lambda12) * s_hfs1
    d/dt(s_hfs2) <- lambda12 * s_hfs1 + lambda32 * s_hfs3 - (lambda21 + lambda23) * s_hfs2
    d/dt(s_hfs3) <- lambda23 * s_hfs2 - lambda32 * s_hfs3

    # Patients were asymptomatic before the first cycle (Methods).
    s_hfs0(0) <- 1

    # Observed grade: category 1 = grade 0, 2 = grade 1, 3 = grade 2,
    # 4 = grade 3 (the NONMEM DV coding 1-4). The likelihood is the state
    # probability of the observed grade (Supplement $ERROR Y = A(DV)).
    p_total <- s_hfs0 + s_hfs1 + s_hfs2 + s_hfs3
    p_hfs0 <- s_hfs0 / p_total
    p_hfs1 <- s_hfs1 / p_total
    p_hfs2 <- s_hfs2 / p_total
    p_hfs3 <- s_hfs3 / p_total

    hfs_grade ~ c(p_hfs0, p_hfs1, p_hfs2)
  })
}
