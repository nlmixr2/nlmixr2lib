LlanosPaez_2021_danirixin <- function() {
  description <- paste(
    "Longitudinal item response theory model (IRM) with minimal continuous-time",
    "Markov components for the 14 daily EXACT (Exacerbations of Chronic Pulmonary",
    "Disease Tool) items in adults with mild-to-moderate COPD receiving oral",
    "danirixin 75 mg twice daily or placebo for 52 weeks on top of standard of care",
    "(phase II trial NCT02130193). A single latent disease-status variable psi",
    "drives every item through a graded-response (two-parameter logistic) curve,",
    "P(score >= k) = expit(a_j * (psi - b_jk)), whose item parameters were",
    "estimated in a first step and held constant in the longitudinal fit. psi",
    "follows a step function: psi = psi_0 before the time of response TR and",
    "psi_0 + RMAX after it, with TR (log-normal) and RMAX (additive normal)",
    "estimated separately for the danirixin and placebo arms (selected by",
    "TRT_DANIRIXIN). Day-to-day dependence of each item's responses is a",
    "first-order minimal continuous-time Markov model: the probabilities of the",
    "4 or 5 ordered scores relax towards the graded-response probabilities",
    "through neighbour-to-neighbour rate constants set by a single mean",
    "equilibrium time (MET), which changes linearly from MET_start on day 0 to",
    "MET_end on day 365. The ODE states are the item-score probabilities",
    "unconditioned on earlier responses; the published likelihood resets them",
    "to the observed score after every diary entry (see the vignette). No PK or",
    "exposure input: the drug effect is the arm-specific step in psi."
  )
  reference <- paste(
    "Llanos-Paez C, Ambery C, Yang S, Tabberer M, Beerahee M, Plan EL, Karlsson MO.",
    "Improved Decision-Making Confidence Using Item-Based Pharmacometric Model:",
    "Illustration with a Phase II Placebo-Controlled Trial.",
    "AAPS J. 2021;23(4):79. doi:10.1208/s12248-021-00600-1.",
    "Parameter estimates from Supplementary Tables S1 (item parameters) and S2",
    "(longitudinal step-function model, separate drug and placebo rows).",
    "The IRT-plus-Markov structure and its NONMEM implementation follow",
    "Germovsek E, Ambery C, Yang S, Beerahee M, Karlsson MO, Plan EL.",
    "A Novel Method for Analysing Frequent Observations from Questionnaires in",
    "Order to Model Patient-Reported Outcomes: Application to EXACT Daily Diary",
    "Data from COPD Patients. AAPS J. 2019;21(4):60. doi:10.1208/s12248-019-0319-9",
    "(model code in its Supplementary Material), and the minimal continuous-time",
    "Markov model of Schindler E, Karlsson MO. AAPS J. 2017;19(5):1424-1435.",
    "doi:10.1208/s12248-017-0109-1."
  )
  vignette <- "LlanosPaez_2021_danirixin"

  paper_specific_compartments <- c(
    "prob0_exact1",
    "prob1_exact1",
    "prob2_exact1",
    "prob3_exact1",
    "prob4_exact1",
    "prob0_exact2",
    "prob1_exact2",
    "prob2_exact2",
    "prob3_exact2",
    "prob4_exact2",
    "prob0_exact3",
    "prob1_exact3",
    "prob2_exact3",
    "prob3_exact3",
    "prob0_exact4",
    "prob1_exact4",
    "prob2_exact4",
    "prob3_exact4",
    "prob4_exact4",
    "prob0_exact5",
    "prob1_exact5",
    "prob2_exact5",
    "prob3_exact5",
    "prob4_exact5",
    "prob0_exact6",
    "prob1_exact6",
    "prob2_exact6",
    "prob3_exact6",
    "prob4_exact6",
    "prob0_exact7",
    "prob1_exact7",
    "prob2_exact7",
    "prob3_exact7",
    "prob4_exact7",
    "prob0_exact8",
    "prob1_exact8",
    "prob2_exact8",
    "prob3_exact8",
    "prob0_exact9",
    "prob1_exact9",
    "prob2_exact9",
    "prob3_exact9",
    "prob4_exact9",
    "prob0_exact10",
    "prob1_exact10",
    "prob2_exact10",
    "prob3_exact10",
    "prob0_exact11",
    "prob1_exact11",
    "prob2_exact11",
    "prob3_exact11",
    "prob0_exact12",
    "prob1_exact12",
    "prob2_exact12",
    "prob3_exact12",
    "prob4_exact12",
    "prob0_exact13",
    "prob1_exact13",
    "prob2_exact13",
    "prob3_exact13",
    "prob4_exact13",
    "prob0_exact14",
    "prob1_exact14",
    "prob2_exact14",
    "prob3_exact14"
  )

  units <- list(
    time = "day",
    dosing = "(none; the drug effect is an arm-specific step in the latent variable, with no dose or exposure input)",
    concentration = "(ordinal EXACT item scores 0-3 or 0-4; the ODE states are score probabilities and escore_exact<j> the expected item scores)"
  )

  covariateData <- list(
    TRT_DANIRIXIN = list(
      description = "Randomised-arm indicator: 1 = danirixin 75 mg twice daily, 0 = placebo.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (placebo)",
      notes = "Selects the arm-specific typical values and random effects of the time of response TR and the maximum response RMAX (Table S2 rows 'Step function - drug arm' and 'Step function - placebo arm'). The baseline latent variable and the mean equilibrium time are shared by both arms.",
      source_name = "treatment arm (danirixin or placebo)"
    )
  )

  compartmentData <- list(
    prob0_exact1 = list(
      analyte = "probability that EXACT item 1 (chest congestion) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact1 = list(
      analyte = "probability that EXACT item 1 (chest congestion) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact1 = list(
      analyte = "probability that EXACT item 1 (chest congestion) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact1 = list(
      analyte = "probability that EXACT item 1 (chest congestion) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact1 = list(
      analyte = "probability that EXACT item 1 (chest congestion) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact2 = list(
      analyte = "probability that EXACT item 2 (cough frequency) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact2 = list(
      analyte = "probability that EXACT item 2 (cough frequency) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact2 = list(
      analyte = "probability that EXACT item 2 (cough frequency) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact2 = list(
      analyte = "probability that EXACT item 2 (cough frequency) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact2 = list(
      analyte = "probability that EXACT item 2 (cough frequency) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact3 = list(
      analyte = "probability that EXACT item 3 (mucus quantity) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact3 = list(
      analyte = "probability that EXACT item 3 (mucus quantity) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact3 = list(
      analyte = "probability that EXACT item 3 (mucus quantity) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact3 = list(
      analyte = "probability that EXACT item 3 (mucus quantity) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact4 = list(
      analyte = "probability that EXACT item 4 (difficulty with mucus) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact4 = list(
      analyte = "probability that EXACT item 4 (difficulty with mucus) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact4 = list(
      analyte = "probability that EXACT item 4 (difficulty with mucus) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact4 = list(
      analyte = "probability that EXACT item 4 (difficulty with mucus) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact4 = list(
      analyte = "probability that EXACT item 4 (difficulty with mucus) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact5 = list(
      analyte = "probability that EXACT item 5 (chest discomfort) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact5 = list(
      analyte = "probability that EXACT item 5 (chest discomfort) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact5 = list(
      analyte = "probability that EXACT item 5 (chest discomfort) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact5 = list(
      analyte = "probability that EXACT item 5 (chest discomfort) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact5 = list(
      analyte = "probability that EXACT item 5 (chest discomfort) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact6 = list(
      analyte = "probability that EXACT item 6 (chest tightness) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact6 = list(
      analyte = "probability that EXACT item 6 (chest tightness) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact6 = list(
      analyte = "probability that EXACT item 6 (chest tightness) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact6 = list(
      analyte = "probability that EXACT item 6 (chest tightness) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact6 = list(
      analyte = "probability that EXACT item 6 (chest tightness) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact7 = list(
      analyte = "probability that EXACT item 7 (breathless today) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact7 = list(
      analyte = "probability that EXACT item 7 (breathless today) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact7 = list(
      analyte = "probability that EXACT item 7 (breathless today) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact7 = list(
      analyte = "probability that EXACT item 7 (breathless today) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact7 = list(
      analyte = "probability that EXACT item 7 (breathless today) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact8 = list(
      analyte = "probability that EXACT item 8 (breathless with activity) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact8 = list(
      analyte = "probability that EXACT item 8 (breathless with activity) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact8 = list(
      analyte = "probability that EXACT item 8 (breathless with activity) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact8 = list(
      analyte = "probability that EXACT item 8 (breathless with activity) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact9 = list(
      analyte = "probability that EXACT item 9 (short of breath with personal care) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact9 = list(
      analyte = "probability that EXACT item 9 (short of breath with personal care) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact9 = list(
      analyte = "probability that EXACT item 9 (short of breath with personal care) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact9 = list(
      analyte = "probability that EXACT item 9 (short of breath with personal care) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact9 = list(
      analyte = "probability that EXACT item 9 (short of breath with personal care) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact10 = list(
      analyte = "probability that EXACT item 10 (short of breath with indoor activities) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact10 = list(
      analyte = "probability that EXACT item 10 (short of breath with indoor activities) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact10 = list(
      analyte = "probability that EXACT item 10 (short of breath with indoor activities) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact10 = list(
      analyte = "probability that EXACT item 10 (short of breath with indoor activities) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact11 = list(
      analyte = "probability that EXACT item 11 (short of breath with outdoor activities) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact11 = list(
      analyte = "probability that EXACT item 11 (short of breath with outdoor activities) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact11 = list(
      analyte = "probability that EXACT item 11 (short of breath with outdoor activities) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact11 = list(
      analyte = "probability that EXACT item 11 (short of breath with outdoor activities) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact12 = list(
      analyte = "probability that EXACT item 12 (tired or weak) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact12 = list(
      analyte = "probability that EXACT item 12 (tired or weak) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact12 = list(
      analyte = "probability that EXACT item 12 (tired or weak) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact12 = list(
      analyte = "probability that EXACT item 12 (tired or weak) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact12 = list(
      analyte = "probability that EXACT item 12 (tired or weak) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact13 = list(
      analyte = "probability that EXACT item 13 (sleep disturbance) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact13 = list(
      analyte = "probability that EXACT item 13 (sleep disturbance) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact13 = list(
      analyte = "probability that EXACT item 13 (sleep disturbance) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact13 = list(
      analyte = "probability that EXACT item 13 (sleep disturbance) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob4_exact13 = list(
      analyte = "probability that EXACT item 13 (sleep disturbance) is scored 4",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob0_exact14 = list(
      analyte = "probability that EXACT item 14 (scared or worried) is scored 0",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob1_exact14 = list(
      analyte = "probability that EXACT item 14 (scared or worried) is scored 1",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob2_exact14 = list(
      analyte = "probability that EXACT item 14 (scared or worried) is scored 2",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    ),
    prob3_exact14 = list(
      analyte = "probability that EXACT item 14 (scared or worried) is scored 3",
      units = "(unitless probability)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 93L,
    n_studies = 1L,
    n_arms = 2L,
    age_range = "mean 60.5 years (SD 7.31); danirixin arm mean 62.4 (SD 6.91), placebo arm mean 58.8 (SD 7.32)",
    sex_female_pct = 51.6,
    disease_state = "Symptomatic chronic obstructive pulmonary disease with mild (GOLD 1; 20.4 percent) or moderate (GOLD 2; 79.6 percent) airflow limitation, at risk of exacerbations; 73.1 percent smokers at study start.",
    dose_range = "Oral danirixin 75 mg twice daily (n = 45) or placebo (n = 48) for 52 weeks, on top of standard-of-care treatment.",
    regions = "not stated in the paper",
    biomarkers = "Daily EXACT electronic diary (14 items, 9 scored 0-4 and 5 scored 0-3). E-RS:COPD total (RS-Total, 0-40) is the sum of the 11 respiratory items 1-11, with subscales RS-Breathlessness (items 7-11, 0-17), RS-Cough and Sputum (items 2-4, 0-11) and RS-Chest Symptoms (items 1, 5, 6, 0-12). Baseline RS-Total mean (SD) 11.2 (5.81) danirixin and 11.4 (6.59) placebo.",
    notes = "Phase II randomised placebo-controlled trial NCT02130193 (Lazaar 2018). Baseline characteristics from Table II: FEV1 1.77 L in both arms; FVC 3.28 and 3.39 L. 75 patients (81 percent) reported up to week 52; 18 stopped filling in the diary after a median of 131 days. PK data were not used in the analysis. Female percentage derived from 22 + 23 males of 93."
  )

  paper_specific_parameters <- c(
    "ltr_danirixin",
    "ltr_pbo",
    "rmax_danirixin",
    "rmax_pbo",
    "lmet_start",
    "lmet_end",
    "a_exact1",
    "b1_exact1",
    "db2_exact1",
    "db3_exact1",
    "db4_exact1",
    "a_exact2",
    "b1_exact2",
    "db2_exact2",
    "db3_exact2",
    "db4_exact2",
    "a_exact3",
    "b1_exact3",
    "db2_exact3",
    "db3_exact3",
    "a_exact4",
    "b1_exact4",
    "db2_exact4",
    "db3_exact4",
    "db4_exact4",
    "a_exact5",
    "b1_exact5",
    "db2_exact5",
    "db3_exact5",
    "db4_exact5",
    "a_exact6",
    "b1_exact6",
    "db2_exact6",
    "db3_exact6",
    "db4_exact6",
    "a_exact7",
    "b1_exact7",
    "db2_exact7",
    "db3_exact7",
    "db4_exact7",
    "a_exact8",
    "b1_exact8",
    "db2_exact8",
    "db3_exact8",
    "a_exact9",
    "b1_exact9",
    "db2_exact9",
    "db3_exact9",
    "db4_exact9",
    "a_exact10",
    "b1_exact10",
    "db2_exact10",
    "db3_exact10",
    "a_exact11",
    "b1_exact11",
    "db2_exact11",
    "db3_exact11",
    "a_exact12",
    "b1_exact12",
    "db2_exact12",
    "db3_exact12",
    "db4_exact12",
    "a_exact13",
    "b1_exact13",
    "db2_exact13",
    "db3_exact13",
    "db4_exact13",
    "a_exact14",
    "b1_exact14",
    "db2_exact14",
    "db3_exact14"
  )

  ini({
    # Latent disease-status variable psi (Table S2, step-function rows; the
    # mean of psi at baseline is the identifiability anchor of the IRT scale).
    rbase_latent_disease <- fixed(0)
    label("Typical baseline latent disease status psi_0 (unitless)") # Methods 'Longitudinal Model': baseline mean held at 0; Table S1 'Psi at time = 0' = 0

    # Time of response TR (log-normal) and maximum response RMAX (additive)
    # per arm (Table S2 'Step function - drug arm' / '- placebo arm').
    ltr_danirixin <- log(54.8)
    label("Typical time of response in the danirixin arm (day)") # Table S2 drug-arm TR = 54.8 (RSE 0.29); Results: 54.8 days (SE 15.6)
    ltr_pbo <- log(51.1)
    label("Typical time of response in the placebo arm (day)") # Table S2 placebo-arm TR = 51.1 (RSE 0.38); Results: 51.1 days (SE 18.9)
    rmax_danirixin <- -0.16
    label("Typical maximum response, the step in psi after TR, in the danirixin arm (unitless)") # Table S2 drug-arm RMAX = -0.16 (RSE 1.09); Results: -0.16 (SE 0.18)
    rmax_pbo <- 0.18
    label("Typical maximum response, the step in psi after TR, in the placebo arm (unitless)") # Table S2 placebo-arm RMAX = 0.18 (RSE 0.85); Results: 0.18 (SE 0.15)

    # Mean equilibrium time of the Markov components, linear in time between
    # day 0 (MET_start) and day 365 (MET_end); shared by both arms.
    lmet_start <- log(1.23)
    label("Typical mean equilibrium time at the start of the study, day 0 (day)") # Table S2 MET_start = 1.23 (RSE 0.06); Results: 1.23 days (SE 0.08)
    lmet_end <- log(3.09)
    label("Typical mean equilibrium time at the end of the study, day 365 (day)") # Table S2 MET_end = 3.09 (RSE 0.13); Results: 3.09 days (SE 0.41)

    # Item characteristic functions (Table S1, step 1). Difficulties are
    # parameterised as the first threshold plus positive increments, so the
    # thresholds b_jk = b1 + db2 + ... + dbk increase with k (Germovsek 2019
    # model code, DIFS1..DIFS4). Items scored 0-3 carry no fourth threshold
    # (Table S1 prints DIF4 = 0 with no SE for items 3, 8, 10, 11 and 14).
    # All 70 item parameters were held at their step-1 values in the
    # longitudinal fit (Methods 'Longitudinal Model').

    # Item 1, chest congestion (score 0-4)
    a_exact1 <- fixed(1.05)
    label("EXACT item 1 (chest congestion): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i1 = 1.05 (SE 0.11)
    b1_exact1 <- fixed(-1.54)
    label("EXACT item 1 (chest congestion): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i1 = -1.54 (SE 0.22)
    db2_exact1 <- fixed(2.75)
    label("EXACT item 1 (chest congestion): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i1 = 2.75 (SE 0.28)
    db3_exact1 <- fixed(2.84)
    label("EXACT item 1 (chest congestion): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 third difficulty row of item 1 (printed with the label 'DIF2_i1' a second time) = 2.84 (SE 0.29)
    db4_exact1 <- fixed(3.08)
    label("EXACT item 1 (chest congestion): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i1 = 3.08 (SE 0.34)

    # Item 2, cough frequency (score 0-4)
    a_exact2 <- fixed(0.868)
    label("EXACT item 2 (cough frequency): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i2 = 0.868 (SE 0.09)
    b1_exact2 <- fixed(-3.00)
    label("EXACT item 2 (cough frequency): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i2 = -3.00 (SE 0.34)
    db2_exact2 <- fixed(3.14)
    label("EXACT item 2 (cough frequency): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i2 = 3.14 (SE 0.32)
    db3_exact2 <- fixed(2.76)
    label("EXACT item 2 (cough frequency): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i2 = 2.76 (SE 0.28)
    db4_exact2 <- fixed(4.47)
    label("EXACT item 2 (cough frequency): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i2 = 4.47 (SE 0.47)

    # Item 3, mucus quantity (score 0-3)
    a_exact3 <- fixed(0.505)
    label("EXACT item 3 (mucus quantity): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i3 = 0.505 (SE 0.05)
    b1_exact3 <- fixed(-3.11)
    label("EXACT item 3 (mucus quantity): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i3 = -3.11 (SE 0.36)
    db2_exact3 <- fixed(9.35)
    label("EXACT item 3 (mucus quantity): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i3 = 9.35 (SE 0.97)
    db3_exact3 <- fixed(7.36)
    label("EXACT item 3 (mucus quantity): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i3 = 7.36 (SE 0.82)

    # Item 4, difficulty with mucus (score 0-4)
    a_exact4 <- fixed(1.07)
    label("EXACT item 4 (difficulty with mucus): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i4 = 1.07 (SE 0.11)
    b1_exact4 <- fixed(-0.62)
    label("EXACT item 4 (difficulty with mucus): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i4 = -0.62 (SE 0.16)
    db2_exact4 <- fixed(1.83)
    label("EXACT item 4 (difficulty with mucus): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i4 = 1.83 (SE 0.19)
    db3_exact4 <- fixed(1.91)
    label("EXACT item 4 (difficulty with mucus): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i4 = 1.91 (SE 0.20)
    db4_exact4 <- fixed(1.97)
    label("EXACT item 4 (difficulty with mucus): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i4 = 1.97 (SE 0.21)

    # Item 5, chest discomfort (score 0-4)
    a_exact5 <- fixed(1.68)
    label("EXACT item 5 (chest discomfort): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i5 = 1.68 (SE 0.17)
    b1_exact5 <- fixed(0.02)
    label("EXACT item 5 (chest discomfort): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i5 = 0.02 (SE 0.14)
    db2_exact5 <- fixed(1.62)
    label("EXACT item 5 (chest discomfort): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i5 = 1.62 (SE 0.17)
    db3_exact5 <- fixed(2.26)
    label("EXACT item 5 (chest discomfort): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i5 = 2.26 (SE 0.23)
    db4_exact5 <- fixed(2.53)
    label("EXACT item 5 (chest discomfort): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i5 = 2.53 (SE 0.30)

    # Item 6, chest tightness (score 0-4)
    a_exact6 <- fixed(1.78)
    label("EXACT item 6 (chest tightness): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i6 = 1.78 (SE 0.18)
    b1_exact6 <- fixed(0.07)
    label("EXACT item 6 (chest tightness): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i6 = 0.07 (SE 0.14)
    db2_exact6 <- fixed(1.53)
    label("EXACT item 6 (chest tightness): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i6 = 1.53 (SE 0.16)
    db3_exact6 <- fixed(2.01)
    label("EXACT item 6 (chest tightness): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i6 = 2.01 (SE 0.21)
    db4_exact6 <- fixed(2.35)
    label("EXACT item 6 (chest tightness): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i6 = 2.35 (SE 0.27)

    # Item 7, breathless today (score 0-4)
    a_exact7 <- fixed(3.73)
    label("EXACT item 7 (breathless today): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i7 = 3.73 (SE 0.39)
    b1_exact7 <- fixed(-1.04)
    label("EXACT item 7 (breathless today): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i7 = -1.04 (SE 0.18)
    db2_exact7 <- fixed(1.67)
    label("EXACT item 7 (breathless today): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i7 = 1.67 (SE 0.17)
    db3_exact7 <- fixed(1.76)
    label("EXACT item 7 (breathless today): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i7 = 1.76 (SE 0.18)
    db4_exact7 <- fixed(1.59)
    label("EXACT item 7 (breathless today): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i7 = 1.59 (SE 0.17)

    # Item 8, breathless with activity (score 0-3)
    a_exact8 <- fixed(1.91)
    label("EXACT item 8 (breathless with activity): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i8 = 1.91 (SE 0.20)
    b1_exact8 <- fixed(-1.24)
    label("EXACT item 8 (breathless with activity): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i8 = -1.24 (SE 0.19)
    db2_exact8 <- fixed(2.14)
    label("EXACT item 8 (breathless with activity): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i8 = 2.14 (SE 0.22)
    db3_exact8 <- fixed(1.52)
    label("EXACT item 8 (breathless with activity): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 third difficulty row of item 8 (printed with the label 'DIF2_i8' a second time) = 1.52 (SE 0.16)

    # Item 9, short of breath with personal care (score 0-4)
    a_exact9 <- fixed(2.84)
    label("EXACT item 9 (short of breath with personal care): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i9 = 2.84 (SE 0.29)
    b1_exact9 <- fixed(0.14)
    label("EXACT item 9 (short of breath with personal care): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i9 = 0.14 (SE 0.14)
    db2_exact9 <- fixed(1.10)
    label("EXACT item 9 (short of breath with personal care): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i9 = 1.10 (SE 0.11)
    db3_exact9 <- fixed(1.44)
    label("EXACT item 9 (short of breath with personal care): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i9 = 1.44 (SE 0.15)
    db4_exact9 <- fixed(2.19)
    label("EXACT item 9 (short of breath with personal care): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i9 = 2.19 (SE 0.23)

    # Item 10, short of breath with indoor activities (score 0-3)
    a_exact10 <- fixed(3.25)
    label("EXACT item 10 (short of breath with indoor activities): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i10 = 3.25 (SE 0.34)
    b1_exact10 <- fixed(-0.48)
    label("EXACT item 10 (short of breath with indoor activities): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i10 = -0.48 (SE 0.12)
    db2_exact10 <- fixed(1.43)
    label("EXACT item 10 (short of breath with indoor activities): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i10 = 1.43 (SE 0.15)
    db3_exact10 <- fixed(1.36)
    label("EXACT item 10 (short of breath with indoor activities): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i10 = 1.36 (SE 0.14)

    # Item 11, short of breath with outdoor activities (score 0-3)
    a_exact11 <- fixed(2.30)
    label("EXACT item 11 (short of breath with outdoor activities): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i11 = 2.30 (SE 0.24)
    b1_exact11 <- fixed(-0.82)
    label("EXACT item 11 (short of breath with outdoor activities): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i11 = -0.82 (SE 0.17)
    db2_exact11 <- fixed(1.45)
    label("EXACT item 11 (short of breath with outdoor activities): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i11 = 1.45 (SE 0.15)
    db3_exact11 <- fixed(1.38)
    label("EXACT item 11 (short of breath with outdoor activities): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i11 = 1.38 (SE 0.14)

    # Item 12, tired or weak (score 0-4)
    a_exact12 <- fixed(1.24)
    label("EXACT item 12 (tired or weak): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i12 = 1.24 (SE 0.13)
    b1_exact12 <- fixed(-0.93)
    label("EXACT item 12 (tired or weak): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i12 = -0.93 (SE 0.17)
    db2_exact12 <- fixed(2.28)
    label("EXACT item 12 (tired or weak): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i12 = 2.28 (SE 0.23)
    db3_exact12 <- fixed(1.68)
    label("EXACT item 12 (tired or weak): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i12 = 1.68 (SE 0.17)
    db4_exact12 <- fixed(1.58)
    label("EXACT item 12 (tired or weak): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i12 = 1.58 (SE 0.17)

    # Item 13, sleep disturbance (score 0-4)
    a_exact13 <- fixed(0.56)
    label("EXACT item 13 (sleep disturbance): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i13 = 0.56 (SE 0.06)
    b1_exact13 <- fixed(-0.83)
    label("EXACT item 13 (sleep disturbance): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i13 = -0.83 (SE 0.17)
    db2_exact13 <- fixed(3.68)
    label("EXACT item 13 (sleep disturbance): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i13 = 3.68 (SE 0.38)
    db3_exact13 <- fixed(3.79)
    label("EXACT item 13 (sleep disturbance): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i13 = 3.79 (SE 0.40)
    db4_exact13 <- fixed(4.95)
    label("EXACT item 13 (sleep disturbance): increment from the difficulty of a score of 3 or more to that of 4 or more (unitless)") # Table S1 DIF4_i13 = 4.95 (SE 0.55)

    # Item 14, scared or worried (score 0-3)
    a_exact14 <- fixed(1.05)
    label("EXACT item 14 (scared or worried): discrimination of the graded-response curve (unitless)") # Table S1 DIS_i14 = 1.05 (SE 0.11)
    b1_exact14 <- fixed(0.15)
    label("EXACT item 14 (scared or worried): difficulty of a score of 1 or more on the latent scale (unitless)") # Table S1 DIF1_i14 = 0.15 (SE 0.14)
    db2_exact14 <- fixed(1.88)
    label("EXACT item 14 (scared or worried): increment from the difficulty of a score of 1 or more to that of 2 or more (unitless)") # Table S1 DIF2_i14 = 1.88 (SE 0.19)
    db3_exact14 <- fixed(2.41)
    label("EXACT item 14 (scared or worried): increment from the difficulty of a score of 2 or more to that of 3 or more (unitless)") # Table S1 DIF3_i14 = 2.41 (SE 0.25)

    # Inter-individual variability (Table S2 omega^2 columns, variances).
    etarbase_latent_disease ~ 1.54 # Table S2 omega^2 of the baseline latent variable = 1.54 (RSE 0.11), both arms
    etaltr_danirixin ~ 1.71 # Table S2 drug-arm omega^2 of TR = 1.71 (RSE 0.23), exponential
    etaltr_pbo ~ 4.02 # Table S2 placebo-arm omega^2 of TR = 4.02 (RSE 0.16), exponential
    etarmax_danirixin ~ 1.35 # Table S2 drug-arm omega^2 of RMAX = 1.35 (RSE 0.15), additive
    etarmax_pbo ~ 1.03 # Table S2 placebo-arm omega^2 of RMAX = 1.03 (RSE 0.08), additive
    etalmet_start ~ 0.36 # Table S2 omega^2 of MET_start = 0.36 (RSE 0.09), exponential
    etalmet_end ~ 1.68 # Table S2 omega^2 of MET_end = 1.68 (RSE 0.11), exponential
  })

  model({
    # Latent disease status: step function (Eq. 7) with arm-specific TR and RMAX.
    psi_base <- rbase_latent_disease + etarbase_latent_disease
    tr_danirixin <- exp(ltr_danirixin + etaltr_danirixin)
    tr_pbo <- exp(ltr_pbo + etaltr_pbo)
    rmax_i_danirixin <- rmax_danirixin + etarmax_danirixin
    rmax_i_pbo <- rmax_pbo + etarmax_pbo
    tr <- TRT_DANIRIXIN * tr_danirixin + (1 - TRT_DANIRIXIN) * tr_pbo
    rmax <- TRT_DANIRIXIN * rmax_i_danirixin + (1 - TRT_DANIRIXIN) * rmax_i_pbo
    psi <- psi_base
    if (t > tr) {
      psi <- psi_base + rmax
    }

    # Mean equilibrium time, linear between day 0 and day 365.
    met_start <- exp(lmet_start + etalmet_start)
    met_end <- exp(lmet_end + etalmet_end)
    met <- met_end * (t / 365) + met_start * (1 - t / 365)

    # Score probabilities are floored at 1e-16 before forming the rate
    # constants, as in the Germovsek 2019 model code.
    pfloor <- 1e-16

    # Per item: thresholds b_jk, graded-response probabilities (Eqs. 1-2),
    # neighbour rate constants lambda_{k,k+1} = 1 / (MET * (1 + P_k / P_k+1))
    # and lambda_{k+1,k} = lambda_{k,k+1} * P_k / P_k+1 (Germovsek 2019
    # Eqs. 4-6), and the score-probability ODEs (Germovsek 2019 Eqs. 7-11),
    # started at the graded-response probabilities of day 0.

    # Item 1, chest congestion (score 0-4)
    bk1_exact1 <- b1_exact1
    bk2_exact1 <- bk1_exact1 + db2_exact1
    bk3_exact1 <- bk2_exact1 + db3_exact1
    bk4_exact1 <- bk3_exact1 + db4_exact1
    pge1_exact1 <- expit(a_exact1 * (psi - bk1_exact1))
    pge2_exact1 <- expit(a_exact1 * (psi - bk2_exact1))
    pge3_exact1 <- expit(a_exact1 * (psi - bk3_exact1))
    pge4_exact1 <- expit(a_exact1 * (psi - bk4_exact1))
    pss0_exact1 <- max(1 - pge1_exact1, pfloor)
    pss1_exact1 <- max(pge1_exact1 - pge2_exact1, pfloor)
    pss2_exact1 <- max(pge2_exact1 - pge3_exact1, pfloor)
    pss3_exact1 <- max(pge3_exact1 - pge4_exact1, pfloor)
    pss4_exact1 <- max(pge4_exact1, pfloor)
    lam01_exact1 <- 1 / (met * (1 + pss0_exact1 / pss1_exact1))
    lam10_exact1 <- lam01_exact1 * pss0_exact1 / pss1_exact1
    lam12_exact1 <- 1 / (met * (1 + pss1_exact1 / pss2_exact1))
    lam21_exact1 <- lam12_exact1 * pss1_exact1 / pss2_exact1
    lam23_exact1 <- 1 / (met * (1 + pss2_exact1 / pss3_exact1))
    lam32_exact1 <- lam23_exact1 * pss2_exact1 / pss3_exact1
    lam34_exact1 <- 1 / (met * (1 + pss3_exact1 / pss4_exact1))
    lam43_exact1 <- lam34_exact1 * pss3_exact1 / pss4_exact1
    prob0_exact1(0) <- pss0_exact1
    prob1_exact1(0) <- pss1_exact1
    prob2_exact1(0) <- pss2_exact1
    prob3_exact1(0) <- pss3_exact1
    prob4_exact1(0) <- pss4_exact1
    d/dt(prob0_exact1) <- -(lam01_exact1) * prob0_exact1 + lam10_exact1 * prob1_exact1
    d/dt(prob1_exact1) <- -(lam10_exact1 + lam12_exact1) * prob1_exact1 + lam01_exact1 * prob0_exact1 + lam21_exact1 * prob2_exact1
    d/dt(prob2_exact1) <- -(lam21_exact1 + lam23_exact1) * prob2_exact1 + lam12_exact1 * prob1_exact1 + lam32_exact1 * prob3_exact1
    d/dt(prob3_exact1) <- -(lam32_exact1 + lam34_exact1) * prob3_exact1 + lam23_exact1 * prob2_exact1 + lam43_exact1 * prob4_exact1
    d/dt(prob4_exact1) <- -(lam43_exact1) * prob4_exact1 + lam34_exact1 * prob3_exact1
    escore_exact1 <- 1 * prob1_exact1 + 2 * prob2_exact1 + 3 * prob3_exact1 + 4 * prob4_exact1

    # Item 2, cough frequency (score 0-4)
    bk1_exact2 <- b1_exact2
    bk2_exact2 <- bk1_exact2 + db2_exact2
    bk3_exact2 <- bk2_exact2 + db3_exact2
    bk4_exact2 <- bk3_exact2 + db4_exact2
    pge1_exact2 <- expit(a_exact2 * (psi - bk1_exact2))
    pge2_exact2 <- expit(a_exact2 * (psi - bk2_exact2))
    pge3_exact2 <- expit(a_exact2 * (psi - bk3_exact2))
    pge4_exact2 <- expit(a_exact2 * (psi - bk4_exact2))
    pss0_exact2 <- max(1 - pge1_exact2, pfloor)
    pss1_exact2 <- max(pge1_exact2 - pge2_exact2, pfloor)
    pss2_exact2 <- max(pge2_exact2 - pge3_exact2, pfloor)
    pss3_exact2 <- max(pge3_exact2 - pge4_exact2, pfloor)
    pss4_exact2 <- max(pge4_exact2, pfloor)
    lam01_exact2 <- 1 / (met * (1 + pss0_exact2 / pss1_exact2))
    lam10_exact2 <- lam01_exact2 * pss0_exact2 / pss1_exact2
    lam12_exact2 <- 1 / (met * (1 + pss1_exact2 / pss2_exact2))
    lam21_exact2 <- lam12_exact2 * pss1_exact2 / pss2_exact2
    lam23_exact2 <- 1 / (met * (1 + pss2_exact2 / pss3_exact2))
    lam32_exact2 <- lam23_exact2 * pss2_exact2 / pss3_exact2
    lam34_exact2 <- 1 / (met * (1 + pss3_exact2 / pss4_exact2))
    lam43_exact2 <- lam34_exact2 * pss3_exact2 / pss4_exact2
    prob0_exact2(0) <- pss0_exact2
    prob1_exact2(0) <- pss1_exact2
    prob2_exact2(0) <- pss2_exact2
    prob3_exact2(0) <- pss3_exact2
    prob4_exact2(0) <- pss4_exact2
    d/dt(prob0_exact2) <- -(lam01_exact2) * prob0_exact2 + lam10_exact2 * prob1_exact2
    d/dt(prob1_exact2) <- -(lam10_exact2 + lam12_exact2) * prob1_exact2 + lam01_exact2 * prob0_exact2 + lam21_exact2 * prob2_exact2
    d/dt(prob2_exact2) <- -(lam21_exact2 + lam23_exact2) * prob2_exact2 + lam12_exact2 * prob1_exact2 + lam32_exact2 * prob3_exact2
    d/dt(prob3_exact2) <- -(lam32_exact2 + lam34_exact2) * prob3_exact2 + lam23_exact2 * prob2_exact2 + lam43_exact2 * prob4_exact2
    d/dt(prob4_exact2) <- -(lam43_exact2) * prob4_exact2 + lam34_exact2 * prob3_exact2
    escore_exact2 <- 1 * prob1_exact2 + 2 * prob2_exact2 + 3 * prob3_exact2 + 4 * prob4_exact2

    # Item 3, mucus quantity (score 0-3)
    bk1_exact3 <- b1_exact3
    bk2_exact3 <- bk1_exact3 + db2_exact3
    bk3_exact3 <- bk2_exact3 + db3_exact3
    pge1_exact3 <- expit(a_exact3 * (psi - bk1_exact3))
    pge2_exact3 <- expit(a_exact3 * (psi - bk2_exact3))
    pge3_exact3 <- expit(a_exact3 * (psi - bk3_exact3))
    pss0_exact3 <- max(1 - pge1_exact3, pfloor)
    pss1_exact3 <- max(pge1_exact3 - pge2_exact3, pfloor)
    pss2_exact3 <- max(pge2_exact3 - pge3_exact3, pfloor)
    pss3_exact3 <- max(pge3_exact3, pfloor)
    lam01_exact3 <- 1 / (met * (1 + pss0_exact3 / pss1_exact3))
    lam10_exact3 <- lam01_exact3 * pss0_exact3 / pss1_exact3
    lam12_exact3 <- 1 / (met * (1 + pss1_exact3 / pss2_exact3))
    lam21_exact3 <- lam12_exact3 * pss1_exact3 / pss2_exact3
    lam23_exact3 <- 1 / (met * (1 + pss2_exact3 / pss3_exact3))
    lam32_exact3 <- lam23_exact3 * pss2_exact3 / pss3_exact3
    prob0_exact3(0) <- pss0_exact3
    prob1_exact3(0) <- pss1_exact3
    prob2_exact3(0) <- pss2_exact3
    prob3_exact3(0) <- pss3_exact3
    d/dt(prob0_exact3) <- -(lam01_exact3) * prob0_exact3 + lam10_exact3 * prob1_exact3
    d/dt(prob1_exact3) <- -(lam10_exact3 + lam12_exact3) * prob1_exact3 + lam01_exact3 * prob0_exact3 + lam21_exact3 * prob2_exact3
    d/dt(prob2_exact3) <- -(lam21_exact3 + lam23_exact3) * prob2_exact3 + lam12_exact3 * prob1_exact3 + lam32_exact3 * prob3_exact3
    d/dt(prob3_exact3) <- -(lam32_exact3) * prob3_exact3 + lam23_exact3 * prob2_exact3
    escore_exact3 <- 1 * prob1_exact3 + 2 * prob2_exact3 + 3 * prob3_exact3

    # Item 4, difficulty with mucus (score 0-4)
    bk1_exact4 <- b1_exact4
    bk2_exact4 <- bk1_exact4 + db2_exact4
    bk3_exact4 <- bk2_exact4 + db3_exact4
    bk4_exact4 <- bk3_exact4 + db4_exact4
    pge1_exact4 <- expit(a_exact4 * (psi - bk1_exact4))
    pge2_exact4 <- expit(a_exact4 * (psi - bk2_exact4))
    pge3_exact4 <- expit(a_exact4 * (psi - bk3_exact4))
    pge4_exact4 <- expit(a_exact4 * (psi - bk4_exact4))
    pss0_exact4 <- max(1 - pge1_exact4, pfloor)
    pss1_exact4 <- max(pge1_exact4 - pge2_exact4, pfloor)
    pss2_exact4 <- max(pge2_exact4 - pge3_exact4, pfloor)
    pss3_exact4 <- max(pge3_exact4 - pge4_exact4, pfloor)
    pss4_exact4 <- max(pge4_exact4, pfloor)
    lam01_exact4 <- 1 / (met * (1 + pss0_exact4 / pss1_exact4))
    lam10_exact4 <- lam01_exact4 * pss0_exact4 / pss1_exact4
    lam12_exact4 <- 1 / (met * (1 + pss1_exact4 / pss2_exact4))
    lam21_exact4 <- lam12_exact4 * pss1_exact4 / pss2_exact4
    lam23_exact4 <- 1 / (met * (1 + pss2_exact4 / pss3_exact4))
    lam32_exact4 <- lam23_exact4 * pss2_exact4 / pss3_exact4
    lam34_exact4 <- 1 / (met * (1 + pss3_exact4 / pss4_exact4))
    lam43_exact4 <- lam34_exact4 * pss3_exact4 / pss4_exact4
    prob0_exact4(0) <- pss0_exact4
    prob1_exact4(0) <- pss1_exact4
    prob2_exact4(0) <- pss2_exact4
    prob3_exact4(0) <- pss3_exact4
    prob4_exact4(0) <- pss4_exact4
    d/dt(prob0_exact4) <- -(lam01_exact4) * prob0_exact4 + lam10_exact4 * prob1_exact4
    d/dt(prob1_exact4) <- -(lam10_exact4 + lam12_exact4) * prob1_exact4 + lam01_exact4 * prob0_exact4 + lam21_exact4 * prob2_exact4
    d/dt(prob2_exact4) <- -(lam21_exact4 + lam23_exact4) * prob2_exact4 + lam12_exact4 * prob1_exact4 + lam32_exact4 * prob3_exact4
    d/dt(prob3_exact4) <- -(lam32_exact4 + lam34_exact4) * prob3_exact4 + lam23_exact4 * prob2_exact4 + lam43_exact4 * prob4_exact4
    d/dt(prob4_exact4) <- -(lam43_exact4) * prob4_exact4 + lam34_exact4 * prob3_exact4
    escore_exact4 <- 1 * prob1_exact4 + 2 * prob2_exact4 + 3 * prob3_exact4 + 4 * prob4_exact4

    # Item 5, chest discomfort (score 0-4)
    bk1_exact5 <- b1_exact5
    bk2_exact5 <- bk1_exact5 + db2_exact5
    bk3_exact5 <- bk2_exact5 + db3_exact5
    bk4_exact5 <- bk3_exact5 + db4_exact5
    pge1_exact5 <- expit(a_exact5 * (psi - bk1_exact5))
    pge2_exact5 <- expit(a_exact5 * (psi - bk2_exact5))
    pge3_exact5 <- expit(a_exact5 * (psi - bk3_exact5))
    pge4_exact5 <- expit(a_exact5 * (psi - bk4_exact5))
    pss0_exact5 <- max(1 - pge1_exact5, pfloor)
    pss1_exact5 <- max(pge1_exact5 - pge2_exact5, pfloor)
    pss2_exact5 <- max(pge2_exact5 - pge3_exact5, pfloor)
    pss3_exact5 <- max(pge3_exact5 - pge4_exact5, pfloor)
    pss4_exact5 <- max(pge4_exact5, pfloor)
    lam01_exact5 <- 1 / (met * (1 + pss0_exact5 / pss1_exact5))
    lam10_exact5 <- lam01_exact5 * pss0_exact5 / pss1_exact5
    lam12_exact5 <- 1 / (met * (1 + pss1_exact5 / pss2_exact5))
    lam21_exact5 <- lam12_exact5 * pss1_exact5 / pss2_exact5
    lam23_exact5 <- 1 / (met * (1 + pss2_exact5 / pss3_exact5))
    lam32_exact5 <- lam23_exact5 * pss2_exact5 / pss3_exact5
    lam34_exact5 <- 1 / (met * (1 + pss3_exact5 / pss4_exact5))
    lam43_exact5 <- lam34_exact5 * pss3_exact5 / pss4_exact5
    prob0_exact5(0) <- pss0_exact5
    prob1_exact5(0) <- pss1_exact5
    prob2_exact5(0) <- pss2_exact5
    prob3_exact5(0) <- pss3_exact5
    prob4_exact5(0) <- pss4_exact5
    d/dt(prob0_exact5) <- -(lam01_exact5) * prob0_exact5 + lam10_exact5 * prob1_exact5
    d/dt(prob1_exact5) <- -(lam10_exact5 + lam12_exact5) * prob1_exact5 + lam01_exact5 * prob0_exact5 + lam21_exact5 * prob2_exact5
    d/dt(prob2_exact5) <- -(lam21_exact5 + lam23_exact5) * prob2_exact5 + lam12_exact5 * prob1_exact5 + lam32_exact5 * prob3_exact5
    d/dt(prob3_exact5) <- -(lam32_exact5 + lam34_exact5) * prob3_exact5 + lam23_exact5 * prob2_exact5 + lam43_exact5 * prob4_exact5
    d/dt(prob4_exact5) <- -(lam43_exact5) * prob4_exact5 + lam34_exact5 * prob3_exact5
    escore_exact5 <- 1 * prob1_exact5 + 2 * prob2_exact5 + 3 * prob3_exact5 + 4 * prob4_exact5

    # Item 6, chest tightness (score 0-4)
    bk1_exact6 <- b1_exact6
    bk2_exact6 <- bk1_exact6 + db2_exact6
    bk3_exact6 <- bk2_exact6 + db3_exact6
    bk4_exact6 <- bk3_exact6 + db4_exact6
    pge1_exact6 <- expit(a_exact6 * (psi - bk1_exact6))
    pge2_exact6 <- expit(a_exact6 * (psi - bk2_exact6))
    pge3_exact6 <- expit(a_exact6 * (psi - bk3_exact6))
    pge4_exact6 <- expit(a_exact6 * (psi - bk4_exact6))
    pss0_exact6 <- max(1 - pge1_exact6, pfloor)
    pss1_exact6 <- max(pge1_exact6 - pge2_exact6, pfloor)
    pss2_exact6 <- max(pge2_exact6 - pge3_exact6, pfloor)
    pss3_exact6 <- max(pge3_exact6 - pge4_exact6, pfloor)
    pss4_exact6 <- max(pge4_exact6, pfloor)
    lam01_exact6 <- 1 / (met * (1 + pss0_exact6 / pss1_exact6))
    lam10_exact6 <- lam01_exact6 * pss0_exact6 / pss1_exact6
    lam12_exact6 <- 1 / (met * (1 + pss1_exact6 / pss2_exact6))
    lam21_exact6 <- lam12_exact6 * pss1_exact6 / pss2_exact6
    lam23_exact6 <- 1 / (met * (1 + pss2_exact6 / pss3_exact6))
    lam32_exact6 <- lam23_exact6 * pss2_exact6 / pss3_exact6
    lam34_exact6 <- 1 / (met * (1 + pss3_exact6 / pss4_exact6))
    lam43_exact6 <- lam34_exact6 * pss3_exact6 / pss4_exact6
    prob0_exact6(0) <- pss0_exact6
    prob1_exact6(0) <- pss1_exact6
    prob2_exact6(0) <- pss2_exact6
    prob3_exact6(0) <- pss3_exact6
    prob4_exact6(0) <- pss4_exact6
    d/dt(prob0_exact6) <- -(lam01_exact6) * prob0_exact6 + lam10_exact6 * prob1_exact6
    d/dt(prob1_exact6) <- -(lam10_exact6 + lam12_exact6) * prob1_exact6 + lam01_exact6 * prob0_exact6 + lam21_exact6 * prob2_exact6
    d/dt(prob2_exact6) <- -(lam21_exact6 + lam23_exact6) * prob2_exact6 + lam12_exact6 * prob1_exact6 + lam32_exact6 * prob3_exact6
    d/dt(prob3_exact6) <- -(lam32_exact6 + lam34_exact6) * prob3_exact6 + lam23_exact6 * prob2_exact6 + lam43_exact6 * prob4_exact6
    d/dt(prob4_exact6) <- -(lam43_exact6) * prob4_exact6 + lam34_exact6 * prob3_exact6
    escore_exact6 <- 1 * prob1_exact6 + 2 * prob2_exact6 + 3 * prob3_exact6 + 4 * prob4_exact6

    # Item 7, breathless today (score 0-4)
    bk1_exact7 <- b1_exact7
    bk2_exact7 <- bk1_exact7 + db2_exact7
    bk3_exact7 <- bk2_exact7 + db3_exact7
    bk4_exact7 <- bk3_exact7 + db4_exact7
    pge1_exact7 <- expit(a_exact7 * (psi - bk1_exact7))
    pge2_exact7 <- expit(a_exact7 * (psi - bk2_exact7))
    pge3_exact7 <- expit(a_exact7 * (psi - bk3_exact7))
    pge4_exact7 <- expit(a_exact7 * (psi - bk4_exact7))
    pss0_exact7 <- max(1 - pge1_exact7, pfloor)
    pss1_exact7 <- max(pge1_exact7 - pge2_exact7, pfloor)
    pss2_exact7 <- max(pge2_exact7 - pge3_exact7, pfloor)
    pss3_exact7 <- max(pge3_exact7 - pge4_exact7, pfloor)
    pss4_exact7 <- max(pge4_exact7, pfloor)
    lam01_exact7 <- 1 / (met * (1 + pss0_exact7 / pss1_exact7))
    lam10_exact7 <- lam01_exact7 * pss0_exact7 / pss1_exact7
    lam12_exact7 <- 1 / (met * (1 + pss1_exact7 / pss2_exact7))
    lam21_exact7 <- lam12_exact7 * pss1_exact7 / pss2_exact7
    lam23_exact7 <- 1 / (met * (1 + pss2_exact7 / pss3_exact7))
    lam32_exact7 <- lam23_exact7 * pss2_exact7 / pss3_exact7
    lam34_exact7 <- 1 / (met * (1 + pss3_exact7 / pss4_exact7))
    lam43_exact7 <- lam34_exact7 * pss3_exact7 / pss4_exact7
    prob0_exact7(0) <- pss0_exact7
    prob1_exact7(0) <- pss1_exact7
    prob2_exact7(0) <- pss2_exact7
    prob3_exact7(0) <- pss3_exact7
    prob4_exact7(0) <- pss4_exact7
    d/dt(prob0_exact7) <- -(lam01_exact7) * prob0_exact7 + lam10_exact7 * prob1_exact7
    d/dt(prob1_exact7) <- -(lam10_exact7 + lam12_exact7) * prob1_exact7 + lam01_exact7 * prob0_exact7 + lam21_exact7 * prob2_exact7
    d/dt(prob2_exact7) <- -(lam21_exact7 + lam23_exact7) * prob2_exact7 + lam12_exact7 * prob1_exact7 + lam32_exact7 * prob3_exact7
    d/dt(prob3_exact7) <- -(lam32_exact7 + lam34_exact7) * prob3_exact7 + lam23_exact7 * prob2_exact7 + lam43_exact7 * prob4_exact7
    d/dt(prob4_exact7) <- -(lam43_exact7) * prob4_exact7 + lam34_exact7 * prob3_exact7
    escore_exact7 <- 1 * prob1_exact7 + 2 * prob2_exact7 + 3 * prob3_exact7 + 4 * prob4_exact7

    # Item 8, breathless with activity (score 0-3)
    bk1_exact8 <- b1_exact8
    bk2_exact8 <- bk1_exact8 + db2_exact8
    bk3_exact8 <- bk2_exact8 + db3_exact8
    pge1_exact8 <- expit(a_exact8 * (psi - bk1_exact8))
    pge2_exact8 <- expit(a_exact8 * (psi - bk2_exact8))
    pge3_exact8 <- expit(a_exact8 * (psi - bk3_exact8))
    pss0_exact8 <- max(1 - pge1_exact8, pfloor)
    pss1_exact8 <- max(pge1_exact8 - pge2_exact8, pfloor)
    pss2_exact8 <- max(pge2_exact8 - pge3_exact8, pfloor)
    pss3_exact8 <- max(pge3_exact8, pfloor)
    lam01_exact8 <- 1 / (met * (1 + pss0_exact8 / pss1_exact8))
    lam10_exact8 <- lam01_exact8 * pss0_exact8 / pss1_exact8
    lam12_exact8 <- 1 / (met * (1 + pss1_exact8 / pss2_exact8))
    lam21_exact8 <- lam12_exact8 * pss1_exact8 / pss2_exact8
    lam23_exact8 <- 1 / (met * (1 + pss2_exact8 / pss3_exact8))
    lam32_exact8 <- lam23_exact8 * pss2_exact8 / pss3_exact8
    prob0_exact8(0) <- pss0_exact8
    prob1_exact8(0) <- pss1_exact8
    prob2_exact8(0) <- pss2_exact8
    prob3_exact8(0) <- pss3_exact8
    d/dt(prob0_exact8) <- -(lam01_exact8) * prob0_exact8 + lam10_exact8 * prob1_exact8
    d/dt(prob1_exact8) <- -(lam10_exact8 + lam12_exact8) * prob1_exact8 + lam01_exact8 * prob0_exact8 + lam21_exact8 * prob2_exact8
    d/dt(prob2_exact8) <- -(lam21_exact8 + lam23_exact8) * prob2_exact8 + lam12_exact8 * prob1_exact8 + lam32_exact8 * prob3_exact8
    d/dt(prob3_exact8) <- -(lam32_exact8) * prob3_exact8 + lam23_exact8 * prob2_exact8
    escore_exact8 <- 1 * prob1_exact8 + 2 * prob2_exact8 + 3 * prob3_exact8

    # Item 9, short of breath with personal care (score 0-4)
    bk1_exact9 <- b1_exact9
    bk2_exact9 <- bk1_exact9 + db2_exact9
    bk3_exact9 <- bk2_exact9 + db3_exact9
    bk4_exact9 <- bk3_exact9 + db4_exact9
    pge1_exact9 <- expit(a_exact9 * (psi - bk1_exact9))
    pge2_exact9 <- expit(a_exact9 * (psi - bk2_exact9))
    pge3_exact9 <- expit(a_exact9 * (psi - bk3_exact9))
    pge4_exact9 <- expit(a_exact9 * (psi - bk4_exact9))
    pss0_exact9 <- max(1 - pge1_exact9, pfloor)
    pss1_exact9 <- max(pge1_exact9 - pge2_exact9, pfloor)
    pss2_exact9 <- max(pge2_exact9 - pge3_exact9, pfloor)
    pss3_exact9 <- max(pge3_exact9 - pge4_exact9, pfloor)
    pss4_exact9 <- max(pge4_exact9, pfloor)
    lam01_exact9 <- 1 / (met * (1 + pss0_exact9 / pss1_exact9))
    lam10_exact9 <- lam01_exact9 * pss0_exact9 / pss1_exact9
    lam12_exact9 <- 1 / (met * (1 + pss1_exact9 / pss2_exact9))
    lam21_exact9 <- lam12_exact9 * pss1_exact9 / pss2_exact9
    lam23_exact9 <- 1 / (met * (1 + pss2_exact9 / pss3_exact9))
    lam32_exact9 <- lam23_exact9 * pss2_exact9 / pss3_exact9
    lam34_exact9 <- 1 / (met * (1 + pss3_exact9 / pss4_exact9))
    lam43_exact9 <- lam34_exact9 * pss3_exact9 / pss4_exact9
    prob0_exact9(0) <- pss0_exact9
    prob1_exact9(0) <- pss1_exact9
    prob2_exact9(0) <- pss2_exact9
    prob3_exact9(0) <- pss3_exact9
    prob4_exact9(0) <- pss4_exact9
    d/dt(prob0_exact9) <- -(lam01_exact9) * prob0_exact9 + lam10_exact9 * prob1_exact9
    d/dt(prob1_exact9) <- -(lam10_exact9 + lam12_exact9) * prob1_exact9 + lam01_exact9 * prob0_exact9 + lam21_exact9 * prob2_exact9
    d/dt(prob2_exact9) <- -(lam21_exact9 + lam23_exact9) * prob2_exact9 + lam12_exact9 * prob1_exact9 + lam32_exact9 * prob3_exact9
    d/dt(prob3_exact9) <- -(lam32_exact9 + lam34_exact9) * prob3_exact9 + lam23_exact9 * prob2_exact9 + lam43_exact9 * prob4_exact9
    d/dt(prob4_exact9) <- -(lam43_exact9) * prob4_exact9 + lam34_exact9 * prob3_exact9
    escore_exact9 <- 1 * prob1_exact9 + 2 * prob2_exact9 + 3 * prob3_exact9 + 4 * prob4_exact9

    # Item 10, short of breath with indoor activities (score 0-3)
    bk1_exact10 <- b1_exact10
    bk2_exact10 <- bk1_exact10 + db2_exact10
    bk3_exact10 <- bk2_exact10 + db3_exact10
    pge1_exact10 <- expit(a_exact10 * (psi - bk1_exact10))
    pge2_exact10 <- expit(a_exact10 * (psi - bk2_exact10))
    pge3_exact10 <- expit(a_exact10 * (psi - bk3_exact10))
    pss0_exact10 <- max(1 - pge1_exact10, pfloor)
    pss1_exact10 <- max(pge1_exact10 - pge2_exact10, pfloor)
    pss2_exact10 <- max(pge2_exact10 - pge3_exact10, pfloor)
    pss3_exact10 <- max(pge3_exact10, pfloor)
    lam01_exact10 <- 1 / (met * (1 + pss0_exact10 / pss1_exact10))
    lam10_exact10 <- lam01_exact10 * pss0_exact10 / pss1_exact10
    lam12_exact10 <- 1 / (met * (1 + pss1_exact10 / pss2_exact10))
    lam21_exact10 <- lam12_exact10 * pss1_exact10 / pss2_exact10
    lam23_exact10 <- 1 / (met * (1 + pss2_exact10 / pss3_exact10))
    lam32_exact10 <- lam23_exact10 * pss2_exact10 / pss3_exact10
    prob0_exact10(0) <- pss0_exact10
    prob1_exact10(0) <- pss1_exact10
    prob2_exact10(0) <- pss2_exact10
    prob3_exact10(0) <- pss3_exact10
    d/dt(prob0_exact10) <- -(lam01_exact10) * prob0_exact10 + lam10_exact10 * prob1_exact10
    d/dt(prob1_exact10) <- -(lam10_exact10 + lam12_exact10) * prob1_exact10 + lam01_exact10 * prob0_exact10 + lam21_exact10 * prob2_exact10
    d/dt(prob2_exact10) <- -(lam21_exact10 + lam23_exact10) * prob2_exact10 + lam12_exact10 * prob1_exact10 + lam32_exact10 * prob3_exact10
    d/dt(prob3_exact10) <- -(lam32_exact10) * prob3_exact10 + lam23_exact10 * prob2_exact10
    escore_exact10 <- 1 * prob1_exact10 + 2 * prob2_exact10 + 3 * prob3_exact10

    # Item 11, short of breath with outdoor activities (score 0-3)
    bk1_exact11 <- b1_exact11
    bk2_exact11 <- bk1_exact11 + db2_exact11
    bk3_exact11 <- bk2_exact11 + db3_exact11
    pge1_exact11 <- expit(a_exact11 * (psi - bk1_exact11))
    pge2_exact11 <- expit(a_exact11 * (psi - bk2_exact11))
    pge3_exact11 <- expit(a_exact11 * (psi - bk3_exact11))
    pss0_exact11 <- max(1 - pge1_exact11, pfloor)
    pss1_exact11 <- max(pge1_exact11 - pge2_exact11, pfloor)
    pss2_exact11 <- max(pge2_exact11 - pge3_exact11, pfloor)
    pss3_exact11 <- max(pge3_exact11, pfloor)
    lam01_exact11 <- 1 / (met * (1 + pss0_exact11 / pss1_exact11))
    lam10_exact11 <- lam01_exact11 * pss0_exact11 / pss1_exact11
    lam12_exact11 <- 1 / (met * (1 + pss1_exact11 / pss2_exact11))
    lam21_exact11 <- lam12_exact11 * pss1_exact11 / pss2_exact11
    lam23_exact11 <- 1 / (met * (1 + pss2_exact11 / pss3_exact11))
    lam32_exact11 <- lam23_exact11 * pss2_exact11 / pss3_exact11
    prob0_exact11(0) <- pss0_exact11
    prob1_exact11(0) <- pss1_exact11
    prob2_exact11(0) <- pss2_exact11
    prob3_exact11(0) <- pss3_exact11
    d/dt(prob0_exact11) <- -(lam01_exact11) * prob0_exact11 + lam10_exact11 * prob1_exact11
    d/dt(prob1_exact11) <- -(lam10_exact11 + lam12_exact11) * prob1_exact11 + lam01_exact11 * prob0_exact11 + lam21_exact11 * prob2_exact11
    d/dt(prob2_exact11) <- -(lam21_exact11 + lam23_exact11) * prob2_exact11 + lam12_exact11 * prob1_exact11 + lam32_exact11 * prob3_exact11
    d/dt(prob3_exact11) <- -(lam32_exact11) * prob3_exact11 + lam23_exact11 * prob2_exact11
    escore_exact11 <- 1 * prob1_exact11 + 2 * prob2_exact11 + 3 * prob3_exact11

    # Item 12, tired or weak (score 0-4)
    bk1_exact12 <- b1_exact12
    bk2_exact12 <- bk1_exact12 + db2_exact12
    bk3_exact12 <- bk2_exact12 + db3_exact12
    bk4_exact12 <- bk3_exact12 + db4_exact12
    pge1_exact12 <- expit(a_exact12 * (psi - bk1_exact12))
    pge2_exact12 <- expit(a_exact12 * (psi - bk2_exact12))
    pge3_exact12 <- expit(a_exact12 * (psi - bk3_exact12))
    pge4_exact12 <- expit(a_exact12 * (psi - bk4_exact12))
    pss0_exact12 <- max(1 - pge1_exact12, pfloor)
    pss1_exact12 <- max(pge1_exact12 - pge2_exact12, pfloor)
    pss2_exact12 <- max(pge2_exact12 - pge3_exact12, pfloor)
    pss3_exact12 <- max(pge3_exact12 - pge4_exact12, pfloor)
    pss4_exact12 <- max(pge4_exact12, pfloor)
    lam01_exact12 <- 1 / (met * (1 + pss0_exact12 / pss1_exact12))
    lam10_exact12 <- lam01_exact12 * pss0_exact12 / pss1_exact12
    lam12_exact12 <- 1 / (met * (1 + pss1_exact12 / pss2_exact12))
    lam21_exact12 <- lam12_exact12 * pss1_exact12 / pss2_exact12
    lam23_exact12 <- 1 / (met * (1 + pss2_exact12 / pss3_exact12))
    lam32_exact12 <- lam23_exact12 * pss2_exact12 / pss3_exact12
    lam34_exact12 <- 1 / (met * (1 + pss3_exact12 / pss4_exact12))
    lam43_exact12 <- lam34_exact12 * pss3_exact12 / pss4_exact12
    prob0_exact12(0) <- pss0_exact12
    prob1_exact12(0) <- pss1_exact12
    prob2_exact12(0) <- pss2_exact12
    prob3_exact12(0) <- pss3_exact12
    prob4_exact12(0) <- pss4_exact12
    d/dt(prob0_exact12) <- -(lam01_exact12) * prob0_exact12 + lam10_exact12 * prob1_exact12
    d/dt(prob1_exact12) <- -(lam10_exact12 + lam12_exact12) * prob1_exact12 + lam01_exact12 * prob0_exact12 + lam21_exact12 * prob2_exact12
    d/dt(prob2_exact12) <- -(lam21_exact12 + lam23_exact12) * prob2_exact12 + lam12_exact12 * prob1_exact12 + lam32_exact12 * prob3_exact12
    d/dt(prob3_exact12) <- -(lam32_exact12 + lam34_exact12) * prob3_exact12 + lam23_exact12 * prob2_exact12 + lam43_exact12 * prob4_exact12
    d/dt(prob4_exact12) <- -(lam43_exact12) * prob4_exact12 + lam34_exact12 * prob3_exact12
    escore_exact12 <- 1 * prob1_exact12 + 2 * prob2_exact12 + 3 * prob3_exact12 + 4 * prob4_exact12

    # Item 13, sleep disturbance (score 0-4)
    bk1_exact13 <- b1_exact13
    bk2_exact13 <- bk1_exact13 + db2_exact13
    bk3_exact13 <- bk2_exact13 + db3_exact13
    bk4_exact13 <- bk3_exact13 + db4_exact13
    pge1_exact13 <- expit(a_exact13 * (psi - bk1_exact13))
    pge2_exact13 <- expit(a_exact13 * (psi - bk2_exact13))
    pge3_exact13 <- expit(a_exact13 * (psi - bk3_exact13))
    pge4_exact13 <- expit(a_exact13 * (psi - bk4_exact13))
    pss0_exact13 <- max(1 - pge1_exact13, pfloor)
    pss1_exact13 <- max(pge1_exact13 - pge2_exact13, pfloor)
    pss2_exact13 <- max(pge2_exact13 - pge3_exact13, pfloor)
    pss3_exact13 <- max(pge3_exact13 - pge4_exact13, pfloor)
    pss4_exact13 <- max(pge4_exact13, pfloor)
    lam01_exact13 <- 1 / (met * (1 + pss0_exact13 / pss1_exact13))
    lam10_exact13 <- lam01_exact13 * pss0_exact13 / pss1_exact13
    lam12_exact13 <- 1 / (met * (1 + pss1_exact13 / pss2_exact13))
    lam21_exact13 <- lam12_exact13 * pss1_exact13 / pss2_exact13
    lam23_exact13 <- 1 / (met * (1 + pss2_exact13 / pss3_exact13))
    lam32_exact13 <- lam23_exact13 * pss2_exact13 / pss3_exact13
    lam34_exact13 <- 1 / (met * (1 + pss3_exact13 / pss4_exact13))
    lam43_exact13 <- lam34_exact13 * pss3_exact13 / pss4_exact13
    prob0_exact13(0) <- pss0_exact13
    prob1_exact13(0) <- pss1_exact13
    prob2_exact13(0) <- pss2_exact13
    prob3_exact13(0) <- pss3_exact13
    prob4_exact13(0) <- pss4_exact13
    d/dt(prob0_exact13) <- -(lam01_exact13) * prob0_exact13 + lam10_exact13 * prob1_exact13
    d/dt(prob1_exact13) <- -(lam10_exact13 + lam12_exact13) * prob1_exact13 + lam01_exact13 * prob0_exact13 + lam21_exact13 * prob2_exact13
    d/dt(prob2_exact13) <- -(lam21_exact13 + lam23_exact13) * prob2_exact13 + lam12_exact13 * prob1_exact13 + lam32_exact13 * prob3_exact13
    d/dt(prob3_exact13) <- -(lam32_exact13 + lam34_exact13) * prob3_exact13 + lam23_exact13 * prob2_exact13 + lam43_exact13 * prob4_exact13
    d/dt(prob4_exact13) <- -(lam43_exact13) * prob4_exact13 + lam34_exact13 * prob3_exact13
    escore_exact13 <- 1 * prob1_exact13 + 2 * prob2_exact13 + 3 * prob3_exact13 + 4 * prob4_exact13

    # Item 14, scared or worried (score 0-3)
    bk1_exact14 <- b1_exact14
    bk2_exact14 <- bk1_exact14 + db2_exact14
    bk3_exact14 <- bk2_exact14 + db3_exact14
    pge1_exact14 <- expit(a_exact14 * (psi - bk1_exact14))
    pge2_exact14 <- expit(a_exact14 * (psi - bk2_exact14))
    pge3_exact14 <- expit(a_exact14 * (psi - bk3_exact14))
    pss0_exact14 <- max(1 - pge1_exact14, pfloor)
    pss1_exact14 <- max(pge1_exact14 - pge2_exact14, pfloor)
    pss2_exact14 <- max(pge2_exact14 - pge3_exact14, pfloor)
    pss3_exact14 <- max(pge3_exact14, pfloor)
    lam01_exact14 <- 1 / (met * (1 + pss0_exact14 / pss1_exact14))
    lam10_exact14 <- lam01_exact14 * pss0_exact14 / pss1_exact14
    lam12_exact14 <- 1 / (met * (1 + pss1_exact14 / pss2_exact14))
    lam21_exact14 <- lam12_exact14 * pss1_exact14 / pss2_exact14
    lam23_exact14 <- 1 / (met * (1 + pss2_exact14 / pss3_exact14))
    lam32_exact14 <- lam23_exact14 * pss2_exact14 / pss3_exact14
    prob0_exact14(0) <- pss0_exact14
    prob1_exact14(0) <- pss1_exact14
    prob2_exact14(0) <- pss2_exact14
    prob3_exact14(0) <- pss3_exact14
    d/dt(prob0_exact14) <- -(lam01_exact14) * prob0_exact14 + lam10_exact14 * prob1_exact14
    d/dt(prob1_exact14) <- -(lam10_exact14 + lam12_exact14) * prob1_exact14 + lam01_exact14 * prob0_exact14 + lam21_exact14 * prob2_exact14
    d/dt(prob2_exact14) <- -(lam21_exact14 + lam23_exact14) * prob2_exact14 + lam12_exact14 * prob1_exact14 + lam32_exact14 * prob3_exact14
    d/dt(prob3_exact14) <- -(lam32_exact14) * prob3_exact14 + lam23_exact14 * prob2_exact14
    escore_exact14 <- 1 * prob1_exact14 + 2 * prob2_exact14 + 3 * prob3_exact14

    # E-RS:COPD total and subscale scores as sums of expected item scores.
    rs_breathlessness <- escore_exact7 + escore_exact8 + escore_exact9 + escore_exact10 + escore_exact11
    rs_cough_sputum <- escore_exact2 + escore_exact3 + escore_exact4
    rs_chest <- escore_exact1 + escore_exact5 + escore_exact6
    rs_total <- rs_breathlessness + rs_cough_sputum + rs_chest

    # Ordinal item endpoints: the listed probabilities belong to categories
    # 1, 2, ... and the last category takes the remainder, so a simulated
    # category c is the item score c - 1.
    exact1 ~ c(prob0_exact1, prob1_exact1, prob2_exact1, prob3_exact1)
    exact2 ~ c(prob0_exact2, prob1_exact2, prob2_exact2, prob3_exact2)
    exact3 ~ c(prob0_exact3, prob1_exact3, prob2_exact3)
    exact4 ~ c(prob0_exact4, prob1_exact4, prob2_exact4, prob3_exact4)
    exact5 ~ c(prob0_exact5, prob1_exact5, prob2_exact5, prob3_exact5)
    exact6 ~ c(prob0_exact6, prob1_exact6, prob2_exact6, prob3_exact6)
    exact7 ~ c(prob0_exact7, prob1_exact7, prob2_exact7, prob3_exact7)
    exact8 ~ c(prob0_exact8, prob1_exact8, prob2_exact8)
    exact9 ~ c(prob0_exact9, prob1_exact9, prob2_exact9, prob3_exact9)
    exact10 ~ c(prob0_exact10, prob1_exact10, prob2_exact10)
    exact11 ~ c(prob0_exact11, prob1_exact11, prob2_exact11)
    exact12 ~ c(prob0_exact12, prob1_exact12, prob2_exact12, prob3_exact12)
    exact13 ~ c(prob0_exact13, prob1_exact13, prob2_exact13, prob3_exact13)
    exact14 ~ c(prob0_exact14, prob1_exact14, prob2_exact14)
  })
}
