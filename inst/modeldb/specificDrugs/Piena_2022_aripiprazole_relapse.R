Piena_2022_aripiprazole_relapse <- function() {
  description <- "Continuous-time Markov model of the clinical course of adults with schizophrenia on a long-acting injectable (LAI) aripiprazole regimen -- aripiprazole monohydrate (AM) or aripiprazole lauroxil (AL) -- from the integrated pharmacokinetic-pharmacodynamic-pharmacoeconomic model of Piena 2022. Four health states are solved as state-occupancy probabilities: remission on LAI (the starting state), relapse on LAI, remission on standard of care (SoC, oral antipsychotics after LAI discontinuation) and relapse on SoC. The relapse rate on LAI is a step function of the aripiprazole minimum plasma concentration of the current dosing interval, CMIN_ARI: 0.63% per 14-day cycle at or above 95 ng/mL and 2.68% per cycle below it (the dichotomous exponential-hazard exposure-response model of the sponsor, the same analysis published as Wang 2022, modellib('Wang_2022_aripiprazole_relapse')). Relapse on SoC (1.03% per cycle), recovery from relapse (29.3% per cycle, a median relapse duration of 4 weeks) and LAI discontinuation from remission (5.2% per cycle, 75.2% per year) are constant. The published 14-day cycle probabilities p are converted to transition rates -log(1 - p) / 14 per day. A fifth state, `cum_relapse`, accumulates the expected number of relapses per patient, the model's clinical outcome. Death and all cost terms of the pharmacoeconomic layer are not included. CMIN_ARI is supplied per dosing interval from a population PK simulation; the source used modellib('Wang_2022_aripiprazole') for AM and modellib('Hard_2017_aripiprazole_lauroxil') for AL."
  reference <- paste(
    "Piena MA, Houwing N, Kraan CW, Wang X, Waters H, Duffy RA, Mallikaarjun S,",
    "Bennison C. An Integrated Pharmacokinetic-Pharmacodynamic-Pharmacoeconomic",
    "Modeling Method to Evaluate Treatments for Adults with Schizophrenia.",
    "Pharmacoeconomics. 2022;40(1):121-131. doi:10.1007/s40273-021-01077-8.",
    "Relapse exposure-response layer: Otsuka technical report (2014), published as",
    "Wang X et al. Clin Pharmacol Drug Dev. 2022;11(2):150-164. doi:10.1002/cpdd.1022;",
    "see modellib('Wang_2022_aripiprazole_relapse').",
    sep = " "
  )
  vignette <- "Piena_2022_aripiprazole_relapse"

  units <- list(
    time = "day",
    dosing = "n/a (no drug-dosing events; the exposure driver is supplied as the CMIN_ARI data covariate, in ng/mL)",
    concentration = "probability (the s_ states are health-state occupancy probabilities; cum_relapse is the expected number of relapses per patient)"
  )

  # Health-state occupancy probabilities of a continuous-time Markov model
  # (the `s_<state>` namespace of data-raw/registers/compartments/) and an accumulator of
  # the expected relapse count; none is a drug compartment.
  paper_specific_compartments <- c(
    "s_remission_lai",
    "s_relapse_lai",
    "s_remission_soc",
    "s_relapse_soc",
    "cum_relapse"
  )

  compartmentData <- list(
    s_remission_lai = list(
      analyte = "probability of remission on LAI aripiprazole",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_relapse_lai = list(
      analyte = "probability of relapse on LAI aripiprazole",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_remission_soc = list(
      analyte = "probability of remission on standard of care after LAI discontinuation",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    s_relapse_soc = list(
      analyte = "probability of relapse on standard of care after LAI discontinuation",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    ),
    cum_relapse = list(
      analyte = "expected cumulative number of relapses per patient",
      units = NA_character_,
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CMIN_ARI = list(
      description = "Minimum aripiprazole plasma concentration in the current LAI dosing interval (ng/mL).",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Required input; time-varying, one value per LAI dosing interval held constant over that interval (Piena 2022 Methods, 'Pharmacokinetic Models': 'The C min of each simulated patient during each dosing interval following different LAI regimens was simulated'). In the source it is generated per simulated patient by the AM population PK model (modellib('Wang_2022_aripiprazole'), three compartments, first-order IM absorption) or the AL population PK model (modellib('Hard_2017_aripiprazole_lauroxil'), two compartments, lagged zero-order IM input), each with the oral aripiprazole 15 mg daily initiation (14 days for AM, 21 days for AL). Only the dichotomy at 95 ng/mL enters the model. The paper does not say whether the first interval's minimum includes the pre-dose time zero; the vignette shows both readings.",
      source_name = "Cmin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 2000L,
    n_studies = NA_integer_,
    age_range = "Adults; simulated cohort mean age 39 years (Piena 2022 Methods, 'Population').",
    weight_range = "Simulated cohort mean weight 81 kg, mean height 170 cm.",
    sex_female_pct = 36,
    race_ethnicity = "Not reported.",
    disease_state = "Adults with schizophrenia in remission at the start of maintenance treatment with a long-acting injectable aripiprazole regimen.",
    dose_range = "Aripiprazole monohydrate 300 or 400 mg IM every 4 weeks, or aripiprazole lauroxil 441, 662 or 882 mg every 4 weeks, 882 or 1064 mg every 6 weeks, or 1064 mg every 8 weeks; oral aripiprazole 15 mg daily for the first 14 (AM) or 21 (AL) days.",
    regions = "United States (payer perspective).",
    notes = "A simulated cohort, not a fitted data set: baseline characteristics were bootstrapped from the pivotal-trial data of AM and the population was simulated until the Cmin distribution converged (N = 2000; Piena 2022 Methods, 'Population' and 'Analyses'); 5% of the cohort were CYP2D6 poor metabolizers. The relapse exposure-response layer was fitted in SAS by the sponsor to 315 patients on placebo or AM 300/400 mg (Piena 2022 Methods, 'Pharmacodynamic Model'). The other transition probabilities come from published sources: relapse on SoC from Aigbogun 2018 (weighted olanzapine / risperidone / quetiapine / ziprasidone), recovery from Medicaid data, discontinuation from Truven MarketScan claims. The model assumes complete adherence while on LAI and a 1-year horizon in 14-day cycles."
  )

  paper_specific_parameters <- c(
    "prob_relapse_lai_ge95",
    "prob_relapse_lai_lt95",
    "prob_relapse_soc",
    "prob_remission",
    "prob_discontinue"
  )

  ini({
    # Piena 2022 Table 1 ('Transition probabilities'), probability per 14-day
    # model cycle. None was estimated in Piena 2022: the two LAI relapse
    # probabilities come from the sponsor's exposure-response model and the
    # other three from published sources, so all are fixed. The ESM 3
    # Figure 1 caption quotes 2.65% and 0.61% for the two LAI relapse
    # probabilities; those are the values implied by the Wang 2022 hazards
    # (1 - exp(-14 * exp(-6.256)) and 1 - exp(-14 * exp(-7.740))), while
    # Table 1 prints 2.68% and 0.63%. Table 1 is used.
    prob_relapse_lai_ge95 <- fixed(0.0063); label("Probability of relapse per 14-day cycle on LAI when CMIN_ARI >= 95 ng/mL (fraction)") # Table 1: 'For all LAIs, C min > 95 ng/mL' = 0.63% (SD 0.17%)
    prob_relapse_lai_lt95 <- fixed(0.0268); label("Probability of relapse per 14-day cycle on LAI when CMIN_ARI < 95 ng/mL (fraction)") # Table 1: 'For all LAIs, C min < 95 ng/mL' = 2.68% (SD 0.39%)
    prob_relapse_soc <- fixed(0.0103); label("Probability of relapse per 14-day cycle on standard of care (fraction)") # Table 1: 'For SoC' = 1.03% (SE 0.048%)
    prob_remission <- fixed(0.293); label("Probability of recovery from relapse to remission per 14-day cycle (fraction)") # Table 1: 'Relapse to remission, treatment-independent' = 29.3% (SE 2.9%)
    prob_discontinue <- fixed(0.052); label("Probability of LAI discontinuation per 14-day cycle (fraction)") # Table 1: 'Treatment discontinuation LAI' = 5.2% (SE 2.1%)
  })

  model({
    # Model cycle length (days); Piena 2022 Methods, 'Model': 'The model had a
    # cycle length of 2 weeks'.
    tcycle <- 14

    # Dichotomous exposure-response at 95 ng/mL; Piena 2022 Methods,
    # 'Pharmacodynamic Model', and Table 1.
    cminThreshold <- 95
    aboveThreshold <- (CMIN_ARI >= cminThreshold)
    p_relapse_lai <- prob_relapse_lai_ge95 * aboveThreshold +
      prob_relapse_lai_lt95 * (1 - aboveThreshold)

    # Constant rates (1/day) equivalent to the per-cycle probabilities.
    k_relapse_lai <- -log(1 - p_relapse_lai) / tcycle
    k_relapse_soc <- -log(1 - prob_relapse_soc) / tcycle
    k_remission <- -log(1 - prob_remission) / tcycle
    k_discontinue <- -log(1 - prob_discontinue) / tcycle

    # Piena 2022 Figure 1 (health-state diagram): remission LAI <-> relapse
    # LAI; remission LAI -> remission SoC (discontinuation); remission SoC <->
    # relapse SoC. The figure's remission LAI -> relapse SoC arrow is a
    # discontinuation and a relapse in the same 14-day cycle, which continuous
    # time covers through remission SoC.
    d/dt(s_remission_lai) <- -(k_relapse_lai + k_discontinue) * s_remission_lai +
      k_remission * s_relapse_lai
    d/dt(s_relapse_lai) <- k_relapse_lai * s_remission_lai -
      k_remission * s_relapse_lai
    d/dt(s_remission_soc) <- k_discontinue * s_remission_lai -
      k_relapse_soc * s_remission_soc + k_remission * s_relapse_soc
    d/dt(s_relapse_soc) <- k_relapse_soc * s_remission_soc -
      k_remission * s_relapse_soc

    # Expected number of relapses (entries into either relapse state).
    d/dt(cum_relapse) <- k_relapse_lai * s_remission_lai +
      k_relapse_soc * s_remission_soc

    # Patients enter the model in remission on LAI (Piena 2022 Methods, 'Model').
    s_remission_lai(0) <- 1
    s_relapse_lai(0) <- 0
    s_remission_soc(0) <- 0
    s_relapse_soc(0) <- 0
    cum_relapse(0) <- 0

    frac_in_relapse <- s_relapse_lai + s_relapse_soc
    frac_on_lai <- s_remission_lai + s_relapse_lai
  })
}
