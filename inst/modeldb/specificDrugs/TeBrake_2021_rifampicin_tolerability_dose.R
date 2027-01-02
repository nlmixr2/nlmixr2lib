TeBrake_2021_rifampicin_tolerability_dose <- function() {
  description <- paste0(
    "Proportional-odds (ordered categorical) dose-tolerability model for ",
    "the number of tolerability-related adverse events (0, 1, 2, or 3 or ",
    "more) during the first week of once-daily oral rifampicin ",
    "monotherapy in adults with drug-susceptible pulmonary tuberculosis ",
    "(te Brake 2021, PanACEA HIGHRIF1, rifampicin 10 to 50 mg/kg). The ",
    "three cumulative logits share one linear slope on the weight-",
    "adjusted rifampicin dose (DOSE_RIFAMPICIN_MGKG, mg/kg). No parameter ",
    "estimates are printed in the source: the slope and the 3-or-more ",
    "threshold are back-solved from the three model-predicted risks the ",
    "Results text prints (2.0%, 47% and 76% at 10, 40 and 50 mg/kg), and ",
    "the 1-or-more and 2-or-more thresholds are digitised from Figure 3a. ",
    "Static model with no time dimension, no PK layer and no between-",
    "subject variability (one observation per patient). Sibling of ",
    "TeBrake_2021_rifampicin_tolerability_auc, the separately fitted ",
    "exposure-tolerability model."
  )
  reference <- paste(
    "te Brake LHM, de Jager V, Narunsky K, Vanker N, Svensson EM,",
    "Phillips PPJ, Gillespie SH, Heinrich N, Hoelscher M, Dawson R,",
    "Diacon AH, Aarnoutse RE, Boeree MJ; PanACEA Consortium. Increased",
    "bactericidal activity but dose-limiting intolerability at 50 mg/kg",
    "rifampicin. Eur Respir J. 2021;58(1):2000955.",
    "doi:10.1183/13993003.00955-2020. PMCID PMC8411896. No parameter",
    "table is published: the slope and the 3-or-more threshold are",
    "back-solved from the Results-text risks, and the other two",
    "thresholds are digitised from Figure 3a.",
    sep = " "
  )
  vignette <- "TeBrake_2021_rifampicin_tolerability"

  units <- list(
    time = "n/a (static model of the first week of monotherapy; no time dimension)",
    dosing = "n/a (no dose events; the dose enters as the DOSE_RIFAMPICIN_MGKG covariate column)",
    concentration = "n/a (outputs are category and cumulative probabilities of the tolerability adverse-event count, 0-1)"
  )

  covariateData <- list(
    DOSE_RIFAMPICIN_MGKG = list(
      description = "Once-daily oral rifampicin dose of the patient's dose group, normalised to body weight. Supplied as data: the model consumes no dose events.",
      units = "mg/kg",
      type = "continuous",
      reference_category = NULL,
      notes = "HIGHRIF1 dose groups were 10, 20, 25, 30, 35, 40 and 50 mg/kg once daily, given by weight band (te Brake 2021 supplementary Figure E1), so the weight-adjusted dose a patient actually received scatters about the nominal level by up to about +/-10%. The source does not say whether the model read the nominal level or the weight-adjusted dose; the Figure 3a curve spans exactly 10-50 mg/kg and the Results text quotes risks at the nominal levels, so the nominal dose group is the natural input. Enters LINEARLY and UNCENTRED on the cumulative logit.",
      source_name = "dose"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 100L,
    n_studies = 1L,
    age_range = "18-60 years (median 31)",
    weight_range = "40-84 kg (median 53)",
    sex_female_pct = 26,
    race_ethnicity = c(Black = 46, Coloured = 53, Caucasian = 1),
    disease_state = "newly diagnosed, previously untreated, drug-susceptible, sputum smear-positive pulmonary tuberculosis; 5% HIV-positive",
    dose_range = "rifampicin 10, 20, 25, 30, 35, 40 or 50 mg/kg orally once daily as monotherapy on days 1-7 (consecutive cohorts of 8-17 patients), weight-banded",
    regions = "South Africa (two hospital sites in Cape Town)",
    notes = "Table 1 of te Brake 2021 (all seven HIGHRIF1 cohorts). The endpoint is the number of tolerability-related adverse events during monotherapy (days 1-7), grouped as 0, 1, 2, or 3 or more, counting every event in the system organ classes that contained at least one tolerability-related event (gastrointestinal, skin and subcutaneous tissue, nervous system, musculoskeletal, eye, general disorders, respiratory; supplementary Table E2). Laboratory abnormalities and related disorders (investigations, hepatobiliary) were excluded. The number of patients in the fit is not printed; 100 is the safety population of Table 1."
  )

  paper_specific_compartments <- c("tolae")

  ini({
    # te Brake 2021 prints no parameter estimates for the ordered
    # categorical model. Its Results text states the model is 'a linear
    # relation on a logit scale' and prints three predicted risks of 3 or
    # more tolerability-related adverse events: 2.0% at 10 mg/kg, 47% at
    # 40 mg/kg and 76% at 50 mg/kg. With logit P(n >= 3) = b3 + s * DOSE,
    # a least-squares solve of the three logits gives b3 = -5.154 and
    # s = 0.1260 per mg/kg, which reproduce 2.00%, 47.2% and 75.9%.
    # Figure 3a shows the 1-or-more and 2-or-more curves; traced from the
    # figure with the slope held at 0.1260, they give b1 = -2.77 (mean of
    # the 1-or-more curve, -2.71, and the complement of the 0 curve,
    # -2.82) and b2 = -4.06. A free common-slope fit to all four traced
    # curves gives s = 0.1256, confirming one shared slope (proportional
    # odds). Library convention: logit P(n <= m) = logite0 + logitstep1
    # + ... + logitstep<m> - cov_dose_tolae * DOSE, so logite0 = -b1,
    # logitstep1 = b1 - b2 and logitstep2 = b2 - b3.
    logite0 <- 2.77; label("Cumulative logit of P(no tolerability-related adverse event) at a dose of 0 mg/kg (unitless)") # digitised from te Brake 2021 Figure 3a (1-or-more and 0 curves) with the slope fixed; no printed value exists
    logitstep1 <- 1.29; label("Increment to the cumulative logit of P(at most 1 tolerability-related adverse event) (unitless)") # b1 - b2 = -2.77 - (-4.06), with b2 digitised from te Brake 2021 Figure 3a (2-or-more curve); no printed value exists
    logitstep2 <- 1.094; label("Increment to the cumulative logit of P(at most 2 tolerability-related adverse events) (unitless)") # b2 - b3 = -4.06 - (-5.154), b3 back-solved from the te Brake 2021 Results text (2.0%, 47%, 76% at 10, 40, 50 mg/kg)
    cov_dose_tolae <- 0.1260; label("Increase in each cumulative logit of P(at least k tolerability-related adverse events) per 1 mg/kg of rifampicin (kg/mg)") # back-solved from the te Brake 2021 Results text (2.0%, 47%, 76% at 10, 40, 50 mg/kg); traced Figure 3a curves give 0.1256
  })

  model({
    # Cumulative probabilities of at least k tolerability-related adverse
    # events during days 1-7 of rifampicin monotherapy.
    lp_tolae <- cov_dose_tolae * DOSE_RIFAMPICIN_MGKG
    prob_tolae_ge1 <- 1 - expit(logite0 - lp_tolae)
    prob_tolae_ge2 <- 1 - expit(logite0 + logitstep1 - lp_tolae)
    prob_tolae_ge3 <- 1 - expit(logite0 + logitstep1 + logitstep2 - lp_tolae)

    # Exact-count probabilities; the top category is 3 or more.
    prob_tolae0 <- 1 - prob_tolae_ge1
    prob_tolae1 <- prob_tolae_ge1 - prob_tolae_ge2
    prob_tolae2 <- prob_tolae_ge2 - prob_tolae_ge3
    prob_tolae3 <- prob_tolae_ge3

    # Ordinal endpoint: simulated category k is a count of k - 1
    # tolerability-related adverse events (category 4 = 3 or more).
    tolae ~ c(prob_tolae0, prob_tolae1, prob_tolae2)
  })
}
