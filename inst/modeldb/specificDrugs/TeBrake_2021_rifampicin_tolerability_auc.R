TeBrake_2021_rifampicin_tolerability_auc <- function() {
  description <- paste0(
    "Proportional-odds (ordered categorical) exposure-tolerability model ",
    "for the number of tolerability-related adverse events (0, 1, 2, or 3 ",
    "or more) during the first week of once-daily oral rifampicin ",
    "monotherapy in adults with drug-susceptible pulmonary tuberculosis ",
    "(te Brake 2021, PanACEA HIGHRIF1, rifampicin 10 to 50 mg/kg). The ",
    "three cumulative logits share one linear slope on the individual ",
    "day-7 rifampicin plasma AUC0-24 (AUC_RIF, mg*h/L) from ",
    "noncompartmental analysis. No parameter estimates are printed in the ",
    "source: all four parameters were digitised from Figure 3b. Static ",
    "model with no time dimension, no PK layer and no between-subject ",
    "variability (one observation per patient). Sibling of ",
    "TeBrake_2021_rifampicin_tolerability_dose, the separately fitted ",
    "dose-tolerability model."
  )
  reference <- paste(
    "te Brake LHM, de Jager V, Narunsky K, Vanker N, Svensson EM,",
    "Phillips PPJ, Gillespie SH, Heinrich N, Hoelscher M, Dawson R,",
    "Diacon AH, Aarnoutse RE, Boeree MJ; PanACEA Consortium. Increased",
    "bactericidal activity but dose-limiting intolerability at 50 mg/kg",
    "rifampicin. Eur Respir J. 2021;58(1):2000955.",
    "doi:10.1183/13993003.00955-2020. PMCID PMC8411896. No parameter",
    "table is published: all parameters are digitised from Figure 3b.",
    sep = " "
  )
  vignette <- "TeBrake_2021_rifampicin_tolerability"

  units <- list(
    time = "n/a (static model of the first week of monotherapy; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_RIF covariate column)",
    concentration = "n/a (outputs are category and cumulative probabilities of the tolerability adverse-event count, 0-1)"
  )

  covariateData <- list(
    AUC_RIF = list(
      description = "Individual total (protein-bound plus unbound) rifampicin plasma AUC0-24 on day 7 of once-daily monotherapy. Supplied as data: this model has no PK layer.",
      units = "mg*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Day-7 AUC0-24 by noncompartmental analysis (Phoenix WinNonlin) of the full profile sampled pre-dose and 0.5-24 h after the day-7 dose (te Brake 2021 Methods, Statistical analyses: 'total exposure in plasma (AUC0-24 h) at day 7 was used as a measure for rifampicin exposure'). This is an early, partly induced exposure: rifampicin autoinduction lowers the day-14 AUC0-24 by about a third (Table 3: 387 vs 257 mg*h/L at 40 mg/kg). Geometric means (range) at day 7: 387 (201-847) mg*h/L at 40 mg/kg and 571 (320-995) mg*h/L at 50 mg/kg (Table 3); the lower-dose cohorts are reported in Boeree 2015 (doi:10.1164/rccm.201407-1264OC). Enters LINEARLY and UNCENTRED on the cumulative logit.",
      source_name = "AUC0-24h (day 7)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 93L,
    n_studies = 1L,
    age_range = "18-60 years (median 31; all 100 HIGHRIF1 patients)",
    weight_range = "40-84 kg (median 53; all 100 HIGHRIF1 patients)",
    sex_female_pct = 26,
    race_ethnicity = c(Black = 46, Coloured = 53, Caucasian = 1),
    disease_state = "newly diagnosed, previously untreated, drug-susceptible, sputum smear-positive pulmonary tuberculosis; 5% HIV-positive",
    dose_range = "rifampicin 10, 20, 25, 30, 35, 40 or 50 mg/kg orally once daily as monotherapy on days 1-7 (consecutive cohorts of 8-17 patients), weight-banded",
    regions = "South Africa (two hospital sites in Cape Town)",
    notes = "Demographics are Table 1 of te Brake 2021 for all 100 HIGHRIF1 patients; 93 had pharmacokinetic results (Figure 2 caption), which is the presumed size of the exposure-tolerability fit (not printed). The endpoint is the number of tolerability-related adverse events during monotherapy (days 1-7), grouped as 0, 1, 2, or 3 or more, counting every event in the system organ classes that contained at least one tolerability-related event (supplementary Table E2); laboratory abnormalities and related disorders were excluded."
  )

  paper_specific_compartments <- c("tolae")

  ini({
    # te Brake 2021 prints no parameter estimates for the ordered
    # categorical model ('a linear relation on a logit scale described
    # the data appropriately'). All four values were traced from the
    # four solid curves of Figure 3b (0, 1-or-more, 2-or-more, 3-or-more
    # adverse events) over probabilities 0.1-0.9 and fitted jointly as
    # logit P(n >= k) = b_k + s * AUC: b1 = -1.345, b2 = -2.798,
    # b3 = -3.903, s = 0.008506 per mg*h/L, residual SD 0.03 logit. Fitted
    # separately, the four curves give slopes of 0.0084-0.0087, confirming
    # one shared slope (proportional odds). The x-axis tick labels of
    # Figure 3b read 0, 250, 500, 750 and 1500 at equal spacing; the last
    # label was read as 1000 (see the vignette). Library convention:
    # logit P(n <= m) = logite0 + logitstep1 + ... - cov_auc_tolae * AUC, so
    # logite0 = -b1, logitstep1 = b1 - b2 and logitstep2 = b2 - b3.
    logite0 <- 1.35; label("Cumulative logit of P(no tolerability-related adverse event) at a rifampicin AUC0-24 of 0 (unitless)") # digitised from te Brake 2021 Figure 3b (1-or-more and 0 curves); no printed value exists
    logitstep1 <- 1.45; label("Increment to the cumulative logit of P(at most 1 tolerability-related adverse event) (unitless)") # b1 - b2 = -1.345 - (-2.798), digitised from te Brake 2021 Figure 3b; no printed value exists
    logitstep2 <- 1.11; label("Increment to the cumulative logit of P(at most 2 tolerability-related adverse events) (unitless)") # b2 - b3 = -2.798 - (-3.903), digitised from te Brake 2021 Figure 3b; no printed value exists
    cov_auc_tolae <- 0.00851; label("Increase in each cumulative logit of P(at least k tolerability-related adverse events) per 1 mg*h/L of day-7 rifampicin AUC0-24 (L/(mg*h))") # digitised from te Brake 2021 Figure 3b (common slope of the four curves); no printed value exists
  })

  model({
    # Cumulative probabilities of at least k tolerability-related adverse
    # events during days 1-7 of rifampicin monotherapy.
    lp_tolae <- cov_auc_tolae * AUC_RIF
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
