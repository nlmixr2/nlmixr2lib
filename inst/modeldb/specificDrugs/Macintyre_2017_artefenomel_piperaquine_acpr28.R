Macintyre_2017_artefenomel_piperaquine_acpr28 <- function() {
  description <- paste(
    "Logistic-regression exposure-response model for the probability of",
    "PCR-adjusted adequate clinical and parasitological response at day 28",
    "(ACPR28) after a single dose of artefenomel plus piperaquine phosphate",
    "in adults and children with uncomplicated Plasmodium falciparum malaria",
    "(Macintyre 2017, phase IIb study MMV_OZ439_13_003, n = 348). The",
    "log-odds of cure rise linearly with the individual day 7 (168 h) plasma",
    "concentrations of artefenomel and of piperaquine and fall with log10",
    "baseline parasitaemia; Asian (Vietnamese) patients have an additional",
    "intercept and a smaller artefenomel slope (0.14 versus 0.73 per ng/mL),",
    "so they need about five times the artefenomel exposure for the same",
    "probability of cure. No PK layer and no ODE: both day 7 concentrations",
    "are data columns, in the source the individual predictions of the",
    "companion population PK models (Macintyre_2017_artefenomel and",
    "Macintyre_2017_piperaquine). Fitted in R 3.2.5 by maximum likelihood."
  )
  reference <- paste(
    "Macintyre F, Adoke Y, Tiono AB, Duong TT, Mombo-Ngoma G, Bouyou-Akotet M,",
    "et al. A randomised, double-blind clinical phase II trial of the",
    "efficacy, safety, tolerability and pharmacokinetics of a single dose",
    "combination treatment with artefenomel and piperaquine in adults and",
    "children with uncomplicated Plasmodium falciparum malaria. BMC Med.",
    "2017;15:181. doi:10.1186/s12916-017-0940-3. PMID 28988541; PMCID",
    "PMC5632828. Equation in Results ('Exposure-response relationship') and",
    "Additional file 4 (S4 Exposure-response analysis details), Table 2."
  )
  vignette <- "Macintyre_2017_artefenomel_piperaquine"
  units <- list(
    time = "n/a (static landmark exposure-response regression; no time dimension)",
    dosing = "n/a (no dose events; exposures enter as data columns)",
    concentration = "prob_acpr28 (probability of PCR-adjusted ACPR28, 0-1)"
  )

  covariateData <- list(
    CONC_ARTEFENOMEL_168H = list(
      description = "Individual model-predicted artefenomel plasma concentration on day 7 (168 h) after the single dose",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cday7_OZ. Read off each patient's profile simulated with the",
        "empirical Bayes estimates of the artefenomel population PK model",
        "(Macintyre_2017_artefenomel) and the actual dose (S3 'Estimation of",
        "the individual plasma exposures'). Enters linearly and uncentred;",
        "slope 0.73 per ng/mL outside Asia and 0.73 - 0.59 = 0.14 per ng/mL",
        "in Asia. Median 3.5 ng/mL, range 0.05-21.0 (S4 Table 1)."
      ),
      source_name = "Cday7_OZ"
    ),
    CONC_PIPERAQUINE_168H = list(
      description = "Individual model-predicted piperaquine plasma concentration on day 7 (168 h) after the single dose",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cday7_PQ. Read off each patient's profile simulated with the",
        "empirical Bayes estimates of the piperaquine population PK model",
        "(Macintyre_2017_piperaquine) and the actual dose. Enters linearly",
        "and uncentred; slope 0.22 per ng/mL in both regions. Median 7.3",
        "ng/mL, range 0-16.2 (S4 Table 1)."
      ),
      source_name = "Cday7_PQ"
    ),
    PARA = list(
      description = "Baseline asexual P. falciparum parasitaemia",
      units = "parasites/uL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed, measured before dosing. Enters as log10(PARA),",
        "uncentred, with slope -1.27. Median 11,640 parasites/uL, range",
        "187-220,200 (S4 Table 1)."
      ),
      source_name = "BasePar"
    ),
    REGION_ASIA = list(
      description = "Asian study site (Vietnam) versus African study site",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (African sites)",
      notes = paste(
        "1 = treated in Vietnam, 0 = treated at one of the six African",
        "sites. Adds 0.46 to the intercept and -0.59 to the artefenomel",
        "Cday7 slope. 79 of 348 patients (S4 Table 1)."
      ),
      source_name = "Asia"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 348L,
    n_studies = 1L,
    age_range = "0.5-58 years",
    age_median = "4.2 years",
    disease_state = "Uncomplicated Plasmodium falciparum malaria",
    dose_range = paste(
      "Single oral dose of artefenomel 800 mg plus piperaquine phosphate 640,",
      "960 or 1440 mg at >= 35 kg; weight-band-reduced doses below 35 kg"
    ),
    regions = "Africa 269 (six countries), Asia 79 (Vietnam)",
    notes = paste(
      "S4 Table 1: patients of the intent-to-treat set of MMV_OZ439_13_003",
      "with an ACPR28 outcome and both day 7 exposures; 211 African children",
      "<= 5 years, 58 African patients > 5 years, 79 Asian patients > 5",
      "years. PCR-adjusted ACPR28 success 254, failure 94. Kelch13 genotype",
      "(C580Y, I543T, P553L or V568G mutant versus other) 252 wild type, 45",
      "mutant, 51 missing; screened but not retained (S4 Table 3)."
    )
  )

  ini({
    logit_ref <- 3.23
    label("Log-odds of ACPR28 in an African patient at zero day 7 concentrations and a baseline parasitaemia of 1 parasite/uL (unitless)") # Results equation and S4 Table 2 'Intercept' 3.23 (RSE 40%; 95% CI 0.77-5.80)
    cov_conc_piperaquine_logit <- 0.22
    label("Log-odds of ACPR28 per ng/mL of piperaquine day 7 concentration (1/(ng/mL))") # Results equation and S4 Table 2 'Slope Cday7 piperaquine (ng/ml)' 0.22 (RSE 27%; 95% CI 0.10-0.35)
    cov_conc_artefenomel_logit <- 0.73
    label("Log-odds of ACPR28 per ng/mL of artefenomel day 7 concentration in African patients (1/(ng/mL))") # Results equation and S4 Table 2 'Slope Cday7 artefenomel (ng/ml)' 0.73 (RSE 25%; 95% CI 0.42-1.11)
    cov_para_logit <- -1.27
    label("Log-odds of ACPR28 per log10 unit of baseline parasitaemia in parasites/uL (unitless)") # Results equation and S4 Table 2 'Slope log10(baseline parasitemia (par/ul))' -1.27 (RSE 24%; 95% CI -1.87 to -0.70)
    cov_region_asia_logit <- 0.46
    label("Additional log-odds of ACPR28 in Asian patients (unitless)") # Results equation and S4 Table 2 'Additional intercept Asia' 0.46 (RSE 135%; 95% CI -0.79 to 1.66)
    cov_region_asia_conc_artefenomel_logit <- -0.59
    label("Additional slope of artefenomel day 7 concentration on the log-odds of ACPR28 in Asian patients (1/(ng/mL))") # Results equation and S4 Table 2 'Additional slope Cday7 artefenomel Asia' -0.59 (RSE 32%; 95% CI -0.99 to -0.23)

    # The source is a Bernoulli-likelihood logistic regression with no
    # random effect and no residual error; the placeholder exists only
    # because rxode2 needs an observation declaration.
    addSd_prob_acpr28 <- fixed(0.001)
    label("Placeholder additive residual SD on the typical-value cure probability; the source likelihood is Bernoulli (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    slope_artefenomel <- cov_conc_artefenomel_logit +
      cov_region_asia_conc_artefenomel_logit * REGION_ASIA
    logit_acpr28 <- logit_ref +
      cov_conc_piperaquine_logit * CONC_PIPERAQUINE_168H +
      slope_artefenomel * CONC_ARTEFENOMEL_168H +
      cov_para_logit * log10(PARA) +
      cov_region_asia_logit * REGION_ASIA
    prob_acpr28 <- expit(logit_acpr28)
    prob_acpr28 ~ add(addSd_prob_acpr28)
  })
}
