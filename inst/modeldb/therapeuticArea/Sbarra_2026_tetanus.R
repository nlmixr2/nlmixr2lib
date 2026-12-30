Sbarra_2026_tetanus <- function() {
  description <- paste(
    "Log-linear (mono-exponential) decay model of tetanus antitoxin IgG",
    "antibody concentration (IU/mL) with age in Ugandan children aged 6 months",
    "to 10 years (Sbarra 2026). The natural log of the antibody concentration",
    "falls linearly with age; the model is the district-stratified fit, in",
    "which a single intercept is shared across districts and the age slope",
    "(and hence the antibody half-life) differs between the high-malaria-",
    "transmission district (Tororo) and the low-transmission district (Jinja,",
    "the reference). Antibody is carried as one decaying ODE state whose age-0",
    "level is the shared intercept; the malaria-transmission-district covariate",
    "multiplies the waning rate. The model describes only the vaccine-induced",
    "decay phase over the observed age range (about 0.5-10 years): it does not",
    "describe the antibody rise after a vaccine dose, and the age-0 level is",
    "the regression intercept, not a measured birth titre. The paper's",
    "individual-level random-intercept variance and residual variance are not",
    "reported, so the model simulates the typical (population-mean) decay curve",
    "only.",
    sep = " "
  )
  reference <- paste(
    "Sbarra AN, et al. Assessing the Effect of Malaria Exposure History on",
    "Tetanus Antibody Waning Rates Among Children in Jinja and Tororo",
    "Districts, Uganda. J Infect Dis. 2026. doi:10.1093/infdis/jiag255.",
    "Analysis code: https://github.com/alyssasbarra/prism_tetanus.",
    sep = " "
  )
  vignette <- "Sbarra_2026_tetanus"
  units <- list(
    time = "year (age)",
    dosing = "none (no vaccine doses are modelled; the antibody state starts at the age-0 intercept)",
    concentration = "IU/mL"
  )

  paper_specific_compartments <- "antibody"

  compartmentData <- list(
    antibody = list(
      analyte = "tetanus antitoxin IgG",
      units = "IU/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    # NOTE (pending operator confirmation via sidecar): canonical name for the
    # ecological, time-invariant, between-subject high-vs-low malaria-
    # transmission district indicator. Proposed as a new site-specific member
    # of the TRANSM_HIGH family (whose existing TRANSM_HIGH_2015/16/17 members
    # are time-varying calendar periods and are explicitly not reusable here).
    TRANSM_HIGH_TORORO = list(
      description = "Malaria-transmission district: 1 = Tororo (high-transmission district), 0 = Jinja (low-transmission district, reference). Ecological, time-invariant, between-subject.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Sbarra 2026 Methods: the district-stratified model is",
        "log(concentration) = beta0 + beta_age(age x district) + idRE, a single",
        "lmer fit (analysis code JT_03_decay_by_age_site.R:",
        "log(iu_ml) ~ age:as.factor(site_name) + (1 | id)) with a shared",
        "intercept and district-specific age slopes. Tororo is rural with highly",
        "endemic transmission (2011-2013 median household aEIR 51 infectious",
        "bites/year, median symptomatic-malaria incidence 2.6 episodes/person-",
        "year); Jinja is urban with lower transmission (median aEIR 2.1,",
        "incidence 0.6). The district proxies cumulative malaria exposure history",
        "ecologically; the half-life is 2.8 years (95% CI 2.6-3.1) in Tororo and",
        "15.8 years (8.8-28.5) in Jinja."
      ),
      source_name = "site_name (Tororo vs Jinja)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 597L,
    n_studies = 1L,
    age_range = "6 months to 10 years",
    disease_state = paste(
      "Children in a population-based malaria cohort (PRISM-1); tetanus",
      "antitoxin IgG followed longitudinally. 271 children in Jinja",
      "(low malaria transmission) and 326 in Tororo (high malaria transmission).",
      "Tetanus immunity follows the Ugandan 3-dose primary series given at 6, 10",
      "and 14 weeks of age; no childhood booster is delivered, so antibody wanes",
      "with age."
    ),
    dose_range = "Tetanus-toxoid-containing vaccine, primary series at 6, 10 and 14 weeks of age (third-dose coverage 82% in 2011, 94% in 2017); not individually recorded",
    regions = "Uganda (Walukuba subcounty, Jinja district; Nagongera subcounty, Tororo district)",
    notes = paste(
      "3064 tetanus antitoxin IgG observations (range 1-11 per child, median 5),",
      "2011-2017. Concentrations were derived from Luminex median fluorescent",
      "intensities via a CP3 hyperimmune-serum dilution series and placed on the",
      "international IU/mL scale; the seroprotection threshold is 0.1 IU/mL.",
      "Sbarra 2026 Methods, Results, Table 1."
    )
  )

  ini({
    # Sbarra 2026 district-stratified log-linear decay:
    # log(concentration) = beta0 + beta_age(age x district) + idRE, fitted by
    # lmer on natural-log IU/mL (analysis code JT_03_decay_by_age_site.R). The
    # raw beta0 and age slopes are not printed; they are recovered exactly from
    # the printed district half-lives and ages at seroreversion (threshold
    # 0.1 IU/mL), since half-life = ln(2)/slope and seroreversion age solves
    # log(0.1) = beta0 - slope * age.
    lrbase <- -0.977709
    label("Shared age-0 tetanus antitoxin IgG intercept (IU/mL)") # Back-solved: ln(0.1) + (ln(2)/15.8)*30.2 from Jinja half-life 15.8 y and seroreversion age 30.2 y (Results); reproduces Tororo seroreversion 5.4 y
    lkdecay <- -3.126523
    label("Tetanus antitoxin IgG waning rate with age, low-transmission (Jinja) reference (1/year)") # ln(ln(2)/15.8); Jinja half-life 15.8 y (95% CI 8.8-28.5), Results and Figure 3
    e_transm_high_tororo_kdecay <- 1.730391
    label("High-transmission district (Tororo) effect on log waning rate (unitless)") # ln(15.8/2.8) = ln(ratio of Jinja to Tororo half-lives); Tororo half-life 2.8 y (95% CI 2.6-3.1), Results and Figure 3

    expSd <- fixed(0.001)
    label("Placeholder log-scale residual SD; NOT a published value (unitless)") # not from source -- the residual variance is unreported; see vignette Assumptions and deviations
  })
  model({
    # District-specific waning rate: the low-transmission (Jinja) rate times
    # the high-transmission (Tororo) multiplier when TRANSM_HIGH_TORORO = 1.
    kdecay <- exp(lkdecay + e_transm_high_tororo_kdecay * TRANSM_HIGH_TORORO)
    rbase <- exp(lrbase)

    # Age is the time axis (years). Mono-exponential decay integrates the
    # log-linear regression: antibody(age) = rbase * exp(-kdecay * age), i.e.
    # log(antibody) = lrbase - kdecay * age.
    d/dt(antibody) <- -kdecay * antibody
    antibody(0) <- rbase

    ab_binding <- antibody
    ab_binding ~ lnorm(expSd)
  })
}
