Zhao_2025_measles_naturalAntibody <- function() {
  description <- paste(
    "Mechanistic catalytic antibody-waning model for naturally acquired",
    "measles IgG in an unvaccinated Chinese adult population (Zhao 2025).",
    "No dosing: time is age in years and immunity is acquired through a",
    "constant force of infection. An individual who is still uninfected",
    "(s_uninfected, starting at 1 at birth) becomes infected at rate foi",
    "under the catalytic structure; each infection deposits a peak antibody",
    "level peak into the antibody state, which then decays first-order at",
    "rate kdec. The antibody state therefore carries the population-mean",
    "expected serum measles IgG at age a, the closed form",
    "peak * foi / (foi - kdec) * (exp(-kdec*a) - exp(-foi*a)) of the paper's",
    "integral over infection age (Equations 3-4). The near-zero decay rate",
    "reproduces lifelong persistence of infection-induced antibodies. The",
    "peak antibody level was estimated per birth cohort (Table S4, ten",
    "3-year cohorts, 765-1153 mIU/mL); the typical value here is the modal",
    "cohort estimate and the full set is reproduced in the vignette. The",
    "paper's vaccine-induced antibody dynamics were described with a",
    "generalized additive mixed model (a penalized spline, not a",
    "parametric structure) and are not reproducible from printed",
    "parameters, so only the naturally-acquired mechanistic model is",
    "packaged here.",
    sep = " "
  )
  reference <- paste(
    "Zhao Z, Wang Y, Zhou S, Ma C, Wang F, Su Q, Wen N, Fu J, Hao L,",
    "Rodewald LE, An Z, Yin Z, Wang H. Comparative Analysis of Long-Term",
    "Measles Immune Response After Natural Infection and Routine",
    "Vaccination in China. Vaccines (Basel). 2025;13(6):555.",
    "doi:10.3390/vaccines13060555.",
    sep = " "
  )
  vignette <- "Zhao_2025_measles_naturalAntibody"

  units <- list(
    time = "year (age; time zero = birth)",
    dosing = "no dosing (immunity is acquired through the catalytic force of infection)",
    concentration = "mIU/mL"
  )

  # Force of infection, antibody decay rate and peak antibody level are
  # specific to this catalytic serology mechanism and generalise to no other
  # packaged model, so they are declared paper-specific rather than registered.
  paper_specific_parameters <- c("lforce_infection", "lpeak_antibody")
  # Two mean-field states: the uninfected (susceptible) proportion and the
  # population-mean antibody level. Neither is a canonical PK compartment.
  paper_specific_compartments <- c("s_uninfected", "antibody")

  compartmentData <- list(
    s_uninfected = list(
      analyte = "Proportion of the birth cohort still uninfected (susceptible) at age a; decays under the catalytic force of infection",
      units = "(fraction)",
      specimen = "not applicable",
      verified = TRUE
    ),
    antibody = list(
      analyte = "Population-mean naturally acquired serum measles IgG antibody level",
      units = "mIU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 222L,
    n_studies = 1L,
    age_range = "54-84 years (median 66.8, IQR 59.6-71.5); birth years 1934-1967",
    weight_range = "not reported",
    sex_female_pct = 56.3,
    disease_state = paste(
      "Unvaccinated adults who acquired measles immunity through natural",
      "infection, assumed near-universal single lifetime infection before",
      "measles vaccine introduction in China."
    ),
    dose_range = "none (no intervention; naturally acquired immunity)",
    regions = "Anhua County, Hunan Province, China",
    notes = paste(
      "Cross-sectional serosurvey; 222 adults selected from 1015",
      "cross-sectional participants. Anti-measles IgG measured by SERION",
      "ELISA classic measles virus IgG and expressed in mIU/mL. The",
      "mechanistic model was fit in a Bayesian framework (CmdStanR, four",
      "chains, 1000 warmup + 3000 post-warmup draws) over ten 3-year birth",
      "cohorts (1937-1967). Zhao 2025 Section 3.3, Figure 4 and Table S4."
    )
  )

  ini({
    lforce_infection <- log(0.30)
    label("Force of infection, log of foi (1/year)") # Table S4 'lambda: Force of infection' posterior median 0.30 (95% CrI 0.21-0.39)

    lkdecay_antibody <- log(2.30e-05)
    label("Antibody decay rate, log of kdec (1/year)") # Table S4 'gamma: Decay rate of naturally-acquired antibody level' posterior median 2.30e-05 (95% CrI 1.33e-05-3.29e-05); Equation 3 applies it as a plain exponential decay exp(-gamma*(a-t)), so the implementation rate is 1/year (the table's 'log-log mIU/mL per year' is the authors' reporting unit; see the vignette Errata)

    lpeak_antibody <- 6.82
    label("Peak antibody level following infection, log scale (mIU/mL)") # Table S4 'A0,t' modal cohort posterior median on the log scale = 6.82 (back-transformed 915.99 mIU/mL); the ten 3-year cohort log-scale medians are 6.90, 6.82, 7.05, 6.82, 6.98, 6.81, 7.03, 6.64, 6.75, 6.82 (765-1153 mIU/mL), reproduced in the vignette

    expSd <- 0.79
    label("Log-scale residual (measurement) SD (unitless)") # Table S4 'sigma_obs: Measurement error' posterior median 0.79 (95% CrI 0.72-0.87); Normal residual on the log antibody scale
  })

  model({
    force_infection <- exp(lforce_infection)
    kdecay_antibody <- exp(lkdecay_antibody)
    peak_antibody <- exp(lpeak_antibody)

    # Catalytic infection: the uninfected proportion starts at 1 at birth and
    # is depleted at the (constant) force of infection.
    s_uninfected(0) <- 1

    d/dt(s_uninfected) <- -force_infection * s_uninfected
    # New infections (rate foi * s_uninfected) each deposit peak antibody,
    # which then decays first-order; the state holds the cohort-mean antibody
    # (Zhao 2025 Equations 3-4).
    d/dt(antibody) <- peak_antibody * force_infection * s_uninfected - kdecay_antibody * antibody

    Cc <- antibody
    Cc ~ lnorm(expSd)
  })
}
