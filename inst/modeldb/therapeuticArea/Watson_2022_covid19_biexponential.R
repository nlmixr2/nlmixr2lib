Watson_2022_covid19_biexponential <- function() {
  description <- paste(
    "Bi-exponential decay model of SARS-CoV-2 viral clearance (Model 2 of",
    "Watson et al. 2022), fitted as a Bayesian hierarchical model to 280",
    "infection episodes of the US National Basketball Association",
    "occupational health programme (combined anterior-nares / oropharyngeal",
    "swabs, RT-qPCR). Time is days since the individually estimated time of",
    "peak viral load (from Watson_2022_covid19_updown). The log10 viral load",
    "is the natural-log sum of exponentials of a fast phase (intercept",
    "e0_fast, rate alpha) and a slower persistence phase (intercept e0_slow,",
    "rate beta), as in the authors' Stan code (log_sum_exp). Four correlated",
    "random effects: additive on both intercepts, log-normal on both rates.",
    "Student-t residual error with estimated degrees of freedom nu. Values",
    "are posterior means of the authors' deposited Stan fit; this is the",
    "data-generating model of the paper's trial simulations. Untreated",
    "natural history; no drug. In the fit, viral loads at Ct 40 (0.26 log10",
    "copies/mL) were left-censored."
  )
  reference <- paste(
    "Watson JA, Kissler S, Day NPJ, Grad Y, White NJ.",
    "Characterizing SARS-CoV-2 viral clearance kinetics to improve the design",
    "of antiviral pharmacometric studies.",
    "Antimicrob Agents Chemother. 2022;66(7):e00192-22.",
    "doi:10.1128/aac.00192-22.",
    "Parameter values: posterior means of the fitted Stan model deposited",
    "with the paper (github.com/jwatowatson/SARS-CoV2-Viral-Clearance-Kinetics,",
    "Rout/mod_2.RData, commit d13e684)."
  )
  vignette <- "Watson_2022_covid19_viral_clearance"

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history viral dynamics)",
    concentration = "log10 copies/mL"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 280L,
    n_observations = 2347L,
    n_studies = 1L,
    age_range = "Not reported (professional basketball players and staff).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "SARS-CoV-2 infection (pre-Omicron and Omicron variants) detected by",
      "prospective serial RT-qPCR screening; 77 episodes had a confirmed",
      "vaccination status (17 fully vaccinated, 60 unvaccinated)."
    ),
    dose_range = "No antiviral treatment.",
    regions = "United States.",
    notes = paste(
      "NBA occupational health programme, 28 November 2020 to 10 January",
      "2022 (data of Kissler et al.). Episodes with at least 5 samples with",
      "Ct < 40 and at least one with Ct < 30 were retained (280 of 474).",
      "Ct values were converted with log10 copies/mL = 11.3408917 -",
      "0.2770306 * Ct. Only samples taken from the estimated peak to 14 days",
      "after it were fitted: 2347 samples, 1818 of them above the limit of",
      "detection."
    )
  )

  ini({
    e0_fast <- 5.572
    label("Population intercept of the fast clearance phase A0 (log10 copies/mL)") # Model 2 posterior mean of 'intercept[2]' = 5.572 (deposited Rout/mod_2.RData); Suppl. Figure 1 panel A0, orange
    lkdecay_viral_fast <- log(1.056)
    label("Population rate of the fast clearance phase alpha (1/day)") # Model 2 posterior mean of 'coef[2]' = 1.056; Suppl. Figure 1 panel alpha, orange
    e0_slow <- 1.421
    label("Population intercept of the persistence phase B0 (log10 copies/mL)") # Model 2 posterior mean of 'intercept[1]' = 1.421; Suppl. Figure 1 panel B0, orange
    lkdecay_viral_slow <- log(0.2051)
    label("Population rate of the persistence phase beta (1/day)") # Model 2 posterior mean of 'coef[1]' = 0.2051; Suppl. Figure 1 panel beta, orange

    # Random-effect SDs (Stan 'sigmasq_u', used as SDs in diag_pre_multiply)
    # 0.8676, 0.4956, 1.1790, 0.5055 for (A0, log alpha, B0, log beta), with
    # posterior-mean correlations r12 0.2947, r13 0.3009, r14 -0.1654,
    # r23 0.3449, r24 -0.1230, r34 0.2247; cov_ij = r_ij * sd_i * sd_j.
    # Suppl. Figure 1 panels sigma_u1 to sigma_u4, orange.
    etae0_fast + etalkdecay_viral_fast + etae0_slow + etalkdecay_viral_slow ~ c(
      0.75273,
      0.12672, 0.24562,
      0.30779, 0.20153, 1.39004,
      -0.07254, -0.030815, 0.13392, 0.25553
    )

    addSd <- 0.7202
    label("Scale of the Student-t residual error on log10 viral load sigma (log10 copies/mL)") # Model 2 posterior mean of 'sigma_vl' = 0.7202; Suppl. Figure 1 panel sigma, orange
    dof_resid <- 5.524
    label("Degrees of freedom of the Student-t residual error k (unitless)") # Model 2 posterior mean of 't_dof' = 5.524; Suppl. Figure 1 panel k, orange
  })

  model({
    e0_fast_i <- e0_fast + etae0_fast
    kdecay_viral_fast <- exp(lkdecay_viral_fast + etalkdecay_viral_fast)
    e0_slow_i <- e0_slow + etae0_slow
    kdecay_viral_slow <- exp(lkdecay_viral_slow + etalkdecay_viral_slow)

    # Equation 3 with the random effects of the hierarchical model:
    # f(t) = log(exp(A0 + theta_1 - alpha * exp(theta_2) * t) +
    #            exp(B0 + theta_3 - beta * exp(theta_4) * t))
    # The log and exp are natural, applied to log10 quantities, exactly as
    # in the authors' Stan code (log_sum_exp).
    log10_viral_load <- log(exp(e0_fast_i - kdecay_viral_fast * t) + exp(e0_slow_i - kdecay_viral_slow * t))
    log10_viral_load ~ add(addSd) + dt(dof_resid)
  })
}
