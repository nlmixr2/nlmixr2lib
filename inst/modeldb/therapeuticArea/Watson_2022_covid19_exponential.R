Watson_2022_covid19_exponential <- function() {
  description <- paste(
    "Single exponential (log-linear) decay model of SARS-CoV-2 viral",
    "clearance (Model 1 of Watson et al. 2022), fitted as a Bayesian",
    "hierarchical model to 280 infection episodes of the US National",
    "Basketball Association occupational health programme (combined",
    "anterior-nares / oropharyngeal swabs, RT-qPCR). Time is days since the",
    "individually estimated time of peak viral load (from",
    "Watson_2022_covid19_updown); the log10 viral load falls linearly from",
    "the peak value e0 at the clearance rate alpha (log10 copies/mL per day).",
    "Correlated random effects: additive on e0, log-normal on alpha. Student-t",
    "residual error with estimated degrees of freedom nu. Values are",
    "posterior means of the authors' deposited Stan fit. Untreated natural",
    "history; no drug. In the fit, viral loads at Ct 40 (0.26 log10",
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
    "Rout/mod_1.RData, commit d13e684)."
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

  paper_specific_parameters <- c("viral_load_peak")

  ini({
    viral_load_peak <- 4.967
    label("Population peak log10 viral load at time zero A0 (log10 copies/mL)") # Model 1 posterior mean of 'intercept' = 4.967 (deposited Rout/mod_1.RData); Suppl. Figure 1 panel A0, green
    lkdecay_viral <- log(0.6269)
    label("Population viral clearance rate alpha (1/day)") # Model 1 posterior mean of 'coef' = 0.6269 (deposited Rout/mod_1.RData); Suppl. Figure 1 panel alpha, green

    # Random-effect SDs (Stan 'sigmasq_u', which is used as an SD in
    # diag_pre_multiply) 0.8489 and 0.3995 with posterior-mean correlation
    # 0.3961: cov = 0.3961 * 0.8489 * 0.3995. theta_1 is additive on A0,
    # theta_2 multiplies alpha by exp(theta_2). Suppl. Figure 1 panels
    # sigma_u1 and sigma_u2, green.
    etaviral_load_peak + etalkdecay_viral ~ c(0.72063, 0.13433, 0.15960)

    addSd <- 0.8785
    label("Scale of the Student-t residual error on log10 viral load sigma (log10 copies/mL)") # Model 1 posterior mean of 'sigma_vl' = 0.8785; Suppl. Figure 1 panel sigma, green
    dof_resid <- 8.680
    label("Degrees of freedom of the Student-t residual error k (unitless)") # Model 1 posterior mean of 't_dof' = 8.680; Suppl. Figure 1 panel k, green
  })

  model({
    e0_i <- viral_load_peak + etaviral_load_peak
    kdecay_viral <- exp(lkdecay_viral + etalkdecay_viral)

    # Equation 2 with the random effects of the hierarchical model:
    # f(t) = (A0 + theta_1) - (alpha * exp(theta_2)) * t
    log10_viral_load <- e0_i - kdecay_viral * t
    log10_viral_load ~ add(addSd) + dt(dof_resid)
  })
}
