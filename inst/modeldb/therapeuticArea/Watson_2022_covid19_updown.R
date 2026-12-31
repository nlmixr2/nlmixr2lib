Watson_2022_covid19_updown <- function() {
  description <- paste(
    "Up-and-down phenomenological model of the full SARS-CoV-2 viral load",
    "trajectory (Equation 1 of Watson et al. 2022), fitted as a Bayesian",
    "hierarchical model to 280 infection episodes of the US National",
    "Basketball Association occupational health programme (combined",
    "anterior-nares / oropharyngeal swabs, RT-qPCR). The log10 viral load",
    "rises at the growth rate kgrow, peaks at e0 at time tpeak_viral_load and then falls",
    "at the decline rate alpha. Time is days relative to each episode's",
    "sample with the lowest Ct value. Four correlated random effects:",
    "additive on e0 and tpeak_viral_load, log-normal on both rates. Student-t residual",
    "error with the degrees of freedom fixed at 5. The authors used this fit",
    "only to re-centre each episode on its estimated peak before fitting the",
    "clearance models (Watson_2022_covid19_exponential and",
    "Watson_2022_covid19_biexponential). Values are posterior means of the",
    "authors' deposited Stan fit. Untreated natural history; no drug. In the",
    "fit, viral loads at Ct 40 (0.26 log10 copies/mL) were left-censored."
  )
  reference <- paste(
    "Watson JA, Kissler S, Day NPJ, Grad Y, White NJ.",
    "Characterizing SARS-CoV-2 viral clearance kinetics to improve the design",
    "of antiviral pharmacometric studies.",
    "Antimicrob Agents Chemother. 2022;66(7):e00192-22.",
    "doi:10.1128/aac.00192-22.",
    "Parameter values: posterior means of the fitted Stan model deposited",
    "with the paper (github.com/jwatowatson/SARS-CoV2-Viral-Clearance-Kinetics,",
    "Rout/stan_fit_prelim.RData and Make_dataset_Kissler.R, commit d13e684)."
  )
  vignette <- "Watson_2022_covid19_viral_clearance"

  paper_specific_parameters <- c("tpeak_viral_load", "viral_load_peak")

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history viral dynamics)",
    concentration = "log10 copies/mL"
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 280L,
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
      "0.2770306 * Ct. Samples from about 15 days before to 20 days after",
      "the lowest-Ct sample were fitted."
    )
  )

  ini({
    viral_load_peak <- 4.583
    label("Population peak log10 viral load A0 (log10 copies/mL)") # Up-down model posterior mean of 'A0' = 4.583 (deposited Rout/stan_fit_prelim.RData)
    lkgrow <- log(1.615)
    label("Population viral load growth rate before the peak x (1/day)") # posterior mean of 'coef[1]' = 1.615 (deposited Rout/stan_fit_prelim.RData)
    lkdecay_viral <- log(0.6234)
    label("Population viral load decline rate after the peak y (1/day)") # posterior mean of 'coef[2]' = 0.6234 (deposited Rout/stan_fit_prelim.RData)
    tpeak_viral_load <- -0.5225
    label("Population time of peak viral load relative to the lowest-Ct sample tmax (day)") # posterior mean of 't_max_pop' = -0.5225 (deposited Rout/stan_fit_prelim.RData)

    # Random-effect SDs (Stan 'sigmasq_u', used as SDs in diag_pre_multiply)
    # 0.8454, 0.6843, 0.4461, 0.4267 for (A0, log x, log y, tmax), with
    # posterior-mean correlations r12 0.4585, r13 0.2434, r14 0.1989,
    # r23 -0.2013, r24 0.7392, r34 0.0821; cov_ij = r_ij * sd_i * sd_j.
    etaviral_load_peak + etalkgrow + etalkdecay_viral + etatpeak_viral_load ~ c(
      0.71470,
      0.26525, 0.46827,
      0.091794, -0.061450, 0.19901,
      0.071750, 0.21584, 0.015628, 0.18207
    )

    addSd <- 0.8820
    label("Scale of the Student-t residual error on log10 viral load sigma (log10 copies/mL)") # posterior mean of 'sigma_vl' = 0.8820 (deposited Rout/stan_fit_prelim.RData)
    dof_resid <- fixed(5)
    label("Degrees of freedom of the Student-t residual error (unitless)") # fixed at 5 in the deposited Stan code (model_up_down_tdist.stan, student_t(5, ...))
  })

  model({
    e0_i <- viral_load_peak + etaviral_load_peak
    kgrow <- exp(lkgrow + etalkgrow)
    kdecay_viral <- exp(lkdecay_viral + etalkdecay_viral)
    tpeak_i <- tpeak_viral_load + etatpeak_viral_load

    # Equation 1: f(t) = A0 + log(x + y) - log(y * exp(-x * (t - tmax)) +
    # x * exp(y * (t - tmax))), with natural log and exp applied to log10
    # quantities as in the authors' Stan code. The value at t = tmax is A0.
    log10_viral_load <- e0_i + log(kgrow + kdecay_viral) -
      log(kdecay_viral * exp(-kgrow * (t - tpeak_i)) + kgrow * exp(kdecay_viral * (t - tpeak_i)))
    log10_viral_load ~ add(addSd) + dt(dof_resid)
  })
}
