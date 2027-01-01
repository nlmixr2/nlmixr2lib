Mehra_2024_vivax_hypnozoite <- function() {
  description <- "Within-host infection model (no drug). Plasmodium vivax hypnozoite reservoir under the 'exponential clock' model of Mehra 2024, calibrated to the SPf66 vaccine-trial cohort (children aged 2 to 15 years, Thailand-Myanmar border): infective bites arrive at the force of inoculation (piecewise constant, one value before and one after study day 200, constant from birth before the study), each bite inoculates a geometric number of successful sporozoites (mean nu) of which a fixed fraction (0.4) become hypnozoites, and each hypnozoite activates at a constant rate. The ODE state is the expected hypnozoite count per host (exact for the mean of the stochastic model); the probability that a host carries no hypnozoites is the exact closed form from the probability generating function. Outputs are the expected relapse, primary-infection and symptomatic-infection rates, with the age-dependent probability that a bloodstream infection is symptomatic. Time is study day; AGE is the age at enrolment."
  reference <- paste(
    "Mehra S, Nosten F, Luxemburger C, White NJ, Watson JA. (2024). Modeling",
    "the within-host dynamics of Plasmodium vivax hypnozoite activation:",
    "An analysis of the SPf66 vaccine trial. Proc Natl Acad Sci U S A",
    "121(51):e2401024121. doi:10.1073/pnas.2401024121.",
    "Posterior medians of rho and gamma from the authors' deposited MCMC",
    "output (github.com/somyamehra/SPf66, commit bf04bf6,",
    "Spf66_calibration/MCMC_results_main.rds).",
    sep = " "
  )
  vignette <- "Mehra_2024_vivax_hypnozoite"

  # The expected hypnozoite count has no canonical compartment analogue.
  paper_specific_compartments <- c("hypnozoite")
  paper_specific_parameters <- c(
    "lfoi_early",
    "lfoi_late",
    "lbatch_spz",
    "logitpsymp_amax",
    "lshape_psymp",
    "age_min",
    "age_max",
    "tshift_foi"
  )

  dosing <- "hypnozoite"

  units <- list(
    time = "day",
    dosing = "hypnozoites (a bolus adds hypnozoites to the expected reservoir)",
    concentration = "hypnozoites (expected count per host); rates per day; probabilities unitless"
  )

  covariateData <- list(
    AGE = list(
      description = "Age at enrolment in the SPf66 trial",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Held constant over the study period (the trial records age at enrolment in whole years, 2 to 15). It sets the duration of hypnozoite accrual from birth before study day 0 and the probability that a bloodstream infection is symptomatic (Eq. 1). Ages outside 2 to 15 years are clamped to that range in Eq. 1.",
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    hypnozoite = list(
      analyte = "Plasmodium vivax hypnozoites destined to activate (expected count per host)",
      units = "hypnozoites",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1344,
    n_studies = 1,
    age_range = "2-15 years at enrolment",
    disease_state = "Children followed daily for symptomatic malaria in a camp for displaced persons (Shoklo camp, mostly Karen) in an area of low, seasonal P. vivax and P. falciparum co-transmission; 2,504 symptomatic P. vivax and 1,164 symptomatic P. falciparum episodes over 1,988 person-years. Vivax episodes treated with chloroquine, falciparum or mixed episodes with artesunate-mefloquine; no radical cure (primaquine) as standard of care.",
    dose_range = "Not applicable (natural exposure to infective mosquito bites; posterior mean force of inoculation 0.57 bites/year before and 0.50 bites/year after study day 200).",
    regions = "Thailand-Myanmar border (Shoklo refugee camp), October 1993 to July 1995",
    notes = "SPf66 randomised double-blind P. falciparum vaccine trial (no vaccine efficacy). Age distribution and observed incidence by age in Supplementary Table A.3. Bayesian fit (Metropolis-Hastings, 4 chains x 100,000 iterations, 20% burn-in) to the 10-day-window sequence of symptomatic vivax episodes per child; no between-subject variability beyond the model's own stochasticity (homogeneous transmission assumed)."
  )

  ini({
    # ---- Hypnozoite activation and inoculation (Supplementary Table C.1; main-text Results) ----
    lkact <- log(1 / 171); label("Hypnozoite activation rate eta (1/day)") # Table C.1 row '1/eta': 171 [144, 206] days; Results: 'activation rate of 1/171 d-1'
    lbatch_spz <- log(6.9); label("Mean size of the successful sporozoite inoculum per infective bite nu (count)") # Table C.1 row 'nu': 6.9 [5.4, 8.7]
    frac_hyp <- fixed(0.4); label("Probability that a successful sporozoite forms a hypnozoite p_rel (fraction)") # Methods 'Bayesian inference': 'set to prel=0.4'; Box 1 ratio 6:4

    # ---- Force of inoculation (infective bites per host per day), averaged over seasonality ----
    lfoi_early <- log(0.57 / 365); label("Force of inoculation Lambda1 before study day 200, and from birth before the study (1/day)") # Table C.1 row 'Lambda1': 0.57 [0.47, 0.69] year-1
    lfoi_late <- log(0.50 / 365); label("Force of inoculation Lambda2 after study day 200 (1/day)") # Table C.1 row 'Lambda2': 0.50 [0.40, 0.60] year-1
    tshift_foi <- fixed(200); label("Study day at which the force of inoculation switches from Lambda1 to Lambda2 (day)") # Methods 'Seasonality': 'before and after April 1994 (day 200 of the study period)'

    # ---- Age-dependent probability of a symptomatic bloodstream infection (Eq. 1) ----
    logitpsymp_amax <- 0.1785; label("Logit of rho, the probability that a bloodstream infection is symptomatic at age 15 relative to age 2 (unitless)") # authors' deposited MCMC output Spf66_calibration/MCMC_results_main.rds: posterior median LOGIT_RHO = 0.178 (rho = 0.545); not printed in the paper
    lshape_psymp <- 0.5989; label("Log of the shape exponent gamma of the age-dependent symptomatic probability (unitless)") # authors' deposited MCMC output Spf66_calibration/MCMC_results_main.rds: posterior median LOG_GAMMA = 0.599 (gamma = 1.82); not printed in the paper
    age_min <- fixed(2); label("Youngest enrolment age, at which every bloodstream infection is symptomatic (year)") # Eq. 1: amin = 2 y
    age_max <- fixed(15); label("Oldest enrolment age, at which the symptomatic probability equals rho (year)") # Eq. 1: amax = 15 y
  })
  model({
    # ---- Individual parameters ----
    kact <- exp(lkact)
    batch_spz <- exp(lbatch_spz)
    foi_early <- exp(lfoi_early)
    foi_late <- exp(lfoi_late)
    rho <- expit(logitpsymp_amax)
    shape_psymp <- exp(lshape_psymp)

    # Geometric batch thinned by p_rel: hypnozoites per bite are geometric with this mean
    batch_hyp <- batch_spz * frac_hyp
    # Probability that a bite yields at least one immediately developing sporozoite
    # (a primary infection): 1 - PGF of the geometric batch at p_rel
    prob_primary_bite <- 1 - 1 / (1 + batch_spz * (1 - frac_hyp))

    # Piecewise-constant force of inoculation (seasonality averaged out)
    foi <- foi_early
    if (t >= tshift_foi) {
      foi <- foi_late
    }

    # ---- Expected hypnozoite reservoir ----
    # Accrual from birth (empty reservoir) under foi_early for AGE years before study day 0
    age_days <- AGE * 365.25
    hypnozoite(0) <- foi_early * batch_hyp / kact * (1 - exp(-kact * age_days))
    d/dt(hypnozoite) <- foi * batch_hyp - kact * hypnozoite

    # ---- Probability of carrying no hypnozoites (exact, from the PGF) ----
    # P(H(t) = 0) = exp(-int lambda(tau) * f(t - tau) dtau) with
    # f(s) = batch_hyp * exp(-kact s) / (1 + batch_hyp * exp(-kact s)); its antiderivative
    # is -log(1 + batch_hyp * exp(-kact s)) / kact, integrated over the bites from birth
    # (study day -age_days) to t, split at tshift_foi.
    t_early <- t
    if (t > tshift_foi) {
      t_early <- tshift_foi
    }
    cum_early <- foi_early * (log(1 + batch_hyp * exp(-kact * (t - t_early))) - log(1 + batch_hyp * exp(-kact * (t + age_days)))) / kact
    cum_late <- 0
    if (t > tshift_foi) {
      cum_late <- foi_late * (log(1 + batch_hyp) - log(1 + batch_hyp * exp(-kact * (t - tshift_foi)))) / kact
    }
    prob_hyp_free <- exp(-(cum_early + cum_late))
    prob_hyp_carrier <- 1 - prob_hyp_free

    # ---- Age-dependent probability that a bloodstream infection is symptomatic (Eq. 1) ----
    age_frac <- (AGE - age_min) / (age_max - age_min)
    if (age_frac < 0) {
      age_frac <- 0
    }
    if (age_frac > 1) {
      age_frac <- 1
    }
    psymp <- 1 - (1 - rho) * age_frac^shape_psymp

    # ---- Expected event rates (per host per day) ----
    rate_relapse <- kact * hypnozoite
    rate_primary <- foi * prob_primary_bite
    rate_bloodstream <- rate_relapse + rate_primary
    rate_symptomatic <- psymp * rate_bloodstream
  })
}
