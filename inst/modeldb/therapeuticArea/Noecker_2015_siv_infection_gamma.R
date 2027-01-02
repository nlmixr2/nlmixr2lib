Noecker_2015_siv_infection_gamma <- function() {
  description <- paste(
    "Preclinical (rhesus macaque, Macaca mulatta). Static landmark",
    "dose-response model (gamma-distributed host susceptibility form) for",
    "the probability of established SIVmac251 infection as a function of",
    "intrarectal viral challenge dose (Noecker 2015, Equation 17 and Figure",
    "7). Extends the single-hit model by integrating over a gamma",
    "distribution of host susceptibilities lambda with mean lambda_bar and",
    "standard deviation sigma, fitted by binomial maximum likelihood to the",
    "experimental SIVmac251 intrarectal challenge data in rhesus macaques of",
    "Liu et al. (2010): prob_siv_infection = 1 - (lambda_bar / (lambda_bar +",
    "sigma^2 * D))^(lambda_bar^2 / sigma^2), with lambda_bar = 7.3e-7 and",
    "sigma = 1.0e-6 (1/particle). Significantly improves fit over the",
    "rejected single-hit model (likelihood ratio test p < 0.0003) and",
    "achieves AIC comparable to the companion power-law and competition",
    "models (Noecker_2015_siv_infection_powerlaw and",
    "Noecker_2015_siv_infection_competition). Algebraic model with no ODE,",
    "no IIV (between-host susceptibility heterogeneity is integrated",
    "analytically into the marginal infection probability), and a binomial",
    "observation likelihood (no published residual SD).",
    sep = " "
  )
  reference <- paste(
    "Noecker C, Schaefer K, Zaccheo K, Yang Y, Day J, Ganusov VV (2015).",
    "Simple Mathematical Models Do Not Accurately Predict Early SIV Dynamics.",
    "Viruses 7(3):1189-1217. doi:10.3390/v7031189. PMID: 25781919.",
    "PMCID: PMC4379566.",
    "Equations (16)-(17) in Section 2.1.4; maximum-likelihood parameter",
    "estimates in Figure 7 caption; binomial likelihood in Supplement",
    "Equations (S1)-(S2). Challenge data from Liu J et al. (2010) J Virol",
    "84:12541-12550.",
    sep = " "
  )
  vignette <- "Noecker_2015_siv_early_dynamics"

  paper_specific_parameters <- c(
    "lmean_susceptibility",
    "lsd_susceptibility"
  )

  units <- list(
    time = "n/a (static landmark dose-response model; no time dimension)",
    dosing = "n/a (no drug dose events; viral challenge inoculum enters as the DOSE_SIV_PARTICLES covariate column)",
    concentration = "prob_siv_infection (probability of established SIV infection, 0-1)"
  )

  covariateData <- list(
    DOSE_SIV_PARTICLES = list(
      description = "Intrarectal SIVmac251 challenge inoculum dose in viral particles.",
      units = "viral particles",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Evaluated in Liu et al. (2010) across four 10-fold stock dilutions",
        "from 10^6 (1:1000 dilution) to 10^9 viral particles. Enters Equation",
        "(17) directly as D.",
        sep = " "
      ),
      source_name = "D (initial viral dose, viral particles; Eq. 17 and Fig. 7)"
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Intrarectal SIVmac251 viral challenge in uninfected rhesus macaques (Liu et al. 2010)",
    dose_range = "10^6 to 10^9 SIVmac251 viral particles intrarectally (four 10-fold stock dilutions)",
    notes = paste(
      "Binomial maximum-likelihood fit to the rhesus macaque SIVmac251",
      "challenge data of Liu et al. (2010) shown in Figure 7. Noecker 2015",
      "explicitly notes 2/6 animals infected at 10^6 viral particles and",
      "4/6 infected at 10^8 viral particles; exact group denominators for",
      "all four dose levels are not tabulated in the Noecker 2015 text.",
      sep = " "
    )
  )

  paper_specific_compartments <- c("prob_siv_infection")

  ini({
    # Noecker 2015 Figure 7 caption: gamma (lambda = 7.3 x 10^-7, sigma = 1.0 x 10^-6)
    lmean_susceptibility <- log(7.3e-7)
    label("Mean host susceptibility parameter lambda-bar (1/particle)") # Figure 7 caption: gamma lambda = 7.3 x 10^-7
    lsd_susceptibility <- log(1.0e-6)
    label("Standard deviation of gamma-distributed host susceptibility sigma (1/particle)") # Figure 7 caption: gamma sigma = 1.0 x 10^-6

    # Binomial MLE model has no Gaussian residual variance; tiny placeholder
    # SD allows rxode2 evaluation of typical-value prob_siv_infection.
    addSd_prob_siv_infection <- fixed(0.001)
    label("Placeholder additive residual SD on typical-value infection probability; source likelihood is binomial (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    mean_susceptibility <- exp(lmean_susceptibility)
    sd_susceptibility <- exp(lsd_susceptibility)

    # Equation (17) of Noecker 2015 Section 2.1.4:
    # p_inf = 1 - (lambda_bar / (lambda_bar + sigma^2 * D))^(lambda_bar^2 / sigma^2)
    var_susceptibility <- sd_susceptibility^2
    shape_gamma <- mean_susceptibility^2 / var_susceptibility
    prob_siv_infection <- 1 - (mean_susceptibility / (mean_susceptibility + var_susceptibility * DOSE_SIV_PARTICLES))^shape_gamma

    prob_siv_infection ~ add(addSd_prob_siv_infection)
  })
}
