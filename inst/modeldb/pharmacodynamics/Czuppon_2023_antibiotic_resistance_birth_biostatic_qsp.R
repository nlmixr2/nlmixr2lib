Czuppon_2023_antibiotic_resistance_birth_biostatic_qsp <- function() {
  description <- paste(
    "QSP. Theoretical within-host model of the emergence of antibiotic resistance",
    "(Czuppon 2023), scenario 'birth competition, biostatic antibiotic'. An antibiotic-sensitive and a",
    "resistant bacterial subpopulation (densities x_S and x_R, cell counts divided",
    "by the population-size scale K) compete through density regulation:",
    "bacterial density lowers the per-capita birth rate and the antibiotic",
    "subtracts the Regoes (2004) sigmoid effect alpha(c) from it too,",
    "max(beta - gamma (x_S + x_R) - alpha(c), 0); the death rate is delta.",
    "The antibiotic concentration is constant during treatment (no pharmacokinetics; dose it into central and",
    "set central back to 0 at the end of treatment). Two extra states encode the",
    "paper's branching-process survival probability (Kendall 1948, S1 Appendix",
    "Eq. B.3) of the lineage of one resistant cell present at time 0;",
    "survival_resistant_lineage is that probability up to time t. No real drug and no",
    "patients: the antibiotic-response constants are ciprofloxacin values for",
    "Escherichia coli from Regoes 2004 and the demographic rates are literature",
    "choices. A mutation probability u_mut (eta, default 0) turns that fraction of",
    "sensitive births into resistant cells (de novo emergence, S1 Appendix Section F).",
    "Deterministic; no between-subject variability or residual error.",
    "Sibling scenarios: Czuppon_2023_antibiotic_resistance_birth_biocidal_qsp,",
    "Czuppon_2023_antibiotic_resistance_death_biocidal_qsp and",
    "Czuppon_2023_antibiotic_resistance_death_biostatic_qsp."
  )
  reference <- paste(
    "Czuppon P, Day T, Debarre F, Blanquart F. A stochastic analysis of the",
    "interplay between antibiotic dose, mode of action, and bacterial competition",
    "in the evolution of antibiotic resistance. PLoS Comput Biol.",
    "2023;19(8):e1011364. doi:10.1371/journal.pcbi.1011364.",
    "Code: https://github.com/pczuppon/AMRWithinHost."
  )
  vignette <- "Czuppon_2023_antibiotic_resistance_qsp"

  units <- list(
    time = "day",
    dosing = "antibiotic concentration, in the units of mic (the paper states none)",
    concentration = "antibiotic concentration, in the units of mic (the paper states none)",
    bacteria = "density (cell count divided by the population-size scale K = popscale)"
  )
  dosing <- "central"

  paper_specific_compartment_pattern <- "^bact_"
  paper_specific_compartments <- c("surv_log_u", "surv_neg_log_prob")

  paper_specific_parameters <- c(
    "kbirth_sensitive",
    "kbirth_resistant",
    "kcomp_sensitive",
    "kcomp_resistant",
    "popscale",
    "n_resistant0",
    "u_mut"
  )

  compartmentData <- list(
    central = list(
      analyte = "antibiotic (generic biostatic drug; ciprofloxacin response constants)",
      units = "units of mic",
      specimen = "not applicable",
      verified = TRUE,
      notes = "Constant concentration c during treatment: d/dt(central) = 0. A bolus of amount c at the start of treatment sets it; a replacement record (evid = 5, amt = 0) at the end of treatment removes it."
    ),
    bact_sensitive = list(
      analyte = "antibiotic-sensitive bacteria (x_S)",
      units = "density (count / K)",
      specimen = "not applicable",
      verified = TRUE
    ),
    bact_resistant = list(
      analyte = "antibiotic-resistant bacteria (x_R)",
      units = "density (count / K)",
      specimen = "not applicable",
      verified = TRUE
    ),
    surv_log_u = list(
      analyte = "auxiliary state of the resistant-lineage survival probability",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE,
      notes = "log(u), u(t) = exp(-rho(t)) * (1 + I(t)), with rho(t) = integral of (mu_R - lambda_R) and I(t) the integral in S1 Appendix Eq. B.3."
    ),
    surv_neg_log_prob = list(
      analyte = "minus the log survival probability of the resistant lineage",
      units = "(unitless)",
      specimen = "not applicable",
      verified = TRUE,
      notes = "-log(phi(t)) = rho(t) + log(u(t)); phi(t) = 1 / (1 + I(t)) is S1 Appendix Eq. B.3."
    )
  )

  covariateData <- list()

  population <- list(
    species = "in silico (generic bacterial infection; Enterobacterales / Escherichia coli parameterisation)",
    n_subjects = NA_integer_,
    n_studies = NA_integer_,
    disease_state = "Theoretical within-host bacterial population (infection or asymptomatic carriage) treated with a constant antibiotic concentration for 7 days",
    dose_range = "constant antibiotic concentration 1e-4 to 0.6 (mic_S = 0.017), 7-day treatment (Figs 3-5)",
    notes = paste(
      "Theoretical model; no data were fitted. Antibiotic-response constants",
      "(mic_S, kappa, psi_min) are the ciprofloxacin estimates for E. coli of",
      "Regoes 2004 (AAC 48:3670); birth and death rates follow murine Salmonella",
      "infection estimates (the paper's ref. 41) and a ~6% fitness cost of",
      "resistance. The paper's stochastic analysis (Gillespie simulations,",
      "branching-process survival probability, carriage time) is built on these",
      "deterministic rates."
    )
  )

  ini({
    # Czuppon 2023 main text 'Parameterization', Fig 2-3 captions, and S1
    # Appendix Table B (default parameter set); every value is fixed by the
    # authors (theoretical model, nothing estimated).
    kbirth_sensitive <- fixed(2.5)
    label("Birth (division) rate of sensitive cells, beta_S (1/day)") # Table B: beta_S = 2.5
    kbirth_resistant <- fixed(2.25)
    label("Birth (division) rate of resistant cells, beta_R (1/day)") # Table B: beta_R = 2.25
    kdeath_sensitive <- fixed(0.5)
    label("Intrinsic death (and outflux) rate of sensitive cells, delta_S (1/day)") # Table B: delta_S = 0.5
    kdeath_resistant <- fixed(0.5)
    label("Intrinsic death (and outflux) rate of resistant cells, delta_R (1/day)") # Table B: delta_R = 0.5
    kcomp_sensitive <- fixed(1)
    label("Competition rate of sensitive cells per unit total density, gamma_S (1/day)") # Table B: gamma = 1.0; Fig 3 caption gamma_S = gamma_R = 1
    kcomp_resistant <- fixed(1)
    label("Competition rate of resistant cells per unit total density, gamma_R (1/day)") # Table B: gamma = 1.0; Fig 3 caption gamma_S = gamma_R = 1
    mic <- fixed(0.017)
    label("Minimum inhibitory concentration of the sensitive strain, mic_S (not stated)") # Table B: mic_S = 0.017; Fig 3 caption
    mic_fold_resistant <- fixed(10)
    label("Resistant MIC as a multiple of the sensitive MIC, mic_R / mic_S (unitless)") # Fig 3 middle column 'intermediate'; code surv_prob_inter.py mic = 0.017*10 (low 5, high 20)
    kgrow_net_min <- fixed(-156 * log(10))
    label("Maximal decline rate under antibiotic on the natural-log scale, psi_min (1/day)") # Table B: psi_min = -156 x log(10); code: log(10)*(-6.5)*24
    hill <- fixed(1.1)
    label("Steepness of the antibiotic response curve, kappa (unitless)") # Table B: kappa = 1.1
    popscale <- fixed(1000)
    label("Order of the population size, cells per unit density, K (unitless)") # Table B: K = 1,000
    n_resistant0 <- fixed(1)
    label("Initial number of resistant cells, X_R(0) (count)") # Table B: X_R(0) = 1 (standing genetic variation)
    u_mut <- fixed(0)
    label("Probability that a sensitive birth produces a resistant cell, eta (fraction)") # Table B: eta = 0 (varied in Section F: 1/(50K), 1/(10K))
  })

  model({
    # Maximal growth rate psi_max,j = beta_j - delta_j (main text after Eq. 2)
    kgrow_net_max_sensitive <- kbirth_sensitive - kdeath_sensitive
    kgrow_net_max_resistant <- kbirth_resistant - kdeath_resistant
    mic_resistant <- mic * mic_fold_resistant

    # Constant antibiotic concentration during treatment (main text: 'we
    # neglect pharmacokinetics and model a constant antibiotic concentration')
    d/dt(central) <- 0
    Cc <- central
    conc_pos <- max(central, 0)

    # Antibiotic response curve alpha_j(c), main text Eq. (2) (Regoes 2004)
    ratio_sensitive <- (conc_pos / mic)^hill
    ratio_resistant <- (conc_pos / mic_resistant)^hill
    kdrug_sensitive <- (kgrow_net_max_sensitive - kgrow_net_min) * ratio_sensitive /
      (ratio_sensitive - kgrow_net_min / kgrow_net_max_sensitive)
    kdrug_resistant <- (kgrow_net_max_resistant - kgrow_net_min) * ratio_resistant /
      (ratio_resistant - kgrow_net_min / kgrow_net_max_resistant)

    # Table 1, birth competition + biostatic: lambda_j = max(beta_j - gamma_j
    # (x_S + x_R) - alpha_j(c), 0); mu_j = delta_j
    bact_total <- bact_sensitive + bact_resistant
    birth_sensitive <- max(kbirth_sensitive - kcomp_sensitive * bact_total - kdrug_sensitive, 0)
    death_sensitive <- kdeath_sensitive
    birth_resistant <- max(kbirth_resistant - kcomp_resistant * bact_total - kdrug_resistant, 0)
    death_resistant <- kdeath_resistant

    # S1 Appendix Eq. (A.3); with eta > 0 a fraction eta of sensitive births
    # are resistant (S1 Appendix Section F, de novo emergence)
    d/dt(bact_sensitive) <- ((1 - u_mut) * birth_sensitive - death_sensitive) * bact_sensitive
    d/dt(bact_resistant) <- (birth_resistant - death_resistant) * bact_resistant +
      u_mut * birth_sensitive * bact_sensitive

    # S1 Appendix Table B: x_S(0) = (beta_S - delta_S) / gamma (carrying
    # capacity), x_R(0) = X_R(0) / K (one resistant cell)
    bact_sensitive(0) <- (kbirth_sensitive - kdeath_sensitive) / kcomp_sensitive
    bact_resistant(0) <- n_resistant0 / popscale

    # Branching-process survival of the lineage of one resistant cell present
    # at time 0 (S1 Appendix Section B; standing variation, eta = 0). The resistant rates use x_S
    # only: the resistant lineage is assumed too small to affect competition
    # (S1 Appendix after Eq. B.5). Kendall's formula,
    #   phi(t) = 1 / (1 + int_0^t mu_R(s) exp(rho(s)) ds),
    #   rho(s) = int_0^s (mu_R - lambda_R),
    # is solved as u = exp(-rho) (1 + I), log u' = mu_R / u - (mu_R - lambda_R)
    # and (-log phi)' = mu_R / u, which never overflows.
    lambda_branch <- max(kbirth_resistant - kcomp_resistant * bact_sensitive - kdrug_resistant, 0)
    mu_branch <- death_resistant
    d/dt(surv_log_u) <- mu_branch * exp(-surv_log_u) - (mu_branch - lambda_branch)
    d/dt(surv_neg_log_prob) <- mu_branch * exp(-surv_log_u)
    survival_resistant_lineage <- exp(-surv_neg_log_prob)

    # Resistant frequency (S1 Appendix Section D.1)
    freq_resistant <- bact_resistant / bact_total
  })
}
