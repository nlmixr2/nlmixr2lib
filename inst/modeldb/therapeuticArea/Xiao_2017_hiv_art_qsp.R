Xiao_2017_hiv_art_qsp <- function() {
  description <- paste(
    "QSP. HIV viral dynamics over the entire course of infection, from",
    "infection to death, with and without combination antiretroviral",
    "therapy (ART). The classic target-cell-limited model (uninfected CD4+",
    "T cells 'target', productively infected cells 'infected', free virus",
    "'virus') has an infection rate k(t) and a viral production rate",
    "lambda(t) that are divided by a three-parameter Weibull function",
    "W = 1 - exp(-((Tm - t)/beta)^alpha), so both rates rise without bound",
    "as t approaches the location parameter Tm, the life expectancy since",
    "infection without therapy. This reproduces the acute, latent and AIDS",
    "stages of the viral-load 'bathtub curve'. From the ART start t_art the",
    "rates are scaled by l and the Weibull location becomes Tm + tau(t),",
    "where tau(t) is the treatment benefit index (TBI): a saturating Emax",
    "function of time on ART, tau(t) = taum * eff * x / (tau50 + eff * x),",
    "with x the time on ART and taum = Td - t_art. After drug-resistant",
    "virus emerges at t_resist, the efficacy falls to q * eff and tau50",
    "rises to p * tau50, with a constant that keeps tau(t) continuous.",
    "Life expectancy on ART, Te, is the first root of Tm + tau(t) - t = 0.",
    "The rates diverge there, so simulate only to t < Te; the output",
    "le_remaining is the time left before that root. The adherence",
    "extension holds the TBI flat on days the dose is missed and lets",
    "tau50 and eff drift with the cumulative number of missed days.",
    "Deterministic typical-value model: no between-subject variability and",
    "no residual error. Time 0 is the time of HIV infection."
  )
  reference <- paste(
    "Xiao Y, Tang S, Zhou Y, Smith RJ, Wu J, Wang N. (2017). Personalized",
    "life expectancy and treatment benefit index of antiretroviral therapy.",
    "Theor Biol Med Model 14:1. doi:10.1186/s12976-016-0047-0.",
    "Equations (1)-(18) and baseline parameter values from Table 1; the",
    "per-patient estimates in Tables 2 and 3 are reproduced in the vignette."
  )
  vignette <- "Xiao_2017_hiv_art_qsp"

  paper_specific_compartments <- c("art_time_eff", "art_time_eff_pre_resist")
  # Weibull modulation, life-expectancy, treatment-benefit-index and adherence
  # constants of the Xiao 2017 framework; no other model uses them.
  paper_specific_parameters <- c(
    "lwscale_infect",
    "lwshape_infect",
    "lwscale_prod",
    "lwshape_prod",
    "lwscale_infect_art",
    "lwshape_infect_art",
    "lwscale_prod_art",
    "lwshape_prod_art",
    "lt_life_untreated",
    "f_rate_art",
    "eff_art",
    "lt50_art",
    "fold_tau50_resist",
    "lt_natural_death",
    "t_art",
    "t_resist",
    "r1_tau50_missed",
    "r2_eff_missed"
  )

  units <- list(
    time = "day",
    dosing = "no dosing (ART enters through the parameters t_art and t_resist and the ART_DOSE_TAKEN covariate)",
    concentration = "CD4+ T cells and infected cells per uL; free virus virions per uL"
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected CD4+ T cells",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected CD4+ T cells",
      units = "cells/uL",
      specimen = "blood cell",
      verified = TRUE
    ),
    virus = list(
      analyte = "free HIV virions",
      units = "virions/uL",
      specimen = "plasma",
      verified = TRUE
    ),
    art_time_eff = list(
      analyte = "effective time on ART (days on which the dose was taken)",
      units = "day",
      specimen = "not applicable",
      verified = TRUE
    ),
    art_time_eff_pre_resist = list(
      analyte = "effective time on ART accrued before drug-resistant virus emerged",
      units = "day",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    ART_DOSE_TAKEN = list(
      description = "Daily ART adherence indicator: 1 = the prescribed dose was taken on that day, 0 = the dose was missed",
      units = "(binary)",
      type = "binary",
      reference_category = 1,
      notes = paste(
        "Time-varying; supply one record per day (or one per change) and",
        "rely on last-observation-carried-forward interpolation. Only read",
        "while t >= t_art. Set to 1 throughout for full adherence, which",
        "reduces the TBI to Xiao 2017 Eq. (6)-(7). The set of days with",
        "ART_DOSE_TAKEN = 0 is the missed-dose set D_a of Eq. (14)."
      ),
      source_name = "D_a (set of missed-dose days), d_a (adherence rate)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "Not reported.",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Chinese",
    disease_state = "HIV-1 infection on first-line combination antiretroviral therapy",
    dose_range = "First-line combination ART regimens (drugs and doses not reported).",
    regions = "China (Hubei and Yunnan provinces and a third province printed as 'Aihui')",
    notes = paste(
      "Longitudinal cohort of 464 HIV-infected individuals recruited from",
      "November 2003, with CD4 counts every 3 months and viral loads every",
      "6 months. 15 patients with sufficient CD4 and viral-load data were",
      "fitted individually by least squares (Xiao 2017 'The data' and",
      "'The simulation method'): 4 deaths (patients 1-4), 3 patients",
      "tested at ART start (5-7) and 8 patients tested after a period of",
      "treatment (8-15). The structural constants s, d, k, delta, lambda",
      "and c were taken from the literature (Table 1). The values in ini()",
      "are the Table 1 baseline values, not a population fit."
    )
  )

  ini({
    # Literature constants (Table 1, reference 21), not estimated by Xiao 2017.
    lkin_target <- fixed(log(15))
    label("Supply rate of uninfected CD4+ T cells from precursors, s (cells/uL/day)") # Table 1: s = 15
    lkdeath_target <- fixed(log(0.02))
    label("Death rate of uninfected CD4+ T cells, d (1/day)") # Table 1: d = 0.02
    lkinfect <- fixed(log(2.1818e-7))
    label("Infection rate per virion without ART, k (uL/virion/day)") # Table 1: k = 2.1818x10^-7
    lkdeath_infected <- fixed(log(0.35))
    label("Death rate of productively infected cells, delta (1/day)") # Table 1: delta = 0.35
    lprod_virus <- fixed(log(3928.6))
    label("Virions produced per infected cell without ART, lambda (virions/cell/day)") # Table 1: lambda = 3928.6
    lkel_virus <- fixed(log(2.4))
    label("Clearance rate of free virus, c (1/day)") # Table 1: c = 2.4

    # Weibull modulation of k(t) and lambda(t), Eqs. (2)-(5); Table 1 'baseline values'
    # with the ART (over-bar) value in parentheses.
    lwscale_infect <- log(1500)
    label("Weibull scale of the infection rate without ART, beta_k (day)") # Table 1: beta_k = 1500
    lwshape_infect <- log(1.1)
    label("Weibull shape of the infection rate without ART, alpha_k (unitless)") # Table 1: alpha_k = 1.1
    lwscale_prod <- log(200)
    label("Weibull scale of the viral production rate without ART, beta_lambda (day)") # Table 1: beta_lambda = 200
    lwshape_prod <- log(0.04)
    label("Weibull shape of the viral production rate without ART, alpha_lambda (unitless)") # Table 1: alpha_lambda = 0.04
    lwscale_infect_art <- log(225)
    label("Weibull scale of the infection rate on ART, beta_k bar (day)") # Table 1: beta_k bar = 225
    lwshape_infect_art <- log(1.1)
    label("Weibull shape of the infection rate on ART, alpha_k bar (unitless)") # Table 1: alpha_k bar = 1.1
    lwscale_prod_art <- log(200)
    label("Weibull scale of the viral production rate on ART, beta_lambda bar (day)") # Table 1: beta_lambda bar = 200
    lwshape_prod_art <- log(0.04)
    label("Weibull shape of the viral production rate on ART, alpha_lambda bar (unitless)") # Table 1: alpha_lambda bar = 0.04
    lt_life_untreated <- log(11 * 365)
    label("Life expectancy since infection without therapy, Weibull location Tm (day)") # Table 1: Tm = 11 [5,16] x 365 days

    # ART and the treatment benefit index, Eqs. (5)-(7); Table 1.
    f_rate_art <- 0.935
    label("Factor on k and lambda while on ART, l (unitless)") # Table 1 footnote: l = 0.935 (k bar = l k, lambda bar = l lambda)
    eff_art <- 0.95
    label("Drug efficacy of combination therapy, eta (unitless)") # Table 1: eta = 0.95 [0.5 1]
    lt50_art <- log(30 * 365)
    label("Duration of treatment giving half the maximal TBI, tau50 (day)") # Table 1: tau50 = 30 [20, 100] x 365 days
    fold_tau50_resist <- 3
    label("Fold increase of tau50 after drug resistance emerges, p (unitless)") # Table 1 footnote: p = 3 (tau50 bar = p tau50)
    frac_eff_resist <- 1
    label("Fraction of drug efficacy kept after drug resistance emerges, q (unitless)") # Table 1 footnote: q = 1 (eta bar = q eta)
    lt_natural_death <- fixed(log(74 * 365))
    label("Time of natural death since infection, Td (day)") # Table 1: Td = 74 x 365 days; taum = Td - Ts
    t_art <- fixed(7.7228 * 365)
    label("Time of ART initiation since infection, Ts (day)") # Results, Fig. 7 and 9 captions: Ts = 7.7228 years for B_CD4 = 350 cells/uL and Tm = 11 years
    t_resist <- fixed(1e6)
    label("Time of emergence of drug-resistant virus since infection, Tr (day)") # Table 1: Tr random in [Ts, Te]; default 1e6 = no resistance

    # Adherence, Eq. (18); r1 = r2 = 1 removes the effect (Fig. 9a-b).
    r1_tau50_missed <- fixed(1)
    label("Per-missed-day factor on tau50, r1 (unitless)") # Eq. (18); Fig. 9a-b r1 = 1, Fig. 9c-d and Fig. 10 r1 = 1.0001
    r2_eff_missed <- fixed(1)
    label("Per-missed-day factor on drug efficacy, r2 (unitless)") # Eq. (18); Fig. 9a-b r2 = 1, Fig. 9c-d and Fig. 10 r2 = 0.9999

    # Initial conditions at infection (Table 1, 'Initial').
    target0 <- fixed(1200)
    label("Uninfected CD4+ T cells at infection, T(0) (cells/uL)") # Table 1: T initial = 1200 per uL
    virus0 <- fixed(100)
    label("Free virus at infection, V(0) (virions/uL)") # Table 1: V initial = 100 per uL
  })
  model({
    s <- exp(lkin_target)
    dd <- exp(lkdeath_target)
    k <- exp(lkinfect)
    kdeath_infected <- exp(lkdeath_infected)
    prod_virus <- exp(lprod_virus)
    kel_virus <- exp(lkel_virus)
    wscale_infect <- exp(lwscale_infect)
    wshape_infect <- exp(lwshape_infect)
    wscale_prod <- exp(lwscale_prod)
    wshape_prod <- exp(lwshape_prod)
    wscale_infect_art <- exp(lwscale_infect_art)
    wshape_infect_art <- exp(lwshape_infect_art)
    wscale_prod_art <- exp(lwscale_prod_art)
    wshape_prod_art <- exp(lwshape_prod_art)
    t_life_untreated <- exp(lt_life_untreated)
    tau50 <- exp(lt50_art)
    t_natural_death <- exp(lt_natural_death)

    on_art <- 0
    if (t >= t_art) on_art <- 1
    resist <- 0
    if (t >= t_resist) resist <- 1

    # Effective time on ART: grows by one day per day on which the dose is
    # taken and stays flat on missed days, which holds the TBI at its value
    # from the last day the dose was taken (Eqs. 15-17). The second state
    # stops accruing at t_resist and fixes the continuity constant of Eq. (7).
    d/dt(art_time_eff) <- on_art * ART_DOSE_TAKEN
    d/dt(art_time_eff_pre_resist) <- on_art * (1 - resist) * ART_DOSE_TAKEN

    # Cumulative missed days since t_art (h in Eqs. 15-18).
    missed_days <- on_art * (t - t_art - art_time_eff)

    # Eq. (18): adherence-adjusted sensitivity and efficacy; over-bar values
    # after resistance are p * tau50 and q * eff (Table 1 footnote).
    tau50_da <- tau50 * r1_tau50_missed^missed_days
    eff_da <- eff_art * r2_eff_missed^missed_days
    tau50_resist <- fold_tau50_resist * tau50_da
    eff_resist <- frac_eff_resist * eff_da

    # Treatment benefit index, Eqs. (6)-(7).
    taum <- t_natural_death - t_art
    x_art <- art_time_eff
    x_pre <- art_time_eff_pre_resist
    tau_pre <- taum * eff_da * x_art / (tau50_da + eff_da * x_art)
    tau_resist_const <- taum * (eff_da * x_pre / (tau50_da + eff_da * x_pre) -
      eff_resist * x_pre / (tau50_resist + eff_resist * x_pre))
    tau_post <- taum * eff_resist * x_art / (tau50_resist + eff_resist * x_art) +
      tau_resist_const
    tbi <- on_art * ((1 - resist) * tau_pre + resist * tau_post)

    # Weibull location: Tm without ART, Tm + tau(t) on ART (Eq. 5). The
    # rates diverge as the location is reached (Eq. 8); the floor only
    # keeps the power defined if a solve is run past that point.
    t_loc <- t_life_untreated + tbi
    le_remaining <- t_loc - t
    rem <- le_remaining
    if (rem < 1e-6) rem <- 1e-6

    wscale_k <- wscale_infect
    wshape_k <- wshape_infect
    wscale_l <- wscale_prod
    wshape_l <- wshape_prod
    f_rate <- 1
    if (on_art == 1) {
      wscale_k <- wscale_infect_art
      wshape_k <- wshape_infect_art
      wscale_l <- wscale_prod_art
      wshape_l <- wshape_prod_art
      f_rate <- f_rate_art
    }
    weib_k <- 1 - exp(-(rem / wscale_k)^wshape_k)
    weib_l <- 1 - exp(-(rem / wscale_l)^wshape_l)
    k_t <- f_rate * k / weib_k
    p_virus_t <- f_rate * prod_virus / weib_l

    # Eq. (1).
    d/dt(target) <- s - dd * target - k_t * virus * target
    d/dt(infected) <- k_t * virus * target - kdeath_infected * infected
    d/dt(virus) <- p_virus_t * infected - kel_virus * virus

    target(0) <- target0
    virus(0) <- virus0

    cd4 <- target
    log10_viral_load <- log10(virus)
  })
}
