Sun_2016_hiv_haart_qsp <- function() {
  description <- paste(
    "QSP (within-host HIV-1 disease progression with HAART). Target-cell /",
    "infected-cell / free-virus model whose infection rate and per-cell",
    "virion production rise over the infection age through a",
    "Weibull-location term that diverges at the maximum life span Tm, so a",
    "single deterministic solve reproduces the primary stage, the",
    "asymptomatic set point with a slow CD4+ decline, and the late",
    "viral-load rise of the AIDS stage. HAART started at a user-supplied",
    "time scales both rates (l1 before, l2 after the emergence of drug",
    "resistance), shortens the Weibull scale of the infection rate (k1,",
    "k2) and moves the location by a hyperbolic, drug-efficacy-driven",
    "life-span extension tau(t) that switches parameters, continuously, at",
    "the resistance time. Typical-course simulation model: no IIV and no",
    "residual error; the paper's between-host stochastic transmission",
    "layer is not included."
  )
  reference <- paste(
    "Sun X, Xiao Y, Peng Z, Wang N. Early HAART Initiation May Not Reduce",
    "Actual Reproduction Number and Prevalence of MSM Infection:",
    "Perspectives from Coupled within- and between-Host Modelling Studies",
    "of Chinese MSM Populations. PLoS One. 2016;11(3):e0150513.",
    "doi:10.1371/journal.pone.0150513. PMCID PMC4773120. Within-host",
    "model Eqs. (1)-(5); parameter values S2 File Tables A and B; typical",
    "course and HAART scenario values in S1 File Figures A and E-G."
  )
  vignette <- "Sun_2016_hiv_haart_qsp"

  # Cell and virion states are per microlitre of blood: CD4+ counts in S1
  # File Figure A run to 1,200 cells/uL and the text reports viral loads in
  # copies/uL ('5 x 10^5 per uL', '1.1 x 10^5 to 2 x 10^5 copies/uL'). The
  # S1 File Figure C axis is labelled copies/mL; the ODE values themselves
  # are the same either way, because only the product k * V enters the
  # target-cell equations.
  units <- list(time = "day", dosing = "not applicable", concentration = "copies/uL")

  paper_specific_parameters <- c(
    "wscale_infect",
    "wshape_infect",
    "wscale_prod",
    "wshape_prod",
    "tm_life",
    "haart_on",
    "t_haart",
    "t_resist",
    "ratio_et50_post_pre_resistance",
    "eff_b",
    "eff_a",
    "frate_b",
    "frate_a",
    "fscale_b",
    "fscale_a",
    "init_target",
    "init_virus",
    "prod_virus_tcell"
  )

  covariateData <- list()

  compartmentData <- list(
    target = list(
      analyte = "uninfected CD4+ T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected CD4+ T cells",
      units = "cells/uL",
      specimen = "whole blood",
      verified = TRUE
    ),
    virus = list(
      analyte = "free HIV-1 virions",
      units = "copies/uL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 0,
    n_studies = 0,
    disease_state = paste(
      "Simulated HIV-1 infection from the infecting event to death,",
      "untreated or with HAART started when CD4+ counts fall to a",
      "baseline level BCD4 (500 or 350 cells/uL in the source)"
    ),
    regions = "China (men who have sex with men; between-host layer only)",
    notes = paste(
      "Not fitted to patient data. s, d, delta and c are taken by the",
      "authors from Tang et al.; k and lambda are fixed constants and the",
      "Weibull scale and shape parameters vary between individuals by",
      "uniform distributions (S2 File Table A); Tm ~ Weibull(11.22, 27.51)",
      "years (mean 11, SD 0.5). The values packaged here are the single",
      "'typical course' set the authors use in S1 File Figures A and E-G.",
      "HAART parameters are uniform ranges for two situations x two",
      "initiation thresholds (S2 File Table B); the packaged HAART defaults",
      "are the Situation 1, BCD4 = 350 range midpoints."
    )
  )

  ini({
    # ---- Within-host viral dynamics (S2 File Table A) ----------------------
    kprod_tcell_uninfected <- fixed(15); label("Supply rate of CD4+ T cells from precursors s (cells/uL/day)") # S2 Table A, s = 15
    kdeath_tcell_uninfected <- fixed(0.02); label("Death rate of uninfected CD4+ T cells d (1/day)") # S2 Table A, d = 0.02 day-1
    kdeath_infected_tcell <- fixed(0.45); label("Death rate of infected CD4+ T cells delta (1/day)") # S2 Table A, delta = 0.45 day-1
    kel_virus <- fixed(2.4); label("Death or clearance rate of free virus c (1/day)") # S2 Table A, c = 2.4 day-1
    kinfect_tcell <- fixed(2.1818e-7); label("Infection rate per virion before treatment k (uL/copy/day)") # S2 Table A, k = 2.1818e-7
    prod_virus_tcell <- fixed(3928.6); label("Free virus produced per infected CD4+ T cell before treatment lambda (copies/cell/day)") # S2 Table A, lambda = 3928.6

    # ---- Weibull time-variation of k(t) and lambda(t) (Eqs. 2-4) -----------
    # S2 Table A gives individual ranges (beta_k U[3300,3500], alpha_k
    # U[0.8,1.1], beta_lambda U[4000,6000], alpha_lambda U[0.01,1]); the
    # values below are the typical-course set of S1 File Figures A and E-G.
    wscale_infect <- fixed(3400); label("Weibull scale of the infection rate beta_k (day)") # S1 Fig A caption, beta_k = 3400 (S2 Table A range U[3300,3500])
    wshape_infect <- fixed(1.1); label("Weibull shape of the infection rate alpha_k (unitless)") # S1 Fig A caption, alpha_k = 1.1 (S2 Table A range U[0.8,1.1])
    wscale_prod <- fixed(5000); label("Weibull scale of the virion production rate beta_lambda (day)") # S1 Fig A caption, beta_lambda = 5000 (S2 Table A range U[4000,6000])
    wshape_prod <- fixed(0.04); label("Weibull shape of the virion production rate alpha_lambda (unitless)") # S1 Fig A caption, alpha_lambda = 0.04 (S2 Table A range U[0.01,1])
    tm_life <- fixed(11); label("Weibull location: maximum life span without therapy Tm (year)") # S1 Fig A caption, Tm = 11 x 365 days; Methods, Tm ~ Weibull with mean 11 years

    # ---- HAART (Eqs. 3-5; S2 File Tables A and B) --------------------------
    # haart_on = 0 gives the untreated course. t_haart is Tt, the infection
    # age at which CD4+ counts reach BCD4 (the source determines it from the
    # untreated course; supply it from a solve with haart_on = 0).
    haart_on <- fixed(0); label("HAART switch: 0 = untreated, 1 = HAART from t_haart (unitless)") # Methods 'Within-host viral dynamics Model'; tau(t) = 0 in the absence of HAART
    t_haart <- fixed(1897); label("HAART initiation time since infection Tt (day)") # S2 Table A, Tt determined by BCD4; 1897 days is where CD4+ first falls to 350 cells/uL after the primary stage of the packaged typical course
    t_resist <- fixed(2.2311); label("Time from HAART initiation to emergence of drug resistance rt (year)") # Table 3 / S2 Table A, rt ~ Exp(0.4482) for BCD4 = 350, mean 1/0.4482 = 2.2311 years
    emax_lifespan_extension <- fixed(35); label("Maximum life-span extension after initiating HAART tau_m (year)") # S1 Figs E-G captions, tau_m = 35 years (S2 Table A range U[30,40])
    et50_lifespan_extension_pre_resistance <- fixed(40); label("Drug sensitivity before resistance tau50_b (year)") # S2 Table B, Situation 1 BCD4 = 350, U(30, 50) midpoint
    ratio_et50_post_pre_resistance <- fixed(2.5); label("Ratio tau50_a / tau50_b of drug sensitivity after vs before resistance r (unitless)") # S2 Table B, Situation 1, U(2, 3) midpoint; Methods, tau50_a = r tau50_b
    eff_b <- fixed(0.9); label("Drug efficacy of combination therapy before resistance eta_b (fraction)") # S2 Table A, eta_b U[0.8,1] midpoint
    eff_a <- fixed(0.7); label("Drug efficacy of combination therapy after resistance eta_a (fraction)") # S2 Table B, Situation 1, U(0.6, 0.8) midpoint
    frate_b <- fixed(0.9375); label("Multiplier on k and lambda on HAART before resistance l1 (unitless)") # S2 Table B, Situation 1, l1 U(0.935, 0.940) midpoint
    frate_a <- fixed(0.9375); label("Multiplier on k and lambda on HAART after resistance l2 (unitless)") # S2 Table B, Situation 1, l2 U(0.935, 0.940) midpoint
    fscale_b <- fixed(0.25); label("Multiplier on the infection-rate Weibull scale on HAART before resistance k1 (unitless)") # S2 Table B, Situation 1, k1 U(0.2, 0.3) midpoint
    fscale_a <- fixed(0.25); label("Multiplier on the infection-rate Weibull scale on HAART after resistance k2 (unitless)") # S2 Table B, Situation 1 BCD4 = 350, k2 U(0.2, 0.3) midpoint

    # ---- Initial conditions -------------------------------------------------
    init_target <- fixed(1200); label("Uninfected CD4+ T cells at infection T(0) (cells/uL)") # S1 Fig A, first CD4+ marker at 1,200 (read from the figure)
    init_virus <- fixed(1); label("Free virus at infection V(0) (copies/uL)") # not printed in the source; chosen by the maintainers (see the article)
  })

  model({
    # ---- 1. HAART life-span extension tau(t) (Eq. 5), in years -------------
    # Years on HAART; 0 before initiation. tau(t) is continuous at the
    # resistance time Tr = Tt + rt through the constant tau_Tr (Eq. after
    # Eq. 5). The source prints tau50_b in the second branch of Eq. (5);
    # tau_Tr is continuous only with tau50_a = r * tau50_b there, which is
    # what is used.
    yrs_haart <- haart_on * max(t - t_haart, 0) / 365
    tau50_a <- ratio_et50_post_pre_resistance * et50_lifespan_extension_pre_resistance
    tau_tr <- emax_lifespan_extension * (eff_b * t_resist / (et50_lifespan_extension_pre_resistance + eff_b * t_resist) -
      eff_a * t_resist / (tau50_a + eff_a * t_resist))
    resistant <- 0
    if (yrs_haart >= t_resist) {
      resistant <- 1
    }
    tau_ext <- (1 - resistant) * emax_lifespan_extension * eff_b * yrs_haart / (et50_lifespan_extension_pre_resistance + eff_b * yrs_haart) +
      resistant * (emax_lifespan_extension * eff_a * yrs_haart / (tau50_a + eff_a * yrs_haart) + tau_tr)

    # ---- 2. Phase-specific multipliers (Eqs. 2-4; S2 Table A) ---------------
    on_haart <- 0
    if (haart_on > 0 && t >= t_haart) {
      on_haart <- 1
    }
    # Rate multiplier: 1 untreated, l1 before and l2 after resistance.
    frate <- 1 - on_haart + on_haart * ((1 - resistant) * frate_b + resistant * frate_a)
    # Infection-rate Weibull scale: beta_k, k1 * beta_k, k2 * beta_k.
    fscale <- 1 - on_haart + on_haart * ((1 - resistant) * fscale_b + resistant * fscale_a)

    # ---- 3. Time-varying infection and production rates --------------------
    # W(t, L, beta, alpha) = 1 - exp(-((L - t) / beta)^alpha) with location
    # L = Tm + tau(t). S1 File Figure A is reproduced only with the rates
    # DIVIDED by W, k(t) = k / W and lambda(t) = lambda / W: printed as
    # k * W, the reproduction ratio stays below 0.6 and no infection
    # establishes. The remaining time L - t is floored at 1 day: the rates
    # diverge as t reaches L, which is the death of the individual, and the
    # solution past that point has no meaning.
    life_left <- 365 * (tm_life + tau_ext) - t
    rem <- max(life_left, 1)
    w_infect <- 1 - exp(-(rem / (fscale * wscale_infect))^wshape_infect)
    w_prod <- 1 - exp(-(rem / wscale_prod)^wshape_prod)
    k_t <- frate * kinfect_tcell / w_infect
    p_t <- frate * prod_virus_tcell / w_prod

    # ---- 4. Within-host model (Eq. 1) ---------------------------------------
    target(0) <- init_target
    infected(0) <- 0
    virus(0) <- init_virus

    d/dt(target) <- kprod_tcell_uninfected - kdeath_tcell_uninfected * target - k_t * virus * target
    d/dt(infected) <- k_t * virus * target - kdeath_infected_tcell * infected
    d/dt(virus) <- p_t * infected - kel_virus * virus

    # ---- 5. Outputs ---------------------------------------------------------
    cd4_count <- target
    viral_load <- virus
  })
}
