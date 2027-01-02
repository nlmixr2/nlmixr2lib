Best_2021_zika_innate_dosetau <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP within-host viral dynamics:",
    "innate-immune Zika virus (ZIKV) model (target-cell-limited with eclipse",
    "phase plus an IFN-like factor that reduces viral production, Best 2021",
    "Eq 2) in the variant that adds a second retained covariate -- a",
    "dependence of the immune-response delay tau on the challenge inoculum",
    "dose. Fitted by Best et al. (2021) by non-linear mixed effects (Monolix)",
    "to plasma viral loads from 28 rhesus macaques challenged subcutaneously",
    "with 10^3-10^6 PFU of ZIKV. Five ODE states: uninfected target cells",
    "'target' (T), eclipse-phase infected cells 'eclipse' (I1), productively",
    "infected cells 'infected' (I2), free virus 'virus' (V, RNA copies/mL)",
    "and the innate immune factor 'immune' (X). The immune factor is produced",
    "in proportion to productively infected cells after a delay tau (rxode2",
    "delay()) and decays at rate alpha, reducing viral production to",
    "p_hat = p / (1 + gamma * X). Two inoculum-dose covariates are retained:",
    "an additive effect on log10(V0) and a multiplicative (log-linear) effect",
    "on tau, tau = tau_pop * exp(b_inoc_tau * INOC_LOG10PFU), capturing the",
    "paper's finding that higher inoculum gives a longer apparent immune",
    "delay (Best 2021 Methods; S6 Table). R0, delta, p, gamma, tau and V0",
    "are estimated with log-normal between-animal variability (no",
    "correlations); k, c, T0, s and alpha are fixed. No residual-error model:",
    "predictive intervals come from the between-animal distributions only.",
    "Output: log10_viral_load = log10(V). The delay term requires a dense",
    "solver -- simulate with method = 'dop853' and maxsteps = 1e7. The",
    "eclipse-phase and generic innate-immune-factor states are declared",
    "paper-specific. Best 2021 interprets the positive dose-tau relationship",
    "as an artefact of unmodelled viral interference, which motivates the",
    "companion model Best_2021_zika_interference.",
    sep = " "
  )

  reference <- paste(
    "Best K, Barouch DH, Guedj J, Ribeiro RM, Perelson AS. (2021).",
    "Zika virus dynamics: Effects of inoculum dose, the innate immune",
    "response and viral interference.",
    "PLoS Comput Biol 17(1):e1008564.",
    "doi:10.1371/journal.pcbi.1008564.",
    "Structural model: Eq 2 with dose-dependent tau; parameter values S6",
    "Table. Underlying viral-load data: Aid M et al. Cell",
    "2017;169(4):610-620.",
    sep = " "
  )
  vignette <- "Best_2021_zika_viral_dynamics"

  paper_specific_compartments <- c("eclipse", "immune")
  paper_specific_parameters <- c("log10v0", "b_inoc_v0", "b_inoc_tau", "ls_immune")
  paper_specific_etas <- c("etalog10v0", "etalslope_inhibition_immune", "etaltdelay_immune")

  units <- list(
    time = "day",
    dosing = "no dosing (within-host viral dynamics from subcutaneous ZIKV challenge; inoculum enters as the INOC_LOG10PFU covariate, not as a dose event)",
    concentration = "virus in RNA copies/mL; target/eclipse/infected cells in cells/mL; immune factor in arbitrary units"
  )

  covariateData <- list(
    INOC_LOG10PFU = list(
      description = paste(
        "Subcutaneous ZIKV challenge inoculum dose on the log10 PFU scale",
        "(values 3, 4, 5, 6 for 10^3-10^6 PFU). In this variant it drives both",
        "the initial viral load, log10(V0) = log10v0 + b_inoc_v0 *",
        "INOC_LOG10PFU, and the immune delay, tau = tau_pop * exp(b_inoc_tau *",
        "INOC_LOG10PFU) (Best 2021 S6 Table median tau and log10 V0 by dose)."
      ),
      units = "log10 PFU",
      type = "continuous",
      source_name = "D"
    )
  )

  compartmentData <- list(
    target = list(
      analyte = "uninfected ZIKV target cells",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    eclipse = list(
      analyte = "eclipse-phase (non-productively) infected cells",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    infected = list(
      analyte = "productively infected cells",
      units = "cells/mL",
      specimen = "blood cell",
      verified = TRUE
    ),
    virus = list(
      analyte = "free ZIKV (plasma viral load)",
      units = "RNA copies/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    immune = list(
      analyte = "generic innate immune response factor (effective cytokine level reducing viral production)",
      units = "arbitrary units",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rhesus macaque (Macaca mulatta)",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "Not reported (adult rhesus macaques).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    disease_state = paste(
      "Experimental acute ZIKV infection. Subcutaneous challenge with 10^3,",
      "10^4, 10^5 or 10^6 PFU of Brazilian or Puerto Rican ZIKV; plasma viral",
      "load followed by RT-PCR (limit of detection 100 RNA copies/mL),",
      "analysed on the log10 scale with below-limit data treated as censored."
    ),
    dose_range = "Viral challenge 10^3-10^6 PFU subcutaneously (no drug).",
    regions = "Not reported.",
    notes = paste(
      "Viral-load data are from Aid et al. (Cell 2017). Fitted in Monolix",
      "2016 (SAEM). Adding the inoculum-dose dependence of tau improved the",
      "fit (log likelihood -146.2 vs -148.5) with a positive coefficient",
      "b_inoc_tau = 0.178, meaning higher inoculum gives a longer apparent",
      "immune delay. Best 2021 reads this as a sign of unmodelled viral",
      "interference (Best 2021 S6 Table)."
    )
  )

  ini({
    # Estimated structural parameters (log-normal between-animal variability;
    # Best 2021 S6 Table, innate immune model with dose-V0 and dose-tau
    # covariates). The 'Variability estimate' column is the random-effect SD
    # (omega); ini() takes the variance, so each eta line is omega^2.
    lreproduction_basic <- log(3.77)
    label("Basic reproductive ratio R0 (unitless)") # S6 Table: R0 = 3.77 (14%)
    lkdeath_infected <- log(2.77)
    label("Productively-infected cell death rate delta (1/day)") # S6 Table: delta = 2.77 /day (19%)
    lprod_virus <- log(530)
    label("Virus production rate per productively-infected cell p (copies/cell/day)") # S6 Table: p = 530 /day (22%)
    lslope_inhibition_immune <- log(0.043)
    label("Innate immune strength on viral production gamma (unitless)") # S6 Table: gamma = 0.043 (59%)
    ltdelay_immune <- log(2.02)
    label("Population delay to innate immune response tau at zero inoculum (day)") # S6 Table: tau = 2.02 day (20%)

    # Fixed parameters (Best 2021 S6 Table footnote: k = 8, c = 10, s = 1,
    # alpha = 2 /day, T(0) = 1e5 cells/mL, each with no variability).
    lktr_eclipse <- fixed(log(8))
    label("Eclipse-to-productive transition rate k (1/day)") # footnote: k = 8 /day (fixed)
    lkel_virus <- fixed(log(10))
    label("Free-virus clearance rate c (1/day)") # footnote: c = 10 /day (fixed)
    ltarget0 <- fixed(log(1e5))
    label("Initial target-cell density T0 (cells/mL)") # footnote: T(0) = 1e5 cells/mL (fixed)
    ls_immune <- fixed(log(1))
    label("Innate immune production coefficient s (1/day)") # footnote: s = 1 /day (fixed)
    lkdeg_immune <- fixed(log(2))
    label("Innate immune decay rate alpha (1/day)") # footnote: alpha = 2 /day (fixed)

    # Initial plasma viral load on the log10 scale; intercept at INOC = 0.
    log10v0 <- -0.98
    label("Intercept of log10 initial viral load log10(V0) at zero inoculum (log10 copies/mL)") # S6 Table: log10 V0 = -0.98 (33%)
    b_inoc_v0 <- 0.96
    label("Slope of log10(V0) on log10 inoculum dose INOC_LOG10PFU (unitless)") # S6 Table: log10 V0 covariate coefficient = 0.96
    b_inoc_tau <- 0.178
    label("Log-linear coefficient of tau on log10 inoculum dose INOC_LOG10PFU (unitless)") # S6 Table: tau covariate coefficient = 0.178

    # Between-animal variability (omega^2 = reported SD^2; diagonal).
    etalreproduction_basic ~ 0.00117649 # S6 Table: R0 variability 0.0343 -> 0.0343^2
    etalkdeath_infected ~ 0.010816 # S6 Table: delta variability 0.104 -> 0.104^2
    etalprod_virus ~ 0.288369 # S6 Table: p variability 0.537 -> 0.537^2
    etalslope_inhibition_immune ~ 0.769129 # S6 Table: gamma variability 0.877 -> 0.877^2
    etaltdelay_immune ~ 0.083521 # S6 Table: tau variability 0.289 -> 0.289^2
    etalog10v0 ~ 0.106929 # S6 Table: log10 V0 variability 0.327 -> 0.327^2
  })

  model({
    # Back-transform typical values.
    R0 <- exp(lreproduction_basic + etalreproduction_basic)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    slope_inhibition_immune <- exp(lslope_inhibition_immune + etalslope_inhibition_immune)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    T0 <- exp(ltarget0)
    s_immune <- exp(ls_immune)
    kdeg_immune <- exp(lkdeg_immune)

    # Immune delay with the log-linear inoculum-dose covariate
    # (Best 2021: tau = tau_pop * exp(b_inoc_tau * D)).
    tdelay_immune <- exp(ltdelay_immune + b_inoc_tau * INOC_LOG10PFU + etaltdelay_immune)

    # Initial viral load with the additive inoculum-dose covariate on log10.
    V0 <- 10^(log10v0 + b_inoc_v0 * INOC_LOG10PFU + etalog10v0)

    # Infection rate constant from R0 = beta * p * T0 / (delta * c).
    beta <- R0 * kdeath_infected * kel_virus / (prod_virus * T0)

    # Immune-reduced viral production rate (p_hat = p/(1+gamma*X)).
    p_hat <- prod_virus / (1 + slope_inhibition_immune * immune)

    # Innate immune model with delayed immune production (Best 2021 Eq 2).
    d/dt(target) <- -beta * virus * target
    d/dt(eclipse) <- beta * virus * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- p_hat * infected - kel_virus * virus
    d/dt(immune) <- s_immune * delay(infected, tdelay_immune) - kdeg_immune * immune

    # Initial conditions (Best 2021 Eq 2).
    target(0) <- T0
    eclipse(0) <- 0
    infected(0) <- 0
    virus(0) <- V0
    immune(0) <- 0

    # Observation: log10 plasma viral load; 1e-8 floor keeps the log finite.
    # No residual error (see description).
    log10_viral_load <- log10(virus + 1e-8)
  })
}
