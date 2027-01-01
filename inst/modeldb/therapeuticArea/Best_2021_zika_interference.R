Best_2021_zika_interference <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP within-host viral dynamics:",
    "innate-immune Zika virus (ZIKV) model with viral interference of the",
    "host immune response, the preferred model of Best et al. (2021). It",
    "extends the innate immune model (target-cell-limited with eclipse phase",
    "plus an IFN-like factor that reduces viral production, Eq 2) by letting",
    "the virus subvert the immune effect through a Hill function of viral",
    "load: p_hat = p / (1 + gamma * X * (1 - g(V))) with",
    "g(V) = V^n / (K^n + V^n) (Best 2021 Eq 3). g(V) rises from 0 (no",
    "interference) toward 1 (full suppression of the immune effect on",
    "production) as viral load exceeds K. Fitted by non-linear mixed effects",
    "(Monolix) to plasma viral loads from 28 rhesus macaques challenged",
    "subcutaneously with 10^3-10^6 PFU of ZIKV. Five ODE states: uninfected",
    "target cells 'target' (T), eclipse-phase infected cells 'eclipse' (I1),",
    "productively infected cells 'infected' (I2), free virus 'virus' (V, RNA",
    "copies/mL) and the innate immune factor 'immune' (X), produced in",
    "proportion to productively infected cells after a delay tau (rxode2",
    "delay()) and decaying at rate alpha. R0, delta, p, gamma, tau and the",
    "initial viral load V0 are estimated with log-normal between-animal",
    "variability (no correlations); k, c, T0, s, alpha and the interference",
    "parameters K and n are fixed. The only retained covariate is a linear",
    "relationship between log10 challenge inoculum dose INOC_LOG10PFU and",
    "log10(V0). No residual-error model: predictive intervals come from the",
    "between-animal distributions only. Output: log10_viral_load = log10(V).",
    "The delay term requires a dense solver -- simulate with",
    "method = 'dop853' and maxsteps = 1e7. The eclipse-phase and generic",
    "innate-immune-factor states are declared paper-specific.",
    sep = " "
  )

  reference <- paste(
    "Best K, Barouch DH, Guedj J, Ribeiro RM, Perelson AS. (2021).",
    "Zika virus dynamics: Effects of inoculum dose, the innate immune",
    "response and viral interference.",
    "PLoS Comput Biol 17(1):e1008564.",
    "doi:10.1371/journal.pcbi.1008564.",
    "Structural model: Eqs 2 and 3 and Table 1 (viral interference model).",
    "Underlying viral-load data: Aid M et al. Cell 2017;169(4):610-620.",
    sep = " "
  )
  vignette <- "Best_2021_zika_viral_dynamics"

  paper_specific_compartments <- c("eclipse", "immune")
  paper_specific_parameters <- c("log10v0", "b_inoc_v0", "ls_immune", "lk_interference")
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
        "(values 3, 4, 5, 6 for 10^3-10^6 PFU). Drives the individual initial",
        "plasma viral load through log10(V0) = log10v0 + b_inoc_v0 *",
        "INOC_LOG10PFU (Best 2021 Methods; Table 1 median log10 V0 by dose).",
        "No other covariate relationship was retained in this model",
        "(Best 2021 S7 Table)."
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
      "2016 (SAEM). This viral interference model is the paper's preferred",
      "model (log likelihood -145.0): adding the Hill-function viral",
      "interference removes the biologically implausible positive dose-tau",
      "relationship of the simpler innate model. K and n were not",
      "identifiable and were fixed to K = 1e3 copies/mL and n = 0.25",
      "(Best 2021 Table 1 / S7 Table)."
    )
  )

  ini({
    # Estimated structural parameters (log-normal between-animal variability;
    # Best 2021 Table 1, viral interference model (Eqs 2 & 3) column). The
    # 'Variability estimate' column is the random-effect SD (omega); ini()
    # takes the variance, so each eta line is omega^2.
    lreproduction_basic <- log(4.16)
    label("Basic reproductive ratio R0 (unitless)") # Table 1: R0 = 4.16 (9%)
    lkdeath_infected <- log(2.25)
    label("Productively-infected cell death rate delta (1/day)") # Table 1: delta = 2.25 /day (10%)
    lprod_virus <- log(450)
    label("Virus production rate per productively-infected cell p (copies/cell/day)") # Table 1: p = 450 /day (16%)
    lslope_inhibition_immune <- log(0.010)
    label("Innate immune strength on viral production gamma (unitless)") # Table 1: gamma = 0.010 (59%)
    ltdelay_immune <- log(2.68)
    label("Delay to innate immune response tau (day)") # Table 1: tau = 2.68 day (3%)

    # Fixed parameters (Best 2021 Table 1 footnote: k = 8, c = 10, s = 1,
    # alpha = 2 /day, K = 1e3, n = 0.25, T(0) = 1e5 cells/mL, no variability).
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
    lk_interference <- fixed(log(1e3))
    label("Half-maximal viral load for viral interference K (copies/mL)") # footnote: K = 1e3 (fixed)
    hill <- fixed(0.25)
    label("Hill coefficient of the viral-interference function n (unitless)") # footnote: n = 0.25 (fixed)

    # Initial plasma viral load on the log10 scale; intercept at INOC = 0.
    log10v0 <- -0.96
    label("Intercept of log10 initial viral load log10(V0) at zero inoculum (log10 copies/mL)") # Table 1: log10 V0 = -0.96 (34%)
    b_inoc_v0 <- 0.97
    label("Slope of log10(V0) on log10 inoculum dose INOC_LOG10PFU (unitless)") # Derived from Table 1 italic median log10 V0 by dose (1.95,2.92,3.89,4.86 at D=3-6): slope 0.97

    # Between-animal variability (omega^2 = reported SD^2; diagonal).
    etalreproduction_basic ~ 0.001089 # Table 1: R0 variability 0.033 -> 0.033^2
    etalkdeath_infected ~ 0.004096 # Table 1: delta variability 0.064 -> 0.064^2
    etalprod_virus ~ 0.264196 # Table 1: p variability 0.514 -> 0.514^2
    etalslope_inhibition_immune ~ 4.4944 # Table 1: gamma variability 2.12 -> 2.12^2
    etaltdelay_immune ~ 0.011449 # Table 1: tau variability 0.107 -> 0.107^2
    etalog10v0 ~ 0.128881 # Table 1: log10 V0 variability 0.359 -> 0.359^2
  })

  model({
    # Back-transform typical values.
    R0 <- exp(lreproduction_basic + etalreproduction_basic)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    slope_inhibition_immune <- exp(lslope_inhibition_immune + etalslope_inhibition_immune)
    tdelay_immune <- exp(ltdelay_immune + etaltdelay_immune)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    T0 <- exp(ltarget0)
    s_immune <- exp(ls_immune)
    kdeg_immune <- exp(lkdeg_immune)
    k_interference <- exp(lk_interference)

    # Initial viral load with the additive inoculum-dose covariate on log10.
    V0 <- 10^(log10v0 + b_inoc_v0 * INOC_LOG10PFU + etalog10v0)

    # Infection rate constant from R0 = beta * p * T0 / (delta * c).
    beta <- R0 * kdeath_infected * kel_virus / (prod_virus * T0)

    # Viral interference Hill function (Best 2021 Eq 3). max(virus, 0) guards
    # the fractional power against solver round-off making virus slightly
    # negative near 0; g(V) -> 0 there, which is correct (no interference at
    # low viral load).
    virus_pos <- max(virus, 0)
    g_interference <- virus_pos^hill / (k_interference^hill + virus_pos^hill)

    # Immune-reduced viral production rate with viral interference
    # (Best 2021 Eq 3: p_hat = p / (1 + gamma * X * (1 - g(V)))).
    p_hat <- prod_virus / (1 + slope_inhibition_immune * immune * (1 - g_interference))

    # Innate immune model with viral interference (Best 2021 Eqs 2 & 3).
    d/dt(target) <- -beta * virus * target
    d/dt(eclipse) <- beta * virus * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- p_hat * infected - kel_virus * virus
    d/dt(immune) <- s_immune * delay(infected, tdelay_immune) - kdeg_immune * immune

    # Initial conditions (Best 2021 Eqs 2 & 3).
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
