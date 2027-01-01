Best_2021_zika_innate <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP within-host viral dynamics:",
    "target-cell-limited model with an eclipse phase plus an innate immune",
    "response that reduces viral production, for Zika virus (ZIKV) plasma",
    "viremia, fitted by Best et al. (2021) by non-linear mixed effects",
    "(Monolix) to plasma viral loads from 28 rhesus macaques challenged",
    "subcutaneously with 10^3-10^6 PFU of ZIKV (Aid et al. 2017 dataset).",
    "Five ODE states: uninfected target cells 'target' (T, cells/mL),",
    "eclipse-phase infected cells 'eclipse' (I1, cells/mL), productively",
    "infected cells 'infected' (I2, cells/mL), free virus 'virus' (V, RNA",
    "copies/mL) and a generic innate immune response factor 'immune' (X,",
    "arbitrary units of daily production). The innate factor is produced in",
    "proportion to productively infected cells after a delay tau (rxode2",
    "delay()) and decays at rate alpha; it reduces the viral production rate",
    "to p_hat = p / (1 + gamma * X) (Best 2021 Eq 2). R0, delta, p, the",
    "immune strength gamma, the immune delay tau and the initial viral load",
    "V0 are estimated with log-normal between-animal variability (no",
    "correlations); k, c, T0, the immune production coefficient s and the",
    "immune decay alpha are fixed. The only retained covariate is a linear",
    "relationship between log10 challenge inoculum dose INOC_LOG10PFU and",
    "log10(V0). There is no residual-error model: as in the paper, the",
    "predictive intervals come from the between-animal parameter",
    "distributions only. Output: log10_viral_load = log10(V). The delay term",
    "requires a dense solver -- simulate with method = 'dop853' and",
    "maxsteps = 1e7. The eclipse-phase and generic innate-immune-factor",
    "states are declared paper-specific.",
    sep = " "
  )

  reference <- paste(
    "Best K, Barouch DH, Guedj J, Ribeiro RM, Perelson AS. (2021).",
    "Zika virus dynamics: Effects of inoculum dose, the innate immune",
    "response and viral interference.",
    "PLoS Comput Biol 17(1):e1008564.",
    "doi:10.1371/journal.pcbi.1008564.",
    "Structural model: Eq 2 and Table 1 (innate immune model) / S4 Table.",
    "Underlying viral-load data: Aid M et al. Cell 2017;169(4):610-620.",
    sep = " "
  )
  vignette <- "Best_2021_zika_viral_dynamics"

  paper_specific_compartments <- c("eclipse", "immune")
  paper_specific_parameters <- c("log10v0", "b_inoc_v0", "ls_immune")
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
        "INOC_LOG10PFU (Best 2021 Methods; Table 1 median log10 V0 by dose)."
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
      "2016 (SAEM). This innate immune model reduces viral production via an",
      "IFN-like factor; it fit significantly better than the target cell",
      "limited model (log likelihood -148.5 vs -169.2). Only inoculum dose",
      "on log10 V0 was retained as a covariate in this variant (Best 2021",
      "Table 1 / S4 Table)."
    )
  )

  ini({
    # Estimated structural parameters (log-normal between-animal variability;
    # Best 2021 Table 1, innate immune model (Eq 2) column). The 'Variability
    # estimate' column is the random-effect SD (omega); ini() takes the
    # variance, so each eta line is omega^2.
    lreproduction_basic <- log(3.44)
    label("Basic reproductive ratio R0 (unitless)") # Table 1: R0 = 3.44 (12%)
    lkdeath_infected <- log(3.31)
    label("Productively-infected cell death rate delta (1/day)") # Table 1: delta = 3.31 /day (21%)
    lprod_virus <- log(637)
    label("Virus production rate per productively-infected cell p (copies/cell/day)") # Table 1: p = 637 /day (24%)
    lslope_inhibition_immune <- log(3.36)
    label("Innate immune strength on viral production gamma (unitless)") # Table 1: gamma = 3.36 (49%)
    ltdelay_immune <- log(5.37)
    label("Delay to innate immune response tau (day)") # Table 1: tau = 5.37 day (5%)

    # Fixed parameters (Best 2021 Table 1 footnote: k = 8, c = 10, s = 1,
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

    # Initial plasma viral load, estimated on the log10 scale (so V0 is
    # log-normal); log10v0 is the intercept at INOC_LOG10PFU = 0.
    log10v0 <- -1.00
    label("Intercept of log10 initial viral load log10(V0) at zero inoculum (log10 copies/mL)") # Table 1: log10 V0 = -1.00 (8%)
    b_inoc_v0 <- 0.967
    label("Slope of log10(V0) on log10 inoculum dose INOC_LOG10PFU (unitless)") # Derived from Table 1 italic median log10 V0 by dose (1.91,2.87,3.84,4.81 at D=3-6): slope 0.967

    # Between-animal variability (omega^2 = reported SD^2; diagonal).
    etalreproduction_basic ~ 0.00080656 # Table 1: R0 variability 0.0284 -> 0.0284^2
    etalkdeath_infected ~ 0.013456 # Table 1: delta variability 0.116 -> 0.116^2
    etalprod_virus ~ 0.287296 # Table 1: p variability 0.536 -> 0.536^2
    etalslope_inhibition_immune ~ 0.737881 # Table 1: gamma variability 0.859 -> 0.859^2
    etaltdelay_immune ~ 0.057121 # Table 1: tau variability 0.239 -> 0.239^2
    etalog10v0 ~ 0.116281 # Table 1: log10 V0 variability 0.341 -> 0.341^2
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

    # Initial viral load from the inoculum-dose covariate (additive on the
    # log10 scale), then V0 = 10^log10(V0).
    V0 <- 10^(log10v0 + b_inoc_v0 * INOC_LOG10PFU + etalog10v0)

    # Infection rate constant from the R0 reparametrisation
    # (Best 2021 Methods: R0 = beta * p * T0 / (delta * c)).
    beta <- R0 * kdeath_infected * kel_virus / (prod_virus * T0)

    # Immune-reduced viral production rate (Best 2021 Eq 2: p_hat = p/(1+gamma*X)).
    p_hat <- prod_virus / (1 + slope_inhibition_immune * immune)

    # Innate immune model (Best 2021 Eq 2). The immune factor is produced in
    # proportion to the delayed productively-infected cell count (rxode2
    # delay(); for t < tau the delayed value is the initial 0) and decays at
    # rate alpha.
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

    # Observation: log10 plasma viral load (log10 RNA copies/mL); 1e-8 floor
    # keeps the log finite. No residual error is defined (see description).
    log10_viral_load <- log10(virus + 1e-8)
  })
}
