Best_2021_zika_targetcell <- function() {
  description <- paste(
    "Preclinical (rhesus macaque). QSP within-host viral dynamics:",
    "target-cell-limited model with an eclipse phase for Zika virus (ZIKV)",
    "plasma viremia, fitted by Best et al. (2021) by non-linear mixed effects",
    "(Monolix) to plasma viral-load time courses from 28 rhesus macaques",
    "challenged subcutaneously with 10^3, 10^4, 10^5 or 10^6 PFU of Brazilian",
    "or Puerto Rican ZIKV (Aid et al. 2017 dataset). Four ODE states:",
    "uninfected target cells 'target' (T, cells/mL), eclipse-phase",
    "(non-productive) infected cells 'eclipse' (I1, cells/mL), productively",
    "infected cells 'infected' (I2, cells/mL) and free virus 'virus' (V, RNA",
    "copies/mL). Target cells are infected by free virus under mass action at",
    "rate beta, become eclipse cells that mature to productive cells at rate",
    "k, productive cells die at rate delta and produce virus at rate p, and",
    "virus is cleared at rate c. The model is reparametrised in terms of the",
    "basic reproductive ratio R0 = beta * p * T0 / (delta * c), so beta is",
    "derived in model() as beta = R0 * delta * c / (p * T0). R0, delta, p and",
    "the initial viral load V0 are estimated with log-normal between-animal",
    "variability (no correlations); k, c and T0 are fixed. The only retained",
    "covariate is a linear relationship between the log10 challenge inoculum",
    "dose INOC_LOG10PFU and log10(V0): log10(V0) = log10v0 + b_inoc_v0 *",
    "INOC_LOG10PFU. There is no residual-error model: as in the paper, the",
    "predictive intervals come from the between-animal parameter distributions",
    "only, so the model simulates viral-load trajectories but does not define",
    "a likelihood. The output is log10_viral_load = log10(V) (log10 RNA",
    "copies/mL). The eclipse-phase state is declared paper-specific.",
    sep = " "
  )

  reference <- paste(
    "Best K, Barouch DH, Guedj J, Ribeiro RM, Perelson AS. (2021).",
    "Zika virus dynamics: Effects of inoculum dose, the innate immune",
    "response and viral interference.",
    "PLoS Comput Biol 17(1):e1008564.",
    "doi:10.1371/journal.pcbi.1008564.",
    "Structural model: Eq 1 and Table 1 (target cell limited model).",
    "Underlying viral-load data: Aid M et al. Cell 2017;169(4):610-620.",
    sep = " "
  )
  vignette <- "Best_2021_zika_viral_dynamics"

  paper_specific_compartments <- c("eclipse")
  paper_specific_parameters <- c("log10v0", "b_inoc_v0")
  paper_specific_etas <- c("etalog10v0")

  units <- list(
    time = "day",
    dosing = "no dosing (within-host viral dynamics from subcutaneous ZIKV challenge; inoculum enters as the INOC_LOG10PFU covariate, not as a dose event)",
    concentration = "virus in RNA copies/mL; target/eclipse/infected cells in cells/mL"
  )

  covariateData <- list(
    INOC_LOG10PFU = list(
      description = paste(
        "Subcutaneous ZIKV challenge inoculum dose on the log10 PFU scale.",
        "The 28 macaques were challenged with 10^3, 10^4, 10^5 or 10^6 PFU,",
        "so the covariate takes the values 3, 4, 5 and 6. It drives the",
        "individual initial plasma viral load through",
        "log10(V0) = log10v0 + b_inoc_v0 * INOC_LOG10PFU (Best 2021 Methods,",
        "'Model selection'; Table 1 median log10 V0 by dose)."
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
      "10^4, 10^5 or 10^6 PFU of Brazilian (Brazil-ZIKV2015) or Puerto Rican",
      "(PRVABC59) ZIKV; plasma viral load followed by RT-PCR (limit of",
      "detection 100 RNA copies/mL), analysed on the log10 scale with",
      "below-limit data treated as censored."
    ),
    dose_range = "Viral challenge 10^3-10^6 PFU subcutaneously (no drug).",
    regions = "Not reported.",
    notes = paste(
      "Viral-load data are from Aid et al. (Cell 2017). Fitted in Monolix",
      "2016 (SAEM) on the log10 scale, all 28 animals simultaneously. No",
      "between-strain differences and no covariate relationships other than",
      "inoculum dose on log10 V0 were supported (Best 2021 S2-S4 Tables)."
    )
  )

  ini({
    # Estimated structural parameters (log-normal between-animal variability;
    # Best 2021 Table 1, target cell limited model (Eq 1) column). The
    # 'Variability estimate' column of Table 1 is the standard deviation of
    # the random effect (omega), confirmed by the text: the log10 V0 SD is
    # '0.33' in prose and 0.329 in the table. ini() takes the variance, so
    # each eta line below is omega^2.
    lreproduction_basic <- log(2.59)
    label("Basic reproductive ratio R0 (unitless)") # Table 1: R0 = 2.59 (16%)
    lkdeath_infected <- log(8.83)
    label("Productively-infected cell death rate delta (1/day)") # Table 1: delta = 8.83 /day (57%)
    lprod_virus <- log(1724)
    label("Virus production rate per productively-infected cell p (copies/cell/day)") # Table 1: p = 1724 /day (65%)

    # Fixed structural parameters (Best 2021 Table 1 footnote: k = 8 /day,
    # c = 10 /day, T(0) = 1e5 cells/mL, each with no variability).
    lktr_eclipse <- fixed(log(8))
    label("Eclipse-to-productive transition rate k (1/day)") # Table 1 footnote: k = 8 /day (fixed)
    lkel_virus <- fixed(log(10))
    label("Free-virus clearance rate c (1/day)") # Table 1 footnote: c = 10 /day (fixed)
    ltarget0 <- fixed(log(1e5))
    label("Initial target-cell density T0 (cells/mL)") # Table 1 footnote: T(0) = 1e5 cells/mL (fixed)

    # Initial plasma viral load, estimated on the log10 scale with a normal
    # population distribution (so V0 is log-normal). log10v0 is the intercept
    # at INOC_LOG10PFU = 0; the dose covariate b_inoc_v0 is added in model().
    log10v0 <- -1.51
    label("Intercept of log10 initial viral load log10(V0) at zero inoculum (log10 copies/mL)") # Table 1: log10 V0 = -1.51 (23%)
    b_inoc_v0 <- 1.00
    label("Slope of log10(V0) on log10 inoculum dose INOC_LOG10PFU (unitless)") # S2 Table: inoculum dose on log10 V(0) coefficient = 1.00

    # Between-animal variability (omega^2 = reported SD^2; diagonal, the paper
    # fitted no parameter correlations).
    etalreproduction_basic ~ 0.000524 # Table 1: R0 variability 0.0229 -> 0.0229^2
    etalkdeath_infected ~ 0.044521 # Table 1: delta variability 0.211 -> 0.211^2
    etalprod_virus ~ 0.355216 # Table 1: p variability 0.596 -> 0.596^2
    etalog10v0 ~ 0.108241 # Table 1: log10 V0 variability 0.329 -> 0.329^2
  })

  model({
    # Back-transform typical values.
    R0 <- exp(lreproduction_basic + etalreproduction_basic)
    kdeath_infected <- exp(lkdeath_infected + etalkdeath_infected)
    prod_virus <- exp(lprod_virus + etalprod_virus)
    ktr_eclipse <- exp(lktr_eclipse)
    kel_virus <- exp(lkel_virus)
    T0 <- exp(ltarget0)

    # Initial viral load from the inoculum-dose covariate (Best 2021 Methods:
    # for the log10-scale parameter, log10(V0) = intercept + slope * D with
    # D = INOC_LOG10PFU). V0 is then 10^log10(V0).
    V0 <- 10^(log10v0 + b_inoc_v0 * INOC_LOG10PFU + etalog10v0)

    # Infection rate constant from the R0 reparametrisation
    # (Best 2021 Methods: R0 = beta * p * T0 / (delta * c)).
    beta <- R0 * kdeath_infected * kel_virus / (prod_virus * T0)

    # Target-cell-limited model with eclipse phase (Best 2021 Eq 1).
    d/dt(target) <- -beta * virus * target
    d/dt(eclipse) <- beta * virus * target - ktr_eclipse * eclipse
    d/dt(infected) <- ktr_eclipse * eclipse - kdeath_infected * infected
    d/dt(virus) <- prod_virus * infected - kel_virus * virus

    # Initial conditions (Best 2021 Eq 1): all target cells uninfected, no
    # infected cells, viral inoculum V0 seeds the infection.
    target(0) <- T0
    eclipse(0) <- 0
    infected(0) <- 0
    virus(0) <- V0

    # Observation: log10 plasma viral load (log10 RNA copies/mL). The 1e-8
    # floor keeps the log finite when virus decays toward 0. No residual
    # error is defined (see description).
    log10_viral_load <- log10(virus + 1e-8)
  })
}
