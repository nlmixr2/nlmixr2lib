Hadjichrysanthou_2016_influenza_tv_roche5 <- function() {
  description <- paste(
    "Viral dynamics (target-cell-limited TV model) of untreated experimental",
    "human influenza A/Texas/36/91 H1N1 infection: individual fit to Roche",
    "oseltamivir-trial placebo volunteer 5 of Hadjichrysanthou et al. (2016).",
    "Two ODE states: susceptible respiratory epithelial target cells 'target'",
    "(T, cells) are infected by free virus at mass-action rate beta and free",
    "virus 'virus' (V, TCID50/mL, nasal lavage) grows at l*T*V and is cleared",
    "at rate gamma. The TV model is the quasi-steady-state reduction of the",
    "TIV model (V = p*I/c), so l = r*beta with r = p/c and gamma is the",
    "infected-cell death rate. Time is days since intranasal inoculation",
    "(day 0); T(0) = 4e8 cells (fixed), V(0) estimated. Parameters are this",
    "volunteer's posterior medians from a per-volunteer Metropolis-Hastings",
    "fit (Table S5): the paper fitted each of 12 volunteers separately, so",
    "there is no between-subject variability; the residual error is the",
    "assumed log-normal measurement error of SD 0.3 log10. No drug is",
    "modelled (placebo group)."
  )
  reference <- paste(
    "Hadjichrysanthou C, Cauet E, Lawrence E, Vegvari C, de Wolf F,",
    "Anderson RM. Understanding the within-host dynamics of influenza A",
    "virus: from theory to clinical implications.",
    "J R Soc Interface. 2016;13(119):20160289. doi:10.1098/rsif.2016.0289"
  )
  vignette <- "Hadjichrysanthou_2016_influenza_tv"

  units <- list(
    time = "day",
    dosing = "no dosing (untreated natural-history viral dynamics; virus inoculated at day 0 and represented by the initial condition V(0))",
    concentration = "TCID50/mL for free virus (observed as log10 TCID50/mL); cells for target cells"
  )

  covariateData <- list()

  paper_specific_parameters <- c(
    "linfection_yield",
    "infection_yield",
    "r_yield"
  )

  compartmentData <- list(
    target = list(
      analyte = "susceptible (uninfected) respiratory epithelial target cells",
      units = "cells",
      specimen = "tissue",
      verified = TRUE
    ),
    virus = list(
      analyte = "influenza A/Texas/36/91 H1N1 free infectious virus (titrated in nasal lavage fluid)",
      units = "TCID50/mL",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1L,
    n_studies = 1L,
    age_range = "Healthy adults (individual age not reported).",
    weight_range = "Not reported.",
    sex_female_pct = NA_real_,
    race_ethnicity = "Not reported.",
    disease_state = "Experimental intranasal influenza A/Texas/36/91 H1N1 challenge in a healthy adult volunteer screened for haemagglutination-inhibition titre; untreated (placebo).",
    dose_range = "No study drug (placebo arm). Intranasal inoculation with 10^6 TCID50 of a safety-tested pool of A/Texas/36/91 H1N1 on day 0.",
    regions = "Not reported (Roche oseltamivir challenge trial, Hayden et al. JAMA 1999;282:1240-1246).",
    notes = paste(
      "Roche dataset, patient 5 of Table S5 / Table 4 / Figure 3a. One of",
      "six placebo-group volunteers of the Roche oseltamivir experimental-",
      "infection trial (reference 46); nasal-lavage viral titres on days",
      "2-8, assumed sampled every 0.5 day between days 1 and 3 and daily",
      "thereafter. 174 of 191 screened volunteers were excluded for too few",
      "viral-load measurements; the paper fitted each of the 12 retained",
      "volunteers (6 Roche, 6 GSK) separately. Consecutive below-detection",
      "values after the first were dropped and the first set to the",
      "detection limit."
    )
  )

  ini({
    lkinfect <- log(6.62e-6)
    label("Infection rate beta (mL/(TCID50*day))") # Table S5, Roche patient 5: beta = 6.62 x 10^-6 [1.22 x 10^-6, 3.71 x 10^-5]
    linfection_yield <- log(5.04e-8)
    label("Virus-amplification constant l = r*beta (1/(cell*day))") # Table S5, Roche patient 5: l = 5.04 x 10^-8 [3.48 x 10^-8, 9.21 x 10^-8]
    lkel_virus <- log(12.34)
    label("Viral clearance (decay) rate gamma (1/day)") # Table S5, Roche patient 5: gamma = 12.34 [5.91, 29.56]
    lvirus0 <- log(0.008)
    label("Initial viral load V(0) (TCID50/mL)") # Table S5, Roche patient 5: V0 = 0.008 [9.53 x 10^-4, 0.066]
    target0 <- fixed(4e8)
    label("Initial number of target cells T(0) (cells)") # Methods 'Fitting procedure': T0 fixed at 4 x 10^8 cells (Table S5 '4 x 10^8 (fixed)')

    # Methods 'Fitting procedure': measured viral loads assumed log-normally
    # distributed around the true viral load with SD 0.3 log10 (assumed, not
    # estimated).
    addSd <- fixed(0.3)
    label("Additive residual SD on log10 viral load (log10 TCID50/mL)")
  })

  model({
    kinfect <- exp(lkinfect)
    infection_yield <- exp(linfection_yield)
    kel_virus <- exp(lkel_virus)
    virus0 <- exp(lvirus0)

    # The paper reparameterises r*beta as l (Methods 'Fitting procedure');
    # r (= p/c of the TIV model, TCID50/mL per cell) is recovered as l/beta.
    r_yield <- infection_yield / kinfect

    # Equations 2.5-2.7 (TV model)
    d/dt(target) <- -kinfect * virus * target
    d/dt(virus) <- infection_yield * virus * target - kel_virus * virus
    target(0) <- target0
    virus(0) <- virus0

    # Basic reproduction ratio of the TV model, R0 = l*T0/gamma (Results,
    # 'Basic reproduction ratio' and the S4 discussion).
    reproduction_basic <- infection_yield * target0 / kel_virus

    log10_viral_load <- log10(virus)
    log10_viral_load ~ add(addSd)
  })
}
