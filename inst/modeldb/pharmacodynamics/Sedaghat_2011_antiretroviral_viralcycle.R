Sedaghat_2011_antiretroviral_viralcycle <- function() {
  description <- paste(
    "QSP. Mechanistic model of how HIV viral-cycle kinetics shape the",
    "pharmacodynamics of antiretroviral drugs (Sedaghat and Wilke 2011).",
    "Three infected-cell stages inside the target cell evolve by mass",
    "action: a drug-susceptible stage xpre, a drug-inhibited stage",
    "xinhib, and a committed virus-producing stage xpost. The applied",
    "drug concentration, held constant over a short in-vitro assay, is",
    "carried in the state 'central' (the dose is the nominal applied",
    "concentration in umol/L) and inhibits xpre at rate kI = kdrug * c^m.",
    "The model output funaffected is the steady-state fraction of",
    "uninhibited viral replication, xpost(inf) with drug over xpost(inf)",
    "without drug, which reproduces the Median-Effect / Hill form and",
    "yields the closed-form IC50 (Eq 6) as a derived quantity. The",
    "structure is generic to any antiretroviral class; the shipped values",
    "parameterise abacavir (nRTI), the main-text Figure 4B worked",
    "example, and the identical structure serves the 26 other drugs of",
    "Supplemental Table 1 (see the vignette). DETERMINISTIC: in-vitro",
    "mechanistic model with no between-subject variability and no",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Sedaghat AR, Wilke CO. Kinetics of the viral cycle influence",
    "pharmacodynamics of antiretroviral therapy. Biol Direct.",
    "2011;6:42. doi:10.1186/1745-6150-6-42. PMID 21910865.",
    "PMCID PMC3203257. Structural ODEs: main-text Eqs 2-4; derived",
    "fraction and IC50: Eqs 5-6; per-drug kdrug, m, delta_pre and kHIV:",
    "Additional File 1 (Supplemental Text sections 3 and 5, and",
    "Supplemental Table 1).",
    sep = " "
  )
  vignette <- "Sedaghat_2011_antiretroviral_viralcycle"
  paper_specific_parameters <- c("k_xpre_xpost", "lk_inhibition")
  units <- list(time = "day", dosing = "umol/L", concentration = "umol/L")

  # xpre / xpost / xinhib are the three infected-cell stages of the viral
  # life cycle (Figure 1); `central` holds the applied drug concentration.
  paper_specific_compartments <- c("xpre", "xpost", "xinhib")

  compartmentData <- list(
    central = list(
      analyte = "applied antiretroviral drug concentration (abacavir parameterisation)",
      units = "umol/L",
      specimen = "culture medium",
      verified = TRUE
    ),
    xpre = list(
      analyte = "drug-susceptible infected-cell stage (e.g. undergoing reverse transcription)",
      units = "cells (normalised to one newly-infected cell at t=0)",
      specimen = "not applicable",
      verified = TRUE
    ),
    xinhib = list(
      analyte = "drug-inhibited infected-cell stage",
      units = "cells (normalised)",
      specimen = "not applicable",
      verified = TRUE
    ),
    xpost = list(
      analyte = "committed virus-producing (drug-non-susceptible) infected-cell stage",
      units = "cells (normalised)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "in vitro / theoretical (single-round HIV infection assay)",
    n_subjects = 0L,
    n_studies = 0L,
    disease_state = "HIV-1 infection; mechanistic model of antiretroviral drug action on the viral life cycle in productively infected activated CD4+ T cells.",
    model_system = paste(
      "Single-round in-vitro infection assay abstracted to three",
      "infected-cell stages. Published IC50 and Hill-coefficient (m)",
      "values for 27 antiretrovirals (Shen 2008, reference [5]) are",
      "combined with viral-cycle rate constants (delta_pre, kHIV) chosen",
      "per drug class to solve for the drug-intrinsic rate kdrug."
    ),
    dose_range = "Applied drug concentration swept over several orders of magnitude around each drug's IC50 (abacavir IC50 = 0.0344 umol/L).",
    notes = paste(
      "No patients and no fitting of individual data: the paper derives",
      "kdrug analytically from previously published IC50 / m values, so",
      "the model carries no IIV and no residual error.",
      "delta_pre = 0.3466/day (a 2-day half-life of the drug-susceptible",
      "state) for every drug except fusion inhibitors, for which",
      "delta_pre = 8.32/day (Supplemental Text section 3).",
      "kHIV is class-specific: 8.32/day (nRTI, FI), 4.16/day (nnRTI),",
      "1.39/day (PI), 24.0/day (INI).",
      "delta_I is set equal to delta_pre (Additional File 3) and the",
      "inhibition-reversal rate k-I is neglected (koff fixed to 0) under",
      "the tight-binding assumption delta_I >> k-I used to derive kdrug."
    )
  )

  ini({
    # Default parameterisation: abacavir (nRTI), Supplemental Table 1, ABC row.
    lk_inhibition <- fixed(log(212.82))
    # Dimension is 1/(day*(umol/L)^m), m-dependent, so the paper gives no
    # explicit unit for kdrug.
    label("Drug-intrinsic action rate kdrug on the log scale (not stated)") # Additional File 1, Supplemental Table 1, ABC row, kdrug column = 212.82
    hill <- fixed(0.95)
    label("Hill coefficient m of the concentration-response (unitless)") # Additional File 1, Supplemental Table 1, ABC row, 'm-value' column = 0.95
    k_xpre_xpost <- fixed(8.32)
    label("Rate of transition from drug-susceptible to committed stage (1/day)") # Supplemental Table 1, ABC row, 'kHIV' column = 8.32 (nRTI class)
    kdeath_xpre <- fixed(0.3466)
    label("Decay rate of the drug-susceptible stage xpre (1/day)") # Supplemental Table 1, ABC row, 'delta_pre' column = 0.3466 (2-day half-life)
    kdeath_xinhib <- fixed(0.3466)
    label("Decay rate of the drug-inhibited stage xinhib (1/day)") # Additional File 3: delta_I set equal to delta_pre per cell type (activated CD4+ T = 0.3466)
    koff <- fixed(0)
    label("Inhibition-reversal (dissociation) rate k-I (1/day)") # Main text: neglected under tight binding (delta_I >> k-I); fixed to 0
  })

  model({
    k_inhibition <- exp(lk_inhibition)

    # kI = kdrug * [c]^m (Methods, law of mass action); [c] is the applied
    # drug concentration carried in `central` and held constant over the
    # short assay.
    kI <- k_inhibition * central^hill

    # Eqs 2-4: three infected-cell stages. `central` holds the applied
    # concentration and does not change over the assay.
    d/dt(central) <- 0
    d/dt(xpre) <- koff * xinhib - (kI + kdeath_xpre + k_xpre_xpost) * xpre # Eq 2
    d/dt(xpost) <- k_xpre_xpost * xpre # Eq 3
    d/dt(xinhib) <- kI * xpre - (koff + kdeath_xinhib) * xinhib # Eq 4

    # One newly-infected cell enters the susceptible stage at t=0; the
    # normalisation cancels in funaffected, so this is a convenient unit
    # initial condition.
    xpre(0) <- 1

    # funaffected = xpost(inf)|drug / xpost(inf)|no drug. With the unit
    # initial condition the drug-free steady state is kHIV/(delta_pre+kHIV),
    # so dividing xpost by it gives Eq 5 at steady state (read at large t).
    f_unaffected <- xpost * (kdeath_xpre + k_xpre_xpost) / k_xpre_xpost
    # Instantaneous inhibitory potential: log10-fold drop in viral
    # replication (Shen 2008; Results).
    iip <- -log10(f_unaffected)
    # Closed-form IC50 (Eq 6); with koff = 0 this reduces to
    # ((delta_pre+kHIV)/kdrug)^(1/m) and reproduces Supplemental Table 1.
    ic50 <- ((kdeath_xpre + k_xpre_xpost) * (koff + kdeath_xinhib) / (kdeath_xinhib * k_inhibition))^(1 / hill)
  })
}
