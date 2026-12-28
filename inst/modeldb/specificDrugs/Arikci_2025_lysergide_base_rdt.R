Arikci_2025_lysergide_base_rdt <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model with an effect-compartment",
    "sigmoid-Emax 'any drug effect' visual analog scale (VAS) model for oral",
    "lysergide (LSD) base given as a rapid dissolvable tablet (RDT, nominal",
    "80 ug, mean estimated content 81 ug) to healthy adults (Arikci 2025). PK: first-order absorption without lag time and",
    "first-order elimination; clearance and volume are apparent (CL/F,",
    "Vz/F). PD: the effect-site concentration follows plasma with the",
    "first-order rate constant ke0 and the rating is Emax * Ce^gamma /",
    "(EC50^gamma + Ce^gamma) with zero baseline, in percent of the VAS line.",
    "Arikci 2025 fitted every subject and formulation individually in",
    "Phoenix WinNonlin (no population model) and reported geometric means of",
    "the PK and arithmetic means of the PD estimates; the model carries no",
    "between-subject variability and the unreported residual errors are",
    "fixed at zero. Doses are ug of LSD base and concentrations ng/mL. The",
    "other formulations of the study are Arikci_2025_lysergide_base_solution",
    "(the bioequivalence reference), Arikci_2025_lysergide_tartrate_solution",
    "and Arikci_2025_lysergide_tartrate_iv."
  )
  reference <- paste(
    "Arikci D, Holze F, Mueller L, Vizeli P, Rudin D, Luethi D, Hysek CM,",
    "Liechti ME (2025). Absolute Oral Bioavailability and Bioequivalence of",
    "LSD Base and Tartrate in a Double-Blind, Placebo-Controlled, Crossover",
    "Study. Clin Pharmacol Ther 118(3):735-743. doi:10.1002/cpt.3726"
  )
  vignette <- "Arikci_2025_lysergide"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/mL",
    anydrugeffectvas = "percent of VAS (0-100)"
  )

  compartmentData <- list(
    depot = list(analyte = "lysergide", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lysergide", units = "ug", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "lysergide", units = "ng/mL", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "25-57 years",
    age_mean = "37 +/- 11 years",
    weight_range = "50-93 kg",
    weight_mean = "70 +/- 12 kg",
    sex_female_pct = 50,
    disease_state = "healthy volunteers",
    dose_range = paste(
      "Single oral dose of one 80 ug LSD base rapid dissolvable tablet (content",
      "declining over 18 months; estimated individual doses 73.8-86.5 ug,",
      "mean 80.5 ug), one of five crossover periods (oral base solution, oral",
      "tartrate solution, oral base rapid dissolvable tablet, intravenous",
      "tartrate and placebo, double dummy)."
    ),
    regions = "Switzerland (University Hospital Basel)",
    notes = paste(
      "Randomised, double-blind, placebo-controlled five-period crossover",
      "(NCT04865653; washout at least 10 days); 10 men and 10 women completed",
      "it. Plasma sampled before and 0.25-24 h after dosing (LLOQ 10 pg/mL).",
      "Compartmental PK fitted in 19 participants (Table S1) and the PK-PD",
      "link model in 15 (Table S2). Eleven participants had used a psychedelic",
      "before."
    )
  )

  ini({
    # Table S1 (Supplement), 'LSD base RDT oral 81 ug', N = 19: geometric
    # means (95% CI) of the individual one-compartment Phoenix WinNonlin fits.
    # lambda z = 0.20 1/h (0.17-0.23) and CL/F = lambda z * Vz/F = 5.9 L/h.
    lka <- fixed(log(0.79)); label("First-order absorption rate constant k01 (1/h)") # Table S1 LSD base RDT oral: K01 = 0.79 (0.62-1.0) 1/h
    lcl <- fixed(log(5.9)); label("Apparent clearance CL/F (L/h)") # Table S1 LSD base RDT oral: CL/F = 5.9 (5.0-7.0) L/h
    lvc <- fixed(log(29)); label("Apparent volume of distribution Vz/F (L)") # Table S1 LSD base RDT oral: Vz/F = 29 (26-33) L

    propSd <- fixed(0); label("Proportional residual error on plasma LSD; not reported (fraction)") # Not reported; fixed to 0

    # Table S2 (Supplement), 'LSD base RDT oral 81 ug', N = 15: means +/- SD of
    # the individual PK-PD link-model estimates for the VAS 'any drug effect'
    # (0-100%), driven by the individual predicted concentrations.
    emax <- fixed(95); label("Maximal effect Emax on the any drug effect VAS (%)") # Table S2 LSD base RDT oral: Emax = 95 +/- 8.7 %
    lec50 <- fixed(log(1.1)); label("Effect-site concentration at half-maximal effect EC50 (ng/mL)") # Table S2 LSD base RDT oral: EC50 = 1.1 +/- 0.4 ng/mL
    lhill <- fixed(log(7.0)); label("Sigmoidicity (Hill) coefficient gamma (unitless)") # Table S2 LSD base RDT oral: gamma = 7.0 +/- 4.1
    lke0 <- fixed(log(136)); label("Effect-compartment equilibration rate constant ke0 (1/h)") # Table S2 LSD base RDT oral: keo = 136 +/- 338 1/h

    addSd_anydrugeffectvas <- fixed(0); label("Additive residual error on anydrugeffectvas; not reported (%)") # Not reported; fixed to 0
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    ke0 <- exp(lke0)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in ug and volume in L give ug/L = ng/mL (Table 1 reports pg/mL).
    Cc <- central / vc

    # Effect site (ng/mL): classic PK/PD link model, dCe/dt = ke0 * (Cp - Ce).
    d/dt(effect) <- ke0 * (Cc - effect)

    # max(effect, 0): past washout, integration noise can take the effect-site
    # concentration slightly negative, where the non-integer Hill power is NaN.
    effect_pos <- max(effect, 0)
    anydrugeffectvas <- emax * effect_pos^hill / (ec50^hill + effect_pos^hill)

    Cc ~ prop(propSd)
    anydrugeffectvas ~ add(addSd_anydrugeffectvas)
  })
}
