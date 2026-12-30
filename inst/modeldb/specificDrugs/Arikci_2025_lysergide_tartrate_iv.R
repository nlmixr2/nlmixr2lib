Arikci_2025_lysergide_tartrate_iv <- function() {
  description <- paste(
    "Two-compartment pharmacokinetic model (micro-constant parameterisation)",
    "with an effect-compartment sigmoid-Emax 'any drug effect' visual analog",
    "scale (VAS) model for intravenous lysergide (LSD) tartrate, 81 ug LSD",
    "base equivalent given as four injections of about 20 ug over 9 minutes,",
    "in healthy adults (Arikci 2025). PK: central volume V1 with",
    "first-order elimination k10 and distribution k12 / k21. PD: the",
    "effect-site concentration follows plasma with the first-order rate",
    "constant ke0 and the rating is Emax * Ce^gamma / (EC50^gamma +",
    "Ce^gamma) with zero baseline, in percent of the VAS line. Arikci 2025",
    "fitted every subject and formulation individually in Phoenix WinNonlin",
    "(no population model) and reported geometric means of the PK and",
    "arithmetic means of the PD estimates; the model carries no",
    "between-subject variability and the unreported residual errors are",
    "fixed at zero. Doses are ug of LSD base and concentrations ng/mL. The",
    "oral formulations of the study are Arikci_2025_lysergide_base_solution,",
    "Arikci_2025_lysergide_tartrate_solution and Arikci_2025_lysergide_base_rdt."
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
    central = list(analyte = "lysergide", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lysergide", units = "ug", specimen = "tissue", verified = TRUE),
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
      "Single intravenous dose of 117 ug LSD tartrate (analytically 81 ug",
      "LSD base) diluted to 2 mL in saline and injected through an arm vein",
      "catheter as four portions of about 20 ug every 3 minutes over 9",
      "minutes, one of five crossover periods (oral base solution, oral",
      "tartrate solution, oral base rapid dissolvable tablet, intravenous",
      "tartrate and placebo, double dummy)."
    ),
    regions = "Switzerland (University Hospital Basel)",
    notes = paste(
      "Randomised, double-blind, placebo-controlled five-period crossover",
      "(NCT04865653; washout at least 10 days); 10 men and 10 women completed",
      "it. Plasma sampled before and 0.25-24 h after dosing (LLOQ 10 pg/mL).",
      "Compartmental PK fitted in 20 participants (Table S1) and the PK-PD",
      "link model in 17 (Table S2). Eleven participants had used a psychedelic",
      "before."
    )
  )

  ini({
    # Table S1 (Supplement), 'LSD tartate i.v. 81 ug', N = 20: geometric means
    # (95% CI) of the individual two-compartment micro-constant Phoenix
    # WinNonlin fits. Total clearance Cl = k10 x V1 = 0.79 x 5.3 = 4.2 L/h
    # (Table S1 Cl = 4.2 L/h).
    lkel <- fixed(log(0.79)); label("Elimination rate constant from the central compartment k10 (1/h)") # Table S1 LSD tartrate i.v.: K10 = 0.79 (0.49-1.3) 1/h
    lk12 <- fixed(log(2.5)); label("Rate constant central to peripheral k12 (1/h)") # Table S1 LSD tartrate i.v.: K12 = 2.5 (1.7-3.8) 1/h
    lk21 <- fixed(log(1.3)); label("Rate constant peripheral to central k21 (1/h)") # Table S1 LSD tartrate i.v.: K21 = 1.3 (1.0-1.67) 1/h
    lvc <- fixed(log(5.3)); label("Volume of the central compartment V1 (L)") # Table S1 LSD tartrate i.v.: V1 = 5.3 (2.5-11) L

    propSd <- fixed(0); label("Proportional residual error on plasma LSD; not reported (fraction)") # Not reported; fixed to 0

    # Table S2 (Supplement), 'LSD tartate i.v. 81 ug', N = 17: means +/- SD of
    # the individual PK-PD link-model estimates for the VAS 'any drug effect'
    # (0-100%), driven by the individual predicted concentrations.
    emax <- fixed(95); label("Maximal effect Emax on the any drug effect VAS (%)") # Table S2 LSD tartrate i.v.: Emax = 95 +/- 8.3 %
    lec50 <- fixed(log(2.3)); label("Effect-site concentration at half-maximal effect EC50 (ng/mL)") # Table S2 LSD tartrate i.v.: EC50 = 2.3 +/- 4.0 ng/mL
    lhill <- fixed(log(8.8)); label("Sigmoidicity (Hill) coefficient gamma (unitless)") # Table S2 LSD tartrate i.v.: gamma = 8.8 +/- 14
    lke0 <- fixed(log(1.5)); label("Effect-compartment equilibration rate constant ke0 (1/h)") # Table S2 LSD tartrate i.v.: keo = 1.5 +/- 0.96 1/h

    addSd_anydrugeffectvas <- fixed(0); label("Additive residual error on anydrugeffectvas; not reported (%)") # Not reported; fixed to 0
  })

  model({
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)
    ec50 <- exp(lec50)
    hill <- exp(lhill)
    ke0 <- exp(lke0)

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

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
