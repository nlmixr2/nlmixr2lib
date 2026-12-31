Ballard_2021_MK2075_rhesus <- function() {
  description <- paste(
    "Preclinical (rhesus monkey). Two-compartment IV pharmacokinetic and",
    "biophase effect-compartment pharmacodynamic model for the selective NaV1.7",
    "inhibitor MK-2075 in rhesus monkeys, linking plasma concentration Cc (uM)",
    "to percent inhibition of odorant-induced olfactory-bulb fMRI activation",
    "(Ballard 2021, Eqs. 1-2, 5-6, Table 3, Figures 6 and 8C). Body-weight-",
    "normalized PK parameters come from Table 3 (2 mg/kg 2-h IV infusion);",
    "the satellite 2 and 8 mg/kg population PK estimates used for post-hoc",
    "exposure prediction during the anesthetized fMRI sessions were not",
    "tabulated. Doses in mg/kg are converted to umol/kg via the back-solved",
    "molecular weight (470 g/mol). Biophase equilibration ke0 = 2.1 1/h and",
    "EC50 = 10.3 uM drive an Emax model (E0 = 0%, Emax = 100%) for",
    "olfaction_inhibition. Fitted in Phoenix 64 without reported IIV or",
    "residual error."
  )
  reference <- paste(
    "Ballard JE, Pall PS, Vardigan J, Zhao F, Holahan MA, Zhou X,",
    "Jochnowitz N, Kraus RL, Klein RM, Henze DA, Houghton AK, Burgey CS,",
    "Gibson C, Struyk A. Translational Pharmacokinetic-Pharmacodynamic",
    "Modeling of NaV1.7 Inhibitor MK-2075 to Inform Human Efficacious Dose.",
    "Front Pharmacol. 2021;12:786078. doi:10.3389/fphar.2021.786078.",
    "PMID: 35002718. PMCID: PMC8740778."
  )
  vignette <- "Ballard_2021_MK2075"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "uM (Cc); olfaction_inhibition is percent inhibition (%)"
  )

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "MK-2075", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "MK-2075", units = "umol/kg", specimen = "tissue", verified = TRUE),
    effect = list(analyte = "MK-2075", units = "uM", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "rhesus monkey",
    n_subjects = "Satellite PK: n = 3 per dose (2 and 8 mg/kg); fMRI olfaction group sizes not tabulated (Figure 6B shows 1-4+ sessions per dose level)",
    n_studies = 2L,
    disease_state = "Healthy conscious (PK) and anesthetized (fMRI olfaction) rhesus monkeys",
    dose_range = "PK: 2 mg/kg (and 8 mg/kg satellite) 2-h IV infusion in 5% Captisol; fMRI olfaction: 0.49, 0.98, 1.47, and 2.94 mg/kg IV loading dose followed by 1-h IV infusion",
    notes = paste(
      "PK parameters in Table 3 are from the 2-h IV infusion study at 2 mg/kg",
      "(Figure 8C). In the 4-h fMRI olfaction study (1-h baseline, 1-h IV",
      "infusion following a loading dose, 2-h washout), fMRI responses were",
      "acquired at ~12-min intervals and anchored by a single end-of-infusion",
      "plasma concentration. Rhesus plasma fu,p = 0.077 and in vitro NaV1.7",
      "IC50 = 0.257 uM (Table 2)."
    )
  )

  ini({
    # PK: Table 3 (Rhesus monkey, 2-compartment model, Eqs. 1-2)
    lcl <- log(0.067)
    label("Clearance per kg body weight, CL (L/h/kg)") # Table 3, Rhesus monkey CL = 0.067 L/hr/kg (SE 0.003, CV 4.1%)
    lvc <- log(0.096)
    label("Central volume of distribution per kg body weight, V1 (L/kg)") # Table 3, Rhesus monkey V1 = 0.096 L/kg (SE 0.010, CV 11.0%)
    lvp <- log(0.133)
    label("Peripheral volume of distribution per kg body weight, V2 (L/kg)") # Table 3, Rhesus monkey V2 = 0.133 L/kg (SE 0.015, CV 11.6%)
    lq <- log(0.073)
    label("Intercompartmental clearance per kg body weight, CLD (L/h/kg)") # Table 3, Rhesus monkey CLD = 0.073 L/hr/kg (SE 0.020, CV 26.8%)

    # Molecular weight not published in Ballard 2021; back-solved by the
    # maintainers from Table 3 vs Figure 8 and Table 4 (70 kg) vs Figure 9.
    mw <- fixed(470)
    label("Molecular weight of MK-2075; back-solved from Tables 3-4 and Figures 8-9 (g/mol)") # not reported in paper; back-solved ~470 g/mol (see vignette Assumptions and deviations)

    # PD: Biophase effect-compartment Emax model for fMRI olfaction (Eqs. 5-6, Results)
    lke0 <- log(2.1)
    label("Effect-compartment equilibration rate constant, ke0 (1/h)") # Results, 'ke0 of 2.1 +/- 0.5 h-1'
    lec50 <- log(10.3)
    label("Effect-site concentration producing 50% inhibition of olfaction, EC50 (uM)") # Results, 'effect compartment EC50 was 10.3 +/- 1.9 uM'
    e0 <- fixed(0)
    label("Baseline percent inhibition of olfaction at zero exposure, E0 (%)") # Eq. 6; not tabulated, pinned to 0% by definition of baseline-normalized % inhibition and Figure 6B
    lemax <- fixed(log(100))
    label("Maximal percent inhibition of olfaction, Emax (%)") # Eq. 6; not tabulated, pinned to 100% by definition of % inhibition and confirmed by human translation check

    # Residual errors not reported in Ballard 2021; held at zero for
    # deterministic prediction.
    propSd <- fixed(0)
    label("Proportional residual error SD on plasma concentration; not reported in source (fraction)") # not reported in paper
    addSd_olfaction_inhibition <- fixed(0)
    label("Additive residual error SD on olfaction inhibition; not reported in source (%)") # not reported in paper
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    ke0 <- exp(lke0)
    ec50 <- exp(lec50)
    emax <- exp(lemax)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Ballard 2021 Eqs. 1-2 (amounts in umol/kg)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Convert IV dose from mg/kg to umol/kg
    f(central) <- 1000 / mw

    Cc <- central / vc

    # Ballard 2021 Eqs. 5-6: biophase compartment (Ce in uM) and Emax inhibition (%)
    d/dt(effect) <- ke0 * Cc - ke0 * effect
    olfaction_inhibition <- e0 + emax * effect / (ec50 + effect)

    Cc ~ prop(propSd)
    olfaction_inhibition ~ add(addSd_olfaction_inhibition)
  })
}
