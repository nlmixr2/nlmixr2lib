Ballard_2021_MK2075_dog <- function() {
  description <- paste(
    "Preclinical (beagle dog). Two-compartment IV pharmacokinetic model for",
    "the selective NaV1.7 channel inhibitor MK-2075 in beagle dogs following a",
    "2-h IV infusion of 0.4 mg/kg (Ballard 2021, Eqs. 1-2, Table 3, Figure 8B).",
    "Parameters are body-weight-normalized (L/kg and L/h/kg); doses are entered",
    "in mg/kg and converted to umol/kg via the back-solved molecular weight",
    "(470 g/mol, unreported in the source) so plasma concentration Cc is in uM.",
    "Fitted in Phoenix 64 without inter-individual variability or reported",
    "residual error. Companion models in the same translational package cover",
    "Wistar Han rat PK, rhesus monkey PK/olfaction PD, mouse tail flick PD,",
    "rhesus thermode PD, and human allometric PK/olfaction PD."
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
  units <- list(time = "h", dosing = "mg/kg", concentration = "uM")

  covariateData <- list()

  compartmentData <- list(
    central = list(analyte = "MK-2075", units = "umol/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "MK-2075", units = "umol/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "beagle dog",
    n_subjects = NA_integer_,
    n_studies = 1L,
    disease_state = "Healthy laboratory beagle dogs (preclinical PK study)",
    dose_range = "0.4 mg/kg IV infusion over 2 h in 30% Captisol (lower dose selected due to historical emesis/trembling with structural analogs)",
    notes = paste(
      "Group size, body weight, age, and sex are not reported in Ballard 2021",
      "(Figure 8B shows approximately 3 animals per time point, sampled through",
      "6 h with model prediction plotted to 24 h). Blood samples collected into",
      "EDTA tubes and plasma assayed by LC-MS/MS following protein",
      "precipitation. Fitted in Phoenix 64 (Build 8.1.0.3530); Table 3 reports",
      "parameter estimates, SE, and CV% (parameter estimation RSE%)."
    )
  )

  ini({
    # Table 3 (Beagle dog, 2-compartment model, Eqs. 1-2)
    lcl <- log(0.149)
    label("Clearance per kg body weight, CL (L/h/kg)") # Table 3, Beagle dog CL = 0.149 L/hr/kg (SE 0.009, CV 5.8%)
    lvc <- log(0.092)
    label("Central volume of distribution per kg body weight, V1 (L/kg)") # Table 3, Beagle dog V1 = 0.092 L/kg (SE 0.013, CV 14.4%)
    lvp <- log(0.649)
    label("Peripheral volume of distribution per kg body weight, V2 (L/kg)") # Table 3, Beagle dog V2 = 0.649 L/kg (SE 0.071, CV 10.9%)
    lq <- log(0.197)
    label("Intercompartmental clearance per kg body weight, CLD (L/h/kg)") # Table 3, Beagle dog CLD = 0.197 L/hr/kg (SE 0.029, CV 14.9%)

    # Molecular weight not published in Ballard 2021; back-solved by the
    # maintainers from Table 3 vs Figure 8 and Table 4 (70 kg) vs Figure 9.
    mw <- fixed(470)
    label("Molecular weight of MK-2075; back-solved from Tables 3-4 and Figures 8-9 (g/mol)") # not reported in paper; back-solved ~470 g/mol (see vignette Assumptions and deviations)

    # Residual error not reported in Ballard 2021; held at zero for
    # deterministic prediction.
    propSd <- fixed(0)
    label("Proportional residual error SD; not reported in source (fraction)") # not reported in paper
  })

  model({
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Ballard 2021 Eqs. 1-2 rewritten in amounts (umol/kg)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Convert IV dose from mg/kg to umol/kg (1000 ug/mg / mw [ug/umol])
    f(central) <- 1000 / mw

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
