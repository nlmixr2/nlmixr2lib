Kandeel_2021_acepromazine_camel <- function() {
  description <- paste(
    "Preclinical (dromedary camel). Two-compartment intravenous-bolus PK",
    "model for acepromazine in six adult female Arabian camels given a",
    "single 0.1 mg/kg intravenous dose (Kandeel 2021). The authors fitted",
    "the two-compartment model to each camel in PKSolver and report the",
    "mean of the individual estimates; no between-animal variability or",
    "residual-error model was estimated, so this is a typical-value model.",
    "The central volume is Dose / C0 and the rate constants are the printed",
    "k10, k12 and k21, because the printed V and CL are a factor 10 below",
    "what the printed C0, micro-constants and AUC imply (see the vignette).",
    "Dose in ug/kg; Cc is serum acepromazine in ng/mL.",
    sep = " "
  )
  reference <- paste(
    "Kandeel M, Almubarak AI, Hussen J, El-Deeb W, Venugopala KN.",
    "Pharmacokinetic, Clinical, and Myeloid Marker Responses to",
    "Acepromazine Sedation in Arabian Camels.",
    "Front Vet Sci. 2021;8:725841.",
    "doi:10.3389/fvets.2021.725841.",
    sep = " "
  )
  vignette <- "Kandeel_2021_acepromazine_camel"

  # Dose in ug/kg (0.1 mg/kg = 100 ug/kg) over a central volume in L/kg gives
  # ug/L = ng/mL, the unit of the assay calibration and of Figure 1.
  units <- list(time = "h", dosing = "ug/kg", concentration = "ng/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "acepromazine",
      units = "ug/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "acepromazine",
      units = "ug/kg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "dromedary camel (Arabian, Camelus dromedarius)",
    n_subjects = 6L,
    n_studies = 1L,
    age_mean = "6.7 +/- 0.8 years",
    weight_mean = "436.7 +/- 84 kg",
    sex_female_pct = 100,
    disease_state = "Healthy adult camels, fasted 48 h before dosing",
    dose_range = paste(
      "Acepromazine (Calmivet 5 mg/mL) 0.1 mg/kg single intravenous bolus",
      "into the right jugular vein",
      sep = " "
    ),
    regions = "Saudi Arabia (King Faisal University Camel Research Center, Al-Hofuf)",
    notes = paste(
      "Serum sampled before and 5, 10, 15 and 30 min and 1, 2, 4, 6, 12 and",
      "24 h after dosing; HPLC-UV assay, LOQ 0.1 ng/mL, linear 0.1-40 ng/mL.",
      "Two-stage analysis: per-camel PKSolver fits, Table 1 reports mean +/-",
      "SD. Sedation score, heart rate, respiratory rate, rectal temperature,",
      "haematology and leukocyte markers were summarised descriptively; no",
      "PK/PD model was fitted to them.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Disposition. Table 1 (mean of six individual PKSolver two-compartment
    # IV-bolus fits). Table 1 labels A, B and C0 'ug/ml' and AUC 'ug/ml*h';
    # the assay calibration (0.01-80 ng/mL), LOQ (0.1 ng/mL) and Figure 1
    # axes are ng/mL, and C(t) = 35.59 exp(-6.71 t) + 3.67 exp(-0.08 t)
    # traces Figure 1B in ng/mL, so those labels are read as ng/mL.
    # Table 1 'V' 0.26 L/kg and 'CL' 0.19 L/h/kg are 10-fold below Dose/C0
    # = 2.547 L/kg and k10 x Dose/C0 = 1.961 L/h/kg; the model therefore
    # takes vc from Dose/C0 and the printed micro-constants.
    # Implied: cl = 1.961 L/h/kg, q = 13.53 L/h/kg, vp = 19.05 L/kg,
    # Vss = 21.60 L/kg (Table 1 'Vss' 20.01).
    # ------------------------------------------------------------------------
    lvc <- log(2.5471)
    label("Central volume of distribution, Dose / C0 (L/kg)")
    # 100 ug/kg (Methods, 0.1 mg/kg) / Table 1 'C0' 39.26 (ng/mL) = 2.5471 L/kg

    lkel <- log(0.77)
    label("Elimination rate constant from central, paper k10 (1/h)")
    # Table 1 'k10' = 0.77 1/h

    lk12 <- log(5.31)
    label("Central-to-peripheral rate constant, paper k12 (1/h)")
    # Table 1 'k12' = 5.31 1/h

    lk21 <- log(0.71)
    label("Peripheral-to-central rate constant, paper k21 (1/h)")
    # Table 1 'k21' = 0.71 1/h

    # Two-stage individual fits; no residual-error magnitude was reported.
    propSd <- fixed(0)
    label("Proportional residual error; not reported in the source (fraction)")
    # not reported (per-camel PKSolver fits summarised as mean +/- SD)
  })

  model({
    vc <- exp(lvc)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)

    # Two-compartment IV bolus model (PKSolver 'IV bolus, 2 compartment';
    # Methods 'Pharmacokinetic Analysis'), elimination from central only.
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ug/kg over L/kg gives ug/L = ng/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
