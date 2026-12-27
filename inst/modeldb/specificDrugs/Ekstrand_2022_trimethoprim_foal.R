Ekstrand_2022_trimethoprim_foal <- function() {
  description <- paste0(
    "Veterinary (horse, neonatal foal). Two-compartment intravenous-bolus ",
    "population pharmacokinetic model with first-order elimination for ",
    "trimethoprim (TMP) in 8 healthy 3-day-old Standardbred neonatal foals ",
    "given five consecutive intravenous bolus doses of 2.5 mg/kg TMP + ",
    "12.5 mg/kg sulfadiazine (SDZ) every 12 h (Hippotrim vet, Monolix 2020R1 ",
    "SAEM; Ekstrand 2022). Doses are expressed per kilogram of body weight ",
    "(mg/kg), clearances are weight-normalised (L/h/kg) and volumes are ",
    "weight-normalised (L/kg), so dividing central amount by central volume ",
    "yields total plasma concentrations directly in ug/mL (= mg/L). ",
    "Between-subject variability (log-normal) was supported only on total ",
    "body clearance (BSV 17.1%, shrinkage -1.7%). No covariates were included ",
    "in the model. Plasma protein binding was measured separately by ",
    "equilibrium dialysis on pooled plasma from 7 foals as 23% bound ",
    "(unbound fraction 0.77) and applied post-hoc to compute 24 h fAUC and ",
    "fAUC/MIC for Escherichia coli (reproduced in the validation vignette). ",
    "Methods and Supporting Information S1 specify a multiplicative ",
    "(proportional) residual error model, but its estimated magnitude is not ",
    "reported in the article or supplements; propSd is therefore held at ",
    "fixed(0) for typical-value and between-subject simulation. TMP and SDZ ",
    "were fitted separately without cross-drug random-effect correlation; ",
    "see modellib('Ekstrand_2022_sulfadiazine_foal') for the partner ",
    "sulfadiazine model."
  )
  reference <- paste(
    "Ekstrand C, Nostell K, Gehring R, Bondesson U, Brojer J. (2022).",
    "The disposition of trimethoprim and sulfadiazine in neonatal foals",
    "after intravenous administration.",
    "Veterinary Medicine and Science 8(3):1065-1071.",
    "doi:10.1002/vms3.763. PMID: 35152563. PMCID: PMC9122441.",
    sep = " "
  )
  vignette <- "Ekstrand_2022_trimethoprim_sulfadiazine_foal"
  units <- list(time = "h", dosing = "mg/kg", concentration = "ug/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "trimethoprim", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "trimethoprim", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "horse (Standardbred neonatal foal)",
    n_subjects = 8L,
    n_studies = 1L,
    age_range = "3 days at inclusion",
    weight_range = "53-66.5 kg at inclusion",
    sex_female_pct = 25,
    breed = "Standardbred (2 females, 6 males)",
    disease_state = "Healthy neonatal foals (deemed healthy after full clinical examination by an experienced equine clinician)",
    dose_range = "2.5 mg/kg trimethoprim + 12.5 mg/kg sulfadiazine IV bolus every 12 h for 5 consecutive doses (Hippotrim vet, 40 mg/mL TMP + 200 mg/mL SDZ)",
    sampling = paste0(
      "Pre-dose samples at -48, -36, -24, -12 and 0 h (drawn from the dosing catheter and ",
      "excluded from PK modelling due to suspected contamination) plus serial post-5th-dose ",
      "samples at 0.08, 0.25, 0.5, 0.75, 1, 2, 4, 7, 12, 16 and 24 h from a contralateral ",
      "jugular catheter. Total plasma TMP measured by UHPLC-MS/MS (linear 0.25-5.3 ug/mL, ",
      "LOQ 0.25 ug/mL, CV 3.7%-12.2%, accuracy 99%-104%); values below LOQ were treated ",
      "as left-censored in Monolix."
    ),
    protein_binding = "23% plasma protein bound (unbound fraction fu = 0.77), measured by equilibrium dialysis on pooled plasma from 7 foals at 0.08 h and 12 h",
    regions = "Sweden (Ethical Committee for Animal Experiments, Uppsala, approval C122/7)",
    notes = paste0(
      "Animals and study design from Ekstrand 2022 Materials and Methods ('Animals' and ",
      "'Experimental design'); individual post-5th-dose observations in Supporting ",
      "Information Table S1. Partner sulfadiazine model fitted separately to the same ",
      "8 foals: see modellib('Ekstrand_2022_sulfadiazine_foal')."
    )
  )

  ini({
    # =================================================================
    # Disposition -- Ekstrand 2022 Table 1, Trimethoprim columns.
    # Clearances are L/h/kg and volumes are L/kg (weight-normalised to
    # match the mg/kg IV bolus dosing).
    # =================================================================
    lcl <- log(0.33)
    label("Total body clearance (L/h/kg)")  # Ekstrand 2022 Table 1, Trimethoprim Cl = 0.33 L/kg*h (SE 0.02)

    lvc <- log(1.38)
    label("Central compartment volume of distribution (L/kg)")  # Ekstrand 2022 Table 1, Trimethoprim Vc = 1.38 L/kg (SE 0.1)

    lq <- log(3.83)
    label("Intercompartmental distribution clearance (L/h/kg)")  # Ekstrand 2022 Table 1, Trimethoprim Cld = 3.83 L/kg*h (SE 1.36)

    lvp <- log(0.61)
    label("Peripheral compartment volume of distribution (L/kg)")  # Ekstrand 2022 Table 1, Trimethoprim Vt = 0.61 L/kg (SE 0.097)

    # =================================================================
    # Between-subject variability -- Ekstrand 2022 Table 1 and
    # Supporting Information S1 Eq. 1-2:
    #   Cl_i = tvCl * exp(eta_Cl), eta_Cl ~ N(0, omega^2)
    #   BSV% = sqrt(exp(omega^2) - 1) * 100
    # Inverting Eq. 2 for BSV = 17.1% gives omega^2 = log(0.171^2 + 1)
    # = 0.028822 (shrinkage -1.7%, Results 'Trimethoprim').
    # BSV was supported only on clearance.
    # =================================================================
    etalcl ~ 0.028822  # Ekstrand 2022 Table 1, Trimethoprim Cl BSV = 17.1%; omega^2 = log(0.171^2 + 1) per Supplement S1 Eq. 2

    # =================================================================
    # Residual error -- Ekstrand 2022 Methods ('Pharmacokinetic model')
    # and Supporting Information S1 specify a multiplicative
    # (proportional) residual error model, but no estimate is reported
    # in Table 1, prose, or supplements. Held at fixed(0) rather than
    # inventing an unreported variance.
    # =================================================================
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)")  # Ekstrand 2022 Methods and Supplement S1: proportional error used, magnitude not reported
  })

  model({
    # 1. Individual parameters (weight-normalised clearances and volumes)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    # 2. Micro-constants (Supplement S1 Eq. 4-10)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment IV bolus ODE system (dosed into central in mg/kg)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 4. Observation (total plasma concentration in ug/mL = mg/L) and error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
