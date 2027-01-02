Wu_2016_GSK2647544 <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption and a",
    "direct inhibitory Emax PK/PD model of plasma Lp-PLA2 enzyme activity for",
    "the selective Lp-PLA2 inhibitor GSK2647544 after single oral doses of",
    "0.5-750 mg in healthy male volunteers (Wu 2016, Table 7 and Equation 1).",
    "The PD output is percent inhibition of Lp-PLA2 activity relative to each",
    "subject's baseline, 100 * Cc / (Cc + IC50), in which the observed baseline",
    "E0 of Equation 1 cancels."
  )
  reference <- paste(
    "Wu K, Xu J, Fong R, Yao X, Xu Y, Guiney W, Gray F, Lockhart A.",
    "Evaluation of the safety, pharmacokinetics, pharmacodynamics, and",
    "drug-drug interaction potential of a selective Lp-PLA2 inhibitor",
    "(GSK2647544) in healthy volunteers. Int J Clin Pharmacol Ther.",
    "2016;54(12):935-949. doi:10.5414/CP202565. PMID: 27719741.",
    "PMCID: PMC5299597."
  )
  vignette <- "Wu_2016_GSK2647544"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL (Cc); lppla2_inhibition is percent inhibition (%)"
  )

  paper_specific_compartments <- c("lppla2_inhibition")

  covariateData <- list()

  compartmentData <- list(
    depot = list(analyte = "GSK2647544", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "GSK2647544", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "GSK2647544", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    age_range = "18-52 years",
    age_mean = "32 years",
    weight_mean = "71.4-82.5 kg (cohort means, Table 1)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 88.9, Mixed = 7.4, Asian = 3.7),
    disease_state = "Healthy male volunteers",
    dose_range = paste(
      "Single oral doses of 0.5, 2, 8, 40, 125 and 250 mg fasted and 8, 60,",
      "125, 325, 600 and 750 mg fed (crossover, three cohorts)"
    ),
    regions = "Australia",
    notes = paste(
      "Population PK and PK/PD analyses used all 27 subjects of study 1",
      "(NCT01702467; single-blind, placebo-controlled, single ascending dose",
      "crossover). Demographics in Table 1 and Results 'Subject disposition':",
      "24 White, 2 mixed race, 1 Asian. The repeat-dose study 2 (80 mg b.i.d.",
      "for 7 days, 12 subjects) was not part of the model fit and serves as an",
      "external check (Figures 3 and 6, 85.6% mean trough inhibition on day 7)."
    )
  )

  ini({
    # Structural PK parameters (Table 7, population estimates)
    lka <- log(0.587)
    label("Absorption rate constant, Ka (1/h)") # Table 7 'Ka (1/h), absorption rate constant' = 0.587
    lcl <- log(48.3)
    label("Apparent central clearance, CL/F (L/h)") # Table 7 'CL/F (L/h)' = 48.3
    lvc <- log(181)
    label("Apparent central volume of distribution, V1/F (L)") # Table 7 'V1/F (L)' = 181
    lq <- log(32.7)
    label("Apparent intercompartmental clearance, Q/F (L/h)") # Table 7 'Q/F (L/h)' = 32.7
    lvp <- log(331)
    label("Apparent peripheral volume of distribution, V2/F (L)") # Table 7 'V2/F (L)' = 331

    # Direct inhibitory Emax PD model (Equation 1, Results 'Population PK-PD')
    lic50 <- log(11.6)
    label("Plasma concentration giving 50% inhibition of Lp-PLA2 activity, IC50 (ng/mL)") # Results 'Population PK-PD': IC50 = 11.6 ng/mL

    # IIV (Table 7 'Inter-subject variability' column, read as omega^2
    # variances; Q/F and V2/F 'NE' = not estimated)
    etalka ~ 0.139 # Table 7 Ka inter-subject variability 0.139
    etalcl ~ 0.0273 # Table 7 CL/F inter-subject variability 0.0273
    etalvc ~ 0.0767 # Table 7 V1/F inter-subject variability 0.0767

    # Residual error: not reported for PK or PD
    propSd <- fixed(0)
    label("Proportional residual error on GSK2647544 concentration; not reported (fraction)") # not reported in paper
    addSd_lppla2_inhibition <- fixed(0)
    label("Additive residual error on Lp-PLA2 percent inhibition; not reported (%)") # not reported in paper
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ic50 <- exp(lic50)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L = ug/mL; x 1000 -> ng/mL
    Cc <- 1000 * central / vc

    # Equation 1: activity = E0 * (1 - Cc / (Cc + IC50)); percent inhibition
    # relative to baseline = 100 * (E0 - activity) / E0 = 100 * Cc / (Cc + IC50)
    lppla2_inhibition <- 100 * Cc / (Cc + ic50)

    Cc ~ prop(propSd)
    lppla2_inhibition ~ add(addSd_lppla2_inhibition)
  })
}
