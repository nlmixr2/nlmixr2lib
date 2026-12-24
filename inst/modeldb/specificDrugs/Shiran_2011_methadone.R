Shiran_2011_methadone <- function() {
  description <- paste(
    "Two-compartment steady-state population PK model for oral racemic",
    "methadone with first-order absorption, first-order intercompartmental",
    "rate constants and first-order elimination in 60 Iranian (Mazandarani)",
    "men on once-daily methadone maintenance treatment (Shiran 2011; P-Pharm).",
    "Parameters are the cohort means of the individual Bayesian estimates",
    "(apparent CL/F and central V/F, micro-constants k12 and k21, Ka). The",
    "paper reports neither the between-subject variances nor the residual",
    "error magnitude, so the model is typical-value only. The paper's sigmoid",
    "Emax effect-compartment model for the Subjective Opioid Withdrawal Scale",
    "is not encoded because ke0, the Hill coefficient and the baseline E0 were",
    "never reported."
  )
  reference <- paste(
    "Shiran MR, Hosseinzadeh R, Hamidikenari A, Zarghami M, Lamsehchi N,",
    "Rafati MR (2011). Population pharmacokinetics and pharmacokinetic-",
    "pharmacodynamic relationships of methadone in a sample of Iranian",
    "(Mazandarani) opiate users undergoing methadone maintenance treatment.",
    "Iran J Psychiatry Behav Sci 5(2):53-61. PMID 24644447; PMCID PMC3939965."
  )
  vignette <- "Shiran_2011_methadone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "methadone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "methadone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "methadone", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 60L,
    n_studies = 1L,
    age_range = "38 +/- 8 years (mean +/- SD)",
    weight_range = "not reported",
    sex_female_pct = 0,
    race_ethnicity = "Iranian, all of Mazandarani origin residing in Mazandaran province",
    disease_state = paste(
      "Opioid-dependent outpatients on methadone maintenance treatment for",
      "9 +/- 3 months; known HIV, HBV or HCV seropositivity excluded. Three",
      "patients took clonazepam, lorazepam or clonidine."
    ),
    dose_range = paste(
      "Oral methadone hydrochloride tablets once daily, 58 +/- 34 mg/day",
      "(range 5-170 mg/day; Table 1); sampled at steady state."
    ),
    regions = "Iran (Razi Hospital, Ghaemshar, Mazandaran)",
    notes = paste(
      "Pre-dose trough sample plus 4-5 samples up to 24 h after the daily dose",
      "(HPLC-UV, LOQ 5 ng/mL). Mean trough 260.24 +/- 228.38 ng/mL (range",
      "57.84-1212.33; Table 1). Analysed with P-Pharm 1.5; heteroscedastic",
      "(1/y^2) weighting and log-normal inter-subject variability on all PK",
      "parameters."
    )
  )

  ini({
    lka <- log(0.43); label("First-order absorption rate constant Ka (1/h)") # Table 2, row 'Ka (h-1)' mean = 0.43
    lcl <- log(8.39); label("Apparent oral clearance CL/F (L/h)") # Table 2, row 'CL/F (L.h-1)' mean = 8.39
    lvc <- log(131.10); label("Apparent central volume of distribution V/F (L)") # Table 2, row 'V/F (L)' mean = 131.10
    lk12 <- log(0.57); label("Transfer rate constant central -> peripheral1 (1/h)") # Table 2, row 'K12 (h-1)' mean = 0.57
    lk21 <- log(0.25); label("Transfer rate constant peripheral1 -> central (1/h)") # Table 2, row 'K21(h-1)' mean = 0.25

    propSd <- fixed(0); label("Proportional residual SD; magnitude not reported, structure from the 1/y^2 weighting (fraction)") # Results 'Pharmacokinetic analysis': 'A heteroscedastic error model (1/y^2)'; no value printed
  })
  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # dose in mg, volume in L: mg/L x 1000 = ng/mL (the paper's assay units)
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
