Silva_2020_levetiracetam <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model with first-order absorption and",
    "elimination for oral levetiracetam in Portuguese adults with refractory",
    "epilepsy (Silva 2020). Silva 2020 fitted each patient individually by",
    "non-linear least squares in the Abbottbase Pharmacokinetic System (one",
    "trough and one 1-h post-dose steady-state sample, plus additional troughs",
    "in some patients) with the absorption rate constant fixed at 2.44 1/h, and",
    "reported only the median and quartiles of the 48 individual estimates. No",
    "population covariate model, between-subject variability or residual-error",
    "magnitude was estimated, so every parameter is fixed at the published",
    "whole-cohort median (Table 2 'Total', n = 48) and the residual SD is fixed",
    "at zero. The sex, body-mass-index-stage and concomitant-antiepileptic-drug",
    "subgroup medians (Tables 2-4) are univariate contrasts across overlapping",
    "strata, not a jointly estimated covariate model; they are documented in",
    "covariatesDataExcluded and reproduced in the vignette by overriding the",
    "typical values."
  )
  reference <- paste(
    "Silva R, Almeida A, Bicker J, Goncalves J, Carona A, Silva A, Santana I,",
    "Sales F, Falcao A, Fortuna A (2020). Pharmacokinetic Monitoring of",
    "Levetiracetam in Portuguese Refractory Epileptic Patients: Effect of Gender,",
    "Weight and Concomitant Therapy. Pharmaceutics 12(10):943.",
    "doi:10.3390/pharmaceutics12100943"
  )
  vignette <- "Silva_2020_levetiracetam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "levetiracetam", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "levetiracetam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Compared by Mann-Whitney U test only (Silva 2020 Table 2); not part of",
        "any fitted model. Medians: males (n = 19) V/F 52.40 L, CL/F 4.71 L/h;",
        "females (n = 29) V/F 38.60 L, CL/F 3.91 L/h (p = 0.011 and 0.028).",
        "The difference disappeared when V/F and CL/F were normalised by body",
        "weight (0.749 vs 0.583 L/kg; 0.069 vs 0.058 L/h/kg, not significant)."
      ),
      source_name = "gender"
    ),
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Pearson correlation with V/F and CL/F was not significant (Silva 2020",
        "Results); the parameters are therefore packaged in absolute units.",
        "Weight-normalised whole-cohort medians were 0.664 L/kg (V/F) and",
        "0.063 L/h/kg (CL/F) (Table 2)."
      ),
      source_name = "weight"
    ),
    BSA = list(
      description = "Body surface area.",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "No significant Pearson correlation with any PK parameter (Silva 2020 Results).",
      source_name = "BSA"
    ),
    BMI = list(
      description = "Body mass index.",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "No significant Pearson correlation as a continuous variable. Stratified",
        "into WHO stages (normal 18.50-24.99, overweight 25.00-29.99, obese",
        ">= 30.00 kg/m^2) and compared by Kruskal-Wallis (Silva 2020 Table 3):",
        "V/F medians 38.85 / 50.30 / 37.05 L and CL/F medians 3.62 / 5.47 / 3.98",
        "L/h (normal n = 26 / overweight n = 14 / obese n = 8)."
      ),
      source_name = "BMI"
    ),
    CONMED_AED = list(
      description = "1 = on at least one concomitant antiepileptic drug (polytherapy), 0 = levetiracetam monotherapy.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Monotherapy (n = 8) V/F 34.65 L, CL/F 3.16 L/h; polytherapy (n = 40)",
        "V/F 45.00 L, CL/F 4.46 L/h; not significant (Silva 2020 Table 4).",
        "Concomitant drugs were carbamazepine, clobazam, eslicarbazepine",
        "acetate, lacosamide, lamotrigine, oxcarbazepine, perampanel,",
        "phenytoin, topiramate, valproic acid and zonisamide (Table 1)."
      ),
      source_name = "type of therapy"
    ),
    CONMED_CBZ = list(
      description = "1 = concomitant carbamazepine, 0 = no carbamazepine.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "With carbamazepine (n = 9) V/F 61.30 L, CL/F 6.71 L/h; without",
        "(n = 39) V/F 39.10 L, CL/F 3.91 L/h (p = 0.007 and < 0.001; Silva 2020",
        "Table 4). The strongest subgroup contrast in the paper, but reported as",
        "a univariate comparison rather than a model coefficient."
      ),
      source_name = "carbamazepine"
    ),
    CONMED_VPA = list(
      description = "1 = concomitant valproic acid, 0 = no valproic acid.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "With valproic acid (n = 12) V/F 51.10 L (p = 0.020 vs 38.80 L without,",
        "n = 36); CL/F 4.60 vs 3.98 L/h, not significant (Silva 2020 Table 4)."
      ),
      source_name = "valproic acid"
    ),
    CONMED_ZNS = list(
      description = "1 = concomitant zonisamide, 0 = no zonisamide.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "With zonisamide (n = 7) elimination half-life 10.14 h (p = 0.050 vs",
        "6.95 h without, n = 41); V/F 50.80 vs 39.20 L and CL/F 4.10 vs 4.27 L/h,",
        "not significant (Silva 2020 Table 4)."
      ),
      source_name = "zonisamide"
    ),
    CONMED_CLB = list(
      description = "1 = concomitant clobazam, 0 = no clobazam.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "With clobazam (n = 6) V/F 47.20 L, CL/F 4.53 L/h; not significant (Silva 2020 Table 4).",
      source_name = "clobazam"
    ),
    CONMED_PERAMPANEL = list(
      description = "1 = concomitant perampanel, 0 = no perampanel.",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "With perampanel (n = 14) V/F 42.25 L, CL/F 4.01 L/h; not significant (Silva 2020 Table 4).",
      source_name = "perampanel"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 48,
    n_studies = 1,
    n_observations = 124,
    age_range = "Older than 16 years; median 31.00 years (Q1-Q3 22.25-46.50) (Silva 2020 Table 1).",
    weight_range = "Median 67.00 kg (Q1-Q3 65.00-84.50) (Silva 2020 Table 1); women median 63.00 kg, men 76.00 kg (Results).",
    sex_female_pct = 60.4,
    race_ethnicity = c(White = 100),
    disease_state = paste(
      "Refractory epilepsy (failure of two tolerated, appropriately chosen",
      "antiepileptic drug schedules); patients on non-antiepileptic",
      "co-medication were excluded."
    ),
    dose_range = paste(
      "Oral levetiracetam at steady state; daily dose median 2750 mg (Q1-Q3",
      "2000-3000); once daily n = 1, twice daily n = 40, three times daily",
      "n = 7 (Silva 2020 Table 1)."
    ),
    regions = "Portugal (Refractory Epilepsy Centre, Centro Hospitalar e Universitario de Coimbra; January 2018 to December 2019).",
    co_medication = paste(
      "Monotherapy n = 8, polytherapy n = 40. Concomitant antiepileptic drugs",
      "(n patients): perampanel 14, valproic acid 12, carbamazepine 9,",
      "zonisamide 7, clobazam 6, eslicarbazepine acetate 6, lacosamide 2,",
      "lamotrigine 2, topiramate 2, oxcarbazepine 1, phenytoin 1 (Table 1;",
      "the second 'Valproic acid' row of Table 1 is zonisamide per Table 4)."
    ),
    notes = paste(
      "Retrospective therapeutic-drug-monitoring study. 124 plasma",
      "concentrations from 48 patients (Table S1): a trough about 30 min",
      "before the morning dose and a peak 1 h after it in every patient, plus",
      "1-2 additional troughs in 23 patients. BMI 25.01 +/- 5.24 kg/m^2; eGFR",
      "(MDRD) 111.57 +/- 19.41 mL/min/1.73 m^2. An independent validation",
      "cohort of 17 patients (ME 0.117 mg/L, RMSE 2.338 mg/L) is described in",
      "Table 1 but was not used to estimate the parameters."
    )
  )

  ini({
    # Methods 2.2: 'The absorption constant rate (ka) was fixed at 2.44 h-1 in
    # accordance to Rhee et al. [47]'.
    lka <- fixed(log(2.44)); label("Absorption rate constant ka (1/h)") # Methods 2.2, ka fixed at 2.44 1/h (Rhee et al.)
    # Table 2 'Total (n = 48)': medians of the individual least-squares
    # estimates. The implied half-life ln(2) * 41.95 / 4.24 = 6.86 h sits
    # within the Table 2 t1/2 quartiles (5.95-8.64 h; median 7.23 h).
    lcl <- fixed(log(4.24)); label("Apparent oral clearance CL/F (L/h)") # Table 2, Total, CL/F (L/h) = 4.24
    lvc <- fixed(log(41.95)); label("Apparent volume of distribution Vd/F (L)") # Table 2, Total, Vd/F (L) = 41.95

    # The Abbottbase PKS weighting and residual-error magnitude are not
    # reported (Methods 2.2).
    propSd <- fixed(0); label("Proportional residual SD; not reported (fraction)") # not reported, fixed at 0
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
