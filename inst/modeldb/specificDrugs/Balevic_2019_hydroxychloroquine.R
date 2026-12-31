Balevic_2019_hydroxychloroquine <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption and a ",
    "lag time for serum hydroxychloroquine in pregnant and postpartum women ",
    "with rheumatic diseases (Balevic 2019; Duke Autoimmunity in Pregnancy ",
    "Registry, 45 analysed subjects). Ka and Tlag are fixed from the ",
    "literature; apparent volume scales linearly with body weight (exponent ",
    "fixed to 1, reference 70 kg); exponential between-subject variability on ",
    "apparent clearance only; proportional residual error."
  )
  reference <- paste(
    "Balevic SJ, Green TP, Clowse MEB, Eudy AM, Schanberg LE, Cohen-Wolkowiez M.",
    "Pharmacokinetics of Hydroxychloroquine in Pregnancies with Rheumatic Diseases.",
    "Clin Pharmacokinet. 2019;58(4):525-533. doi:10.1007/s40262-018-0712-z"
  )
  vignette <- "Balevic_2019_hydroxychloroquine"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Actual weight recorded at each clinic visit (Methods, 'Drug dosing, ",
        "sample collection, and data collection'), so time-varying over ",
        "pregnancy and postpartum. Enters V/F as (WT/70)^dVdWT with dVdWT ",
        "fixed to 1 (Eq. 3; Table 1 model 3; Table 2)."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    DIS_SLE = list(
      description = "Systemic lupus erythematosus (1) vs other rheumatic disease (0)",
      units = "(binary)",
      type = "binary",
      notes = "Tested univariately ('disease (SLE vs. other)'); not significant at p < 0.01 (Methods; Results). 56% of subjects had SLE."
    ),
    RACE_WHITE = list(
      description = "White race (1) vs other (0)",
      units = "(binary)",
      type = "binary",
      notes = "Tested univariately ('race (white vs. other)'); not retained. 64% of subjects were white."
    ),
    AGE = list(
      description = "Maternal age",
      units = "years",
      type = "continuous",
      notes = "Tested univariately; not retained. Median 31 years (IQR 29-35)."
    ),
    EGA = list(
      description = "Maternal gestational age (time since the last menstrual period)",
      units = "weeks",
      type = "continuous",
      notes = "The paper calls this postmenstrual age (PMA), 'the time elapsed since the last menstrual cycle'; tested univariately and, as 'duration of gestation', in the complete model; not retained."
    ),
    PREG = list(
      description = "Pregnancy status (1 = pregnant, 0 = postpartum)",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a categorical covariate in the complete PK model (Methods, 'Pregnancy and postpartum comparisons'); not retained. The pregnancy vs postpartum contrast was instead reported from separate per-period fits as EBE summaries (Table 3)."
    ),
    TPP = list(
      description = "Time since delivery",
      units = "weeks",
      type = "continuous",
      notes = "The paper's postnatal age (PNA), 'the time elapsed since birth', read here as time since delivery for the mother; tested univariately; not retained. Postpartum visits were a median 7 weeks (IQR 5-8) after delivery."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "hydroxychloroquine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "hydroxychloroquine", units = "mg", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    n_observations = "145 serum samples from 50 enrolled women; the 5 women whose average concentration was < 100 ng/mL (presumed non-adherent) were excluded from the analysis",
    age_range = "IQR 29-35 years",
    age_median = "31 years",
    weight_range = "Not reported; BMI at the first pregnancy visit median 27.1 kg/m^2 (IQR 23.9-31.6)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 64, Other = 36),
    disease_state = paste0(
      "Pregnant and postpartum women with rheumatic disease maintained on oral ",
      "hydroxychloroquine: SLE 56%, rheumatoid / juvenile arthritis 14%, ",
      "undifferentiated connective tissue disease 10%, other 20%. Singleton ",
      "pregnancies only. Maximum creatinine 1 mg/dL in pregnancy and 1.2 mg/dL ",
      "postpartum."
    ),
    dose_range = "Standard-of-care oral hydroxychloroquine, most commonly 400 mg once daily",
    regions = "USA (Duke University, Duke Autoimmunity in Pregnancy Registry, November 2013 - December 2016)",
    assay = "Serum HPLC-MS/MS, LLOQ 10 ng/mL",
    notes = paste0(
      "Observational registry data with samples drawn at standard-of-care ",
      "visits (2-4 per subject in pregnancy and postpartum); the last dose ",
      "time was imputed as 08:00 on the visit day. 25 subjects had paired ",
      "pregnancy and postpartum samples. Phoenix NLME 7.0, FOCE-ELS."
    )
  )

  ini({
    # Methods, 'Population PK model evaluation and validation': Ka and Tlag
    # were assumed from the literature (refs 11, 12), not estimated.
    lka <- fixed(log(1.15)); label("Absorption rate constant (1/h)") # Methods; Table 2 'Ka* (1/hr)' = 1.15, fixed
    ltlag <- fixed(log(0.39)); label("Absorption lag time (h)") # Methods 'Tlag ... to be 0.39 hr'; Eq. 5, fixed
    lcl <- log(51); label("Apparent clearance CL/F (L/h)") # Table 2 'CL/F (L/hr)' = 51 (RSE 8%)
    lvc <- log(1850); label("Apparent volume of distribution V/F for a 70 kg woman (L)") # Table 2 'V/F (L/70kg)' = 1850 (RSE 53%)
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V/F (unitless)") # Table 2 'dVdWT*' = 1, fixed; Table 1 model 3

    # Table 2 'BSV CL (% CV)' = 44; omega^2 = log(1 + 0.44^2). Only CL/F
    # carries a random effect in the final model (Table 1 model 7).
    etalcl ~ 0.17696

    # Table 2 'Residual error (%)' = 0.37, a proportional SD expressed as a
    # fraction (37%); a literal 0.37% is implausible against a 9.46% assay CV.
    propSd <- 0.37; label("Proportional residual error (fraction)") # Table 2 'Residual error (%)' = 0.37 (RSE 11%)
  })

  model({
    # Eqs. 2-5
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg, volume in L: mg/L x 1000 = ng/mL, the assay unit.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
