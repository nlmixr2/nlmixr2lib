Chaoyang_2022_siponimod_mbma <- function() {
  description <- paste(
    "MBMA. One-compartment oral population pharmacokinetic model-based",
    "meta-analysis (MBMA) of siponimod with first-order absorption and",
    "linear elimination, fitted in NONMEM 7.4.3 (FOCE-I, ADVAN2 TRANS2) to",
    "476 aggregate (mean) plasma concentrations digitised from 28 dosage",
    "groups across 11 published clinical trials (294 healthy volunteers",
    "and 207 patients with multiple sclerosis; oral doses 0.25-20 mg).",
    "No covariates were retained in the final PPK model after backward",
    "elimination (BMI and concomitant fluconazole entered during forward",
    "inclusion but were removed on backward elimination; CYP2C9 genotype",
    "was evaluated by subgroup NCA only due to >50% missingness).",
    "Variability is BETWEEN-STUDY (inter-study variability, ISV), encoded",
    "as study-level etas (eta_study_*), so this model simulates study-arm",
    "mean plasma concentration-time profiles and is NOT suitable for",
    "individual-subject simulation."
  )
  reference <- paste(
    "Chaoyang C, Xiu D, Ran W, Lingyun M, Simiao Z, Ruoming L, Enyao Z,",
    "Ying Z, Yimin C, Zhenming L. Pharmacokinetic Characteristics of",
    "Siponimod in Healthy Volunteers and Patients With Multiple Sclerosis:",
    "Analyses of Published Clinical Trials. Front Pharmacol.",
    "2022;13:824232. doi:10.3389/fphar.2022.824232. PMID 35620290;",
    "PMCID PMC9127076. (Publisher metadata indexes Chen Chaoyang as",
    "Chaoyang C.) Structural model: Section 2.2.1, Section 3.2 Equation 5,",
    "and Supplementary Table S1; parameter estimates: Table 3."
  )
  vignette <- "Chaoyang_2022_siponimod_mbma"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "siponimod",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "siponimod",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariatesDataExcluded <- list(
    BMI = list(
      description = "Body mass index (study mean or median)",
      units = "kg/m^2",
      type = "continuous",
      notes = paste(
        "Screened in PPK forward inclusion (dOFV = -5.52, p < 0.05) but",
        "removed during backward elimination (threshold dOFV > 6.63,",
        "p < 0.01; Section 3.2). Evaluated by subgroup NCA in Table 4",
        "(BMI < 28 vs >= 28 kg/m^2)."
      )
    ),
    CONMED_FLUCONAZOLE = list(
      description = "Concomitant fluconazole co-administration indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in PPK forward inclusion (dOFV = -5.84, p < 0.05; 14",
        "participants in Study 9, Gardin et al. 2019b) but removed during",
        "backward elimination (Section 3.2). Evaluated by subgroup NCA in",
        "Table 4 (~0.5x CL/F, ~1.3x AUC0-inf/D)."
      )
    ),
    AGE = list(
      description = "Age (study mean or median)",
      units = "y",
      type = "continuous",
      notes = "Screened in PPK covariate analysis; not significant on CL/F or V/F (Section 3.2)."
    ),
    SEXF = list(
      description = "Female sex proportion/indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in PPK covariate analysis; not significant on CL/F or V/F (Section 3.2)."
    ),
    RACE_WHITE = list(
      description = "Caucasian / White race category",
      units = "(binary)",
      type = "binary",
      notes = "Screened in PPK covariate analysis; not significant on CL/F or V/F (Section 3.2)."
    ),
    DIS_HEALTHY = list(
      description = "Study population indicator (healthy volunteers vs patients with MS)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in PPK covariate analysis; not retained in the final",
        "model (Section 3.2). Post-hoc PPK predictions showed 11.85%",
        "lower weighted geometric mean CL/F in MS patients (2.98 L/h) vs",
        "healthy volunteers (3.39 L/h) (Table 4)."
      )
    ),
    CYP2C9_S1_COUNT = list(
      description = "CYP2C9*1 allele count (CYP2C9 genotype polymorphism)",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Excluded from PPK covariate testing because missingness exceeded",
        "50% across the MBMA database (reported in 4 of 11 studies,",
        "n = 88; Section 2.2.2 and Discussion). Evaluated by subgroup NCA",
        "in Table 4."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 501L,
    n_studies = 11L,
    n_dosage_groups = 28L,
    n_concentrations = 476L,
    age_range = "study means 31.1-54.9 years (reported subject ranges 18.0-55.0 years)",
    bmi_range = "study means 24.0-29.5 kg/m^2 across 7 reporting studies (NR in 4 studies)",
    sex_female_pct = 39.6,
    race_ethnicity = c(White = 85.4, Other = 14.6),
    disease_state = "Healthy volunteers (n = 294 across 10 studies) and patients with multiple sclerosis (n = 207 in 1 study)",
    dose_range = "0.25-10 mg single oral dose; 0.25-20 mg once-daily multiple oral doses (escalation and titration regimens up to 6 months)",
    regions = "International (published clinical trials indexed in PubMed, Embase, Cochrane Library, and ClinicalTrials.gov through March 2021)",
    genotypes = paste(
      "Reported in 4 studies (n = 88): CYP2C9*1/*1 52.3%, *1/*2 19.3%,",
      "*1/*3 14.8%, *2/*3 6.8%, *3/*3 6.8% (Section 3.1, Table 2)."
    ),
    co_medication = "Fluconazole co-administered in 14 healthy participants (Study 9, Gardin et al. 2019b); rifampicin and itraconazole arms without washout excluded.",
    notes = paste(
      "Model-based meta-analysis (MBMA) fitted to 476 digitised study-arm",
      "mean plasma concentrations from 28 dosage groups across 11 trials",
      "(Tables 1 and 2). Enrolled counts in Table 2 total 297 healthy",
      "volunteers (3 discontinued -> 294 analyzed) and 235 MS patients",
      "(28 discontinued -> 207 analyzed). Sex reported in 10 of 11 studies",
      "(n = 495): 88.8% male (11.2% female) in healthy-volunteer studies",
      "and 71.0% female in the MS study (overall 196/495 = 39.6% female).",
      "Race reported in 9 studies (n = 260): 85.4% Caucasian, 14.6% other."
    )
  )

  ini({
    # Structural PK parameters (Table 3, Section 3.2 Equation 5; ADVAN2 TRANS2)
    lcl <- log(3.17)
    label("Apparent oral clearance CL/F (L/h)") # Table 3 'CL/F (L/h)' = 3.17 (RSE 5.80%; bootstrap median 3.19, 95% CI 2.83-3.51)

    lvc <- log(112.70)
    label("Apparent central volume of distribution V/F (L)") # Table 3 'V/F (L)' = 112.70 (RSE 5.20%; bootstrap median 113.00, 95% CI 102.00-125.00)

    lka <- log(0.38)
    label("First-order absorption rate constant Ka (1/h)") # Table 3 'Ka (h-1)' = 0.38 (RSE 9.10%; bootstrap median 0.38, 95% CI 0.31-0.44)

    # Inter-study variability (ISV; Equation 1, Table 3; exponential, diagonal).
    # Table 3 reports ISV as CV%; converted to log-normal variance via
    # omega^2 = log(CV^2 + 1). Named eta_study_* to distinguish between-study
    # variability from popPK between-subject variability.
    eta_study_lcl ~ 0.080376 # Table 3 ISV 'CL/F (%)' = 28.93% (RSE 27.95%, shrinkage 5.25%); log(0.2893^2 + 1)
    eta_study_lvc ~ 0.052822 # Table 3 ISV 'V/F (%)' = 23.29% (RSE 28.25%, shrinkage 23.66%); log(0.2329^2 + 1)
    eta_study_lka ~ 0.049300 # Table 3 ISV 'Ka (%)' = 22.48% (RSE 47.60%, shrinkage 44.11%); log(0.2248^2 + 1)

    # Residual variability (RV; Equation 2, Table 3; combined proportional + additive)
    propSd <- 0.244
    label("Proportional residual error SD (fraction)") # Table 3 RV 'Proportional error (%)' = 24.40% (RSE 21.00%, shrinkage 4.79%)

    addSd <- 0.13
    label("Additive residual error SD (ng/mL)") # Table 3 RV 'Additive error (ng/ml)' = 0.13 ng/mL (RSE 22.20%, shrinkage 4.79%)
  })

  model({
    # Study-level PK parameters (Section 2.2.1 Equation 1, Section 3.2 Equation 5)
    cl <- exp(lcl + eta_study_lcl)
    vc <- exp(lvc + eta_study_lvc)
    ka <- exp(lka + eta_study_lka)

    # Micro-constant
    kel <- cl / vc

    # One-compartment oral ODE system (NONMEM ADVAN2 TRANS2; Section 2.2.1)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # Observation and combined error model (Equation 2).
    # Doses are in mg and V/F in L, so central/vc is mg/L (= ug/mL);
    # multiplying by 1000 yields ng/mL (Table 3 additive error, Figures 1-2).
    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
