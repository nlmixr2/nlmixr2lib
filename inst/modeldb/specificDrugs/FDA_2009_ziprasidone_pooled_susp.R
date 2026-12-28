FDA_2009_ziprasidone_pooled_susp <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "linear elimination for oral ziprasidone capsules and oral suspension in",
    "children, adolescents and adults, fitted by the sponsor (Pfizer) in",
    "NONMEM as the oral-suspension extension of the retrospective pooled",
    "analysis (adult suspension study A1281037 added; 496 subjects, 2199",
    "concentrations) and applied by the sponsor (MAXEVAL=0 post hoc) to the",
    "pediatric oral-suspension study A1281123; reviewed in the FDA Clinical",
    "Pharmacology review of the NDA 20-825 pediatric supplement (2009).",
    "CL/F is a power function of body weight (70 kg, exponent 0.46) and age",
    "(50 years, exponent 0.0747). The capsule ka is a power function of age",
    "(exponent -0.253); the suspension has its own ka (0.109 1/h), and the",
    "printed equations give the lag time and the bioavailability as",
    "theta^FORMULATION, so the suspension has a 1.41 h lag and a relative",
    "bioavailability of 0.889 while the capsule has a lag of 1 h (theta^0)",
    "and F = 1. The review prints only the typical values of this fit: the",
    "between-subject variances on CL/F, V/F and the capsule ka and the",
    "residual error are carried from the sponsor's capsule-only pooled fit",
    "(FDA_2009_ziprasidone_pooled.R), and the suspension-ka eta of the",
    "printed equations has no reported variance and is omitted.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology /",
    "Biopharmaceutics Review (with Pharmacometric review) of Geodon",
    "(ziprasidone) capsules, NDA 20-825 SE5-032 pediatric supplement (bipolar",
    "I disorder, children and adolescents 10-17 years), sponsor Pfizer,",
    "submitted October 21, 2008; reviewer Andre Jackson, pharmacometrics",
    "secondary reviewer Hao Zhu; signed April 6-8, 2009. Drugs@FDA",
    "application NDA020825 (original approval February 5, 2001). Study",
    "1281123 section, PDF p. 30 (equations and Table 3 'Ziprasidone Best",
    "Pharmacokinetic Model Parameters for Capsule and Oral Suspension'),",
    "repeated in Section 3.2 as Table 1 (PDF pp. 54-55; sponsor supplemental",
    "report A1281123 p. 1515); variances from Section 3.3 Table 2, PDF p. 60.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020825_Ziprasidone_Clinpharm_PREA.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_ziprasidone"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot")

  compartmentData <- list(
    depot = list(
      analyte = "ziprasidone",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ziprasidone",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL/F, (WT/70)^0.46 (review PDF p. 30 equation, Table 3 T2).",
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on CL/F, (AGE/50)^0.0747, and on the capsule ka,",
        "(AGE/50)^-0.253 (review PDF p. 30 equations, Table 3 T3 and T6). The",
        "suspension ka has no age effect."
      ),
      source_name = "AGE"
    ),
    FORM_ZIPRASIDONE_SUSP = list(
      description = "Ziprasidone oral suspension indicator (1 = oral suspension, 0 = capsule)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Selects the suspension ka and enters the lag time and relative",
        "bioavailability as theta^FORMULATION (review PDF p. 30: 'Formulation'",
        "was set to 0 for the capsule and 1 for the oral suspension)."
      ),
      source_name = "Formulation"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 496L,
    n_studies = 7L,
    age_range = "7-82 years (pooled database)",
    disease_state = paste(
      "Children and adolescents with Tourette's syndrome or chronic tic",
      "disorder (128-044, 128-122), adults with schizophrenia (128-109,",
      "128-114, 128-115, 128-303) and adults in the oral-suspension Phase 1",
      "study A1281037."
    ),
    dose_range = "Ziprasidone capsules and oral suspension (study regimens as in the capsule-only pooled analysis plus A1281037).",
    regions = "Multinational (Pfizer studies)",
    notes = paste(
      "Review PDF p. 58: 'Final database for the evaluation of oral",
      "suspension formulation of 496 subject contributing 2199",
      "concentration-time samples'. The model was then applied without",
      "re-estimation to study A1281123 (children and adolescents 10-17",
      "years with bipolar I disorder, oral suspension 10-80 mg BID; 63",
      "treated, PDF pp. 26-29)."
    )
  )

  ini({
    # Review PDF p. 30, Table 3 'Ziprasidone Best Pharmacokinetic Model
    # Parameters for Capsule and Oral Suspension' (population means only).
    lcl <- log(49.3)
    label("Apparent clearance CL/F at 70 kg and 50 years (L/h)") # Table 3 T1 'CL/F (L/h)' 49.3
    lvc <- log(68.1)
    label("Apparent volume of distribution V/F (L)") # Table 3 T4 'V/F (L)' 68.1
    lka <- log(0.065)
    label("First-order absorption rate constant of the capsule at 50 years (1/h)") # Table 3 T5 'Ka Capsule (h-1)' 0.065
    lka_susp <- log(0.109)
    label("First-order absorption rate constant of the oral suspension (1/h)") # Table 3 T7 'Ka Oral Suspension (h-1)' 0.109
    ltlag <- log(1.41)
    label("Lag-time base theta8; lag = theta8^FORMULATION (h)") # Table 3 T8 'ALAG1 Oral Suspension (h)' 1.41
    lfdepot <- log(0.889)
    label("Bioavailability base theta9 of the suspension relative to capsule; F = theta9^FORMULATION (fraction)") # Table 3 T9 'F1 Oral Suspension (%BA)' 0.889

    cov_wt_cl <- 0.46
    label("Power exponent of body weight on CL/F (unitless)") # Table 3 T2 'Effect of Weight' 0.46
    cov_age_cl <- 0.0747
    label("Power exponent of age on CL/F (unitless)") # Table 3 T3 'Effect of Age' 0.0747
    cov_age_ka <- -0.253
    label("Power exponent of age on the capsule ka (unitless)") # Table 3 T6 'Effect of age' -0.253

    # Variances not printed for this fit (Table 3 has no IIV column and
    # blank residual-error cells); carried from the capsule-only pooled fit,
    # Section 3.3 Table 2, PDF p. 60, variance = (CV/100)^2.
    etalcl ~ 0.337^2 # carried: Section 3.3 Table 2 CL/F 33.7 %CV
    etalvc ~ 0.349^2 # carried: Section 3.3 Table 2 V/F 34.9 %CV
    etalka ~ 0.526^2 # carried: Section 3.3 Table 2 KA 52.6 %CV

    propSd <- 0.495
    label("Proportional (CCV) residual error SD (fraction)") # carried: Section 3.3 Table 2 CCV 49.5 %CV
    addSd <- 7.65
    label("Additive residual error SD (ng/mL)") # carried: Section 3.3 Table 2 Additive 7.65 ug/L
  })

  model({
    # Review PDF p. 30 equations:
    # CL/F = theta1*(WT/70)^theta4*(AGE/50)^theta5*exp(eta1)  [T1-T3]
    # V2/F = theta2*exp(eta2)                                 [T4]
    # Ka = theta3*(AGE/50)^theta6*exp(eta3)                   [capsule, T5-T6]
    # Ka_OralSuspension = theta7*exp(eta4)                    [T7]
    # ALAG1 = theta8^Formulation; F1 = theta9^Formulation     [T8, T9]
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (AGE / 50)^cov_age_cl
    vc <- exp(lvc + etalvc)
    ka_capsule <- exp(lka + etalka) * (AGE / 50)^cov_age_ka
    ka_susp <- exp(lka_susp)
    ka <- ka_capsule * (1 - FORM_ZIPRASIDONE_SUSP) + ka_susp * FORM_ZIPRASIDONE_SUSP
    tlag <- exp(ltlag * FORM_ZIPRASIDONE_SUSP)
    fdepot <- exp(lfdepot * FORM_ZIPRASIDONE_SUSP)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    alag(depot) <- tlag
    f(depot) <- fdepot

    # Dose in mg, volume in L -> mg/L; x 1000 gives ng/mL (= ug/L).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd) + combined2()
  })
}
