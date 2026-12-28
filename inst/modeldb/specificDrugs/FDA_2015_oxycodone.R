FDA_2015_oxycodone <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and",
    "elimination for oral oxycodone in pediatric patients (birth to 16 years)",
    "and adults, fitted by the sponsor (Purdue Pharma) to 8 pooled studies and",
    "reported in the FDA Clinical Pharmacology review of the OxyContin",
    "pediatric efficacy supplement (NDA 022272 S-027). Four oral formulations",
    "carry their own absorption rate, relative bioavailability and combined",
    "additive plus proportional residual error: immediate-release liquid,",
    "immediate-release solid, original OxyContin (OC; parallel fast and slow",
    "first-order absorption from two depots split by a fast fraction) and",
    "reformulated OxyContin (ORF; reference, F = 1). CL/F and V/F scale",
    "allometrically with body weight (fixed exponents 0.75 and 1, reference",
    "70 kg); CL/F is further reduced in infants below 1 month and from 1",
    "month to 1 year of age."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology, Division of Clinical",
    "Pharmacology II. NDA 022272 S-027 (OxyContin, oxycodone hydrochloride",
    "extended-release tablets 10-80 mg; Purdue Pharma LP), Pediatric Efficacy",
    "Supplement, Clinical Pharmacology Review (BPCA), submission dates",
    "2014-12-10, 2015-05-11 and 2015-05-14; review signed 2015-05-15",
    "(reviewers Srikanth C. Nallani, Kevin Krudys, Yun Xu). Section 3.2.2",
    "'Population PK Analysis of OxyContin and Immediate Release Oxycodone',",
    "reproducing Equation 10 (PDF p. 50) and Table 10 (PDF p. 51) of the",
    "sponsor's 'Report on Population Pharmacokinetic Modeling of Oxycodone in",
    "Pediatric and Adult subjects'. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/22272%20%20oxycodone%20clinpharm%20bpca.pdf"
  )
  vignette <- "FDA_2015_oxycodone"
  # Doses in mg and V/F in L give central / vc in mg/L; the * 1000 in model()
  # converts to ng/mL, the unit of the additive residual SDs in Table 10.
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Every oral dose is given as two records carrying the FULL nominal dose, one
  # into `depot` and one into `depot2`; f() then routes it. For OC, f(depot) =
  # F_OC * Fast_OC and f(depot2) = F_OC * (1 - Fast_OC) (Equation 10). For the
  # three single-route formulations f(depot2) = 0, so the depot2 record adds
  # nothing and a single `depot` record is equivalent.
  dosing <- c("depot", "depot2")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling of CL/F (fixed exponent 0.75) and V/F (fixed exponent",
        "1.0) with reference weight 70 kg (Equation 10; Table 10 'Model'",
        "column). Observed range 2.4-112 kg."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to form the two age-band indicators of Equation 10:",
        "CAGE1 = 1 if age < 1 month, CAGE2 = 1 if 1 month <= age < 1 year.",
        "1 month is taken as 1/12 year. Ages >= 1 year are the reference band",
        "(no age effect)."
      ),
      source_name = "CAGE1 / CAGE2 (derived from age)"
    ),
    FORM_OXYCODONE_IRLIQUID = list(
      description = "Immediate-release oral oxycodone liquid formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another formulation; all three FORM_OXYCODONE_* = 0 is reformulated OxyContin, ORF)",
      notes = "Selects Ka,IR liquid, F_IR liquid and the IR-liquid residual error (Equation 10).",
      source_name = "IR liquid"
    ),
    FORM_OXYCODONE_IRSOLID = list(
      description = "Immediate-release oral oxycodone solid (tablet or capsule) formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another formulation; all three FORM_OXYCODONE_* = 0 is reformulated OxyContin, ORF)",
      notes = "Selects Ka,IR solid, F_IR solid and the IR-solid residual error (Equation 10).",
      source_name = "IR solid"
    ),
    FORM_OXYCODONE_OC = list(
      description = "Original OxyContin extended-release tablet formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (another formulation; all three FORM_OXYCODONE_* = 0 is reformulated OxyContin, ORF)",
      notes = paste(
        "Selects the parallel fast/slow first-order absorption, F_OC, Fast_OC",
        "and the OC residual error (Equation 10)."
      ),
      source_name = "OC"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "oxycodone", units = "mg", specimen = "administration site", verified = TRUE),
    depot2 = list(analyte = "oxycodone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "oxycodone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 370L,
    n_studies = 8L,
    n_observations = 5567L,
    studies = paste(
      "OC960602 (IR solid, OC; n = 13), OTR1005 (OC, ORF; n = 92), OTR1020",
      "(ORF; n = 30), OTR1502 (ORF; n = 23), OTR3001 (ORF; n = 99), OXP1005",
      "(IR liquid; n = 59), OXP3003 (IR liquid; n = 44), OXP3004 (IR solid,",
      "OC; n = 10)"
    ),
    age_range = "birth to 49 years (pediatric 0-16 years; adults 18-49 years)",
    weight_range = "2.4-112 kg",
    sex_female_pct = 46.5,
    disease_state = paste(
      "Pediatric patients needing opioid analgesia (most already receiving",
      "opioids, i.e. opioid tolerant) and adult subjects in Phase 1 OxyContin",
      "studies"
    ),
    dose_range = paste(
      "IR liquid 0.05-0.2 mg/kg; IR solid and OC 5-30 mg; ORF 10-80 mg",
      "(single and multiple doses)"
    ),
    regions = "not reported",
    notes = paste(
      "255 pediatric patients (< 18 years), of whom 184 were 6-16 years old",
      "(43 aged > 6 to < 12 and 141 aged 12-16). Study-level ranges are in the",
      "review's 'Studies included in final population pharmacokinetic",
      "analysis' table (sponsor report Table 1); sex_female_pct is the",
      "subject-weighted mean of that table's per-study % male. Weight and age",
      "correlated (r = 0.76)."
    )
  )

  ini({
    # Structural parameters at the reference covariates (70 kg, age >= 1 year, ORF)
    lcl <- log(88.2); label("Apparent clearance CL/F at 70 kg, age >= 1 year (L/h)") # Table 10 theta1 = 88.2 L/hr (RSE 2.65%)
    lvc <- log(554); label("Apparent volume of distribution V/F at 70 kg (L)") # Table 10 theta2 = 554 L (RSE 3.91%)

    # Formulation-specific absorption rate constants
    lka_irliquid <- log(0.972); label("Absorption rate constant, IR liquid (1/h)") # Table 10 theta3 = 0.972 hr-1 (RSE 6.11%)
    lka_irsolid <- log(1.54); label("Absorption rate constant, IR solid (1/h)") # Table 10 theta4 = 1.54 hr-1 (RSE 9.83%)
    lka_fast <- log(0.954); label("Fast-route absorption rate constant of original OxyContin (1/h)") # Table 10 theta5 Ka,OC fast = 0.954 hr-1 (RSE 12.4%)
    lka_slow <- log(0.156); label("Slow-route absorption rate constant of original OxyContin (1/h)") # Table 10 theta6 Ka,OC slow = 0.156 hr-1 (RSE 5.39%)
    lka_orf <- log(0.358); label("Absorption rate constant, reformulated OxyContin (1/h)") # Table 10 theta7 = 0.358 hr-1 (RSE 5%)

    # Formulation-specific relative bioavailability (ORF = reference)
    lfdepot_irliquid <- log(0.863); label("Relative bioavailability, IR liquid vs ORF (fraction)") # Table 10 theta8 = 0.863 (RSE 5.13%)
    lfdepot_irsolid <- log(1.08); label("Relative bioavailability, IR solid vs ORF (fraction)") # Table 10 theta9 = 1.08 (RSE 4.76%)
    lfdepot_oc <- log(1.08); label("Relative bioavailability, original OxyContin vs ORF (fraction)") # Table 10 theta10 = 1.08 (RSE 0.679%)
    lfdepot_orf <- fixed(log(1)); label("Relative bioavailability, reformulated OxyContin (reference) (fraction)") # Table 10 theta12 = 1 FIXED
    logitfrel <- logit(0.595); label("Logit of the fraction of the OC dose absorbed by the fast route (unitless)") # Table 10 theta11 Fast_OC = 0.595 (RSE 2.41%)

    # Covariate effects (Equation 10)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Equation 10 / Table 10: (WT/70)^0.75
    cov_wt_vc <- fixed(1.0); label("Allometric exponent of body weight on V/F (unitless)") # Equation 10 / Table 10: (WT/70)^1.0
    cov_age_lt1mo_cl <- 0.493; label("CL/F multiplier for age < 1 month (unitless)") # Table 10 theta13 AGE<1 month = 0.493 (RSE 17.3%)
    cov_age_1mo_1y_cl <- 0.612; label("CL/F multiplier for age 1 month to < 1 year (unitless)") # Table 10 theta14 AGE1 month-1 year = 0.612 (RSE 7.89%)

    # IIV (variances; Table 10 %CV = 100 * sqrt(omega^2))
    etalcl + etalvc ~ c(0.145, 0.0654, 0.15) # Table 10 Omega 1.1 = 0.145 (38.1%), Omega 2.1 = 0.0654 (corr 0.44), Omega 2.2 = 0.15 (38.7%)
    etalka_fast ~ 0.671 # Table 10 Omega 3.3 Ka,OC fast = 0.671 (81.9%)
    etalka_slow ~ 0.119 # Table 10 Omega 4.4 Ka,OC slow = 0.119 (34.5%)
    etalka_orf ~ 0.14 # Table 10 Omega 5.5 Ka,ORF = 0.14 (37.4%)

    # Residual error by formulation (Table 10 prints variances; SD = sqrt)
    propSd_Cc_irliquid <- sqrt(0.147); label("Proportional residual SD, IR liquid (fraction)") # Table 10 sigma2 prop IR liquid = 0.147 (%CV = 38.3)
    addSd_Cc_irliquid <- sqrt(0.848); label("Additive residual SD, IR liquid (ng/mL)") # Table 10 sigma2 add IR liquid = 0.848 (SD = 0.92 ng/mL)
    propSd_Cc_irsolid <- sqrt(0.301); label("Proportional residual SD, IR solid (fraction)") # Table 10 sigma2 prop IR solid = 0.301 (%CV = 54.9)
    addSd_Cc_irsolid <- sqrt(0.851); label("Additive residual SD, IR solid (ng/mL)") # Table 10 sigma2 add IR solid = 0.851 (SD = 0.92 ng/mL)
    propSd_Cc_oc <- sqrt(0.0522); label("Proportional residual SD, original OxyContin (fraction)") # Table 10 sigma2 prop OC = 0.0522 (%CV = 22.8)
    addSd_Cc_oc <- sqrt(0.00828); label("Additive residual SD, original OxyContin (ng/mL)") # Table 10 sigma2 add OC = 0.00828 (SD = 0.09 ng/mL)
    propSd_Cc_orf <- sqrt(0.0822); label("Proportional residual SD, reformulated OxyContin (fraction)") # Table 10 sigma2 prop ORF = 0.0822 (%CV = 28.7)
    addSd_Cc_orf <- sqrt(0.0287); label("Additive residual SD, reformulated OxyContin (ng/mL)") # Table 10 sigma2 add ORF = 0.0287 (SD = 0.17 ng/mL)
  })

  model({
    # Formulation indicators; ORF is the reference (all three indicators 0)
    form_orf <- 1 - FORM_OXYCODONE_IRLIQUID - FORM_OXYCODONE_IRSOLID - FORM_OXYCODONE_OC

    # Age bands of Equation 10 (CAGE1, CAGE2); AGE in years
    cage1 <- 0
    cage2 <- 0
    if (AGE < 1 / 12) {
      cage1 <- 1
    }
    if (AGE >= 1 / 12 && AGE < 1) {
      cage2 <- 1
    }

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * cov_age_lt1mo_cl^cage1 * cov_age_1mo_1y_cl^cage2
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    # Absorption: IR liquid, IR solid and ORF use one depot; OC splits its
    # dose between depot (fast route) and depot2 (slow route).
    ka_irliquid <- exp(lka_irliquid)
    ka_irsolid <- exp(lka_irsolid)
    ka_fast <- exp(lka_fast + etalka_fast)
    ka_slow <- exp(lka_slow + etalka_slow)
    ka_orf <- exp(lka_orf + etalka_orf)
    ka <- ka_irliquid * FORM_OXYCODONE_IRLIQUID + ka_irsolid * FORM_OXYCODONE_IRSOLID +
      ka_fast * FORM_OXYCODONE_OC + ka_orf * form_orf

    frel <- expit(logitfrel)
    fdepot_irliquid <- exp(lfdepot_irliquid)
    fdepot_irsolid <- exp(lfdepot_irsolid)
    fdepot_oc <- exp(lfdepot_oc)
    fdepot_orf <- exp(lfdepot_orf)

    d/dt(depot) <- -ka * depot
    d/dt(depot2) <- -ka_slow * depot2
    d/dt(central) <- ka * depot + ka_slow * depot2 - kel * central

    f(depot) <- fdepot_irliquid * FORM_OXYCODONE_IRLIQUID + fdepot_irsolid * FORM_OXYCODONE_IRSOLID +
      fdepot_oc * frel * FORM_OXYCODONE_OC + fdepot_orf * form_orf
    f(depot2) <- fdepot_oc * (1 - frel) * FORM_OXYCODONE_OC

    propSd <- propSd_Cc_irliquid * FORM_OXYCODONE_IRLIQUID + propSd_Cc_irsolid * FORM_OXYCODONE_IRSOLID +
      propSd_Cc_oc * FORM_OXYCODONE_OC + propSd_Cc_orf * form_orf
    addSd <- addSd_Cc_irliquid * FORM_OXYCODONE_IRLIQUID + addSd_Cc_irsolid * FORM_OXYCODONE_IRSOLID +
      addSd_Cc_oc * FORM_OXYCODONE_OC + addSd_Cc_orf * form_orf

    Cc <- 1000 * central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
