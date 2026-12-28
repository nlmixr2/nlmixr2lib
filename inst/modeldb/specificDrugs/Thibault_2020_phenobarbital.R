Thibault_2020_phenobarbital <- function() {
  description <- paste(
    "One-compartment IV population PK model for phenobarbital in neonates",
    "following congenital heart surgery (Thibault 2020, n = 37, 159 plasma",
    "samples, 32% on ECMO). Fixed allometric body-weight scaling referenced to",
    "3.2 kg (exponents 0.75 on CL and 1 on V), power effect of postnatal age",
    "(1-indexed day of life, (PNA_days + 1) / 6, exponent 0.25) on CL, and",
    "ECMO support (1.21-fold) and serum albumin (power exponent -0.43,",
    "referenced to 2.5 g/dL) on V. Exponential IIV on CL and V; proportional",
    "residual error."
  )
  reference <- paste(
    "Thibault C, Massey SL, Naim MY, Abend NS, Zuppa AF.",
    "Population Pharmacokinetics of IV Phenobarbital in Neonates After",
    "Congenital Heart Surgery.",
    "Pediatr Crit Care Med. 2020;21(8):e557-e565.",
    "doi:10.1097/PCC.0000000000002341. PMID:32224827. PMCID:PMC7416482."
  )
  vignette <- "Thibault_2020_phenobarbital"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "phenobarbital", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fixed allometric scaling referenced to the cohort median weight of",
        "3.2 kg (Table 1: median 3.2 kg, range 1.3-3.8 kg), with fixed",
        "exponents of 0.75 on CL and 1 on V (Methods, 'PK Analysis'; Table 3).",
        "Although the Table 3 footnote display equation for V omits the",
        "(WT/3.2) factor, the Abstract, Methods, Table 3 row label",
        "'V (mL/3.2kg)', Results prose ('3050 mL for a typical 3.2kg neonate'),",
        "Discussion weight-normalised comparison (3050 * 1.21 / 3.2 = 1153",
        "mL/kg), and Figure 2 simulations in a 3 kg neonate all confirm linear",
        "body-weight scaling on V."
      ),
      source_name = "WT"
    ),
    PNA = list(
      description = "Postnatal age (time-varying)",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical PNA is supplied in months and converted to days inside",
        "model() via pna_days <- PNA * 30.4375 (1 month = 30.4375 days).",
        "Table 1 cohort median is 5 days (range 0-26 days). Table 3 Footnote 1",
        "states the typical CL (14.4 mL/h) is for a 5-day-old neonate while",
        "the Table 3 equation prints (PNA/6)^0.25. Adding 1 day to postnatal",
        "age, ((pna_days + 1) / 6)^0.25, avoids 0^0.25 at birth (PNA = 0 days)",
        "and reproduces every numerical checkpoint in Results exactly: 9.2",
        "(9.201), 14.4 (14.400), 16.8 (16.756), and 19.7 (19.696) mL/h at",
        "PNA = 0, 5, 10, and 20 days (114.1% increase from day 0 to day 20,",
        "matching the reported 114%), as well as the downward concentration",
        "drift over 20 days in Figure 3."
      ),
      source_name = "PNA"
    ),
    ECMO_STATUS = list(
      description = "Extracorporeal membrane oxygenation support indicator (1 = on ECMO, 0 = not on ECMO)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on ECMO)",
      notes = paste(
        "Dichotomous covariate (Methods, 'PK Analysis'); 12 of 37 neonates",
        "(32.4%) received ECMO support during PK sampling (8 sampled only on",
        "ECMO [33 samples], 4 sampled both on ECMO [13 samples] and post-ECMO",
        "[13 samples]; Table 2). Time-varying within subject when a patient",
        "transitions on or off ECMO. Multiplies V by cov_ecmo_status_vc = 1.21",
        "(Table 3 point estimate and V equation; 3050 * 1.21 / 3.2 = 1153",
        "mL/kg in Discussion). Results prose quotes '22%', matching the",
        "bootstrap median of 1.22."
      ),
      source_name = "ECMO"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Canonical ALB is supplied in SI units (g/L) and converted inline to",
        "US-convention g/dL via alb_gdL <- ALB * 0.1 before forming the power",
        "ratio (alb_gdL / 2.5)^cov_alb_vc. Thibault 2020 prints 'mg/dL' for",
        "albumin throughout (Table 1 median 2.5, range 1.6-3.7; simulations",
        "at 2.5, 3.0, and 3.5), which is a publication unit typo for g/dL",
        "(25 g/L median, range 16-37 g/L in SI units). Normalising albumin",
        "from 25 to 35 g/L (2.5 to 3.5 g/dL) changes V by (3.5/2.5)^(-0.43)",
        "= 0.865 (-13.5%, matching the reported 13% decrease in Results)."
      ),
      source_name = "ALB"
    )
  )

  covariatesDataExcluded <- list(
    PAGE = list(
      description = "Postmenstrual age (postnatal age + gestational age)",
      units = "weeks",
      type = "continuous",
      notes = paste(
        "Evaluated on CL both as a continuous power covariate and via a",
        "sigmoid maturation (Hill) model with estimated and literature-fixed",
        "Hill/TM50 parameters (Methods, 'PK Analysis'); not retained because",
        "postnatal age produced a better fit (Discussion). Table 1 cohort",
        "median 39 2/7 weeks (range 28 2/7 to 42 6/7 weeks)."
      )
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Evaluated in stepwise covariate modelling (Methods, 'PK Analysis');",
        "did not reach statistical significance (Results). Table 1 cohort",
        "median 0.6 mg/dL (range 0.2-2.1 mg/dL)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 37L,
    n_studies = 1L,
    n_samples = 159L,
    age_range = "Postnatal age 0-26 days (median 5 days); postmenstrual age 28 2/7 to 42 6/7 weeks (median 39 2/7 weeks)",
    age_median = "5 days PNA (39 2/7 weeks PMA)",
    weight_range = "1.3-3.8 kg",
    weight_median = "3.2 kg",
    height_range = "33-56 cm (median 49 cm)",
    disease_state = paste(
      "Neonates (<= 30 days of age, corrected gestational age <= 44 weeks)",
      "receiving IV phenobarbital following congenital heart surgery in the",
      "Cardiac ICU; 20/37 (54.1%) single ventricle physiology, 28/37 (75.7%)",
      "deep hypothermic circulatory arrest (median DHCA time 40 min, range",
      "18-104 min), median CPB time 48 min (range 34-179 min), 12/37 (32.4%)",
      "on ECMO, 2/37 (5.4%) on RRT (1 CVVHDF, 1 peritoneal dialysis)."
    ),
    dose_range = paste(
      "Median 3 (range 1-11) initial IV loading doses of 10 mg/kg (range",
      "2.4-28.9 mg/kg; total initial loading 30.6 mg/kg, range 4.8-70 mg/kg)",
      "followed by maintenance doses of median 2.44 mg/kg (range 1-10.2",
      "mg/kg) every 12-24 h; median IV treatment duration 8.2 days (range",
      "0.2-51.5 days)."
    ),
    regions = "United States (single-center retrospective study, Cardiac ICU, Children's Hospital of Philadelphia, June 2012 - October 2018)",
    renal_function = "Serum creatinine median 0.6 mg/dL (range 0.2-2.1 mg/dL); 2/37 (5.4%) on RRT (not tested as covariate because <10% prevalence).",
    hepatic_function = "ALT median 32 U/L (range 14-404 U/L); serum albumin median 2.5 g/dL (range 1.6-3.7 g/dL; printed as 'mg/dL' in Table 1).",
    co_medication = paste(
      "Pantoprazole 15/37 (40.5%), midazolam 8/37 (21.6%), phenytoin 1/37",
      "(2.7%), fosphenytoin 3/37 (8.1%); phenytoin/fosphenytoin not tested",
      "as covariates (<10% prevalence); midazolam and pantoprazole tested",
      "and not retained."
    ),
    notes = paste(
      "Demographics from Table 1 (N = 37 included; 1 additional neonate with",
      "massive haemorrhage and >2 L blood-product transfusion was excluded as",
      "an extreme outlier). Sex and race/ethnicity not reported. 159 TDM",
      "plasma samples (median 5, range 1-22 per patient; none BLQ). Other",
      "screened covariates not retained: postoperative day (median 3.4,",
      "range -13.8 to 52.7 days), single-ventricle physiology, CPB time,",
      "concomitant midazolam/pantoprazole, and phenobarbital treatment",
      "duration >= 7 days (autoinduction). Estimated in NONMEM 7.3.4 with",
      "FOCE-I; evaluated by 1,000-replicate bootstrap (998 converged, Table 3)",
      "and standardized VPC (Figure S2)."
    )
  )

  ini({
    # Structural parameters -- Table 3 ('Final Model' column), reference neonate:
    # WT = 3.2 kg, PNA = 5 days (1-indexed day 6), ECMO_STATUS = 0, ALB = 25 g/L (2.5 g/dL).
    lcl <- log(14.4)
    label("Clearance at WT 3.2 kg and PNA 5 days (mL/h)") # Table 3: CL = 14.4 mL/h (RSE 6.22%, 95% CI 12.6-16.2)

    lvc <- log(3050)
    label("Volume of distribution at WT 3.2 kg, without ECMO, ALB 2.5 g/dL (mL)") # Table 3: V = 3050 mL/3.2kg (RSE 4.10%, 95% CI 2810-3300)

    # Allometric weight exponents -- fixed a priori (Methods, 'PK Analysis')
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)") # Methods: 'fixed at 0.75 for clearances'; Table 3 CL equation

    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V (unitless)") # Methods: 'and 1 for volumes'; Table 3 row 'V (mL/3.2kg)'

    # Estimated covariate effects -- Table 3 ('Final Model' column)
    cov_pna_cl <- 0.25
    label("Power exponent of (PNA_days + 1) / 6 on CL (unitless)") # Table 3: 'PNA on CL' = 0.25 (RSE 19.2%, 95% CI 0.15-0.34)

    cov_ecmo_status_vc <- 1.21
    label("Multiplicative factor on V for ECMO_STATUS = 1 vs 0 (unitless)") # Table 3: 'ECMO on V' = 1.21 (RSE 8.15%, 95% CI 1.02-1.40)

    cov_alb_vc <- -0.43
    label("Power exponent of (ALB_gdL / 2.5) on V (unitless)") # Table 3: 'Albumin on V' = -0.43 (RSE 48.2%, 95% CI -0.84 to -0.02)

    # Inter-individual variability -- exponential model (Methods, 'PK Analysis').
    # Table 3 prints 2-decimal rounded variances (0.02 and 0.03) alongside 3-sig-fig
    # %CVs (13.6% and 15.8%). The Table 3 Wald 95% CIs and rounding confirm that
    # CV = sqrt(omega^2) * 100 was used on the unrounded variances (0.136^2 = 0.0185
    # rounds to 0.02; 0.158^2 = 0.0250 rounds to 0.03 and matches the lower 95% CI
    # 0.0250 * (1 - 1.96 * 0.424) = 0.0042 -> 0.004).
    etalcl ~ 0.018496 # Table 3: 'Interindividual variability on CL' 13.6% CV (variance 0.02, RSE 91.9%); 0.136^2 = 0.018496
    etalvc ~ 0.024964 # Table 3: 'Interindividual variability on V' 15.8% CV (variance 0.03, RSE 42.4%); 0.158^2 = 0.024964

    # Residual error -- proportional model (Results and Table 3 Footnote 2).
    # Table 3 reports variance 0.03 (RSE 24.6%, 95% CI 0.01-0.04) and CV 15.9%
    # (0.159^2 = 0.0253 rounds to 0.03); nlmixr2 prop() takes the fractional SD.
    propSd <- 0.159
    label("Proportional residual error (fraction)") # Table 3: 'Residual variability' 15.9% CV (variance 0.03, RSE 24.6%)
  })

  model({
    # Unit conversions from canonical covariate units to source-equation units
    pna_days <- PNA * 30.4375 # canonical PNA in months -> days
    alb_gdL  <- ALB * 0.1     # canonical ALB in g/L -> g/dL (paper prints 'mg/dL')

    # Individual PK parameters (mL/h and mL).
    # PNA uses (pna_days + 1) / 6 so PNA = 5 days gives ratio 1 (CL = 14.4 mL/h)
    # and PNA = 0 days gives 9.2 mL/h, matching Results prose and Table 3.
    cl <- exp(lcl + etalcl) * (WT / 3.2)^cov_wt_cl * ((pna_days + 1) / 6)^cov_pna_cl
    vc <- exp(lvc + etalvc) * (WT / 3.2)^cov_wt_vc * (cov_ecmo_status_vc^ECMO_STATUS) * (alb_gdL / 2.5)^cov_alb_vc

    # Micro-constant (mL/h / mL = 1/h)
    kel <- cl / vc

    # One-compartment IV disposition (central amount in mg)
    d/dt(central) <- -kel * central

    # Plasma concentration: central (mg) / vc (mL) * 1000 (mL/L) = mg/L
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
