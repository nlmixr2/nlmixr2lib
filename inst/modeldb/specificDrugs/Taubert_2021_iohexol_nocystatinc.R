Taubert_2021_iohexol_nocystatinc <- function() {
  description <- "Three-compartment intravenous population PK model for iohexol in adults aged 70 years or older with normal to severely reduced kidney function (Berlin Initiative Study plus specialist-care referrals), with random effects limited to clearance and central volume (correlated) and covariates on clearance (serum creatinine, age, body weight, sex; no cystatin C) and on central volume (body weight). Linear elimination from the central compartment, combined additive + proportional residual error. Variant of the authors' simplified three-compartment covariate model for settings where cystatin C is not measured. Taubert 2021, Supp. Table 1 'Without cystatin C' column."
  reference <- "Taubert M, Schaeffner E, Martus P, van der Giet M, Fuhr U, Losment A, Ebert N. Advancement of pharmacokinetic models of iohexol in patients aged 70 years or older with impaired kidney function. Sci Rep. 2021;11(1):22656. doi:10.1038/s41598-021-01892-1. PMC8608910."
  vignette <- "Taubert_2021_iohexol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Iohexol is given as a single intravenous bolus of 3235 mg and total plasma
  # iohexol is measured by HPLC (Methods); the residual-error legend of Supp.
  # Table 1 gives IPRED in ug/mL (= mg/L).
  compartmentData <- list(
    central = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "iohexol", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 0.9 mg/dL (Eq. 3 with the cystatin C term removed: (CR/0.9)^theta2), the cohort median. Table 1: mean (SD) 0.962 (0.289) mg/dL in the model development group and 1.91 (0.603) mg/dL in the evaluation group.",
      source_name = "CR"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL normalised to 77 years (Eq. 3: (Age/77)^theta4). All subjects were 70 years or older (inclusion criterion); Table 1 mean (SD) 78.3 (6.03) and 79.2 (6.09) years.",
      source_name = "Age"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on CL and V1 normalised to 77 kg (Eq. 3: (Weight/77)^theta5; Eq. 4: (Weight/77)^theta8). Table 1 mean (SD) 77.3 (13.9) and 79.5 (13.9) kg.",
      source_name = "Weight"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Eq. 3 multiplies CL by (1 + theta6) if female, encoded as (1 + cov_sexf_cl * SEXF); theta6 = -0.197 in this variant. Table 1: 44% female in the model development group, 33% in the evaluation group.",
      source_name = "female"
    )
  )

  covariatesDataExcluded <- list(
    CYSC = list(
      description = "Serum cystatin C concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Deliberately omitted from this variant (Supp. Table 1 'Without cystatin C'); the full covariate model Taubert_2021_iohexol includes it as (CC/1.03)^-0.748 on CL.",
      source_name = "CC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 667L,
    n_studies = 2L,
    age_range = "70 years or older (inclusion criterion); Table 1 mean (SD) 78.3 (6.03) years in the model development group and 79.2 (6.09) years in the evaluation group.",
    weight_range = "Table 1 mean (SD) 77.3 (13.9) kg (model development group) and 79.5 (13.9) kg (evaluation group).",
    sex_female_pct = 44,
    race_ethnicity = "Not reported (German cohort).",
    disease_state = "Elderly adults of the Berlin Initiative Study (BIS) with iohexol plasma clearance measurement, plus 87 patients with considerably reduced kidney function (serum creatinine >= 1.5 mg/dL) referred from specialist outpatient care.",
    renal_function = "eGFR (BIS2) mean (SD) 54.9 (12.3) mL/min/1.73 m^2 in the 546-patient model development group and 29.4 (7.86) mL/min/1.73 m^2 in the 104-patient evaluation group (Table 1).",
    dose_range = "Single intravenous bolus of 3235 mg iohexol.",
    regions = "Germany (Berlin)",
    sampling = "Plasma samples at 30, 60, 90, 120, 150, 180, 240 and 300 min post-injection (plus 10 and 20 min in a BIS subset); additionally 1440 min in the 104-patient evaluation group (Methods).",
    notes = "The Supp. Table 1 legend states the reported models were fitted to data from previous and additional patients, 667 in total; the Methods describe the fixed effects as re-estimated on the 546-patient model development group. Female percentage is that of the model development group (Table 1). NONMEM 7.4.3."
  )

  ini({
    # Structural parameters: Supp. Table 1, 'Without cystatin C' column (NONMEM
    # point estimates). Typical values for a male aged 77 years weighing 77 kg
    # with serum creatinine 0.9 mg/dL (Eqs. 3-4 without the cystatin C term).
    lcl <- log(3.90); label("Clearance at the reference covariates (L/h)")              # Supp. Table 1: CL 3.90 L/h (RSE 1%)
    lvc <- log(7.72); label("Central volume of distribution at 77 kg (L)")              # Supp. Table 1: V1 7.72 L (RSE 4%)
    lq <- log(2.03); label("Intercompartmental clearance to peripheral1 (L/h)")         # Supp. Table 1: Q1 2.03 L/h (RSE 5%)
    lvp <- log(4.86); label("Volume of peripheral1 (L)")                                 # Supp. Table 1: V2 4.86 L (RSE 3%)
    lq2 <- log(6.52); label("Intercompartmental clearance to peripheral2 (L/h)")        # Supp. Table 1: Q2 6.52 L/h (RSE 12%)
    lvp2 <- log(2.65); label("Volume of peripheral2 (L)")                                # Supp. Table 1: V3 2.65 L (RSE 8%)

    # Covariate effects (Eqs. 3 and 4; Supp. Table 1 'Without cystatin C').
    cov_creat_cl <- -1.09; label("Power exponent of serum creatinine on CL (unitless)")   # Supp. Table 1: Creatinine -1.09 (RSE 2%)
    cov_age_cl <- -1.06; label("Power exponent of age on CL (unitless)")                   # Supp. Table 1: Age -1.06 (RSE 10%)
    cov_sexf_cl <- -0.197; label("Fractional change in CL for women (unitless)")           # Supp. Table 1: Sex (female) -0.197 (RSE 8%)
    cov_wt_cl <- 0.789; label("Power exponent of body weight on CL (unitless)")            # Supp. Table 1: Weight (CL) 0.789 (RSE 7%)
    cov_wt_vc <- 0.892; label("Power exponent of body weight on V1 (unitless)")            # Supp. Table 1: Weight (V1) 0.892 (RSE 5%)

    # IIV: Supp. Table 1 Omega(1,1) CL 0.0356, Omega(1,2) cov. 0.0144, Omega(2,2) V1 0.0358
    etalcl + etalvc ~ c(0.0356, 0.0144, 0.0358)

    # Residual error: Supp. Table 1 Sigma(1,1) prop. 9.70e-4 and Sigma(2,2)
    # add. 3.16 are variances of y = IPRED * (1 + eps1) + eps2, IPRED in ug/mL.
    propSd <- 0.031145; label("Proportional residual error (fraction)")   # Supp. Table 1: Sigma(1,1) 9.70e-4; sqrt = 0.031145
    addSd <- 1.777639; label("Additive residual error (mg/L)")            # Supp. Table 1: Sigma(2,2) 3.16; sqrt = 1.777639
  })

  model({
    cl <- exp(lcl + etalcl) * (CREAT / 0.9)^cov_creat_cl *
      (AGE / 77)^cov_age_cl * (WT / 77)^cov_wt_cl * (1 + cov_sexf_cl * SEXF)
    vc <- exp(lvc + etalvc) * (WT / 77)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # Dose in mg, volume in L -> concentration in mg/L (= ug/mL).
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
