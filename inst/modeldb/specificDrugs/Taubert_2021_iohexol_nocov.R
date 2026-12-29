Taubert_2021_iohexol_nocov <- function() {
  description <- "Three-compartment intravenous population PK model for iohexol in adults aged 70 years or older with normal to severely reduced kidney function (Berlin Initiative Study plus specialist-care referrals), with random effects limited to clearance and central volume (correlated) and no covariates. Linear elimination from the central compartment, combined additive + proportional residual error. The authors' 'simplified (limited) three-compartment model' without covariates. Taubert 2021, Supp. Table 1 'Without covariates' column."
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

  covariateData <- list()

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
    # Structural parameters: Supp. Table 1, 'Without covariates' column
    # (NONMEM point estimates).
    lcl <- log(2.97); label("Clearance (L/h)")                                           # Supp. Table 1: CL 2.97 L/h (RSE 2%)
    lvc <- log(7.67); label("Central volume of distribution (L)")                        # Supp. Table 1: V1 7.67 L (RSE 4%)
    lq <- log(2.04); label("Intercompartmental clearance to peripheral1 (L/h)")         # Supp. Table 1: Q1 2.04 L/h (RSE 4%)
    lvp <- log(5.03); label("Volume of peripheral1 (L)")                                 # Supp. Table 1: V2 5.03 L (RSE 3%)
    lq2 <- log(6.70); label("Intercompartmental clearance to peripheral2 (L/h)")        # Supp. Table 1: Q2 6.70 L/h (RSE 11%)
    lvp2 <- log(2.72); label("Volume of peripheral2 (L)")                                # Supp. Table 1: V3 2.72 L (RSE 8%)

    # IIV: Supp. Table 1 Omega(1,1) CL 0.225, Omega(1,2) cov. 0.0517, Omega(2,2) V1 0.0622
    etalcl + etalvc ~ c(0.225, 0.0517, 0.0622)

    # Residual error: Supp. Table 1 Sigma(1,1) prop. 9.60e-4 and Sigma(2,2)
    # add. 3.26 are variances of y = IPRED * (1 + eps1) + eps2, IPRED in ug/mL.
    propSd <- 0.030984; label("Proportional residual error (fraction)")   # Supp. Table 1: Sigma(1,1) 9.60e-4; sqrt = 0.030984
    addSd <- 1.805547; label("Additive residual error (mg/L)")            # Supp. Table 1: Sigma(2,2) 3.26; sqrt = 1.805547
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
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
