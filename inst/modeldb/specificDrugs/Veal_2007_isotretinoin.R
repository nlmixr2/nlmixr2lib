Veal_2007_isotretinoin <- function() {
  description <- "One-compartment population PK model for oral 13-cis-retinoic acid (isotretinoin) in children with high-risk neuroblastoma (Veal 2007): 'modified zero-order absorption with lag time', in which the dose enters an absorption compartment as a zero-order input of duration D after a lag time and is then absorbed first-order (Ka) into the central compartment, with apparent clearance CL/F and apparent volume V/F and exponential inter-individual variability on all five parameters (diagonal; the published full-block covariances and the composite residual error magnitudes were not reported)."
  reference <- paste(
    "Veal GJ, Cole M, Errington J, Pearson ADJ, Foot ABM, Whyman G, Boddy AV;",
    "on behalf of the UKCCSG Pharmacology Working Group. (2007).",
    "Pharmacokinetics and metabolism of 13-cis-retinoic acid (isotretinoin) in children",
    "with high-risk neuroblastoma - a study of the United Kingdom Children's Cancer Study Group.",
    "Br J Cancer 96(3):424-431. doi:10.1038/sj.bjc.6603554"
  )
  vignette <- "Veal_2007_isotretinoin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  # Veal 2007 tested covariates against the empirical Bayes estimates of the
  # final model by plots, t-tests and linear regression (Methods,
  # 'Pharmacokinetics/statistical analysis'); none was put into the NONMEM
  # model 'owing to difficulties in obtaining stable parameter estimates'
  # (Results, 'Pharmacokinetics').
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against EBE-derived AUC outside the population model (higher weight associated with larger AUC, P<0.02); not in the final model.",
      source_name = "weight"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened against EBE-derived AUC outside the population model (higher age associated with larger AUC, P<0.02); not in the final model.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "male (0)",
      notes = "Screened; no reported association; not in the final model.",
      source_name = "sex"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; larger V/F associated with higher creatinine (P=0.02) in the EBE regression; not in the final model.",
      source_name = "creatinine"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; no reported association; not in the final model.",
      source_name = "ALT"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; no reported association; not in the final model.",
      source_name = "bilirubin"
    ),
    FORM_ISOTRETINOIN_OPENCAP = list(
      description = "Method of administration: 1 = capsule snipped open and contents mixed with ice-cream or yoghurt before ingestion, 0 = capsule swallowed whole",
      units = "(binary)",
      type = "binary",
      reference_category = "capsule swallowed whole (0)",
      notes = "Screened against EBE-derived AUC and observed peaks outside the population model: swallowed capsules gave 1.95-fold larger AUC (95% CI 1.16-3.28) and 2.44-fold higher day-1 peak (95% CI 1.23-4.83) than opened capsules; not in the final model. 17 of 28 patients had opened capsules (Discussion).",
      source_name = "method of administration"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "isotretinoin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isotretinoin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "1.1-18.7 years",
    age_median = "3.2 years",
    weight_range = "<10 kg (n=1), 10-20 kg (n=21), 20-30 kg (n=3), >30 kg (n=3)",
    sex_female_pct = 42.9,
    disease_state = "Children with high-risk neuroblastoma (stage 4 aged >1 year, n=26; stage 3 with MYCN amplification, n=2) receiving 13-cis-retinoic acid maintenance 80-120 days after myeloablative and radiation therapy.",
    dose_range = "13-cis-retinoic acid 80 mg/m^2 orally twice daily for 14 days, then 14 days off, per course; capsules swallowed whole or snipped open and mixed with ice-cream or yoghurt (17 of 28 patients); patients not fasted.",
    regions = "United Kingdom (UKCCSG centres)",
    n_observations_per_subject = "Pre-dose and 1, 2, 4 and 6 h after the first dose on study day 1 of the first available course",
    notes = "Veal 2007 Table 1 and Results 'Patient characteristics and treatment'. 29 children entered, 28 evaluable (16 male, 12 female). The population PK analysis used day-1 data from the first available course (course 1 for 5 patients, course 2 for 20, courses 3, 4 and 6 for one patient each)."
  )

  ini({
    # Final model: 'modified zero-order absorption with lag time', Veal 2007
    # Table 2 row 'Modified zero-order absorption with lag time' (OFV 13.8).
    # Table 2 reports CL/F in L/h and V/F in L, but Ka in 1/min and LAG and D
    # in min; the model runs in hours, so the minute-based values are divided
    # by 60 (D, LAG) or multiplied by 60 (Ka) below.
    lka <- log(0.068 * 60)
    label("First-order absorption rate constant Ka (1/h)") # Table 2: Ka = 0.068 1/min
    lcl <- log(15.87)
    label("Apparent clearance CL/F (L/h)") # Table 2: CL/F = 15.87 L/h
    lvc <- log(84.77)
    label("Apparent volume of distribution V/F (L)") # Table 2: V/F = 84.77 L
    ltlag <- log(40.04 / 60)
    label("Absorption lag time LAG (h)") # Table 2: LAG = 40.04 min
    ld1 <- log(11.8 / 60)
    label("Duration of the zero-order input into the absorption compartment D (h)") # Table 2: D = 11.8 min

    # Inter-individual variability: exponential on every parameter, Table 2 CV%
    # read as 100 * omega (omega^2 = (CV/100)^2). The paper fitted a full block
    # but printed only the diagonal; the off-diagonals are not available and
    # are omitted (see the vignette Assumptions and deviations).
    etalka ~ 2.3716 # Table 2: Ka CV 154% -> 1.54^2
    etalcl ~ 0.470596 # Table 2: CL/F CV 68.6% -> 0.686^2
    etalvc ~ 0.848241 # Table 2: V/F CV 92.1% -> 0.921^2
    etaltlag ~ 0.073984 # Table 2: LAG CV 27.2% -> 0.272^2
    etald1 ~ 4.0 # Table 2: D CV 200.0% -> 2.000^2

    # Residual error: Methods state a 'composite' (additive + proportional)
    # within-subject error model, but no magnitudes are reported anywhere in
    # the paper; both terms are held at zero.
    propSd <- fixed(0)
    label("Proportional residual error; not reported (fraction)") # Methods: composite error model, magnitude not reported
    addSd <- fixed(0)
    label("Additive residual error; not reported (mg/L)") # Methods: composite error model, magnitude not reported
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    tlag <- exp(ltlag + etaltlag)
    d1 <- exp(ld1 + etald1)

    kel <- cl / vc

    # Results equation: dX1/dt = X0/D - ka*X1 for LAG <= t < LAG + D, else
    # -ka*X1; dX2/dt = ka*X1 - (CL/V)*X2. The zero-order input X0/D is the
    # dose given as a modelled-duration infusion (rate = -2) into depot.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    alag(depot) <- tlag
    dur(depot) <- d1

    # Assay limit of quantitation 0.02 ug/mL (= mg/L); dose mg / V L -> mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
