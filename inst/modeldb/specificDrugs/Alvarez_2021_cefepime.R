Alvarez_2021_cefepime <- function() {
  description <- paste(
    "Two-compartment population PK model with linear elimination for",
    "intravenously infused cefepime in adults with hematological malignancies",
    "and chemotherapy-induced febrile neutropenia (Alvarez 2021; 15 patients,",
    "Bogota, Colombia). Clearance depends on serum creatinine through an",
    "uncentred exponential term, CL = 20.6 * exp(-0.415 * SCR / 0.47) L/h",
    "(12.8 L/h at the cohort median of 0.54 mg/dL); central volume 23.8 L,",
    "intercompartmental clearance fixed at 23.4 L/h, peripheral volume",
    "13.3 L. Log-normal interindividual variability on all four disposition",
    "parameters and an additive residual error.",
    sep = " "
  )
  reference <- paste(
    "Alvarez JC, Cuervo SI, Silva E, Diaz JA, Jimenez LL, Parra DS, Gomez JC,",
    "Sanchez R, Cortes JA (2021). Pharmacokinetics and Pharmacodynamics of",
    "Cefepime in Adults with Hematological Malignancies and Febrile",
    "Neutropenia after Chemotherapy. Antibiotics (Basel) 10(5):504.",
    "doi:10.3390/antibiotics10050504. PMC8146514. Final estimates from",
    "Table 2.",
    sep = " "
  )
  vignette <- "Alvarez_2021_cefepime"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Cefepime was measured in serum by an agar-diffusion microbiological assay
  # (Bacillus subtilis ATCC 6633; Alvarez 2021 Section 2.4). The model output
  # Cc is total cefepime; the paper's fT>MIC targets use a literature protein
  # binding of 20% applied outside the model (Section 2.6).
  compartmentData <- list(
    central = list(analyte = "cefepime", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "cefepime", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters clearance as exp(-0.415 * CREAT / 0.47), the form printed in",
        "Table 2 ('TVCL = theta0 x exp(theta1 x SCR/0.47)'). The term is",
        "NOT centred: theta0 = 20.6 L/h is the clearance extrapolated to",
        "CREAT = 0, and CREAT / 0.47 is a scaled covariate rather than a",
        "deviation from a reference. At the cohort median of 0.54 mg/dL",
        "(Table 1) the typical clearance is 12.8 L/h, which matches the",
        "12.88 L/h the Discussion quotes for these patients. The coefficient",
        "is negative, so higher creatinine gives LOWER clearance, in line",
        "with the Results ('A higher serum creatinine level was related to a",
        "higher PTA'); the Discussion sentence saying the opposite is",
        "contradicted by the equation and the PTA results. Cohort range",
        "about 0.2-1.0 mg/dL (Section 2.6, the range simulated for Figure 3).",
        "The paper's own PTA simulations (Figures 2-3, Section 3.2 cut-offs,",
        "Discussion PTAs) reproduce only with the constant 0.54 (the Table 1",
        "median) in place of the printed 0.47; supply CREAT * 0.47 / 0.54 to",
        "reproduce them. See the vignette Assumptions and deviations.",
        sep = " "
      ),
      source_name = "SCR"
    )
  )

  # Screened (Section 2.5) and not retained: "The relationship between the
  # continuous covariate serum creatinine (SCR) and CL was the only that
  # improved the goodness of fit of the model" (Section 3.1).
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened, not retained (Section 2.5 / 3.1). 5 of 15 female (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened, not retained. Median 39 (IQR 30.0-49.5), range 21-60 (Table 1, Section 3)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened, not retained. Median 65 (IQR 60.5-72.0), range 59-90 (Table 1, Section 3)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened, not retained. Median 170 (IQR 160-175) (Table 1)."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened, not retained. Median 23.9 (IQR 23.1-25.8) (Table 1)."
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = "Screened, not retained (Section 2.5); not summarised in Table 1."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (CKD-EPI, BSA-normalized)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Screened as eGFR (CKD-EPI), not retained. Median 129 (IQR 118.9-138.8) (Table 1).",
      source_name = "eGFR"
    ),
    TPRO = list(
      description = "Total serum protein",
      units = "g/dL",
      type = "continuous",
      notes = "Screened, not retained. Median 5.9 g/dL (IQR 5.46-6.1) (Table 1); reported in g/dL, not the canonical g/L."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened, not retained. Median 3.4 g/dL (IQR 3.21-3.66), range 2.00-4.30 (Table 1, Section 3); reported in g/dL, not the canonical g/L."
    ),
    NEUT = list(
      description = "Absolute neutrophil count",
      units = "cells/uL",
      type = "continuous",
      notes = "Screened, not retained. Median 30 /uL (IQR 20-95) (Table 1)."
    ),
    WBC = list(
      description = "Absolute leukocyte count",
      units = "10^9 cells/L",
      type = "continuous",
      notes = "Screened, not retained (Section 2.5); not summarised in Table 1."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_samples = 90L,
    age_range = "21-60 years (median 39, IQR 30.0-49.5) (Section 3, Table 1)",
    weight_range = "59-90 kg (median 65, IQR 60.5-72.0) (Section 3, Table 1)",
    sex_female_pct = 33.3,
    race_ethnicity = "Not reported (single Colombian centre)",
    disease_state = "Adults with de novo hematological neoplasms (7 acute lymphoblastic leukemia, 4 myeloid leukemia, 3 non-Hodgkin lymphoma, 1 multiple myeloma) and chemotherapy-induced febrile neutropenia (ANC < 1000/uL with fever). Acute kidney injury, eGFR < 60 mL/min/1.73 m^2, Child-Pugh B/C liver failure, heart failure, hypothyroidism, diabetes and co-treatment with glycopeptides or aminoglycosides were exclusions.",
    renal_function = "Serum creatinine median 0.54 mg/dL (IQR 0.48-0.57); eGFR (CKD-EPI) median 129 mL/min/1.73 m^2 (IQR 118.9-138.8) (Table 1).",
    dose_range = "Cefepime 2 g IV every 8 h as a 30-min infusion (Section 2.2).",
    regions = "Colombia (Instituto Nacional de Cancerologia, Bogota)",
    sampling = "Six serum samples per patient at least 24 h after the start of therapy: 5, 30 and 90 min and 3 and 6 h after the end of infusion, and 10 min before the next dose (Section 2.3). LLOQ 3.125 mg/L; BLQ data handled with Beal's M4 method (Sections 2.4-2.5).",
    protein_binding = "Not modelled. Cc is total cefepime; the paper's fT>MIC targets assume 20% protein binding (unbound fraction 0.80) taken from the literature (Section 2.6).",
    notes = "Prospective observational study, June-December 2015. Estimated in Monolix 2019R2 (SAEM)."
  )

  ini({
    # All estimates: Alvarez 2021 Table 2, 'Estimated Value' column.
    lcl <- log(20.6)
    label("Clearance at serum creatinine = 0 (theta0 of the exponential creatinine model) (L/h)")
    # Table 2 row theta0 (L/h) = 20.6, RSE 19.67%.

    cov_creat_cl <- -0.415
    label("Exponential coefficient of serum creatinine / 0.47 on CL (unitless)")
    # Table 2 row theta1 = -0.415, RSE 44.08%.

    lvc <- log(23.8)
    label("Central volume of distribution (L)")
    # Table 2 row V1 (L) = 23.8, RSE 9.47%.

    lq <- fixed(log(23.4))
    label("Intercompartmental clearance (L/h)")
    # Table 2 row Q (L/h) = 23.4, no RSE; Section 3.1 says Q 'was not
    # estimated by the SAEM algorithm and fixed at a value of 23.4 L/h'.

    lvp <- log(13.3)
    label("Peripheral volume of distribution (L)")
    # Table 2 row V2 (L) = 13.3, RSE 28.38%.

    # Interindividual variability. Table 2 heads these rows 'omega^2 (%)',
    # but Monolix reports omega as the SD of the log-scale random effect, and
    # the SD reading reproduces every cut-off MIC the paper reports for the
    # intermittent and prolonged infusions (Section 3.2) while the variance
    # reading misses all of them (see vignette, 'Scale of the variability
    # terms'). The printed percentages are therefore omega x 100, squared
    # here to the variances ini() takes.
    etalcl ~ 0.051529 # Table 2 row 'omega CL' = 22.70 -> 0.227^2
    etalvc ~ 0.093636 # Table 2 row 'omega V1' = 30.60 -> 0.306^2
    etalq ~ 1.447209 # Table 2 row 'omega Q' = 120.30 -> 1.203^2
    etalvp ~ 0.881721 # Table 2 row 'omega V2' = 93.90 -> 0.939^2

    addSd <- 1.86
    label("Additive residual error (mg/L)")
    # Table 2 row 'Additive (mg/L)' = 1.86, RSE 11.11%.
  })

  model({
    # Scale of the creatinine covariate printed in Table 2 (mg/dL).
    creat_scale <- 0.47

    # TVCL = theta0 x exp(theta1 x SCR / 0.47)  (Table 2)
    cl <- exp(lcl + cov_creat_cl * CREAT / creat_scale + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total serum cefepime (mg/L) with dose in mg and volume in L.
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
