Veal_2016_cyclophosphamide <- function() {
  description <- "Two-compartment population PK model for intravenous cyclophosphamide in children with B-cell non-Hodgkin's lymphoma (Veal 2016), with allometric body-surface-area scaling to a 1.4 m^2 reference (fixed exponents 0.75 on clearances and 1 on volumes), a 2.1-fold increase in clearance on day 4 of the COPADM regimen (dose 5, occasion 2) relative to day 2 (dose 1, occasion 1), log-normal inter-individual variability on CL, V1, Q and V2, inter-occasion variability on CL and V1, and combined additive + proportional residual error."
  reference <- paste(
    "Veal GJ, Cole M, Chinnaswamy G, Sludden J, Jamieson D, Errington J,",
    "Malik G, Hill CR, Chamberlain T, Boddy AV. (2016). Cyclophosphamide",
    "pharmacokinetics and pharmacogenetics in children with B-cell",
    "non-Hodgkin's lymphoma. Eur J Cancer 55:56-64.",
    "doi:10.1016/j.ejca.2015.12.007.",
    "Allometric scaling approach (fixed exponents 0.75 on clearances and 1.0 on",
    "volumes) taken from the cited Hill CR et al. (2014) Clin Pharmacokinet",
    "53:741-751, doi:10.1007/s40262-014-0153-2.",
    sep = " "
  )
  vignette <- "Veal_2016_cyclophosphamide"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size descriptor; reference 1.4 m^2 (Results 'Pharmacokinetics': 'population parameters are therefore scaled to a standard body surface area of 1.4 m2'). Power scaling with fixed exponents 0.75 on CL and Q and 1 on V1 and V2, following the approach of the cited Hill 2014 analysis (Methods 'Pharmacokinetic analysis': 'the approach taken to this scaling was the same as that used in a previously published analysis [16]'). The BSA formula is not stated in the source. Cohort median 1.25 m^2, range 0.69-2.2 (Table 1).",
      source_name = "BSA"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator: 1 = cyclophosphamide dose 1 (day 2 of the COPADM course), 2 = dose 5 (day 4).",
      units = "(count)",
      type = "categorical",
      reference_category = "1 (dose 1, day 2)",
      notes = "Two sampled occasions per subject (Methods 'Blood sampling and analysis'). OCC selects the inter-occasion eta on CL and V1 and switches on the day-4 clearance increase (Results 'Pharmacokinetics': 'There was a significant increase in CL on day 4 ... on average CL increased by a factor of 2.1'). Decomposed in model() into the indicators oc1 and oc2; a value other than 1 or 2 is outside the fitted model.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    CYP2B6_6_CARRIER = list(
      description = "Carrier of at least one CYP2B6*6 variant allele (785A>G rs2279343 with 516G>T rs3745274).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP2B6*1/*1)",
      notes = "Tested in the population model: 'homozygous wild-type CYP2B6 patients were shown to have on average a 34% higher cyclophosphamide CL than patients with at least one variant allele (OFV change 7.7)' (Results 'Pharmacokinetics'). The paper prints the final parameter set (CL 2.2 L/h/1.4 m2 etc.) without saying whether that set includes this effect, and the Pharmacogenetics section analyses the empirical Bayes CL by genotype outside the model, so the effect is not encoded. Genotype counts: *1/*1 21, *1/*6 22, *6/*6 6 (Results 'Pharmacogenetics')."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested in the population model: 'Creatinine also had a relationship to CL (OFV change 10.6); as creatinine increased, CL tended to decrease' (Results 'Pharmacokinetics'). No coefficient, functional form or reference value is printed, so the effect cannot be encoded."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL after BSA allometry; 'not observed to have a significant effect' (Results 'Pharmacokinetics')."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL; not significant (Results 'Pharmacokinetics')."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL; not significant (Results 'Pharmacokinetics')."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL; not significant (Results 'Pharmacokinetics')."
    ),
    BILI = list(
      description = "Bilirubin",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL; not significant (Results 'Pharmacokinetics')."
    )
  )

  compartmentData <- list(
    central = list(analyte = "cyclophosphamide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cyclophosphamide", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 48L,
    n_studies = 1L,
    age_range = "3.5-18.7 years (median 11.7)",
    age_median = "11.7 years",
    weight_range = "16.3-138 kg (median 39.2)",
    weight_median = "39.2 kg",
    bsa_range = "0.69-2.2 m^2 (median 1.25)",
    sex_female_pct = 14,
    race_ethnicity = c(`White British` = 86, `White other` = 4, `Asian Indian` = 2, `Asian Pakistani` = 2, Mixed = 6),
    disease_state = "Children and adolescents with B-cell non-Hodgkin's lymphoma (Burkitt's lymphoma 86%, diffuse large B-cell lymphoma 14%) receiving the COPADM regimen.",
    dose_range = "Cyclophosphamide 250 mg/m^2 as a 15-min IV infusion twice daily on days 2, 3 and 4 (six doses, 1.5 g/m^2 total), with vincristine, prednisolone, doxorubicin, high-dose and intrathecal methotrexate, and hyperhydration.",
    regions = "United Kingdom (nine centres).",
    notes = "49 patients enrolled; the population PK analysis used 644 plasma samples from 48 patients on day 2 (dose 1) and 46 on day 4 (dose 5), 45 with both occasions (Results 'Pharmacokinetics'). Demographics from Table 1; 42 male, 7 female."
  )

  ini({
    # Typical values at BSA = 1.4 m^2 on occasion 1 (dose 1, day 2). Results
    # 'Pharmacokinetics': 'Mean (coefficient of variation) parameters were CL
    # 2.2 (37%) L/h/1.4 m2; V1 18.4 (25%) L/1.4 m2; Q 5.2 (69%) L/h/1.4 m2 and
    # V2 21.8 (19%) L/1.4 m2.'
    lcl <- log(2.2); label("Clearance at BSA 1.4 m^2, dose 1 (L/h)") # Results 'Pharmacokinetics': CL 2.2 L/h/1.4 m2
    lvc <- log(18.4); label("Central volume V1 at BSA 1.4 m^2 (L)") # Results 'Pharmacokinetics': V1 18.4 L/1.4 m2
    lq <- log(5.2); label("Intercompartmental clearance Q at BSA 1.4 m^2 (L/h)") # Results 'Pharmacokinetics': Q 5.2 L/h/1.4 m2
    lvp <- log(21.8); label("Peripheral volume V2 at BSA 1.4 m^2 (L)") # Results 'Pharmacokinetics': V2 21.8 L/1.4 m2

    # Allometric exponents, fixed: Methods 'Pharmacokinetic analysis' says the
    # scaling approach was the same as the cited Hill 2014 analysis, whose
    # Methods state 'The exponents were fixed to 0.75 and 1.0, for clearances
    # and volumes respectively'.
    cov_bsa_cl_q <- fixed(0.75); label("Allometric exponent of BSA on CL and Q (unitless)") # Hill 2014 Methods via Veal 2016 Methods 'Pharmacokinetic analysis' ref [16]
    cov_bsa_vc_vp <- fixed(1); label("Allometric exponent of BSA on V1 and V2 (unitless)") # Hill 2014 Methods via Veal 2016 Methods 'Pharmacokinetic analysis' ref [16]

    # Day-4 (dose 5) increase in clearance, multiplicative.
    cov_occ2_cl <- 2.1; label("Fold change in CL on day 4 (dose 5) relative to day 2 (dose 1) (unitless)") # Results 'Pharmacokinetics': 'on average CL increased by a factor of 2.1' (OFV change 116)

    # Inter-individual variability, log-normal; omega^2 = log(CV^2 + 1).
    # The paper allowed a CL-V1 correlation but does not print its value, so
    # the block is diagonal here.
    etalcl ~ 0.128305 # Results 'Pharmacokinetics': CL CV 37%
    etalvc ~ 0.060625 # Results 'Pharmacokinetics': V1 CV 25%
    etalq ~ 0.389403 # Results 'Pharmacokinetics': Q CV 69%
    etalvp ~ 0.035464 # Results 'Pharmacokinetics': V2 CV 19%

    # Inter-occasion variability on CL and V1 (two occasions, equal variance).
    etaiov_cl_1 ~ 0.031886 # Results 'Pharmacokinetics': IOV CL 18%
    etaiov_cl_2 ~ fix(0.031886) # same variance as occasion 1
    etaiov_vc_1 ~ 0.043155 # Results 'Pharmacokinetics': IOV V1 21%
    etaiov_vc_2 ~ fix(0.043155) # same variance as occasion 1

    # Composite (additive + proportional) residual error.
    addSd <- 0.1; label("Additive residual error (ug/mL)") # Results 'Pharmacokinetics': 'composite intra-subject error model were 0.1 ug/ml and 14%'
    propSd <- 0.14; label("Proportional residual error (fraction)") # Results 'Pharmacokinetics': multiplicative component 14%
  })

  model({
    # Occasion indicators (OCC = 1: dose 1, day 2; OCC = 2: dose 5, day 4)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2

    # Allometric BSA scaling to 1.4 m^2
    bsa_cl <- (BSA / 1.4)^cov_bsa_cl_q
    bsa_v <- (BSA / 1.4)^cov_bsa_vc_vp

    cl <- exp(lcl + etalcl + iov_cl) * bsa_cl * cov_occ2_cl^oc2
    vc <- exp(lvc + etalvc + iov_vc) * bsa_v
    q <- exp(lq + etalq) * bsa_cl
    vp <- exp(lvp + etalvp) * bsa_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
