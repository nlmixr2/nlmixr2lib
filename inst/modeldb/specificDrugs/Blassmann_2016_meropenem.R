Blassmann_2016_meropenem <- function() {
  description <- paste(
    "Three-compartment population PK model for intravenous meropenem in serum",
    "and ventricular cerebrospinal fluid of neurocritical care adults with",
    "proven or suspected ventriculitis (Blassmann 2016): a central compartment",
    "with linear clearance that exchanges with a peripheral compartment and",
    "with an apparent CSF compartment through first-order transfer rate",
    "constants. Non-parametric (Pmetrics NPAG) population estimates; no",
    "covariate was retained in the final model.",
    sep = " "
  )
  reference <- paste(
    "Blassmann U, Roehr AC, Frey OR, Vetter-Kerkhoff C, Thon N, Hope W,",
    "Briegel J, Huge V. Cerebrospinal fluid penetration of meropenem in",
    "neurocritical care patients with proven or suspected ventriculitis: a",
    "prospective observational study. Crit Care. 2016;20(1):343.",
    "doi:10.1186/s13054-016-1523-y.",
    sep = " "
  )
  vignette <- "Blassmann_2016_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Blassmann 2016 Methods, 'Population pharmacokinetic covariate screening',
  # and Results: 'No covariate relationships could be supported for any of the
  # model parameters.' The screened set is documented here; none is referenced
  # in model().
  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened by visual inspection of covariate-versus-parameter plots; not retained. Median 76 kg (range 55-105 kg), Table 1.",
      source_name = "weight"
    ),
    CRCL = list(
      description = "Creatinine clearance, Cockcroft-Gault (not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Screened; not retained. Cockcroft-Gault estimate. Day-of-inclusion",
        "median 120.1 mL/min (range 52.3-217.6), Table 1; per-patient medians",
        "over the study 60.7-217.6 mL/min (median 122.5), Table 2. The",
        "Discussion attributes the null result to the cohort's preserved or",
        "augmented renal function.",
        sep = " "
      ),
      source_name = "CrCL"
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened; not retained. No summary value is reported.",
      source_name = "bilirubin"
    ),
    CRP = list(
      description = "Serum C-reactive protein (standard assay)",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. Day-of-inclusion median 3.1 mg/dL (range 0.4-36.7), Table 1.",
      source_name = "serum CRP"
    ),
    IL6 = list(
      description = "Serum interleukin-6",
      units = "pg/mL",
      type = "continuous",
      notes = "Screened; not retained. Day-of-inclusion median 13.7 pg/mL (range 2.4-274.0), Table 1.",
      source_name = "serum IL-6"
    ),
    PROCALCITONIN = list(
      description = "Serum procalcitonin",
      units = "ng/mL",
      type = "continuous",
      notes = "Screened; not retained. No summary value is reported.",
      source_name = "serum PCT"
    ),
    WBC = list(
      description = "Serum (blood) leucocyte count",
      units = "10^3 cells/uL",
      type = "continuous",
      notes = "Screened; not retained. No summary value is reported.",
      source_name = "serum leucocytes"
    ),
    CSF_TPRO = list(
      description = "Cerebrospinal-fluid total protein",
      units = "g/L",
      type = "continuous",
      notes = "Screened; not retained. Day-of-inclusion median 107 mg/L (range 13-303), Table 1, as printed (0.107 g/L).",
      source_name = "CSF protein"
    ),
    CSF_DRAIN_VOL_24H = list(
      description = "Volume of CSF drained through the intraventricular catheter over 24 hours",
      units = "mL/24h",
      type = "continuous",
      notes = "Screened; not retained (unlike modellib('Lu_2016_meropenem'), where it enters model() as the CSF drainage clearance). Day-of-inclusion median 183 (range 21-360), Table 1, units not printed.",
      source_name = "CSF drain in 24 h"
    ),
    SAPS_II = list(
      description = "Simplified Acute Physiology Score II",
      units = "(score)",
      type = "continuous",
      notes = "Screened; not retained. Median 47 (range 13-62) on the day of inclusion and 32 (13-61) on the day of exclusion, Table 1.",
      source_name = "SAPS II"
    ),
    SOFA = list(
      description = "Sepsis-related Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      notes = "Screened; not retained. Median 6 (range 1-12) on the day of inclusion and 2.5 (0-8) on the day of exclusion, Table 1.",
      source_name = "SOFA score"
    ),
    SCORE_GCS = list(
      description = "Glasgow Coma Scale total score",
      units = "(score)",
      type = "continuous",
      notes = "Screened; not retained. No summary value is reported.",
      source_name = "GCS"
    ),
    CSF_CELLS = list(
      description = "Cell count in CSF",
      units = "cells/uL",
      type = "continuous",
      notes = "Screened; not retained. Day-of-inclusion median 503 /uL (range 4-2894), Table 1. Documentation only; no register entry created.",
      source_name = "CSF cells"
    ),
    CSF_RBC = list(
      description = "Erythrocyte count in CSF",
      units = "cells/uL",
      type = "continuous",
      notes = "Screened; not retained. No summary value is reported. Documentation only; no register entry created.",
      source_name = "CSF erythrocytes"
    ),
    CSF_IL6 = list(
      description = "Interleukin-6 concentration in CSF",
      units = "pg/mL",
      type = "continuous",
      notes = "Screened; not retained. Day-of-inclusion median 3398 pg/mL (range 140-24,522), Table 1. Documentation only; no register entry created.",
      source_name = "CSF IL-6"
    ),
    CSF_GLU = list(
      description = "Glucose concentration in CSF",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened; not retained. Day-of-inclusion median 72 mg/dL (range 47-126); CSF/serum glucose ratio median 0.55 (0.38-0.99), Table 1. Documentation only; no register entry created.",
      source_name = "CSF glucose"
    )
  )

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "tissue", verified = TRUE),
    csf = list(analyte = "meropenem", units = "mg", specimen = "CSF", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    age_median = "52 years (range 46-80)",
    weight_median = "76 kg (range 55-105)",
    bmi_median = "25.95 kg/m^2 (range 20-33)",
    sex_female_pct = 47.6,
    disease_state = paste(
      "Neurocritical care (ICU) adults with a temporary intraventricular",
      "catheter and proven (1 of 21, Pseudomonas aeruginosa) or suspected",
      "(20 of 21) ventriculitis. Underlying disease: subarachnoid haemorrhage",
      "(17), tumour (2), intracranial bleeding (1), traumatic brain injury (1).",
      "SAPS II median 47 (13-62) and SOFA median 6 (1-12) at inclusion; 30-day",
      "mortality 0.",
      sep = " "
    ),
    renal_function = "Cockcroft-Gault creatinine clearance on the day of inclusion median 120.1 mL/min (range 52.3-217.6); preserved to augmented.",
    dose_range = paste(
      "Meropenem 2000 mg every 8 h as a 4-h prolonged infusion by syringe pump,",
      "reduced to 1000 mg every 8 h (4-h infusion) for adverse effects or",
      "creatinine clearance <= 50 mL/min at the attending physician's",
      "discretion. Many patients received both dose levels over the course",
      "(Table 2).",
      sep = " "
    ),
    co_medication = "All patients received vancomycin (replaced by linezolid in 1); 7 received fosfomycin for 7 days (one after rifampicin); 2 received dexamethasone for the first 2 or 5 days.",
    regions = "Single centre: intensive care unit, Munich University Hospital, Germany (April 2014 - January 2016).",
    notes = paste(
      "209 serum and 199 ventricular CSF meropenem concentrations from 21",
      "patients, sampled simultaneously just before the start and just after",
      "the end of an infusion on days 1-3 and then every second or third day.",
      "Total meropenem was assayed by HPLC-UV (LLOQ 0.5 mg/L serum, 0.2 mg/L",
      "CSF). Fitted with the non-parametric adaptive grid algorithm of Pmetrics",
      "1.3.2; Table 4 reports the mean, median and SD of the marginal",
      "support-point distributions. The structure was modified from Lodise",
      "2007 (J Antimicrob Chemother 60:1038-1044).",
      sep = " "
    )
  )

  ini({
    # Blassmann 2016 Table 4 reports Mean, Median and SD of the Pmetrics NPAG
    # marginal distributions. The MEAN column is the typical value: a
    # typical-value solve with the means reproduces the approach to steady state
    # of the paper's own simulated median CSF curves (Fig. 2) and the median
    # column does not; see the vignette 'Assumptions and deviations'.
    lcl <- log(16.045)
    label("Clearance from the central compartment, CL (L/h)") # Table 4: CL mean 16.045 L/h (median 15.025, SD 5.575)
    lvc <- log(10.949)
    label("Central compartment volume, Vc (L)") # Table 4: Vc mean 10.949 L (median 13.736, SD 4.491)
    lk12 <- log(1.562)
    label("Transfer rate constant central to peripheral1, paper's Kcp (1/h)") # Table 4: Kcp mean 1.562 (median 1.248, SD 1.031); unit printed as 'L-1', read as 1/h
    lk21 <- log(1.686)
    label("Transfer rate constant peripheral1 to central, paper's Kpc (1/h)") # Table 4: Kpc mean 1.686 (median 1.898, SD 1.206); unit printed as 'L-1', read as 1/h
    lk_central_csf <- log(0.052)
    label("Transfer rate constant central to CSF, paper's Kcb (1/h)") # Table 4: Kcb mean 0.052 (median 0.026, SD 0.049); unit printed as 'L-1', read as 1/h
    lk_csf_central <- log(0.092)
    label("Transfer rate constant CSF to central, paper's Kbc (1/h)") # Table 4: Kbc mean 0.092 (median 0.054, SD 0.097); unit printed as 'L-1', read as 1/h
    lv_csf <- log(82.932)
    label("Apparent CSF compartment volume, VCSF (L)") # Table 4: VCSF mean 82.932 L (median 93.902, SD 18.802)

    # Log-normal approximation of the NPAG marginals: omega^2 = log(1 + (SD/mean)^2).
    # The support-point correlations are not reported, so the etas are independent.
    etalcl ~ 0.11398 # Table 4 CL: SD 5.575 / mean 16.045 -> CV 34.7%
    etalvc ~ 0.15550 # Table 4 Vc: SD 4.491 / mean 10.949 -> CV 41.0%
    etalk12 ~ 0.36163 # Table 4 Kcp: SD 1.031 / mean 1.562 -> CV 66.0%
    etalk21 ~ 0.41321 # Table 4 Kpc: SD 1.206 / mean 1.686 -> CV 71.5%
    etalk_central_csf ~ 0.63549 # Table 4 Kcb: SD 0.049 / mean 0.052 -> CV 94.2%
    etalk_csf_central ~ 0.74747 # Table 4 Kbc: SD 0.097 / mean 0.092 -> CV 105.4%
    etalv_csf ~ 0.05012 # Table 4 VCSF: SD 18.802 / mean 82.932 -> CV 22.7%

    # Methods: observations were weighted by the inverse of the estimated assay
    # variance (polynomial not printed) plus a fixed additive lambda (value not
    # printed). No residual-error estimate is published.
    propSd <- fixed(0)
    label("Proportional residual SD on serum Cc; 0 -- not reported in the source (fraction)") # Methods: assay-variance weighting + fixed lambda declared, no values published
    addSd <- fixed(0)
    label("Additive residual SD on serum Cc; 0 -- not reported in the source (mg/L)") # Methods: assay-variance weighting + fixed lambda declared, no values published
    propSd_Ccsf <- fixed(0)
    label("Proportional residual SD on CSF Ccsf; 0 -- not reported in the source (fraction)") # Methods: assay-variance weighting + fixed lambda declared, no values published
    addSd_Ccsf <- fixed(0)
    label("Additive residual SD on CSF Ccsf; 0 -- not reported in the source (mg/L)") # Methods: assay-variance weighting + fixed lambda declared, no values published
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21 + etalk21)
    k_central_csf <- exp(lk_central_csf + etalk_central_csf)
    k_csf_central <- exp(lk_csf_central + etalk_csf_central)
    v_csf <- exp(lv_csf + etalv_csf)
    kel <- cl / vc

    # Equations 1-3 (X1 central, X2 peripheral, X3 CSF; amounts in mg). Eq. 1
    # prints the central-to-CSF loss as '- kbc * X1'; Eq. 3 shows that drug
    # entering the CSF is 'kcb * X(1)', so the loss from central is kcb * X1
    # (subscript transposition in Eq. 1). See the vignette Errata.
    d/dt(central) <- -(kel + k12 + k_central_csf) * central +
      k21 * peripheral1 + k_csf_central * csf # Eq. 1: R(t) - CL/Vc*X1 - kcp*X1 - kcb*X1 + kpc*X2 + kbc*X3
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1 # Eq. 2: kcp*X(1) - kpc*X2
    d/dt(csf) <- k_central_csf * central - k_csf_central * csf # Eq. 3: kcb*X(1) - kbc*X3

    Cc <- central / vc # serum concentration, X1 / Vc
    Ccsf <- csf / v_csf # CSF concentration, X3 / VCSF

    Cc ~ add(addSd) + prop(propSd)
    Ccsf ~ add(addSd_Ccsf) + prop(propSd_Ccsf)
  })
}
