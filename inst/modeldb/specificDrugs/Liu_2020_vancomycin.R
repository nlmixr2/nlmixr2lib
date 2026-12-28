Liu_2020_vancomycin <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for vancomycin in adults with",
    "methicillin-resistant Staphylococcus aureus (MRSA) bacteraemia from the CAMERA2 randomised",
    "trial, fitted to routine trough concentrations as a NONPARAMETRIC (Pmetrics NPAG) model with",
    "39 support points. Total clearance is the sum of a non-renal intercept and a renal arm",
    "proportional to eGFR/120 mL/min/1.73 m2; the central volume is proportional to body",
    "weight/70 kg. The paper prints only the mean and CV% of each marginal support-point",
    "distribution; each is encoded here as an independent lognormal marginal with the same mean",
    "and CV, so the joint shape of the NPAG density is not recoverable. The clearance units are",
    "printed as mL/min but can only be L/h (see the vignette). The additive residual-error",
    "magnitude is not reported and is fixed to zero. The paper's exposure-nephrotoxicity logistic",
    "model is not included because its coefficients are not printed.",
    sep = " "
  )
  reference <- paste(
    "Liu J, Tong SYC, Davis JS, Rhodes NJ, Scheetz MH; CAMERA2 Study Group.",
    "Vancomycin exposure and acute kidney injury outcome: a snapshot from the CAMERA2 study.",
    "Open Forum Infect Dis 2020;7(12):ofaa538. doi:10.1093/ofid/ofaa538.",
    "Structural model and parameter summaries from the Supplementary Data, section 'PK Modeling';",
    "population from Supplementary Table 1.",
    sep = " "
  )
  vignette <- "Liu_2020_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear (proportional) scaling of the central volume by WT/70, per the Supplementary Data",
        "'VC ... covariate-adjusted by normalized weight (weight/70kg)'. Supplementary Table 1:",
        "mean 79.8 kg (SD 24.1) in the 291-patient analysis population.",
        sep = " "
      ),
      source_name = "weight"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate, BSA-normalised",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The renal clearance arm is proportional to eGFR/120, per the Supplementary Data",
        "'CLR ... covariate-adjusted by ... eGFR (eGFR/120 mL/min/1.73 m2)'. 120 is an external",
        "normal-renal-function anchor, not the cohort median (71.8 mL/min/1.73 m2, IQR 38.4-98.7,",
        "Supplementary Table 1). The estimating equation for eGFR is not stated in the paper.",
        "Patients on dialysis at baseline were excluded from the analysis.",
        sep = " "
      ),
      source_name = "eGFR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 291L,
    n_studies = 1L,
    age_median = "64 years (IQR 49-78)",
    weight_mean = "79.8 kg (SD 24.1)",
    sex_female_pct = 34.4,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Adults with MRSA bacteraemia enrolled in the CAMERA2 randomised trial, receiving vancomycin",
      "(or daptomycin in a few cases) as standard therapy with or without (flu)cloxacillin or",
      "cefazolin; 115 in the (flu)cloxacillin group and 176 not (28 of whom received cefazolin).",
      sep = " "
    ),
    dose_range = paste(
      "Intravenous vancomycin per site practice with trough-guided adjustment; doses not reported.",
      "Mean 10.6 (SD 4.2) doses and 4.1 (SD 1.4) troughs per patient in the first 7 days after",
      "randomisation (Supplementary Table 1).",
      sep = " "
    ),
    regions = "27 study sites across multiple countries (CAMERA2 trial)",
    renal_function = paste(
      "Baseline creatinine median 0.97 mg/dL (IQR 0.75-1.63); baseline eGFR median 71.8",
      "mL/min/1.73 m2 (IQR 38.4-98.7); patients on dialysis at baseline excluded (n = 55).",
      sep = " "
    ),
    co_medication = "(flu)cloxacillin (n = 115) or cefazolin (n = 28) in combination arms",
    notes = paste(
      "Trough-only sampling, assumed drawn 15 minutes before the last dose of the day. Day-1 trough",
      "mean 14.1 (SD 7.5) mg/L and day-2 trough mean 17.6 (SD 8.6) mg/L; Bayesian posterior",
      "AUC0-24h median 227.3 (IQR 173.1-301.0) and AUC24-48h median 398.2 mg*h/L (Supplementary",
      "Table 1). The model's IIV is NPAG nonparametric; see the description.",
      sep = " "
    )
  )

  ini({
    # ------------------------------------------------------------------------
    # Supplementary Data, 'PK Modeling', last paragraph: "Unadjusted mean (CV%)
    # values for total VC (L), CLR (mL/min), CLINT (mL/min) were 118.5 (47.6),
    # 4.3 (56.2), and 0.73 (202.7), respectively." These are means and CVs of
    # the NPAG marginal support-point distributions of the covariate-free
    # coefficients ('unadjusted'). Each marginal is encoded as a lognormal with
    # the SAME mean and CV: omega^2 = log(1 + CV^2) and median = mean /
    # sqrt(1 + CV^2); the typical value below is that median.
    #
    # Clearance units: printed as mL/min, encoded as L/h. A renal arm of
    # 4.3 mL/min at eGFR 120 would be 3.6% of the filtration rate for a drug
    # that is almost entirely renally cleared, and the paper's own day-2 AUC
    # would then imply maintenance doses of ~40 mg. L/h is also the Pmetrics
    # unit for a clearance with time in hours. See vignette Errata.
    # ------------------------------------------------------------------------
    lcl_renal <- log(3.749); label("Renal clearance at eGFR = 120 mL/min/1.73 m2 (L/h)")
    # Supplementary Data, CLR mean 4.3 (CV 56.2%): 4.3 / sqrt(1 + 0.562^2) = 3.749
    lcl_nonrenal <- log(0.3230); label("Non-renal clearance intercept (L/h)")
    # Supplementary Data, CLINT mean 0.73 (CV 202.7%): 0.73 / sqrt(1 + 2.027^2) = 0.3230
    lvc <- log(107.0); label("Central volume at WT = 70 kg (L)")
    # Supplementary Data, VC mean 118.5 L (CV 47.6%): 118.5 / sqrt(1 + 0.476^2) = 107.0

    # Inter-individual variability: one independent lognormal marginal per
    # NPAG parameter, omega^2 = log(1 + CV^2). The NPAG joint density's
    # correlations are not reported, so the etas are uncorrelated.
    # Supplementary Data, CLR CV 56.2%: log(1 + 0.562^2) = 0.2745
    etalcl_renal ~ 0.2745
    # Supplementary Data, CLINT CV 202.7%: log(1 + 2.027^2) = 1.6309
    etalcl_nonrenal ~ 1.6309
    # Supplementary Data, VC CV 47.6%: log(1 + 0.476^2) = 0.2042
    etalvc ~ 0.2042

    # Supplementary Data: "Observations were weighted using an additive
    # variance model to capture process noise." The additive term (Pmetrics
    # lambda) and the assay-error polynomial are not reported, so the additive
    # SD is fixed to zero. See vignette Errata.
    addSd <- fixed(0); label("Additive residual SD; not reported in the source (mg/L)")
  })
  model({
    # Supplementary Data: "CLT comprised renal (CLR) and non-renal (CLINT, as
    # an intercept) clearance. VC and CLR were covariate-adjusted by normalized
    # weight (weight/70kg) and ... eGFR (eGFR/120 mL/min/1.73 m2), respectively."
    cl_renal <- exp(lcl_renal + etalcl_renal) * (CRCL / 120)
    cl_nonren <- exp(lcl_nonrenal + etalcl_nonrenal)
    cl <- cl_renal + cl_nonren
    vc <- exp(lvc + etalvc) * (WT / 70)

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
