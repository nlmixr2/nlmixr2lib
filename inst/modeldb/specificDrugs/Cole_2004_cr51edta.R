Cole_2004_cr51edta <- function() {
  description <- paste(
    "Population model of 51Cr-EDTA clearance (taken as the measured",
    "glomerular filtration rate, GFR) in paediatric cancer patients",
    "aged 10 months to 19.8 years (Cole 2004 Br J Cancer, final",
    "'creatinine model'). The typical clearance is a linear-additive",
    "function of body weight and serum creatinine,",
    "CL = 36.76 + 1.91 * WT - 0.47 * CREAT (mL/min), with exponential",
    "between-subject variability on CL (CV 28%). The paper fitted a",
    "one-compartment IV-bolus model to plasma 51Cr-EDTA counts but did",
    "not report the volume of distribution, its variability or the",
    "residual error, so the model is algebraic: it predicts an",
    "individual GFR (mL/min) from the covariates and has no",
    "compartments or dosing.",
    sep = " "
  )
  reference <- paste(
    "Cole M, Price L, Parry A, Keir MJ, Pearson ADJ, Boddy AV, Veal GJ.",
    "Estimation of glomerular filtration rate in paediatric cancer",
    "patients using 51CR-EDTA population pharmacokinetics.",
    "Br J Cancer. 2004;90(1):60-64. doi:10.1038/sj.bjc.6601484.",
    sep = " "
  )
  vignette <- "Cole_2004_cr51edta"
  units <- list(
    time = "n/a (algebraic model; GFR does not depend on time)",
    dosing = "n/a (no dosing; the 51Cr-EDTA bolus is not modelled)",
    concentration = "n/a (output gfr is a clearance in mL/min)",
    clearance = "mL/min"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the typical CL as a linear-additive term (1.91 mL/min",
        "per kg; Cole 2004 Table 3 'Creatinine model'), not as a power",
        "function. Weight was preferred to body surface area because",
        "BSA estimates rely on height, which is hard to measure in small",
        "children (Results). Modelling-set median 33.2 kg, range 8.4 to",
        "93.7 kg (Table 2)."
      ),
      source_name = "Wt"
    ),
    CREAT = list(
      description = "Serum creatinine, measured at the time of the 51Cr-EDTA clearance",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters the typical CL as a linear-additive term (-0.47 mL/min",
        "per umol/L; Cole 2004 Table 3 'Creatinine model'); there is no",
        "centring value. Modelling-set median 59.5 umol/L, range 32 to",
        "99 umol/L (Table 2)."
      ),
      source_name = "SCr"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Did not improve the creatinine model (Results). Used only by",
        "the re-estimated 'Cockcroft function' and 'Jelliffe function'",
        "and the Schwartz equation of Cole 2004 Table 3, which are",
        "evaluated in the vignette as comparators."
      )
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened in the forward selection, not retained (Results).",
        "Table 3 codes Sex = 1 for male; the comparator formulas in the",
        "vignette use 1 - SEXF."
      )
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Not screened on clearance; used only by the Leger and Schwartz comparator formulas of Table 3."
    ),
    BSA = list(
      description = "Body surface area (Boyd formula)",
      units = "m^2",
      type = "continuous",
      notes = paste(
        "Reduced the CL variability as much as weight (CV 61% to 32%)",
        "but weight was retained (Results). Used only by the Jelliffe",
        "and Schwartz comparator formulas of Table 3."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "0.8 to 19.8 years in the modelling set (median 10.5; Table 2)",
    weight_range = "8.4 to 93.7 kg in the modelling set (median 33.2; Table 2)",
    sex_female_pct = 48,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Children and adolescents treated for cancer (modelling set: 22",
      "bone tumour, 14 soft-tissue sarcoma, 6 neuroblastoma, 3 germ",
      "cell, 1 carcinoma, 4 other; Table 1). None had undergone",
      "nephrectomy."
    ),
    dose_range = "Single IV bolus of 51Cr-EDTA (tracer activity not reported)",
    regions = "United Kingdom (Royal Victoria Infirmary, Newcastle upon Tyne)",
    renal_function = "51Cr-EDTA clearance 14 to 198 mL/min in the modelling set (median 74; Table 2)",
    sampling = "Three plasma samples per child at medians of 67, 129 and 247 min after the bolus",
    notes = paste(
      "93 patients diagnosed 1990-2000 were split at random into a",
      "modelling set (n = 50; 26 male, 24 female) and a validation set",
      "(n = 43; 24 male, 19 female). Serum creatinine modelling-set",
      "median 59.5 umol/L (32-99). Fitted with NONMEM V (FOCE)."
    )
  )

  ini({
    # Cole 2004 Table 3 'Creatinine model': GFR = 36.76 + 1.91 x Wt - 0.47 x SCr
    # (mL/min; Wt in kg, SCr in umol/L). The intercept is positive, so it is
    # carried on the canonical log scale (lcl) with linear-additive slopes.
    lcl <- log(36.76)
    label("Intercept of the linear-additive typical CL (mL/min)") # Table 3 'Creatinine model' 36.76; Discussion 'GFR=36.76+1.91 x Wt-0.47 x SCr'
    cov_wt_cl <- 1.91
    label("Linear slope of CL on body weight (mL/min/kg)") # Table 3 'Creatinine model' 1.91 x Wt
    cov_creat_cl <- -0.47
    label("Linear slope of CL on serum creatinine (mL/min/(umol/L))") # Table 3 'Creatinine model' -0.47 x SCr

    # Exponential between-subject variability on CL, CV 28% in the creatinine
    # model (Results: 'resulting in a further reduction of the CV to 28%').
    etalcl ~ log(1 + 0.28^2) # Results, creatinine model CL CV 28%
  })

  model({
    # Typical 51Cr-EDTA clearance (Table 3 'Creatinine model').
    cl_tv <- exp(lcl) + cov_wt_cl * WT + cov_creat_cl * CREAT
    # Exponential between-subject error on clearance (Results).
    cl <- cl_tv * exp(etalcl)
    # 51Cr-EDTA clearance is taken as the GFR (Methods).
    gfr <- cl
  })
}
