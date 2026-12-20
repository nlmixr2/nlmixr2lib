Rolan_2025_emestedastat <- function() {
  description <- "One-compartment oral population PK model with absorption lag time for emestedastat (UE2343, Xanamem) in healthy volunteers, cognitively normal older volunteers, and patients with Alzheimer disease (Rolan 2025). Apparent volume of distribution scales linearly with body weight (allometric exponent 1.00, 70 kg standard reference weight assumed); clearance, absorption rate, and absorption lag time are covariate-free. Diagonal between-subject variability is encoded on all four parameters from Table 2; off-diagonal omega covariances, study-specific Day-1 relative bioavailability terms, and residual unexplained variability were not published in the source."
  reference <- paste(
    "Rolan P, Seckl J, Taylor J, Harrison J, Maruff P, Woodward M, Mills R,",
    "Jaros M, Hilt D. Clinical Pharmacology and Approach to Dose Selection of",
    "Emestedastat, a Novel Tissue Cortisol Synthesis Inhibitor for the",
    "Treatment of Central Nervous System Disease. Clin Pharmacol Drug Dev.",
    "2025;14(2):105-115. doi:10.1002/cpdd.1496.",
    sep = " "
  )
  vignette <- "Rolan_2025_emestedastat"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot   = list(analyte = "emestedastat", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "emestedastat", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Linear power scaling on V/F with exponent 1.00 (Rolan 2025 Table 2). The paper did not state the centering weight; standard 70 kg adult reference weight is assumed.",
      source_name        = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description        = "Subject age",
      units              = "years",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Screened as a candidate covariate in the population PK analysis (Rolan 2025 Methods); not retained in the final model.",
      source_name        = "age"
    ),
    SEXF = list(
      description        = "Female sex indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "male",
      notes              = "Screened as a candidate covariate in the population PK analysis (Rolan 2025 Methods); not retained in the final model.",
      source_name        = "sex"
    ),
    DIS_AD = list(
      description        = "Alzheimer disease patient indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (healthy volunteers and cognitively normal older volunteers)",
      notes              = "Screened as healthy versus Alzheimer disease in the population PK analysis (Rolan 2025 Methods); not retained in the final model (PK was consistent across all three study populations).",
      source_name        = "healthy versus AD"
    )
  )

  population <- list(
    species          = "human",
    n_subjects       = 138L,
    n_studies        = 3L,
    n_concentrations = 1087L,
    age_range        = "50-75 years in XanaHES (ACW0003); not reported for the pooled PPK cohort",
    disease_state    = "Pooled healthy volunteers (n = 18, ACW0001 MAD), cognitively normal older volunteers (n = 30, ACW0003 XanaHES), and patients with mild Alzheimer disease (n = 90, ACW0002 XanADu)",
    dose_range       = "10 mg QD for 12 weeks (ACW0002 XanADu); 20 mg QD for 12 weeks (ACW0003 XanaHES); 10, 20, or 35 mg BID (20, 40, or 70 mg/day) for 9 days plus 1 dose on Day 10 (ACW0001 MAD)",
    regions          = "Australia, UK, USA (sites detailed in Supplemental Table S1)",
    notes            = "Pooled NONMEM 7.3.0 (MC-IMP-EM with M3 BLQ handling) population PK analysis across three clinical trials (ACW0001, ACW0002, ACW0003; Rolan 2025 Methods and Tables 1-2). Baseline body weight, sex, and race summaries were not tabulated in the publication."
  )

  ini({
    # Structural parameters (Rolan 2025 Table 2, final PPK model)
    lcl   <- log(4.76);  label("Apparent clearance (L/h)")                                                  # Rolan 2025 Table 2: CL/F = 4.76 L/h (9.73% RSE, 95% CI 3.85-5.67)
    lvc   <- log(64.3);  label("Apparent volume of distribution at 70 kg reference weight (L)")             # Rolan 2025 Table 2: V/F = 64.3 L (4.70% RSE, 95% CI 58.4-70.2)
    lka   <- log(1.74);  label("First-order absorption rate constant (1/h)")                                # Rolan 2025 Table 2: ka = 1.74 h^-1 (92.5% RSE, 95% CI -1.42 to 4.90)
    ltlag <- log(0.900); label("Absorption lag time (h)")                                                   # Rolan 2025 Table 2: ALAG = 0.900 h (38.1% RSE, 95% CI 0.228-1.57)

    # Covariate effect (Rolan 2025 Table 2: WT on V/F = 1.00, no RSE/CI reported)
    e_wt_vc <- fixed(1.00); label("Power exponent of body weight on apparent volume of distribution (unitless)")  # Rolan 2025 Table 2: WT on V/F = 1.00 (no RSE or 95% CI)

    # Between-subject variability (Rolan 2025 Table 2: CV% converted via omega^2 = log(CV^2 + 1)).
    # Methods states a full omega block was estimated, but off-diagonal covariances were not reported
    # in Table 2 or the supplement and are therefore omitted (diagonal omega encoded).
    etalcl   ~ 0.224745  # Rolan 2025 Table 2: CL/F BPV 50.2% CV (shrinkage 3.77%), omega^2 = log(0.502^2 + 1)
    etalvc   ~ 0.103369  # Rolan 2025 Table 2: V/F BPV 33.0% CV (shrinkage 12.8%), omega^2 = log(0.330^2 + 1)
    etalka   ~ 0.235250  # Rolan 2025 Table 2: ka BPV 51.5% CV (shrinkage 32.1%), omega^2 = log(0.515^2 + 1)
    etaltlag ~ 0.453978  # Rolan 2025 Table 2: ALAG BPV 75.8% CV (shrinkage 22.2%), omega^2 = log(0.758^2 + 1)

    # Residual unexplained variability was not published in Rolan 2025 or its supplement;
    # encoded as 0 rather than invented.
    propSd <- fixed(0); label("Proportional residual SD; not published in the source (fraction)")           # Rolan 2025: residual unexplained variability not reported
  })

  model({
    # Individual PK parameters (Rolan 2025 Methods and Table 2; 70 kg reference weight assumed).
    # Study-specific Day-1 relative bioavailability terms fitted for XanADu and XanaHES were not
    # tabulated in Table 2 and are omitted (nominal F = 1; apparent CL/F and V/F).
    cl   <- exp(lcl   + etalcl)
    vc   <- exp(lvc   + etalvc) * (WT / 70)^e_wt_vc
    ka   <- exp(lka   + etalka)
    tlag <- exp(ltlag + etaltlag)

    kel <- cl / vc

    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    alag(depot) <- tlag

    # Dose in mg, volume in L -> mg/L = ug/mL; multiply by 1000 for ng/mL
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
