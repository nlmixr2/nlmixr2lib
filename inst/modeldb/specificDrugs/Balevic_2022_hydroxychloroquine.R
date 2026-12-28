Balevic_2022_hydroxychloroquine <- function() {
  description <- paste(
    "One-compartment population PK model for oral hydroxychloroquine in",
    "serum of pregnant and postpartum women with systemic lupus erythematosus",
    "(Balevic 2022; n = 22 pregnancies, 55 serum samples in the evaluable PK",
    "cohort). First-order oral absorption with fixed absorption rate constant",
    "and lag time, apparent clearance scaling as a power function of pregnancy",
    "stage code (postpartum = 1, first trimester = 2, second trimester = 3,",
    "third trimester = 4, derived from canonical EGA) with log-normal IIV,",
    "apparent volume scaling with body weight relative to 70 kg, and",
    "proportional residual error. Doses are labelled hydroxychloroquine",
    "sulfate milligrams and concentrations are serum hydroxychloroquine in",
    "ng/mL.",
    sep = " "
  )
  reference <- paste(
    "Balevic SJ, Weiner D, Clowse MEB, Eudy AM, Maharaj AR, Hornik CP,",
    "Cohen-Wolkowiez M, Gonzalez D (2022). Hydroxychloroquine PK and",
    "exposure-response in pregnancies with lupus: the importance of",
    "adherence for neonatal outcomes. Lupus Science & Medicine 9(1):e000602.",
    "doi:10.1136/lupus-2021-000602.",
    sep = " "
  )
  vignette <- "Balevic_2022_hydroxychloroquine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying visit body weight; normalised to 70 kg as",
        "(WT / 70)^cov_wt_vc on apparent volume of distribution V/F (Results;",
        "Supplemental Table 1). Missing visit weights (3.6% of PK visits)",
        "were imputed with the closest known weight for each patient",
        "(Supplemental Methods). Median (IQR) across PK subgroup visits:",
        "81.1 (65.7-100) kg (Table 1).",
        sep = " "
      ),
      source_name = "WT"
    ),
    EGA = list(
      description = "Estimated gestational age of the mother",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Used only to derive the paper's ordinal pregnancy-stage index",
        "(postpartum = 1, first trimester = 2, second trimester = 3,",
        "third trimester = 4) entering CL/F = tvCL * Trimester^cov_ega_cl;",
        "continuous gestational age in weeks was tested in Supplemental",
        "Table 2 and not retained. Per the EGA register entry, standard",
        "obstetric boundaries map EGA to stage: EGA <= 0 weeks ->",
        "postpartum (code 1, reference CL/F = 31.4 L/h); 0 < EGA < 14 weeks",
        "-> first trimester (code 2); 14 <= EGA < 28 weeks -> second",
        "trimester (code 3); EGA >= 28 weeks -> third trimester (code 4).",
        "Balevic 2022 does not print the numeric Trimester coding in prose,",
        "but Table 2 mean EBE CL/F ratios relative to postpartum",
        "(42.1/33.2 = 1.268, 48.8/33.2 = 1.470, 53.0/33.2 = 1.596) match",
        "2^0.34 = 1.266, 3^0.34 = 1.453, and 4^0.34 = 1.602, confirming",
        "the 1/2/3/4 coding.",
        sep = " "
      ),
      source_name = "Trimester"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Computed as ((140 - age) * WT) / (72 * serum creatinine) * 0.85",
        "(Supplemental Methods). Screened on CL/F as a power function in",
        "Supplemental Table 2 (Forward Step 1 dOFV = -0.273; Forward",
        "Step 3 dOFV = -0.363); not retained.",
        sep = " "
      ),
      source_name = "creatinine clearance"
    ),
    LN = list(
      description = "Active lupus nephritis within the last 3 years",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no active lupus nephritis in last 3 years)",
      notes = paste(
        "Present in 2/22 (9.1%) pregnancies in the PK subgroup (Table 1).",
        "Screened on CL/F as an exponential shift in Supplemental Table 2",
        "(Forward Step 1 dOFV = -0.002; Forward Step 3 dOFV = -0.567);",
        "not retained.",
        sep = " "
      ),
      source_name = "Lupus Nephritis"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "hydroxychloroquine",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 2L,
    age_median = "32 years (IQR 28.9-34.6 years; full cohort median 31 years, IQR 27.5-34.3)",
    weight_median = "81.1 kg (IQR 65.7-100 kg across PK visits; full cohort median 79.4 kg, IQR 66.7-96.3)",
    sex_female_pct = 100,
    race_ethnicity = c(White = 40.9, Black = 54.5, Other = 4.5),
    disease_state = paste(
      "Pregnant and postpartum women with systemic lupus erythematosus (SLE;",
      "1 woman in the full cohort reclassified as mixed connective tissue",
      "disease), 9.1% (2/22) with active lupus nephritis within the last",
      "3 years in the PK subgroup (Table 1).",
      sep = " "
    ),
    dose_range = paste(
      "Oral hydroxychloroquine sulfate 400 mg/day (74.5% of PK visits),",
      "200 mg/day (9.1%), or other daily doses (16.4%), dosed q24h (70.9%)",
      "or q12h (29.1%) for at least 3 months prior to first pregnancy visit",
      "and throughout pregnancy (Table 1).",
      sep = " "
    ),
    regions = "USA (two prospective observational registries at Duke University, Durham, North Carolina)",
    co_medication = paste(
      "Concomitant prednisone at 25.5% of PK visits (median 7.5 mg, IQR",
      "5-13.4 mg) and azathioprine at 30.9% of PK visits (Table 1).",
      sep = " "
    ),
    renal_function = "Median serum creatinine 0.7 mg/dL (IQR 0.6-0.8 mg/dL across PK visits; Table 1)",
    notes = paste(
      "Demographics for the evaluable PK subgroup (Table 1: 22 women,",
      "22 pregnancies, 55 serum samples with known HCQ dosing times and",
      "serum HCQ > 100 ng/mL; 7 first-trimester, 23 second-trimester,",
      "11 third-trimester, 14 postpartum visits). Full study cohort was",
      "56 women, 61 pregnancies, 202 visits (postpartum visits occurred at",
      "median 6 weeks, range 2-38 weeks). Multiple gestations were excluded.",
      sep = " "
    )
  )

  ini({
    # Structural parameters (Supplemental Table 1; Supplemental Methods p. 1)
    lka <- fixed(log(1.4)); label("First-order absorption rate constant, from prior literature (1/h)") # Supplemental Table 1 'Ka (1/hr)' = 1.4 (fixed); Supplemental Methods p. 1
    ltlag <- fixed(log(0.4)); label("Absorption lag time, from Lim 2009 and Morita 2016 (h)") # Supplemental Table 1 'Tlag (hr)' = 0.4 (fixed); Supplemental Methods p. 1
    lcl <- log(31.4); label("Apparent clearance CL/F postpartum (L/h)") # Supplemental Table 1 'CL/F (L/hr), postpartum' = 31.4 (CV 19.5%)
    lvc <- log(21041); label("Apparent volume of distribution V/F at 70 kg (L)") # Supplemental Table 1 'V/F (L/70kg)' = 21,041 (CV 43.4%)

    # Covariate effects (Results equations; Supplemental Table 1)
    cov_wt_vc <- 2.4; label("Allometric power exponent of body weight on V/F (unitless)") # Supplemental Table 1 'Weight on V/F' = 2.4 (CV 35.3%)
    cov_ega_cl <- 0.34; label("Power exponent of pregnancy stage code on CL/F (unitless)") # Supplemental Table 1 'Trimester on CL/F' = 0.34 (CV 56.6%)

    # Inter-individual variability (Supplemental Table 1; exponential model,
    # omega^2 = log(CV^2 + 1) = log(0.347^2 + 1) = 0.11369)
    etalcl ~ log(0.347^2 + 1) # Supplemental Table 1 'Inter-Individual Variability (%CV), CL' = 34.7%

    # Residual error (Supplemental Table 1; Discussion)
    propSd <- 0.204; label("Proportional residual error (fraction)") # Supplemental Table 1 'Proportional error (%)' = 20.4%
  })

  model({
    # 1. Derived covariate terms
    # Map maternal estimated gestational age (EGA, weeks) to the paper's
    # ordinal pregnancy-stage index entering CL/F = tvCL * Trimester^cov_ega_cl:
    # postpartum (EGA <= 0) = 1, first trimester (0 < EGA < 14) = 2,
    # second trimester (14 <= EGA < 28) = 3, third trimester (EGA >= 28) = 4.
    trimester_code <- ifelse(
      EGA <= 0, 1,
      ifelse(EGA < 14, 2, ifelse(EGA < 28, 3, 4))
    )

    # 2. Individual PK parameters
    ka <- exp(lka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) * trimester_code^cov_ega_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 3. Micro-constants
    kel <- cl / vc

    # 4. ODE system (one-compartment oral model with lag time)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observation and residual error (1 mg/L = 1000 ng/mL)
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
