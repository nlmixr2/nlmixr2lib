Ye_2026_rosuvastatin <- function() {
  description <- paste(
    "One-compartment oral population PK model for rosuvastatin in hospitalized",
    "older adults (aged >= 60 years) with serum coproporphyrin I and frailty",
    "status covariates on apparent oral clearance (Ye 2026)",
    sep = " "
  )
  reference <- paste(
    "Ye M, Li L, Zhu M, Xu W, Zhu X, Xie L, He Q, Zhu X, Xiang X, Xie J.",
    "Associations of Coproporphyrin I with Rosuvastatin Pharmacokinetics and",
    "Frailty: A Population Pharmacokinetic and Machine Learning Study.",
    "Drug Des Devel Ther. 2026;20:654474. doi:10.2147/DDDT.S654474.",
    sep = " "
  )
  vignette <- "Ye_2026_rosuvastatin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "rosuvastatin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rosuvastatin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    COPROPORPHYRIN_I = list(
      description = "Serum coproporphyrin I concentration (endogenous OATP1B biomarker)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Single post-dose serum sample collected per participant paired with",
        "the rosuvastatin PK measurement (most samples obtained > 6 h after",
        "the last dose, predominantly 6-8 h, up to ~14 h; Ye 2026 Methods).",
        "Enters CL/F as a power covariate centered at 0.607 ng/mL (Eq. 1).",
        "Assay calibration range 0.10-5.00 ng/mL (LLOQ 0.10 ng/mL).",
        sep = " "
      ),
      source_name = "CPI"
    ),
    DIS_FRAIL = list(
      description = "Binary clinical frailty status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-frail)",
      notes = paste(
        "Time-fixed per subject, assessed during inpatient geriatric",
        "evaluation using the FRAIL scale and Fried frailty phenotype (each",
        "scored 0-5: 0 robust, 1-2 prefrail, 3-5 frail; Supplementary Table",
        "S1). Coded 1 = frail (frail_level code 2) and 0 = non-frail",
        "(frail_level codes 0-1). Multiplicative factor on CL/F via",
        "cov_dis_frail_cl^DIS_FRAIL (Eq. 1).",
        sep = " "
      ),
      source_name = "FRAIL"
    )
  )

  covariatesDataExcluded <- list(
    AST = list(
      description = "Serum aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in stepwise covariate modeling on CL/F (delta OFV -5.197",
        "from base; -2.856 added to frailty; -1.479 added to frailty + CPI;",
        "below inclusion threshold and not retained; Supplementary Table S2).",
        sep = " "
      ),
      source_name = "AST"
    ),
    DBIL = list(
      description = "Serum direct bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in stepwise covariate modeling on CL/F (delta OFV -4.429",
        "from base; -2.457 added to frailty; -0.021 added to frailty + CPI;",
        "below inclusion threshold and not retained; Supplementary Table S2).",
        sep = " "
      ),
      source_name = "DBIL"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 1L,
    age_range = ">= 60 years (57.5% aged 60-79 years; 42.5% aged >= 80 years; n = 73 descriptive cohort)",
    weight_range = "35.0-108.0 kg",
    weight_median = "65.0 kg",
    height_range = "141.0-179.0 cm",
    height_median = "160.0 cm",
    sex_female_pct = 61.6,
    race_ethnicity = "Chinese hospitalized patients (Shanghai Fifth People's Hospital)",
    disease_state = "Hospitalized older adults (aged >= 60 years) in general medicine wards receiving rosuvastatin (64.4% frail, 35.6% non-frail in descriptive PK cohort)",
    dose_range = "5 mg (64.4%) or 10 mg (35.6%) oral rosuvastatin",
    regions = "China (single center: Shanghai Fifth People's Hospital)",
    cpi_summary = "Full cohort (n = 122, Supplementary Table S3): median 0.730 [IQR 0.546-0.967] ng/mL in frail (n = 50) vs 0.425 [IQR 0.333-0.574] ng/mL in non-frail (n = 72); PK model centering reference 0.607 ng/mL",
    notes = "Table 1 summarizes n = 73 descriptive PK participants; 1 BLQ concentration (< 0.05 ng/mL) was excluded leaving n = 72 with 1 serum sample each (mostly 6-8 h post-dose, up to ~14 h) in the final NONMEM model."
  )

  ini({
    lka <- fixed(log(0.318)); label("First-order absorption rate constant, from Zhao et al. 2025 (1/h)") # Table 2, Ka = 0.318 h^-1 (FIX); Methods ref 18
    lcl <- log(77.2); label("Apparent oral clearance for non-frail patient at 0.607 ng/mL CPI (L/h)") # Table 2, CL/F = 77.2 L/h (RSE 21%)
    lvc <- log(795); label("Apparent central volume of distribution (L)") # Table 2, V/F = 795 L (RSE 33.7%)

    cov_dis_frail_cl <- 0.472; label("Multiplicative frailty factor on CL/F (unitless)") # Table 2, Frailty factor on CL/F = 0.472 (RSE 24.6%); Eq. 1
    cov_coproporphyrin_i_cl <- -0.566; label("Power exponent of coproporphyrin I on CL/F (unitless)") # Table 2, CPI exponent on CL/F = -0.566 (RSE 40.6%); Eq. 1

    etalcl ~ 0.721 # Table 2, 'Between-subject variance on log CL/F' = 0.721 (RSE 14.0%, shrinkage 2.24%)

    propSd <- fixed(0.2); label("Proportional residual error SD (fraction)") # Table 2, Proportional error SD = 0.2 (FIX); Methods
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (cov_dis_frail_cl^DIS_FRAIL) * (COPROPORPHYRIN_I / 0.607)^cov_coproporphyrin_i_cl
    vc <- exp(lvc)

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L -> central/vc is mg/L = ug/mL; * 1000 gives ng/mL
    Cc <- (central / vc) * 1000
    Cc ~ prop(propSd)
  })
}
