Rhee_2017_busulfan <- function() {
  description <- paste(
    "One-compartment population PK model for once-daily intravenous busulfan",
    "in pediatric patients undergoing allogeneic hematopoietic stem cell",
    "transplantation (Rhee 2017). Volume of distribution scales with BSA as a",
    "power function (exponent 1.26) and clearance scales with BSA (exponent",
    "1.07, both normalized to 1.73 m^2), exponential age maturation (reaching",
    "50% of adult clearance at 0.326 years), AST (power exponent -0.035,",
    "normalized to 40 U/L), and conditioning day (clearance reduced by 5.5%,",
    "13.1%, and 8.1% on days 2, 3, and 4 relative to day 1). Includes",
    "correlated log-normal IIV on CL and V, inter-occasion variability on CL",
    "across the four treatment days, and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Rhee SJ, Lee JW, Yu KS, Hong KT, Choi JY, Hong CR, Park KD, Shin HY,",
    "Song SH, Kang HJ, Lee H. Pediatric patients undergoing hematopoietic",
    "stem cell transplantation can greatly benefit from a novel once-daily",
    "intravenous busulfan dosing nomogram. Am J Hematol. 2017;92(7):607-613.",
    "doi:10.1002/ajh.24734. PMID: 28370238.",
    sep = " "
  )
  vignette <- "Rhee_2017_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "busulfan",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to 1.73 m^2 in power functions on both V (exponent 1.26)",
        "and CL (exponent 1.07), Table 2 footnotes a and b. Cohort mean 1.06 m^2",
        "(range 0.37-1.92 m^2, Section 3.1). The paper does not state which BSA",
        "formula was used.",
        sep = " "
      ),
      source_name = "BSA"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the exponential maturation factor on CL:",
        "1 - exp((-0.693 / thalf_age_cl) * AGE), reaching 50% of adult CL at",
        "0.326 years and approximately adult CL at 2.3 years (Table 2 footnote b,",
        "Section 3.2). Cohort range 0.6-22.2 years (96.4% < 18 years; 5 patients",
        "or 3.6% < 1 year).",
        sep = " "
      ),
      source_name = "AGE"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Normalized to 40 IU/L (equivalent to U/L) in a power function on CL",
        "with exponent -0.035 (Table 2 footnote b). At AST 93.0 IU/L, CL",
        "decreases to 97.1% of that at 40 IU/L (Section 3.2).",
        sep = " "
      ),
      source_name = "AST"
    ),
    OCC = list(
      description = "Integer-valued conditioning day / dosing occasion (1 = day 1, 2 = day 2, 3 = day 3, 4 = day 4)",
      units = "(count)",
      type = "categorical",
      reference_category = "1 (day 1; DAYF = 0)",
      notes = paste(
        "Each treatment day of the 4-day once-daily conditioning course is one",
        "occasion (Methods Section 2.2: 'occasion was defined as a treatment day').",
        "Decomposed inside model() into oc1..oc4 to select both the day-specific",
        "fractional CL reduction DAYF (0 on day 1, 0.055 on day 2, 0.131 on day 3,",
        "0.081 on day 4; Table 2) and the corresponding IOV eta on log CL",
        "(etaiov_cl_1..4, shared variance). Records with OCC outside 1..4 carry",
        "DAYF = 0 and zero IOV.",
        sep = " "
      ),
      source_name = "DAYF / occasion"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested as a continuous candidate covariate in stepwise forward selection / backward elimination (Methods Section 2.2) and not retained in the final model (BSA was selected). Cohort mean 32.8 kg (range 7.4-76.2 kg, Section 3.1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Tested as a continuous candidate covariate (Methods Section 2.2) and not retained in the final model. Cohort mean 126.9 cm (range 65.2-181.9 cm, Section 3.1)."
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Tested as a continuous candidate covariate (Methods Section 2.2) and not retained in the final model. Baseline distribution was reported only in Supporting Information Table S1."
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Tested as a continuous candidate covariate (Methods Section 2.2) and not retained in the final model. Baseline distribution was reported only in Supporting Information Table S1."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = "Tested as a continuous candidate covariate (Methods Section 2.2) and not retained in the final model. Baseline distribution was reported only in Supporting Information Table S1."
    ),
    FERRITIN_BL = list(
      description = "Serum ferritin",
      units = "ug/L",
      type = "continuous",
      notes = "Tested as a continuous candidate covariate (Methods Section 2.2). An inverse relationship with busulfan CL entered during forward selection but failed backward elimination (P <= 0.01) and was removed from the final model (Discussion, p. 612)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "categorical",
      notes = "Tested as a categorical candidate covariate (Methods Section 2.2) and not retained in the final model. 67 of 137 patients (48.9%) were female (Section 3.1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 137L,
    n_studies = 1L,
    n_observations = 2183L,
    age_range = "0.6-22.2 years (96.4% < 18 years; 5 patients or 3.6% < 1 year)",
    weight_range = "7.4-76.2 kg",
    weight_mean = "32.8 kg",
    height_range = "65.2-181.9 cm",
    height_mean = "126.9 cm",
    bsa_range = "0.37-1.92 m^2",
    bsa_mean = "1.06 m^2",
    sex_female_pct = 48.9,
    race_ethnicity = c(Asian_Korean = 100),
    disease_state = "Pediatric and young adult patients undergoing allogeneic hematopoietic stem cell transplantation (HSCT); most frequent diagnosis was acute leukemia (70.8%).",
    dose_range = paste(
      "Once-daily 3-h IV infusion for 4 consecutive days with TDM: day 1 at",
      "80 mg/m^2 (< 1 year) or 120 mg/m^2 (>= 1 year); days 2-3 adjusted to",
      "target daily AUC 18.75 mg*h/L; day 4 adjusted to target cumulative",
      "4-day AUC 75 mg*h/L.",
      sep = " "
    ),
    regions = "Korea (single center: Seoul National University Children's Hospital, Seoul)",
    notes = paste(
      "Source: Rhee 2017 Sections 2.1, 3.1, and Discussion (full baseline",
      "demographics table was in Supporting Information Table S1, not supplied).",
      "137 patients (70 males, 67 females), 2,183 concentrations sampled at 0, 1,",
      "2, and 4 h after the end of the 3-h infusion. NONMEM 7.2, FOCE with",
      "Interaction; 1,000-replicate bootstrap and pcVPC in PsN 3.6.2.",
      "Single Korean center; race/ethnicity not separately tabulated.",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters -- Table 2 (p. 610)
    # Volume: V = theta1 * (BSA / 1.73)^theta5 (Table 2 footnote a)
    lvc <- log(43.8)
    label("Volume of distribution at BSA 1.73 m^2 (L)") # Table 2 'theta1; typical V value with BSA 1.73 m2' = 43.8 (RSE 3.5%)
    cov_bsa_vc <- 1.26
    label("Power exponent of BSA/1.73 on V (unitless)") # Table 2 'theta5; BSA exponent for V' = 1.26 (RSE 3.4%)

    # Clearance: CL = theta2 * (BSA/1.73)^theta6 * (1 - exp((-0.693/theta7)*AGE)) * (AST/40)^theta8 * (1 - DAYF)
    lcl <- log(10.7)
    label("Mature clearance on day 1 at BSA 1.73 m^2 and AST 40 U/L (L/h)") # Table 2 'theta2; typical CL value for a BSA of 1.73 m2' = 10.7 (RSE 3.8%)
    cov_bsa_cl <- 1.07
    label("Power exponent of BSA/1.73 on CL (unitless)") # Table 2 'theta6; BSA exponent for CL' = 1.07 (RSE 5.2%)
    thalf_age_cl <- 0.326
    label("Age reaching 50% of adult CL in exponential maturation (year)") # Table 2 'theta7; Age reaching 50% of adult CL' = 0.326 (RSE 27.5%)
    cov_ast_cl <- -0.035
    label("Power exponent of AST/40 on CL (unitless)") # Table 2 'theta8; AST exponent for CL' = -0.035 (RSE 38.8%)

    # Conditioning-day fractional reduction of CL relative to day 1 (DAYF = 0 on day 1)
    cov_occ2_cl <- 0.055
    label("Fractional reduction of CL on day 2 relative to day 1 (fraction)") # Table 2 'theta9; reduction of CL on day 2' = 0.055 (RSE 25.5%)
    cov_occ3_cl <- 0.131
    label("Fractional reduction of CL on day 3 relative to day 1 (fraction)") # Table 2 'theta10; reduction of CL on day 3' = 0.131 (RSE 9.8%)
    cov_occ4_cl <- 0.081
    label("Fractional reduction of CL on day 4 relative to day 1 (fraction)") # Table 2 'theta11; reduction of CL on day 4' = 0.081 (RSE 18.2%)

    # Inter-individual variability (IIV) -- Table 2 reports %CV; converted via
    # omega^2 = log(1 + CV^2). The Table 2 row 'Correlation between IIV on CL and V'
    # = 0.0405 (RSE 15.8%, bootstrap 95% CI 0.0272-0.0523) is the off-diagonal
    # covariance on the omega scale (Section 3.2: 'A covariance term between the
    # IIVs of CL and V was also estimated'), corresponding to r = 0.767.
    etalcl + etalvc ~ c(
      log(1 + 0.240^2),
      0.0405,
      log(1 + 0.226^2)
    ) # Table 2 'IIV for CL (%CV)' = 24.0, 'Correlation between IIV on CL and V' = 0.0405 (covariance), 'IIV for V (%CV)' = 22.6

    # Inter-occasion variability (IOV) on CL across the 4 treatment days --
    # Table 2 reports a single shared IOV CL (%CV) = 10.4 (RSE 6.6%);
    # log(1 + 0.104^2) = 0.010758. Occasions 2-4 share the occasion-1 variance.
    etaiov_cl_1 ~ log(1 + 0.104^2) # Table 2 'IOV CL (%CV)' = 10.4 (RSE 6.6%) -> log(1 + 0.104^2) = 0.010758
    etaiov_cl_2 ~ fixed(0.010758) # shared IOV variance across treatment days (day 2)
    etaiov_cl_3 ~ fixed(0.010758) # shared IOV variance across treatment days (day 3)
    etaiov_cl_4 ~ fixed(0.010758) # shared IOV variance across treatment days (day 4)

    # Residual error -- Table 2
    propSd <- 0.0787
    label("Proportional residual error (fraction)") # Table 2 'Proportional error (%CV)' = 7.87 (RSE 6.8%)
  })

  model({
    # 1. Derived covariate terms
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)

    iov_cl <- oc1 * etaiov_cl_1 +
      oc2 * etaiov_cl_2 +
      oc3 * etaiov_cl_3 +
      oc4 * etaiov_cl_4

    # Table 2 footnote b: DAYF = 0 on day 1; theta9, theta10, theta11 on days 2, 3, 4
    dayf <- cov_occ2_cl * oc2 + cov_occ3_cl * oc3 + cov_occ4_cl * oc4

    # Exponential age maturation (Table 2 footnote b, constant 0.693 as printed)
    mat_cl <- 1 - exp((-0.693 / thalf_age_cl) * AGE)

    # 2. Individual PK parameters
    cl <- exp(lcl + etalcl + iov_cl) *
      (BSA / 1.73)^cov_bsa_cl *
      mat_cl *
      (AST / 40)^cov_ast_cl *
      (1 - dayf)
    vc <- exp(lvc + etalvc) * (BSA / 1.73)^cov_bsa_vc

    # 3. Micro-constants
    kel <- cl / vc

    # 4. One-compartment IV ODE (3-h IV infusion into central)
    d/dt(central) <- -kel * central

    # 5. Observation and error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
