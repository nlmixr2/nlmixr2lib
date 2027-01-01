Dvorak_2025_melphalan <- function() {
  description <- paste(
    "Two-compartment IV population PK model for melphalan in pediatric and",
    "young-adult hematopoietic cell transplant recipients (Dvorak 2025",
    "Supplementary Data): the Li 2022 model re-estimated on 68 patients, with",
    "fat-free mass (Al-Sallami pediatric equation, computed in the model from",
    "weight, height, age and sex) as the size descriptor on all four",
    "disposition parameters (fixed exponents 0.75 on CL and Q, 1 on V1 and V2,",
    "reference 25 kg) and a power effect of bedside-Schwartz creatinine",
    "clearance, capped at 120 mL/min/1.73 m^2, on CL. Correlated log-normal",
    "IIV on CL, V1 and V2; combined additive + proportional residual error on",
    "a single epsilon. Also integrates the cumulative plasma AUC",
    "(auc_central), the exposure metric Dvorak 2025 related to engraftment",
    "syndrome and GVHD."
  )
  reference <- paste(
    "Dvorak CC, Cho S, Cisneros GS, Higham CS, Chu J, Winestone LE,",
    "Temple WC, Kharbanda S, Shimano KA, Avagyan S, Pauerstein PT, Huang JN,",
    "Cheng G, Lalefar N, Aguayo-Hiraldo P, Keizer RJ, Pulsipher MA,",
    "Long-Boyle JR. High Melphalan Exposure Increases the Risk of",
    "Graft-Versus-Host Disease in Pediatric Patients Undergoing Alpha-Beta",
    "T-Cell Depleted Haploidentical Transplantation. Transplant Cell Ther.",
    "2025;31(6):384.e1-384.e15. doi:10.1016/j.jtct.2025.03.020.",
    "Model and final estimates from",
    "Supplementary Data ('NONMEM Final Model Code' and Supplementary",
    "Table 3), an update of Li S, et al. J Clin Pharmacol. 2022;62(7):873-882.",
    sep = " "
  )
  vignette <- "Dvorak_2025_melphalan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "melphalan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "melphalan", units = "mg", specimen = "plasma", verified = TRUE),
    auc_central = list(analyte = "melphalan", units = "mg*h/L", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only through the fat-free mass and BMI computed in model(). The NONMEM code uses actual weight even for obese patients whose melphalan dose was based on adjusted ideal body weight (Supplementary Table 11, patients 4 and 6).",
      source_name = "WT"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the BMI of the fat-free-mass equation and the bedside Schwartz creatinine clearance (0.413 * HT / CREAT).",
      source_name = "HT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only the sex-specific maturation term of the Al-Sallami fat-free-mass equation. Age as a direct maturation covariate on the PK parameters was tested and not retained (Supplementary Data, 'Age and Maturation').",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Selects the female or male Al-Sallami fat-free-mass equation. The NONMEM code column SEX is 0 = female ('IF(SEX.EQ.0) THEN ; female:'), so SEXF = 1 - SEX. No coefficient multiplies it.",
      source_name = "SEX"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters CL through the bedside Schwartz creatinine clearance 0.413 * HT (cm) / CREAT (mg/dL), capped at 120 mL/min/1.73 m^2 and normalised to 100. The equation is applied at every age, including the young adults of the cohort. Observed 0.13-0.95 mg/dL (median 0.35; Supplementary Table 1).",
      source_name = "CR"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance (bedside Schwartz)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "Not an input column: the model derives it from HT and CREAT exactly as the NONMEM code does (CRCL = 0.413 * HT/CR). Observed 59.1-345 mL/min/1.73 m^2 (median 147; Supplementary Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 2L,
    age_range = "0.7-22.0 years",
    age_median = "8.12 years",
    weight_range = "7.66-116 kg",
    weight_median = "24.4 kg",
    height_range = "68-190 cm",
    sex_female_pct = 58.8,
    race_ethnicity = "Not reported for the PK cohort",
    disease_state = "Pediatric and young-adult autologous and allogeneic hematopoietic cell transplant recipients with malignant and nonmalignant disorders receiving melphalan in pre-transplant conditioning",
    dose_range = "Melphalan IV in conditioning; in the exposure-response cohort 140 mg/m^2 total over 2 days (70 mg/m^2 per day), 2.33 mg/kg per dose under 2 years of age or 10 kg, adjusted ideal body weight above 120% of ideal body weight",
    regions = "United States",
    renal_function = "Serum creatinine 0.13-0.95 mg/dL (median 0.35); bedside Schwartz CrCL 59.1-345 mL/min/1.73 m^2 (median 147)",
    notes = "Supplementary Table 1: 37 patients from the original Li 2022 data set and 31 new patients (the table's 'Number of patients' row prints the two counts swapped against its own sex counts, 15/22 and 13/18, and against the text), 28 male / 40 female combined. The new data contributed 61 evaluable concentrations, 9 below the 100 ng/mL LLOQ entered as 50 ng/mL. Fitted with NONMEM 7.4.1 FOCEI. The 85-patient exposure-response cohort of Dvorak 2025 (alpha-beta T-cell depleted haploidentical HCT, age 0.4-26.5 years) had no concentrations; its cumulative AUCs are population predictions of this model."
  )

  ini({
    # Supplementary Data 'NONMEM Final Model Code' $THETA, which the text says
    # carries the final estimates; Supplementary Table 3 prints the same
    # values rounded (CL 20.2, V 12.1, Q 11.6, V2 8.24, proportional 12.7%).
    lcl <- log(20.2145); label("Clearance at FFM 25 kg and capped CrCL 100 mL/min/1.73 m^2 (L/h)") # THETA(1) 20.2145; Supp Table 3 CL 20.2 L/hr, RSE 5.9%
    lvc <- log(12.1147); label("Central volume of distribution at FFM 25 kg (L)") # THETA(2) 12.1147; Supp Table 3 12.1 L, RSE 15%
    lq <- log(11.5762); label("Intercompartmental clearance at FFM 25 kg (L/h)") # THETA(3) 11.5762; Supp Table 3 11.6 L/hr, RSE 30%
    lvp <- log(8.24349); label("Peripheral volume of distribution at FFM 25 kg (L)") # THETA(4) 8.24349; Supp Table 3 8.24 L, RSE 6.5%

    # Allometric exponents are constants in the $PK block, not THETAs.
    cov_ffm_cl <- fixed(0.75); label("Allometric exponent of fat-free mass on CL (unitless)") # $PK 'TVCL = THETA(1) * (FFM/25) ** 0.75'
    cov_ffm_q <- fixed(0.75); label("Allometric exponent of fat-free mass on Q (unitless)") # $PK 'TVVQ = THETA(3) * (FFM/25) ** 0.75'
    cov_ffm_vc <- fixed(1); label("Allometric exponent of fat-free mass on V1 (unitless)") # $PK 'TVV = THETA(2) * (FFM/25)'
    cov_ffm_vp <- fixed(1); label("Allometric exponent of fat-free mass on V2 (unitless)") # $PK 'TVV2 = THETA(4) * (FFM/25)'

    # The Supplementary Data prose quotes an exponent of 0.33; the final code
    # carries 0.53776, and only 0.53776 reproduces the predicted cAUCs of
    # Supplementary Table 11 (see the vignette).
    cov_crcl_cl <- 0.53776; label("Power exponent of capped CrCL / 100 on CL (unitless)") # THETA(7) 0.53776 'CL_CRCL'

    # $OMEGA BLOCK(3) on CL, V and V2 (variances on the log scale).
    etalcl + etalvc + etalvp ~ c(
      0.150099,
      0.200752, 0.360378,
      0.112007, 0.213578, 0.192386
    ) # $OMEGA BLOCK(3) IIV_CL, IIV_V, IIV_V2

    # $ERROR 'Y = IPRED * (1 + PROP * EPS(1)) + ADD * EPS(1)' with
    # $SIGMA 1 FIX: one epsilon, so the SDs add linearly (combined1).
    propSd <- 0.127193; label("Proportional residual error (fraction)") # THETA(5) 0.127193; Supp Table 3 12.7%, RSE 15%
    addSd <- fixed(0.001); label("Additive residual error (mg/L)") # THETA(6) (0,0.001) FIX
  })
  model({
    # Bedside Schwartz creatinine clearance (mL/min/1.73 m^2), capped at 120.
    crcl <- 0.413 * HT / CREAT
    crcl_capped <- crcl * (crcl < 120) + 120 * (crcl >= 120)

    # Al-Sallami 2015 pediatric fat-free mass (kg); BMI in kg/m^2.
    bmi <- WT / ((HT * HT) / 10000)
    ffm_female <- (1.11 + ((1 - 1.11) / (1 + ((AGE / 7.1)^(-1.1))))) * ((9270 * WT) / (8780 + (244 * bmi)))
    ffm_male <- (0.88 + ((1 - 0.88) / (1 + ((AGE / 13.4)^(-12.7))))) * ((9270 * WT) / (6680 + (216 * bmi)))
    ffm <- SEXF * ffm_female + (1 - SEXF) * ffm_male

    cl <- exp(lcl + etalcl) * (ffm / 25)^cov_ffm_cl * (crcl_capped / 100)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (ffm / 25)^cov_ffm_vc
    q <- exp(lq) * (ffm / 25)^cov_ffm_q
    vp <- exp(lvp + etalvp) * (ffm / 25)^cov_ffm_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    # Cumulative AUC, the NONMEM AUC compartment 'DADT(3) = A(1)/V'.
    d/dt(auc_central) <- central / vc

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
