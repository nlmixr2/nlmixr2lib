DeSantes_2025_enoblituzumab <- function() {
  description <- "Two-compartment population PK model for enoblituzumab (MGA271, humanised Fc-engineered anti-B7-H3 IgG1) after weekly 2-h intravenous infusions of 10 or 15 mg/kg in children and young adults with B7-H3-expressing relapsed or refractory solid tumours (DeSantes 2025). Linear elimination; the central volume is directly proportional to body surface area (V1 per m^2); no other covariate retained. Log-normal IIV on CL and V1; proportional residual error."
  reference <- "DeSantes KB, McDowell KA, Sondel PM, Hutson PR, Kaplan RN, Park JR, Hegde MG, Mackall CL, Maris JM. A Phase I, Open-Label, Dose Escalation Study of Enoblituzumab in Children and Young Adults with B7-H3-Expressing Relapsed or Refractory Solid Tumors. Cancer Res Commun. 2025;5(9):1574-1583. doi:10.1158/2767-9764.CRC-25-0293. PMCID: PMC12421222."
  vignette <- "DeSantes_2025_enoblituzumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "enoblituzumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "enoblituzumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed per subject. The central volume is directly proportional to BSA with no reference value or estimated exponent ('The final PK model included a proportional effect of BSA on the central distribution volume'; Supplementary Table S3 reports V1 in L/m^2). BSA formula not stated in the source. Cohort weight 19.2-181.6 kg (median 58.0) and height 120.2-188.5 cm (median 155.3), Table 2; BSA itself is not tabulated.",
      source_name = "BSA"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL and V1 and fitted V1 nearly as well as BSA ('the PK model fit well with weight as a covariate for distribution volume. BSA was used in the final model due to an improved fit based on the objective function, but the difference was minimal'); not retained. Doses are mg/kg, so a dosing event needs WT even though the model does not.",
      source_name = "weight"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL and V1; not significant.",
      source_name = "age"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL and V1; not significant.",
      source_name = "sex"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "6-24 years",
    age_median = "14.8 years",
    weight_range = "19.2-181.6 kg",
    weight_median = "58.0 kg",
    height_range = "120.2-188.5 cm",
    sex_female_pct = 25,
    race_ethnicity = c(White = 75, Black = 13, `American Indian or Alaska Native` = 4, Latino = 4, Unknown = 4),
    disease_state = "Relapsed or refractory B7-H3-expressing paediatric solid tumours (neuroblastoma n = 8, osteosarcoma n = 6, Ewing sarcoma / Wilms tumour / desmoplastic small round cell tumour n = 6, rhabdomyosarcoma n = 2, other n = 2), all metastatic at study entry",
    dose_range = "10 mg/kg (n = 3) or 15 mg/kg (n = 21) as a 120-minute intravenous infusion once weekly; median 6.5 doses (range 1-24)",
    regions = "United States (six academic hospitals; NCT02982941)",
    notes = "Phase I dose-escalation and cohort-expansion study (Table 2). 25 patients enrolled, 24 treated. Serum enoblituzumab by sandwich ELISA. NONMEM 7.4 via Wings for NONMEM; 500-run bootstrap. Covariates screened on CL and V1: dose, age, weight, sex, lean weight, race and performance status. Supplementary Table S3 footnote: 'PK parameters exclude one outlier subject'; Figure 1 marks two outlier subjects."
  )

  ini({
    lcl <- log(1.85 / 1000)
    label("Clearance, CL (L/h)") # Supplementary Table S3, CL = 1.85 mL/hr (%SE 40.2)
    lvc <- log(1.59)
    label("Central volume per m^2 body surface area, V1 (L/m^2)") # Supplementary Table S3, V1 = 1.59 L/m2 (%SE 4.3)
    lq <- log(24.3 / 1000)
    label("Intercompartmental clearance, Q (L/h)") # Supplementary Table S3, Q = 24.3 mL/hr (%SE 9.7)
    lvp <- log(2.43)
    label("Peripheral volume, V2 (L)") # Supplementary Table S3, V2 = 2.43 L (%SE 7.0)

    etalcl ~ log(1 + 1.69^2) # Supplementary Table S3, IIV on CL = 169% (%SE 22.0)
    etalvc ~ log(1 + 0.296^2) # Supplementary Table S3, IIV on V1 = 29.6% (%SE 15.8)

    propSd <- 0.22
    label("Proportional residual error (fraction)") # Supplementary Table S3, Residual Error = 22.0% (%SE 4.4)
  })

  model({
    cl <- exp(lcl + etalcl)
    # Supplementary Table S3 / Results: V1 is directly proportional to BSA.
    vc <- exp(lvc + etalvc) * BSA
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
