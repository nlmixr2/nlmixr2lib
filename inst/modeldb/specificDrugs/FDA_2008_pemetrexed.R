FDA_2008_pemetrexed <- function() {
  description <- paste(
    "Three-compartment intravenous population PK model for pemetrexed",
    "(LY231514) given with cisplatin in Japanese (Study ME01) and Western",
    "(Study JMCH) patients with malignant pleural mesothelioma, fitted by the",
    "sponsor (Eli Lilly; NONMEM V, FOCEI) and reported in the FDA Clinical",
    "Pharmacology Review of NDA 21-462/SE1-015 (2008), FDA Table 2 (combined",
    "data). Clearance depends on Cockcroft-Gault creatinine clearance through",
    "a power term (assumed form, reference 90 mL/min; the review omits the",
    "covariate equation). Log-normal IIV on CL and the second peripheral",
    "volume V3; proportional residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology and",
    "Biopharmaceutics Review, ALIMTA (pemetrexed) for injection, NDA 21-462,",
    "supplement SE1-015 (Drugs@FDA NDA021462 SUPPL-15), applicant Eli Lilly",
    "and Company; Appendix 4.2 Pharmacometric Review (primary reviewer",
    "Young-Jin Moon, secondary reviewer Christoffer W. Tornoe); approval",
    "letter dated 2008-09-26. FDA Table 2 (review p. 33, PDF p. 262) and",
    "post-hoc Table 2 (review p. 6, PDF p. 253).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2008/021462s015.pdf",
    sep = " "
  )
  vignette <- "FDA_2008_pemetrexed_cisplatin"
  units <- list(time = "min", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2 = list(analyte = "pemetrexed", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Sponsor covariate 'Cockroft-Gault creatinine clearance' on CL",
        "(review p. 31). FDA Table 2 prints only the exponent-like",
        "'Effect of CRCL on CL (theta1)' = 0.512 and a 'Clearance^a' footnote",
        "marker whose footnote is not printed anywhere in the review, so",
        "neither the functional form nor the reference value is given. The",
        "power form CL = TVCL * (CRCL / 90)^theta1 and the 90 mL/min",
        "reference are assumptions ratified by the maintainers (90 mL/min",
        "is the creatinine clearance the ALIMTA label uses for its",
        "population PK statements). Raw mL/min, as in the Cockcroft-Gault",
        "equation; not BSA-normalized."
      ),
      source_name = "CRCL"
    )
  )

  covariatesDataExcluded <- list(
    RACE_JAPANESE = list(
      description = "Japanese study population (Study ME01) vs Western (Study JMCH)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Ethnicity (study code PRO) was tested on CL, V1, V2 and V3 and not",
        "retained (review p. 31-32, FDA Figure 2)."
      )
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      notes = paste(
        "Named among previously identified covariates that were",
        "'incorporated into the model(s)' (review p. 31), but FDA Table 2",
        "prints no BSA effect and the review states the final model included",
        "creatinine clearance on CL; not encoded."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 94L,
    n_studies = 2L,
    age_range = "Adults (not printed in the review)",
    weight_range = "Not printed for the pemetrexed data set",
    race_ethnicity = c(Japanese = 26.6, Western = 73.4),
    disease_state = "Chemotherapy-naive malignant pleural mesothelioma",
    dose_range = paste(
      "Pemetrexed 500 mg/m^2 IV over 10 min on Day 1 of 21-day cycles,",
      "followed 30 min later by cisplatin 75 mg/m^2 (ME01: 60 or 75 mg/m^2)",
      "IV over 2 h; vitamin B12 and folic acid supplementation"
    ),
    regions = "Japan (ME01); Western countries (JMCH)",
    notes = paste(
      "Study ME01: 25 Japanese patients, sparse sampling in Cycles 1 (N=25)",
      "and 3 (N=19). Study JMCH (Arm A, pemetrexed + cisplatin): 69 Western",
      "patients in the pemetrexed population PK data set (review p. 31;",
      "p. 7 states 63 in Cycle 1 and 37 in Cycle 3). Post-hoc medians",
      "(review p. 6, Table 2): ME01 CL 80.0 mL/min, Vss 14.4 L, AUC 162",
      "ug*h/mL; JMCH CL 87.0 mL/min, Vss 14.3 L, AUC 180 ug*h/mL. No",
      "baseline demographics table is printed."
    )
  )

  ini({
    # FDA Table 2 (review p. 33, PDF p. 262), 'Combined' column; NONMEM V
    # FOCEI fit by the sponsor. Clearances are printed in mL/min and volumes
    # in L; the model works in minutes, so clearances are converted mL -> L.
    lcl <- log(82.7 / 1000); label("Clearance CL at CRCL = 90 mL/min (L/min)") # Table 2: TVCL = 82.7 mL/min (%SEE 2.13)
    lvc <- log(8.07); label("Central volume of distribution V1 (L)") # Table 2: TVV1 = 8.07 L (%SEE 3.04)
    lq <- log(0.899 / 1000); label("Intercompartmental clearance between V1 and V2, Q2 (L/min)") # Table 2: TVQ2 = 0.899 mL/min (%SEE 13.9)
    lvp <- log(1.36); label("Peripheral volume of distribution V2 (L)") # Table 2: TVV2 = 1.36 L (%SEE 11.1)
    lq2 <- log(39.4 / 1000); label("Intercompartmental clearance between V1 and V3, Q3 (L/min)") # Table 2: TVQ3 = 39.4 mL/min (%SEE 15.3)
    lvp2 <- log(5.03); label("Peripheral volume of distribution V3 (L)") # Table 2: TVV3 = 5.03 L (%SEE 8.03)

    cov_crcl_cl <- 0.512; label("Power exponent of (CRCL / 90 mL/min) on CL (unitless)") # Table 2: 'Effect of CRCL on CL (theta1)' = 0.512 (%SEE 13.9); power form assumed

    # Interpatient variability printed as a percent; taken as
    # 100 * sqrt(omega^2), so omega^2 = (CV/100)^2.
    etalcl ~ 0.138^2 # Table 2: IIV on CL = 13.8% (%SEE 25.5)
    etalvp2 ~ 0.422^2 # Table 2: IIV on V3 = 42.2% (%SEE 38.3)

    propSd <- 0.301; label("Proportional residual error (fraction)") # Table 2: residual error (proportional) = 30.1% (%SEE 9.77)
  })

  model({
    cl <- exp(lcl + etalcl) * (CRCL / 90)^cov_crcl_cl
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2 + etalvp2)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
