FDA_2008_cisplatin <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for total plasma",
    "platinum after cisplatin given with pemetrexed (or alone) in Japanese",
    "(Study ME01) and Western (Study JMCH) patients with malignant pleural",
    "mesothelioma, fitted by the sponsor (Eli Lilly; NONMEM, FOCEI) and",
    "reported in the FDA Clinical Pharmacology Review of NDA 21-462/SE1-015",
    "(2008), FDA Table 3 (combined data). Clearance depends on creatinine",
    "clearance (power term, assumed reference 90 mL/min), the central volume",
    "takes a separate typical value per study (Japanese ME01 vs Western",
    "JMCH), and the peripheral volume scales with body weight (power term,",
    "assumed reference 76 kg); the review omits the covariate equations.",
    "Log-normal IIV on CL, V1 and V2; proportional residual error. Doses",
    "and concentrations are expressed as cisplatin mass."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research, Office of Clinical Pharmacology. Clinical Pharmacology and",
    "Biopharmaceutics Review, ALIMTA (pemetrexed) for injection, NDA 21-462,",
    "supplement SE1-015 (Drugs@FDA NDA021462 SUPPL-15), applicant Eli Lilly",
    "and Company; Appendix 4.2 Pharmacometric Review (primary reviewer",
    "Young-Jin Moon, secondary reviewer Christoffer W. Tornoe); approval",
    "letter dated 2008-09-26. FDA Table 3 (review p. 36, PDF p. 265), FDA",
    "Figures 3-5 (PDF pp. 263-264) and post-hoc Table 3 (review p. 6, PDF",
    "p. 253).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/nda/2008/021462s015.pdf",
    sep = " "
  )
  vignette <- "FDA_2008_pemetrexed_cisplatin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("central")

  # Dose basis: the post-hoc AUCs of review Table 3 (p. 6) equal the
  # cisplatin dose in mg divided by the post-hoc CL (JMCH Arm A: 192 ug*h/mL
  # x 0.745 L/h = 143 mg = 75 mg/m^2 x 1.93 m^2), so `amt` is cisplatin mg and
  # Cc is total platinum expressed as cisplatin-equivalent mg/L (= ug/mL).
  compartmentData <- list(
    central = list(analyte = "total platinum", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "total platinum", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault, raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "FDA Table 3 row 'Effect of CGCL on CL (theta1)' = 0.465; the review",
        "text calls the covariate creatinine clearance (CRCL). The",
        "'Clearance^a' footnote that would give the equation is not printed",
        "anywhere in the review. The power form CL = TVCL * (CRCL / 90)^theta1",
        "and the 90 mL/min reference are assumptions ratified by the",
        "maintainers, matching the companion pemetrexed model. Raw mL/min."
      ),
      source_name = "CGCL"
    ),
    RACE_JAPANESE = list(
      description = "Japanese patient (Study ME01) indicator; 0 = Western patient (Study JMCH)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "The sponsor's covariate is the study code PRO (101 = ME01, all",
        "Japanese; 308 = JMCH, all Western). In this data set study and",
        "ethnicity coincide, and the review treats the study code as",
        "ethnicity ('study code (ethnicity)', p. 36). It selects the",
        "study-specific typical central volume (lvc_study101 for ME01,",
        "lvc_study308 for JMCH). Outside these two studies the switch is an",
        "ethnicity effect the review itself says may be confounded by body",
        "weight (p. 35)."
      ),
      source_name = "PRO"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "FDA Table 3 row 'Effect of WTV on V2 (theta2)' = 0.981; the",
        "data-set column is WTVV (FDA Figure 3). Power form",
        "V2 = TVV2 * (WT / 76)^theta2 assumed; the reference weight is not",
        "printed. 76 kg is the approximate pooled median implied by FDA",
        "Figure 3 (ME01 median about 58 kg, JMCH median about 81 kg) and",
        "reproduces the per-study V2 medians of FDA Figure 5 (about 42 and",
        "58 L); ratified by the maintainers."
      ),
      source_name = "WTVV"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 155L,
    n_studies = 2L,
    age_range = "Adults (not printed in the review)",
    weight_range = "about 40-80 kg (ME01) and 55-115 kg (JMCH), read from FDA Figure 3",
    weight_median = "about 58 kg (ME01) and 81 kg (JMCH), read from FDA Figure 3",
    race_ethnicity = c(Japanese = 16.1, Western = 83.9),
    disease_state = "Chemotherapy-naive malignant pleural mesothelioma",
    dose_range = paste(
      "Cisplatin 75 mg/m^2 (ME01: 60 or 75 mg/m^2) IV over 2 h on Day 1 of",
      "21-day cycles, starting 30 min after a 10-min pemetrexed 500 mg/m^2",
      "infusion (ME01 and JMCH Arm A) or given alone (JMCH Arm B)"
    ),
    regions = "Japan (ME01); Western countries (JMCH)",
    notes = paste(
      "Study ME01: 25 Japanese patients (Cycles 1 and 3). Study JMCH: 130",
      "Western patients in the platinum data set (Arm A N=59, Arm B N=71 in",
      "Cycle 1; review p. 7). Post-hoc medians (review p. 6, Table 3): ME01",
      "CL 0.667 L/h, Vss 53.7 L, AUC 173 ug*h/mL; JMCH Arm A CL 0.745 L/h,",
      "Vss 83.5 L, AUC 192; JMCH Arm B CL 0.736 L/h, Vss 86.2 L, AUC 197.",
      "Platinum assay: atomic absorption; JMCH reported ng Pt/mL, ME01",
      "reported ng cisplatin/mL (review p. 31)."
    )
  )

  ini({
    # FDA Table 3 (review p. 36, PDF p. 265), 'Combined' column. The table
    # is a low-resolution bitmap; values were read at 1200 dpi and
    # cross-checked by OCR at three resolutions. The two-compartment Q and
    # V2 rows are labelled 'TVQ3' and 'TVV3' in the table.
    lcl <- log(0.694); label("Clearance CL at CRCL = 90 mL/min (L/h)") # Table 3: TVCL = 0.694 L/h (%SEE 3.24)
    lvc_study308 <- log(26.5); label("Central volume of distribution V1, Study JMCH (Western) (L)") # Table 3: 'Study JMCH TVV1' = 26.5 L (%SEE 7.62)
    lvc_study101 <- log(12.8); label("Central volume of distribution V1, Study ME01 (Japanese) (L)") # Table 3: 'Study ME01 TVV1' = 12.8 L (%SEE 15.9)
    lq <- log(25.6); label("Intercompartmental clearance Q (L/h)") # Table 3: 'TVQ3' = 25.6 L/h (%SEE 7.46)
    lvp <- log(56.9); label("Peripheral volume of distribution V2 at WT = 76 kg (L)") # Table 3: 'TVV3' = 56.9 L (%SEE 3.55)

    cov_crcl_cl <- 0.465; label("Power exponent of (CRCL / 90 mL/min) on CL (unitless)") # Table 3: 'Effect of CGCL on CL (theta1)' = 0.465 (%SEE 21.2); power form assumed
    cov_wt_vp <- 0.981; label("Power exponent of (WT / 76 kg) on V2 (unitless)") # Table 3: 'Effect of WTV on V2 (theta2)' = 0.981 (%SEE 13.0); power form assumed

    # Interpatient variability printed as a percent; taken as
    # 100 * sqrt(omega^2), so omega^2 = (CV/100)^2.
    etalcl ~ 0.0848^2 # Table 3: IIV on CL = 8.48% (%SEE 101)
    etalvc ~ 0.432^2 # Table 3: IIV on V1 = 43.2% (%SEE 21.9), shared by both studies
    etalvp ~ 0.273^2 # Table 3: IIV on V2 ('TVV3' row) = 27.3% (%SEE 26.4)

    propSd <- 0.137; label("Proportional residual error (fraction)") # Table 3: residual error (proportional) = 13.7% (%SEE 9.73)
  })

  model({
    cl <- exp(lcl + etalcl) * (CRCL / 90)^cov_crcl_cl
    vc <- (exp(lvc_study101) * RACE_JAPANESE + exp(lvc_study308) * (1 - RACE_JAPANESE)) * exp(etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp) * (WT / 76)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
