FDA_2018_nilotinib_pk <- function() {
  description <- "Two-compartment population PK model for oral nilotinib in pediatric (2 to <18 years) and adult patients with Ph+ chronic myeloid leukemia in chronic phase, fitted by the Applicant (Novartis) and printed in the FDA Pediatric Clinical Pharmacology Review of NDA 022068 Supplement 027 (2018). Absorption is a zero-order input of duration D1 directly into the central compartment after a fixed lag time; elimination is first order. Time-varying body surface area scales the clearances (CL, Q; shared exponent) and the volumes (V1, V2; shared exponent) as power functions referenced to 1.73 m^2, and time-varying total bilirubin normalised to the laboratory upper limit of normal scales CL as a power function referenced to 0.5. Log-normal IIV on CL, V1, Q and V2; combined proportional and additive residual error."
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Pediatric Clinical Pharmacology Review (BPCA), NDA 022068 Supplement 027",
    "(nilotinib, Tasigna capsules; Novartis), reviewers Liang Li and",
    "Olanrewaju Okusanya, signed 2018-02-27 and 2018-03-05, decision date",
    "2018-03-22. Section 4.3 Population PK Analysis, Table 10 (Applicant's",
    "Population PK Report Table 5-9) and Table 11.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/264_22068S027-nilotinib-clinpharm-bpca.pdf",
    sep = " "
  )
  vignette <- "FDA_2018_nilotinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying in the source model (Section 4.3: 'two time-varying covariates, BSA and total bilirubin'). Power effect on CL and Q (shared exponent 0.678) and on V1 and V2 (shared exponent 0.565), referenced to 1.73 m^2 (Table 10). The BSA formula is not stated in the review. Median baseline BSA 0.98 m^2 (2 to <12 years), 1.54 m^2 (12 to <18 years) and 1.82 m^2 (adults) (Table 11).",
      source_name = "BSA"
    ),
    TBILIR = list(
      description = "Total serum bilirubin divided by the laboratory upper limit of normal (normalised total bilirubin)",
      units = "(ratio)",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying in the source model. Power effect on CL, (TBILIR / 0.5)^-0.221; the typical CL of Table 10 is stated 'at normalized BIL = 0.5'. Median normalised bilirubin at steady state 0.75 (2 to <12 years), 0.86 (12 to <18 years) and 0.80 (adults) (Table 11).",
      source_name = "BIL (normalized total bilirubin)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "nilotinib", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "nilotinib", units = "mg", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 107L,
    n_studies = 4L,
    age_range = "2 to <18 years (pediatric) plus adults (median baseline age 52 years)",
    age_median = "10.1 years (2 to <12 years group), 15.3 years (12 to <18 years group), 52 years (adults) (Table 11)",
    bsa_median = "0.98 m^2 (2 to <12 years), 1.54 m^2 (12 to <18 years), 1.82 m^2 (adults) (Table 11)",
    disease_state = "Ph+ chronic myeloid leukemia in chronic phase, newly diagnosed or resistant/intolerant to imatinib or dasatinib (pediatric); Ph+ CML (adults)",
    dose_range = "Pediatric: 230 mg/m^2 orally twice daily, rounded to the nearest 50 mg (maximum single dose 400 mg). Adults: 400 mg orally twice daily.",
    regions = "Multinational (not stated in the review)",
    notes = "1155 serum nilotinib concentrations from 107 patients: 14 pediatric patients in Trial CAMN107A2120, 58 pediatric patients in Trial CAMN107A2203, 17 adults in Trial AMN107A2101 and 18 adults in Trial 2303 on 400 mg twice daily (Section 4.3). Sex and race distributions are not printed in the review. Fitted by the Applicant in NONMEM; the FDA reviewer's independent analysis was consistent with it."
  )

  ini({
    # Table 10 (review page 18; Applicant's Population PK Report Table 5-9).
    # Structural parameters are reported as exp(THETA); the typical values
    # below are at BSA = 1.73 m^2 and normalised bilirubin = 0.5.
    lcl <- log(24.4); label("Apparent clearance CL/F at BSA 1.73 m^2 and normalised bilirubin 0.5 (L/h)") # Table 10 exp(THETA(1)) 'TVCL at normalized BIL= 0.5' = 24.4 L/h (RSE 4.4%)
    lvc <- log(87.1); label("Apparent central volume V1/F at BSA 1.73 m^2 (L)") # Table 10 exp(THETA(2)) 'TVV1 at BSA=1.73 m2' = 87.1 L (RSE 28.8%)
    lq <- log(333); label("Apparent intercompartmental clearance Q/F at BSA 1.73 m^2 (L/h)") # Table 10 exp(THETA(3)) 'TVQ at BSA=1.73 m2' = 333 L/h (RSE 10.9%)
    lvp <- log(603); label("Apparent peripheral volume V2/F at BSA 1.73 m^2 (L)") # Table 10 exp(THETA(4)) 'TVV2 at BSA=1.73 m2' = 603 L (RSE 12.6%)
    ld1 <- log(3.87); label("Duration of the zero-order absorption D1 (h)") # Table 10 exp(THETA(5)) 'Duration of 0-order absorption, D1' = 3.87 h (RSE 2.6%)
    ltlag <- fixed(log(0.7)); label("Absorption lag time ALAG1 (h)") # Table 10 THETA(6) 'Absorption lag, ALAG1' = 0.7 h; RSE and CI printed as NA (fixed)

    # Covariate effects (Table 10, 'Parameters related to covariates')
    cov_bsa_cl <- 0.678; label("Power exponent of BSA / 1.73 m^2 on CL and Q (unitless)") # Table 10 THETA(7) 'Exponent for BSA for clearances' = 0.678 (RSE 21.3%)
    cov_bsa_vc <- 0.565; label("Power exponent of BSA / 1.73 m^2 on V1 and V2 (unitless)") # Table 10 THETA(8) 'Exponent for BSA for volumes' = 0.565 (RSE 42.8%)
    cov_tbilir_cl <- -0.221; label("Power exponent of normalised total bilirubin / 0.5 on CL (unitless)") # Table 10 THETA(9) 'Exponent for normalized total bilirubin' = -0.221 (RSE 20.5%)

    # IIV: Table 10 prints SD(eta) expressed as a percentage; the variances
    # below are (SD / 100)^2.
    etalcl ~ 0.128881 # Table 10 OMEGA(1,1) 'SD(eta CL), CV' = 35.9% (shrinkage 5.6%)
    etalvc ~ 0.904401 # Table 10 OMEGA(2,2) 'SD(eta V1), CV' = 95.1% (shrinkage 48.3%)
    etalq ~ 0.16 # Table 10 OMEGA(3,3) 'SD(eta Q), CV' = 40% (shrinkage 54.6%)
    etalvp ~ 0.571536 # Table 10 OMEGA(4,4) 'SD(eta V2), CV' = 75.6% (shrinkage 24.6%)

    # Residual error: Table 10 footnote 2 writes the residual SD as
    # sqrt(sigma1^2 * F^2 + sigma2^2), so both entries are SDs.
    propSd <- 0.37; label("Proportional residual error (fraction)") # Table 10 SIGMA(1,1) 'Proportional residual error' = 37% (RSE 3.2%)
    addSd <- 32.1; label("Additive residual error (ng/mL)") # Table 10 SIGMA(2,2) 'Additive residual error' = 32.1 ng/mL (RSE 36.4%)
  })

  model({
    # Power covariate effects, BSA referenced to 1.73 m^2 and normalised
    # total bilirubin referenced to 0.5 (Table 10 parameter descriptions).
    bsa_cl <- (BSA / 1.73)^cov_bsa_cl
    bsa_v <- (BSA / 1.73)^cov_bsa_vc

    cl <- exp(lcl + etalcl) * bsa_cl * (TBILIR / 0.5)^cov_tbilir_cl
    vc <- exp(lvc + etalvc) * bsa_v
    q <- exp(lq + etalq) * bsa_cl
    vp <- exp(lvp + etalvp) * bsa_v
    d1 <- exp(ld1)
    tlag <- exp(ltlag)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Oral dose is a zero-order input of duration D1 into central after the
    # lag time (dose records: cmt = "central", rate = -2).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    alag(central) <- tlag
    dur(central) <- d1

    # Dose mg / volume L = mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
