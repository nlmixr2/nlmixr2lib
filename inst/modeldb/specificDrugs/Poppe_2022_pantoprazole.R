Poppe_2022_pantoprazole <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous pantoprazole in adult",
    "out-of-hospital cardiac arrest patients undergoing targeted temperature",
    "management (TTM) at 33 degC (Poppe 2022). Clearances and volumes are",
    "allometrically scaled to the cohort median body weight of 90 kg with fixed",
    "exponents 0.75 and 1. Study period (OCC = 1 hypothermia at 33 degC in ICU,",
    "OCC = 2 normothermia at 36.5 degC after rewarming in ICU, OCC = 3",
    "conscious recovery on normal ward as reference) modifies CL (-40.2% in P1,",
    "-29.1% in P2) and Vc (+64% in P2), and defines three occasions for",
    "log-normal inter-occasion variability on CL and Vc alongside",
    "inter-individual variability on CL and combined additive plus proportional",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Poppe M, Clodi C, Schriefl C, Mueller M, Sunder-Plassmann R, Reiter B,",
    "Rechenmacher M, van Os W, van Hasselt JGC, Holzer M, Herkner H,",
    "Schwameis M, Jilma B, Schoergenhofer C, Weiser C.",
    "Targeted temperature management after cardiac arrest is associated with",
    "reduced metabolism of pantoprazole - A probe drug of CYP2C19 metabolism.",
    "Biomed Pharmacother. 2022;146:112573.",
    "doi:10.1016/j.biopha.2021.112573",
    sep = " "
  )
  vignette <- "Poppe_2022_pantoprazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "pantoprazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "pantoprazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of all structural PK parameters normalized to the",
        "study-population median body weight of 90 kg with fixed exponents 0.75",
        "on CL and Q and 1 on Vc and Vp (Table 4 footnote a; Supplement Eqs. 3-4",
        "and NONMEM $PK MEDIAN_WT = 90). Individual body-weight range/IQR is not",
        "tabulated in Poppe 2022; Table 2 reports median BMI 28 kg/m^2 (IQR 24-34).",
        sep = " "
      ),
      source_name = "WT"
    ),
    OCC = list(
      description = "Study-period occasion index (1 = hypothermia TTM in ICU, 2 = normothermia after rewarming in ICU, 3 = conscious recovery on normal ward)",
      units = "(count)",
      type = "categorical",
      reference_category = "3 (Period 3, conscious recovery on normal ward)",
      notes = paste(
        "Time-varying across the three 24-h study periods, constant within each",
        "period. Corresponds directly to the NONMEM $INPUT column PHASE (values",
        "1, 2, 3) in the Supplementary material control stream. Serves both as",
        "the occasion index for inter-occasion variability on CL and Vc and as",
        "the categorical study-period covariate modifying CL (x 0.598 in OCC = 1,",
        "x 0.709 in OCC = 2) and Vc (x 1.64 in OCC = 2) relative to OCC = 3",
        "(Table 4 and Supplement Eq. 7).",
        sep = " "
      ),
      source_name = "PHASE"
    )
  )

  covariatesDataExcluded <- list(
    BODYTEMP = list(
      description = "Body temperature",
      units = "degC",
      type = "continuous",
      notes = paste(
        "Tested in a parallel biological-covariate analysis on CL using linear",
        "and power functions (power function dOFV -5.5; reduced CL IOV from 40.1%",
        "to 37%), but not retained in the final model because of narrow spread",
        "within TTM target bands and confounding between hypothermia (P1) and",
        "post-rewarming systemic inflammation (P2) (Section 4; Supplement Results).",
        "Source column TEMP; cohort mean (SD) 32.9 (0.41) degC in P1, 36.9 (0.53)",
        "degC in P2, and 36.4 (0.38) degC in P3 (Table 2).",
        sep = " "
      )
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Tested in a parallel biological-covariate analysis on CL and Vc using",
        "linear and power functions (linear effect on Vc dOFV -7.8; reduced Vc",
        "IOV from 56.6% to 50.4%), but not retained in the final model because",
        "categorical study periods gave better fit and explained more IOV",
        "(Section 4; Supplement Results). Source column CRP; cohort median (IQR)",
        "0.13 (0.04-0.39) mg/dL at admission, 9.15 (5.86-13.5) mg/dL in P2, and",
        "1.39 (0.96-2.21) mg/dL in P3 (Table 2).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 16L,
    n_studies = 1L,
    age_median = "53 years (IQR 46-62; n = 10 completing all three periods)",
    weight_median = "90 kg (study-population median used for allometric scaling; Table 4 footnote a)",
    bmi_median = "28 kg/m^2 (IQR 24-34; n = 10; Table 2)",
    sex_female_pct = 30.0,
    race_ethnicity = "Not reported (single centre in Vienna, Austria)",
    disease_state = paste(
      "Adult out-of-hospital cardiac arrest survivors of presumed cardiac cause",
      "treated with targeted temperature management (33 degC for 24 h,",
      "rewarming at 0.5 degC/h to 36.5 degC). All 16 enrolled patients",
      "completed P1 (hypothermia, ICU) and P2 (normothermia after rewarming,",
      "ICU); 10 survived with favourable neurological outcome (CPC 1-2) and",
      "completed P3 (conscious recovery, normal ward). Median SOFA score 8",
      "(IQR 7.8-10) at start of P1 and 7.5 (IQR 7-9) at start of P2.",
      sep = " "
    ),
    dose_range = "40 mg intravenous bolus of pantoprazole once per 24-h study period (P1, P2, P3)",
    regions = "Austria (General Hospital of Vienna, Medical University of Vienna)",
    cyp2c19_genotypes = paste(
      "Among the n = 10 completing all three periods: 3 intermediate (*1/*2),",
      "2 extensive (*1/*1), 4 rapid (*1/*17), and 1 ultra-rapid (*17/*17)",
      "metabolizers (Section 3.1; Table 3). Not tested as a formal covariate",
      "in the popPK model due to small subgroup sizes.",
      sep = " "
    ),
    notes = paste(
      "Prospective, longitudinal, monocentric study (EudraCT 2018-002226-22;",
      "EK 1571/2018). Baseline demographics in Table 2 are reported for the",
      "n = 10 completers. Blood samples were drawn pre-dose and at 0.25, 1, 2,",
      "4, 8, and 24 h after each 40 mg IV bolus; 14% of post-dose samples were",
      "below LLOQ (0.05 mg/L) and handled with the M3 method in NONMEM 7.5",
      "(Laplacian estimation).",
      sep = " "
    )
  )

  ini({
    # Structural PK parameters at reference body weight (90 kg) and reference
    # study period (P3, conscious recovery on normal ward).
    lcl <- log(4.83); label("Clearance at 90 kg during recovery period 3 (L/h)")                    # Table 4 'Clearance' thetaCL = 4.83 L/h (RSE 15.8%); Supplement NONMEM THETA(1) = 4.83
    lvc <- log(7.22); label("Central volume of distribution at 90 kg during periods 1 and 3 (L)")  # Table 4 'Central distribution volume' thetaVc = 7.22 L (RSE 11.6%); Supplement NONMEM THETA(2) = 7.22
    lq  <- log(1.91); label("Inter-compartmental clearance at 90 kg (L/h)")                         # Table 4 'Inter-compartmental clearance' thetaQ = 1.91 L/h (RSE 22%); Supplement NONMEM THETA(3) = 1.91
    lvp <- log(3.25); label("Peripheral volume of distribution at 90 kg (L)")                       # Table 4 'Peripheral distribution volume' thetaVp = 3.25 L (RSE 12.3%); Supplement NONMEM THETA(4) = 3.25

    # Fixed a priori allometric scaling exponents relative to 90 kg.
    cov_wt_cl_q  <- fixed(0.75); label("Allometric exponent of body weight on CL and Q relative to 90 kg (unitless)")  # Table 4 'Allometric scaling: CL, Q' = 0.75 FIX; Supplement Eq. 3
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent of body weight on Vc and Vp relative to 90 kg (unitless)") # Table 4 'Allometric scaling: Vc, Vp' = 1 FIX; Supplement Eq. 4

    # Categorical study-period multiplicative factors relative to P3 (OCC = 3).
    cov_occ1_cl <- 0.598; label("Multiplicative factor on CL during hypothermia period 1 versus period 3 (unitless)")                  # Table 4 'Factor P1 on CL' thetaCL-P1 = 0.598 (RSE 17.2%); Supplement NONMEM THETA(7) = 0.598
    cov_occ2_cl <- 0.709; label("Multiplicative factor on CL during normothermia ICU period 2 versus period 3 (unitless)")             # Table 4 'Factor P2 on CL' thetaCL-P2 = 0.709 (RSE 17.2%); Supplement NONMEM THETA(8) = 0.709
    cov_occ2_vc <- 1.64;  label("Multiplicative factor on Vc during normothermia ICU period 2 versus periods 1 and 3 (unitless)")      # Table 4 'Factor P2 on Vc' thetaVc-P2 = 1.64 (RSE 11.2%); Supplement NONMEM THETA(9) initial = 1.65

    # Inter-individual variability on CL. Table 4 reports CV% = sqrt(exp(omega^2) - 1) * 100%;
    # log(1 + 0.468^2) = 0.19805, matching Supplement NONMEM $OMEGA = 0.198.
    etalcl ~ 0.198  # Supplement NONMEM $OMEGA = 0.198; Table 4 omegaCL,IIV = 46.8% CV (RSE 17.3%)

    # Inter-occasion variability on CL and Vc across the three study periods.
    # Supplement NONMEM $OMEGA BLOCK(1) SAME shares a single variance across periods 1-3:
    # CL IOV 31.5% CV -> log(1 + 0.315^2) = 0.09460; Vc IOV 48.2% CV -> log(1 + 0.482^2) = 0.20890.
    etaiov_cl_1 ~ 0.0946         # Supplement NONMEM $OMEGA BLOCK(1) = 0.0946; Table 4 omegaCL,IOV = 31.5% CV (RSE 27.1%)
    etaiov_cl_2 ~ fixed(0.0946)  # Supplement NONMEM $OMEGA BLOCK(1) SAME; shared CL IOV variance for period 2
    etaiov_cl_3 ~ fixed(0.0946)  # Supplement NONMEM $OMEGA BLOCK(1) SAME; shared CL IOV variance for period 3

    etaiov_vc_1 ~ 0.209          # Supplement NONMEM $OMEGA BLOCK(1) = 0.209; Table 4 omegaVc,IOV = 48.2% CV (RSE 19.1%)
    etaiov_vc_2 ~ fixed(0.209)   # Supplement NONMEM $OMEGA BLOCK(1) SAME; shared Vc IOV variance for period 2
    etaiov_vc_3 ~ fixed(0.209)   # Supplement NONMEM $OMEGA BLOCK(1) SAME; shared Vc IOV variance for period 3

    # Combined residual variability: SD = sqrt((IPRED * propSd)^2 + addSd^2)
    # per Supplement NONMEM $ERROR.
    propSd <- 0.123;  label("Proportional residual error (fraction)")  # Table 4 'Proportional error' sigma_prop = 12.3% CV (RSE 13%); Supplement NONMEM THETA(5) = 0.123
    addSd  <- 0.0381; label("Additive residual error SD (mg/L)")       # Table 4 'Additive error (SD)' sigma_add = 0.0381 mg/L (RSE 20.4%); Supplement NONMEM THETA(6) = 0.0381
  })

  model({
    # 1. Study-period indicators (OCC = 1 hypothermia, 2 normothermia ICU, 3 recovery).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)

    # Inter-occasion random effects selected by study period.
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2 + oc3 * etaiov_vc_3

    # 2. Individual PK parameters with a priori allometric scaling to 90 kg
    #    and study-period covariate factors (Supplement NONMEM $PK).
    wt_cl <- (WT / 90)^cov_wt_cl_q
    wt_v  <- (WT / 90)^cov_wt_vc_vp

    cl <- exp(lcl + etalcl + iov_cl) * wt_cl * cov_occ1_cl^oc1 * cov_occ2_cl^oc2
    vc <- exp(lvc + iov_vc)          * wt_v  * cov_occ2_vc^oc2
    q  <- exp(lq)                    * wt_cl
    vp <- exp(lvp)                   * wt_v

    # 3. Micro-constants (Supplement NONMEM $PK).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system (Supplement NONMEM $DES).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Plasma concentration (mg / L = mg/L) and combined error model.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
