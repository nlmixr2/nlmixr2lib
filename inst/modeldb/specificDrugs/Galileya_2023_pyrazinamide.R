Galileya_2023_pyrazinamide <- function() {
  description <- paste(
    "One-compartment population PK model for oral pyrazinamide in children",
    "with tuberculosis, with and without HIV (pooled SHINE, DNDi and DATiC",
    "studies; Galileya 2023). First-order absorption (ka 1.89 1/h, 98.0%",
    "faster when tablets were crushed) after a lag time of 0.154 h and",
    "first-order elimination. Clearance (1.27 L/h) and volume (10.8 L) are",
    "scaled allometrically on fat-free mass (reference 10 kg; exponents",
    "0.75 / 1); clearance matures with postmenstrual age (PMA50 11.5",
    "months, Hill 3.42) and is 48.5% higher with lopinavir/ritonavir.",
    "Bioavailability is 27.2% lower in the DNDi study and 36.6% lower for",
    "the doses before the pharmacokinetic day in DATiC. Between-subject",
    "variability on clearance; four-occasion between-occasion variability",
    "on bioavailability (2.74-fold larger at the DNDi Tygerberg site), ka",
    "and lag time; combined proportional (7.21%) plus fixed additive",
    "(0.0400 mg/L) residual error with an extra 1.10 mg/L additive term on",
    "pre-dose samples."
  )
  reference <- paste(
    "Galileya LT, Wasmann RE, Chabala C, Rabie H, Lee J, Njahira Mukui I,",
    "Hesseling A, Zar H, Aarnoutse R, Turkova A, Gibb D, Cotton MF,",
    "McIlleron H, Denti P. Evaluating pediatric tuberculosis dosing",
    "guidelines: A model-based individual data pooled analysis.",
    "PLoS Med. 2023;20(11):e1004303. doi:10.1371/journal.pmed.1004303.",
    "Parameter estimates from Table 3; model equations from the NONMEM",
    "control stream in S1 Text (Text E, Pyrazinamide model).",
    sep = " "
  )
  vignette <- "Galileya_2023_pediatric_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "pyrazinamide",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor on CL and V (fat-free mass fitted",
        "better than weight, dOFV 3.18; Results), normalised to 10 kg",
        "(control stream TVFFM = 10). FFM is a data column of the control",
        "stream; the paper does not print the formula used to compute it."
      ),
      source_name = "FFM"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Postmenstrual age for clearance maturation is age in months + 9",
        "(control stream PGA = AGEM + 9; Table 3 footnote 6). Pyrazinamide",
        "bioavailability did not change with age (Results). Cohort median",
        "(range) 2.2 (0.2-15.0) years, Table 2."
      ),
      source_name = "AGE"
    ),
    CONMED_LOPINAVIR = list(
      description = "1 = child on lopinavir/ritonavir-based antiretroviral therapy, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lopinavir/ritonavir)",
      notes = paste(
        "Control stream: IF (LOPINAVIR_RITONAVIR.EQ.1) LPV_CL = THETA(13),",
        "multiplying clearance. Table 3: +48.5% (+39.4 to +57.7),",
        "p < 0.001 (dOFV 130). 80% of the children on lopinavir/ritonavir",
        "were super-boosted (4:4) in the presence of rifampicin (Discussion)."
      ),
      source_name = "LOPINAVIR_RITONAVIR"
    ),
    FORM_CRUSHED_OR_DISPERSED = list(
      description = "1 = tablets crushed or dispersed before administration (swallowed, by oral syringe or via nasogastric tube), 0 = tablets swallowed whole",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (whole tablets, or method not recorded)",
      notes = paste(
        "Control stream: IF (METHOD_OF_DRUG_ADMIN.EQ.1) METHOD_KA = THETA(11)",
        "('CRUSHED'), multiplying ka. Table 3 'Crushing tablets on Ka'",
        "+98.0% (+64.0 to +137), footnote 4 'Those that had their tablets",
        "crushed had a faster absorption'. Table 2 records the method as",
        "whole, dispersed or crushed, crushed tablet and syringe, crushed",
        "tablet and nasogastric tube, or unknown (all DNDi children); the",
        "paper does not say how these levels map onto the flag. Here every",
        "crushed or dispersed level is 1 and whole or unknown is 0."
      ),
      source_name = "METHOD_OF_DRUG_ADMIN"
    ),
    STUDY_DNDI = list(
      description = "1 = record from the DNDi super-boosted lopinavir/ritonavir study (NCT02348177), 0 = SHINE or DATiC",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SHINE or DATiC)",
      notes = paste(
        "Control stream: IF (STUDY.EQ.2) STUDY_BIO = THETA(12) ('DNDI').",
        "Table 3 'Study on F' -27.2% (-20.9 to -34.1), footnote 5 'a",
        "scaling factor for the DNDi study'. Set to 0 when simulating new",
        "patients."
      ),
      source_name = "STUDY"
    ),
    STUDY_DNDI_TYGERBERG = list(
      description = "1 = record from the Tygerberg (Cape Town) site of the DNDi study, 0 = any other site or study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other site or study)",
      notes = paste(
        "Control stream: IF (SITE.EQ.6) BOVBIO_DN = BOVBIO*THETA(14) ('DNDI",
        "tygerberg site'). Table 3 'Study or site on BOV on F' 2.74-fold",
        "(2.18-3.32), footnote 'a scaling factor for the Tygerberg site in",
        "the DNDi study': the occasion deviate on bioavailability is",
        "scaled. Set to 0 when simulating new patients."
      ),
      source_name = "SITE"
    ),
    STUDY_DATIC = list(
      description = "1 = record from the DATiC study (NCT01637558), 0 = SHINE or DNDi",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SHINE or DNDi)",
      notes = paste(
        "Control stream: IF (OCCASSION.LE.1.AND.STUDY.EQ.3) YEST_BIO =",
        "THETA(15) ('Dosing occassions before PK day for DATIC'). Table 3",
        "'Yesterday's F' -36.6% (-29.3 to -42). In DATiC the doses before",
        "the pharmacokinetic day were standard-of-care fixed-dose",
        "combinations dosed by older guidelines, while single-drug",
        "formulations were given on the sampling day (Methods). The effect",
        "applies to doses with OCC <= 1 only. Set to 0 when simulating new",
        "patients."
      ),
      source_name = "STUDY"
    ),
    ASSAY_LAB_INDIA = list(
      description = "1 = sample assayed at the National Institute for Research in Tuberculosis laboratory in India, 0 = assayed at the University of Cape Town laboratory",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (University of Cape Town laboratory)",
      notes = paste(
        "Control stream $ERROR: IF (LAB.EQ.2) IPRED = (A(2)/V)*THETA(10).",
        "Table 3 'Lab_Scaling' 1.34-fold (1.28-1.42), footnote 7. A",
        "bioanalytical laboratory effect: set to 0 when simulating new",
        "patients."
      ),
      source_name = "LAB"
    ),
    SAMPLE_PREDOSE = list(
      description = "1 = pre-dose sample, 0 = post-dose sample",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (post-dose sample)",
      notes = paste(
        "Table 3 'Pre-dose additive error' 1.10 mg/L (0.885-1.25), footnote",
        "8 'Extra additive error on the pre-dose samples'. This term is not",
        "in the S1 Text control stream; it is added to the additive",
        "standard deviation here."
      ),
      source_name = "(derived from the sample time relative to the dose)"
    ),
    OCC = list(
      description = "Occasion index (1 to 4) for the between-occasion variability on bioavailability, ka and lag time",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "The control stream multiplexes the etas with IF (OCCASSION.EQ.n)",
        "over four occasions, each set sharing one variance. Any other OCC",
        "value switches the between-occasion variability off. OCC also",
        "gates the DATiC pre-pharmacokinetic-day bioavailability effect",
        "(OCC <= 1)."
      ),
      source_name = "OCCASSION"
    )
  )

  covariatesDataExcluded <- list(
    HIV_POS = list(
      description = "HIV-positive indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Tested; HIV infection did not change pyrazinamide pharmacokinetics once antiretroviral co-treatment was accounted for (Discussion)."
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as the allometric descriptor; fat-free mass fitted better (dOFV 3.18, Results). Cohort median (range) 10.9 (3.2-59.3) kg."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 387L,
    n_studies = 3L,
    age_range = "0.2-15.0 years (median 2.2)",
    weight_range = "3.2-59.3 kg (median 10.9)",
    sex_female_pct = 46.8,
    race_ethnicity = "Not reported; children enrolled in South Africa, Zambia, Malawi and India",
    disease_state = paste(
      "Children with tuberculosis (SHINE: minimal, non-severe TB) with or",
      "without HIV; 39% living with HIV, 95% of them on antiretroviral",
      "therapy (lopinavir/ritonavir, efavirenz or nevirapine)."
    ),
    dose_range = paste(
      "Pyrazinamide once daily per the 2010 WHO paediatric guidelines,",
      "median 32.1 (range 18.8-43.1) mg/kg, as fixed-dose combinations or",
      "single-drug tablets (Table 2)."
    ),
    regions = "South Africa, Zambia, Malawi, India",
    notes = paste(
      "Pooled SHINE (n = 116), DNDi (n = 91) and DATiC (n = 180) studies",
      "(Tables 1 and 2). 1,865 pyrazinamide concentrations, 2.8% below the",
      "LLOQ (0.200 mg/L at UCT, 0.250 mg/L in India)."
    )
  )

  ini({
    # Typical values refer to a child of 10 kg fat-free mass (control
    # stream TVFFM = 10; Table 3 footnote 1 describes them as a 14 kg
    # child). The S1 Text control stream $THETA agrees with Table 3 within
    # 2%; Table 3 is used for every estimated value.
    lcl <- log(1.27)
    label("Clearance at 10 kg fat-free mass, fully mature (L/h)") # Table 3 'Clearance-CL' pyrazinamide 1.27 L/h (1.19-1.33); control stream THETA(3) = 1.25347
    lvc <- log(10.8)
    label("Volume of distribution at 10 kg fat-free mass (L)") # Table 3 'Central volume of distribution-V' 10.8 L (10.4-11.2); control stream THETA(4) = 10.7794
    lka <- log(1.89)
    label("First-order absorption rate constant, whole tablets (1/h)") # Table 3 'Ka' 1.89 1/h (1.65-2.25); control stream THETA(5) = 1.89619
    ltlag <- log(0.154)
    label("Absorption lag time (h)") # Table 3 'Lag time' 0.154 h (0.098-0.218); control stream THETA(9) = 0.154065
    lfdepot <- fixed(log(1))
    label("Oral bioavailability (unitless)") # Table 3 'Bioavailability-F' 1 FIXED; control stream THETA(6) = 1 FIX

    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on clearance (unitless)") # Methods; control stream ALLMCL_FFM = (FFM/TVFFM)**0.75
    cov_ffm_vc <- fixed(1)
    label("Allometric exponent of fat-free mass on volume (unitless)") # Methods; control stream ALLMV_FFM = (FFM/TVFFM)

    ltmat50 <- log(11.5)
    label("Postmenstrual age at 50% of adult clearance (month)") # Table 3 'Post-menstrual age at 50% adult CL' 11.5 months (10.2-12.2); control stream THETA(1) = 2.42562 (exp = 11.3)
    lhill_cl <- log(3.42)
    label("Shape (Hill) coefficient of the clearance maturation function (unitless)") # Table 3 'Gamma' 3.42 (2.29-5.11); control stream THETA(2) = 1.23651 (exp = 3.44), used as EXP(GAMMA)

    cov_lopinavir_cl <- 0.485
    label("Fractional change in clearance with lopinavir/ritonavir (unitless)") # Table 3 'Lopinavir/ritonavir on CL' +48.5% (+39.4 to +57.7); control stream THETA(13) = 1.47945
    cov_form_crushed_or_dispersed_ka <- 0.980
    label("Fractional change in ka when tablets were crushed (unitless)") # Table 3 'Crushing tablets on Ka' +98.0% (+64.0 to +137); control stream THETA(11) = 1.99281
    cov_study_dndi_fdepot <- -0.272
    label("Fractional change in bioavailability in the DNDi study (unitless)") # Table 3 'Study on F' -27.2% (-20.9 to -34.1), footnote 5; control stream THETA(12) = 0.722167
    cov_study_datic_prepk_fdepot <- -0.366
    label("Fractional change in bioavailability of the DATiC doses before the pharmacokinetic day (unitless)") # Table 3 'Yesterday's F' -36.6% (-29.3 to -42); control stream THETA(15) = 0.641779
    cov_study_dndi_tygerberg_iov_fdepot <- 2.74
    label("Fold scaling of the occasion deviate on bioavailability at the DNDi Tygerberg site (unitless)") # Table 3 'Study or site on BOV on F' 2.74 (2.18-3.32); control stream THETA(14) = 2.67136
    cov_assay_lab_india_cc <- 1.34
    label("Fold scaling of concentrations assayed in the India laboratory (unitless)") # Table 3 'Lab_Scaling' 1.34 (1.28-1.42), footnote 7; control stream THETA(10) = 1.34752

    # Random effects: Table 3 percentages are omega standard deviations on
    # the log scale (S1 Text $OMEGA 0.0491627 -> 22.2%, 0.843296 -> 91.8%);
    # variances are (Table 3 %/100)^2.
    etalcl ~ 0.0484 # Table 3 BSV CL 22.0% (20.4-24.5); 0.220^2
    etaiov_fdepot_1 ~ 0.088804 # Table 3 BOV F 29.8% (28.0-33.2); 0.298^2
    etaiov_fdepot_2 ~ fix(0.088804) # control stream $OMEGA BLOCK(1) SAME
    etaiov_fdepot_3 ~ fix(0.088804) # control stream $OMEGA BLOCK(1) SAME
    etaiov_fdepot_4 ~ fix(0.088804) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 0.508369 # Table 3 BOV Ka 71.3% (61.8-82.6); 0.713^2
    etaiov_ka_2 ~ fix(0.508369) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_3 ~ fix(0.508369) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_4 ~ fix(0.508369) # control stream $OMEGA BLOCK(1) SAME
    etaiov_tlag_1 ~ 0.840889 # Table 3 BOV lag time 91.7% (70.5-121.6); 0.917^2
    etaiov_tlag_2 ~ fix(0.840889) # control stream $OMEGA BLOCK(1) SAME
    etaiov_tlag_3 ~ fix(0.840889) # control stream $OMEGA BLOCK(1) SAME
    etaiov_tlag_4 ~ fix(0.840889) # control stream $OMEGA BLOCK(1) SAME

    # Control stream $ERROR: PROP = IPRED*THETA(7); ADD = THETA(8) +
    # 0.2*LLOQ with THETA(8) = 0 FIX and LLOQ = 0.200 mg/L;
    # W = SQRT(ADD**2 + PROP**2).
    propSd <- 0.0721
    label("Proportional residual error (fraction)") # Table 3 proportional error 7.21% (7.15-8.03); control stream THETA(7) = 0.0756404
    addSd <- fixed(0.0400)
    label("Additive residual error, post-dose samples (mg/L)") # Table 3 additive error 0.0400 FIXED (= 0.2 x 0.200 mg/L LLOQ)
    cov_sample_predose_addsd <- 1.10
    label("Extra additive residual error on pre-dose samples (mg/L)") # Table 3 'Pre-dose additive error' 1.10 mg/L (0.885-1.25), footnote 8
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 +
      oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4
    iov_tlag <- oc1 * etaiov_tlag_1 + oc2 * etaiov_tlag_2 +
      oc3 * etaiov_tlag_3 + oc4 * etaiov_tlag_4

    pma <- AGE * 12 + 9
    tm50_cl <- exp(ltmat50)
    hill_cl <- exp(lhill_cl)
    mat_cl <- pma^hill_cl / (pma^hill_cl + tm50_cl^hill_cl)

    # Bioavailability: DNDi study factor, DATiC pre-PK-day factor (doses
    # with OCC <= 1), and the Tygerberg-site scaling of the occasion deviate.
    prepk_datic <- STUDY_DATIC * (OCC <= 1)
    f_cov <- (1 + cov_study_dndi_fdepot * STUDY_DNDI) *
      (1 + cov_study_datic_prepk_fdepot * prepk_datic)
    iov_fdepot_scaled <- iov_fdepot * cov_study_dndi_tygerberg_iov_fdepot^STUDY_DNDI_TYGERBERG
    fdepot <- exp(lfdepot + iov_fdepot_scaled) * f_cov

    cl <- exp(lcl + etalcl) * (FFM / 10)^cov_ffm_cl * mat_cl *
      (1 + cov_lopinavir_cl * CONMED_LOPINAVIR)
    vc <- exp(lvc) * (FFM / 10)^cov_ffm_vc
    ka <- exp(lka + iov_ka) * (1 + cov_form_crushed_or_dispersed_ka * FORM_CRUSHED_OR_DISPERSED)
    tlag <- exp(ltlag + iov_tlag)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- fdepot
    alag(depot) <- tlag

    Cc <- central / vc * cov_assay_lab_india_cc^ASSAY_LAB_INDIA
    addSd_total <- addSd + cov_sample_predose_addsd * SAMPLE_PREDOSE
    Cc ~ add(addSd_total) + prop(propSd)
  })
}
