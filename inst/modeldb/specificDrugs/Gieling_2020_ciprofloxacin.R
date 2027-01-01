Gieling_2020_ciprofloxacin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous ciprofloxacin in",
    "critically ill adult ICU patients (Gieling 2020). Linear elimination",
    "from the central compartment with total clearance partitioned into an",
    "allometrically scaled non-renal arm (fat-free mass reference 58.2 kg,",
    "exponent 0.75) and an unscaled renal arm proportional to BSA-de-indexed",
    "absolute MDRD eGFR (mL/min). Central volume, peripheral volume, and",
    "intercompartmental clearance are allometrically scaled to fat-free mass",
    "(exponents 1, 1, and 0.75). Includes IIV on CL, V1, and V2, two-occasion",
    "IOV on CL, and proportional residual error."
  )
  reference <- paste(
    "Gieling EM, Wallenburg E, Frenzel T, de Lange DW, Schouten JA,",
    "ten Oever J, Kolwijck E, Burger DM, Pickkers P, ter Heine R,",
    "Bruggemann RJM. Higher Dosage of Ciprofloxacin Necessary in Critically",
    "Ill Patients: A New Dosing Algorithm Based on Renal Function and",
    "Pathogen Susceptibility. Clin Pharmacol Ther. 2020;108(4):770-774.",
    "doi:10.1002/cpt.1855"
  )
  vignette <- "Gieling_2020_ciprofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "ciprofloxacin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "ciprofloxacin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to a reference fat-free mass of 58.2 kg with",
        "exponents 0.75 on non-renal CL and Q and 1 on V1 and V2 (Supplement",
        "4 'Pharmacokinetic analysis'). Renal clearance is not scaled by FFM",
        "because body size is already incorporated into absolute MDRD eGFR via",
        "Du Bois BSA. Note: the main text Methods summarizes body-size scaling",
        "broadly as 'total body weight' and defers to the Supplementary",
        "material for the explicit fat-free mass specification."
      ),
      source_name = "fat free mass"
    ),
    CRCL = list(
      description = "Absolute (BSA-de-indexed) MDRD estimated glomerular filtration rate",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "RAW, NOT BSA-normalized (mL/min, not mL/min/1.73 m^2). Supplement 4",
        "'Pharmacokinetic analysis': normalized MDRD (mL/min/1.73 m^2) =",
        "175 * (SCr / 88.4)^-1.154 * age^-0.203 (* 0.742 for females), with",
        "SCr in umol/L, converted to absolute MDRD = normalized MDRD *",
        "(BSA / 1.73) using Du Bois BSA = WT^0.425 * HT^0.725 * 0.007184.",
        "Cohort median 78 mL/min (range 23-208 mL/min, main text Results).",
        "Enters renal clearance linearly as 0.223 * CRCL = (0.223 * 78) *",
        "(CRCL / 78) L/h (Table S1 slope 0.223 L/h/mL/min)."
      ),
      source_name = "MDRD"
    ),
    OCC = list(
      description = "Integer-valued sampling occasion index for inter-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "OCC = 1 or 2 for the two PK sampling occasions collected 12-24 h",
        "apart within 24 h of ciprofloxacin initiation (main text Methods).",
        "Both occasions share the single estimated IOV variance (CV 13.4%,",
        "Table S1). Records with OCC outside 1..2 (e.g., OCC = 0) carry no",
        "IOV term on CL."
      ),
      source_name = "occasion"
    )
  )

  covariatesDataExcluded <- list(
    CYSC = list(
      description = "Serum cystatin C",
      units = "mg/L",
      type = "continuous",
      notes = paste(
        "Collected and evaluated via CKD-EPIcysC (dOFV -37.92) and",
        "CKD-EPIcreat-cysC (dOFV -58.84) in Table S1; not retained because",
        "creatinine-based MDRD achieved the best fit (dOFV -70.82)."
      ),
      source_name = "serum cystatin C"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    n_observations = 531L,
    age_range = "30-87 years",
    age_median = "68 years",
    sex_female_pct = 46.2,
    disease_state = paste(
      "Critically ill adult ICU patients treated with intravenous",
      "ciprofloxacin; majority (28/39, 71.8%) treated for pneumonia."
    ),
    dose_range = "200 mg IV q12h (n = 3), 400 mg IV q12h (n = 34), or 400 mg IV q8h (n = 2).",
    renal_function = "Absolute MDRD eGFR median 78 mL/min (range 23-208 mL/min); Table S2 virtual cohort normalized MDRD median 78 mL/min/1.73 m^2 (IQR 62-96).",
    regions = "The Netherlands (prospective observational multicenter ICU study).",
    notes = paste(
      "39 ICU patients (21 males, 18 females) contributing 531 serum",
      "ciprofloxacin samples across two 8-point dosing-interval curves",
      "separated by 12-24 h within 24 h of therapy start. Median observed",
      "AUC0-24h 30.4 mg*h/L (range 14.5-103.5 mg*h/L). Fitted in NONMEM",
      "version 7.4. Study demographics in main text Results; parameter",
      "estimates in Supplement 4 Table S1; virtual ICU simulation cohort",
      "(N = 10,000) demographics in Table S2."
    )
  )

  ini({
    # Structural parameters: Supplement 4 Table S1 'MDRD (final model)' column
    # (RSE% from NONMEM covariance step in brackets). Non-renal CL, V1, Q, and
    # V2 are referenced to FFM = 58.2 kg. Table S1 reports theta CLrenal as
    # 0.223 L/h/mL/min; multiplying by the cohort median absolute MDRD of
    # 78 mL/min gives the typical renal clearance at CRCL = 78 mL/min
    # (17.394 L/h), so exp(lcl_renal) * (CRCL / 78) equals 0.223 * CRCL
    # identically (matching the base-model CL of 20.3 L/h, Figure S1, and
    # Figure 1 PTA curves).
    lcl_nonrenal <- log(3.77);       label("Non-renal clearance at FFM 58.2 kg (L/h)")                       # Table S1 'theta CLnon-renal (L/h)' = 3.77 (RSE 0.8%)
    lcl_renal  <- log(0.223 * 78); label("Renal clearance at absolute MDRD eGFR 78 mL/min (L/h)")          # Table S1 'theta CLrenal (L/h/mL/min)' = 0.223 (RSE 0.4%) * median MDRD 78 mL/min
    lvc        <- log(65.8);       label("Central volume of distribution V1 at FFM 58.2 kg (L)")           # Table S1 'V1 (L)' = 65.8 (RSE 1.3%)
    lq         <- log(58.2);       label("Intercompartmental clearance Q at FFM 58.2 kg (L/h)")            # Table S1 'Q (L/h)' = 58.2 (RSE 2.7%)
    lvp        <- log(92.8);       label("Peripheral volume of distribution V2 at FFM 58.2 kg (L)")        # Table S1 'V2 (L)' = 92.8 (RSE 0.3%)

    # A priori allometric scaling exponents on fat-free mass (Supplement 4
    # 'Pharmacokinetic analysis': exponents 0.75 for flows and 1 for volumes,
    # excluding renal clearance).
    cov_ffm_cl_q  <- fixed(0.75); label("Allometric FFM exponent on non-renal CL and Q (unitless)")          # Supplement 4 'Pharmacokinetic analysis', flow exponent 0.75
    cov_ffm_vc_vp <- fixed(1);    label("Allometric FFM exponent on V1 and V2 (unitless)")                   # Supplement 4 'Pharmacokinetic analysis', volume exponent 1

    # Inter-individual variability: Table S1 reports CV%; log-normal variance
    # omega^2 = log(1 + CV^2). Diagonal OMEGA (no off-diagonals reported).
    etalcl ~ 0.06444  # Table S1 'IIVCL (%)' = 25.8 (RSE 18.4%) -> log(1 + 0.258^2)
    etalvc ~ 0.39689  # Table S1 'IIVV1 (%)' = 69.8 (RSE 14.2%) -> log(1 + 0.698^2)
    etalvp ~ 0.06252  # Table S1 'IIVV2 (%)' = 25.4 (RSE 15.9%) -> log(1 + 0.254^2)

    # Inter-occasion variability on CL across two occasions (Methods: two PK
    # curves 12-24 h apart). Table S1 reports CV = 13.4% (RSE 22.6%);
    # pi^2 = log(1 + 0.134^2) = 0.01780, shared across occasions 1 and 2.
    etaiov_cl_1 ~ 0.01780         # Table S1 'IOVCL (%)' = 13.4 (RSE 22.6%) -> log(1 + 0.134^2)
    etaiov_cl_2 ~ fixed(0.01780)  # SAME-equivalent variance for occasion 2

    # Residual error: Supplement 4 'Pharmacokinetic analysis' ('A proportional
    # error model was selected to model residual error'), Table S1.
    propSd <- 0.135; label("Proportional residual error (fraction)")                                       # Table S1 'Residual variability (%)' = 13.5 (RSE 0.1%)
  })

  model({
    # 1. Derived occasion indicators for two-occasion IOV on CL
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    # 2. Individual PK parameters
    # Total clearance = FFM-scaled non-renal CL + absolute-MDRD-scaled renal CL,
    # with log-normal IIV and IOV applied to total CL.
    cl_nonrenal <- exp(lcl_nonrenal) * (FFM / 58.2)^cov_ffm_cl_q
    cl_renal  <- exp(lcl_renal)  * (CRCL / 78)
    cl        <- (cl_nonrenal + cl_renal) * exp(etalcl + iov_cl)

    vc <- exp(lvc + etalvc) * (FFM / 58.2)^cov_ffm_vc_vp
    q  <- exp(lq)           * (FFM / 58.2)^cov_ffm_cl_q
    vp <- exp(lvp + etalvp) * (FFM / 58.2)^cov_ffm_vc_vp

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. Two-compartment ODE system (IV infusion into central via rate/dur)
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Observation and error (mg / L = mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
