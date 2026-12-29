Hu_2015_peginterferon_beta_1a <- function() {
  description <- "One-compartment population PK model with first-order absorption for subcutaneous peginterferon beta-1a in adults with normal renal function, mild to severe renal impairment, or end-stage renal disease on hemodialysis (Hu 2015). Linear Cockcroft-Gault creatinine-clearance effect on clearance outside ESRD, separate clearance and volume (with their own IIV block) for ESRD subjects, an additional first-order elimination rate constant active during hemodialysis sessions, and an absorption rate constant constrained above the elimination rate constant."
  reference <- "Hu X, Seddighzadeh A, Stecher S, Zhu Y, Goyal J, Matson M, Marbury T, Smith W, Nestorov I, Hung S. Pharmacokinetics, pharmacodynamics, and safety of peginterferon beta-1a in subjects with normal or impaired renal function. J Clin Pharmacol. 2015;55(2):179-188. doi:10.1002/jcph.390"
  vignette <- "Hu_2015_peginterferon_beta_1a"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault equation (raw mL/min, NOT BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Hu 2015 Eq. 1 (Cockcroft-Gault). Enters non-ESRD clearance as the linear centred term (1 + cov_crcl_cl * (CRCL - 31)); 31 mL/min is the PsN scm reference, 'close to the median CrCl'. Not used for ESRD subjects (RENALIMP_ESRD = 1), for whom Table 1 states CrCl could not be estimated; supply any finite value for them (it is multiplied by zero), never NA.",
      source_name = "CrCl"
    ),
    RENALIMP_ESRD = list(
      description = "End-stage renal disease on maintenance hemodialysis (1) versus any other renal function group (0)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "ESRD subjects required hemodialysis two to three times per week (Hu 2015 Table 1). Selects the ESRD-specific typical clearance and volume and their own IIV block; the CrCl relationship does not apply to them.",
      source_name = "ESRD"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis session in progress (1) or not (0); time-varying within an ESRD subject",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Hu 2015 Eq. 3 INDEXdialysis (0 = off, 1 = on). Adds kel_hemodialysis to the elimination rate constant while a session runs. The study sessions lasted about 4 h (Results, 'a 4-hour hemodialysis session'). Always 0 for subjects who are not on hemodialysis.",
      source_name = "INDEXdialysis"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "peginterferon beta-1a", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "peginterferon beta-1a", units = "ug", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "36-75 years",
    age_mean = "58.9 years",
    weight_mean = "80.7 kg (group means 71.2-87.9 kg)",
    sex_female_pct = 37,
    disease_state = "Healthy adults (CrCl > 80 mL/min, n = 6) and adults with mild (CrCl > 50 to <= 80 mL/min, n = 9), moderate (> 30 to <= 50, n = 6) or severe (<= 30, n = 8) renal impairment, or end-stage renal disease on hemodialysis two to three times per week (n = 6); CrCl by Cockcroft-Gault, groups per CHMP guidance.",
    dose_range = "Single subcutaneous dose of peginterferon beta-1a 63 ug (3 mild, 2 severe) or 125 ug (6 per group).",
    regions = "United States (NCT01119781; three clinical research centres)",
    renal_function = "Group mean CrCl 111, 70.1, 39.2 and 23.5 mL/min for normal, mild, moderate and severe; not estimable in ESRD.",
    notes = "Single-dose open-label phase 1 renal-impairment study (Hu 2015 Table 1). ESRD subjects were dosed about 2 h after hemodialysis; the next sessions were 3, 5 and 7 days post-dose. Serum sampled to 672 h; ELISA LLOQ 31.3 pg/mL. The ESRD subjects were excluded during model development and added to the final model with separate typical CL and V."
  )

  ini({
    lcl_nonesrd <- log(2.12)
    label("Typical clearance CL/F at CrCl = 31 mL/min, non-ESRD subjects (L/h)") # Hu 2015 Table 3: CL = 2.12 L/h (RSE 11%)
    lvc_nonesrd <- log(229)
    label("Typical central volume V/F, non-ESRD subjects (L)") # Hu 2015 Table 3: V = 229 L (RSE 9.9%)
    lcl_esrd <- log(2.76)
    label("Typical clearance CL/F, ESRD subjects (L/h)") # Hu 2015 Table 3: CL_ESRD = 2.76 L/h (RSE 12%)
    lvc_esrd <- log(305)
    label("Typical central volume V/F, ESRD subjects (L)") # Hu 2015 Table 3: V_ESRD = 305 L (RSE 39%)
    lka_excess <- log(0.0448)
    label("Excess of the absorption rate constant over CL/V, ka = CL/V + ka_excess (1/h)") # Hu 2015 Table 3: DKa = 0.0448 1/h (RSE 16%); Eq. 4
    lkel_hemodialysis <- log(0.0454)
    label("Additional elimination rate constant while a hemodialysis session runs (1/h)") # Hu 2015 Table 3: Kdialysis = 0.0454 1/h (RSE 47%); Eq. 3
    lfdepot <- fixed(log(1))
    label("Subcutaneous bioavailability; CL and V are apparent (fraction)") # Hu 2015 Methods: 'F was not identifiable and was fixed as 1'

    cov_crcl_cl <- 0.00500
    label("Linear CrCl coefficient on non-ESRD clearance, centred at 31 mL/min (1/(mL/min))") # Hu 2015 Table 3: CL_CrCl_COV = 0.00500 (RSE 45%); Eq. 6

    etalcl_nonesrd + etalvc_nonesrd ~ c(0.106, 0.123, 0.194) # Hu 2015 Table 3: omega2 CL 0.106, covV_CL 0.123, omega2 V 0.194
    etalcl_esrd + etalvc_esrd ~ c(0.182, 0.245, 0.561) # Hu 2015 Table 3: omega2 CL_ESRD 0.182, covV_CL_ESRD 0.245, omega2 V_ESRD 0.561
    etalka ~ 0.166 # Hu 2015 Table 3: omega2 Ka 0.166 (RSE 46%)

    expSd <- 0.234
    label("Exponential (log-scale) residual error SD (fraction)") # Hu 2015 Table 3: SD = 0.234 (RSE 6.4%) with sigma2 fixed to 1; Eq. 5
  })

  model({
    # Separate typical values and IIV blocks for ESRD subjects; the CrCl
    # relationship (Eq. 6) applies only outside ESRD. CRCL must be finite
    # for every subject (its value is multiplied by zero for ESRD).
    cl_esrd <- exp(lcl_esrd + etalcl_esrd)
    vc_esrd <- exp(lvc_esrd + etalvc_esrd)
    cl_nonesrd <- exp(lcl_nonesrd + etalcl_nonesrd) * (1 + cov_crcl_cl * (CRCL - 31))
    vc_nonesrd <- exp(lvc_nonesrd + etalvc_nonesrd)
    cl_body <- RENALIMP_ESRD * cl_esrd + (1 - RENALIMP_ESRD) * cl_nonesrd
    vc <- RENALIMP_ESRD * vc_esrd + (1 - RENALIMP_ESRD) * vc_nonesrd

    # Eq. 4: ka is held above the off-dialysis elimination rate constant
    # CL/V by the estimated excess DKa; the Ka eta scales the whole term.
    ka <- (exp(lka_excess) + cl_body / vc) * exp(etalka)

    # Eq. 3: K10 = CL/V + INDEXdialysis * Kdialysis. The dialysis arm is
    # written into cl itself (kel_hemodialysis * vc is a clearance) so the
    # gate acts on the ODE in every solver path.
    kel_hemodialysis <- exp(lkel_hemodialysis)
    cl <- cl_body + RRT_HEMODIAL_ACTIVE * kel_hemodialysis * vc
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- exp(lfdepot)

    # ug / L = ng/mL
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
