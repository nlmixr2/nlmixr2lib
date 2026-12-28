Widmer_2006_imatinib_demographic <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption and ",
    "first-order elimination for oral imatinib in adults with ",
    "gastrointestinal stromal tumor (GIST), chronic myeloid leukemia ",
    "(CML), or acute lymphoblastic leukemia (ALL) (Widmer 2006, ",
    "Demographic covariates model, n = 59, Table 2 and Appendix I). ",
    "Apparent oral clearance (CL/F) includes additive linear effects of ",
    "body weight (WT, centered at 70 kg), age (AGE, centered at 50 years), ",
    "sex (SEXF via q = 1 - SEXF), and diagnosis (TUMTP_GIST, 1 = GIST, ",
    "0 = CML) per Equation 3 and Appendix I (p. 107). Structural typical ",
    "values, IIV, and proportional residual error come from Table 2 ",
    "(p. 103); covariate slopes come from Appendix I (p. 107). Unprinted ",
    "parameters (multivariable sex slope theta_5 on Vd, CL-Vd OMEGA ",
    "covariance, and demographic-model creatinine clearance slopes marked ",
    "'data not shown') remain unencoded; see Widmer_2006_imatinib for ",
    "the paper's final saturable alpha-1 acid glycoprotein binding model ",
    "and Widmer_2006_imatinib_agp_renal for the Appendix IV n = 47 renal ",
    "subpopulation model."
  )
  reference <- paste0(
    "Widmer N, Decosterd LA, Csajka C, Leyvraz S, Duchosal MA, Rosselet A, ",
    "Rochat B, Eap CB, Henry H, Biollaz J, Buclin T. Population ",
    "pharmacokinetics of imatinib and the role of alpha1-acid glycoprotein. ",
    "Br J Clin Pharmacol. 2006;62(1):97-112. ",
    "doi:10.1111/j.1365-2125.2006.02719.x. PMC1885072. PMID:16842382. ",
    "Table 2 (p. 103), Equations 1-4 (p. 100), and Appendix I (p. 107)."
  )
  vignette <- "Widmer_2006_imatinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "imatinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "imatinib", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters CL/F linearly as relative deviation (WT - 70) / 70 per ",
        "Equation 3 (BWmean = 70 kg, p. 100). Study cohort median 71 kg ",
        "(range 44-110 kg, Table 1)."
      ),
      source_name = "BW"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Enters CL/F linearly as relative deviation (AGE - 50) / 50 per ",
        "Equation 3 (AGEmean = 50 years, p. 100). Study cohort median 55 ",
        "years (range 20-79 years, Table 1)."
      ),
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste0(
        "Source Equation 3 codes q = 0 for female and q = 1 for male in ",
        "+theta_2 * q - theta_2 * (1 - q). Canonical SEXF is 1 for female ",
        "and 0 for male, so q_male = 1 - SEXF is substituted inside model(), ",
        "preserving theta_2 = +0.8 L/h verbatim (+0.8 L/h for males, -0.8 ",
        "L/h for females; Results p. 103: CL decreased in female vs male ",
        "patients). The sex effect theta_5 on Vd (Equation 4, Delta OF = ",
        "-5.1) is omitted because Appendix I omits the theta_5 column."
      ),
      source_name = "q"
    ),
    TUMTP_GIST = list(
      description = "Gastrointestinal stromal tumor indicator (1 = GIST, 0 = CML)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CML)",
      notes = paste0(
        "Source Equation 3 codes p = 0 for CML and p = 1 for GIST in ",
        "+theta_4 * p - theta_4 * (1 - p), same orientation as canonical ",
        "TUMTP_GIST. Cohort comprised 38 GIST, 20 CML, and 1 ALL patient ",
        "(coding of the single ALL patient is not specified in the paper)."
      ),
      source_name = "p"
    )
  )

  covariatesDataExcluded <- list(
    AAG = list(
      description = "Alpha-1 acid glycoprotein plasma concentration",
      units = "g/L",
      type = "continuous",
      notes = paste0(
        "Not part of the n = 59 demographic covariates model; modeled ",
        "mechanistically in Widmer_2006_imatinib.R (n = 51) and ",
        "Widmer_2006_imatinib_agp_renal.R (n = 47)."
      ),
      source_name = "AGPtot"
    ),
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance",
      units = "mL/min",
      type = "continuous",
      notes = paste0(
        "Results p. 105 states that significant CLCRT effects on CLu and ",
        "Vd in the n = 47 AGP subpopulation were 'in line with those ",
        "obtained with the demographic model (data not shown)'. No ",
        "demographic-model CLCRT slopes are printed; see ",
        "Widmer_2006_imatinib_agp_renal.R for the printed Appendix IV ",
        "n = 47 AGP-model CRCL terms."
      ),
      source_name = "CLCRT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 59L,
    n_studies = 1L,
    n_observations = "321 imatinib plasma samples (median 4 per patient, range 1-14; 5 patients with 9-sample 0-8 h intensive profiles)",
    age_range = "20-79 years",
    age_median = "55 years",
    weight_range = "44-110 kg",
    weight_median = "71 kg",
    height_range = "152-189 cm",
    height_median = "172 cm",
    sex_female_pct = 44.1,
    disease_state = "Adults with GIST (n = 38), CML (n = 20), or ALL (n = 1)",
    dose_range = "Oral imatinib 150-800 mg daily under steady-state conditions (>= 1 month unchanged dosage)",
    regions = "Switzerland (University Hospital, Lausanne)",
    bioanalytical = "Validated reversed-phase HPLC (LLOQ 50 ug/L = 50 ng/mL; precision < 2.5% from 100 to 10000 ug/L)",
    notes = paste0(
      "Baseline demographics from Widmer 2006 Table 1 (p. 99) and Methods ",
      "(p. 98). Observed total plasma concentrations ranged from 67 to ",
      "11221 ug/L (ng/mL). CYP3A4 inhibitors (n = 9) and inducers (n = 3) ",
      "were tested and showed no significant effect (Delta OF = -0.8 and ",
      "0.0, Results p. 103)."
    )
  )

  ini({
    # ----- Structural parameters (Table 2, p. 103, Demographic model) -----
    # Note: Appendix I final row prints theta_a = 12.8 L/h, theta_b = 258 L,
    # theta_c = 0.437 /h (without Table 2 SEs/IIV/sigma). Per Table 2 as
    # final printed summary (matching published t1/2 = 17 h and t1/2a = 1.1 h),
    # Table 2 typical values are paired with Appendix I printed CL slopes.
    lka <- log(0.61); label("First-order absorption rate constant ka (1/h)")  # Table 2, Demographic: ka = 0.61 /h (SE 30.0%)
    lcl <- log(14.3); label("Apparent oral clearance CL/F at covariate center (L/h)")  # Table 2, Demographic: CL = 14.3 L/h (SE 7.1%)
    lvc <- log(347); label("Apparent volume of distribution Vd/F (L)")  # Table 2, Demographic: Vd = 347 L (SE 17.9%)

    # ----- Demographic covariate slopes on CL/F (Eq. 3, p. 100; Appendix I final row, p. 107) -----
    # Sex slope theta_5 on Vd (Eq. 4, Delta OF = -5.1) is omitted from
    # Appendix I (no theta_5 column printed) and left unencoded.
    cov_wt_cl <- 12.7; label("Linear body-weight slope on CL/F per relative deviation from 70 kg (L/h)")  # Appendix I final row: theta_1 = 12.7
    cov_sexf_cl <- 0.8; label("Sex half-difference on CL/F, +male / -female via q = 1 - SEXF (L/h)")  # Appendix I final row: theta_2 = 0.8
    cov_age_cl <- -2.1; label("Linear age slope on CL/F per relative deviation from 50 years (L/h)")  # Appendix I final row: theta_3 = -2.1
    cov_tumtp_gist_cl <- -1.0; label("Diagnosis half-difference on CL/F, +GIST / -CML (L/h)")  # Appendix I final row: theta_4 = -1.0

    # ----- Inter-individual variability (Table 2, p. 103, Demographic; Eq. 14 log-normal) -----
    # Exact log-normal variance omega^2 = log(CV^2 + 1). Results p. 103
    # notes a significant CL-Vd covariance (Delta OF = -18.4), but neither
    # Table 2 nor Appendix I prints the covariance estimate, so etalcl and
    # etalvc are encoded as independent diagonal elements.
    etalcl ~ 0.12186  # Table 2, Demographic: IIV CL 36% CV (SE 28.6%) -> log(0.36^2 + 1)
    etalvc ~ 0.33426  # Table 2, Demographic: IIV Vd 63% CV (SE 39.6%) -> log(0.63^2 + 1)

    # ----- Residual unexplained variability (Table 2, p. 103; Eq. 15) -----
    propSd <- 0.31; label("Proportional residual error (fraction)")  # Table 2, Demographic: sigma = 31% CV (SE 20.3%)
  })

  model({
    # ----- 1. Derived covariate terms -----
    # Source Eq. 3 uses q = 0 for female and q = 1 for male; canonical SEXF
    # is 1 for female and 0 for male.
    q_male <- 1 - SEXF

    # ----- 2. Individual parameters -----
    ka <- exp(lka)
    cl <- (
      exp(lcl) +
        cov_wt_cl * (WT - 70) / 70 +
        cov_sexf_cl * q_male - cov_sexf_cl * (1 - q_male) +
        cov_age_cl * (AGE - 50) / 50 +
        cov_tumtp_gist_cl * TUMTP_GIST - cov_tumtp_gist_cl * (1 - TUMTP_GIST)
    ) * exp(etalcl)
    vc <- exp(lvc + etalvc)

    # ----- 3. Micro-constants -----
    kel <- cl / vc

    # ----- 4. ODE system (Eqs. 1-2, p. 100) -----
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # ----- 5. Observation and error -----
    # central is mg and vc is L, so central/vc is mg/L; x 1000 gives ng/mL (ug/L).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
