Melin_2022_dapagliflozin <- function() {
  description <- paste(
    "Two-compartment population PK model for oral dapagliflozin in adults",
    "with type 1 diabetes mellitus on background insulin therapy, pooled",
    "from one phase 2a study and the phase 3 DEPICT-1 and DEPICT-2 studies",
    "(Melin 2022; 1150 patients, 5793 concentrations). First-order",
    "absorption with ka fixed to the earlier T2DM/healthy-subject model",
    "and no lag time; first-order elimination. CL/F carries power effects",
    "of body weight and MDRD eGFR (reference 78.7 kg and 88.6",
    "mL/min/1.73 m^2) and a linear female-sex effect; Vc/F carries linear",
    "effects of body weight, age and female sex. Log-normal IIV on CL/F,",
    "Vc/F and Q/F; proportional residual error estimated separately for",
    "the phase 2a and the phase 3 studies."
  )
  reference <- paste(
    "Melin J, Tang W, Rekic D, Hamren B, Penland RC, Boulton DW, Parkinson J.",
    "Dapagliflozin Pharmacokinetics Is Similar in Adults With Type 1 and",
    "Type 2 Diabetes Mellitus. J Clin Pharmacol. 2022;62(10):1227-1235.",
    "doi:10.1002/jcph.2062."
  )
  vignette <- "Melin_2022_dapagliflozin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(analyte = "dapagliflozin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "dapagliflozin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dapagliflozin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed baseline value. Power effect (WT/78.7)^0.41 on CL/F and",
        "linear effect (1 + 0.00811 * (WT - 78.7)) on Vc/F (Equations 2 and",
        "3; Table S2 footnotes d and e). Reference 78.7 kg is the body",
        "weight of the reference individual in the Figure 2 caption (the",
        "cohort median, printed as 78.6 kg in Table S1). Cohort range",
        "45.9-185 kg (Table S1)."
      ),
      source_name = "BWT"
    ),
    CRCL = list(
      description = "Baseline eGFR by the MDRD equation, BSA-normalized",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Estimated glomerular filtration rate by the Modification of Diet in",
        "Renal Disease equation (Methods, Covariate Assessment). Power",
        "effect (eGFR/88.6)^0.33 on CL/F (Equation 2; Table S2 footnote d).",
        "Reference 88.6 mL/min/1.73 m^2 is the eGFR of the reference",
        "individual in the Figure 2 caption (cohort median, printed as 88.5",
        "in Table S1). Cohort range 33.1-179 mL/min/1.73 m^2 (Table S1)."
      ),
      source_name = "eGFR"
    ),
    SEXF = list(
      description = "Sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Source SEX enters as (1 + SEX * theta) with theta = -0.14 on CL/F",
        "and -0.175 on Vc/F (Equations 2-3; Table S2). The Results state",
        "'higher CL/F for male patients' and 'higher Vc/F for male",
        "patients', and the Figure 2 reference individual is male with the",
        "female AUC ratio above 1, so SEX = 1 is female: same orientation",
        "as the canonical SEXF."
      ),
      source_name = "SEX"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear effect (1 + (-0.00338) * (AGE - 43)) on Vc/F (Table S2",
        "footnote e 'Linear model'). The reference age is not printed; 43",
        "years is the cohort median (Table S1), consistent with the",
        "'reference patient (White man with median covariates)' of the",
        "Methods. Age was also screened on CL/F and not retained. Cohort",
        "range 18-75 years (Table S1)."
      ),
      source_name = "AGE"
    ),
    STUDY_PHASE2 = list(
      description = "Phase 2 study-stratum indicator (1 = phase 2a NCT01498185, 0 = phase 3 DEPICT-1 / DEPICT-2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase 3 studies NCT02268214 and NCT02460978)",
      notes = paste(
        "Selects the proportional residual-error magnitude only: 32.3% for",
        "the richly sampled phase 2a study and 37.3% for the two phase 3",
        "studies (Results; Table S2). It touches no structural or covariate",
        "parameter. There is no phase 1 stratum in this analysis."
      ),
      source_name = "study (not a published column)"
    )
  )

  covariatesDataExcluded <- list(
    RACE_BLACK = list(
      description = "Black / African American race indicator (1 = Black, 0 = not Black)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened by SCM on CL/F and Vc/F and not retained. Estimated only in",
        "the full covariate model used for the Figure 2 forest plot (Table",
        "S2: Black/African American~CL/F = -0.0669, RSE 104%). 2.26% of",
        "patients (Table S1)."
      )
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator (1 = Asian, 0 = not Asian)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened by SCM and not retained. Full covariate model only (Table",
        "S2: Asian~CL/F = -0.00881, RSE 414%). 8.96% of patients (Table S1)."
      )
    ),
    RACE_OTHER = list(
      description = "Other race indicator (Other, Native Hawaiian / Other Pacific Islander)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened by SCM and not retained. Full covariate model only (Table",
        "S2: Other race~CL/F = 0.0667, RSE 83.6%). 1.13% of patients (Table",
        "S1)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1150L,
    n_studies = 3L,
    n_observations = 5793L,
    studies = paste(
      "NCT01498185 (MB102072, phase 2a, n = 54; 1, 2.5, 5 or 10 mg once daily",
      "for 2 weeks, rich sampling on day 7), NCT02268214 (DEPICT-1, phase 3,",
      "n = 566) and NCT02460978 (DEPICT-2, phase 3, n = 530; 5 or 10 mg once",
      "daily for 24 weeks, sparse sampling on day 1 and weeks 12, 18 and 24)",
      "(Table 1)."
    ),
    age_range = "18-75 years",
    age_median = "43 years",
    weight_range = "45.9-185 kg",
    weight_median = "78.6 kg",
    bmi_range = "18.2-65.8 kg/m^2 (median 27.2)",
    sex_female_pct = 53.7,
    race_ethnicity = c(White = 87.7, Black = 2.26, Asian = 8.96, Other = 1.13),
    disease_state = "Adults with type 1 diabetes mellitus and inadequate glycemic control on background insulin therapy.",
    renal_function = "MDRD eGFR median 88.5 (range 33.1-179) mL/min/1.73 m^2.",
    dose_range = "Oral dapagliflozin 1, 2.5, 5 or 10 mg once daily (phase 2a); 5 or 10 mg once daily (phase 3).",
    regions = "Multinational (North America, South America, Europe, Israel, Australia, Japan).",
    notes = paste(
      "Baseline demographics from Table S1 of the Supplemental Information.",
      "Samples below the LLOQ (1.9%), presumed post-dose 'pre-dose' samples",
      "(concentration > Cmax/2) and samples with wrong or missing dosing or",
      "sampling times were excluded. NONMEM 7.3 with PsN 4.4.8. Final",
      "estimates from Table S2 'Final popPK Model'."
    )
  )

  ini({
    # Typical values for the reference individual: male, 78.7 kg, eGFR 88.6
    # mL/min/1.73 m^2, 43 years (Figure 2 caption; Table S1 median age).
    lka <- fixed(log(2.97)); label("Absorption rate constant ka (1/h)") # Table S2 Final popPK Model 'Ka' 2.97 (fix), carried from the previous T2DM/healthy-subject model
    lcl <- log(20.5); label("Apparent clearance CL/F (L/h)") # Table S2 Final popPK Model 'CL/F' 20.5 L/h (RSE 1.95%)
    lvc <- log(87); label("Apparent central volume Vc/F (L)") # Table S2 Final popPK Model 'Vc/F' 87 L (RSE 2.53%)
    lvp <- log(141); label("Apparent peripheral volume Vp/F (L)") # Table S2 Final popPK Model 'Vp/F' 141 L (RSE 7.45%)
    lq <- log(12.3); label("Apparent intercompartmental clearance Q/F (L/h)") # Table S2 Final popPK Model 'Q/F' 12.3 L/h (RSE 5.89%)

    # Covariate effects on CL/F (Equation 2)
    cov_wt_cl <- 0.41; label("Power exponent of (WT/78.7) on CL/F (unitless)") # Table S2 Final popPK Model 'BWT~CL/F' 0.41 (power, RSE 14.8%)
    cov_crcl_cl <- 0.33; label("Power exponent of (eGFR/88.6) on CL/F (unitless)") # Table S2 Final popPK Model 'eGFR~CL/F' 0.33 (power, RSE 15.9%)
    cov_sexf_cl <- -0.14; label("Fractional change in CL/F for female sex (fraction)") # Table S2 Final popPK Model 'SEX~CL/F' -0.14 (linear, RSE 14.7%)

    # Covariate effects on Vc/F (Equation 3; Table S2 footnote e 'Linear model')
    cov_wt_vc <- 0.00811; label("Linear coefficient of (WT - 78.7) on Vc/F (1/kg)") # Table S2 Final popPK Model 'BWT~Vc/F' 0.00811 (linear, RSE 8.5%)
    cov_age_vc <- -0.00338; label("Linear coefficient of (AGE - 43) on Vc/F (1/year)") # Table S2 Final popPK Model 'AGE~Vc/F' -0.00338 (linear, RSE 27.9%)
    cov_sexf_vc <- -0.175; label("Fractional change in Vc/F for female sex (fraction)") # Table S2 Final popPK Model 'SEX~Vc/F' -0.175 (linear, RSE 12.9%)

    # IIV reported as %CV; omega^2 = log(CV^2 + 1)
    etalcl ~ 0.110003 # Table S2 Final popPK Model BSV 'CL/F' 34.1 %CV: log(0.341^2 + 1)
    etalvc ~ 0.027183 # Table S2 Final popPK Model BSV 'Vc/F' 16.6 %CV: log(0.166^2 + 1)
    etalq ~ 0.118064 # Table S2 Final popPK Model BSV 'Q/F' 35.4 %CV: log(0.354^2 + 1)

    # Proportional residual error per study phase (Results; Table S2)
    propSd_Cc_phase2 <- 0.323; label("Proportional residual SD, phase 2a study NCT01498185 (fraction)") # Table S2 Final popPK Model 'Proportional error NCT01498185' 32.3 %CV
    propSd_Cc_phase3 <- 0.373; label("Proportional residual SD, phase 3 studies NCT02268214 and NCT02460978 (fraction)") # Table S2 Final popPK Model 'Proportional error NCT02268214 and NCT02460978' 37.3 %CV
  })
  model({
    ka <- exp(lka)
    # Equation 2: power effects of weight and eGFR, linear effect of sex
    cl <- exp(lcl + etalcl) * (WT / 78.7)^cov_wt_cl * (CRCL / 88.6)^cov_crcl_cl *
      (1 + cov_sexf_cl * SEXF)
    # Equation 3 with the linear weight and age forms of Table S2 footnote e
    vc <- exp(lvc + etalvc) * (1 + cov_wt_vc * (WT - 78.7)) *
      (1 + cov_age_vc * (AGE - 43)) * (1 + cov_sexf_vc * SEXF)
    vp <- exp(lvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc

    propSd <- propSd_Cc_phase2 * STUDY_PHASE2 + propSd_Cc_phase3 * (1 - STUDY_PHASE2)
    Cc ~ prop(propSd)
  })
}
