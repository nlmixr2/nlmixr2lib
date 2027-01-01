Alsultan_2021_meropenem <- function() {
  description <- paste(
    "One-compartment intravenous population PK model for meropenem in",
    "critically ill adult ICU patients in Saudi Arabia (Alsultan 2021;",
    "43 patients, 83 plasma samples, fitted in Monolix 2020R1). Clearance",
    "(6.4 L/h at CrCl 100 mL/min) scales as a power function of",
    "Cockcroft-Gault creatinine clearance (exponent 0.3) and central volume",
    "(30 L at 70 kg) scales linearly with body weight (exponent 1).",
    "Log-normal inter-individual variability on CL (48% CV) and V (15.6% CV);",
    "residual unexplained variability was not reported by the source and is",
    "encoded as zero."
  )
  reference <- paste(
    "Alsultan A, Dasuqi SA, Aljamaan F, Omran RA, Syed SA, AlJaloud T,",
    "AlAhmadi A, Alqahtani S, Hamad MA. Pharmacokinetics of meropenem in",
    "critically ill patients in Saudi Arabia. Saudi Pharm J.",
    "2021;29(11):1272-1277. doi:10.1016/j.jsps.2021.09.017.",
    "PMID: 34819789. PMCID: PMC8596159."
  )
  vignette <- "Alsultan_2021_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "meropenem",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name CrCl. Calculated from serum creatinine using the",
        "Cockcroft-Gault equation (Methods 'Sample and data collection').",
        "Raw Cockcroft-Gault in mL/min, not BSA-normalized, following the",
        "existing nlmixr2lib convention for storing raw Cockcroft-Gault",
        "under CRCL. Cohort mean 139 (SD 118) mL/min, median 95",
        "(IQR 48.5-216) mL/min; 18 of 43 patients (42%) had augmented renal",
        "clearance defined as CrCl > 130 mL/min (Table 1). Enters clearance",
        "as (CRCL / 100)^0.3 (Table 3 footnote)."
      ),
      source_name = "CrCl"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source name Weight. Cohort mean 71 (SD 21) kg, median 74",
        "(IQR 50.5-84) kg (Table 1). Scales central volume linearly to a",
        "70 kg reference adult as (WT / 70)^1 (Table 3 footnote)."
      ),
      source_name = "Weight"
    )
  )

  # Covariates screened in stepwise multiple linear regression against
  # individual PK parameters (Methods 'Secondary outcome: Pharmacokinetic
  # analysis') or noted in Results/Discussion, but not retained in the final
  # model. Documentation only; not referenced in model().
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in stepwise multiple linear regression against individual",
        "CL and V (Methods); not retained. Cohort mean 49 (SD 19) years,",
        "median 49 (IQR 33.5-64.5) years (Table 1). Enters indirectly via",
        "Cockcroft-Gault CrCl."
      ),
      source_name = "Age"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Screened in stepwise multiple linear regression (Methods); not",
        "retained. Cohort mean 24 (SD 6.5) g/L, median 25 (IQR 19.3-28)",
        "g/L (Table 1). Discussion notes a non-significant negative",
        "correlation between albumin and V (whereas Results attributes the",
        "non-significant negative correlation with V to bilirubin)."
      ),
      source_name = "Albumin"
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CRRT)",
      notes = paste(
        "Screened in stepwise multiple linear regression (Methods); not",
        "retained. Present in 5 of 43 patients (11%, Table 1); Discussion",
        "notes the small sample size did not allow proper assessment of",
        "the impact of CRRT on meropenem PK."
      ),
      source_name = "CRRT"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Results notes a non-significant negative correlation between V",
        "and bilirubin; not retained and no baseline summary is reported",
        "in Table 1 (Discussion instead states that albumin correlated",
        "negatively with V without reaching statistical significance)."
      ),
      source_name = "bilirubin"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 43L,
    n_studies = 1L,
    n_concentrations = 83L,
    age_range = "Adult (>18 years inclusion); mean 49 (SD 19) years",
    age_median = "49 years (IQR 33.5-64.5)",
    weight_range = "Mean 71 (SD 21) kg",
    weight_median = "74 kg (IQR 50.5-84)",
    sex_female_pct = 44.2,
    race_ethnicity = "Not reported; single-centre cohort recruited in Riyadh, Saudi Arabia",
    disease_state = paste(
      "Critically ill adults (>18 years) in medical (n = 17, 40%) and",
      "surgical (n = 26, 60%) ICUs receiving meropenem for clinically",
      "suspected or proven gram-negative bacterial infection; 12 (28%)",
      "had septic shock (Sepsis-3). Excluded beta-lactam allergy,",
      "pregnancy or breastfeeding, burn injuries, cystic fibrosis, and",
      "inappropriate sample timing."
    ),
    renal_function = paste(
      "Cockcroft-Gault CrCl mean 139 (SD 118) mL/min, median 95",
      "(IQR 48.5-216) mL/min; 18 patients (42%) had augmented renal",
      "clearance (CrCl > 130 mL/min); 5 patients (11%) were on CRRT."
    ),
    serum_albumin = "Mean 24 (SD 6.5) g/L, median 25 (IQR 19.3-28) g/L",
    dose_range = paste(
      "0.5 g, 1 g, or 2 g IV adjusted by Cockcroft-Gault eGFR; 41",
      "patients (95%) received 30-minute short-term infusions ('bolus",
      "dosing') and 2 patients (5%) received 3-hour extended infusions."
    ),
    regions = "Saudi Arabia (King Khalid University Hospital, Riyadh)",
    notes = paste(
      "Prospective observational study (July 2019-March 2020; baseline",
      "demographics in Table 1, where Male n = 24 is printed as 55%;",
      "19/43 = 44.2% female). Two blood samples targeted per patient:",
      "peak ~1 h after end of infusion and trough ~30 min before next",
      "dose (83 plasma samples from 43 patients; 5 patients lacked an",
      "observed trough and used model-predicted concentration 30 min",
      "pre-dose for PKPD target assessment). Plasma meropenem quantified",
      "by validated UPLC (linear 0.5-100 ug/mL, assay precision <15%).",
      "Primary PKPD target was free trough >= 4x MIC (MIC = 2 ug/mL,",
      "EUCAST breakpoint; target >= 8 ug/mL), achieved by 20/43 (46%):",
      "4/18 (22%) with ARC vs 16/25 (64%) without ARC."
    )
  )

  ini({
    # Structural parameters -- Table 3 body rows (with RSE%) and Results prose:
    # 'The mean V for a 70 kg individual was 30 L and the mean Cl for a patient
    # with a CrCl of 100 was 6.4 L/h (Table 3).' Note that Table 3 footnotes
    # print slightly different leading coefficients (6.29 and 30.29); the Table 3
    # body values take precedence and the footnote discrepancy is documented in
    # the vignette Assumptions and deviations.
    lcl <- log(6.4); label("Clearance at CrCl = 100 mL/min (L/h)")          # Alsultan 2021 Table 3 body (Cl = 6.4 L/hr, RSE 9.38%) and Results prose; footnote prints 6.29
    lvc <- log(30);  label("Central volume of distribution at 70 kg (L)")   # Alsultan 2021 Table 3 body (V = 30 L, RSE 11.4%) and Results prose; footnote prints 30.29

    # Covariate exponents -- Table 3 footnotes:
    #   Cl = 6.29 *(CrCl/100) ^0.3.
    #   V = 30.29 *(Weight/70).
    # Neither exponent carries an RSE or SE in Table 3 (unlike CL and V), so
    # both are encoded as fixed(). The non-canonical 0.3 exponent on CrCl may
    # have been estimated without reported uncertainty; see vignette Assumptions.
    cov_crcl_cl <- fixed(0.3); label("Power exponent on (CrCl / 100 mL/min) for CL (unitless)")  # Alsultan 2021 Table 3 footnote; no RSE reported
    cov_wt_vc   <- fixed(1);   label("Power exponent on (WT / 70 kg) for V (unitless)")          # Alsultan 2021 Table 3 footnote (implicit linear weight scaling); no RSE reported

    # Inter-individual variability -- Table 3 reports CV% (RSE%) for CL (48%,
    # RSE 14.6%) and V (15.6%, RSE 44%). Converted to log-normal variances via
    # omega^2 = log(1 + CV^2). No CL-V covariance/correlation is reported.
    etalcl ~ log(1 + 0.48^2)   # Alsultan 2021 Table 3: Cl CV% = 48% (RSE 14.6%), omega^2 = 0.2073
    etalvc ~ log(1 + 0.156^2)  # Alsultan 2021 Table 3: V CV% = 15.6% (RSE 44%), omega^2 = 0.0240

    # Residual unexplained variability -- neither the residual-error structural
    # form nor any parameter estimate is reported anywhere in Alsultan 2021.
    # Both proportional and additive terms are encoded as fixed(0) rather than
    # invented, so simulations are residual-error-free; see vignette Assumptions.
    propSd <- fixed(0); label("Proportional residual SD; 0 -- not reported in the source (fraction)")  # Alsultan 2021: residual error not reported
    addSd  <- fixed(0); label("Additive residual SD; 0 -- not reported in the source (ug/mL)")         # Alsultan 2021: residual error not reported
  })

  model({
    # 1. Individual PK parameters (Alsultan 2021 Table 3 and footnotes)
    cl <- exp(lcl + etalcl) * (CRCL / 100)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constants
    kel <- cl / vc

    # 3. One-compartment IV ODE system with linear elimination
    #    (Methods 'Secondary outcome: Pharmacokinetic analysis')
    d/dt(central) <- -kel * central

    # 4. Observation and error. Dose in mg, volume in L -> mg/L == ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
