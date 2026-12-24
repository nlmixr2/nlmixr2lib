RodriguezFernandez_2024_secukinumab <- function() {
  description <- paste(
    "Exposure-response model for the absolute Psoriasis Area and Severity",
    "Index (PASI) under subcutaneous secukinumab in adults with moderate-to-",
    "severe chronic plaque psoriasis treated in routine clinical practice",
    "(Rodriguez-Fernandez 2024; 22 patients, Monolix). PD-only: the",
    "time-varying serum secukinumab concentration is an input column",
    "(CP_SECUKINUMAB_MGL, mg/L); in the source fit it was the individual",
    "prediction of the Bruin 2017 two-compartment popPK model. Type I",
    "indirect response: secukinumab inhibits the zero-order formation rate",
    "of psoriatic lesions through an Imax model (Imax 1.19, IC50 9.35 mg/L",
    "fixed), and the signal passes through a chain of four pre-PASI transit",
    "compartments into the PASI compartment, all at the first-order remission",
    "rate kout. The baseline is the observed pre-treatment PASI (PASI_BL)",
    "plus a random component whose variance equals the residual variance",
    "(Dansirikul B2 method). The tolerance sub-model the authors fitted to 4",
    "of 22 patients is not encoded because its slope SLP is not reported."
  )
  reference <- paste(
    "Rodriguez-Fernandez K, Zarzoso-Foj J, Saez-Bello M, Mateu-Puchades A,",
    "Martorell-Calatayud A, Merino-Sanjuan M, Gras-Colomer E,",
    "Climente-Marti M, Mangas-Sanjuan V. Personalized Secukinumab Treatment",
    "in Patients with Plaque Psoriasis Using Model-Informed Precision Dosing.",
    "Pharmaceutics. 2024;16(12):1576. doi:10.3390/pharmaceutics16121576."
  )
  vignette <- "RodriguezFernandez_2024_secukinumab"
  # B2-method baseline random component; it has no typical-value parameter
  # because the baseline is the observed PASI_BL.
  paper_specific_etas <- c("etarbase")

  units <- list(
    time = "day",
    dosing = "(none; secukinumab exposure enters as the CP_SECUKINUMAB_MGL concentration column, not as dosing events)",
    concentration = "(PASI score on the 0-72 clinical scale; the drug input CP_SECUKINUMAB_MGL is in mg/L)"
  )

  covariateData <- list(
    CP_SECUKINUMAB_MGL = list(
      description = "Serum secukinumab concentration",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying input supplied on every record (0 before the first",
        "dose). In the source analysis it was the individual prediction of",
        "the Bruin 2017 two-compartment popPK model (Rodriguez-Fernandez",
        "2024 Section 3.2 and Supplement ODEs, 'Cc'). Observed serum",
        "concentrations in the cohort were 48.2 +/- 18.5 mg/L (range",
        "7.4-89, Table 1). The validation vignette generates the column from",
        "modellib('Dumortier_2025_secukinumab')."
      ),
      source_name = "Cc (concentration of SCK in the central compartment)"
    ),
    PASI_BL = list(
      description = "Observed baseline PASI score at the start of secukinumab therapy",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "PASI on the 0-72 clinical scale; time-fixed per subject. Sets the individual baseline rbase =",
        "PASI_BL + etarbase (Section 2.4, Eq. 1, B2 method). Table 1:",
        "11.6 +/- 5.8, range 2-27.5, n = 22, taken from the medical",
        "records at the start of therapy."
      ),
      source_name = "PASIi,0"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Retained in the source only in the PK layer (allometric exponents",
        "0.8 on CL and 1 on V2, Section 3.2), which is not part of this",
        "PD-only file. No covariate acts on the PD parameters."
      )
    )
  )

  compartmentData <- list(
    precursor1 = list(
      analyte = "pre-PASI stage 1 (latent psoriatic-lesion progression stage)",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    ),
    precursor2 = list(analyte = "pre-PASI stage 2", units = "(score)", specimen = "not applicable", verified = TRUE),
    precursor3 = list(analyte = "pre-PASI stage 3", units = "(score)", specimen = "not applicable", verified = TRUE),
    precursor4 = list(analyte = "pre-PASI stage 4", units = "(score)", specimen = "not applicable", verified = TRUE),
    pasi = list(
      analyte = "Psoriasis Area and Severity Index",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "28-76 years (mean 50.07, SD 13.4)",
    weight_range = "46-97 kg (mean 74.5, SD 15)",
    sex_female_pct = 36,
    race_ethnicity = "Spanish patients (race not reported)",
    disease_state = "Moderate-to-severe long-lasting chronic plaque psoriasis (psoriasis vulgaris); 86% biologic-naive; baseline PASI 11.6 +/- 5.8 (2-27.5); treatment duration at enrolment 2 +/- 1.7 years",
    dose_range = "Secukinumab 150 or 300 mg SC every 4, 5 or 6 weeks in maintenance (18 on the labelled 300 mg q4w; 2 on 150 mg q4w, 1 on 300 mg q5w, 1 on 300 mg q6w)",
    regions = "Spain (Dr. Peset University Hospital, Valencia); prospective observational study, July 2020 - December 2022",
    notes = "Table 1. 85 serum secukinumab concentrations (ELISA, calibration range 0.2-225 ug/mL) and 106 PASI scores plus one baseline PASI per patient."
  )

  ini({
    # Rodriguez-Fernandez 2024 Table 2 (final population PK/PD model,
    # Monolix 2024R1) and Supplementary 'Ordinary differential equations
    # for the PK/PD model of SCK and absolute PASI for patients without
    # tolerance mechanism'.
    lkout <- log(0.11)
    label("First-order remission rate constant of psoriatic lesions, shared by the four pre-PASI transits and PASI (1/day)") # Table 2 'kout (day-1)' = 0.11 (RSE 26.1%)
    limax <- log(1.19)
    label("Maximum inhibition of the lesion formation rate kin by secukinumab; above 1, so formation reverses at high concentration (unitless)") # Table 2 'Imax' = 1.19 (RSE 1.88%)
    lic50 <- fixed(log(9.35))
    label("Secukinumab concentration giving half the maximum inhibition (mg/L)") # Table 2 'IC50 (mg/L)' = 9.35 FIX (Section 3.3: fixed to the Liu 2023 value [23] because it could not be estimated)

    # IIV: Table 2 'Inter-individual variability' rows are reported in %
    # and read as Monolix coefficients of variation of log-normal
    # parameters, omega^2 = log(1 + CV^2).
    etalkout ~ 0.6062 # Table 2 IIV 'kout (%)' = 91.3 (RSE 20%): log(1 + 0.913^2)
    etalimax ~ 0.005805 # Table 2 IIV 'Imax (%)' = 7.63 (RSE 18%): log(1 + 0.0763^2)
    # B2 baseline random component (Section 2.4 Eq. 1): its variance is
    # constrained to equal the residual variance, so it is addSd^2.
    etarbase ~ fixed(0.5776) # Section 2.4 'its variance is constrained to have the same value as the residual unexplained variability (RUV)' = 0.76^2

    addSd <- 0.76
    label("Additive residual error on the PASI score (unitless)") # Table 2 'Residual unexplained variability, Error (%)' = 0.76 (RSE 9.2%); read as additive PASI units
  })

  model({
    kout <- exp(lkout + etalkout)
    imax <- exp(limax + etalimax)
    ic50 <- exp(lic50)

    # Individual baseline (B2 method). The paper writes it multiplicatively,
    # PASIi = PASIi,0 * exp(eta_RV), with the eta variance tied to an
    # additive-scale residual error; the additive form keeps the two on the
    # same scale.
    rbase <- PASI_BL + etarbase
    kin <- kout * rbase

    inh <- imax * CP_SECUKINUMAB_MGL / (ic50 + CP_SECUKINUMAB_MGL)

    precursor1(0) <- rbase
    precursor2(0) <- rbase
    precursor3(0) <- rbase
    precursor4(0) <- rbase
    pasi(0) <- rbase

    d/dt(precursor1) <- kin * (1 - inh) - kout * precursor1
    d/dt(precursor2) <- kout * precursor1 - kout * precursor2
    d/dt(precursor3) <- kout * precursor2 - kout * precursor3
    d/dt(precursor4) <- kout * precursor3 - kout * precursor4
    d/dt(pasi) <- kout * precursor4 - kout * pasi

    pasi ~ add(addSd)
  })
}
