Djabarouti_2026_pazopanib_jr588_mouse <- function() {
  description <- "Preclinical (mouse, JR588 undifferentiated pleomorphic sarcoma patient-derived xenograft). Population Gompertz tumour growth model (Djabarouti 2026), V(t) = V0 * exp((alpha / beta) * (1 - exp(-beta * t))), fitted jointly to vehicle-treated and pazopanib-treated (80 mg/kg orally twice daily) female Rag-gamma2C-null mice. No covariate (treatment arm, AUCtau, tumour concentration or tumour-to-blood ratio) improved the fit, so treated and control animals share one parameter set. The observed tumour volume at treatment initiation (TUM_VOL) is the initial condition; time is days since treatment initiation."
  reference <- paste(
    "Djabarouti S, Laroche A, Perret R, Andrieu M, Verbeke S, Guyon J, Mora P,",
    "Giese A, Titier K, Ducint D, Bouchet S, Molimard M, Collin A, Italiano A.",
    "Quantification of pazopanib in sarcoma models: comparative",
    "exposure-response analysis and tumor growth modeling in two soft-tissue",
    "sarcoma subtypes. Cancer Chemother Pharmacol. 2026;96(1):140.",
    "doi:10.1007/s00280-026-04996-5."
  )
  vignette <- "Djabarouti_2026_pazopanib_mouse"
  units <- list(
    time = "day",
    dosing = "n/a (no dosing events; the model has no drug-exposure input)",
    concentration = "mm^3 (caliper tumour volume, (a^2 * b) / 2; not a drug concentration)"
  )

  covariateData <- list(
    TUM_VOL = list(
      description = "Observed tumour volume at treatment initiation; initial condition of the tumor_size state.",
      units = "mm^3",
      type = "continuous",
      reference_category = NULL,
      notes = "Djabarouti 2026 Methods 'Tumor growth modeling': the volume at treatment initiation was 'included as a regressor in all tested models', V0_hat_j = V0_j + e0 with e0 a zero-mean normal deviation whose estimated SD is not reported (Table S5 gives no value), so the packaged model uses the observed V0 directly. Mice were randomised at approximately 100 mm^3 (Methods 'In vivo experiments').",
      source_name = "V0"
    )
  )

  compartmentData <- list(
    tumor_size = list(
      analyte = "JR588 xenograft tumour volume",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "mouse (female Rag-gamma2C-null, subcutaneous JR588 UPS patient-derived xenograft)",
    n_subjects = 17L,
    n_studies = 1L,
    age_range = "4-5 weeks at the start of the in vivo experiments",
    weight_range = "not reported",
    sex_female_pct = 100,
    race_ethnicity = NA,
    disease_state = "Undifferentiated pleomorphic sarcoma (UPS), patient-derived xenograft JR588 implanted subcutaneously in the right flank; randomised at a tumour volume of approximately 100 mm^3",
    dose_range = "Vehicle (0.9% NaCl orally) or pazopanib 80 mg/kg orally twice daily",
    regions = "France (Bordeaux; study approved by the Institut Bergonie review board)",
    notes = "Djabarouti 2026 Table 2 lists 8 control and 9 pazopanib-treated JR588 mice in the modelling analysis; Figure S2 reports 8 control and 10 pazopanib mice with mouse 9693 removed from the analysis. Tumours were measured every 2-3 days by caliper until the 2000 mm^3 endpoint. Blood pazopanib AUCtau at 80 mg/kg BID steady state: 425.87 +/- 117.8 mg/L*h (Table 1)."
  )

  ini({
    # Gompertz fixed effects (Djabarouti 2026 Table S5, JR588 block; Monolix
    # SAEM, MonolixSuite 2020R1). The JR588 final model has no covariates.
    lkgrow_gompertz <- log(0.092)
    label("Gompertz initial tumour growth rate alpha (1/day)") # Table S5 JR588 'alpha (day-1)' fixed effect = 0.092 (RSE 8.33%)
    lkdecay_growth <- log(0.000026)
    label("Gompertz decay rate of the growth rate beta (1/day)") # Table S5 JR588 'beta (day -1)' fixed effect = 0.000026 (RSE 42.9%)

    # IIV: Table S5 omega = SD of the log-normal random effect; variance = omega^2.
    etalkgrow_gompertz ~ 0.1089 # Table S5 JR588 omega alpha = 0.33 (SD)
    etalkdecay_growth ~ 14.44 # Table S5 JR588 omega beta = 3.8 (SD)

    # Residual error: Vj = V_hat_j * (1 + e), proportional (Methods).
    propSd <- 0.32
    label("Proportional residual error on tumour volume (fraction)") # Table S5 JR588 error-model parameter b = 0.32 (RSE 4.95%)
  })

  model({
    kgrow_gompertz <- exp(lkgrow_gompertz + etalkgrow_gompertz)
    kdecay_growth <- exp(lkdecay_growth + etalkdecay_growth)

    # Gompertz growth; the ODE form of V(t) = V0 * exp((alpha / beta) *
    # (1 - exp(-beta * t))) with t = time since treatment initiation.
    tumor_size(0) <- TUM_VOL
    d/dt(tumor_size) <- kgrow_gompertz * exp(-kdecay_growth * t) * tumor_size

    tumor_size ~ prop(propSd)
  })
}
