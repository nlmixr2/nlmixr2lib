Gardner_2024_olaratumab <- function() {
  description <- "Two-compartment population PK model with linear clearance for olaratumab in adults with advanced cancer, updated by adding the phase 1b/2 trial in metastatic pancreatic ductal adenocarcinoma (NCT03086369, olaratumab + nabpaclitaxel + gemcitabine) to the previous olaratumab population PK dataset (Gardner 2024). Body weight (power) on CL and V1 and baseline tumour size (linear deviation) on CL."
  reference <- paste(
    "Gardner FP, Wainberg ZA, Fountzilas C, Bahary N, Womack MS, Macarulla T,",
    "Garrido-Laguna I, Peterson PM, Borazanci E, Johnson M, Ceccarelli M,",
    "Pelzer U.",
    "Results of a Randomized, Double-Blind, Placebo-Controlled, Phase 1b/2",
    "Trial of Nabpaclitaxel + Gemcitabine +/- Olaratumab in Treatment-Naive",
    "Participants with Metastatic Pancreatic Cancer. Cancers (Basel).",
    "2024;16(7):1323. doi:10.3390/cancers16071323.",
    "Population PK estimates from Supplementary Table S3 ('Current Analysis').",
    sep = " "
  )
  vignette <- "Gardner_2024_olaratumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "olaratumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "olaratumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at study entry",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL and V1 with reference 76.0 kg (Gardner 2024 Supplementary Table S3 footnotes a and b and Note: 'Median data from previous POP PK models used. Weight = 76.0 kg'). Source column WTE (weight at entry), time-fixed.",
      source_name = "WTE"
    ),
    TUMSZ = list(
      description = "Baseline tumor size (sum of diameters of target lesions)",
      units = "mm",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear deviation from 89 mm on CL: 1 + TUMRCL * (TUMR - 89) (Gardner 2024 Supplementary Table S3 footnote a and Note: 'Tumor size = 89 mm'). Source column TUMR, time-fixed.",
      source_name = "TUMR"
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA,
    n_studies = NA,
    disease_state = "Advanced or metastatic cancer. Pooled dataset: the previous olaratumab population PK analysis dataset plus the phase 1b (n = 22 treated) and phase 2 (olaratumab arm n = 81) parts of trial NCT03086369 in treatment-naive metastatic pancreatic ductal adenocarcinoma.",
    age_range = "Phase 2 mean 65.5 (SD 9.3) years; phase 1b mean 67.7 (SD 8.6) years",
    sex_female_pct = 40.3,
    race_ethnicity = c(White = 89.3),
    dose_range = "Olaratumab IV on days 1, 8 and 15 of 28-day cycles: 15 mg/kg (phase 1b cohort 1), 20 mg/kg (phase 1b cohort 2 and expansion), and in phase 2 a 20 mg/kg loading dose in cycle 1 followed by 15 mg/kg from cycle 2; combined with nabpaclitaxel 125 mg/m2 and gemcitabine 1000 mg/m2.",
    regions = "Phase 2 91.8% USA; phase 1b 59.1% USA (remainder Europe).",
    notes = "The paper does not report the number of subjects or observations in the pooled population PK dataset, nor its demographics; age, sex and race above are the pancreatic-cancer trial's own (Table 1 phase 2 total N = 159 including placebo; Supplementary Table S1 phase 1b). Covariate reference values (76.0 kg, 89 mm) are the medians of the previous population PK dataset (Supplementary Table S3 Note)."
  )

  ini({
    # Structural parameters, Gardner 2024 Supplementary Table S3, 'Current Analysis' column.
    lcl <- log(0.0191); label("Clearance at WT 76 kg and TUMSZ 89 mm (L/h)") # Table S3 CL 0.0191 L/h (2.3 %SEE)
    lvc <- log(3.47); label("Central volume of distribution at WT 76 kg (L)") # Table S3 V1 3.47 L (1.1 %SEE)
    lvp <- log(1.91); label("Peripheral volume of distribution (L)") # Table S3 V2 1.91 L (7.8 %SEE)
    lq <- log(0.0412); label("Intercompartmental clearance (L/h)") # Table S3 Q 0.0412 L/h (20.7 %SEE)

    # Covariate effects, Table S3 'Covariate Effects' with footnotes a and b.
    cov_wt_cl <- 0.465; label("Power exponent of WT on CL (unitless)") # Table S3 WTECL 0.465 (18.4 %SEE)
    cov_wt_vc <- 0.624; label("Power exponent of WT on V1 (unitless)") # Table S3 WTEV1 0.624 (6.7 %SEE)
    cov_tumsz_cl <- 0.00106; label("Linear coefficient of (TUMSZ - 89) on CL (1/mm)") # Table S3 TUMRCL 0.00106 (26.9 %SEE)

    # IIV reported as %CV; log-normal variance omega^2 = log(CV^2 + 1).
    # No IIV on V2 or Q ('-' in Table S3); no covariance reported, so diagonal.
    etalcl ~ 0.12507 # Table S3 CL inter-patient variability 36.5 %CV: log(0.365^2 + 1)
    etalvc ~ 0.07600 # Table S3 V1 inter-patient variability 28.1 %CV: log(0.281^2 + 1)

    # Residual error, Table S3 'Residual Error'.
    addSd <- 11.7; label("Additive residual error (ug/mL)") # Table S3 Additive 11.7 ug/mL (26.8 %SEE)
    propSd <- 0.277; label("Proportional residual error (fraction)") # Table S3 Proportional 27.7 (%) (3.9 %SEE)
  })
  model({
    # Table S3 footnotes:
    #   a CLind = CL * ((WTE/76.0)^WTECL) * (1 + TUMRCL * (TUMR - 89))
    #   b V1ind = V1 * ((WTE/76.0)^WTEV1)
    cl <- exp(lcl + etalcl) * (WT / 76.0)^cov_wt_cl * (1 + cov_tumsz_cl * (TUMSZ - 89))
    vc <- exp(lvc + etalvc) * (WT / 76.0)^cov_wt_vc
    vp <- exp(lvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L: mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
