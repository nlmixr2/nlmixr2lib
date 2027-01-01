Schmulenson_2023_fluorouracil <- function() {
  description <- "One-compartment population PK model of 5-fluorouracil (5-FU) given as a 24-h continuous IV infusion in adult oncology outpatients (Schmulenson 2023). Clearance carries a linear body-surface-area effect centred on 1.97 m^2 and an exponential effect of the CT-derived L3 back-muscle (erector spinae + quadratus lumborum) skeletal muscle index centred on 3.78 cm^2/m^2; the volume of distribution and its IIV are fixed from earlier analyses because only steady-state concentrations were available. Proportional residual error."
  reference <- "Schmulenson E, Zimmermann N, Mueller L, Kapsa S, Sihinevich I, Jaehde U. Influence of the skeletal muscle index on pharmacokinetics and toxicity of fluorouracil. Cancer Med. 2023;12(3):2580-2589. doi:10.1002/cam4.5118"
  vignette <- "Schmulenson_2023_fluorouracil"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on CL centred on the cohort median 1.97 m^2 (Table 1; Supplement S3 '(1 + THETA(4) * (BSA - 1.97))'). The BSA formula is not stated.",
      source_name = "BSA"
    ),
    CT_DORSAL_MUSCLE_INDEX = list(
      description = "Skeletal muscle index of the back muscle (erector spinae + quadratus lumborum) at the L3 vertebral level: muscle area / height^2",
      units = "cm^2/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Exponential effect on CL centred on the cohort median 3.78 cm^2/m^2 (Table 1; Supplement S3 'EXP(THETA(5)*(SMIB-3.78))'). Measured with sliceOmatic at L3 in a narrow 35-50 HU window (Methods, Image analysis; Supplement S1 Table S1-1), which gives lower absolute values than the conventional -29 to 150 HU window; a value measured with another window is not on this scale. Cohort range 0.94-8.41 cm^2/m^2.",
      source_name = "SMIB"
    )
  )

  compartmentData <- list(
    central = list(analyte = "5-fluorouracil", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    n_observations = 395L,
    age_range = "35-84 years (median 64)",
    bsa_range = "1.47-2.85 m^2 (median 1.97)",
    sex_female_pct = 100 * 36 / 111,
    race_ethnicity = "Not reported (single German outpatient clinic)",
    disease_state = "Adult cancer patients on infusional 5-FU-based chemotherapy with therapeutic drug monitoring: colorectal (56), gastroesophageal (33), pancreatic (12) and other (10) cancers. Regimens: AIO (26), FUFOX with or without monoclonal antibodies (22), paclitaxel/cisplatin/5-FU/folinate (30), other (32).",
    dose_range = "5-FU 1441-3641 mg/m^2 (median 2283) as a 24-h continuous IV infusion, typically weekly (AIO 2600 mg/m^2; FUFOX 2000 mg/m^2).",
    regions = "Germany (oncological outpatient clinic UnterEms, Leer; 2014-2020)",
    smi_back_range = "0.94-8.41 cm^2/m^2 (median 3.78), 35-50 HU window at L3",
    notes = "Retrospective routine-care data; 395 steady-state 5-FU plasma concentrations (My5-FU immunoassay, LLOQ 86 ng/mL) taken during 24-h infusions, CT scan within +/-205 days of sampling. 75 male / 36 female. Demographics from Table 1. NONMEM 7.5, FOCE-I."
  )

  ini({
    # Final estimates: Schmulenson 2023 Table 5 and Supplement S3 (NONMEM
    # code of the final model), which agree.
    lcl <- log(223); label("5-FU clearance at BSA 1.97 m^2 and back-muscle SMI 3.78 cm^2/m^2 (L/h)") # Table 5 'CL5FU [L/h]' 223 (RSE 2.4%); S3 $THETA(1) 223
    lvc <- fixed(log(46.1)); label("5-FU volume of distribution (L)") # Table 5 'V5FU [L]' 46.1 (fixed estimate); S3 '46.1 FIX'
    cov_bsa_cl <- 0.794; label("Linear BSA effect on CL: fractional change per m^2 from 1.97 m^2 (1/m^2)") # Table 5 'BSA effect on CL5FU' 0.794 (RSE 14.5%); S3 $THETA(4) 0.794
    cov_ct_dorsal_muscle_index_cl <- 0.0570; label("Exponential back-muscle SMI effect on CL per cm^2/m^2 from 3.78 cm^2/m^2 (m^2/cm^2)") # Table 5 'SMIBack effect on CL5FU' 0.0570 (RSE 29.8%); S3 $THETA(5) 0.057

    # IIV: S3 $OMEGA variances; Table 5 %CV = sqrt(omega^2) * 100
    etalcl ~ 0.0437 # S3 $OMEGA 'IIV CL' 0.0437; Table 5 IIV 'CL5FU' 20.9 %CV
    etalvc ~ fixed(0.261) # S3 $OMEGA 'IIV V' 0.261; Table 5 IIV 'V5FU' 51.1 %CV, taken from earlier rich-data analyses (Results)

    # S3: W = SQRT((THETA(3) * IPRED)**2), $SIGMA 1 FIX -> proportional SD = THETA(3)
    propSd <- 0.214; label("Proportional residual SD (fraction)") # Table 5 'Proportional error [%]' 21.4 (RSE 3.3%); S3 $THETA(3) 0.214
  })
  model({
    # Equation 5 / Supplement S3: linear BSA and exponential SMI effects,
    # both centred on the cohort medians
    cl <- exp(lcl + etalcl) * (1 + cov_bsa_cl * (BSA - 1.97)) *
      exp(cov_ct_dorsal_muscle_index_cl * (CT_DORSAL_MUSCLE_INDEX - 3.78))
    vc <- exp(lvc + etalvc)

    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
