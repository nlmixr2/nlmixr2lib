Thomson_1999_doxorubicin_hpma_free <- function() {
  description <- "Two-compartment population PK model for free (unconjugated) doxorubicin after intravenous PK1 (HPMA copolymer-doxorubicin, FCE28068) in adults with refractory solid tumours (Thomson 1999). All parameters are apparent values relative to the total PK1 doxorubicin-equivalent dose (only a small, variable free fraction is present in the formulation); zero-order input; dose effects on both volumes centred on the 345 mg median dose and a height effect on the peripheral volume centred on 1.7 m; exponential residual error."
  reference <- "Thomson AH, Vasey PA, Murray LS, Cassidy J, Fraier D, Frigerio E, Twelves C. Population pharmacokinetics in phase I drug development: a phase I study of PK1 in patients with solid tumours. Br J Cancer. 1999;81(1):99-107. doi:10.1038/sj.bjc.6690657"
  vignette <- "Thomson_1999_doxorubicin_hpma"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE = list(
      description = "Administered PK1 dose per course, in mg doxorubicin-equivalent (per-subject assigned dose level; use case (a) of the register entry)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-deviation effects about the 345 mg median dose: apparent V1 multiplied by (1 + 0.0013 * (DOSE - 345)) and apparent V2 by (1 - 0.0013 * (DOSE - 345)) (Table 3 'Full model'; Results: 'a 0.13% change in both V1 and V2 with a 1 mg change in dose from 345 mg'). The abstract prints the equations without the centring term; the Table 3 footnote and the Results text both give the centred form, which is the one encoded. Doses ranged from 33 to 670 mg. Supply the same value as the dose amount of the course.",
      source_name = "dose (mg)"
    ),
    HT = list(
      description = "Body height at baseline",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-deviation effect on apparent V2: (1 + 2.95 * (HT/100 - 1.7)), the paper's height in metres centred on its 1.7 m median (Table 3 'Influence of height on V2' = 2.95; Results: 'a 29.5% change in V2 with a 0.1 m change in height from 1.7 m'). The canonical column is in cm, so the model divides by 100. The factor reaches zero at 1.36 m, below the adult range studied.",
      source_name = "height (m)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Weight on V1 (Table 2 model 3) and V2 (model 7) reached only P < 0.05 and did not improve the dose-based models (Results).",
      source_name = "weight"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "BSA on V1 (Table 2 model 4) and V2 (model 8) did not improve the dose-based models (Results).",
      source_name = "body surface area"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Albumin on apparent CL (Table 2 model 10) gave no change in OFV.",
      source_name = "albumin"
    )
  )

  compartmentData <- list(
    central = list(analyte = "doxorubicin (free, unconjugated)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "doxorubicin (free, unconjugated)", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    n_observations = 379L,
    age_range = "34-78 years",
    age_median = "58 years",
    weight_range = "41-103 kg",
    weight_median = "67 kg",
    height_median = "1.7 m",
    bsa_range = "1.4-2.2 m^2 (median 1.7 m^2)",
    sex_female_pct = 100 * 15 / 33,
    disease_state = "Adults with histologically confirmed solid tumours refractory or resistant to conventional treatment; ECOG performance status 0 (n = 7), 1 (n = 22) or 2 (n = 4); essentially normal renal and hepatic function (estimated creatinine clearance 31-165 mL/min, only three below 50 mL/min; no raised bilirubin; albumin 31-47 g/L).",
    dose_range = "PK1 20, 40, 80, 120, 180, 240, 280 or 320 mg/m^2 doxorubicin-equivalent (33-670 mg; median 345 mg) intravenously every 3 weeks: 5-min slow bolus at 20-80 mg/m^2, 0.5-0.75 h infusion at 120-180 mg/m^2, 1-1.5 h infusion at 240-320 mg/m^2.",
    regions = "United Kingdom (Glasgow phase I unit)",
    notes = "Phase I dose-escalation study (Vasey 1999). 379 free-doxorubicin concentrations (6-15 per patient), one end-of-infusion outlier (515.85 ng/mL) removed. Free doxorubicin measured by HPLC with fluorescence detection, LLOQ 0.38 ng/mL. NONMEM IV, first-order method; covariance between etas could not be estimated. Demographics from the Results 'Patients' paragraph; the paper has no demographics table."
  )

  ini({
    # Final model = Table 3 'Full model' (Table 2 model 13: dose on V1, dose and height on V2).
    lcl <- log(180); label("Apparent clearance of free doxorubicin relative to the PK1 dose (L/h)") # Table 3 'Full model': CL = 180 L/h (RSE 10%)
    lvc <- log(1450); label("Apparent central volume V1 at the 345 mg median dose (L)") # Table 3 'Full model': V1 = 1450 L (RSE 13%)
    lvp <- log(21300); label("Apparent peripheral volume V2 at 345 mg and 1.7 m height (L)") # Table 3 'Full model': V2 = 21 300 L (RSE 8.7%)
    lq <- log(6950); label("Apparent intercompartmental clearance Q (L/h)") # Table 3 'Full model': Q = 6950 L/h (RSE 12%)

    cov_dose_vc <- 0.0013; label("Fractional change in apparent V1 per mg of dose about 345 mg (1/mg)") # Table 3 'Influence of dose on V1' = 0.0013 (RSE 29%)
    cov_dose_vp <- -0.0013; label("Fractional change in apparent V2 per mg of dose about 345 mg (1/mg)") # Table 3 'Influence of dose on V2' = -0.0013 (RSE 40%)
    cov_ht_vp <- 2.95; label("Fractional change in apparent V2 per m of height about 1.7 m (1/m)") # Table 3 'Influence of height on V2' = 2.95 (RSE 17%)

    # IIV is exponential; Table 3 prints it as CV%, converted as omega^2 = CV^2
    # (this author group's convention, printed alongside omega^2 in Thomson 1989).
    # No covariance could be estimated (Results).
    etalcl ~ 0.1089 # Table 3 'Full model': interpatient variability on CL 33% CV
    etalvc ~ 0.3364 # Table 3 'Full model': interpatient variability on V1 58% CV
    etalvp ~ 0.3249 # Table 3 'Full model': interpatient variability on V2 57% CV
    etalq ~ 1.6384 # Table 3 'Full model': interpatient variability on Q 128% CV

    # Exponential residual error c = pred * exp(eps) (Table 3 footnote), which
    # NONMEM's first-order method fits as proportional; printed as 40% CV.
    propSd <- 0.40; label("Proportional (exponential under FO) residual error (fraction)") # Table 3 'Full model': residual error 40%
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (1 + cov_dose_vc * (DOSE - 345))
    vp <- exp(lvp + etalvp) * (1 + cov_dose_vp * (DOSE - 345)) * (1 + cov_ht_vp * (HT / 100 - 1.7))
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # The whole PK1 dose (mg doxorubicin-equivalent) is the input; the free
    # fraction in the formulation is absorbed into the apparent parameters.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/L times 1000 gives ng/mL, the paper's free-doxorubicin units (Figure 2B).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
