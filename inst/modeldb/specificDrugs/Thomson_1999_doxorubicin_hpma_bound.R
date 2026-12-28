Thomson_1999_doxorubicin_hpma_bound <- function() {
  description <- "Two-compartment population PK model for polymer-bound doxorubicin after intravenous PK1 (HPMA copolymer-doxorubicin, FCE28068) in adults with refractory solid tumours (Thomson 1999). Zero-order intravenous input; central volume rises linearly with the administered dose centred on the 345 mg median dose; combined exponential plus additive residual error."
  reference <- "Thomson AH, Vasey PA, Murray LS, Cassidy J, Fraier D, Frigerio E, Twelves C. Population pharmacokinetics in phase I drug development: a phase I study of PK1 in patients with solid tumours. Br J Cancer. 1999;81(1):99-107. doi:10.1038/sj.bjc.6690657"
  vignette <- "Thomson_1999_doxorubicin_hpma"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    DOSE = list(
      description = "Administered PK1 dose per course, in mg doxorubicin-equivalent (per-subject assigned dose level; use case (a) of the register entry)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear-deviation effect on V1: V1 = 4.48 * (1 + 0.000737 * (DOSE - 345)) L, where 345 mg is the cohort median dose (Results: 'V1 changed by 0.07% for every 1 mg above and below 345 mg (the median dose)'; Table 1 footnote: factor = dose - median dose). Doses ranged from 33 to 670 mg (20-320 mg/m^2 times body surface area). The abstract prints the equation without the centring term; the Table 1 footnote and the Results text (V1 of 3.4 L at 33 mg and 5.6 L at 670 mg) both require the centred form, which is the one encoded. Supply the same value as the dose amount of the course.",
      source_name = "dose (mg)"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Weight on V1 (0.0083 per kg about the 67 kg median, OFV 1774.8) was significant as a single covariate (Table 1 'Model including weight') but the authors retained dose (OFV 1770.9); adding weight to the dose model did not reach P < 0.005.",
      source_name = "weight"
    ),
    CRCL = list(
      description = "Cockcroft-Gault estimated creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Flagged by multiple linear regression on CL but not significant in NONMEM (Results).",
      source_name = "estimated creatinine clearance"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested on CL, V1 and V2 and not significant (Results).",
      source_name = "sex"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "PK1 (HPMA copolymer-bound doxorubicin)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "PK1 (HPMA copolymer-bound doxorubicin)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 33L,
    n_studies = 1L,
    n_observations = 388L,
    age_range = "34-78 years",
    age_median = "58 years",
    weight_range = "41-103 kg",
    weight_median = "67 kg",
    bsa_range = "1.4-2.2 m^2 (median 1.7 m^2)",
    sex_female_pct = 100 * 15 / 33,
    disease_state = "Adults with histologically confirmed solid tumours refractory or resistant to conventional treatment; ECOG performance status 0 (n = 7), 1 (n = 22) or 2 (n = 4); essentially normal renal and hepatic function (estimated creatinine clearance 31-165 mL/min, only three below 50 mL/min; no raised bilirubin; albumin 31-47 g/L).",
    dose_range = "PK1 20, 40, 80, 120, 180, 240, 280 or 320 mg/m^2 doxorubicin-equivalent (33-670 mg; median 345 mg) intravenously every 3 weeks: 5-min slow bolus at 20-80 mg/m^2, 0.5-0.75 h infusion at 120-180 mg/m^2, 1-1.5 h infusion at 240-320 mg/m^2.",
    regions = "United Kingdom (Glasgow phase I unit)",
    notes = "Phase I dose-escalation study (Vasey 1999). 388 bound-doxorubicin concentrations (8-15 per patient, last sample 8-385 h after the dose), one outlier removed (weighted residual 15). Bound doxorubicin measured by HPLC with fluorescence detection, LLOQ 5.1 ng/mL. NONMEM IV, first-order method. Demographics from the Results 'Patients' paragraph; the paper has no demographics table."
  )

  ini({
    # Final model = Table 1 'Model including dose' column (abstract states this is the final model).
    lcl <- log(0.194); label("Clearance of bound doxorubicin CL (L/h)") # Table 1 'Model including dose': CL = 0.194 L/h (RSE 8.2%)
    lvc <- log(4.48); label("Central volume V1 at the 345 mg median dose (L)") # Table 1 'Model including dose': V1 = 4.48 L (RSE 4.9%)
    lvp <- log(7.94); label("Peripheral volume V2 (L)") # Table 1 'Model including dose': V2 = 7.94 L (RSE 9.0%)
    lq <- log(0.685); label("Intercompartmental clearance Q (L/h)") # Table 1 'Model including dose': Q = 0.685 L/h (RSE 11%)

    cov_dose_vc <- 0.000737; label("Fractional change in V1 per mg of dose about 345 mg (1/mg)") # Table 1 'Influence of weight or dose on V1' = 0.000737 (RSE 27%); centring 345 mg from Results text

    # IIV is exponential (P_i = P_pop * exp(eta_i)); Table 1 prints it as CV%.
    # Converted as omega^2 = CV^2, the convention this author group printed
    # alongside omega^2 in Thomson 1989 (sqrt(0.266) = 51.6% printed as 52%).
    # Table 1 also reports that covariance between parameters improved the fit,
    # but the covariances are not printed, so the etas are independent here.
    etalcl ~ 0.1225 # Table 1 'Model including dose': interpatient variability in CL 35% CV
    etalvc ~ 0.0729 # Table 1 'Model including dose': interpatient variability in V1 27% CV
    etalvp ~ 0.1849 # Table 1 'Model including dose': interpatient variability in V2 43% CV
    etalq ~ 0.3136 # Table 1 'Model including dose': interpatient variability in Q 56% CV

    # Residual error c = pred * exp(eps1) + eps2 (Table 1 footnote). The printed
    # values are NONMEM SIGMA variances (the table converts IIV to CV% but leaves
    # the residual terms raw); sqrt(0.0162) = 12.7%, consistent with the 6.3-10.7%
    # assay CV, whereas reading 0.0162 as an SD would give 1.6%, below the assay CV.
    propSd <- sqrt(0.0162); label("Proportional (exponential under FO) residual error (fraction)") # Table 1 'Model including dose': residual error 1 = 0.0162 (variance)
    addSd <- sqrt(1.19); label("Additive residual error (ug/mL)") # Table 1 'Model including dose': residual error 2 = 1.19 (variance)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc) * (1 + cov_dose_vc * (DOSE - 345))
    vp <- exp(lvp + etalvp)
    q <- exp(lq + etalq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Zero-order (constant-rate infusion) input into central; supply rate or dur
    # on the dose records.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volume in L give mg/L = ug/mL, the paper's bound units (Figure 1).
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
