Donadello_2014_vancomycin <- function() {
  description <- "Two-compartment IV population PK model for vancomycin given as a 35 mg/kg loading dose followed by a continuous infusion in critically ill adults treated with or without ECMO (Donadello 2014). Zero-order input into the central compartment. Clearance is 3.7 L/h without continuous renal replacement therapy (CRRT) and 0.6-fold (2.22 L/h) with CRRT; central volume 31.8 L, peripheral volume 57.1 L, intercompartmental clearance 3.6 L/h. ECMO was screened and not retained. Exponential IIV on CL, Vc and Vp; exponential residual error."
  reference <- "Donadello K, Roberts JA, Cristallini S, Beumier M, Shekar K, Jacobs F, Belhaj A, Vincent JL, de Backer D, Taccone FS. Vancomycin population pharmacokinetics during extracorporeal membrane oxygenation therapy: a matched cohort study. Crit Care. 2014;18(6):632. doi:10.1186/s13054-014-0632-8"
  vignette <- "Donadello_2014_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Total serum vancomycin by particle-enhanced turbidimetric inhibition
  # immunoassay (Donadello 2014 Methods, 'Vancomycin treatment and
  # measurements'); the peripheral compartment is the model's tissue
  # distribution space.
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_STATUS = list(
      description = "Subject-level binary indicator for continuous renal replacement therapy during the PK sampling period",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Source covariate 'presence of CRRT' (Results, 'Population pharmacokinetic model building'). CRRT was CVVHDF or CVVHF on a Prisma-Flex machine (Methods, 'Continuous renal replacement therapy'); 7/11 ECMO patients and 7/11 controls were on CRRT (Table 2, 'CRRT intensity ... (n = 7)'). The paper writes TVCL = CL * CL_CRRT * CL_NOCRRT, where CL_CRRT is 1 without CRRT and CL_NOCRRT is 1 with CRRT, so the estimated CL_CRRT = 0.6 multiplies CL in CRRT patients and the estimated CL_NOCRRT = 1.0 multiplies it in the others (Table 4 footnote: both are 'CL relative to population parameter estimate for CL'). Encoded as cov_rrt_crrt_status_cl^RRT_CRRT_STATUS * cov_nocrrt_cl^(1 - RRT_CRRT_STATUS). Direction: CRRT LOWERS total vancomycin CL (Discussion: 'total drug CL during CRRT was lower than in patients without CRRT'); in this cohort CRRT was started for acute kidney injury, so the CRRT group's native renal clearance is low.",
      source_name = "CRRT"
    )
  )

  covariatesDataExcluded <- list(
    ECMO_STATUS = list(
      description = "Extracorporeal membrane oxygenation treatment status",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Methods, 'Covariate screening'). Results: 'The presence of ECMO was associated with a 15% increase in CL and 10% decrease in Vc but these relationships did not reach sufficient statistical significance and so were not included in the final covariate model.' 11/22 subjects were on ECMO (5 VA, 6 VV)."
    ),
    WT = list(
      description = "Estimated total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened and not retained (Methods, 'Covariate screening'). Median (range) 70 (46-85) kg ECMO, 70 (47-95) kg controls (Table 2). The dose is weight-based (35 mg/kg loading dose), but no weight effect enters the PK parameters."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened and not retained. Median (range) 43 (19-59) years ECMO, 55 (24-64) years controls (Table 2)."
    ),
    CRCL = list(
      description = "Creatinine clearance from a 24-h urine collection",
      units = "mL/min",
      type = "continuous",
      notes = "Screened and not retained; the binary CRRT descriptor was the only covariate that improved the model. CrCl was available for the 4 non-CRRT subjects per group: median (range) 64 (39-99) mL/min ECMO, 61 (46-109) mL/min controls (Table 2)."
    ),
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      notes = "Screened and not retained. 4/11 ECMO and 5/11 control patients were male (Table 2). SOFA score, APACHE II score and the presence of shock were also screened and not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 22L,
    n_studies = 1L,
    age_range = "Adults (>18 years); median (range) 43 (19-59) years ECMO and 55 (24-64) years controls (Table 2)",
    weight_range = "Estimated weight median (range) 70 (46-85) kg ECMO and 70 (47-95) kg controls (Table 2)",
    sex_female_pct = 59.1,
    race_ethnicity = "Not reported (single-centre Belgian ICU cohort)",
    disease_state = "Critically ill adults with sepsis on the day vancomycin was started (mostly pulmonary and abdominal sources): 11 patients on ECMO (5 VA, 6 VV; indications cardiogenic shock 5, ARDS 4, sepsis 2) and 11 matched non-ECMO ICU controls. SOFA score median 11 in both groups; APACHE II 22 (ECMO) and 18 (controls). 14/22 on CRRT.",
    dose_range = "Loading dose 35 mg/kg over 4 h, then a continuous infusion adapted to creatinine clearance (7-45 mg/kg/day; 14 mg/kg/day on CRRT; Table 1), unchanged during the first 24 h. Median loading dose 2,500 mg (ECMO) and 2,450 mg (controls); median daily dose 1,125 and 1,200 mg.",
    regions = "Belgium (Department of Intensive Care, Erasme Hospital, Brussels; single centre)",
    renal_function = "CRRT (CVVHDF or CVVHF) in 7/11 ECMO and 7/11 control patients, intensity median 38 and 42 mL/kg/h. In the remaining 4 per group, 24-h urinary CrCl median 64 and 61 mL/min (Table 2).",
    ecmo = "Revolution centrifugal pump (Sorin), heparin-coated cannulation, 700 mL Plasmalyte prime, initial blood flow 3-4 L/min.",
    notes = "Retrospective matched-cohort study, January 2011 to May 2012. Serum samples at 4, 12 and 24 h after the start of therapy (66 concentrations). NONMEM 7.2.0, FOCE-I; nonparametric bootstrap (n = 1,000). External validation in 5 further ECMO patients (January-June 2013; Table 5)."
  )

  ini({
    # Structural parameters: Donadello 2014 Table 4, 'Model mean' column of
    # the final covariate model. The reference patient is not on CRRT.
    lcl <- log(3.7); label("Clearance before the CRRT factors (L/h)") # Table 4: CL = 3.7 L/h (SE 19.5%; bootstrap mean 3.7, 95% CI 3.1-4.4)
    lvc <- log(31.8); label("Central volume of distribution (L)") # Table 4: Vc = 31.8 L (SE 10.7%; bootstrap mean 31.6, 95% CI 25.5-37.9)
    lvp <- log(57.1); label("Peripheral volume of distribution (L)") # Table 4: Vp = 57.1 L (SE 13.5%; bootstrap mean 68.8, 95% CI 29.9-152.1)
    lq <- log(3.6); label("Intercompartmental clearance (L/h)") # Table 4: Q = 3.6 L/h (SE 36.4%; bootstrap mean 3.7, 95% CI 3.0-4.7)

    # Covariate effects: TVCL = CL * CL_CRRT * CL_NOCRRT (Results equation).
    # Table 4 prints both rows with '(L/h)' but its footnote defines them as
    # CL relative to the population CL, i.e. unitless multipliers.
    cov_rrt_crrt_status_cl <- 0.6; label("Multiplicative factor on CL in patients receiving CRRT (unitless)") # Table 4: CL_CRRT = 0.6 (SE 20.2%; bootstrap mean 0.6, 95% CI 0.2-0.8)
    cov_nocrrt_cl <- 1.0; label("Multiplicative factor on CL in patients not receiving CRRT (unitless)") # Table 4: CL_NOCRRT = 1.0 (SE 8.0%; bootstrap mean 0.9, 95% CI 0.6-1.2)

    # Between-subject variability: Table 4 'Random effects BSV, % CV'; the
    # Methods use an exponential variability model, so omega^2 = log(1 + CV^2).
    # No BSV on Q (Results). No covariances reported.
    etalcl ~ log(1 + 0.164^2) # Table 4: BSV CL 16.4% CV (bootstrap mean 20.4, 95% CI 0.4-33.9)
    etalvc ~ log(1 + 0.470^2) # Table 4: BSV Vc 47.0% CV (bootstrap mean 45.5, 95% CI 31.1-63.7)
    etalvp ~ log(1 + 1.010^2) # Table 4: BSV Vp 101.0% CV (bootstrap mean 95.5, 95% CI 34.7-183.1)

    # Residual variability: exponential error (Results: 'two-compartment model
    # with exponential residual error').
    expSd <- 0.085; label("Exponential (log-scale) residual error SD (unitless)") # Table 4: RUV 8.5% CV (SE 35.5%; bootstrap mean 7.7, 95% CI 5.0-10.2)
  })
  model({
    cl <- exp(lcl + etalcl) *
      cov_rrt_crrt_status_cl^RRT_CRRT_STATUS *
      cov_nocrrt_cl^(1 - RRT_CRRT_STATUS)
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Zero-order input: the loading dose and the continuous infusion are
    # infusion records into central (rate or dur on the dosing record).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and volumes in L, so central / vc is in mg/L.
    Cc <- central / vc
    Cc ~ lnorm(expSd)
  })
}
