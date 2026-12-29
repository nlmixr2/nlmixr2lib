Leroux_2021_vancomycin_cystatinc <- function() {
  description <- "One-compartment IV population PK model for vancomycin in critically ill neonates (Leroux 2021, alternative 'CYS' model based on serum cystatin C). Clearance and volume are allometrically scaled to current body weight (fixed exponents 0.75 and 1; reference 1.925 kg); clearance also carries a power effect of postmenstrual age (reference 34 weeks), an inverse power effect of serum cystatin C (reference 1.43 mg/L) and a 0.69-fold multiplier during mechanical ventilation. Inter-individual variability on CL only; proportional residual error."
  reference <- "Leroux S, Biran V, van den Anker J, Gotta V, Zhao W, Zhang D, Jacqz-Aigrain E, Pfister M. Serum Creatinine and Serum Cystatin C are Both Relevant Renal Markers to Estimate Vancomycin Clearance in Critically Ill Neonates. Front Pharmacol. 2021;12:634686. doi:10.3389/fphar.2021.634686"
  vignette <- "Leroux_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Current body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Current weight (CW) at the time of each record. Leroux 2021 Table 4 writes the allometric terms in grams, (CW/1925)^0.75 on CL and (CW/1925) on V; with WT in kg the reference is 1.925 kg (the Table 1 cohort median current weight of 1925 g). Cohort range 0.530-3.840 kg.",
      source_name = "CW"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Weeks, as in the source equation Effage = (PMA/34)^k1 (Leroux 2021 Table 4); the reference 34 weeks is the Table 1 cohort median. Cohort range 26-46 weeks.",
      source_name = "PMA"
    ),
    CYSC = list(
      description = "Serum cystatin C",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "mg/L. Enters CL as Effkidney = (1/(SCYS/1.43))^k2 = (1.43/CYSC)^0.97 (Leroux 2021 Table 4); reference 1.43 mg/L is the Table 1 cohort median. Measured on leftover TDM serum by a particle-enhanced turbidimetric immunoassay (Gentian). Cohort range 0.95-2.83 mg/L.",
      source_name = "SCYS"
    ),
    MECH_VENT = list(
      description = "Mechanical ventilation (1 = ventilated, 0 = not)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Multiplies CL by k3 = 0.69 when 1 (Effventilation = k3, Leroux 2021 Table 4 footnote: 'scaling factor applied for patients receiving mechanical ventilation'). The paper reports ventilation status at the time of first vancomycin dosing (Table 1: 32 of 66 ventilated) and does not say whether the model re-evaluated it over the course of treatment; supply the status in force at each record.",
      source_name = "mechanical ventilation"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 66L,
    n_studies = 1L,
    n_observations = 108L,
    age_range = "GA 23-41 weeks; PNA 1-106 days; PMA 26-46 weeks",
    age_median = "GA 32 weeks; PNA 13 days; PMA 34 weeks",
    weight_range = "current weight 0.530-3.840 kg; birth weight 0.512-3.950 kg",
    weight_median = "current weight 1.925 kg; birth weight 1.590 kg",
    sex_female_pct = 56.1,
    race_ethnicity = "Not reported (single French neonatal intensive care unit)",
    disease_state = "Critically ill neonates in a neonatal intensive care unit receiving intravenous vancomycin as part of routine care. 48% mechanically ventilated, 23% on vasopressors and 59% on aminoglycosides at the time of first dosing; 70% had CRP > 10 mg/L.",
    dose_range = "Loading dose median 10.5 mg/kg (range 7.4-20.9) infused over 60 min, followed by a continuous 24-h infusion, first maintenance dose median 24.8 mg/kg/day (range 10.3-59.3).",
    renal_function = "Serum creatinine median 41 (range 12-153) umol/L; serum cystatin C median 1.43 (range 0.95-2.83) mg/L.",
    regions = "France (Robert Debre University Hospital, Paris)",
    notes = "Same 66-patient cohort as the final serum-creatinine model (sibling Leroux_2021_vancomycin_creatinine); this alternative model was built by offering serum cystatin C instead of serum creatinine as the kidney-function covariate. Demographics from Leroux 2021 Table 1; final estimates from Table 4. BIC 578.3 versus 576.4 for the creatinine model."
  )

  ini({
    # Structural parameters at the reference covariates (CW = 1925 g,
    # PMA = 34 weeks, S-CysC = 1.43 mg/L, not ventilated). Leroux 2021
    # Table 4, alternative CYS model.
    lcl <- log(0.15); label("Clearance at reference covariates, not ventilated (L/h)") # Leroux 2021 Table 4: CLTV = 0.15 L/h (RSE 6.2%)
    lvc <- log(0.48); label("Volume of distribution at reference weight (L)") # Leroux 2021 Table 4: VTV = 0.48 L (RSE 40.3%)

    # Allometric exponents fixed a priori (Leroux 2021 Results 'Model Building').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)") # Leroux 2021 Results and Table 4: (CW/1925)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V (unitless)") # Leroux 2021 Results and Table 4: V = VTV x (CW/1925)

    cov_page_cl <- 1.72; label("Power exponent of postmenstrual age on CL (unitless)") # Leroux 2021 Table 4: Effage = (PMA/34)^k1, k1 = 1.72 (RSE 19.7%)
    cov_cysc_cl <- 0.97; label("Power exponent of (1.43/serum cystatin C) on CL (unitless)") # Leroux 2021 Table 4: Effkidney = (1/(SCYS/1.43))^k2, k2 = 0.97 (RSE 20.1%)
    cov_mech_vent_cl <- 0.69; label("CL ratio, mechanically ventilated vs not (unitless)") # Leroux 2021 Table 4: Effventilation = k3 = 0.69 (RSE 9.5%)

    # IIV on CL only (exponential model): 30.3% CV -> log(1 + 0.303^2)
    etalcl ~ 0.08784 # Leroux 2021 Table 4: IIV CL = 30.3 % (RSE 24.6%)

    propSd <- 0.296; label("Proportional residual error (fraction)") # Leroux 2021 Table 4: residual variability = 29.6 %
  })

  model({
    # Leroux 2021 Table 4:
    #   CL = CLTV x (CW/1925)^0.75 x (PMA/34)^k1 x (1/(SCYS/1.43))^k2 x Effventilation
    #   V  = VTV x (CW/1925)
    # Effventilation = k3 for ventilated patients and 1 otherwise, which for a
    # 0/1 indicator is k3^MECH_VENT. CW in grams in the paper; WT in kg here.
    cl <- exp(lcl + etalcl) * (WT / 1.925)^cov_wt_cl * (PAGE / 34)^cov_page_cl * (1.43 / CYSC)^cov_cysc_cl * cov_mech_vent_cl^MECH_VENT
    vc <- exp(lvc) * (WT / 1.925)^cov_wt_vc

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # Dose in mg, volume in L -> mg/L.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
