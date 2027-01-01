Mehrotra_2012_vancomycin <- function() {
  description <- "One-compartment IV population PK model for vancomycin in preterm and term neonates (Mehrotra 2012), fitted to routine trough therapeutic-drug-monitoring data from one US children's hospital. Clearance and volume are allometrically scaled to current body weight (fixed exponents 0.75 and 1; reference 2.5 kg); clearance also carries an inverse power effect of serum creatinine (reference 0.42 mg/dL) and a power effect of postmenstrual age (reference 37 weeks). Log-normal IIV on CL and V; residual error switches with the assay limit of quantification, combined additive and proportional for samples assayed before the 2005 LOQ change and additive only afterwards."
  reference <- "Mehrotra N, Tang L, Phelps SJ, Meibohm B. Evaluation of Vancomycin Dosing Regimens in Preterm and Term Neonates Using Monte Carlo Simulations. Pharmacotherapy. 2012;32(5):408-419. doi:10.1002/j.1875-9114.2012.01029.x"
  vignette <- "Mehrotra_2012_vancomycin"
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
      notes = "Allometric size term (WT/2.5)^0.75 on CL and (WT/2.5)^1 on V (Mehrotra 2012 Table 4); the reference 2.5 kg equals the Table 2 cohort mean. Cohort range 0.6-5.3 kg.",
      source_name = "weight"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "mg/dL. Enters CL as (0.42/CREAT)^0.7 (Mehrotra 2012 Table 4). The reference 0.42 mg/dL is printed in the equation without a stated origin; it is not the Table 2 cohort mean (0.6 +/- 0.38 mg/dL, range 0.2-2.5). Assay method not reported.",
      source_name = "serum creatinine"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Weeks (not the register default of months), as in the source term (PMA/37)^1.4 on CL (Mehrotra 2012 Table 4). Cohort range 24.6-44 weeks (mean 36.5).",
      source_name = "PMA"
    ),
    ASSAY_LOQ5 = list(
      description = "Post-2005 vancomycin ELISA era indicator (1 = sample assayed after the 2005 change of the assay's LOQ to 5 mg/L; 0 = assayed before it, LOQ 0.5 mg/L)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ELISA with LOQ 0.5 mg/L, data acquired until 2005)",
      notes = "Residual error only. Discussion p. 417: the LOQ of the enzyme-linked immunosorbent assay changed in 2005 from 0.5 to 5 mg/L, so a combined additive and proportional error was used for data acquired until 2005 and an additive error for data acquired thereafter. For simulation of a new population, leave 0.",
      source_name = "LOQ (data acquired until 2005 vs thereafter)"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL (significant drop in the objective function) but not retained: PMA, which carries both gestational and postnatal age, was chosen as the single age covariate (Results p. 411 and Discussion p. 416). Cohort mean 26.8 days (range 1-121)."
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL but not retained in favour of PMA (Results p. 411). Cohort mean 32.7 weeks (range 23-41)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 134L,
    n_studies = 1L,
    n_observations = 267L,
    age_range = "GA 23-41 weeks; PNA 1-121 days; PMA 24.6-44 weeks",
    age_mean = "GA 32.7 weeks; PNA 26.8 days; PMA 36.5 weeks",
    weight_range = "0.6-5.3 kg",
    weight_mean = "2.5 kg",
    sex_female_pct = 46.3,
    race_ethnicity = "Not reported",
    disease_state = "Preterm (66%) and term (34%) neonates in level II or level IIIC neonatal intensive care receiving intravenous vancomycin; postmenstrual age < 44 weeks. Patients on extracorporeal membrane oxygenation or hemodialysis, or receiving amphotericin B or cisplatin, were excluded. 56% received a concurrent aminoglycoside and 23% a cephalosporin (cefotaxime or ceftriaxone).",
    dose_range = "Initial doses by gestational age, postnatal age and weight per institutional protocol, then adjusted by therapeutic drug monitoring; typically a 1-hour infusion by syringe pump.",
    renal_function = "Serum creatinine mean 0.6 +/- 0.38 mg/dL (range 0.2-2.5).",
    regions = "United States (LeBonheur Children's Hospital, Memphis, Tennessee)",
    notes = "Retrospective therapeutic-drug-monitoring data 1990-2007; 267 trough concentrations (typically 0.5 h before the next infusion). Vancomycin measured by enzyme-linked immunosorbent assay whose LOQ changed from 0.5 to 5 mg/L in 2005. NONMEM V, FOCE. Demographics from Mehrotra 2012 Table 2; final estimates from Table 4."
  )

  ini({
    # Structural parameters at the reference covariates (WT 2.5 kg,
    # serum creatinine 0.42 mg/dL, PMA 37 weeks). Mehrotra 2012 Table 4.
    lcl <- log(0.18); label("Clearance at reference covariates (L/h)") # Table 4 'Base clearance' theta1 = 0.18 L/hr (RSE 3.5%)
    lvc <- log(1.7); label("Volume of distribution at reference weight (L)") # Table 4 'Base volume' theta4 = 1.7 L (RSE 7.3%)

    # Allometric exponents printed as constants in the Table 4 equations and
    # described as fixed a priori (Results p. 411: power model with 0.75 and 1
    # as exponents).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)") # Table 4 CL equation (weight/2.5)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on V (unitless)") # Table 4 V equation (weight/2.5)^1.0

    cov_creat_cl <- 0.7; label("Power exponent of (0.42/serum creatinine) on CL (unitless)") # Table 4 'Effect of serum creatinine' theta2 = 0.7 (RSE 9.0%)
    cov_page_cl <- 1.4; label("Power exponent of (PMA/37) on CL (unitless)") # Table 4 'Effect of PMA' theta3 = 1.4 (RSE 15.4%)

    # Exponential IIV; Table 4 reports %CV, converted with omega^2 = log(1 + CV^2).
    # Methods p. 410 says the CL-V covariance was taken into account, but no
    # covariance or correlation is reported anywhere, so the block is diagonal.
    etalcl ~ 0.06204 # Table 4 'Interindividual variability (%CV) for clearance' = 25.3% (RSE 18.7%); log(1 + 0.253^2)
    etalvc ~ 0.04643 # Table 4 'Interindividual variability (%CV) for volume of distribution' = 21.8% (RSE 51.7%); log(1 + 0.218^2)

    # Residual error by assay era (Discussion p. 417). Table 4 prints no unit
    # on these rows; the additive values are read as SDs in mg/L and the
    # proportional value as a 16% CV.
    addSd_Cc_loq05 <- 1.5; label("Additive residual SD, ELISA with LOQ 0.5 mg/L (until 2005) (mg/L)") # Table 4 'Additive error for data with LOQ of 0.5 mg/L' = 1.5 (RSE 37.5%)
    propSd_Cc_loq05 <- 0.16; label("Proportional residual SD, ELISA with LOQ 0.5 mg/L (until 2005) (fraction)") # Table 4 'Proportional error for data with LOQ of 0.5 mg/L' = 16 (RSE 36.7%)
    addSd_Cc_loq5 <- 5; label("Additive residual SD, ELISA with LOQ 5 mg/L (after 2005) (mg/L)") # Table 4 'Additive error for data with LOQ of 5 mg/L' = 5 (RSE 31.3%)
  })
  model({
    # Individual parameters (Table 4):
    #   CL = theta1 * (weight/2.5)^0.75 * (0.42/serum creatinine)^theta2 * (PMA/37)^theta3
    #   V  = theta4 * (weight/2.5)^1.0
    cl <- exp(lcl + etalcl) * (WT / 2.5)^cov_wt_cl * (0.42 / CREAT)^cov_creat_cl * (PAGE / 37)^cov_page_cl
    vc <- exp(lvc + etalvc) * (WT / 2.5)^cov_wt_vc

    kel <- cl / vc

    # One compartment, IV infusion (NONMEM ADVAN1 TRANS2).
    d/dt(central) <- -kel * central

    # Dose in mg over V in L gives mg/L. The combined error applies to the
    # LOQ 0.5 mg/L era; the LOQ 5 mg/L era is additive only.
    Cc <- central / vc
    addSd <- addSd_Cc_loq05 * (1 - ASSAY_LOQ5) + addSd_Cc_loq5 * ASSAY_LOQ5
    propSd <- propSd_Cc_loq05 * (1 - ASSAY_LOQ5)
    Cc ~ add(addSd) + prop(propSd)
  })
}
