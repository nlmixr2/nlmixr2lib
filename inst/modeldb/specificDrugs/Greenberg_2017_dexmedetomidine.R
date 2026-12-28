Greenberg_2017_dexmedetomidine <- function() {
  description <- paste(
    "One-compartment IV population PK model for dexmedetomidine in hospitalized",
    "infants (<12 months of age) receiving continuous IV infusions and bolus",
    "doses (Greenberg 2017; n = 20, 89 plasma samples). Clearance and volume",
    "are allometrically scaled to body weight at a 70 kg reference (exponents",
    "0.75 and 1.0, respectively), and clearance includes a power-function",
    "postmenstrual age maturation effect centered at 43.6 weeks. Exponential",
    "inter-individual variability on clearance only; combined proportional and",
    "additive residual error."
  )
  reference <- paste(
    "Greenberg RG, Wu H, Laughon M, Capparelli E, Rowe S, Zimmerman KO,",
    "Smith PB, Cohen-Wolkowiez M.",
    "Population Pharmacokinetics of Dexmedetomidine in Infants.",
    "J Clin Pharmacol. 2017;57(9):1174-1182.",
    "doi:10.1002/jcph.904"
  )
  vignette <- "Greenberg_2017_dexmedetomidine"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "dexmedetomidine",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Current body weight in kg (Table 3 footnote). Enters a priori",
        "allometric scaling at a 70 kg adult reference: (WT / 70)^0.75 on CL",
        "and (WT / 70)^1.0 on V (Methods 'PK Analysis', Tables 3 and 4).",
        "Table 1 cohort median 4.02 kg (4020 g; range 2.0-6.0 kg / 2000-6000 g)."
      ),
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Weeks, matching the source equation (PMA / 43.6)^theta2 (Tables 3",
        "and 4). Reference 43.6 weeks is the study median PMA used for",
        "centering in NONMEM (Table 1 reports rounded median 44 weeks, range",
        "33-61 weeks; Results notes one preterm infant with PMA 32 weeks at",
        "first PK sample). Note: canonical PAGE defaults to months in the",
        "register, but this model uses weeks directly."
      ),
      source_name = "PMA"
    )
  )

  covariatesDataExcluded <- list(
    PNA = list(
      description = "Postnatal age",
      units = "days",
      type = "continuous",
      notes = paste(
        "Screened on CL in Table 3 (Table 1 median 43 days, range 4-203 days).",
        "Univariable power model (PNA / 42.5)^0.26 gave delta-OFV = -9.0,",
        "but multivariable addition to the PMA model gave delta-OFV = -0.3",
        "(not retained)."
      ),
      source_name = "PNA"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Screened on CL in Table 3 (Table 1 median 0.4 mg/dL, range",
        "0.1-1.0 mg/dL). Univariable power model (SCR / 0.4)^(-0.239) gave",
        "delta-OFV = -5.6, but multivariable addition to the PMA model gave",
        "delta-OFV = -3.0 (below the 3.84 threshold; not retained)."
      ),
      source_name = "SCR"
    ),
    CPB_POST = list(
      description = "Recent cardiac surgery with cardiopulmonary bypass within 48 hours of PK sample",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL in Table 3 (4/20 infants, 20%, Table 1). Added to the",
        "PMA model in forward addition (CL multiplier 0.724^CARDSURG,",
        "delta-OFV = -5.1) but dropped on backward elimination (delta-OFV =",
        "+5.1, below the 6.6 / p < 0.01 retention threshold)."
      ),
      source_name = "CARDSURG"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "Screened on CL in Table 3 as MALE indicator (11/20 female, 55%,",
        "Table 1). Univariable multiplier 1.41^MALE gave delta-OFV = -3.3",
        "(below the 3.84 / p < 0.05 threshold; not retained)."
      ),
      source_name = "MALE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    n_observations = 89L,
    age_range = "PNA 4-203 days; GA 27-40 weeks; PMA 33-61 weeks (Table 1; one preterm infant 32 weeks PMA at first sample per Results)",
    age_median = "PNA 43 days; GA 39 weeks; PMA 44 weeks (model centering 43.6 weeks)",
    weight_range = "2.0-6.0 kg (2000-6000 g; birth weight 0.640-4.054 kg)",
    weight_median = "4.02 kg (4020 g; birth weight 2.900 kg)",
    sex_female_pct = 55,
    race_ethnicity = c(White = 40, Black = 50, Multiple = 10),
    disease_state = paste(
      "Hospitalized infants (<12 months of age) in the Intensive Care Nursery,",
      "Pediatric Intensive Care Unit, or Pediatric Cardiac Intensive Care Unit",
      "receiving dexmedetomidine per clinical care; 16/20 (80%) mechanically",
      "ventilated; 4/20 (20%) cardiac surgery with cardiopulmonary bypass",
      "within 48 hours of PK sampling; 3/20 born prematurely (GA 27, 32, 32 weeks)"
    ),
    dose_range = paste(
      "Continuous IV infusion median 1.0 ug/kg/h (range 0.1-2.5 ug/kg/h;",
      "median maximum infusion rate 1.8 ug/kg/h, range 0.5-2.5 ug/kg/h),",
      "plus supplemental IV bolus doses in 19/20 (95%) infants (median",
      "0.5 ug/kg, range 0.1-3.0 ug/kg); Precedex 4 ug/mL"
    ),
    renal_function = "Serum creatinine median 0.4 mg/dL (range 0.1-1.0 mg/dL)",
    hepatic_labs = "Albumin (n = 9) median 2.8 g/dL (range 1.4-3.3); total bilirubin (n = 10) median 2.0 mg/dL (range 0.4-12.1)",
    regions = "USA (single center: Duke University Medical Center, Durham, NC)",
    notes = paste(
      "Baseline characteristics from Table 1 (at time of first PK sample);",
      "concomitant sedatives/paralytics in Table 2 (100% exposed to >=1",
      "concomitant sedative/paralytic within 24 h of PK sample). 92 plasma",
      "samples collected, 3 below LLOQ (0.05 ng/mL) excluded, leaving 89",
      "samples (median 4, range 1-10 per infant). Observed plasma",
      "dexmedetomidine median 0.68 ng/mL (range 0.07-2.44 ng/mL). HPLC-MS/MS",
      "assay (dexmedetomidine base, linear range 0.02-5.0 ng/mL). NONMEM 7.2",
      "FOCE-I."
    )
  )

  ini({
    # Structural PK parameters standardized to 70 kg body weight and 43.6 weeks PMA (Table 4)
    lcl <- log(48.2);  label("Clearance at 70 kg and 43.6 weeks PMA (L/h)") # Table 4, row 'theta1 (L/h)' = 48.2 (RSE 9%; bootstrap median 47.6, 95% CI 41.6-56.0)
    lvc <- log(106.0); label("Central volume of distribution at 70 kg (L)") # Table 4, row 'V (L, 70kg)' = 106.0 (RSE 30%; bootstrap median 108.0, 95% CI 77.1-398.9)

    # Allometric weight exponents fixed a priori (Methods 'PK Analysis', Tables 3 and 4)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Methods 'PK Analysis' and Table 4: (WT/70)^0.75
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V (unitless)")  # Methods 'PK Analysis' and Table 3: (WT/70)^1.0

    # Postmenstrual age maturation power exponent on CL (Tables 3 and 4)
    cov_page_cl <- 1.94; label("Power exponent of postmenstrual age on CL (unitless)") # Table 4, row 'theta2' = 1.94 (RSE 27%; bootstrap median 1.93, 95% CI 0.82-3.27)

    # Inter-individual variability on CL only (V IIV could not be estimated; Results and Table 4)
    # Table 4 reports 35.1% CV -> log-normal variance omega^2 = log(1 + 0.351^2) = 0.11618
    etalcl ~ 0.11618 # Table 4, row 'CL IIV' = 35.1% CV (RSE 32%, shrinkage 6%; bootstrap median 33.3%, 95% CI 19.0-44.8%)

    # Combined proportional and additive residual error (Table 4)
    propSd <- 0.19; label("Proportional residual error SD (fraction)") # Table 4, row 'Proportional Error (%)' = 19.0% (RSE 20%, shrinkage 10%; bootstrap median 19.1%, 95% CI 8.3-25.6%)
    addSd  <- 0.11; label("Additive residual error SD (ng/mL)")        # Table 4, row 'Additive Error (ng/ml)' = 0.11 ng/mL (RSE 25%, shrinkage 10%; bootstrap median 0.11, 95% CI 0.05-0.16)
  })

  model({
    # 1. Individual PK parameters (Table 3 and Table 4 final model):
    #    CL = theta1 * (WT / 70)^0.75 * (PMA / 43.6)^theta2
    #    V  = V_70kg * (WT / 70)^1.0
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (PAGE / 43.6)^cov_page_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constant
    kel <- cl / vc

    # 3. One-compartment IV ODE (continuous IV infusion and/or bolus into central)
    d/dt(central) <- -kel * central

    # 4. Observation and combined residual error
    #    Dose in ug and volume in L give ug/L = ng/mL directly.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
