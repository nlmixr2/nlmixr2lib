Wang_2019_vancomycin <- function() {
  description <- "One-compartment IV population PK model for vancomycin in Chinese pediatric patients aged 1 month to 16 years with various degrees of renal function (Wang 2019). Apparent volume of distribution scales with body weight (exponent 1.027, reference 9 kg) and clearance scales with body weight (exponent 0.858, reference 9 kg) and natural-log-transformed modified Schwartz glomerular filtration rate (exponent 2.367, reference 121.5 mL/min/1.73 m^2), with exponential inter-individual variability on both parameters and an additive residual error model."
  reference <- "Wang Y, Gao P, Zhang H, Chen Y, Niu C, Liu M, Li S, Xu Q, Ye Q. How Much Vancomycin Dose Is Enough For The MRSA Infection in Pediatric Patients With Various Degrees of Renal Function? Iran J Pharm Res. 2019;18(2):995-1009. doi:10.22037/ijpr.2019.1100654"
  vignette <- "Wang_2019_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight; mean 10.94 +/- 6.86 kg (Table 1), normalized to the cohort median of 9 kg in Table 4. Power scaling on both Vc and CL reproduces the uncentered Results equations Vd = 0.558 * Weight^1.027 and CL = 0.004 * Weight^0.858 * (lnGFR)^2.367 to within 0.03%.",
      source_name = "Weight"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate calculated by the modified Schwartz formula, BSA-normalized",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Calculated by the modified Schwartz formula (Experimental: Determination of biochemistry and MIC); mean 138.84 +/- 69.32 mL/min/1.73 m^2 (Table 1), normalized to the cohort median of 121.5 mL/min/1.73 m^2 in Table 4. Enters CL as (log(CRCL) / log(121.5))^2.367; valid for CRCL > 1 mL/min/1.73 m^2 (study cohort included GFR >= 30 mL/min/1.73 m^2 and excluded patients with GFR < 30 mL/min/1.73 m^2 or renal failure). Stored under canonical CRCL, which covers BSA-normalized creatinine-based GFR estimates.",
      source_name = "GFR"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "Screened on CL (Table 2: delta OBJ = -1.3, P > 0.05) and entered Vd at forward step 4 (Table 3: delta OBJ = -4.8, P < 0.05), but removed on backward elimination (criterion delta OBJ > 6.63, P < 0.01). Male:female = 65:90 (Table 1).",
      source_name = "Gender"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table 2: delta OBJ = -108.7, P < 0.01); not retained after body weight entered the model (Table 3). Range 1 month to 16 years, mean 25.86 +/- 35.22 months (Table 1).",
      source_name = "Age"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Experimental: Covariate analyses); not retained in the final model. Mean 79.21 +/- 25.43 cm (Table 1).",
      source_name = "Height"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table 2: delta OBJ = -110.9, P < 0.01); not retained after body weight entered the model (Table 3). Mean 0.48 +/- 0.23 m^2 (Table 1); BSA formula not stated.",
      source_name = "Body surface area"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table 2: delta OBJ = -1.5, P > 0.05); not retained. Mean 46.01 +/- 92.51 IU/L (Table 1).",
      source_name = "ALT"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "IU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table 2: delta OBJ = -1.5, P > 0.05); not retained. Mean 70.35 +/- 104.03 IU/L (Table 1).",
      source_name = "AST"
    ),
    DBIL = list(
      description = "Direct bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Experimental: Covariate analyses); not retained. Mean 4.58 +/- 6.41 umol/L (Table 1).",
      source_name = "DBIL"
    ),
    TBILI = list(
      description = "Total bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis (Experimental: Covariate analyses); not retained. Mean 11.19 +/- 16.85 umol/L (Table 1).",
      source_name = "TBIL"
    ),
    BUN = list(
      description = "Blood urea nitrogen",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table 2: delta OBJ = -0.7, P > 0.05); not retained. Mean 3.48 +/- 1.86 mmol/L (Table 1).",
      source_name = "BUN"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL (Table 2: delta OBJ = -8.8, P < 0.01); superseded by modified Schwartz GFR (Table 3). Mean 33.72 +/- 17.34 umol/L (Table 1).",
      source_name = "CRE"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 155L,
    n_studies = 1L,
    n_sites = 1L,
    n_concentrations = 351L,
    age_range = "1 month to 16 years (71% < 2 years; mean 25.86 +/- 35.22 months)",
    weight_range = "mean 10.94 +/- 6.86 kg (Table 1); median 9 kg (Table 4)",
    weight_median = "9 kg",
    sex_female_pct = 58.1,
    race_ethnicity = c(Chinese = 100),
    disease_state = "Hospitalized pediatric patients with severe pneumonia, septic arthritis, bacteremia, or bacterial meningitis caused by methicillin-resistant Staphylococcus (MRSA, MRSE, or other MRCNS); excluded patients with GFR < 30 mL/min/1.73 m^2, renal failure, prolonged intermittent renal replacement therapy, or high-volume hemofiltration",
    dose_range = "IV infusion; single dose 14.42 +/- 3.90 mg/kg, daily dose 40.57 +/- 8.84 mg/kg/day, dosing interval 8-24 h (Table 1)",
    regions = "China (Wuhan Medical & Healthcare Center for Women and Children, Hubei)",
    renal_function = "Modified Schwartz GFR mean 138.84 +/- 69.32 mL/min/1.73 m^2 (Table 1), median 121.5 mL/min/1.73 m^2 (Table 4); NKF-K/DOQI subgroups: GFR >= 90 (n = 111), 60 <= GFR < 90 (n = 24), 30 <= GFR < 60 (n = 20) (Table 5)",
    notes = "Retrospective TDM study (March 2009 to January 2014). 1-3 serum samples per patient collected 0.5-24 h post-dose after the fourth dose; HPLC assay linear range 0.9-117.3 mg/L, LOD 0.4 mg/L. Fitted in Phoenix NLME 1.2 (FOCE L-B). Baseline demographics in Table 1; subgroup Bayesian PK parameters in Table 5."
  )

  ini({
    # Structural PK parameters normalized to median WT = 9 kg and median GFR = 121.5 mL/min/1.73 m^2 (Table 4)
    lvc <- log(5.33); label("Central volume of distribution at WT=9 kg (L)") # Table 4: theta_Vd = 5.33 (SE 0.75, bootstrap median 5.39, 95% CI 3.528-7.252)
    lcl <- log(1.08); label("Clearance at WT=9 kg and CRCL=121.5 mL/min/1.73 m^2 (L/h)") # Table 4: theta_CL = 1.08 (SE 0.54, bootstrap median 0.98, 95% CI 0.401-2.574)

    # Covariate exponents (Table 4 and Results: Population Pharmacokinetics)
    cov_wt_vc <- 1.027; label("Power exponent of body weight on Vc (unitless)") # Table 4: Exponent for Weight as covariate for Vd = 1.027 (SE 0.063, bootstrap 95% CI 0.858-1.183)
    cov_wt_cl <- 0.858; label("Power exponent of body weight on CL (unitless)") # Table 4: Exponent for Weight as covariate for CL = 0.858 (SE 0.083, bootstrap 95% CI 0.686-1.022)
    cov_crcl_cl <- 2.367; label("Power exponent of ln(CRCL) on CL (unitless)") # Table 4: Exponent for lnGFR as covariate for CL = 2.367 (SE 0.430, bootstrap 95% CI 1.503-3.253)

    # Inter-individual variability (Table 4; exponential model Equ. 1; variance = log(CV^2 + 1))
    etalvc ~ log(0.214^2 + 1) # Table 4: omega_Vd = 21.4% (SE 2.5%, bootstrap 95% CI 15.5-27.1%); variance = 0.044778
    etalcl ~ log(0.244^2 + 1) # Table 4: omega_CL = 24.4% (SE 2.9%, bootstrap 95% CI 16.9-31.9%); variance = 0.057831

    # Residual variability (Table 4; additive model Equ. 2: Cobs = Cpred + eps)
    addSd <- 0.52; label("Additive residual error SD (mg/L)") # Table 4: sigma = 0.52 mg/L (SE 0.052, bootstrap median 0.51, 95% CI 0.238-0.630)
  })

  model({
    # Individual PK parameters (Table 4 and Results: Population Pharmacokinetics):
    #   Vd = 5.33 * (WT / 9)^1.027 * exp(etalvc)  [= 0.5581 * WT^1.027 * exp(etalvc)]
    #   CL = 1.08 * (WT / 9)^0.858 * (log(CRCL) / log(121.5))^2.367 * exp(etalcl)
    #        [= 0.004001 * WT^0.858 * (log(CRCL))^2.367 * exp(etalcl)]
    vc <- exp(lvc + etalvc) * (WT / 9)^cov_wt_vc
    cl <- exp(lcl + etalcl) * (WT / 9)^cov_wt_cl * (log(CRCL) / log(121.5))^cov_crcl_cl

    kel <- cl / vc

    d/dt(central) <- -kel * central

    # Dose in mg, volume in L -> concentration in mg/L
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
