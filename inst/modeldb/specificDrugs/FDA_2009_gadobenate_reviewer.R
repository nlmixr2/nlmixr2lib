FDA_2009_gadobenate_reviewer <- function() {
  description <- paste(
    "FDA reviewer's two-compartment population PK model for gadobenate",
    "(MultiHance, gadobenate dimeglumine) in whole blood after a single",
    "0.1 mmol/kg intravenous dose in children aged 2 to 15.6 years, from the",
    "FDA Office of Clinical Pharmacology pharmacometric review of NDA 21-357",
    "supplement S-006 (2009). Linear clearance; allometric body-weight",
    "scaling of CL (fixed exponent 0.75) and V1 (fixed exponent 1); children",
    "aged 2 to 5 years have CL and V1 equal to 0.79 times those of older",
    "children of the same weight. Doses are entered in mg of MultiHance",
    "(105.8 mg/kg); see the vignette for the unit basis. The sponsor's",
    "weight-normalised P-PHARM model from the same review is packaged as",
    "FDA_2009_gadobenate_sponsor."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Fourie J, Tornoe CW). Office of Clinical Pharmacology: Pharmacometric",
    "Review, NDA 21-357/S-006 (MultiHance / gadobenate dimeglumine injection,",
    "0.1 mmol/kg; Bracco Diagnostics Inc.), submission date 2009-04-17,",
    "signed 2009-12-07. Pediatric Clinical Pharmacology (PREA) review posted",
    "under Drugs@FDA NDA021357 (original approval 2004-11-23). Section 5.4.4",
    "'Final PK Model', Table 7 (p. 17); Tables 5 and 6 (pp. 13-14, 16).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021357_Gadobendate_Clinpharm_PREA.pdf"
  )
  vignette <- "FDA_2009_gadobenate"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. Allometric power scaling of CL (exponent 0.75) and V1",
        "(exponent 1), Table 7. The review does not print the reference",
        "weight; 23.5 kg was read from the model-predicted CL and V1 lines",
        "of review Figures 6 and 10 (see the vignette)."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline. Enters only as the category 2 to 5 years (AGE <= 5)",
        "versus older than 5 years (Table 5 Model 3: 'Age 2 to <= 5 years').",
        "The model was fitted to children aged 2.0 to 15.6 years and is not",
        "defined below 2 years."
      ),
      source_name = "Age"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "gadobenate",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "gadobenate",
      units = "mg",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 40L,
    n_studies = 2L,
    age_range = "2.0-15.6 years",
    weight_range = "about 11-79 kg (MH-119: 11-22 kg; Figures 6 and 10)",
    sex_female_pct = 47.5,
    race_ethnicity = c(Hispanic = 52.5, Black = 10, Caucasian = 37.5),
    disease_state = paste(
      "Healthy children and adolescents (study 43,779-10, n = 25) and",
      "children aged 2 to 5 years undergoing clinically indicated MRI of the",
      "central nervous system (study MH-119, n = 15)."
    ),
    dose_range = paste(
      "Single intravenous dose of 0.1 mmol/kg (105.8 mg/kg) MultiHance:",
      "over 5 minutes in 43,779-10; bolus at <= 2 mL/s with saline flush in",
      "MH-119."
    ),
    regions = "not reported",
    notes = paste(
      "Review Section 5.2 and Table 2. 43,779-10: 16 children (11 male,",
      "5 female; all Hispanic; age 3.2-11.2 years) and 9 adolescents",
      "(3 male, 6 female; 5 Hispanic, 4 Black; age 12-15.6 years); sampled",
      "pre-dose, 5, 10 and 15 min and once at 1, 2 or 6 h. MH-119: 7 male,",
      "8 female, all Caucasian, age 2.0-5.1 years, weight 16.6 (SD 3.07) kg;",
      "sampled at 5, 10, 30 min and 1, 2, 6 h. Table 8 counts 16 subjects",
      "aged 2-5 years (the 15 of MH-119 and one of 43,779-10) and 24 older.",
      "Whole-blood concentrations; LOQ 1.022 ug/mL. The 43,779-10 children's",
      "weight row of Table 2 (98.04, range 63.10-150, labelled kg) is not",
      "consistent with kilograms and is not used."
    )
  )

  ini({
    # Review Table 7 'Reviewer's Final PK Model Parameter Estimates'
    # (NONMEM VI, run16). CL and V1 are the values for a child older than
    # 5 years at the reference weight.
    lcl <- log(39.7)
    label("Clearance at the reference weight, age > 5 years (L/h)") # Table 7: CL = 39.7 L/hr (RSE 5.44%); Table 5 Model 3 alpha = 39.7 (SE 2.16) L/h
    lvc <- log(42.1)
    label("Central volume V1 at the reference weight, age > 5 years (L)") # Table 7: V1 = 42.1 L (RSE 5.42%); Table 6 Model 3 alpha = 42.1 (SE 2.28) L
    lq <- log(47.9)
    label("Intercompartmental clearance (L/h)") # Table 7: Q = 47.9 L/hr (RSE 34.7%)
    lvp <- log(15)
    label("Peripheral volume V2 (L)") # Table 7: V2 = 15 L (RSE 10.5%)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL (unitless)") # Table 7: 'CL-WT exponent' = 0.75, no RSE (fixed)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V1 (unitless)") # Table 7: 'V1-WT exponent' = 1, no RSE (fixed)

    cov_age_le5_cl <- 0.79
    label("CL multiplier for age 2 to 5 years versus older than 5 years (unitless)") # Table 7: 'CL fraction for 2-5 year olds compared to >5 year olds' = 0.79 (RSE 6.97%); Table 5 Model 3 chi = 0.79 (SE 0.05)
    cov_age_le5_vc <- 0.79
    label("V1 multiplier for age 2 to 5 years versus older than 5 years (unitless)") # Table 7: 'V1 fraction for 2-5 year olds compared to > 5 year olds' = 0.79 (RSE 7.77%); Table 6 Model 3 chi = 0.79 (SE 0.06)

    # IIV: Table 7 reports 'Estimate (CV%)'; taken as 100 * sqrt(omega^2),
    # so omega^2 = (CV/100)^2. No IIV on V2; no covariances reported.
    etalcl ~ 0.027556 # Table 7: IIV CL = 16.6 CV% (RSE 28.5%); 0.166^2
    etalvc ~ 0.0289 # Table 7: IIV V1 = 17 CV% (RSE 40.7%); 0.17^2
    etalq ~ 0.760384 # Table 7: IIV Q = 87.2 CV% (RSE 49.3%); 0.872^2

    propSd <- 0.151
    label("Proportional residual error (fraction)") # Table 7: 'Proportional Residual error' = 15.1 CV% (RSE 10.5%)
  })

  model({
    # Reference weight 23.5 kg: not printed in the review; read from the
    # predicted CL and V1 lines of Figures 6 and 10 (vignette).
    wt_ref <- 23.5
    # Table 5/6 Model 3: CL = chi * alpha * WT^beta for age 2 to <= 5 years.
    age_le5 <- 0
    if (AGE <= 5) age_le5 <- 1
    f_age_cl <- 1 + (cov_age_le5_cl - 1) * age_le5
    f_age_vc <- 1 + (cov_age_le5_vc - 1) * age_le5

    cl <- exp(lcl + etalcl) * (WT / wt_ref)^cov_wt_cl * f_age_cl
    vc <- exp(lvc + etalvc) * (WT / wt_ref)^cov_wt_vc * f_age_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
