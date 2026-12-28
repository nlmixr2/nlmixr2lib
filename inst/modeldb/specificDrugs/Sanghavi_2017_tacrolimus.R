Sanghavi_2017_tacrolimus <- function() {
  description <- "Steady-state apparent oral clearance (CL/F) population model for tacrolimus whole-blood troughs in adult African American kidney transplant recipients in the first 6 months post-transplant (Sanghavi 2017, DeKAF Genomics development cohort). The model has no compartments and no dose events: the trough is approximated by the average steady-state concentration, Css = total daily dose / (24 * CL/F) (Sanghavi 2017 Equation 1), with the current total daily dose supplied as the covariate DOSE_TAC_MGD. CL/F = 54.6 L/h in the reference patient (CYP3A5*1/*1, i.e. no CYP3A5*3, *6 or *7 loss-of-function allele; day 9 or later post-transplant; no steroid; no anti-CMV antiviral; age 35 years or older), multiplied by 0.85 for one and 0.53 for two CYP3A5 loss-of-function alleles, 1.33 before day 9 post-transplant, 1.23 with a steroid, 0.92 with an antiviral and 1.24 for recipients aged 18-34 years. Log-normal between-subject variability on CL/F and additive residual error."
  reference <- "Sanghavi K, Brundage RC, Miller MB, Schladt DP, Israni AK, Guan W, Oetting WS, Mannon RB, Remmel RP, Matas AJ, Jacobson PA; DeKAF Investigators. Genotype-guided tacrolimus dosing in African-American kidney transplant recipients. Pharmacogenomics J. 2017;17(1):61-68. doi:10.1038/tpj.2015.87"
  vignette <- "Sanghavi_2017_tacrolimus"
  units <- list(
    time = "h",
    dosing = "mg/day (no dose events: the current total daily dose is supplied as the covariate DOSE_TAC_MGD)",
    concentration = "ng/mL (whole-blood trough)"
  )

  covariateData <- list(
    DOSE_TAC_MGD = list(
      description = "Current total daily oral tacrolimus dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; the total daily dose the patient was taking at the trough (Sanghavi 2017 Equation 1 'Total daily dose'). Structural input, not a covariate effect: the predicted trough is 1000 * DOSE_TAC_MGD / (24 * CL/F), with CL/F in L/h and the factor 1000 converting mg/L to ng/mL. Tacrolimus was given orally once or twice daily; Table 1 median daily dose 8 mg (range 0.5-36).",
      source_name = "Total daily dose"
    ),
    CYP3A5_STAR1_HET = list(
      description = "CYP3A5 genotype with exactly one functional *1 allele (one loss-of-function allele: *1/*3, *1/*6 or *1/*7)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (paired with CYP3A5_STAR1_HOM: HOM = 1 is the *1/*1 reference; HET = 0 and HOM = 0 is two loss-of-function alleles)",
      notes = "Time-fixed germline genotype. Sanghavi 2017 typed CYP3A5*3 (rs776746), *6 (rs10264272) and *7 (rs41303343); a *1 allele carries none of the three. Multiplies CL/F by 0.85 relative to *1/*1 (Table 2 'One loss of function alleles'). 109/207 genotyped development-cohort patients (53%) were *1/*3, *1/*6 or *1/*7 (Table 1).",
      source_name = "One loss of function alleles (CYP3A5*1/*3, *1/*6 or *1/*7)"
    ),
    CYP3A5_STAR1_HOM = list(
      description = "CYP3A5*1/*1 genotype (no CYP3A5*3, *6 or *7 loss-of-function allele)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 is the Sanghavi 2017 reference genotype (factor 1); see CYP3A5_STAR1_HET",
      notes = "Time-fixed germline genotype. CYP3A5*1/*1 is the reference of the Sanghavi 2017 covariate model. A patient with CYP3A5_STAR1_HET = 0 and CYP3A5_STAR1_HOM = 0 carries two loss-of-function alleles (*3/*3, *3/*6, *3/*7, *6/*6 or *6/*7) and has CL/F multiplied by 0.53 (Table 2 'Two loss of function alleles'; final-model equation). 49/207 genotyped development-cohort patients (24%) were *1/*1 and 49 (24%) carried two loss-of-function alleles (Table 1).",
      source_name = "CYP3A5*1/*1"
    ),
    POD = list(
      description = "Days since kidney transplantation",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. Enters only as the indicator POD < 9 ('Less than day 9 posttransplant', Table 2; final-model equation 'if days less than 9 posttransplant'), which multiplies CL/F by 1.33; day 9 or later is the reference. Days post-transplant was tested as a continuous covariate but the model failed to converge (Results).",
      source_name = "days posttransplant"
    ),
    CONMED_STEROID = list(
      description = "Systemic corticosteroid (prednisone or methylprednisolone) use at the time of the trough",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no steroid at the trough)",
      notes = "Time-varying per trough (Methods 'Covariate analysis': 'steroid use (prednisone, methylprednisolone) at each trough measurement'). Multiplies CL/F by 1.23 (Table 2 'Steroid drug use'). 52% of development-cohort troughs (Table 1).",
      source_name = "Steroid drug use"
    ),
    CONMED_ANTIVIRAL = list(
      description = "Anti-cytomegalovirus antiviral prophylaxis at the time of the trough",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no antiviral at the trough)",
      notes = "Time-varying per trough (Methods 'Covariate analysis': 'anti CMV viral drug (as prophylaxis) use at each trough measurement'). The individual agents were not reported. Multiplies CL/F by 0.92 (Table 2 'Antiviral drug use'). 57% of development-cohort troughs (Table 1).",
      source_name = "Antiviral drug use"
    ),
    AGE = list(
      description = "Recipient age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters only as the indicator AGE < 35 ('Recipient age (18-34 yrs)', Table 2), which multiplies CL/F by 1.24; ages 35 years and older (35-64 and > 64, pooled because only 6% were older than 64) are the reference. Age as a continuous covariate gave unrealistic estimates (Results). Table 1: median age at transplant 47 years (range 20-73) in the development cohort; 17% aged 18-34.",
      source_name = "Recipient age (18-34 yrs)"
    )
  )

  covariatesDataExcluded <- list(
    SNP_CYP3A4_RS35599367 = list(
      description = "CYP3A4*22 (rs35599367) carrier indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A4*1/*1)",
      notes = "Tested on CL/F and not retained (Results: 'The POR*28 and CYP3A4*22 genotypes did not influence TVCl/F'). 6% of development-cohort patients were *1/*22 and none *22/*22 (Table 1).",
      source_name = "CYP3A4*22"
    ),
    SNP_POR_RS1057868 = list(
      description = "POR*28 (rs1057868) carrier indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (POR*1/*1)",
      notes = "Tested on CL/F and not retained (Results).",
      source_name = "POR*28"
    ),
    SEXF = list(
      description = "Recipient sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Tested on CL/F and not retained (Methods 'Covariate analysis'; Results).",
      source_name = "gender"
    ),
    WT = list(
      description = "Body weight at baseline and at each trough",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline and time-varying weight were tested on CL/F and not retained (Methods; Discussion 'Weight was not significant towards TVCl/F').",
      source_name = "actual body weight"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL/F and not retained (Methods).",
      source_name = "body mass index"
    ),
    AGE_DONOR = list(
      description = "Donor age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL/F and not retained (Methods).",
      source_name = "donor age"
    ),
    CONMED_CCB = list(
      description = "Calcium channel blocker at the trough",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CCB)",
      notes = "Tested on CL/F and not retained (Methods; Discussion attributes this to amlodipine being the preferred agent).",
      source_name = "calcium channel blocker use"
    ),
    CONMED_ACEI = list(
      description = "ACE inhibitor at the trough",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no ACE inhibitor)",
      notes = "Tested on CL/F and not retained (Methods).",
      source_name = "ACE-inhibitor use"
    ),
    DIS_DIAB = list(
      description = "Diabetes at the time of transplant",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diabetes)",
      notes = "Tested on CL/F and not retained (Methods).",
      source_name = "diabetes diagnosis at time of transplant"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 212L,
    n_studies = 1L,
    n_observations = 3704L,
    age_range = "20-73 years (development cohort; inclusion >= 18 years)",
    age_median = "47 years (development cohort, Table 1)",
    weight_range = "42-140 kg at baseline (median 85 kg, development cohort)",
    sex_female_pct = 37,
    race_ethnicity = c(`African American` = 100),
    disease_state = "Adult African American kidney transplant recipients on oral tacrolimus maintenance immunosuppression in the first 6 months post-transplant (DeKAF Genomics, NCT00270712); 16% on dialysis at transplant, 37% diabetic at transplant, 5% simultaneous pancreas-kidney, 10% prior transplant. Median MDRD GFR 55.9 mL/min/1.73 m^2.",
    dose_range = "Oral tacrolimus once or twice daily, initial dose by weight and titrated to centre targets (generally 8-12 ng/mL in months 1-3 and 6-10 ng/mL in months 3-6); daily dose median 8 mg (range 0.5-36).",
    regions = "United States and Canada (six DeKAF centres)",
    cyp3a5_genotype = c(
      `*1/*1` = 23,
      `one LOF allele (*1/*3, *1/*6, *1/*7)` = 52,
      `two LOF alleles (*3/*3, *3/*6, *3/*7, *6/*6, *6/*7)` = 23,
      `not determined` = 2
    ),
    notes = "Development cohort (60% random split of 354 patients): 212 patients and 3704 troughs, median 18 troughs per patient (range 1-24), 92.9% of concentrations by LC-MS (Methods; Table 1). Validation cohort: 142 patients and 2333 troughs; population predictions gave MPE 0.48 ng/mL, MPPE 9.45% and MAPE 2.32 ng/mL (Table 3). NONMEM 7.2, FOCE-I, $PRED steady-state infusion model. Genotype percentages are of the 212 development-cohort patients (Table 1)."
  )

  ini({
    # Sanghavi 2017 Table 2 and the final-model equation in Results. The
    # reference patient is CYP3A5*1/*1, day 9 or later, no steroid, no
    # antiviral, age 35 years or older.
    lcl <- log(54.6); label("Apparent oral clearance CL/F, reference patient (L/h)") # Table 2 'Typical Value of Cl/F (TVCl/F) in L/hr' 54.60 (RSE 10.0%)

    cov_cyp3a5_lof2_cl <- 0.53; label("CL/F factor, two CYP3A5 loss-of-function alleles vs *1/*1 (unitless)") # Table 2 'Two loss of function alleles' 0.53 (RSE 10.9%)
    cov_cyp3a5_lof1_cl <- 0.85; label("CL/F factor, one CYP3A5 loss-of-function allele vs *1/*1 (unitless)") # Table 2 'One loss of function alleles' 0.85 (RSE 9.7%)
    cov_pod_lt9_cl <- 1.33; label("CL/F factor, before day 9 post-transplant (unitless)") # Table 2 'Less than day 9 posttransplant' 1.33 (RSE 4.2%)
    cov_steroid_cl <- 1.23; label("CL/F factor, steroid co-medication (unitless)") # Table 2 'Steroid drug use' 1.23 (RSE 6.9%)
    cov_antiviral_cl <- 0.92; label("CL/F factor, anti-CMV antiviral co-medication (unitless)") # Table 2 'Antiviral drug use' 0.92 (RSE 2.9%)
    cov_age_lt35_cl <- 1.24; label("CL/F factor, recipient age 18-34 years (unitless)") # Table 2 'Recipient age (18-34 yrs)' 1.24 (RSE 7.8%)

    # Equation 2, CL/F = TVCL/F * exp(eta); Table 2 footnote: 0.21 is the
    # variance of eta, CV% = sqrt(exp(0.21) - 1) = 48.6%.
    etalcl ~ 0.21 # Table 2 'Between subject variability' 0.21 (RSE 18.1%) [CV% 48.6]

    # Equation 3, additive error C = Cpred + eps.
    addSd <- 2.76; label("Additive residual error SD (ng/mL)") # Table 2 'Residual unexplained variability in trough (ng/mL)' 2.76 (RSE 7.5%)
  })

  model({
    # CYP3A5 loss-of-function (LOF) allele count from the paired *1 indicators:
    # *1/*1 -> 0, one LOF allele -> 1, otherwise 2.
    lof2 <- 1 - CYP3A5_STAR1_HET - CYP3A5_STAR1_HOM

    pod_lt9 <- 0
    if (POD < 9) pod_lt9 <- 1
    age_lt35 <- 0
    if (AGE < 35) age_lt35 <- 1

    cl <- exp(lcl + etalcl) *
      cov_cyp3a5_lof1_cl^CYP3A5_STAR1_HET *
      cov_cyp3a5_lof2_cl^lof2 *
      cov_pod_lt9_cl^pod_lt9 *
      cov_steroid_cl^CONMED_STEROID *
      cov_antiviral_cl^CONMED_ANTIVIRAL *
      cov_age_lt35_cl^age_lt35

    # Equation 1: trough ~ Css = daily dose / (24 * CL/F); x 1000 converts
    # mg/L to ng/mL.
    Cc <- 1000 * DOSE_TAC_MGD / (24 * cl)
    Cc ~ add(addSd)
  })
}
