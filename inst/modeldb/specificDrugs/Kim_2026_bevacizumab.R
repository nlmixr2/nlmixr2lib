Kim_2026_bevacizumab <- function() {
  description <- paste(
    "Two-compartment population PK model with zero-order IV infusion and first-order elimination",
    "for bevacizumab (CT-P16 biosimilar, EU-Avastin and US-Avastin, pooled) in healthy adult males",
    "and adults with non-squamous non-small cell lung cancer (Kim 2026). Body weight enters CL as a",
    "power term normalised to 70.9 kg and baseline serum albumin enters V1 as a power term",
    "normalised to 42.3 g/L; male sex and NSCLC disease status shift CL and V1 as exponential",
    "multipliers. Drug product was not retained as a covariate."
  )
  reference <- paste(
    "Kim T, Kim H, Lee H, Ahn K, Park T, Baek H, Chang MJ.",
    "Population Pharmacokinetic Comparability of CT-P16 Versus EU-Avastin and US-Avastin in",
    "Healthy Subjects and Patients with Non-Squamous Non-Small Cell Lung Cancer.",
    "BioDrugs. 2026;40(5):883. doi:10.1007/s40259-026-00800-1"
  )
  vignette <- "Kim_2026_bevacizumab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL as (WT/70.9)^0.369 (Kim 2026 Eq. 5). 70.9 kg is the median weight of the",
        "analysis population (Table 2 footnote). Not a covariate on V1, V2 or Q."
      ),
      source_name = "WT"
    ),
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (female; Kim 2026 codes SEX = 0 for female and 1 for male)",
      notes = paste(
        "Kim 2026 Eqs. 5-6 apply exp(theta * SEX) with SEX = 1 for males (Table 2 footnote). The",
        "model derives male = 1 - SEXF and applies exp(cov_male_cl * male) to CL and",
        "exp(cov_male_vc * male) to V1, which keeps the paper's female reference."
      ),
      source_name = "SEX (0 = female, 1 = male)"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline (time-fixed) value. Enters V1 as (ALB/42.3)^0.078 (Kim 2026 Eq. 6); 42.3 g/L is the",
        "median of the analysis population (Table 2 footnote). Retained a priori for mechanistic",
        "plausibility and covariance-step stability (Results; Table S1 forward dOFV -0.012)."
      ),
      source_name = "ALBU"
    ),
    DIS_CANCER = list(
      description = "Non-small cell lung cancer patient indicator (1 = NSCLC patient, 0 = healthy volunteer)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (healthy adult male volunteer from the phase I studies)",
      notes = paste(
        "Kim 2026 covariate LC: 0 = healthy subject (phase I studies CT-P16 1.1 and 1.2), 1 = patient",
        "with non-squamous NSCLC (phase III study CT-P16 3.1). Enters CL and V1 as",
        "exp(theta * LC) (Eqs. 5-6). The paper notes that LC is fully confounded with study phase,",
        "so the effect is a composite of NSCLC pathophysiology and study differences."
      ),
      source_name = "LC"
    )
  )

  covariatesDataExcluded <- list(
    DRUG_PRODUCT = list(
      description = "Drug product (CT-P16, EU-Avastin, US-Avastin)",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Tested on CL and V1 in the stepwise search but not retained (Table S1, backward dOFV 0.0",
        "and -8.0). Forced-in estimates relative to CT-P16 were CL +0.78% (EU-Avastin) and -5.25%",
        "(US-Avastin), V1 +0.65% and +0.46%, all bootstrap 95% CIs including zero (Table S3)."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Methods 'Covariate Model Development') but not retained."
    ),
    RACE = list(
      description = "Race",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened but not retained in the stepwise selection (Results 'Final PopPK Model')."
    ),
    ECOG = list(
      description = "ECOG performance status",
      units = "(categorical)",
      type = "categorical",
      notes = "Screened (Methods 'Covariate Model Development') but not retained."
    ),
    TUMOR_DIAM = list(
      description = "Baseline tumour diameter (largest lesion)",
      units = "mm",
      type = "continuous",
      notes = "Screened but not retained in the stepwise selection (Results 'Final PopPK Model')."
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "bevacizumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "bevacizumab",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 834L,
    n_studies = 3L,
    age_range = "19-82 years",
    age_median = "50 years",
    weight_range = "35-131 kg",
    weight_median = "70.9 kg",
    sex_female_pct = 50.1,
    race_ethnicity = c(White = 60.2, Asian = 34.7, NativeAmerican = 1.8, Black = 0.4, Other = 3.0),
    disease_state = paste(
      "Healthy adult male volunteers (phase I, n = 187) and adults with non-squamous non-small",
      "cell lung cancer receiving first-line paclitaxel + carboplatin (phase III, n = 649)"
    ),
    dose_range = paste(
      "Phase I: single 5 mg/kg IV infusion. Phase III: 15 mg/kg IV every 3 weeks with paclitaxel",
      "200 mg/m^2 + carboplatin AUC 6 for 4-6 induction cycles, then bevacizumab maintenance"
    ),
    regions = "Multinational (NCT03247673, CT-P16 1.2, NCT03676192)",
    notes = paste(
      "Kim 2026 Table 1. 8058 serum concentrations; BLQ (1.0%) excluded by the M1 method. Phase I:",
      "rich sampling (17 timepoints to 2352 h); phase III: pre-dose troughs. Drug-product split:",
      "CT-P16 394, EU-Avastin 392, US-Avastin 38 (phase I only). Sex 50.1% female overall",
      "(phase I all male; phase III 64% female). NONMEM 7.4, FOCE-I."
    )
  )

  ini({
    lcl <- log(0.00643)
    label("Clearance for a 70.9-kg healthy female (L/h)") # Table 2 'theta_CL (mL/h)' = 6.43 mL/h = 0.00643 L/h; Eq. 5
    lvc <- log(1.870)
    label("Central volume for a healthy female at albumin 42.3 g/L (L)") # Table 2 'theta_V1 (mL)' = 1870 mL; Eq. 6
    lvp <- log(2.160)
    label("Peripheral volume (L)") # Table 2 'theta_V2 (mL)' = 2160 mL
    lq <- log(0.0274)
    label("Intercompartmental clearance (L/h)") # Table 2 'theta_Q (mL/h)' = 27.4 mL/h

    cov_wt_cl <- 0.369
    label("Power exponent of (WT/70.9) on CL (unitless)") # Table 2 'Body weight on CL' = 0.369; Eq. 5
    cov_alb_vc <- 0.078
    label("Power exponent of (ALB/42.3) on V1 (unitless)") # Table 2 'Albumin effect on V1' = 0.078; Eq. 6
    cov_male_cl <- 0.308
    label("Exponential coefficient of male sex on CL (unitless)") # Table 2 'Sex effect on CL' = 0.308; Eq. 5
    cov_male_vc <- 0.553
    label("Exponential coefficient of male sex on V1 (unitless)") # Table 2 'Sex effect on V1' = 0.553; Eq. 6
    cov_cancer_cl <- 0.226
    label("Exponential coefficient of NSCLC disease status on CL (unitless)") # Table 2 'LC effect on CL' = 0.226; Eq. 5
    cov_cancer_vc <- 0.632
    label("Exponential coefficient of NSCLC disease status on V1 (unitless)") # Table 2 'LC effect on V1' = 0.632; Eq. 6

    # Table 2 omega^2 CL 0.102, V1 0.0828, V2 0.0805; covariances CL-V1 0.0795, CL-V2 0.0677, V1-V2 0.0727
    # (OMEGA BLOCK(3), Table S3 footnote c)
    etalcl + etalvc + etalvp ~ c(
      0.102,
      0.0795, 0.0828,
      0.0677, 0.0727, 0.0805
    )

    propSd <- fixed(0)
    label("Proportional residual error, estimate not reported (fraction)") # Methods: combined error model, proportional SD not reported in text, Table 2 or supplement
    addSd <- fixed(0)
    label("Additive residual error, 10 percent of an unreported LLOQ (mg/L)") # Methods: additive SD held at 10% of the LLOQ; LLOQ not reported
  })
  model({
    male <- 1 - SEXF

    cl <- exp(lcl + etalcl) *
      (WT / 70.9)^cov_wt_cl *
      exp(cov_male_cl * male + cov_cancer_cl * DIS_CANCER)
    vc <- exp(lvc + etalvc) *
      (ALB / 42.3)^cov_alb_vc *
      exp(cov_male_vc * male + cov_cancer_vc * DIS_CANCER)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> Cc in mg/L (= ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
