Cai_2020_tacrolimus <- function() {
  description <- paste0(
    "One-compartment population PK model with first-order absorption and ",
    "first-order elimination for oral immediate-release tacrolimus whole-blood ",
    "troughs in adult Chinese lung transplant recipients (Cai 2020). ka is ",
    "fixed at 4.48 1/h because only troughs were sampled. Apparent clearance ",
    "CL/F is allometrically scaled on body weight (exponent 0.75, 70 kg) and ",
    "carries power effects of hematocrit (reference 30%), the patient's own ",
    "total daily tacrolimus dose (reference 3 mg/day) and postoperative day ",
    "(reference 30 days), and scale effects of recipient CYP3A5 expresser ",
    "status (x 1.3) and voriconazole co-therapy (x 0.638). Apparent volume ",
    "V/F scales linearly with body weight. Exponential IIV on CL/F and V/F; ",
    "proportional residual error."
  )
  reference <- paste0(
    "Cai XJ, Song HZ, Jiao Z, Yang H, Zhu M, Wang CY, Wei D, Shi LZ, Wu B, ",
    "Chen JY. Population pharmacokinetics and dosing regimen optimization of ",
    "tacrolimus in Chinese lung transplant recipients. Eur J Pharm Sci. ",
    "2020;152:105448. doi:10.1016/j.ejps.2020.105448 (values transcribed from ",
    "the arXiv preprint 2002.03034v1)"
  )
  vignette <- "Cai_2020_tacrolimus"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "tacrolimus", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tacrolimus", units = "mg", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "CL/F x (WT/70)^0.75 and V/F x (WT/70) (Eq 11-12; exponents fixed, Eq 5). Cohort median 55 kg, range 32-75 kg (Table 1).",
      source_name = "WT"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. CL/F x (HCT/30)^-0.868 (Eq 11). Cohort median 29.3%, range 18-41.7% (Table 1).",
      source_name = "HCT"
    ),
    DOSE_TAC_MGD = list(
      description = "Patient's own total daily tacrolimus dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Time-varying; updated whenever the dose is adjusted. CL/F x ",
        "(DD/3)^0.616 (Eq 11). Cohort median 3 mg/day, range 0.125-13 mg/day ",
        "(Table 1). The paper interprets the effect as nonlinear (dose-",
        "dependent) apparent clearance; in a trough-titrated TDM dataset it is ",
        "also confounded by dose individualisation. Keep this column ",
        "consistent with the event table: for q12h dosing the per-",
        "administration amt is half of DOSE_TAC_MGD."
      ),
      source_name = "DD"
    ),
    POD = list(
      description = "Postoperative day after lung transplantation",
      units = "days",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying. CL/F x (POD/30)^0.0807 (Eq 11). The printed normaliser is 30 days, not the Table 1 median of 27 days; the printed equation is followed. Cohort range 2-162 days (Table 1).",
      source_name = "POD"
    ),
    CYP3A5_EXPR = list(
      description = "Recipient CYP3A5 expresser status (1 = *1/*1 or *1/*3; 0 = *3/*3)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP3A5*3/*3 nonexpresser)",
      notes = "Recipient genotype at rs776746 (Methods 2.4). CL/F x 1.3 when CYP3A5_EXPR = 1 (Table 2 theta CYP3A5*1*3 = 0.3; Eq 9 and Eq 11). Cohort: 26 *1/*3, 26 *3/*3, no *1/*1 (Table 1).",
      source_name = "CYP"
    ),
    CONMED_VORICONAZOLE = list(
      description = "Concomitant voriconazole at the tacrolimus concentration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no voriconazole)",
      notes = "Time-varying. CL/F x 0.638 with voriconazole (Table 2 theta = -0.362; Eq 11). 285 of 807 samples (Table 1); 69.2% of patients received voriconazole at some point (Results 3.1).",
      source_name = "voriconazole"
    )
  )

  covariatesDataExcluded <- list(
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Tested on CL/F after the full forward model; dOFV -0.924, not retained (Table S1 model 8). Cohort median 38 g/L (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened (Methods 2.5.2), not retained. Cohort median 54 years, range 16-78 (Table 1)."
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "Screened (Methods 2.5.2), not retained. 15 of 52 female (Table 1)."
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      notes = "Screened (Methods 2.5.2), not retained. Cohort median 169 cm (Table 1 reports 1.69 m)."
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "U/L",
      type = "continuous",
      notes = "Screened (Methods 2.5.2), not retained. Cohort median 16 U/L (Table 1)."
    ),
    TBILI = list(
      description = "Total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      notes = "Screened (Methods 2.5.2), not retained. Cohort median 14.6 umol/L (Table 1)."
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault)",
      units = "mL/min",
      type = "continuous",
      notes = "Screened (Methods 2.5.2), not retained. Cohort median 83.64 mL/min (Table 1, footnote a)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 52L,
    n_studies = 1L,
    n_observations = 807L,
    age_range = "16-78 years",
    age_median = "54 years",
    weight_range = "32-75 kg",
    weight_median = "55 kg",
    sex_female_pct = 28.8,
    race_ethnicity = "Chinese (single centre, Wuxi)",
    disease_state = paste0(
      "First lung transplantation (indications idiopathic pulmonary arterial ",
      "hypertension, COPD, idiopathic pulmonary fibrosis; no cystic fibrosis) ",
      "between September 2015 and June 2018, on tacrolimus + mycophenolate ",
      "mofetil + corticosteroids."
    ),
    dose_range = paste0(
      "Oral immediate-release tacrolimus (Prograf) started at 0.04 mg/kg q12h, ",
      "titrated to trough targets; daily dose 0.125-13 mg/day (median 3)."
    ),
    regions = "China (Affiliated Wuxi People's Hospital of Nanjing Medical University)",
    postoperative_day_range = "2-162 days (median 27)",
    hematocrit_range = "18-41.7% (median 29.3)",
    cyp3a5 = "26 *1/*3 and 26 *3/*3; no *1/*1",
    co_medication = "All patients on omeprazole; voriconazole at 285 of 807 samples.",
    assay = "Whole-blood CMIA (Abbott Architect i2000), calibration range 2.0-30 ng/mL.",
    notes = "Retrospective TDM cohort; 807 steady-state whole-blood troughs (mean 25 per patient). NONMEM 7.4 FOCE-I. Table 1, Results 3.1."
  )

  ini({
    lka <- fixed(log(4.48)); label("Absorption rate constant ka (1/h)") # Methods 2.5.1 and Table 2: Ka fixed at 4.48 1/h from published data
    lcl <- log(13.1); label("Apparent clearance CL/F at 70 kg, HCT 30%, 3 mg/day, POD 30, CYP3A5 nonexpresser, no voriconazole (L/h)") # Table 2 CL*(WT/70)^0.75/F = 13.1 L/h (RSE 4.8%); Eq 11
    lvc <- log(636); label("Apparent volume of distribution V/F at 70 kg (L)") # Table 2 Vd*(WT/70)/F = 636 L (RSE 15.3%); Eq 12

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CL/F (unitless)") # Methods 2.5.2 Eq 5: fixed at 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V/F (unitless)") # Methods 2.5.2 Eq 5: fixed at 1

    cov_hct_cl <- -0.868; label("Power exponent of (HCT / 30%) on CL/F (unitless)") # Table 2 Haematocrit = -0.868 (RSE 18.5%); Eq 11
    cov_dose_tac_cl <- 0.616; label("Power exponent of (daily dose / 3 mg/day) on CL/F (unitless)") # Table 2 Daily dose of tacrolimus = 0.616 (RSE 8.4%); Eq 11
    cov_pod_cl <- 0.0807; label("Power exponent of (POD / 30 days) on CL/F (unitless)") # Table 2 Postoperative days = 0.0807 (RSE 29.0%); Eq 11
    cov_cyp3a5_expr_cl <- 0.3; label("Fractional change in CL/F for CYP3A5 expressers (unitless)") # Table 2 CYP3A5*1*3 = 0.3 (RSE 28.2%); Eq 11 x 1.3
    cov_conmed_voriconazole_cl <- -0.362; label("Fractional change in CL/F with voriconazole co-therapy (unitless)") # Table 2 Co-therapy with Voriconazole = -0.362 (RSE 11.8%); Eq 11 x 0.638

    etalcl ~ 0.03961 # Table 2 BSV CL/F = 20.1 percent; log(0.201^2 + 1) = 0.03961
    etalvc ~ 0.6751 # Table 2 BSV Vd/F = 98.2 percent; log(0.982^2 + 1) = 0.6751

    propSd <- 0.329; label("Proportional residual error (fraction)") # Table 2 Proportional error = 32.9 percent (RSE 8.1%)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) *
      (WT / 70)^cov_wt_cl *
      (HCT / 30)^cov_hct_cl *
      (DOSE_TAC_MGD / 3)^cov_dose_tac_cl *
      (POD / 30)^cov_pod_cl *
      (1 + cov_cyp3a5_expr_cl * CYP3A5_EXPR) *
      (1 + cov_conmed_voriconazole_cl * CONMED_VORICONAZOLE)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc

    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg, volume in L: central / vc is mg/L; x 1000 gives ng/mL.
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
