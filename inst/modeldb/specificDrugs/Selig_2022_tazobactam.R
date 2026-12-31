Selig_2022_tazobactam <- function() {
  description <- paste(
    "Two-compartment IV population PK model for total plasma tazobactam",
    "in critically ill adults with non-burn trauma or burn injury, fitted",
    "by FOCEI in Pumas (Selig 2022). Clearance scales with Cockcroft-Gault",
    "creatinine clearance as (CRCL / 130)^0.67 (exponent held at 0.67 from",
    "Chandorkar 2015); neither burn status nor total burn surface area was",
    "a significant covariate on CL, Vc, or Vp. Between-subject variability",
    "is included on CL only (eta on Vc was removed due to 99.9% shrinkage).",
    "The companion piperacillin model from the same study is",
    "modellib('Selig_2022_piperacillin'). Distinct from the CKRT aggregate-data",
    "MBMA model in modellib('Selig_2022_tazobactam_mbma')."
  )
  reference <- paste(
    "Selig DJ, Akers KS, Chung KK, Kress AT, Livezey JR, Por ED,",
    "Pruskowski KA, DeLuca JP. Comparison of Piperacillin and Tazobactam",
    "Pharmacokinetics in Critically Ill Patients with Trauma or with Burn.",
    "Antibiotics (Basel). 2022;11(5):618. doi:10.3390/antibiotics11050618.",
    "PMID: 35625262. PMCID: PMC9138153.",
    "Parameter values: Table 3; clearance equation: Equation 2 (Section 2.2);",
    "model building: Table S3 (Supplementary Materials). CrCl exponent 0.67",
    "taken from Chandorkar et al. (2015) Antimicrob Agents Chemother",
    "59(11):6938-6947 (see modellib('Chandorkar_2015_tazobactam'))."
  )
  vignette <- "Selig_2022_piperacillin_tazobactam_trauma_burn"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance estimated by the Cockcroft-Gault equation",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Raw Cockcroft-Gault creatinine clearance in mL/min (not BSA-normalized);",
        "scaled to 130 mL/min via power model (CRCL / 130)^cov_crcl_cl on CL",
        "(Equation 2, Section 2.2, Section 4.3). Full cohort (N = 19) mean +/- SD",
        "was 176.56 +/- 63.58 mL/min (Table 1); 17 of the 19 patients contributed",
        "to the tazobactam model (Section 4.1)."
      ),
      source_name = "CrCl"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL (Table S3 Run 6) and Vc (Run 14), not retained. Source column WTSAM; full cohort (N = 19) mean +/- SD 88 +/- 26.43 kg (Table 1)."
    ),
    LBM = list(
      description = "Lean body mass calculated by Janmahasatian's formula",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL (Table S3 Run 7) and Vc (Run 15), not retained. Full cohort (N = 19) mean +/- SD 61.03 +/- 13.12 kg (Table 1)."
    ),
    URINE_VOL_24H = list(
      description = "24-hour urine output",
      units = "mL/24h",
      type = "continuous",
      notes = "Screened on CL (Table S3 Run 10), not retained. Source column UOP; full cohort (N = 19) mean +/- SD 2802.4 +/- 1443.5 mL (Table 1)."
    ),
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      notes = "Evaluated during covariate screening (Section 4.3), not retained. Full cohort (N = 19) mean +/- SD 38.3 +/- 16.34 years (Table 1)."
    ),
    BSA_AFFECTED_PCT = list(
      description = "Total burn surface area percentage",
      units = "%",
      type = "continuous",
      notes = "Screened on CL (Table S3 Run 5), Vc (Run 12), and Vp (Run 13), not retained. Source column TBSA; burn subgroup mean +/- SD 38.2 +/- 28.53% (Table 1)."
    ),
    DIS_BURN_RECENT = list(
      description = "Burn injury status (categorical indicator)",
      units = "unitless",
      type = "binary",
      notes = "Screened on CL (Table S3 Run 4), Vc (Run 10), and Vp (Run 11), not retained. Source column isBURN; 5 burn vs 14 non-burn trauma in full cohort (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened on Vc (Table S3 Run 16) and Vp (Run 17; trend p = 0.089, exponent -3.34), not retained. Source column ALBUM; full cohort (N = 19) mean +/- SD 2.43 +/- 0.63 g/dL (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17L,
    n_studies = 1L,
    age_mean_sd = "38.3 +/- 16.34 years in full cohort N = 19 (Table 1; 17-patient subset demographics not separately tabulated)",
    weight_mean_sd = "88 +/- 26.43 kg in full cohort N = 19 (Table 1)",
    sex_female_pct = 15.8,
    race_ethnicity = NULL,
    disease_state = "Critically ill adults with non-burn trauma or burn injury (17 of 19 subjects with adequate tazobactam sampling; none on vasopressors on sampling day)",
    dose_range = "Tazobactam 375 mg (as 3.375 g pip-tazo) or 500 mg (as 4.5 g pip-tazo) IV every 6 h over 0.5 h (0.62 h in 1 patient)",
    regions = "United States (USAISR Burn Center and Brooke Army Medical Center STICU, Military Health System)",
    renal_function = "Cockcroft-Gault CrCl 176.56 +/- 63.58 mL/min in full cohort N = 19 (Table 1)",
    n_concentrations = 66L,
    notes = paste(
      "Subset of 17 of the 19 study patients (2 excluded for inadequate tazobactam",
      "sampling; 16 patients contributed 4 post-dose observations and 1 patient",
      "contributed 2 observations after 2 BLQ values were treated as missing;",
      "66 observations total; Section 4.1). Observed tazobactam fraction unbound",
      "in the full cohort was 0.51 +/- 0.4 (Table 1); model predicts total plasma",
      "tazobactam concentration."
    )
  )

  ini({
    # Structural PK parameters for reference CrCl = 130 mL/min (Table 3)
    lcl <- log(11.54); label("Clearance at CrCl 130 mL/min (L/h)") # Table 3 'CL (L/hr)' 11.54 (RSE 12.75%, 95% CI 8.65-14.42)
    lvc <- log(20.12); label("Central volume of distribution (L)") # Table 3 'Vc (L)' 20.12 (RSE 36.69%, 95% CI 5.65-34.49)
    lq <- log(9.84); label("Intercompartmental clearance (L/h)") # Table 3 'Q (L/hr)' 9.84 (RSE 51.93%, 95% CI 0-19.86)
    lvp <- log(15.93); label("Peripheral volume of distribution (L)") # Table 3 'Vp (L)' 15.93 (RSE 14.64%, 95% CI 11.36-20.49)

    # Covariate effect on CL held at Chandorkar et al. (2015) value (Table 3, Equation 2, Table S3 Run 9).
    # Unconstrained estimate in Run 8 was 0.77 (p = 0.001, explaining 23.68% of CL variability).
    cov_crcl_cl <- fixed(0.67); label("Power exponent of CrCl on CL, taken from Chandorkar 2015 (unitless)") # Table 3 'CrCL (power)-fixed' 0.67; Table S3 Run 9 footnote 3

    # Inter-individual variability, exponential on CL only (Table 3, Equation 4).
    # eta on Vc showed 99.9% shrinkage in Run 8 and was dropped in Run 9 (Table S3; #Param = 6).
    etalcl ~ 0.13 # Table 3 'omega2 CL' 0.13 (RSE 44.03%, 95% CI 0.02-0.23); eta-shrinkage 0.28%

    # Residual unexplained variability (Table 3)
    propSd <- 0.29; label("Proportional residual SD (fraction)") # Table 3 'Proportional Error' 0.29 (RSE 12.18%, 95% CI 0.21-0.35); eps-shrinkage 10.86%
  })

  model({
    # Individual PK parameters (Equations 2 and 4)
    cl <- exp(lcl + etalcl) * (CRCL / 130)^cov_crcl_cl
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV infusion model (dosing into central via event table)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma tazobactam concentration (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
