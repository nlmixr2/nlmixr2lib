Selig_2022_piperacillin <- function() {
  description <- paste(
    "Two-compartment IV population PK model for total plasma piperacillin",
    "in critically ill adults with non-burn trauma or burn injury, fitted",
    "by FOCEI in Pumas (Selig 2022). Clearance scales with Cockcroft-Gault",
    "creatinine clearance as (CRCL / 130)^0.65; neither burn status nor",
    "total burn surface area was a significant covariate on CL, Vc, or Vp.",
    "The companion tazobactam model from the same study is",
    "modellib('Selig_2022_tazobactam'). Distinct from the CKRT aggregate-data",
    "MBMA model in modellib('Selig_2022_piperacillin_mbma')."
  )
  reference <- paste(
    "Selig DJ, Akers KS, Chung KK, Kress AT, Livezey JR, Por ED,",
    "Pruskowski KA, DeLuca JP. Comparison of Piperacillin and Tazobactam",
    "Pharmacokinetics in Critically Ill Patients with Trauma or with Burn.",
    "Antibiotics (Basel). 2022;11(5):618. doi:10.3390/antibiotics11050618.",
    "PMID: 35625262. PMCID: PMC9138153.",
    "Parameter values: Table 2; clearance equation: Equation 1 (Section 2.2);",
    "model building: Table S2 (Supplementary Materials)."
  )
  vignette <- "Selig_2022_piperacillin_tazobactam_trauma_burn"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "piperacillin", units = "mg", specimen = "plasma", verified = TRUE)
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
        "(Equation 1, Section 2.2, Section 4.3). Cohort mean +/- SD was",
        "176.56 +/- 63.58 mL/min overall (164.46 +/- 63.46 non-burn trauma;",
        "210.41 +/- 56.2 burn; Table 1)."
      ),
      source_name = "CrCl"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL (p = 0.037, exponent 0.81, dOFV -4.35; Table S2 Run 6) and Vc (Run 15); CrCl better explained CL and was retained instead. Source column WTSAM; mean +/- SD 88 +/- 26.43 kg (Table 1)."
    ),
    LBM = list(
      description = "Lean body mass calculated by Janmahasatian's formula",
      units = "kg",
      type = "continuous",
      notes = "Screened on CL (Table S2 Run 7) and Vc (Run 16), not retained. Mean +/- SD 61.03 +/- 13.12 kg (Table 1)."
    ),
    URINE_VOL_24H = list(
      description = "24-hour urine output",
      units = "mL/24h",
      type = "continuous",
      notes = "Screened on CL alone (p = 0.023, linear; Table S2 Run 9) and on top of CrCl (p = 0.067; Run 10), not retained because CrCl better explained CL. Source column UOP; mean +/- SD 2802.4 +/- 1443.5 mL (Table 1)."
    ),
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      notes = "Evaluated during covariate screening (Section 4.3), not retained. Mean +/- SD 38.3 +/- 16.34 years (Table 1)."
    ),
    BSA_AFFECTED_PCT = list(
      description = "Total burn surface area percentage",
      units = "%",
      type = "continuous",
      notes = "Screened on CL (Table S2 Run 5), Vc (Run 13), and Vp (Run 14), not retained. Source column TBSA; mean +/- SD 38.2 +/- 28.53% among burn patients (Table 1)."
    ),
    DIS_BURN_RECENT = list(
      description = "Burn injury status (categorical indicator)",
      units = "unitless",
      type = "binary",
      notes = "Screened on CL (Table S2 Run 4), Vc (Run 11), and Vp (Run 12), not retained. Source column isBURN; 5 burn vs 14 non-burn trauma patients (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/dL",
      type = "continuous",
      notes = "Screened on Vc (Table S2 Run 17) and Vp (Run 18; trend p = 0.078, exponent -1.61), not retained. Source column ALBUM; mean +/- SD 2.43 +/- 0.63 g/dL (Table 1)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    age_mean_sd = "38.3 +/- 16.34 years (non-burn trauma 42.86 +/- 16.7; burn 25.6 +/- 4.62; Table 1)",
    weight_mean_sd = "88 +/- 26.43 kg (non-burn trauma 82.44 +/- 20.66; burn 103.56 +/- 36.68; Table 1)",
    sex_female_pct = 15.8,
    race_ethnicity = NULL,
    disease_state = "Critically ill adults with non-burn trauma (N = 14) or burn injury (N = 5; TBSA 38.2 +/- 28.53%), none on vasopressors on sampling day",
    dose_range = "Piperacillin 3000 mg (N = 8, as 3.375 g pip-tazo) or 4000 mg (N = 11, as 4.5 g pip-tazo) IV every 6 h over 0.5 h (0.62 h in 1 patient)",
    regions = "United States (USAISR Burn Center and Brooke Army Medical Center STICU, Military Health System)",
    renal_function = "Cockcroft-Gault CrCl 176.56 +/- 63.58 mL/min (non-burn 164.46 +/- 63.46; burn 210.41 +/- 56.2; serum creatinine 0.74 +/- 0.25 mg/dL; Table 1)",
    n_concentrations = 76L,
    notes = paste(
      "19 subjects (16 male, 3 female; 14 non-burn trauma, 5 burn; Table 1).",
      "Section 4.1 contains a typographical error stating '11 with burn injury'",
      "(contradicted by Abstract, Table 1, and Table S1, which all confirm 5 burn",
      "and 14 non-burn trauma). Four steady-state total plasma concentrations per",
      "subject collected 1-6 h post-dose (76 observations total; Section 4.1).",
      "Observed piperacillin fraction unbound was 0.64 +/- 0.33 (Table 1); model",
      "predicts total plasma piperacillin concentration."
    )
  )

  ini({
    # Structural PK parameters for reference CrCl = 130 mL/min (Table 2)
    lcl <- log(17.56); label("Clearance at CrCl 130 mL/min (L/h)") # Table 2 'CL (L/hr)' 17.56 (RSE 9.24%, 95% CI 14.38-20.73)
    lvc <- log(33.59); label("Central volume of distribution (L)") # Table 2 'Vc (L)' 33.59 (RSE 16.21%, 95% CI 22.92-44.27)
    lq <- log(6.8); label("Intercompartmental clearance (L/h)") # Table 2 'Q (L/hr)' 6.8 (RSE 29.97%, 95% CI 2.81-10.8)
    lvp <- log(10.5); label("Peripheral volume of distribution (L)") # Table 2 'Vp (L)' 10.5 (RSE 20.44%, 95% CI 6.29-14.7)

    # Covariate effect on CL (Table 2, Equation 1)
    cov_crcl_cl <- 0.65; label("Power exponent of CrCl on CL (unitless)") # Table 2 'CrCl (power)' 0.65 (RSE 20.63%, 95% CI 0.38-0.91)

    # Inter-individual variability, diagonal exponential (Table 2, Equation 4).
    # Table S2 Run 8 reports 8 estimated parameters total (4 structural, 1 covariate,
    # 2 variances, 1 proportional error), confirming diagonal OMEGA; the 0.065
    # Pearson correlation in Table 2 is between post-hoc EBEs.
    etalcl ~ 0.17 # Table 2 'omega2 CL' 0.17 (RSE 27.35%, 95% CI 0.08-0.27); eta-shrinkage 1.39%
    etalvc ~ 0.34 # Table 2 'omega2 Vc' 0.34 (RSE 44.14%, 95% CI 0.046-0.63); eta-shrinkage 14.9%

    # Residual unexplained variability (Table 2)
    propSd <- 0.24; label("Proportional residual SD (fraction)") # Table 2 'Proportional Error' 0.24 (RSE 10%, 95% CI 0.19-0.28); eps-shrinkage 20.27%
  })

  model({
    # Individual PK parameters (Equations 1 and 4)
    cl <- exp(lcl + etalcl) * (CRCL / 130)^cov_crcl_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment IV infusion model (dosing into central via event table)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma piperacillin concentration (mg/L)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
