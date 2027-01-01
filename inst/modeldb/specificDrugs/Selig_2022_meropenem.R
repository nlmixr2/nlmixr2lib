Selig_2022_meropenem <- function() {
  description <- paste(
    "Two-compartment IV population PK model for meropenem in 23 critically ill",
    "adults with (n = 11) or without (n = 12) burn injury, treated with",
    "(n = 10) or without (n = 13) continuous veno-venous haemofiltration",
    "(CVVH) (Selig 2022). Body clearance has two branches: patients not on",
    "CVVH carry a power effect of Cockcroft-Gault creatinine clearance",
    "(reference 125 mL/min, exponent 0.74), whereas patients on CVVH carry a",
    "categorical subgroup reduction (-16% with burn, -58% without burn) and",
    "fixed allometric scaling on lean body mass (reference 61.7 kg, exponent",
    "0.75), plus their individual measured haemofilter clearance supplied as",
    "the data column QEFF. Central volume scales linearly with lean body mass",
    "(exponent 1), and peripheral volume increases linearly with total burn",
    "surface area (%TBSA). Inter-individual variability is diagonal exponential",
    "on CL, Vc and Vp (none on Q), with combined proportional and additive",
    "residual error.",
    sep = " "
  )
  reference <- paste(
    "Selig DJ, Akers KS, Chung KK, Pruskowski KA, Livezey JR, Por ED.",
    "Meropenem pharmacokinetics in critically ill patients with or without",
    "burn treated with or without continuous veno-venous haemofiltration.",
    "Br J Clin Pharmacol. 2022;88(5):2156-2168. doi:10.1111/bcp.15138.",
    "PMID: 34773921; PMCID: PMC9299819.",
    sep = " "
  )
  vignette <- "Selig_2022_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = paste(
        "Creatinine clearance estimated by the Cockcroft-Gault equation",
        "(Selig 2022 Methods, Covariate Model), raw mL/min, not normalised",
        "to body surface area."
      ),
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Reference 125 mL/min (Methods notes 125 as the reference in place of",
        "COV_median, misprinted as '125 mg/dL' in prose; Equation 10, Table 1",
        "and Figure 2 confirm mL/min). Enters the NO-CVVH clearance branch",
        "only as (CRCL / 125)^0.74 (Equation 10). Multiplied by",
        "(1 - RRT_CRRT_STATUS) in model(), so it has no effect on the CVVH",
        "branch (RRT_CRRT_STATUS = 1), where serum creatinine is cleared by",
        "the haemofilter -- supply any finite positive placeholder there so",
        "NA does not propagate through the product. Table 1 subgroup means",
        "(SD): 251.24 (219.08) mL/min no burn/no CVVH, 116.84 (64.18) mL/min",
        "burn/no CVVH."
      ),
      source_name = "CrCl"
    ),
    LBM = list(
      description = "Lean body mass on the day of sampling calculated by Janmahasatian's formula",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort median 61.7 kg (range 33.54-70.62 kg; Selig 2022 Results,",
        "Patient Demographics). Used as the reference value 61.7 kg in",
        "Equations 11-13: scales body clearance on the CVVH branch with",
        "exponent 0.75 (Table S1 run 8/11) and central volume across all",
        "patients with exponent 1 (Table S1 run 16/20/22). Note that Table 2",
        "labels these two rows 'Weight (power)', whereas Results text, Table",
        "S1 and Equations 11-13 specify LBM. Paper simulations use LBM = 56 kg",
        "(70 kg with 20% body fat)."
      ),
      source_name = "LBM"
    ),
    BSA_AFFECTED_PCT = list(
      description = "Total burn surface area (TBSA) as percentage of total body surface area (0-100%)",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters peripheral volume linearly as (13.45 + 0.71 * BSA_AFFECTED_PCT)",
        "(Equation 14, Table 2 'TBSA (linear)' = 0.71 L/%). Also determines",
        "the burn vs non-burn subgroup indicator on the CVVH clearance branch",
        "via is_burn <- (BSA_AFFECTED_PCT > 0): in Selig 2022 Table 1 every",
        "non-burn surgical-trauma ICU patient had TBSA = 0% and every burn",
        "ICU patient had TBSA > 0% (mean 29.1 +/- 21.93% without CVVH,",
        "36.54 +/- 27.08% with CVVH). Total second-degree (SDB) and",
        "third-degree (TDB) burn surface areas were screened separately and",
        "not retained."
      ),
      source_name = "TBSA"
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous veno-venous haemofiltration (CVVH) status during meropenem therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 = not receiving CVVH",
      notes = paste(
        "Selects between the non-CVVH clearance branch (Equation 10, CrCl-driven)",
        "and the CVVH clearance branches (Equations 11 and 12, LBM-driven with",
        "categorical fractional reductions of -0.16 in burn patients and -0.58",
        "in non-burn patients, reflecting earlier CVVH initiation with preserved",
        "renal function in the burn ICU vs renal failure in the surgical trauma",
        "ICU). CVVH is a continuous renal replacement modality, so the canonical",
        "RRT_CRRT_STATUS column applies (matching Por_2021_imipenem). Does NOT",
        "gate QEFF (see QEFF notes)."
      ),
      source_name = "CVVH"
    ),
    QEFF = list(
      description = paste(
        "Individual meropenem clearance by the CVVH haemofilter (L/h),",
        "CL_CVVH = Qf * Sc * CF (Selig 2022 Equations 1-3): delivered",
        "ultrafiltrate flow rate times measured sieving coefficient",
        "Sc = C_effluent / ((C_pre + C_post) / 2), times pre-filter",
        "replacement-fluid correction factor CF = Qb / (Qb + Qrep)."
      ),
      units = "L/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-patient data column, not an estimated parameter: added to the",
        "eta-bearing body clearance after the random effect (Equations 5, 6,",
        "11 and 12). Table 1 means (SD): 2.39 (0.49) L/h in non-burn CVVH",
        "patients (Qf 32.7 +/- 11.84 mL/kg/h, Sc 0.99 +/- 0.02, CF 0.87 +/-",
        "0.02) and 1.97 (0.33) L/h in burn CVVH patients (Qf 28.25 +/- 4.75",
        "mL/kg/h, Sc 0.85 +/- 0.18, CF 0.89 +/- 0.05). Set to 0 for patients",
        "not on CVVH. Deliberately NOT gated by RRT_CRRT_STATUS: Equations",
        "5-6 add CL_CVVH unconditionally, and leaving it ungated allows",
        "reproducing Selig 2022 Figures 4 and S6, which add CL_CVVH = 3 or",
        "5 L/h to the CrCl-driven NRF/ARC clearance branch (RRT_CRRT_STATUS = 0)."
      ),
      source_name = "CLCVVH"
    )
  )

  # Screened in the covariate analysis and not retained (Selig 2022 Methods,
  # Covariate Model; Table S1 runs 4-17 and footnotes).
  covariatesDataExcluded <- list(
    WT = list(
      description = "Total body weight on day of sampling",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Source column WTSAM / WT. Overall median 84.5 kg (range 59.2-173.8 kg;",
        "Results, Patient Demographics). Not significant on CL (Table S1 run 6);",
        "statistically significant on Vc (run 14, P = 0.009) but LBM was chosen",
        "instead for more uniform comparison across burn and non-burn patients."
      )
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Evaluated in exploratory plots against random effects; not tested in",
        "formal covariate models for lack of trend (Table S1 footnote 4). Table 1",
        "means (SD) across the four subgroups: 39.75 (17.72) to 57.2 (23.02) years."
      )
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = paste(
        "Source column ALBUM (reported in g/dL in Table 1: subgroup means 2.43",
        "to 2.80 g/dL; canonical column is g/L). Evaluated in exploratory plots;",
        "not retained (Table S1 footnote 4)."
      )
    ),
    URINE_VOL_24H = list(
      description = "Urine output",
      units = "mL/24h",
      type = "continuous",
      notes = paste(
        "Source column UOP. Table 1 means (SD): 3439.5 (1633.84) mL no burn/no",
        "CVVH, 387.25 (706.18) mL no burn/CVVH, 2377.2 (1021.84) mL burn/no",
        "CVVH, 851.72 (841.35) mL burn/CVVH. Evaluated in exploratory plots;",
        "not retained (Table S1 footnote 4)."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_mean = paste(
      "39.75 +/- 17.72 y (no burn, no CVVH), 52.5 +/- 16.46 y (no burn, CVVH),",
      "57.2 +/- 23.02 y (burn, no CVVH), 40 +/- 23.05 y (burn, CVVH)"
    ),
    weight_range = "59.2-173.8 kg on sampling day (median 84.5 kg); LBM 33.54-70.62 kg (median 61.7 kg)",
    sex_female_pct = 30.4,
    race_ethnicity = NULL,
    disease_state = paste(
      "Critically ill adult ICU patients: 12 surgical trauma ICU patients",
      "without burn (8 without CVVH, 4 with CVVH) and 11 burn ICU patients",
      "(5 without CVVH, mean TBSA 29.1 +/- 21.93%; 6 with CVVH, mean TBSA",
      "36.54 +/- 27.08%)."
    ),
    dose_range = paste(
      "Steady-state IV meropenem infused over 30 min to 1 h: 1000 mg q8h",
      "(n = 13), 2000 mg q8h (n = 3), 1000 mg q12h (n = 3), 500 mg q12h",
      "(n = 1); regimen not itemized in text for remaining 3 of 23 patients."
    ),
    regions = "United States of America (USAISR Burn Center and Brooke Army Medical Center STICU, San Antonio, TX)",
    n_concentrations = 95L,
    notes = paste(
      "23 patients (16 male, 7 female) with 95 pre-filter post-dose steady-state",
      "plasma concentrations (mean 4.13 per patient, range 3-5, sampled 0.5-12 h",
      "post-dose) plus one un-timed pre-dose trough per patient; post-filter and",
      "effluent samples also collected in CVVH patients to compute CL_CVVH.",
      "Assayed by HPLC-UV (298 nm, linear 0.50-25.0 ug/mL). Three patients had",
      "mean-imputed missing albumin, sampling-day weight or urine output.",
      "Fitted by FOCEI in Pumas 1.05 (Table S1 run 22, OFV 487.58, 13 estimated",
      "parameters; 1000-run bootstrap; 200-replicate VPC). Demographics in Table 1."
    )
  )

  ini({
    # ===== Structural PK -- Selig 2022 Table 2 (final model) and Equations 10-14.
    # Reference subject: CrCl = 125 mL/min, LBM = 61.7 kg, TBSA = 0%, not on CVVH. =====
    lcl <- log(15.3); label("Body clearance at CRCL = 125 mL/min, not on CVVH (L/h)") # Table 2 'CL (L/h)' 15.3 (RSE 18.3%, 95% CI 9.81-20.79); Equation 10
    lvc <- log(33.21); label("Central volume of distribution at LBM = 61.7 kg (L)") # Table 2 'Vc (L)' 33.21 (RSE 16.07%, 95% CI 22.75-43.67); Equation 13
    lq <- log(14.1); label("Intercompartmental clearance (L/h)") # Table 2 'Q (L/h)' 14.1 (RSE 38.12%, 95% CI 3.76-24.43)
    lvp <- log(13.45); label("Peripheral volume of distribution at 0% TBSA (L)") # Table 2 'Vp (L)' 13.45 (RSE 32.74%, 95% CI 4.82-22.07); Equation 14

    # ===== Covariate effects on CL -- Table 2 and Equations 5, 6, 10-12 =====
    cov_lbm_cl <- fixed(0.75); label("Allometric exponent on LBM/61.7 for CL, CVVH branch (unitless)") # Table 2 'Weight (power)' 0.75 fixed; Results and Table S1 run 8/11 confirm LBM; Equations 11-12
    cov_crcl_cl <- 0.74; label("Power exponent on CRCL/125 for CL, no-CVVH branch (unitless)") # Table 2 'CrCL (power)' 0.74 (RSE 20.49%, 95% CI 0.44-1.03); Equation 10
    cov_cvvh_burn_cl <- -0.16; label("Fractional change in body CL for burn patients on CVVH (unitless)") # Table 2 'CVVH & Burn (categorical 1+)' -0.16 (RSE 150%, 95% CI -0.63 to 0.31); 15.3 * 0.84 = 12.852 -> 12.85 in Equation 11
    cov_cvvh_noburn_cl <- -0.58; label("Fractional change in body CL for non-burn patients on CVVH (unitless)") # Table 2 'CVVH & no Burn (categorical 1+)' -0.58 (RSE 16.74%, 95% CI -0.77 to -0.39); 15.3 * 0.42 = 6.426 -> 6.43 in Equation 12

    # ===== Covariate effects on volumes -- Table 2 and Equations 13-14 =====
    cov_lbm_vc <- fixed(1); label("Power exponent on LBM/61.7 for Vc (unitless)") # Table 2 'Covariates on Vc, Weight (power)' 1 fixed; Results and Table S1 run 16/20/22 confirm LBM; Equation 13
    cov_bsa_affected_pct_vp <- 0.71; label("Linear slope of TBSA on Vp (L/%)") # Table 2 'Covariates on Vp, TBSA (linear)' 0.71 (RSE 69.52%, 95% CI 0-1.68); Equation 14

    # ===== Inter-individual variability -- Table 2 prints diagonal variances
    # omega^2 directly (eta ~ N(0, omega^2), Equation 4). No IIV on Q (Results).
    # Table 2 reports post-hoc Pearson correlations (0.125, 0.047, 0.023), not
    # estimated covariances (confirmed by Table S1 run 22: 13 total parameters). =====
    etalcl ~ 0.31 # Table 2 'omega2 CL' 0.31 (RSE 29.51%, 95% CI 0.13-0.49); eta-shrinkage 0.32%
    etalvc ~ 0.35 # Table 2 'omega2 Vc' 0.35 (RSE 34.31%, 95% CI 0.11-0.58); eta-shrinkage 20.99%
    etalvp ~ 0.61 # Table 2 'omega2 VP' 0.61 (RSE 46.94%, 95% CI 0.049-1.17); eta-shrinkage 32.55%

    # ===== Residual unexplained variability -- Table 2 (combined proportional + additive) =====
    propSd <- 0.22; label("Proportional residual error (fraction)") # Table 2 'Proportional error' 0.22 (RSE 18.25%, 95% CI 0.14-0.3); epsilon-shrinkage 25.5%
    addSd <- 0.0056; label("Additive residual error (mg/L)") # Table 2 'Additive error (mg/L)' 0.0056 (RSE 40.65%, 95% CI 0.0011-0.01)
  })

  model({
    # Burn status derived from TBSA: non-burn ICU patients have TBSA = 0%,
    # burn ICU patients have TBSA > 0% (Table 1).
    is_burn <- (BSA_AFFECTED_PCT > 0)

    # ----- Body clearance (Equations 5, 6, 10, 11 and 12) -----
    # No CVVH (burn or no burn): 15.3 * (CRCL / 125)^0.74 * exp(etalcl)
    # Burn + CVVH:               15.3 * (1 - 0.16) * (LBM / 61.7)^0.75 * exp(etalcl) + CL_CVVH
    # No burn + CVVH:            15.3 * (1 - 0.58) * (LBM / 61.7)^0.75 * exp(etalcl) + CL_CVVH
    cvvh_factor <- 1 + cov_cvvh_burn_cl * RRT_CRRT_STATUS * is_burn +
      cov_cvvh_noburn_cl * RRT_CRRT_STATUS * (1 - is_burn)
    cl_body <- exp(lcl + etalcl) * cvvh_factor *
      ((1 - RRT_CRRT_STATUS) * (CRCL / 125)^cov_crcl_cl +
        RRT_CRRT_STATUS * (LBM / 61.7)^cov_lbm_cl)

    # Individual haemofilter clearance is a per-patient data column (0 off CVVH),
    # added after the random effect (Equations 5, 6, 11 and 12).
    cl_crrt <- QEFF
    cl <- cl_body + cl_crrt

    # ----- Volumes and intercompartmental clearance (Equations 13-14, Table 2) -----
    vc <- exp(lvc + etalvc) * (LBM / 61.7)^cov_lbm_vc
    vp <- (exp(lvp) + cov_bsa_affected_pct_vp * BSA_AFFECTED_PCT) * exp(etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # IV infusion into central; infusion duration comes from the event table.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and vc in L yield plasma meropenem concentration in mg/L.
    # Meropenem protein binding is <2% (Introduction) and the paper evaluates
    # fT > MIC directly against predicted total plasma concentrations.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
