Assefa_2026_tazobactam <- function() {
  description <- "Two-compartment population PK model for tazobactam in critically ill adults not on renal replacement therapy, pooled from nine clinical studies (Assefa 2026). The disposition model predicts the UNBOUND plasma concentration directly (Cu = central / V1); total concentration is Cu / fu with an estimated constant unbound fraction. Clearance carries a CKD-EPI eGFR power term (reference 80), a body-weight power term (reference 74 kg) and a 77% increase when tazobactam is co-administered with ceftolozane rather than piperacillin. IIV on clearance only."
  reference <- "Assefa GM, Roberts JA, Pea F, Cojutti PG, Breilh D, Carrie C, Zeitlinger M, Isla A, Tamme K, Wolie ZT, Walker RJ, Ulldemolins M, Abdul-Aziz MH, Liu X, Sime F. Optimising tazobactam dosing in critically ill adult patients without renal replacement therapy: a population pharmacokinetic analysis of individual patient data pooled from multiple clinical studies. Crit Care. 2026. doi:10.1186/s13054-026-06321-1"
  vignette <- "Assefa_2026_tazobactam"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  compartmentData <- list(
    central = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tazobactam", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Estimated glomerular filtration rate by the creatinine CKD-EPI equation",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power term (CRCL / 80)^0.92 on clearance (Results display equation;",
        "Table 3 'CKD-EPI eGFR effect on CL' 0.92). The source labels the",
        "CKD-EPI eGFR 'mL/min' throughout but describes no de-indexing by body",
        "surface area, so it is taken here as the equation's native",
        "mL/min/1.73 m^2 (same reading as the De Carlo 2026 'GFR CKDEPI' alias",
        "of CRCL). 80 is the cohort median (Table 1 overall median 78.7,",
        "Q1-Q3 41.2-104.2; Methods 'Dosing simulation': 80 mL/min = median).",
        "Selected over Cockcroft-Gault CrCl, which gave physiologically",
        "implausible values above 500 mL/min (Supplementary Table S2)."
      ),
      source_name = "eGFR"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power term (WT / 74)^0.67 on clearance (Results display equation; Table 3 'Weight effect on CL' 0.67). 74 kg is the cohort median (Table 1, Q1-Q3 65-82).",
      source_name = "WT"
    ),
    CONMED_CEFTOLOZANE = list(
      description = "Tazobactam given with ceftolozane (1) rather than with piperacillin (0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (co-administered with piperacillin)",
      notes = paste(
        "Exponential term exp(0.57 * CEFT) on clearance (Results display",
        "equation; Table 3 'Ceftolozane coadministration on CL' 0.57), i.e.",
        "77% higher tazobactam clearance with ceftolozane. Every subject",
        "received one of the two partners, so 0 means piperacillin. 22 of 421",
        "patients (5.2%, the two Sime studies) received ceftolozane/tazobactam."
      ),
      source_name = "CEFT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened by stepwise forward addition / backward deletion (Methods, 'Covariate analysis') and not retained. Cohort median 66 years, Q1-Q3 55-76 (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened ('gender') and not retained. The sex distribution of the pooled cohort is not reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 421L,
    n_studies = 9L,
    n_observations = 1771L,
    age_median = "66 years (Q1-Q3 55-76)",
    weight_median = "74 kg (Q1-Q3 65-82)",
    sex_female_pct = NA_real_,
    disease_state = "Critically ill adults (ICU) not receiving renal replacement therapy: intra-abdominal infection, bloodstream infection, hospital-acquired pneumonia, open abdomen, ECMO, neurosurgical patients, severe burns",
    renal_function = "CKD-EPI eGFR median 78.7 (Q1-Q3 41.2-104.2); Cockcroft-Gault CrCl median 69.4 mL/min (Q1-Q3 39.0-118.5); serum creatinine median 0.99 mg/dL",
    dose_range = "Tazobactam 0.5-1 g as 0.5-1 h or 4 h infusions every 6-8 h, or 0.5-2.5 g as a 24 h continuous infusion; 399 patients (94.8%) with piperacillin and 22 (5.2%) with ceftolozane",
    regions = "France, Australia, Italy, South Korea, Switzerland, Austria, Malaysia, Belgium, Hong Kong",
    notes = "Individual-patient data pooled from Carrie, Cheng, Cojutti, Kumta, Sime (two studies), Wulkersdorfer, Sulaiman (DECISIVE) and the PNEUDOS trial (Table 1). 72% of the 1771 concentrations were total and the remainder unbound; both were fitted jointly. 71 patients (16.9%) received intermittent, 13 (3.1%) extended and 337 (80.0%) continuous infusion. Fitted with SAEM in Monolix 2024R1."
  )

  ini({
    # ---- Structural parameters (Assefa 2026 Table 3, 'Estimate (RSE %)') ----
    # The Monolix model (Supplementary Text S1) is Cfree = pkmodel(V, Cl, k12, k21)
    # and Ctotal = Cfree / fu, so CL, V1, Q and V2 are all referenced to the
    # UNBOUND concentration.
    lcl <- log(8.47); label("Unbound clearance CL for a typical patient on piperacillin (L/h)") # Table 3: CL 8.47 L/h (RSE 2.64%); bootstrap median 8.60 (8.06-9.15)
    lvc <- log(16.62); label("Central volume V1, unbound-referenced (L)") # Table 3: V1 16.62 L (RSE 5.20%); bootstrap median 16.81 (14.40-20.02)
    lq <- log(12.68); label("Intercompartmental clearance Q (L/h)") # Table 3: Q 12.68 L/h (RSE 18.90%); bootstrap median 13.05 (7.24-25.1)
    lvp <- log(9.96); label("Peripheral volume V2, unbound-referenced (L)") # Table 3: V2 9.96 L (RSE 9.31%); bootstrap median 10.26 (7.41-10.26 as printed)
    lfu <- log(0.94); label("Fraction unbound in plasma fu (fraction)") # Table 3: fu 0.94 (RSE 1.98%); bootstrap median 0.93 (0.88-0.98); logit-distributed in Monolix, no IIV

    # ---- Covariate effects on CL (Results display equation; Table 3) ----
    cov_crcl_cl <- 0.92; label("Power exponent on (CRCL / 80) for CL (unitless)") # Table 3: CKD-EPI eGFR effect on CL 0.92 (RSE 3.14%); bootstrap 0.86-0.98
    cov_wt_cl <- 0.67; label("Power exponent on (WT / 74) for CL (unitless)") # Table 3: Weight effect on CL 0.67 (RSE 11.30%); bootstrap 0.54-0.81
    cov_conmed_ceftolozane_cl <- 0.57; label("Log-scale shift in CL with ceftolozane instead of piperacillin (unitless)") # Table 3: Ceftolozane coadministration on CL 0.57 (RSE 15.20%); exp(0.57) = 1.77, '77% higher'

    # ---- IIV (Table 3 'IIVCL (%)' = CV%) ----
    # omega^2 = log(CV^2 + 1) = log(0.3253^2 + 1)
    etalcl ~ 0.10046 # Table 3: IIVCL 32.53% CV (RSE 6.17%); bootstrap median 32% (27-38)

    # ---- Residual error (Table 3) ----
    propSd_Cc_unbound <- 0.30; label("Proportional residual SD on unbound tazobactam Cu (fraction)") # Table 3: ProportionFree 30.0% (RSE 3.60%)
    addSd <- 0.18; label("Additive residual SD on total tazobactam Cc (mg/L)") # Table 3: AdditiveTotal 0.18 mg/L (RSE 15.60%)
    propSd <- 0.24; label("Proportional residual SD on total tazobactam Cc (fraction)") # Table 3: ProportionTotal 24.0% (RSE 3.00%)
  })

  model({
    # Individual parameters. Only CL carries IIV and covariates (Results,
    # 'Pharmacokinetic model'):
    #   CL_i = CL_pop * (eGFR/80)^0.92 * (WT/74)^0.67 * exp(0.57 * CEFT) * exp(eta_CL)
    cl <- exp(lcl + etalcl + cov_conmed_ceftolozane_cl * CONMED_CEFTOLOZANE) *
      (CRCL / 80)^cov_crcl_cl * (WT / 74)^cov_wt_cl
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    fu <- exp(lfu)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Supplementary Text S1: Cfree = pkmodel(...); Ctotal = Cfree / fu.
    Cc_unbound <- central / vc
    Cc <- Cc_unbound / fu

    Cc ~ add(addSd) + prop(propSd) + combined1()
    Cc_unbound ~ prop(propSd_Cc_unbound)
  })
}
