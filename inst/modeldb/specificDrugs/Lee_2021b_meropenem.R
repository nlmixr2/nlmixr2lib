Lee_2021b_meropenem <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for meropenem in",
    "critically ill Korean adults on extracorporeal membrane oxygenation",
    "(Lee 2021, Front Pharmacol; n = 30, 210 plasma samples, 10 on CRRT).",
    "Total clearance increases linearly with Cockcroft-Gault creatinine",
    "clearance centred at 49.7 mL/min, CL = 7.35 * (1 + 0.0104 * (CRCL -",
    "49.7)) L/h, and the central volume increases linearly with ECMO",
    "circuit blood flow centred at 3.7 L/min, VC = 17.3 * (1 + 0.337 *",
    "(Q_ECMO - 3.7)) L. Log-normal IIV on CL, VC and VP (none on Q);",
    "combined additive and proportional residual error. The unbound",
    "concentration Cu = fu * Cc (fu = 0.98) drives the fT>MIC targets of",
    "the paper's Monte Carlo probability-of-target-attainment simulations."
  )
  reference <- paste(
    "Lee JH, Lee DH, Kim JS, Jung WB, Heo W, Kim YK, Kim SH, No TH, Jo KM,",
    "Ko J, Lee HY, Jun KR, Choi HS, Jang JH, Jang HJ. (2021).",
    "Pharmacokinetics and Monte Carlo Simulation of Meropenem in Critically",
    "Ill Adult Patients Receiving Extracorporeal Membrane Oxygenation.",
    "Front Pharmacol 12:768912. doi:10.3389/fphar.2021.768912.",
    sep = " "
  )
  vignette <- "Lee_2021b_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # What each ODE state holds. Plasma meropenem was measured by HPLC-MS/MS
  # (Methods, Meropenem Assay); Results, Population PK Analysis, gives the
  # two-compartment structure with CL, VC, VP and Q.
  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    CRCL = list(
      description = "Cockcroft-Gault creatinine clearance (raw, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source notation 'CG' (Table 2: 'CG. glomerular filtration rate",
        "estimated by Cockcroft-Gault equation'); Results: 'CLCR as estimated",
        "by the Cockcroft-Gault formula was identified as a significant",
        "covariate for CL'. Raw mL/min, not BSA-normalized; stored under the",
        "canonical CRCL column with the units recorded here (precedent",
        "Shekar_2014_meropenem.R). Enters CL linearly, CL = theta1 * (1 +",
        "theta2 * (CG - 49.7)); 49.7 mL/min is the cohort median",
        "(Supplementary Table 2). Chosen over CKD-EPI, MDRD and their",
        "BSA-de-normalized variants, which were also tested on CL. CL stays",
        "positive for CRCL above 49.7 - 1/0.0104 = -46.5 mL/min, i.e. for",
        "every value. Supplementary Table 2 range 19.2-290 mL/min (row 15",
        "is misaligned in the source). Applied to CRRT and non-CRRT patients",
        "alike. Treated as time-fixed per subject."
      ),
      source_name = "CG"
    ),
    Q_ECMO = list(
      description = "ECMO circuit blood flow rate",
      units = "L/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source notation 'LPM' (Table 2: 'LPM (L/min), ECMO flow rate').",
        "Enters VC linearly, VC = theta3 * (1 + theta4 * (LPM - 3.7)); 3.7",
        "L/min is the cohort median (Supplementary Table 2; Methods, PD",
        "Target Attainment: 'fixed to the median value of 3.7 L/min').",
        "Discussion: VC is negative below 3.7 - 1/0.337 = 0.733 L/min, so the",
        "model must not be used below that flow or outside the observed",
        "range (Supplementary Table 2: 1.27-5.75 L/min; Table 1 medians 3.62",
        "non-CRRT and 3.83 CRRT). The model applies only to patients on ECMO",
        "(all 30 were). Treated as time-fixed per subject."
      ),
      source_name = "LPM"
    )
  )

  # Methods, Population PK Analysis: stepwise forward inclusion (p < 0.01) and
  # backward elimination (p < 0.001). Only CG on CL and ECMO flow on VC were
  # retained; no point estimates are published for the others.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened as 'sex'; not retained. Table 1: non-CRRT 13 male / 7 female, CRRT 4 male / 6 female.",
      source_name = "Sex"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 median (IQR): non-CRRT 63.0 (54.0-78.5), CRRT 63.0 (55.3-65.8) years.",
      source_name = "Age"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained, so the model carries no allometric scaling. Table 1 median (IQR): non-CRRT 67.9 (56.8-77.5), CRRT 66.5 (60.3-86.3) kg.",
      source_name = "Weight"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 median (IQR): non-CRRT 165 (162-172), CRRT 162 (155-174) cm.",
      source_name = "Height"
    ),
    BSA = list(
      description = "Body surface area (Du Bois)",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 median (IQR): non-CRRT 1.74 (1.62-1.83), CRRT 1.70 (1.63-1.96) m^2.",
      source_name = "BSA"
    ),
    TPRO = list(
      description = "Serum total protein concentration",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as 'serum protein level'; not retained. Not tabulated.",
      source_name = "serum protein level"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 median (IQR): non-CRRT 2.75 (2.50-3.10), CRRT 2.65 (2.33-2.80) g/dL (source units; 1 g/dL = 10 g/L).",
      source_name = "Albumin"
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 median (IQR): 26.0 (23.0-28.3) non-CRRT, 26.0 (23.5-29.8) CRRT.",
      source_name = "APACHE II score"
    ),
    SOFA = list(
      description = "Sequential Organ Failure Assessment score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened; not retained. Table 1 median (IQR): 10.0 (7.75-12.3) non-CRRT, 12.0 (10.3-13.0) CRRT.",
      source_name = "SOFA score"
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy indicator (1 = on CRRT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no CRRT)",
      notes = "Screened as 'presence of CRRT'; not retained. 10 of 30 patients on CRRT. Table 3: individual CL, VC, VP and VSS did not differ significantly between the CRRT and non-CRRT groups (p 0.053-0.42).",
      source_name = "CRRT"
    ),
    ECMO_VA_STATUS = list(
      description = "Veno-arterial ECMO indicator (1 = VA, 0 = VV)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (veno-venous)",
      notes = "Screened as 'ECMO type (veno-arterial or veno-venous)'; not retained. Table 1: VA 5 / VV 15 non-CRRT, VA 2 / VV 8 CRRT.",
      source_name = "ECMO type"
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested on CL only; not retained (renal function enters through Cockcroft-Gault CRCL). Table 1 median (IQR): non-CRRT 1.03 (0.71-1.67), CRRT 1.83 (1.44-2.32) mg/dL.",
      source_name = "Scr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30,
    n_studies = 1,
    n_observations = 210,
    age_range = "Adults (>= 19 years); median (IQR) 63.0 (54.0-78.5) years without CRRT and 63.0 (55.3-65.8) years on CRRT (Table 1).",
    weight_range = "Median (IQR) 67.9 (56.8-77.5) kg without CRRT and 66.5 (60.3-86.3) kg on CRRT (Table 1).",
    sex_female_pct = "43% (13 of 30: 7 of 20 without CRRT, 6 of 10 on CRRT).",
    race_ethnicity = "Korean (single-centre study in South Korea).",
    disease_state = paste(
      "Critically ill ICU adults on ECMO for respiratory and/or cardiac",
      "failure receiving meropenem for treatment or prophylaxis; pneumonia",
      "was the commonest primary diagnosis (16 of 30). VV-ECMO in 23 and",
      "VA-ECMO in 7; 10 of 30 on continuous renal replacement therapy.",
      "SOFA median 10.0 (non-CRRT) and 12.0 (CRRT); APACHE II 26.0 in both."
    ),
    renal_function = "Cockcroft-Gault CLCR median (IQR) 69.6 (42.2-115) mL/min without CRRT and 43.4 (31.8-51.0) mL/min on CRRT (Table 1); cohort median 49.7 (35.7-88.9) mL/min (Supplementary Table 2).",
    ecmo_flow = "ECMO blood flow median (IQR) 3.62 (2.62-4.08) L/min without CRRT and 3.83 (3.47-4.17) L/min on CRRT (Table 1); cohort median 3.70, range 1.27-5.75 L/min (Supplementary Table 2).",
    dose_range = "Single 1000 mg dose (one patient 500 mg) as a 3-h IV infusion. Simulated regimens: 0.5, 1 and 2 g every 8 or 12 h over 0.5 or 3 h.",
    regions = "South Korea (Inje University Haeundae Paik Hospital, Busan), November 2018 to November 2020.",
    notes = paste(
      "Seven samples per patient (predose and six post-dose times from",
      "3.33 to up to 14 h after the start of infusion, three schemes). ECMO",
      "circuit MAQUET PLS-i oxygenator with ROTAFLOW centrifugal pump, total",
      "circuit volume 500-600 mL. Plasma meropenem by HPLC-MS/MS (LLOQ 1",
      "mg/L). NONMEM 7.5 FOCE-I; PsN 5.0.0 for the stepwise covariate",
      "search, pcVPC and a 2000-sample bootstrap. OFV of one-, two- and",
      "three-compartment base models 547.667, 409.786 and 395.043 (the",
      "three-compartment model failed to converge); final model OFV 369.100."
    )
  )

  ini({
    # ---- Structural parameters (Lee 2021 Table 2, final model) ----
    # Reported as linear-scale typical values; log-transformed here.
    lcl <- log(7.35); label("Clearance at the reference Cockcroft-Gault CLCR of 49.7 mL/min (L/h)") # Table 2 theta1 = 7.35 L/h (RSE 7.33%; bootstrap 7.28, 95% CI 6.38-8.40)
    lvc <- log(17.3); label("Central volume of distribution at the reference ECMO flow of 3.7 L/min (L)") # Table 2 theta3 = 17.3 L (RSE 10.9%; bootstrap 17.2, 95% CI 13.9-21.7)
    lq <- log(14.5); label("Intercompartmental clearance (L/h)") # Table 2 Q = 14.5 L/h (RSE 10.8%; bootstrap 14.5, 95% CI 10.5-19.3)
    lvp <- log(12.8); label("Peripheral volume of distribution (L)") # Table 2 VP = 12.8 L (RSE 9.32%; bootstrap 12.8, 95% CI 10.3-15.6)

    # ---- Covariate effects (Lee 2021 Table 2 structural-model rows) ----
    # CL = theta1 * (1 + theta2 * (CG - 49.7)); VC = theta3 * (1 + theta4 * (LPM - 3.7)).
    cov_crcl_cl <- 0.0104; label("Linear slope of Cockcroft-Gault CLCR on CL (1/(mL/min))") # Table 2 theta2 = 0.0104 (RSE 30.3%; bootstrap 0.0107, 95% CI 0.00582-0.0182)
    cov_qecmo_vc <- 0.337; label("Linear slope of ECMO blood flow on VC (1/(L/min))") # Table 2 theta4 = 0.337 (RSE 7.10%; bootstrap 0.334, 95% CI 0.224-0.383)

    # ---- Plasma protein binding ----
    # Methods, PD Target Attainment: 'The f was fixed at 0.98 (Ulldemolins et
    # al., 2011).' Not estimated from the PK data, hence fixed(). fu converts
    # the total plasma concentration Cc to the free concentration Cu that
    # drives the fT>MIC targets.
    fu <- fixed(0.98); label("Fraction unbound in plasma (unitless)") # Methods, PD Target Attainment

    # ---- Inter-individual variability (Lee 2021 Table 2) ----
    # Methods: theta_i = theta * exp(eta_i), eta ~ N(0, omega^2). Table 2
    # reports omega as a percentage without defining it; read as a CV and
    # converted with omega^2 = log(1 + CV^2). No IIV on Q; no covariance
    # reported.
    etalcl ~ log(1 + 0.396^2) # Table 2: omega CL = 39.6% (RSE 17.4%; bootstrap 36.5, 95% CI 22.1-50.4)
    etalvc ~ log(1 + 0.485^2) # Table 2: omega Vc = 48.5% (RSE 17.1%; bootstrap 46.5, 95% CI 30.6-63.5)
    etalvp ~ log(1 + 0.388^2) # Table 2: omega Vp = 38.8% (RSE 18.2%; bootstrap 37.7, 95% CI 23.8-52.2)

    # ---- Residual error (Lee 2021 Table 2) ----
    # Results: 'The RV was well described by a combined additive and
    # proportional error model.' Both components reported as standard
    # deviations (additive with units mg/L, proportional in percent).
    addSd <- 0.370; label("Additive residual error SD (mg/L)") # Table 2: sigma additive error = 0.370 mg/L (RSE 30.3%; bootstrap 0.356, 95% CI 0.000-0.619)
    propSd <- 0.0473; label("Proportional residual error SD (fraction)") # Table 2: sigma proportional error = 4.73% (RSE 7.10%; bootstrap 4.73, 95% CI 2.85-6.27)
  })
  model({
    # 1. Individual PK parameters. Cockcroft-Gault CLCR acts linearly on CL and
    #    ECMO blood flow acts linearly on VC.
    cl <- exp(lcl + etalcl) * (1 + cov_crcl_cl * (CRCL - 49.7))
    vc <- exp(lvc + etalvc) * (1 + cov_qecmo_vc * (Q_ECMO - 3.7))
    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # 2. ODE system, written with flows and volumes (NONMEM ADVAN3 TRANS4
    #    parameterization). Meropenem is given by IV infusion only, so doses
    #    go straight to `central`.
    d/dt(central) <- -cl / vc * central - q / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    # 3. Observations. Cc is total plasma meropenem (mg/L; dose in mg, volume
    #    in L). Cu is the free concentration compared against the MIC; it is a
    #    deterministic transform of Cc and carries no residual error.
    Cc <- central / vc
    Cc_unbound <- fu * Cc

    Cc ~ add(addSd) + prop(propSd)
  })
}
