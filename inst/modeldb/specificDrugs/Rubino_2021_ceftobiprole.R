Rubino_2021_ceftobiprole <- function() {
  description <- paste(
    "Three-compartment IV population PK model for ceftobiprole in pediatric",
    "patients from birth to 17 years of age across three phase 1 and phase 3",
    "clinical studies (Rubino 2021). Clearance is proportional to glomerular",
    "filtration rate estimated by the Rhodin fat-free mass method (nonrenal",
    "clearance fixed to zero); central and peripheral volumes share a fitted",
    "body-weight power exponent (0.911) and intercompartmental clearances share",
    "a fixed allometric body-weight exponent (0.75) relative to 70 kg."
  )
  reference <- paste(
    "Rubino CM, Cammarata AP, Smits A, Schropf S, Polak M, Litherland K,",
    "Hamed K. Model-Based Approach for Optimizing Ceftobiprole Dosage in",
    "Pediatric Patients. Antimicrob Agents Chemother. 2021;65(11):e01206-21.",
    "doi:10.1128/AAC.01206-21"
  )
  vignette <- "Rubino_2021_ceftobiprole"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(
      analyte = "ceftobiprole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ceftobiprole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "ceftobiprole",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Glomerular filtration rate estimated by the Rhodin fat-free mass method (unnormalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Source column GFRRhodin,FFM (Table 1 and Table 2 footnote b), computed in",
        "mL/min (NOT BSA-normalized to 1.73 m^2) via the Rhodin et al. (2009)",
        "fat-free mass renal maturation equation (paper ref. 21). Stored under the",
        "canonical CRCL column (raw mL/min variant per inst/references/covariate-columns.md).",
        "Enters clearance proportionally with zero intercept: TVCL = cov_crcl_cl * CRCL,",
        "because nonrenal clearance was fixed to 0 (Results, Population pharmacokinetic",
        "modeling). Cohort median (min-max): 52.3 (3.83-144) mL/min overall;",
        "5.90 (3.83-10.4) in BPR-PIP-001 neonates, 64.3 (11.5-144) in CSI-1006, and",
        "58.9 (38.2-134) in BPR-PIP-002 (Table 1). For renal-impairment simulations,",
        "normalized GFR (mL/min/1.73 m^2, floored at 10 mL/min/1.73 m^2) is",
        "back-transformed to mL/min using individual BSA (Methods, Monte Carlo simulations)."
      ),
      source_name = "GFRRhodin,FFM"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight, assumed constant over the study duration (Methods,",
        "Population PK model development overview). Scales V1, Vp1, and Vp2 via",
        "(WT / 70)^0.911 and Q1 and Q2 via (WT / 70)^0.75. The 70 kg standard adult",
        "allometric reference weight (Anderson and Holford 2008, paper ref. 22) is",
        "confirmed quantitatively against Table 3 Vss/kg, Table S1 AUC0-24 and Cmax,",
        "and Table 5 PTA. Cohort median (min-max): 18.5 (2.50-75.3) kg overall;",
        "3.98 (2.50-5.27) kg in BPR-PIP-001, 21.4 (5.60-75.3) kg in CSI-1006, and",
        "23.0 (11.0-67.0) kg in BPR-PIP-002 (Table 1)."
      ),
      source_name = "wt"
    )
  )

  # Patient descriptors screened graphically against individual CL and V1 ETAs
  # (Methods, Population PK model development overview; Figs. S2-S4) and not
  # retained because no additional trends were observed after inclusion of
  # GFRRhodin,FFM and body weight. Documentation only; not referenced in model().
  covariatesDataExcluded <- list(
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      notes = "Screened in covariate plots (Figs. S2-S3) but not retained; cohort median 4.00 (0-17.0) years (Table 1)."
    ),
    GA = list(
      description = "Gestational age",
      units = "weeks",
      type = "continuous",
      notes = "Screened in covariate plots (Figs. S2-S3) but not retained; reported in BPR-PIP-001 (median 39.4, range 37.6-41.4 weeks) and BPR-PIP-002 (40.0 weeks), not reported for CSI-1006 (Table 1)."
    ),
    PAGE = list(
      description = "Postmenstrual (postconceptional) age",
      units = "months",
      type = "continuous",
      notes = "Screened in covariate plots as postconceptional age in weeks (Figs. S2-S3) but not retained; enters indirectly through GFRRhodin,FFM."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened in covariate plots (Figs. S2-S3) but not retained; cohort median 17.2 (10.0-38.8) kg/m^2 (Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in covariate plots (Fig. S4) but not retained; 46/107 (43.0%) female (Table 1)."
    ),
    RACE_BLACK = list(
      description = "Black race indicator",
      units = "(binary)",
      type = "binary",
      notes = "Race (White 71.0%, Black 22.4%, Other/unspecified 6.54%; Table 1) was screened in covariate plots (Fig. S4) but not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 107L,
    n_studies = 3L,
    n_observations = 518L,
    age_range = "0-17.0 years (0.285-935 weeks postnatal; Table 1)",
    age_median = "4.00 years (58.0 months; Table 1)",
    weight_range = "2.50-75.3 kg (Table 1)",
    weight_median = "18.5 kg (Table 1)",
    bmi_range = "10.0-38.8 kg/m^2 (median 17.2 kg/m^2; Table 1)",
    bsa_range = "0.180-1.95 m^2 (median 0.740 m^2; Table 1)",
    ga_range = "37.6-41.4 weeks (median 40.0 weeks; full-term infants only, not reported for CSI-1006; Table 1)",
    renal_function = "GFRRhodin,FFM median 52.3 (range 3.83-144) mL/min; all enrolled patients had normal renal function for age (Table 1, Discussion)",
    sex_female_pct = 43.0,
    race_ethnicity = c(White = 71.0, Black = 22.4, Other = 6.54),
    disease_state = paste(
      "Hospitalized and ambulatory pediatric patients with documented or presumed",
      "bacterial infections (or at risk for them, undergoing systemic antibiotic",
      "therapy) in phase 1 studies CSI-1006 and BPR-PIP-001, and hospitalized",
      "pediatric patients with hospital-acquired or community-acquired pneumonia",
      "(HAP/CAP) in phase 3 study BPR-PIP-002."
    ),
    dose_range = paste(
      "CSI-1006 (n=63, 3 mo to <18 yr): single IV dose over 2 h of 15 mg/kg (<6 yr),",
      "10 mg/kg (6 to <12 yr), or 7 mg/kg (12 to <18 yr), max 500 mg.",
      "BPR-PIP-001 (n=15, full-term neonates/infants <3 mo): single IV dose of",
      "7.5 mg/kg over 4 h.",
      "BPR-PIP-002 (n=29, 3 mo to <18 yr): q8h IV dosing for >=3 days of 20 mg/kg",
      "over 4 h (3 mo to <2 yr), 20 mg/kg over 2 h (2 to <6 yr), 15 mg/kg over 2 h",
      "(6 to <12 yr), or 10 mg/kg over 2 h (12 to <18 yr), max 500 mg."
    ),
    studies = "CSI-1006 (NCT01026636), BPR-PIP-001 (NCT02527681), BPR-PIP-002 (NCT03439124)",
    notes = paste(
      "Demographics from Rubino 2021 Table 1. Of 606 plasma samples from 112 patients,",
      "16 quantifiable samples (3 CWRES>3 outliers including 1 single-sample patient in",
      "CSI-1006; 13 samples from 4 excluded patients in BPR-PIP-002) and 72 nonquantifiable",
      "samples (53 BLQ, 19 missing) were excluded, leaving 518 total ceftobiprole plasma",
      "concentrations from 107 patients (median 5 samples/patient, range 1-6). Fit with",
      "NONMEM 7.4 (FOCE-I), qualified via PC-VPC and SIR."
    )
  )

  ini({
    # Structural PK parameters: Rubino 2021 Table 2, 'Final estimate' column.
    # Clearance is modeled purely as CL-GFRslope * GFRRhodin,FFM with nonrenal
    # clearance fixed to 0 (Results, Population pharmacokinetic modeling; Table 2
    # footnote b). Volume and intercompartmental clearance typical values apply
    # to a 70 kg reference individual (allometric scaling ref. 22).
    cov_crcl_cl <- 0.0548; label("Linear slope of clearance on Rhodin FFM GFR (L/h/(mL/min))") # Table 2: 'CL-GFRslope' = 0.0548 L/h/(mL/min) (4.93 %SEM; SIR median 0.0552)
    lvc <- log(16.1); label("Central volume of distribution V1 at 70 kg (L)") # Table 2: 'V1 intercept' = 16.1 L (6.14 %SEM; SIR median 16.0)
    lq <- log(0.545); label("Intercompartmental clearance Q1 to peripheral1 at 70 kg (L/h)") # Table 2: 'Q1' = 0.545 L/h (45.8 %SEM; SIR median 0.512)
    lvp <- log(49.5); label("First peripheral volume Vp1 at 70 kg (L)") # Table 2: 'Vp1' = 49.5 L (104 %SEM; SIR median 41.9)
    lq2 <- log(3.46); label("Intercompartmental clearance Q2 to peripheral2 at 70 kg (L/h)") # Table 2: 'Q2' = 3.46 L/h (13.4 %SEM; SIR median 3.58)
    lvp2 <- log(6.13); label("Second peripheral volume Vp2 at 70 kg (L)") # Table 2: 'Vp2' = 6.13 L (7.76 %SEM; SIR median 6.19)

    # Body-weight power scaling exponents: Rubino 2021 Table 2 and footnotes c-d.
    # V1, Vp1, and Vp2 share the fitted exponent 0.911 (cov_wt_vc_vp per registry
    # shared-volume convention); Q1 and Q2 share the fixed allometric exponent 0.75.
    cov_wt_vc_vp <- 0.911; label("Body-weight power scaling exponent shared across V1, Vp1, and Vp2 (unitless)") # Table 2: 'Vol scaling factor' = 0.911 (3.88 %SEM; SIR median 0.912)
    cov_wt_q_q2 <- fixed(0.75); label("Allometric body-weight exponent shared across Q1 and Q2 (unitless)") # Table 2 footnote c and Results: fixed to 0.75 per allometric scaling principles (ref. 22)

    # Inter-individual variability: Rubino 2021 Table 2 (exponential/log-normal,
    # diagonal; no IIV estimated on Q1, Vp1, Q2, or Vp2). Note the paper prints
    # sqrt(omega^2)*100 as %CV: sqrt(0.0547) = 23.4%, sqrt(0.0711) = 26.7%.
    etalcl ~ 0.0547 # Table 2: 'omega^2 CL' = 0.0547 (23.4 %CV; 19.4 %SEM; shrinkage 9.56%)
    etalvc ~ 0.0711 # Table 2: 'omega^2 V1' = 0.0711 (26.7 %CV; 58.4 %SEM; shrinkage 38.4%)

    # Residual variability: Rubino 2021 Table 2 (combined additive + proportional).
    # sigma^2 Proportional = 0.0701 (%CV 26.5; sqrt(0.0701) = 0.2648 -> 0.265).
    # sigma^2 Additive = 0.000156 (SD 0.0125 ug/mL) has blank %SEM and blank SIR
    # columns in Table 2, indicating it was held constant during estimation.
    propSd <- 0.265; label("Proportional residual error (fraction)") # Table 2: 'sigma^2 Proportional' = 0.0701 (%CV 26.5; 15.9 %SEM; SIR median 0.0715)
    addSd <- fixed(0.0125); label("Additive residual error (ug/mL)") # Table 2: 'sigma^2 Additive' = 0.000156 (SD 0.0125 ug/mL; %SEM and SIR columns blank)
  })

  model({
    # 1. Body-weight scaling factors referenced to 70 kg
    wt_ratio <- WT / 70
    allom_v <- wt_ratio^cov_wt_vc_vp
    allom_q <- wt_ratio^cov_wt_q_q2

    # 2. Individual PK parameters (Table 2 footnotes b-d)
    cl <- cov_crcl_cl * CRCL * exp(etalcl)
    vc <- exp(lvc + etalvc) * allom_v
    q <- exp(lq) * allom_q
    vp <- exp(lvp) * allom_v
    q2 <- exp(lq2) * allom_q
    vp2 <- exp(lvp2) * allom_v

    # 3. Three-compartment IV disposition micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. ODE system (zero-order IV infusion into central supplied via event table)
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1 + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 5. Total ceftobiprole plasma concentration (mg / L = ug/mL).
    # Free drug concentration for %fT>MIC calculations uses free fraction 0.84
    # (16% protein binding; Methods, Monte Carlo simulations) outside the model.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
