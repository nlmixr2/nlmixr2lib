Dupont_2025_amikacin_tbw <- function() {
  description <- "Two-compartment population PK model for intravenous amikacin (30-minute infusion) in critically ill adults receiving renal replacement therapy (RRT) in 18 French ICUs (AMIDIAL-ICU, Dupont 2025), total-body-weight variant (the paper's model 1). Total clearance is the residual clearance plus a dialytic clearance that is switched on only while a dialysis session is running; the dialytic clearance is lower under a continuous modality and in patients with a history of chronic kidney disease, and total body weight scales the central volume as a power function. Monolix combined additive + proportional residual error."
  reference <- "Dupont V, Mourvillier B, Barbe C, Legros V, Jozwiak M, Merdji H, Dupuis C, Winiszewski H, Marchalot A, Lacave G, Neuville M, Sagnier A, Barbier F, Thivilier C, Ruiz S, Smonig R, Rosman J, Argaud L, Grange S, Sarton B, Chillet P, Voiriot G, Kanagaratnam L, Djerada Z. Amikacin use in critically ill patients requiring renal replacement therapy: the AMIDIAL-ICU study. Ann Intensive Care. 2025;15:42. doi:10.1186/s13613-025-01461-z. PMC11937451."
  vignette <- "Dupont_2025_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amikacin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "The paper's TBW ('logtweight' in Supplemental Table 3). Enters the central volume as the centred power form V1 = V1_pop * (TBW / 84.97)^0.71 (Results, model 1 equation: log(V1_i) = log(V1_pop) + 0.71 * log(TBW / 84.97) + eta_V1). Time-fixed at the amikacin injection. The cohort's weight is not tabulated (BMI 30 (25-33) kg/m^2, Table 1); the reference 84.97 kg is presumably the cohort median and the PTA simulations used a TBW distribution with median 84.1 kg (Methods).",
      source_name = "TBW"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Intermittent-dialysis-session-running indicator (1 while an intermittent RRT session is running, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no intermittent session running)",
      notes = "Time-varying within subject. Together with RRT_CRRT_ACTIVE it encodes the paper's 'if/else' clearance: total clearance is the residual clearance when dialysis is off and residual plus dialytic clearance while dialysis is ongoing, 'allow[ing] to consider both the dialysis event and its real-time duration' (Methods, covariate screening). Set to 1 during an intermittent session (median duration 4.5 (4-7) h, Supplemental Table 2) and 0 otherwise; RRT_HEMODIAL_ACTIVE and RRT_CRRT_ACTIVE must not both be 1 at the same time. 34 of 111 patients received intermittent RRT.",
      source_name = "dialysis ongoing (intermittent modality)"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Continuous-RRT-running indicator (1 while continuous RRT is running, 0 otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no continuous RRT running)",
      notes = "Time-varying within subject. Gates the dialytic clearance on, as RRT_HEMODIAL_ACTIVE does, and ALSO carries the paper's 'Continuous RRT modality = Yes' covariate on the dialytic clearance (beta = -0.89): the modality effect is only ever expressed while dialysis is running, so applying it through the continuous-running gate reproduces log(Cld_i) = log(Cld_pop) - 0.89 * [continuous] exactly for a patient treated with one modality. The paper's modality covariate is subject-level; a patient switched between modalities is outside what the source describes. Modalities were CVVH (60%), CVVHDF (25.7%) and CVVHD (14.3%), median duration 49 (24-67) h (Supplemental Table 2). 77 of 111 patients received continuous RRT.",
      source_name = "dialysis ongoing; 'Continous RRT modality'"
    ),
    DIS_CHRONIC_KIDNEY_DISEASE = list(
      description = "History of chronic kidney disease (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no history of chronic kidney disease)",
      notes = "Defined in the paper as a baseline eGFR < 60 mL/min/1.73 m^2 by CKD-EPI (Methods, data collection). Time-fixed. Lowers the dialytic clearance (beta = -0.68 on log Cld). 43 of 111 patients (38.7%), of whom 12 had end-stage renal disease (Table 1). Not DIS_RENAL: every patient in this cohort had current kidney injury requiring RRT, so a pooled renal-disease flag would be 1 for all of them.",
      source_name = "CKD"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 111L,
    n_studies = 1L,
    n_observations = 190L,
    age_median = "66 (56-73) years (median (IQR), Table 1)",
    weight_median = "Not tabulated; BMI 30 (25-33) kg/m^2 (Table 1). Volume covariate centred at 84.97 kg.",
    sex_female_pct = 30.6,
    race_ethnicity = "Not reported (French multicentre cohort)",
    disease_state = "Critically ill adults in the ICU receiving amikacin while on renal replacement therapy (ongoing at the first dose or started within 24 h of it). SAPS II 61 (49-73), SOFA 12 (10-15); vasopressors 89.2%, mechanical ventilation 81.2%, ECLS 9.9%. Gram-negative bacilli predominated (E. coli, K. pneumoniae, P. aeruginosa); bacteremia in 35.1%.",
    renal_function = "All on RRT: continuous 77 (69.4%; CVVH 60%, CVVHDF 25.7%, CVVHD 14.3%), intermittent 34. RRT indication AKI in 91.9%. History of CKD (eGFR < 60 mL/min/1.73 m^2) 43 (38.7%), ESRD 12 (10.8%). RRT running at the injection in 41 (36.9%), started within 24 h after it in 70 (63.1%) (Table 1, Supplemental Table 2).",
    dose_range = "Single loading dose 2.25 (2-2.5) g, 27 (25-30) mg/kg, as a 30-minute intravenous infusion; 15 patients (13.5%) received more than one dose (Table 2).",
    regions = "France (18 hospitals: 11 university, 7 non-teaching)",
    notes = "Prospective observational AMIDIAL-ICU study, April 2020 - January 2022, NCT04322019. 190 plasma concentrations; 85 patients had complete RRT timing data. Cmax measured in 53 patients at 60 (60-75) min after the injection, Cmin in 76 at 24 (23-28) h (Table 2). Fitted with Monolix 2023R1 (SAEM); 1,000-sample bootstrap. This file is model 1 (total body weight on V1, Supplemental Table 3); Dupont_2025_amikacin_abw is model 2 (adjusted body weight)."
  )

  ini({
    lcl <- log(0.68)
    label("Residual (non-dialytic) clearance (L/h)") # Dupont 2025 Supplemental Table 3: Cl_pop = 0.68 (RSE 23.08%)
    lcl_dialysis <- log(1.68)
    label("Dialytic clearance, intermittent modality, no CKD history (L/h)") # Dupont 2025 Supplemental Table 3: Cld_pop = 1.68 (RSE 18.97%)
    lvc <- log(22.6)
    label("Central volume at TBW = 84.97 kg (L)") # Dupont 2025 Supplemental Table 3: V1_pop = 22.6 (RSE 8.44%)
    lq <- log(1.46)
    label("Intercompartmental clearance (L/h)") # Dupont 2025 Supplemental Table 3: Q_pop = 1.46 (RSE 46.9%)
    lvp <- log(22.98)
    label("Peripheral volume (L)") # Dupont 2025 Supplemental Table 3: V2_pop = 22.98 (RSE 25.03%)

    cov_rrt_crrt_active_cl_dialysis <- -0.89
    label("Log-scale effect of continuous RRT modality on dialytic clearance (unitless)") # Dupont 2025 Supplemental Table 3: 'beta_Cld_Continous RRT modality=Yes' = -0.89 (RSE 36.83%); Results equation 1
    cov_dis_chronic_kidney_disease_cl_dialysis <- -0.68
    label("Log-scale effect of CKD history on dialytic clearance (unitless)") # Dupont 2025 Supplemental Table 3: 'beta_Cld_CKD=Yes' = -0.68 (RSE 40.46%); Results equation 1
    cov_wt_vc <- 0.71
    label("Power exponent of TBW/84.97 on central volume (unitless)") # Dupont 2025 Supplemental Table 3: beta_V1_logtweight = 0.71 (RSE 32.2%); Results equation 2

    # Monolix omega is the SD of the log-normal random effect; variance = omega^2.
    etalcl ~ 0.7921 # Dupont 2025 Supplemental Table 3: omega_Cl = 0.89 (RSE 15.77%); 0.89^2
    etalcl_dialysis ~ 0.1369 # Dupont 2025 Supplemental Table 3: omega_Cld = 0.37 (RSE 34.07%); 0.37^2
    etalvc ~ 0.1024 # Dupont 2025 Supplemental Table 3: omega_V1 = 0.32 (RSE 17.12%); 0.32^2
    etalq ~ 0.5776 # Dupont 2025 Supplemental Table 3: omega_Q = 0.76 (RSE 36.39%); 0.76^2
    etalvp ~ 0.6241 # Dupont 2025 Supplemental Table 3: omega_V2 = 0.79 (RSE 21.7%); 0.79^2

    addSd <- 0.25
    label("Additive residual error (mg/L)") # Dupont 2025 Supplemental Table 3: a = 0.25 (RSE 33.9%)
    propSd <- 0.16
    label("Proportional residual error (fraction)") # Dupont 2025 Supplemental Table 3: b = 0.16 (RSE 15.8%)
  })

  model({
    # Dialytic clearance, Results equation 1 / Supplemental Table 3 footnote:
    # log(Cld) = log(Cld_pop) + beta_CKD * [CKD] + beta_cont * [continuous] + eta_Cld.
    # Typical values: 1.68 L/h intermittent / no CKD, 0.85 intermittent / CKD,
    # 0.69 continuous / no CKD and 0.35 continuous / CKD (Results text).
    cl_dialysis <- exp(lcl_dialysis + cov_rrt_crrt_active_cl_dialysis * RRT_CRRT_ACTIVE +
      cov_dis_chronic_kidney_disease_cl_dialysis * DIS_CHRONIC_KIDNEY_DISEASE + etalcl_dialysis)
    # 'if/else' total clearance (Methods): residual clearance, plus the
    # dialytic clearance only while a session is running. The gated total is
    # written into cl itself (see RRT_HEMODIAL_ACTIVE in data-raw/registers/covariates/).
    cl <- exp(lcl + etalcl) + (RRT_HEMODIAL_ACTIVE + RRT_CRRT_ACTIVE) * cl_dialysis
    # Results equation 2: log(V1) = log(V1_pop) + 0.71 * log(TBW / 84.97) + eta_V1.
    vc <- exp(lvc + cov_wt_vc * log(WT / 84.97) + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    # Supplemental Table 3 reports 'a' and 'b'; Monolix's combined1 form
    # (SD = a + b * f) is encoded, the Monolix default combined model.
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
