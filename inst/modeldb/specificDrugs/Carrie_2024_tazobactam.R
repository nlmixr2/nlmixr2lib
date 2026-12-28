Carrie_2024_tazobactam <- function() {
  description <- paste(
    "Two-compartment population PK model for unbound tazobactam in plasma and",
    "peritoneal fluid in critically ill surgical and trauma ICU adults with open",
    "abdomen and vacuum-assisted wound closure (OA/VAC) receiving continuous IV",
    "piperacillin-tazobactam (Carrie 2024). Models bidirectional exchange between",
    "central plasma (V1 = 23.248 L) and a peritoneal compartment (V2 = 5 L,",
    "Q = 20 L/h), renal/RRT elimination from plasma (Cl1 = 7.013 L/h in normal",
    "or augmented renal function, reduced on CRRT and in moderate renal",
    "impairment), and direct VAC-drainage elimination from the peritoneal",
    "compartment (Cl2 = 3.003 L/h). Includes exponential IIV on V1, Cl1, and Cl2,",
    "inter-occasion variability on Cl1, and separate proportional residual errors",
    "for plasma and peritoneal concentrations. Fit in Monolix 2024R1. The",
    "companion piperacillin model from the same paper is held pending author",
    "confirmation of the unprinted age-on-Cl1 covariate coefficient."
  )
  reference <- paste(
    "Carrie C, Butruille J, Maingault S, Lannou A, Dubuisson V, Petit L,",
    "Biais M, Breilh D. Pharmacokinetics of Piperacillin-Tazobactam in",
    "Critically Ill Patients with Open Abdomen and Vacuum-Assisted Wound",
    "Closure: Dosing Considerations Using Monte Carlo Simulation.",
    "Pharmaceutics. 2024;16(9):1191.",
    "doi:10.3390/pharmaceutics16091191. PMID 39339227. PMCID PMC11434833.",
    sep = " "
  )
  vignette <- "Carrie_2024_piperacillin_tazobactam"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Unbound (free) tazobactam amounts (mg) in plasma and peritoneal fluid
  # (Carrie 2024 Figure 2 and Section 2.1 ultrafiltration assay).
  compartmentData <- list(
    central = list(
      analyte = "tazobactam",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peritoneum = list(
      analyte = "tazobactam",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy (CRRT) status indicator (1 = on CRRT, Group B; 0 = not on CRRT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function or augmented renal clearance, Groups A + D combined: CLCR > 60 mL/min without CRRT)",
      notes = paste(
        "Time-fixed per patient at T1. Corresponds to renal category B ('Need for",
        "CRRT', 12 of 45 patients, 27%, Table 2). Mutually exclusive with",
        "RENALIMP_MOD (Group C): set RRT_CRRT_STATUS = 1 and RENALIMP_MOD = 0 for",
        "CRRT patients, and both to 0 for reference Groups A + D (normal renal",
        "function 60 < CLCR <= 150 mL/min or augmented renal clearance CLCR > 150",
        "mL/min). Enters Equation 2 additively on log(Cl1) with beta = -5.602",
        "(Table 3), reducing central clearance Cl1 to ~0.37% of reference so that",
        "overall steady-state elimination is governed primarily by the peritoneal",
        "VAC-drainage pathway."
      ),
      source_name = "cl_cat[cat=B]"
    ),
    RENALIMP_MOD = list(
      description = "Moderate renal impairment indicator (1 = 30 < 24 h measured urinary CLCR <= 60 mL/min, Group C; 0 = otherwise)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function or augmented renal clearance, Groups A + D combined: CLCR > 60 mL/min without CRRT)",
      notes = paste(
        "Time-fixed per patient at T1. Corresponds to renal category C ('Moderate",
        "renal impairment (30 < CLCR <= 60 mL/min)', 8 of 45 patients, 18%, Table",
        "2). Patients with severe renal impairment (CLCR < 30 mL/min) without CRRT",
        "were excluded from the study (Section 2.1). Mutually exclusive with",
        "RRT_CRRT_STATUS (Group B): set RENALIMP_MOD = 1 and RRT_CRRT_STATUS = 0",
        "for moderate renal impairment. Enters Equation 2 additively on log(Cl1)",
        "with beta = -2.303 (Table 3), reducing central clearance Cl1 by ~90%."
      ),
      source_name = "cl_cat[cat=C]"
    ),
    OCC = list(
      description = "Integer-valued occasion indicator for inter-occasion variability on central clearance Cl1",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Carrie 2024 Equation 2 and Table 3 report inter-occasion variability",
        "eta_{occ,Cl1} ~ N(0, gamma_{Cl1}^2) with gamma_{Cl1} = 0.967 (variance",
        "0.935089) across sampling/dosing occasions without fixing an occasion",
        "count (two planned sampling periods T0 and T1 separated by a median 48 h",
        "[IQR 48-72], with daily 24 h dosing intervals over a median 4-day [IQR",
        "3-8] OA/VAC course, Table 2). Four occasions (OCC = 1..4) are encoded",
        "with occasions 2-4 fixed equal to the occasion-1 variance. Records with",
        "OCC outside 1..4 carry no IOV. Pass OCC = 1 for a single-occasion",
        "steady-state Monte Carlo simulation (reproducing Figure 3B)."
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = paste(
        "Collected at T0 (median 66 years, IQR 57-72, Table 2) and screened for",
        "tazobactam; retained only in the companion piperacillin model, not in",
        "the final tazobactam model (Equation 2, Table 3, Discussion)."
      )
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      notes = paste(
        "Collected at T0 (median 83 kg, IQR 71-92, Table 2) and screened for",
        "tazobactam; retained only in the companion piperacillin model, not in",
        "the final tazobactam model (Equation 2, Table 3, Discussion)."
      )
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Collected at T0 (median 28 kg/m^2, IQR 25-30, Table 2) and screened; not retained in the final tazobactam model (Section 2.2, Table 3)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Collected at T0 (9 female / 36 male, 20% female, Table 2) and screened; not retained in the final tazobactam model (Section 2.2, Table 3)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Collected at T1 (median 25 g/L, IQR 20-28, Table 2) and screened; not retained in the final tazobactam model (Section 2.2, Table 3)."
    ),
    SOFA = list(
      description = "Modified SOFA score (without neurologic and renal components)",
      units = "(score)",
      type = "continuous",
      notes = "Collected at T1 (median 3, IQR 3-7, Table 2) and screened; not retained in the final tazobactam model (Section 2.2, Table 3)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 45L,
    n_studies = 1L,
    age_median = "66 years (IQR 57-72)",
    weight_median = "83 kg total body weight (IQR 71-92); 79 kg adjusted body weight (IQR 69-87)",
    sex_female_pct = 20,
    race_ethnicity = "Not reported (single-center French surgical/trauma ICU cohort).",
    disease_state = paste(
      "Critically ill surgical and trauma ICU adults treated with open abdomen",
      "and vacuum-assisted wound closure (OA/VAC) for suspected or documented",
      "intra-abdominal infection: primary peritonitis 11 (24%), secondary",
      "peritonitis 11 (24%), acute mesenteric ischemia 10 (22%), prosthetic",
      "vascular graft infection 9 (20%), other 4 (9%). SAPS 2 at ICU admission",
      "median 52 (IQR 39-71); Charlson comorbidity index median 4 (IQR 3-5);",
      "modified SOFA at T1 median 3 (IQR 3-7); serum albumin median 25 g/L",
      "(IQR 20-28); OA/VAC duration median 4 days (IQR 3-8)."
    ),
    renal_function = paste(
      "Measured 24 h urinary creatinine clearance or CRRT at T1 (Table 2):",
      "Group A normal renal function (60 < CLCR <= 150 mL/min) 22 (49%),",
      "Group B need for CRRT 12 (27%), Group C moderate renal impairment",
      "(30 < CLCR <= 60 mL/min) 8 (18%), Group D augmented renal clearance",
      "(CLCR > 150 mL/min) 3 (7%). Patients with severe renal failure",
      "(CLCR < 30 mL/min) without CRRT indication were excluded."
    ),
    dose_range = paste(
      "Continuous IV piperacillin-tazobactam (12 h infusions, 2 infusions/day)",
      "after a 30 min loading dose of 0.5 g tazobactam (with 4 g piperacillin):",
      "1.5 g/day tazobactam in moderate renal impairment, 2.0 g/day in normal",
      "renal function or CRRT, and 2.5 g/day in augmented renal clearance."
    ),
    regions = "France (Surgical and Trauma ICU, Hopital Pellegrin, CHU Bordeaux).",
    notes = paste(
      "Prospective single-center observational study (July 2021 - November 2022;",
      "45 analyzed patients in Table 2; one additional patient excluded for",
      "protocol non-conformity per Section 3.1). Unbound plasma and peritoneal",
      "fluid tazobactam concentrations measured by HPLC-UV after 30 kDa",
      "ultrafiltration (LLOQ 1.5 mg/L) at T0 (30 min post-loading dose, plus",
      "pre-loading trough if already on PTZ) and T1 (first surgical revision,",
      "median 48 h [IQR 48-72] after PTZ start). Screened covariates not in",
      "covariatesDataExcluded also included SAPS 2, daily VAC fluid volume,",
      "reason for OA/VAC, and type of IAI (none improved fit). Modeled in",
      "Monolix 2024R1 with 1000-replicate Rsmlx bootstrap; baseline",
      "demographics in Table 2, observed NCA in Table 1, final parameters in",
      "Table 3, model selection in Supplementary Table S1."
    )
  )

  ini({
    # Structural parameters -- Carrie 2024 Table 3 (p. 8) and Equation 2 (p. 8).
    # V1pop estimated by MAP with N(20, 5^2) prior; Cl1pop and Cl2pop by MLE;
    # V2pop and Qpop held constant at 5 L and 20 L/h (Section 2.3 p. 8, Table 3 SE '/').
    lvc <- log(23.248); label("Central volume of distribution V1 (L)") # Table 3: V1pop = 23.248 L (SE 2.789, RSE 12%)
    lv_peritoneum <- fixed(log(5)); label("Peritoneal compartment volume V2 (L)") # Table 3: V2pop = 5 L (SE '/'); Section 2.3 p. 8
    lq_peritoneum <- fixed(log(20)); label("Plasma-to-peritoneum intercompartmental clearance Q (L/h)") # Table 3: Qpop = 20 L/h (SE '/'); Section 2.3 p. 8
    lcl <- log(7.013); label("Central clearance Cl1 for reference normal or augmented renal function (L/h)") # Table 3: Cl1pop = 7.013 L/h (SE 2.594, RSE 37%)
    lcl_peritoneum <- log(3.003); label("Peritoneal VAC-drainage clearance Cl2 (L/h)") # Table 3: Cl2pop = 3.003 L/h (SE 0.360, RSE 12%)

    # Covariate effects on log(Cl1) -- Carrie 2024 Table 3 and Equation 2 (p. 8).
    # Reference category is Groups A + D combined (beta_{Cl1, Cl cat = A} = 0).
    cov_crrt_cl <- -5.602; label("Log-scale effect of CRRT on central clearance Cl1 (unitless)") # Table 3: beta_{Cl1, Cl cat = B} = -5.602 (SE 3.529, RSE 63%)
    cov_renalimp_mod_cl <- -2.303; label("Log-scale effect of moderate renal impairment on central clearance Cl1 (unitless)") # Table 3: beta_{Cl1, Cl cat = C} = -2.303 (SE 0.667, RSE 29%)

    # Inter-individual variability -- Monolix reports SD (omega) on natural-log
    # scale (Equation 2: eta ~ N(0, omega^2)); nlmixr2 takes variance omega^2.
    # No random effects on V2 or Q; no covariance estimated (Section 2.3 p. 8).
    etalvc ~ 0.123201 # Table 3: omega_V1 = 0.351 (SE 0.119, RSE 34%); variance 0.351^2 = 0.123201
    etalcl ~ 0.323761 # Table 3: omega_Cl1 = 0.569 (SE 0.500, RSE 88%); variance 0.569^2 = 0.323761
    etalcl_peritoneum ~ 0.059049 # Table 3: omega_Cl2 = 0.243 (SE 0.123, RSE 51%); variance 0.243^2 = 0.059049

    # Inter-occasion variability on log(Cl1) -- Monolix reports SD gamma_Cl1
    # (Equation 2: eta_{occ,Cl1} ~ N(0, gamma_Cl1^2)); variance 0.967^2 = 0.935089.
    # Occasions 2-4 share the occasion-1 variance (SAME-equivalent).
    etaiov_cl_1 ~ 0.935089 # Table 3: gamma_Cl1 = 0.967 (SE 0.348, RSE 36%); variance 0.967^2 = 0.935089
    etaiov_cl_2 ~ fixed(0.935089) # Table 3: shared IOV variance on Cl1 across occasions
    etaiov_cl_3 ~ fixed(0.935089) # Table 3: shared IOV variance on Cl1 across occasions
    etaiov_cl_4 ~ fixed(0.935089) # Table 3: shared IOV variance on Cl1 across occasions

    # Proportional residual variability -- Carrie 2024 Table 3 (p. 8).
    propSd <- 0.371; label("Proportional residual error, plasma concentration C1 (fraction)") # Table 3: b_C1 = 0.371 (SE 0.063, RSE 17%)
    propSd_Cperitoneum <- 0.372; label("Proportional residual error, peritoneal fluid concentration C2 (fraction)") # Table 3: b_C2 = 0.372 (SE 0.048, RSE 13%)
  })

  model({
    # Occasion indicators multiplexing the shared-variance IOV etas on log(Cl1).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2 + oc3 * etaiov_cl_3 + oc4 * etaiov_cl_4

    # Individual PK parameters (Equation 2, p. 8)
    vc <- exp(lvc + etalvc)
    v_peritoneum <- exp(lv_peritoneum)
    q_peritoneum <- exp(lq_peritoneum)
    cl <- exp(
      lcl +
        cov_crrt_cl * RRT_CRRT_STATUS +
        cov_renalimp_mod_cl * RENALIMP_MOD +
        etalcl +
        iov_cl
    )
    cl_peritoneum <- exp(lcl_peritoneum + etalcl_peritoneum)

    # Micro-constants (Figure 2, p. 5)
    kel <- cl / vc
    k12 <- q_peritoneum / vc
    k21 <- q_peritoneum / v_peritoneum
    kel_peritoneum <- cl_peritoneum / v_peritoneum

    # Two-compartment ODE system: renal/RRT clearance from plasma and direct
    # VAC-drainage clearance from the peritoneal compartment (Figure 2, p. 5).
    d/dt(central) <- -(kel + k12) * central + k21 * peritoneum
    d/dt(peritoneum) <- k12 * central - (k21 + kel_peritoneum) * peritoneum

    # Unbound concentrations in plasma (C1) and peritoneal fluid (C2), mg/L
    Cc <- central / vc
    Cperitoneum <- peritoneum / v_peritoneum

    Cc ~ prop(propSd)
    Cperitoneum ~ prop(propSd_Cperitoneum)
  })
}
