Tikiso_2023_linezolid <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous linezolid in 18",
    "critically ill adults on continuous renal replacement therapy (CVVHD or",
    "post-dilution CVVH), 9 of them with acute-on-chronic liver failure",
    "(ACLF) (Tikiso 2023). Built on the integrated dialysis pharmacometric",
    "(IDP) model of Broeker 2020: pre-filter serum, post-filter serum and",
    "effluent concentrations are fitted simultaneously. Elimination from the",
    "central compartment is the sum of body clearance (6.17 L/h, 78.7% lower",
    "in ACLF) and an estimated RRT clearance (1.65 L/h). The post-filter",
    "concentration follows from the filter mass balance on the adjusted",
    "(plasma) blood flow, corrected for fluid removed across the filter, and",
    "the effluent concentration is the RRT clearance times the pre-filter",
    "concentration divided by the effluent flow. Between-subject variability",
    "on body clearance, central and peripheral volume and RRT clearance, and",
    "between-occasion variability on body clearance, central and peripheral",
    "volume; one proportional residual error per matrix."
  )
  reference <- paste(
    "Tikiso T, Fuhrmann V, Konig C, Jarczak D, Iwersen-Bergmann S, Kluge S,",
    "Wicha SG, Grensemann J. Acute-on-chronic liver failure alters linezolid",
    "pharmacokinetics in critically ill patients with continuous hemodialysis:",
    "an observational study. Ann Intensive Care. 2023;13:83.",
    "doi:10.1186/s13613-023-01184-z.",
    "Structural framework: Broeker A, Vossen MG, Thalhammer F, Wallis SC,",
    "Lipman J, Roberts JA, Wicha SG. An integrated dialysis pharmacometric",
    "(IDP) model to evaluate the pharmacokinetics in patients undergoing renal",
    "replacement therapy. Pharm Res. 2020;37(6):96.",
    "doi:10.1007/s11095-020-02832-w"
  )
  vignette <- "Tikiso_2023_linezolid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "linezolid", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    DIS_ACUTE_ON_CHRONIC_LIVER_FAILURE = list(
      description = "Acute-on-chronic liver failure indicator (1 = ACLF, 0 = no liver failure)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      source_name = "ACLF (paper groups 'ACLF' vs 'NLF')",
      notes = paste(
        "ACLF defined by the Chronic Liver Failure (CLIF) consortium criteria, on a",
        "background of liver cirrhosis (Tikiso 2023 Methods, Setting and population).",
        "Reduces body clearance multiplicatively by (1 - 0.787) (Table 2 'Change in",
        "body clearance for patients with liver disease (%)' = -78.7), giving 1.31 L/h",
        "against the 1.32 L/h quoted in the Results. Time-fixed per subject."
      )
    ),
    BFR = list(
      description = "Blood flow rate through the extracorporeal circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      source_name = "Qblood",
      notes = paste(
        "Enters only the post-filter observable, through the adjusted blood flow",
        "Qblood,adj = Qblood * (1 - Hct + Hct * C_RBC/C_pre) (Tikiso 2023 equation 2).",
        "Converted to L/h inside model() (x 0.06). Table 1: CVVHD median 100 (NLF) and",
        "120 (ACLF) mL/min, CVVH 200 mL/min. Time-varying in the source data."
      )
    ),
    DFR = list(
      description = "Dialysate flow rate through the extracorporeal circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      source_name = "Qdial",
      notes = paste(
        "Canonical column is mL/min; the paper reports mL/h (Table 1: CVVHD median",
        "2000 (NLF) and 2400 (ACLF) mL/h), so divide by 60 on ingestion. Set to 0 for",
        "CVVH. Used only to separate the fluid-removal flow from the total effluent",
        "flow for the post-filter correction (Tikiso 2023 equations 3 and 5):",
        "Q_FRR = RRT_CRRT_EFFLUENT_FLOW - 60 * DFR."
      )
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "Total effluent flow rate of the continuous RRT circuit",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      source_name = "Qeffl. = Qdial + QFRR",
      notes = paste(
        "Tikiso 2023 equation 5: Qeffl = Qdial + QFRR. For CVVHD this is dialysate",
        "flow plus net ultrafiltration; for post-dilution CVVH it is everything",
        "filtered across the membrane (replacement fluid plus net ultrafiltration),",
        "which matches the IDP framework code's Qeff = QDIAL + QFRR + QUFPRE + QUFPOST.",
        "Denominator of the effluent observable; converted to L/h inside model()."
      )
    ),
    HCT = list(
      description = "Hematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      source_name = "Hct",
      notes = paste(
        "Enters only the post-filter observable, through Qblood,adj (Tikiso 2023",
        "equation 2). Not reported in Tikiso 2023; the IDP framework (Broeker 2020)",
        "treats it as a data item and assumes 0.3 (30%) when unmeasured, which is",
        "the value used in the validation vignette. Canonical column is percent;",
        "model() divides by 100."
      )
    ),
    OCC = list(
      description = "Occasion index for between-occasion variability",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      source_name = "OCC",
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_<param> ~ ... | OCC'. Tikiso 2023",
        "reports BOV on body clearance, central volume and peripheral volume but does",
        "not define the occasion. Sampling covered the first monitored 12-h dosing",
        "interval (T0-T12), day 2 (T24, T25) and day 3 (T48, T49); the validation",
        "vignette uses one occasion per day. rxode2 draws the occasion effect per",
        "subject and occasion only when at least one subject has two or more OCC",
        "levels; give a one-occasion table an extra evid = 2 record with a second level."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 18,
    n_studies = 1,
    age_range = "mean (SD) 61 (14) years; NLF 69 (8), ACLF 52 (13)",
    weight_range = "mean (SD) 87 (13) kg; NLF 88 (15), ACLF 87 (11)",
    sex_female_pct = 33,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Critically ill adults receiving linezolid for a clinical indication while on",
      "continuous renal replacement therapy; 9 with acute-on-chronic liver failure due",
      "to cirrhosis (CLIF consortium definition; MELD 31 (SD 7), CLIF-SOFA 15 (4)) and",
      "9 without liver failure. APACHE II 29 (10), SAPS II 54 (14)."
    ),
    dose_range = paste(
      "Linezolid 600 mg every 12 h as a 30-min intravenous infusion via a central",
      "venous line. Patients were already on therapy: T0 is the pre-dose sample of the",
      "first monitored infusion, followed by 1, 2, 4, 6, 8 and 12 h, and pre-dose and",
      "30 min after the end of infusion at 24 h and 48 h."
    ),
    regions = "University Medical Center Hamburg-Eppendorf, Germany (single centre).",
    renal_function = paste(
      "All patients on continuous RRT with a 1.8 m2 Ultraflux AV1000S filter: CVVHD",
      "(8 NLF, 5 ACLF; regional citrate anticoagulation; blood flow median 100 and",
      "120 mL/min, dialysate 2000 and 2400 mL/h, ultrafiltration 150 and 150 mL/h) or",
      "post-dilution CVVH (1 NLF, 4 ACLF; blood flow 200 mL/min, replacement fluid",
      "2000 mL/h). Target dialysate or replacement dose 30 mL/kg/h."
    ),
    notes = paste(
      "Demographics from Tikiso 2023 Table 1 (mean (SD) or median (range); RRT flow",
      "rates at T0). 12 of 18 male (NLF 5/9, ACLF 7/9). 334 serum concentrations (167",
      "pre-filter, 167 post-filter) and 120 effluent concentrations, assayed by",
      "HPLC-DAD (calibration 0.8-40 mg/L). NONMEM 7.4, FOCE-I. Mean concentrations per",
      "group and time point are in Additional file 1, Table S1."
    )
  )

  ini({
    lcl <- log(6.17); label("Body (non-RRT) clearance, no liver failure (L/h)") # Table 2 'Body clearance (L/h)' = 6.17
    lvc <- log(27.5); label("Central volume of distribution (L)") # Table 2 'Central volume of distribution (L)' = 27.5
    lcl_hemodialysis <- log(1.65); label("RRT (continuous hemodialysis / hemofiltration) clearance (L/h)") # Table 2 'RRT clearance (L/h)' = 1.65
    lq <- log(9.58); label("Inter-compartmental clearance (L/h)") # Table 2 'Inter-compartmental clearance (L/h)' = 9.58
    lvp <- log(43.7); label("Peripheral volume of distribution (L)") # Table 2 'Peripheral volume of distribution (L)' = 43.7

    cov_dis_aclf_cl <- -0.787; label("Fractional change in body clearance with ACLF (unitless)") # Table 2 'Change in body clearance for patients with liver disease (%)' = -78.7

    # Red-cell to serum concentration ratio C_RBC/C_pre in the adjusted blood
    # flow (Tikiso 2023 equation 2). Not reported by Tikiso 2023; value from the
    # IDP framework control stream (Broeker 2020 supplementary file 1,
    # 'RBC=0 ; Red blood cell ratio (C(RBC)/C(Plasma))'). Affects only Cpostfilter.
    kp_rbc <- fixed(0); label("Red-cell to serum linezolid concentration ratio (unitless)") # Broeker 2020 supplement 1 $PK 'RBC=0'; not printed in Tikiso 2023

    # BSV, omega^2 = log(1 + CV^2) from Table 2 % CV
    etalcl ~ 0.013366 # Table 2 body clearance BSV 11.6 %CV: log(1 + 0.116^2)
    etalvc ~ 0.16966 # Table 2 central volume BSV 43.0 %CV: log(1 + 0.430^2)
    etalcl_hemodialysis ~ 0.10818 # Table 2 RRT clearance BSV 33.8 %CV: log(1 + 0.338^2)
    etalvp ~ 0.74213 # Table 2 peripheral volume BSV 104.9 %CV: log(1 + 1.049^2)

    # BOV, omega^2 = log(1 + CV^2) from Table 2 % CV (literals: see covariateData$OCC)
    etaiov_lcl ~ 0.31013 | OCC # Table 2 body clearance BOV 60.3 %CV: log(1 + 0.603^2)
    etaiov_lvc ~ 0.0043465 | OCC # Table 2 central volume BOV 6.60 %CV: log(1 + 0.066^2)
    etaiov_lvp ~ 0.81984 | OCC # Table 2 peripheral volume BOV 112.7 %CV: log(1 + 1.127^2)

    propSd <- 0.120; label("Proportional residual SD, pre-filter serum (fraction)") # Table 2 'Pre-filter proportional error (%)' = 12.0
    propSd_Cpostfilter <- 0.149; label("Proportional residual SD, post-filter serum (fraction)") # Table 2 'Post-filter proportional error (%)' = 14.9
    propSd_Ceffluent <- 0.229; label("Proportional residual SD, effluent (fraction)") # Table 2 'Dialysate proportional error (%)' = 22.9
  })
  model({
    # Individual parameters (Table 2). ACLF enters body clearance as a
    # fractional change, CL = theta_CL * (1 + theta_ACLF * ACLF).
    cl <- exp(lcl + etalcl + etaiov_lcl) * (1 + cov_dis_aclf_cl * DIS_ACUTE_ON_CHRONIC_LIVER_FAILURE)
    vc <- exp(lvc + etalvc + etaiov_lvc)
    vp <- exp(lvp + etalvp + etaiov_lvp)
    q <- exp(lq)
    cl_hemodialysis <- exp(lcl_hemodialysis + etalcl_hemodialysis)

    kel <- (cl + cl_hemodialysis) / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Pre-filter (systemic) serum concentration.
    Cc <- central / vc

    # Circuit flows in L/h. Q_FRR is the fluid removed across the filter that
    # is not spent dialysate (equation 5: Qeffl = Qdial + QFRR). Floors only
    # guard division by zero for a record off the circuit.
    q_effluent <- max(RRT_CRRT_EFFLUENT_FLOW / 1000, 0.001)
    q_frr <- (RRT_CRRT_EFFLUENT_FLOW - 60 * DFR) / 1000
    q_blood_adj <- max(BFR * 0.06 * (1 - HCT / 100 + HCT / 100 * kp_rbc), 0.001)

    # Post-filter concentration: equation 1 (CL_RRT = Qblood,adj * (Cpre -
    # Cpost,corr) / Cpre) solved for Cpost,corr, then equation 3 (Cpost,corr =
    # Cpost,meas * (Qblood,adj - QFRR) / Qblood,adj) inverted for the measured
    # post-filter concentration, sampled before replacement fluid is added.
    Cpostfilter <- Cc * (q_blood_adj - cl_hemodialysis) / max(q_blood_adj - q_frr, 0.001)

    # Effluent concentration: equation 4, CL_RRT = Qeffl * Ceffl / Cpre.
    Ceffluent <- cl_hemodialysis * Cc / q_effluent

    Cc ~ prop(propSd)
    Cpostfilter ~ prop(propSd_Cpostfilter)
    Ceffluent ~ prop(propSd_Ceffluent)
  })
}
