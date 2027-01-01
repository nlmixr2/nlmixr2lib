Wang_2021_meropenem <- function() {
  description <- paste(
    "One-compartment population PK model with a post-CRRT return-limb",
    "compartment for intravenous meropenem in septic children receiving",
    "extracorporeal life support (VA-ECMO and/or CVVHDF) (Wang 2021).",
    "Allometric body weight scaling (reference 12 kg, fixed exponents 0.75",
    "on clearance and 1 on central volume), linear Schwartz estimated",
    "creatinine clearance effect on non-CRRT clearance (centred at 150",
    "mL/min/1.73 m^2), and additive CRRT clearance equal to the sieving",
    "coefficient times a fixed weight-normalised effluent flow (0.045",
    "L/h/kg x WT) active during CRRT. Separate log-scale residual errors",
    "on plasma and post-CRRT concentrations."
  )
  reference <- paste(
    "Wang Y, Chen W, Huang Y, Wang G, Li Z, Yan G, Chen C, Lu G.",
    "Optimized Dosing Regimens of Meropenem in Septic Children Receiving",
    "Extracorporeal Life Support.",
    "Front Pharmacol. 2021;12:699191.",
    "doi:10.3389/fphar.2021.699191",
    sep = " "
  )
  vignette <- "Wang_2021_meropenem"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE),
    circuit_postfilter = list(analyte = "meropenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on non-CRRT clearance ((WT / 12)^0.75) and central",
        "volume ((WT / 12)^1), with reference weight 12 kg (median bodyweight of",
        "the PK analysis population; Methods Equations 6-7, Table 4 footnote).",
        "Also scales the fixed CRRT effluent flow linearly as 0.045 * WT L/h",
        "while on CRRT (Table 4)."
      ),
      source_name = "BW"
    ),
    CRCL = list(
      description = "Estimated creatinine clearance derived from the Schwartz formula (BSA-normalised)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Schwartz-formula eCRCL (Methods, Data Collection). Enters non-CRRT",
        "clearance linearly as (1 + 0.0035 * (CRCL - 150)) (Methods Equations",
        "4-5, Table 4 and footnote). Even at CRCL = 0 the multiplier remains",
        "positive (0.475), representing non-renal clearance."
      ),
      source_name = "eCRCL"
    ),
    RRT_CRRT_STATUS = list(
      description = "Continuous renal replacement therapy (CVVHDF) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not receiving CRRT)",
      notes = paste(
        "1 = receiving CVVHDF with AN69 hemofilter (9/25 children, including 4",
        "combined with VA-ECMO); 0 = not receiving CRRT (16/25 children).",
        "Multiplies the weight-normalised CRRT effluent flow (qeff = RRT_CRRT_STATUS",
        "* 0.045 * WT), activating both CRRT clearance (SC * Flow) and plasma /",
        "post-CRRT exchange (Methods Equations 1-2, Figure 1, Table 4 footnote).",
        "Setting RRT_CRRT_STATUS = 0 disconnects the post-CRRT compartment and",
        "reduces the model to a one-compartment plasma clearance model."
      ),
      source_name = "CRRT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 25L,
    n_studies = 1L,
    n_observations = paste(
      "225 blood samples for plasma meropenem (35 below LLOQ of 0.2 ug/mL,",
      "15.6%) plus post-CRRT circuit samples in the 9 CRRT patients (Methods",
      "and Supplementary Table2.XLSX)."
    ),
    age_range = "29 days to 18 years (inclusion criteria, Table 1); median 2.00 years (IQR 0.71-3.88, Table 2)",
    age_median = "2.00 years",
    weight_range = "median 11.50 kg (IQR 9.50-36.30, Table 2); 12 kg reference median in PK model (Methods)",
    weight_median = "11.50 kg",
    sex_female_pct = 48.0,
    race_ethnicity = "Not reported (single-centre PICU cohort in Shanghai, China)",
    disease_state = paste(
      "Septic children admitted to a paediatric ICU (PRISM-III 31-42.5,",
      "mortality 24.0%, 6/25): 13 received VA-ECMO, 9 received CVVHDF CRRT,",
      "4 received combined VA-ECMO + CRRT, and 7 received neither (Results,",
      "Table 2, Discussion)."
    ),
    renal_function = paste(
      "Baseline serum creatinine median 26.00 (IQR 19.50-75.00) umol/L; BUN",
      "median 5.10 (IQR 3.15-8.50) mmol/L (Table 2). Schwartz eCRCL was",
      "significantly lower and serum creatinine higher in CRRT patients than",
      "in non-CRRT patients (Table 2 notes)."
    ),
    dose_range = paste(
      "20 mg/kg (n = 22) or 40 mg/kg (n = 3) IV q8h given as a 1 h infusion",
      "(n = 13) or a two-step 3 h infusion (half dose over 0.5 h followed by",
      "half over 2.5 h; n = 12) (Methods and Results)."
    ),
    regions = "China (PICU, Children's Hospital of Fudan University, Shanghai, January 2018 - December 2019)",
    notes = paste(
      "Baseline demographics from Table 2 (table columns stratify ECLS n = 13",
      "vs Non-ECLS n = 12; Results text reports 13 ECMO, 9 CRRT, 4 combined,",
      "7 neither). CVVHDF delivered on Prismaflex with AN69 membrane at",
      "45 mL/kg/h replacement plus filtration flow. Covariates screened and",
      "excluded (Table 3): age maturation, ECMO, WAZ, height, sex, albumin,",
      "globulin, ALT, AST, DBIL, TBIL, vancomycin, and linezolid (significant",
      "on forward inclusion dOFV = -5.466, eliminated on backward elimination).",
      "Fitted in NONMEM 7.4 (FOCE-I) with M6 BLQ handling."
    )
  )

  paper_specific_parameters <- c("qeff_wt")

  ini({
    # Structural parameters (Table 4 and Table 4 footnote)
    lcl <- log(7.6)
    label("Non-CRRT clearance at WT = 12 kg and eCRCL = 150 mL/min/1.73 m^2 (L/h)") # Table 4, CL = 7.6 L/h (RSE 13.3%, SIR 7.6 [5.9-9.7])
    lvc <- log(21.4)
    label("Central volume of distribution at WT = 12 kg (L)") # Table 4, V1 = 21.4 L (RSE 16.5%, SIR 21.3 [16.5-29.0])

    # Allometric and covariate effects (Methods Eq. 4-7; Table 4 and footnote)
    cov_wt_cl <- fixed(0.75)
    label("Allometric weight exponent on clearance (unitless)") # Methods Eq. 6 and Table 4 footnote, exponent 0.75
    cov_wt_vc <- fixed(1)
    label("Allometric weight exponent on central volume (unitless)") # Methods Eq. 7 and Table 4 footnote, exponent 1
    cov_crcl_cl <- 0.0035
    label("Linear slope of Schwartz eCRCL on clearance (min*1.73 m^2/mL)") # Table 4, 'CRCL on CL' = 0.0035 (RSE 19.8%, SIR 0.0035)

    # Extracorporeal CRRT circuit parameters (Methods Eq. 2, Figure 1, Table 4)
    sieving <- 0.257
    label("CRRT hemofilter sieving coefficient (fraction)") # Table 4, 'SC (%)' = 25.7% (RSE 28.4%, SIR 25.7 [10.4-40.5]); Table 4 footnote uses 0.257
    qeff_wt <- fixed(0.045)
    label("CRRT weight-normalised effluent flow rate (L/h/kg)") # Methods '45 ml/kg/h' and Table 4, 'Q (L/h/kg)' = 0.045 * bodyweight
    v_postfilter <- fixed(0.025)
    label("Post-CRRT circuit compartment volume (L)") # Methods '25 ml' and Table 4, 'V2 (L)' = 0.025

    # Between-subject variability (Table 4 'CV for IIV', converted via omega^2 = log(1 + CV^2))
    etalcl ~ 0.270219 # Table 4, CL IIV = 55.7% CV (RSE 21.8%, SIR 56.4% [41.5-77.1]) -> log(1 + 0.557^2)
    etalvc ~ 0.274479 # Table 4, V1 IIV = 56.2% CV (RSE 26.9%, SIR 57.2% [36.2-83.0]) -> log(1 + 0.562^2)

    # Residual variability (Methods 'additive error on the natural log-transformed concentrations';
    # Table 4 reports RUV as variance sigma^2 on the log scale, converted to SD = sqrt(sigma^2))
    expSd <- sqrt(0.575)
    label("Log-scale residual error SD for plasma concentration (unitless)") # Table 4, 'RUV for plasma' = 0.575 (RSE 36.0%, SIR 0.571 [0.448-0.767])
    expSd_Cpostfilter <- sqrt(0.284)
    label("Log-scale residual error SD for post-CRRT concentration (unitless)") # Table 4, 'RUV for efflux CRRT' = 0.284 (RSE 17.9%, SIR 0.287 [0.204-0.410])
  })

  model({
    # Body clearance and central volume (Methods Eq. 4-7, Table 4 footnote)
    cl_body <- exp(lcl + etalcl) * (WT / 12)^cov_wt_cl * (1 + (CRCL - 150) * cov_crcl_cl)
    vc <- exp(lvc + etalvc) * (WT / 12)^cov_wt_vc

    # CRRT effluent flow and clearance (Methods Eq. 1-2, Figure 1, Table 4)
    qeff <- RRT_CRRT_STATUS * qeff_wt * WT
    cl_crrt <- sieving * qeff
    cl <- cl_body + cl_crrt

    # Rate constants matching Figure 1:
    #   elimination from central: (CL_body + SC * Flow) / V1 = cl / vc
    #   central -> post-CRRT:     (1 - SC) * Flow / V1
    #   post-CRRT -> central:     Flow / V2
    kel <- cl / vc
    k_central_postfilter <- (1 - sieving) * qeff / vc
    k_postfilter_central <- qeff / v_postfilter

    d/dt(central) <- -(kel + k_central_postfilter) * central +
      k_postfilter_central * circuit_postfilter
    d/dt(circuit_postfilter) <- k_central_postfilter * central -
      k_postfilter_central * circuit_postfilter

    Cc <- central / vc
    Cpostfilter <- circuit_postfilter / v_postfilter

    Cc ~ lnorm(expSd)
    Cpostfilter ~ lnorm(expSd_Cpostfilter)
  })
}
