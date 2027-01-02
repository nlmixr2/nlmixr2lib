Ulldemolins_2026_vancomycin <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous vancomycin in 65",
    "critically ill adults with acute kidney injury receiving renal",
    "replacement therapy (continuous venovenous haemofiltration,",
    "haemodialysis or haemodiafiltration, or sustained low-efficiency",
    "dialysis; Ulldemolins 2026, SMARRT study). Total clearance is the sum",
    "of a constant body clearance (CLbody 0.67 L/h, encoded as lcl) and an",
    "extracorporeal clearance (CLRRT 1.2 L/h at an RRT intensity of 6 L/h,",
    "encoded as lcl_crrt) that scales with RRT intensity (dialysate plus",
    "replacement fluid flow) by a power of 0.64 and is gated by",
    "RRT_CRRT_ACTIVE. Central and peripheral volumes scale with actual body",
    "weight normalised to 86.3 kg. Pre-filter total (Cc) and unbound (Cu),",
    "post-filter total (Cpostfilter) and unbound (Cu_postfilter), and",
    "effluent (Ceffluent) concentrations were fitted simultaneously: the",
    "post-filter concentration follows from the filter extraction ratio",
    "CLRRT / plasma flow, the effluent concentration from CLRRT / RRT",
    "intensity, and the unbound concentrations from constant unbound",
    "fractions (0.80 pre-filter, 0.75 post-filter)."
  )
  reference <- paste(
    "Ulldemolins M, Lipman J, Liu X, Abdul-Aziz MH, et al.; the SMARRT",
    "Study Collaborators (2026).",
    "Vancomycin optimised dosing regimens for critically ill patients",
    "receiving renal replacement therapy.",
    "Crit Care 30:466. doi:10.1186/s13054-026-06226-z.",
    "PMID 42706573; PMCID PMC13551861."
  )
  vignette <- "Ulldemolins_2026_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "vancomycin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Actual body weight at admission",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on Vc (exponent 1.2) and Vp (exponent 0.97),",
        "normalised to 86.3 kg, which Supplement 5 ('Equations for the final",
        "covariate model') calls the median of the study population.",
        "Table 1 reports a median of 82 kg (IQR 70-98.5) for the 65",
        "model-development patients; the model uses the printed 86.3 kg",
        "reference. Body weight was not retained on clearance."
      ),
      source_name = "body weight"
    ),
    RRT_CRRT_ACTIVE = list(
      description = "Renal replacement therapy (CRRT or SLED) running at this record",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "Time-varying on/off gate on the extracorporeal clearance arm",
        "cl_crrt, and therefore on the filter-derived observables",
        "Cpostfilter, Cu_postfilter and Ceffluent. Set to 1 throughout for",
        "continuous RRT (CVVHF / CVVHD / CVVHDF) and only during the",
        "sessions for sustained low-efficiency dialysis (SLED). The paper",
        "writes the extracorporeal clearance as a function of RRT intensity",
        "alone (CLRRT = 1.2 * (intensity / 6)^0.64), which is zero when the",
        "intensity is zero; the explicit gate encodes the same thing and",
        "keeps the effluent observable defined between SLED sessions."
      ),
      source_name = "RRT on/off (implied by SLED sessions)"
    ),
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "RRT intensity: dialysate flow rate plus replacement fluid flow rate",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "The paper's 'RRT intensity', defined in Methods and in the Table 1",
        "footnote (e) as dialysate flow rate + replacement fluid flow rate,",
        "and in Supplement 5 as 'the sum of the reposition fluid (pre- and/or",
        "post-filter) and/or the dialysate flow rates, depending on the",
        "modality used'. It does not include net ultrafiltration, which the",
        "paper does not report; it is the denominator of the paper's",
        "effluent equation Ceffl = Cpre * CLRRT / RRT intensity, i.e. it",
        "plays the role of the effluent flow. The paper reports it in L/h;",
        "supply it in mL/h (model() divides by 1000). Power covariate on",
        "CLRRT with exponent 0.64, normalised to 6 L/h (Supplement 5: 'the",
        "median in our population'). Table 1: CRRT median 3000 mL/h (IQR",
        "2400-5000); SLED dialysate flow 18,000 mL/h. The dosing",
        "simulations used 1.5-5 L/h for CRRT and 9-18 L/h for SLED",
        "(Supplementary Spreadsheet Files 1-4). For SLED, supply the session",
        "intensity during sessions; its value between sessions is unused",
        "because RRT_CRRT_ACTIVE = 0 switches the arm off."
      ),
      source_name = "RRT intensity"
    ),
    BFR = list(
      description = "Blood flow rate through the RRT circuit",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters only the post-filter concentrations, through the plasma",
        "flow entering the filter, BFR * 0.06 * (1 - HCT / 100) in L/h",
        "(Broeker et al. 2020, cited by Supplement 5 for this equation).",
        "Table 1: CRRT median 220 mL/min (IQR 175-250); SLED 200 mL/min.",
        "Does not affect Cc, Cu or Ceffluent."
      ),
      source_name = "Blood flow"
    ),
    HCT = list(
      description = "Haematocrit",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converts the circuit blood flow into plasma flow for the",
        "post-filter concentrations only. The paper reports haematocrit as a",
        "proportion (Table 1 median 0.26, IQR 0.23-0.28); the canonical",
        "column is percent, so supply 26 for 0.26. See the vignette for the",
        "Supplement 5 misprint that divides by haematocrit."
      ),
      source_name = "Haematocrit"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the stepwise covariate search (Methods) but not retained. 41 of 65 patients (63.1%) were male (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened but not retained. Median 59.5 years (IQR 49.8-74.2, Table 1)."
    ),
    SOFA = list(
      description = "Sepsis-related Organ Failure Assessment score",
      units = "(points)",
      type = "continuous",
      notes = "Screened but not retained. Median 10 (IQR 8-12) on the day of sampling occasion 1 (Table 1)."
    ),
    APACHE_II = list(
      description = "Acute Physiology and Chronic Health Evaluation II score",
      units = "(points)",
      type = "continuous",
      notes = "Screened but not retained. Median 28 (IQR 23-31) at admission (Table 1)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained, including on the unbound fractions, which are constants. Median 22 g/L (IQR 20-26, Table 1)."
    ),
    TBILI = list(
      description = "Plasma bilirubin",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened but not retained (Methods); no cohort summary is reported."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 65L,
    n_studies = 3L,
    age_range = "Adults; median 59.5 years (IQR 49.8-74.2)",
    weight_range = "IQR 70-98.5 kg",
    weight_median = "82 kg (Table 1); 86.3 kg used as the covariate reference (Supplement 5)",
    sex_female_pct = 36.9,
    race_ethnicity = "Not reported.",
    disease_state = paste(
      "Critically ill adults with severe acute kidney injury receiving renal",
      "replacement therapy and treated with vancomycin, mostly for",
      "respiratory infections; 89.2% on vasopressors and 78.5% mechanically",
      "ventilated on the first sampling day. Mostly oligoanuric: median",
      "urine output 15 mL/24 h and 78.5% below 500 mL/24 h. RRT modality:",
      "CVVHF 33.9%, CVVHD 7.7%, CVVHDF 9.2%, SLED (8 h sessions) 49.2%."
    ),
    dose_range = paste(
      "Clinician-chosen dosing; median daily dose 2000 mg (IQR 1000-3000)",
      "on CRRT and 1000 mg (1000-1500) on SLED, 98.5% as 1-2 h short",
      "infusions; only 3 of 57 patients with data received a loading dose."
    ),
    regions = "Australia, Canada, Chile, France, United Kingdom, United States (10 ICUs).",
    renal_function = "Severe AKI on RRT; residual urine output was screened and not retained.",
    notes = paste(
      "27 patients from the SMARRT prospective PK study and 38 from",
      "contemporary studies with similar entry criteria (Kanji 2020 SLED,",
      "Escobar 2014 high-volume haemofiltration). 1088 samples: 678",
      "pre-filter plasma (119 unbound), 285 post-filter plasma (111",
      "unbound) and 125 effluent concentrations. Fitted in Monolix 2024R1",
      "(SAEM). Table 1 gives the demographics; Table 2 the estimates and",
      "bootstrap. Externally validated on a rich-sampling cohort (n = 19,",
      "9 on ECMO) and a TDM cohort (n = 27) in which the model",
      "overpredicted concentrations in patients with preserved urine",
      "output."
    )
  )

  ini({
    # Structural parameters: Table 2, 'Fixed effects'. Individual PK
    # parameters are log-normal (Supplement 5, Model development).
    lcl <- log(0.67)
    label("Body clearance independent of RRT, CLbody (L/h)") # Table 2 'CLbody (L/h) = 0.67 (6.9)'; bootstrap 0.66 (0.001-0.88)
    lcl_crrt <- log(1.2)
    label("RRT-mediated clearance CLRRT at an RRT intensity of 6 L/h (L/h)") # Table 2 'CLRRT (L/h) = 1.2 (12.3)'; bootstrap 1.3 (0.87-1.8)
    lvc <- log(19.6)
    label("Central volume of distribution Vc at 86.3 kg (L)") # Table 2 'Vc (L) = 19.6 (8.9)'; bootstrap 19.1 (13.7-23.2)
    lvp <- log(31.3)
    label("Peripheral volume of distribution Vp at 86.3 kg (L)") # Table 2 'Vp (L) = 31.3 (6.8)'; bootstrap 30.6 (25.8-39.7)
    lq <- log(14.6)
    label("Intercompartmental clearance Q (L/h)") # Table 2 'Q (L/h) = 14.6 (10.4)'; bootstrap 14.8 (11.1-20.5)

    # Unbound fractions: constant, logit-normal per Supplement 5 ('pre- and
    # post-filter unbound fractions ... were assumed to follow a logit-normal
    # distribution'); Table 2 reports no IIV on either.
    logitfu <- log(0.80 / (1 - 0.80))
    label("Pre-filter plasma unbound fraction, logit scale (unitless)") # Table 2 'fu Cpre = 0.80 (1.5)'; bootstrap 0.80 (0.77-0.83)
    logitfu_postfilter <- log(0.75 / (1 - 0.75))
    label("Post-filter plasma unbound fraction, logit scale (unitless)") # Table 2 'fu Cpost = 0.75 (1.3)'; bootstrap 0.75 (0.73-0.77)

    # Covariate exponents: Table 2 and Supplement 5 'Equations for the final
    # covariate model': CLRRT = 1.2 * (intensity / 6)^0.64,
    # Vc = 19.6 * (WT / 86.3)^1.2, Vp = 31.3 * (WT / 86.3)^0.97.
    cov_effluent_cl_crrt <- 0.64
    label("Power exponent of RRT intensity on CLRRT (unitless)") # Table 2 'theta INTENSITY_CL_RRT = 0.64 (18.4)'; bootstrap 0.57 (0.37-0.88)
    cov_wt_vc <- 1.2
    label("Power exponent of body weight on Vc (unitless)") # Table 2 'theta WEIGHT_Vc = 1.2 (25.6)'; bootstrap 1.2 (0.64-1.7)
    cov_wt_vp <- 0.97
    label("Power exponent of body weight on Vp (unitless)") # Table 2 'theta WEIGHT_Vp = 0.97 (23.9)'; bootstrap 0.94 (0.45-1.6)

    # IIV: Table 2 footnote 'IIV ... reported as standard deviation of the
    # random effects', so omega^2 = SD^2.
    etalvc ~ 0.3481 # Table 2 'IIV on Vc = 0.59 (12.3) [21.5]'; 0.59^2
    etalcl_crrt ~ 0.5476 # Table 2 'IIV on CLRRT = 0.74 (15.7) [8.5]'; 0.74^2
    etalvp ~ 0.2304 # Table 2 'IIV on Vp = 0.48 (10.3) [10.4]'; 0.48^2
    etalq ~ 0.3844 # Table 2 'IIV on Q = 0.62 (16) [26.8]'; 0.62^2

    # Residual error: Table 2, all proportional.
    propSd <- 0.17
    label("Proportional residual error, pre-filter total plasma (fraction)") # Table 2 'Proportional error Cpre = 0.17 (3.3)'
    propSd_Cpostfilter <- 0.10
    label("Proportional residual error, post-filter total plasma (fraction)") # Table 2 'Proportional error Cpost = 0.10 (7.3)'
    propSd_Cc_unbound <- 0.14
    label("Proportional residual error, pre-filter unbound plasma (fraction)") # Table 2 'Proportional error Cpre, unbound = 0.14 (7.3)'
    propSd_Cpostfilter_unbound <- 0.11
    label("Proportional residual error, post-filter unbound plasma (fraction)") # Table 2 'Proportional error Cpost, unbound = 0.11 (7.7)'
    propSd_Ceffluent <- 9.5
    label("Proportional residual error, effluent, transcribed as printed (fraction)") # Table 2 'Proportional error Ceffl = 9.5 (7.8)'; bootstrap 8.4 (4.5-12.3); transcribed as printed
  })

  model({
    # Individual parameters (Supplement 5 'Equations for the final covariate
    # model'). RRT intensity is supplied in mL/h; the paper's 6 L/h reference
    # is 6000 mL/h.
    cl_crrt <- exp(lcl_crrt + etalcl_crrt) *
      (RRT_CRRT_EFFLUENT_FLOW / 6000)^cov_effluent_cl_crrt *
      RRT_CRRT_ACTIVE
    cl <- exp(lcl) + cl_crrt
    vc <- exp(lvc + etalvc) * (WT / 86.3)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 86.3)^cov_wt_vp
    q <- exp(lq + etalq)
    fu <- expit(logitfu)
    fu_postfilter <- expit(logitfu_postfilter)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Pre-filter total plasma concentration (mg/L).
    Cc <- central / vc

    # Post-filter concentration: Cpost = Cpre * (1 - CLRRT / Qplasma)
    # (Supplement 5, after Broeker et al. 2020). Plasma flow into the filter
    # is BFR [mL/min] * 0.06 [L/h per mL/min] * (1 - HCT / 100); Supplement 5
    # prints 'Blood flow / Haematocrit', which contradicts the cited source
    # (see the vignette). The floors keep the expression defined for a zero
    # blood flow and for an individual extraction ratio above 1.
    plasma_flow_filter <- max(BFR * 0.06 * (1 - HCT / 100), 0.001)
    filter_extraction <- cl_crrt / plasma_flow_filter
    Cpostfilter <- Cc * max(1 - filter_extraction, 0.001)

    # Effluent: Ceffl = Cpre * CLRRT / RRT intensity (Supplement 5), with the
    # intensity converted to L/h. Zero between SLED sessions.
    Ceffluent <- Cc * cl_crrt / max(RRT_CRRT_EFFLUENT_FLOW / 1000, 0.001)

    # Unbound concentrations: constant unbound fractions (Supplement 5,
    # 'Equations to predict unbound concentrations from total').
    Cc_unbound <- fu * Cc
    Cpostfilter_unbound <- fu_postfilter * Cpostfilter

    Cc ~ prop(propSd)
    Cpostfilter ~ prop(propSd_Cpostfilter)
    Cc_unbound ~ prop(propSd_Cc_unbound)
    Cpostfilter_unbound ~ prop(propSd_Cpostfilter_unbound)
    Ceffluent ~ prop(propSd_Ceffluent)
  })
}
