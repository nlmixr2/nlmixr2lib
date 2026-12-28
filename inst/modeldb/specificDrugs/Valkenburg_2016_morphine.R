Valkenburg_2016_morphine <- function() {
  description <- paste(
    "Two-compartment population PK model of intravenous morphine with",
    "morphine-3-glucuronide (M3G) and morphine-6-glucuronide (M6G)",
    "formation and elimination in children aged 3-36 months after cardiac",
    "surgery with cardiopulmonary bypass, with and without Down syndrome",
    "(Valkenburg 2016). Morphine is eliminated only by glucuronidation to",
    "M3G and M6G; both formation clearances share one body-weight exponent",
    "and both metabolite elimination clearances share another, centred on",
    "6.13 kg. Down syndrome was not a significant covariate."
  )
  reference <- paste(
    "Valkenburg AJ, Calvier EAM, van Dijk M, Krekels EHJ, O'Hare BP,",
    "Casey WF, Mathot RAA, Knibbe CAJ, Tibboel D, Breatnach CV.",
    "Pharmacodynamics and Pharmacokinetics of Morphine After Cardiac Surgery",
    "in Children With and Without Down Syndrome.",
    "Pediatr Crit Care Med. 2016;17(10):930-938.",
    "doi:10.1097/PCC.0000000000000904.",
    sep = " "
  )
  vignette <- "Valkenburg_2016_morphine"
  units <- list(
    time = "min",
    dosing = "ug",
    concentration = "ng/mL (morphine; M3G and M6G as glucuronide mass)"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power functions centred on the study median of 6.13 kg on the two",
        "formation clearances (exponent EXF) and the two metabolite",
        "elimination clearances (exponent EXE); the metabolite volumes are",
        "per kg. The morphine central and peripheral volumes and the",
        "intercompartmental clearance are not weight-scaled (Table 4,",
        "Figure 2). Weight at surgery."
      ),
      source_name = "BW"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age at surgery",
      units = "days",
      type = "continuous",
      notes = "Tested in linear and exponential forms; body weight was the more predictive size covariate and age was not retained (Methods, Population Pharmacokinetic Analysis; Results)."
    ),
    SEXF = list(
      description = "Sex",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a categorical covariate and not retained (Methods, Population Pharmacokinetic Analysis)."
    ),
    TRISOMY21 = list(
      description = "Down syndrome (trisomy 21) indicator",
      units = "(binary)",
      type = "binary",
      notes = "The study's primary comparison; tested on every PK parameter and not significant (Results, 'Down syndrome was not a significant covariate')."
    )
  )

  compartmentData <- list(
    central = list(analyte = "morphine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "morphine", units = "ug", specimen = "not applicable", verified = TRUE),
    central_m3g = list(
      analyte = "morphine-3-glucuronide",
      units = "ug (morphine-mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    central_m6g = list(
      analyte = "morphine-6-glucuronide",
      units = "ug (morphine-mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    n_observations = "333 arterial plasma samples, each assayed for morphine, M3G and M6G (Results, Pharmacokinetics of Morphine)",
    age_range = "3-36 months (inclusion criterion); median age at surgery 175 days (IQR 127-272) with Down syndrome and 155 days (IQR 118-233) without (Table 1)",
    weight_median = "6.13 kg (median used to centre the allometric functions, Table 4); 6.0 kg (IQR 4.9-7.9) with Down syndrome and 6.5 kg (IQR 5.5-7.2) without (Table 1)",
    sex_female_pct = 60.5,
    disease_state = paste(
      "Congenital heart disease (atrial septal defect, ventricular septal",
      "defect, atrioventricular septal defect or tetralogy of Fallot) repaired",
      "with cardiopulmonary bypass; 20 children with Down syndrome and 15",
      "without contributed PK samples."
    ),
    dose_range = paste(
      "IV morphine 100 ug/kg loading dose after coming off bypass, then a",
      "continuous infusion started at 40 ug/kg/h and titrated on COMFORT-B",
      "and NRS pain scores, with 20-40 ug/kg rescue boluses."
    ),
    regions = "Ireland (Our Lady's Children's Hospital, Dublin), January-November 2012",
    notes = paste(
      "38 children enrolled (21 with and 17 without Down syndrome; Table 1",
      "demographics: 15/38 male); 35 contributed PK samples. Sex percentage",
      "is for the 38 enrolled children."
    )
  )

  ini({
    # Final model, Valkenburg 2016 Table 4 'Original Value' column (the
    # parenthesised figures are relative standard errors). The clearance
    # rows are the typical values for a 6.13 kg child; Figure 2 gives the
    # structure.
    lvc <- log(4.97); label("Morphine central volume of distribution V1 (L)") # Table 4 'V1, L' = 4.97
    lvp <- log(89.4); label("Morphine peripheral volume of distribution V2 (L)") # Table 4 'Peripheral volume of distribution for morphine, L' = 89.4
    lq <- log(0.067); label("Morphine intercompartmental clearance Q (L/min)") # Table 4 'Intercompartmental clearance, L/min' = 0.067

    lcl_form_m3g <- log(0.049); label("Morphine to M3G formation clearance CL1 for a 6.13 kg child (L/min)") # Table 4 'CL1 6.13kg, L/min' = 0.049
    lcl_form_m6g <- log(0.0051); label("Morphine to M6G formation clearance CL2 for a 6.13 kg child (L/min)") # Table 4 'CL2 6.13kg, L/min' = 0.0051
    cov_wt_cl_form <- 0.85; label("Body-weight exponent shared by the M3G and M6G formation clearances, EXF (unitless)") # Table 4 'EXF' = 0.85

    lcl_m3g <- log(0.0086); label("M3G elimination clearance CL3 for a 6.13 kg child (L/min)") # Table 4 'CL3 6.13kg, L/min' = 0.0086
    lcl_m6g <- log(0.0053); label("M6G elimination clearance CL4 for a 6.13 kg child (L/min)") # Table 4 'CL4 6.13kg, L/min' = 0.0053
    cov_wt_cl_metab <- 1.25; label("Body-weight exponent shared by the M3G and M6G elimination clearances, EXE (unitless)") # Table 4 'EXE' = 1.25

    # Metabolite volumes were taken from the literature, not estimated:
    # Methods 'fixed to values from previous studies, 11.8 L/70 kg (19) and
    # 16.6 L/70 kg (20)'. Table 4 prints them rounded as 0.17 and 0.24 L/kg.
    lvc_m3g <- fixed(log(11.8 / 70)); label("M3G volume of distribution per kg body weight (L/kg)") # Methods: 11.8 L/70 kg (Meineke 2002); Table 4 0.17 L/kg
    lvc_m6g <- fixed(log(16.6 / 70)); label("M6G volume of distribution per kg body weight (L/kg)") # Methods: 16.6 L/70 kg (Lotsch 2002); Table 4 0.24 L/kg

    # Interindividual variability; Table 4 footnote 'Variability is
    # expressed as variance'. No IIV on CL2, CL4, V2 or Q.
    etalvc ~ 0.576 # Table 4 IIV 'V1' = 0.576
    etalcl_form_m3g ~ 0.228 # Table 4 IIV 'CL1' = 0.228
    etalcl_m3g ~ 0.282 # Table 4 IIV 'CL3' = 0.282

    # Residual variability, one variance per analyte (Table 4). The error
    # form is not printed; a variance of this size is only meaningful on the
    # proportional / log scale, so it is encoded as a proportional SD equal
    # to sqrt(variance).
    propSd <- sqrt(0.209); label("Proportional residual error, morphine (fraction)") # Table 4 residual 'Morphine concentrations' = 0.209 (variance)
    propSd_m3g <- sqrt(0.068); label("Proportional residual error, M3G (fraction)") # Table 4 residual 'M3G concentrations' = 0.068 (variance)
    propSd_m6g <- sqrt(0.077); label("Proportional residual error, M6G (fraction)") # Table 4 residual 'M6G concentrations' = 0.077 (variance)
  })

  model({
    wt_ratio <- WT / 6.13

    vc <- exp(lvc + etalvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl_form_m3g <- exp(lcl_form_m3g + etalcl_form_m3g) * wt_ratio^cov_wt_cl_form
    cl_form_m6g <- exp(lcl_form_m6g) * wt_ratio^cov_wt_cl_form
    cl_m3g <- exp(lcl_m3g + etalcl_m3g) * wt_ratio^cov_wt_cl_metab
    cl_m6g <- exp(lcl_m6g) * wt_ratio^cov_wt_cl_metab
    vc_m3g <- exp(lvc_m3g) * WT
    vc_m6g <- exp(lvc_m6g) * WT

    # Morphine leaves the central compartment only by glucuronidation
    # (Figure 2). The metabolite states carry morphine-mass equivalents.
    d/dt(central) <- -(cl_form_m3g + cl_form_m6g) * central / vc -
      q * central / vc + q * peripheral1 / vp
    d/dt(peripheral1) <- q * central / vc - q * peripheral1 / vp
    d/dt(central_m3g) <- cl_form_m3g * central / vc - cl_m3g * central_m3g / vc_m3g
    d/dt(central_m6g) <- cl_form_m6g * central / vc - cl_m6g * central_m6g / vc_m6g

    # ug / L = ng/mL. The glucuronide concentrations are reported as
    # glucuronide mass (Figure 3, ug/L), so the morphine-equivalent amounts
    # are scaled by the molecular-weight ratio M3G or M6G (461.4 g/mol) to
    # morphine (285.3 g/mol).
    Cc <- central / vc
    Cc_m3g <- central_m3g / vc_m3g * 461.4 / 285.3
    Cc_m6g <- central_m6g / vc_m6g * 461.4 / 285.3

    Cc ~ prop(propSd)
    Cc_m3g ~ prop(propSd_m3g)
    Cc_m6g ~ prop(propSd_m6g)
  })
}
