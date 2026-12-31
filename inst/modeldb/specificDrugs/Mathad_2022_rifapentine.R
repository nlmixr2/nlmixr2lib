Mathad_2022_rifapentine <- function() {
  description <- paste(
    "One-compartment parent-metabolite population PK model for oral",
    "rifapentine and its primary metabolite 25-O-desacetyl rifapentine in",
    "pregnant and postpartum women living with and without HIV on",
    "once-weekly 3HP tuberculosis preventive therapy (IMPAACT 2001; Mathad",
    "2022). Absorption is modeled with three transit compartments and",
    "shared transit/absorption rate ktr = 4 / MTT. Four stratum-specific",
    "parent apparent clearances (CL/F) encode the HIV-by-pregnancy",
    "interaction (HIV-negative antepartum 1.20 L/h, HIV-negative",
    "postpartum 1.53 L/h, HIV-positive on efavirenz-based ART antepartum",
    "1.56 L/h, HIV-positive postpartum 1.60 L/h). Complete conversion of",
    "parent elimination to metabolite is assumed (fm = 1), with",
    "one-compartment metabolite disposition. Inter-individual variability",
    "is on parent CL/F, V/F, relative bioavailability F (fixed to 1),",
    "MTT, and metabolite CLmet/(F*fm); combined additive and proportional",
    "residual error for both analytes. Companion isoniazid model:",
    "modellib('Mathad_2022_isoniazid').",
    sep = " "
  )
  reference <- paste(
    "Mathad JS, Savic R, Britto P, Jayachandran P, Wiesner L,",
    "Montepiedra G, Norman J, Zhang N, Townley E, Chakhtoura N,",
    "Bradford S, Patil S, Popson S, Chipato T, et al. Pharmacokinetics",
    "and Safety of 3 Months of Weekly Rifapentine and Isoniazid for",
    "Tuberculosis Prevention in Pregnant Women.",
    "Clin Infect Dis. 2022;74(9):1604-1613. doi:10.1093/cid/ciab665.",
    sep = " "
  )
  vignette <- "Mathad_2022_rifapentine_isoniazid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "rifapentine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit1 = list(
      analyte = "rifapentine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "rifapentine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "rifapentine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "rifapentine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_desrpt = list(
      analyte = "25-O-desacetyl rifapentine",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    HIV_POS = list(
      description = "HIV infection status indicator (1 = living with HIV on efavirenz-based ART, 0 = HIV-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = paste(
        "Time-fixed per participant (20 of 50 participants, 40%, were",
        "living with HIV and taking efavirenz-based antiretroviral",
        "therapy; Mathad 2022 Table 1). Interacts with PREG on parent",
        "CL/F: antepartum CL/F is 1.56 L/h in HIV-positive vs 1.20 L/h",
        "in HIV-negative women (+30%, P < 0.001), whereas postpartum",
        "CL/F is 1.60 L/h vs 1.53 L/h (Table 2; Supplemental Table 1).",
        sep = " "
      ),
      source_name = "HIV status"
    ),
    PREG = list(
      description = "Pregnancy status indicator (1 = antepartum [second or third trimester], 0 = postpartum)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (postpartum / non-pregnant)",
      notes = paste(
        "Time-varying across study visits: Cohort 1 enrolled in the",
        "second trimester (14 to <28 weeks gestation) with intensive PK",
        "at dose 1 and sparse PK at dose 12 (third trimester); Cohort 2",
        "enrolled in the third trimester (28 to <=34 weeks gestation)",
        "with intensive PK at dose 1 and sparse PK at dose 12",
        "(postpartum). Second- and third-trimester data were pooled as",
        "antepartum (PREG = 1) because trimester had no significant",
        "effect on CL/F. Interacts with HIV_POS on CL/F: in HIV-negative",
        "women, antepartum CL/F (1.20 L/h) is lower than postpartum CL/F",
        "(1.53 L/h, +28% postpartum, P < 0.001), whereas in HIV-positive",
        "women antepartum (1.56 L/h) and postpartum (1.60 L/h) CL/F are",
        "similar (Table 2; Supplemental Table 1).",
        sep = " "
      ),
      source_name = "Pregnancy status (antepartum vs postpartum)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "adults >= 18 years; median 27 years (IQR 20-32)",
    age_median = "27 years",
    weight_range = "median 61 kg (IQR 56-67)",
    weight_median = "61 kg",
    sex_female_pct = 100,
    race_ethnicity = c(
      BlackAfricanNonHispanic = 62,
      BlackCaribbeanNonHispanic = 32,
      AsianPacificIslander = 6
    ),
    ga_range = "14-34 weeks at entry; median 26 weeks (IQR 20-30)",
    hiv_positive_pct = 40,
    disease_state = paste(
      "Pregnant women (singleton pregnancy, 14-34 weeks gestation) with",
      "indications for latent tuberculosis preventive therapy (household",
      "contact with pulmonary TB or living with HIV with latent TB); 20",
      "of 50 (40%) living with HIV on efavirenz-based ART (median CD4",
      "510 cells/mm^3, IQR 390-877).",
      sep = " "
    ),
    dose_range = paste(
      "Rifapentine 900 mg once weekly for 12 directly observed doses",
      "co-administered with isoniazid 900 mg once weekly and pyridoxine",
      "(3HP regimen).",
      sep = " "
    ),
    regions = "Haiti, Kenya, Malawi, Thailand, and Zimbabwe (IMPAACT 2001; NCT02651259)",
    sampling_design = paste(
      "Cohort 1 (n = 25, second trimester at entry) and Cohort 2 (n = 25,",
      "third trimester at entry): intensive PK at dose 1 (pre-dose and",
      "0.5, 1, 2, 4, 5, 8, 12, 24, 48, and 72 h post-dose) and sparse PK",
      "at dose 12 (1, 4, 24, and 48 h post-dose; third trimester in",
      "Cohort 1 and postpartum in Cohort 2). Concentrations below LLOQ",
      "(0.0391 mg/L) were excluded from modeling.",
      sep = " "
    ),
    notes = paste(
      "Baseline demographics from Mathad 2022 Table 1 (Results prose",
      "states 72% Black African, which matches Cohort 2 rather than the",
      "overall 62% in Table 1). Model structure and parameter estimates",
      "from Supplemental Materials and Supplemental Table 1; CL/F and",
      "secondary exposure summaries also in Main Table 2.",
      sep = " "
    )
  )

  ini({
    # Parent rifapentine structural PK parameters; Supplemental Table 1 and
    # Main Table 2. Reference stratum for lcl is HIV-negative postpartum
    # (HIV_POS = 0, PREG = 0), matching the canonical covariate reference
    # categories. The three covariate-effect log-ratios reproduce all four
    # estimated stratum clearances exactly (1.20, 1.53, 1.56, and 1.60 L/h).
    lcl <- log(1.53)
    label("Rifapentine apparent clearance CL/F; HIV-negative postpartum (L/h)") # Supplemental Table 1 'CL/F [HIV negative, postpartum]' = 1.53 L/hr (RSE 8%); Table 2 = 1.53 (8%)
    cov_preg_cl <- log(1.20 / 1.53)
    label("Log ratio of antepartum to postpartum CL/F in HIV-negative women (unitless)") # Supplemental Table 1 'CL/F [HIV negative, antepartum]' = 1.20 L/hr (RSE 6%) vs postpartum 1.53 L/hr
    cov_hiv_pos_cl <- log(1.60 / 1.53)
    label("Log ratio of HIV-positive to HIV-negative postpartum CL/F (unitless)") # Supplemental Table 1 'CL/F [HIV positive, postpartum]' = 1.60 L/hr (RSE 11%) vs HIV-negative postpartum 1.53 L/hr
    cov_hiv_pos_preg_cl <- log((1.56 / 1.60) / (1.20 / 1.53))
    label("Log HIV-by-pregnancy interaction on CL/F; yields 1.56 L/h for HIV-positive antepartum (unitless)") # Supplemental Table 1 'CL/F [HIV positive, antepartum]' = 1.56 L/hr (RSE 7%)

    lvc <- log(29.4)
    label("Rifapentine apparent central volume V/F (L)") # Supplemental Table 1 'V/F' = 29.4 L (RSE 4%)
    lfdepot <- fixed(log(1))
    label("Rifapentine relative oral bioavailability F; anchor (fraction)") # Supplemental Table 1 'F' = 1 (dagger footnote: fixed parameter value)
    lmtt <- log(2.80)
    label("Rifapentine absorption mean transit time MTT (h)") # Supplemental Table 1 'MTT' = 2.80 hr (RSE 7%)

    # Metabolite 25-O-desacetyl rifapentine structural PK parameters;
    # Supplemental Table 1 and Main Table 2. Complete parent-to-metabolite
    # conversion is assumed (fm = 1), so CLmet and Vmet are apparent values
    # divided by F * fm.
    lcl_desrpt <- log(2.75)
    label("Desacetyl rifapentine apparent clearance CLmet/(F*fm) (L/h)") # Supplemental Table 1 'CLmet/(F*fm)' = 2.75 L/hr (RSE 7%); Table 2 'CLmet/F' = 2.75 (7%)
    lvc_desrpt <- log(17.8)
    label("Desacetyl rifapentine apparent volume Vmet/(F*fm) (L)") # Supplemental Table 1 'Vmet/(F*fm)' = 17.8 L (RSE 7%)

    # Inter-individual variability; Supplemental Table 1 reports CV%,
    # converted to log-normal variance via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.0970^2) # Supplemental Table 1 'CL/F' IIV = 9.70% CV (RSE 30%)
    etalvc ~ log(1 + 0.166^2) # Supplemental Table 1 'V/F' IIV = 16.6% CV (RSE 30%)
    etalfdepot ~ log(1 + 0.251^2) # Supplemental Table 1 'F' IIV = 25.1% CV (RSE 11%)
    etalmtt ~ log(1 + 0.460^2) # Supplemental Table 1 'MTT' IIV = 46.0% CV (RSE 20%)
    etalcl_desrpt ~ log(1 + 0.229^2) # Supplemental Table 1 'CLmet/(F*fm)' IIV = 22.9% CV (RSE 17%)

    # Combined additive and proportional residual error for parent and
    # metabolite; Supplemental Table 1 (1 mcg/mL = 1 mg/L).
    addSd <- 0.326
    label("Rifapentine additive residual error SD (mg/L)") # Supplemental Table 1 Rifapentine 'Additive error' = 0.326 mcg/mL (RSE 61%)
    propSd <- 0.350
    label("Rifapentine proportional residual error (fraction)") # Supplemental Table 1 Rifapentine 'Proportional error' = 35.0% CV (RSE 11%)
    addSd_desrpt <- 0.0677
    label("Desacetyl rifapentine additive residual error SD (mg/L)") # Supplemental Table 1 Desacetyl rifapentine 'Additive error' = 0.0677 mcg/mL (RSE 60%)
    propSd_desrpt <- 0.422
    label("Desacetyl rifapentine proportional residual error (fraction)") # Supplemental Table 1 Desacetyl rifapentine 'Proportional error' = 42.2% CV (RSE 6%)
  })

  model({
    # 1. Individual PK parameters.
    # Four stratum clearances from HIV_POS and PREG:
    #   HIV_POS = 0, PREG = 0 -> 1.53 L/h (HIV-negative postpartum)
    #   HIV_POS = 0, PREG = 1 -> 1.20 L/h (HIV-negative antepartum)
    #   HIV_POS = 1, PREG = 0 -> 1.60 L/h (HIV-positive postpartum)
    #   HIV_POS = 1, PREG = 1 -> 1.56 L/h (HIV-positive antepartum)
    cl <- exp(
      lcl +
        cov_preg_cl * PREG +
        cov_hiv_pos_cl * HIV_POS +
        cov_hiv_pos_preg_cl * HIV_POS * PREG +
        etalcl
    )
    vc <- exp(lvc + etalvc)
    mtt <- exp(lmtt + etalmtt)
    cl_desrpt <- exp(lcl_desrpt + etalcl_desrpt)
    vc_desrpt <- exp(lvc_desrpt)

    # 2. Micro-constants.
    # Three transit compartments between depot and central (4 first-order
    # transfers, shared rate constant ktr = (3 + 1) / MTT = 4 / MTT).
    ktr <- 4 / mtt
    ka <- ktr
    kel <- cl / vc
    kel_desrpt <- cl_desrpt / vc_desrpt

    # 3. ODE system (complete conversion from parent to metabolite, fm = 1).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ka * transit3
    d/dt(central) <- ka * transit3 - kel * central
    d/dt(central_desrpt) <- kel * central - kel_desrpt * central_desrpt

    # 4. Bioavailability (anchor F = 1 with IIV).
    f(depot) <- exp(lfdepot + etalfdepot)

    # 5. Observations and combined additive + proportional residual error.
    # Dose in mg and volumes in L yield concentrations in mg/L (= ug/mL).
    Cc <- central / vc
    Cc_desrpt <- central_desrpt / vc_desrpt

    Cc ~ add(addSd) + prop(propSd)
    Cc_desrpt ~ add(addSd_desrpt) + prop(propSd_desrpt)
  })
}
