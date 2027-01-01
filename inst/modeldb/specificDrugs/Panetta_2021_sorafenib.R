Panetta_2021_sorafenib <- function() {
  description <- paste(
    "One-compartment population pharmacokinetic model for oral sorafenib in",
    "children and young adults with refractory or recurrent solid tumors",
    "(ANGIO1 study, N = 35, age 1.1-22.5 years, BSA 0.40-2.81 m^2), fitted",
    "in Monolix 5.1.0 across days 1 and 7 with an absorption lag time",
    "(Tlag = 0.54 h), zero-order absorption duration (Tk0 = 3.25 h),",
    "BSA-normalized apparent central volume (V/F = 85.1 L/m^2) and",
    "apparent clearance (CL/F = 1.62 L/h/m^2), inter-individual variability",
    "on all four parameters (Tk0 IIV fixed at SD = 0.35), two-occasion",
    "inter-occasion variability on V and CL (days 1 and 7), and combined",
    "additive plus proportional residual error. Oral doses enter central",
    "directly with rate = -2 so rxode2 applies the modelled zero-order",
    "duration dur(central) after alag(central). Companion exposure-toxicity",
    "model: Panetta_2021_sorafenib_hfsr."
  )
  reference <- paste(
    "Panetta JC, Campagne O, Gartrell J, Furman W, Stewart CF.",
    "Pharmacokinetically guided dosing of oral sorafenib in pediatric",
    "hepatocellular carcinoma: A simulation study. Clin Transl Sci.",
    "2021;14(6):2152-2160. doi:10.1111/cts.13069.",
    "Population PK estimates (Day 1 + day 7 fit) from Table 2; structural",
    "diagram in Supporting Information Figure S1; underlying ANGIO1 cohort",
    "previously described in Navid et al. (2013) Clin Cancer Res 19:236-246",
    "and Inaba et al. (2019) Clin Cancer Res 25:7320-7330.",
    sep = " "
  )
  vignette <- "Panetta_2021_sorafenib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(
      analyte = "sorafenib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear body-size scaling of apparent central volume (V = 85.1 * BSA, L)",
        "and apparent clearance (CL = 1.62 * BSA, L/h), matching the BSA-normalized",
        "units in Table 2 (L/m^2 and L/h/m^2). BSA computation formula is",
        "unspecified in Panetta 2021. ANGIO1 cohort median 1.41 m^2, range",
        "0.40-2.81 m^2 (Table 1)."
      ),
      source_name = "BSA"
    ),
    OCC = list(
      description = "Integer sampling-occasion index (1 = day 1, 2 = day 7) for inter-occasion variability on V and CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Two occasions (day 1 and day 7), matching Methods ('on both days 1 and 7",
        "accounting for interoccasion variability') and Table 2 IOV rows for V",
        "(log-scale SD 0.38) and CL (log-scale SD 0.30). Both occasions share a",
        "single variance (occasion 1 estimated, occasion 2 fixed equal). Pass",
        "OCC = 1 for day 1 and OCC = 2 for day 7 (or OCC = 0 to zero the IOV",
        "contribution). Because doses into central carry alag(central) and",
        "dur(central) with rate = -2, give every record (observations included)",
        "the OCC of the interval it belongs to and pass addlKeepsCov = FALSE and",
        "covsInterpolation = 'locf' to rxSolve()."
      ),
      source_name = "Occasion"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "1.1-22.5 years",
    age_median = "12.4 years",
    weight_range = "7.5-149.2 kg",
    weight_median = "46.7 kg",
    bsa_range = "0.40-2.81 m^2",
    bsa_median = "1.41 m^2",
    sex_female_pct = 42.9,
    race_ethnicity = c(White = 71.4, `African American` = 25.7, Hispanic = 2.9),
    disease_state = "Refractory or recurrent pediatric solid tumors (ANGIO1 study cohort, used to simulate pediatric hepatocellular carcinoma dosing)",
    dose_range = "90 mg/m^2 oral twice daily (fixed dosing rounded to nearest 50 mg quarter-tablet or 10 mg capsule) or PK-guided dosing (up to 2-fold adjustment targeting steady-state AUC0-12h of 20-55 h*ug/mL)",
    regions = "United States (St. Jude Children's Research Hospital, Memphis, TN)",
    notes = paste(
      "Baseline demographics from Panetta 2021 Table 1 (N = 35 patients from",
      "the ANGIO1 phase I study of Navid et al. 2013, Clin Cancer Res",
      "19:236-246; sex 20 male / 15 female; race 25 White / 9 African",
      "American / 1 Hispanic). Population PK parameters were re-estimated in",
      "Monolix 5.1.0 on day 1 alone and on combined days 1 and 7 with IOV",
      "(Table 2); this model encodes the combined Day 1 + day 7 fit."
    )
  )

  ini({
    # Structural parameters (Table 2, 'Day 1 + day 7' Estimate column).
    # V and CL are BSA-normalized (L/m^2 and L/h/m^2) and apparent (oral only).
    ltlag <- log(0.54)
    label("Absorption lag time Tlag (h)")  # Table 2, Day 1 + day 7: Tlag = 0.54 h (RSE 0.6%, shrinkage 2.2%)
    ld1 <- log(3.25)
    label("Zero-order absorption duration Tk0 (h)")  # Table 2, Day 1 + day 7: Tk0 = 3.25 h (RSE 2.3%, shrinkage -4.1%)
    lvc <- log(85.1)
    label("Apparent central volume of distribution V/F per BSA (L/m^2)")  # Table 2, Day 1 + day 7: V = 85.1 L/m^2 (RSE 10.5%, shrinkage -6.9%)
    lcl <- log(1.62)
    label("Apparent elimination clearance CL/F per BSA (L/h/m^2)")  # Table 2, Day 1 + day 7: CL = 1.62 L/h/m^2 (RSE 11.9%, shrinkage 6.1%)

    # Inter-individual variability (Table 2, 'Day 1 + day 7' IIV rows).
    # Monolix 5.1.0 reports log-scale standard deviations (omega); squared here
    # to obtain variances. IIV Tk0 = 0.35 has a blank RSE cell in both Day 1
    # and Day 1 + day 7 columns with an identical estimate, so it is held
    # constant; see vignette Assumptions and deviations.
    etaltlag ~ 0.56^2         # Table 2, Day 1 + day 7: IIV Tlag SD = 0.56 (RSE 16.3%)
    etald1   ~ fixed(0.35^2)  # Table 2, Day 1 + day 7: IIV Tk0 SD = 0.35 (blank RSE in both columns)
    etalvc   ~ 0.46^2         # Table 2, Day 1 + day 7: IIV V SD = 0.46 (RSE 26.5%)
    etalcl   ~ 0.54^2         # Table 2, Day 1 + day 7: IIV CL SD = 0.54 (RSE 21.2%)

    # Inter-occasion variability across day 1 (OCC = 1) and day 7 (OCC = 2)
    # (Table 2, 'Day 1 + day 7' IOV rows). Monolix reports log-scale SD (gamma),
    # squared here to variances; occasion 2 shares the occasion 1 variance.
    etaiov_vc_1 ~ 0.38^2         # Table 2, Day 1 + day 7: IOV V SD = 0.38 (RSE 25.9%), occasion 1 (day 1)
    etaiov_vc_2 ~ fixed(0.38^2)  # Table 2, Day 1 + day 7: IOV V SD = 0.38, occasion 2 (day 7, shared variance)
    etaiov_cl_1 ~ 0.30^2         # Table 2, Day 1 + day 7: IOV CL SD = 0.30 (RSE 36.2%), occasion 1 (day 1)
    etaiov_cl_2 ~ fixed(0.30^2)  # Table 2, Day 1 + day 7: IOV CL SD = 0.30, occasion 2 (day 7, shared variance)

    # Combined residual error (Table 2, 'Day 1 + day 7' Residual error rows).
    # Table 2 omits explicit units on the Absolute term; 4.99 is in ng/mL
    # (matching plasma assay concentrations and Figure S2; 4.99 ug/mL would
    # exceed steady-state sorafenib plasma levels).
    addSd <- 4.99
    label("Additive residual error SD (ng/mL)")  # Table 2, Day 1 + day 7: Residual error Absolute = 4.99 (RSE 30.1%)
    propSd <- 0.28
    label("Proportional residual error SD (fraction)")  # Table 2, Day 1 + day 7: Residual error Proportional = 0.28 (RSE 7.9%)
  })

  model({
    # 1. Occasion indicators (OCC = 1 for day 1, OCC = 2 for day 7)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    # 2. Individual PK parameters (BSA-normalized V and CL)
    tlag <- exp(ltlag + etaltlag)
    d1 <- exp(ld1 + etald1)
    vc <- exp(lvc + etalvc + iov_vc) * BSA
    cl <- exp(lcl + etalcl + iov_cl) * BSA

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment disposition with lagged zero-order oral absorption
    #    (Supporting Information Figure S1). Dose directly into central with
    #    rate = -2 so rxode2 applies the modelled duration dur(central).
    d/dt(central) <- -kel * central
    alag(central) <- tlag
    dur(central) <- d1

    # 5. Observation and combined residual error.
    #    Dose in mg and vc in L give central / vc in mg/L (= ug/mL); multiply
    #    by 1000 to report plasma sorafenib concentration in ng/mL.
    Cc <- central / vc * 1000
    Cc ~ add(addSd) + prop(propSd)
  })
}
