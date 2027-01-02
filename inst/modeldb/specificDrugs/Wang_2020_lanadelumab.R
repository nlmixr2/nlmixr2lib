Wang_2020_lanadelumab <- function() {
  description <- "One-compartment population PK model with first-order subcutaneous absorption and linear clearance for lanadelumab in healthy adults and patients with hereditary angioedema (HAE), with body weight on CL/F and V/F and health status on CL/F, sequentially linked to an indirect-response Imax model of cleaved high-molecular-weight kininogen (cHMWK) in which lanadelumab inhibits the cHMWK formation rate (Wang 2020)"
  reference <- paste(
    "Wang Y, Marier JF, Kassir N, Chang C, Martin P.",
    "Pharmacokinetics, pharmacodynamics, and exposure-response of lanadelumab",
    "for hereditary angioedema.",
    "Clin Transl Sci. 2020;13(6):1208-1216. doi:10.1111/cts.12806.",
    "PopPK estimates from Supplementary Table S11; cHMWK PK/PD estimates from",
    "Supplementary Table S17.",
    sep = " "
  )
  vignette <- "Wang_2020_lanadelumab"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL",
    chmwk = "% cleaved HMWK (cHMWK activity, Western blot)"
  )

  # cHMWK is a single-paper biomarker turnover state; it is kept out of the
  # canonical compartment register until a second model uses it.
  paper_specific_compartments <- c("chmwk")

  compartmentData <- list(
    depot = list(analyte = "lanadelumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lanadelumab", units = "mg", specimen = "plasma", verified = TRUE),
    chmwk = list(
      analyte = "cleaved high-molecular-weight kininogen (cHMWK)",
      units = "% cleaved HMWK",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects normalised to 70 kg: (WT/70)^0.891 on CL/F and (WT/70)^0.717 on V/F",
        "(Supplementary Table S11). Baseline weight in the source analysis (Table S4)."
      ),
      source_name = "WT"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator, 1 = healthy volunteer (study DX-2930-01), 0 = patient with HAE",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (patient with HAE)",
      notes = paste(
        "Multiplies CL/F by 0.870 (Supplementary Table S11 'x If Healthy Subjects') and the cHMWK",
        "formation rate Kin by 0.209 (Supplementary Table S17 'If Healthy'). The cHMWK model was",
        "fitted to patients with HAE only (main text 'PopPK/PD analysis of cHMWK'), so the Kin",
        "effect is applied as printed but has no HAE-free cHMWK data behind it in this paper.",
        "Source covariate: 'health status'."
      ),
      source_name = "health status"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 257L,
    n_studies = 4L,
    age_range = "12-75 years",
    age_median = "mean 39.3 years",
    weight_range = "36.7-178 kg",
    weight_median = "mean 81.2 kg",
    sex_female_pct = 64.6,
    race_ethnicity = "Predominantly White; Black or African American 58% of the healthy-volunteer study (Supplementary Table S3)",
    disease_state = "24 healthy adults and 233 patients with type I or II hereditary angioedema (C1-inhibitor deficiency)",
    dose_range = paste(
      "Single SC 0.1-3 mg/kg (healthy); two SC doses of 30-400 mg 14 days apart (DX-2930-02);",
      "150 mg Q4W, 300 mg Q4W or 300 mg Q2W SC for 26 weeks (HELP); 300 mg Q2W SC (HELP OLE)"
    ),
    regions = "Multinational (North America, Europe and other regions; not itemised)",
    renal_function = "128 (49.8%) mild and 11 (4.3%) moderate renal impairment",
    notes = paste(
      "Pooled phase I (DX-2930-01, NCT01923207), phase Ib (DX-2930-02, NCT02093923), phase III",
      "HELP (DX-2930-03, NCT02586805) and the HELP open-label extension (DX-2930-04, NCT02741596;",
      "data cut-off 1 September 2017). Demographics: main text Results and Supplementary Tables S3-S4.",
      "The cHMWK PK/PD model was fitted to patients with HAE only, driven by the PopPK individual",
      "predictions. Fitted in Phoenix NLME 7.2."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # PopPK -- Supplementary Table S11 (final model). Reference subject:
    # 70 kg patient with HAE.
    # ------------------------------------------------------------------
    lka <- log(0.0179)
    label("First-order SC absorption rate constant ka (1/h)") # Table S11 'Ka (1/h)' = 0.0179
    lcl <- log(0.0249)
    label("Apparent clearance CL/F for a 70 kg patient with HAE (L/h)") # Table S11 'CL/F (L/h)' = 0.0249
    lvc <- log(12.8)
    label("Apparent volume of distribution V/F for a 70 kg subject (L)") # Table S11 'V/F (L)' = 12.8

    cov_wt_cl <- 0.891
    label("Power exponent of WT/70 on CL/F (unitless)") # Table S11 'CL/F x Weight (WT/70)' = 0.891
    cov_wt_vc <- 0.717
    label("Power exponent of WT/70 on V/F (unitless)") # Table S11 'V/F x Weight (WT/70)' = 0.717
    cov_dis_healthy_cl <- 0.870
    label("Multiplicative factor on CL/F for healthy volunteers (unitless)") # Table S11 'x If Healthy Subjects' = 0.870

    # Table S11 prints the PopPK IIV as 'IIV(%)' (29.6, 31.7, 29.6), the main
    # text calls 31.7% and 29.6% the CL/F and V/F variability, and Table S17
    # defines IIV% = 100 * sqrt(exp(omega^2) - 1). The variances below are
    # log(1 + CV^2). (Table S5 labels the same numbers omega^2; the
    # between-subject spread of the post hoc CL/F and V/F in main-text Table 1
    # is consistent only with the CV reading -- see the vignette.)
    etalka ~ 0.08399 # Table S11 Ka 'IIV(%)' = 29.6 -> log(1 + 0.296^2)
    etalcl ~ 0.09575 # Table S11 CL/F 'IIV(%)' = 31.7 -> log(1 + 0.317^2)
    etalvc ~ 0.08399 # Table S11 V/F 'IIV(%)' = 29.6 -> log(1 + 0.296^2)

    addSd <- 0.106
    label("Additive residual error on lanadelumab concentration (ug/mL)") # Table S11 'Additive Error (ug/mL)' = 0.106
    propSd <- 0.1501
    label("Proportional residual error on lanadelumab concentration (fraction)") # Table S11 'Proportional Error (%)' = 15.01

    # ------------------------------------------------------------------
    # cHMWK indirect-response Imax model -- Supplementary Table S17.
    # dchmwk/dt = Kin * (1 - Imax * C^g / (IC50^g + C^g)) - Kout * chmwk
    # ------------------------------------------------------------------
    lkin <- log(11.8)
    label("Zero-order cHMWK formation rate Kin in patients with HAE, as % cleaved HMWK (%/h)") # Table S17 'Kin (%/h)' = 11.8
    cov_dis_healthy_kin <- 0.209
    label("Multiplicative factor on Kin for healthy subjects (unitless)") # Table S17 'If Healthy' = x 0.209
    lkout <- log(0.367)
    label("First-order cHMWK degradation rate constant Kout (1/h)") # Table S17 'Kout (1/h)' = 0.367
    limax <- log(0.537)
    label("Maximum fractional inhibition of Kin by lanadelumab, Imax (fraction)") # Table S17 'Imax (%)' = 53.7
    lic50 <- log(5.71)
    label("Lanadelumab concentration giving half of Imax, IC50 (ug/mL)") # Table S17 'IC50 (ug/mL)' = 5.71
    hill <- 0.432
    label("Hill coefficient (gamma) of the inhibition function (unitless)") # Table S17 'Gamma' = 0.432

    # Table S17 footnote: omega^2 = 0.087 (Kin), 0.155 (Kout), 0.163 (Imax);
    # correlations Kin-Kout -0.0544, Kin-Imax 0.528, Kout-Imax -0.219.
    # Covariance = r * sqrt(omega_i^2 * omega_j^2).
    etalkin + etalkout + etalimax ~ c(
      0.087,
      -0.006317, 0.155,
      0.06288, -0.03481, 0.163
    ) # Table S17 footnote variances and correlations

    propSd_chmwk <- 0.449
    label("Proportional residual error on cHMWK (fraction)") # Table S17 'Proportional Error (%)' = 44.9
  })

  model({
    # PopPK
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * cov_dis_healthy_cl^DIS_HEALTHY
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    # cHMWK turnover
    kin <- exp(lkin + etalkin) * cov_dis_healthy_kin^DIS_HEALTHY
    kout <- exp(lkout + etalkout)
    imax <- exp(limax + etalimax)
    ic50 <- exp(lic50)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    # Dose in mg and volume in L give mg/L = ug/mL.
    Cc <- central / vc

    # Cc can dip just below zero in the solve, and a fractional hill then gives NaN.
    inh <- imax * max(Cc, 0)^hill / (ic50^hill + max(Cc, 0)^hill)
    chmwk(0) <- kin / kout
    d/dt(chmwk) <- kin * (1 - inh) - kout * chmwk

    Cc ~ add(addSd) + prop(propSd)
    chmwk ~ prop(propSd_chmwk)
  })
}
