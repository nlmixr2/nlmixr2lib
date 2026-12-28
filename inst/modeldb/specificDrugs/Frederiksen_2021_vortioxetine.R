Frederiksen_2021_vortioxetine <- function() {
  description <- paste(
    "Joint parent + metabolite population PK model for oral vortioxetine and",
    "its major CYP2D6-formed metabolite Lu AA34443, pooled across 29 clinical",
    "pharmacology studies in 1,140 subjects (Frederiksen 2021). The dose",
    "enters a fast-emptying dosing compartment (fixed 100 /h) that splits it:",
    "a fraction Fmet is converted pre-systemically (gut-wall CYP2D6) into a",
    "metabolite absorption depot (ka,met), the rest goes to a vortioxetine",
    "absorption compartment (ka) with an absorption lag on the dose.",
    "Vortioxetine follows a two-compartment model whose clearance is split",
    "into a non-CYP2D6 arm (CLother, stratified by CYP2C19 phenotype, with",
    "age and lean body mass effects) and a CYP2D6 arm (CL_CYP2D6) that forms",
    "Lu AA34443; Lu AA34443 follows its own two-compartment model with a",
    "creatinine-clearance effect on its clearance. Height on the vortioxetine",
    "central volume, and weight on the vortioxetine peripheral and metabolite",
    "central volumes. Shared proportional residual error. CYP2D6 genotype is",
    "NOT a covariate: the paper estimates per-subject CYP2D6 activity",
    "(Fmet x CL_CYP2D6) from the individual random effects."
  )
  reference <- paste(
    "Frederiksen T, Areberg J, Schmidt E, Bjerregaard Stage T, Brosen K.",
    "Quantification of In Vivo Metabolic Activity of CYP2D6 Genotypes and",
    "Alleles Through Population Pharmacokinetic Analysis of Vortioxetine.",
    "Clin Pharmacol Ther. 2021;109(1):150-159. doi:10.1002/cpt.1972.",
    "PMCID: PMC7818194."
  )
  vignette <- "Frederiksen_2021_vortioxetine"
  # Dose in mg and volumes in L give mg/L inside the ODEs; the observation
  # lines multiply by 1000 to report ng/mL. The paper does not print its assay
  # units; ng/mL is the unit of the companion validation analysis that reran
  # this model against vortioxetine TDM concentrations (Frederiksen 2021 Clin
  # Pharmacokinet, doi:10.1007/s40262-021-01026-w).
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  # Supplementary Material (CPT-109-150-s004.docx) prints the seven ODEs:
  # A1 dosing compartment, A2 vortioxetine absorption compartment, A3/A4
  # vortioxetine central/peripheral, A5/A6 Lu AA34443 central/peripheral, A7
  # Lu AA34443 absorption compartment (pre-systemically formed metabolite).
  compartmentData <- list(
    depot = list(analyte = "vortioxetine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "vortioxetine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "vortioxetine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "vortioxetine", units = "mg", specimen = "tissue", verified = TRUE),
    central_luaa34443 = list(analyte = "Lu AA34443", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_luaa34443 = list(analyte = "Lu AA34443", units = "mg", specimen = "tissue", verified = TRUE),
    depot_luaa34443 = list(analyte = "Lu AA34443", units = "mg", specimen = "administration site", verified = TRUE)
  )
  dosing <- "depot"

  covariateData <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effect on the linear CLother scale, centred at the",
        "Table 1 median of 29 years: CLother = (TV_CYP2C19 + 0.157 * (AGE -",
        "29)) * (LBM/55)^1.36. The paper prints the coefficient (Table 2,",
        "0.157) but not the equation; the additive form follows the same",
        "group's sibling tedatioxetine model and is the only one of power /",
        "additive whose explained variance is of the order of the reported",
        "OFV drop (-144). See the vignette 'Covariate functional forms'."
      ),
      source_name = "Age"
    ),
    LBM = list(
      description = "Lean body mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CLother, (LBM/55)^1.36, centred at the Table 1",
        "median 55 kg. Form not printed; a linear-additive reading (1.36 L/h",
        "per kg) gives a negative CLother at the median female LBM of 45 kg,",
        "so the power reading is the only admissible one. Formula for LBM",
        "not stated in the paper."
      ),
      source_name = "LBM"
    ),
    CRCL = list(
      description = "Creatinine clearance (Cockcroft-Gault, raw mL/min, not BSA-normalised)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear additive effect on the Lu AA34443 clearance CLmet, centred at",
        "the Table 1 median 118 mL/min: CLmet = 22.5 + 0.0668 * (CRCL - 118).",
        "Table 2 labels the row 'Creatinine clearance on CLother' but the",
        "Results text ('creatinine clearance on CLmet') and the companion",
        "validation paper both put it on CLmet; this model follows the text.",
        "The power reading (exponent 0.0668) would explain almost none of the",
        "reported OFV drop (-108) and is rejected; see the vignette."
      ),
      source_name = "Creatinine clearance"
    ),
    HT = list(
      description = "Body height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the vortioxetine central volume V3, (HT/171)^1.48, centred at the Table 1 median 171 cm. Form not printed; see the vignette.",
      source_name = "Height"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on the vortioxetine peripheral volume V4, (WT/72)^0.918, and the Lu AA34443 central volume V5, (WT/72)^0.455, centred at the Table 1 median 72 kg. Form not printed; see the vignette.",
      source_name = "Weight"
    ),
    CYP2C19_IM = list(
      description = "CYP2C19 intermediate-metabolizer phenotype (1 = IM, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP2C19 normal metabolizer when CYP2C19_PM = 0)",
      notes = "Selects the CYP2C19 IM typical CLother (8.58 L/h vs 12.5 L/h fixed for NMs; Table 2). Missing phenotypes were imputed as the most frequent category (NM).",
      source_name = "CYP2C19 phenotype"
    ),
    CYP2C19_PM = list(
      description = "CYP2C19 poor-metabolizer phenotype (1 = PM, 0 = other)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (CYP2C19 normal metabolizer when CYP2C19_IM = 0)",
      notes = "Selects the CYP2C19 PM typical CLother (7.70 L/h vs 12.5 L/h fixed for NMs; Table 2).",
      source_name = "CYP2C19 phenotype"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1140L,
    n_studies = 29L,
    age_range = "7-78 years",
    age_median = "29 years (IQR 23-40)",
    weight_range = "23-147 kg",
    weight_median = "72 kg (IQR 62-81)",
    height_range = "125-204 cm",
    height_median = "171 cm (IQR 164-178)",
    lbm_range = "20-85 kg",
    lbm_median = "55 kg (IQR 47-62)",
    crcl_range = "6-412 mL/min (Cockcroft-Gault)",
    crcl_median = "118 mL/min (IQR 100-136)",
    sex_female_pct = 33.3,
    race_ethnicity = c(
      Caucasian = 768,
      Asian = 131,
      `Black or African American` = 238,
      Other = 3
    ),
    disease_state = "Healthy subjects in clinical pharmacology studies (including hepatic-impairment, renal-impairment, elderly and paediatric PK studies; Table S1)",
    dose_range = "Single oral doses 2.5-75 mg and multiple oral doses 2.5-60 mg/day",
    regions = "United States, Europe, China and Japan",
    cyp2d6_phenotype = "UM/NM/IM/PM/missing = 27/688/355/42/28 (DPWG translation; Table S2)",
    cyp2c19_phenotype = "NM/IM/PM/missing = 685/360/60/35",
    notes = paste(
      "28,845 vortioxetine and 27,942 Lu AA34443 plasma concentrations with",
      "dense sampling (Table 1, Table S1). Data on co-administered drugs in",
      "the drug-drug interaction studies were excluded. Missing continuous",
      "covariates were imputed with the median, categorical with the most",
      "frequent value."
    )
  )

  ini({
    # ---- Absorption and pre-systemic metabolite formation ----
    # Supplementary ODEs: A1 empties at a fixed 100 /h, split Fmet to A7 and
    # (1 - Fmet) to A2. The constant 100 is printed in the equations with no
    # estimate, i.e. fixed by design.
    lktr <- fixed(log(100))
    label("Rate constant emptying the dosing compartment (1/h)") # Supplementary Material, dA1/dt = -100*A1*Fmet - 100*A1*(1-Fmet)
    lka <- log(0.160)
    label("Vortioxetine absorption rate constant; ka (1/h)") # Table 2, 'Absorption rate constant, ka': 0.160 (1.6 %RSE)
    lka_luaa34443 <- log(0.281)
    label("Lu AA34443 absorption rate constant out of its absorption compartment; ka,met (1/h)") # Table 2, 'Absorption rate constant, metabolite, ka,met': 0.281 (2.8 %RSE)
    lfm_luaa34443 <- log(0.190)
    label("Fraction of the dose formed pre-systemically into Lu AA34443; Fmet (fraction)") # Table 2, 'Presystemic metabolite formation, Fmet': 0.190 (1.9 %RSE)
    ltlag <- log(0.966)
    label("Absorption lag time; ALAG (h)") # Table 2, 'Lag-time (ALAG)': 0.966 (66.8 %RSE)

    # ---- Vortioxetine disposition ----
    lvc <- log(1510)
    label("Vortioxetine central volume at height 171 cm; V3 (L)") # Table 2, 'Volume of distribution, vortioxetine central compartment, V3': 1,510 (2.4 %RSE)
    lq <- log(21.1)
    label("Vortioxetine inter-compartmental clearance; Q (L/h)") # Table 2, 'Inter-compartmental clearance, vortioxetine, Q': 21.1 (2.9 %RSE)
    lvp <- log(571)
    label("Vortioxetine peripheral volume at weight 72 kg; V4 (L)") # Table 2, 'Volume of distribution, vortioxetine peripheral compartment, V4': 571 (5.8 %RSE)
    lcl_met <- log(13.1)
    label("CYP2D6-mediated vortioxetine clearance forming Lu AA34443; CL_CYP2D6 (L/h)") # Table 2, 'CYP2D6 mediated clearance (CL CYP2D6)': 13.1 (0.8 %RSE)
    lcl_nonmet <- fixed(log(12.5))
    label("Non-CYP2D6 vortioxetine clearance, CYP2C19 NM, age 29 y, LBM 55 kg; CLother (L/h)") # Table 2, 'Non-CYP2D6 mediated clearance (CL other)', 'CYP2C19 normal metabolizers': 12.5 fixed
    cov_cyp2c19_im_cl_nonmet <- 0.6864
    label("Ratio of CYP2C19 IM to NM typical CLother (unitless)") # Table 2, 'CYP2C19 intermediate metabolizers': 8.58 L/h (5.1 %RSE); 8.58/12.5 = 0.6864
    cov_cyp2c19_pm_cl_nonmet <- 0.616
    label("Ratio of CYP2C19 PM to NM typical CLother (unitless)") # Table 2, 'CYP2C19 poor metabolizers': 7.70 L/h (7.1 %RSE); 7.70/12.5 = 0.616
    cov_age_cl_nonmet <- 0.157
    label("Additive age effect on CLother per year above 29 years (L/h/year)") # Table 2, 'Age on CL other': 0.157 (7.2 %RSE)
    cov_lbm_cl_nonmet <- 1.36
    label("Power exponent of LBM (ref 55 kg) on CLother (unitless)") # Table 2, 'LBM on CL other': 1.36 (9.6 %RSE)
    cov_ht_vc <- 1.48
    label("Power exponent of height (ref 171 cm) on V3 (unitless)") # Table 2, 'Height on V3': 1.48 (11.1 %RSE)
    cov_wt_vp <- 0.918
    label("Power exponent of weight (ref 72 kg) on V4 (unitless)") # Table 2, 'Weight on V4': 0.918 (21.0 %RSE)

    # ---- Lu AA34443 disposition ----
    lvc_luaa34443 <- log(155)
    label("Lu AA34443 central volume at weight 72 kg; V5 (L)") # Table 2, 'Volume of distribution, Lu AA34443 central compartment, V5': 155 (3.4 %RSE)
    lq_luaa34443 <- log(7.69)
    label("Lu AA34443 inter-compartmental clearance; Qmet (L/h)") # Table 2, 'Intercompartmental clearance, vortioxetine, Q met': 7.69 (2.8 %RSE)
    lvp_luaa34443 <- log(211)
    label("Lu AA34443 peripheral volume; V6 (L)") # Table 2, 'Volume of distribution, Lu AA34443 peripheral compartment, V6': 211 (0.8 %RSE)
    lcl_luaa34443 <- log(22.5)
    label("Lu AA34443 clearance at creatinine clearance 118 mL/min; CLmet (L/h)") # Table 2, 'Lu AA34443 clearance, CL met': 22.5 (1.8 %RSE)
    cov_crcl_cl_luaa34443 <- 0.0668
    label("Additive creatinine-clearance effect on CLmet per mL/min above 118 mL/min (L/h/(mL/min))") # Table 2, row labelled 'Creatinine clearance on CL other': 0.0668 (6.5 %RSE); applied to CLmet per Results text
    cov_wt_vc_luaa34443 <- 0.455
    label("Power exponent of weight (ref 72 kg) on V5 (unitless)") # Table 2, 'Weight on V5': 0.455 (13.1 %RSE)

    # ---- Between-subject variability ----
    # Table 2 footnote: %CV = sqrt(omega^2) * 100, so omega^2 = (CV/100)^2.
    # Correlations (footnote a) are converted to covariances as
    # rho * sqrt(omega^2_1 * omega^2_2).
    etalka ~ 0.258064 # Table 2, ka IIV 50.8% -> 0.508^2
    etalka_luaa34443 ~ 0.163216 # Table 2, ka,met IIV 40.4% -> 0.404^2
    etaltlag ~ 0.255025 # Table 2, ALAG IIV 50.5% -> 0.505^2
    # Block over (Fmet, V3, CL_CYP2D6): rho(Fmet,V3) = -0.36,
    # rho(Fmet,CL_CYP2D6) = 0.80, rho(CL_CYP2D6,V3) = 0.22.
    etalfm_luaa34443 + etalvc + etalcl_met ~ c(
      0.312481, # Fmet IIV 55.9% -> 0.559^2
      -0.0605732, 0.090601, # -0.36*0.559*0.301; V3 IIV 30.1% -> 0.301^2
      0.1931904, 0.02860704, 0.186624 # 0.80*0.559*0.432; 0.22*0.432*0.301; CL_CYP2D6 IIV 43.2% -> 0.432^2
    )
    etalq ~ 0.570025 # Table 2, Q IIV 75.5% -> 0.755^2
    etalvp ~ 0.368449 # Table 2, V4 IIV 60.7% -> 0.607^2
    etalcl_nonmet ~ 0.343396 # Table 2, CLother IIV 58.6% (shared by the three CYP2C19 groups) -> 0.586^2
    etalq_luaa34443 ~ 0.020449 # Table 2, Qmet IIV 14.3% -> 0.143^2
    # Block over (V5, CLmet): rho(CLmet,V5) = 0.99.
    etalvc_luaa34443 + etalcl_luaa34443 ~ c(
      0.068121, # V5 IIV 26.1% -> 0.261^2
      0.07079886, 0.075076 # 0.99*0.261*0.274; CLmet IIV 27.4% -> 0.274^2
    )
    etalvp_luaa34443 ~ 0.036481 # Table 2, V6 IIV 19.1% -> 0.191^2

    # ---- Residual error ----
    # One proportional error (Table 2, footnote b: %CV = sqrt(sigma^2) * 100)
    # applies to both analytes; nlmixr2 needs one parameter per endpoint, so
    # the shared estimate is written into both.
    propSd <- 0.221
    label("Vortioxetine proportional residual SD (fraction)") # Table 2, 'Residual error (proportional)': 22.1 (0.1 %RSE); single shared sigma
    propSd_luaa34443 <- 0.221
    label("Lu AA34443 proportional residual SD; same estimate as vortioxetine (fraction)") # Table 2, 'Residual error (proportional)': 22.1 (0.1 %RSE); single shared sigma
  })

  model({
    # Individual parameters
    ktr <- exp(lktr)
    ka <- exp(lka + etalka)
    ka_luaa34443 <- exp(lka_luaa34443 + etalka_luaa34443)
    # Exponential IIV on Fmet as stated in Methods ('exponential terms on
    # individual model parameters'); no upper bound is printed.
    fm_luaa34443 <- exp(lfm_luaa34443 + etalfm_luaa34443)
    tlag <- exp(ltlag + etaltlag)

    vc <- exp(lvc + etalvc) * (HT / 171)^cov_ht_vc
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp) * (WT / 72)^cov_wt_vp
    cl_met <- exp(lcl_met + etalcl_met)
    # CYP2C19 group typical value (12.5 / 8.58 / 7.70 L/h), additive age
    # deviation on the linear scale, power LBM scaling, then log-normal IIV.
    tvcl_nonmet <- exp(lcl_nonmet) * cov_cyp2c19_im_cl_nonmet^CYP2C19_IM *
      cov_cyp2c19_pm_cl_nonmet^CYP2C19_PM
    cl_nonmet <- (tvcl_nonmet + cov_age_cl_nonmet * (AGE - 29)) *
      (LBM / 55)^cov_lbm_cl_nonmet * exp(etalcl_nonmet)

    vc_luaa34443 <- exp(lvc_luaa34443 + etalvc_luaa34443) * (WT / 72)^cov_wt_vc_luaa34443
    q_luaa34443 <- exp(lq_luaa34443 + etalq_luaa34443)
    vp_luaa34443 <- exp(lvp_luaa34443 + etalvp_luaa34443)
    cl_luaa34443 <- (exp(lcl_luaa34443) + cov_crcl_cl_luaa34443 * (CRCL - 118)) *
      exp(etalcl_luaa34443)

    # Concentrations in mg/L for the clearance-parameterised ODEs
    cc_mgl <- central / vc
    cp_mgl <- peripheral1 / vp
    cc_luaa34443_mgl <- central_luaa34443 / vc_luaa34443
    cp_luaa34443_mgl <- peripheral1_luaa34443 / vp_luaa34443

    # Supplementary Material ODEs, A1..A7
    d/dt(depot) <- -ktr * depot * fm_luaa34443 - ktr * depot * (1 - fm_luaa34443)
    d/dt(transit1) <- ktr * depot * (1 - fm_luaa34443) - ka * transit1
    d/dt(central) <- ka * transit1 - q * cc_mgl + q * cp_mgl - cl_nonmet * cc_mgl - cl_met * cc_mgl
    d/dt(peripheral1) <- q * cc_mgl - q * cp_mgl
    d/dt(central_luaa34443) <- cl_met * cc_mgl + ka_luaa34443 * depot_luaa34443 -
      q_luaa34443 * cc_luaa34443_mgl + q_luaa34443 * cp_luaa34443_mgl -
      cl_luaa34443 * cc_luaa34443_mgl
    d/dt(peripheral1_luaa34443) <- q_luaa34443 * cc_luaa34443_mgl - q_luaa34443 * cp_luaa34443_mgl
    d/dt(depot_luaa34443) <- ktr * depot * fm_luaa34443 - ka_luaa34443 * depot_luaa34443

    alag(depot) <- tlag

    # Observations in ng/mL (mg/L x 1000). Lu AA34443 is in vortioxetine-mass
    # equivalents (no molar-mass factor on the formation fluxes).
    Cc <- 1000 * cc_mgl
    Cc_luaa34443 <- 1000 * cc_luaa34443_mgl
    Cc ~ prop(propSd)
    Cc_luaa34443 ~ prop(propSd_luaa34443)
  })
}
