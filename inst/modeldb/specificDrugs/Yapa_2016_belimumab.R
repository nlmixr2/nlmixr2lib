Yapa_2016_belimumab <- function() {
  description <- "Linear two-compartment population PK model for belimumab after subcutaneous and intravenous administration in healthy US and Japanese adults, with first-order SC absorption + lag time, allometric body-weight scaling on CL/Vc/Q/Vp, baseline BMI on Vc and Vp and baseline albumin on CL (Yapa 2016, reduced covariate model used for the SLE exposure simulations)"
  reference <- "Yapa SWS, Roth D, Gordon D, Struemper H. Comparison of intravenous and subcutaneous exposure supporting dose selection of subcutaneous belimumab systemic lupus erythematosus Phase 3 program. Lupus. 2016;25(13):1448-1455. doi:10.1177/0961203316642309"
  vignette <- "Yapa_2016_belimumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "belimumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "belimumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "belimumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline body weight (BBWT in the source); fixed allometric power effects on CL and Q (0.75) and on Vc and Vp (1.00), reference 70 kg (Supplementary Table 1S).",
      source_name = "BBWT"
    ),
    BMI = list(
      description = "Baseline body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline BMI (BBMI in the source); one estimated power exponent (THETA(16)) shared by Vc and Vp, reference 25.6 kg/m^2 (Supplementary Table 1S).",
      source_name = "BBMI"
    ),
    ALB = list(
      description = "Baseline serum albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline albumin (BALB in the source); estimated power effect on CL, reference 42 g/L (Supplementary Table 1S).",
      source_name = "BALB"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Baseline creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "In the full covariate model only: power effect on CL, (BCRC/91.7)^-0.0444; removed by backward elimination and absent from the reduced model (Supplementary Table 1S).",
      source_name = "BCRC"
    ),
    IMMUNOGLOBULIN_G = list(
      description = "Baseline serum immunoglobulin G",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "In the full covariate model only: power effect on CL, (BIGG/11.4)^0.178; removed by backward elimination (Supplementary Table 1S).",
      source_name = "BIGG"
    ),
    SEXF = list(
      description = "Sex (1 = female)",
      units = "(binary)",
      type = "binary",
      reference_category = "male",
      notes = "In the full covariate model only: (1 + 0.0483 x SEX) on Vc and Vp; removed by backward elimination. The source does not state the SEX coding (Supplementary Table 1S).",
      source_name = "SEX"
    ),
    HGB = list(
      description = "Baseline haemoglobin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "In the full covariate model only: power effect on Vc, (BHGB/140)^-0.526; removed by backward elimination (Supplementary Table 1S).",
      source_name = "BHGB"
    ),
    WBC = list(
      description = "Baseline white blood cell count",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = "In the full covariate model only: power effect on Vc, (BWBC/6.2)^-0.195; removed by backward elimination (Supplementary Table 1S).",
      source_name = "BWBC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 134,
    n_studies = 2,
    weight_mean = "76.0 kg (US study), 66.1 kg (Japanese study)",
    sex_female_pct = 44,
    race_ethnicity = "US healthy subjects (n = 118) and Japanese healthy male subjects (n = 16)",
    disease_state = "Healthy adult volunteers",
    dose_range = "Single SC 200 or 240 mg; SC 200 or 240 mg weekly x 4; single IV 200 or 240 mg (1 h infusion).",
    regions = "USA and Japan",
    studies = "BEL114488 / HGS1006-C1105 (NCT01583530, US phase 1, n = 118) and BEL116119 (NCT01516450, Japanese phase 1, n = 16).",
    notes = "Table 1 of Yapa 2016. Sex split is approximate (US study about 1:1 male:female, Japanese study all male). Age and other baseline demographics are not tabulated in the paper. The model was then used to simulate SC 200 mg weekly dosing in the SLE population of the IV phase 3 trials (body-weight tertiles 36-57, 57-70 and 70-165 kg)."
  )

  ini({
    # Reduced SC popPK model, Supplementary Table 1S 'Reduced Model Estimate' column.
    # The source reports volumes and clearances in mL and mL/day; divided by 1000 here (L, L/day).
    lka <- log(0.31); label("Absorption rate constant (1/day)") # Supp. Table 1S THETA(5) reduced: 0.31 day^-1
    lcl <- log(0.209); label("Clearance at 70 kg and albumin 42 g/L (L/day)") # Supp. Table 1S THETA(1) reduced: 209 mL/day
    lvc <- log(3.030); label("Central volume at 70 kg and BMI 25.6 kg/m^2 (L)") # Supp. Table 1S THETA(2) reduced: 3030 mL
    lq <- log(0.618); label("Intercompartmental clearance at 70 kg (L/day)") # Supp. Table 1S THETA(3) reduced: 618 mL/day
    lvp <- log(2.370); label("Peripheral volume at 70 kg and BMI 25.6 kg/m^2 (L)") # Supp. Table 1S THETA(4) reduced: 2370 mL
    lfdepot <- log(0.764); label("Subcutaneous bioavailability (fraction)") # Supp. Table 1S THETA(6) reduced: F1 0.764
    ltlag <- log(0.177); label("SC absorption lag time (day)") # Supp. Table 1S THETA(7) reduced: LAG 0.177 day

    # Fixed allometric exponents, reference 70 kg (Supp. Table 1S; Supplementary Methods)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Supp. Table 1S THETA(8) 0.75 FIX
    cov_wt_vc <- fixed(1.00); label("Allometric exponent of body weight on Vc (unitless)") # Supp. Table 1S THETA(9) 1.00 FIX
    cov_wt_q <- fixed(0.75); label("Allometric exponent of body weight on Q (unitless)") # Supp. Table 1S Q row 0.75 FIX; Supplementary Methods 'BBWT on CL and Q'
    cov_wt_vp <- fixed(1.00); label("Allometric exponent of body weight on Vp (unitless)") # Supp. Table 1S THETA(9) 1.00 FIX

    # Estimated covariate effects (Supp. Table 1S reduced model)
    cov_alb_cl <- -1.09; label("Power exponent of baseline albumin on CL, reference 42 g/L (unitless)") # Supp. Table 1S THETA(12) reduced: -1.09
    cov_bmi_vc <- -0.447; label("Power exponent of baseline BMI on Vc and Vp, reference 25.6 kg/m^2 (unitless)") # Supp. Table 1S THETA(16) reduced: -0.447

    # Inter-individual variability (exponential; variances), Supp. Table 1S reduced model
    etalcl + etalvc ~ c(0.0995,
                        0.0836, 0.187) # Supp. Table 1S OMEGA(1,1), OMEGA(2,1), OMEGA(2,2) reduced
    etalvp + etalq ~ c(0.105,
                       0.0596, 1.05) # Supp. Table 1S OMEGA(3,3), OMEGA(4,3), OMEGA(4,4) reduced
    etalka ~ 0.196 # Supp. Table 1S OMEGA(5,5) reduced

    # Combined proportional + additive residual error (Supp. Table 1S reports variances)
    propSd <- 0.1446; label("Proportional residual error (fraction)") # Supp. Table 1S SIGMA(1) reduced 0.0209 = variance; sqrt = 0.1446
    addSd <- 0.5367; label("Additive residual error (ug/mL)") # Supp. Table 1S SIGMA(2) reduced 0.288 = variance; sqrt = 0.5367
  })

  model({
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (ALB / 42)^cov_alb_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc * (BMI / 25.6)^cov_bmi_vc
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp * (BMI / 25.6)^cov_bmi_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Linear two-compartment model with first-order SC absorption (NONMEM ADVAN4 TRANS4)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot)
    alag(depot) <- exp(ltlag)

    # Dose in mg, vc in L -> mg/L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
