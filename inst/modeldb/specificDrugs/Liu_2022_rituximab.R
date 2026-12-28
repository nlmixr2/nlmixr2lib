Liu_2022_rituximab <- function() {
  description <- "Two-compartment population PK model of rituximab in adults with newly diagnosed diffuse large B-cell lymphoma (DLBCL) on triweekly R-CHOP (375 mg/m^2 every 3 weeks), with a power effect of body surface area on clearance and Ann Arbor stage III and stage IV effects on the intercompartmental clearance (Liu 2022)."
  reference <- "Liu S, Wang Z, Chen R, et al. Rituximab exposure-response in triweekly R-CHOP treatment in DLBCL: A loading dose is recommended to improve clinical outcomes. Clin Transl Sci. 2022;15(3):680-690. doi:10.1111/cts.13186"
  vignette <- "Liu_2022_rituximab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area at baseline",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, (BSA / 1.64)^1.32 (Liu 2022 Table 3 'dCl-BSA' = 1.32). The centring value is not printed; 1.64 m^2 is the cohort mean BSA (Table 1). Centring at 1.64 reproduces the Table 2 trough means, whereas the uncentred form BSA^1.32 halves them. BSA formula unspecified in the source.",
      source_name = "BSA"
    ),
    ANN_ARBOR_LT3 = list(
      description = "Ann Arbor stage I or II indicator (1 = stage I/II, 0 = stage III or IV)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage III or IV)",
      notes = "Used together with ANN_ARBOR_LT4 to decompose the three-level tumour-stage covariate of Liu 2022 (stage I/II reference, stage III, stage IV): stage III = ANN_ARBOR_LT4 - ANN_ARBOR_LT3, stage IV = 1 - ANN_ARBOR_LT4. 54 of 121 patients (44.6%) were stage I/II (Table 1).",
      source_name = "stage (tumour stage I/II, III, IV)"
    ),
    ANN_ARBOR_LT4 = list(
      description = "Ann Arbor stage below IV indicator (1 = stage I, II or III, 0 = stage IV)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (stage IV)",
      notes = "Stage IV (49 of 121 patients, 40.5%) multiplies CL2 by exp(-0.49); stage III (18 patients, 14.9%) by exp(0.77) (Liu 2022 Table 3 'dCl2-stage IV' and 'dCl2-stage III'). Exponential form for a categorical covariate is the Phoenix NLME default and is assumed; the source prints only the coefficients.",
      source_name = "stage (tumour stage I/II, III, IV)"
    )
  )

  compartmentData <- list(
    central = list(analyte = "rituximab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "rituximab", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 121L,
    n_studies = 1L,
    age_range = "18-78 years",
    age_mean = "54 years",
    bmi_mean = "22.79 kg/m^2 (range 16.56-32.46)",
    bsa_mean = "1.64 m^2 (range 1.25-2.06)",
    sex_female_pct = 56.2,
    race_ethnicity = "Chinese (single centre in Guangzhou, China); not otherwise reported",
    disease_state = "Newly diagnosed, previously untreated CD20-positive diffuse large B-cell lymphoma. Stage I/II 44.6%, stage III 14.9%, stage IV 40.5%; non-GCB type 57.9%; IPI 0-1 46.3%, IPI 2-3 43.0%, IPI 4-5 10.7%.",
    dose_range = "Rituximab 375 mg/m^2 IV every 3 weeks with CHOP (R-CHOP).",
    regions = "China (Sun Yat-Sen University Cancer Center; ChiCTR1800017001).",
    sampling = "Peak (about 0-2 h after the end of infusion) and trough (immediately before the next infusion) samples in cycles 1-5, plus about 40 opportunistic samples at other times.",
    assay = "Solid-phase ELISA (Matriks Biotek SHIKARI Q-RITUX).",
    notes = "Prospective observational exposure-response study (Liu 2022 Table 1 baseline characteristics). Population PK in Phoenix NLME 1.3. The exposure-response analyses (conditional logistic regression, ROC cutoff of 18.40 ug/mL for the cycle-1 trough, Cox models, and a multiple linear regression of the cycle-1 trough) are statistical summaries without a structural model and are not packaged."
  )

  ini({
    # Liu 2022 Table 3, final model. Typical subject: BSA 1.64 m^2, stage I/II.
    lcl <- log(0.32); label("Clearance CL (L/day)") # Table 3 'tvCl (L/d)' = 0.32
    lvc <- log(3.43); label("Central volume V (L)") # Table 3 'tvV (L)' = 3.43
    lvp <- log(7.37); label("Peripheral volume V2 (L)") # Table 3 'tvV2 (L)' = 7.37
    lq <- log(0.65); label("Intercompartmental clearance CL2 (L/day)") # Table 3 'tvCl2 (L/d)' = 0.65

    cov_bsa_cl <- 1.32; label("Power exponent of (BSA/1.64) on CL (unitless)") # Table 3 'dCl-BSA' = 1.32
    cov_ann_arbor_stage3_q <- 0.77; label("Stage III effect on CL2, exp(theta) multiplier (unitless)") # Table 3 'dCl2-stage III' = 0.77
    cov_ann_arbor_stage4_q <- -0.49; label("Stage IV effect on CL2, exp(theta) multiplier (unitless)") # Table 3 'dCl2-stage IV' = -0.49

    # Interindividual variability (Table 3 omega^2, exponential); no CL2 IIV reported.
    etalcl ~ 0.06 # Table 3 'omega2 CL' = 0.06
    etalvc ~ 0.08 # Table 3 'omega2 V' = 0.08
    etalvp ~ 0.29 # Table 3 'omega2 V2' = 0.29

    # Phoenix additive + multiplicative error: var = sigma^2 + (CMultStdev * C)^2.
    addSd <- 3.34; label("Additive residual SD (ug/mL)") # Table 3 'sigma add+Mult' = 3.34
    propSd <- 0.17; label("Proportional residual SD (fraction)") # Table 3 'tvCMultStdev' = -0.17 (sign irrelevant; enters squared)
  })

  model({
    stage3 <- ANN_ARBOR_LT4 - ANN_ARBOR_LT3
    stage4 <- 1 - ANN_ARBOR_LT4

    cl <- exp(lcl + etalcl) * (BSA / 1.64)^cov_bsa_cl
    vc <- exp(lvc + etalvc)
    vp <- exp(lvp + etalvp)
    q <- exp(lq) * exp(cov_ann_arbor_stage3_q * stage3 + cov_ann_arbor_stage4_q * stage4)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
