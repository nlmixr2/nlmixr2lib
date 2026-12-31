Wu_2026_belimumab <- function() {
  description <- "Two-compartment population PK model for intravenous and subcutaneous belimumab in paediatric patients (6-18 years) with systemic lupus erythematosus from the global PLUTO IV and PLUTO SC studies and two Chinese paediatric IV/SC studies (Wu 2026). First-order SC absorption with a fixed lag time and bioavailability. Body weight scales CL and Q (shared exponent) and Vc and Vp (shared exponent); baseline IgG and albumin act on CL. A mainland-Chinese-study factor multiplies every predicted concentration by 0.66 (a 34% systematic concentration shift, not a change in a disposition parameter). Combined proportional + additive residual error with separate proportional SDs for the IV and SC datasets."
  reference <- paste(
    "Wu J, Dimelow R, Marshall S, Zhou X. Population Pharmacokinetics of",
    "Intravenous and Subcutaneous Belimumab, and Clinical Response Prediction",
    "in Chinese Pediatric Patients with Systemic Lupus Erythematosus.",
    "Drugs R D. 2026. doi:10.1007/s40268-026-00549-6.",
    "Final PK parameters: Table 2.",
    sep = " "
  )
  vignette <- "Wu_2026_belimumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central")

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
      notes = "Source column WTBLPS ('baseline body weight per study'). In the two Chinese paediatric studies, where the same patients switched from IV to SC, body weight was re-baselined at the start of the SC study (Discussion). Power effects on CL and Q (shared exponent 0.434) and on Vc and Vp (shared exponent 0.747), reference 53.1 kg (Table 2; the median of the 120-patient PK population, Table 1). Body weight was preferred over fat-free mass because the SC regimen uses weight bands; the two fitted equally well (Table S5).",
      source_name = "WTBLPS"
    ),
    IMMUNOGLOBULIN_G = list(
      description = "Baseline serum immunoglobulin G",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column IGGBLPS ('baseline IgG per study'); re-baselined at the start of the Chinese paediatric SC study like body weight. Power effect on CL with exponent 0.405, reference 12.53 g/L (Table 2).",
      source_name = "IGGBLPS"
    ),
    ALB = list(
      description = "Baseline serum albumin before any belimumab treatment",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column ALBBL. Pre-treatment value, not re-baselined between the Chinese IV and SC studies (Methods). Power effect on CL with exponent -0.889, reference 43 g/L (Table 2).",
      source_name = "ALBBL"
    ),
    REGION_CHINA = list(
      description = "Mainland Chinese study indicator (1 = participant of a mainland Chinese paediatric study, 0 = global PLUTO studies)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (global PLUTO IV and PLUTO SC studies)",
      notes = "Source column REGCN, 'mainland Chinese regional study effect (defined as 0 for non-mainland-Chinese and 1 for mainland Chinese in dataset)' (Table 2 footnote). Acts on the individual prediction, not on a PK parameter: every predicted concentration is multiplied by 0.66 when REGION_CHINA = 1 (34% lower; Table 2 row 'IPRED x theta_REGCN'). The paper finds no physiological or bioanalytical explanation (all paediatric samples were assayed in the same laboratory) and attributes it to unmeasured study-operational factors (Discussion). Set to 1 to reproduce the paper's Chinese-patient exposure simulations (Table 3, Table S7), which include the shift.",
      source_name = "REGCN"
    ),
    ROUTE_IV = list(
      description = "IV-dataset indicator (1 = observation from an IV study or study phase, 0 = from an SC study or phase)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SC dataset)",
      notes = "Selects the proportional residual SD: IV datasets sigma^2 = 0.0833, SC datasets sigma^2 = 0.0325 (Table 2). Per-record, not per-subject: the Chinese paediatric patients contributed IV observations in the IV study and SC observations after switching to SC. Does not affect any structural parameter; the dose target (central for IV, depot for SC) is set by the event's cmt.",
      source_name = "IV studies / SC studies"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Baseline fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Alternative allometric size descriptor in the candidate base models (Table S5, reference 35.61 kg); fitted as well as body weight but body weight was retained because SC dosing uses weight bands (Results)."
    ),
    AGE = list(
      description = "Baseline age per study",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column AGEBLPS. Screened on Fsc, CL, Vc and Vp in the stepwise search (Table S3); not selected (Table S6)."
    ),
    WBC = list(
      description = "Baseline white blood cell count per study",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column WBCBLPS. Entered on Fsc in forward inclusion step 4 (dOFV -8.84) and removed in backward elimination (Table S6)."
    ),
    SCORE_SLEDAI = list(
      description = "Baseline SELENA-SLEDAI score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Source column SSBL. Screened on Fsc, CL, Vc and Vp (Table S3); not selected (Table S6). Complement C3 and C4, anti-dsDNA and immunosuppressant, antimalarial, NSAID and steroid comedication were screened and not selected as well."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 120L,
    n_studies = 4L,
    n_observations = 1003L,
    age_range = "6-18 years (median 14.0)",
    weight_range = "17.0-85.5 kg (median 53.15)",
    sex_female_pct = 83.3,
    race_ethnicity = "Not tabulated by race; 42 participants (35%) were enrolled in the two mainland Chinese studies (26 in the IV study, 16 of whom also contributed SC data).",
    disease_state = "Paediatric systemic lupus erythematosus.",
    dose_range = "IV 10 mg/kg every 2 weeks for 3 doses then every 4 weeks (PLUTO IV; Chinese paediatric IV study for 48-52 weeks); SC 200 mg with weight-band intervals: weekly for >= 50 kg, every 10 days for 30 to < 50 kg, every 2 weeks for 15 to < 30 kg (PLUTO SC; Chinese paediatric SC study for 12 weeks after the IV study).",
    regions = "Global (PLUTO IV NCT01649765 / BEL114055, PLUTO SC NCT04179032 / 200908) and mainland China (NCT04908865 / 213560 IV, NCT05917288 / 217091 SC).",
    fat_free_mass_range = "12.56-61.22 kg (median 35.48)",
    igg_range = "3.79-31.20 g/L (median 12.52)",
    albumin_range = "24-53 g/L (median 44.0)",
    notes = "Table 1 and Table S2. Participants by study: PLUTO IV 53, PLUTO SC 25, Chinese paediatric IV 26, Chinese paediatric SC 16 (the same patients after switching from IV). Samples below the 0.1 ug/mL LLOQ (3 of 1003) were excluded; all paediatric samples were assayed at LabCorp Chantilly."
  )

  ini({
    # Table 2 (final model, NONMEM ADVAN6, FOCEI). Published in mL/day and mL;
    # divided by 1000 here to give L/day and L, so central / vc is in
    # mg/L = ug/mL. Reference patient: WT 53.1 kg, IgG 12.53 g/L, albumin
    # 43 g/L, global (non-mainland-Chinese) study.
    lcl <- log(0.158); label("Clearance for the reference patient (L/day)") # Table 2 CL = 158 mL/day (RSE 3.9%)
    lvc <- log(1.930); label("Central volume of distribution for the reference patient (L)") # Table 2 Vc = 1930 mL (RSE 4.3%)
    lq <- log(0.695); label("Intercompartmental clearance for the reference patient (L/day)") # Table 2 Q = 695 mL/day (RSE 26.9%)
    lvp <- log(2.000); label("Peripheral volume of distribution for the reference patient (L)") # Table 2 Vp = 2000 mL (RSE 8.6%)
    lka <- log(0.34); label("First-order SC absorption rate constant (1/day)") # Table 2 Ka = 0.34 1/day (RSE 20.9%)
    ltlag <- fixed(log(0.179)); label("SC absorption lag time (day)") # Table 2 Alag = 0.179 day (Fixed)
    lfdepot <- log(0.779); label("SC bioavailability (fraction)") # Table 2 Fsc = 77.9% (RSE 4.0%)

    cov_wt_cl <- 0.434; label("Power exponent of body weight on CL and Q (unitless)") # Table 2 '(WTBLPS/53.1)^theta' = 0.434 on CL and Q (RSE 23.5%)
    cov_wt_vc <- 0.747; label("Power exponent of body weight on Vc and Vp (unitless)") # Table 2 '(WTBLPS/53.1)^theta' = 0.747 on Vc and Vp (RSE 10.8%)
    cov_immunoglobulin_g_cl <- 0.405; label("Power exponent of baseline IgG on CL (unitless)") # Table 2 '(IGGBLPS/12.53)^theta' = 0.405 (RSE 13.4%)
    cov_alb_cl <- -0.889; label("Power exponent of baseline albumin on CL (unitless)") # Table 2 '(ALBBL/43)^theta' = -0.889 (RSE 29.2%)
    cov_region_china_cc <- 0.66; label("Multiplicative factor on all predicted concentrations in mainland Chinese studies (unitless)") # Table 2 'IPRED x theta_REGCN' = 0.66 (RSE 7.9%)

    # Table 2 between-subject variability (omega^2): CL 0.0645, Cov(CL, Vc)
    # 0.0326, Vc 0.0575, Vp 0.249. No IIV on Q, Ka or Fsc (Methods).
    etalcl + etalvc ~ c(
      0.0645,
      0.0326, 0.0575
    )
    etalvp ~ 0.249 # Table 2 omega2 Vp = 0.249 (RSE 31.1%)

    # Table 2 residual error y = f + f * eps_prop + eps_add (sigma^2 reported)
    propSd_Cc_iv <- 0.28862; label("Proportional residual SD, IV datasets (fraction)") # Table 2 sigma2 prop (IV studies) = 0.0833; sqrt = 0.28862
    propSd_Cc_sc <- 0.18028; label("Proportional residual SD, SC datasets (fraction)") # Table 2 sigma2 prop (SC studies) = 0.0325; sqrt = 0.18028
    addSd <- fixed(0.1); label("Additive residual SD (ug/mL)") # Table 2 sigma2 add = 0.01 (Fixed); sqrt = 0.1 ug/mL = LLOQ (Methods)
  })
  model({
    # Covariate effects (Table 2)
    wt_cl <- (WT / 53.1)^cov_wt_cl
    wt_vc <- (WT / 53.1)^cov_wt_vc
    igg_cl <- (IMMUNOGLOBULIN_G / 12.53)^cov_immunoglobulin_g_cl
    alb_cl <- (ALB / 43)^cov_alb_cl

    cl <- exp(lcl + etalcl) * wt_cl * igg_cl * alb_cl
    vc <- exp(lvc + etalvc) * wt_vc
    q <- exp(lq) * wt_cl
    vp <- exp(lvp + etalvp) * wt_vc
    ka <- exp(lka)
    tlag <- exp(ltlag)
    fdepot <- exp(lfdepot)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag

    # dose mg, vc L -> mg/L = ug/mL; the mainland-Chinese-study factor scales
    # the individual prediction (Table 2 'IPRED x theta_REGCN'), and the
    # residual error is applied to the scaled prediction.
    Cc <- central / vc * cov_region_china_cc^REGION_CHINA

    propSd <- propSd_Cc_sc + (propSd_Cc_iv - propSd_Cc_sc) * ROUTE_IV
    Cc ~ prop(propSd) + add(addSd)
  })
}
