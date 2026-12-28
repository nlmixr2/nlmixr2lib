Smeets_2022_midazolam <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model for continuous intravenous",
    "midazolam, its metabolite 1-OH-midazolam (1-OH-M) and the secondary",
    "metabolite 1-OH-midazolam-glucuronide (1-OH-MG) in 31 mechanically",
    "ventilated adults with COVID-19 ARDS in the ICU (Smeets 2022). Three",
    "one-compartment models in series: all midazolam clearance forms 1-OH-M,",
    "all 1-OH-M clearance forms 1-OH-MG, and 1-OH-MG is eliminated (NONMEM",
    "ADVAN5, k12 = CL/V, k23 = CLO/VO, k30 = CLG/VG). Metabolite amounts and",
    "concentrations are in midazolam-equivalent mass units, and metabolite",
    "clearances and volumes are apparent values per unknown formation",
    "fraction (a small unmodelled 4-OH-midazolam pathway). Midazolam CL",
    "decreases with time-varying IL-6 (power form, reference 116.5 pg/mL) and",
    "1-OH-MG CL decreases with serum creatinine (power form, reference 96",
    "umol/L). Independent exponential IIV on the three clearances, the two",
    "metabolite IIVs sharing one variance (NONMEM OMEGA SAME). One",
    "proportional residual error shared by all three analytes."
  )
  reference <- paste(
    "Smeets TJL, Valkenburg AJ, van der Jagt M, Koch BCP, Endeman H,",
    "Gommers DAMPJ, Sassen SDT, Hunfeld NGM.",
    "Hyperinflammation Reduces Midazolam Metabolism in Critically Ill Adults",
    "with COVID-19. Clin Pharmacokinet. 2022;61(7):973-983.",
    "doi:10.1007/s40262-022-01122-5.",
    "Correction: Clin Pharmacokinet. 2024;63(7):1065.",
    "doi:10.1007/s40262-024-01389-w."
  )
  vignette <- "Smeets_2022_midazolam"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/L"
  )
  dosing <- "central"

  compartmentData <- list(
    central = list(analyte = "midazolam", units = "mg", specimen = "plasma", verified = TRUE),
    central_1ohm = list(
      analyte = "1-OH-midazolam (midazolam-equivalent mass)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_1ohmg = list(
      analyte = "1-OH-midazolam-glucuronide (midazolam-equivalent mass)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    IL6 = list(
      description = "Plasma interleukin-6 concentration",
      units = "pg/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: the value closest in time to each observation was used",
        "(Methods 'Covariate analysis'). Power effect on midazolam CL,",
        "cl = exp(lcl + etalcl) * (IL6 / 116.5)^cov_il6_cl. The centring value",
        "116.5 pg/mL is the one in the supplementary NONMEM code; Table 2 and",
        "the text round it to 116. The Table 1 cohort median is 109 pg/mL",
        "(range 2-5987). Table 2 labels the unit ng/L, which equals pg/mL."
      ),
      source_name = "IL6"
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: the value closest in time to each observation was used",
        "(Methods 'Covariate analysis'). Power effect on 1-OH-MG CL,",
        "cl_1ohmg = exp(lcl_1ohmg + etalcl_1ohmg) * (CREAT / 96)^cov_creat_cl_1ohmg,",
        "centred on the cohort median 96 umol/L (Table 1; range 33-593).",
        "Patients on continuous renal replacement therapy were excluded."
      ),
      source_name = "CREA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 31,
    n_studies = 1,
    age_range = "25-76 years",
    age_median = "65 years",
    weight_range = "64-143 kg",
    weight_median = "90 kg",
    sex_female_pct = 19.4,
    disease_state = paste(
      "Mechanically ventilated adults with COVID-19 acute respiratory",
      "distress syndrome in a tertiary ICU, sedated with continuous IV",
      "midazolam. Patients on strong CYP3A4 inhibitors or inducers or on",
      "continuous renal replacement therapy were excluded."
    ),
    dose_range = paste(
      "Continuous IV midazolam infusion, median 25 mg/h (range 3-80 mg/h),",
      "median 0.28 mg/kg/h (range 0.03-1.00); median infusion duration 166 h",
      "(range 11-611 h)."
    ),
    regions = "The Netherlands (Erasmus MC, Rotterdam)",
    notes = paste(
      "Demographics from Smeets 2022 Table 1: 25 male / 6 female; BSA 2.10",
      "m^2 (1.73-2.67); APACHE IV 17.3 (2.80-79.0); SOFA 9 (0-16); CRP 201",
      "mg/L (5-692); IL-6 109 pg/mL (2-5987); creatinine 96 umol/L (33-593);",
      "albumin 18 g/L (10-32). Prospective observational study, 31 March to",
      "30 April 2020. 201 weekly routine samples (67 per analyte), 189",
      "after removing BLQ values. NONMEM 7.4.4, FOCE-I."
    )
  )

  ini({
    # Midazolam disposition (Table 2 'Midazolam'; supplement THETA(3), THETA(2))
    lcl <- log(6.7)
    label("Midazolam clearance at IL-6 = 116.5 pg/mL; CL (L/h)") # Table 2: CL = 6.7 L/h (RSE 14.2%)
    lvc <- log(135)
    label("Midazolam volume of distribution; Vd (L)") # Table 2: Vd = 135 L (RSE 19.9%)

    # 1-OH-midazolam disposition, apparent per formation fraction
    # (Table 2 '1-OH-midazolam'; supplement THETA(5) CLO, THETA(4) VO)
    lcl_1ohm <- log(132.0)
    label("1-OH-midazolam apparent clearance; CL/F (L/h)") # Table 2: CL/F = 132.0 L/h (RSE 14.8%)
    lvc_1ohm <- log(443)
    label("1-OH-midazolam apparent volume; Vd/F (L)") # Table 2: Vd/F = 443 L (RSE 23.0%)

    # 1-OH-midazolam-glucuronide disposition, apparent per formation fraction
    # (Table 2 '1-OH-midazolam-glucuronide'; supplement THETA(7) CLG, THETA(6) VG)
    lcl_1ohmg <- log(8.7)
    label("1-OH-midazolam-glucuronide apparent clearance at CREAT = 96 umol/L; CL/F (L/h)") # Table 2: CL/F = 8.7 L/h (RSE 11.1%)
    lvc_1ohmg <- log(100.0)
    label("1-OH-midazolam-glucuronide apparent volume; Vd/F (L)") # Table 2: Vd/F = 100.0 L (RSE 16.6%)

    # Covariate effects (Table 2; supplement THETA(8), THETA(9))
    cov_il6_cl <- -0.29
    label("Power exponent of IL-6 on midazolam CL (unitless)") # Table 2: (IL-6/116)^-0.29, RSE 16.6%
    cov_creat_cl_1ohmg <- -1.24
    label("Power exponent of serum creatinine on 1-OH-MG CL (unitless)") # Table 2: (Creatinine/96)^-1.24, RSE 15.0%

    # IIV (Table 2 'IIV (%)'), reported as CV% = sqrt(exp(omega) - 1); the
    # printed 95% CIs back-solve exactly on that scale (57.9% with RSE 45.0%
    # gives 18.6-85.0%). The two metabolite etas share one variance
    # (supplement: $OMEGA BLOCK(1) SAME for IIV CLO).
    etalcl ~ 0.28911 # Table 2: IIV CL midazolam 57.9% -> log(1 + 0.579^2)
    etalcl_1ohm ~ 0.39596 # Table 2: IIV CL 1-OH-midazolam 69.7% -> log(1 + 0.697^2)
    etalcl_1ohmg ~ 0.39596 # Table 2: IIV CL 1-OH-midazolam-glucuronide 69.7% (same omega as 1-OH-midazolam)

    # Residual error: W = IPRED * THETA(1) with SIGMA 1 FIX, one THETA for all analytes
    propSd <- 0.470
    label("Proportional residual error, all three analytes (fraction)") # Table 2: proportional residual error 47.0% (RSE 6.9%)
  })
  model({
    cl <- exp(lcl + etalcl) * (IL6 / 116.5)^cov_il6_cl
    vc <- exp(lvc)
    cl_1ohm <- exp(lcl_1ohm + etalcl_1ohm)
    vc_1ohm <- exp(lvc_1ohm)
    cl_1ohmg <- exp(lcl_1ohmg + etalcl_1ohmg) * (CREAT / 96)^cov_creat_cl_1ohmg
    vc_1ohmg <- exp(lvc_1ohmg)

    # Metabolites in series; every flux is in midazolam-equivalent mg
    d/dt(central) <- -cl / vc * central
    d/dt(central_1ohm) <- cl / vc * central - cl_1ohm / vc_1ohm * central_1ohm
    d/dt(central_1ohmg) <- cl_1ohm / vc_1ohm * central_1ohm - cl_1ohmg / vc_1ohmg * central_1ohmg

    # mg/L -> ug/L (supplement S1 = V/1000, S2 = VO/1000, S3 = VG/1000)
    Cc <- central / vc * 1000
    Cc_1ohm <- central_1ohm / vc_1ohm * 1000
    Cc_1ohmg <- central_1ohmg / vc_1ohmg * 1000

    # One residual-error THETA serves all three analytes (supplement $ERROR);
    # nlmixr2 needs a distinct name per endpoint, so the metabolites carry
    # model-level copies of propSd.
    propSd_1ohm <- propSd
    propSd_1ohmg <- propSd
    Cc ~ prop(propSd)
    Cc_1ohm ~ prop(propSd_1ohm)
    Cc_1ohmg ~ prop(propSd_1ohmg)
  })
}
