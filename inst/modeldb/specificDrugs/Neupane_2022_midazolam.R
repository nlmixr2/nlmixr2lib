Neupane_2022_midazolam <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous midazolam with a",
    "one-compartment 1'-hydroxymidazolam (1-OH-midazolam) metabolite in",
    "critically ill, ventilated children (pediatric intensive care) pooled",
    "with otherwise well children receiving a single IV bolus at induction",
    "of anaesthesia for elective day-case surgery (Neupane 2022). Midazolam",
    "clearance scales allometrically with body weight (fixed exponent 0.75,",
    "reference 70 kg) and decreases exponentially with C-reactive protein",
    "(reference 3 mg/L) and with a bespoke cardiovascular status score",
    "(reference 4). Metabolite formation is a first-order rate constant out",
    "of the midazolam central compartment that is part of, not additional",
    "to, the total midazolam clearance; the 1-OH-midazolam volume is set",
    "equal to the midazolam central volume. Log-normal residual error with",
    "separate variances for midazolam in the surgical and the ICU cohort",
    "and one variance for 1-OH-midazolam."
  )
  reference <- paste(
    "Neupane B, Pandya H, Pandya T, Austin R, Spooner N, Rudge J, Mulla H",
    "(2022). Inflammation and cardiovascular status impact midazolam",
    "pharmacokinetics in critically ill children: An observational,",
    "prospective, controlled study. Pharmacol Res Perspect 10(5):e01004.",
    "doi:10.1002/prp2.1004."
  )
  vignette <- "Neupane_2022_midazolam"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "midazolam", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "midazolam", units = "ug", specimen = "plasma", verified = TRUE),
    central_1ohm = list(
      analyte = "1'-hydroxymidazolam",
      units = "ug",
      specimen = "plasma",
      verified = TRUE,
      notes = paste(
        "Held in midazolam-mass units: the source NONMEM code transfers",
        "KMET * A(1) into the metabolite compartment with no molecular-weight",
        "correction, and fits the observed 1-OH-midazolam concentration in",
        "ng/mL directly to A(2) / V1."
      )
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of midazolam clearance only, (WT / 70)^0.75 with",
        "the exponent fixed (Supplement 2 Table S2 $PK; Appendix S2 Results).",
        "Weight scaling of Vc was tested and was not significant, so no other",
        "parameter carries a weight effect."
      ),
      source_name = "WT"
    ),
    CRP = list(
      description = "C-reactive protein, standard assay",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on midazolam clearance, exp(-0.00569 * (CRP - 3))",
        "(Table 3; Table S2 COVSC1 = 3). Measured at least once daily in the",
        "ICU cohort and carried as a time-varying covariate in the source",
        "dataset. Not measured in the surgical (control) cohort, where it was",
        "imputed as 3 mg/L (Table 2)."
      ),
      source_name = "CRP"
    ),
    SCORE_CARDIOVASCULAR_STATUS = list(
      description = paste(
        "Bespoke cardiovascular status score (CV score, also called HD score):",
        "the sum of four items each scored 1-3 (inotrope support, base excess,",
        "volume support, urine output; Table 1); range 4-12, higher = worse",
        "cardiovascular function"
      ),
      units = "(score)",
      type = "count",
      reference_category = NULL,
      notes = paste(
        "Exponential effect on midazolam clearance, exp(-0.147 * (score - 4))",
        "(Table 3 'theta HD'; Table S2 COVSC2 = 4). Derived daily from PICU",
        "monitoring data; time-varying in the source dataset (NONMEM column",
        "HD_FO). Not measured in the surgical (control) cohort, where it was",
        "imputed as 4, the minimum (Table 2)."
      ),
      source_name = "HD_FO"
    ),
    DIS_CRITILL = list(
      description = "Critically ill (pediatric intensive care) cohort indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = critically ill, intubated and ventilated PICU child; 0 = otherwise",
        "well child in the elective day-case surgery (control) cohort. Selects",
        "the midazolam residual-error variance only (Table S2 flag CHT, with",
        "CHT = 1 selecting SIGMA(1,1), the surgical variance; so",
        "CHT = 1 - DIS_CRITILL). No structural parameter depends on it."
      ),
      source_name = "CHT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 89L,
    n_studies = 1L,
    age_range = "1 month to 15 years (median 22 months)",
    weight_range = "2.9-78.4 kg (median 13.7 kg)",
    sex_female_pct = 39.3,
    race_ethnicity = "81 Caucasian, 14 Asian, 2 Afro-Caribbean, 3 mixed ethnicity (counts as reported)",
    disease_state = paste(
      "54 critically ill, intubated and ventilated children on continuous",
      "midazolam infusion in a pediatric ICU (cardiac 42%, respiratory 34%,",
      "neurological 13% primary systems) and 35 otherwise well children",
      "receiving a single IV midazolam bolus before elective day-case",
      "surgery (mainly ENT and urological procedures)"
    ),
    dose_range = paste(
      "Control: single IV bolus 25-50 ug/kg (mean 34.6 ug/kg). ICU: 25-50",
      "ug/kg loading bolus then continuous infusion 50-200 ug/kg/h titrated",
      "to sedation score (mean 129, range 8.33-760 ug/kg/h; mean duration",
      "11.8 h, range 0.25-372 h), with occasional additional boluses"
    ),
    regions = "United Kingdom (single centre, Leicester)",
    notes = paste(
      "626 midazolam and 628 1-OH-midazolam plasma samples (19% and 51% below",
      "LLOQ, handled with the M3 method). Wet whole-blood and dried VAMS",
      "(Mitra) samples were modelled together. Baseline covariates in Table 2;",
      "the abstract swaps the cohort sizes, Table 2 and the Results text give",
      "ICU n = 54 and surgical n = 35."
    )
  )

  ini({
    # Structural parameters -- Table 3 final estimates (THETA scaled by 1000
    # in the NONMEM code because AMT is ng and DV is ng/mL; values here are
    # the L and L/h estimates Table 3 prints).
    lcl <- log(51.2); label("Midazolam clearance CLmid at 70 kg, CRP 3 mg/L, CV score 4 (L/h)") # Table 3 CLmid = 51.2 L/h (RSE 11.6%)
    lvc <- log(9.82); label("Central volume of midazolam and of 1-OH-midazolam Vc (L)") # Table 3 Vc = 9.82 L (RSE 28.9%)
    lq <- log(13.7); label("Midazolam intercompartmental clearance Q (L/h)") # Table 3 Q = 13.7 L/h (RSE 8.62%)
    lvp <- log(9.89); label("Midazolam peripheral volume Vp (L)") # Table 3 Vp = 9.89 (unit printed 'V', read as L; RSE 9.84%)
    lcl_1ohm <- log(29.4); label("1-OH-midazolam clearance CLHmid (L/h)") # Table 3 CLHmid = 29.4 L/h (RSE 31.8%)
    lkmet <- log(0.448); label("Rate constant for conversion of midazolam to 1-OH-midazolam KMET (1/h)") # Table 3 KMET = 0.448 1/h (RSE 18.0%)
    ld1 <- fixed(log(0.0333)); label("Duration of each IV bolus dose, modelled as a short infusion (h)") # Table S2 $THETA TH3 D1 = 0.0333 FIX (2 min)

    # Covariate effects on midazolam clearance -- Table 3
    cov_crp_cl <- -0.00569; label("Exponential effect of CRP on CLmid (L/mg)") # Table 3 theta CRP = -0.00569 L/mg (RSE 16.4%)
    cov_score_cardiovascular_status_cl <- -0.147; label("Exponential effect of CV score on CLmid, per score point (unitless)") # Table 3 theta HD = -0.147 (RSE 18.9%)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CLmid (unitless)") # Table S2 $PK (WT/70)**0.75; fixed per Appendix S2 Results

    # IIV -- Table 3 (variances of exponential IIV)
    etalcl ~ 0.320 # Table 3 'CLmid omega2' = 0.320 (CV 61.4%, shrinkage 8.2%)
    etalvc + etalcl_1ohm ~ c(
      2.12, # Table 3 'Vc omega2' = 2.12 (CV 270%, shrinkage 17.1%)
      2.17, 2.81
    ) # Table 3 'Vc/CLHmid covariance' = 2.17; 'CLHmid omega2' = 2.81 (CV 395%)

    # Residual error -- Table 3 (variances of additive error on log-transformed
    # concentrations, so the SD is sqrt(variance) on the log scale)
    expSd_Cc_hv <- sqrt(0.0444); label("Log-scale residual SD, midazolam, surgical cohort (unitless)") # Table 3 sigma2(mid,surg) = 0.0444 (CV 21.3%)
    expSd_Cc_patient <- sqrt(0.342); label("Log-scale residual SD, midazolam, ICU cohort (unitless)") # Table 3 sigma2(mid,ICU) = 0.342 (CV 63.9%)
    expSd_1ohm <- sqrt(0.299); label("Log-scale residual SD, 1-OH-midazolam, both cohorts (unitless)") # Table 3 sigma2(Hmid) = 0.299 (CV 59.0%)
  })
  model({
    # Midazolam clearance (Table S2 $PK: CL = exp(MU_1 + ETA(1)) * COVINF1 *
    # COVINF2 * (WT/70)**0.75, with COVINFk = exp(COVTHk * (COVk - COVSCk)))
    cl <- exp(lcl + etalcl) * exp(cov_crp_cl * (CRP - 3)) *
      exp(cov_score_cardiovascular_status_cl * (SCORE_CARDIOVASCULAR_STATUS - 4)) *
      (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    cl_1ohm <- exp(lcl_1ohm + etalcl_1ohm)
    kmet <- exp(lkmet)
    d1 <- exp(ld1)

    # Micro-constants as in Table S2: K10 = CL/V1 - KMET and K12 = KMET, so
    # the total first-order loss from the midazolam central compartment is
    # CL/V1 and KMET is the part of it routed to 1-OH-midazolam. The
    # 1-OH-midazolam volume is V1 (K20 = CLHY/V1).
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_1ohm <- cl_1ohm / vc

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_1ohm) <- kmet * central - kel_1ohm * central_1ohm
    dur(central) <- d1

    # ug / L = ng/mL
    Cc <- central / vc
    Cc_1ohm <- central_1ohm / vc

    expSd <- expSd_Cc_hv * (1 - DIS_CRITILL) + expSd_Cc_patient * DIS_CRITILL
    Cc ~ lnorm(expSd)
    Cc_1ohm ~ lnorm(expSd_1ohm)
  })
}
