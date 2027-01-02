Huh_2017_furosemide <- function() {
  description <- paste(
    "Direct Emax population pharmacodynamic (PD) model relating urinary",
    "furosemide excretion rate (ug/min) to fractional excretion of sodium",
    "(FeNa, %) in 10 adult patients with end-stage renal disease (ESRD,",
    "creatinine clearance < 10 mL/min/1.73 m^2) and severe proteinuria",
    "(> 1,000 mg/day) prior to hemodialysis initiation, from a randomized",
    "2-period crossover study of intravenous furosemide 160 mg alone versus",
    "coadministered with oral hydrochlorothiazide 25 mg q6h x 4 (100 mg",
    "total) (Huh 2017, NONMEM v5.0). Final model (Table 3 Model 3; Table 4):",
    "FeNa = Emax * FuER / (ER50 + FuER) + E0, with baseline E0 proportional",
    "to serum creatinine (E0 = theta3 * CREAT * exp(eta_E0) + IOV_E0),",
    "exponential inter-individual variability on Emax, ER50, and E0,",
    "additive inter-occasion variability on E0 across the two crossover",
    "periods, and proportional residual error. Hydrochlorothiazide",
    "coadministration did not significantly influence Emax or ER50 and was",
    "not retained in the final model. PD-only model: urinary furosemide",
    "excretion rate is supplied as the exogenous covariate",
    "EXCR_RATE_FUROSEMIDE_UGMIN.",
    sep = " "
  )

  reference <- paste(
    "Huh W, Oh HY, Han JS, Jang IJ, Yim DS.",
    "Hydrochlorothiazide does not increase furosemide's effects in",
    "end-stage renal disease.",
    "Transl Clin Pharmacol. 2017;25(1):28-33.",
    "doi:10.12793/tcp.2017.25.1.28.",
    sep = " "
  )

  vignette <- "Huh_2017_furosemide"

  units <- list(
    time = "h",
    dosing = "(none; PD-only model fed by exogenous urinary furosemide excretion rate EXCR_RATE_FUROSEMIDE_UGMIN in ug/min)",
    concentration = "(observation fena is fractional excretion of sodium FeNa in %; driving covariate EXCR_RATE_FUROSEMIDE_UGMIN is in ug/min)"
  )

  paper_specific_compartments <- c("fena")

  covariateData <- list(
    EXCR_RATE_FUROSEMIDE_UGMIN = list(
      description = paste(
        "Urinary furosemide excretion rate calculated from urine furosemide",
        "concentration and urine volume over each collection interval",
        "(0-3, 3-6, 6-12, and 12-24 h), supplied as a time-varying exogenous",
        "covariate driving the direct Emax FeNa response."
      ),
      units = "ug/min",
      type = "continuous",
      notes = paste(
        "Set to 0 during baseline (pre-furosemide) urine collection periods.",
        "Figure 1 legend prints 'mg/min', which is a Symbol-font misprint",
        "for 'ug/min': with a 160 mg IV dose and 5.93% +/- 3.87%",
        "(monotherapy) or 6.50% +/- 4.88% (coadministration) urinary",
        "excretion fraction (~9.5-10.4 mg total over 24 h), the plotted",
        "peak excretion rates (~22-24) integrate to ~9.6 mg only in ug/min",
        "(see vignette Assumptions and deviations)."
      ),
      source_name = "FuER"
    ),
    CREAT = list(
      description = "Serum creatinine concentration",
      units = "mg/dL",
      type = "continuous",
      notes = paste(
        "Enters proportionally in baseline FeNa: E0 = exp(le0 + etale0) *",
        "CREAT + etaiov_le0 (Table 3 Model 3; Table 4). Table 1 cohort",
        "range: 7.7-17.7 mg/dL (mean 10.82 mg/dL)."
      ),
      source_name = "SCr"
    ),
    OCC = list(
      description = paste(
        "Integer crossover study period / occasion indicator (1 or 2) for",
        "inter-occasion variability on baseline FeNa (E0)."
      ),
      units = "(count)",
      type = "categorical",
      reference_category = "1 (first crossover occasion; symmetric across occasions 1 and 2)",
      notes = paste(
        "Consumed by the ini() nesting syntax 'etaiov_le0 ~ 1.06 | OCC'",
        "(Huh 2017 Table 4: IOV = OC1 * eta4 + OC2 * eta5 with",
        "omega4^2 = omega5^2 = 1.06). Each subject contributes two 48-h",
        "study occasions (monotherapy vs hydrochlorothiazide coadministration",
        "in randomized order, each comprising 24 h baseline + 24 h PK/PD).",
        "rxode2 draws independent per-subject-occasion values only when at",
        "least one subject has >= 2 OCC levels."
      ),
      source_name = "OC1, OC2"
    )
  )

  covariatesDataExcluded <- list(
    CONMED_THIAZIDE = list(
      description = "Concomitant oral hydrochlorothiazide indicator (1 = 25 mg q6h x 4 coadministered with furosemide, 0 = furosemide monotherapy)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (furosemide monotherapy)",
      notes = paste(
        "Screened on ER50 (Table 3 Model 6, MVO 534.415) and on Emax",
        "(Table 3 Model 7, MVO 534.009) against Model 3 (MVO 531.174);",
        "neither improved MVO (p < 0.01 required dMVO > 6.6) and",
        "hydrochlorothiazide was not retained in the final model."
      ),
      source_name = "Thia"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 10L,
    n_studies = 1L,
    age_range = "42-68 years (Table 1; Methods prose states 56-67 years)",
    sex_female_pct = 20,
    disease_state = paste(
      "End-stage renal disease (ESRD, CLCr < 10 mL/min/1.73 m^2) prior to",
      "first hemodialysis, with severe proteinuria (> 1,000 mg/day; Table 1",
      "range 1152-8970 mg/24 h). Underlying etiology: diabetic nephropathy",
      "(n = 5) or suspected glomerulonephritis (n = 5)."
    ),
    renal_function = paste(
      "SCr 7.7-17.7 mg/dL (mean 10.82 mg/dL); CLCr 1.2-8.1 mL/min/1.73 m^2",
      "(mean 4.88 mL/min/1.73 m^2); 24-h urine protein 1152-8970 mg/24 h",
      "(Table 1)."
    ),
    co_medication = paste(
      "Maintained constant antihypertensive therapy: enalapril (n = 7) or",
      "nifedipine (n = 3). Prior diuretics withheld >= 48 h before study."
    ),
    dose_range = paste(
      "Furosemide 160 mg IV infused over 30 min (in 100 mL 5% dextrose)",
      "alone vs coadministered with oral hydrochlorothiazide 25 mg q6h x 4",
      "(100 mg total) in a randomized 2-period crossover with 24 h washout",
      "plus 24 h second baseline collection (48 h between diuretic doses)."
    ),
    regions = "South Korea (Samsung Medical Center, Seoul)",
    notes = paste(
      "Table 1 lists individual demographics for all 10 subjects (8 M, 2 F).",
      "Non-compartmental furosemide PK (Results): monotherapy AUC24 =",
      "86.7 +/- 49.1 ug*h/mL, CL = 39.2 +/- 18.4 mL/min, t1/2 = 2.47 +/-",
      "0.64 h, fe = 5.93 +/- 3.87%; coadministration AUC24 = 87.8 +/- 37.9",
      "ug*h/mL, CL = 35.3 +/- 13.9 mL/min, t1/2 = 3.01 +/- 0.60 h, fe =",
      "6.50 +/- 4.88%."
    )
  )

  ini({
    # Structural parameters (Huh 2017 Table 4, Final Model / Table 3 Model 3)
    lemax <- log(17.7)
    label("Maximum furosemide-induced increase in FeNa, Emax (%)") # Table 4 theta1 = 17.7 (SE 3.01, 95% CI 11.68-23.72)

    lec50 <- log(5.28)
    label("Urinary furosemide excretion rate producing 50% of Emax, ER50 (ug/min)") # Table 4 theta2 = 5.28 (SE 3.18, 95% CI 0-11.64); units ug/min verified by mass balance

    le0 <- log(0.693)
    label("Baseline FeNa per unit serum creatinine, E0/SCr (%/(mg/dL))") # Table 4 theta3 = 0.693 (SE 0.0767, 95% CI 0.54-0.85)

    # Inter-individual variability (Table 4; exponential IIV on Emax, ER50, E0)
    etalemax ~ 0.0359 # Table 4 omega1^2 'Interindividual variability for Emax' = 0.0359 (SE 0.0341, 95% CI 0-0.104)
    etalec50 ~ 0.354 # Table 4 omega2^2 'Interindividual variability for ER50' = 0.354 (SE 0.299, 95% CI 0-0.952)
    etale0 ~ 0.104 # Table 4 omega3^2 'Interindividual variability for E0' = 0.104 (SE 0.0508, 95% CI 0.002-0.206)

    # Inter-occasion variability (Table 4; additive IOV on E0 across crossover occasions)
    etaiov_le0 ~ 1.06 | OCC # Table 4 omega4^2 = omega5^2 'Interoccasional variability for E0' = 1.06 (SE 0.531, 95% CI 0-2.122)

    # Residual variability (Table 4; proportional error Observed_FeNa = E * (1 + eps))
    propSd <- sqrt(0.0549)
    label("Proportional residual error SD on FeNa (fraction)") # Table 4 sigma^2 'Residual variability' = 0.0549 (SE 0.0133, 95% CI 0.028-0.082); SD = sqrt(0.0549) = 0.2343
  })

  model({
    # Individual PD parameters (Huh 2017 Table 4 Final Model equations)
    # Emax = theta1 * exp(eta1)
    # ER50 = theta2 * exp(eta2)
    # E0   = theta3 * SCr * exp(eta3) + IOV, where IOV = OC1*eta4 + OC2*eta5
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50 + etalec50)
    e0 <- exp(le0 + etale0) * CREAT + etaiov_le0

    # Direct Emax relationship: E = Emax * FuER / (ER50 + FuER) + E0
    fena <- emax * EXCR_RATE_FUROSEMIDE_UGMIN / (ec50 + EXCR_RATE_FUROSEMIDE_UGMIN) + e0

    # Proportional residual error: Observed_FeNa = E * (1 + eps)
    fena ~ prop(propSd)
  })
}
