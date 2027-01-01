Busse_2021_levofloxacin_midpoint <- function() {
  description <- "Four-compartment mammillary population PK model for intravenous levofloxacin in plasma and in the interstitial space fluid (ISF) of subcutaneous adipose tissue and skeletal muscle, fitted to clinical microdialysis data by the dialysate-corrected mid-interval compartmental analysis (midpoint-CA; Busse 2021). Each microdialysate concentration was divided by the retrodialysis relative recovery of its catheter and attributed to the midpoint of its collection interval, so the ISF concentrations are observed directly as the amounts in the adipose (V3) and muscle (V4) peripheral compartments divided by their volumes; total plasma concentration is central / V1 and a third, unobserved peripheral compartment (V2) completes the disposition. Clearance increases linearly with Cockcroft-Gault creatinine clearance (centred on 82.1 mL/min) and is lower in sepsis; the adipose intercompartmental flow increases linearly with serum albumin (centred on 22.4 g/L). One proportional residual error is shared by all three matrices. The authors judged this approach inferior to the integral-CA model (Busse_2021_levofloxacin_integral) because it inflates the interindividual variability."
  reference <- paste(
    "Busse D, Schaeftlein A, Solms A, Ilia L, Michelet R, Zeitlinger M,",
    "Huisinga W, Kloft C. Which Analysis Approach Is Adequate to Leverage",
    "Clinical Microdialysis Data? A Quantitative Comparison to Investigate",
    "Exposure and Response Exemplified by Levofloxacin. Pharm Res.",
    "2021;38(3):381-395. doi:10.1007/s11095-021-02994-1."
  )
  vignette <- "Busse_2021_levofloxacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total levofloxacin amount in the central compartment V1; central / V1 is the TOTAL plasma concentration (Figure 2 'Ctot')."
    ),
    peripheral1 = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Unobserved ('unspecified') peripheral compartment V2, linked to central by Q1 (Supplementary Table AII footnote; Figure 2)."
    ),
    peripheral2 = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Adipose-tissue-associated peripheral compartment V3, linked to central by Q2. peripheral2 / V3 is the UNBOUND levofloxacin concentration in the ISF of subcutaneous adipose tissue of the thigh (Figure 2 'V3'; Supplementary Table AII footnote 'V3: adipose associated volume of distribution')."
    ),
    peripheral3 = list(
      analyte = "levofloxacin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Muscle-associated peripheral compartment V4, linked to central by Q3. peripheral3 / V4 is the UNBOUND levofloxacin concentration in the ISF of skeletal muscle of the thigh (Figure 2 'V4'; Supplementary Table AII footnote 'V4: muscle associated volume of distribution')."
    )
  )

  covariateData <- list(
    CRCL = list(
      description = "Creatinine clearance by the Cockcroft-Gault formula",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Raw Cockcroft-Gault creatinine clearance in mL/min, NOT BSA-normalised (Table I footnote '*calculated via Cockcroft Gault formula'; body-weight convention not stated). Enters clearance as the linear centred term (1 + cov_crcl_cl * (CRCL - 82.1)), 82.1 mL/min being the cohort median (Table I; Table II footnote a). Cohort 5th-95th percentile 37.3-146 mL/min.",
      source_name = "CLCR"
    ),
    DIS_SEPSIS = list(
      description = "Sepsis indicator (1 = septic patient, 0 = no sepsis)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Time-fixed per subject: 1 for the 7 septic patients of the pooled cohort (Table I), 0 for the soft-tissue-infection, coronary-bypass, lung-surgery and healthy-volunteer subjects. Clearance in septic patients is (1 + cov_sepsis_cl) = 0.472 times that of non-septic patients (Table AII midpoint-CA 'CLsepsis' -52.8%; Supplementary Eq. S2).",
      source_name = "sepsis"
    ),
    ALB = list(
      description = "Serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters the adipose intercompartmental flow Q2 as the linear centred term (1 + cov_alb_q2 * (ALB - 22.4)), 22.4 g/L being the cohort median (Table I; Table II footnote c). Cohort 5th-95th percentile 18.0-57.0 g/L. The linear effect makes Q2 non-positive below 10.2 g/L, far outside the studied range.",
      source_name = "serum albumin concentration"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested as a covariate (Methods 'Nonlinear Mixed-Effects Modelling Analysis') and not retained. Cohort median 61 years (5th-95th percentile 23-89; Table I)."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Tested with allometric exponents fixed to 1 (volumes) and 0.75 (flows) (Supplementary Eq. S4) together with height, BMI and lean body weight, and not retained. Cohort median 75 kg (5th-95th percentile 51-120; Table I)."
    ),
    CRP = list(
      description = "C-reactive protein concentration",
      units = "mg/L",
      type = "continuous",
      notes = "Tested and not retained. Cohort median 6.30 mg/L (5th-95th percentile 0.500-21.3; Table I)."
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Tested as a categorical covariate and not retained. 25 male subjects, reported as 78.1% (Table I)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 4L,
    age_range = "23-89 years (5th-95th percentile; median 61)",
    weight_range = "51-120 kg (5th-95th percentile; median 75)",
    sex_female_pct = 21.9,
    disease_state = "Pooled cohort of four single-centre clinical microdialysis studies: 8 patients with soft tissue infections, 12 patients undergoing coronary bypass surgery, 5 patients undergoing elective lung surgery, 7 healthy volunteers and 7 septic patients (Table I).",
    renal_function = "Cockcroft-Gault creatinine clearance median 82.1 mL/min (5th-95th percentile 37.3-146).",
    albumin = "Serum albumin median 22.4 g/L (5th-95th percentile 18.0-57.0).",
    dose_range = "Single 500 mg levofloxacin intravenous infusion over 30 min (1 h in the lung-surgery patients).",
    regions = "Not stated in the source (four single-centre clinical microdialysis studies, references 10 and 24-26 of the paper).",
    notes = "Plasma sampled up to 24 h (on average 13 samples per subject, n = 39); microdialysate collected over 20-120 min intervals in the ISF of subcutaneous adipose tissue (n = 28) and skeletal muscle (n = 24) of the thigh, with 30-min retrodialysis per catheter. Sex percentage in Table I (78.1% male) is of the 32 subjects with sex recorded (25 / 32). Fitted in NONMEM 7.4.3 with PsN; final estimates and nonparametric bootstrap 95% CIs in Supplementary Table AII."
  )

  ini({
    # Structural disposition parameters (Supplementary Table AII,
    # midpoint-CA column; typical values at CRCL 82.1 mL/min, no sepsis,
    # albumin 22.4 g/L). Compartment numbering: V2 is the unspecified
    # peripheral (linked by Q1), V3 adipose (Q2) and V4 muscle (Q3).
    lcl <- log(7.35); label("Clearance CL at CRCL 82.1 mL/min, no sepsis (L/h)") # Table AII midpoint-CA CL = 7.35 L/h (95% CI 5.51-8.76)
    lvc <- log(4.82); label("Central volume V1 (L)") # Table AII midpoint-CA V1 = 4.82 L (95% CI 1.06-10.1)
    lq <- log(78.5); label("Intercompartmental flow Q1, central to unspecified peripheral (L/h)") # Table AII midpoint-CA Q1 = 78.5 L/h (95% CI 52.7-110)
    lvp <- log(39.6); label("Unspecified peripheral volume V2 (L)") # Table AII midpoint-CA V2 = 39.6 L (95% CI 28.6-54.8)
    lq2 <- log(25.5); label("Intercompartmental flow Q2, central to adipose ISF at albumin 22.4 g/L (L/h)") # Table AII midpoint-CA Q2 = 25.5 L/h (95% CI 3.53-37.9)
    lvp2 <- log(16.9); label("Adipose-associated volume V3 (L)") # Table AII midpoint-CA V3 = 16.9 L (95% CI 2.22-31.2)
    lq3 <- log(10.5); label("Intercompartmental flow Q3, central to muscle ISF (L/h)") # Table AII midpoint-CA Q3 = 10.5 L/h (95% CI 6.38-25.5)
    lvp3 <- log(21.4); label("Muscle-associated volume V4 (L)") # Table AII midpoint-CA V4 = 21.4 L (95% CI 9.20-42.2)

    # Covariate effects (Supplementary Eqs. S2 and S3; Table AII). Linear
    # centred continuous effects and a proportional categorical deviation.
    cov_crcl_cl <- 0.0126; label("Fractional change in CL per mL/min of CRCL from 82.1 mL/min (1/(mL/min))") # Table AII midpoint-CA CL-CLCR = 1.26% per mL/min (95% CI 0.675-2.05%)
    cov_sepsis_cl <- -0.528; label("Fractional change in CL in septic patients (fraction)") # Table AII midpoint-CA CLsepsis = -52.8% (95% CI 8.10-73.6%)
    cov_alb_q2 <- 0.0819; label("Fractional change in Q2 per g/L of albumin from 22.4 g/L (1/(g/L))") # Table AII midpoint-CA Q2-alb = 8.19% per g/L (95% CI 0.122-8.46%)

    # Interindividual variability (Table AII, %CV), exponential model
    # (Supplementary Eq. S1); omega^2 = log(1 + CV^2). No IIV on Q2 in
    # this model.
    etalvc ~ log(1 + 1.43^2) # Table AII midpoint-CA IIV on V1 = 143% CV
    etalvp ~ log(1 + 0.512^2) # Table AII midpoint-CA IIV on V2 = 51.2% CV
    etalvp2 ~ log(1 + 0.958^2) # Table AII midpoint-CA IIV on V3 = 95.8% CV
    etalvp3 ~ log(1 + 0.928^2) # Table AII midpoint-CA IIV on V4 = 92.8% CV
    etalcl ~ log(1 + 0.465^2) # Table AII midpoint-CA IIV on CL = 46.5% CV

    # Residual error: one proportional term for all measurements (Table AII
    # midpoint-CA; Table II footnote 3 'Single residual variability term for
    # all biological matrices'). nlmixr2 needs one parameter per output, so
    # the three terms carry the same value.
    propSd <- 0.303; label("Proportional residual error, total plasma Cc (fraction)") # Table AII midpoint-CA residual 'all measurements' = 30.3% CV
    propSd_Cisf_adipose <- 0.303; label("Proportional residual error, adipose ISF (fraction)") # Table AII midpoint-CA residual 'all measurements' = 30.3% CV
    propSd_Cisf_muscle <- 0.303; label("Proportional residual error, muscle ISF (fraction)") # Table AII midpoint-CA residual 'all measurements' = 30.3% CV
  })

  model({
    # Individual disposition parameters (Supplementary Eqs. S1-S3)
    cl <- exp(lcl + etalcl) * (1 + cov_crcl_cl * (CRCL - 82.1)) * (1 + cov_sepsis_cl * DIS_SEPSIS)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp + etalvp)
    q2 <- exp(lq2) * (1 + cov_alb_q2 * (ALB - 22.4))
    vp2 <- exp(lvp2 + etalvp2)
    q3 <- exp(lq3)
    vp3 <- exp(lvp3 + etalvp3)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2
    k14 <- q3 / vc
    k41 <- q3 / vp3

    d/dt(central) <- -(kel + k12 + k13 + k14) * central + k21 * peripheral1 + k31 * peripheral2 + k41 * peripheral3
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2
    d/dt(peripheral3) <- k14 * central - k41 * peripheral3

    # Total plasma and recovery-corrected unbound ISF concentrations
    # (Figure 2, midpoint-CA)
    Cc <- central / vc
    Cisf_adipose <- peripheral2 / vp2
    Cisf_muscle <- peripheral3 / vp3

    Cc ~ prop(propSd)
    Cisf_adipose ~ prop(propSd_Cisf_adipose)
    Cisf_muscle ~ prop(propSd_Cisf_muscle)
  })
}
