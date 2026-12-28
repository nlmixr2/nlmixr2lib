FDA_2015_mepolizumab_mea115588_iv <- function() {
  description <- paste(
    "Two-compartment population PK model for intravenous mepolizumab (75 mg IV",
    "every 4 weeks) in adults and adolescents with severe eosinophilic asthma",
    "from Phase 3 Study MEA115588 (MENSA; n = 188, 605 plasma concentrations),",
    "with allometric body-weight scaling on CL, Vc, and Vp, baseline serum",
    "albumin and Cockcroft-Gault creatinine clearance power effects on CL,",
    "inter-individual variability on CL, and proportional residual error",
    "(FDA BLA 125526 ORIG-1 Clinical Pharmacology and Pharmacometrics Review,",
    "2015; sponsor GlaxoSmithKline model MEA588IV032.res)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology,",
    "Division of Pharmacometrics. Clinical Pharmacology Review (Pediatric",
    "Clinical Pharmacology Review, PREA): BLA 125526 ORIG-1 (Nucala /",
    "mepolizumab, add-on maintenance treatment for severe eosinophilic asthma).",
    "Reference ID 3787583; signed 2015-07-05; decision date 2015-11-04.",
    "Pharmacometrics Review Section 2.1.1, Table 1 (sponsor GlaxoSmithKline",
    "Phase 3 Study MEA115588 / MENSA, model MEA588IV032.res; CSR MEA115588",
    "Table 10.04). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/125526%20mepolizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  compartmentData <- list(
    central = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power allometric scaling centred on 70 kg with exponents fixed to 0.75",
        "on CL and 1.0 on Vc (V1) and Vp (V2) (Pharmacometrics Review Table 1,",
        "p. 96 / PDF p. 92). Cohort median (range): 77 (42-128) kg."
      ),
      source_name = "WT"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL centred on cohort median 45 g/L with estimated",
        "exponent -0.733 (Pharmacometrics Review Table 1, p. 96 / PDF p. 92).",
        "Cohort median (range): 45 (34-54) g/L."
      ),
      source_name = "ALB"
    ),
    CRCL = list(
      description = "Baseline calculated creatinine clearance (Cockcroft-Gault, raw mL/min, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL centred on cohort median 108 mL/min with estimated",
        "exponent 0.161 (Pharmacometrics Review Table 1, p. 96 / PDF p. 92).",
        "Cohort median (range): 108 (36-233) mL/min; 82% normal, 18% mild",
        "(50-80 mL/min), <1% moderate (<=50 mL/min), 0% severe."
      ),
      source_name = "CRCL"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 188L,
    n_studies = 1L,
    age_range = "13-82 years",
    age_median = "52 years",
    weight_range = "42-128 kg",
    weight_median = "77 kg",
    sex_female_pct = 55,
    disease_state = "Severe eosinophilic asthma (blood eosinophils >= 150 cells/uL at screening or >= 300 cells/uL in prior 12 months)",
    dose_range = "75 mg IV (30-min infusion) every 4 weeks for 32 weeks (8 doses)",
    renal_function = "Baseline Cockcroft-Gault CRCL median 108 (range 36-233) mL/min; 154/188 (82%) normal, 33 (18%) mild (50-80 mL/min), 1 (<1%) moderate (<=50 mL/min), 0 severe",
    albumin_range = "Baseline ALB median 45 (range 34-54) g/L",
    notes = paste(
      "Phase 3 Study MEA115588 (MENSA) IV treatment arm; 188 of 191 randomized",
      "subjects contributed 605 plasma mepolizumab concentrations (median 3",
      "samples per subject; 14 observations excluded). Fitted by sponsor",
      "GlaxoSmithKline in NONMEM (ADVAN3 TRANS4, FOCEI; model MEA588IV032.res).",
      "Demographics from Pharmacometrics Review Section 2.1.1 (p. 95 / PDF p. 91)."
    )
  )

  ini({
    # Structural parameters at reference WT = 70 kg, ALB = 45 g/L, CRCL = 108 mL/min
    # (Pharmacometrics Review Table 1, p. 96 / PDF p. 92; Appendix Table 4.22, p. 77 / PDF p. 73)
    lcl <- log(0.220); label("Clearance CL for a 70 kg subject with ALB 45 g/L and CRCL 108 mL/min (L/day)") # Table 1 'CL [L/Day]' Final Estimate 0.220 (95% CI 0.210-0.232; Theta -4.69 [L/hr], SE 0.0255)
    lvc <- log(4.85);  label("Central volume of distribution V1 for a 70 kg subject (L)")                     # Table 1 'V1 [L]' Final Estimate 4.85 (95% CI 4.06-5.70; Theta 1.58 [L], SE 0.0847)
    lq  <- log(0.123); label("Inter-compartmental clearance Q (L/day)")                                       # Table 1 'Q [L/Day]' Final Estimate 0.123 (95% CI 0.0719-0.254; Theta -5.27 [L/hr], SE 0.317)
    lvp <- log(1.65);  label("Peripheral volume of distribution V2 for a 70 kg subject (L)")                  # Table 1 'V2 [L]' Final Estimate 1.65 (95% CI 1.29-2.33; Theta 0.502 [L], SE 0.153)

    # Allometric body-weight exponents (fixed in NONMEM)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Table 1 'CL~WT' 0.75 FIX
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V1 (unitless)") # Table 1 'V1~WT' 1.0 FIX
    cov_wt_vp <- fixed(1);    label("Allometric exponent of body weight on V2 (unitless)") # Table 1 'V2~WT' 1.0 FIX

    # Estimated covariate power exponents on CL
    cov_alb_cl  <- -0.733; label("Power exponent of serum albumin on CL (unitless)")         # Table 1 'CL~ALB' Theta Estimate -0.733 (SE 0.213, %RSE 29.1; exp(theta) 0.480, 95% CI 0.317-0.729)
    cov_crcl_cl <-  0.161; label("Power exponent of creatinine clearance on CL (unitless)")  # Table 1 'CL~CRCL' Theta Estimate 0.161 (SE 0.0533, %RSE 33.1; exp(theta) 1.17, 95% CI 1.06-1.30)

    # Inter-individual variability (only omega^2_CL estimated in final model MEA588IV032.res)
    etalcl ~ 0.0431 # Table 1 'omega^2_CL' 0.0431 (SE 0.00552, %RSE 12.8, 95% CI 0.0323-0.0539, CV 20.8%)

    # Proportional residual error: Y = F + F * theta8 * eps1 with Var(eps1) = 1
    propSd <- 0.223; label("Proportional residual error SD on mepolizumab plasma concentration (fraction)") # Table 1 'sigma^2_prop' 0.223 (Theta Estimate 0.223, SE 0.00795, %RSE 3.57, 95% CI 0.207-0.239, CV 22.3%)
  })

  model({
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (ALB / 45)^cov_alb_cl * (CRCL / 108)^cov_crcl_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq)
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
