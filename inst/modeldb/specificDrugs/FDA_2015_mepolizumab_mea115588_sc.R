FDA_2015_mepolizumab_mea115588_sc <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for",
    "subcutaneous mepolizumab (100 mg SC every 4 weeks) in adults and",
    "adolescents with severe eosinophilic asthma from Phase 3 Study MEA115588",
    "(MENSA; n = 189, 621 plasma concentrations), with fixed micro-constant",
    "distribution (K23, K32 carried from Study MEA114092 IV), allometric",
    "body-weight scaling on CL/F and Vc/F, fixed baseline serum albumin effect",
    "and estimated Cockcroft-Gault creatinine clearance effect on CL/F,",
    "inter-individual variability on CL/F, and proportional residual error",
    "(FDA BLA 125526 ORIG-1 Clinical Pharmacology and Pharmacometrics Review,",
    "2015; sponsor GlaxoSmithKline model MEA588SC061.res)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology,",
    "Division of Pharmacometrics. Clinical Pharmacology Review (Pediatric",
    "Clinical Pharmacology Review, PREA): BLA 125526 ORIG-1 (Nucala /",
    "mepolizumab, add-on maintenance treatment for severe eosinophilic asthma).",
    "Reference ID 3787583; signed 2015-07-05; decision date 2015-11-04.",
    "Pharmacometrics Review Section 2.1.2, Table 2 (sponsor GlaxoSmithKline",
    "Phase 3 Study MEA115588 / MENSA, model MEA588SC061.res; CSR MEA115588",
    "Table 10.04). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/125526%20mepolizumab%20clinpharm%20prea.pdf"
  )
  vignette <- "FDA_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"

  compartmentData <- list(
    depot = list(
      analyte = "mepolizumab",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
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
        "on CL/F and 1.0 on Vc/F (V2/F) (Pharmacometrics Review Table 2,",
        "p. 98 / PDF p. 94). Cohort median (range): 73 (45-140) kg."
      ),
      source_name = "WT"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F centred on cohort median 45 g/L with exponent",
        "fixed to -0.733 from the MEA115588 IV model (Pharmacometrics Review",
        "Table 2, p. 98 / PDF p. 94). Cohort median (range): 45 (37-53) g/L."
      ),
      source_name = "ALB"
    ),
    CRCL = list(
      description = "Baseline calculated creatinine clearance (Cockcroft-Gault, raw mL/min, not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL/F centred on cohort median 102 mL/min with",
        "estimated exponent 0.164 (Pharmacometrics Review Table 2, p. 98 /",
        "PDF p. 94). Cohort median (range): 102 (46-242) mL/min; 81% normal,",
        "19% mild, <1% moderate, 0% severe."
      ),
      source_name = "CRCL"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 189L,
    n_studies = 1L,
    age_range = "12-81 years",
    age_median = "54 years",
    weight_range = "45-140 kg",
    weight_median = "73 kg",
    sex_female_pct = 60,
    disease_state = "Severe eosinophilic asthma (blood eosinophils >= 150 cells/uL at screening or >= 300 cells/uL in prior 12 months)",
    dose_range = "100 mg SC (upper arm) every 4 weeks for 32 weeks (8 doses)",
    renal_function = "Baseline Cockcroft-Gault CRCL median 102 (range 46-242) mL/min; 153/189 (81%) normal, 35 (19%) mild, 1 (<1%) moderate, 0 severe",
    albumin_range = "Baseline ALB median 45 (range 37-53) g/L",
    notes = paste(
      "Phase 3 Study MEA115588 (MENSA) SC treatment arm; 189 of 194 randomized",
      "subjects contributed 621 plasma mepolizumab concentrations (median 3",
      "samples per subject; 26 observations excluded). Fitted by sponsor",
      "GlaxoSmithKline in NONMEM (ADVAN4 TRANS1, FOCEI; model MEA588SC061.res).",
      "Absolute SC bioavailability (79.6%, 90% CI 75.5%-83.9%) was derived",
      "post-hoc by ANOVA of individual IV vs SC clearances and is implicit in",
      "CL/F and Vc/F. Demographics from Pharmacometrics Review Section 2.1.2",
      "(p. 97 / PDF p. 93)."
    )
  )

  ini({
    # Structural parameters at reference WT = 70 kg, ALB = 45 g/L, CRCL = 102 mL/min
    # (Pharmacometrics Review Table 2, p. 98 / PDF p. 94; Appendix Table 4.23, p. 78 / PDF p. 74)
    lka  <- log(0.289);        label("First-order SC absorption rate constant Ka (1/day)")                                 # Table 2 'Ka [Day-1]' Final Estimate 0.289 (95% CI 0.212-0.394; Theta -4.42 [hr-1], SE 0.158)
    lcl  <- log(0.280);        label("Apparent clearance CL/F for a 70 kg subject with ALB 45 g/L and CRCL 102 mL/min (L/day)") # Table 2 'CL/F [L/Day]' Final Estimate 0.280 (95% CI 0.267-0.295; Theta -4.45 [L/hr], SE 0.00269)
    lvc  <- log(4.44);         label("Apparent central volume of distribution V2/F for a 70 kg subject (L)")               # Table 2 'V2/F [L]' Final Estimate 4.44 (95% CI 4.14-4.76; Theta 1.49 [L], SE 0.00338)
    lk12 <- fixed(log(0.280)); label("Central-to-peripheral transfer rate constant K23, from Study MEA114092 IV (1/day)")  # Table 2 'K23 [Day-1]' 0.280 FIX (Theta -4.45 FIX [hr-1])
    lk21 <- fixed(log(0.283)); label("Peripheral-to-central transfer rate constant K32, from Study MEA114092 IV (1/day)")  # Table 2 'K32 [Day-1]' 0.283 FIX (Theta -4.44 FIX [hr-1])

    # Allometric body-weight exponents (fixed in NONMEM)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Table 2 'CL/F~WT' 0.75 FIX
    cov_wt_vc <- fixed(1);    label("Allometric exponent of body weight on V2/F (unitless)") # Table 2 'V2/F~WT' 1.0 FIX

    # Covariate power exponents on CL/F (ALB fixed to IV model estimate; CRCL estimated)
    cov_alb_cl  <- fixed(-0.733); label("Power exponent of serum albumin on CL/F, from Study MEA115588 IV (unitless)") # Table 2 'CL/F~ALB' Theta Estimate -0.733 FIX (exp(theta) 0.480 FIX)
    cov_crcl_cl <- 0.164;         label("Power exponent of creatinine clearance on CL/F (unitless)")                   # Table 2 'CL/F~CRCL' Theta Estimate 0.164 (SE 0.0733, %RSE 44.7; exp(theta) 1.18, 95% CI 1.02-1.36)

    # Inter-individual variability (only omega^2_{CL/F} estimated in final model MEA588SC061.res)
    etalcl ~ 0.0825 # Table 2 'omega^2_{CL/F}' 0.0825 (SE 0.00102, %RSE 12.4, 95% CI 0.0625-0.102, CV 28.7%)

    # Proportional residual error: Y = F + F * theta6 * eps1 with Var(eps1) = 1
    propSd <- 0.241; label("Proportional residual error SD on mepolizumab plasma concentration (fraction)") # Table 2 'sigma^2_prop' 0.241 (Theta Estimate 0.241, SE 0.00843, %RSE 3.50, 95% CI 0.224-0.258, CV 24.1%)
  })

  model({
    ka  <- exp(lka)
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (ALB / 45)^cov_alb_cl * (CRCL / 102)^cov_crcl_cl
    vc  <- exp(lvc) * (WT / 70)^cov_wt_vc
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
