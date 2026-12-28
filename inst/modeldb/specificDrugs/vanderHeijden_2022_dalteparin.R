vanderHeijden_2022_dalteparin <- function() {
  description <- paste(
    "One-compartment population PK model with first-order subcutaneous absorption and",
    "linear elimination for dalteparin in critically ill adult COVID-19 ICU patients,",
    "using plasma anti-factor Xa activity (IU/mL) as the surrogate concentration",
    "(van der Heijden 2022). Absorption rate constant ka, apparent clearance CL/F and",
    "apparent volume of distribution V/F are allometrically scaled to a 70 kg reference",
    "body weight with exponents -0.25, 0.75 and 1, respectively, and relative",
    "subcutaneous bioavailability anchored at 1. Large inter-individual variability on",
    "ka (78.0% CV; omega^2 = 0.609) and CL/F (34.2% CV; omega^2 = 0.117) was",
    "unexplained by vasopressor use, injection-site oedema score, capillary refill",
    "time, CKD-EPI eGFR or 8-hour urinary creatinine clearance; proportional residual",
    "error (sigma^2 = 0.0642, 25.3% CV).",
    sep = " "
  )
  reference <- paste(
    "van der Heijden CDCC, ter Heine R, Kooistra EJ, Bruggemann RJ,",
    "Walburgh Schmidt JWJ, de Grouw EPLM, Frenzel T, Pickkers P, Leentjens J.",
    "Effects of dalteparin on anti-Xa activities cannot be predicted in critically",
    "ill COVID-19 patients. Br J Clin Pharmacol. 2022;88(6):2982-2987.",
    "doi:10.1111/bcp.15208. PMID: 34965610. PMCID: PMC9305530.",
    sep = " "
  )
  vignette <- "vanderHeijden_2022_dalteparin"
  units <- list(time = "h", dosing = "IU", concentration = "IU/mL")

  compartmentData <- list(
    depot = list(
      analyte = "dalteparin (anti-Xa activity)",
      units = "IU",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dalteparin (anti-Xa activity)",
      units = "IU",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling to a 70 kg reference body weight on ka (exponent -0.25),",
        "CL/F (exponent 0.75) and V/F (exponent 1) (Methods 'PK modelling';",
        "Supplement 1 NONMEM $PK). Cohort median 83 kg, range 70-110 kg (Table 1).",
        sep = " "
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    CRCL_CKDEPI = list(
      description = "Estimated glomerular filtration rate by CKD-EPI",
      units = "mL/min/1.73m^2",
      type = "continuous",
      notes = paste(
        "Tested on dalteparin clearance and not retained (rho = -0.18, P = 0.35;",
        "Results 'Population PK modelling'). Cohort median 106, range 31-158",
        "mL/min/1.73m^2 (Table 1).",
        sep = " "
      )
    ),
    CRCL = list(
      description = "Endogenous creatinine clearance from 8-hour urine collection",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Calculated from serum creatinine and 8-hour urine volume and creatinine;",
        "tested on dalteparin clearance and not retained (rho = -0.20, P = 0.29;",
        "Results 'Population PK modelling'). Cohort median 102, range 16-214 mL/min",
        "(Table 1).",
        sep = " "
      )
    ),
    CONMED_INOTROPE = list(
      description = "Concomitant vasopressor use at sampling",
      units = "(binary)",
      type = "categorical",
      notes = paste(
        "Tested as yes/no on absorption and relative bioavailability and not retained",
        "(P > 0.05; Methods 'PK modelling', Results 'Population PK modelling').",
        "Present in 39% of sampling occasions (Table 1).",
        sep = " "
      )
    ),
    DIS_EDEMA = list(
      description = "Pitting oedema score at dalteparin injection site (0-4 scale)",
      units = "unitless",
      type = "continuous",
      notes = paste(
        "Seidel et al. (1995) 0-4 pitting oedema scale (Supplement 1); tested on",
        "absorption and relative bioavailability and not retained (P > 0.05).",
        "Cohort median 0, range 0-2 (Table 1).",
        sep = " "
      )
    ),
    CAPILLARY_REFILL = list(
      description = "Capillary refill time at sampling",
      units = "s",
      type = "continuous",
      notes = paste(
        "Tested on absorption and relative bioavailability and not retained (P > 0.05).",
        "Cohort median 1.5, range 1-5 s (Table 1).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    n_observations = 102L,
    age_range = "32-76 years",
    age_median = "61 years",
    weight_range = "70-110 kg",
    weight_median = "83 kg",
    sex_female_pct = 27,
    disease_state = paste(
      "Critically ill adult patients with PCR-proven COVID-19 admitted to the ICU",
      "receiving subcutaneous dalteparin for primary or secondary thromboprophylaxis",
      "or therapeutic anticoagulation; patients on continuous renal replacement",
      "therapy or receiving systemic unfractionated heparin or DOACs were excluded.",
      sep = " "
    ),
    dose_range = paste(
      "Prophylactic (n = 6): 5000 IU SC once daily (<100 kg) or 5000 IU SC twice",
      "daily (>=100 kg). Therapeutic (n = 9): 7500 IU or 10000 IU SC twice daily",
      "depending on body weight and kidney function. All patients had received",
      "dalteparin for at least 60 h before first sampling.",
      sep = " "
    ),
    regions = "Single centre, Radboudumc ICU, Nijmegen, The Netherlands (19-30 November 2020)",
    renal_function = paste(
      "CKD-EPI eGFR median 106 (range 31-158) mL/min/1.73m^2; 8-hour urinary",
      "endogenous creatinine clearance median 102 (range 16-214) mL/min (Table 1).",
      sep = " "
    ),
    severity_scores = paste(
      "APACHE II median 13 (printed range 17-24 in Table 1, likely an IQR or",
      "typographical error in source); SOFA score on first sampling day median 7",
      "(range 5-7) (Table 1).",
      sep = " "
    ),
    clinical_characteristics = paste(
      "Vasopressor use 39%; injection-site oedema score median 0 (range 0-2);",
      "capillary refill time median 1.5 (range 1-5) s; first sampling day bilirubin",
      "5 (4-7) umol/L, ALT 65 (56-83) U/L, GGT 182 (94-260) U/L, ALP 100 (61-171)",
      "U/L (Table 1).",
      sep = " "
    ),
    notes = paste(
      "Baseline demographics from van der Heijden 2022 Table 1. Prospective",
      "observational PK study with 102 anti-Xa samples across 15 patients (1-3",
      "sampling days per patient; pre-dose, 3-4 h, 5-6 h and 7-8 h post-dose).",
      "Anti-Xa measured on STA-EVO with STA liquid ANTI-Xa (calibration range",
      "0.0-2.0 IU/mL, LLOQ 0.1 IU/mL, all-data method).",
      sep = " "
    )
  )

  ini({
    # Structural parameters at the 70 kg reference weight (Table 2 and Supplement 1 NONMEM $THETA)
    lfdepot <- fixed(log(1)); label("Relative subcutaneous bioavailability (fraction)") # Supplement 1 NONMEM $THETA 1: '1 FIX; F1'
    lka     <- log(0.813);    label("Absorption rate constant at 70 kg (1/h)")          # Table 2 Ka = 0.813/h (RSE 32%); Supplement 1 $THETA 2: '(0, 0.813) ; KA'
    lcl     <- log(918);      label("Apparent clearance CL/F at 70 kg (mL/h)")          # Table 2 Cl = 918 mL/h (RSE 19%); Supplement 1 $THETA 3: '(0, 918) ; CL ML/U'
    lvc     <- log(14600);    label("Apparent volume of distribution V/F at 70 kg (mL)") # Table 2 Vd = 14 600 mL (RSE 14%); Supplement 1 $THETA 4: '(0, 14600) ; V ML'

    # Allometric scaling exponents (Methods 'PK modelling' and Supplement 1 NONMEM $PK)
    cov_wt_ka <- fixed(-0.25); label("Allometric exponent of body weight on ka (unitless)")   # Supplement 1 NONMEM $PK: 'KA=THETA(2)*((WT/70)**(-0.25))*EXP(ETA(2))'
    cov_wt_cl <- fixed(0.75);  label("Allometric exponent of body weight on CL/F (unitless)") # Supplement 1 NONMEM $PK: 'CL=THETA(3)*((WT/70)**0.75)*EXP(ETA(3))'
    cov_wt_vc <- fixed(1);     label("Allometric exponent of body weight on V/F (unitless)")  # Supplement 1 NONMEM $PK: 'V=THETA(4)*(WT/70)*EXP(ETA(4))'

    # Inter-individual variability (Supplement 1 NONMEM $OMEGA; F1 and V IIV were '0 FIX' and are omitted).
    # Table 2 reports CV% as sqrt(omega^2)*100: sqrt(0.609)*100 = 78.0% and sqrt(0.117)*100 = 34.2%.
    etalka ~ 0.609 # Supplement 1 NONMEM $OMEGA 2 = 0.609; Table 2 IIV Ka = 78.0% (RSE 56%)
    etalcl ~ 0.117 # Supplement 1 NONMEM $OMEGA 3 = 0.117; Table 2 IIV Cl = 34.2% (RSE 87%)

    # Residual unexplained variability (Supplement 1 NONMEM $SIGMA = 0.0642 variance)
    propSd <- sqrt(0.0642); label("Proportional residual error SD (fraction)") # Supplement 1 NONMEM $SIGMA = 0.0642 (sqrt = 0.2534); Results text: 25% (RSE 27%)
  })

  model({
    # 1. Individual PK parameters (allometrically scaled to 70 kg)
    fdepot <- exp(lfdepot)
    ka <- exp(lka + etalka) * (WT / 70)^cov_wt_ka
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # 2. Micro-constant
    kel <- cl / vc

    # 3. ODE system (NONMEM ADVAN5: COMP=(DOSE), COMP=(CENTRAL), K12=KA, K20=CL/V)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 4. Subcutaneous bioavailability
    f(depot) <- fdepot

    # 5. Observation and residual error
    # Dose in IU, vc in mL -> central / vc gives plasma anti-Xa activity in IU/mL (NONMEM S2 = V).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
