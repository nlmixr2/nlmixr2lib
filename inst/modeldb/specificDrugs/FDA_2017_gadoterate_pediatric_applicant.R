FDA_2017_gadoterate_pediatric_applicant <- function() {
  description <- "Two-compartment population PK model for intravenous gadoterate meglumine (Dotarem) in pediatric patients aged birth (term neonates) to 23 months, fitted by the applicant (Guerbet LLC) to Study DGD-44-063 (plasma gadoteric acid by LC-MS/MS) and reported in the FDA NDA 204781 SUPPL-1 Pediatric Clinical Pharmacology Review (2017). Parameterized in CL, V, Q, and unscaled Vss with (WT/70)^0.75 and Schwartz eGFR power scaling on CL, (WT/70)^1 on V, IIV on CL and Vss, and proportional residual error. The FDA reviewer rejected this model as physiologically unrealistic (Vss = 0.047 L/kg and underestimated CL relative to renal maturation) and developed FDA_2017_gadoterate_pediatric_reviewer."
  reference   <- "U.S. Food and Drug Administration (FDA). Clinical Pharmacology Review (Pediatric / PREA): Dotarem (gadoterate meglumine injection), NDA 204781 SUPPL-1 (SDN 113), Reference ID 4135215, signed 2017-08-04, decision date 2017-08-25 (Applicant PopPK Report for DGD-44-063, Table 11.2.3-1; Review Table 7). https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/174_204781S1-gadoterate-clinpharm-prea.pdf"
  vignette    <- "FDA_2017_gadoterate"
  units       <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight; centered at 70 kg with fixed allometric exponent 0.75 on CL and 1 on V (Vss and Q are not scaled by weight). Study DGD-44-063 median 8.0 kg (mean 8.1, SD 3.1, range 3-15 kg).",
      source_name        = "Weight"
    ),
    CRCL = list(
      description        = "Estimated glomerular filtration rate (Schwartz equation)",
      units              = "mL/min/1.73 m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline pediatric eGFR calculated using the Schwartz equation, centered at 138 mL/min/1.73 m^2 (Study DGD-44-063 cohort median; mean 133.8, SD 46.5, range 52-281 mL/min/1.73 m^2) as a power covariate on CL.",
      source_name        = "eGFR"
    )
  )

  compartmentData <- list(
    central     = list(analyte = "gadoterate", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "gadoterate", units = "umol", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 45L,
    n_studies      = 1L,
    n_samples      = 135L,
    age_range      = "0.5-103.0 weeks (term neonates to 23 months)",
    age_median     = "38.00 weeks",
    weight_range   = "3-15 kg",
    weight_median  = "8.0 kg",
    height_range   = "47-87 cm",
    height_median  = "71.0 cm",
    sex_female_pct = 51.1,
    renal_function = "Schwartz eGFR median 138.0 mL/min/1.73 m^2 (mean 133.8, SD 46.5, range 52-281 mL/min/1.73 m^2)",
    disease_state  = "pediatric patients undergoing contrast-enhanced MRI (CNS or non-CNS)",
    dose_range     = "0.1 mmol/kg single IV bolus",
    assay          = "gadoteric acid in plasma by validated LC-MS/MS",
    notes          = "Baseline demographics from FDA NDA 204781 SUPPL-1 Clinical Pharmacology Review Table 5 (p. 11; Study DGD-44-063). Parameter estimates from Applicant final pediatric model in Table 7 (p. 14; Run R106, OFV 963.175)."
  )

  ini({
    # Structural PK parameters (Table 7, p. 14; Run R106, OFV 963.175)
    lcl  <- log(2.51)  ; label("Clearance at 70 kg and eGFR 138 mL/min/1.73 m^2 (L/h)") # Table 7, p. 14: theta1 = 2.51 L/h (11.7% RSE, 95% CI 1.93-3.09)
    lvc  <- log(0.161) ; label("Central volume of distribution at 70 kg (L)")            # Table 7, p. 14: theta2 = 0.161 L (37.6% RSE, 95% CI 0.0422-0.280)
    lq   <- log(0.335) ; label("Inter-compartmental clearance (L/h)")                    # Table 7, p. 14: theta3 = 0.335 L/h (28.1% RSE, 95% CI 0.150-0.520)
    lvss <- log(0.408) ; label("Steady-state volume of distribution (L)")                # Table 7, p. 14: theta4 = 0.408 L (20.1% RSE, 95% CI 0.247-0.569)

    # Allometric and covariate effects (Table 7, p. 14)
    cov_wt_cl   <- fixed(0.75) ; label("Allometric body weight exponent on CL (unitless)") # Table 7, p. 14: (Weight/70)^0.75 on CL
    cov_wt_vc   <- fixed(1)    ; label("Allometric body weight exponent on V (unitless)")  # Table 7, p. 14: (Weight/70) on V
    cov_crcl_cl <- 0.268       ; label("Power exponent of eGFR on CL (unitless)")          # Table 7, p. 14: theta5 = 0.268 (42.9% RSE, 95% CI 0.0426-0.493)

    # Inter-individual variability (Table 7, p. 14; NONMEM OMEGA variances; eta on V and Q are 0 FIX)
    etalcl  ~ 0.0593 # Table 7, p. 14: eta1 = 0.0593 (21.9% RSE, 95% CI 0.0338-0.0848, CV 24.4%)
    etalvss ~ 0.0267 # Table 7, p. 14: eta4 = 0.0267 (39.3% RSE, 95% CI 0.00612-0.0473, CV 16.3%)

    # Residual error (Table 7, p. 14)
    propSd <- 0.1631 ; label("Proportional residual error SD (fraction)") # Table 7, p. 14: eps1 variance = 0.0266 (22.7% RSE, 95% CI 0.0148-0.0384), CV = 16.3% (sqrt(0.0266) = 0.1631)
  })

  model({
    # 1. Individual PK parameters (Table 7, p. 14)
    cl  <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 138)^cov_crcl_cl
    vc  <- exp(lvc) * (WT / 70)^cov_wt_vc
    q   <- exp(lq)
    vss <- exp(lvss + etalvss)
    vp  <- vss - vc

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. Two-compartment IV ODE system
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 4. Observation and error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
