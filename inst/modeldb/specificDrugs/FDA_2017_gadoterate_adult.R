FDA_2017_gadoterate_adult <- function() {
  description <- "Three-compartment population PK model for intravenous gadoterate meglumine (Dotarem) in healthy adults, fitted by the applicant (Guerbet LLC) to Study DGD-3-48 (total gadolinium serum concentrations by ICP-OES) and reported in the FDA NDA 204781 SUPPL-1 Pediatric Clinical Pharmacology Review (2017). Linear elimination from the central compartment, fixed allometric body-weight scaling (0.75 on CL/Q2/Q3, 1 on V1/V2/V3), additive linear Cockcroft-Gault creatinine clearance effect on CL, correlated IIV on CL and V1, IIV on V2, and combined proportional plus additive residual error."
  reference   <- "U.S. Food and Drug Administration (FDA). Clinical Pharmacology Review (Pediatric / PREA): Dotarem (gadoterate meglumine injection), NDA 204781 SUPPL-1 (SDN 113), Reference ID 4135215, signed 2017-08-04, decision date 2017-08-25 (Applicant PopPK Report for DGD-3-48, Table 6). https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/174_204781S1-gadoterate-clinpharm-prea.pdf"
  vignette    <- "FDA_2017_gadoterate"
  units       <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight; used for allometric scaling centered at 70 kg (exponents 0.75 on CL, Q2, Q3 and 1 on V1, V2, V3). Study DGD-3-48 median 65.8 kg (range 52-88 kg).",
      source_name        = "Weight"
    ),
    CRCL = list(
      description        = "Creatinine clearance (Cockcroft-Gault)",
      units              = "mL/min",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline Cockcroft-Gault creatinine clearance (raw mL/min, not BSA-normalized), centered at 112 mL/min as an additive linear term on CL. Study DGD-3-48 median 112.4 mL/min (range 84-169 mL/min).",
      source_name        = "CLCr"
    )
  )

  compartmentData <- list(
    central     = list(analyte = "gadoterate", units = "umol", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "gadoterate", units = "umol", specimen = "serum", verified = TRUE),
    peripheral2 = list(analyte = "gadoterate", units = "umol", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species        = "human",
    n_subjects     = 32L,
    n_studies      = 1L,
    n_samples      = 415L,
    age_range      = "20.0-44.0 years",
    age_median     = "27.00 years",
    weight_range   = "52-88 kg",
    weight_median  = "65.8 kg",
    height_range   = "152-189 cm",
    height_median  = "172.5 cm",
    sex_female_pct = 50.0,
    renal_function = "Cockcroft-Gault CrCl median 112.4 mL/min (mean 112.4, SD 20.6, range 84-169 mL/min)",
    disease_state  = "healthy adult volunteers",
    dose_range     = "0.1 mmol/kg single IV bolus (Group A, n = 16) or 0.1 mmol/kg followed 20 min later by 0.2 mmol/kg IV bolus (Group B, n = 16)",
    assay          = "total gadolinium in serum by ICP-OES",
    notes          = "Baseline demographics from FDA NDA 204781 SUPPL-1 Clinical Pharmacology Review Table 4 (p. 10; Applicant PopPK Report for DGD-3-48, Table 3). Parameter estimates from Table 6 (p. 12; Run R204, OFV 2707.654)."
  )

  ini({
    # Structural PK parameters for a 70 kg adult with CrCl = 112 mL/min (Table 6, p. 12)
    lcl  <- log(7.07)  ; label("Clearance at 70 kg and CrCl 112 mL/min (L/h)")          # Table 6, p. 12: theta1 = 7.07 L/h (2.35% RSE, 95% CI 6.74-7.40)
    lvc  <- log(7.52)  ; label("Central volume of distribution at 70 kg (L)")            # Table 6, p. 12: theta2 = 7.52 L (5.69% RSE, 95% CI 6.68-8.36)
    lq   <- log(18.1)  ; label("Inter-compartmental clearance Q2 at 70 kg (L/h)")        # Table 6, p. 12: theta3 = 18.1 L/h (8.90% RSE, 95% CI 14.9-21.3)
    lvp  <- log(4.92)  ; label("First peripheral volume V2 at 70 kg (L)")                # Table 6, p. 12: theta4 = 4.92 L (6.83% RSE, 95% CI 4.26-5.58)
    lq2  <- log(0.454) ; label("Inter-compartmental clearance Q3 at 70 kg (L/h)")        # Table 6, p. 12: theta5 = 0.454 L/h (20.4% RSE, 95% CI 0.272-0.636)
    lvp2 <- log(1.49)  ; label("Second peripheral volume V3 at 70 kg (L)")               # Table 6, p. 12: theta6 = 1.49 L (6.91% RSE, 95% CI 1.29-1.69)

    # Allometric and covariate effects (Table 6, p. 12)
    cov_wt_cl_q  <- fixed(0.75) ; label("Allometric body weight exponent on CL, Q2, and Q3 (unitless)") # Table 6, p. 12: (Weight/70)^0.75 on CL, Q2, Q3
    cov_wt_vc_vp <- fixed(1)    ; label("Allometric body weight exponent on V1, V2, and V3 (unitless)") # Table 6, p. 12: (Weight/70) on V1, V2, V3
    cov_crcl_cl  <- 0.0210      ; label("Linear creatinine clearance slope on CL (L/h/(mL/min))")       # Table 6, p. 12: theta7 = 0.0210 (30.2% RSE, 95% CI 0.00855-0.0334)

    # Inter-individual variability (Table 6, p. 12; NONMEM OMEGA variances and covariance; eta on Q2, Q3, V3 are 0 FIX)
    etalcl + etalvc ~ c(0.0174, 0.0205, 0.0505) # Table 6, p. 12: eta1 = 0.0174 (CV 13.2%), Cov(CL, V1) = 0.0205 (R = 0.692), eta2 = 0.0505 (CV 22.5%)
    etalvp          ~ 0.0568                    # Table 6, p. 12: eta4 = 0.0568 (29.9% RSE, 95% CI 0.0235-0.0901, CV 23.8%)

    # Residual error (Table 6, p. 12: combined proportional + additive)
    propSd <- 0.0788 ; label("Proportional residual error SD (fraction)") # Table 6, p. 12: eps1 variance = 0.00621 (18.7% RSE), CV = 7.88% (sqrt(0.00621) = 0.0788)
    addSd  <- 1.31   ; label("Additive residual error SD (umol/L)")       # Table 6, p. 12: eps2 variance = 1.72 (48.2% RSE), SD = 1.31 umol/L (sqrt(1.72) = 1.311)
  })

  model({
    # 1. Allometric scaling factors
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v  <- (WT / 70)^cov_wt_vc_vp

    # 2. Individual PK parameters (Table 6, p. 12)
    cl  <- (exp(lcl) * wt_cl + cov_crcl_cl * (CRCL - 112)) * exp(etalcl)
    vc  <- exp(lvc + etalvc) * wt_v
    q   <- exp(lq) * wt_cl
    vp  <- exp(lvp + etalvp) * wt_v
    q2  <- exp(lq2) * wt_cl
    vp2 <- exp(lvp2) * wt_v

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- q2 / vc
    k31 <- q2 / vp2

    # 4. Three-compartment IV ODE system
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1 - k13 * central + k31 * peripheral2
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(peripheral2) <- k13 * central - k31 * peripheral2

    # 5. Observation and error
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
