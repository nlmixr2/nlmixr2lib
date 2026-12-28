FDA_2017_gadoterate_pediatric_reviewer <- function() {
  description <- "Two-compartment population PK model for intravenous gadoterate meglumine (Dotarem) in pediatric patients aged birth (term neonates) to 23 months, fitted by the FDA pharmacometrics reviewer to Study DGD-44-063 (plasma gadoteric acid by LC-MS/MS) and reported in the FDA NDA 204781 SUPPL-1 Pediatric Clinical Pharmacology Review (2017). Modifies the applicant pediatric model by applying linear allometric body-weight scaling (WT/70)^1 to both central and peripheral volumes (V1 and Vss-V1), alongside (WT/70)^0.75 and Schwartz eGFR power scaling on CL, IIV on CL and V1, and proportional residual error. The reviewer estimated an off-diagonal covariance between CL and V1 (Section 4.1.3.5) but did not report its value in Table 1, so the packaged model uses diagonal IIVs."
  reference   <- "U.S. Food and Drug Administration (FDA). Clinical Pharmacology Review (Pediatric / PREA): Dotarem (gadoterate meglumine injection), NDA 204781 SUPPL-1 (SDN 113), Reference ID 4135215, signed 2017-08-04, decision date 2017-08-25 (Reviewer independent analysis, Table 1 and Section 4.1.3). https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/174_204781S1-gadoterate-clinpharm-prea.pdf"
  vignette    <- "FDA_2017_gadoterate"
  units       <- list(time = "h", dosing = "umol", concentration = "umol/L")

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline body weight; centered at 70 kg with fixed allometric exponent 0.75 on CL and 1 on V1 and V2 (Vss - V1). Study DGD-44-063 median 8.0 kg (mean 8.1, SD 3.1, range 3-15 kg).",
      source_name        = "BW"
    ),
    CRCL = list(
      description        = "Estimated glomerular filtration rate (Schwartz equation)",
      units              = "mL/min/1.73 m^2",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Baseline pediatric eGFR calculated using the Schwartz equation, centered at the Study DGD-44-063 cohort median of 138 mL/min/1.73 m^2 (mean 133.8, SD 46.5, range 52-281 mL/min/1.73 m^2; Table 5) as a power covariate on CL inherited from the applicant model (Table 7).",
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
    notes          = "Baseline demographics from FDA NDA 204781 SUPPL-1 Clinical Pharmacology Review Table 5 (p. 11; Study DGD-44-063, 3 sparse samples per subject). Parameter estimates from reviewer modified model in Table 1 (p. 5) and Section 4.1.3 (pp. 21-24; OFV 956)."
  )

  ini({
    # Structural PK parameters referenced to 70 kg and eGFR = 138 mL/min/1.73 m^2 (Table 1, p. 5)
    lcl <- log(6.2)   ; label("Clearance at 70 kg and eGFR 138 mL/min/1.73 m^2 (L/h)") # Table 1, p. 5: CL = 6.2 L/hr/(BW/70)^0.75 (6.3% RSE, 95% CI 5.4-7.0)
    lvc <- log(17.4)  ; label("Central volume of distribution at 70 kg (L)")            # Table 1, p. 5: V = 17.4 L/(BW/70) (8.7% RSE, 95% CI 14.4-20.4)
    lq  <- log(0.548) ; label("Inter-compartmental clearance (L/h)")                    # Table 1, p. 5: Q = 0.548 L/hr (40% RSE, 95% CI 0.12-0.98)
    lvp <- log(2.87)  ; label("Peripheral volume Vss minus V at 70 kg (L)")             # Table 1, p. 5: Vss-V = 2.87 L/(BW/70) (26.8% RSE, 95% CI 1.4-4.4)

    # Allometric and covariate effects (Table 1, p. 5; Section 4.1.3.5, p. 22)
    cov_wt_cl    <- fixed(0.75) ; label("Allometric body weight exponent on CL (unitless)")      # Table 1, p. 5: CL in L/hr/(BW/70)^0.75
    cov_wt_vc_vp <- fixed(1)    ; label("Allometric body weight exponent on V and Vp (unitless)") # Table 1, p. 5 & Section 4.1.3.5, p. 22: scaling factor on V and Vss-V fixed to 1
    cov_crcl_cl  <- 0.83        ; label("Power exponent of eGFR on CL (unitless)")               # Table 1, p. 5: Effect of GFR on CL = 0.83 (11.4% RSE, 95% CI 0.6-1.0)

    # Inter-individual variability (Table 1, p. 5; converted from %CV via omega^2 = log(CV^2 + 1))
    # Section 4.1.3.5 (p. 22) notes Cov(CL, V) was estimated, but Table 1 does not report the covariance; diagonal OMEGA used.
    etalcl ~ 0.1491 # Table 1, p. 5: IIV_CL = 40.1% CV (shrinkage 1.8%, 13% RSE, 95% CI 34.9-45.3); log(0.401^2 + 1) = 0.1491
    etalvc ~ 0.1874 # Table 1, p. 5: IIV_V1 = 45.4% CV (shrinkage 6.5%, 14% RSE, 95% CI 39.0-51.8); log(0.454^2 + 1) = 0.1874

    # Residual error (Table 1, p. 5)
    propSd <- 0.14 ; label("Proportional residual error SD (fraction)") # Table 1, p. 5: Proportional residual error = 14% CV (shrinkage 36%, 26% RSE, 95% CI 10.4-17.7)
  })

  model({
    # 1. Individual PK parameters (Table 1, p. 5; Section 4.1.3.5, p. 22)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (CRCL / 138)^cov_crcl_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc_vp
    q  <- exp(lq)
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc_vp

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
