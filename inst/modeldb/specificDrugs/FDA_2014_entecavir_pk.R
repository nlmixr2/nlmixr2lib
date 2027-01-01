FDA_2014_entecavir_pk <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order absorption for oral",
    "entecavir (Baraclude) in children (2 to <18 years) and adults with chronic",
    "hepatitis B, fitted by the sponsor (Bristol-Myers Squibb) in NONMEM to five",
    "pooled studies (pediatric AI463028 and AI463189; adult AI463004, AI463005",
    "and AI463014) and reproduced in the FDA Pediatric (BPCA) Clinical",
    "Pharmacology Review of NDA 21-797 S-18 / NDA 21-798 S-19 (2014). All",
    "disposition parameters scale allometrically with body weight (exponent",
    "0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F, reference 70 kg); CL/F also",
    "rises with weight-normalized creatinine clearance, Ka rises with age",
    "(reference 45 years) and Q/F falls with the administered dose (reference",
    "100 ug). The Vc/F random effect is Box-Cox (Manly) transformed and is",
    "shared, scaled, with Vp/F. Correlated IIV on CL/F, Vc/F and Q/F;",
    "proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Clinical Pharmacology Review (Pediatric, BPCA) for Baraclude",
    "(entecavir), NDA 21-797 S-18 and NDA 21-798 S-19 (treatment of chronic",
    "hepatitis B in nucleoside-naive pediatric patients at least 2 years of",
    "age), applicant Bristol-Myers Squibb, submission date September 20, 2013,",
    "review signed February 24, 2014 (Reference ID 3459635); Appendix 4.2",
    "Pharmacometrics Review, Section 3.1.3, Table 4 (review p. 44), from the",
    "sponsor's pediatric modeling and simulation report pp. 83-84.",
    "Drugs@FDA lists the document under NDA 21-797 ORIG-1 with date March 29, 2005.",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/21797%20entecavir%20clinpharm%20bpca.pdf .",
    sep = " "
  )
  vignette <- "FDA_2014_entecavir"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")
  dosing <- c("depot")

  paper_specific_parameters <- c("scale_etalvp")

  compartmentData <- list(
    depot = list(
      analyte = "entecavir",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "entecavir",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "entecavir",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric power on CL/F and Q/F (fixed 0.75) and on Vc/F and Vp/F",
        "(fixed 1), reference 70 kg (Review p. 43 text; Table 4 equations,",
        "p. 44). Also the denominator of the weight normalization of",
        "creatinine clearance on CL/F. The Ka equation carries no weight term."
      ),
      source_name = "Weight (kg)"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on Ka, (AGE/45)^0.26 (Table 4 'Effect of age on Ka' =",
        "0.26; equation 'Ka = theta1 * (Age (yr)/45)^theta11'). Pediatric",
        "subjects were 2 to <18 years old."
      ),
      source_name = "Age (yr)"
    ),
    CRCL = list(
      description = "Creatinine clearance, raw (not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F as ((CRCL/100) * (70/WT))^0.294, i.e. creatinine",
        "clearance normalized to a 70 kg body weight and referenced to 100",
        "mL/min per 70 kg (Table 4 'Effect of CrCL on CL/F' = 0.294 and the",
        "CL/F equation, unit 'mL/min'). The review does not state the",
        "estimating equation (Cockcroft-Gault, Schwartz or measured)."
      ),
      source_name = "Creatinine Clearance (mL/min)"
    ),
    DOSE_ENTECAVIR_UG = list(
      description = "Administered entecavir dose",
      units = "ug",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on Q/F, (DOSE_ENTECAVIR_UG/100)^-0.39 (Table 4 'Effect",
        "of dose on Q/F' = -0.39; equation 'Q/F = theta5 * (Dose (ug)/100)^theta9",
        "* ...'). Added to reproduce the less-than-dose-proportional single-dose",
        "PK; it has little effect at steady state (Review p. 45). Supply the",
        "per-administration dose in ug (500 for the adult 0.5 mg tablet)."
      ),
      source_name = "Dose (ug)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 298L,
    n_studies = 5L,
    age_range = "2 to <18 years (pediatric, n = 121) plus adults (n = 177); adult range not reported",
    weight_range = "not reported (pediatric dosing was for patients weighing at least 10 kg)",
    sex_female_pct = NA_real_,
    race_ethnicity = "not reported in the review",
    disease_state = paste(
      "Chronic hepatitis B virus infection, HBeAg-positive in the pediatric",
      "studies; nucleoside-naive and lamivudine-experienced subjects were",
      "both included in the PK dataset."
    ),
    dose_range = paste(
      "Oral entecavir once daily: pediatric 0.015 mg/kg up to 0.5 mg",
      "(nucleoside-naive) or 0.030 mg/kg up to 1 mg (lamivudine-experienced)",
      "as tablet or 0.05 mg/mL oral solution; adult 0.01 to 1.0 mg capsules",
      "in the phase 2 dose-ranging studies."
    ),
    regions = "not reported",
    notes = paste(
      "Review Table 3 (p. 39) and p. 38: 1529 concentration records, 540 from 121",
      "pediatric subjects (AI463028, AI463189) and 989 from 177 adults",
      "(AI463004, AI463005, AI463014). The number of adult subjects was",
      "deliberately limited so that the adult data would not dominate the",
      "estimates (Review p. 41)."
    )
  )

  ini({
    lka <- log(3.25)
    label("Absorption rate constant Ka at age 45 years (1/h)") # Review p. 44, Table 4 'Ka (1/hr)' theta1 = 3.25
    cov_age_ka <- 0.26
    label("Power exponent of AGE/45 on Ka (unitless)") # Table 4 'Effect of age on Ka' theta11 = 0.26

    lcl <- log(29.6)
    label("Apparent clearance CL/F at 70 kg and CRCL 100 mL/min per 70 kg (L/h)") # Table 4 'CL/F (L/hr)' theta2 = 29.6
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of WT/70 on CL/F (unitless)") # Table 4 CL/F equation '(Weight(kg)/70)^0.75'; Review p. 43 '0.75 for clearance terms'
    cov_crcl_cl <- 0.294
    label("Power exponent of weight-normalized CRCL/100 on CL/F (unitless)") # Table 4 'Effect of CrCL on CL/F' theta10 = 0.294

    lvc <- log(120)
    label("Apparent central volume Vc/F at 70 kg (L)") # Table 4 'Vc/F (L)' theta3 = 120
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of WT/70 on Vc/F (unitless)") # Table 4 'TVVc = theta3 * (Weight (kg)/70)'; Review p. 43 '1.0 for volume terms'
    boxcox_lvc <- 0.75
    label("Box-Cox (Manly) shape parameter of the Vc/F random effect (unitless)") # Table 4 'LAMV2S' theta7 = 0.75; 'ET2 = (exp(eta2 * LAMV2) - 1)/LAMV2'

    lvp <- log(1800)
    label("Apparent peripheral volume Vp/F at 70 kg (L)") # Table 4 'Vp/F (L)' theta4 = 1800
    cov_wt_vp <- fixed(1)
    label("Allometric exponent of WT/70 on Vp/F (unitless)") # Table 4 'Vp/F = theta4 * (Weight(kg)/70) * exp(eta2 * Share)'
    scale_etalvp <- 1.21
    label("Scaling factor applying the Vc/F random effect to Vp/F (unitless)") # Table 4 'SHARE' theta8 = 1.21

    lq <- log(81.5)
    label("Apparent intercompartmental clearance Q/F at 70 kg and a 100 ug dose (L/h)") # Table 4 'Q/F (L/hr)' theta5 = 81.5
    cov_wt_q <- fixed(0.75)
    label("Allometric exponent of WT/70 on Q/F (unitless)") # Table 4 Q/F equation '(Weight (kg)/70)^0.75'
    cov_dose_entecavir_ug_q <- -0.39
    label("Power exponent of DOSE_ENTECAVIR_UG/100 on Q/F (unitless)") # Table 4 'Effect of dose on Q/F' theta9 = -0.39

    # Table 4 IIV rows are '%CV'; read as 100 * sqrt(omega^2), so variance = (CV/100)^2.
    # Covariances = correlation * SD_i * SD_j from the Table 4 'Corr' rows.
    # eta2 (etalvc) enters Vc/F through the Box-Cox transform, so its '%CV' is the SD of eta2.
    etalcl + etalvc + etalq ~ c(
      0.0344845,
      0.0470414, 0.3019503,
      0.0363229, 0.1779905, 0.1530374
    ) # Table 4 'IIV CL (%CV)' 18.57, 'IIV Vc (%CV)' 54.95, 'IIV Q (%CV)' 39.12; 'Corr (CL, Vc)' 0.461, 'Corr (CL,Q)' 0.5, 'Corr (Vc, Q)' 0.828

    propSd <- 0.426
    label("Proportional residual error (fraction)") # Table 4 'Residual error (%CV)' theta6 = 42.6
  })

  model({
    # Review p. 44, equations under Table 4.
    ka <- exp(lka) * (AGE / 45)^cov_age_ka

    # CL/F: creatinine clearance is normalized to a 70 kg body weight before
    # the power term, '((CrCL/100) * (70/Weight))^theta10'.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * ((CRCL / 100) * (70 / WT))^cov_crcl_cl

    # Vc/F: Manly transform of eta2, 'ET2 = (exp(eta2 * LAMV2) - 1) / LAMV2',
    # identical to the Box-Cox form (exp(eta)^lambda - 1) / lambda.
    phi_vc <- (exp(etalvc)^boxcox_lvc - 1) / boxcox_lvc
    vc <- exp(lvc + phi_vc) * (WT / 70)^cov_wt_vc

    # Vp/F reuses the UNtransformed eta2, scaled by SHARE.
    vp <- exp(lvp + scale_etalvp * etalvc) * (WT / 70)^cov_wt_vp

    q <- exp(lq + etalq) * (DOSE_ENTECAVIR_UG / 100)^cov_dose_entecavir_ug_q * (WT / 70)^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in ug and volumes in L give ug/L (= ng/mL).
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
