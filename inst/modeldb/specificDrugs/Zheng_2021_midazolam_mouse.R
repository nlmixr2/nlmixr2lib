Zheng_2021_midazolam_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). One-compartment population PK model with first-order",
    "subcutaneous absorption and first-order elimination for midazolam in",
    "juvenile and adult Swiss mice (postnatal age 9-42 days) with",
    "lipopolysaccharide (LPS)-induced systemic inflammation (Zheng 2021).",
    "Apparent clearance (CL/F) and volume of distribution (Vd/F) scale",
    "allometrically with current body weight (exponents fixed at 0.75 and 1,",
    "referenced to 9.4 g = 0.0094 kg) and follow a biphasic postnatal-age",
    "sigmoid hyperbolic exponential ontogeny curve (rising to a peak around",
    "postnatal day 24-28 and declining toward adult values); intraperitoneal",
    "LPS dose (2 or 5 mg/kg administered 20-23 h prior to midazolam) reduces",
    "CL/F multiplicatively relative to saline control. Exponential IIV on CL/F",
    "and Vd/F; proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Zheng Y, Ye PP, Zhou Y, Wu SY, Liu XT, Du B, Tang BH, Kan M, Nie AQ,",
    "Yin R, Wang M, Hao GX, Song LL, Yang XM, Huang X, Su LQ, Wang WQ,",
    "van den Anker J, Zhao W. LPS-Induced Inflammation Affects Midazolam",
    "Clearance in Juvenile Mice in an Age-Dependent Manner.",
    "J Inflamm Res. 2021;14:3697-3706. doi:10.2147/JIR.S321492",
    sep = " "
  )
  vignette <- "Zheng_2021_midazolam_mouse"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description        = "Current body weight measured 20-23 h after LPS and prior to midazolam administration",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed over the 3 h PK sampling window. Zheng 2021 Table 1 and",
        "Table 3 report current body weight (CW) in grams (range 5.1-33.7 g,",
        "reference 9.4 g). Canonical WT is in kg, so model() scales by",
        "(WT / 0.0094)^0.75 on CL/F and (WT / 0.0094)^1 on Vd/F."
      ),
      source_name        = "CW"
    ),
    PNA = list(
      description        = "Postnatal age",
      units              = "months",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Time-fixed over the 3 h PK sampling window. Zheng 2021 Eq. 2 and",
        "Table 3 express PNA in days (cohort range 9-42 days, median 18 days).",
        "Canonical PNA is in months, so model() converts to days via",
        "pna_d <- PNA * 30.4375 before evaluating F_PNA-CL and F_PNA-Vd."
      ),
      source_name        = "PNA"
    ),
    DOSE_LIPOPOLYSACCHARIDE_MGKG = list(
      description        = "Intraperitoneal lipopolysaccharide (LPS) inflammatory-challenge dose administered 20-23 h before midazolam",
      units              = "mg/kg",
      type               = "continuous",
      reference_category = "0 mg/kg (saline control)",
      notes              = paste(
        "Studied levels are 0 (saline control), 2, and 5 mg/kg IP (Table 1 and",
        "Table 3). Enters CL/F categorically as F_LPS = 1 at 0 mg/kg,",
        "cov_lps2_cl (0.991) at 2 mg/kg, and cov_lps5_cl (0.859) at 5 mg/kg.",
        "Values other than 2 or 5 mg/kg default to the control multiplier of 1."
      ),
      source_name        = "LPS"
    )
  )

  covariatesDataExcluded <- list(
    SAA1 = list(
      description        = "Plasma serum amyloid A protein 1 concentration measured 20-23 h after LPS administration",
      units              = "ug/mL",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Screened in forward selection on CL/F (Table 2; delta OFV = 2.1,",
        "P > 0.05) and not retained in the final model. Table 1 medians",
        "(ranges): 0.96 (0.14-4.22) ug/mL control, 105.75 (26.62-268.33) ug/mL",
        "LPS 2 mg/kg, and 276.61 (74.82-851.75) ug/mL LPS 5 mg/kg."
      ),
      source_name        = "SAA1"
    )
  )

  compartmentData <- list(
    depot   = list(analyte = "midazolam", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "midazolam", units = "ug", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species        = "mouse (Swiss)",
    n_subjects     = 220L,
    n_studies      = 1L,
    n_samples      = 354L,
    age_range      = "9-42 days PNA",
    age_median     = "18 days PNA",
    ga_range       = "19-21 days gestational age at birth",
    weight_range   = "5.1-33.7 g current body weight (5.33-33.1 g pre-LPS)",
    weight_median  = "10.4 g control, 9.3 g LPS 2 mg/kg, 9.2 g LPS 5 mg/kg (model reference 9.4 g)",
    sex_female_pct = NA_real_,
    disease_state  = "LPS-induced systemic inflammation (2 or 5 mg/kg IP 20-23 h pre-dose) vs saline control",
    dose_range     = "0.2 mg/kg midazolam SC single dose (50 uL for PNA <= 18 d; 100 uL for PNA > 18 d)",
    notes          = paste(
      "Table 1 and Methods ('Inflammatory Mouse Model', 'Pharmacokinetic",
      "Study'): 220 Swiss mice (77 saline control, 77 LPS 2 mg/kg, 66 LPS",
      "5 mg/kg; 9-day-old mice were not available in the 5 mg/kg LPS group due",
      "to poor tolerance) contributing 354 plasma samples (0.22-79.16 ng/mL)",
      "collected at 5, 15, 45, 120, and 180 min post-dose (3 mice per time",
      "point per age; 3 samples pooled at PNA 9 and 12 days). Mice aged",
      "9-28 days (n = 184) were not sex-differentiated; mice aged 35-42 days",
      "(n = 36) were 50% male and 50% female. Fitted in NONMEM 7.2 (FOCE-I)."
    )
  )

  ini({
    # Structural PK parameters (Table 3)
    lka            <- log(15.3);     label("First-order subcutaneous absorption rate constant (1/h)")                     # Table 3: ka = 15.3 1/h (CV 9.9%; bootstrap 15.3 [13.1-17.9])
    lcl            <- log(0.00454);  label("Baseline apparent clearance scaling factor at 9.4 g (L/h)")                   # Table 3: theta1 = 0.00454 L/h (CV 12.2%; bootstrap 0.00454 [0.00357-0.00544])
    lvc            <- log(0.0124);   label("Baseline apparent volume of distribution scaling factor at 9.4 g (L)")        # Table 3: theta6 = 0.0124 L (CV 14.9%; bootstrap 0.0124 [0.0097-0.0154])

    # Allometric body-weight exponents (Table 3 equations)
    cov_wt_cl        <- fixed(0.75);   label("Allometric body-weight exponent on CL/F (unitless)")                          # Table 3: CL equation uses (CW/9.4)^0.75
    cov_wt_vc        <- fixed(1);      label("Allometric body-weight exponent on Vd/F (unitless)")                          # Table 3: Vd equation uses (CW/9.4)^1

    # Postnatal-age ontogeny parameters (Equation 2 and Table 3)
    cov_pna_cl       <- 106;           label("Postnatal-age ontogeny numerator coefficient on CL/F (day)")                  # Table 3: theta2 = 106 (CV 3.5%; bootstrap 106 [101-114])
    cov_pna_pna50_cl <- 17.6;          label("Postnatal age at half-maximal CL/F ontogeny exponent, PNA50 (day)")           # Table 3: theta3 = 17.6 days (CV 1.2%; bootstrap 17.6 [17.2-18.0])
    cov_pna_vc       <- 53.4;          label("Postnatal-age ontogeny numerator coefficient on Vd/F (day)")                  # Table 3: theta7 = 53.4 (CV 9.9%; bootstrap 53.0 [45.5-62.9])
    cov_pna_pna50_vc <- 17.8;          label("Postnatal age at half-maximal Vd/F ontogeny exponent, PNA50 (day)")           # Table 3: theta8 = 17.8 days (CV 3.0%; bootstrap 17.8 [16.9-18.7])

    # LPS inflammatory challenge multipliers on CL/F (Table 3)
    cov_lps2_cl      <- 0.991;         label("Multiplicative effect of 2 mg/kg LPS on CL/F relative to control (unitless)") # Table 3: theta4 = 0.991 (CV 6.0%; bootstrap 0.987 [0.901-1.090]) if LPS = 2 mg/kg
    cov_lps5_cl      <- 0.859;         label("Multiplicative effect of 5 mg/kg LPS on CL/F relative to control (unitless)") # Table 3: theta5 = 0.859 (CV 6.7%; bootstrap 0.859 [0.773-0.963]) if LPS = 5 mg/kg

    # Inter-individual variability (Equation 1 exponential model; Table 3 CV% converted via omega^2 = log(1 + CV^2))
    etalcl         ~ log(1 + 0.236^2) # Table 3: IIV CL = 23.6% (CV 7.5%; bootstrap 22.9% [19.8-25.8]); omega^2 = 0.05420
    etalvc         ~ log(1 + 0.252^2) # Table 3: IIV Vd = 25.2% (CV 13.7%; bootstrap 24.3% [17.9-29.6]); omega^2 = 0.06157

    # Residual variability (Table 3)
    propSd         <- 0.266;         label("Proportional residual error (fraction)")                                      # Table 3: Proportional residual variability = 26.6% (CV 7.9%; bootstrap 26.4% [23.1-29.8])
  })

  model({
    # 1. Derived covariate terms
    # Canonical PNA is in months; Eq. 2 and Table 3 use PNA in days (1 month = 30.4375 days).
    pna_d    <- PNA * 30.4375
    f_pna_cl <- exp((cov_pna_cl * pna_d^3) / (cov_pna_pna50_cl^4 + pna_d^4))
    f_pna_vc <- exp((cov_pna_vc * pna_d^3) / (cov_pna_pna50_vc^4 + pna_d^4))

    # Categorical LPS dose multiplier on CL/F (Table 3: F_LPS = theta4^{2mg/kg} * theta5^{5mg/kg})
    f_lps <- 1
    if (DOSE_LIPOPOLYSACCHARIDE_MGKG == 2) {
      f_lps <- cov_lps2_cl
    }
    if (DOSE_LIPOPOLYSACCHARIDE_MGKG == 5) {
      f_lps <- cov_lps5_cl
    }

    # 2. Individual PK parameters
    # Canonical WT is in kg; Table 3 normalises CW (g) by 9.4 g (= 0.0094 kg).
    ka  <- exp(lka)
    cl  <- exp(lcl + etalcl) * (WT / 0.0094)^cov_wt_cl * f_pna_cl * f_lps
    vc  <- exp(lvc + etalvc) * (WT / 0.0094)^cov_wt_vc * f_pna_vc

    # 3. Micro-constants
    kel <- cl / vc

    # 4. ODE system (amounts in ug, time in h)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Observation and residual error (ug / L = ng / mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
