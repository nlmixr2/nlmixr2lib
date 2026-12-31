Potts_2009_dexmedetomidine <- function() {
  description <- "Two-compartment population PK model of intravenous dexmedetomidine in children from 1 week to 14 years in paediatric intensive care, perioperative and procedural sedation settings (Potts 2009), pooled from four studies. Clearance, intercompartmental clearance and both volumes are scaled allometrically to a 70 kg adult (exponent 3/4 on clearances, 1 on volumes); clearance matures with postmenstrual age through a Hill function (TM50 44.5 weeks, Hill 2.56) and is 27% lower in postoperative cardiac-surgery children receiving a continuous infusion. Diagonal log-normal IIV on CL, V1, Q and V2; proportional residual error."
  reference <- "Potts AL, Anderson BJ, Warman GR, Lerman J, Diaz SM, Vilo S. Dexmedetomidine pharmacokinetics in pediatric intensive care - a pooled analysis. Paediatr Anaesth. 2009;19(11):1119-1129. doi:10.1111/j.1460-9592.2009.03133.x"
  vignette <- "Potts_2009_dexmedetomidine"

  units <- list(time = "h", dosing = "ug", concentration = "ug/L") # Table 2: CL l/h/70 kg, V l/70 kg; doses ug/kg (Table 1), concentrations ug/L (Figures 3-5)

  compartmentData <- list(
    central = list(analyte = "dexmedetomidine", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "dexmedetomidine", units = "ug", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric size descriptor standardised to 70 kg (Methods 'Covariate analysis': Pi = Pstd * (Wi / Wstd)^PWR with Wstd = 70 kg; PWR = 0.75 for clearances, 1 for volumes). Pooled-cohort range 3.1-58.9 kg (Table 1).",
      source_name = "W"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Declared in WEEKS (not the register default of months) because the maturation half-time TM50 = 44.5 weeks is on that scale (Methods: 'PMA is the postmenstrual age in weeks'). The paper's term-neonate anchor ('Clearance at birth in a term neonate was 18.19 l/h/70 kg') and Table 3 age 0 = 18.20 l/h/70 kg both correspond to PMA = 40 weeks, so PMA = 40 weeks + postnatal age in weeks for a term-born child.",
      source_name = "PMA"
    ),
    SURG_CARD_CONTINF = list(
      description = "Postoperative cardiac-surgery child receiving a continuous intravenous dexmedetomidine infusion",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = child receiving a continuous dexmedetomidine infusion in intensive care after cardiac surgery (the Finf group; in the estimation pool this was the Study 2 (Diaz 2007) infusion cohort, 1 ug/kg bolus then 0.2 ug/kg/h for up to ~16 h); 0 = everyone else, including cardiac-surgery children given a single bolus early after surgery (Study 4, 'Clearance in cardiac children given bolus immediately after surgery was similar to those from the rest of the population') and children given a continuous infusion for general sedation (Table 4 applies Finf only to the 'postoperative cardiac infusion' column). Study 2 also enrolled craniofacial-surgery children; the paper describes the factor only as applying to children 'receiving dexmedetomidine infusion after cardiac surgery'.",
      source_name = "Finf"
    )
  )

  population <- list(
    n_subjects = 95,
    n_studies = 4,
    n_observations = 730,
    species = "human",
    age_range = "1 week to 14.4 years (Table 1 pooled range 0.01-14.4 years)",
    age_mean = "3.83 years (Abstract median 3 years)",
    weight_range = "3.1-58.9 kg",
    weight_mean = "16.05 kg (Abstract median 13.3 kg)",
    sex_female_pct = NA,
    disease_state = "Children given intravenous dexmedetomidine for sedation: after urologic, lower-abdominal or plastic surgery (Study 1, Petroz 2006), in intensive care after low-risk cardiac or craniofacial surgery (Study 2, Diaz 2007, continuous infusion), for bronchoscopy or MRI (Study 3, Vilo 2008), and after cardiac surgery (Study 4, Potts 2008).",
    dose_range = "Slow IV bolus 1-6 ug/kg over 5-10 min (Studies 1, 3, 4); 1 ug/kg bolus then 0.2 ug/kg/h infusion (Study 2).",
    regions = "Canada and South Africa (Study 1), USA (Study 2), Finland (Study 3), New Zealand (Study 4).",
    notes = "Pooled analysis of four published paediatric dexmedetomidine PK studies (Table 1). Venous sampling in Studies 1-3 and arterial in Study 4; no sampling-site effect was found. Sex distribution was not reported. Only four neonates were included, and the 19 children aged 1-6 months were all from cardiac intensive care."
  )

  ini({
    # Structural parameters standardised to a 70 kg mature adult (Table 2a).
    lcl <- log(42.1); label("Clearance for a 70 kg mature adult (L/h)") # Table 2a 'CLstd' = 42.1 l/h/70 kg (95% CI 38.7, 45.8)
    lvc <- log(56.3); label("Central volume for a 70 kg adult (L)") # Table 2a 'V1std' = 56.3 l/70 kg (95% CI 44.5, 67.4)
    lq <- log(78.3); label("Intercompartmental clearance for a 70 kg adult (L/h)") # Table 2a 'Qstd' = 78.3 l/h/70 kg (95% CI 50.7, 98.4)
    lvp <- log(69); label("Peripheral volume for a 70 kg adult (L)") # Table 2a 'V2std' = 69 l/70 kg (95% CI 57.5, 80.3)

    # Theory-based allometric exponents (Methods 'Covariate analysis').
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL (unitless)") # Methods: PWR = 0.75 for clearance
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on V1 (unitless)") # Methods: PWR = 1 for distribution volumes
    cov_wt_q <- fixed(0.75); label("Allometric exponent of WT on Q (unitless)") # Methods: PWR = 0.75 for clearance
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT on V2 (unitless)") # Methods: PWR = 1 for distribution volumes

    # Hill postmenstrual-age maturation of CL (Table 2 footnote equation).
    ltmat50 <- log(44.5); label("Postmenstrual age at 50% CL maturation, TM50 (week)") # Table 2a 'TM50 (weeks)' = 44.5 (95% CI 36.8, 50.3)
    hill <- 2.56; label("Hill coefficient of the CL maturation function (unitless)") # Table 2a 'N' = 2.56 (95% CI 1.65, 3.78)

    # Clearance factor for postoperative cardiac children receiving infusion.
    cov_surg_card_continf_cl <- 0.73; label("Multiplicative factor on CL for postoperative cardiac-surgery children on continuous infusion (unitless)") # Table 2a 'Finf' = 0.73 (95% CI 0.60, 0.88)

    # IIV: Table 2a '%BSV' read as a log-normal CV, omega^2 = log(1 + CV^2).
    # Methods states the CL-V covariance was incorporated, but no covariance
    # or correlation value is reported, so the IIV is encoded diagonal.
    etalcl ~ 0.0912 # Table 2a '%BSV' CL = 30.9 -> log(1 + 0.309^2) = 0.0912
    etalvc ~ 0.3190 # Table 2a '%BSV' V1 = 61.3 -> log(1 + 0.613^2) = 0.3190
    etalq ~ 0.1283 # Table 2a '%BSV' Q = 37.0 -> log(1 + 0.370^2) = 0.1283
    etalvp ~ 0.1996 # Table 2a '%BSV' V2 = 47.0 -> log(1 + 0.470^2) = 0.1996

    # Residual error: single proportional term; the additive terms were fixed
    # at zero in the final model (Results, paragraph after Table 3).
    propSd <- 0.162; label("Proportional residual SD (fraction)") # Results: 'single proportional term (16.2%) for all studies'
  })
  model({
    # Allometric size scaling to 70 kg.
    fsize_cl <- (WT / 70)^cov_wt_cl
    fsize_vc <- (WT / 70)^cov_wt_vc
    fsize_q <- (WT / 70)^cov_wt_q
    fsize_vp <- (WT / 70)^cov_wt_vp

    # Hill maturation of CL on postmenstrual age in weeks.
    tmat50 <- exp(ltmat50)
    fmat <- PAGE^hill / (PAGE^hill + tmat50^hill)

    # Finf applies only to postoperative cardiac children on infusion.
    finf <- cov_surg_card_continf_cl^SURG_CARD_CONTINF

    cl <- exp(lcl + etalcl) * fsize_cl * finf * fmat
    vc <- exp(lvc + etalvc) * fsize_vc
    q <- exp(lq + etalq) * fsize_q
    vp <- exp(lvp + etalvp) * fsize_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # central in ug, vc in L -> ug/L
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
