Capparelli_2001_vancomycin <- function() {
  description <- "Two-compartment IV population PK model for vancomycin in newborns and infants under 2 years of age (Capparelli 2001); linear-in-weight clearance with inverse serum creatinine, postnatal age (for CR < 0.7 mg/dL), gestational age > 28 weeks, and weight-independent intercept; Vss linear in weight with Vc = 0.666 * Vss and Q linear in weight."
  reference <- "Capparelli EV, Lane JR, Romanowski GL, McFeely EJ, Murray W, Sousa P, Kildoo C, Connor JD. The influences of renal function and maturation on vancomycin elimination in newborns and infants. J Clin Pharmacol. 2001;41(9):927-934. doi:10.1177/00912700122010898"
  vignette <- "Capparelli_2001_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying body weight (kg). Capparelli 2001 Table I: median 2.0 kg (IQR 1.04-3.60), mean +/- SD 2.82 +/- 2.33 kg; typical study infant in Table IV footnote = 1.8 kg. Scales CL, Vss (with additive intercept 0.010 L), and Q linearly.",
      source_name = "WT"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying serum creatinine (mg/dL). Capparelli 2001 Table I: median 0.6 mg/dL (IQR 0.4-0.9), mean +/- SD 0.7 +/- 0.5 mg/dL; 27% of samples > 0.7 mg/dL (Table II), 311 concentrations > 0.8 mg/dL (Abstract). Enters CL inversely as 0.028 / CREAT and gates the postnatal-age term (applied when CREAT < 0.7 mg/dL per Table IV footnote).",
      source_name = "CR"
    ),
    PNA = list(
      description = "Postnatal age",
      units = "months",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying postnatal age. Canonical PNA is in months; Capparelli 2001 Table IV uses postnatal age in days (AGE), recovered inside model() via pna_days = PNA * 30.4375. Table I: median 27 days (IQR 15-74), mean +/- SD 70 +/- 100 days. Per Table IV footnote, the PNA slope (0.000127 L/h/kg/day) is applied only when CREAT < 0.7 mg/dL.",
      source_name = "AGE"
    ),
    GA = list(
      description = "Gestational age at birth",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-fixed gestational age at birth (weeks). Capparelli 2001 Table I: median 33.5 weeks (IQR 28-40), mean +/- SD 33.5 +/- 6.0 weeks; 64% < 36 weeks, 31% <= 28 weeks. Enters model() via derived binary indicator ga28 = ifelse(GA > 28, 1, 0) per Table IV footnote ('GA28 is 1 if gestational age > 28 weeks and 0 if gestational age <= 28 weeks'). Collected in infants < 60 days of age in the study; for older infants without GA recorded, setting GA > 28 sets ga28 = 1.",
      source_name = "GA28"
    )
  )

  covariatesDataExcluded <- list(
    ECMO_STATUS = list(
      description = "Concurrent extracorporeal membrane oxygenation (ECMO) indicator - screened but not retained",
      units = "(binary)",
      type = "binary",
      notes = "Capparelli 2001 Table II & Table III (p. 929-930): 4.4% of samples (13 patients); univariate delta-MOF = -18 on CL and -5 on Vd, but multivariate delta-MOF = -0.2 on CL and -4.5 on Vd after adjusting for 1/CR, PNA, and GA28 (threshold > 6.6 for retention)."
    ),
    APGAR5 = list(
      description = "5-minute Apgar score < 7 indicator - screened but not retained",
      units = "(binary)",
      type = "binary",
      notes = "Capparelli 2001 Table III (p. 930): Apgar5 < 7 on CL (if < 14 days: univariate delta-MOF = -61, multivariate = -0.1; if < 28 days: univariate = -27, NI in multivariate). Collected in infants < 60 days of age; not retained."
    ),
    SEXF = list(
      description = "Female sex indicator - screened but not retained",
      units = "(binary)",
      type = "binary",
      notes = "Capparelli 2001 Table I & Table III (p. 929-930): 54% female / 46% male; univariate delta-MOF = -0.0 on CL and -0.5 on Vd; not included in multivariate evaluation."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 374L,
    n_studies = 4L,
    age_range = "postnatal age < 2 years (eligible < 1 year at entry; multiple courses up to 2 years included; youngest PK sample at day 3 of life)",
    age_median = "27 days (IQR 15-74; mean +/- SD 70 +/- 100 days)",
    weight_range = "IQR 1.04-3.60 kg (full range not reported)",
    weight_median = "2.0 kg (mean +/- SD 2.82 +/- 2.33 kg; typical infant in Table IV = 1.8 kg)",
    sex_female_pct = 54,
    race_ethnicity = "Not reported in source paper",
    disease_state = "Hospitalized newborns and infants (< 2 years) receiving intravenous vancomycin therapy across four clinical institutions (including 27% of samples with CR > 0.7 mg/dL and 4.4% on ECMO)",
    dose_range = "Clinician-determined IV infusions; most commonly 15 mg/kg every 12 to 24 h",
    regions = "United States (4 institutions in California: UCSDMC, CHSD, LBMMC, LPCHS)",
    ga_median = "33.5 weeks (IQR 28-40; mean +/- SD 33.5 +/- 6.0 weeks; 64% < 36 weeks, 31% <= 28 weeks)",
    renal_function = "Serum creatinine median 0.6 mg/dL (IQR 0.4-0.9; mean +/- SD 0.7 +/- 0.5 mg/dL); 311 samples > 0.8 mg/dL",
    n_concentrations = 1103L,
    validation_cohort = "67 infants, 160 serum concentrations across 134 courses at UCSDMC (1998); median PNA 18 days (IQR 10-32), median GA 28 weeks (IQR 26-36), median CR 0.6 mg/dL (IQR 0.4-0.9)",
    notes = "Index cohort demographics from Capparelli 2001 Table I and Table II (p. 929). Four sites: UCSDMC (594 samples), CHSD (327 samples), LBMMC (99 samples, nested intensive PK study from Kildoo et al. 1990), and LPCHS (83 samples). Serum vancomycin assayed by EMIT (UCSDMC) and TDx (CHSD, LBMMC, LPCHS), all CVs < 7%."
  )

  ini({
    # Clearance structural parameters (Capparelli 2001 Table IV, p. 930):
    #   Cl(L/h) = WT * (0.028/CR + 0.000127 * AGE + 0.0123 * GA28) + 0.006
    lcl <- log(0.006)
    label("Weight-independent clearance intercept (L/h)") # Table IV (p. 930): + 0.006 L/h
    cov_creat_cl <- 0.028
    label("Weight-scaled inverse serum creatinine coefficient on CL (L*mg/dL/h/kg)") # Table IV (p. 930): 0.028/CR * WT
    cov_pna_cl <- 0.000127
    label("Weight-scaled postnatal-age slope on CL for CR < 0.7 mg/dL (L/h/kg/day)") # Table IV (p. 930): 0.000127 * AGE * WT
    cov_ga_cl <- 0.0123
    label("Weight-scaled gestational age > 28 weeks increment on CL (L/h/kg)") # Table IV (p. 930): 0.0123 * GA28 * WT

    # Volume structural parameters (Capparelli 2001 Table IV, p. 930):
    #   Vss(L) = 0.793 * WT + 0.010; Vc(L) = 0.666 * Vss; Vp(L) = (1 - 0.666) * Vss
    # Exact bijection onto canonical (lvc_wtslope, lvc, lvp_ratio):
    #   Vc = (0.666 * 0.793 * WT + 0.666 * 0.010) * exp(etalvc)
    #   Vp = Vc * ((1 - 0.666) / 0.666) -> Vss = Vc + Vp = (0.793 * WT + 0.010) * exp(etalvc)
    lvc_wtslope <- log(0.666 * 0.793)
    label("Weight-proportional central volume component (L/kg)") # Table IV (p. 930): 0.666 * 0.793 = 0.528138 L/kg
    lvc <- log(0.666 * 0.010)
    label("Weight-independent central volume intercept (L)") # Table IV (p. 930): 0.666 * 0.010 = 0.00666 L
    lvp_ratio <- log((1 - 0.666) / 0.666)
    label("Ratio of peripheral to central volume of distribution (unitless)") # Table IV (p. 930): (1 - 0.666) / 0.666 = 0.501502

    # Inter-compartmental clearance (Capparelli 2001 Table IV, p. 930):
    #   Q(L/h) = 0.0334 * WT
    lq <- log(0.0334)
    label("Inter-compartmental clearance per kg body weight (L/h/kg)") # Table IV (p. 930): Q(L/h) = 0.0334 * WT

    # Inter-individual variability (Capparelli 2001 Table IV, p. 930).
    # Methods (p. 928) specify exponential IIV with off-diagonal covariance between
    # volume and clearance, but Table IV reports only the diagonal CVs (Cl = 32%,
    # Vdss = 16%); off-diagonal covariance is unreported and encoded as zero.
    # omega^2 = log(CV^2 + 1). etalvc scales both Vc and Vp equally via lvp_ratio,
    # reproducing 16% CV on Vss = Vc + Vp.
    etalcl ~ log(1 + 0.32^2) # Table IV (p. 930): Intersubject Cl = 32% CV (omega^2 = 0.09749)
    etalvc ~ log(1 + 0.16^2) # Table IV (p. 930): Intersubject Vdss = 16% CV (omega^2 = 0.02528)

    # Combined residual error (Capparelli 2001 Table IV, p. 930: '14% +/- 3.4 mcg/ml')
    propSd <- 0.14
    label("Proportional residual error (fraction)") # Table IV (p. 930): Residual 14%
    addSd <- 3.4
    label("Additive residual error (ug/mL)") # Table IV (p. 930): Residual +/- 3.4 mcg/ml
  })

  model({
    # 1. Derived covariate terms (Capparelli 2001 Table IV footnote, p. 930)
    # Canonical PNA is in months; convert to postnatal days (1 month = 30.4375 days).
    pna_days <- PNA * 30.4375
    age_term <- ifelse(CREAT < 0.7, pna_days, 0)
    ga28 <- ifelse(GA > 28, 1, 0)

    # 2. Individual PK parameters (Capparelli 2001 Table IV, p. 930)
    cl <- (WT * (cov_creat_cl / CREAT + cov_pna_cl * age_term + cov_ga_cl * ga28) + exp(lcl)) * exp(etalcl)
    vc <- (exp(lvc_wtslope) * WT + exp(lvc)) * exp(etalvc)
    vp <- vc * exp(lvp_ratio)
    q <- exp(lq) * WT

    # 3. Micro-constants (NONMEM ADVAN3 TRANS3 parameterization)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment ODE system
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and residual error (dose mg / volume L -> mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
