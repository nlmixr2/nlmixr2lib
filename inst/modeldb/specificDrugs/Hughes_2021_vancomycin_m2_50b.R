Hughes_2021_vancomycin_m2_50b <- function() {
  description <- paste(
    "Two-compartment intravenous population PK model for vancomycin in children and young adults",
    "(51 days to 21 years) in a paediatric intensive care unit.",
    "This is the prespecified continuous-learning model M2-50(B), fitted in NONMEM to",
    "a random 50-patient subsample of the 350-patient training set.",
    "Clearance = theta * (WT/70)^0.75 * (1/SCR)^theta_SCR * (AGE/7)^theta_AGE times a fixed sigmoid",
    "postmenstrual-age maturation (TM50 55.4 weeks, Hill 3.33); both volumes scale linearly on WT/70",
    "and Q on (WT/70)^0.75. IIV on CL, V1, V2 and Q with CL-V1 correlation; combined additive and",
    "proportional residual error.",
    "The NONMEM covariance step failed for this fit (no standard errors); the authors left it out of",
    "their Figure 2 and 3 comparisons.",
    "Fifteen sibling fits (M1/M2 x 350/200/100/50(A-E)) share this structure; see the vignette.",
    sep = " "
  )

  reference <- paste(
    "Hughes JH, Tong DMH, Lucas SS, Faldasz JD, Goswami S, Keizer RJ. Continuous learning in",
    "model-informed precision dosing: a case study in pediatric dosing of vancomycin.",
    "Clin Pharmacol Ther 2021;109(1):233-242. doi:10.1002/cpt.2088. Parameter estimates from Table 4",
    "(M2-50(B) column); covariate equations from the Methods and the Supplementary Material S1 NONMEM",
    "control stream ('Estimation of Pre-specified 2-cmt model'). The maturation constants are cited",
    "to Rhodin MM et al. Pediatr Nephrol 2009;24:67-76.",
    sep = " "
  )

  vignette <- "Hughes_2021_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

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
      notes = paste(
        "Total body weight, time-varying (Methods: 'All SCR and weight measurements collected during",
        "the treatment course were included'; NONMEM handled time-varying covariates by next-observation",
        "carried backward). Allometric reference 70 kg. Table 2, training population: median 12.25 kg",
        "(range 2.1-110.6).",
        sep = " "
      ),
      source_name = "WT"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying serum creatinine in mg/dL (Methods: 'SCR (mg/dl) was selected as a covariate",
        "acting on clearance'). Enters clearance as (1/SCR)^cov_creat_cl, i.e. the reference value is",
        "1 mg/dL. No floor or cap is applied (Supplementary Material S1 control stream:",
        "(1/CR)**THETA(3)). Table 2, training population, SCR at treatment start: median 0.3 mg/dL",
        "(range 0.1-9.4); the table prints the unit as 'years', a typesetting slip.",
        sep = " "
      ),
      source_name = "CR"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Postnatal age in years, recalculated at every dose and observation record (Methods). Enters",
        "clearance as (AGE/7)^cov_age_cl, so it must be strictly positive. Table 2, training population:",
        "median 3.5 years (range 0.2-20.5); inclusion was 51 days to 21 years.",
        sep = " "
      ),
      source_name = "AGE"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Postmenstrual age in WEEKS (Methods: 'a maturation factor based on postmenstrual age (weeks)'),",
        "recalculated at every record. Drives the fixed sigmoid maturation",
        "PMA^3.33 / (PMA^3.33 + 55.4^3.33) on clearance. The paper does not say how PMA was derived",
        "for patients without a recorded gestational age; with no gestational-age data, PMA = 40 +",
        "postnatal weeks (term birth) is the natural reading. The factor is above 0.98 from about",
        "18 months of postnatal age onward, so the choice matters only for infants.",
        sep = " "
      ),
      source_name = "PMA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    n_concentrations = 208L,
    age_range = "0.2-20.5 years (inclusion 51 days to 21 years)",
    age_median = "3.5 years",
    weight_range = "2.1-110.6 kg",
    weight_median = "12.25 kg",
    sex_female_pct = 39.4,
    race_ethnicity = "Not reported",
    disease_state = paste(
      "Children and young adults in the intensive care unit of UCSF Benioff Children's Hospital",
      "treated with intravenous vancomycin under routine model-informed precision dosing",
      "(InsightRX, using the Le 2014 model), with at least one vancomycin serum level. Indication",
      "and severity of illness were not collected.",
      sep = " "
    ),
    dose_range = paste(
      "Intravenous vancomycin intermittent infusions as given in routine care (dose amounts, infusion",
      "rates and times taken from the medication record; doses not summarised in the paper).",
      sep = " "
    ),
    regions = "United States (single centre: UCSF Benioff Children's Hospital, San Francisco)",
    renal_function = "Serum creatinine at treatment start median 0.3 mg/dL (range 0.1-9.4), Table 2",
    sampling = paste(
      "Routine therapeutic drug monitoring, predominantly troughs: about 1% of levels were peaks",
      "(within 2 h after the end of infusion); median 2 levels per patient.",
      sep = " "
    ),
    notes = paste(
      "A random subsample of 50 patients drawn from the 350-patient training population (Figure 1;",
      "Supplementary Material S2 draws it with set.seed(31), taking the five 50-patient sets in the order A-E). The paper reports demographics only for",
      "the full 350-patient training population, which are the ranges given above.",
      "Data collected March 2018 to May 2020. Percent male 60.6 in the training population (Table 2).",
      sep = " "
    )
  )

  ini({
    # Structural parameters: Table 4, M2-50(B) column. Reference patient: WT 70 kg,
    # SCR 1 mg/dL, AGE 7 years (the maturation factor is about 1 at that age).
    # Table 4 footnote: no RSE because the covariance step could not be performed.
    lcl <- log(3.67); label("Clearance at WT 70 kg, SCR 1 mg/dL, AGE 7 years (L/h)")
    # Table 4, M2-50(B) 'thetaCL' = 3.67 L/hr (no RSE: covariance step failed)
    lvc <- log(28.3); label("Central volume at WT 70 kg (L)")
    # Table 4, M2-50(B) 'thetaV' = 28.3 L (no RSE: covariance step failed)
    lvp <- log(28.5); label("Peripheral volume at WT 70 kg (L)")
    # Table 4, M2-50(B) 'thetaV2' = 28.5 L (no RSE: covariance step failed)
    lq <- log(1.69); label("Intercompartmental clearance at WT 70 kg (L/h)")
    # Table 4, M2-50(B) 'thetaQ' = 1.69 L/hr (no RSE: covariance step failed)

    # Fixed covariate structure: Methods equations for TVCL / TVV
    # / TVV2 / TVQ
    # and the Supplementary Material S1 control stream, which hard-codes the
    # exponents and the maturation constants (HILL = 3.33, TM50 = 55.4).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on (WT/70) for CL (unitless)")
    cov_wt_vc <- fixed(1); label("Allometric exponent on (WT/70) for V (unitless)")
    cov_wt_vp <- fixed(1); label("Allometric exponent on (WT/70) for V2 (unitless)")
    cov_wt_q <- fixed(0.75); label("Allometric exponent on (WT/70) for Q (unitless)")
    tmat50 <- fixed(55.4); label("Postmenstrual age at 50% clearance maturation (week)")
    hill_mat <- fixed(3.33); label("Hill coefficient of clearance maturation (unitless)")

    # Estimated covariate effects on CL.
    cov_creat_cl <- 0.474; label("Power exponent on (1/SCR) for CL (unitless)")
    # Table 4, M2-50(B) 'thetaSCR' = 0.474 (no RSE: covariance step failed)
    cov_age_cl <- 0.0853; label("Power exponent on (AGE/7) for CL (unitless)")
    # Table 4, M2-50(B) 'thetaAGE' = 0.0853 (no RSE: covariance step failed)

    # IIV. The table prints the random effects on the NONMEM standard-deviation /
    # correlation scale: diagonal rows are SD(eta), the 'etaCL~etaV' row is the
    # correlation coefficient (see the vignette for why). Variances are SD^2 and
    # the covariance is r * SD(etaCL) * SD(etaV).
    # The CL-V correlation of this fit is printed as 1: the estimate sits on the
    # boundary and the 2x2 block is singular, so rxode2 cannot sample it. A
    # correlation of exactly 1 means etaV = (SD_V / SD_CL) * etaCL; model() below
    # encodes that, which has the same joint distribution as the printed block.
    etalcl ~ 0.298116
    # Table 4, M2-50(B) 'etaCL' = 0.546 (no RSE: covariance step failed); variance = 0.546^2
    # Table 4, M2-50(B) 'etaCL~etaV' = 1 and 'etaV' = 0.95 (no RSE: covariance step failed) are used in model().
    etalvp ~ 0.0000099856
    # Table 4, M2-50(B) 'etaV2' = 0.00316 (no RSE: covariance step failed); variance 0.00316^2
    etalq ~ 2.2201
    # Table 4, M2-50(B) 'etaQ' = 1.49 (no RSE: covariance step failed); variance 1.49^2

    # Residual error: Y = IPRED*(1+EPS(1)) + EPS(2) with two independent SIGMAs
    # (Supplementary Material S1), i.e. variances add as in add() + prop().
    addSd <- 0.0105; label("Additive residual error (mg/L)")
    # Table 4, M2-50(B) 'Add.' = 0.0105 mg/L (no RSE: covariance step failed)
    propSd <- 0.267; label("Proportional residual error (fraction)")
    # Table 4, M2-50(B) 'Prop.' = 0.267 (no RSE: covariance step failed); printed under a '%' unit but as a fraction
  })
  model({
    # Fixed sigmoid maturation of clearance on postmenstrual age (weeks).
    fmat <- PAGE^hill_mat / (PAGE^hill_mat + tmat50^hill_mat)

    # TVCL = thetaCL * (WT/70)^0.75 * (1/SCR)^thetaSCR * (AGE/7)^thetaAGE * Fmat
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (1 / CREAT)^cov_creat_cl *
      (AGE / 7)^cov_age_cl * fmat
    # Correlation of 1 between etaCL and etaV: etaV is a scaled copy of etaCL.
    vc <- exp(lvc + (0.95 / 0.546) * etalcl) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp + etalvp) * (WT / 70)^cov_wt_vp
    q <- exp(lq + etalq) * (WT / 70)^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # S1 = V: dose in mg over volume in L gives mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
