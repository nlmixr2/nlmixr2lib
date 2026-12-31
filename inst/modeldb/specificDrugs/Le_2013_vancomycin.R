Le_2013_vancomycin <- function() {
  description <- paste(
    "One-compartment population PK model for intravenous vancomycin in hospitalised children",
    "aged 3 months to 21 years (Le 2013). Clearance scales allometrically on body weight",
    "(exponent fixed at 0.75, no reference weight), with power effects of serum creatinine",
    "(0.48 mg/dL / CREAT)^0.362 and of log-transformed age in days (ln(age) / 7.8)^0.995;",
    "volume of distribution is proportional to body weight. Exponential IIV on CL and V",
    "(correlation 0.13) and proportional residual error.",
    sep = " "
  )
  reference <- paste(
    "Le J, Bradley JS, Murray W, Romanowski GL, Tran TT, Nguyen N, Cho S, Natale S, Bui I,",
    "Tran TM, Capparelli EV. Improved vancomycin dosing in children using area under the curve",
    "exposure. Pediatr Infect Dis J. 2013;32(4):e155-e163. doi:10.1097/INF.0b013e318286378e",
    sep = " "
  )
  vignette <- "Le_2013_vancomycin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Vancomycin is infused intravenously into the sampled serum compartment
  # (Methods 'Population-based pharmacokinetic model': one-compartment model;
  # 'Data collection': serum vancomycin concentrations).
  compartmentData <- list(
    central = list(analyte = "vancomycin", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Actual body weight. Enters CL as WT^0.75 and V as 0.636 * WT (Table 3 and the",
        "Table 4 footnote), i.e. WITHOUT a reference weight: the CL coefficient 0.248 is",
        "per kg^0.75 and the V coefficient 0.636 is per kg. Table 1: median 22.8 kg",
        "(IQR 12.6-46.0); the Abstract and Results print 22.7 kg.",
        sep = " "
      ),
      source_name = "Wt"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "mg/dL (Table 3 footnote). Enters CL as the reciprocal power ratio",
        "(0.48 / CREAT)^0.362, so clearance falls as creatinine rises; 0.48 mg/dL is the",
        "cohort mean baseline SCr (Table 1: 0.48 +/- 0.33 mg/dL, IQR 0.3-0.6). The",
        "Methods describe SCr as monitored at baseline and during therapy; whether the",
        "fitted covariate was time-varying is not stated. Assay: Jaffe reaction at one",
        "hospital and the Vitros enzymatic slide method at the other (Methods 'Vancomycin",
        "and serum creatinine assays'); the model carries no assay adjustment.",
        sep = " "
      ),
      source_name = "SCr"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supply in YEARS (register canonical). The paper's covariate is age in DAYS (Table 2,",
        "3 and 4 footnotes: 'Age in days'), and it enters CL as (ln(Age_days) / 7.8)^0.995.",
        "model() recovers days as AGE * 365.25. The centring value 7.8 equals ln(2440",
        "days) = 6.7 years, matching the cohort median age of 6.6 years. The term is",
        "undefined below 1 day of age and was fitted only from 3 months (inclusion",
        "criterion), so do not extrapolate to neonates.",
        sep = " "
      ),
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 702L,
    n_studies = 1L,
    n_observations = 1660L,
    age_range = "3 months to 21 years (inclusion criterion)",
    age_median = "6.6 years (IQR 2.2-13.4)",
    weight_range = "not reported (IQR 12.6-46.0 kg)",
    weight_median = "22.8 kg",
    sex_female_pct = 47,
    race_ethnicity = c(
      Hispanic = 49,
      Caucasian = 21,
      `African-American` = 8,
      Asian = 4,
      `Other/Unknown` = 18
    ),
    disease_state = paste(
      "Hospitalised children (general paediatrics, intensive care, haematology/oncology)",
      "receiving intravenous vancomycin for at least 48 h with therapeutic drug monitoring;",
      "38% had an intensive-care stay and 39% received concurrent nephrotoxic agents.",
      "Neonates, children on haemodialysis and children on amphotericin B, cyclosporine,",
      "tacrolimus or sirolimus were excluded.",
      sep = " "
    ),
    dose_range = paste(
      "Intravenous vancomycin; mean empiric dose 45 +/- 12 mg/kg/day (IQR 39-52), every",
      "6 h (37%) or every 8 h (53%). Infusion duration of the fitted doses is not reported;",
      "the paper's simulations use 1-h infusions.",
      sep = " "
    ),
    regions = "United States (Long Beach and San Diego, California)",
    renal_function = "Mean baseline serum creatinine 0.48 +/- 0.33 mg/dL (IQR 0.3-0.6)",
    notes = paste(
      "Retrospective cohort from Miller Children's Hospital of Long Beach and Rady",
      "Children's Hospital of San Diego, September 2003 to July 2011 (Table 1).",
      "1660 serum concentrations; 454 children had 2 or more. 18 children with",
      "vancomycin courses more than 12 months apart were entered as separate encounters.",
      sep = " "
    )
  )

  ini({
    # Final model, Table 4 (estimates) with the equation in the Table 4 footnote:
    #   Vd (L)   = theta1 * Wt
    #   CL (L/h) = theta2 * Wt^0.75 * (0.48/SCr)^theta3 * [ln(Age)/7.8]^theta4
    # Wt in kg, SCr in mg/dL, Age in days.
    lcl <- log(0.248); label("Clearance coefficient at CREAT = 0.48 mg/dL and ln(age in days) = 7.8 (L/h/kg^0.75)") # Table 4 theta2 = 0.248 (SE 0.005)
    lvc <- log(0.636); label("Volume of distribution per kg body weight (L/kg)") # Table 4 theta1 = 0.636 (SE 0.019)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Table 3 and Table 4 footnote: Wt^0.75, not estimated (no theta in Table 4)
    cov_creat_cl <- 0.362; label("Power exponent on (0.48 / CREAT) for CL (unitless)") # Table 4 theta3 = 0.362 (SE 0.051); Table 3 and Abstract print 0.361
    cov_age_cl <- 0.995; label("Power exponent on (ln(age in days) / 7.8) for CL (unitless)") # Table 4 theta4 = 0.995 (SE 0.122)

    # Table 4 eta1 (Vd) = 0.031 and eta2 (CL) = 0.125 are variances: sqrt gives
    # the 18% and 35% intersubject variability printed in Table 3. The
    # covariance is the CL-V correlation of 0.13 ('The covariance between CL and
    # Vd was 13%', Results), as 0.13 * sqrt(0.125 * 0.031) = 0.0080924.
    etalcl + etalvc ~ c(0.125, 0.0080924, 0.031)

    propSd <- 0.2927; label("Proportional residual error (fraction)") # Table 4 epsilon variance 0.0857 -> sqrt = 0.2927; Table 3 residual error 29%
  })
  model({
    # Age in days, the paper's covariate scale (Table 3 footnote).
    age_days <- AGE * 365.25

    cl <- exp(lcl + etalcl) * WT^cov_wt_cl * (0.48 / CREAT)^cov_creat_cl *
      (log(age_days) / 7.8)^cov_age_cl
    vc <- exp(lvc + etalvc) * WT

    kel <- cl / vc

    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
